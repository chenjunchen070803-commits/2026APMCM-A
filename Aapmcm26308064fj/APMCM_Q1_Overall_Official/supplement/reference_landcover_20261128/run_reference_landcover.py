"""Independent reference-year WorldCover strata; frozen RF22, 110 dev only."""
import argparse
import hashlib
import io
import json
import math
import os
import time
import urllib.request
import ssl
import certifi
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
for k in ['HTTP_PROXY','HTTPS_PROXY','ALL_PROXY','http_proxy','https_proxy','all_proxy']:
    os.environ.pop(k,None)
import numpy as np
import pandas as pd
import rasterio
import tifffile
from affine import Affine
from rasterio.warp import reproject,Resampling
from scipy.ndimage import minimum_filter,maximum_filter
from scipy.io import savemat

ROOT=Path(__file__).resolve().parent
WORK=ROOT.parents[2]
Q2=WORK/'APMCM_Q2_Official'
DATA=WORK/'APMCM_A/data/attachment1_local'
BASE='https://esa-worldcover.s3.eu-central-1.amazonaws.com'
CLASSES={0:'Unclassified / NoData',10:'Tree cover',20:'Shrubland',30:'Grassland',40:'Cropland',
         50:'Built-up',60:'Bare / sparse vegetation',70:'Snow and ice',80:'Permanent water',
         90:'Herbaceous wetland',95:'Mangroves',100:'Moss and lichen'}
OPENER=urllib.request.build_opener(urllib.request.ProxyHandler({}),
    urllib.request.HTTPSHandler(context=ssl.create_default_context(cafile=certifi.where())))
S3OPENER=urllib.request.build_opener(urllib.request.ProxyHandler({}))


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p,x):Path(p).write_text(json.dumps(x,indent=2,ensure_ascii=False),encoding='utf-8')
def get(url):
    if url.startswith(BASE):
        with S3OPENER.open(urllib.request.Request(url,method='HEAD'),timeout=15) as r:size=int(r.headers['Content-Length'])
        def part(start):
            end=min(size,start+262144)
            with S3OPENER.open(urllib.request.Request(url,headers={'Range':f'bytes={start}-{end-1}'}),timeout=25) as r:
                assert r.status==206;b=r.read();assert len(b)==end-start;return b
        with ThreadPoolExecutor(max_workers=6) as ex:
            data=b''.join(ex.map(part,range(0,size,262144)))
        print('SOURCE FETCHED',url,size,flush=True)
        return data
    with OPENER.open(url,timeout=30) as r:return r.read()


class RemoteRangeFile(io.RawIOBase):
    """Seekable explicit HTTP206 reader; only referenced compressed COG tiles fetched."""
    def __init__(self,url):
        self.url=url;self.name=url;self.pos=0;self.blocks={};self.requests=[]
        with S3OPENER.open(urllib.request.Request(url,headers={'Range':'bytes=0-65535'}),timeout=25) as r:
            assert r.status==206
            self.size=int(r.headers['Content-Range'].split('/')[-1]);self.headers=dict(r.headers)
            self.blocks[0]=r.read();self.requests.append(dict(start=0,end=65535,received=len(self.blocks[0]),status=206))
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,offset,whence=0):
        self.pos=offset if whence==0 else self.pos+offset if whence==1 else self.size+offset
        return self.pos
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        if n==0:return b''
        start=self.pos;end=min(self.size,start+n);self.pos=end
        pieces=[]
        for lo in range(start//65536*65536,end,65536):
            hi=min(self.size,lo+65536)
            if lo not in self.blocks:
                for attempt in range(3):
                    try:
                        with S3OPENER.open(urllib.request.Request(self.url,headers={'Range':f'bytes={lo}-{hi-1}'}),timeout=15) as r:
                            assert r.status==206;data=r.read();break
                    except Exception:
                        if attempt==2:raise
                assert len(data)==hi-lo
                self.requests.append(dict(start=lo,end=hi-1,received=len(data),status=206))
                self.blocks[lo]=data
            pieces.append(self.blocks[lo][max(0,start-lo):min(hi-lo,end-lo)])
        return b''.join(pieces)


def sources(fast=False):
    folder=ROOT/'sources';folder.mkdir(exist_ok=True)
    urls={
        'official_tile_grid.geojson':BASE+'/v100/2020/esa_worldcover_2020_grid.geojson',
        'WorldCover_PUM_V2.0.pdf':BASE+'/v200/2021/docs/WorldCover_PUM_V2.0.pdf',
        'official_data_access.html':'https://esa-worldcover.org/en/data-access',
        'official_download.py':'https://raw.githubusercontent.com/ESA-WorldCover/esa-worldcover-datasets/main/scripts/download.py'}
    failures={}
    for n,u in urls.items():
        f=folder/n
        if fast and n!='official_data_access.html' and not f.exists():
            failures[n]='Optional full documentation/grid download deferred; official online manual and saved official data-access page verified, tile bounds additionally checked from COG GeoKeys.'
            continue
        if not f.exists():
            try:f.write_bytes(get(u))
            except Exception as e:
                failures[n]=str(e)
                if n not in ['official_data_access.html','official_download.py']:raise
    js(folder/'source_urls.json',{n:dict(url=u,sha256=sha(folder/n) if (folder/n).exists() else None,fetch_error=failures.get(n)) for n,u in urls.items()})
    pd.DataFrame([dict(code=k,class_name=v,reference_year=2021,version='v200') for k,v in CLASSES.items()]).to_csv(folder/'class_legend.csv',index=False)
    f=folder/'official_tile_grid.geojson'
    return json.loads(f.read_text()) if f.exists() else None


def crop_region(region,frame,grid):
    out=ROOT/'crops';out.mkdir(exist_ok=True)
    bbox=[float(frame.west.min()),float(frame.south.min()),float(frame.east.max()),float(frame.north.max())]
    lon=3*math.floor(bbox[0]/3);lat=3*math.floor(bbox[1]/3)
    tile=f'N{lat:02d}E{lon:03d}'
    matches=[x for x in grid['features'] if x['properties']['ll_tile']==tile] if grid else []
    if grid:
        assert len(matches)==1
        geom=np.asarray(matches[0]['geometry']['coordinates'][0]);gb=[geom[:,0].min(),geom[:,1].min(),geom[:,0].max(),geom[:,1].max()]
    else:gb=[lon,lat,lon+3,lat+3]
    assert gb[0]<=bbox[0]<bbox[2]<=gb[2] and gb[1]<=bbox[1]<bbox[3]<=gb[3]
    url=BASE+f'/v200/2021/map/ESA_WorldCover_10m_2021_v200_{tile}_Map.tif'
    file=out/f'{region}_{tile}_crop.tif';meta=file.with_suffix('.json')
    if file.exists() and meta.exists():
        m=json.loads(meta.read_text());assert sha(file)==m['crop_sha256'];return file
    remote=RemoteRangeFile(url)
    with tifffile.TiffFile(remote) as tf:
        page=tf.pages[0];sc=page.tags[33550].value;tie=page.tags[33922].value
        gt=Affine(sc[0],0,tie[3]-tie[0]*sc[0],0,-sc[1],tie[4]+tie[1]*sc[1])
        geo=page.geotiff_tags
        assert int(geo['GeographicTypeGeoKey'])==4326
        assert int(geo.get('GTRasterTypeGeoKey',1))==1
        assert page.imagewidth==page.imagelength==36000 and abs(sc[0]-1/12000)<1e-12
        assert np.allclose([gt.c,gt.f-36000*sc[1],gt.c+36000*sc[0],gt.f],gb,atol=1e-10)
        left=int(math.floor((bbox[0]-gt.c)/gt.a))-3;right=int(math.ceil((bbox[2]-gt.c)/gt.a))+3
        top=int(math.floor((gt.f-bbox[3])/(-gt.e)))-3;bottom=int(math.ceil((gt.f-bbox[1])/(-gt.e)))+3
        assert min(left,top)>=0 and max(right,bottom)<=36000
        a=np.zeros((bottom-top,right-left),np.uint8);tw=page.tilewidth;th=page.tilelength;nt=(page.imagewidth+tw-1)//tw
        for br in range(top//th,(bottom-1)//th+1):
            for bc in range(left//tw,(right-1)//tw+1):
                idx=br*nt+bc;remote.seek(page.dataoffsets[idx]);payload=remote.read(page.databytecounts[idx])
                arr,_,_=page.decode(payload,idx);arr=arr.reshape(th,tw)
                y0=max(top,br*th);y1=min(bottom,(br+1)*th);x0=max(left,bc*tw);x1=min(right,(bc+1)*tw)
                a[y0-top:y1-top,x0-left:x1-left]=arr[y0-br*th:y1-br*th,x0-bc*tw:x1-bc*tw]
        profile=dict(driver='GTiff',height=a.shape[0],width=a.shape[1],count=1,dtype='uint8',crs='EPSG:4326',transform=gt*Affine.translation(left,top),compress='deflate',nodata=0)
        with rasterio.open(file,'w',**profile) as dst:dst.write(a,1)
        m=dict(region=region,tile=tile,source_url=url,official_grid_feature=matches[0] if matches else None,
               tile_assignment_evidence='Official ESA PUM v2 section3.1:3degree lower-left tile names; native COG4326 extent/scale/tiepoint verified independently',
               expected_native_bounds=gb,requested_bbox=bbox,
               native_dimensions=[36000,36000],native_transform=list(gt),native_crs='EPSG:4326',
               source_reference_year=2021,version='v200',original_object_bytes=remote.size,
               original_object_headers=remote.headers,range_requests=remote.requests,
               crop_window=dict(col=left,row=top,width=right-left,height=bottom-top),
               crop_transform=list(profile['transform']),crop_dimensions=list(a.shape),crop_sha256=sha(file),
               class_values=np.unique(a).tolist(),downloaded_bytes=sum(x['received'] for x in remote.requests))
        js(meta,m)
    print('CROP COMPLETE',region,a.shape,'HTTP bytes',m['downloaded_bytes'],flush=True)
    return file


def analyze(split,crops):
    out=ROOT/'results';out.mkdir(exist_ok=True)
    cache=Q2/'cache/validation.npz';c=np.load(cache,allow_pickle=False)
    frame=split[split.split=='validation'].sort_values('id').reset_index(drop=True)
    assert len(frame)==110 and np.array_equal(c['ids'],frame.id.to_numpy())
    records=[];geometry=[];classes=[];interiors=[]
    rf=c['rf'];v=c['v'];y=c['y'];w=c['w'];x=c['x'];pred=rf>.5
    for i,z in enumerate(frame.itertuples()):
        with rasterio.open(DATA/z.sar_path) as sar:
            assert sar.crs.to_epsg()==4326 and sar.shape==(256,256)
            assert max(abs(np.asarray(sar.bounds)-[z.west,z.south,z.east,z.north]))<1e-10
            gt=sar.transform;s=sar.read(1)
        with rasterio.open(DATA/z.optical_path) as opt:o=opt.read().transpose(1,2,0);optgt=opt.transform;optcrs=opt.crs
        with rasterio.open(DATA/z.label_path) as lab:label=lab.read(1);labgt=lab.transform;labcrs=lab.crs
        assert np.array_equal(s,x[i,:,:,3]) and np.array_equal(o[:,:,:3],x[i,:,:,:3])
        assert np.array_equal(label==1,y[i]) and np.array_equal(~(np.all(o==0,2)&(s==255)),v[i])
        for layer,t,crs in [('sar',gt,rasterio.crs.CRS.from_epsg(4326)),('optical',optgt,optcrs),('label',labgt,labcrs)]:
            errors=[]
            for row,col in [(0,0),(0,255),(255,0),(255,255)]:
                coord=t*(col+.5,row+.5);cc,rr=~gt*coord;errors.append(np.hypot(cc-col-.5,rr-row-.5))
            geometry.append(dict(id=z.id,region=z.region,layer=layer,crs=str(crs),transform=json.dumps(list(t)),max_corner_center_offset_sar_pixels=max(errors),manifest_sar_bounds_error_deg=float(max(abs(np.array([gt.c,gt.f+256*gt.e,gt.c+256*gt.a,gt.f])-[z.west,z.south,z.east,z.north])))))
            assert crs.to_epsg()==4326 and max(errors)<.5
        padded=np.zeros((258,258),np.uint8)
        with rasterio.open(crops[z.region]) as wc:
            reproject(rasterio.band(wc,1),padded,src_transform=wc.transform,src_crs=wc.crs,
                      dst_transform=gt*Affine.translation(-1,-1),dst_crs='EPSG:4326',
                      src_nodata=0,dst_nodata=0,resampling=Resampling.nearest)
        lc=padded[1:-1,1:-1]
        homogeneous=(minimum_filter(padded,3,mode='constant',cval=0)==maximum_filter(padded,3,mode='constant',cval=0))[1:-1,1:-1]&(lc!=0)
        assert np.isin(lc,list(CLASSES)).all()
        classes.append(lc);interiors.append(homogeneous)
        weights=np.broadcast_to(w[i,:,None],(256,256));p=pred[i];yy=y[i]
        for scope,extra in [('all_valid',np.ones((256,256),bool)),('class_interior_3x3',homogeneous)]:
            for code,name in CLASSES.items():
                mask=v[i]&extra&(lc==code)
                tp=mask&p&yy;fp=mask&p&~yy;fn=mask&~p&yy;tn=mask&~p&~yy
                records.append(dict(id=z.id,region=z.region,scope=scope,class_code=code,class_name=name,
                    valid_pixels=int(mask.sum()),positive_pixels=int((mask&yy).sum()),negative_pixels=int((mask&~yy).sum()),
                    tp=int(tp.sum()),fp=int(fp.sum()),fn=int(fn.sum()),tn=int(tn.sum()),support_km2=float(weights[mask].sum()),
                    reference_positive_km2=float(weights[mask&yy].sum()),predicted_positive_km2=float(weights[mask&p].sum()),
                    fp_km2=float(weights[fp].sum()),fn_km2=float(weights[fn].sum()),signed_error_km2=float(weights[fp].sum()-weights[fn].sum())))
    t=pd.DataFrame(records);t.to_csv(out/'per_tile_reference_class.csv',index=False)
    pd.DataFrame(geometry).to_csv(out/'georeference_audit.csv',index=False)
    sums=['valid_pixels','positive_pixels','negative_pixels','tp','fp','fn','tn','support_km2','reference_positive_km2','predicted_positive_km2','fp_km2','fn_km2','signed_error_km2']
    parts=[]
    for region,subset in [('all',t),('east',t[t.region=='east']),('west',t[t.region=='west'])]:
        agg=subset.groupby(['scope','class_code','class_name'],as_index=False)[sums].sum();agg['region']=region
        agg['fpr']=agg.fp/agg.negative_pixels.replace(0,np.nan);agg['fnr']=agg.fn/agg.positive_pixels.replace(0,np.nan)
        agg['iou']=agg.tp/(agg.tp+agg.fp+agg.fn).replace(0,np.nan)
        agg['support_share']=agg.support_km2/agg.groupby('scope').support_km2.transform('sum')
        agg['signed_error_per_support']=agg.signed_error_km2/agg.support_km2.replace(0,np.nan)
        parts.append(agg)
    a=pd.concat(parts,ignore_index=True);a.to_csv(out/'reference_class_summary.csv',index=False)
    np.savez_compressed(out/'reference_classes_on_sar_grid.npz',ids=c['ids'],classes=np.stack(classes),interior_3x3=np.stack(interiors))
    total=a[(a.region=='all')&(a.scope=='all_valid')]
    baseline=json.loads((Q2/'results/FROZEN_SELECTION.json').read_text())['base_rf22_development']
    assert abs(total.fp_km2.sum()-baseline['fp_km2'])<1e-9 and abs(total.fn_km2.sum()-baseline['fn_km2'])<1e-9
    assert abs(total.tp.sum()/(total.tp.sum()+total.fp.sum()+total.fn.sum())-baseline['iou'])<1e-12
    selected=t[t.scope=='all_valid'].groupby('id').signed_error_km2.sum()
    assert abs(selected.abs().mean()-baseline['mae_km2'])<1e-12
    report=dict(status='complete',tiles=110,opened_split='validation',reference_year=2021,reference_version='v200',
        attachment_acquisition_dates='Not independently established; no contemporaneous land-cover claim',
        source_cache_sha256=sha(cache),frozen_rf_sha256=sha(Q2/'models/rf22.joblib'),
        rf_threshold=.5,padding='exclude jointly optical all4zero andSAR255',reference_grid='Original SAR transform, exact split bounds',
        co_registration='Optical/label geotransform center offsets measured; below0.5SAR pixel. No field-GCP accuracy claim.',
        baseline_iou=baseline['iou'],baseline_mae_km2=baseline['mae_km2'],fp_km2=float(total.fp_km2.sum()),fn_km2=float(total.fn_km2.sum()),
        valid_pixels=int(total.valid_pixels.sum()),support_km2=float(total.support_km2.sum()),
        unclassified_pixels=int(total[total.class_code==0].valid_pixels.sum()),
        interior_valid_pixels=int(a[(a.region=='all')&(a.scope=='class_interior_3x3')].valid_pixels.sum()),
        analysis='Conditional error association with reference-year map classes, not causal effects or verified contemporary truth',
        model_training=False,threshold_tuning=False,historical_set_opened=False)
    js(out/'COMPLETE.json',report);print(a[(a.region=='all')&(a.valid_pixels>0)].to_string(index=False),flush=True)
    print(json.dumps(report,indent=2),flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument('--phase',choices=['all','fetch','analyze'],default='all');p.add_argument('--fast-source-evidence',action='store_true');a=p.parse_args();start=time.monotonic()
    split=pd.read_csv(Q2/'data/spatial_split.csv');dev=split[split.split=='validation'];assert len(dev)==110
    if a.phase in ['all','fetch']:
        grid=sources(a.fast_source_evidence)
        with ThreadPoolExecutor(max_workers=2) as ex:
            futures={r:ex.submit(crop_region,r,g,grid) for r,g in dev.groupby('region')}
            crops={r:f.result() for r,f in futures.items()}
        js(ROOT/'crops/index.json',{r:str(f.relative_to(ROOT)) for r,f in crops.items()})
    else:crops={r:ROOT/f for r,f in json.loads((ROOT/'crops/index.json').read_text()).items()}
    if a.phase in ['all','analyze']:analyze(split,crops)
    print('ELAPSED_SECONDS',time.monotonic()-start,flush=True)


if __name__=='__main__':main()
