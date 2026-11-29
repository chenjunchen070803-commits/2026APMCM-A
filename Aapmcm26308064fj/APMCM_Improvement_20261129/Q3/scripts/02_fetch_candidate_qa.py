"""Fetch native AOI QA windows via bounded HTTP ranges, not complete scenes."""
from pathlib import Path
import io,json,urllib.request,urllib.parse,hashlib,time,csv
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np,rasterio as rio,tifffile
from affine import Affine
from rasterio.windows import from_bounds
from rasterio.warp import transform_bounds
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'downloads';OUT.mkdir(exist_ok=True)
CAT=ROOT/'catalog';BBOX=[109.22,22.88,109.30,22.99]
OP=urllib.request.build_opener(urllib.request.ProxyHandler({}))

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sign(url):
    req=urllib.request.Request('https://planetarycomputer.microsoft.com/api/sas/v1/sign?href='+urllib.parse.quote(url,safe=''),headers={'User-Agent':'APMCM-observation-audit'})
    with OP.open(req,timeout=25) as r:return json.load(r)['href']

class Ranges(io.RawIOBase):
    def __init__(self,url):
        self.url=url;self.name=url;self.pos=0;self.cache={};self.bytes=0
        with OP.open(urllib.request.Request(url,headers={'Range':'bytes=0-65535'}),timeout=25) as r:
            assert r.status==206 and r.headers.get('Content-Range'),'No valid partial-content response'
            self.size=int(r.headers['Content-Range'].split('/')[-1]);b=r.read(65536);self.bytes+=len(b);self.cache[0]=b
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):self.pos=n if whence==0 else self.pos+n if whence==1 else self.size+n;return self.pos
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        if not n:return b''
        assert n<=16*1024*1024 and self.bytes<40*1024*1024,'Remote read budget exceeded'
        start=self.pos;end=min(self.size,start+n);self.pos=end;base=start//65536*65536
        if base in self.cache and end<=base+len(self.cache[base]):return self.cache[base][start-base:end-base]
        hi=max(end,min(self.size,base+65536))
        with OP.open(urllib.request.Request(self.url,headers={'Range':f'bytes={base}-{hi-1}'}),timeout=30) as r:
            assert r.status==206,'Range request not honored';b=r.read(hi-base)
        self.bytes+=len(b)
        if hi-base==65536:self.cache[base]=b
        return b[start-base:end-base]

def fetch(spec):
    item,band,signed=spec;folder=OUT/item['id'];folder.mkdir(exist_ok=True);path=folder/(band+'_aoi.tif');asset=item['assets'][band];p=item['properties'];href=asset['href'];rec=dict(id=item['id'],datetime=p['datetime'],band=band,source_url=href,cloud=p.get('eo:cloud_cover'),processing_level=p.get('processing:level',p.get('landsat:processing_level')),tier=p.get('landsat:collection_category'),asset_band_metadata=asset.get('raster:bands'),utc_started=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()))
    try:
        if path.exists():
            rec.update(status='cached',sha256=sha(path),path=str(path));return rec
        url=sign(href) if signed else href
        gt=Affine(*(asset.get('proj:transform') or p['proj:transform'])[:6]);crs=asset.get('proj:epsg',p.get('proj:epsg')) or asset.get('proj:code',p.get('proj:code'))
        if isinstance(crs,int):crs=f'EPSG:{crs}'
        assert crs
        bbox=transform_bounds('EPSG:4326',crs,*BBOX,densify_pts=21);w=from_bounds(*bbox,gt).round_offsets().round_lengths();col=int(w.col_off)-4;row=int(w.row_off)-4;width=int(w.width)+8;height=int(w.height)+8
        remote=Ranges(url)
        with tifffile.TiffFile(remote) as tf:
            page=tf.pages[0];assert page.is_tiled
            tw=page.tilewidth;th=page.tilelength;nt=(page.imagewidth+tw-1)//tw;arr=np.zeros((height,width),dtype=page.dtype)
            for br in range(max(0,row//th),(row+height-1)//th+1):
                for bc in range(max(0,col//tw),(col+width-1)//tw+1):
                    idx=br*nt+bc
                    if idx>=len(page.dataoffsets):continue
                    remote.seek(page.dataoffsets[idx]);raw=remote.read(page.databytecounts[idx]);tile,_,_=page.decode(raw,idx);tile=tile.reshape(th,tw)
                    y0=max(row,br*th);y1=min(row+height,(br+1)*th);x0=max(col,bc*tw);x1=min(col+width,(bc+1)*tw)
                    arr[y0-row:y1-row,x0-col:x1-col]=tile[y0-br*th:y1-br*th,x0-bc*tw:x1-bc*tw]
        with rio.open(path,'w',driver='GTiff',count=1,dtype=arr.dtype,height=height,width=width,crs=crs,transform=gt*Affine.translation(col,row),compress='deflate') as d:d.write(arr,1)
        rec.update(status='downloaded',path=str(path),sha256=sha(path),size_bytes=path.stat().st_size,transferred_bytes=remote.bytes,native_pixel_spacing=list(abs(x) for x in (gt.a,gt.e)),native_crs=crs,shape=list(arr.shape))
        (folder/'item.json').write_text(json.dumps(item,indent=2))
    except Exception as e:rec.update(status=getattr(e,'code',type(e).__name__),error=str(e))
    return rec

if __name__=='__main__':
    jobs=[]
    for i in json.loads((CAT/'earthsearch_sentinel-2-l2a.json').read_text())['features']:
        if any(s in i['id'] for s in ['20260708','20260710','20260712']):jobs.append((i,'scl',False))
    for i in json.loads((CAT/'pc_landsat-c2-l2.json').read_text())['features']:
        if any(s in i['id'] for s in ['20260709','20260701']):jobs.append((i,'qa_pixel',True))
    records=[]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for f in as_completed([ex.submit(fetch,j) for j in jobs]):
            r=f.result();records.append(r);print(r['id'],r['band'],r['status'],r.get('error',''),flush=True)
    (ROOT/'qa_download_manifest.json').write_text(json.dumps(records,indent=2))
