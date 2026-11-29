"""Requested Jul12/13 same-source C1 offset audit, no threshold/model changes."""
from pathlib import Path
import sys,json,hashlib,urllib.request,xml.etree.ElementTree as E
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'near_event/runtime'))
import NEAR_FETCH_UTIL as m
import numpy as np,rasterio as rio
from rasterio.warp import reproject,Resampling
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parents[1];BASE=R.parent;OUT=R/'near_event';OLD=BASE/'APMCM_Improvement_20261129/Q3';cat=json.loads((OLD/'catalog/earthsearch_sentinel-2-c1-l2a.json').read_text());items=[i for i in cat['features'] if any(s in i['id'] for s in ['20260712','20260713'])];op=urllib.request.build_opener(urllib.request.ProxyHandler({}));meta=[]
for i in items:
    date=i['properties']['datetime'][:10];p=OUT/'metadata'/('s2_c1_'+date+'_item.json');p.write_text(json.dumps(i,indent=2));u=i['assets']['product_metadata']['href']
    try:
        b=op.open(u,timeout=25).read();p=OUT/'metadata'/('s2_c1_'+date+'_product.xml');p.write_bytes(b);meta.append(dict(date=date,url=u,status=200,path=str(p),sha256=hashlib.sha256(b).hexdigest()))
    except Exception as e:meta.append(dict(date=date,url=u,error=str(e)))
jobs=[(i,b,False) for i in items for b in ['green','nir','swir16']]
with ThreadPoolExecutor(max_workers=4) as ex:records=list(ex.map(m.fetch,jobs))
rows=[]
for rec in records:
    print(rec['id'],rec['band'],rec['status'],rec.get('error',''),flush=True)
    if rec['status'] not in ['downloaded','cached']:continue
    date=rec['datetime'][:10];b=rec['band'];newpath=Path(rec['path']);oldfolder=OLD/'downloads/S2A_49QCF_20260712_0_L2A' if date=='2026-07-12' else BASE/'shared_external/sentinel2/S2C_49QCF_20260713_0_L2A';oldpath=oldfolder/(b+'_aoi.tif')
    with rio.open(oldpath) as d:a=d.read(1);new=np.zeros(a.shape,'float32');gt=d.transform;crs=d.crs
    with rio.open(newpath) as d:reproject(d.read(1),new,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=Resampling.nearest)
    valid=(a>0)&(new>0);delta=new[valid]-a[valid]
    bad=valid&(new-a!=1000)
    rows.append(dict(date=date,band=b,common_native_pixels=int(valid.sum()),c1_minus_legacy_dn_quantiles=np.percentile(delta,[0,1,50,99,100]).tolist() if valid.any() else [],exact_plus1000_fraction=float((delta==1000).mean()) if valid.any() else None,exact_equal_fraction=float((delta==0).mean()) if valid.any() else None,non_plus1000_count=int(bad.sum()),legacy_dn_at_exceptions_unique=np.unique(a[bad]).tolist(),c1_dn_at_exceptions_range=[float(new[bad].min()),float(new[bad].max())] if bad.any() else [],legacy_path=str(oldpath),legacy_sha256=hashlib.sha256(oldpath.read_bytes()).hexdigest(),c1_path=str(newpath),c1_sha256=hashlib.sha256(newpath.read_bytes()).hexdigest()))
for z in meta:
    if z.get('status')==200:
        tree=E.fromstring(Path(z['path']).read_bytes());z['quantification']=[a.text for a in tree.iter() if a.tag.split('}')[-1]=='BOA_QUANTIFICATION_VALUE'];z['offset_values']=sorted(set(a.text for a in tree.iter() if a.tag.split('}')[-1]=='BOA_ADD_OFFSET'));z['baseline']=[a.text for a in tree.iter() if a.tag.split('}')[-1]=='PROCESSING_BASELINE']
result=dict(metadata=meta,downloads=records,comparisons=rows,scope='Same-date source-DN/metadata transformation audit only; source values determine interpretation, not candidate area. Prior alternative results retained as historical encoding sensitivity.')
(OUT/'followup_c1_dn_check.json').write_text(json.dumps(result,indent=2));print(json.dumps(rows,indent=2))
