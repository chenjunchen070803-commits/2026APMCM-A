"""Cross-product DN check determined by source metadata, never selected by mask agreement."""
from pathlib import Path
import sys,json,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'near_event/runtime'))
import NEAR_FETCH_UTIL as m
import numpy as np,rasterio as rio
from rasterio.warp import reproject,Resampling
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parents[1];BASE=R.parent;OUT=R/'near_event';i=json.loads((OUT/'metadata/s2_c1_july03_item.json').read_text())
jobs=[(i,b,False) for b in ['green','nir','swir16']]
with ThreadPoolExecutor(max_workers=3) as ex:records=list(ex.map(m.fetch,jobs))
rows=[]
for rec in records:
 print(rec['band'],rec['status'],rec.get('error',''),flush=True)
 if rec['status'] not in ['downloaded','cached']:continue
 b=rec['band'];newpath=Path(rec['path']);oldpath=BASE/'shared_external/sentinel2/S2C_49QCF_20260703_0_L2A'/(b+'_aoi.tif')
 with rio.open(oldpath) as d:
    a=d.read(1);new=np.zeros(a.shape,'float32');gt=d.transform;crs=d.crs
 with rio.open(newpath) as d:reproject(d.read(1),new,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=Resampling.nearest)
 valid=(a>0)&(new>0);delta=new[valid]-a[valid];quant=np.percentile(delta,[0,1,50,99,100]) if valid.any() else []
 rows.append(dict(band=b,common_native_pixels=int(valid.sum()),c1_minus_legacy_dn_quantiles=list(map(float,quant)),exact_plus1000_fraction=float((delta==1000).mean()) if valid.any() else None,exact_equal_fraction=float((delta==0).mean()) if valid.any() else None,legacy_sha256=hashlib.sha256(oldpath.read_bytes()).hexdigest(),c1_sha256=hashlib.sha256(newpath.read_bytes()).hexdigest(),interpretation='Product XML quantification10000 and BOA_ADD_OFFSET=-1000 supports C1 physical=(DN-1000)/10000; DN comparison diagnoses legacy COG offset handling without using candidate overlap'))
result=dict(downloads=records,comparisons=rows,source_xml='metadata/s2_c1_july03_product_metadata.xml',role='Retrospective source-encoding audit, not validation or mask-based choice')
(OUT/'s2_c1_legacy_dn_check.json').write_text(json.dumps(result,indent=2));print(json.dumps(rows,indent=2))
