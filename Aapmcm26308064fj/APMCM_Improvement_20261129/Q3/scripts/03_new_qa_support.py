"""Fixed provider-QA support on the unchanged target; no flood accuracy claims."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import reproject,Resampling
from scipy.ndimage import binary_dilation
from scipy.io import savemat
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1];Q3=BASE/'APMCM_Q3_Official'
OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
corepath=Q3/'results/final/primary_core.tif';before=sha(corepath)
with rio.open(corepath) as d:core=d.read(1)>0;gt=d.transform;crs=d.crs;shape=d.shape;profile=d.profile.copy()
with rio.open(Q3/'results/geography/roi_valid.tif') as d:roi=d.read(1)>0
with rio.open(Q3/'results/change/prewater_mask.tif') as d:jan=d.read(1)>0
with rio.open(Q3/'results/change/postwater_mask.tif') as d:sar=d.read(1)>0
persistent=jan&sar;rows=[];arrays=dict(core=core,roi=roi,persistent=persistent)
for p in sorted((ROOT/'downloads').rglob('*_aoi.tif')):
    if p.stem not in ['scl_aoi','qa_pixel_aoi']:continue
    with rio.open(p) as d:
        q=np.zeros(shape,'uint16');reproject(d.read(1),q,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=Resampling.nearest)
    is_s2=p.name.startswith('scl');is_s2=bool(is_s2)
    if is_s2:bad=~np.isin(q,[4,5,6]);water=q==6;rule='SCL4/5/6 and SCL6'
    else:
        bad=(q&63)!=0
        for bit in [8,10,12,14]:bad|=((q>>bit)&3)>=2
        water=(q&(1<<7))!=0;rule='QA_PIXEL bits0..5 clear; confidence pairs8/10/12/14<2; bit7 water'
    clear=roi&~binary_dilation(bad,iterations=2);water&=clear
    area=lambda m:float(m.sum()*.0004)
    key=('s2_jul'+p.parent.name.split('_')[2][-2:]) if is_s2 else 'landsat_jul09' if '20260709' in p.parent.name else 'landsat_jul01'
    cc=core&clear;cp=persistent&clear
    r=dict(id=p.parent.name,key=key,native_resolution_m=20 if is_s2 else 30,clear_km2=area(clear),clear_core_km2=area(cc),clear_core_percent=100*cc.sum()/core.sum(),water_km2=area(water),water_on_core_km2=area(water&core),water_fraction_of_clear_core=float((water&core).sum()/cc.sum()) if cc.any() else None,clear_persistent_control_km2=area(cp),water_on_persistent_control_km2=area(water&persistent),rule=rule,sha256=sha(p),claim='Provider QA water support; not independent labels or same-day accuracy')
    rows.append(r);arrays[key+'_clear']=clear;arrays[key+'_water']=water;arrays[key+'_qa']=q
    for name,a in [('clear',clear),('provider_water',water)]:
        with rio.open(OUT/(key+'_'+name+'.tif'),'w',**dict(profile,count=1,dtype='uint8',nodata=None,compress='deflate')) as d:d.write(a.astype('uint8'),1)
    print(json.dumps(r),flush=True)
np.savez_compressed(OUT/'new_qa_arrays.npz',**arrays)
savemat(OUT/'new_qa_arrays.mat',arrays,do_compression=True)
pd.DataFrame(rows).to_csv(OUT/'new_qa_support.csv',index=False)
assert sha(corepath)==before
(OUT/'qa_support_audit.json').write_text(json.dumps(dict(core_sha256=before,core_unchanged=True,qa_rule_sha256=sha(ROOT/'QA_RULES.md'),rows=rows,undefined_metrics='null/NA when denominator is zero',grid='Frozen20m accounting grid; provider native resolution remains20m SCL/30m Landsat'),indent=2))
