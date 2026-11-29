"""Fixed dual-offset spectral check; predeclared, unreviewed spatial image atlas."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import reproject,Resampling
from scipy.io import savemat
from pyproj import Transformer
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1];OUT=ROOT/'results';R=ROOT/'human_review';R.mkdir(exist_ok=True)
cp=BASE/'APMCM_Q3_Official/results/final/primary_core.tif';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();initial=sha(cp)
with rio.open(cp) as d:core=d.read(1)>0;shape=d.shape;gt=d.transform;crs=d.crs
qa=np.load(OUT/'new_qa_arrays.npz');old=np.load(BASE/'shared_external/sentinel2/near_event_evidence.npz');src=np.load(BASE/'APMCM_Q3_Official/results/change/change_arrays.npz')
def aligned(p,how=Resampling.average):
    with rio.open(p) as d:
        a=np.zeros(shape,'float32');reproject(d.read(1),a,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=how)
    return a
s2dir=ROOT/'downloads/S2A_49QCF_20260712_0_L2A';l8dir=ROOT/'downloads/LC08_L2SP_125044_20260701_02_T2'
s2={k:aligned(s2dir/(k+'_aoi.tif')) for k in ['red','green','blue','nir','swir16']}
l8={k:aligned(l8dir/(k+'_aoi.tif')) for k in ['red','green','blue']}
clear=qa['s2_jul12_clear'];positive=np.logical_and.reduce([s2[k]>0 for k in ['green','nir','swir16']]);rows=[];spectra={}
for name,off in [('item_flag',0),('asset_offset',-.1)]:
    g=s2['green']*.0001+off;n=s2['nir']*.0001+off;s=s2['swir16']*.0001+off
    support=clear&positive&(g+n>0)&(g+s>0);ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
    water=support&(mndwi>0)&(ndwi>-.05)&(n<.15);spectra[name]=water;den=float((support&core).sum()*.0004);num=float((water&core).sum()*.0004)
    rows.append(dict(scene='S2A_49QCF_20260712_0_L2A',interpretation=name,scale=.0001,offset=off,valid_spectral_core_km2=den,spectral_water_core_km2=num,spectral_water_fraction_observed=num/den if den else None,rule='MNDWI>0,NDWI>-.05,NIR<.15,positive denominators and strict SCL support',claim='Fixed algorithmic spectral agreement, not independent truth'))
pd.DataFrame(rows).to_csv(OUT/'july12_dual_offset_spectral.csv',index=False)
# Display is fixed, shared, and separate from classification: no patch-wise enhancement.
l8rgb=np.clip((np.stack([l8[k] for k in ['red','green','blue']],axis=-1)*.0000275-.2)/.3,0,1)
s2rgb=np.clip(np.stack([s2[k] for k in ['red','green','blue']],axis=-1)*.0001/.3,0,1)
fc=[]
for date in ['03','13']:fc.append(old['july'+date+'_falsecolor'].astype(float))
lo=np.nanpercentile(np.concatenate(fc,axis=0),1,axis=(0,1));hi=np.nanpercentile(np.concatenate(fc,axis=0),99,axis=(0,1))
fc=[np.clip((a-lo)/(hi-lo),0,1) for a in fc]
hh=src['hh'];hlo,hhi=np.nanpercentile(hh[np.isfinite(hh)&src['roi']],[2,98]);hhdisplay=np.clip((np.nan_to_num(hh,nan=hlo)-hlo)/(hhi-hlo),0,1)
with rio.open(BASE/'APMCM_Q3_Official/results/final/q3_uncertainty_reason.tif') as d:unknown=d.read(1)>0
strata=dict(candidate=core,undecided=unknown&src['roi'],persistent_candidate=qa['persistent'],other=src['common']&~core&~unknown&~qa['persistent'])
rng=np.random.default_rng(20261129);sites=[];selection=[];pad=32
for name,mask in strata.items():
    valid=mask.copy();valid[:pad,:]=0;valid[-pad:,:]=0;valid[:,:pad]=0;valid[:,-pad:]=0;coords=np.argwhere(valid);rng.shuffle(coords);chosen=[]
    for y,x in coords:
        if all((y-a)**2+(x-b)**2>=20**2 for a,b in chosen):chosen.append((int(y),int(x)))
        if len(chosen)==6:break
    assert len(chosen)==6,(name,len(chosen))
    selection.extend((name,y,x) for y,x in chosen)
rng.shuffle(selection);tr=Transformer.from_crs(crs,4326,always_xy=True)
for j,(name,y,x) in enumerate(selection,1):
    east,north=gt*(x+.5,y+.5);lon,lat=tr.transform(east,north)
    sites.append(dict(site_id=f'R{j:02}',row=y,col=x,longitude=lon,latitude=lat,subset='reserved_assessment' if j%2==0 else 'development_only_if_needed',sampling_stratum=name))
pd.DataFrame(sites).to_csv(R/'sampling_key_private.csv',index=False)
blank=[]
for q in sites:
 for date,sensor in [('2026-07-01','Landsat8 RGB'),('2026-07-03','Sentinel2 NRG'),('2026-07-07','GF3B HH logDN'),('2026-07-12','Sentinel2 RGB'),('2026-07-13','Sentinel2 NRG')]:
    blank.append(dict(site_id=q['site_id'],longitude=q['longitude'],latitude=q['latitude'],date=date,sensor=sensor,water_at_center='',visibility='',geometric_ambiguity='',confidence='',reviewer='',reviewed_at='',notes=''))
pd.DataFrame(blank).to_csv(R/'blind_review_blank.csv',index=False,encoding='utf-8-sig')
savemat(R/'blind_review_images.mat',dict(l8rgb=l8rgb,s2jul03=fc[0],hh=hhdisplay,s2jul12=s2rgb,s2jul13=fc[1],valid_l8=np.logical_and.reduce([a>0 for a in l8.values()]),valid_jul03=np.any(old['july03_falsecolor']>0,axis=-1),valid_hh=np.isfinite(src['hh']),valid_jul12=np.logical_and.reduce([s2[k]>0 for k in ['red','green','blue']]),valid_jul13=np.any(old['july13_falsecolor']>0,axis=-1),site_row=np.array([s['row']+1 for s in sites]),site_col=np.array([s['col']+1 for s in sites]),lo_nrg=lo,hi_nrg=hi),do_compression=True)
audit=dict(core_sha256=initial,core_unchanged=sha(cp)==initial,seed=20261129,sites=24,per_stratum=6,patch_pixels=65,patch_width_m=1300,minimum_same_stratum_center_distance_m=400,review_status='all blank; no human labels yet',display='L8 scale.0000275 offset-.2 and S2 item-flag scale.0001 shown at reflectance0..0.3; S2 NRG pooled per-channel1/99 over two full AOI arrays; HH scene-relative pooled2/98 logDN. No per-patch adjustment or cloud removal.',sampling='Model-output strata sample construction; strata hidden from reviewer atlas and blank form. This enriched sample is not an unweighted estimate of area accuracy. Reserved assessment sites must remain unused in any later development. Spatial holdout independence requires a separate design if retraining.',new_jul12_spectral=rows)
assert audit['core_unchanged'];(R/'review_manifest.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
