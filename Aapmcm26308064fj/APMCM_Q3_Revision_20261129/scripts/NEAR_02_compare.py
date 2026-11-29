"""Canonical-mask seasonal baseline comparisons; unknown retained, no main-mask mutation."""
from pathlib import Path
import json,hashlib
from datetime import datetime
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import reproject,Resampling
from scipy.ndimage import binary_dilation
from scipy.io import savemat
R=Path(__file__).resolve().parents[1];BASE=R.parent;OUT=R/'near_event';D=OUT/'downloads';OLD=BASE/'APMCM_Improvement_20261129/Q3'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();cp=R/'baseline/canonical_masks.npz';before=sha(cp);C=np.load(cp)
with rio.open(R/'baseline/original/results/final/primary_core.tif') as d:shape=d.shape;gt=d.transform;crs=d.crs;profile=d.profile.copy()
common=C['common'];B=C['pre'];P=C['post'];masks={k:C[k] for k in ['common','pre','post','new_raw_central','local','core','unresolved']};area=lambda m:float(np.count_nonzero(m)*.0004)
inputs={};arrays={k:C[k] for k in C.files};support=[];jan=[];partitions=[];scenarios=[]
geo=np.load(R/'baseline/original/results/change/change_arrays.npz')
for k in ['x','y','lon','lat']:arrays[k]=geo[k]
def read(p,nearest=False,nodata=0):
    inputs[str(p)]=sha(p)
    with rio.open(p) as d:
        out=np.full(shape,np.nan,'float32');reproject(d.read(1),out,src_transform=d.transform,src_crs=d.crs,src_nodata=nodata,dst_transform=gt,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.nearest if nearest else Resampling.average)
    return out
def add(name,date,water,valid,native,role,params):
    valid=np.asarray(valid,dtype=bool)&common;water=np.asarray(water,dtype=bool)&valid
    days=(datetime.fromisoformat(date)-datetime(2026,7,7)).days
    arrays[name+'_valid']=valid;arrays[name+'_water']=water
    for key,m in masks.items():
        den=area(m&valid);num=area(m&water)
        support.append(dict(indicator=name,date=date,delta_calendar_days_from_jul07=days,role=role,original_mask=key,original_area_km2=area(m),visible_km2=den,water_support_km2=num,observed_nonwater_km2=area(m&valid&~water),unknown_km2=area(m&~valid),water_fraction_visible=num/den if den else None,native_pixel_spacing_m=native))
    if role!='pre_event_diagnostic':return
    for key in ['new_raw_central','local','core']:
        m=masks[key];excluded=area(m&valid&water);retained=area(m&valid&~water);unknown=area(m&~valid)
        assert abs(excluded+retained+unknown-area(m))<1e-10
        partitions.append(dict(indicator=name,date=date,original_mask=key,original_area_km2=area(m),near_date_water_excluded_km2=excluded,observed_nonwater_retained_km2=retained,unknown_km2=unknown,identity_pass=True))
    s=valid;both=B&water&s;january_only=B&~water&s;near_only=~B&water&s;neither=~B&~water&s
    assert np.array_equal(both|january_only|near_only|neither,s)
    jan.append(dict(indicator=name,date=date,support_km2=area(s),january_water_on_support_km2=area(B&s),near_water_on_support_km2=area(water),both_water_km2=area(both),january_water_near_nonwater_km2=area(january_only),january_nonwater_near_water_km2=area(near_only),both_nonwater_km2=area(neither),unknown_aoi_km2=area(common&~s),claim='Fixed-support algorithmic water comparison; January-only/near-only differences combine season, reference and geometry effects'))
    for baseline,b in [('near_event',water),('january_matched',B)]:
        new=P&~b&s;retreat=~P&b&s;persistent=P&b&s;post=P&s;pre=b&s
        assert abs(area(post)-area(pre)-(area(new)-area(retreat)))<1e-10
        scenarios.append(dict(indicator=name,date=date,baseline=baseline,support_km2=area(s),unknown_aoi_km2=area(common&~s),prewater_km2=area(pre),postwater_km2=area(post),persistent_km2=area(persistent),newwater_km2=area(new),retreat_km2=area(retreat),net_change_km2=area(post)-area(pre),identity_pass=True))
        arrays[name+'_'+baseline+'_new']=new
    for tag,a in [('valid',valid),('water',water),('new',P&~water&valid)]:
        # Every derived binary layer is accompanied by valid; outside valid is unknown.
        with rio.open(OUT/(name+'_'+tag+'.tif'),'w',**dict(profile,dtype='uint8',nodata=None,compress='deflate')) as d:d.write(a.astype('uint8'),1)
    params_out[name]=params
params_out={}
l8folder=OLD/'downloads/LC08_L2SP_125044_20260701_02_T2';fresh=D/l8folder.name
q=np.nan_to_num(read(l8folder/'qa_pixel_aoi.tif',True)).astype('uint16');bad=(q&63)!=0
for bit in [8,10,12,14]:bad|=((q>>bit)&3)>=2
clear=common&~binary_dilation(bad,iterations=2)
add('L8_Jul01_QA','2026-07-01',(q&128)!=0,clear,30,'pre_event_diagnostic',dict(rule='QA_PIXEL bit7; confidence>=2 excluded conservatively;40m axial bad buffer',tier='T2'))
g=read(l8folder/'green_aoi.tif');n=read(fresh/'nir08_aoi.tif');s=read(fresh/'swir16_aoi.tif');sat=read(fresh/'qa_radsat_aoi.tif',True,nodata=None)
g=g*.0000275-.2;n=n*.0000275-.2;s=s*.0000275-.2
v=clear&(sat==0)&np.isfinite(g)&np.isfinite(n)&np.isfinite(s)&(g+n>0)&(g+s>0)
ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
add('L8_Jul01_spectral','2026-07-01',(mndwi>0)&(ndwi>-.05)&(n<.15),v,30,'pre_event_diagnostic',dict(scale=.0000275,offset=-.2,rule='MNDWI>0 NDWI>-.05 NIR<.15;QA_RADSAT0 and positive denominators',tier='T2'))
s2folder=BASE/'shared_external/sentinel2/S2C_49QCF_20260703_0_L2A'
q=np.nan_to_num(read(s2folder/'scl_aoi.tif',True)).astype('uint8');clear=common&~binary_dilation(~np.isin(q,[4,5,6]),iterations=2)
add('S2_Jul03_SCL','2026-07-03',q==6,clear,20,'pre_event_diagnostic',dict(rule='SCL6;SCL4/5/6 strictclear +40m axial buffer'))
bands={k:read(s2folder/(k+'_aoi.tif')) for k in ['green','nir','swir16']}
for tag,off in [('item_flag',0),('asset_offset',-.1)]:
    g=bands['green']*.0001+off;n=bands['nir']*.0001+off;s=bands['swir16']*.0001+off;v=clear&np.isfinite(g)&np.isfinite(n)&np.isfinite(s)&(g+n>0)&(g+s>0)
    ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
    add('S2_Jul03_'+tag,'2026-07-03',(mndwi>0)&(ndwi>-.05)&(n<.15),v,10,'pre_event_diagnostic',dict(scale=.0001,offset=off,rule='Fixed optical indices;BOA offset conflict unresolved;SWIR native20m',already_inspected=True))
# Additional source-metadata audit route, selected by XML/DN evidence rather than water agreement.
c1folder=D/'S2C_T49QCF_20260703T033057_L2A'
if all((c1folder/(k+'_aoi.tif')).exists() for k in ['green','nir','swir16']):
    g=read(c1folder/'green_aoi.tif')*.0001-.1;n=read(c1folder/'nir_aoi.tif')*.0001-.1;s=read(c1folder/'swir16_aoi.tif')*.0001-.1
    v=clear&np.isfinite(g)&np.isfinite(n)&np.isfinite(s)&(g+n>0)&(g+s>0);ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
    add('S2_Jul03_C1_XML','2026-07-03',(mndwi>0)&(ndwi>-.05)&(n<.15),v,10,'pre_event_diagnostic',dict(scale=.0001,offset=-.1,source='Same-date C1 product XML BOA_ADD_OFFSET=-1000 and quantification10000; exact+1000DN relative legacy in all shared valid native pixels for G/NIR/SWIR',rule='Same frozen spectral rule; source-audited route, not mask-based selection',SWIR_native_m=20))
# Prior follow-up QA and spectral outcomes remain retrospective post-event support.
oldqa=np.load(OLD/'results/new_qa_arrays.npz')
for key,date,native in [('s2_jul08','2026-07-08',20),('landsat_jul09','2026-07-09',30),('s2_jul10','2026-07-10',20),('s2_jul12','2026-07-12',20)]:add(key,date,oldqa[key+'_water'],oldqa[key+'_clear'],native,'post_event_retrospective',{})
old=np.load(BASE/'shared_external/sentinel2/near_event_evidence.npz');add('S2_Jul13_SCL','2026-07-13',old['july13_water'],old['july13_clear'],20,'post_event_retrospective',{})
for day,folder,c in [('12',OLD/'downloads/S2A_49QCF_20260712_0_L2A',oldqa['s2_jul12_clear']),('13',BASE/'shared_external/sentinel2/S2C_49QCF_20260713_0_L2A',old['july13_clear'])]:
    bands={k:read(folder/(k+'_aoi.tif')) for k in ['green','nir','swir16']}
    for tag,off in [('legacy_flag',0),('legacy_double_offset',-.1)]:
        g=bands['green']*.0001+off;n=bands['nir']*.0001+off;s=bands['swir16']*.0001+off;v=c&np.isfinite(g)&np.isfinite(n)&np.isfinite(s)&(g+n>0)&(g+s>0);ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
        add('S2_Jul'+day+'_'+tag,'2026-07-'+day,(mndwi>0)&(ndwi>-.05)&(n<.15),v,10,'post_event_retrospective',{})
    c1s=list(D.glob('*202607'+day+'*_L2A'))
    if c1s:
        c1=c1s[0];g=read(c1/'green_aoi.tif')*.0001-.1;n=read(c1/'nir_aoi.tif')*.0001-.1;s=read(c1/'swir16_aoi.tif')*.0001-.1
        v=c&np.isfinite(g)&np.isfinite(n)&np.isfinite(s)&(g+n>0)&(g+s>0);ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0)
        add('S2_Jul'+day+'_C1_XML','2026-07-'+day,(mndwi>0)&(ndwi>-.05)&(n<.15),v,10,'post_event_retrospective',{})
pd.DataFrame(support).to_csv(OUT/'optical_support_by_mask.csv',index=False);pd.DataFrame(jan).to_csv(OUT/'january_near_common_support.csv',index=False);pd.DataFrame(partitions).to_csv(OUT/'candidate_seasonal_partition.csv',index=False);pd.DataFrame(scenarios).to_csv(OUT/'replacement_baseline_scenarios.csv',index=False)
np.savez_compressed(OUT/'optical_comparison_arrays.npz',**arrays);savemat(OUT/'optical_comparison_arrays.mat',arrays,do_compression=True)
audit=dict(canonical_sha256=before,canonical_unchanged=sha(cp)==before,canonical_areas={k:area(C[k]) for k in C.files},parameters=params_out,input_sha256=inputs,identities_all_pass=True,meaning='Nearwater excluded/retained/unknown are conditional diagnostic partitions, not verified seasonal errors. Partial scenarios only use same effective support. Post observations never replace pre baseline.')
assert audit['canonical_unchanged'];(OUT/'optical_comparison_audit.json').write_text(json.dumps(audit,indent=2))
print(pd.DataFrame(partitions).to_string(index=False));print(pd.DataFrame(jan).to_string(index=False));print('NEAR_OPTICAL_COMPLETE')
