"""Pre-event RTC water-like indicators on a fixed canonical support."""
from pathlib import Path
import json,hashlib
from datetime import datetime
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import reproject,Resampling
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits
from scipy.io import savemat
R=Path(__file__).resolve().parents[1];OUT=R/'near_event';cp=R/'baseline/canonical_masks.npz';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();initial=sha(cp);C=np.load(cp);common=C['common'];B=C['pre'];P=C['post']
with rio.open(R/'baseline/original/results/final/primary_core.tif') as d:shape=d.shape;gt=d.transform;crs=d.crs;profile=d.profile.copy()
geo=np.load(R/'baseline/original/results/change/change_arrays.npz');terrain=np.isfinite(geo['slope'])&np.isfinite(geo['dem'])&(geo['slope']<=5)&common
area=lambda a:float(np.count_nonzero(a)*.0004);rows=[];jan=[];parts=[];scenarios=[];audits=[];arrays=dict(terrain=terrain,**{k:C[k] for k in C.files})
for k in ['x','y','lon','lat']:arrays[k]=geo[k]
def load(p):
    with rio.open(p) as d:
        a=np.full(shape,np.nan,'float32');reproject(d.read(1),a,src_transform=d.transform,src_crs=d.crs,src_nodata=-32768,dst_transform=gt,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.average)
    return a
for folder in sorted((OUT/'downloads').glob('S1*')):
    vvpath=folder/'vv_aoi.tif';vhpath=folder/'vh_aoi.tif'
    if not vvpath.exists() or not vhpath.exists():continue
    item=json.loads((folder/'item.json').read_text());stamp=item['properties']['datetime'];date=stamp[:10];days=(datetime.fromisoformat(date)-datetime(2026,7,7)).days;prefix='S1_'+date.replace('-','')
    vv=load(vvpath);vh=load(vhpath);valid=common&np.isfinite(vv)&np.isfinite(vh)&(vv>0)&(vh>0)
    vdb=np.full(shape,np.nan,'float32');hdb=vdb.copy();vdb[valid]=10*np.log10(vv[valid]);hdb[valid]=10*np.log10(vh[valid]);arrays[prefix+'_vv_db']=vdb;arrays[prefix+'_vh_db']=hdb
    # Unit conversion is established by the official Microsoft example, not fitted from numeric magnitude.
    vals=vdb[valid];rng=np.random.default_rng(20261129);sample=vals if len(vals)<=100000 else rng.choice(vals,100000,replace=False)
    with threadpool_limits(limits=2):
        gm=GaussianMixture(2,covariance_type='full',random_state=20261129,n_init=5,max_iter=300,reg_covar=1e-6,tol=1e-3).fit(sample[:,None]);low=int(np.argmin(gm.means_[:,0]));prob=np.zeros(shape,'float32');prob[valid]=gm.predict_proba(vals[:,None])[:,low]
    rules=dict(fixed_vv=vdb<=-17,fixed_both=(vdb<=-17)&(hdb<=-24),gmm_low_p90=prob>=.9)
    audits.append(dict(id=item['id'],datetime=stamp,delta_calendar_days_from_jul07=days,native_pixel_spacing_m=10,native_resolution_range_m=item['properties'].get('sar:resolution_range'),native_resolution_azimuth_m=item['properties'].get('sar:resolution_azimuth'),units='linear gamma naught calibrated intensity;10log10 conversion from official Microsoft source example',common_valid_km2=area(valid),terrain_valid_km2=area(valid&terrain),vv_db_percentiles=np.percentile(vdb[valid],[0,1,50,99,100]).tolist(),vh_db_percentiles=np.percentile(hdb[valid],[0,1,50,99,100]).tolist(),gmm_means_db=gm.means_[:,0].tolist(),gmm_weights=gm.weights_.tolist(),gmm_variance=gm.covariances_.ravel().tolist(),gmm_converged=bool(gm.converged_),gmm_n_iter=int(gm.n_iter_),gmm_seed=20261129,threshold_note='-17/-24dB are analyst-fixed exploratory screening values without local labeled calibration; GMM is fixed-before-decoding exploratory distribution reference',geometry_note='RTC source terrain correction and positive/nodata support retained. slope<=5deg is a conservative terrain-screening scenario, not a comprehensive independently verified layover/shadow mask.',source_sha256={str(vvpath):sha(vvpath),str(vhpath):sha(vhpath)}))
    arrays[prefix+'_gmm_membership']=prob
    for rule,w in rules.items():
      for terrain_tag,t in [('all',common),('slope5',terrain)]:
        name=prefix+'_'+rule+'_'+terrain_tag;s=valid&t;w=w&s;arrays[name+'_water']=w;arrays[name+'_valid']=s
        for key in ['common','pre','post','new_raw_central','local','core','unresolved']:
            m=C[key];den=area(m&s);num=area(m&w);rows.append(dict(indicator=name,date=date,datetime=stamp,delta_calendar_days_from_jul07=days,original_mask=key,original_area_km2=area(m),visible_km2=den,water_support_km2=num,observed_nonwater_km2=area(m&s&~w),unknown_km2=area(m&~s),water_fraction_visible=num/den if den else None,native_pixel_spacing_m=10,role='pre_event_retrospective_exploratory_RTC_indicator'))
        for key in ['new_raw_central','local','core']:
            m=C[key];ex=area(m&w);keep=area(m&s&~w);unk=area(m&~s);assert abs(ex+keep+unk-area(m))<1e-10;parts.append(dict(indicator=name,date=date,original_mask=key,original_area_km2=area(m),near_date_water_excluded_km2=ex,observed_nonwater_retained_km2=keep,unknown_km2=unk,identity_pass=True))
        jan.append(dict(indicator=name,date=date,support_km2=area(s),january_water_on_support_km2=area(B&s),near_water_on_support_km2=area(w),both_water_km2=area(B&w),january_water_near_nonwater_km2=area(B&s&~w),january_nonwater_near_water_km2=area(~B&w),both_nonwater_km2=area(~B&~w&s),unknown_aoi_km2=area(common&~s)))
        for baseline,b in [('near_event',w),('january_matched',B)]:
            new=P&~b&s;retreat=~P&b&s;per=P&b&s;net=area(P&s)-area(b&s);assert abs(net-area(new)+area(retreat))<1e-10
            scenarios.append(dict(indicator=name,date=date,baseline=baseline,support_km2=area(s),unknown_aoi_km2=area(common&~s),prewater_km2=area(b&s),postwater_km2=area(P&s),persistent_km2=area(per),newwater_km2=area(new),retreat_km2=area(retreat),net_change_km2=net,identity_pass=True))
        if rule=='gmm_low_p90':
            for tag,a in [('water',w),('valid',s),('conditional_new',P&~w&s)]:
                with rio.open(OUT/(name+'_'+tag+'.tif'),'w',**dict(profile,dtype='uint8',nodata=None,compress='deflate')) as d:d.write(a.astype('uint8'),1)
pd.DataFrame(rows).to_csv(OUT/'sar_support_by_mask.csv',index=False);pd.DataFrame(jan).to_csv(OUT/'sar_january_near_common_support.csv',index=False);pd.DataFrame(parts).to_csv(OUT/'sar_candidate_seasonal_partition.csv',index=False);pd.DataFrame(scenarios).to_csv(OUT/'sar_replacement_baseline_scenarios.csv',index=False)
np.savez_compressed(OUT/'sar_comparison_arrays.npz',**arrays);savemat(OUT/'sar_comparison_arrays.mat',arrays,do_compression=True)
assert sha(cp)==initial;(OUT/'sar_comparison_audit.json').write_text(json.dumps(dict(canonical_sha256=initial,canonical_unchanged=True,scenes=audits,identities_all_pass=True),indent=2));print(pd.DataFrame(rows).query("original_mask=='core'").to_string(index=False));print('NEAR_SAR_COMPLETE')
