"""Bounded real-event water-change candidates, no borrowed trained network.

Primary features are local DN contrasts and scene-relative dual-pol log power.
All assumptions are exported. GMM posteriors and optical sigmoid values are
membership scores, not ground-truth-calibrated probabilities.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.ndimage import uniform_filter,label,distance_transform_edt,binary_dilation
from scipy.special import expit
from scipy.io import savemat
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits
threadpool_limits(limits=2)
import rasterio as rio
from rasterio.features import geometry_mask

ROOT=Path(__file__).resolve().parents[1];G=ROOT/'results/geography';OUT=ROOT/'results/change';OUT.mkdir(parents=True,exist_ok=True)
D=dict(np.load(ROOT/'results/registration/registered_arrays.npz'));roi=D['roi'].astype(bool);shape=roi.shape
meta=json.loads((G/'grid_metadata.json').read_text());res=meta['resolution_m'];area=res**2/1e6
with rio.open(G/'roi_valid.tif') as s:profile=s.profile.copy();transform=s.transform
def write(name,a,nodata,desc):
    p=profile.copy();p.update(count=1,dtype=a.dtype,nodata=nodata)
    with rio.open(OUT/name,'w',**p) as t:t.write(a,1);t.update_tags(description=desc)
def remove_small(a,minpixels=5):
    labs,n=label(a,structure=np.ones((3,3)));counts=np.bincount(labs.ravel());keep=counts>=minpixels;keep[0]=False
    return keep[labs]
before=D['before'];follow=D['after_registered']
cpre=(before[1]-before[3])/np.maximum(before[1]+before[3],1e-6)
cfollow=(follow[1]-follow[3])/np.maximum(follow[1]+follow[3],1e-6)
vpre=roi&np.isfinite(before).all(axis=0)&(before.max(axis=0)>0)
vpost=roi&np.isfinite(D['hh'])&np.isfinite(D['hv'])
# 3x3 means in LINEAR relative power, not smoothing logarithms.
hh=10*np.log10(uniform_filter(10**(D['hh']/10),3));hv=10*np.log10(uniform_filter(10**(D['hv']/10),3))
X=np.column_stack([hh[vpost],hv[vpost]])
center=np.median(X,axis=0);scale=np.percentile(X,75,axis=0)-np.percentile(X,25,axis=0);scale=np.maximum(scale,1e-3);Z=(X-center)/scale
rng=np.random.default_rng(20261128);sel=np.sort(rng.choice(len(X),min(100000,len(X)),replace=False))
fits=[]
for k in [2,3,4]:
    gm=GaussianMixture(k,covariance_type='full',random_state=20261128,n_init=3,reg_covar=1e-5,max_iter=300).fit(Z[sel]);means=gm.means_*scale+center
    watercomp=int(np.argmin(means.sum(axis=1)))
    prob=np.full(shape,np.nan,dtype='float32');prob[vpost]=gm.predict_proba(Z)[:,watercomp]
    fits.append((k,gm,means,watercomp,prob))
primary=next(x for x in fits if x[0]==3);_,gm,means,wcomp,postscore=primary
prewater=remove_small((cpre>0)&vpre)
prescore=expit(cpre/.04).astype('float32');prescore[~vpre]=np.nan
distance=distance_transform_edt(~prewater)*res
common=vpre&vpost
allpost=remove_small((postscore>=.5)&common&(D['slope']<=15))
rawnew=allpost&~prewater
def scenario(threshold,buffer,slope):
    p=remove_small((postscore>=threshold)&common&(D['slope']<=slope))
    new=remove_small(p&~prewater&(distance>buffer)&(cpre<-.05))
    return p,new
specs=[('lower',.9,120,5),('central',.8,80,10),('upper',.5,40,15)]
scenarios={};rows=[]
for name,t,buf,sl in specs:
    p,n=scenario(t,buf,sl);scenarios[name]=(p,n)
    total_new=p&~prewater
    rows.append(dict(scenario=name,sar_membership_threshold=t,prewater_buffer_m=buf,max_slope_deg=sl,min_component_pixels=5,prewater_km2=float(np.sum(prewater&common)*area),postwater_km2=float(p.sum()*area),new_core_km2=float(n.sum()*area),new_total_before_buffer_km2=float(total_new.sum()*area),new_boundary_excluded_km2=float(np.sum(total_new&~n)*area),persistent_km2=float(np.sum(p&prewater)*area),retreat_km2=float(np.sum(prewater&common&~p)*area),net_change_km2=float(np.sum(p.astype(int)-(prewater&common).astype(int))*area),common_support_km2=float(common.sum()*area)))
postwater,newcentral=scenarios['central'];persistent=postwater&prewater;retreat=prewater&common&~postwater
edge_new=(postwater&~prewater)&~newcentral
classes=np.zeros(shape,dtype='uint8');classes[common]=1;classes[persistent]=2;classes[newcentral]=3;classes[retreat]=4;classes[edge_new]=0
for name,(p,n) in scenarios.items():
    write(f'newwater_{name}.tif',n.astype('uint8'),None,f'1=newly observed water candidate, {name} deterministic assumption scenario; 0=not selected; use common_valid separately')
write('change_class.tif',classes,None,'0 unknown/excluded uncertain new boundary;1 dry;2 persistent;3 conservative newly observed candidate;4 observed retreat; Jan8 vs Jul7, not certified causal flood map')
write('prewater_mask.tif',prewater.astype('uint8'),None,'Jan8 stored-channel C24>0 candidate, 5pixel minimum; standard green/NIR mapping assumed, DN not reflectance')
write('postwater_mask.tif',postwater.astype('uint8'),None,'Jul7 dual-pol 3-component GMM membership>=.8, slope<=10deg; not calibrated truth')
write('newwater_raw_unbuffered.tif',rawnew.astype('uint8'),None,'Diagnostic upper raw change, .5 membership slope15; boundary and seasonal confounding retained')
write('newwater_central_before_buffer.tif',(postwater&~prewater).astype('uint8'),None,'Central postwater set minus Jan water BEFORE geometric/clear-land buffer; includes uncertain new boundary')
write('before_valid.tif',vpre.astype('uint8'),None,'Geometric/numerical support only; XML scene cloud0 is not pixel QA')
write('after_valid.tif',vpost.astype('uint8'),None,'SAR geometric/nonzero nonsaturated support; not terrain shadow guarantee')
write('common_valid.tif',common.astype('uint8'),None,'Logical AND before_valid and after_valid; ROI clipped')
write('prewater_membership.tif',prescore,np.nan,'Sigmoid(C24/.04), uncalibrated membership score')
write('postwater_membership.tif',postscore,np.nan,'Scene-only unsupervised GMM posterior membership, not empirical calibrated water probability')
newscore=postscore*(1-prescore);newscore[~common]=np.nan;write('newwater_membership.tif',newscore,np.nan,'Product of uncalibrated branch memberships, not validated flood probability')
write('before_c24.tif',cpre.astype('float32'),np.nan,'(storage DN2-DN4)/(DN2+DN4), not surface-reflectance NDWI')
write('prewater_distance_m.tif',distance.astype('float32'),None,'Distance to detected Jan8 water boundary in working grid')

# Six-day later optical is corroboration only; bright-cloud candidate mask kept.
meanvis=np.mean(follow[:3],axis=0);white=(follow[:3].max(axis=0)-follow[:3].min(axis=0))/np.maximum(meanvis,1)
cloudseed=(meanvis>150)&(white<.35);cloud=binary_dilation(cloudseed,iterations=4)
vfollow=roi&np.isfinite(follow).all(axis=0)&~cloud
followwater=remove_small((cfollow>0)&vfollow)
write('followup_cloud_candidate.tif',cloud.astype('uint8'),None,'Conservative brightness/whiteness screening candidate plus80m dilation; not validated cloud QA')
write('followup_numerical_clear_candidate.tif',vfollow.astype('uint8'),None,'Jul13 support after heuristic bright-cloud screening; shadows may remain')
write('followup_water_candidate.tif',followwater.astype('uint8'),None,'Jul13 C24>0 water candidate after optical-only translation refinement, not Jul7 flood truth')

pd.DataFrame(rows).to_csv(OUT/'area_scenarios.csv',index=False)
sensitivity=[]
for k,fit,m,w,p in fits:
    for t in [.5,.7,.8,.9]:
        mask=remove_small((p>=t)&common&(D['slope']<=10));n=remove_small(mask&~prewater&(distance>80)&(cpre<-.05))
        sensitivity.append(dict(gmm_components=k,membership_threshold=t,new_candidate_km2=float(n.sum()*area),postwater_km2=float(mask.sum()*area),bic=float(fit.bic(Z[sel]))))
for dt in [-.03,0,.03]:
    pre=remove_small((cpre>dt)&vpre);dist=distance_transform_edt(~pre)*res;n=remove_small(postwater&~pre&(dist>80)&(cpre<dt-.05))
    sensitivity.append(dict(gmm_components=3,membership_threshold=.8,precontrast_threshold=dt,new_candidate_km2=float(n.sum()*area),postwater_km2=float(postwater.sum()*area)))
pd.DataFrame(sensitivity).to_csv(OUT/'model_sensitivity.csv',index=False)
summary=dict(grid=meta,sar_gmm=dict(components=3,seed=20261128,fit_sample=len(sel),log_dn_means=means.tolist(),weights=gm.weights_.tolist(),water_component=wcomp,feature_center=center.tolist(),feature_scale=scale.tolist(),converged=bool(gm.converged_),linear_power_filter='3x3 cells on20m grid; effective60m footprint',rationale='lowest dual-channel scene-relative mean; no external labels used'),optical=dict(contrast='C24=(DN2-DN4)/(DN2+DN4)',threshold=0,physical_mapping='standard MUX B/G/R/NIR ordering ASSUMED; local storage mapping lacks explicit physical-band tags',units='uncalibrated DN contrast; not reflectance NDWI'),scenarios=rows,upper_unbuffered_new_km2=float(rawnew.sum()*area),central_unbuffered_new_km2=float(np.sum(postwater&~prewater)*area),uncertain_new_boundary_km2=float(edge_new.sum()*area),followup=dict(date='2026-07-13',cloud_candidate_km2=float(np.sum(cloud&roi)*area),screened_support_km2=float(vfollow.sum()*area),water_km2=float(followwater.sum()*area),central_new_supported_water_km2=float(np.sum(newcentral&followwater)*area),central_new_with_optical_support_km2=float(np.sum(newcentral&vfollow)*area)),interpretation='Newly observed open-water candidates on July7 relative January8; seasonality and reservoir management not causally removed. Conservative cores use geometric boundary buffers; bounds are scenario envelopes, not confidence intervals.',classes={'0':'unknown/excluded boundary','1':'dry','2':'persistent','3':'conservative new observed water candidate','4':'retreat'},probability_semantics='All scores are memberships; no local pixel truth and no empirical probability calibration.',input_network='This local SAR branch uses scene-relative uint16-derived features. Separate frozen Q2 inference was actually applied after explicit label-free uint8 domain encoding in results/q2_transfer; final main core intersects its CDF-HH model-positive support with this local core. No regional area calibration is applied.')
(OUT/'metadata.json').write_text(json.dumps(summary,indent=2))
arrays=dict(before=before,followup=follow,hh=hh,hv=hv,precontrast=cpre,followcontrast=cfollow,prescore=prescore,postscore=postscore,newscore=newscore,prewater=prewater,postwater=postwater,newcentral=newcentral,newlower=scenarios['lower'][1],newupper=scenarios['upper'][1],rawnew=rawnew,classes=classes,common=common,followvalid=vfollow,followwater=followwater,cloud=cloud,roi=roi,dem=D['dem'],slope=D['slope'],lulc=D['lulc'],x=D['x'],y=D['y'],lon=D['lon'],lat=D['lat'])
np.savez_compressed(OUT/'change_arrays.npz',**arrays);savemat(OUT/'q3_figure_data.mat',arrays,do_compression=True)
print(pd.DataFrame(rows).to_string(index=False));print('Unbuffered new candidate km2',rawnew.sum()*area);print('CHANGE_COMPLETE')
