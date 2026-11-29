"""Deterministic stable-land SIFT audit, before and follow-up optical only.

Matched points are split before fitting; only translation refinement is
allowed. This does not claim SAR-optical registration from same-sensor points.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd,cv2
from scipy.ndimage import binary_dilation,shift
from scipy.io import savemat
import rasterio as rio
ROOT=Path(__file__).resolve().parents[1];G=ROOT/'results/geography';OUT=ROOT/'results/registration';OUT.mkdir(parents=True,exist_ok=True)
D=dict(np.load(G/'aligned_arrays.npz'));before=D['before'];after=D['after'];roi=D['roi'].astype(bool)
cv2.setNumThreads(2);cv2.setRNGSeed(20261128)

def gray(a):
    a=a.astype(float);lo,hi=np.nanquantile(a[roi],[.01,.99]);u=np.uint8(np.clip((a-lo)/(hi-lo),0,1)*255)
    return cv2.createCLAHE(clipLimit=2,tileGridSize=(8,8)).apply(u)
land=roi&~binary_dilation(D['lulc']==1,iterations=5)&(D['slope']<20)
bright=np.mean(after[:3],axis=0);land &= bright<np.quantile(bright[roi],.95)
sift=cv2.SIFT_create(nfeatures=5000,contrastThreshold=.005,edgeThreshold=20)
kb,db=sift.detectAndCompute(gray(before[0]),land.astype('uint8')*255)
ka,da=sift.detectAndCompute(gray(after[0]),land.astype('uint8')*255)
matches=cv2.BFMatcher().knnMatch(da,db,k=2);good=[m for m,n in matches if m.distance<.75*n.distance]
good=sorted(good,key=lambda m:(m.queryIdx,m.trainIdx))
pa=np.float64([ka[m.queryIdx].pt for m in good]);pb=np.float64([kb[m.trainIdx].pt for m in good])
assert len(good)>=12,f'Insufficient stable-land descriptor matches: {len(good)}'
# Independent deterministic holdout of matched features, not scene test truth.
rng=np.random.default_rng(20261128);order=rng.permutation(len(good));nv=max(6,len(good)//3);validation=np.zeros(len(good),bool);validation[order[:nv]]=True
fit=~validation
M,ins=cv2.estimateAffinePartial2D(pa[fit],pb[fit],method=cv2.RANSAC,ransacReprojThreshold=1.5,maxIters=5000,confidence=.999,refineIters=10)
assert M is not None
rot=np.degrees(np.arctan2(M[1,0],M[0,0]));scale=np.hypot(M[0,0],M[1,0]);fitin=np.flatnonzero(fit)[ins.ravel().astype(bool)]
delta=np.median(pb[fitin]-pa[fitin],axis=0)
residual=np.linalg.norm(pa+delta-pb,axis=1);raw=np.linalg.norm(pa-pb,axis=1)
validin=validation&(residual<=1.5)
accepted=len(fitin)>=10 and validin.sum()>=5 and abs(scale-1)<.01 and abs(rot)<.3 and np.linalg.norm(delta)<10
summary=dict(seed=20261128,descriptor_matches=len(good),fit_matches=int(fit.sum()),validation_matches=int(validation.sum()),fit_inliers=int(len(fitin)),validation_inliers=int(validin.sum()),raw_validation_median_pixels=float(np.median(raw[validation])),translation_validation_median_pixels=float(np.median(residual[validation])),validation_inlier_rmse_pixels=float(np.sqrt(np.mean(residual[validin]**2))) if validin.any() else None,translation_dx_pixels=float(delta[0]),translation_dy_pixels=float(delta[1]),translation_dx_m=float(delta[0]*20),translation_dy_m=float(-delta[1]*20),affine_diagnostic_scale=float(scale),affine_diagnostic_rotation_deg=float(rot),accepted=bool(accepted),applied_to='follow-up July13 optical only' if accepted else 'no imagery',interpretation='relative stable-land optical check; not independent SAR absolute-position validation')
pd.DataFrame(dict(after_x=pa[:,0],after_y=pa[:,1],before_x=pb[:,0],before_y=pb[:,1],validation=validation,raw_error_pixels=raw,translation_error_pixels=residual)).to_csv(OUT/'stable_land_matches.csv',index=False)
(OUT/'registration_summary.json').write_text(json.dumps(summary,indent=2))
if accepted:
    corrected=np.stack([shift(z,(delta[1],delta[0]),order=1,mode='constant',cval=np.nan) for z in after]);D['after_registered']=corrected
else:D['after_registered']=after
np.savez_compressed(OUT/'registered_arrays.npz',**D)
savemat(OUT/'registration_preview.mat',dict(before=before,after=after,after_registered=D['after_registered'],points_after=pa,points_before=pb,validation=validation,residual_pixels=residual),do_compression=True)
with rio.open(G/'mux_after_rpc_dem_channels.tif') as s:
    profile=s.profile.copy();profile.update(count=4)
    with rio.open(OUT/'mux_followup_registered_channels.tif','w',**profile) as t:t.write(D['after_registered'].astype('float32'))
print(json.dumps(summary,indent=2))

