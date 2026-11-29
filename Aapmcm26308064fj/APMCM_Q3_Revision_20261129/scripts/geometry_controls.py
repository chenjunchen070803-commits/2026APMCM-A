"""Fixed stable-land relative alignment checks. No image/mask correction applied."""
from pathlib import Path
import json,hashlib,time
import numpy as np,pandas as pd,cv2,rasterio as rio
from scipy.ndimage import binary_dilation,gaussian_filter,sobel,distance_transform_edt
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent;OUT=ROOT/'sensor_geometry';OUT.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
protocol=json.loads((OUT/'PROTOCOL_FROZEN.json').read_text());assert sha(OUT/'PROTOCOL.md')==protocol['sha256']
cv2.setNumThreads(2);cv2.setRNGSeed(20261129);rng=np.random.default_rng(20261129)
G=BASE/'APMCM_Q3_Official/results/geography';D=dict(np.load(G/'aligned_arrays.npz'));C=dict(np.load(ROOT/'baseline/canonical_masks.npz'));S=dict(np.load(BASE/'shared_external/sentinel2/near_event_evidence.npz'))
shape=D['roi'].shape;H,W=shape
with rio.open(G/'roi_valid.tif') as r:aff=r.transform;crs=r.crs
# Exclude all operational water/change uncertainty, not just the desired core.
excluded=C['pre']|C['post']|C['new_raw_central']|C['unresolved'];stable=D['roi']&~binary_dilation(excluded,iterations=6)&(D['slope']<=30)&np.isfinite(D['dem'])
def grad(a):
 a=np.nan_to_num(a.astype(float),nan=float(np.nanmedian(a)));a=gaussian_filter(a,1);return np.hypot(sobel(a,axis=0),sobel(a,axis=1))
def gray(a,mask):
 vals=a[mask&np.isfinite(a)];lo,hi=np.percentile(vals,[1,99]);out=np.uint8(np.clip(np.nan_to_num((a-lo)/max(hi-lo,1e-9)),0,1)*255);return cv2.createCLAHE(clipLimit=2,tileGridSize=(8,8)).apply(out)
images={'jan_mux':D['before'][0],'jul13_mux':D['after'][0],'jul03_s2red':S['july03_falsecolor'][:,:,1],'jul13_s2red':S['july13_falsecolor'][:,:,1],'sar_hh':D['hh'],'dem':D['dem']}
clear={'jan_mux':np.isfinite(D['before']).all(0),'jul13_mux':np.isfinite(D['after']).all(0),'jul03_s2red':S['july03_clear'],'jul13_s2red':S['july13_clear'],'sar_hh':np.isfinite(D['hh']),'dem':np.isfinite(D['dem'])}
pairs=[('jan_mux','jul13_mux','intensity'),('jan_mux','jul03_s2red','intensity'),('jul13_mux','jul13_s2red','intensity'),('jul03_s2red','jul13_s2red','intensity'),('jan_mux','jul13_mux','gradient'),('sar_hh','jan_mux','gradient'),('sar_hh','jul03_s2red','gradient'),('sar_hh','dem','gradient')]
results=[];allmatches=[];sift=cv2.SIFT_create(nfeatures=5000,contrastThreshold=.005,edgeThreshold=20)
def grid_id(p):return np.minimum((p[:,1]*4/H).astype(int),3)*4+np.minimum((p[:,0]*4/W).astype(int),3)
def fit_translation(delta):
 # Candidate translations come from fitting points only; inlier criterion fixed.
 counts=np.array([np.sum(np.linalg.norm(delta-d,axis=1)<=1.5) for d in delta]);initial=delta[np.argmax(counts)];inside=np.linalg.norm(delta-initial,axis=1)<=1.5;return np.median(delta[inside],axis=0),inside
for a,b,mode in pairs:
 name=a+'__'+b+'__'+mode;t0=time.time();mask=stable&clear[a]&clear[b];aimg=grad(images[a]) if mode=='gradient' else images[a];bimg=grad(images[b]) if mode=='gradient' else images[b]
 # Descriptor footprints must fit inside the eligible mask.
 mask=~binary_dilation(~mask,iterations=3)&mask
 rec=dict(pair=name,source=a,target=b,representation=mode,eligible_land_km2=float(mask.sum()*.0004),source_keypoints=0,target_keypoints=0,putative_mutual_matches=0,status='FAILED_NO_MATCHES',applied=False)
 if mask.sum()<500:rec['status']='FAILED_INSUFFICIENT_STABLE_SUPPORT';results.append(rec);continue
 ka,da=sift.detectAndCompute(gray(aimg,mask),mask.astype('uint8')*255);kb,db=sift.detectAndCompute(gray(bimg,mask),mask.astype('uint8')*255)
 # SIFT descriptor support grows with scale: centre eligibility alone is insufficient.
 # Conservative radius3*keypoint.size must remain within the masked land region.
 interior=distance_transform_edt(mask)
 def footprint_filter(keys,desc):
  keep=[i for i,k in enumerate(keys) if interior[min(H-1,int(round(k.pt[1]))),min(W-1,int(round(k.pt[0])))]>3*k.size]
  return [keys[i] for i in keep],None if desc is None or not keep else desc[keep]
 ka,da=footprint_filter(ka,da);kb,db=footprint_filter(kb,db);rec.update(source_keypoints=len(ka),target_keypoints=len(kb),descriptor_footprint_rule='Conservative3*keypoint.size radius fits within final eligible land mask.')
 if da is None or db is None or min(len(ka),len(kb))<2:results.append(rec);continue
 matcher=cv2.BFMatcher();forward=matcher.knnMatch(da,db,k=2);back=matcher.knnMatch(db,da,k=2)
 reverse={m.queryIdx:m.trainIdx for m,n in back if m.distance<.70*n.distance};good=[m for m,n in forward if m.distance<.70*n.distance and reverse.get(m.trainIdx)==m.queryIdx]
 pa=np.array([ka[m.queryIdx].pt for m in good],float).reshape(-1,2);pb=np.array([kb[m.trainIdx].pt for m in good],float).reshape(-1,2);near=np.linalg.norm(pb-pa,axis=1)<=20;pa,pb=pa[near],pb[near];rec['putative_mutual_matches']=len(pa)
 if not len(pa):results.append(rec);print(json.dumps(rec),flush=True);continue
 grid=grid_id(pa);fit=((grid//4+grid%4)%2)==0;check=~fit;delta=pb-pa
 fitin=np.zeros(len(pa),bool);translation=None
 if fit.sum()>=2:
  translation,inliers=fit_translation(delta[fit]);fitin[np.flatnonzero(fit)[inliers]]=True
 residual=delta if translation is None else delta-translation;raw=np.linalg.norm(delta,axis=1)*20;err=np.linalg.norm(residual,axis=1)*20
 for i in range(len(pa)):
  east,north=aff*(pa[i,0]+.5,pa[i,1]+.5);allmatches.append(dict(pair=name,match=i,source_x_px=pa[i,0],source_y_px=pa[i,1],target_x_px=pb[i,0],target_y_px=pb[i,1],easting=east,northing=north,spatial_cell=int(grid[i]),role='fit' if fit[i] else 'check',fit_inlier=bool(fitin[i]),raw_distance_m=raw[i],translated_distance_m=err[i],delta_east_m=delta[i,0]*20,delta_north_m=-delta[i,1]*20))
 rec.update(fit_points=int(fit.sum()),check_points=int(check.sum()),fit_cells=int(len(set(grid[fit]))),check_cells=int(len(set(grid[check]))),fit_inliers=int(fitin.sum()),translation_east_m=None if translation is None else float(translation[0]*20),translation_north_m=None if translation is None else float(-translation[1]*20))
 if check.any():rec.update(raw_check_RMSE_m=float(np.sqrt(np.mean(raw[check]**2))),raw_check_median_m=float(np.median(raw[check])),check_RMSE_m=float(np.sqrt(np.mean(err[check]**2))),check_median_m=float(np.median(err[check])),check_p90_m=float(np.percentile(err[check],90)),check_within30m_fraction=float(np.mean(err[check]<=30)))
 accepted=fit.sum()>=12 and check.sum()>=8 and rec['fit_cells']>=4 and rec['check_cells']>=4 and rec.get('check_median_m',1e9)<=30 and rec.get('check_p90_m',1e9)<=60 and rec.get('check_within30m_fraction',0)>=.5
 rec['status']='PROVISIONAL_RELATIVE_TRANSLATION_ONLY' if accepted else 'FAILED_PREDECLARED_CHECK_GATES'
 if translation is not None and rec['fit_cells']>=5:
  blocks=sorted(set(grid[fit]));est=[]
  for _ in range(1000):
   sample=rng.choice(blocks,len(blocks),replace=True);ix=np.concatenate([np.flatnonzero(fit&(grid==g)) for g in sample]);value,_=fit_translation(delta[ix]);est.append(value*[20,-20])
  lo,hi=np.quantile(est,[.025,.975],axis=0);rec['fit_spatial_bootstrap_translation95_lower_m']=lo.tolist();rec['fit_spatial_bootstrap_translation95_upper_m']=hi.tolist();rec['bootstrap_scope']='Sampling variability of putative fit points, conditional on matches; not absolute geolocation accuracy.'
 else:rec['uncertainty_status']='INSUFFICIENT_OCCUPIED_FITTING_BLOCKS'
 rec['elapsed_seconds']=time.time()-t0;results.append(rec);print(json.dumps(rec),flush=True)
pd.DataFrame(allmatches).to_csv(OUT/'actual_putative_controls.csv',index=False);pd.DataFrame(results).to_csv(OUT/'registration_diagnostics.csv',index=False)
with rio.open(G/'roi_valid.tif') as d:profile=d.profile
with rio.open(OUT/'stable_land_eligibility.tif','w',**dict(profile,count=1,dtype='uint8',nodata=None)) as d:d.write(stable.astype('uint8'),1)
report=dict(protocol_sha256=protocol['sha256'],results=results,source_files={str(p):sha(p) for p in [G/'aligned_arrays.npz',ROOT/'baseline/canonical_masks.npz',BASE/'shared_external/sentinel2/near_event_evidence.npz']},control_status='Automatic putative controls; no human tie-point adjudication. No ground-survey absolute control. All check points retained including outliers.',MUX_cloud_limit='ProductCloudPercent is not pixel cloud QA; January/July13 MUX lacks certified per-pixel cloud/shadow exclusion. S2 QA applies only to its own dates.',original_audit_scope='Old03 registration aligns July13MUX toJanuaryMUX only and reports accepted-check-inlier RMSE, not allcheck RMSE orSARoptical absolute validation.',applied_to_imagery=False)
(OUT/'REGISTRATION_AUDIT.json').write_text(json.dumps(report,indent=2));print('GEOMETRY_CONTROLS_COMPLETE',len(results),len(allmatches),flush=True)
