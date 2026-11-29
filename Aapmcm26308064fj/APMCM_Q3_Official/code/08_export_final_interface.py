"""Freeze scenario-compatible Q3 model/physics consensus and its provenance."""
from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd,rasterio as rio
from scipy.io import savemat
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/final';OUT.mkdir(parents=True,exist_ok=True)
D=dict(np.load(ROOT/'results/change/change_arrays.npz'));Q=dict(np.load(ROOT/'results/q2_transfer/mosaic_primary.npz'))
main=D['newcentral'].astype(bool)&Q['p_fused_water'].astype(bool)
lower=D['newlower'].astype(bool)&Q['p_fused_water'].astype(bool)
with rio.open(ROOT/'results/geography/roi_valid.tif') as s:p=s.profile.copy()
def write(name,a,desc):
    pp=p.copy();pp.update(dtype=a.dtype,count=1,nodata=None)
    with rio.open(OUT/name,'w',**pp) as t:t.write(a,1);t.update_tags(description=desc)
write('q3_newwater_main.tif',main.astype('uint8'),'Primary model-physics consensus: frozen Q2 preOpt CDF-HH positive at tau.5166667 AND local newly observed80m core; not validated causal flood truth')
write('q3_newwater_consensus_lower.tif',lower.astype('uint8'),'Stricter local scenario AND same predeclared Q2 preOpt CDF-HH positive; assumption scenario, not confidence bound')
for role,key in [('local_lower','newlower'),('local_central','newcentral'),('local_upper','newupper')]:write(f'q3_newwater_{role}.tif',D[key].astype('uint8'),'Local SAR+optical-baseline candidate, no frozen-Q2 support requirement; deterministic stress scenario')
write('q3_valid_local.tif',D['common'].astype('uint8'),'Common Jan optical/Jul7 SAR numerical+geometric support')
write('q3_valid_model.tif',Q['valid'].astype('uint8'),'Model input support Jan8 optical plusJul7 SAR numerical/geometric support; source temporal roles preserved')
classes=D['classes'].copy();classes[D['newcentral'].astype(bool)&~main]=0;classes[main]=3
write('q3_change_class.tif',classes.astype('uint8'),'0 uncertain/excluded classification;1 dry;2 persistent;3 model-physics consensus;4 retreat. See separate observational support and exclusion reasons')
reason=np.zeros(main.shape,np.uint8);reason[D['rawnew'].astype(bool)&~D['newcentral'].astype(bool)]=1;reason[D['newcentral'].astype(bool)&Q['valid'].astype(bool)&~Q['p_fused_water'].astype(bool)]=2;reason[D['newcentral'].astype(bool)&~Q['valid'].astype(bool)]=3
write('q3_uncertainty_reason.tif',reason,'0 no additional flag;1 raw/new candidate excluded by core/buffer/terrain;2 source-model disagreement;3 main pre-optical/post-SAR model input unavailable. Not all exclusions mean missing SAR observation')
for name in ['prewater_mask','postwater_mask','before_valid','after_valid','common_valid','prewater_membership','postwater_membership','newwater_membership']:
    shutil.copy2(ROOT/f'results/change/{name}.tif',OUT/f'q3_{name}.tif')
shutil.copy2(OUT/'q3_newwater_main.tif',OUT/'primary_core.tif')
area=.0004;manifest=dict(version='Q3_REAL_PREOPT_CONSENSUS_v2',primary='q3_newwater_main.tif',primary_alias='primary_core.tif',crs='EPSG:32649',resolution_m=20,shape=list(main.shape),primary_area_km2=float(main.sum()*area),consensus_lower_area_km2=float(lower.sum()*area),local_area_km2={k:float(D[key].sum()*area) for k,key in [('lower','newlower'),('central','newcentral'),('upper','newupper')]},dates={'baseline':'2026-01-08','sar_event_observation':'2026-07-07','optical_model_input':'2026-01-08','followup_context':'2026-07-13'},roi_wgs84=[109.22,22.88,109.30,22.99],roi_area_km2=float(D['roi'].sum()*area),valid_local_km2=float(D['common'].sum()*area),valid_model_km2=float(Q['valid'].sum()*area),main_rule='Q2 improved RF/area-UNet frozen fusion preOpt CDF-HH model-positive score>.5166667 AND local conservative newly observed water core',q2_alpha=2/7,q2_threshold=.5166666666666666,target_training='none; label-free CDF encoder only',probability_semantics='Q2 source-domain score and local uncalibrated memberships; not calibrated target flood probabilities',classification_semantics={'0':'uncertain/excluded classification, not universally missing observations','1':'dry','2':'persistent local water','3':'main consensus candidate','4':'retreat'},uncertainty_reason={'0':'none','1':'boundary/terrain/core screen','2':'model disagreement','3':'main pre-optical/post-SAR model input unavailable'},causal_scope='Newly observed open-water candidates relative to January baseline; flood attribution, seasonality, canopy and dam operations not independently resolved',transfer_semantics='Q2 output is source model-positive class, not total water; Jan8 pre-optical andJul7 post-SAR preserve source temporal roles; seasonal/coding/scale shift prohibit direct target accuracy claims',source_metadata=['../change/metadata.json','../q2_transfer/pre_cdf_hh_predictions.json','../q2_transfer/transfer_comparison.csv'],files={})
for f in sorted(OUT.glob('*.tif')):manifest['files'][f.name]=dict(bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
(OUT/'metadata.json').write_text(json.dumps(manifest,indent=2))
pd.DataFrame([dict(scenario=k,area_km2=v) for k,v in {'main_consensus':manifest['primary_area_km2'],'consensus_lower':manifest['consensus_lower_area_km2'],**{'local_'+k:v for k,v in manifest['local_area_km2'].items()}}.items()]).to_csv(OUT/'scenario_interface.csv',index=False)
savemat(OUT/'q3_final_figure_data.mat',dict(main=main,consensus_lower=lower,local_central=D['newcentral'],local_lower=D['newlower'],local_upper=D['newupper'],class_main=classes,uncertainty_reason=reason,x=D['x'],y=D['y'],roi=D['roi']),do_compression=True)
print(json.dumps({k:manifest[k] for k in ['version','primary_area_km2','consensus_lower_area_km2','local_area_km2']},indent=2))

