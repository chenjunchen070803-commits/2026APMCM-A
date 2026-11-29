"""Mosaic true frozen-Q2 predictions and quantify disagreement, not accuracy."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.ndimage import label,distance_transform_edt,shift
from scipy.io import savemat
import rasterio as rio
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/q2_transfer';D=dict(np.load(ROOT/'results/change/change_arrays.npz'));H,W=D['roi'].shape
origins=pd.read_csv(OUT/'patch_origins.csv');area=.0004;rows=[];export={}
with rio.open(ROOT/'results/geography/roi_valid.tif') as s:profile=s.profile.copy()
def write(name,a,desc):
    p=profile.copy();p.update(count=1,dtype=a.dtype,nodata=np.nan if np.issubdtype(a.dtype,np.floating) else None)
    with rio.open(OUT/name,'w',**p) as t:t.write(a,1);t.update_tags(description=desc)
def small(a):
    z,n=label(a,np.ones((3,3)));counts=np.bincount(z.ravel());keep=counts>=5;keep[0]=False;return keep[z]
w=np.maximum(np.outer(np.hanning(256),np.hanning(256)),.05).astype('float32')
distance=distance_transform_edt(~D['prewater'])*20
for variant in ['cdf_hh','linear_hh','cdf_hv','pre_cdf_hh','pre_linear_hh','pre_cdf_hv']:
    pre_role=variant.startswith('pre_')
    common=D['common'].astype(bool)&(True if pre_role else D['followvalid'].astype(bool))
    record=json.loads((OUT/f'{variant}_predictions.json').read_text(encoding='utf-8-sig'))
    assert record['input_sha256']==hashlib.sha256((OUT/f'{variant}_patches.npz').read_bytes()).hexdigest(),'Protected predictions do not match encoded input; regenerate into an explicit new attempt'
    assert record['encoding_sha256']==hashlib.sha256((OUT/f'{variant}_encoding.json').read_bytes()).hexdigest(),'Encoding manifest changed since frozen inference'
    P=np.load(OUT/f'{variant}_predictions.npz');pred={k:np.zeros((H,W),np.float32) for k in ['p_rf','p_nn','p_fused']};weights=np.zeros((H,W),np.float32)
    for i,o in origins.iterrows():
        y,x=int(o.row),int(o.col);weights[y:y+256,x:x+256]+=w
        for key in pred:pred[key][y:y+256,x:x+256]+=P[key][i]*w
    for key in pred:pred[key]/=weights;pred[key][~common]=np.nan
    for key,prob in pred.items():
        threshold=.5166666666666666 if key=='p_fused' else .5;water=(prob>threshold)&common
        new=small(water&~D['prewater']&(distance>80)&(D['precontrast']<-.05)&(D['slope']<=10))
        local=D['postwater'].astype(bool)&common;union=np.sum(local|water);overlap=np.sum(local&water)/union if union else np.nan
        central=D['newcentral'].astype(bool);support=central&water;dispute=central&common&~water;missing=central&~common
        rows.append(dict(variant=variant,optical_role='pre-disaster main' if pre_role else 'after-optical role-shift stress',branch=key,threshold=threshold,valid_area_km2=float(common.sum()*area),model_positive_km2=float(water.sum()*area),transfer_positive_core_km2=float(new.sum()*area),evidence_overlap_iou_with_local_sar_water=float(overlap),local_new_core_supported_km2=float(support.sum()*area),local_new_core_disputed_km2=float(dispute.sum()*area),local_new_core_unavailable_km2=float(missing.sum()*area),interpretation='Unvalidated transfer and complementary branch agreement; no target truth'))
        write(f'{variant}_{key}.tif',prob,f'Frozen Q2 {key} score, {variant} domain encoding; RGB Jan8/pre role' if pre_role else f'Frozen Q2 {key} score, {variant}; RGBJul13 after-optical role-shift stress')
        write(f'{variant}_{key}_water.tif',water.astype('uint8'),f'Frozen model-positive threshold {threshold}, not total-water semantics; no local tuning; valid mask separate')
        write(f'{variant}_{key}_newcore.tif',new.astype('uint8'),'Experimental Q2 model-positive with baseline/buffer/slope gate; not total water or same-day verified inundation')
        if variant=='pre_cdf_hh':export[key]=prob;export[key+'_water']=water;export[key+'_new']=new
    if variant=='pre_cdf_hh':
        fusedwater=export['p_fused_water'];evidence=np.zeros((H,W),np.uint8);evidence[D['newcentral'].astype(bool)&common&~fusedwater]=2;evidence[D['newcentral'].astype(bool)&fusedwater]=1;evidence[D['newcentral'].astype(bool)&~common]=3
        export['evidence_class']=evidence;write('local_core_q2_evidence_class.tif',evidence,'0 outside local core;1 agrees with asynchronous Q2;2 disagrees;3 Q2 optical support unavailable')
pd.DataFrame(rows).to_csv(OUT/'transfer_comparison.csv',index=False)
export.update(valid=common,newcentral=D['newcentral'],newlower=D['newlower'],newupper=D['newupper'],roi=D['roi'],x=D['x'],y=D['y'],before=D['before'],followup=D['followup'])
savemat(OUT/'q2_transfer_figure_data.mat',export,do_compression=True)
np.savez_compressed(OUT/'mosaic_primary.npz',**export)
sens=[]
for displacement in [0,40,80,120]:
    pairs=[(0,0)] if displacement==0 else [(0,displacement),(0,-displacement),(displacement,0),(-displacement,0),(displacement,displacement),(displacement,-displacement),(-displacement,displacement),(-displacement,-displacement)]
    for dy,dx in pairs:
        pre=shift(D['prewater'].astype('uint8'),(dy/20,dx/20),order=0,mode='constant',cval=0).astype(bool);contrast=shift(D['precontrast'],(dy/20,dx/20),order=1,mode='constant',cval=np.nan);dist=distance_transform_edt(~pre)*20
        mask=small(D['postwater'].astype(bool)&~pre&(dist>80)&(contrast<-.05)&D['common'].astype(bool))
        sens.append(dict(displacement_component_m=displacement,dx_m=dx,dy_m=-dy,new_core_km2=float(mask.sum()*area),interpretation='Deliberate relative-shift stress test, not estimated positional confidence'))
pd.DataFrame(sens).to_csv(ROOT/'results/change/geometric_shift_sensitivity.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False));print('TRANSFER_MOSAIC_COMPLETE')

