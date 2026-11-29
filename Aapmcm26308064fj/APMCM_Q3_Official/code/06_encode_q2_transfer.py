"""Explicit label-free input-domain adapters for a frozen Q2 transfer audit."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.io import savemat
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results/q2_transfer';OUT.mkdir(parents=True,exist_ok=True)
D=dict(np.load(ROOT/'results/change/change_arrays.npz'));F=ROOT.parent/'APMCM_Q2_Official/data/training_input_cdf.csv'
C=pd.read_csv(F);names=['optical_storage1','optical_storage2','optical_storage3','sar'];print(C.channel.unique())
if 'sar' not in set(C.channel):names[-1]=next(x for x in C.channel.unique() if 'sar' in x.lower())
H,W=D['roi'].shape
ys=list(range(0,H-256+1,128));xs=list(range(0,W-256+1,128))
if ys[-1]!=H-256:ys.append(H-256)
if xs[-1]!=W-256:xs.append(W-256)
origins=[(y,x) for y in ys for x in xs]
pd.DataFrame(origins,columns=['row','col']).assign(id=np.arange(len(origins))).to_csv(OUT/'patch_origins.csv',index=False)
mappingrows=[]
for variant,pol,adapter,role in [('cdf_hh','hh','cdf','after'),('linear_hh','hh','linear','after'),('cdf_hv','hv','cdf','after'),('pre_cdf_hh','hh','cdf','before'),('pre_linear_hh','hh','linear','before'),('pre_cdf_hv','hv','cdf','before')]:
    if role=='after' and (OUT/f'{variant}_encoding.json').exists() and (OUT/f'{variant}_patches.npz').exists():continue
    valid=D['common'].astype(bool)&(D['followvalid'].astype(bool) if role=='after' else True)
    rgb=D['followup' if role=='after' else 'before'][[2,1,0]]
    optical_date='2026-07-13' if role=='after' else '2026-01-08'
    raw=np.concatenate([rgb,D[pol][None]],axis=0);encoded=np.zeros((H,W,4),dtype='uint8')
    for c in range(4):
        ref=C[C.channel==names[c]].sort_values('value_uint8');counts=ref['count'].to_numpy();refcdf=ref.cdf.to_numpy();refvals=ref.value_uint8.to_numpy()
        values=raw[c][valid];unique,cnt=np.unique(values,return_counts=True);targetcdf=np.cumsum(cnt)/cnt.sum()
        if adapter=='cdf':
            ranks=np.interp(raw[c],unique,targetcdf);e=np.interp(ranks,refcdf,refvals)
        else:
            qtarget=np.quantile(values,[.01,.99]);qref=np.interp([.01,.99],refcdf,refvals)
            e=qref[0]+(raw[c]-qtarget[0])/(qtarget[1]-qtarget[0])*(qref[1]-qref[0])
        encoded[:,:,c]=np.uint8(np.round(np.clip(np.nan_to_num(e),0,255)))
        for q in [.01,.05,.25,.5,.75,.95,.99]:mappingrows.append(dict(variant=variant,channel=c+1,quantile=q,target_raw=float(np.quantile(values,q)),training_uint8=float(np.interp(q,refcdf,refvals))))
    patches=np.stack([encoded[y:y+256,x:x+256] for y,x in origins]);masks=np.stack([valid[y:y+256,x:x+256] for y,x in origins])
    np.savez_compressed(OUT/f'{variant}_patches.npz',inputs=patches,valid=masks,ids=np.arange(len(origins)))
    info=dict(encoding_adapter_applied=True,common_grid_verified=True,absolute_coregistration_status='Not independently GCP validated; true SAR GeoTIFF and optical RPC/DEM share UTM49 grid;80m shoreline buffer and shift sensitivity retained',optical_transform=f'Standard MUX B/G/R/NIR storage order ASSUMED; slots3,2,1 mapped to attachment optical storage1,2,3; {adapter} histogram mapping using unlabelled {optical_date} support',sar_transform=f'GF3B {pol.upper()} 10log10(DN power) scene-relative feature; {adapter} mapping to full551 valid-pixel training SAR uint8 distribution; encoding adaptation, NOT radiometric calibration',source_dates={'rgb':optical_date,'sar':'2026-07-07','baseline':'2026-01-08'},source_sensors={'optical':'CB04A MUX','sar':'GF3B FSII HHHV LEVEL2A GEC'},local_validation_status='Unvalidated sensor/date/scale transfer; no target-label fitting; disaster-pre optical role preserved' if role=='before' else 'After-optical temporal-role shift stress test, not main inference',optical_role='pre-disaster' if role=='before' else 'post-disaster stress',training_cdf_file=str(F),training_cdf_sha256=hashlib.sha256(F.read_bytes()).hexdigest(),working_resolution_m=20,training_nominal_tile_scale='Attachment per-pixel footprint differs; no claim of equal physical scale',patch_stride=128,patches=len(origins),valid_pixels=int(valid.sum()),adapter=adapter,polarization=pol,regional_area_calibration_applied=False)
    (OUT/f'{variant}_encoding.json').write_text(json.dumps(info,indent=2))
    savemat(OUT/f'{variant}_encoded_preview.mat',dict(encoded=encoded,valid=valid),do_compression=True)
new=pd.DataFrame(mappingrows)
if (OUT/'encoding_quantile_audit.csv').exists():
    old=pd.read_csv(OUT/'encoding_quantile_audit.csv');new=pd.concat([old[~old.variant.isin(new.variant.unique())],new],ignore_index=True)
new.to_csv(OUT/'encoding_quantile_audit.csv',index=False)
print('Q2_ENCODING_COMPLETE',len(origins),'patches per adapter;valid',valid.sum())
