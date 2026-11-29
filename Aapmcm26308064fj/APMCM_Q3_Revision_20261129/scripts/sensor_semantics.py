"""Original metadata, conditional radiometry experiments, and reason-map audit."""
from pathlib import Path
import json,hashlib,xml.etree.ElementTree as ET
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import transform_bounds,reproject,Resampling
from rasterio.windows import from_bounds,Window
from rasterio.transform import RPCTransformer
from pyproj import Transformer
from scipy.ndimage import uniform_filter,label,distance_transform_edt
from scipy.stats import rankdata
from sklearn.mixture import GaussianMixture
from threadpoolctl import threadpool_limits
threadpool_limits(limits=2)
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent;OUT=ROOT/'sensor_geometry';Q=BASE/'APMCM_Q3_Official';G=Q/'results/geography';F=Q/'results/final'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();frozen=json.loads((OUT/'PROTOCOL_FROZEN.json').read_text());assert sha(OUT/'PROTOCOL.md')==frozen['sha256']
source_files=[];fields=[];rasters=[];rpcchecks=[]
def source(p):source_files.append(dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)))
def xmlfields(p):
 t=ET.parse(p);source(p)
 def walk(node,path):
  new=path+'/'+node.tag
  if not list(node):fields.append(dict(file=str(p),xml_path=new,value=(node.text or '').strip()))
  for child in node:walk(child,new)
 walk(t.getroot(),'');return t
pair=BASE/'APMCM_A/data/hengzhou/mux_pair_20261128';mux={}
for role,code in [('before','860273'),('after','934084')]:
 p=next(pair.rglob('*L1A0000'+code+'.tiff'));xml=p.with_suffix('.xml');tree=xmlfields(xml);order=xmlfields(p.parent/'order.xml');rpb=p.with_suffix('.rpb');source(rpb)
 with rio.open(p) as d:
  source_files.append(dict(path=str(p),bytes=p.stat().st_size,sha256_status='Large unchanged source TIFF; header read only. Original intake hash available.'))
  rasters.append(dict(role=role,file=str(p),shape=list(d.shape),count=d.count,dtypes=list(d.dtypes),crs=None if d.crs is None else d.crs.to_wkt(),transform=list(d.transform),descriptions=list(d.descriptions),units=list(d.units),scales=list(d.scales),offsets=list(d.offsets),colorinterp=[x.name for x in d.colorinterp],nodata=d.nodata,rpc_present=d.rpcs is not None,product_fields={name:tree.findtext(name) for name in ['SatelliteID','SensorID','ProductLevel','Bands','ImageGSD','WidthInPixels','HeightInPixels','WidthInMeters','HeightInMeters','CloudPercent','UsedGCPNo','StartTime','EndTime','RadiometricMethod','GainMode','IntegrationLevel']}))
  trans=Transformer.from_crs(32649,4326,always_xy=True);east=np.array([321000.,321020.,321000.]);north=np.array([2537000.,2537000.,2537020.]);lon,lat=trans.transform(east,north)
  with RPCTransformer(d.rpcs) as rpc:
   rr,cc=rpc.rowcol(lon,lat,zs=np.array([100.,100.,100.]),op=lambda v:v);delta=np.array([[rr[1]-rr[0],cc[1]-cc[0]],[rr[2]-rr[0],cc[2]-cc[0]]]);gsd=20/np.linalg.norm(delta,axis=1)
   heights=np.array([-30.,0.,30.,100.])+100;rs,cs=rpc.rowcol(np.repeat(lon[0],4),np.repeat(lat[0],4),zs=heights,op=lambda v:v);raw_delta=np.column_stack([np.array(rs)-rs[1],np.array(cs)-cs[1]]);ground=np.linalg.solve(delta.T,raw_delta.T).T*20
  rpcchecks.append(dict(role=role,diagnostic_easting_m=321000.,diagnostic_northing_m=2537000.,RPC_elevation_m=100.,ground20m_native_pixel_deltas=delta.tolist(),approx_native_GSD_m=gsd.tolist(),height_offsets_m=(heights-100).tolist(),RPC_height_response_ground_displacements_m=ground.tolist(),caveat='Local RPC derivatives; no verified DEM vertical error distribution or absolute ground control. RPC height datum is not specified in these sidecars.'))
 mux[role]=rasters[-1]
sarxml=next((Q/'data/sar/product').glob('*.meta.xml'));t=xmlfields(sarxml);inc=next((Q/'data/sar/product').glob('*.incidence.xml'));source(inc)
params={pol:dict(QualifyValue=float(t.findtext('imageinfo/QualifyValue/'+pol)),CalibrationConst=float(t.findtext('processinfo/CalibrationConst/'+pol))) for pol in ['HH','HV']}
D=dict(np.load(G/'aligned_arrays.npz'));C=dict(np.load(ROOT/'baseline/canonical_masks.npz'));old=dict(np.load(Q/'results/change/change_arrays.npz'));model=dict(np.load(Q/'results/q2_transfer/mosaic_primary.npz'))
with rio.open(G/'roi_valid.tif') as d:profile=d.profile.copy();aff=d.transform;crs=d.crs;H,W=d.shape
left,bottom,right,top=rio.transform.array_bounds(H,W,aff);warped={};calibrows=[]
for pol in ['HH','HV']:
 p=next((Q/'data/sar/product').glob('*_'+pol+'_*.tiff'))
 with rio.open(p) as d:
  rasters.append(dict(role='sar_'+pol,file=str(p),shape=list(d.shape),count=d.count,dtypes=list(d.dtypes),crs=d.crs.to_wkt(),transform=list(d.transform),nodata=d.nodata,scales=list(d.scales),offsets=list(d.offsets),descriptions=list(d.descriptions),units=list(d.units),XML_parameters=params[pol],XML_product_level=t.findtext('productinfo/productLevel'),XML_product_type=t.findtext('productinfo/productType'),XML_resolution_m=t.findtext('productinfo/NominalResolution'),XML_pixel_spacing=[t.findtext('imageinfo/widthspace'),t.findtext('imageinfo/heightspace')],XML_radiometric_model=t.findtext('processinfo/RadiometricModel'),XML_suppression=t.findtext('processinfo/Speckle_Suppress_Flag')))
  bb=transform_bounds(crs,d.crs,left,bottom,right,top,densify_pts=31);win=from_bounds(*bb,d.transform).round_offsets().round_lengths();win=Window(win.col_off-8,win.row_off-8,win.width+16,win.height+16);raw=d.read(1,window=win,boundless=True,fill_value=0).astype('float32');valid=(raw>0)&(raw<65535)
  for exponent in [1,2]:
   a=np.where(valid,raw**exponent,np.nan);v=np.full((H,W),np.nan,'float32');reproject(a,v,src_transform=d.window_transform(win),src_crs=d.crs,src_nodata=np.nan,dst_transform=aff,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.average,num_threads=2);warped[(pol,exponent)]=10*np.log10(v)
  samp=raw[valid];calibrows.append(dict(pol=pol,AOI_native_samples=int(raw.size),DN0_samples=int((raw==0).sum()),DN65535_samples=int((raw==65535).sum()),DNvalid_quantiles=np.percentile(samp,[0,1,50,99,100]).tolist(),assumed_amplitude_scale_dB=20*np.log10(params[pol]['QualifyValue']/65535)-params[pol]['CalibrationConst'],formula_status='Conditional amplitude/65535 convention only; not verified as the GF3B LEVEL2A provider calibration formula.'))
np.savez_compressed(OUT/'radiometry_aligned_inputs.npz',
 hh_log_meanDN_20m=warped[('HH',1)],hv_log_meanDN_20m=warped[('HV',1)],
 hh_log_meanDN2_20m=warped[('HH',2)],hv_log_meanDN2_20m=warped[('HV',2)],
 hh_log_meanDN_smoothed3=10*np.log10(uniform_filter(10**(warped[('HH',1)]/10),3)),
 hv_log_meanDN_smoothed3=10*np.log10(uniform_filter(10**(warped[('HV',1)]/10),3)),
 common=C['common'],pre=C['pre'],before=D['before'],roi=D['roi'],slope=D['slope'])
# Independent central uncertainty reason: operational central new, not loose .5 mixture raw.
corrected=np.zeros((H,W),'uint8');corrected[C['new_raw_central']&~C['local']]=1;corrected[C['local']&model['valid'].astype(bool)&~C['core']]=2;corrected[C['local']&~model['valid'].astype(bool)]=3
with rio.open(F/'q3_uncertainty_reason.tif') as d:oldreason=d.read(1)
reason_rows=[]
for code in [0,1,2,3]:reason_rows.append(dict(code=code,old_area_km2=float((oldreason==code).sum()*.0004),central_reason_area_km2=float((corrected==code).sum()*.0004)))
extra=(oldreason>0)&~C['unresolved'];assert abs(extra.sum()*.0004-1.4804)<1e-8;assert np.array_equal(corrected>0,C['unresolved']);assert np.array_equal((oldreason==1),old['rawnew'].astype(bool)&~C['local'])
with rio.open(OUT/'central_uncertainty_reason.tif','w',**dict(profile,count=1,dtype='uint8',nodata=None)) as d:d.write(corrected,1);d.update_tags(description='Central scenario only:1 central raw-new screened;2 local core-model disagreement;3 local core-model input unavailable. Union equals central classification0/common unresolved support.')
pd.DataFrame(reason_rows).to_csv(OUT/'uncertainty_reason_recheck.csv',index=False)
reason=dict(old_flagged_km2=float((oldreason>0).sum()*.0004),central_unresolved_km2=float(C['unresolved'].sum()*.0004),excess_old_flagged_km2=float(extra.sum()*.0004),old_rawnew_km2=float(old['rawnew'].sum()*.0004),central_rawnew_km2=float(C['new_raw_central'].sum()*.0004),central_reason_union_exact=True,old_excess_overlap_with_central_otherclasses={str(code):float(((oldreason>0)&(oldreason!=corrected)&(old['classes']==code)).sum()*.0004) for code in np.unique(old['classes'])},Q4_interface='Q4 uses class0/common for unknown exposure and sector demand. It also reads reason for uncertainty_support.csv: reason-specific area/population intersect class0 and remain correct; auxiliary all_reason_area_km2 includes the loose extra flags. Original Q4 inputs remain unchanged.')
# Calibration constants in assumed-amplitude dB are affine offsets and cancel
# per-channel median/IQR standardization and monotone CDF rank encoding.
v=D['roi']&np.isfinite(D['hh'])&np.isfinite(D['hv']);original=np.column_stack([D['hh'][v],D['hv'][v]]).astype(float);offsets=np.array([r['assumed_amplitude_scale_dB'] for r in calibrows]);adjusted=original+offsets
normalize=lambda x:(x-np.median(x,axis=0))/(np.percentile(x,75,axis=0)-np.percentile(x,25,axis=0))
zinv=float(np.max(abs(normalize(original)-normalize(adjusted))));assert zinv<1e-10
rank_same=all(np.array_equal(rankdata(original[:,k]),rankdata(adjusted[:,k])) for k in [0,1]);assert rank_same
def small(a):
 labs,n=label(a,np.ones((3,3)));cnt=np.bincount(labs.ravel());keep=cnt>=5;keep[0]=False;return keep[labs]
# Same fixed GMM/settings as original; only disputed exponent changes, no winner selection.
probs={};experiments=[];rng=np.random.default_rng(20261128);sel=np.sort(rng.choice(v.sum(),min(100000,v.sum()),replace=False))
before=D['before'];contrast=(before[1]-before[3])/np.maximum(before[1]+before[3],1e-6);distance=distance_transform_edt(~C['pre'])*20
for exponent in [2,1]:
 smooth=np.column_stack([10*np.log10(uniform_filter(10**(warped[(pol,exponent)]/10),3))[v] for pol in ['HH','HV']]);center=np.median(smooth,axis=0);scale=np.maximum(np.percentile(smooth,75,axis=0)-np.percentile(smooth,25,axis=0),1e-3);Z=(smooth-center)/scale
 gm=GaussianMixture(3,covariance_type='full',random_state=20261128,n_init=3,reg_covar=1e-5,max_iter=300).fit(Z[sel]);means=gm.means_*scale+center;wc=np.argmin(means.sum(1));prob=np.full((H,W),np.nan,'float32');prob[v]=gm.predict_proba(Z)[:,wc];post=small((prob>=.8)&C['common']&(D['slope']<=10));local=small(post&~C['pre']&(distance>80)&(contrast<-.05));main=local&model['p_fused_water'].astype(bool);probs[exponent]=prob
 experiments.append(dict(DN_exponent=exponent,interpretation='assumed amplitude ->DN-squared power proxy' if exponent==2 else 'assumed intensity ->linearDN power proxy',post_km2=float(post.sum()*.0004),local_km2=float(local.sum()*.0004),frozen_model_intersection_km2=float(main.sum()*.0004),fixed_GMM_BIC=float(gm.bic(Z[sel])),water_component=int(wc),means_in_feature_units=means.tolist(),max_probability_difference_vs_saved_original=float(np.nanmax(abs(prob-old['postscore']))) if 'postscore' in old else None,semantics='Sensitivity only; no target labels or calibration interpretation selected by overlap.'))
 with rio.open(OUT/f'conditional_DN_exponent{exponent}_local.tif','w',**dict(profile,count=1,dtype='uint8',nodata=None)) as d:d.write(local.astype('uint8'),1)
assert abs(experiments[0]['local_km2']-1.3804)<1e-9 and abs(experiments[0]['frozen_model_intersection_km2']-1.222)<1e-9
report=dict(protocol_sha256=frozen['sha256'],original_product_metadata=rasters,RPC_diagnostic=rpcchecks,SAR_quantization_parameters=params,SAR_DN_diagnostics=calibrows,confirmed='MUX four uint8 stored channels withRPC/noCRS;GF3B16bit detectedGEC geocoded HH/HV with5m sample and10mnominal resolution. Local metadata lacks an explicit amplitude-versus-power unit descriptor or full calibration equation.',unconfirmed=['MUX storage1..4 tosensorB5..8 is an assumption; official sensors haveB/G/R/NIR butlocalXMLdoesnotmapthem.','MUX productXMLCloudPercent0 doesnot establish absence ofpixelcloud/shadow.','GF3B LEVEL2A cannot inherit anSLC32767 divisor or detected65535/amplitude calibration solely byanalogy.','XMLRadiometricModel0/CalibrationConst do not bythemselves establish sigma0units.','RPCDEMheightdatum andindependentabsoluteSARopticalaccuracy remainunverified.'],additive_calibration_invariance=dict(assumed_dB_offsets=offsets.tolist(),maximum_standardized_feature_difference=zinv,CDF_rank_identity=rank_same,scope='Any positiveperchannelconstantgain of presumedpower changes logfeatures byconstant, cancelsmedianIQR andrankCDF;doesnotjustifyphysicalcalibration.'),DN_exponent_sensitivity=experiments,reason_map_audit=reason,source_files=source_files,source_unchanged_checks={str(F/'primary_core.tif'):sha(F/'primary_core.tif'),str(ROOT/'baseline/canonical_masks.npz'):sha(ROOT/'baseline/canonical_masks.npz')})
pd.DataFrame(fields).to_csv(OUT/'original_xml_fields.csv',index=False);pd.DataFrame(experiments).to_csv(OUT/'radiometry_interpretation_sensitivity.csv',index=False);(OUT/'SENSOR_SEMANTICS_AUDIT.json').write_text(json.dumps(report,indent=2));print(json.dumps({'calibration_invariance':report['additive_calibration_invariance'],'DN_exponent_sensitivity':experiments,'reason':reason},indent=2))
