"""Independently decode downloaded QA and recompute fixed support diagnostics."""
from pathlib import Path
import json,hashlib,datetime
import numpy as np,pandas as pd,rasterio as rio
from rasterio.warp import reproject,Resampling
from scipy.ndimage import binary_dilation,shift
ROOT=Path(__file__).resolve().parents[2];P=ROOT/'APMCM_Improvement_20261129/Q3';OUT=Path(__file__).resolve().parent
load=lambda p:json.loads(p.read_text(encoding='utf8'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
with rio.open(ROOT/'APMCM_Q3_Official/results/final/primary_core.tif') as d:core=d.read(1)>0;shape=d.shape;gt=d.transform;crs=d.crs;pixel_area=abs(gt.a*gt.e)/1e6
assert abs(pixel_area-.0004)<1e-12 and core.sum()==3055
with rio.open(ROOT/'APMCM_Q3_Official/results/geography/roi_valid.tif') as d:roi=d.read(1)>0
saved=np.load(P/'results/new_qa_arrays.npz');summary=pd.read_csv(P/'results/new_qa_support.csv');records=[];maximum=0.;native=[]
for row in summary.itertuples():
 path=P/'downloads'/row.id/('scl_aoi.tif' if row.key.startswith('s2') else 'qa_pixel_aoi.tif')
 with rio.open(path) as d:
  native.append(dict(id=row.id,shape=list(d.shape),crs=str(d.crs),resolution=list(d.res),dtype=d.dtypes[0],sha256=sha(path)))
  q=np.zeros(shape,'uint16');reproject(d.read(1),q,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=Resampling.nearest)
 if row.key.startswith('s2'):bad=~np.isin(q,[4,5,6]);water=q==6
 else:
  bad=(q&63)!=0
  for bit in [8,10,12,14]:bad|=((q>>bit)&3)>=2
  water=(q&128)!=0
 clear=roi&~binary_dilation(bad,iterations=2);water&=clear
 assert np.array_equal(q,saved[row.key+'_qa']) and np.array_equal(clear,saved[row.key+'_clear']) and np.array_equal(water,saved[row.key+'_water'])
 area=lambda m:float(m.sum()*pixel_area)
 vals=dict(clear_km2=area(clear),clear_core_km2=area(core&clear),water_on_core_km2=area(core&water),clear_core_percent=100*(core&clear).sum()/core.sum())
 for name,value in vals.items():maximum=max(maximum,abs(value-getattr(row,name)))
 den=area(core&clear);num=area(core&water)
 if den==0:assert pd.isna(row.water_fraction_of_clear_core)
 else:assert abs(num/den-row.water_fraction_of_clear_core)<1e-12
 records.append(dict(id=row.id,key=row.key,clear_core_km2=den,water_on_clear_core_km2=num,water_fraction=None if den==0 else num/den))
assert maximum<1e-10
old=np.load(ROOT/'shared_external/sentinel2/near_event_evidence.npz');dates={'Jul01_L8':(saved['landsat_jul01_clear'],saved['landsat_jul01_water']),'Jul03_S2':(old['july03_clear'].astype(bool),old['july03_water'].astype(bool)),'Jul08_S2':(saved['s2_jul08_clear'],saved['s2_jul08_water']),'Jul09_L9':(saved['landsat_jul09_clear'],saved['landsat_jul09_water']),'Jul10_S2':(saved['s2_jul10_clear'],saved['s2_jul10_water']),'Jul12_S2':(saved['s2_jul12_clear'],saved['s2_jul12_water']),'Jul13_S2':(old['july13_clear'].astype(bool),old['july13_water'].astype(bool))}
shift_table=pd.read_csv(P/'results/fixed_shift_diagnostics.csv');assert len(shift_table)==25*len(dates);shift_error=0.
for r in shift_table.itertuples():
 clear,water=dates[r.date];cs=shift(clear.astype('uint8'),(r.dy_m/20,r.dx_m/20),order=0,mode='constant',cval=0)>0;ws=shift(water.astype('uint8'),(r.dy_m/20,r.dx_m/20),order=0,mode='constant',cval=0)>0
 den=area(core&cs);num=area(core&cs&ws);shift_error=max(shift_error,abs(den-r.clear_core_km2),abs(num-r.provider_water_core_km2))
 if den==0:assert pd.isna(r.water_fraction_observed)
 else:assert abs(num/den-r.water_fraction_observed)<1e-10
assert shift_error<1e-10
spectral=pd.read_csv(P/'results/july12_dual_offset_spectral.csv');s2dir=P/'downloads/S2A_49QCF_20260712_0_L2A';bands={}
for band in ['green','nir','swir16']:
 with rio.open(s2dir/(band+'_aoi.tif')) as d:
  a=np.zeros(shape,'float32');reproject(d.read(1),a,src_transform=d.transform,src_crs=d.crs,dst_transform=gt,dst_crs=crs,resampling=Resampling.average);bands[band]=a
spectral_error=0.
for r in spectral.itertuples():
 g=bands['green']*r.scale+r.offset;n=bands['nir']*r.scale+r.offset;s=bands['swir16']*r.scale+r.offset
 support=saved['s2_jul12_clear']&np.logical_and.reduce([a>0 for a in bands.values()])&(g+n>0)&(g+s>0)
 ndwi=np.divide(g-n,g+n,out=np.zeros(shape),where=g+n>0);mndwi=np.divide(g-s,g+s,out=np.zeros(shape),where=g+s>0);water=support&(mndwi>0)&(ndwi>-.05)&(n<.15)
 den=area(core&support);num=area(core&water);spectral_error=max(spectral_error,abs(den-r.valid_spectral_core_km2),abs(num-r.spectral_water_core_km2));assert abs(num/den-r.spectral_water_fraction_observed)<1e-10
assert spectral_error<1e-10
item=load(s2dir/'item.json');offset=dict(item_flag=item['properties'].get('earthsearch:boa_offset_applied'),green_asset=item['assets']['green'].get('raster:bands'),nir_asset=item['assets']['nir'].get('raster:bands'),swir_asset=item['assets']['swir16'].get('raster:bands'))
nasa=load(P/'nasa/SUPPORT_AUDIT.json');browse=[]
for p in sorted((P/'nasa').glob('*.tif')):
 with rio.open(p) as d:browse.append(dict(file=p.name,shape=list(d.shape),bands=d.count,dtypes=list(d.dtypes),crs=str(d.crs)))
review=load(P/'human_review/review_manifest.json');blank=pd.read_csv(P/'human_review/blind_review_blank.csv');assert len(blank)==120 and blank.reviewer.isna().all() and blank.water_at_center.isna().all()
protected=[]
for name,rec in load(OUT/'FROZEN_REVIEW_RULES.json')['protected_artifacts'].items():
 if rec['exists']:protected.append(dict(file=name,unchanged=sha(ROOT/name)==rec['sha256']))
assert all(r['unchanged'] for r in protected)
sources=[dict(title='USGS QA_PIXEL official bit table',url='https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands',supports='Bits0..5 contamination, bit7 water, confidence code2 medium for cloud and reserved for other three pairs.'),dict(title='USGS Landsat scaling',url='https://www.usgs.gov/faqs/how-do-i-use-a-scale-factor-landsat-level-2-science-products',supports='Collection2 SR scale0.0000275 and offset-0.2.'),dict(title='Copernicus S2 processing',url='https://sentiwiki.copernicus.eu/web/s2-processing',supports='Automated scene classification and product processing/radiometric baseline; SCL is not field truth.'),dict(title='Element84 EarthSearch collection documentation',url='https://github.com/Element84/earth-search/blob/main/docs/collections/sentinel-2-l2a.md',supports='Some COGs have offsets already applied; documentation says asset scale/offset are to be read.'),dict(title='Element84 issue71',url='https://github.com/Element84/earth-search/issues/71',supports='User-reported catalog/COG offset anomalies exist; not a provider adjudication of this specific AOI scene.'),dict(title='NASA GIBS access documentation',url='https://nasa-gibs.github.io/gibs-api-docs/access-basics/',supports='WMS is visualization access; chosen output dimensions do not create native science resolution.')]
report=dict(status='SUPPORT_AND_CONSISTENCY_DIAGNOSTICS_VERIFIED_NO_EVENT_TRUTH',checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),protocol_sha256=sha(P/'PROTOCOL.md'),core_area_km2=area(core),QA_independent_recomputation_max_difference=maximum,shift_rows_independently_recomputed=len(shift_table),shift_max_difference=shift_error,dual_offset_spectral_max_difference=spectral_error,qa_results=records,native_QA_metadata=native,offset_metadata_conflict=offset,spectral_results=spectral.to_dict('records'),NASA_browse_metadata=browse,NASA_interpretation=nasa['interpretation'],human_review=dict(sites=24,blank_rows=120,completed_reviews=0,scope='Output-stratified enriched sample, unweighted accuracy and independent holdout claims unavailable.'),sources=sources,protected_artifacts=protected,required_wording_corrections=['Landsat confidence code>=2 is medium/reserved/high depending on field, not universally medium/high. This changes the label explanation, not the conservative exclusion computation.','Shift offsets are axial components40/80/120m; diagonal translations have Euclidean lengths sqrt(2) times those values. They are stress tests, not estimated geolocation corrections.','NASA fallback uses GIBS WMS RGBA browse images, not quantitative native250m science-cell aggregation proposed in the original protocol; restrict it to qualitative/data-availability evidence.'],method_conclusion='New acquisition dates and provider-QA/spectral support are reproducible follow-up evidence. Near-time zero clear support gives undefined water agreement, not zero accuracy. Later July12 observations show low agreement on a sizeable visible subset but differ by five days and do not identify July7 truth. Both fixed offset interpretations remain adverse and neither is chosen to improve agreement. The original model/mask has not changed; independent same-day flood-reference validation remains absent.')
(OUT/'Q3_METHOD_AUDIT.json').write_text(json.dumps(report,indent=2),encoding='utf8')
lines=['# Q3 independent-observation method audit','','**Support and algorithm-consistency calculations pass; event accuracy remains unmeasured.**',f'Independently decoded all five downloaded QA scenes from their original AOI GeoTIFFs, reprojected with nearest-neighbor onto the frozen grid, applied fixed QA buffers, and matched cached masks exactly. Maximum area/percentage difference: {maximum:.3g}. Recomputed all {len(shift_table)} declared translations and both July12 spectral-offset branches.','', '| Acquisition | Strict clear core km² | Provider-water core km² |','|---|---:|---:|']
for r in records:lines.append(f"| {r['id']} | {r['clear_core_km2']:.4f} | {r['water_on_clear_core_km2']:.4f} |")
lines+=['',report['method_conclusion'],'','July12 spectral water is0.0012/0.0168km² under offset0/-0.1, with observed-core denominators0.7068/0.7064km². Provider SCL water is0. These are method outputs, not independently labeled accuracy. Item-level offset-applied flag conflicts with asset offset metadata; retaining both predeclared interpretations is appropriate. Official collection documentation and catalog issue history do not definitively resolve this specific scene.','','NASA14 browse requests preserve the gray insufficient-data outcome. They do not fulfill a native250m quantitative aggregation; their useful conclusion is absence of an effective contemporaneous reference denominator. Human atlas has24 sites and120 blank dated review rows, with0 completed human labels. Output-stratified sampling is useful for review coverage, but needs weighting/separate untouched design for area accuracy claims.','','## Minor wording corrections','','\n'.join('- '+s for s in report['required_wording_corrections']),'','## Primary sources','']
for s in sources:lines.append(f"- [{s['title']}]({s['url']}): {s['supports']}")
lines+=['','All13 protected original model/mask/downstream artifacts remain byte-identical. No original paper or model file was edited by this audit.']
(OUT/'Q3_METHOD_AUDIT.md').write_text('\n'.join(lines),encoding='utf8');print(json.dumps({k:report[k] for k in ['status','QA_independent_recomputation_max_difference','shift_rows_independently_recomputed','dual_offset_spectral_max_difference']},indent=2))
