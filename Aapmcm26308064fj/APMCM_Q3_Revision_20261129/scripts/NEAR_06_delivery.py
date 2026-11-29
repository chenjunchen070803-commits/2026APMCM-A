"""Aggregate evidence states, verify immutable baseline, and export MATLAB table data."""
from pathlib import Path
import json,hashlib
from datetime import datetime,timezone
import numpy as np,pandas as pd,rasterio as rio
from scipy.io import savemat
R=Path(__file__).resolve().parents[1];BASE=R.parent;OUT=R/'near_event';OLD=BASE/'APMCM_Improvement_20261129/Q3';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
tables=[pd.read_csv(OUT/'optical_support_by_mask.csv'),pd.read_csv(OUT/'sar_support_by_mask.csv')];allrows=pd.concat(tables,ignore_index=True)
allrows['evidence_status']='retrospective algorithmic diagnostic; not local labels'
allrows.loc[allrows.indicator.str.contains('double_offset|asset_offset'),'evidence_status']='historical double-subtracted legacy encoding; excluded by same-date C1/XML source audit'
allrows.loc[allrows.indicator.str.contains('C1_XML'),'evidence_status']='source-supported C1/XML reflectance transformation; retrospective spectral diagnostic'
allrows.to_csv(OUT/'all_indicator_support.csv',index=False)
summ=[]
olditems=json.loads((OLD/'catalog/earthsearch_sentinel-2-l2a.json').read_text())['features']+json.loads((OLD/'catalog/pc_landsat-c2-l2.json').read_text())['features']
for name,g in allrows.groupby('indicator',sort=False):
    row=dict(indicator=name,date=g.iloc[0]['date'],delta_calendar_days_from_jul07=int(g.iloc[0]['delta_calendar_days_from_jul07']),role=g.iloc[0]['role'],evidence_status=g.iloc[0]['evidence_status'],native_pixel_spacing_m=g.iloc[0]['native_pixel_spacing_m'])
    dt=[i['properties']['datetime'] for i in olditems if i['properties']['datetime'].startswith(row['date'])]
    if 'datetime' in g and pd.notna(g.iloc[0].get('datetime')):row['acquisition_utc']=g.iloc[0]['datetime']
    else:row['acquisition_utc']=';'.join(sorted(set(dt)))
    for key,tag in [('common','aoi'),('new_raw_central','raw'),('local','local'),('core','core')]:
        z=g[g.original_mask==key].iloc[0]
        for f in ['visible_km2','water_support_km2','observed_nonwater_km2','unknown_km2','water_fraction_visible']:row[tag+'_'+f]=z[f]
    summ.append(row)
e=pd.DataFrame(summ);e.to_csv(OUT/'final_evidence_status.csv',index=False)
mat={k:e[k].to_numpy(dtype=object) if e[k].dtype=='object' else e[k].to_numpy() for k in e.columns};savemat(OUT/'final_evidence_status.mat',mat,do_compression=True)
# Explicitly matched-support transition and replacement tables; no mixed full/partial denominator.
for o,s,name in [('january_near_common_support.csv','sar_january_near_common_support.csv','all_january_near_common_support.csv'),('candidate_seasonal_partition.csv','sar_candidate_seasonal_partition.csv','all_candidate_seasonal_partition.csv'),('replacement_baseline_scenarios.csv','sar_replacement_baseline_scenarios.csv','all_replacement_baseline_scenarios.csv')]:pd.concat([pd.read_csv(OUT/o),pd.read_csv(OUT/s)],ignore_index=True).to_csv(OUT/name,index=False)
f=json.loads((OUT/'freeze.json').read_text());canonical=R/'baseline/canonical_masks.npz';assert sha(canonical)==f['canonical_masks_sha256']
source=BASE/'APMCM_Q3_Official/results/final/primary_core.tif';expected='0a6576adad473012c425de088141a93c74848828a880b5df439b4f256828b4ad';assert sha(source)==expected
C=np.load(canonical);baseline=json.loads((R/'baseline/BASELINE.json').read_text());areas={k:float(C[k].sum()*.0004) for k in C.files};assert all(abs(areas[k]-baseline['area_km2'][k])<1e-10 for k in C.files)
params=dict(optical='SCL4/5/6 +40m axial buffer;Landsat QA conservative;fixed MNDWI>0 NDWI>-.05 NIR<.15,source-valid positive denominators',sar='Official RTC linear gamma0 ->10log10; exploratory2GMM lowposterior>=.9; fixedVV<=-17dB / jointVH<=-24dB analyst heuristics; separately slope<=5degree scenario',roles='All observations in this retrospective revision are diagnostics. Reference acquisition independence is distinct from local truth and blind assessment.',unit_scope='SAR visible means positive finite numerical RTC support, not proven freedom from shadow/layover/geolocation error; optical visible means fixed QA/numeric support.',unknown='Outside each indicator support remains unknown; NaN/blank fraction when support0; binary derived rasters require companionvalid.',replacement='Only fixed July7P minus nearW on exactly common effective support; no rerun of Q2 model/local screening or population/planning update')
records=[]
for p in sorted(OUT.rglob('*')):
    if not p.is_file() or 'runtime' in p.parts or '__pycache__' in p.parts or p.name=='delivery_manifest.json':continue
    records.append(dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p)))
for p in sorted((R/'scripts').glob('NEAR_*.py')):records.append(dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=sha(p)))
audit=dict(created_utc=datetime.now(timezone.utc).isoformat(),canonical_unchanged=True,official_core_unchanged=True,canonical_areas_km2=areas,protocol_sha256=sha(OUT/'PROTOCOL.md'),sar_addendum_sha256=sha(OUT/'SAR_GMM_ADDENDUM.md'),support_rows=len(allrows),indicator_count=len(e),parameters=params,files=records)
(OUT/'delivery_manifest.json').write_text(json.dumps(audit,indent=2));print('NEAR_DELIVERY_CHECK_PASSED',len(e),'indicators',len(allrows),'mask-support rows, nine areas unchanged')
