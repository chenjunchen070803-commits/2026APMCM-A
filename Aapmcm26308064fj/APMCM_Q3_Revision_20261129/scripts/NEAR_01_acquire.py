"""Bounded AOI acquisition and explicit reuse; no scene-wide GRD downloads."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'near_event/runtime'))
import json,hashlib,urllib.request
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor,as_completed
import NEAR_FETCH_UTIL as m
R=Path(__file__).resolve().parents[1];OUT=R/'near_event';BASE=R.parent;OLD=BASE/'APMCM_Improvement_20261129/Q3';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
protocol=OUT/'PROTOCOL.md';core=R/'baseline/canonical_masks.npz'
freeze=dict(utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=sha(protocol),canonical_masks_sha256=sha(core))
p=OUT/'freeze.json'
if not p.exists():p.write_text(json.dumps(freeze,indent=2))
initial=sha(core)
l8=json.loads((OLD/'downloads/LC08_L2SP_125044_20260701_02_T2/item.json').read_text())
rtc=json.loads((OLD/'catalog/pc_sentinel-1-rtc.json').read_text())['features'];rtc=[i for i in rtc if any(s in i['id'] for s in ['20260704','20260627'])]
jobs=[(l8,b,True) for b in ['nir08','swir16','qa_radsat']]
jobs += [(i,b,True) for i in rtc for b in ['vv','vh']]
records=[]
with ThreadPoolExecutor(max_workers=3) as ex:
 for f in as_completed([ex.submit(m.fetch,j) for j in jobs]):
    rec=f.result();records.append(rec);print(rec['id'],rec['band'],rec['status'],rec.get('error',''),flush=True)
reused=[]
for folder,bands in [(OLD/'downloads/LC08_L2SP_125044_20260701_02_T2',['green','qa_pixel']),(BASE/'shared_external/sentinel2/S2C_49QCF_20260703_0_L2A',['green','nir','swir16','scl'])]:
 for band in bands:
    p=folder/(band+'_aoi.tif');assert p.exists();reused.append(dict(path=str(p),band=band,sha256=sha(p),bytes=p.stat().st_size,status='reused existing AOI, already inspected'))
records.extend(reused)
collection=json.loads((OLD/'catalog/pc_collections.json').read_text());c=next(c for c in collection['collections'] if c['id']=='sentinel-1-rtc')
(OUT/'rtc_collection.json').write_text(json.dumps(c,indent=2))
for i in rtc:(OUT/(i['id']+'_item.json')).write_text(json.dumps(i,indent=2))
mp=OUT/'acquisition_manifest.json'
if mp.exists():
    previous=json.loads(mp.read_text());(OUT/'acquisition_manifest_initial_failures.json').write_text(json.dumps(previous,indent=2)) if not (OUT/'acquisition_manifest_initial_failures.json').exists() else None
mp.write_text(json.dumps(dict(freeze=freeze,records=records,rtc_expected_units='terrain-corrected calibrated gamma naught intensity per collection; thresholding only if accessed and representation verified',grd='EarthSearch source is requester-pays uint16 GRD; raw DN not calibrated dB; no full-scene download attempted',core_unchanged=sha(core)==initial),indent=2))
assert sha(core)==initial
print('NEAR_ACQUISITION_COMPLETE')
