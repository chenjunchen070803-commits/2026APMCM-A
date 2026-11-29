"""AOI-only new imagery for fixed spectral audit and blinded dated image review."""
from pathlib import Path
import importlib.util,json
from concurrent.futures import ThreadPoolExecutor,as_completed
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('crop_fetch',ROOT/'scripts/02_fetch_candidate_qa.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
s2=json.loads((ROOT/'downloads/S2A_49QCF_20260712_0_L2A/item.json').read_text())
l8=json.loads((ROOT/'downloads/LC08_L2SP_125044_20260701_02_T2/item.json').read_text())
jobs=[(s2,b,False) for b in ['blue','green','red','nir','swir16']]+[(l8,b,True) for b in ['blue','green','red']]
records=[]
with ThreadPoolExecutor(max_workers=4) as ex:
    for f in as_completed([ex.submit(m.fetch,j) for j in jobs]):
        r=f.result();records.append(r);print(r['id'],r['band'],r['status'],r.get('error',''),flush=True)
(ROOT/'spectral_download_manifest.json').write_text(json.dumps(records,indent=2))
