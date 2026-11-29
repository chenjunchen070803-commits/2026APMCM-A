"""Bounded retries preserve transient errors and record successful empty responses."""
from pathlib import Path
import urllib.request,urllib.error,urllib.parse,json,hashlib,time
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'catalog';op=urllib.request.build_opener(urllib.request.ProxyHandler({}));records=[]
jobs=[]
for name in ['asf_grd_near','asf_grd_wide','cmr_HLSL30','cmr_HLSS30','cmr_MCDWD_L3_NRT','cmr_MCDWD_L3_F2_NRT','cmr_VCDWD_L3_NRT']:
    p=OUT/(name+'_error.json')
    if p.exists():jobs.append((name,json.loads(p.read_text())['url']))
q=dict(platform='Sentinel-1',bbox='109.22,22.88,109.30,22.99',start='2026-07-06T00:00:00Z',end='2026-07-09T23:59:59Z',output='geojson',maxResults=250)
jobs.append(('asf_all_s1_levels_near','https://api.daac.asf.alaska.edu/services/search/param?'+urllib.parse.urlencode(q)))
for name,url in jobs:
    rec=dict(name=name,url=url,utc=datetime.now(timezone.utc).isoformat());p=OUT/(name+'_retry.json')
    try:
        with op.open(url,timeout=25) as f:b=f.read();rec['status']=f.status
        p.write_bytes(b);data=json.loads(b);items=data.get('features',data.get('feed',{}).get('entry',[]));rec.update(count=len(items),bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),pagination_links=data.get('links',[]))
    except urllib.error.HTTPError as e:
        b=e.read();(OUT/(name+'_retry_error_body.txt')).write_bytes(b);rec.update(status=e.code,error=str(e),error_body=b[:1000].decode(errors='replace'))
    except Exception as e:rec.update(error=str(e))
    records.append(rec);print(name,rec.get('status'),rec.get('count'),flush=True)
(OUT/'retry_manifest.json').write_text(json.dumps(records,indent=2))
