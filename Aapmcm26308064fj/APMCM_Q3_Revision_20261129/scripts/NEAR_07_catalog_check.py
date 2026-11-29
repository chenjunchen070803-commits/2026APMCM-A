"""Bounded post-event S1 availability check; zero results is catalog-specific."""
from pathlib import Path
import requests,json,datetime
from concurrent.futures import ThreadPoolExecutor
H=Path(__file__).resolve().parents[1]/'near_event/metadata'
QUERIES=[('PC_RTC','https://planetarycomputer.microsoft.com/api/stac/v1/search','sentinel-1-rtc'),
         ('Element84_GRD','https://earth-search.aws.element84.com/v1/search','sentinel-1-grd')]
def fetch(q):
    name,url,col=q;s=requests.Session();s.trust_env=False
    p={'collections':col,'bbox':'109.22,22.88,109.30,22.99','datetime':'2026-07-05T00:00:00Z/2026-07-14T23:59:59Z','limit':100}
    t=datetime.datetime.now(datetime.timezone.utc).isoformat()
    try:
        r=s.get(url,params=p,timeout=25);raw=r.json()
        (H/(name+'_post_event_search_response.json')).write_text(json.dumps(raw,indent=2),encoding='utf8')
        return dict(name=name,url=r.url,query=p,requested_utc=t,status=r.status_code,count=len(raw.get('features',[])),items=[f.get('id') for f in raw.get('features',[])],next_links=[x for x in raw.get('links',[]) if x.get('rel')=='next'])
    except Exception as e:return dict(name=name,query=p,requested_utc=t,error=str(e))
def main():
    H.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=2) as executor:rows=list(executor.map(fetch,QUERIES))
    (H/'post_event_sar_availability_20261129.json').write_text(json.dumps(rows,indent=2),encoding='utf8')
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
