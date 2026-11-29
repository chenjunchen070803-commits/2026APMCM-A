"""Public-catalog searches only. No inherited proxy, credentials, or scene tuning."""
from pathlib import Path
from datetime import datetime,timezone
from concurrent.futures import ThreadPoolExecutor,as_completed
import urllib.request,urllib.parse,json,hashlib,time,csv

ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1]
OUT=ROOT/'catalog';OUT.mkdir(parents=True,exist_ok=True)
BBOX=[109.22,22.88,109.30,22.99]
NEAR='2026-07-06T00:00:00Z/2026-07-09T23:59:59Z';WIDE='2026-06-15T00:00:00Z/2026-07-14T23:59:59Z'
PROTOCOL=ROOT/'PROTOCOL.md'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
frozen=BASE/'APMCM_Q3_Official/results/final/primary_core.tif'
initial_core=digest(frozen)
records=[]

def call(name,url,payload=None):
    path=OUT/(name+'.json');start=time.monotonic();rec=dict(name=name,url=url,method='POST' if payload else 'GET',query=payload,utc=datetime.now(timezone.utc).isoformat())
    if path.exists():
        try:
            cached=json.loads(path.read_text());rec.update(status='cached',seconds=0,bytes=path.stat().st_size,sha256=digest(path));return name,cached,rec
        except Exception:pass
    req=urllib.request.Request(url,data=json.dumps(payload).encode() if payload else None,headers={'User-Agent':'APMCM-independent-observation-audit/1.0','Content-Type':'application/json'})
    op=urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        with op.open(req,timeout=25) as f:
            body=f.read();rec.update(status=f.status,headers={k:v for k,v in f.headers.items() if k.lower() in ['content-type','content-length','cmr-hits']},bytes=len(body))
        data=json.loads(body);path.write_text(json.dumps(data,indent=2),encoding='utf8');rec['sha256']=digest(path)
    except Exception as e:
        rec.update(status=getattr(e,'code',type(e).__name__),error=str(e));data=None
        (OUT/(name+'_error.json')).write_text(json.dumps(rec,indent=2))
    rec['seconds']=round(time.monotonic()-start,3)
    return name,data,rec

jobs=[('earthsearch_collections','https://earth-search.aws.element84.com/v1/collections',None),('pc_collections','https://planetarycomputer.microsoft.com/api/stac/v1/collections',None)]
for tag,window in [('near',NEAR),('wide',WIDE)]:
    start,end=window.split('/');q={'processingLevel':'GRD_HD','bbox':','.join(map(str,BBOX)),'start':start,'end':end,'output':'geojson','maxResults':250}
    jobs.append(('asf_grd_'+tag,'https://api.daac.asf.alaska.edu/services/search/param?'+urllib.parse.urlencode(q),None))
responses={}
with ThreadPoolExecutor(max_workers=4) as ex:
    for fut in as_completed([ex.submit(call,*j) for j in jobs]):
        name,data,rec=fut.result();responses[name]=data;records.append(rec);print(name,rec['status'],rec.get('bytes',0),flush=True)

jobs=[]
for prefix,endpoint,wanted in [('earthsearch','https://earth-search.aws.element84.com/v1',['sentinel-1-grd','sentinel-2-l2a','sentinel-2-c1-l2a','landsat-c2-l2']),('pc','https://planetarycomputer.microsoft.com/api/stac/v1',['sentinel-1-rtc','sentinel-2-l2a','landsat-c2-l2','hls2-l30','hls2-s30'])]:
    c=responses.get(prefix+'_collections') or {};available={r['id'] for r in c.get('collections',[])}
    for collection in wanted:
        if collection not in available:
            records.append(dict(name=prefix+'_'+collection,status='collection_not_listed',url=endpoint+'/collections',not_absence_of_acquisitions=True));continue
        jobs.append((prefix+'_'+collection,endpoint+'/search',dict(collections=[collection],bbox=BBOX,datetime=WIDE,limit=200)))
for product in ['HLSL30','HLSS30','MCDWD_L3_NRT','MCDWD_L3_F2_NRT','VCDWD_L3_NRT']:
    q={'short_name':product,'bounding_box':','.join(map(str,BBOX)),'temporal':NEAR.replace('/',','),'page_size':200,'sort_key':'start_date'}
    jobs.append(('cmr_'+product,'https://cmr.earthdata.nasa.gov/search/granules.json?'+urllib.parse.urlencode(q),None))
with ThreadPoolExecutor(max_workers=5) as ex:
    for fut in as_completed([ex.submit(call,*j) for j in jobs]):
        name,data,rec=fut.result();responses[name]=data;records.append(rec);n=len((data or {}).get('features',(data or {}).get('feed',{}).get('entry',[])));print(name,rec['status'],'items',n,flush=True)

items=[]
for name,data in responses.items():
    if not data or name.endswith('collections'):continue
    for i in data.get('features',[]):
        p=i.get('properties',{});dt=p.get('datetime',p.get('startTime',p.get('start','')))
        near=bool(dt and '2026-07-06'<=dt[:10]<='2026-07-09')
        items.append(dict(catalog=name,id=i.get('id',p.get('fileID',p.get('sceneName',''))),datetime=dt,near_jul06_09=near,cloud=p.get('eo:cloud_cover',''),platform=p.get('platform',''),orbit=p.get('sat:relative_orbit',p.get('pathNumber','')),orbit_state=p.get('sat:orbit_state',p.get('flightDirection','')),assets=len(i.get('assets',{})),next_link=any(l.get('rel')=='next' for l in data.get('links',[]))))
    for i in data.get('feed',{}).get('entry',[]):
        items.append(dict(catalog=name,id=i.get('title',i.get('id')),datetime=i.get('time_start',''),near_jul06_09=True,cloud=i.get('cloud_cover',''),platform='',orbit='',orbit_state='',assets=len(i.get('links',[])),next_link=False))
with (OUT/'items.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.DictWriter(f,fieldnames=['catalog','id','datetime','near_jul06_09','cloud','platform','orbit','orbit_state','assets','next_link']);w.writeheader();w.writerows(items)
assert digest(frozen)==initial_core
audit=dict(created_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=digest(PROTOCOL),frozen_core_sha256=initial_core,core_unchanged=True,bbox=BBOX,near_window=NEAR,wide_window=WIDE,requests=records,item_rows=len(items),near_rows=sum(i['near_jul06_09'] for i in items),note='Errors/missing collections are not zero-observation claims. Catalog geometries are not pixel-valid coverage. Inspect raw entries and pagination before final absence conclusions.')
(OUT/'availability_audit.json').write_text(json.dumps(audit,indent=2,ensure_ascii=False),encoding='utf8')
print('CATALOG_COMPLETE',len(items),'rows',audit['near_rows'],'near',flush=True)
