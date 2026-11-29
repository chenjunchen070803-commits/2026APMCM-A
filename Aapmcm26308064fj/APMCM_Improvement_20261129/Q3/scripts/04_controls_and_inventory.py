"""Retrospective fixed-support diagnostics and supplied-vector provenance inventory."""
from pathlib import Path
import json,zipfile,hashlib
import numpy as np,pandas as pd,rasterio as rio,fiona
from scipy.ndimage import binary_erosion,shift
from rasterio.features import geometry_mask
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1];OUT=ROOT/'results'
corepath=BASE/'APMCM_Q3_Official/results/final/primary_core.tif'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
original=sha(corepath)
with rio.open(corepath) as d:core=d.read(1)>0;gt=d.transform;shape=d.shape
new=np.load(OUT/'new_qa_arrays.npz');old=np.load(BASE/'shared_external/sentinel2/near_event_evidence.npz')
roi=new['roi'];persist=new['persistent'];controls=dict(core=core,persistent_candidate=persist)
reservoir=BASE/'APMCM_Q4_Official/data/vectors/六蓝水库_utm49.geojson'
with fiona.open(reservoir) as v:
    assert '32649' in str(v.crs)
    inside=geometry_mask([f['geometry'] for f in v],out_shape=shape,transform=gt,invert=True)
controls['historical_reservoir_60m_interior']=binary_erosion(inside,iterations=3)&roi
dates={'Jul01_L8':(new['landsat_jul01_clear'],new['landsat_jul01_water']),
       'Jul03_S2':(old['july03_clear'].astype(bool),old['july03_water'].astype(bool)),
       'Jul08_S2':(new['s2_jul08_clear'],new['s2_jul08_water']),
       'Jul09_L9':(new['landsat_jul09_clear'],new['landsat_jul09_water']),
       'Jul13_S2':(old['july13_clear'].astype(bool),old['july13_water'].astype(bool))}
for day in ['10','12']:
    dates['Jul'+day+'_S2']=(new['s2_jul'+day+'_clear'],new['s2_jul'+day+'_water'])
area=lambda x:round(float(x.sum()*.0004),8)
rows=[]
for day,(c,w) in dates.items():
    for name,m in controls.items():
        cm=m&c;num=area(m&c&w);den=area(cm)
        rows.append(dict(date=day,control=name,control_km2=area(m),clear_control_km2=den,provider_water_km2=num,water_fraction_observed=num/den if den else None,clear_fraction=den/area(m) if m.any() else None))
pd.DataFrame(rows).to_csv(OUT/'fixed_controls.csv',index=False)
paired=[]
for first,last in [('Jul01_L8','Jul13_S2'),('Jul03_S2','Jul13_S2')]:
    c0,w0=dates[first];c1,w1=dates[last];common=c0&c1&roi
    for name,m in controls.items():
        s=common&m;den=area(s)
        paired.append(dict(before=first,after=last,control=name,common_clear_km2=den,before_water_km2=area(s&w0),after_water_km2=area(s&w1),dry_to_water_km2=area(s&~w0&w1),water_to_dry_km2=area(s&w0&~w1),both_water_km2=area(s&w0&w1),claim='Temporal provider-class agreement on common support; dates/sensors differ; not flood truth'))
pd.DataFrame(paired).to_csv(OUT/'common_clear_transitions.csv',index=False)
sens=[]
offsets=[(0,0)]+[(dy*r,dx*r) for r in [2,4,6] for dy,dx in [(0,1),(0,-1),(1,0),(-1,0),(1,1),(1,-1),(-1,1),(-1,-1)]]
for day,(c,w) in dates.items():
    for dy,dx in offsets:
        cs=shift(c.astype('uint8'),(dy,dx),order=0,mode='constant',cval=0)>0;ws=shift(w.astype('uint8'),(dy,dx),order=0,mode='constant',cval=0)>0
        den=area(core&cs);num=area(core&cs&ws)
        sens.append(dict(date=day,dy_m=dy*20,dx_m=dx*20,clear_core_km2=den,provider_water_core_km2=num,water_fraction_observed=num/den if den else None))
pd.DataFrame(sens).to_csv(OUT/'fixed_shift_diagnostics.csv',index=False)
archives=[]
src=BASE/'APMCM_A/data/hengzhou/source_recheck_20261127'
for p in sorted(src.glob('*.zip')):
    with zipfile.ZipFile(p) as z:
        names=[i.filename for i in z.infolist() if not i.is_dir()]
    archives.append(dict(path=str(p),size=p.stat().st_size,members=names))
vectors=[]
for p in sorted((BASE/'APMCM_Q4_Official/data').rglob('*')):
    if p.suffix.lower() not in ['.shp','.geojson']:continue
    try:
        with fiona.open(p) as v:
            first=next(iter(v),None)
            vectors.append(dict(path=str(p),count=len(v),crs=str(v.crs),schema=v.schema,example_properties=dict(first['properties']) if first else {}))
    except Exception as e:vectors.append(dict(path=str(p),error=str(e)))
audit=dict(archives=archives,vectors=vectors,conclusion='Inspected archive members and vector schemas contain reservoir locations, administrative/census layers, roads/rivers, DEM and land-use sources. No independently dated Hengzhou event flood-reference layer was identified within these inspected sources. This is a bounded inventory finding, not proof that no external labels exist. Reservoir/persistent controls are candidate controls, not flood ground truth.',core_sha256=original,core_unchanged=sha(corepath)==original)
assert audit['core_unchanged']
(OUT/'local_label_inventory.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf8')
print(pd.DataFrame(rows).to_string(index=False));print('CONTROLS_AND_INVENTORY_COMPLETE',len(archives),'archives',len(vectors),'vectors')
