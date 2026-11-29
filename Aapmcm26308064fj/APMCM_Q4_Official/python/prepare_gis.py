"""Prepare source-backed GIS layers without fabricating population or facilities."""
from pathlib import Path
import csv,json,hashlib,zipfile
import numpy as np
import shapefile
import rasterio
from pyproj import CRS,Transformer
from shapely.geometry import shape,mapping,box
from shapely.ops import transform

ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT.parent/'APMCM_A/data/hengzhou/source_recheck_20261127'
OUT=ROOT/'data/source';OUT.mkdir(parents=True,exist_ok=True)
RES=ROOT/'results';RES.mkdir(exist_ok=True)
FILES=['六蓝水库位置.zip','横州市（横县）第七次人口普查数据.zip','基础地理数据.zip','河网数据.zip','土地利用（2025年10m）.zip','DEM90m数据.zip']
manifest=[]
for f in FILES:
 p=SRC/f;dest=OUT/p.stem;dest.mkdir(exist_ok=True)
 with zipfile.ZipFile(p) as z:
  for e in z.infolist():
   if e.is_dir():continue
   n=e.filename
   if not e.flag_bits&0x800:
    try:n=n.encode('cp437').decode('gb18030')
    except (UnicodeError,LookupError):pass
   name=Path(n.replace('\\','/')).name
   assert name not in ('','.','..')
   target=dest/name
   assert target.resolve().is_relative_to(dest.resolve())
   data=z.read(e);target.write_bytes(data)
 manifest.append(dict(file=f,source=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),original_source='NCDC Hengzhou event 98e37958-f93c-457b-894b-8e042b731d38',download_date='2026-11-27'))
(RES/'source_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
inventory=[];vectors=ROOT/'data/vectors';vectors.mkdir(exist_ok=True)
to4326=Transformer.from_crs(32649,4326,always_xy=True).transform
for f in OUT.rglob('*.shp'):
 crs=CRS.from_wkt(f.with_suffix('.prj').read_text(encoding='utf8'))
 tf=Transformer.from_crs(crs,32649,always_xy=True).transform
 try:reader=shapefile.Reader(str(f),encoding='utf8')
 except UnicodeError:reader=shapefile.Reader(str(f),encoding='gb18030')
 fields=[x[0] for x in reader.fields[1:]];features=[];samples=[]
 for record in reader.iterShapeRecords():
  props=dict(zip(fields,list(record.record)))
  geom=transform(tf,shape(record.shape.__geo_interface__))
  features.append(dict(type='Feature',geometry=mapping(geom),properties=props))
  if len(samples)<3:samples.append(props)
 target=vectors/(f.stem+'_utm49.geojson')
 target.write_text(json.dumps(dict(type='FeatureCollection',name=f.stem,crs={'type':'name','properties':{'name':'EPSG:32649'}},features=features),ensure_ascii=False),encoding='utf8')
 inventory.append(dict(kind='vector',path=str(f.relative_to(ROOT)),export=str(target.relative_to(ROOT)),features=len(reader),fields=fields,sample_properties=samples,crs=crs.to_string(),bbox=list(reader.bbox)))
for f in OUT.rglob('*'):
 if f.suffix.lower() not in ('.tif','.img'):continue
 with rasterio.open(f) as ds:
  a=ds.read(1,masked=True);values,counts=np.unique(a.compressed(),return_counts=True)
  inventory.append(dict(kind='raster',path=str(f.relative_to(ROOT)),shape=[ds.height,ds.width],bands=ds.count,dtype=ds.dtypes,crs=str(ds.crs),bounds=list(ds.bounds),pixel_size=list(ds.res),nodata=ds.nodata,min=float(a.min()),max=float(a.max()),value_counts={str(v):int(c) for v,c in zip(values,counts)} if len(values)<100 else 'continuous'))
aoi=box(109.22,22.88,109.30,22.99)
props=dict(name='Downstream planning AOI',source='DGUT task planning box; analysis choice, not flood boundary',geometry_role='study support')
for crs,geom,name in [('EPSG:4326',aoi,'study_aoi_wgs84.geojson'),('EPSG:32649',transform(Transformer.from_crs(4326,32649,always_xy=True).transform,aoi),'study_aoi_utm49.geojson')]:
 (ROOT/'data'/name).write_text(json.dumps(dict(type='FeatureCollection',crs={'type':'name','properties':{'name':crs}},features=[dict(type='Feature',geometry=mapping(geom),properties=props)]),ensure_ascii=False),encoding='utf8')
(RES/'gis_inventory.json').write_text(json.dumps(inventory,ensure_ascii=False,indent=2,default=str),encoding='utf8')
print(json.dumps(inventory,ensure_ascii=False,indent=2,default=str))
