"""Real geographic assessment support and mass-conserving WorldPop allocation."""
from pathlib import Path
import json,math,time,hashlib
import numpy as np,pandas as pd
import rasterio
from rasterio import features
from rasterio.windows import from_bounds,Window
from pyproj import Transformer
from shapely.geometry import shape,box,mapping
from shapely.ops import transform,unary_union
import shapely
from scipy.io import savemat

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
GEO=ROOT.parent/'APMCM_Q3_Official/results/geography'
def write_tif(name,a,profile,nodata=-9999):
 p=profile.copy();p.update(driver='GTiff',count=1,dtype=str(a.dtype),nodata=nodata,compress='deflate');
 with rasterio.open(OUT/name,'w',**p) as d:d.write(a,1)
def run():
 t0=time.perf_counter()
 with rasterio.open(GEO/'roi_valid.tif') as d:
  roi=d.read(1)>0;tf=d.transform;crs=d.crs;profile=d.profile;H,W=roi.shape;bounds=d.bounds
 assert crs.to_epsg()==32649 and tf.a>0 and tf.e<0
 pixel_area=abs(tf.a*tf.e);target_domain=unary_union([shape(g) for g,v in features.shapes(roi.astype('uint8'),mask=roi,transform=tf) if v==1])
 wp=ROOT.parent/'shared_external/worldpop/worldpop_2025_hengzhou_100m.tif'
 pop=np.zeros((H,W),dtype='float64');covered=np.zeros_like(pop);expected=0.;source_mass=0.;used=0
 forward=Transformer.from_crs(4326,crs,always_xy=True).transform;inverse=Transformer.from_crs(crs,4326,always_xy=True).transform
 ll=transform(inverse,target_domain).bounds
 with rasterio.open(wp) as src:
  assert src.count==1 and src.crs.to_epsg()==4326 and src.nodata==-99999
  win=from_bounds(*ll,src.transform);r0=max(0,math.floor(win.row_off)-2);r1=min(src.height,math.ceil(win.row_off+win.height)+2);c0=max(0,math.floor(win.col_off)-2);c1=min(src.width,math.ceil(win.col_off+win.width)+2)
  arr=src.read(1,window=Window(c0,r0,c1-c0,r1-r0),masked=True)
  for rr in range(arr.shape[0]):
   for cc in range(arr.shape[1]):
    if np.ma.is_masked(arr[rr,cc]) or arr[rr,cc]<0:continue
    left,top=src.transform*(cc+c0,rr+r0);right,bottom=src.transform*(cc+c0+1,rr+r0+1)
    poly=transform(forward,box(left,bottom,right,top));inter=poly.intersection(target_domain)
    if inter.is_empty:continue
    value=float(arr[rr,cc]);used+=1;source_mass+=value;expected+=value*inter.area/poly.area
    bx=poly.bounds;xs=max(0,math.floor((bx[0]-tf.c)/tf.a));xe=min(W,math.ceil((bx[2]-tf.c)/tf.a));ys=max(0,math.floor((tf.f-bx[3])/-tf.e));ye=min(H,math.ceil((tf.f-bx[1])/-tf.e))
    y,x=np.mgrid[ys:ye,xs:xe];lefts=tf.c+x.ravel()*tf.a;tops=tf.f+y.ravel()*tf.e
    areas=shapely.area(shapely.intersection(shapely.box(lefts,tops+tf.e,lefts+tf.a,tops),poly)).reshape(y.shape);areas*=roi[ys:ye,xs:xe]
    pop[ys:ye,xs:xe]+=value*areas/poly.area;covered[ys:ye,xs:xe]+=areas
 audit=dict(source=str(wp),source_year=2025,source_units='modeled persons per native 100m grid cell',target_units='persons per 20m cell allocated by exact projected overlap fractions',source_cells_intersecting=used,intersecting_source_full_count=source_mass,expected_clipped_population=expected,allocated_population=float(pop.sum()),absolute_conservation_residual=abs(pop.sum()-expected),roi_area_km2=roi.sum()*pixel_area/1e6,coverage_fraction_min=float((covered[roi]/pixel_area).min()),coverage_fraction_mean=float((covered[roi]/pixel_area).mean()),normalization_to_2020_census=False)
 assert abs(pop.sum()-expected)<max(1e-6,expected*1e-9),audit
 write_tif('population_people.tif',pop.astype('float64'),profile,nodata=-9999)
 write_tif('population_support_fraction.tif',(covered/pixel_area).astype('float32'),profile,nodata=-9999)
 # Fixed 1km global UTM grid; reporting supports are clipped to actual study pixels.
 y,x=np.mgrid[:H,:W];xc=tf.c+(x+.5)*tf.a;yc=tf.f+(y+.5)*tf.e;gx=np.floor(xc/1000).astype(int);gy=np.floor(yc/1000).astype(int);keys=sorted(set(zip(gx[roi],gy[roi])),key=lambda z:(-z[1],z[0]));ids=np.zeros_like(gx);records=[]
 with rasterio.open(GEO/'dem_m.tif') as d:dem=d.read(1)
 with rasterio.open(GEO/'slope_deg.tif') as d:slope=d.read(1)
 with rasterio.open(GEO/'lulc_2025_code.tif') as d:lulc=d.read(1)
 for i,(a,b) in enumerate(keys,1):
  m=roi&(gx==a)&(gy==b);ids[m]=i;records.append(dict(unit=i,grid_x=a,grid_y=b,x_center=a*1000+500,y_center=b*1000+500,pixels=int(m.sum()),area_km2=m.sum()*pixel_area/1e6,population=float(pop[m].sum()),built_km2=np.sum(m&(lulc==7))*pixel_area/1e6,crop_km2=np.sum(m&(lulc==5))*pixel_area/1e6,dem_median=float(np.nanmedian(dem[m])),slope_median=float(np.nanmedian(slope[m]))))
 units=pd.DataFrame(records);units.to_csv(OUT/'units_static.csv',index=False);write_tif('assessment_unit_id.tif',ids.astype('int16'),profile,nodata=0)
 roadrows=[];n=0
 for file in (ROOT/'data/vectors').glob('*.geojson'):
  if not any(c in file.stem for c in ('县道','省道','国道','高速')):continue
  for f in json.loads(file.read_text('utf8'))['features']:
   g=shape(f['geometry']).intersection(target_domain)
   if g.is_empty:continue
   lines=list(g.geoms) if g.geom_type=='MultiLineString' else [g]
   for line in lines:
    if line.geom_type!='LineString' or line.length==0:continue
    n+=1;nseg=max(1,math.ceil(line.length/10));length=line.length/nseg
    for k in range(nseg):
     p=line.interpolate((k+.5)/nseg,normalized=True);col=int(math.floor((p.x-tf.c)/tf.a));row=int(math.floor((tf.f-p.y)/-tf.e))
     if 0<=row<H and 0<=col<W and roi[row,col]:roadrows.append(dict(road=n,road_class=file.stem.split('_')[0],name=f['properties'].get('NAME',''),x=p.x,y=p.y,row=row,col=col,unit=int(ids[row,col]),length_m=length))
 roads=pd.DataFrame(roadrows);roads.to_csv(OUT/'road_samples.csv',index=False)
 pois=[];poi_source=ROOT.parent/'shared_external/osm/facilities_20260707.geojson'
 for f in json.loads(poi_source.read_text('utf8'))['features']:
  g=transform(forward,shape(f['geometry']))
  if not target_domain.covers(g):continue
  c=int((g.x-tf.c)/tf.a);r=int((tf.f-g.y)/-tf.e);pois.append(dict(**f['properties'],x=g.x,y=g.y,row=r,col=c,unit=int(ids[r,c])))
 pd.DataFrame(pois).to_csv(OUT/'facilities_in_aoi.csv',index=False)
 audit.update(assessment_units=len(units),road_features=n,road_length_km=float(roads.length_m.sum()/1000),facility_records=len(pois),elapsed_seconds=time.perf_counter()-t0)
 (OUT/'population_conservation.json').write_text(json.dumps(audit,indent=2),encoding='utf8')
 savemat(OUT/'static_maps.mat',dict(population=pop,population_support=covered/pixel_area,unit_id=ids,roi=roi,dem=dem,slope=slope,lulc=lulc,x=tf.c+(np.arange(W)+.5)*tf.a,y=tf.f+(np.arange(H)+.5)*tf.e))
 print(json.dumps(audit,indent=2))
if __name__=='__main__':run()
