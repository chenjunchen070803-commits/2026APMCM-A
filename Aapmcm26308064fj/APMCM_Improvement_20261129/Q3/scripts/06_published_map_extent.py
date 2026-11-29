"""Printed-panel extent only; no screenshot label extraction or accuracy statistic."""
from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd,rasterio as rio
from pyproj import Transformer,Geod
from scipy.io import savemat
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parents[1];OUT=ROOT/'results'
cp=BASE/'APMCM_Q3_Official/results/final/primary_core.tif';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();initial=sha(cp)
with rio.open(cp) as d:core=d.read(1)>0;gt=d.transform;shape=d.shape
with rio.open(BASE/'APMCM_Q3_Official/results/geography/roi_valid.tif') as d:roi=d.read(1)>0
y,x=np.indices(shape);xx=gt.c+(x+.5)*20;yy=gt.f-(y+.5)*20
to_ll=Transformer.from_crs(32649,4326,always_xy=True);to_xy=Transformer.from_crs(4326,32649,always_xy=True)
lon,lat=to_ll.transform(xx,yy);geod=Geod(ellps='WGS84')
defs=[dict(id='g003',date='2026-07-06',frame=[63,1780,78,1372],anchor=[426,666,109.25,22+55/60],sx=(5/60)/883,sy=None,bar_pixels=206,bar_m=2000),dict(id='g004',date='2026-07-06 SAR / 2026-07-12 optical',frame=[100,1875,92,1857],anchor=[615,410,109.3,22+56/60],sx=(2/60)/639,sy=(2/60)/689),dict(id='g005',date='2026-07-07',frame=[91,2525,112,1945],anchor=[1556,564,109+20/60,22+55/60],sx=None,sy=None,bar_pixels=389,bar_m=2000)]
rows=[];mat={};offsets=[(0,0)]+[(dy*r,dx*r) for r in [40,80,120] for dy,dx in [(0,1),(0,-1),(1,0),(-1,0),(1,1),(1,-1),(-1,1),(-1,-1)]]
for q in defs:
    ax,ay,al,at=q['anchor'];xm,ym=to_xy.transform(al,at)
    _,_,mxdeg=geod.inv(al,at,al+1,at);_,_,mydeg=geod.inv(al,at,al,at+1)
    mpx=q['sx']*mxdeg if q['sx'] else q['bar_m']/q['bar_pixels'];mpy=q['sy']*mydeg if q['sy'] else mpx
    xmin,xmax,ymin,ymax=q['frame'];records=[]
    for angle in [-1,0,1]:
      th=np.deg2rad(angle)
      for scale in [.98,1,1.02]:
       for dy,dx in offsets:
        ex=xx-xm-dx;ny=yy-ym-dy
        u=ax+(ex*np.cos(th)+ny*np.sin(th))/(mpx*scale);v=ay-(-ex*np.sin(th)+ny*np.cos(th))/(mpy*scale)
        within=(u>=xmin)&(u<=xmax)&(v>=ymin)&(v<=ymax)
        rec=dict(figure=q['id'],angle_deg=angle,scale=scale,dy_m=dy,dx_m=dx,aoi_panel_km2=float((roi&within).sum()*.0004),core_panel_km2=float((core&within).sum()*.0004))
        records.append(rec)
        if angle==0 and scale==1 and dx==0 and dy==0:
            nominal=rec.copy();mat[q['id']+'_pixel_x']=u;mat[q['id']+'_pixel_y']=v
    q.update(metres_per_image_pixel_x=mpx,metres_per_image_pixel_y=mpy,nominal=nominal,scenario_aoi_range_km2=[min(r['aoi_panel_km2'] for r in records),max(r['aoi_panel_km2'] for r in records)],scenario_core_range_km2=[min(r['core_panel_km2'] for r in records),max(r['core_panel_km2'] for r in records)])
    if q.get('bar_pixels'):q['bar_predicted_m']=mpx*q['bar_pixels'];q['bar_scale_relative_difference']=(q['bar_predicted_m']-q['bar_m'])/q['bar_m']
    rows.extend(records)
pd.DataFrame(rows).to_csv(OUT/'published_panel_extent_sensitivity.csv',index=False)
savemat(OUT/'published_panel_overlay.mat',dict(**mat,roi=roi,core=core),do_compression=True)
audit=dict(sources=defs,core_sha256=initial,core_unchanged=sha(cp)==initial,scope='Printed-panel extent only, includes obscuring annotations/no-data; upper bound on usable reference. No water-class segmentation or pixel-accuracy computation. No independently measured registration residual.',protocol_sha256=sha(ROOT/'PUBLISHED_MAP_PROTOCOL.md'))
assert audit['core_unchanged'];(OUT/'published_panel_extent.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
