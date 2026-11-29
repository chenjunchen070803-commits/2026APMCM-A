"""Fixed first-check-point-per-cell contact sheet; diagnostic, not manual labels."""
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image,ImageDraw
ROOT=Path(__file__).resolve().parents[1];BASE=ROOT.parent;OUT=ROOT/'sensor_geometry';D=np.load(BASE/'APMCM_Q3_Official/results/geography/aligned_arrays.npz');S=np.load(BASE/'shared_external/sentinel2/near_event_evidence.npz');points=pd.read_csv(OUT/'actual_putative_controls.csv')
images={'jan_mux':D['before'][0],'jul13_mux':D['after'][0],'jul13_s2red':S['july13_falsecolor'][:,:,1]};display={}
for name,a in images.items():
 lo,hi=np.nanpercentile(a,[1,99]);display[name]=np.uint8(np.clip(np.nan_to_num((a-lo)/(hi-lo)),0,1)*255)
rows=[]
for pair in ['jul13_mux__jul13_s2red__intensity','jan_mux__jul13_mux__intensity']:
 p=points[(points.pair==pair)&(points.role=='check')].drop_duplicates('spatial_cell').head(6);rows.extend(p.to_dict('records'))
canvas=Image.new('RGB',(820,105+len(rows)*165),'white');draw=ImageDraw.Draw(canvas);draw.text((15,10),'AUTOMATIC PUTATIVE CHECK CONTROLS / NO HUMAN CONFIRMATION',fill='black');draw.text((15,30),'Fixed first check point per spatial cell; original unshifted patches; cross at matched point.',fill='black');draw.text((15,50),'Image footprints and per-scene grayscale display are diagnostic only.',fill='black')
for i,p in enumerate(rows):
 a,b,_=p['pair'].split('__');y=95+i*165
 for j,(name,xp,yp) in enumerate([(a,p['source_x_px'],p['source_y_px']),(b,p['target_x_px'],p['target_y_px'])]):
  x=int(round(xp));yy=int(round(yp));im=Image.fromarray(display[name]).crop((x-20,yy-20,x+21,yy+21)).resize((123,123),Image.Resampling.NEAREST).convert('RGB');pen=ImageDraw.Draw(im);pen.line((55,61,67,61),fill=(255,0,0));pen.line((61,55,61,67),fill=(255,0,0));canvas.paste(im,(20+j*165,y));draw.text((20+j*165,y+126),name,fill='black')
 draw.text((365,y+12),f"cell {p['spatial_cell']} / {p['pair']}",fill='black');draw.text((365,y+32),f"raw {p['raw_distance_m']:.1f} m; translated residual {p['translated_distance_m']:.1f} m",fill='black');draw.text((365,y+52),'20m working cells; 820m patch; no imagery adjustment',fill='black')
canvas.save(OUT/'putative_check_controls.png')
print('CONTACT_SHEET',len(rows))
