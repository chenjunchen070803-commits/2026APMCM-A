"""True unsupervised SAR Otsu baselines; previous Stage1 threshold was label-optimized, NOT Otsu.
Final TEST not read.
"""
from pathlib import Path
import numpy as np,pandas as pd
from skimage.filters import threshold_otsu
from stage6_q1_common import TRAIN,DEV,read,geo_area,RDIR
rng=np.random.default_rng(34);samples=[]
for z in TRAIN.itertuples():
 _,s,_=read(z);v=s.ravel();samples.append(rng.choice(v,size=180,replace=False))
t0=int(threshold_otsu(np.concatenate(samples)))
rows=[]
for z in DEV.itertuples():
 _,s,y=read(z);a=geo_area(z);tlocal=int(threshold_otsu(s));
 for kind,t in [('Otsu_global',t0),('Otsu_per_tile',tlocal)]:
  p=s<=t;t1=int((p&y).sum());f1=int((p&~y).sum());n1=int((~p&y).sum())
  ar=float(a[y].sum());ap=float(a[p].sum());rows.append(dict(model=kind,id=z.id,region=z.region,threshold=t,TP=t1,FP=f1,FN=n1,area_error=abs(ap-ar),area_ref=ar,area_pred=ap))
R=pd.DataFrame(rows);R.to_csv(RDIR/'otsu_per_tile.csv',index=False)
s=[]
for kind,g in R.groupby('model'):
 t,f,n=g[['TP','FP','FN']].sum();s.append(dict(model=kind,threshold_global=t0,IoU=100*t/(t+f+n),F1=200*t/(2*t+f+n),MAE_km2=g.area_error.mean(),signed_total_bias_pct=100*(g.area_pred-g.area_ref).sum()/g.area_ref.sum()))
pd.DataFrame(s).to_csv(RDIR/'otsu_dev_summary.csv',index=False);print(pd.DataFrame(s).to_string(index=False))
