"""Reproducibility: refit the selected descriptive feature family at 3 independent seeds on train split;
score only fixed development set. No test split ever opened.
"""
import time
import numpy as np,pandas as pd
from sklearn.ensemble import RandomForestClassifier
from stage6_q1_common import TRAIN,DEV,read,geo_area,make_features,RDIR
start=time.time();seeds=[20261129,20261130,20261131];X={s:[] for s in seeds};Y={s:[] for s in seeds}
for idx,z in enumerate(TRAIN.itertuples()):
 o,sar,y=read(z);f=make_features(o,sar,'cooc').reshape(-1,22);v=np.flatnonzero(~(np.all(o==0,axis=2)&(sar==255)).ravel())
 for sd in seeds:
  r=np.random.default_rng(sd+int(z.id));j=r.choice(v,min(len(v),192),replace=False)
  X[sd].append(f[j]);Y[sd].append(y.ravel()[j])
 if (idx+1)%200==0:print('seed samples',idx+1,flush=True)
models={}
for sd in seeds:
 x=np.concatenate(X[sd]);y=np.concatenate(Y[sd]);m=RandomForestClassifier(n_estimators=16,max_depth=12,min_samples_leaf=10,max_features='sqrt',random_state=sd,n_jobs=4)
 m.fit(x,y);models[sd]=m;print('trained seed',sd,round(time.time()-start,1),flush=True)
rows=[]
for iz,z in enumerate(DEV.itertuples()):
 o,sar,y=read(z);f=make_features(o,sar,'cooc').reshape(-1,22);w=geo_area(z)
 for sd,m in models.items():
  p=m.predict(f).reshape(y.shape).astype(bool)
  tp=int((p&y).sum());fp=int((p&~y).sum());fn=int((~p&y).sum());ap=float(w[p].sum());ar=float(w[y].sum())
  rows.append(dict(seed=sd,id=z.id,region=z.region,tp=tp,fp=fp,fn=fn,abs_error_km2=abs(ap-ar)))
 if (iz+1)%40==0:print('seed val',iz+1,flush=True)
q=pd.DataFrame(rows);q.to_csv(RDIR/'three_seed_dev_per_tile.csv',index=False)
s=[]
for (seed,region),g in q.groupby(['seed','region']):
 t,f,n=g[['tp','fp','fn']].sum();s.append(dict(seed=seed,region=region,iou=100*t/(t+f+n),f1=200*t/(2*t+f+n),mae_km2=g.abs_error_km2.mean()))
for seed,g in q.groupby('seed'):
 t,f,n=g[['tp','fp','fn']].sum();s.append(dict(seed=seed,region='overall',iou=100*t/(t+f+n),f1=200*t/(2*t+f+n),mae_km2=g.abs_error_km2.mean()))
pd.DataFrame(s).to_csv(RDIR/'three_seed_dev_summary.csv',index=False);print(pd.DataFrame(s).to_string(index=False));print('done sec',round(time.time()-start,1),flush=True)
