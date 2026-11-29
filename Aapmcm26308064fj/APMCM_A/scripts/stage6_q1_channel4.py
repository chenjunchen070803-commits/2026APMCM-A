"""Ancillary channel-four hypothesis experiment, separate from main Q1 feature selection.
TIFF tag is alpha (UNASSALPHA) but values are nontrivial; original Sen2GF3Floods paper
specifies an NIR fourth optical band, WITHOUT evidence these exact files are identical.
All results are developmental. No test split is opened.
"""
import time, json
from pathlib import Path
import numpy as np,pandas as pd,joblib
from sklearn.ensemble import RandomForestClassifier
from skimage.filters import threshold_otsu
from stage6_q1_common import TRAIN,DEV, read,make_features,geo_area,RDIR
start=time.time();rng=np.random.default_rng(20261128)

def candidate(o):
 rgb=o[:,:,:3].astype('float32')/255
 q=o[:,:,3].astype('float32')/255
 r,g,b=[rgb[:,:,i] for i in range(3)]
 return np.stack([q,(g-q)/(g+q+0.05),(q-r)/(q+r+0.05)],axis=-1)

def frame(o,s,kind):
 a=make_features(o,s,'base' if kind!='fullplus' else 'cooc')
 z=candidate(o)
 if kind=='rawplus':return np.dstack([a,z[:,:,0]])
 if kind=='indexes':return np.dstack([a,z])
 return np.dstack([a,z])
KINDS=['rawplus','indexes','fullplus']
X={k:[] for k in KINDS};Y=[];pseudo=[]
for i,z in enumerate(TRAIN.itertuples()):
 o,s,y=read(z)
 v=np.flatnonzero(~(np.all(o==0,axis=2)&(s==255)).ravel());j=rng.choice(v,min(192,len(v)),replace=False)
 for kind in KINDS:
  F=frame(o,s,kind);X[kind].append(F.reshape(-1,F.shape[-1])[j])
 Y.append(y.ravel()[j]);pseudo.append(candidate(o)[:,:,1].ravel()[j])
 if (i+1)%160==0:print('candidate train',i+1,flush=True)
Y=np.concatenate(Y);pseudo=np.concatenate(pseudo)
oth=float(threshold_otsu(pseudo))
print('Pseudo NDWI (unverified band4) Otsu threshold',oth,flush=True)
M={}
for kind in KINDS:
 F=np.concatenate(X[kind]);rf=RandomForestClassifier(n_estimators=16,max_depth=12,min_samples_leaf=10,max_features='sqrt',n_jobs=4,random_state=20261126)
 rf.fit(F,Y);M[kind]=rf;joblib.dump(rf,RDIR/f'rf_candidate4_{kind}.joblib',compress=3)
 print('trained',kind,F.shape,'time',round(time.time()-start,1),flush=True)
 del F
out=[];denom={'label':0,'overlap':0,'prewater':0,'total':0}
for i,z in enumerate(DEV.itertuples()):
 o,s,y=read(z);a=geo_area(z);positive=y
 nd=candidate(o)[:,:,1];mask=nd>oth
 denom['label']+=int(y.sum());denom['overlap']+=int((y&mask).sum());denom['prewater']+=int(mask.sum());denom['total']+=y.size
 for kind in KINDS:
  F=frame(o,s,kind);p=M[kind].predict(F.reshape(-1,F.shape[-1])).reshape(y.shape).astype(bool)
  tp=int((p&y).sum());fp=int((p&~y).sum());fn=int((~p&y).sum());tn=int((~p&~y).sum());r=float(a[y].sum());pred=float(a[p].sum())
  out.append(dict(id=z.id,region=z.region,model=kind,TP=tp,FP=fp,FN=fn,TN=tn,ref_km2=r,pred_km2=pred,abs_error_km2=abs(pred-r),signed_error_km2=pred-r))
 if (i+1)%35==0:print('candidate val',i+1,flush=True)
pd.DataFrame(out).to_csv(RDIR/'candidate4_development_per_tile.csv',index=False)
sm=[]
for (kind,reg),g in pd.DataFrame(out).groupby(['model','region']):
 t,f,n,v=g[['TP','FP','FN','TN']].sum();sm.append(dict(model=kind,region=reg,iou=100*t/(t+f+n),f1=200*t/(2*t+f+n),recall=100*t/(t+n),mae_km2=g.abs_error_km2.mean(),R2=1-np.square(g.pred_km2-g.ref_km2).sum()/np.square(g.ref_km2-g.ref_km2.mean()).sum()))
for kind,g in pd.DataFrame(out).groupby('model'):
 t,f,n,v=g[['TP','FP','FN','TN']].sum();sm.append(dict(model=kind,region='overall',iou=100*t/(t+f+n),f1=200*t/(2*t+f+n),recall=100*t/(t+n),mae_km2=g.abs_error_km2.mean(),R2=1-np.square(g.pred_km2-g.ref_km2).sum()/np.square(g.ref_km2-g.ref_km2.mean()).sum()))
pd.DataFrame(sm).to_csv(RDIR/'candidate4_development_summary.csv',index=False)
meta=dict(status='experimental candidate band, NOT verified NIR',source_tiff_metadata='EXTRASAMPLE.UNASSALPHA (2)',source_paper='Sen2GF3Floods original features RGB NIR GF3 HH HV, provenance match NOT proven',
 pseudo_index='(G-Q4)/(G+Q4+0.05)',training_otsu_threshold=oth,
 validation_reference_label_overlap_fraction_of_label=denom['overlap']/max(denom['label'],1),
 validation_positive_fraction_inside_candidate_prewater=denom['overlap']/max(denom['prewater'],1),
 validation_candidate_prewater_fraction=denom['prewater']/denom['total'],
 n_reference_positive=denom['label'], n_prewater_positive=denom['prewater'],run_seconds=time.time()-start,
 disclaimer='Overlap is a hypothesis diagnostic, NOT proof that label1 means newly flooded; optical band identities are NOT verified.')
(RDIR/'candidate4_diagnostic.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')
print(pd.DataFrame(sm).to_string(index=False));print('diagnostic',meta,flush=True)
