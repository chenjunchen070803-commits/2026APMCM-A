"""Development-only CPU baseline; label 1 meaning provisional. Run with --tar PATH."""
import argparse, json, io, tarfile, time
from pathlib import Path
import numpy as np, pandas as pd
from PIL import Image
from scipy.ndimage import uniform_filter
from scipy.spatial.distance import cdist
from sklearn.ensemble import RandomForestClassifier
import joblib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
root=Path(__file__).resolve().parents[1]; out=root/'results/stage1'; out.mkdir(exist_ok=True,parents=True)
p=argparse.ArgumentParser();p.add_argument('--tar',required=True);args=p.parse_args();start=time.monotonic();rng=np.random.default_rng(20261126)
m=pd.read_csv(root/'results/reference_audit/dataset_manifest.csv');b=np.array(m.sar_bounds.map(json.loads).tolist());m[['west','south','east','north']]=b;m['region']=np.where(m.west<115,'west','east');m['split']='';m['grid_column']=-1
for r,g in m.groupby('region'):
 c=np.searchsorted(np.unique(g.west.round(5)),g.west.round(5));n=len(np.unique(c));a,b,d=[int(n*f) for f in (.56,.69,.82)];m.loc[g.index,'grid_column']=c;m.loc[g.index,'split']=np.select([c<a,c==a,c<b,c==b,c<d,c==d],['train','buffer','calibration','buffer','validation','buffer'],default='test')
m['original_split']=m.split;m.loc[(m.label_sar_scale_x_ratio-1).abs()>.01,'split']='quarantine'
m[['id','region','grid_column','split','original_split','west','south','east','north','optical_path','sar_path','label_path']].to_csv(out/'spatial_split.csv',index=False)
counts=pd.crosstab(m.region,m.split);counts.to_csv(out/'split_counts.csv');print(counts,flush=True)
active=m[m.split.isin(['train','calibration','validation','test'])];xy=np.column_stack((active.west*np.cos(np.deg2rad(29))*111320,active.south*111320));D=cdist(xy,xy);cross=active.split.to_numpy()[:,None]!=active.split.to_numpy()[None,:];sep=float(D[cross].min());print('minimum approximate cross-role center distance',sep,flush=True)
colors=dict(train='#246a9b',calibration='#70a35c',validation='#e69f00',test='#7a5195',buffer='#cccccc',quarantine='#d43d51');fig,axs=plt.subplots(1,2,figsize=(10,3.4))
for ax,(r,g) in zip(axs,m.groupby('region')):
 for z in g.itertuples():ax.add_patch(Rectangle((z.west,z.south),z.east-z.west,z.north-z.south,facecolor=colors[z.split],edgecolor='white',linewidth=.15))
 ax.autoscale();ax.set_aspect('equal');ax.set(xlabel='Longitude',ylabel='Latitude',title=r.capitalize()+' cluster')
fig.legend(handles=[Patch(color=c,label=s) for s,c in colors.items()],loc='lower center',ncol=6,frameon=False);fig.tight_layout(rect=(0,.12,1,1));fig.savefig(out/'spatial_split.png',dpi=180);plt.close(fig)
tar=tarfile.open(args.tar);members={z.name:z for z in tar.getmembers() if z.isfile()}
def read(path):return np.asarray(Image.open(io.BytesIO(tar.extractfile(members[path]).read())))
def load(z):
 o=read(z.optical_path);s=read(z.sar_path);y=read(z.label_path)==1;bad=np.all(o==0,axis=2)&(s==255);x=np.concatenate((o[:,:,:3],s[:,:,None]),axis=2).astype(np.float32)/255;return x,y,bad
def feat(x):
 s=x[:,:,3];mu=uniform_filter(s,5);sd=np.sqrt(np.maximum(uniform_filter(s*s,5)-mu*mu,0));gm=uniform_filter(x[:,:,:3].mean(2),5);return np.dstack((x,mu,sd,gm))
def area(z):
 a=6378137.;e=np.sqrt(1-(1-1/298.257223563)**2);u=np.sin(np.deg2rad(np.linspace(z.north,z.south,257)));F=u/(2*(1-e*e*u*u))+np.arctanh(e*u)/(2*e);return np.broadcast_to((a*a*(1-e*e)*np.deg2rad((z.east-z.west)/256)*np.abs(np.diff(F))/1e6)[:,None],(256,256))
X=[];Y=[]
for z in m[m.split=='train'].itertuples():
 x,y,bad=load(z);v=np.flatnonzero(~bad.ravel());i=rng.choice(v,min(192,len(v)),replace=False);X.append(feat(x).reshape(-1,7)[i]);Y.append(y.ravel()[i])
X=np.concatenate(X);Y=np.concatenate(Y);print('training pixels',len(Y),'positive',Y.mean(),flush=True)
rf=RandomForestClassifier(n_estimators=16,max_depth=12,min_samples_leaf=10,max_features='sqrt',n_jobs=4,random_state=20261126);rf.fit(X,Y);joblib.dump(rf,out/'reference_rf.joblib',compress=3);print('RF trained',time.monotonic()-start,flush=True)
ss=X[:,3];ts=np.arange(1,255)/255;th=float(ts[np.argmax([2*((ss<t)&Y).sum()/max(1,(ss<t).sum()+Y.sum()) for t in ts])]);print('training threshold',th,flush=True)
R=[];examples=[]
for k,z in enumerate(m[m.split=='validation'].itertuples()):
 x,y,bad=load(z);w=area(z);rfp=rf.predict_proba(feat(x).reshape(-1,7))[:,1].reshape(256,256)>=.5
 for name,pred in [('SAR_threshold',x[:,:,3]<th),('RF',rfp)]:
  for scope,mask in [('all_pixels',np.ones_like(y)),('exclude_suspected_padding',~bad)]:
   tp=pred&y&mask;fp=pred&~y&mask;fn=~pred&y&mask;tn=~pred&~y&mask;t,f,n,v=[int(a.sum()) for a in (tp,fp,fn,tn)];A=w[y&mask].sum();B=w[pred&mask].sum();R.append(dict(id=z.id,region=z.region,model=name,scope=scope,valid_pixels=int(mask.sum()),tp=t,fp=f,fn=n,tn=v,ref_km2=A,pred_km2=B,fp_km2=w[fp].sum(),fn_km2=w[fn].sum(),signed_error_km2=B-A,abs_error_km2=abs(B-A),relative_error_pct=100*abs(B-A)/A if A>0 else np.nan,normalized_error_pct=100*abs(B-A)/w[mask].sum() if mask.any() else np.nan))
 if k in (0,20,40,60,80,100):examples.append((z.id,x,y,rfp))
 if k%25==0:print('validation',k,flush=True)
r=pd.DataFrame(R);r.to_csv(out/'development_validation_per_tile.csv',index=False);S=[]
for (model,scope),g in r.groupby(['model','scope']):
 t,f,n,v=g[['tp','fp','fn','tn']].sum();S.append(dict(model=model,scope=scope,tiles=len(g),iou=t/(t+f+n),f1=2*t/(2*t+f+n),precision=t/(t+f),recall=t/(t+n),accuracy=(t+v)/(t+f+n+v),area_mae_km2=g.abs_error_km2.mean(),mean_relative_error_pct=g.relative_error_pct.mean(),mean_normalized_error_pct=g.normalized_error_pct.mean(),mean_signed_error_km2=g.signed_error_km2.mean(),total_fp_km2=g.fp_km2.sum(),total_fn_km2=g.fn_km2.sum(),zero_ref_tiles=int((g.ref_km2==0).sum())))
s=pd.DataFrame(S);s.to_csv(out/'development_validation_summary.csv',index=False);print(s.to_string(index=False),flush=True)
fig,axs=plt.subplots(1,2,figsize=(9,4));r0=r[r.scope=='all_pixels'];lim=r0[['ref_km2','pred_km2']].max().max()
for name,g in r0.groupby('model'):
 axs[0].scatter(g.ref_km2,g.pred_km2,s=13,alpha=.6,label=name);axs[1].hist(g.signed_error_km2,bins=18,alpha=.5,label=name)
axs[0].plot([0,lim],[0,lim],'k--');axs[0].set(xlabel='Reference label area (km²)',ylabel='Predicted label area (km²)');axs[1].set(xlabel='Signed area error (km²)',ylabel='Tile count')
for ax in axs:ax.legend();ax.grid(alpha=.15)
fig.suptitle('Development validation — provisional positive class');fig.tight_layout();fig.savefig(out/'baseline_diagnostics.png',dpi=180);plt.close(fig)
fig,axs=plt.subplots(len(examples),5,figsize=(10,2*len(examples)),squeeze=False)
for row,(id,x,y,p) in enumerate(examples):
 err=np.zeros((256,256,3));err[p&y]=[.15,.65,.35];err[p&~y]=[.95,.25,.2];err[~p&y]=[.2,.45,.95]
 for col,(a,title,cmap) in enumerate([(x[:,:,:3],f'{id}: optical',None),(x[:,:,3],'SAR','gray'),(y,'Reference 1','gray'),(p,'RF ≥ 0.5','gray'),(err,'TP / FP / FN',None)]):axs[row,col].imshow(a,cmap=cmap,vmin=0,vmax=1);axs[row,col].set_title(title,fontsize=8);axs[row,col].axis('off')
fig.tight_layout();fig.savefig(out/'validation_examples.png',dpi=160);plt.close(fig)
(out/'run_info.json').write_text(json.dumps(dict(seed=20261126,split_counts=m.split.value_counts().to_dict(),minimum_cross_role_center_m=sep,training_pixels=len(Y),training_positive_fraction=float(Y.mean()),sar_threshold=th,rf_parameters=rf.get_params(),runtime_seconds=time.monotonic()-start,limitations=['No final test or calibration metrics; only development validation.','Class 1 meaning unconfirmed. Area uses SAR grid; index alignment provisional.','Nine scale anomalies quarantined.','Suspected padding: all four optical channels zero AND SAR 255; not proven nodata.','First 3 optical channels only; fourth extra sample excluded.']),indent=2));tar.close()
