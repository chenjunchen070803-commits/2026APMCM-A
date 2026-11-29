"""Development-only sensitivity & error attribution for fixed 22-feature RF model.
Sources: reference label and RGB appearance proxies, NOT true land-cover map.
"""
import time
import numpy as np,pandas as pd,joblib
from scipy.ndimage import shift
from stage6_q1_common import DEV,read,geo_area,make_features,RDIR,C,CAT_NAMES
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
T=time.time();M=joblib.load(RDIR/'rf_cooc.joblib');M.n_jobs=4

def variants(o,s):
 yield 'unchanged',o,s
 yield 'SAR x0.9',o,np.clip(s.astype(float)*.9,0,255).astype('uint8')
 yield 'SAR x1.1',o,np.clip(s.astype(float)*1.1,0,255).astype('uint8')
 yield 'optical shift 1px',shift(o,(0,1,0),order=0,mode='nearest').astype('uint8'),s
 yield 'SAR shift 1px',o,shift(s,(0,1),order=0,mode='nearest').astype('uint8')
 yield 'SAR shift 2px',o,shift(s,(0,2),order=0,mode='nearest').astype('uint8')

rows=[];strata=[];predcache=[]
old=pd.read_csv(RDIR/'development_tile_metrics.csv');old=old[old.model=='legacy'].set_index('id')
for idx,z in enumerate(DEV.itertuples()):
 o,s,y=read(z);a=geo_area(z)
 rgb=o[:,:,:3].astype(float)/255.;r,g,b=[rgb[:,:,j] for j in range(3)];brightness=rgb.mean(2)
 cats=np.full((256,256),3,dtype='uint8');cats[brightness<.27]=0
 cats[(brightness>=.27)&(g-(r+b)/2>.025)]=1
 cats[(brightness>.55)&(cats==3)]=2
 for tag,oo,ss in variants(o,s):
  f=make_features(oo,ss,'cooc').reshape(-1,22)
  p=M.predict(f).reshape(y.shape).astype(bool)
  tp=p&y;fp=p&~y;fn=~p&y
  rows.append(dict(id=z.id,region=z.region,perturb=tag,TP=int(tp.sum()),FP=int(fp.sum()),FN=int(fn.sum()),area_mae_km2=abs(float(a[p].sum()-a[y].sum())),FP_km2=float(a[fp].sum()),FN_km2=float(a[fn].sum())))
  if tag=='unchanged':
   for j,name in enumerate(CAT_NAMES):
    cm=cats==j
    strata.append(dict(model='cooc',appearance=name,TP=int((tp&cm).sum()),FP=int((fp&cm).sum()),FN=int((fn&cm).sum()),fp_km2=float(a[fp&cm].sum()),fn_km2=float(a[fn&cm].sum()),total_pixels=int(cm.sum())))
   if idx in [0,20,40,60,80,105]:predcache.append((z.id,o,s,y,p))
 if (idx+1)%30==0:print('sensitivity tiles',idx+1,flush=True)
R=pd.DataFrame(rows);R.to_csv(RDIR/'sensitivity_per_tile.csv',index=False)
s=[]
for name,group in R.groupby('perturb'):
 t,f,n=group[['TP','FP','FN']].sum();s.append(dict(perturb=name,IoU=100*t/(t+f+n),F1=200*t/(2*t+f+n),Recall=100*t/(t+n),MAE=group.area_mae_km2.mean()))
sumr=pd.DataFrame(s);sumr.to_csv(RDIR/'sensitivity_summary.csv',index=False);print(sumr.to_string(index=False),flush=True)
sdata=pd.DataFrame(strata).groupby(['model','appearance'],as_index=False).sum(numeric_only=True)
sdata['net_area_bias_km2']=sdata.fp_km2-sdata.fn_km2
sdata['iou']=100*sdata.TP/(sdata.TP+sdata.FP+sdata.FN)
sdata['all_misclassified_km2']=sdata.fp_km2+sdata.fn_km2
sdata['share_misclassified_area_pct']=100*sdata.all_misclassified_km2/sdata.all_misclassified_km2.sum()
sdata.to_csv(RDIR/'cooc_rgb_strata_summary.csv',index=False)

fig,axes=plt.subplots(1,2,figsize=(10.8,3.8),constrained_layout=True)
order=['unchanged','SAR x0.9','SAR x1.1','optical shift 1px','SAR shift 1px','SAR shift 2px']
D=sumr.set_index('perturb').loc[order]
for ax,col,label in zip(axes,['IoU','MAE'],['IoU (%)','Area MAE (km²)']):
 vals=D[col].to_numpy();bars=ax.bar(np.arange(len(vals)),vals,color=[C['lee']]+[C['multi']]*5)
 ax.set_xticks(range(len(vals)),order,rotation=25,ha='right',fontsize=8);ax.set_ylabel(label);ax.set_title(('a' if col=='IoU' else 'b')+'  Sensitivity to input perturbations',loc='left',fontweight='semibold');ax.grid(axis='y',alpha=.13);ax.set_axisbelow(True)
 for j,v in enumerate(vals):ax.text(j,v+max(vals)*.015,f'{v:.2f}' if col=='IoU' else f'{v:.3f}',fontsize=7,ha='center')
 ax.set_ylim(0,max(vals)*1.17)
fig.savefig(RDIR/'Fig_Q1_07_perturbation.png',dpi=230);fig.savefig(RDIR/'Fig_Q1_07_perturbation.pdf');plt.close(fig)

s0=sdata.set_index('appearance').loc[CAT_NAMES]
fig,ax=plt.subplots(figsize=(7.2,4.3),constrained_layout=True)
xx=np.arange(4);ax.bar(xx,s0.fp_km2,color=C['fp'],label='False-positive area');ax.bar(xx,-s0.fn_km2,color=C['fn'],label='False-negative area');ax.axhline(0,color='#444',lw=.8)
ax.set_xticks(xx,['Dark optical RGB','Green-dominant','Bright optical RGB','Other'],rotation=20,ha='right');ax.set_ylabel('Spatial misclassification area (km²)')
ax.set_title('Appearance-stratified errors: 22-feature RF\n(appearance proxies, not audited land cover)',loc='left',fontsize=12)
ax.legend(frameon=False);fig.savefig(RDIR/'Fig_Q1_08_cooc_rgb_attribution.png',dpi=230);fig.savefig(RDIR/'Fig_Q1_08_cooc_rgb_attribution.pdf');plt.close(fig)

# Real-data error overlays for first 6 development tiles, using red/amber/green.
# Outline scientific interpretation, not synthetic mapping.
fig,axs=plt.subplots(4,5,figsize=(12,9.2),constrained_layout=True)
choose=predcache[:4]
for i,(idx,o,ss,y,p) in enumerate(choose):
 # original legacy predict results must be computed from original stored model
 leg=joblib.load(RDIR.parent/'stage1'/'reference_rf.joblib') if False else None
 base=joblib.load(RDIR.parent/'stage1'/'reference_rf.joblib') if i==0 else base
 f=make_features(o,ss,'base').reshape(-1,7);p0=base.predict(f).reshape(y.shape).astype(bool)
 def error_rgb(mask):
  c=np.ones((*y.shape,3),dtype=float)*.10
  c[mask&y]=[.20,.64,.50];c[mask&~y]=[.87,.33,.28];c[~mask&y]=[.96,.65,.28]
  return c
 content=[o[:,:,:3],y,error_rgb(p0),error_rgb(p),ss]
 titles=['Pre-event RGB','Reference label','Old RF: TP/FP/FN','New RF: TP/FP/FN','Post-event SAR']
 for j,(v,title) in enumerate(zip(content,titles)):
  axs[i,j].imshow(v,cmap='gray' if j in (1,4) else None,vmin=0,vmax=255 if j in (0,4) else 1)
  axs[i,j].set_title(f'{idx}  {title}' if j==0 else title,fontsize=8);axs[i,j].axis('off')
fig.savefig(RDIR/'Fig_Q1_09_actual_error_maps.png',dpi=200);fig.savefig(RDIR/'Fig_Q1_09_actual_error_maps.pdf');plt.close(fig)
print('DONE sensitivity runtime',round(time.time()-T,1),'sec',flush=True)
