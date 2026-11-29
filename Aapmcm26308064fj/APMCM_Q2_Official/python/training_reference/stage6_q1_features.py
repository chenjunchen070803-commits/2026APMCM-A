#!/usr/bin/env python3
"""APMCM Q1: reproducible dev-only feature/texture experiment.
Never reads the pre-existing TEST split. RGB+alpha metadata is not a validated spectral band definition.
Output: dev ablation, area diagnostics, optical-appearance stratification, publication figures.
"""
import os, sys, json, time, argparse, shutil
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, pandas as pd, tifffile, joblib
from scipy.ndimage import uniform_filter, median_filter, sobel
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import r2_score
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT=Path(__file__).resolve().parents[1]
RDIR=ROOT/'results'/'stage6_q1_feature_upgrade';RDIR.mkdir(exist_ok=True,parents=True)
DATAROOT=ROOT.parent
SP=pd.read_csv(ROOT/'results/stage1/spatial_split.csv')
TRAIN=SP[SP.split=='train'].copy().sort_values('id');DEV=SP[SP.split=='validation'].copy().sort_values('id')
NPSEED=20261128
rng=np.random.default_rng(NPSEED)
CAT_NAMES=['optical_dark','optical_green_dominant','optical_bright','optical_other']

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.7,'savefig.dpi':180,'axes.spines.top':False,'axes.spines.right':False})
C={'ref':'#365f7d','sar':'#a17848','base':'#7f99ad','multi':'#287aa8','opt':'#33a1a1','cooc':'#6a88b6','lee':'#177d74','fp':'#c2574b','fn':'#e3a34a','tp':'#358a78'}

def read(z):
    o=tifffile.imread(DATAROOT/z.optical_path).astype(np.uint8)
    s=tifffile.imread(DATAROOT/z.sar_path).astype(np.uint8)
    y=tifffile.imread(DATAROOT/z.label_path)==1
    return o,s,y

def geo_area(z):
    # WGS84 oblate ellipsoid exact row-integrated area used by prior stage.
    a=6378137.; e=np.sqrt(1-(1-1/298.257223563)**2)
    u=np.sin(np.deg2rad(np.linspace(float(z.north),float(z.south),257)))
    F=u/(2*(1-e*e*u*u))+np.arctanh(e*u)/(2*e)
    return np.broadcast_to((a*a*(1-e*e)*np.deg2rad((z.east-z.west)/256.)*np.abs(np.diff(F))/1e6)[:,None],(256,256))

def intensity(a,window):
    mu=uniform_filter(a,window,mode='reflect'); sd=np.sqrt(np.maximum(uniform_filter(a*a,window,mode='reflect')-mu*mu,0))
    return mu,sd

def make_features(o,s,kind='base'):
    rgb=o[:,:,:3].astype('float32')/255.
    sar=s.astype('float32')/255.
    mean5,sd5=intensity(sar,5); gm5=uniform_filter(rgb.mean(2),5,mode='reflect')
    fs=[rgb[:,:,j] for j in range(3)]+[sar,mean5,sd5,gm5]
    if kind in ('multi','opt','cooc','lee'):
        mu3,sd3=intensity(sar,3); mu7,sd7=intensity(sar,7)
        med3=median_filter(sar,3,mode='reflect')
        grad=np.hypot(sobel(sar,axis=0,mode='reflect'),sobel(sar,axis=1,mode='reflect'))/8.
        fs.extend([mu3,sd3,mu7,sd7,med3,grad])
    if kind in ('opt','cooc','lee'):
        r,g,b=[rgb[:,:,i] for i in range(3)];lum=rgb.mean(2)
        lum7,lumstd7=intensity(lum,7)
        # Relative RGB indices ONLY, not spectral NDWI or NDVI
        nd_green_red=(g-r)/(g+r+0.05)
        nd_green_blue=(g-b)/(g+b+0.05)
        green_dominance=g-(r+b)/2
        fs.extend([lum7,lumstd7,nd_green_red,nd_green_blue,green_dominance])
    if kind in ('cooc','lee'):
        # Direction-averaged 8-level gray-tone co-occurrence contrast and homogeneity.
        # An exact co-occurrence aggregation for nearest-neighbor pairs at each center pixel.
        q=np.clip((sar*8).astype('int16'),0,7)
        b=np.pad(q,((1,1),(1,1)),mode='reflect')
        shifts=[b[1:-1,2:],b[2:,1:-1],b[2:,2:],b[2:,:-2]]
        d=np.stack([(q-v).astype('float32')**2 for v in shifts]);contrast=np.mean(d,axis=0)/49.
        hom=np.mean(1/(1+d),axis=0)
        for win in (3,7):fs.extend([uniform_filter(contrast,win,mode='reflect'),uniform_filter(hom,win,mode='reflect')])
    if kind=='lee':
        # Lee-*like* adaptive smoother on byte display intensities (not physically calibrated SAR).
        locm,locstd=intensity(sar,5);var=locstd**2
        nv=float(np.percentile(var,25));coef=np.clip((var-nv)/(var+1e-6),0,1)
        adaptive=locm+coef*(sar-locm)
        fs.extend([adaptive,sar-adaptive])
    return np.stack(fs,axis=-1).astype('float32',copy=False)

KINDS=['base','multi','opt','cooc','lee']
FIDS={'base':list(range(7)),'multi':list(range(13)),'opt':list(range(18)),'cooc':list(range(22)),'lee':list(range(24))}
NAMES=['RGB R','RGB G','RGB B','SAR gray','SAR mean5','SAR std5','RGB mean5','SAR mean3','SAR std3','SAR mean7','SAR std7','SAR median3','SAR grad','RGB mean7','RGB std7','RGB G-R normalized','RGB G-B normalized','RGB green-dominance','Cooc contrast3','Cooc homo3','Cooc contrast7','Cooc homo7','SAR adaptive5','SAR minus adaptive']

# Sampling same raster indices for all model variants.
for kind in KINDS:assert len(FIDS[kind])==make_features(np.zeros((8,8,4),'uint8'),np.zeros((8,8),'uint8'),kind).shape[2]

# Small audit: TIFF metadata, label sizes, pixel labels, channel-4 distributions
z=TRAIN.iloc[0];o,s,y=read(z)
with tifffile.TiffFile(DATAROOT/z.optical_path) as t:
 tags=t.pages[0].tags
meta={'Optical PhotometricInterpretation':str(tags['PhotometricInterpretation'].value),
      'ExtraSamples':str(tags['ExtraSamples'].value),'Optical SamplePerPixel':int(tags['SamplesPerPixel'].value),
      'SAR bit-depth':int(tifffile.TiffFile(DATAROOT/z.sar_path).pages[0].tags['BitsPerSample'].value),
      'Alpha-tagged channel fraction equal 255 in example':float((o[:,:,3]==255).mean()),
      'Fourth-channel range in example':[int(o[:,:,3].min()),int(o[:,:,3].max())],
      'Documented near-infrared channel':'NOT ESTABLISHED',
      'Ground truth meaning label1':'NOT ESTABLISHED'}
(RDIR/'spectral_tag_audit.json').write_text(json.dumps(meta,indent=2,ensure_ascii=False),encoding='utf-8')

p=argparse.ArgumentParser();p.add_argument('--sample',type=int,default=192);p.add_argument('--trees',type=int,default=16);p.add_argument('--jobs',type=int,default=4)
args=p.parse_args();start=time.time();X={x:[] for x in KINDS};Y=[]
print(f'PREPARE TRAIN {len(TRAIN)} tiles: fixed per-tile 192 sampled pixels',flush=True)
for i,z in enumerate(TRAIN.itertuples()):
 o,s,y=read(z);valid=np.flatnonzero(~(np.all(o==0,axis=2)&(s==255)).ravel())
 idx=rng.choice(valid,min(args.sample,len(valid)),replace=False)
 for kind in KINDS:
  f=make_features(o,s,kind).reshape(-1,len(FIDS[kind]));X[kind].append(f[idx])
 Y.append(y.ravel()[idx])
 if (i+1)%125==0:print('train features',i+1,'/',len(TRAIN),round(time.time()-start,1),flush=True)
Y=np.concatenate(Y);X={k:np.concatenate(v) for k,v in X.items()}; print('training samples',len(Y),'positive',round(Y.mean(),5),flush=True)
print('FIT RF models...',flush=True)
MODELS={}
for kind in KINDS:
 rf=RandomForestClassifier(n_estimators=args.trees,max_depth=12,min_samples_leaf=10,max_features='sqrt',n_jobs=args.jobs,random_state=20261126)
 rf.fit(X[kind],Y)
 MODELS[kind]=rf;joblib.dump(rf,RDIR/f'rf_{kind}.joblib',compress=3)
 print('fit',kind,'features',X[kind].shape[1],'done',round(time.time()-start,1),flush=True)
 del X[kind]

# legacy trained model, exact old baseline feature function is same as kind=base.
MODELS['legacy']=joblib.load(ROOT/'results/stage1/reference_rf.joblib')
if len(MODELS['legacy'].feature_importances_)!=7:raise RuntimeError('Legacy mismatch')

PRED_ROWS=[];STRATA=[];EXAMPLES=[]
allmodels=['legacy']+KINDS
print('DEVELOPMENT-ONLY EVALUATION',len(DEV),'tiles',flush=True)
for i,z in enumerate(DEV.itertuples()):
 o,s,y=read(z);valid=~(np.all(o==0,axis=2)&(s==255));a=geo_area(z);pos=y&valid;Ar=float(a[pos].sum());At=float(a[valid].sum())
 # optical color classes: descriptive RGB-only proxies NOT ground-truth land-cover labels
 rgb=o[:,:,:3].astype('float32')/255.;r,g,b=[rgb[:,:,k] for k in range(3)];bright=rgb.mean(2)
 cats=np.full((256,256),3,dtype=np.uint8)
 cats[bright<.27]=0
 cats[(bright>=.27)&((g-(r+b)*.5)>.025)]=1
 cats[(bright>.55)&(cats==3)]=2
 featfull=make_features(o,s,'lee');
 for k in allmodels:
  f=featfull[:,:,:len(FIDS[k])] if k!='legacy' else featfull[:,:,:7]
  pred=MODELS[k].predict(f.reshape(-1,f.shape[-1])).reshape(256,256).astype(bool)
  tp=pos&pred;fp=valid&(~y)&pred;fn=pos&(~pred);tn=valid&(~y)&(~pred)
  Ap=float(a[pred&valid].sum());Efp=float(a[fp].sum());Efn=float(a[fn].sum())
  PRED_ROWS.append(dict(id=int(z.id),region=z.region,model=k,ref_km2=Ar,pred_km2=Ap,valid_km2=At,
        fp_km2=Efp,fn_km2=Efn,abs_error_km2=abs(Ap-Ar),signed_error_km2=Ap-Ar,
        ref_fraction=Ar/At if At else np.nan,relative_abs_error_pct=100*abs(Ap-Ar)/Ar if Ar>0 else np.nan,
        TP=int(tp.sum()),FP=int(fp.sum()),FN=int(fn.sum()),TN=int(tn.sum()),ref_positive_pixels=int(pos.sum())))
  if k in ('legacy','cooc','lee'):
   for c,name in enumerate(CAT_NAMES):
    cm=cats==c;nn=int((cm&valid).sum())
    STRATA.append(dict(id=int(z.id),region=z.region,model=k,appearance=name,valid_pixels=nn,
          TP=int((tp&cm).sum()),FP=int((fp&cm).sum()),FN=int((fn&cm).sum()),TN=int((tn&cm).sum()),
          fp_km2=float(a[fp&cm].sum()),fn_km2=float(a[fn&cm].sum())))
  if k in ('legacy','cooc','lee') and int(z.id) in [int(DEV.iloc[j].id) for j in [0,20,40,60,80,105]]:
   EXAMPLES.append((int(z.id),k,o[:,:,:3].copy(),s.copy(),y.copy(),pred.copy()))
 if (i+1)%20==0:print('evaluate',i+1,'/',len(DEV),round(time.time()-start,1),flush=True)
pr=pd.DataFrame(PRED_ROWS);sr=pd.DataFrame(STRATA);pr.to_csv(RDIR/'development_tile_metrics.csv',index=False);sr.to_csv(RDIR/'development_rgb_strata.csv',index=False)

def metrics(df):
 T,F,N,V=df[['TP','FP','FN','TN']].sum().to_numpy()
 ref=df.ref_km2.to_numpy();pred=df.pred_km2.to_numpy()
 nonzero=ref>0;valid=df.valid_km2.to_numpy()
 spea=float(spearmanr(ref,pred).statistic) if len(ref)>3 and len(np.unique(ref))>2 else np.nan
 return dict(tiles=len(df),iou=100*T/max(1,T+F+N),f1=100*2*T/max(1,2*T+F+N),precision=100*T/max(1,T+F),recall=100*T/max(1,T+N),
  pixel_acc=100*(T+V)/max(1,T+F+N+V),area_mae_km2=float(df.abs_error_km2.mean()),
  median_relative_abs_error_pct=float(np.median(df.loc[nonzero,'relative_abs_error_pct'])) if nonzero.any() else np.nan,
  area_wmape_pct=100*float(df.abs_error_km2.sum())/max(float(ref.sum()),1e-8),
  signed_total_bias_pct=100*float(np.sum(pred-ref))/max(float(ref.sum()),1e-8),
  area_R2=float(r2_score(ref,pred)) if len(df)>=3 and np.var(ref)>0 else np.nan,
  area_spearman=spea,mean_pred_area_km2=float(pred.mean()),mean_ref_area_km2=float(ref.mean()),
  FP_km2=float(df.fp_km2.sum()),FN_km2=float(df.fn_km2.sum()),zero_ref_tiles=int((~nonzero).sum()),
  normalized_mae_pct=100*float((df.abs_error_km2/df.valid_km2).mean()))
RESULT=[]
for (model,region),g in pr.groupby(['model','region']):RESULT.append({'model':model,'region':region,**metrics(g)})
for model,g in pr.groupby('model'):RESULT.append({'model':model,'region':'overall',**metrics(g)})
res=pd.DataFrame(RESULT);res.to_csv(RDIR/'development_summary.csv',index=False)
print('\n----- DEV OVERALL -----\n',res[res.region=='overall'][['model','iou','recall','f1','area_mae_km2','area_R2','signed_total_bias_pct','area_wmape_pct']].to_string(index=False),flush=True)
print('\n----- DEV REGIONS -----\n',res[res.region!='overall'][['model','region','iou','recall','area_mae_km2']].to_string(index=False),flush=True)

strata_sum=sr.groupby(['model','appearance'],as_index=False)[['valid_pixels','TP','FP','FN','TN','fp_km2','fn_km2']].sum()
strata_sum['net_area_bias_km2']=strata_sum.fp_km2-strata_sum.fn_km2
strata_sum['all_misclassified_km2']=strata_sum.fp_km2+strata_sum.fn_km2
strata_sum['iou']=100*strata_sum.TP/(strata_sum.TP+strata_sum.FP+strata_sum.FN).clip(lower=1)
strata_sum['share_misclassified_area_pct']=strata_sum.groupby('model').all_misclassified_km2.transform(lambda x:100*x/x.sum())
strata_sum.to_csv(RDIR/'development_rgb_strata_summary.csv',index=False)
importance=[]
for kind in KINDS:
 for name,val in zip(NAMES[:len(FIDS[kind])],MODELS[kind].feature_importances_):importance.append(dict(model=kind,feature=name,importance=float(val)))
pd.DataFrame(importance).to_csv(RDIR/'feature_importance.csv',index=False)

# Paired spatial block bootstrap of per-tile abs error, group by region+3 original grid columns.
subset=pr[pr.model.isin(['legacy','multi','opt','cooc','lee'])].copy()
grid=DEV[['id','grid_column','region']].copy();grid['block']=grid.region.astype(str)+'_'+(grid.grid_column//3).astype(str)
subset=subset.merge(grid[['id','block']],on='id');blockval=subset.groupby(['block','model']).abs_error_km2.mean().unstack();
boot_rng=np.random.default_rng(1273)
boot=[]
for model in ['multi','opt','cooc','lee']:
    good=blockval[['legacy',model]].dropna();diff=good['legacy']-good[model]
    # Equal weight per block (not equal weight per pixel)
    bs=boot_rng.choice(diff.to_numpy(),size=(2000,len(diff)),replace=True).mean(1)
    boot.append(dict(model=model,spatial_blocks=len(diff),block_mean_MAE_reduction_km2=float(diff.mean()),
      bootstrap_low=float(np.percentile(bs,2.5)),bootstrap_high=float(np.percentile(bs,97.5)),
      bootstrap_fraction_positive=float((bs>0).mean())))
pd.DataFrame(boot).to_csv(RDIR/'dev_spatial_block_bootstrap.csv',index=False)

# A few figures suitable for journal paper, faithfully derived from computed data.
order=['legacy','multi','opt','cooc','lee'];labels=['Existing RF','+ SAR multi-scale','+ RGB context','+ co-occurrence','+ adaptive SAR']
small=res[(res.region=='overall') & (res.model.isin(order))].set_index('model').loc[order]
fig,axes=plt.subplots(1,3,figsize=(13.2,3.75),constrained_layout=True)
for ax,field,title,unit in zip(axes,['iou','area_mae_km2','recall'],['a  Region overlap','b  Mean absolute area error','c  Recall'],['IoU (%)','MAE (km²)','Recall (%)']):
 vals=small[field].to_numpy();xx=np.arange(len(vals));ax.bar(xx,vals,color=[C['base']]+[C['multi'],C['opt'],C['cooc'],C['lee']],width=.7)
 ax.set_xticks(xx,labels,rotation=35,ha='right',fontsize=8);ax.set_ylabel(unit);ax.set_title(title,loc='left',fontweight='semibold')
 for j,v in enumerate(vals):ax.text(j,v+max(vals)*.015,f'{v:.2f}' if field!='area_mae_km2' else f'{v:.4f}',ha='center',fontsize=7)
 ax.set_ylim(0,max(vals)*1.17);ax.grid(axis='y',alpha=.13);ax.set_axisbelow(True)
fig.savefig(RDIR/'Fig_Q1_01_dev_ablation.png',dpi=240);fig.savefig(RDIR/'Fig_Q1_01_dev_ablation.pdf');plt.close(fig)

fig,axes=plt.subplots(1,3,figsize=(13.2,3.7),constrained_layout=True)
for ax,region in zip(axes[:2],['east','west']):
 sub=res[(res.region==region) & (res.model.isin(order))].set_index('model').loc[order]
 ax.barh(labels,sub.iou,color=[C['base']]+[C['multi'],C['opt'],C['cooc'],C['lee']]);ax.invert_yaxis()
 ax.set_xlabel('IoU (%)');ax.set_title(('a' if region=='east' else 'b')+'  '+region.capitalize()+' cluster',loc='left',fontweight='semibold');ax.grid(axis='x',alpha=.14);ax.set_axisbelow(True)
axes[2].scatter(pr[(pr.model=='legacy')].ref_km2,pr[(pr.model=='legacy')].pred_km2,s=12,alpha=.6,c=C['base'],label='Existing RF')
axes[2].scatter(pr[(pr.model=='lee')].ref_km2,pr[(pr.model=='lee')].pred_km2,s=12,alpha=.65,c=C['lee'],label='Enhanced features')
mx=max(pr.ref_km2.max(),pr.pred_km2.max());axes[2].plot([0,mx],[0,mx],'--',color='#666',linewidth=.8);axes[2].set(xlabel='Reference positive area (km²)',ylabel='Predicted positive area (km²)');axes[2].legend(frameon=False,fontsize=8);axes[2].set_title('c  Area correspondence',loc='left',fontweight='semibold')
fig.savefig(RDIR/'Fig_Q1_02_regions_area.png',dpi=240);fig.savefig(RDIR/'Fig_Q1_02_regions_area.pdf');plt.close(fig)

s0=strata_sum[strata_sum.model.isin(['legacy','lee'])];fig,axes=plt.subplots(1,2,figsize=(11.6,3.6),constrained_layout=True)
for ax,model,panel in zip(axes,['legacy','lee'],['a','b']):
 g=s0[s0.model==model].set_index('appearance').loc[CAT_NAMES];x=np.arange(len(g));ax.bar(x,g.fp_km2,color=C['fp'],label='FP area');ax.bar(x,-g.fn_km2,color=C['fn'],label='FN area');ax.axhline(0,color='#333',lw=.75);ax.set_xticks(x,['Dark RGB','Green-dominant','Bright RGB','Other'],rotation=20,ha='right');ax.set_ylabel('Error area (km²)');ax.set_title(panel+'  '+ ('Existing RF' if model=='legacy' else 'Enhanced RF'),loc='left',fontweight='semibold');ax.legend(frameon=False,fontsize=8)
fig.savefig(RDIR/'Fig_Q1_03_rgb_proxy_errors.png',dpi=240);fig.savefig(RDIR/'Fig_Q1_03_rgb_proxy_errors.pdf');plt.close(fig)

imp=pd.DataFrame(importance);featimp=imp[imp.model=='lee'].sort_values('importance',ascending=False).head(12)
fig,ax=plt.subplots(figsize=(7.1,4.6),constrained_layout=True)
ax.barh(featimp.feature.iloc[::-1],featimp.importance.iloc[::-1],color=C['lee']);ax.set(xlabel='Random-forest impurity importance',title='a  Enhanced model: relative feature importances');ax.grid(axis='x',alpha=.14);ax.set_axisbelow(True)
fig.savefig(RDIR/'Fig_Q1_04_importance.png',dpi=240);fig.savefig(RDIR/'Fig_Q1_04_importance.pdf');plt.close(fig)

# Actual before/SAR/ground-truth + current predictions. No illustrative synthetic maps.
exid=list(dict.fromkeys([a[0] for a in EXAMPLES]));fig,axes=plt.subplots(len(exid),5,figsize=(11,2.25*len(exid)),constrained_layout=True,squeeze=False)
for i,idx in enumerate(exid):
 sel={a[1]:a for a in EXAMPLES if a[0]==idx}
 if len(sel)<3:continue
 z=sel['legacy'];o,s,y=z[2],z[3],z[4];p0=sel['legacy'][5];p1=sel['lee'][5]
 images=[o,s,y,p0,p1];titles=['RGB (raw)','Post-event SAR','Reference positive','Existing RF','Enhanced RF']
 for j,(image,title) in enumerate(zip(images,titles)):
  ax=axes[i,j];ax.imshow(image,cmap='gray' if j else None,vmin=0,vmax=255 if j in (0,1) else 1)
  ax.set_title((f'Tile {idx}: ' if j==0 else '')+title,fontsize=8);ax.axis('off')
fig.savefig(RDIR/'Fig_Q1_05_real_examples.png',dpi=180);fig.savefig(RDIR/'Fig_Q1_05_real_examples.pdf');plt.close(fig)

bdf=pd.DataFrame(boot);fig,axes=plt.subplots(1,2,figsize=(11.5,3.6),constrained_layout=True)
ax=axes[0];xx=np.arange(4);yy=bdf.block_mean_MAE_reduction_km2.to_numpy();lo=yy-bdf.bootstrap_low.to_numpy();hi=bdf.bootstrap_high.to_numpy()-yy;ax.errorbar(xx,yy,yerr=[lo,hi],fmt='o',color=C['lee'],capsize=4);ax.axhline(0,color='#777',ls='--');ax.set_xticks(xx,['SAR multi','RGB context','Co-occurrence','Adaptive SAR'],rotation=18,ha='right');ax.set_ylabel('Mean decrease in tile MAE (km²)');ax.set_title('a  Block-resampled uncertainty (95%)',loc='left')
ax=axes[1];u=pr[pr.model=='lee'].copy();u['bin']=pd.cut(u.ref_fraction,[-.000000001,.02,.10,.30,1],labels=['0–2%','2–10%','10–30%','30–100%'],include_lowest=True);d=u.groupby('bin',observed=True).agg(n=('id','size'),MAE=('abs_error_km2','mean'),WMAPE=('abs_error_km2','sum'),REF=('ref_km2','sum'));d['WMAPE']=100*d.WMAPE/d.REF.replace(0,np.nan)
xx=np.arange(len(d));ax.bar(xx,d.MAE,color=C['lee']);ax.set_xticks(xx,[f'{j}\n(n={int(v.n)})' for j,v in d.iterrows()]);ax.set_ylabel('Mean absolute area error (km²)');ax.set_title('b  Error by reference positive fraction',loc='left')
fig.savefig(RDIR/'Fig_Q1_06_spatial_bootstrap_imbalance.png',dpi=240);fig.savefig(RDIR/'Fig_Q1_06_spatial_bootstrap_imbalance.pdf');plt.close(fig)

(RDIR/'run_metadata.json').write_text(json.dumps(dict(run_kind='Development-only exploratory feature ablation',timestamp_utc=pd.Timestamp.now(tz='UTC').isoformat(),
    training_tiles=len(TRAIN),development_tiles=len(DEV),test_tiles_opened=0,sampled_pixels_per_training_tile=args.sample,
    models={'legacy':'stage1 frozen original','new':KINDS},forest_configuration=dict(n_estimators=args.trees,max_depth=12,min_samples_leaf=10,random_state=20261126),
    restrictions=['4th optical sample tagged unassociated alpha, not evidence of NIR', 'SAR is uint8 display grayscale, not calibrated sigma0','Land-cover strata are RGB appearance proxy, NOT land-cover ground truth','Only development set evaluated; previously seen final TEST is never reopened','Do not label Class 1 as newly inundated without verification','Not a new independent test and not an unbiased state-of-the-art claim'],
    runtime_sec=time.time()-start),indent=2,ensure_ascii=False),encoding='utf-8')
print('DONE runtime',round(time.time()-start,1),'sec',flush=True)
