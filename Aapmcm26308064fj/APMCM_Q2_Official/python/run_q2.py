"""Frozen-base Q2: area-oriented fusion and empirical grading uncertainty.
No network/RF retraining, no external imagery, historical test only after freeze.
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','4');os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import argparse,hashlib,json,time,sys
from pathlib import Path
import torch
import numpy as np,pandas as pd,tifffile,joblib
from scipy.ndimage import uniform_filter
from scipy.special import expit,logit
from scipy.optimize import differential_evolution,linprog
from scipy.io import savemat
from sklearn.linear_model import LogisticRegression,LinearRegression
from q2_models import UNet,make_features
ROOT=Path(__file__).resolve().parents[1];PROJECT=ROOT.parent/'APMCM_A'
DATA=PROJECT/'data/attachment1_local';RF_FILE=ROOT/'models/rf22.joblib'
NET_FILES=[ROOT/'models/normalized_unet.pt',ROOT/'models/area_unet.pt']
SPLIT=pd.read_csv(ROOT/'data/spatial_split.csv');SEED=20261128
def sha(path):
 d=hashlib.sha256()
 with open(path,'rb') as f:
  for block in iter(lambda:f.read(1048576),b''):d.update(block)
 return d.hexdigest()
def js(path,obj):Path(path).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=True),encoding='utf-8')
def area_rows(row):
 a=6378137.;e=np.sqrt(1-(1-1/298.257223563)**2);u=np.sin(np.deg2rad(np.linspace(row.north,row.south,257)));F=u/(2*(1-e*e*u*u))+np.arctanh(e*u)/(2*e)
 return a*a*(1-e*e)*np.deg2rad((row.east-row.west)/256)*abs(np.diff(F))/1e6
def cache(phase):
 path=ROOT/'cache'/f'{phase}.npz'
 if path.exists():print('Cache protected',phase,flush=True);return
 frame=SPLIT[SPLIT.split==phase].sort_values('id');assert len(frame)=={'calibration':114,'validation':110,'test':157,'train':551}[phase]
 if phase=='test':assert (ROOT/'results/FROZEN_SELECTION.json').exists(),'Freeze before historical evaluation'
 torch.set_num_threads(4);rf=joblib.load(RF_FILE);rf.n_jobs=3;assert rf.n_features_in_==22
 nets=[]
 for p in NET_FILES:
  z=torch.load(p,map_location='cpu',weights_only=True);net=UNet().to(memory_format=torch.channels_last);net.load_state_dict(z['state_dict']);net.eval();nets.append((net,np.asarray(z['mean'],np.float32),np.asarray(z['std'],np.float32)))
 out={k:[] for k in ['rf','ordinary','area','y','v','w','x']};start=time.monotonic()
 for j,row in enumerate(frame.itertuples()):
  o=tifffile.imread(DATA/row.optical_path);s=tifffile.imread(DATA/row.sar_path);y=tifffile.imread(DATA/row.label_path)==1;v=~(np.all(o==0,2)&(s==255));x=np.dstack([o[:,:,:3],s]);out['y'].append(y);out['v'].append(v);out['w'].append(area_rows(row));out['x'].append(x)
  f=make_features(o,s,'cooc').reshape(-1,22);p=rf.predict_proba(f)[:,list(rf.classes_).index(True)].reshape(256,256).astype('float32');out['rf'].append(p)
  with torch.inference_mode():
   for (net,mu,sd),name in zip(nets,['ordinary','area']):
    a=((x.astype('float32')/255-mu)/sd).transpose(2,0,1)[None];q=net(torch.from_numpy(a.copy()).contiguous(memory_format=torch.channels_last)).sigmoid()[0,0].numpy();out[name].append(q)
  if (j+1)%20==0 or j+1==len(frame):print('Cache',phase,j+1,len(frame),round(time.monotonic()-start,1),'sec',flush=True)
 np.savez_compressed(path,**{k:np.stack(v) for k,v in out.items()},ids=frame.id.to_numpy(),region=frame.region.to_numpy(dtype='U'),grid=frame.grid_column.to_numpy())
 js(ROOT/'logs'/f'cache_{phase}.json',dict(phase=phase,tiles=len(frame),seconds=time.monotonic()-start,sha256=sha(path),rf=sha(RF_FILE),networks=[sha(p) for p in NET_FILES],tie_rule='positive iff score > threshold; exact .5 ties negative, matching Q1 sklearn.predict'))
def load(phase):return dict(np.load(ROOT/'cache'/f'{phase}.npz',allow_pickle=False))
def areas(D,q,t=.5):
 v=D['v'];w=D['w'][:,:,None];hard=(q>t)&v;truth=D['y']&v
 return (w*hard).sum((1,2)),(w*truth).sum((1,2)),(w*v).sum((1,2))
def metrics(D,q,t,model,phase):
 h=q>t;v=D['v'];y=D['y'];w=D['w'][:,:,None];A,R,S=areas(D,q,t);FP=(w*(h&~y&v)).sum((1,2));FN=(w*(~h&y&v)).sum((1,2))
 T=pd.DataFrame(dict(id=D['ids'],region=D['region'],model=model,phase=phase,threshold=t,A_ref_km2=R,A_hard_km2=A,S_km2=S,A_probability_km2=(w*q*v).sum((1,2)),fp_km2=FP,fn_km2=FN,absolute_error_km2=abs(A-R),signed_error_km2=A-R,tp=(h&y&v).sum((1,2)),fp=(h&~y&v).sum((1,2)),fn=(~h&y&v).sum((1,2))))
 assert np.max(abs((A-R)-(FP-FN)))<1e-9
 summaries=[]
 for region in ['all','east','west']:
  Z=T if region=='all' else T[T.region==region];tp,fp,fn=Z[['tp','fp','fn']].sum();r=Z.A_ref_km2.to_numpy();e=Z.absolute_error_km2.to_numpy();nz=r>0
  summaries.append(dict(model=model,phase=phase,region=region,tiles=len(Z),threshold=t,iou=tp/max(1,tp+fp+fn),f1=2*tp/max(1,2*tp+fp+fn),recall=tp/max(1,tp+fn),mae_km2=e.mean(),RAE=e.sum()/r.sum(),median_relative_error=np.median(e[nz]/r[nz]) if nz.any() else np.nan,small_area_mae_km2=e[r<=np.quantile(r,.25)].mean(),fp_km2=Z.fp_km2.sum(),fn_km2=Z.fn_km2.sum(),zero_reference_tiles=int((~nz).sum()),zero_reference_mean_fp_km2=Z.loc[~nz,'A_hard_km2'].mean() if (~nz).any() else np.nan))
 return T,pd.DataFrame(summaries)
def subset(D,mask):return {k:v[mask] for k,v in D.items()}
def split_calibration(C):
 blocks=np.array([f'{r}_column{g}' for r,g in zip(C['region'],C['grid'])]);fit=np.zeros(len(blocks),bool)
 for region in ['east','west']:
  keys=sorted(set(blocks[C['region']==region]));fit|=np.isin(blocks,keys[::2])
 assert fit.sum()>=30 and (~fit).sum()>=30
 pd.DataFrame(dict(id=C['ids'],region=C['region'],spatial_block=blocks,role=np.where(fit,'fusion_fit','residual_only'))).to_csv(ROOT/'data/calibration_roles.csv',index=False)
 return fit,blocks
def search(F,branch):
 y=F['y']&F['v'];v=F['v'];w=F['w'][:,:,None];R=(w*y).sum((1,2));rf=F['rf'];delta=F[branch]-rf;hist=[]
 def calc(theta):
  alpha,tau=theta;h=(rf+alpha*delta>tau)&v;tp=np.count_nonzero(h&y);fp=np.count_nonzero(h&~y);fn=np.count_nonzero(~h&y)
  return float(np.mean(abs((w*h).sum((1,2))-R))),tp/max(1,tp+fp+fn),tp/max(1,tp+fn)
 base=calc([0,.5])
 def evaluate(theta,algorithm,index):
  mae,iou,rec=calc(theta);violation=max(0,base[1]-iou)+max(0,base[2]-rec);hist.append(dict(branch=branch,algorithm=algorithm,evaluation=index,alpha=float(theta[0]),threshold=float(theta[1]),mae_km2=mae,iou=iou,recall=rec,violation=violation));return (violation,mae)
 candidates=[]
 for alg in ['DE','Random','Grid']:
  rng=np.random.default_rng(SEED);points=rng.uniform([0,.25],[1,.75],(128,2));points[0]=[0,.5]
  if alg=='Grid':points=np.array([(a,t) for a in np.linspace(0,1,8) for t in np.linspace(.25,.75,16)]);points[0]=[0,.5]
  if alg=='DE':
   pop=points[:16].copy();values=[evaluate(t,alg,i+1) for i,t in enumerate(pop)];counter=16
   for generation in range(7):
    old=pop.copy();oldvalues=values.copy()
    for i in range(16):
     a,b,c=rng.choice(np.delete(np.arange(16),i),3,False);mut=np.clip(old[a]+.7*(old[b]-old[c]),[0,.25],[1,.75]);cross=rng.random(2)<.9;cross[rng.integers(2)]=True;trial=np.where(cross,mut,old[i]);counter+=1;value=evaluate(trial,alg,counter)
     if value<=oldvalues[i]:pop[i]=trial;values[i]=value
   best=min(range(16),key=lambda j:values[j]);theta=pop[best];value=values[best]
  else:
   values=[evaluate(t,alg,i+1) for i,t in enumerate(points)];best=min(range(128),key=lambda j:values[j]);theta=points[best];value=values[best]
  candidates.append(dict(model=f'{alg}_{branch}',branch=branch,algorithm=alg,alpha=float(theta[0]),threshold=float(theta[1]),fit_violation=value[0],fit_mae=value[1]))
  print('Search',branch,alg,candidates[-1],flush=True)
 return candidates,hist
def fit_affine(x,y,S,regions,regional=False):
 params={}
 for reg in (['east','west'] if regional else ['all']):
  sel=regions==reg if regional else np.ones(len(x),bool);xx=x[sel];yy=y[sel];ss=S[sel];n=len(xx)
  # L1 fit in physical area; slope>=0, normalized-fraction intercept bounded.
  design=np.column_stack([xx,ss]);cost=np.r_[np.zeros(2),np.ones(n)];A=np.r_[np.c_[design,-np.eye(n)],np.c_[-design,-np.eye(n)]];b=np.r_[yy,-yy]
  solution=linprog(cost,A_ub=A,b_ub=b,bounds=[(0,3),(-.2,.2)]+[(0,None)]*n,method='highs');assert solution.success;params[reg]=solution.x[:2].tolist()
 return params
def apply_affine(x,S,regions,params):
 result=np.zeros(len(x))
 for reg,p in params.items():
  mask=regions==reg if reg!='all' else np.ones(len(x),bool);result[mask]=np.clip(p[0]*x[mask]+p[1]*S[mask],0,S[mask])
 return result
def grade(A,S,at,rt):return np.maximum(1+np.searchsorted(at,A,side='right'),1+np.searchsorted(rt,A/S,side='right'))
def training_grade_thresholds():
 rows=[]
 for row in SPLIT[SPLIT.split=='train'].itertuples():
  o=tifffile.imread(DATA/row.optical_path);s=tifffile.imread(DATA/row.sar_path);y=tifffile.imread(DATA/row.label_path)==1;v=~(np.all(o==0,2)&(s==255));w=area_rows(row)[:,None];rows.append((row.id,float((w*y*v).sum()),float((w*v).sum())))
 T=pd.DataFrame(rows,columns=['id','A_ref_km2','S_km2']);T['r_ref']=T.A_ref_km2/T.S_km2;T.to_csv(ROOT/'data/train_grade_reference.csv',index=False)
 return np.quantile(T.A_ref_km2,[.25,.5,.75]),np.quantile(T.r_ref,[.25,.5,.75])
def experiment():
 assert not (ROOT/'results/FROZEN_SELECTION.json').exists(),'Completed selection protected'
 C=load('calibration');D=load('validation');fit,blocks=split_calibration(C);F=subset(C,fit);at,rt=training_grade_thresholds()
 protocol=dict(seed=SEED,calibration_fit_ids=C['ids'][fit].tolist(),residual_only_ids=C['ids'][~fit].tolist(),development_ids=D['ids'].tolist(),optimizers=['DE','Grid','Random'],budget_per_optimizer_per_branch=128,objective='Calibration-fit MAE, lexicographically after IoU/recall shortfall vs22F RF; final map requires development IoU and recall >= RF.',search_bounds=dict(alpha=[0,1],threshold=[.25,.75]),area_thresholds_km2=at.tolist(),fraction_thresholds=rt.tolist(),grade_rule='max(g_A(A),g_r(A/S)); thresholds are train quartiles, not official hazards.',residuals='Only spatially disjoint held-aside calibration blocks; no fitted residuals reused',historical_holdout='Previously inspected157; not used in selection; not new blind test')
 js(ROOT/'data/EXPERIMENT_PROTOCOL.json',protocol)
 configs=[dict(model='RF22',branch='rf',alpha=0,threshold=.5),dict(model='Ordinary_UNet',branch='ordinary',alpha=1,threshold=.5),dict(model='Area_UNet',branch='area',alpha=1,threshold=.5),dict(model='Equal_ordinary',branch='ordinary',alpha=.5,threshold=.5),dict(model='Equal_area',branch='area',alpha=.5,threshold=.5)];history=[]
 for branch in ['ordinary','area']:
  found,records=search(F,branch);configs+=found;history+=records
 pd.DataFrame(history).to_csv(ROOT/'data/search_history.csv',index=False);assert len(history)==768
 tables=[];summary=[];scores={};base=None
 for config in configs:
  q=D['rf']+config['alpha']*(D[config['branch']]-D['rf']);T,S=metrics(D,q,config['threshold'],config['model'],'development');tables.append(T);summary.append(S);scores[config['model']]=q
  if config['model']=='RF22':base=S.iloc[0]
 allSummary=pd.concat(summary,ignore_index=True);pd.concat(tables,ignore_index=True).to_csv(ROOT/'data/development_per_tile.csv',index=False)
 pooled=allSummary[allSummary.region=='all'].copy();pooled['spatial_constraint_met']=(pooled.iou>=base.iou-1e-12)&(pooled.recall>=base.recall-1e-12)
 winner=pooled[pooled.spatial_constraint_met].sort_values(['mae_km2','model']).iloc[0];selected=next(c for c in configs if c['model']==winner.model)
 allSummary.to_csv(ROOT/'data/development_summary.csv',index=False);pooled.to_csv(ROOT/'data/ablation_summary.csv',index=False)
 print('Q1 baseline reproduction',base.to_dict(),flush=True)
 # Exact hard baseline matches the new frozen Q1 before claiming a Q2 gain.
 q1=pd.read_csv(ROOT/'data/q1_baseline_development_summary.csv');expected=q1[(q1.model=='cooc')&(q1.region=='overall')].iloc[0]
 assert abs(base.mae_km2-expected.area_mae_km2)<1e-9 and abs(base.iou*100-expected.iou)<1e-8,'Q1 baseline mismatch'
 cq=C['rf']+selected['alpha']*(C[selected['branch']]-C['rf']);dq=scores[selected['model']];Ch,Cr,Cs=areas(C,cq,selected['threshold']);Dh,Dr,Ds=areas(D,dq,selected['threshold']);Cp=(C['w'][:,:,None]*cq*C['v']).sum((1,2));Dp=(D['w'][:,:,None]*dq*D['v']).sum((1,2));RFh=areas(C,C['rf'])[0];RFd=areas(D,D['rf'])[0];RFp=(C['w'][:,:,None]*C['rf']*C['v']).sum((1,2));RFpd=(D['w'][:,:,None]*D['rf']*D['v']).sum((1,2))
 estimators=[dict(name='Map_hard',kind='hard',params={}),dict(name='Map_probability',kind='probability',params={})]
 predC={'Map_hard':Ch,'Map_probability':Cp};predD={'Map_hard':Dh,'Map_probability':Dp};areaRows=[]
 for source,xc,xd in [('RF_hard',RFh,RFd),('RF_probability',RFp,RFpd),('Map_hard',Ch,Dh),('Map_probability',Cp,Dp)]:
  for regional in [False,True]:
   name=source+('_regional_affine' if regional else '_affine');par=fit_affine(xc[fit],Cr[fit],Cs[fit],C['region'][fit],regional);estimators.append(dict(name=name,kind=source,params=par));predC[name]=apply_affine(xc,Cs,C['region'],par);predD[name]=apply_affine(xd,Ds,D['region'],par)
 for e in estimators:
  a=predD[e['name']];error=abs(a-Dr)
  for region in ['all','east','west']:
   ix=D['region']==region if region!='all' else np.ones(len(a),bool);rr=Dr[ix];ee=error[ix];nz=rr>0;areaRows.append(dict(estimator=e['name'],region=region,tiles=int(ix.sum()),mae_km2=float(ee.mean()),RAE=float(ee.sum()/rr.sum()),median_relative_error=float(np.median(ee[nz]/rr[nz])),small_area_mae_km2=float(ee[rr<=np.quantile(rr,.25)].mean()),signed_bias_km2=float(np.mean(a[ix]-rr))))
 areaTable=pd.DataFrame(areaRows);areaTable.to_csv(ROOT/'data/area_estimator_comparison.csv',index=False);best=areaTable[areaTable.region=='all'].sort_values(['mae_km2','estimator']).iloc[0];estimator=next(e for e in estimators if e['name']==best.estimator)
 frozen=dict(map=selected,area_estimator=estimator,base_rf22_development=base.to_dict(),selected_development_map=winner.to_dict(),selected_development_area=best.to_dict(),protocol_sha256=sha(ROOT/'data/EXPERIMENT_PROTOCOL.json'),model_sha256=dict(rf=sha(RF_FILE),ordinary=sha(NET_FILES[0]),area=sha(NET_FILES[1])),warning='Development-selected; not independent evidence. Calibrated total is not a changed segmentation boundary.')
 js(ROOT/'results/FROZEN_SELECTION.json',frozen)
 unit=pd.DataFrame(dict(id=D['ids'],region=D['region'],A_ref_km2=Dr,S_km2=Ds,A_RF22_hard_km2=RFd,A_map_hard_km2=Dh,A_probability_km2=Dp,A_est_km2=predD[estimator['name']]));unit['r_est']=unit.A_est_km2/unit.S_km2;unit['r_ref']=unit.A_ref_km2/unit.S_km2
 propagate(C,blocks,~fit,Cr,predC[estimator['name']],Cs,D,unit,at,rt,'development')
 unit.to_csv(ROOT/'data/development_area_units.csv',index=False)
 pd.DataFrame(dict(id=C['ids'],region=C['region'],role=np.where(fit,'fusion_fit','residual_only'),block=blocks,A_ref_km2=Cr,S_km2=Cs,A_est_km2=predC[estimator['name']],residual_fraction=(Cr-predC[estimator['name']])/Cs)).to_csv(ROOT/'data/calibration_residuals.csv',index=False)
 # Paired descriptive spatial-block resampling; no event-independent CI claim.
 b=np.array([f'{r}_{g//3}' for r,g in zip(D['region'],D['grid'])]);diff=abs(RFd-Dr)-abs(unit.A_est_km2.to_numpy()-Dr);blockmean=np.array([diff[b==k].mean() for k in sorted(set(b))]);rng=np.random.default_rng(SEED);draws=rng.choice(blockmean,(2000,len(blockmean)),replace=True).mean(1)
 pd.DataFrame(dict(draw=np.arange(1,2001),block_mean_MAE_reduction_km2=draws)).to_csv(ROOT/'data/paired_block_bootstrap.csv',index=False)
 savemat(ROOT/'data/matlab_bundle.mat',dict(A_ref=Dr,S=Ds,A_RF=RFd,A_map=Dh,A_est=unit.A_est_km2.to_numpy(),ids=D['ids'],region=D['region'].astype('U'),area_thresholds=at,fraction_thresholds=rt))
 js(ROOT/'results/EXPERIMENT_COMPLETE.json',dict(complete=True,development_tiles=110,calibration_fit=int(fit.sum()),residual_only=int((~fit).sum()),search_evaluations=768,selected_map=selected['model'],selected_area=estimator['name']))
 print('FROZEN',frozen,flush=True)
def propagate(C,blocks,mask,reference,predicted,support,D,U,at,rt,phase):
 rng=np.random.default_rng(SEED);B=2000;draw=np.zeros((B,len(U)));residual=(reference-predicted)/support;records=[]
 for region in ['east','west']:
  ids=np.flatnonzero(D['region']==region);keys=sorted(set(blocks[mask&(C['region']==region)]));assert keys
  for b in range(B):
   key=keys[rng.integers(len(keys))];bank=residual[mask&(blocks==key)];eps=rng.choice(bank,len(ids),replace=True);draw[b,ids]=np.clip(U.A_est_km2.to_numpy()[ids]+eps*U.S_km2.to_numpy()[ids],0,U.S_km2.to_numpy()[ids])
 grades=grade(draw,U.S_km2.to_numpy()[None],at,rt);lo,hi=np.quantile(draw,[.05,.95],axis=0);gref=grade(U.A_ref_km2.to_numpy(),U.S_km2.to_numpy(),at,rt);gpoint=grade(U.A_est_km2.to_numpy(),U.S_km2.to_numpy(),at,rt)
 U['interval_lower_km2']=lo;U['interval_upper_km2']=hi;U['reference_grade']=gref;U['point_grade']=gpoint
 probs=np.stack([(grades==k).mean(0) for k in range(1,5)],1)
 for k in range(4):U[f'p_level{k+1}']=probs[:,k]
 U['modal_grade']=probs.argmax(1)+1;U['stability']=probs.max(1);U['grade_lower']=grade(lo,U.S_km2.to_numpy(),at,rt);U['grade_upper']=grade(hi,U.S_km2.to_numpy(),at,rt);U['boundary_unstable']=(U.stability<.8)|(U.grade_lower!=U.grade_upper);U['area_interval_covered']=(U.A_ref_km2>=lo)&(U.A_ref_km2<=hi);U['grade_set_covered']=(gref>=U.grade_lower)&(gref<=U.grade_upper)
 for region in ['all','east','west']:
  z=U if region=='all' else U[U.region==region];records.append(dict(phase=phase,region=region,tiles=len(z),point_grade_accuracy=float((z.point_grade==z.reference_grade).mean()),modal_grade_accuracy=float((z.modal_grade==z.reference_grade).mean()),severe_underestimate_rate=float((z.reference_grade-z.point_grade>=2).mean()),area_interval_coverage=float(z.area_interval_covered.mean()),mean_interval_width_km2=float((z.interval_upper_km2-z.interval_lower_km2).mean()),grade_set_coverage=float(z.grade_set_covered.mean()),unstable_fraction=float(z.boundary_unstable.mean()),mean_stability=float(z.stability.mean())))
 pd.DataFrame(records).to_csv(ROOT/'data'/f'{phase}_uncertainty_summary.csv',index=False);pd.DataFrame(dict(reference=gref,predicted=gpoint)).value_counts().rename('count').reset_index().to_csv(ROOT/'data'/f'{phase}_grade_confusion.csv',index=False)
 np.savez_compressed(ROOT/'cache'/f'{phase}_joint_area_draws.npz',draws=draw,ids=U.id.to_numpy())
def apply_selected(D,frozen):
 config=frozen['map'];q=D['rf']+config['alpha']*(D[config['branch']]-D['rf']);hard,reference,support=areas(D,q,config['threshold']);prob=(D['w'][:,:,None]*q*D['v']).sum((1,2));e=frozen['area_estimator']
 if e['kind']=='hard':estimate=hard
 elif e['kind']=='probability':estimate=prob
 else:
  source={'RF_hard':areas(D,D['rf'])[0],'RF_probability':(D['w'][:,:,None]*D['rf']*D['v']).sum((1,2)),'Map_hard':hard,'Map_probability':prob}[e['kind']];estimate=apply_affine(source,support,D['region'],e['params'])
 return q,hard,reference,support,prob,estimate
def historical():
 if (ROOT/'results/HISTORICAL_COMPLETE.json').exists():print('Historical results protected');return
 freezePath=ROOT/'results/FROZEN_SELECTION.json';frozen=json.loads(freezePath.read_text(encoding='utf-8'));freezeHash=sha(freezePath);js(ROOT/'data/HISTORICAL_RUN_PROTOCOL.json',dict(frozen_selection_sha256=freezeHash,selection_performed=False,description='Previously inspected spatial holdout, not a new blind test.'))
 cache('test');H=load('test');C=load('calibration');q,hard,reference,support,prob,estimate=apply_selected(H,frozen);cq,ch,cr,cs,cp,ce=apply_selected(C,frozen)
 roles=pd.read_csv(ROOT/'data/calibration_roles.csv');assert np.array_equal(roles.id,C['ids']);mask=roles.role.to_numpy()=='residual_only';blocks=roles.spatial_block.to_numpy();protocol=json.loads((ROOT/'data/EXPERIMENT_PROTOCOL.json').read_text(encoding='utf-8'));at=np.asarray(protocol['area_thresholds_km2']);rt=np.asarray(protocol['fraction_thresholds'])
 t0,s0=metrics(H,H['rf'],.5,'RF22','historical_inspected');t1,s1=metrics(H,q,frozen['map']['threshold'],frozen['map']['model'],'historical_inspected');pd.concat([t0,t1],ignore_index=True).to_csv(ROOT/'data/historical_per_tile.csv',index=False);pd.concat([s0,s1],ignore_index=True).to_csv(ROOT/'data/historical_summary.csv',index=False)
 U=pd.DataFrame(dict(id=H['ids'],region=H['region'],A_ref_km2=reference,S_km2=support,A_RF22_hard_km2=areas(H,H['rf'])[0],A_map_hard_km2=hard,A_probability_km2=prob,A_est_km2=estimate));U['r_est']=U.A_est_km2/U.S_km2;U['r_ref']=U.A_ref_km2/U.S_km2
 propagate(C,blocks,mask,cr,ce,cs,H,U,at,rt,'historical');U.to_csv(ROOT/'data/historical_area_units.csv',index=False)
 rows=[]
 for region in ['all','east','west']:
  z=U if region=='all' else U[U.region==region];e=abs(z.A_est_km2-z.A_ref_km2);nz=z.A_ref_km2>0;rows.append(dict(region=region,tiles=len(z),mae_km2=e.mean(),RAE=e.sum()/z.A_ref_km2.sum(),median_relative_error=np.median(e[nz]/z.A_ref_km2[nz]),zero_reference_tiles=int((~nz).sum()),zero_reference_mean_estimate=z.loc[~nz,'A_est_km2'].mean() if (~nz).any() else np.nan))
 pd.DataFrame(rows).to_csv(ROOT/'data/historical_area_summary.csv',index=False);assert sha(freezePath)==freezeHash
 js(ROOT/'results/HISTORICAL_COMPLETE.json',dict(complete=True,tiles=157,frozen_selection_sha256=freezeHash,no_reselection=True));print('HISTORICAL',s0.iloc[0].to_dict(),s1.iloc[0].to_dict(),rows[0],flush=True)
def verify():
 checks={};protocol=json.loads((ROOT/'data/EXPERIMENT_PROTOCOL.json').read_text(encoding='utf-8'));frozen=json.loads((ROOT/'results/FROZEN_SELECTION.json').read_text(encoding='utf-8'))
 assert len(set(protocol['calibration_fit_ids'])&set(protocol['residual_only_ids']))==0
 assert len(protocol['calibration_fit_ids'])+len(protocol['residual_only_ids'])==114
 for p,name in [(RF_FILE,'rf'),(NET_FILES[0],'ordinary'),(NET_FILES[1],'area')]:assert sha(p)==frozen['model_sha256'][name]
 history=pd.read_csv(ROOT/'data/search_history.csv');assert history.groupby(['branch','algorithm']).size().eq(128).all();assert len(history)==768
 for phase in ['development','historical']:
  file=ROOT/'data'/f'{phase}_area_units.csv'
  if not file.exists():continue
  U=pd.read_csv(file);assert np.allclose(U[[f'p_level{k}' for k in range(1,5)]].sum(1),1,atol=1e-12);assert (U.A_est_km2>=0).all() and (U.A_est_km2<=U.S_km2+1e-10).all();assert np.allclose(U.r_est,U.A_est_km2/U.S_km2)
  D=load('validation' if phase=='development' else 'test');q,a,r,s,p,e=apply_selected(D,frozen);assert np.max(abs(e-U.A_est_km2))<1e-9 and np.max(abs(r-U.A_ref_km2))<1e-9
  T=pd.read_csv(ROOT/'data'/f'{phase}_per_tile.csv');assert np.max(abs(T.signed_error_km2-(T.fp_km2-T.fn_km2)))<1e-9
  checks[phase]=dict(tiles=len(U),max_area_identity_error=float(np.max(abs(T.signed_error_km2-(T.fp_km2-T.fn_km2)))),grade_probabilities_sum_to_one=True)
 # Transparent grading threshold sensitivity without selection.
 U=pd.read_csv(ROOT/'data/development_area_units.csv');at=np.array(protocol['area_thresholds_km2']);rt=np.array(protocol['fraction_thresholds']);original=grade(U.A_est_km2.to_numpy(),U.S_km2.to_numpy(),at,rt);rows=[]
 for factor in [.8,1,1.2]:
  predicted=grade(U.A_est_km2.to_numpy(),U.S_km2.to_numpy(),at*factor,rt*factor);reference=grade(U.A_ref_km2.to_numpy(),U.S_km2.to_numpy(),at*factor,rt*factor);rows.append(dict(threshold_factor=factor,changed_fraction=float((predicted!=original).mean()),agreement_with_reference_rule=float((predicted==reference).mean())))
 pd.DataFrame(rows).to_csv(ROOT/'data/threshold_sensitivity.csv',index=False)
 checks['source_models_unchanged']=True;checks['calibration_roles_disjoint']=True;checks['search_equal_budget']=True;checks['passed']=True;js(ROOT/'results/VERIFICATION.json',checks);print(checks,flush=True)
def main():
 global DATA
 p=argparse.ArgumentParser();p.add_argument('--phase',choices=['cache','experiment','historical','verify','all'],default='all');p.add_argument('--dataset-root',type=Path,default=DATA);a=p.parse_args();DATA=a.dataset_root
 if a.phase in ['cache','all']:
  for phase in ['calibration','validation']:cache(phase)
 if a.phase in ['experiment','all']:
  if a.phase=='all' and (ROOT/'results/FROZEN_SELECTION.json').exists():print('Frozen selection protected; no refit or reselection',flush=True)
  else:experiment()
 if a.phase in ['historical','all']:historical()
 if a.phase in ['verify','all']:verify()
if __name__=='__main__':main()
