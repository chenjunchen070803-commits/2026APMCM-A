"""Independent fit-role, LP, OOF-score and external-metric audit; no model import."""
from pathlib import Path
import json,hashlib,datetime
import numpy as np
import pandas as pd
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'APMCM_Improvement_20261129';P=BASE/'Q2';OUT=BASE/'audit'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
load=lambda p:json.loads(p.read_text(encoding='utf8'))
protocol=load(P/'PROTOCOL.json');freeze=load(P/'FROZEN_SELECTION.json')
assert sha(P/'PROTOCOL.json')==load(OUT/'FROZEN_REVIEW_RULES.json')['protocols']['Q2/PROTOCOL.json']
assert sha(P/'FROZEN_SELECTION.json')==(P/'FROZEN_SELECTION.sha256').read_text().split()[0]
roles=pd.read_csv(ROOT/'APMCM_Q2_Official/data/calibration_roles.csv')
table=pd.read_csv(P/'fusion_fit_scalar_inputs.csv');membership=pd.read_csv(P/'fit_and_fold_membership.csv')
assert roles.id.is_unique and len(roles)==114 and roles.role.value_counts().to_dict()=={'fusion_fit':57,'residual_only':57}
assert set(table.id)==set(roles[roles.role=='fusion_fit'].id) and set(table.id).isdisjoint(roles[roles.role=='residual_only'].id)
assert table.id.is_unique and len(table)==57 and table.id.tolist()==membership.id.tolist()
for reg,cols in [('east',[29,31,33]),('west',[31,33,35])]:
 assert sorted(table[table.region==reg].column.unique())==cols
 for fold,col in enumerate(cols,1):assert (table.loc[(table.region==reg)&(table.column==col),'fold']==fold).all()
# Recreate raw map/reference/support totals from the frozen calibration cache.
old=load(ROOT/'APMCM_Q2_Official/results/FROZEN_SELECTION.json');maximum_raw_error=0.
with np.load(ROOT/'APMCM_Q2_Official/cache/calibration.npz',allow_pickle=False)as z:
 lookup={int(v):i for i,v in enumerate(z['ids'])};ix=np.array([lookup[int(v)]for v in table.id])
 q=z['rf'][ix]+old['map']['alpha']*(z['area'][ix]-z['rf'][ix]);valid=z['v'][ix];w=z['w'][ix,:,None]
 raw=[(w*((q>old['map']['threshold'])&valid)).sum((1,2)),(w*(z['y'][ix]&valid)).sum((1,2)),(w*valid).sum((1,2))]
 for col,a in zip(['x','y','S'],raw):maximum_raw_error=max(maximum_raw_error,float(np.max(np.abs(table[col]-a))))
assert maximum_raw_error<1e-10
def fit(frame,c):
 result={}
 for region in ['east','west']if c['regional']else['all']:
  t=frame[frame.region==region]if region!='all'else frame;n=len(t);A=np.column_stack([t.x,t.S]);y=t.y.to_numpy();S=t.S.to_numpy();extra=int(c['penalty']>0);nv=n+2+extra
  lhs=[];rhs=[]
  for sign in [1,-1]:
   m=np.zeros((n,nv));m[:,:2]=sign*A;m[:,2:2+n]=-np.eye(n);lhs.append(m);rhs.append(sign*y)
  if c['bounded_fit']:
   m=np.zeros((n,nv));m[:,:2]=A;lhs.extend([m,-m]);rhs.extend([S,np.zeros(n)])
  if extra:
   m=np.zeros((2,nv));m[0,:2]=A.sum(0);m[1,:2]=-A.sum(0);m[:,-1]=-1;lhs.append(m);rhs.append(np.array([y.sum(),-y.sum()]))
  eq=np.zeros((1,nv))if c['zero_sum']else None
  if eq is not None:eq[0,:2]=A.sum(0)
  loss=np.r_[0.,0.,np.ones(n),[c['penalty']]if extra else[]]
  r=linprog(loss,A_ub=np.vstack(lhs),b_ub=np.concatenate(rhs),A_eq=eq,b_eq=[y.sum()]if eq is not None else None,bounds=[(0,3),(-.2,.2)]+[(0,None)]*(nv-2),method='highs');assert r.success
  result[region]=r.x[:2]
 return result
def predict(t,param):
 pred=np.empty(len(t))
 for region,ab in param.items():
  mask=(t.region==region).to_numpy()if region!='all'else np.ones(len(t),bool)
  pred[mask]=np.clip(ab[0]*t.x.to_numpy()[mask]+ab[1]*t.S.to_numpy()[mask],0,t.S.to_numpy()[mask])
 return pred
oof=pd.read_csv(P/'oof_per_tile.csv');coeff=load(P/'candidate_coefficients.json');checks=[];max_pred_error=0.;max_coefficient_error=0.;zero_sum_max=0.
for candidate in protocol['candidates']:
 name=candidate['id'];rows=oof[oof.candidate==name];assert len(rows)==57 and rows.id.is_unique and set(rows.id)==set(table.id)
 preds=np.empty(57)
 for fold in [1,2,3]:
  train=table[table.fold!=fold];test=table[table.fold==fold];assert len(train)==38 and len(test)==19
  record=coeff[f'{name}/fold{fold}'];assert set(record['train_ids'])==set(train.id)and set(record['test_ids'])==set(test.id)and set(record['train_ids']).isdisjoint(record['test_ids'])
  params=fit(train,candidate);pred=predict(test,params);preds[table.fold==fold]=pred
  stored=rows.set_index('id').loc[test.id,'A_est_km2'].to_numpy();max_pred_error=max(max_pred_error,float(np.max(np.abs(pred-stored))))
  for group,ab in params.items():max_coefficient_error=max(max_coefficient_error,float(np.max(np.abs(ab-record['parameters'][group]))))
  if candidate['zero_sum']:
   trpred=predict(train,params)
   for group in ['east','west']if candidate['regional']else['all']:
    m=(train.region==group).to_numpy()if group!='all'else np.ones(len(train),bool);zero_sum_max=max(zero_sum_max,float(abs((trpred-train.y.to_numpy())[m].sum())))
 error=preds-table.y.to_numpy();mae=float(abs(error).mean());bias=float(error.mean());regional=[float(error[(table.region==reg).to_numpy()].mean())for reg in ['east','west']]
 score=mae+.5*abs(bias)+.5*np.mean(np.abs(regional));checks.append(dict(candidate=name,OOF_MAE=mae,OOF_signed_bias=bias,OOF_score=float(score),parameters=candidate['parameters'],score_rounded=round(float(score),12)))
 full=fit(table,candidate)
 for group,ab in full.items():max_coefficient_error=max(max_coefficient_error,float(np.max(np.abs(ab-coeff[name]['parameters'][group]))))
 if candidate['zero_sum']:
  e=predict(table,full)-table.y.to_numpy()
  for group in ['east','west']if candidate['regional']else['all']:
   m=(table.region==group).to_numpy()if group!='all'else np.ones(57,bool);zero_sum_max=max(zero_sum_max,float(abs(e[m].sum())))
assert max_pred_error<1e-8 and max_coefficient_error<1e-8 and zero_sum_max<1e-8
selected=sorted(checks,key=lambda r:(r['score_rounded'],r['OOF_MAE'],r['parameters'],r['candidate']))[0]['candidate'];assert selected==freeze['selected']
per=pd.read_csv(P/'final_per_tile.csv');summary=pd.read_csv(P/'all_candidate_final_metrics.csv');metric_error=0.
for row in summary.itertuples():
 t=per[(per.phase==row.phase)&(per.estimator==row.estimator)]
 if row.region!='all':t=t[t.region==row.region]
 assert len(t)==row.tiles and t.id.is_unique
 e=t.A_est_km2.to_numpy()-t.A_ref_km2.to_numpy();values={'mae_km2':np.abs(e).mean(),'signedBias_km2':e.mean(),'totalBias_km2':e.sum(),'reference_sum_km2':t.A_ref_km2.sum(),'prediction_sum_km2':t.A_est_km2.sum(),'RAE':np.abs(e).sum()/t.A_ref_km2.sum(),'positive_tile_error_sum_km2':np.maximum(e,0).sum(),'negative_tile_error_magnitude_km2':np.maximum(-e,0).sum()}
 for key,value in values.items():metric_error=max(metric_error,float(abs(value-getattr(row,key))))
assert metric_error<1e-9
external=summary[(summary.region=='all')&summary.estimator.isin(['original_regional_L1',selected])].to_dict(orient='records')
rules=load(OUT/'FROZEN_REVIEW_RULES.json');protected=[]
for name,record in rules['protected_artifacts'].items():
 if record['exists']:protected.append(dict(file=name,unchanged=sha(ROOT/name)==record['sha256']))
assert all(x['unchanged']for x in protected)
report=dict(status='METHOD_PROTOCOL_PASS_EXTERNAL_BIAS_IMPROVEMENT_NOT_SUPPORTED',checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),protocol_sha256=sha(P/'PROTOCOL.json'),selected_file_sha256=sha(P/'FROZEN_SELECTION.json'),selected=selected,fit_rows=57,residual_rows=57,folds=3,per_fold_train=38,per_fold_test=19,maximum_raw_cache_total_difference=maximum_raw_error,maximum_independent_OOF_prediction_difference=max_pred_error,maximum_independent_coefficient_difference=max_coefficient_error,maximum_bounded_zero_sum_fitting_residual=zero_sum_max,maximum_external_metric_reaggregation_error=metric_error,independent_OOF_checks=checks,external_old_vs_selected=external,protected_artifacts=protected,interpretation='Selection complies with fit-only spatial OOF and old-anchor refitting. The selected zero-sum recipe improves fit-OOF balance but worsens development MAE and absolute bias and historical absolute bias; it should not be presented as a demonstrated external bias fix. Historical MAE improvement is retained as its specific positive result.',data_reuse='The existing pixel model was selected using historical development data; this follow-up does not make the whole pipeline blind or externally independent.',scope='Independent arithmetic and LP re-solves from frozen scalar inputs; no original model import, image retraining or manuscript edit.')
(OUT/'Q2_PHASE1_AUDIT.json').write_text(json.dumps(report,indent=2),encoding='utf8')
lines=['# Independent Phase I scalar-calibration audit','','**Protocol passes; external Bias improvement is not supported.**','',f'All 57 fitting IDs and disjoint residual roles match the original role file. Three spatial folds hold out 19 complete-column tiles and fit 38, including refitting the old L1 anchor. Raw map/reference/support totals match original calibration-cache arithmetic within {maximum_raw_error:.3g}.',f'Independent LP re-solves reproduce all seven candidate OOF values (maximum prediction difference {max_pred_error:.3g}) and coefficients ({max_coefficient_error:.3g}). Bounded zero-sum fitting residuals are at most {zero_sum_max:.3g}. The frozen score chooses `{selected}`; no development or historical row enters this calculation.','', '| Set | Estimator | MAE | signed Bias |','|---|---|---:|---:|']
for r in external:lines.append(f"| {r['phase']} | {r['estimator']} | {r['mae_km2']:.8f} | {r['signedBias_km2']:+.8f} |")
lines+=['','The new recipe worsens both development MAE and absolute Bias. Historical MAE improves but absolute Bias worsens. Training zero-sum balance does not transport automatically to a different area/error distribution. Preserve this negative result and the original scalar baseline; do not reselect a development-favorable candidate from the diagnostic table.','',f'All final scalar metrics were independently reaggregated from per-tile errors (maximum difference {metric_error:.3g}). All 13 protected pixel/geographic/downstream artifacts remain byte-identical. The new scalar estimator is a separate sidecar, not a change to Q3 masks or Q4/Q5 inputs.']
(OUT/'Q2_PHASE1_AUDIT.md').write_text('\n'.join(lines),encoding='utf8')
print(json.dumps({k:report[k]for k in ['status','selected','maximum_independent_OOF_prediction_difference','maximum_bounded_zero_sum_fitting_residual','maximum_external_metric_reaggregation_error']},indent=2))
