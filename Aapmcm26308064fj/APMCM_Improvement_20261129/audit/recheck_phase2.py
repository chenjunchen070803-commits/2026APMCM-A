"""Independent Phase II OOF/LP/paired-area audit; writes only audit directory."""
from pathlib import Path
import json,hashlib,datetime
import numpy as np,pandas as pd
from scipy.optimize import linprog
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).resolve().parent;P=ROOT/'APMCM_Improvement_20261129/Q2/phase2_exploratory'
load=lambda p:json.loads(p.read_text(encoding='utf8'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
protocol=load(P/'PROTOCOL.json');frozen=load(P/'FROZEN_SELECTION.json');amend=load(P/'UNCERTAINTY_AMENDMENT.json')
assert sha(P/'PROTOCOL.json')=='f88690eefcf821b6e18699275f8015e7329d26619611d522d04351badfdd0203'
assert sha(P/'UNCERTAINTY_AMENDMENT.json')=='29baa53fe15ed791ff7302de7d0c69424fc4f1aefb51999a172e35ad05e72434'
assert sha(P/'FROZEN_SELECTION.json')==(P/'FROZEN_SELECTION.sha256').read_text().split()[0]
assert amend['uncertainty_seed']==20261128 and frozen['uncertainty_seed']==20261128
table=pd.read_csv(P/'fusion_fit_scalar_inputs.csv');oof=pd.read_csv(P/'all13_oof_per_tile.csv');records=load(P/'new_fold_parameters.json')
assert len(table)==57 and table.id.is_unique and len(oof)==13*57
old_protocol=load(P.parent/'PROTOCOL.json');old_candidate=next(c for c in old_protocol['candidates'] if c['id']=='original_regional_L1')
def solve(t,regional,weighted=False):
 params={};den=(t.y+protocol['weighted_L1']['q25_km2']).mean()
 for group in ['east','west'] if regional else ['all']:
  z=t[t.region==group] if group!='all' else t;n=len(z);D=np.column_stack([z.x,z.S]);w=((z.y+protocol['weighted_L1']['q25_km2'])/den).to_numpy() if weighted else np.ones(n)
  lp=linprog(np.r_[0.,0.,w],A_ub=np.r_[np.c_[D,-np.eye(n)],np.c_[-D,-np.eye(n)]],b_ub=np.r_[z.y,-z.y],bounds=[(0,3),(-.2,.2)]+[(0,None)]*n,method='highs');assert lp.success
  params[group]=lp.x[:2]
 return params
def affine(t,params):
 p=np.empty(len(t))
 for group,ab in params.items():
  m=(t.region==group).to_numpy() if group!='all' else np.ones(len(t),bool);p[m]=np.clip(ab[0]*t.x.to_numpy()[m]+ab[1]*t.S.to_numpy()[m],0,t.S.to_numpy()[m])
 return p
diff=0.;weightdiff=0.;coefdiff=0.
for c in protocol['new_candidates']:
 for fold in [1,2,3]:
  train=table[table.fold!=fold];test=table[table.fold==fold];rec=records[c['id']+'/fold'+str(fold)]
  assert len(train)==38 and len(test)==19 and set(rec['train_ids'])==set(train.id) and set(rec['test_ids'])==set(test.id)
  kind=c['kind']
  if kind in ['weighted_L1','half_oldL1_map']:
   params=solve(train,c.get('regional',True),kind=='weighted_L1');pred=affine(test,params)
   for g,ab in params.items():coefdiff=max(coefdiff,float(abs(ab-np.array(rec['spec']['parameters'][g])).max()))
   if kind=='half_oldL1_map':pred=.5*(pred+test.x.to_numpy())
   else:
    diagnostic=rec['diagnostic'];expected=(train.y+protocol['weighted_L1']['q25_km2'])/(train.y+protocol['weighted_L1']['q25_km2']).mean()
    weights=pd.DataFrame(diagnostic['weights']).set_index('id').loc[train.id,'weight'].to_numpy();weightdiff=max(weightdiff,float(abs(expected.to_numpy()-weights).max()));assert set(diagnostic['normalization_ids'])==set(train.id)
  elif kind=='raw_map':pred=test.x.to_numpy()
  elif kind=='RF':pred=test.RF.to_numpy()
  else:pred=.5*(test.x.to_numpy()+test.RF.to_numpy())
  saved=oof[oof.candidate==c['id']].set_index('id').loc[test.id,'A_est_km2'].to_numpy();diff=max(diff,float(abs(pred-saved).max()))
assert diff<1e-8 and coefdiff<1e-8 and weightdiff<1e-12
checks=[]
summary=pd.read_csv(P/'all13_oof_candidate_summary.csv')
for name,z in oof.groupby('candidate'):
 assert len(z)==57 and z.id.is_unique and set(z.id)==set(table.id)
 error=z.A_est_km2-z.A_ref_km2;mae=abs(error).mean();bias=error.mean();rb=z.assign(error=error).groupby('region').error.mean().abs().mean();score=mae+.5*abs(bias)+.5*rb
 r=summary[(summary.estimator==name)&(summary.region=='all')].iloc[0];assert abs(r.selection_score-score)<1e-12
 checks.append(dict(name=name,score=float(score),mae=float(mae),parameters=int(r.parameters)))
winner=sorted(checks,key=lambda r:(round(r['score'],12),r['mae'],r['parameters'],r['name']))[0]['name'];assert winner==frozen['selected']=='regional_zero_sum_bounded'
old=pd.read_csv(P.parent/'oof_per_tile.csv')
carried=oof[oof.candidate.isin(old.candidate.unique())].sort_values(['candidate','id']);old=old.sort_values(['candidate','id']);assert np.array_equal(carried.A_est_km2.to_numpy(),old.A_est_km2.to_numpy())
per=pd.read_csv(P/'all13_final_per_tile.csv');metrics=pd.read_csv(P/'all13_final_metrics.csv');metricdiff=0.;halfdiff=0.
for row in metrics.itertuples():
 t=per[(per.phase==row.phase)&(per.candidate==row.estimator)];t=t[t.region==row.region] if row.region!='all' else t;assert len(t)==row.tiles and t.id.is_unique
 e=t.A_est_km2-t.A_ref_km2
 for k,v in dict(mae_km2=abs(e).mean(),signedBias_km2=e.mean(),totalBias_km2=e.sum(),RAE=abs(e).sum()/t.A_ref_km2.sum(),positive_tile_error_sum_km2=e.clip(lower=0).sum(),negative_tile_error_magnitude_km2=(-e).clip(lower=0).sum()).items():metricdiff=max(metricdiff,float(abs(v-getattr(row,k))))
for phase in ['development','historical']:
 t=per[(per.phase==phase)&(per.candidate=='anchor_half_RF_map')];halfdiff=max(halfdiff,float(abs(t.A_est_km2-.5*(t.A_RF_km2+t.A_map_km2)).max()));assert len(t)=={'development':110,'historical':157}[phase]
assert metricdiff<1e-9 and halfdiff<1e-12
chosen=metrics[(metrics.region=='all')&metrics.estimator.isin(['original_regional_L1','anchor_half_RF_map',winner])].to_dict('records');effects=[]
for phase in ['development','historical']:
 m=metrics[(metrics.region=='all')&(metrics.phase==phase)].set_index('estimator');b=m.loc['original_regional_L1'];h=m.loc['anchor_half_RF_map'];effects.append(dict(phase=phase,MAE_relative_reduction_percent=100*(b.mae_km2-h.mae_km2)/b.mae_km2,absolute_bias_relative_reduction_percent=100*(abs(b.signedBias_km2)-abs(h.signedBias_km2))/abs(b.signedBias_km2)))
protected=[]
for name,rec in load(OUT/'FROZEN_REVIEW_RULES.json')['protected_artifacts'].items():
 if rec['exists']:protected.append(dict(file=name,unchanged=sha(ROOT/name)==rec['sha256']))
assert all(r['unchanged'] for r in protected)
report=dict(status='FIT_ONLY_SELECTION_VERIFIED_REPORTING_POLICY_REQUIRES_DISCLOSURE',checked_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),frozen_selection_sha256=sha(P/'FROZEN_SELECTION.json'),selected=winner,maximum_OOF_prediction_difference=diff,maximum_coefficient_difference=coefdiff,maximum_weight_difference=weightdiff,maximum_metric_reaggregation_difference=metricdiff,maximum_fixed_half_formula_difference=halfdiff,all_13_scores=checks,external_comparison=chosen,fixed_half_relative_effects=effects,protected_artifacts=protected,published_sampler_parity=load(P/'PUBLISHED_SAMPLER_PARITY.json'),interpretation='Original OOF winner remains zero-sum and externally unsuccessful. Fixed half-RF/map is a pre-specified no-fit Phase II candidate and post-audit development-focused reporting option, not the OOF winner or a new blind test. Its development MAE and absolute Bias improve; historical MAE and absolute Bias worsen. The candidate family and reporting policy were introduced after earlier external outcomes were known. No universal Bias improvement is supported.')
(OUT/'Q2_PHASE2_AUDIT.json').write_text(json.dumps(report,indent=2),encoding='utf8')
lines=['# Independent Phase II scalar audit','','All six new recipes, carried seven OOF predictions, fold memberships, weight denominators, score arithmetic and the fixed half-area formula pass independent verification. All 13 original pixel/geographic artifacts remain unchanged.','',f'OOF prediction maximum difference: {diff:.3g}; coefficient: {coefdiff:.3g}; final metric aggregation: {metricdiff:.3g}; fixed-half identity: {halfdiff:.3g}.',f'The frozen winner remains `{winner}`. Its adverse external results remain part of the evidence.','','| Set | Estimator | MAE km² | Bias km² |','|---|---|---:|---:|']
for r in chosen:lines.append(f"| {r['phase']} | {r['estimator']} | {r['mae_km2']:.8f} | {r['signedBias_km2']:+.8f} |")
lines+=['',report['interpretation'],'','Acceptable manuscript wording: “A no-fit equal-weight RF/map area alternative was pre-specified in the exploratory follow-up. It reduced development MAE and absolute Bias, while both historical metrics worsened. We therefore report it as a task-dependent area-balance option alongside the frozen OOF selection.”','', 'The post-audit policy does not retroactively change FROZEN_SELECTION. Any additional residual/grade analysis for this same candidate must be registered as descriptive policy evaluation, retaining unchanged thresholds, residual roles, seeds and adverse coverage outcomes.']
(OUT/'Q2_PHASE2_AUDIT.md').write_text('\n'.join(lines),encoding='utf8');print(json.dumps({k:report[k] for k in ['status','maximum_OOF_prediction_difference','maximum_metric_reaggregation_difference','fixed_half_relative_effects']},indent=2))
