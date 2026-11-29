"""Independently reproduce five existing policies' matched residual envelopes."""
from pathlib import Path
import json,hashlib,datetime
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];P=ROOT/'APMCM_Improvement_20261129/Q2/phase2_exploratory';O=P/'policy_evaluation';OUT=Path(__file__).resolve().parent
load=lambda p:json.loads(p.read_text(encoding='utf8'));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
policy=load(P/'REPORTING_POLICY.json');freeze=load(P/'FROZEN_SELECTION.json');bounds=load(ROOT/'APMCM_Q2_Official/data/EXPERIMENT_PROTOCOL.json')
assert sha(P/'FROZEN_SELECTION.json')==policy['phase2_frozen_selection_sha256'] and freeze['selected']=='regional_zero_sum_bounded'
res=pd.read_csv(P/'residual_only_scalar_inputs.csv').sort_values('id').reset_index(drop=True);roles=pd.read_csv(ROOT/'APMCM_Q2_Official/data/calibration_roles.csv');assert set(res.id)==set(roles[roles.role=='residual_only'].id) and len(res)==57
def pred(t,s):
 if s['kind']=='raw_map':return t.x.to_numpy()
 if s['kind']=='RF':return t.RF.to_numpy()
 if s['kind']=='half_RF_map':return .5*(t.x.to_numpy()+t.RF.to_numpy())
 out=np.empty(len(t))
 for r,ab in s['parameters'].items():
  m=(t.region==r).to_numpy() if r!='all' else np.ones(len(t),bool);out[m]=np.clip(ab[0]*t.x.to_numpy()[m]+ab[1]*t.S.to_numpy()[m],0,t.S.to_numpy()[m])
 return out
def grade(a,s):return np.maximum(1+np.searchsorted(bounds['area_thresholds_km2'],a,side='right'),1+np.searchsorted(bounds['fraction_thresholds'],a/s,side='right'))
z=np.load(O/'joint_area_draws.npz');units=pd.read_csv(O/'uncertainty_per_tile.csv');names=z['estimator_ids'].tolist();assert names==policy['comparators'];maxdraw=0.;maxendpoint=0.;probmax=0.;records=[]
for phase in ['development','historical']:
 table=pd.read_csv(ROOT/f'APMCM_Q2_Official/data/{phase}_area_units.csv').sort_values('id').rename(columns={'A_ref_km2':'y','S_km2':'S','A_map_hard_km2':'x','A_RF22_hard_km2':'RF'}).reset_index(drop=True);assert np.array_equal(table.id,z[phase+'_ids'])
 for j,name in enumerate(names):
  s=freeze['candidates'][name];p=pred(table,s);eps=(res.y.to_numpy()-pred(res,s))/res.S.to_numpy();draw=np.zeros((2000,len(table)));rng=np.random.default_rng(20261128)
  for region in ['east','west']:
   ids=np.flatnonzero(table.region==region);banks=sorted(set(res.loc[res.region==region,'spatial_block']))
   for b in range(2000):
    bank=banks[int(rng.integers(len(banks)))];values=eps[(res.region==region)&(res.spatial_block==bank)];draw[b,ids]=np.clip(p[ids]+table.S.to_numpy()[ids]*rng.choice(values,len(ids),replace=True),0,table.S.to_numpy()[ids])
  maxdraw=max(maxdraw,float(abs(draw-z[phase][:,:,j]).max()));saved=units[(units.phase==phase)&(units.estimator==name)].set_index('id').loc[table.id];lo,hi=np.quantile(draw,[.05,.95],axis=0);maxendpoint=max(maxendpoint,float(abs(lo-saved.interval_lower_km2).max()),float(abs(hi-saved.interval_upper_km2).max()))
  g=grade(draw,table.S.to_numpy()[None]);prob=np.stack([(g==k).mean(0) for k in [1,2,3,4]],1);probmax=max(probmax,float(abs(prob-saved[['p_level1','p_level2','p_level3','p_level4']].to_numpy()).max()));truth=grade(table.y.to_numpy(),table.S.to_numpy());point=grade(p,table.S.to_numpy());modal=prob.argmax(1)+1
  assert np.array_equal(truth,saved.reference_grade) and np.array_equal(point,saved.point_grade) and np.array_equal(modal,saved.modal_grade)
  flags=(lo<=table.y)&(table.y<=hi);unstable=(prob.max(1)<.8)|(grade(lo,table.S.to_numpy())!=grade(hi,table.S.to_numpy()));assert np.array_equal(flags,saved.area_interval_covered) and np.array_equal(unstable,saved.boundary_unstable)
  records.append(dict(phase=phase,estimator=name,coverage=float(flags.mean()),point_grade_accuracy=float((truth==point).mean()),modal_grade_accuracy=float((truth==modal).mean()),review_fraction=float(unstable.mean())))
assert maxdraw<1e-10 and maxendpoint<1e-10 and probmax<1e-12
report=dict(status='MATCHED_RESIDUAL_DIAGNOSTICS_PASS_REPORTING_NOT_RESELECTION',checked_at_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),policy_sha256=sha(P/'REPORTING_POLICY.json'),selected_file_sha256=sha(P/'FROZEN_SELECTION.json'),maximum_independent_draw_difference_km2=maxdraw,maximum_interval_endpoint_difference_km2=maxendpoint,maximum_grade_probability_difference=probmax,draws_per_policy_per_set=2000,policies=5,results=records,interpretation='Half-RF/map gives development interval coverage88.18% and historical86.62%; these are empirical nominal90% envelopes. Point-grade accuracy is77.27% development and68.79% historical, with modal80.91% and75.80%. This sidecar describes already specified scalar policies after examining external results; it neither changes the OOF winner nor establishes a new segmentation mask or local target accuracy.')
(OUT/'Q2_REPORTING_POLICY_AUDIT.json').write_text(json.dumps(report,indent=2),encoding='utf8');(OUT/'Q2_REPORTING_POLICY_AUDIT.md').write_text('# Fixed-half reporting-policy uncertainty audit\n\n'+report['interpretation']+f'\n\nIndependent reconstruction of all10 policy/set combinations uses only57 residual-only calibration rows, region/column-block sampling, fixedseed20261128 and unchanged training-grade thresholds. Maximum draw difference {maxdraw:.3g}; interval endpoint {maxendpoint:.3g}; grade-probability {probmax:.3g}. Reference/point/modal grades, coverage flags and boundary flags all match exactly.\n',encoding='utf8');print(json.dumps({k:report[k] for k in ['status','maximum_independent_draw_difference_km2','maximum_interval_endpoint_difference_km2']},indent=2))
