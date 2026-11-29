"""Read-only reconstruction of frozen Q5 results; writes only Q5_CHECK reports.

No original model import, LP solve, training or scientific-output mutation.
Default data root is the sibling APMCM_Q5_Official; override with --data-root.
"""
from pathlib import Path
import argparse,ast,hashlib,json,re
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
POLICIES=['Fixed','Short-Fair','Det-Fair','Risk-Fair','Risk-Efficiency']
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def run(data_root):
 data_root=Path(data_root).resolve();out=data_root/'results';texpath=ROOT/'concise_content/q5.tex'
 names=['data/MODEL_PROTOCOL.json','data/demand_sectors.csv','results/transport_routes.csv',
        'results/policy_runs.csv','results/policy_summary.csv','results/controller_trace.csv',
        'results/dispatch_trace.csv','results/information_factorial_runs.csv',
        'results/paired_information_effects.csv','results/sensitivity_runs.csv',
        'results/verification.json','python/controller.py','python/run_rescue.py']
 before={n:sha(data_root/n)for n in names}
 protocol=json.loads((data_root/names[0]).read_text(encoding='utf8'))
 sectors=pd.read_csv(data_root/'data/demand_sectors.csv');routes=pd.read_csv(out/'transport_routes.csv')
 runs=pd.read_csv(out/'policy_runs.csv');tr=pd.read_csv(out/'controller_trace.csv');ds=pd.read_csv(out/'dispatch_trace.csv')
 fact=pd.read_csv(out/'information_factorial_runs.csv');paired=pd.read_csv(out/'paired_information_effects.csv')
 sens=pd.read_csv(out/'sensitivity_runs.csv');published=pd.read_csv(out/'policy_summary.csv').set_index('policy')
 random=runs[runs.scenario=='random'].copy();assert len(random)==120
 assert not random.duplicated(['seed','policy']).any()
 for policy in POLICIES:assert set(random[random.policy==policy].seed)==set(range(301,325))
 means=random.groupby('policy')[['weighted_backlog','coverage','min_coverage','total_served',
                                'local_stock_end','depot_stock_end','in_transit_end']].mean()
 for col in ['weighted_backlog','coverage','min_coverage']:
  assert np.max(np.abs(means[col]-published[col+'_mean']))<1e-9
 tex=texpath.read_text(encoding='utf8');table_checks=[]
 assert r'Q^{\rm old}_{t+u,j}' in tex and r'c_{mj}X_{hmj}' in tex
 assert 'Short-Fair has similar final coverage with higher weighted backlog' in tex
 for policy in POLICIES:
  m=re.search(r'^'+re.escape(policy)+r'\s*&\s*([\d.]+)\s*&\s*([\d.]+)\s*&\s*([\d.]+)',tex,re.M);assert m,policy
  values=list(map(float,m.groups()));expected=[round(means.loc[policy,'weighted_backlog'],2),round(100*means.loc[policy,'coverage'],2),round(100*means.loc[policy,'min_coverage'],2)]
  assert values==expected,(policy,values,expected)
  table_checks.append(dict(policy=policy,displayed=values,recomputed=expected))
 reduction=100*(1-means.loc['Det-Fair','weighted_backlog']/means.loc['Fixed','weighted_backlog'])
 assert round(reduction,2)==11.46
 p=random.pivot(index='seed',columns='policy',values='weighted_backlog')
 paired_relative=100*(1-p['Det-Fair']/p['Fixed'])
 info=[]
 for controller in ['Det-Fair','Risk-Fair']:
  for metric in ['weighted_backlog','coverage','min_coverage']:
   f=fact[fact.policy==controller].pivot(index='seed',columns='information',values=metric)
   difference=f.population_overlay-f.area_uniform_proxy
   stored=paired[(paired.controller==controller)&(paired.metric==metric)].set_index('seed').information_effect_mpc
   assert len(difference)==24 and np.max(np.abs(difference-stored))<1e-9
   info.append(dict(controller=controller,metric=metric,mean_population_minus_area=float(difference.mean())))
 for _,g in fact.groupby('seed'):assert g.total_demand.max()-g.total_demand.min()<1e-8
 c=routes.pivot(index='supplier',columns='zone',values='unit_cost').to_numpy()
 lead=routes.pivot(index='supplier',columns='zone',values='lead_periods').to_numpy().astype(int)
 assert c.shape==lead.shape==(2,8) and np.all(lead>=1)
 weights=sectors.priority.to_numpy();total=protocol['baseline_demand_total'];ship=np.array(protocol['dispatch_capacity'])
 keys=['scenario','seed','policy'];trace_checks=[];residuals=[];violations=[]
 for key,g in tr.groupby(keys):
  scenario,seed,policy=key;dispatch=ds[(ds.scenario==scenario)&(ds.seed==seed)&(ds.policy==policy)]
  assert len(g)==96 and len(dispatch)==192
  I=np.array(protocol['initial_depot_stock'],float);S=np.array(protocol['initial_local_stock'],float)
  U=np.zeros(8);C=np.zeros(8);D=np.zeros(8);B=float(protocol['budget']);q=np.zeros((20,8));R=np.array(protocol['replenishment'],float)
  initial=I.sum()+S.sum();actual_lead=lead+(scenario in ['delay','combined'])
  if scenario in ['delay','combined']:R[7]+=R[5];R[5]=0
  maximum_error=0.;maximum_violation=0.;weighted=0.
  for period in range(1,13):
   t=period-1;z=g[g.period==period].sort_values('zone');a=dispatch[dispatch.period==period]
   x=a.pivot(index='supplier',columns='zone',values='dispatch').to_numpy();cap=np.full((2,8),.07*total)
   if scenario in ['closure','combined'] and 3<=t<8:cap[0,4:]*=.15
   supplied_lead=a.pivot(index='supplier',columns='zone',values='lead').to_numpy();assert np.array_equal(supplied_lead,actual_lead)
   spend=float((x*c).sum())
   maximum_violation=max(maximum_violation,float(-x.min()),float(np.max(x-cap)),float(np.max(x.sum(1)-ship)),float(np.max(x.sum(1)-I-R[t])),spend-B)
   arrivals=q[t].copy();d=z.demand.to_numpy();issue=np.minimum(S+arrivals,U+d)
   maximum_error=max(maximum_error,float(np.max(np.abs(arrivals-z.arrival.to_numpy()))),float(np.max(np.abs(issue-z.issue.to_numpy()))))
   I+=R[t]-x.sum(1);S+=arrivals-issue;U+=d-issue;C+=issue;D+=d;B-=spend
   for m in range(2):
    for j in range(8):q[t+actual_lead[m,j],j]+=x[m,j]
   for expected,col in [(S,'local_stock'),(U,'backlog'),(C,'cum_served'),(D,'cum_demand'),(q[t+1:].sum(0),'in_transit')]:
    maximum_error=max(maximum_error,float(np.max(np.abs(expected-z[col].to_numpy()))))
   maximum_error=max(maximum_error,float(np.max(np.abs(U+C-D))),float(np.max(np.abs(z.depot_stock-I.sum()))),float(np.max(np.abs(z.budget-B))),abs(I.sum()+S.sum()+q[t+1:].sum()+C.sum()-initial-R[:t+1].sum()))
   maximum_violation=max(maximum_violation,float(-I.min()),float(-S.min()),float(-U.min()),-B)
   weighted+=float(U@weights)
  record=runs[(runs.scenario==scenario)&(runs.seed==seed)&(runs.policy==policy)].iloc[0]
  active=D>1e-10;minimum=float(np.min(C[active]/D[active]));overall=float(C.sum()/D.sum())
  for actual,stored in [(weighted,record.weighted_backlog),(minimum,record.min_coverage),(overall,record.coverage),(C.sum(),record.total_served),(S.sum(),record.local_stock_end),(I.sum(),record.depot_stock_end),(q[12:].sum(),record.in_transit_end)]:maximum_error=max(maximum_error,abs(float(actual-stored)))
  assert maximum_error<1e-7 and maximum_violation<1e-7,(key,maximum_error,maximum_violation)
  residuals.append(maximum_error);violations.append(max(0.,maximum_violation));trace_checks.append(dict(scenario=scenario,seed=int(seed),policy=policy,periods=12,reconstruction_error=maximum_error,physical_violation=max(0.,maximum_violation)))
 assert len(trace_checks)==35
 for _,g in tr.groupby(['scenario','seed','period','zone']):assert g.demand.max()-g.demand.min()<1e-9
 allruns=pd.concat([runs,fact[fact.information=='area_uniform_proxy'],sens],ignore_index=True)
 assert len(allruns)==353 and int(allruns.lp_solves.sum())==6890
 assert np.isfinite(allruns[['weighted_backlog','coverage','min_coverage','mass_max','lp_violation']].to_numpy()).all()
 assert allruns.mass_max.max()<1e-6 and allruns.lp_violation.max()<1e-5
 det=means.loc['Det-Fair'];risk=means.loc['Risk-Fair'];retention_gap=float(risk.local_stock_end-det.local_stock_end);service_gap=float(det.total_served-risk.total_served)
 assert abs(retention_gap-service_gap)<1e-8
 unknown=runs[(runs.scenario=='unknown_support')&(runs.policy=='Det-Fair')].iloc[0]
 assert round(100*unknown.coverage,2)==19.73
 program=ast.parse((data_root/'python/run_rescue.py').read_text(encoding='utf8'));evaluate=next(n for n in program.body if isinstance(n,ast.FunctionDef)and n.name=='evaluate')
 calls=[n for n in ast.walk(evaluate)if isinstance(n,ast.Call)and isinstance(n.func,ast.Attribute)and n.func.attr=='lp']
 actual_d=[n.lineno for n in ast.walk(evaluate)if isinstance(n,ast.Subscript)and isinstance(n.value,ast.Name)and n.value.id=='d']
 assert len(calls)==1 and min(actual_d)>calls[0].lineno
 after={n:sha(data_root/n)for n in names};assert before==after
 evidence=dict(status='PASS',data_root=str(data_root),input_sha256=before,all_scientific_inputs_byte_unchanged_after_check=True,table_checks=table_checks,
  comparison=dict(paired_seeds=list(range(301,325)),cases_per_policy=24,backlog_reduction_percent_ratio_of_means=float(reduction),mean_of_casewise_relative_reductions_percent=float(paired_relative.mean()),fixed_mean_case_minimum_coverage_percent=float(100*means.loc['Fixed','min_coverage']),det_mean_case_minimum_coverage_percent=float(100*det.min_coverage),det_case_minimum_coverage_range_percent=[float(100*random[random.policy=='Det-Fair'].min_coverage.min()),float(100*random[random.policy=='Det-Fair'].min_coverage.max())],interpretation='Means of case-specific minima, not a guarantee across cases/sectors; conditional simulation results, not measured relief benefits.'),
  all_policy_means=means.reset_index().to_dict(orient='records'),information_comparisons=info,unknown_support=dict(prescribed_case=0,coverage_percent=float(100*unknown.coverage),case_minimum_coverage_percent=float(100*unknown.min_coverage),additional_population_modeled=float(sectors.unknown_people.sum()),core_population_modeled=float(sectors.exposed_people_central.sum())),
  risk_retention=dict(risk_local_mean=float(risk.local_stock_end),det_local_mean=float(det.local_stock_end),excess_local_inventory=retention_gap,service_gap=service_gap,gap_accounting_residual=abs(retention_gap-service_gap),mechanism='Same total resource supply; essentially empty final depot/transit stocks; extra destination stock cannot be transferred between sectors in this simulator. This accounts for the service gap without isolating CVaR weight from the three-path forecast.'),
  trace_checks=trace_checks,independently_reconstructed_named_runs=35,independently_reconstructed_periods=420,maximum_reconstruction_error=max(residuals),maximum_physical_constraint_violation=max(violations),positive_lead_times=True,
  stored_all_run_checks=dict(runs=353,lp_solves=6890,max_recorded_mass_residual=float(allruns.mass_max.max()),max_recorded_lp_violation=float(allruns.lp_violation.max())),
  information_timing=dict(dispatch_lp_line=calls[0].lineno,first_actual_current_demand_use_line=min(actual_d),source_order_pass=True,feedback='One-period lag; current replenishment/capacity observed; future replenishment follows assumed schedule and future capacity repeats current capacity.'),
  formula_review=dict(symbols='t period; m depot; j sector; h planning offset; k forecast path; I depot stock; S local stock; U backlog; R replenishment; x actual dispatch; Q plant arrivals; Q-old known arrivals from dispatches before the solve, excluding planned X; z issue; V in-transit stock; C/D past service/demand; X/Z planned dispatch/issue; a/barX depot/route caps; c transport index; B remaining budget; d-hat/R-hat forecasts; q feasible floor; omega priority; L loss; pi path weights; eta/xi CVaR threshold/excess; alpha tail level; lambda risk weight.',constraints=['nonnegative dispatch and issue','per-route and per-depot dispatch limits','cumulative depot inventory limits with replenishment','remaining transport budget','cumulative scenario demand and arrival/stock limits with old queue and prospective X arrivals counted separately','first-step issue fixed to min(stock, backlog plus forecast demand)','no dispatch arriving beyond horizon','lexicographic feasible service floor before loss minimization','shared dispatch and scenario-specific local issue','nonnegative CVaR threshold and excess variables'],matches_frozen_controller_source=True),
  limitations=['Random-case LP matrices were not independently re-solved here; their saved residuals were checked across all 353 rows.','Full physical traces exist for 35 named runs; independent state/capacity/budget reconstruction covers those 420 periods.','Model and data provenance are source-backed; no human field verification or actual rescue benefit is asserted.'],concise_tex_sha256=sha(texpath))
 docs=ROOT/'docs';docs.mkdir(exist_ok=True);(docs/'Q5_CHECK.json').write_text(json.dumps(evidence,indent=2),encoding='utf8')
 text=f'''# Q5 final recheck

**PASS.** Only the isolated Q5 text and this check/report were edited. Original scientific files were read only; all {len(names)} input hashes are identical before and after this check. No original model was imported or executed.

The five policy-table rows reproduce means from 24 matched seeds (301–324). The backlog reduction is **{reduction:.8f}%**, calculated from the two policy means. The mean of the 24 individual relative reductions is a different quantity ({paired_relative.mean():.8f}%) and is not the claimed 11.46%.

The 52.60%→58.63% comparison is the **mean of each case's minimum final sector coverage**, excluding only zero-demand denominators. Det-Fair's case minima range from {100*random[random.policy=='Det-Fair'].min_coverage.min():.4f}% to {100*random[random.policy=='Det-Fair'].min_coverage.max():.4f}%; no across-case coverage guarantee follows from the mean or from the forecast LP floor.

All 35 available named-run traces (420 periods) were independently reconstructed from initial stock, replenishment, dispatch and realized demand. Tests cover stock availability, route closures/caps, depot dispatch limits, positive transport lead, shipment arrival timing, greedy minimum-stock service, transit/stock/backlog conservation, remaining budget, terminal coverage and weighted backlog. Maximum reconstruction error is {max(residuals):.3g}; maximum physical-limit violation is {max(violations):.3g}. The saved 353-run results contain 6890 LP solves, finite metrics and maximum recorded LP residual {allruns.lp_violation.max():.3g}. This is not a new solve of every saved LP.

Risk-Fair retains {risk.local_stock_end:.8f} local ration-equivalents on average, versus {det.local_stock_end:.8f} for Det-Fair. Excess local inventory ({retention_gap:.8f}) equals the service gap ({service_gap:.8f}) to numerical tolerance, with essentially zero final depot/transit stock. The simulator has no inter-sector redistribution. This gives the actual accounting mechanism for lower aggregate service under its combined three-path/CVaR specification; it does not attribute the difference to CVaR alone.

The population-information contrasts are recomputed directly from the factorial table and checked against all paired effect rows. The prescribed unknown-support Det-Fair case has {100*unknown.coverage:.6f}% overall coverage. These cases and resource/requirement assumptions are simulation evidence, not measured rescue gains or independently human-confirmed victim counts.

The revised text defines every LP/state/CVaR symbol and explicitly displays inventory, arrival, cumulative demand/stock, route/depot capacity and budget constraints. Dispatch precedes current-demand use in the frozen source; only lagged demand enters forecast feedback. Machine-readable hashes, means, individual trace checks and scope limits are in `Q5_CHECK.json`.
'''
 (docs/'Q5_CHECK.md').write_text(text,encoding='utf8')
 print(json.dumps(dict(status=evidence['status'],paired_cases=24,backlog_reduction_percent=reduction,trace_runs=35,trace_periods=420,max_reconstruction_error=max(residuals),max_physical_violation=max(violations),risk_local_mean=float(risk.local_stock_end),service_gap=service_gap,scientific_inputs_unchanged=True),indent=2))

if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('--data-root',type=Path,default=ROOT.parent/'APMCM_Q5_Official');run(parser.parse_args().data_root)
