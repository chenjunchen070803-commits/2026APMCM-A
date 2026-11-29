"""Real spatial exposure with explicitly simulated resource demand and disruptions."""
from pathlib import Path
import os
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import argparse,json,time,hashlib
import numpy as np,pandas as pd
from scipy.io import savemat
import controller as ctl
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'results';T=12;M=2;J=8;SEED=20261128
S=pd.read_csv(ROOT/'data/demand_sectors.csv');R=pd.read_csv(O/'transport_routes.csv');COST=R.pivot(index='supplier',columns='zone',values='unit_cost').to_numpy();LEAD=R.pivot(index='supplier',columns='zone',values='lead_periods').to_numpy().astype(int);ctl.COST=COST
BASE=.25*S.exposed_people_central.to_numpy();PRIOR=.25*S[['exposed_people_lower','exposed_people_central','exposed_people_upper']].to_numpy().T;WEIGHT=S.priority.to_numpy();SHAPE=np.array([.7,.85,1.,1.1,1.15,1.2,1.15,1.1,1.,.95,.9,.9]);TOTAL=BASE.sum()*SHAPE.sum();I0=np.array([.08,.08])*TOTAL;S0=BASE*.12;REPL=np.zeros((T,M));REPL[[2,5,8],:]=TOTAL*.55/6;SHIP=np.array([.07,.07])*TOTAL;CAP=np.ones((T,M,J))*TOTAL*.07;BUDGET=float(TOTAL*.65*np.quantile(COST,.65));PI=np.array([.25,.5,.25])
assert np.array_equal(S.zone.to_numpy(),np.arange(1,9)) and COST.shape==(M,J) and np.all(LEAD>=1) and np.all(LEAD==np.round(LEAD))
assert np.all(PRIOR[0]<=PRIOR[1]+1e-9) and np.all(PRIOR[1]<=PRIOR[2]+1e-9)
CONFIG={'Fixed':dict(risk=0.,fairmode='adaptive'),'Short-Fair':dict(horizon=3,risk=0.,fairmode='adaptive'),'Det-Fair':dict(risk=0.,fairmode='adaptive'),'Risk-Fair':dict(risk=.35,fairmode='adaptive'),'Risk-Efficiency':dict(risk=.35,fairmode='none')}
def plant(case,seed,stock=1,demand_scale=1,lead_extra=0):
 rng=np.random.default_rng(seed);common=np.exp(rng.normal(0,.15,T)-.5*.15**2);local=np.exp(rng.normal(0,.12,(T,J))-.5*.12**2);d=BASE[None,:]*SHAPE[:,None]*common[:,None]*local*demand_scale;rp=REPL.copy()*stock;cp=CAP.copy();lead=LEAD.copy()+lead_extra
 if case=='nominal':d=BASE[None,:]*SHAPE[:,None]*demand_scale
 if case=='unknown_support':d=(BASE+.25*S.unknown_people.to_numpy())[None,:]*SHAPE[:,None]*common[:,None]*local*demand_scale
 if case=='local_only':d=(.25*S.exposed_people_local_central.to_numpy())[None,:]*SHAPE[:,None]*common[:,None]*local*demand_scale
 if case in ['surge','combined']:d[4:8,4:]*=1.6
 if case in ['closure','combined']:cp[3:8,0,4:]*=.15
 if case in ['delay','combined']:rp[7]+=rp[5];rp[5]=0;lead+=1
 if case=='random':
  if rng.random()<.65:
   k=int(rng.integers(2,7));d[k:k+3,4:]*=rng.uniform(1.2,1.7)
  if rng.random()<.5:cp[3:7,int(rng.integers(2)),:]*=rng.uniform(.2,.6)
  if rng.random()<.35:rp[7]+=rp[5];rp[5]=0
 return d,rp,cp,lead
def forecast(t,H,history,rpnow,cpnow,stock,lag,K,information):
 base=BASE if information=='population_overlay' else .25*S.population.to_numpy()*S.new_candidate_km2.to_numpy()/S.area_km2.to_numpy();prior=PRIOR if information=='population_overlay' else np.stack([.6*base,base,1.8*base]);center=base.copy();last=t-lag
 if last>=0:center=.7*history[last]/SHAPE[last]+.3*base
 low=np.maximum(0,center+.5*(prior[0]-prior[1])-.2*center);high=np.maximum(center,center+.5*(prior[2]-prior[1])+.35*center);levels=np.stack([low,center,high]) if K==3 else center[None,:];d=levels[:,None,:]*SHAPE[None,t:t+H,None];rp=REPL[t:t+H]*stock;rp[0]=rpnow;cap=np.broadcast_to(cpnow,(H,M,J)).copy();return d,rp,cap
def evaluate(case,seed,policy,*,information='population_overlay',horizon=5,risk=.35,gamma=.6,fairmode='adaptive',stock=1.,demand_scale=1.,lead_extra=0,feedback_lag=1,trace=False):
 d,rp,cap,lead=plant(case,seed,stock,demand_scale,lead_extra);I=I0.copy()*stock;local=S0.copy()*stock;U=np.zeros(J);Q=np.zeros((T+int(lead.max())+1,J));served=np.zeros(J);cum=np.zeros(J);budget=BUDGET;initial=I.sum()+local.sum();hist=[];fixed=None;rows=[];dispatch=[];calls=0;maxv=0.;massmax=0.;weighted=0.;unweighted=0.;floors=[];time0=time.perf_counter()
 for t in range(T):
  H=min(T-t,T if policy=='Fixed' else horizon);K=3 if risk>0 else 1
  if policy!='Fixed' or fixed is None:
   fd,fr,fc=forecast(t,H,hist,rp[t],cap[t],stock,feedback_lag,K,information);plan,floor,n,v=ctl.lp(I,local,U,Q[t:t+H],budget,fd,fr,fc,WEIGHT,served,cum,lead,SHIP,risk=risk,gamma=gamma,fairmode=fairmode);calls+=n;maxv=max(v,maxv);floors.append(floor)
   if policy=='Fixed':fixed=plan.copy()
   x=plan[0].copy()
  else:x=fixed[t].copy();floor=np.nan
  x=np.minimum(x,cap[t]);avail=I+rp[t]
  for m in range(M):
   lim=max(0.,min(avail[m],SHIP[m]));sx=x[m].sum()
   if sx>lim and sx>0:x[m]*=lim/sx
  spend=float((x*COST).sum())
  if spend>budget and spend>0:x*=max(0,budget)/spend;spend=float((x*COST).sum())
  arrivals=Q[t].copy();issue=np.minimum(local+arrivals,U+d[t]);I=avail-x.sum(1);local+=arrivals-issue;U+=d[t]-issue;served+=issue;cum+=d[t];budget-=spend;hist.append(d[t].copy())
  for m in range(M):
   for j in range(J):Q[t+lead[m,j],j]+=x[m,j]
  mass=abs(I.sum()+local.sum()+Q[t+1:].sum()+served.sum()-initial-rp[:t+1].sum());massmax=max(massmax,mass);assert mass<1e-6 and np.max(abs(U+served-cum))<1e-6 and min(I.min(),local.min(),U.min(),budget)>-1e-6
  weighted+=U@WEIGHT;unweighted+=U.sum()
  if trace:
   for j in range(J):rows.append([case,seed,policy,t+1,j+1,d[t,j],arrivals[j],issue[j],U[j],local[j],Q[t+1:,j].sum(),served[j],cum[j],I.sum(),budget,floor])
   for m in range(M):
    for j in range(J):dispatch.append([case,seed,policy,t+1,m+1,j+1,x[m,j],lead[m,j]])
 active=cum>1e-10;coverage=served[active]/cum[active];result=dict(scenario=case,seed=seed,policy=policy,information=information,horizon=horizon,risk=risk,gamma=gamma,fairmode=fairmode,stock=stock,demand_scale=demand_scale,lead_extra=lead_extra,feedback_lag=feedback_lag,weighted_backlog=float(weighted),backlog=float(unweighted),coverage=float(served.sum()/cum.sum()),min_coverage=float(coverage.min()),coverage_spread=float(coverage.max()-coverage.min()),cost=BUDGET-budget,total_demand=float(cum.sum()),total_served=float(served.sum()),final_unmet=float(U.sum()),in_transit_end=float(Q[T:].sum()),depot_stock_end=float(I.sum()),local_stock_end=float(local.sum()),mass_max=massmax,lp_violation=maxv,lp_solves=calls,mean_projected_floor=float(np.mean(floors)),runtime=time.perf_counter()-time0)
 return result,rows,dispatch
def main(smoke=False):
 protocol=dict(seed=SEED,period_hours=6,periods=T,horizon=5,scenario_weights=PI.tolist(),alpha=.8,gamma=.6,risk=.35,demand_rations_per_exposed_person_per_period=.25,temporal_shape=SHAPE.tolist(),baseline_demand_total=TOTAL,initial_depot_stock=I0.tolist(),initial_local_stock=S0.tolist(),replenishment=REPL.tolist(),dispatch_capacity=SHIP.tolist(),budget=BUDGET,cost='assumed 1 + mapped-road and last-mile km per ration',demand_semantics='Simulated relief requirements driven by Q4 modeled population on Jan-to-Jul newly observed water candidates; not observed evacuation counts',information_timing='dispatch before current demand; previous period demand available with feedback_lag=1; current supply/capacity observed at dispatch',future_dispatch='shared across scenarios; scenario-specific local issue',training='no learning or tuning on simulator evaluation seeds',main_seeds=list(range(301,325)),sensitivity_seeds=list(range(201,207)),source_sectors_sha256=hashlib.sha256((ROOT/'data/demand_sectors.csv').read_bytes()).hexdigest())
 protocol['decision_start_assumed']='2026-07-14T08:00:00+08:00';protocol['primary_sensor_roles']='Jan8 pre-event optical + Jul7 post-event SAR; Jul13 auxiliary role-shift stress only';protocol['uncertainty_scope']='prespecified within-three-component-mixture paths, not an envelope of all model structures or sensor encodings';protocol['forecast_variant_role']='Det-Fair is the baseline adaptive MPC; Risk-Fair is an a-priori fixed stress variant, not selected from evaluation seeds';protocol['unknown_support_scenario']='primary exposed population plus disjoint classification-unresolved support population; forecast retains primary prior';protocol['local_only_scenario']='physical local-only central water core replaces primary consensus exposure in plant only';(ROOT/'data/MODEL_PROTOCOL.json').write_text(json.dumps(protocol,indent=2));cases=[('nominal',0)] if smoke else [(x,0) for x in ['nominal','surge','closure','delay','combined','unknown_support','local_only']]+[('random',k) for k in range(301,325)];result=[];traces=[];dispatch=[]
 for case,seed in cases:
  for policy,kw in CONFIG.items():
   r,rr,dd=evaluate(case,seed,policy,trace=case!='random',**kw);result.append(r);traces.extend(rr);dispatch.extend(dd)
  print(case,seed,'complete',flush=True)
 R0=pd.DataFrame(result);R0.to_csv(O/'policy_runs.csv',index=False);pd.DataFrame(traces,columns=['scenario','seed','policy','period','zone','demand','arrival','issue','backlog','local_stock','in_transit','cum_served','cum_demand','depot_stock','budget','projected_floor']).to_csv(O/'controller_trace.csv',index=False);pd.DataFrame(dispatch,columns=['scenario','seed','policy','period','supplier','zone','dispatch','lead']).to_csv(O/'dispatch_trace.csv',index=False)
 if smoke:return
 metrics=['weighted_backlog','backlog','coverage','min_coverage','coverage_spread','cost','final_unmet'];g=R0[R0.scenario=='random'].groupby('policy');summary=g[metrics].agg(['mean','std']);summary.columns=['_'.join(c) for c in summary];summary['tail20_weighted_backlog']=g.weighted_backlog.apply(lambda a:np.sort(a)[-int(np.ceil(.2*len(a))):].mean());summary.to_csv(O/'policy_summary.csv')
 # Paired information x controller attribution, with the same physical demand and evaluation weights.
 fact=[]
 for seed in range(301,325):
  for policy in ['Fixed','Det-Fair','Risk-Fair']:
   r,_,_=evaluate('random',seed,policy,information='area_uniform_proxy',**CONFIG[policy]);fact.append(r)
 F=pd.concat([R0[(R0.scenario=='random')&R0.policy.isin(['Fixed','Det-Fair','Risk-Fair'])],pd.DataFrame(fact)],ignore_index=True);F.to_csv(O/'information_factorial_runs.csv',index=False)
 paired=[]
 for seed,g0 in F.groupby('seed'):
  v=g0.set_index(['information','policy'])
  for controller in ['Det-Fair','Risk-Fair']:
   for metric in metrics:
    a=v.loc[('area_uniform_proxy','Fixed'),metric];b=v.loc[('population_overlay','Fixed'),metric];c=v.loc[('area_uniform_proxy',controller),metric];d0=v.loc[('population_overlay',controller),metric];paired.append([seed,controller,metric,a,b,c,d0,b-a,c-a,d0-c,d0-b,d0-b-c+a])
 pd.DataFrame(paired,columns=['seed','controller','metric','area_fixed','pop_fixed','area_mpc','pop_mpc','information_effect_fixed','mpc_effect_area','information_effect_mpc','mpc_effect_population','interaction']).to_csv(O/'paired_information_effects.csv',index=False)
 tests={'stock':[.7,1.,1.3],'demand_scale':[.5,1.,1.5],'lead_extra':[0,1,2],'feedback_lag':[1,2,3],'gamma':[.3,.6,.9],'risk':[0.,.35,.7],'horizon':[3,5,7]};sensitivity=[]
 for key,values in tests.items():
  for val in values:
   for seed in range(201,207):
    kw=CONFIG['Risk-Fair'].copy();kw[key]=val;r,_,_=evaluate('random',seed,'Risk-Fair',**kw);r.update(parameter=key,value=val);sensitivity.append(r)
   print('sensitivity',key,val,flush=True)
 SS=pd.DataFrame(sensitivity);SS.to_csv(O/'sensitivity_runs.csv',index=False);SS.groupby(['parameter','value'])[metrics].mean().to_csv(O/'sensitivity_summary.csv')
 allrun=pd.concat([R0,pd.DataFrame(fact),SS]);audit=dict(main_runs=len(R0),information_extra_runs=len(fact),sensitivity_runs=len(SS),total_runs=len(allrun),lp_solves=int(allrun.lp_solves.sum()),runtime_sum_seconds=float(allrun.runtime.sum()),max_mass_residual=float(allrun.mass_max.max()),max_lp_violation=float(allrun.lp_violation.max()),finite=bool(np.isfinite(allrun[metrics].to_numpy()).all()),zero_demand_zones=(np.flatnonzero(BASE<=1e-10)+1).tolist(),min_coverage_active_zones_only=True)
 (O/'verification.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2),flush=True);print(summary.to_string(),flush=True)
if __name__=='__main__':p=argparse.ArgumentParser();p.add_argument('--smoke',action='store_true');main(p.parse_args().smoke)
