from pathlib import Path
import json
import pandas as pd,numpy as np
R=Path(__file__).resolve().parents[1];O=R/'results';D=R/'sections'
def table(name,caption,label,columns,rows,align):
 text='\\begin{table}[htbp]\\centering\n\\caption{'+caption+'}\\label{'+label+'}\n\\small\n\\begin{tabular}{'+align+'}\\toprule\n'+' & '.join(columns)+' \\\\\\midrule\n'+'\n'.join(' & '.join(map(str,r))+' \\\\' for r in rows)+'\n\\bottomrule\\end{tabular}\n\\end{table}\n';(D/name).write_text(text,encoding='utf8')
def main():
 P=json.loads((R/'data/MODEL_PROTOCOL.json').read_text());S=pd.read_csv(O/'policy_summary.csv').set_index('policy');T=pd.read_csv(O/'policy_runs.csv');F=pd.read_csv(O/'paired_information_effects.csv');A=json.loads((O/'verification.json').read_text());names=['Fixed','Short-Fair','Det-Fair','Risk-Fair','Risk-Efficiency']
 sectors=pd.read_csv(R/'data/demand_sectors.csv');values={'QFiveCorePopulation':f'{sectors.exposed_people_central.sum():.2f}','QFiveUnknownPopulation':f'{sectors.unknown_people.sum():.2f}','QFiveLocalPopulation':f'{sectors.exposed_people_local_central.sum():.2f}','QFiveExtraRequirement':f'{3*sectors.unknown_people.sum():,.2f}','QFiveRuns':str(A['total_runs']),'QFiveLPSolves':f'{A["lp_solves"]:,}','QFiveDetReduction':f'{100*(1-S.loc["Det-Fair","weighted_backlog_mean"]/S.loc["Fixed","weighted_backlog_mean"]):.2f}','QFiveRiskLocalStock':f'{T[(T.scenario=="random")&(T.policy=="Risk-Fair")].local_stock_end.mean():.2f}'}
 for name,stem in [('Fixed','Fixed'),('Det-Fair','Det'),('Risk-Fair','Risk'),('Risk-Efficiency','Efficiency')]:
  for metric,suffix in [('weighted_backlog','Backlog'),('coverage','Coverage'),('min_coverage','WorstCoverage')]:values['QFive'+stem+suffix]=f'{S.loc[name,metric+"_mean"]*(100 if metric!="weighted_backlog" else 1):,.2f}'
 for k,suffix in [('max_mass_residual','MassResidual'),('max_lp_violation','LPResidual')]:
  mant,exp=f'{A[k]:.2e}'.split('e');values['QFive'+suffix]=mant+'\\times10^{'+str(int(exp))+'}'
 for controller,stem in [('Det-Fair','Det'),('Risk-Fair','Risk')]:
  v=F[(F.controller==controller)&(F.metric=='weighted_backlog')];values['QFive'+stem+'InfoReduction']=f'{-v.information_effect_mpc.mean():.2f}'
  v=F[(F.controller==controller)&(F.metric=='min_coverage')];values['QFive'+stem+'InfoWorstGain']=f'{100*v.information_effect_mpc.mean():.2f}'
  v=F[(F.controller==controller)&(F.metric=='coverage')];values['QFive'+stem+'InfoCoverageLoss']=f'{-100*v.information_effect_mpc.mean():.2f}'
 v=T[(T.scenario=='unknown_support')&(T.policy=='Det-Fair')].iloc[0];values['QFiveUnknownCoverage']=f'{100*v.coverage:.2f}';values['QFiveUnknownWorst']=f'{100*v.min_coverage:.2f}';values['QFiveZeroZones']=' and '.join(map(str,A['zero_demand_zones']))
 v=T[(T.scenario=='unknown_support')&(T.policy=='Fixed')].iloc[0];values['QFiveUnknownFixedWorst']=f'{100*v.min_coverage:.2f}'
 v=F[(F.controller=='Risk-Fair')&(F.metric=='weighted_backlog')];values['QFiveRiskInfoBacklogIncrease']=f'{v.information_effect_mpc.mean():.2f}'
 (D/'q5_values.tex').write_text('\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in values.items())+'\n',encoding='utf8')
 table('q5_assumptions_table.tex','Declared logistics assumptions, held fixed in the main comparison.','tab:q5_assumptions',['Parameter','Value / interpretation'],[['Decision origin','Jul. 14, 2026, 08:00, selected clock'],['Period / planning horizon','6 h / 5 periods'],['Demand per exposed person','0.25 ration-equivalent per period'],['Initial depot / local stock','16\\% / 1\\% of baseline 72 h demand'],['Future replenishment','55\\%, split across periods 3, 6, 9'],['Depot dispatch limit','7\\% of baseline demand per depot per period'],['Transport cost index','$1+$ route distance in km per ration'],['Fairness ceiling / risk tail','$\\gamma=0.60$, $\\alpha=0.8$, $\\lambda=0.35$']], 'll')
 rows=[]
 for n in names:
  z=S.loc[n];rows.append([n,f'{z.weighted_backlog_mean:.2f}',f'{z.coverage_mean*100:.2f}',f'{z.min_coverage_mean*100:.2f}',f'{z.tail20_weighted_backlog:.2f}'])
 table('q5_policy_table.tex','Paired simulator results across 24 seeds; all policies use the same spatial evaluation weights.','tab:q5_policy',['Policy','Weighted backlog','Overall (\\%)','Worst zone (\\%)','Worst-20\\% backlog'],rows,'lrrrr')
 rows=[]
 for controller in ['Det-Fair','Risk-Fair']:
  z=F[(F.controller==controller)&(F.metric=='weighted_backlog')];rows.append([controller,*[f'{z[k].mean():+.2f}' for k in ['information_effect_fixed','information_effect_mpc','mpc_effect_population','interaction']]])
 table('q5_information_table.tex','Mean paired differences in weighted backlog (negative favors the change). Information change replaces the uniform area proxy with population overlay.','tab:q5_information',['Controller','Info at Fixed','Info at MPC','MPC at overlay','Interaction'],rows,'lrrrr')
 extra=T[T.scenario.isin(['unknown_support','local_only'])][['scenario','policy','coverage','min_coverage','weighted_backlog']];extra.to_csv(O/'information_stress_summary.csv',index=False)
 effects=[]
 for policy in names:
  z=T[(T.scenario=='random')&(T.policy==policy)].set_index('seed');base=T[(T.scenario=='random')&(T.policy=='Fixed')].set_index('seed');delta=z.weighted_backlog-base.weighted_backlog
  effects.append(dict(policy=policy,paired_mean_backlog_difference=float(delta.mean()),relative_mean_backlog_change=float(z.weighted_backlog.mean()/base.weighted_backlog.mean()-1),mean_coverage=float(z.coverage.mean()),mean_worst_coverage=float(z.min_coverage.mean())))
 pd.DataFrame(effects).to_csv(O/'paired_policy_effects.csv',index=False)
 assert A['total_runs']==len(T)+72+126 and A['finite'];assert len(F)==24*2*7;print(json.dumps(A,indent=2))
 lines=['# 第五问当前结果（自动生成）','',f"完整运行{A['total_runs']}次、LP{A['lp_solves']}次；最大库存守恒残差{A['max_mass_residual']:.4g}，最大LP残差{A['max_lp_violation']:.4g}。基准零需求扇区{A['zero_demand_zones']}，实际正需求自动纳入最低保障率。",'', '| 策略 | 加权缺口均值 | 总保障率% | 最差区保障率% |','|---|---:|---:|---:|']
 for n in names:
  z=S.loc[n];lines.append(f'| {n} | {z.weighted_backlog_mean:.2f} | {z.coverage_mean*100:.2f} | {z.min_coverage_mean*100:.2f} |')
 lines+=['',f"Det-Fair相对Fixed平均加权缺口下降{values['QFiveDetReduction']}%。Risk-Fair平均末端留存{values['QFiveRiskLocalStock']}份，其余参数未为取胜而改动。",'',f"核心人口{values['QFiveCorePopulation']}，未决支持人口{values['QFiveUnknownPopulation']}；后者额外72小时假设需求{values['QFiveExtraRequirement']} ration-equivalents。unknown-support下Det-Fair总保障{values['QFiveUnknownCoverage']}%、最差{values['QFiveUnknownWorst']}%，Fixed最差{values['QFiveUnknownFixedWorst']}%。未决不等于确认灾民。",'',f"Det-Fair下空间人口交叠相对均匀面积代理：加权缺口减少{values['QFiveDetInfoReduction']}，最低保障增加{values['QFiveDetInfoWorstGain']}个百分点。Risk-Fair下该信息变化使加权缺口增加{values['QFiveRiskInfoBacklogIncrease']}、总保障下降{values['QFiveRiskInfoCoverageLoss']}个百分点。",'', '主传感器角色：Jan8灾前光学+Jul7灾后SAR。选定回溯规划起点Jul14 08:00；Jul13光学不是主输入。三条预测路径只表示固定三组分混合结构内的预定压力，不覆盖所有结构/编码不确定性。']
 (R/'docs/RESULTS_CURRENT.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
if __name__=='__main__':main()
