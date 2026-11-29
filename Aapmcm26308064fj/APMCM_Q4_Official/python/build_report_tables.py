from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
R=Path(__file__).resolve().parents[1];O=R/'results';D=R/'sections';D.mkdir(exist_ok=True)
def table(name,caption,label,columns,rows,align):
 text='\\begin{table}[htbp]\\centering\n\\caption{'+caption+'}\\label{'+label+'}\n\\small\n\\begin{tabular}{'+align+'}\\toprule\n'+' & '.join(columns)+' \\\\\\midrule\n'+'\n'.join(' & '.join(map(str,r))+' \\\\' for r in rows)+'\n\\bottomrule\\end{tabular}\n\\end{table}\n';(D/name).write_text(text,encoding='utf8')
def main():
 s=json.loads((O/'assessment_summary.json').read_text());T=pd.read_csv(O/'assessment_units.csv');B=pd.read_csv(O/'boundary_sensitivity.csv');W=pd.read_csv(O/'weight_sensitivity.csv');U=pd.read_csv(O/'uncertainty_support.csv');P=json.loads((O/'population_conservation.json').read_text())
 local=B.set_index('scenario').loc['Q3_local_central'];meta=json.loads((R.parent/'APMCM_Q3_Official/results/final/metadata.json').read_text('utf8'))
 values={'QFourCoreArea':f'{s["new_candidate_km2"]:.4f}','QFourCorePopulation':f'{s["modeled_population_exposed_central"]:.2f}','QFourLowerPopulation':f'{s["modeled_population_exposed_lower"]:.2f}','QFourUpperPopulation':f'{s["modeled_population_exposed_upper"]:.2f}','QFourUnknownArea':f'{s["classification_unresolved_km2"]:.4f}','QFourUnknownPopulation':f'{s["modeled_population_on_unknown"]:.2f}','QFourBuiltArea':f'{s["built_new_km2"]:.4f}','QFourCropArea':f'{s["crop_new_km2"]:.4f}','QFourLocalArea':f'{local.new_candidate_km2:.4f}','QFourLocalPopulation':f'{local.population_exposed:.2f}','QFourModelSupport':f'{meta["valid_model_km2"]:.3f}','QFourRoadWater':f'{s["road_water_overlap_km"]:.4f}'}
 for z in U.itertuples():values['QFourReason'+['One','Two','Three'][z.reason-1]+'Area']=f'{z.area_km2:.4f}';values['QFourReason'+['One','Two','Three'][z.reason-1]+'Population']=f'{z.modeled_population:.2f}'
 grades=pd.read_csv(O/'grade_sensitivity.csv')
 for k in range(1,5):values['QFourGrade'+['One','Two','Three','Four'][k-1]+'Units']=str(int(grades[(grades.threshold_multiplier==1)&(grades.grade==k)].units.iloc[0]))
 values['QFourRaisedGradeFourUnits']=str(int(grades[(grades.threshold_multiplier==1.2)&(grades.grade==4)].units.iloc[0]))
 (D/'q4_values.tex').write_text('\n'.join('\\newcommand{\\'+k+'}{'+v+'}' for k,v in values.items())+'\n',encoding='utf8')
 table('q4_source_table.tex','Observed data and analysis assumptions.','tab:q4_sources',['Input','Date / support','Role'],[['Image agreement core','Jan. 8 / Jul. 7, 2026','Candidate extent'],['WorldPop modeled counts','2025; approximately 100 m','Modeled population'],['Land cover / DEM','2025, 10 m / 90 m','Exposure / terrain context'],['NCDC road geometry','Event package','Mapped access context'],['1 km units / weights','Analysis choices','Relative operational priority']], 'lll')
 names={'Q3_consensus_lower':'Consensus lower','Q3_primary':'Primary agreement core','Q3_local_central':'Physical central','Q3_local_upper':'Physical upper'};rows=[]
 for z in B.itertuples():
  if z.scenario in names:rows.append([names[z.scenario],f'{z.new_candidate_km2:.4f}',f'{z.population_exposed:.2f}',f'{z.built_exposed_km2:.4f}'])
 rows.append(['Classification-unresolved',f'{s["classification_unresolved_km2"]:.4f}',f'{s["modeled_population_on_unknown"]:.2f}','---'])
 table('q4_exposure_table.tex','Candidate extent and conditional population exposure; scenarios are not confidence limits.','tab:q4_exposure',['Support','Area (km$^2$)','Modeled people','Built (km$^2$)'],rows,'lrrr')
 rows=[[z.scheme.replace('_',' '),f'{z.spearman:.4f}',f'{z.top10_overlap:.0%}'.replace('%','\\%')] for z in W.itertuples()]
 table('q4_robustness_table.tex','Ranking sensitivity to transparent block-weight alternatives.','tab:q4_weights',['Weight scheme','Spearman vs. primary','Top-10 overlap'],rows,'lrr')
 C=pd.read_csv(O/'units_2km.csv');audit=dict(source_population_conservation=P,assessment_units=len(T),pop_sum_unit_residual=float(abs(T.population.sum()-s['modeled_population'])),exposure_sum_residual=float(abs(T.population_new_central.sum()-s['modeled_population_exposed_central'])),aggregation_2km_area_residual=float(abs(C.new_candidate_km2.sum()-s['new_candidate_km2'])),aggregation_2km_population_residual=float(abs(C.population_new_central.sum()-s['modeled_population_exposed_central'])),entropy_priority_spearman=float(spearmanr(T.priority,T.entropy_priority).statistic),top_unit_ids=T.sort_values('priority',ascending=False).unit.head(10).tolist(),classification_unresolved_reason_area_sum=float(U.area_km2.sum()),classification_unresolved_reason_population_sum=float(U.modeled_population.sum()))
 assert max(audit[k] for k in ['pop_sum_unit_residual','exposure_sum_residual','aggregation_2km_area_residual','aggregation_2km_population_residual'])<1e-6
 assert abs(U.area_km2.sum()-s['classification_unresolved_km2'])<1e-6
 (O/'verification.json').write_text(json.dumps(audit,indent=2));inputs={}
 for p in [R.parent/'APMCM_Q3_Official/results/final/metadata.json',R.parent/'APMCM_Q3_Official/results/final/primary_core.tif',R.parent/'shared_external/worldpop/worldpop_2025_hengzhou_100m.tif',R.parent/'APMCM_Q2_Official/data/EXPERIMENT_PROTOCOL.json']:inputs[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
 protocol=dict(unit='1km global UTM grid clipped to Q3 ROI; 2km aggregation check',grid='EPSG32649,20m',primary='Q3 model-physical agreement core',upstream_version=meta['version'],primary_weight=[.5,.35,.15],priority_grade_thresholds=[.1,.3,.6],grade_sensitivity_multipliers=[.8,1.,1.2],exposure_weight=[.6,.25,.15],weight_seed=20261128,weight_draws=1000,dirichlet_concentration=50,min_observation_fraction=.5,road_sampling_max_m=10,low_elevation_quantile=.2,population='WorldPop2025 constrained counts; exact projected overlap allocation; unsupported areas retained separately',dates='Jan8 pre-event optical/Jul7 post-event SAR; Jul13 optical auxiliary role-shift stress only',thresholds='Q2 fraction only; no absolute-area threshold transfer',source_sha256=inputs)
 (R/'data/MODEL_PROTOCOL.json').write_text(json.dumps(protocol,indent=2));print(json.dumps(audit,indent=2))
 report=f'''# 第四问当前结果（自动生成）

上游版本：{meta['version']}。主输入角色为灾前光学/灾后SAR；July13光学只用于辅助角色错配压力。

主核心{s['new_candidate_km2']:.4f}km²，条件人口暴露{s['modeled_population_exposed_central']:.2f}人；严格共识{s['modeled_population_exposed_lower']:.2f}人，物理中央{local.population_exposed:.2f}人，物理宽候选{s['modeled_population_exposed_upper']:.2f}人。分类未决{s['classification_unresolved_km2']:.4f}km²承载{s['modeled_population_on_unknown']:.2f}个建模人口。以上均非确认灾民人数。

核心建成地{s['built_new_km2']:.4f}km²、农地{s['crop_new_km2']:.4f}km²。后时相水体相交映射道路{s['road_water_overlap_km']:.4f}km，不等于确认封路。

117个1km单元，总体建模人口{s['modeled_population']:.5f}，源人口支持覆盖{P['coverage_fraction_mean']*100:.2f}%。人口分配守恒残差{P['absolute_conservation_residual']:.4g}；2km聚合面积/暴露人口残差均小于1e-6。

四级优先级单元数：{values['QFourGradeOneUnits']}/{values['QFourGradeTwoUnits']}/{values['QFourGradeThreeUnits']}/{values['QFourGradeFourUnits']}。阈值提高20%后IV级{values['QFourRaisedGradeFourUnits']}个，不能把权重下的排序稳定当作等级稳定。

连续分数前10 ID：{audit['top_unit_ids']}。熵权与透明基线的Spearman为{audit['entropy_priority_spearman']:.4f}。
'''
 (R/'docs/RESULTS_CURRENT.md').write_text(report,encoding='utf8')
if __name__=='__main__':main()
