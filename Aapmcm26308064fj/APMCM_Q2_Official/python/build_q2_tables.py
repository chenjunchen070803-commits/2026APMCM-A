"""Source-backed TeX tables, figure contracts and additional grading audits."""
import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.metrics import f1_score
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';S=ROOT/'sections'
def pct(x):return f'{100*x:.2f}'
def main():
 frozen=json.loads((ROOT/'results/FROZEN_SELECTION.json').read_text(encoding='utf-8'));dev=pd.read_csv(D/'development_summary.csv');hist=pd.read_csv(D/'historical_summary.csv');area=pd.read_csv(D/'historical_area_summary.csv');grad=[]
 rows=[]
 for phase,T in [('Development',dev),('Historical',hist)]:
  for model,label in [('RF22','22F RF map'),(frozen['map']['model'],'Selected fusion map')]:
   z=T[(T.model==model)&(T.region=='all')].iloc[0];rows.append(f'{phase} & {label} & {pct(z.iou)} & {z.mae_km2:.5f} & {pct(z.RAE)} \\\\')
  z=frozen['selected_development_area'] if phase=='Development' else area[area.region=='all'].iloc[0].to_dict();rows.append(f'{phase} & Calibrated area total & -- & {z["mae_km2"]:.5f} & {pct(z["RAE"])} \\\\')
 table='\\begin{tabular}{llrrr}\\toprule\nSplit & Output & IoU (\\%) & MAE (km$^2$) & RAE (\\%)\\\\\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\\end{tabular}\n'
 (S/'q2_table_results.tex').write_text(table,encoding='utf-8')
 summaries=[]
 for phase,label in [('development','Development'),('historical','Historical')]:
  U=pd.read_csv(D/f'{phase}_area_units.csv');reference=U.reference_grade.to_numpy();baseline=np.maximum(1+np.searchsorted(json.loads((D/'EXPERIMENT_PROTOCOL.json').read_text())['area_thresholds_km2'],U.A_RF22_hard_km2,side='right'),1+np.searchsorted(json.loads((D/'EXPERIMENT_PROTOCOL.json').read_text())['fraction_thresholds'],U.A_RF22_hard_km2/U.S_km2,side='right'))
  for name,pred in [('RF22 point',baseline),('Calibrated point',U.point_grade),('Residual modal',U.modal_grade)]:
   grad.append(dict(phase=phase,predictor=name,accuracy=float(np.mean(pred==reference)),macro_f1_reference_levels_I_III=float(f1_score(reference,pred,labels=[1,2,3],average='macro',zero_division=0)),macro_f1_all_four_absent_IV_zero=float(f1_score(reference,pred,labels=[1,2,3,4],average='macro',zero_division=0)),reference_level_IV_count=int(np.sum(reference==4))))
  z=pd.read_csv(D/f'{phase}_uncertainty_summary.csv');z=z[z.region=='all'].iloc[0]
  summaries.append(f'{label} & {pct(z.point_grade_accuracy)} & {pct(z.modal_grade_accuracy)} & {pct(z.area_interval_coverage)} & {pct(z.grade_set_coverage)} & {pct(z.unstable_fraction)} \\\\')
 pd.DataFrame(grad).to_csv(D/'grade_predictor_comparison.csv',index=False)
 table='\\begin{tabular}{lrrrrr}\\toprule\nSplit & Point & Modal & Area cover & Grade-set cover & Flagged\\\\\\midrule\n'+'\n'.join(summaries)+'\n\\bottomrule\\end{tabular}\n'
 (S/'q2_table_uncertainty.tex').write_text(table,encoding='utf-8')
 # Empirical total uncertainty retaining/removing cross-unit dependence.
 aggregate=[];rng=np.random.default_rng(20261128)
 for phase in ['development','historical']:
  draw=np.load(ROOT/'cache'/f'{phase}_joint_area_draws.npz')['draws'];independent=np.stack([rng.permutation(draw[:,j]) for j in range(draw.shape[1])],axis=1)
  for name,x in [('Shared spatial-block draws',draw),('Independent column permutations',independent)]:
   total=x.sum(1);aggregate.append(dict(phase=phase,construction=name,units=x.shape[1],total_mean_km2=total.mean(),total_lower_km2=np.quantile(total,.05),total_upper_km2=np.quantile(total,.95),variance_of_total=np.var(total),sum_marginal_variances=np.var(x,axis=0).sum(),interpretation='Numerical uncertainty construction over evaluated units; not verified event-total confidence.'))
 pd.DataFrame(aggregate).to_csv(D/'aggregate_dependence_audit.csv',index=False)
 print(pd.DataFrame(grad).to_string(index=False));print(pd.DataFrame(aggregate).to_string(index=False))
if __name__=='__main__':main()
