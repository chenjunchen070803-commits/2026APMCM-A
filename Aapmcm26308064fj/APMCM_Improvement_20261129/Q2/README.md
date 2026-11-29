# Frozen-map scalar calibration study

OOF-selected estimator: **regional_zero_sum_bounded**.
Selection used only 57 fitting tiles in three spatial folds. All development/historical values below were evaluated after candidate coefficients and winner were signed and frozen; none selects a new winner.

|Set|Estimator|MAE km²|RAE %|Mean signed Bias km²/tile|Total Bias km²|
|---|---|---:|---:|---:|---:|
|development|RF22|0.07040754|27.4877|-0.00364969|-0.40146595|
|development|Grid_area_map|0.06272619|24.4888|-0.01857052|-2.04275744|
|development|original_regional_L1|0.06189797|24.1655|-0.04411004|-4.85210436|
|development|regional_zero_sum_bounded|0.06985178|27.2707|-0.05441875|-5.98606276|
|historical|RF22|0.08437584|46.2804|+0.01844074|+2.89519581|
|historical|Grid_area_map|0.07812839|42.8537|+0.01193382|+1.87360966|
|historical|original_regional_L1|0.07217660|39.5891|+0.00044178|+0.06935887|
|historical|regional_zero_sum_bounded|0.06872675|37.6969|-0.01003219|-1.57505312|

development: a Pareto tradeoff or no joint improvement remains. MAE change +0.00795381 km²/tile; absolute-Bias change +0.01030871 km²/tile.
historical: a Pareto tradeoff or no joint improvement remains. MAE change -0.00344985 km²/tile; absolute-Bias change +0.00959041 km²/tile.

## Matched residual uncertainty

|Set|Estimator|Area coverage %|Mean interval width km²|Point grade %|Modal grade %|Review %|
|---|---|---:|---:|---:|---:|---:|
|development|original_regional_L1|86.36|0.195239|73.64|78.18|75.45|
|development|regional_zero_sum_bounded|85.45|0.202282|74.55|79.09|75.45|
|development|original_published_seed20261128|86.36|0.195239|73.64|78.18|75.45|
|historical|original_regional_L1|79.62|0.182651|75.16|74.52|73.25|
|historical|regional_zero_sum_bounded|79.62|0.190593|76.43|74.52|74.52|
|historical|original_published_seed20261128|79.62|0.182651|75.16|75.16|73.25|

These central residual envelopes have no guaranteed 90% coverage. Original and selected estimators use matched sampler seed 20261129; the original published seed20261128 values are separately retained.

## Reproduction and evidence

```powershell
python run_scalar_study.py select
python run_scalar_study.py evaluate
```
Completed selection and evaluation are protected against overwrite. Replaying requires copying this code/protocol to a fresh empty output directory while retaining the protocol SHA and passing `--source-root` if needed.

Seven recipes were fixed before new results. `oof_per_tile.csv`, `oof_per_fold.csv`, `oof_candidate_summary.csv` retain all candidate evidence. `candidate_coefficients.json` includes exact fold memberships, fitting diagnostics and all coefficients. `FROZEN_SELECTION.json` is the decision boundary; `all_candidate_final_metrics.csv` preserves all post-freeze candidate results, including adverse outcomes and regional scores. All coefficient, data and code hashes are recorded.

The original Grid-area segmentation, network/RF weights, thresholds, Q3 inference interface and datasets are unchanged. Improvements concern only attachment tile totals; no new unseen-event validation or improved segmentation is claimed. The 110 development and 157 historical tiles were already seen before this research, so post-freeze comparisons are descriptive, not fresh blind evidence. No further candidate/weight tuning follows the final comparison.
