# Fixed half RF/map total: reporting-policy evaluation

Post-evaluation reporting policy, explicitly development-focused and descriptive
Parent requested this existing predeclared candidate be reported as an area-balance alternative after examining PhaseII results. This is not the fitting-onlyOOF winner and not fresh blind evidence.

No candidate, coefficient, OOF winner or pixel map changed. All five area estimators use the same original data/support and the same seed20261128 block/bank sampling indices.

|Set|Estimator|MAE km²|RAE %|Mean Bias km²|Total Bias km²|Coverage %|Width km²|Point grade %|Modal grade %|Review %|
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|development|anchor_RF|0.07040754|27.4877|-0.00364969|-0.40146595|90.91|0.268636|76.36|78.18|82.73|
|development|anchor_raw_map|0.06272619|24.4888|-0.01857052|-2.04275744|85.45|0.218497|77.27|79.09|76.36|
|development|original_regional_L1|0.06189797|24.1655|-0.04411004|-4.85210436|86.36|0.195239|73.64|78.18|75.45|
|development|anchor_half_RF_map|0.06109945|23.8537|-0.01111011|-1.22211170|88.18|0.242636|77.27|80.91|78.18|
|development|regional_zero_sum_bounded|0.06985178|27.2707|-0.05441875|-5.98606276|85.45|0.202282|74.55|78.18|75.45|
|historical|anchor_RF|0.08437584|46.2804|+0.01844074|+2.89519581|90.45|0.235879|68.79|77.71|82.17|
|historical|anchor_raw_map|0.07812839|42.8537|+0.01193382|+1.87360966|81.53|0.195015|71.34|74.52|75.16|
|historical|original_regional_L1|0.07217660|39.5891|+0.00044178|+0.06935887|79.62|0.182651|75.16|75.16|73.25|
|historical|anchor_half_RF_map|0.07936964|43.5345|+0.01518728|+2.38440274|86.62|0.214680|68.79|75.80|79.62|
|historical|regional_zero_sum_bounded|0.06872675|37.6969|-0.01003219|-1.57505312|79.62|0.190593|76.43|74.52|74.52|

## Exact policy comparisons

- development vs anchor_RF: MAE reduction +13.22030071%; absolute-Bias reduction -204.41228927%; mean signed-Bias change -0.0074604159 km²; total-Bias change -0.8206457453 km².
- development vs anchor_raw_map: MAE reduction +2.59340436%; absolute-Bias reduction +40.17343067%; mean signed-Bias change +0.0074604159 km²; total-Bias change +0.8206457453 km².
- development vs original_regional_L1: MAE reduction +1.29005144%; absolute-Bias reduction +74.81274909%; mean signed-Bias change +0.0329999332 km²; total-Bias change +3.6299926571 km².
- development vs regional_zero_sum_bounded: MAE reduction +12.52985662%; absolute-Bias reduction +79.58404802%; mean signed-Bias change +0.0433086460 km²; total-Bias change +4.7639510604 km².
- historical vs anchor_RF: MAE reduction +5.93320996%; absolute-Bias reduction +17.64278153%; mean signed-Bias change -0.0032534591 km²; total-Bias change -0.5107930712 km².
- historical vs anchor_raw_map: MAE reduction -1.58873801%; absolute-Bias reduction -27.26251261%; mean signed-Bias change +0.0032534591 km²; total-Bias change +0.5107930712 km².
- historical vs original_regional_L1: MAE reduction -9.96588830%; absolute-Bias reduction -3337.77614946%; mean signed-Bias change +0.0147455023 km²; total-Bias change +2.3150438648 km².
- historical vs regional_zero_sum_bounded: MAE reduction -15.48581085%; absolute-Bias reduction -51.38554376%; mean signed-Bias change +0.0252194641 km²; total-Bias change +3.9594558600 km².

Percent changes in historical absolute Bias relative to originalcal are numerically large because its baseline Bias is near zero; use the signed and absolute km² differences for interpretation. Any emphasis on the half policy is a transparent development-focused design preference after audit, not an OOF-selected result or fresh blind evidence. Its historical MAE/Bias cost remains in the table.

Nominal90% residual envelopes have no coverage guarantee. Four-grade outputs are relative tile-extent categories from unchanged551training thresholds, not depth/severity observations. The original Grid-area map IoU remains unchanged; averaging two area totals does not create a new segmentation mask.

## MATLAB/CSV interface

`policy_plot_bundle.mat`: `estimator_ids` gives the five column names. For each development/historical prefix, arrays are IDs, region, reference/support (N), estimates/lower/upper/point/modal/review (N×5), and grade_probabilities (N×5×4). `joint_area_draws.npz` stores each phase as2000×N×5 with matching IDs and estimator order. The long CSVs provide identical inspectable data without NumPy.

Reproduce in a fresh policy output location: `python evaluate_reporting_policy.py`; completed evidence is protected. Original PhaseI/PhaseII grades, uncertainty outputs, manuscripts and source data remain untouched.
