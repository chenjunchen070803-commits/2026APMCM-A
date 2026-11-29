# Independent Phase I scalar-calibration audit

**Protocol passes; external Bias improvement is not supported.**

All 57 fitting IDs and disjoint residual roles match the original role file. Three spatial folds hold out 19 complete-column tiles and fit 38, including refitting the old L1 anchor. Raw map/reference/support totals match original calibration-cache arithmetic within 8.88e-16.
Independent LP re-solves reproduce all seven candidate OOF values (maximum prediction difference 1.33e-15) and coefficients (1.78e-15). Bounded zero-sum fitting residuals are at most 5.51e-15. The frozen score chooses `regional_zero_sum_bounded`; no development or historical row enters this calculation.

| Set | Estimator | MAE | signed Bias |
|---|---|---:|---:|
| development | original_regional_L1 | 0.06189797 | -0.04411004 |
| development | regional_zero_sum_bounded | 0.06985178 | -0.05441875 |
| historical | original_regional_L1 | 0.07217660 | +0.00044178 |
| historical | regional_zero_sum_bounded | 0.06872675 | -0.01003219 |

The new recipe worsens both development MAE and absolute Bias. Historical MAE improves but absolute Bias worsens. Training zero-sum balance does not transport automatically to a different area/error distribution. Preserve this negative result and the original scalar baseline; do not reselect a development-favorable candidate from the diagnostic table.

All final scalar metrics were independently reaggregated from per-tile errors (maximum difference 1.07e-14). All 13 protected pixel/geographic/downstream artifacts remain byte-identical. The new scalar estimator is a separate sidecar, not a change to Q3 masks or Q4/Q5 inputs.