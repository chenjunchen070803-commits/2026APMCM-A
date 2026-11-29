# Independent Phase II scalar audit

All six new recipes, carried seven OOF predictions, fold memberships, weight denominators, score arithmetic and the fixed half-area formula pass independent verification. All 13 original pixel/geographic artifacts remain unchanged.

OOF prediction maximum difference: 2.22e-16; coefficient: 0; final metric aggregation: 7.11e-15; fixed-half identity: 2.22e-16.
The frozen winner remains `regional_zero_sum_bounded`. Its adverse external results remain part of the evidence.

| Set | Estimator | MAE km² | Bias km² |
|---|---|---:|---:|
| development | original_regional_L1 | 0.06189797 | -0.04411004 |
| development | regional_zero_sum_bounded | 0.06985178 | -0.05441875 |
| development | anchor_half_RF_map | 0.06109945 | -0.01111011 |
| historical | original_regional_L1 | 0.07217660 | +0.00044178 |
| historical | regional_zero_sum_bounded | 0.06872675 | -0.01003219 |
| historical | anchor_half_RF_map | 0.07936964 | +0.01518728 |

Original OOF winner remains zero-sum and externally unsuccessful. Fixed half-RF/map is a pre-specified no-fit Phase II candidate and post-audit development-focused reporting option, not the OOF winner or a new blind test. Its development MAE and absolute Bias improve; historical MAE and absolute Bias worsen. The candidate family and reporting policy were introduced after earlier external outcomes were known. No universal Bias improvement is supported.

Acceptable manuscript wording: “A no-fit equal-weight RF/map area alternative was pre-specified in the exploratory follow-up. It reduced development MAE and absolute Bias, while both historical metrics worsened. We therefore report it as a task-dependent area-balance option alongside the frozen OOF selection.”

The post-audit policy does not retroactively change FROZEN_SELECTION. Any additional residual/grade analysis for this same candidate must be registered as descriptive policy evaluation, retaining unchanged thresholds, residual roles, seeds and adverse coverage outcomes.