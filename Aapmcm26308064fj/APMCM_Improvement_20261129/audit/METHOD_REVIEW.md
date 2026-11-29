# Q2–Q3 improvement: independent method review

This review was written in the existing project context. It is an independent arithmetic/protocol audit, not a fresh-context blind review. Original manuscripts, models, masks and downstream results were read-only. The audit criteria were frozen before inspecting new OOF predictions or new QA pixels; Phase II was separately identified as exploration after seeing Phase I external results.

## Decisions supported by the evidence

1. **Preserve the original fitting-only OOF winner and its negative external result.** Seven Phase I and thirteen Phase II candidate comparisons satisfy the fixed 57-fit/three-column-fold rule. Independent LP solves, score aggregation and coefficient checks reproduce the files. The winner remains `regional_zero_sum_bounded`. Development MAE/Bias worsen; historical MAE improves but absolute Bias worsens. Training zero-sum balance is not a transported unbiasedness result.
2. **A fixed-half area policy can be reported as a development-focused alternative with its costs.** Its coefficients were specified before Phase II new outcomes. Its later reporting emphasis was selected after viewing external outcomes, so it is not an OOF-selected or blind success. Development MAE is0.06109945 versus oldcal0.06189797, and Bias is−0.01111011 versus−0.04411004: reductions1.29% and74.81% in MAE/absolute Bias. Historical MAE rises0.07217660→0.07936964 and Bias+0.00044178→+0.01518728. Relative Bias percentages are unhelpful for the near-zero historical baseline. The development half-policy also has more absolute Bias than RF alone, although less MAE; retain the RF comparator.
3. **Keep map performance distinct from scalar area policy.** The half-policy averages two hard-map area totals; it does not create a pixel segmentation mask. No new IoU follows from its area results. The original Q3 pixel fusion reads map/model parameters, not the scalar correction. All13 protected original map/geographic/downstream artifacts match their frozen SHA256. Scalar changes can be delivered as sidecars; editing the old whole selection JSON would still change its provenance hash.
4. **Use new Q3 data for visible-support and consistency evidence.** All five downloaded QA scenes, fixed175 shifts and both July12 spectral branches independently reproduce. July8S2/July9Landsat have zero clear-core denominator and correct NA ratios. July12 clear core is0.7068km² (57.84%); SCL-water on it is0. Spectral branches give0.0012/0.0168km² on respective0.7068/0.7064km² numerical support. These unfavorable observations stay in the report. Their later dates and automated product classes do not establish July7 flood truth.
5. **Treat NASA and the human atlas at their actual evidence level.** Fourteen NASA requests are RGBA GIBS WMS browse outputs, not native250m science grids; the gray insufficient-data results document availability, not20m accuracy. The human atlas has24 sites/120 dated rows and zero completed labels. The model-stratified sample needs weights or a separate design before area-wide accuracy estimation. No claim of completed human confirmation is supported.

## Matched uncertainty check

An independent reconstruction of all five existing policies on both sets reproduces all2000 draws exactly; interval endpoints agree within4.44e−16, and every grade/coverage/review flag matches. The half-policy area envelope coverage is88.18% development and86.62% historical, with nominal90% as a construction target. Point-grade accuracy is77.27%/68.79%; modal-grade accuracy80.91%/75.80%. These are attachment tile-extent categories under unchanged training thresholds, not event water depth or severity truth.

## Specific manuscript actions

- Use the fixed-half option only with its post-audit design preference and the development/historical table. Preserve the fitting-only OOF result and all adverse region/coverage comparisons in the appendix.
- State the original pixel model, scalar area policy and geographic target as separate outputs. A new area policy does not validate Q3 or change Q4/Q5 exposure.
- Summarize Q3 evidence once as dated visibility/algorithm consistency; retain the zero clear support, unfavorable later observations and unresolved offset interpretations.
- Condense the18 exact-location wording suggestions in `REPETITION_TRIM_CANDIDATES.md`. They remove repetition while preserving the facts, not the evidence.
- Apply the small Landsat QA and shift-distance wording clarifications in `Q3_METHOD_AUDIT.md`; the conservative masks and computations remain valid. Keep the original frozen protocol unchanged and document corrections in an addendum.
- Stop adding candidates in response to external metrics. More flexible calibrators or agreement-tuned shifts would increase selection risk without creating independent target labels.

## Inspectable evidence

| Artifact | Review scope |
|---|---|
| `FROZEN_REVIEW_RULES.json` | Initial criteria, protocol and protected-source hashes |
| `PHASE2_REVIEW_ADDENDUM.json` | Exploration disclosure and finite extension rules |
| `Q2_PHASE1_AUDIT.json` | Independent seven-recipe LP/OOF/external arithmetic |
| `Q2_PHASE2_AUDIT.json` | Six new recipes, carried seven, weights/score/fixed-half identity |
| `Q2_REPORTING_POLICY_AUDIT.json` | Independent ten policy/set residual-draw reconstructions |
| `Q3_METHOD_AUDIT.json` | Downloaded QA/native geometry/support/shifts/spectral/primary-source checks |
| `SCALAR_DOWNSTREAM_INTERFACE_AUDIT.json` | Code-level separation and13 original file hashes |
| `REPETITION_TRIM_CANDIDATES.json` |18 precise source quotes, safe rewording and protected facts |

All scripts in this audit directory write only here. No original paper, calibration selection, target mask, model weights or Q4/Q5 input was modified.
