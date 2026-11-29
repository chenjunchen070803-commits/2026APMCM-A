# Q2 scalar-area research delivery

The original Q2 project, final-review manuscript, model weights and data were not edited. No new segmentation was trained or selected. This research is complete; no additional recipes follow.

## Decisions and chronology

1. Phase I (`../PROTOCOL.json`) froze seven recipes and a fitting-only three-column spatial OOF score before new fitting. Its unchanged winner is `regional_zero_sum_bounded`. Independent verifier: 160 checks passed. Development MAE and Bias both deteriorated; retain this failure.
2. Phase II (`PROTOCOL.json`) is an explicitly post-audit exploratory extension after those outcomes were known. Six additions plus seven carried recipes give 13 candidates, the same57fit folds/score, one signed selection and one external comparison. Winner remained ZSum. Independent verifier: 222 checks passed. All13 metrics/predictions remain in CSVs.
3. `UNCERTAINTY_AMENDMENT.json` was fixed before PhaseII execution: published seed20261128 is used for matched evaluation. Original published baseline draws are reproduced to at most4.72e−16km², with exact modal and coverage flags. PhaseI seed20261129 outputs are preserved.
4. `REPORTING_POLICY.json` records a later development-focused reporting preference for the already-predeclared fixed half RF/map area total. It is not the OOF winner, not a fresh blind result and not an improved pixel map. Its historical costs remain explicit. Independent policy verifier: 124 checks passed.

## Main integration files

- `policy_evaluation/paper_appendix.tex`: independent two-page original-template supplement, labels `imp:q2:*`; no document wrapper, figure or style modification. Includes full protocol chronology, fixed-policy formula, ten-row area table and ten-row grading/coverage/width table.
- `policy_evaluation/DATA_COLUMNS_README.md`: compact CSV/MAT/NPZ definitions.
- `policy_evaluation/policy_plot_bundle.mat`: five estimators, paired areas/intervals/grades/probabilities for110development and157historical tiles.
- `policy_evaluation/scalar_metrics.csv`, `uncertainty_summary.csv`: per-set/per-region five-estimator plotting tables.
- `policy_evaluation/scalar_per_tile.csv`, `uncertainty_per_tile.csv`: full five-estimator predictions and probabilities.
- `policy_evaluation/joint_area_draws.npz`: 2000×110×5 and2000×157×5 draws; estimator/ID order included.
- `policy_evaluation/grade_confusion.csv`, `grade_counts.csv`: complete four-level point/modal counts, including zero cells.
- `policy_evaluation/policy_relative_comparisons.csv`: exact policy improvements and costs against each comparator.
- `plot_comparison.csv`, `all13_final_metrics.csv`, `all13_final_per_tile.csv`: all13 post-freeze descriptive comparisons, not a new winner selection.

## Exact focal numbers

Fixed Half development MAE is0.0610994510447798km² (13.2203007128761% belowRF;1.2900514379585% belowoldL1). Absolute Bias is74.8127490922006% belowoldL1; signed mean/total are−0.0111101063482899/−1.2221116983119km². Its Bias is still farther from zero thanRF's development Bias.

Historical Half MAE is0.0793696446762387km²,9.9658883023763% aboveoldL1. Signed Bias rises from+0.000441776250509 to+0.0151872785739745km²/tile; total Bias rises from+0.06935887133 to+2.38440273611401km². Half area-envelope coverage is88.18% development/86.62% historical, with wider envelopes thanoldL1; historical point-grade agreement falls to68.79%. Nominal90% has no coverage guarantee.

## Reproduction and QA

Run `run_scalar_study.py select/evaluate` in the parent directory for PhaseI, `run_phase2.py select/evaluate` here for PhaseII, and `evaluate_reporting_policy.py` here for the reporting evaluation. Completed output directories reject overwrite; replay in fresh output locations with the frozen protocol/dependency paths. The three `verify_*.py` scripts recompute arithmetic and constraints without fitting new recipes.

Supplement standalone QA is in `policy_evaluation/qa/` (two-page `probe.pdf`, original cls/cfg byte copies, no added style packages). XeLaTeX pass4 has zero Overfull/Missing-character/undefined warnings; both pages were visually inspected. This QA directory and Python caches can be excluded from source packaging.
