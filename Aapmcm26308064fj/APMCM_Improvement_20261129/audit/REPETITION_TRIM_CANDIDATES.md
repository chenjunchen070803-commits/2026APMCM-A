# Repetition and evidence-scope edits

These are optional wording consolidations, not permission to delete adverse evidence. Keep the data role once in methods, the actual contradictory result in results, and concise task-level implications in the conclusion. No manuscript was changed.

## 1. q2.tex:9
Original: The extra term penalizes normalized soft-area error on training crops, rather than constraining whole-tile totals.
Suggested: The added term penalizes valid-normalized soft-area error on training crops.
Protect: Retain the crop-level loss formula; do not recast crop supervision as a whole-tile equality constraint.

## 2. q2.tex:28
Original: This result supports Grid for this experiment, rather than general optimizer superiority.
Suggested: The fixed-budget comparison selects Grid--area.
Protect: Keep every optimizer's fixed budget and adverse candidate results in the comparison; do not claim universal optimizer superiority.

## 3. q2.tex:25
Original: Here $\operatorname{clip}$ bounds the total to valid support. Scalar correction changes totals without changing the map.
Suggested: Clipping enforces valid support; scalar correction changes totals while preserving map pixels.
Protect: State scalar/map separation once and preserve separate map-IoU versus scalar-area table columns.

## 4. q2.tex:25
Original: unfamiliar regions require a declared pooled fallback and local validation.
Suggested: the fitted coefficients are specific to the attachment's source regions.
Protect: Q3 does not apply the scalar coefficients, so avoid implying that an unfamiliar-region correction was validated or used.

## 5. q2.tex:68
Original: these scale-specific categories describe neither depth nor official severity.
Suggested: these are scale-specific relative-extent categories.
Protect: Keep the explicit user-defined thresholds and spatial scale; do not label the grades water depth or official severity.

## 6. q2.tex:75
Original: These empirical residual envelopes have nominal 90\% central quantiles but no 90\% coverage guarantee:
Suggested: The empirical 90\% central envelopes achieve
Protect: Keep the actual 86.36%/79.62% coverage, sample counts and flags. The rewrite must not imply calibrated 90% coverage.

## 7. q3.tex:2
Original: The 1.2220-km$^2$ consensus is a conditional candidate for exposure scenarios; agreement between model branches supplies no independent validation of event flooding.
Suggested: The 1.2220-km$^2$ agreement core supplies the footprint for exposure scenarios.
Protect: Keep the shared-input dependence in methods and the independent-observation limitations/results later. Never rename it confirmed inundation.

## 8. q3.tex:15
Original: Matching marginal digital-value distributions provides neither physical SAR radiometric calibration nor local probability calibration; sensor, label and scale differences remain.
Suggested: CDF mapping aligns digital-value distributions; radiometric and target-probability calibration remain separate tasks.
Protect: Retain the exact stored-DN features, encoding choices and sensor/scale sensitivity table.

## 9. q3.tex:19
Original: The two branches share inputs, so their agreement is complementary support.
Suggested: The intersection retains agreement between branches sharing the same optical/SAR inputs.
Protect: Keep this mechanism here instead of repeating 'not independent validation' in every caption.

## 10. q3.tex:33
Original: The source chip-area cutoffs are not used to assign a regional disaster grade to this approximately 100-km$^2$ frame. Their mechanical extrapolation is retained only as an Appendix diagnostic.
Suggested: Regional intensity is reported as area share; chip-scale cutoffs are examined separately in the Appendix.
Protect: Do not transfer tile absolute-area thresholds to the 100-km² frame or remove the regional share result.

## 11. q3.tex:35
Original: These deterministic scenarios are conditional on their model and screening choices.
Suggested: These are deterministic model-and-screening sensitivity scenarios.
Protect: Preserve the adverse four-component lower-BIC result and the wider 4.4412/1.5212-km² structural sensitivity.

## 12. q3.tex:38
Original: Source-class positives and local-core intersections are unvalidated target candidates.
Suggested: Source-class positive areas and their intersections with the local SAR core are shown separately.
Protect: The table's model-positive semantics and the target-label gap must remain stated in the surrounding methods/results.

## 13. q3.tex:47
Original: Seasonal change also remains in the January baseline; these temporally separated checks establish neither July7 accuracy nor breach causation.
Suggested: The checks address dated observation consistency; January seasonality and July7 reference-label availability remain separate issues.
Protect: Keep every acquisition date, clear denominator, adverse 0/0 SCL result and spectral-offset support. Update only after verified new observation outputs.

## 14. q1.tex:35
Original: This reference-year map supplies associations, with unverified temporal correspondence, rather than contemporaneous truth or causal attribution.
Suggested: The 2021 reference map supplies land-cover-associated error strata; temporal correspondence to the attachment is unverified.
Protect: Keep the reference year and association-level interpretation once; retain the tree-cover sign change and cropland/water FP/FN opposition.

## 15. q4.tex:48
Original: These are conditional planning inputs, not counts of confirmed displaced people.
Suggested: These modeled exposure counts define the planning inputs.
Protect: Keep WorldPop support/NoData semantics and the separate core/unresolved counts. Never call them surveyed victims.

## 16. future_work.tex:11
Original: This is a scenario comparison.
Suggested: (Delete this redundant sentence.)
Protect: The preceding sentence already says 'In 24 paired simulations'. Keep that phrase and all resource assumptions and numerical outcomes.

## 17. q5.tex:93
Original: These are conditional simulation outcomes, not measured rescue benefits.
Suggested: These outcomes describe the specified simulation.
Protect: Keep '24 paired simulations', the case-specific minimum-coverage mean definition and planning assumptions in the methods/results. No field rescue benefit is claimed.

## 18. summary.tex:10
Original: The comparison favours feedback and feasible fairness under finite resources; it measures simulated performance, not realised rescue benefits.
Suggested: The paired simulations favour feedback and feasible fairness under the stated resource limits.
Protect: Keep the 24-case simulation label and case-minimum averaging statistic. Do not replace modeled performance by operational rescue claims.

## Evidence that cannot be removed

- **Q2 baseline negative bias:** Legacy corrected development Bias −0.04411 and the newly selected exploratory recipe’s adverse external metrics must remain in the evidence.
- **Q2 interval coverage:** Actual 86.36% development and 79.62% historical central-envelope coverage and missing Level IV reference samples cannot be deleted.
- **Q3 optical disagreement:** Already inspected July3/13 SCL6 support 0/0 and the 0.0024/0.0076-km² spectral-offset results stay archived and accurately summarized.
- **Q3 sensitivity:** Encoding intersections 1.2220/0.1164/1.2436 and alternative GMM component/BIC outcomes are substantive results, not defensive prose.
- **Q5 adverse policies:** Risk-Fair underperformance, retained local stock and Risk-Efficiency’s 0.93% mean case-minimum coverage stay in the comparison.