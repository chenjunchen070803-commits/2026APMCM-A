# Prospective review addendum for the bounded exploratory Phase II

The original review freeze and Phase I files remain unchanged. Phase I's new scalar recipe improved its fit-block OOF score but worsened development MAE and absolute bias, and worsened historical absolute bias. This result is already known when designing Phase II. Therefore Phase II is explicitly an audit-informed exploratory extension, not fresh validation or a previously unseen test.

The parent authorized at most six additional fixed recipes: pooled/regional reference-area-weighted L1, raw map total, RF total, fixed half-RF/half-map and fixed half-old-L1/half-map. Previously frozen candidates may remain in the common OOF comparison, giving a transparent finite 13-candidate pool; they are not redefined. The selection score and spatial folds stay unchanged. Candidate definitions and coefficients/winner freeze before one further development/historical evaluation, followed by no further expansion or reselection.

## Additional non-negotiable checks

- Weighted L1 uses the original **551-training** first area quartile, 0.089289713535 km², as the positive offset. For each fold, reference-area weights use only that fold's fitting labels; the normalizing mean is computed on those training rows. Held-out or evaluation reference areas never enter fitting weights.
- The fixed half-old-L1/half-map recipe has a fitted component. In OOF evaluation that old L1 component must be refitted on the fold's 38 training rows, even though the blend coefficient is fixed. The all-57 legacy parameters may be used only for the final frozen external comparison.
- Fixed mixtures do not justify searching their mixture coefficient after viewing development results. Raw/RF anchors use unchanged pixel predictions and thresholds.
- Phase II may produce another negative result. Preserve it, stop the expansion and retain an explicitly stated multi-objective policy choice. Choosing the frozen raw-map total as the primary geometric estimate can trade a modest MAE increase for less negative bias; this is a choice among known estimands, not newly demonstrated across-dataset performance.
- Original scalar, pixel, Q3 and Q4/Q5 artifacts stay read-only. All results and amended provenance remain in the new improvement directory.

This addendum is written before inspecting any new Phase II OOF/candidate output. A subsequent protocol hash receipt and numerical checks will be recorded in separate audit files.
