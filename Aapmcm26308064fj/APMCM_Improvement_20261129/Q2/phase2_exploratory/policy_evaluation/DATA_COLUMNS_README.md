# Plotting and prediction columns

All areas are km² on the unchanged conditional-valid support. Scalar policies do not change the original Grid-area pixel map. `anchor_half_RF_map` is an audit-follow-up development-focused reporting alternative, not the unchanged OOF winner `regional_zero_sum_bounded`.

- `scalar_metrics.csv`: `phase`=development/historical, `estimator`, `region`=all/east/west, tile count; reference/prediction sums; `mae_km2`=mean absolute tile-total error; `RAE`=sum absolute error/sum reference; `signedBias_km2`=mean(pred−ref); `totalBias_km2`=sum(pred−ref). P/N columns are positive/negative tile-total error magnitudes, not pixel FP/FN areas.
- `scalar_per_tile.csv`: immutable IDs/region/reference/support, raw RF/map totals, estimated total and signed/absolute error for all five policies.
- `uncertainty_per_tile.csv`: `y`=reference, `S`=support; total estimate, 5th/95th envelope endpoints, reference/point/modal grades, four `p_level*` frequencies, review and coverage flags. Grades come from original training-only area/share thresholds, not independent disaster observations.
- `uncertainty_summary.csv`: per set/region/policy area coverage, mean width, point/modal agreement, grade-set coverage and review fraction. Seed20261128, 2,000 draws. Nominal90% does not guarantee90% coverage.
- `policy_relative_comparisons.csv`: positive `MAE_reduction_fraction`/`absolute_Bias_reduction_fraction` means improvement against the named reference; negative means deterioration. Signed/total Bias changes preserve direction. Near-zero historical baseline Bias makes relative percentages unstable; use km² changes too.
- `policy_plot_bundle.mat`: `estimator_ids` gives column order (RF, Map, oldL1, Half, ZSum). For each `development_`/`historical_` prefix: IDs, region, reference/support; estimates/endpoints/point/modal/review are N×5; grade probabilities N×5×4. Plot values directly without refitting.
- `joint_area_draws.npz`: `development`=2000×110×5; `historical`=2000×157×5; matching `*_ids` and `estimator_ids`. These are correlated signed-residual total-area draws, not pixel predictions.
- `residual_block_choices.csv`: matched draw/region/block plan for the five policies. Residual magnitudes differ by estimator; random block/bank indices match.
- `PUBLISHED_SAMPLER_PARITY.json`: recomputed oldL1 vs published raw draws/modal/coverage; `SOURCE_HASHES.json` and `COMPLETE.json` record identity and unchanged selection.
- `paper_appendix.tex`: independent supplement, labels `imp:q2:*`, no template/style changes. Full13 candidate scores/predictions remain one directory above; Phase I remains another directory above.

Neither development nor historical labels choose the frozen OOF winner in this study. The reporting emphasis on Half was chosen after viewing these already-inspected sets and is explicitly descriptive.
