# Phase II: audit-follow-up exploratory scalar study

Audit-follow-up exploratory extension designed after observing Phase I development/historical failure and original Q2 outcomes. This is not a fresh blind experiment. Phase I remains unchanged. No third recipe-expansion round follows.

Joint13-candidate fitting-only spatial OOF winner: **regional_zero_sum_bounded**.
The same57 fitting tiles and three38/19 column folds determine selection. Previous pixel-fusion selection already used development data; this study does not erase that dependence.

|Set|Estimator|MAE km²|RAE %|Bias km²/tile|TotalBias km²|
|---|---|---:|---:|---:|---:|
|development|anchor_RF|0.07040754|27.4877|-0.00364969|-0.40146595|
|development|anchor_raw_map|0.06272619|24.4888|-0.01857052|-2.04275744|
|development|original_regional_L1|0.06189797|24.1655|-0.04411004|-4.85210436|
|development|regional_zero_sum_bounded|0.06985178|27.2707|-0.05441875|-5.98606276|
|development|anchor_half_RF_map|0.06109945|23.8537|-0.01111011|-1.22211170|
|development|anchor_half_oldL1_map|0.06040859|23.5840|-0.03134028|-3.44743090|
|historical|anchor_RF|0.08437584|46.2804|+0.01844074|+2.89519581|
|historical|anchor_raw_map|0.07812839|42.8537|+0.01193382|+1.87360966|
|historical|original_regional_L1|0.07217660|39.5891|+0.00044178|+0.06935887|
|historical|regional_zero_sum_bounded|0.06872675|37.6969|-0.01003219|-1.57505312|
|historical|anchor_half_RF_map|0.07936964|43.5345|+0.01518728|+2.38440274|
|historical|anchor_half_oldL1_map|0.07463248|40.9362|+0.00618780|+0.97148427|

development: no simultaneous MAE/absolute-Bias improvement; selected MAE change +0.00795381, absolute-Bias change +0.01030871 km²/tile.
historical: no simultaneous MAE/absolute-Bias improvement; selected MAE change -0.00344985, absolute-Bias change +0.00959041 km²/tile.

## Selected residual envelopes

|Set|Coverage %|Width km²|Point grade %|Modal grade %|Review %|
|---|---:|---:|---:|---:|---:|
|development|85.45|0.202282|74.55|78.18|75.45|
|historical|79.62|0.190593|76.43|74.52|74.52|

Nominal central90% residual envelopes have no coverage guarantee. The selected estimator's residual bank uses only57 residual-only rows after freeze; its2000 draws and original551-based grade boundaries are saved. PhaseII uses published seed20261128 under the pre-run UNCERTAINTY_AMENDMENT. Original regionalL1 draws, modal grades and coverage flags are recomputed and checked against published outputs in PUBLISHED_SAMPLER_PARITY.json; PhaseI seed20261129 remains separately archived.

## Reproduction

```powershell
python run_phase2.py select
python run_phase2.py evaluate
```
The commands refuse to overwrite a completed decision/evaluation. For a fresh replay copy code and frozen protocol/sidecar into a fresh output location and use `--source-root`; retain the unchanged PhaseI dependency directory.

`all13_oof_candidate_summary.csv` and `all13_oof_per_tile.csv` retain every fitting-only score/prediction. Fold parameter files and `fit_inputs_and_weights.csv` expose training-only normalization and oldcal refits. `all13_final_metrics.csv` and `all13_final_per_tile.csv` retain all frozen external results. `plot_comparison.csv` includes region scores and changes vs originalcal for MATLAB plotting. No development/historical result changes the winner.

Raw-map/half-shrinkage policies may be discussed as explicit MAE/Bias design preferences if they do not win OOF; they must not be relabelled a successful OOF selection or a new segmentation improvement. Original model weights, fusion threshold/maps, published experiments and both original manuscripts remain unchanged. This phase is complete and no third recipe expansion follows.
