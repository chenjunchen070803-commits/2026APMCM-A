# Frozen-baseline Q3 model study

Only `model_study/` and the explicitly owned new scripts were written. The original Q2/Q3 projects and new revision's `baseline/` are read-only. All additional masks are scenarios; no output establishes independent inundation accuracy or replaces the canonical baseline.

## Start here

- `FINDINGS_ZH.md`: numeric Chinese findings, including adverse results and exact scope limits.
- `METHODS_EN.tex`: English method draft, source-positive/local sets, three encodings, controlled scenarios and post-hoc disclosures.
- `FINAL_PLOT_BUNDLE.mat`: 133 MATLAB-safe fields for the completed core/GMM/coupled study. `FINAL_MAT_FIELD_MAP.csv` maps original NPZ names to valid variable names (`0.7` becomes `0p7`).
- `fullchain_shift/FULLCHAIN_SHIFT_BUNDLE.mat`: separately completed four full-chain cases, preserving the main MAT while parent plots read it.

Grid:614rows×418columns, EPSG32649,20m. Every binary area uses0.0004km²/cell on the applicable common support. `x,y` are UTM metres; `lon,lat` are degrees. Images are stored-band×row×column. For an explicitly assumed storage3/2/1 RGB display in MATLAB: `permute(before([3 2 1],:,:),[2 3 1])`. Stored band identities are not independently spectrally calibrated.

## Exact data roles and definitions

`baseline/canonical_masks.npz` remains the source of common/pre/post/persistent/centralraw/retreat/local/core/unresolved. Canonical raw is `post & ~pre`=1.6104km². Legacy3.0908km² is a different loose diagnostic, never the central raw set. No target truth or area-driven model/encoding selection is introduced.

ThreeGMMs use the same100,000 sampled SAR-valid rows, seed20261128,n_init3, full covariance, reg1e−5, maxiter300 and fixed original smoothing/standardization. Water component minimizes summed log-DN means. k4 has the lowest BIC; k3 stays the original reference rather than being relabelled BIC-optimal. Source-model positives represent the attachment class, not verified total water.

CDF-HH/linear-HH/CDF-HV inference is actually rerun from the archived patches and manifests. RF/areaNN/fused patch probabilities and mosaics are exactly reproduced. Rational fusion and threshold checks pass. A smaller marginal-distribution difference is a construction property, not independent transfer validation. Near-identical HH/HV byte histograms still yield different spatial results.

The core protocol was frozen before refitting/diagnostics (`PROTOCOL.json`+SHA/time). Parent-authorized DN-coupled structural scope is registered separately in `STRUCTURAL_ENCODING_AMENDMENT.json`. Its baseline smoothed arrays and12patchCDF encode bitwise; newlocal matches the independent sensor study exactly. `FULLCHAIN_SHIFT_PROTOCOL.json` is a separately disclosed post-hoc four-case extension after the earlier diagnostics were inspected. None chooses a preferred shift or DN interpretation.

## Tables and maps

- `gmm_models.json`: all means/covariances (standardized and original-log units), weights, BIC/AIC, convergence/iterations and processing statistics.
- `gmm_components.csv`, `posterior_k2/3/4.npz`: per-component parameters and all component posterior maps. Posterior entries are uncalibrated mixture memberships.
- `fit_sample.npz/csv`: common sample indices, rows/columns and coordinates; the three k use exactly this sample.
- `gmm_scenarios.csv`: complete post/raw/local/core ledger for three k, named module drops and single-factor cases. Includes the unchanged canonical reference.
- `encoding_branch_ablation.csv`: all3k×3encoding×3branch source-positive/core comparisons. Source-positive areas and removed local areas are distinct quantities.
- `module_ablation.csv`, `one_factor_sensitivity.csv`: finite predeclared ablations; dropping pre-subtraction alone is redundant under retained buffer/C24 rules.
- `paired_support_shift.csv`, `shift_masks.npz`:25 baseline-gate-only shifts. They do not move the Q2 optical input and must not be described as full-chain replay.
- `fullchain_shift/paired_fullchain_shift.csv`:4orthogonal20m shifts. Each has its own same-domainzero and shiftedCDF/Q2 inference,8runs total. Zero areas can differ from global1.2220 because support and targetCDF are recomputed consistently per pair.
- `coupled_dn_convention/coupled_comparison.csv`: old/newlocal×old/newmodel-screen4way ledger and newbranch comparisons. Local-only1.7988 differs from coupled1.8868km².
- `gmm_masks.npz`, `scenario_geotiffs/`: all central/ablation masks and differences; differencecodes1=baselineonly,2=scenarioonly. Zero outside support does not establish dry ground; always use the common/paired support.
- `difference_context.csv`, `difference_locations.csv`: locations and descriptive strata by source2025LULC code, Jan-water distance and built-distance. Only code5crop/code7built inherit documented existingQ4 meanings; other codes remain numeric. Distances use the20m detected-water/built grid, not surveyed shoreline positions.
- `difference_population_support.csv`: existing modeled counts plus supported/unsupported area. Unsupported source cells are not verified uninhabited. `coupled_dn_convention/difference_context.csv` adds corresponding coupled contexts.
- `encoding_marginal_diagnostics.csv`, `encoding_SAR_histograms.csv`: inspectable target/training byte marginals; no KS hypothesis-test pvalues or independent-pixel claims.
- `gmm_core_pairwise_agreement.csv`: agreement only, not accuracy.

## Verification and software

`VERIFICATION.json`:102 runtime checks, including exact baseline sets and Q2replay. `INDEPENDENT_VERIFICATION.json`:285 independent checks reconstruct BIC/posteriors from archived parameters, sample indices, areas and stratum partitions. `STRUCTURAL_STRESS_VERIFICATION.json`:78 checks covering unchanged150baseline snapshots, DNcoupling and all8full-chain inputs/mosaics/masks, with the SAR byte channel identical within each paired shift.

The DNcoupling's first metadata finalization failed because Windows defaultGBK decodedUTF8JSON. `attempt01_script.py` and the failure explanation are retained. The successful inference preceded that error; explicitUTF8 decoding and hash-verified reuse completed the artifact, with no changed numerical setting or failed numerical assertion.

`MATLAB_TRANSPORT_VERIFICATION.json` and `matlab_transport.log` record a real MATLAB R2024a read-only load of both finalMAT files. All133main fields are valid MATLAB names; grid size, k2/k3/k4 cores, coupledcore and four shiftedcores pass native assertions. No GPU was used.

Reproduction sequence (completed destinations are protected; use a fresh clone/output location for replay):

```powershell
python scripts/replay_frozen_q2_models.py
python scripts/model_study.py
python scripts/coupled_dn_convention.py
python scripts/fullchain_shift_stress.py
python scripts/verify_model_study.py
python scripts/verify_structural_stresses.py
```

Native transport check: add this revision's `scripts` directory to MATLAB and run `VERIFY_MODEL_STUDY_MATLAB`.

The coupled scenario also needs the frozen `sensor_geometry/radiometry_aligned_inputs.npz` and conditionalDN1 mask produced by the separate sensor study. GMM/geospatial calculations use the existing Python3.10 environment; model replay uses the original Q2`.venv`Python3.12/unchanged inferenceCLI. No GPU training or library/environment modifications were performed.
