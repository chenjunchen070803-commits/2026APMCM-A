# New replayable train-only spatial CV, 2026-11-28

This is a new, independently fixed protocol. It does **not** reproduce, replace or establish the missing source of the historical 69.404503% Stage7 CV. The original Q1 paper, old CV CSV/figures and selected checkpoints remain untouched.

Before reading any image label or computing any model outcome, `run_cv.py` writes `results/protocol.json`, all three-fold membership rows and exact role-specific ID lists. Within each region, the coordinate-verified training grid columns are divided into three contiguous segments using `numpy.array_split`. Fold k tests segment k in both regions. Non-test columns within one column of any held-out column are buffers, not training data. Every one of the original 551 training IDs is tested exactly once. No calibration, development or historical-test tile is opened.

The fixed train/test/buffer counts are 348/183/20, 328/184/39 and 348/184/19. Matching an old table's fold sizes does not identify its unknown original fold assignment or source. The new explicit column groups and IDs define this experiment.

Each training tile has one shared fixed sample of up to 192 valid pixels, without replacement, from the seed-20261128 stream in ascending tile-ID order. Both RFs use exactly the same sample indices; the NPZ archives their IDs, linear pixel indices, feature values and labels. RF7 is exactly the first seven features of the same `cooc` RF22 feature tensor. Forests use 16 trees, maximum depth 12, minimum leaf 10, `sqrt` feature selection and seed 20261126. Threshold is fixed at score >0.5. Every fold initializes and fits new forests using only its training IDs. New fold checkpoints are saved under this supplement's `results/models/`; no old model is loaded or overwritten.

Valid support excludes joint four-channel optical-zero/SAR255 cells, the same conditional padding convention. Area totals use WGS84 ellipsoidal row weights. `area_weighted_MAE_km2` is the mean, over held-out tiles, of the absolute difference between pixel-area-weighted predicted and reference totals. This retains the benchmark's area-MAE units, km² per tile. Pooled IoU/F1/recall sum held-out confusion counts before taking ratios; they are not means of fold percentages. Aggregate RAE and support-normalized area error are also exported, with zero-reference errors retained.

## Commands

From `D:/APMCM_A_Full_Project`, using the existing isolated Python 3.12 environment:

```powershell
& 'APMCM_Q2_Official/.venv/Scripts/python.exe' -u 'APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128/run_cv.py' --dataset-root 'D:/APMCM_A_Full_Project/APMCM_A/data/attachment1_local' --output-dir 'D:/APMCM_A_Full_Project/APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128/results_new_run' --jobs 2 *> 'APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128/replay_new_run.log'
```

The default output is `results/`; an existing output directory is always rejected, including failed partial output. Choose a new directory to replay without overwriting. `--wall-budget-seconds 1140` is the default wall-time guard, checked between tile and forest operations. No GPU training is used.

`q2_models.py` is a byte-identical copy of the tested Q2 feature/network definitions. Only its `make_features` function is used, without loading any neural checkpoint. `spatial_split.csv` is an unchanged copy of the official Q1 split. `requirements.lock.txt` pins the existing Q2 runtime dependencies. Raw attachment TIFFs are external inputs.

After the default `results/` run has completed, optional final MATLAB graphics:

```text
D:/matlab/bin/matlab.exe -wait -batch "addpath('D:/APMCM_A_Full_Project/APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128'); PLOT_REPLAYED_CV" -logfile "D:/APMCM_A_Full_Project/APMCM_Q1_Overall_Official/supplement/replayed_cv_20261128/matlab_plot.log"
```

## Evidence files

- `run_cv.py`, copied feature definitions, split and dependency lock: executable source and dependencies.
- `run.log`: actual complete/partial runtime output; `results/COMPLETE.json`: completion status and pooled metrics.
- `results/protocol.json`, `membership.csv`, `fold_ids.json`, `membership_with_support.csv`: fixed protocol and exact train/test/buffer membership with valid support.
- `results/tile_support.csv`, `fold_support_counts.csv`: per-tile and fold/region/role support counts and areas.
- `results/sampled_training_pixels.npz`, `model_training_history.csv`, `models/`: exact shared sampling and six new forest checkpoints.
- `results/per_tile.csv`, `summary.csv`: paired out-of-fold errors and fold/pooled/region metrics.

Interpretation: this checks within-training-region spatial generalization under the new blocked protocol. It does not turn the original historical set into a fresh blind test, validate land-cover categories, or establish performance on Hengzhou.

## Completed run and independent checks

The actual paired run completed in **95.563 seconds** using two CPU forest threads. All 551 tiles have nonzero valid support, comprising 34,933,441 valid pixels and 2,620.526959 km². Five reference-positive areas are zero; those tiles remain in FP and absolute-area accounting.

| Pooled held-out metric | RF7 | RF22 |
|---|---:|---:|
| IoU (%) | 64.8670169 | 69.7209649 |
| F1 (%) | 78.6901081 | 82.1595198 |
| Recall (%) | 76.7221553 | 78.2210075 |
| Area-weighted tile MAE (km²) | 0.4694406851 | 0.3728136730 |
| Aggregate relative absolute area error (%) | 31.5296841 | 25.0397925 |

The area-MAE reduction is 20.5834337%. Each fold improves IoU and area MAE. The folds differ materially in reference prevalence, so pooled percentages are not interchangeable with development results or a new event's performance.

`audit_cv.py` was actually executed. It independently reconstructs column ranks from west coordinates, checks all membership/buffer distances, confirms every ID is tested once, recomputes pooled metrics and area identities, validates every shared sampling index count/uniqueness, and reloads both models on one fixed test ID per fold to reproduce all six confusion-count checks. All 30 files in the pre-existing Q1 SOURCE_MAP retain their recorded hashes. Details are in `results/INDEPENDENT_AUDIT.json` and `audit.log`.

## One-page appendix and preserved combined chapter

`sections/replayed_cv.tex` is an include-ready method/counts/results/figure supplement with `q1replay` labels. The only graphic dependency is `results/Replay_CV_20261128.pdf` (with PNG and native FIG also provided). A caller must put its directory on the graphics search path. It makes no bibliography additions and does not modify the original Q1 chapter.

`BUILD_REPLAY.ps1` plots in MATLAB and compiles the standalone `appendix_main.tex` preview. It then uses `build_full_q1.py` to create a **new** `../../main_with_replay.tex` wrapper from the unchanged original `../../main.tex`, inserting the supplemental input before the document end. Two-pass compilation of this full source produces the separate **eight-page** `../../Q1_Chapter_With_Replay.pdf`; every page is verified to say Page 1--8 of 8, and references are resolved. The original `main.tex`, seven-page `main.pdf`, historical CV table and three frozen RF checkpoints retain their recorded hashes. Temporary `TEXINPUTS` locates the unchanged original class/texdeps and is restored afterward.

The wrapper/verification utility uses system Python with **PyMuPDF 1.27.2.3**, separately from the isolated CV runtime. `assemble_appendix.py` is retained as a historical concatenation utility and is no longer called by the active build. Use `./BUILD_REPLAY.ps1 -SkipMatlab` to recompile without regenerating graphics. `results/APPENDIX_BUILD.json` records original/combined PDF hashes, all eight header checks and reference/overflow checks; `results/FIGURE_PDF_QA.json` records rendered QA.

The first MATLAB plotting attempt exposed mixed numeric/`pooled` CSV import inference; explicit string types fixed it, and the failed log is retained as `matlab_plot_failed_01.log`. Initial two-page appendix layouts were reduced to one page by concise prose and local line spacing; the original class and paper remain unchanged. The final layout has no Overfull warning and uses editable vector figure text.
