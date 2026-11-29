# Historical Python training sources

`../SOURCE_MAP.json` records SHA256, source locations, dependencies, roles and execution status. The original six Stage6 files match their members in `C:/Users/34009/Downloads/Q1_Aggregate_Official_MATLAB.zip` byte for byte. The added `stage1_reference.py` and `stage5_network.py` match `APMCM_A/scripts/` byte for byte. No training was performed when assembling these references.

## Which source produced which model

| Source | Artifact / role | Evidence |
|---|---|---|
| `stage6_q1_features.py` | `rf_cooc.joblib`: selected 22-feature, 16-tree RF; also base/multi/opt/lee candidates | Original supplied source and checkpoints; the RF22 training run log was not recovered. Q2 locally recomputed the frozen RF's development predictions. |
| `stage6_q1_common.py` | Shared read/feature/area/split functions for diagnostic scripts | Original source; same 22-feature formulas extracted into Q2 `q2_models.py`. |
| `stage6_q1_otsu.py` | Global/per-tile unsupervised SAR Otsu comparators | Original source and supplied development tables. |
| `stage6_q1_repeat.py` | Three-seed training/development stability | Not spatial cross-validation; does not produce the selected checkpoint. |
| `stage6_q1_sensitivity.py` | SAR gain and optical/SAR shift diagnostics | Development-only; its all-pixel scope must remain distinguished from conditional-valid area evaluation. |
| `stage6_q1_channel4.py` | Fourth-storage-channel hypothesis ablation | Historical unselected experiment. |
| `stage1_reference.py` | Original seven-feature `reference_rf.joblib`, initial spatial split | `training_evidence/legacy_rf/`, input audit manifest; this is the old baseline. |
| `stage5_network.py` | Ordinary and area-loss 12-epoch U-Nets used by Q2 | `training_evidence/network/`: both histories, info files, run logs and original CPU environment. Not a Q1 final model. |

The U-Net run arguments were `--model normalized_unet` / `--model area_unet --area-weight 1`, with `--epochs 12 --crop 96 --threads 2 --seed 20261126`. Both used batch 8, AdamW lr 0.001, weight decay 0.0001, 29,857 parameters. Their normalization uses valid pixels on a spatial stride-4 lattice in both image axes (one sixteenth of pixels), from the 551 training tiles only, with standard deviation floored at 0.03. This is the historical Python training protocol, distinct from the later native MATLAB experiment.

## Original layout and dependencies

These are preserved original scripts, not path-adapted launchers. They derive `ROOT` from the script's parent directory; importing a Stage6 script can immediately run an experiment. Do not import or launch these scripts in a frozen official output directory.

For a future training replay, create a new isolated `replay/project/scripts/` directory, copy the original scripts there, copy `training_evidence/inputs/spatial_split.csv` to `replay/project/results/stage1/spatial_split.csv`, and copy `reference_rf.joblib` to that same Stage1 directory for the legacy comparator. Put the extracted `Attachment 1 Model Training Dataset/` directory under `replay/`. The RF scripts read the TIFF paths relative to `replay/`; the U-Net script instead needs `--tar` pointing to a TAR with exactly those member paths. All outputs must go into this new workspace. The original Stage1 split/trainer additionally needs `training_evidence/inputs/dataset_manifest.csv` at `project/results/reference_audit/dataset_manifest.csv`.

Typical commands after staging the layout (not executed in this source audit):

```text
python replay/project/scripts/stage6_q1_features.py --sample 192 --trees 16 --jobs 4
python replay/project/scripts/stage6_q1_otsu.py
python replay/project/scripts/stage6_q1_repeat.py
python replay/project/scripts/stage6_q1_sensitivity.py
python replay/project/scripts/stage5_network.py --tar ATTACHMENT1.tar --model normalized_unet --epochs 12 --crop 96 --threads 2 --seed 20261126 --out-dir NEW_ORDINARY_OUTPUT
python replay/project/scripts/stage5_network.py --tar ATTACHMENT1.tar --model area_unet --area-weight 1 --epochs 12 --crop 96 --threads 2 --seed 20261126 --out-dir NEW_AREA_OUTPUT
```

RF/reference dependencies: Python standard library, NumPy, pandas, SciPy, scikit-learn, joblib, tifffile and matplotlib; Otsu/channel-four scripts also require scikit-image. Stage1 uses Pillow. U-Net source imports NumPy, pandas, Pillow, PyTorch, SciPy and joblib. `training_evidence/network/environment.json` records the actual original network CPU environment (Python 3.13.5, torch 2.10.0+cpu, sklearn 1.8.0). That file does not establish a complete RF22 training environment. Q2's tested frozen inference environment is separately pinned in its `requirements.lock.txt`.

## Spatial CV source gap

The pooled training-only spatial CV IoU **69.4045034616%** is preserved in `../data/spatial_cv_summary.csv`, with three validation fold sizes 183, 184 and 184. `../data/protocol_manifest.json` describes Stage7 train-only spatial CV. The exact Stage7 generating script, fold assignment source and run log were not found in the project or the inspected original Q1 packages. `stage6_q1_repeat.py` does not reproduce this CV. The table can be inspected and redrawn; a full CV training replay requires recovering those missing sources. No substitute CV was invented or rerun.

## Active document sources

Final Q1 figures are produced by `../matlab/RUN_Q1_NATURE_FIGURES.m` and `../matlab/RUN_Q1_CROSS_REGION_SUPPLEMENT.m`. `q1_appearance_summary.py` produces the appearance table; `../BUILD_Q1.ps1` builds figures and the paper from frozen source tables. The Python plots inside the historical experiment scripts are not the final MATLAB figures. Paper sources are `../main.tex`, `../sections/`, the unchanged class/config and `../texdeps/`.
