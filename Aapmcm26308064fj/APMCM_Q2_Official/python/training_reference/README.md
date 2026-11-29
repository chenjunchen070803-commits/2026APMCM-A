# Preserved training references

This directory contains byte-identical original Python sources for the frozen 22-feature RF and the two 12-epoch U-Nets used by Q2. `../../SOURCE_MAP.json` is the machine-readable provenance map; `evidence/` contains original network histories/info/run logs/environment, legacy RF evidence and input manifests. No training was run when adding these files.

Read the companion Q1 `python_reference/TRAINING_SOURCE_README.md` for the full original layout, commands and dependencies. The same source/evidence copies are included here so Q2's source package does not depend on the later native MATLAB trainer. In particular:

- `stage6_q1_features.py` produces `rf_cooc.joblib` with 22 features, 16 trees, depth 12, leaf size 10, RF seed 20261126, sampled-pixel seed 20261128 and 192 valid pixels per training tile. Its RF22 training log is missing; the provided source/checkpoint and locally replayed development predictions are retained evidence.
- `stage5_network.py` produces `normalized_unet.pt` and `area_unet.pt`, with arguments `--epochs 12 --crop 96 --threads 2 --seed 20261126`, model-specific `--model`, and area weight 1 for the area branch. It needs a TAR whose members match `optical_path/sar_path/label_path` in the supplied split file. Both original 12-epoch run logs and histories are included.
- `stage6_q1_common.py` is needed by the preserved Otsu/repeat/sensitivity/channel-four scripts. These are historical comparator/diagnostic sources; repeat is not the missing Stage7 spatial-CV source.
- `stage1_reference.py` is the old seven-feature RF/split source. It does not produce the selected 22-feature Q2 RF.

All these originals derive their output/input locations from their file location. Stage them in a new isolated `replay/project/scripts/` tree with `project/results/stage1/spatial_split.csv`; RF TIFFs must be reachable relative to `replay/`. The feature experiment also loads `project/results/stage1/reference_rf.joblib` for its legacy comparator (the supplied Q1 copy has been verified equal to the original Stage1 checkpoint). Never run the originals directly inside this preserved directory or overwrite frozen weights. No path-adapted training wrapper is claimed as executed.

Dependencies: NumPy, pandas, SciPy, scikit-learn, joblib, tifffile, matplotlib; Pillow for Stage1/U-Net; PyTorch for U-Net; scikit-image for Otsu/channel-four. The original network's exact versions are in `evidence/network/environment.json`. Q2's `.venv`/`requirements.lock.txt` is the tested frozen inference environment and omits historical plotting/training-only packages such as matplotlib, Pillow and scikit-image. Use a separate training environment rather than assuming the inference lock can execute every historical diagnostic.

Q2 runtime does not import this directory. Its active frozen inference/model selection/uncertainty code is in `../run_q2.py`, `../q2_models.py`, `../build_q2_tables.py`, `../export_transfer_reference.py` and `../predict_q2_npz.py`; final graphics use `../../matlab/RUN_Q2_FIGURES.m`.
