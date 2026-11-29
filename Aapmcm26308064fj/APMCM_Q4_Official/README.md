# Problem 4 — spatial exposure and comprehensive priority assessment

Open `main.pdf` for the English chapter or `docs/CHINESE_WALKTHROUGH.md` for a Chinese explanation. The include-ready body is `sections/problem4.tex`; figures and tables have Q4/q4 prefixes. Original competition `.cls/.cfg` are copied without edits; compact standalone text settings live only in `main.tex`.

The current primary input is Q3 `Q3_REAL_PREOPT_CONSENSUS_v2` (1.2220 km²). The local physical-only footprint is a separate scenario. This project does not train or modify the image model.

## Reproduce

From this directory in PowerShell:

```powershell
./BUILD.ps1 -RunModels    # source GIS -> population -> assessment -> MATLAB -> LaTeX
./BUILD.ps1              # cached results -> generated tables -> MATLAB -> LaTeX
./BUILD.ps1 -SkipMatlab  # cached final figures -> LaTeX
```

MATLAB is `D:/matlab/bin/matlab.exe`; LaTeX uses `pdflatex` twice and the copied `texdeps`. Python uses `.venv/Scripts/python.exe` and pinned `requirements.txt`; the installed environment inherits system packages. A fresh environment can be installed with `python -m venv .venv` and `.venv/Scripts/python.exe -m pip install -r requirements.txt`. Set `PYTHONIOENCODING=utf-8` if required by a Chinese Windows console; do not use `-X utf8` with the machine's legacy `.pth` files.

Required sibling sources: `APMCM_Q3_Official/results/geography` and `/final`, Q2 `data/EXPERIMENT_PROTOCOL.json`, `shared_external/worldpop`, `shared_external/osm`, and the original six GIS archives in `APMCM_A/data/hengzhou/source_recheck_20261127`. Extracted GIS and projected vectors are also retained under `data`.

## Outputs

- `results/assessment_units.csv`, `assessment_units_utm49.geojson`: 117 units, exposure, scores, grades, rank robustness.
- `priority_score.tif`, `population_primary_exposure.tif`, `new_fraction_observed.tif`, `population_people.tif`, `population_support_fraction.tif`, `assessment_unit_id.tif`: common-grid GIS layers.
- `boundary_sensitivity.csv`, `weight_sensitivity.csv`, `grade_sensitivity.csv`, `entropy_weights.csv`, `units_2km.csv`: checks and comparison baselines.
- `rescue_sectors.csv`: eight-sector Q5 interface; no invented township names.
- `data/MODEL_PROTOCOL.json`, `results/verification.json`, `docs/EVIDENCE_MAP.md`: protocol and audit trail.
- `figures/matlab_output/Q4_Fig*.pdf/.png/.fig`: native MATLAB final figures.

Observed/source-derived layers and planning assumptions are separated in the protocol and chapter. Classification-unresolved population is retained; source population NoData is not a surveyed absence of residents. NCDC layer reuse terms have not been independently established; consult the source manifest before redistribution beyond the competition workflow.

Targeted final redraw: `RUN_Q4_FIGURES(1)`. With no argument, the MATLAB entry retains its complete figure build.

Final PDF export uses a temporary white canvas anchor and embedded-font MATLAB `exportgraphics`; PNG and editable FIG retain the previous workflow. `docs/FONT_EMBEDDING_AUDIT.json` records the accepted at-most1pt white-edge rounding and clean Poppler checks.

Standalone chapter header now defaults to Team # XXXXXXX. Set a contest team with `./BUILD.ps1 -SkipMatlab -TeamNumber 1234567`; numerical outputs remain frozen.
