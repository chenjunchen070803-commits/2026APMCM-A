# APMCM 2026 A / Question 1 — official-template four-part revision

## Four sections
1. Specific Analysis (problem-specific mechanism and evaluation goals)
2. Model Preparation (data audit, spatial split, preprocessing, geodetic areas)
3. Model Establishment (Otsu, 22-feature RF, U-Net, metrics)
4. Model Solution (model comparison, FP/FN errors, spatial checks, sensitivity and real examples)

Model Solution begins on **page 3 of 6** and occupies pages 3–6. The original `apmcmthesis.cls` and `.cfg` are unchanged.

### Reproducibility
- Compile with `pdflatex main.tex` twice at the project root.
- For insertion into the full manuscript, use `\input{sections/problem1.tex}` under the Question 1 section; remove or adapt the standalone `\setcounter{section}{4}` in `main.tex` if the enclosing document already provides numbering.
- All six figure PDFs in `figures/` are exports from the user's MATLAB run; source and CSV/MAT inputs are retained in `matlab/` and `data/`.
- Python reference models and scripts are retained in `python_reference/` for inspection.
- Key development statistics are not claimed to be new blind or external-event test results.
- Optical fourth-band identity, reference-label physical meaning and land-cover truth still require verification.

### Reference-comparison answer
See `docs/REFERENCE_PAPER_EASTERN_REGION.md`. The user-supplied competing manuscript reports only pooled performance, with no separate Eastern-region score.
