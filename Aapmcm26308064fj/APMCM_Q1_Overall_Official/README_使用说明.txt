APMCM A Problem 1 — aggregate presentation, four-part structure, official template.

Compile `main.tex` with pdflatex twice to obtain the six-page English Q1 body.
`sections/problem1.tex` is the reusable section for the eventual complete contest paper.

All figures are data-driven and retain their CSV/MAT provenance. Five primary figure
PDFs are the previously supplied MATLAB exports; Fig 4 was re-rendered from the SAME
CSV evidence to emphasize the overall spatial-validation and sensitivity results.
Run `matlab/RUN_ALL_AND_ZIP.m` on MATLAB R2024a to regenerate the six graphics,
including the revised Fig 4. The new MATLAB Fig 4 has not yet been executed locally.

Unlike the earlier report, the main body does not include separate East/West result
panels. Detailed transfer stress-test results are retained in
`data/cross_region_summary.csv` and `sections/problem1_spatial_transfer_supplement.tex`.
The poor east-to-west transfer (5.02% IoU) is explicitly disclosed in Limitations.

Warning: the supplied reference class has not been independently verified to mean
newly inundated land. Fourth optical channel band identity is also unconfirmed.
