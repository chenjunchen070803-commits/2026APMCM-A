# Radiometry cache interface

`radiometry_aligned_inputs.npz` SHA256:
`912fc6985dc2e22584f405e5ba61b7023b3dfbce2c1b0869f5751956c494cc81`.

All spatial arrays use the frozen 614×418 EPSG:32649 grid, with 20-m cells.

| Key | Processing |
|---|---|
| `hh_log_meanDN_20m`, `hv_log_meanDN_20m` | Exclude native DN0/65535; average linear DN from the native SAR window onto the20-m grid; apply10log10. No3×3 smoothing yet. |
| `hh_log_meanDN2_20m`, `hv_log_meanDN2_20m` | Same native window/resampling, averaging squared DN before10log10. This reproduces the original geography-level feature. |
| `hh_log_meanDN_smoothed3`, `hv_log_meanDN_smoothed3` | Apply10log10(uniform_filter(10**(previous20mfeature/10),3)). This is the alternative local-GMM input and the matching convention for a coupled Q2 encoding. |
| `before` | Original four January RPC/DEM stored-DN channels. |
| `common`, `pre`, `roi`, `slope` | Frozen central support, baseline reference water, ROI and DEM-derived slope. |

The actual original encoder (`06_encode_q2_transfer.py`) reads `change_arrays.npz['hh']`. The preceding `04_water_and_change.py` has overwritten that variable with the3×3-smoothed feature before saving it. Thus the coupled alternate encoder must use the **smoothed** key above, preserving the existing chain. Merely substituting an unsmoothed geography-level field would introduce a second processing change.

For an independent baseline gate, construct the squared-DN smoothed feature as
`10*log10(uniform_filter(10**(hh_log_meanDN2_20m/10),3))`, with the original SciPy default boundary mode, and compare it with original `change_arrays.npz['hh']` before encoding. The local-GMM squared-DN branch already reproduces the saved posterior exactly.

`conditional_DN_exponent1_local.tif` is the alternative local core (2.5040km²). Its1.7988km² intersection in this audit uses the **old frozen model-positive mask**. A new coupled CDF encoding/inference belongs to the separate model study and must be labeled separately.

Geometry controls use `geography/aligned_arrays.npz['after']`, the original July13 RPC/DEM output. They do not use `registration/registered_arrays.npz['after_registered']`, to which the earlier optical-to-January translation was applied.
