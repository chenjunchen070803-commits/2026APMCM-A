# Q3 independent-observation method audit

**Support and algorithm-consistency calculations pass; event accuracy remains unmeasured.**
Independently decoded all five downloaded QA scenes from their original AOI GeoTIFFs, reprojected with nearest-neighbor onto the frozen grid, applied fixed QA buffers, and matched cached masks exactly. Maximum area/percentage difference: 0. Recomputed all 175 declared translations and both July12 spectral-offset branches.

| Acquisition | Strict clear core km² | Provider-water core km² |
|---|---:|---:|
| LC08_L2SP_125044_20260701_02_T2 | 0.1708 | 0.0000 |
| LC09_L2SP_125044_20260709_02_T2 | 0.0000 | 0.0000 |
| S2A_49QCF_20260712_0_L2A | 0.7068 | 0.0000 |
| S2B_49QCF_20260708_0_L2A | 0.0000 | 0.0000 |
| S2C_49QCF_20260710_0_L2A | 0.0604 | 0.0000 |

New acquisition dates and provider-QA/spectral support are reproducible follow-up evidence. Near-time zero clear support gives undefined water agreement, not zero accuracy. Later July12 observations show low agreement on a sizeable visible subset but differ by five days and do not identify July7 truth. Both fixed offset interpretations remain adverse and neither is chosen to improve agreement. The original model/mask has not changed; independent same-day flood-reference validation remains absent.

July12 spectral water is0.0012/0.0168km² under offset0/-0.1, with observed-core denominators0.7068/0.7064km². Provider SCL water is0. These are method outputs, not independently labeled accuracy. Item-level offset-applied flag conflicts with asset offset metadata; retaining both predeclared interpretations is appropriate. Official collection documentation and catalog issue history do not definitively resolve this specific scene.

NASA14 browse requests preserve the gray insufficient-data outcome. They do not fulfill a native250m quantitative aggregation; their useful conclusion is absence of an effective contemporaneous reference denominator. Human atlas has24 sites and120 blank dated review rows, with0 completed human labels. Output-stratified sampling is useful for review coverage, but needs weighting/separate untouched design for area accuracy claims.

## Minor wording corrections

- Landsat confidence code>=2 is medium/reserved/high depending on field, not universally medium/high. This changes the label explanation, not the conservative exclusion computation.
- Shift offsets are axial components40/80/120m; diagonal translations have Euclidean lengths sqrt(2) times those values. They are stress tests, not estimated geolocation corrections.
- NASA fallback uses GIBS WMS RGBA browse images, not quantitative native250m science-cell aggregation proposed in the original protocol; restrict it to qualitative/data-availability evidence.

## Primary sources

- [USGS QA_PIXEL official bit table](https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands): Bits0..5 contamination, bit7 water, confidence code2 medium for cloud and reserved for other three pairs.
- [USGS Landsat scaling](https://www.usgs.gov/faqs/how-do-i-use-a-scale-factor-landsat-level-2-science-products): Collection2 SR scale0.0000275 and offset-0.2.
- [Copernicus S2 processing](https://sentiwiki.copernicus.eu/web/s2-processing): Automated scene classification and product processing/radiometric baseline; SCL is not field truth.
- [Element84 EarthSearch collection documentation](https://github.com/Element84/earth-search/blob/main/docs/collections/sentinel-2-l2a.md): Some COGs have offsets already applied; documentation says asset scale/offset are to be read.
- [Element84 issue71](https://github.com/Element84/earth-search/issues/71): User-reported catalog/COG offset anomalies exist; not a provider adjudication of this specific AOI scene.
- [NASA GIBS access documentation](https://nasa-gibs.github.io/gibs-api-docs/access-basics/): WMS is visualization access; chosen output dimensions do not create native science resolution.

All13 protected original model/mask/downstream artifacts remain byte-identical. No original paper or model file was edited by this audit.