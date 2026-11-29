# Sensor semantics and stable-land geometric evidence

The new checks preserve all original products, main masks and downstream inputs. They establish one useful same-date optical relative-alignment result, identify an auxiliary reason-map semantic error, and quantify radiometric assumptions. Absolute SAR–optical registration and product-specific absolute backscatter calibration remain unresolved.

## Source metadata and physical interpretation

Both MUX products contain four uint8 channels, LEVEL1A metadata and RPC sidecars, with no geographic CRS or physical-band wavelength/unit descriptions. The order files list storage channels1–4. INPE identifies the MUX sensor bands asB5blue/B6green/B7red/B8NIR. These facts do not prove how those bands were packed into these TIFFs. TIFF color interpretations are red/green/blue/undefined, a display-level labeling that must be recorded alongside the working B/G/R/NIR assumption. The same-date empirical correlations support NIR-like channel4 and red-like channel3 (all12 correlations are saved), but they do not replace provider metadata. Stored-DN contrast is therefore the defensible name for the current index; surface-reflectanceNDWI is not established.

MUX ImageGSD is empty and XML WidthInMeters equals pixel width. The raw image transform represents local image coordinates, not metre geolocation. RPC local derivatives indicate directional scales around16.26/20.33m per nativepixel at the diagnostic point, supporting a20m working grid without equating it to an instrument accuracy claim. A fixed±30m RPC elevation perturbation displaces ground coordinates by approximately0.60m forJanuary and1.45m forJuly13 at that point. These are conditional derivatives, not estimates of DEM vertical accuracy or global geolocation error; the RPCheightdatum is unspecified.

GF3B metadata specifyLEVEL2A/GEC, dualHH/HV uint16 images,5m sampling and10m nominal resolution. ChannelQV values are11156.106445/1291.742920 and calibration constants33.0899/32.2114. Its projected GeoTIFF CRS has a custom TransverseMercator origin/ellipsoid and is preserved during reprojection. GenericWGS84/UTM49 assignment to the rawSAR would discard supplied geometry. The XML also recordsRadiometricModel0 and lacks an explicit pixel-unit description. Code0 is not independently decoded here.

The original GF3processor paper describes Level2 as geocoded detected/intensity imagery. Separately, the originalDynIceData study explicitly calibrates GF3Level2 using10log10[DN²(QV/65535)²]−K. This supports an amplitude-like detectedDN convention, while not certifying the exactGF3BFSII delivery. The present10log10(meanDN²) is a documented-convention scene-relative feature, not verifiedsigma0dB. In particular, Level1SLC32767 quantization should not be imported into a detected16bit product solely by analogy.

## Radiometric assumption experiments

For the amplitude convention, per-polarization calibration givesL_cal=L_DNsquared+20log10(QV/65535)−K. The added offsets are−48.4691/−66.3173dB. Applying them leaves channelwise median/IQR standardized features andCDF ranks exactly unchanged in the actualAOI. Thus adding these constants cannot improve the existingnormalizedGMM orrankencoder, nor does algebraic invariance establish physical calibration. Spatially varying incidence/noise effects are not included.

To test a genuinely different unit interpretation, nativeSAR AOI windows were independently reaggregated using eitherDN² orDN before log conversion, with the same3×3linear-domain smoothing,3componentGMM, sample IDs,seed, regularization andscreening parameters. The first branch reproduces the savedposterior exactly. The alternate branch is a structural stress test, not a preferred correction. Its comparison intersects the changedlocalcore with the existing frozenQ2positive mask; it is not a completealternateQ2encoding/prediction.

| Native input interpretation | Post candidate km² | Local screened km² | Fixed-Q2 intersection km² |
|---|---:|---:|---:|
| DN exponent2 | 2.9932 | 1.3804 | 1.2220 |
| DN exponent1 | 4.8348 | 2.5040 | 1.7988 |

The sensitivity is material, so the unit assumption should accompany any central footprint. Selection byBIC or water agreement would not identify the true sensor unit. Obtain the product-specificGF3BLevel2handbook or explicitprovider calibration statement before labeling absolute backscatter.

## Actual stable-land control experiment

The geometry protocol was frozen before new pixel computation. Eligible land excludes baselinepre/postwater, centralnewwater and unresolved candidates, with a120m axial exclusion, slopes above30degrees, numericalinvalid cells and availabledatedS2nonclear support. MUXCloudPercent0 is not a pixelcloudmask. MissingMUXcloud/shadowQA remains a limitation, including when anS2date isclear.

Eightfixed source/target/representation pairs were attempted. MutualSIFT matches use ratio0.70 and displacement<=400m. A scale-dependent descriptor-footprint correction requires radius3×keypointsize to remain inside eligibleland; the earlier center-only attempt is preserved separately and is not selected as an alternative result. Matchedsourcecells are assigned tofit/check by a4×4spatialcheckerboard before anytranslation fit. The30mconsensus tolerance andspatial-spread/check gates were fixed. Allcheckpoints, including outliers, enter reportedRMSE/median/p90. Controls are automaticputative features, without humanadjudication or surveyedgroundcontrol. No shift is applied to anyimage.

| Pair / representation | Matches | Fit/check | Fit/check cells | Check RMSE m | Decision |
|---|---:|---:|---:|---:|---|
| jan_mux__jul13_mux__intensity | 4 | 4/0 | 2/0 | nan | FAILED_PREDECLARED_CHECK_GATES |
| jan_mux__jul03_s2red__intensity | 2 | 0/2 | 0/1 | 67.71 | FAILED_PREDECLARED_CHECK_GATES |
| jul13_mux__jul13_s2red__intensity | 61 | 27/34 | 6/7 | 9.44 | PROVISIONAL_RELATIVE_TRANSLATION_ONLY |
| jul03_s2red__jul13_s2red__intensity | 25 | 15/10 | 2/4 | 5.99 | FAILED_PREDECLARED_CHECK_GATES |
| jan_mux__jul13_mux__gradient | 8 | 3/5 | 2/4 | 10.25 | FAILED_PREDECLARED_CHECK_GATES |
| sar_hh__jan_mux__gradient | 0 | 0/0 | 0/0 | nan | FAILED_NO_MATCHES |
| sar_hh__jul03_s2red__gradient | 0 | 0/0 | 0/0 | nan | FAILED_NO_MATCHES |
| sar_hh__dem__gradient | 0 | 0/0 | 0/0 | nan | FAILED_NO_MATCHES |

The acceptedJuly13MUX→July13S2 translation isE−9.863/N+2.188m. Its34checkpoints occupy7cells; fullcheckRMSE is9.443m,median7.060m,p9015.838m. A fitting-block bootstrap gives conditional95%translation rangesE[−11.90,−7.10],N[0.69,8.07]m; these describe samplingvariation among automaticfeatures, not absolute geolocation confidence. S2July3/13 has a small residual butonly2occupiedfitcells, so it fails the predeclaredspatialspread gate. JanuaryMUX temporal pairs lack enough spatiallyspread controls.

SAR-toJanuaryoptical, SAR-toJuly3S2 andSAR-toDEM gradientmatching return no accepted mutualtiepoints. This is a failure of the chosen simplecrossmodal diagnostic, not evidence thatSARisnecessarilymisregistered or that registration is impossible. It provides no empiricalSARopticalerror bound. Dedicated modality-invariant matching or reviewedstable road/terraincontrols could be a next task, with the same untouched spatialcheck design. The original03audit only adjustsJuly13MUX relative toJanuaryMUX and reports its selectedcheck-inlierRMSE; that quantity is not absoluteSARopticalregistration.

## What20/40/80/120m can mean

Twenty metres is oneworkingcell, and the accepted same-dateoptical check hasp90belowonecell. Forty metres is a two-cellnominal perturbation consistent with checking modest relativegrid shifts. Neither establishes SARaccuracy. Eighty/120m are four/sixcell sensitivity scales covering the~70m shifts suggested by sparseJanuaryoptical matches; because thosematchesfailspatial/sizegates andSARhasnobridgecontrol, these values are scenario distances, not measured95%bounds. The80mshorelinebuffer is an erosion/exclusion rule and cannot substitute for registration or for SARlayover/shadow assessment. Predetermineddiagonal shifts withaxialcomponents80m travel113.1m radially.

## Auxiliary reason-map correction

The originalauxiliary flag uses the loose0.5membership rawnew mask(3.0908km²), while centralnewraw is1.6104km². Its nonzero flags cover1.8688km²; the correct centralclassification-unresolved support is0.3884km². All1.4804km² excess iscentraldryclass1. The ninecentral accounting quantities are unaffected.

A newcentralreason raster is saved only underthisrevision:1=centralrawnew screened fromlocalcore;2=localcore/frozenmodeldisagreement;3=localcore/modelinputunavailable. Its nonzerounion matches the frozen0.3884km² unresolvedmask exactly. Originalrasters are notoverwritten. Q4 readsclass0 forunknownexposure,roads,sectors anddemand. Its reason-specificpopulation/area also intersectsclass0 and remainscentral-consistent, while theauxiliaryall_reason_area column exposes thelooseflags. Anyfutureinterfaceupdate should replace thatauxiliarysource/provenance only, with explicitvalidation thatmain/exposure/priority/demandvalues stay unchanged.

## Reproduction and evidence

Run scripts/sensor_semantics.py, scripts/geometry_controls.py, scripts/geometry_contact_sheet.py andscripts/build_sensor_geometry_report.py with the projectPython environment. Alloutputs are confined tosensor_geometry. TheCSVcontrol table includescoordinates,spatialroles,raw/translatedresiduals andoutliers;fixedcontactsheet selection isfirstcheckfeaturepercell. Originalmetadatafields,sourcehashes andallfailedmethods are retained.

## Primary source links

- [INPE CBERS4A sensor specifications](https://www.gov.br/inpe/pt-br/programas/cbers/sobre-o-cbers-1/cbers-04a/cameras-imageadoras): MUXphysicalB5–8B/G/R/NIRandnominal16.5m; notlocalstorageordering.
- [INPE geospatial data product catalogue](https://data.inpe.br/dados/cbers-4a/): MUXB5–8 andLevel2-DNversusLevel4-DN; localChineseLevel1AisnotINPEsurface reflectance.
- [Han etal.TheGF3SARDataProcessor2018](https://www.mdpi.com/1424-8220/18/3/835): AuthorsdescribeLevel2geocodedintensityimageryandXMLcalibration/quantificationrecords; noexplicitDNunit/65535equationforthisGF3Bscene.
- [DynIceDataoriginalresearch2023](https://www.tandfonline.com/doi/full/10.1080/20964471.2023.2230714): Publishersearch-extractedMethods3.1 statesLevel2calibration10log10[DN²(QV/65535)²]−K; studyusedolderGF3SS25m. Fullpageopenreturned403, so record retrievallimitation.
- [USGS Collection2 QA](https://www.usgs.gov/landsat-missions/landsat-collection-2-quality-assessment-bands): IndependentQAsemanticsretainedinexistingS2/Landsataudit; noderivednewgroundtruth.