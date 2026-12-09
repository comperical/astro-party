# M101 sampling and stellar point-spread modeling

The first samples from the M101 range codec reproduced the local brightness distributions but looked grainy and tiled. This work measured the missing spatial dependence, used some of it to improve the lossless archive, and then isolated ten foreground stars to test whether a model could reproduce recognizable structure at the scale of a single object.

The strongest stellar model learned a point-spread function (PSF) from the other nine stars. Its median held-out core error was **2.49%**, compared with **17.94%** for a circular Gaussian. This is a result for ten selected stars in one exposure.

## From the archive to the sampling problem

The M101 dataset contains 198 calibrated SDSS source exposures in the *g*, *r*, and *i* bands. The lossless archive was measured against the exact downloaded bzip2 files. See the [full archive chart and example draws](archive/web-reports/m101/results.html).

| Stage | Bytes |
| --- | ---: |
| Downloaded bzip2 files | 669,573,591 |
| Overlap archive | 650,582,990 |
| Tiled palette archive | 603,013,657 |
| Range-coded archive | 537,787,158 |
| Spatial range-coded archive | 537,166,442 |

The spatial pass saved **620,716 bytes** against range coding alone after charging the probability tables and ZIP framing. All 198 entries selected the spatial mode. Total savings against the downloaded bzip2 files were **132,407,149 bytes (19.77%)**. All 198 decoded FITS files matched the decompressed originals byte for byte.

Sampling used the native *r*-band frame from SDSS run 3712, camera column 3, field 187. The comparison included 2,787,328 pixels, excluding the first 128 rows handled by the overlap predictor. Brightness was measured on the FITS values before applying the shared display stretch.

| Draw | How pixel positions were selected | Horizontal neighbor correlation within tiles |
| --- | --- | ---: |
| Original exposure | Observed pixels | 0.857 |
| Independent range-model draw | Sample a word independently from each tile's stored histogram | −0.001 |
| Correlated-field draw | Rearrange the same sampled words by the ranks of a spatially correlated Gaussian field | 0.582 |
| Spatial-codec draw, seed 42 | Draw from the neighbor-conditioned distributions used by the lossless codec | 0.197 |
| Spatial-codec draw, seed 2026 | Repeat with a different random seed | 0.175 |

The independent draw preserved broad brightness variation. Corresponding tile means correlated at 0.998, while horizontal jumps within tiles became 1.70 times larger. Horizontal jumps across tile boundaries were 11% larger again. The correlated-field draw recovered some local coherence while retaining tile seams. The spatial codec used exact previously decoded neighbors during compression. Its distributions were still too broad to reproduce the original texture, even in a diagnostic draw that supplied the original neighbors. See the [sample images and statistics](archive/web-reports/m101/results.html#sampling) and the [lossless format and context model](lossless-compression-design.md#coarse-to-fine-spatial-range-coding).

## Ten-star test set

The star experiment used the same native exposure, `frame-r-003712-3-0187.fits.bz2`, observed on 2003-03-10. Each stamp was **41 × 41 native pixels** centered on the local observed peak. The selection used Gaia DR3 proper motions to propagate catalog positions to the exposure date, then the FITS tangent-plane WCS to locate the stars on the detector. Each star had parallax signal-to-noise of at least five and a catalog-to-peak offset of at most two pixels. The selection also limited nearby contamination and required sufficient signal above local sky scatter. Two stars were selected from each of five Gaia *G* magnitude intervals, favoring coverage across the detector before evaluating the fits. [Gaia DR3 documentation](https://gea.esac.esa.int/archive/documentation/GDR3/index.html)

The experiment used the archived SDSS `psField` for the matching run, field, and camera column. Its position-dependent eigenimages supplied a pipeline reference profile. Its CCD gain and the native frame's per-column calibration were used to estimate photon noise. The sky term came from robust scatter measured outside each star. The noise floor is an estimate of the residual expected from one noisy exposure, without accounting for every detector or fit uncertainty. [SDSS PSF and imaging documentation](https://www.sdss4.org/dr17/imaging/images/) · [Calibration file](https://data.sdss.org/sas/dr17/eboss/photo/redux/301/3712/objcs/3/psField-003712-3-0187.fit)

## Models and validation

The model fits use a sky plane estimated at radii of at least 13 pixels and fit the stellar profile within a 12-pixel radius. The analytic shapes are integrated across the detector pixel area. The Gaussian core falls as `exp(−r²/2)` in scaled radius. The Moffat profile falls as `(1 + r²)^(−β)`, which gives it broader wings than a Gaussian.

The empirical model uses the other nine stars as a local PSF reference. Each training stamp is normalized, registered to its fitted subpixel centroid, and represented by a fitted core, shoulder, and halo plus the measured inner residual. The reference combines the registered stamps with more weight on nearby, high-signal stars. The target fit estimates its brightness and subpixel position. A bounded stretch and shear are allowed when the observed peak exceeds 150 times the estimated sky scatter.

For each star, five disjoint pixel folds were held out in turn. Core error is the Euclidean norm of the held-out prediction residual divided by the norm of the sky-subtracted observation, within seven pixels of the peak. Aperture flux error is the signed difference in summed flux over that same radius, divided by observed aperture flux. The detail pages show the full fit, a synthetic Poisson-plus-sky draw, and the signed residual. The score table uses held-out predictions.

| Model | Median core error | Highest core error |
| --- | ---: | ---: |
| Circular Gaussian | 17.94% | 23.32% |
| Elliptical Gaussian | 16.68% | 21.79% |
| Elliptical Moffat | 6.95% | 8.83% |
| Gaussian core + Moffat halo | 6.91% | 8.52% |
| Elliptical core + offset halo | 4.46% | 6.64% |
| Core, shoulder, and halo | 4.04% | 8.00% |
| SDSS pipeline profile | 4.25% | 8.60% |
| Profile learned from the other nine stars | **2.49%** | **5.89%** |

The learned profile had the lowest held-out core error for every star in the first split. A second split yielded a median of **2.43%**. Nine stars had core error below 4%, and the maximum absolute aperture flux error was **0.55%** when rounded up. The faintest star had **5.89%** core error against an estimated **5.45%** noise floor.

| Star | Gaia DR3 source ID | Gaia G | Core error | Flux error | Estimated noise floor |
| --- | --- | ---: | ---: | ---: | ---: |
| [1](archive/web-reports/m101/stars/star.html?star=1) | 1609302431674141184 | 15.43 | 1.96% | −0.27% | 0.71% |
| [2](archive/web-reports/m101/stars/star.html?star=2) | 1609274703365302528 | 15.76 | 2.01% | −0.54% | 1.35% |
| [3](archive/web-reports/m101/stars/star.html?star=3) | 1609298617743212800 | 16.15 | 2.69% | +0.02% | 1.45% |
| [4](archive/web-reports/m101/stars/star.html?star=4) | 1609278311137804288 | 16.16 | 1.25% | −0.02% | 1.09% |
| [5](archive/web-reports/m101/stars/star.html?star=5) | 1609272401262826624 | 16.32 | 2.28% | −0.18% | 1.21% |
| [6](archive/web-reports/m101/stars/star.html?star=6) | 1609273706932885376 | 16.38 | 2.06% | +0.07% | 1.54% |
| [7](archive/web-reports/m101/stars/star.html?star=7) | 1609276661870360320 | 17.15 | 2.72% | −0.01% | 2.01% |
| [8](archive/web-reports/m101/stars/star.html?star=8) | 1609302637832572288 | 16.78 | 2.76% | −0.31% | 1.50% |
| [9](archive/web-reports/m101/stars/star.html?star=9) | 1609298098050588416 | 18.06 | 3.65% | +0.54% | 3.60% |
| [10](archive/web-reports/m101/stars/star.html?star=10) | 1609279204491004160 | 18.55 | 5.89% | −0.25% | 5.45% |

## Lossless PSF coding

The codec uses the fitted profile to predict probabilities for the original FITS words in each star's seven-pixel-radius core. For a given pixel, it reweights the existing spatial distribution by a Cauchy likelihood centered on the predicted flux, with scale `hypot(1.5 × sky scatter, 0.02 × stellar signal)`. The resulting distribution mixes 95% of the normalized PSF-reweighted probabilities with 5% of the original spatial distribution. Every original word remains encodable, and the existing local dictionaries and histograms still apply.

The encoder detects isolated peaks directly in the frame. It takes the median of up to eight registered bright-star templates built by the single-star model. It stores a shared 19 × 19 grid quantized in square-root flux and fits each star against that quantized grid, using a bilinear subpixel shift and a constant local sky. The decoder gets the grid and the retained stars' integer pixel positions, centroid offsets in 1/64 pixel units, amplitude, sky, and noise. A two-byte big-endian length precedes the zlib-compressed grid and star records. The payload then has the spatial format's model and stream headers. Mode `V` uses the full science image and mode `W` applies the existing 128-row overlap transform. Both modes keep the spatial passes, coding the ordinary positions of each group first and then the PSF positions in group order.

An initial scoring experiment used the original ten-star fits. For the pixels covered by the range stream, the PSF likelihood saved about **407 bytes** of estimated rank cost before charging side information. This established the available coding gain at the measured PSF accuracy. A second scoring trial used the compact grid and automatic detection on four fields in each of the `g`, `r`, and `i` bands. Eleven of twelve frames were estimated to save space after charging the complete profile table and its length prefix. These estimates use log probabilities. The production path compares actual range stream lengths and keeps the PSF variant only when the entire frame payload shrinks.

The archive trial used fields `003705-1-0088`, `003705-2-0092`, `003712-2-0185`, `003712-3-0186`, `003712-3-0187`, and `003712-4-0189` in all three bands. The spatial archive was **49,217,680 bytes** and the stellar archive was **49,208,943 bytes**, a savings of **8,737 bytes (0.0178%)** including ZIP framing. Fifteen frames selected mode `V`, two selected mode `W`, and the remaining frame kept its original spatial payload byte for byte. All 18 decoded FITS files matched their sources byte for byte. The measured savings apply to these 18 frames.

To try the model on an existing archive, pass `stellar=yes` to the spatial tool. Starting from a spatial archive makes the reported size change directly attributable to this pass. The tool verifies the output against the supplied FITS source directory.

```bash
./pysrc/AstroEntry.py SpatialCompressSdssTool stellar=yes \
  srcdir=/opt/rawdata/astro/m101 baseline=/path/to/spatial.zip archive=/path/to/stellar.zip
```

## Reproduction and web reports

The raw exposure, Gaia query CSV, and calibration FITS are under `/opt/rawdata/astro/m101`. The [Gaia query and calibration provenance are documented below](#gaia-query). The star-fitting script uses SciPy and Astropy from the Astro requirements. Run from the repository root.

```bash
m101_root=/opt/rawdata/astro/m101
astro_python=/opt/rawdata/pyworld/astro/bin/python3

"$astro_python" pysrc/m101_star_models.py \
  "$m101_root/frame-r-003712-3-0187.fits.bz2" \
  "$m101_root/star-calibration/gaia-dr3-r187.csv" \
  "$m101_root/star-calibration/psField-003712-3-0187.fit" \
  design/archive/web-reports/m101/stars

"$astro_python" pysrc/m101_range_sample.py --conditional --seed 2026 \
  "$m101_root/frame-r-003712-3-0187.fits.bz2" \
  design/archive/web-reports/m101/range-conditional-2026.png

"$astro_python" pysrc/test4_astro.py
./pysrc/AstroEntry.py RunServer
```

The [ten-star overview](archive/web-reports/m101/stars/index.html) charts model accuracy and opens each star's comparison page. The [measurement JSON](archive/web-reports/m101/stars/measurements.json) has both empirical pixel splits, model scores, detector coordinates, and Gaia IDs. The current fits and validation are in **Research → Scene Models** in Astro Lab.

### Gaia query

The catalog CSV was retrieved from the [ESA Gaia TAP service](https://gea.esac.esa.int/tap-server/tap) as CSV, using the following ADQL query.

```sql
SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_over_error, phot_g_mean_mag
FROM gaiadr3.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 210.807, 54.380, 0.22))
  AND phot_g_mean_mag BETWEEN 13 AND 20
  AND pmra IS NOT NULL
ORDER BY phot_g_mean_mag
```
