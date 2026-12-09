# Stripe 82 repeat exposures around M2

This batch uses the DR17 SDSS corrected frames around M2 (NGC 7089) and
nearby comparison sky. Repeated observations let us measure how much of
each image is predictable from a shared sky scene after allowing for
changes in alignment, seeing, and sky brightness.

The SkyServer field search used a 55 arcminute radius around M2 at
RA 323.362583° and Dec −0.82325°.
The selection used Stripe 82, rerun 301, and four RA anchors from
323.02° to 323.54°. The 11 southern runs cover the cluster center. The
14 northern runs include fields immediately south of the center and
the same comparison anchors at Dec −0.42°. Each run contributes eight
distinct fields and each field contributes all five `ugriz` frames.
Among northern runs with complete anchor coverage, the selection ranked
by the sum of SDSS field quality flags.
[SkyServer field search](https://www.sdss4.org/dr17/tutorials/retrievefits/)

The 1,000 downloaded frames occupy 3,485,207,645 bytes under
`/opt/rawdata/astro/stripe82-m2`. The observations span 1999-10-08 to
2004-11-05. All 200 frames in each filter passed the FITS header and
checksum checks. Their celestial WCS confirms all selected anchors
and 11 runs covering the cluster center in each band.

The filenames group the five bands by their sky field. In the FITS
headers, `FRAME` is the detector frame sequence number. In this batch,
its offset from the filename field is 0, 2, 4, 6, and 8 for `r i u z g`,
respectively. Use the individual FITS WCS and observation time when
aligning exposures. [SDSS drift-scan camera](https://www.sdss4.org/dr17/imaging/imaging_basics/)

The selection and SkyServer query are recorded in `fields.json`.
`manifest.json` records each source URL, compressed byte count, and
SHA-256 checksum. The downloader checks that each new transfer
decompresses as bzip2 and starts with a FITS header before publishing it.
It uses the [SDSS corrected-frame archive](https://www.sdss4.org/dr17/imaging/imaging_access/).

```sh
/opt/rawdata/astro/.astro-web-venv/bin/python pysrc/download_stripe82_m2.py
```

## Registered sky pilot

Six southern runs contribute a median flux guide on a 384 × 384 grid
with 0.396 arcsecond pixels. Each guide pixel uses at least three
registered inputs. Five other whole runs are held out. The experiment
validates native detector pixels matching the guide and a single
registered donor. The independent guide and the single donor have
their own available coverage. The matched pixel mask is common to
both comparisons.

The predictor starts with the integer-grid, neural, and coarse-to-fine
detector surface. For a guide signal at least two central residual
widths above the background, it blends the registered sky count
with this local surface. The table shows the estimated change with
a half-weight guide, including the empirical residual alphabets.

| Region | Band | Baseline bytes | Single donor savings | Median guide savings |
| --- | --- | ---: | ---: | ---: |
| M2 core | g | 891,615 | −8,103 | 14,972 |
| M2 core | r | 891,930 | −42,387 | −30,298 |
| M2 core | i | 913,602 | −3,375 | 16,101 |
| Comparison | g | 394,504 | 282 | 697 |
| Comparison | r | 426,980 | −20 | 160 |
| Comparison | i | 459,842 | 694 | 1,092 |

The median guide outperforms the single donor in each matched
comparison. The M2 r-band regression is concentrated in run 3427,
which accounts for 27,750 of the 30,298 extra estimated bytes. The
pilot uses the archived FITS WCS and a shared median without
matching the per-exposure point-spread function. It measures
residual distributions over the matched patches. The estimates
exclude the cost of storing a separate sky map or implementing a
portable registration transform. Stripe 82 exposures are outside the
1,043-frame compression comparison.

The six derived FITS mosaics and the frame results are available under
`stripe82-m2/mosaics/` and `stripe82-m2/repeat-screen.json`.

```sh
OPENBLAS_NUM_THREADS=1 python3 pysrc/sdss_stripe82_repeat_study.py
```

### Seeing-matched guides

The repeat screen uses the effective PSF width from the SDSS
`photoField` table for each exposure and filter. For a sharper donor
with width `F_d`, a Gaussian kernel of width
`sqrt(F_t² − F_d²) / (2.35482 × 0.396)` pixels matches the target width
`F_t` in the Gaussian approximation. At least two compatible donors
must cover a pixel for the median guide to contribute. The comparison
uses the same native pixel mask as the initial screen.
[SDSS photoField data model](https://data.sdss.org/datamodel/files/BOSS_PHOTOOBJ/RERUN/RUN/photoField.html)

| Region | Band | Initial median savings | Seeing-matched savings | Compatible pixel coverage |
| --- | --- | ---: | ---: | ---: |
| M2 core | g | 14,972 | 13,137 | 77.85% |
| M2 core | r | −30,298 | −16,515 | 57.86% |
| M2 core | i | 16,101 | 13,396 | 78.22% |
| Comparison | g | 697 | 644 | 78.06% |
| Comparison | r | 160 | 531 | 77.11% |
| Comparison | i | 1,092 | 874 | 77.97% |

The half-weight seeing-matched guide cuts the r-band regression
by 13,783 estimated bytes. Run 3427 still adds 22,802 bytes. It
has a target width of 1.77 arcseconds and four compatible donors.
The measured effect includes both Gaussian matching and reduced
guide coverage. The candidates remain statistical studies. A decoder
would also need a portable registration model and access to the
donor exposures. [Screened guide variants](archive/sdss-stripe82-guide-alternatives.md)

```sh
python3 /opt/rawdata/astro/stripe82-m2/seeing_metadata.py
OPENBLAS_NUM_THREADS=1 python3 pysrc/sdss_stripe82_repeat_study.py \
  --seeing /opt/rawdata/astro/stripe82-m2/seeing.json
```

## Detector archive screen

A separate screen used 120 full native images, divided into 60
development images and 60 images from different runs. Each split
has six runs, both strips, both selected declination rows, and all
five filters. This screen applies the fixed-point network trained on
the earlier datasets and the same coarse-to-fine interpolation.
Each estimate includes the empirical tables, neural weights,
integer pedestal, proposed calibration stream, exact-word
corrections, and per-entry ZIP framing. It treats frames as
independent.

| Split | Downloaded bzip2 bytes | Global-count estimate | Coarse-to-fine estimate |
| --- | ---: | ---: | ---: |
| Development | 215,110,716 | 125,364,629 | 113,778,290 |
| Held-out runs | 211,785,861 | 124,210,388 | 112,658,966 |

The held-out estimate is 46.81% below the downloaded bzip2 bytes.
The exact-word predictor required 124 exceptions in the 60
held-out images. The measurement provides a baseline for full
lossless packing and independent decoding of Stripe 82.

```sh
PYTHONPATH=pysrc OPENBLAS_NUM_THREADS=1 \
  python3 /opt/rawdata/astro/stripe82-m2/count_screen.py
```
