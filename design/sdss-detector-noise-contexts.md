# Detector noise contexts for lossless SDSS compression

The [bright-structure study](sdss-bright-structure.md) adds coarse-to-fine
prediction and measures how each brightness group uses the archive budget.

The previous archive stores neural count residuals with either one
probability alphabet or separate alphabets for detector column ranges.
This study asks whether pixels with bright structure or high local
contrast should use different count distributions. All tests preserve
the exact detector residuals and reconstructed FITS words.
[Previous archive and validation](sdss-residual-codelength.md)

Photon noise grows with signal, while dark current and readout add
electronic noise. The shot-noise relation motivates testing local
brightness and contrast as predictors of residual spread. The
classification is empirical and includes errors from unresolved source
structure and the patch predictor. Causal gradient contexts have also
been used with exact integer image coders.
[SDSS photometric calibration](https://classic.sdss.org/dr7/algorithms/fluxcal.php)
[JPEG-LS context modeling](https://www.sfu.ca/~jiel/courses/861/ref/LOCOI.pdf)

## Held-out evidence

The statistical screen uses the same disjoint development and holdout
field pairs as the earlier studies. One exposure per pair enters this
screen. The 59 holdout observations contain 9 reference-scan, 38 M51,
and 12 M101 frames with archived neural residuals. The study prices the
empirical conditional entropy and complete probability tables. Spatial
tile variants pay for the stored label map. The following figures are
estimated bytes saved over the actual previous count bodies.

| Dataset | Prior body bytes | Predicted brightness | Brightness and contrast | 16-pixel tail map |
| --- | ---: | ---: | ---: | ---: |
| SDSS reference scan | 13,744,296 | 29,500 | 29,735 | 28,795 |
| M51 and NGC 5195 | 59,017,408 | 107,546 | 108,057 | 98,659 |
| M101 | 19,213,452 | 59,757 | 60,018 | 57,527 |
| Combined | 91,975,156 | 196,803 | 197,810 | 184,981 |

A causal model avoids transmitting a spatial class map. It uses the
neural count prediction `m`, the median patch pedestal `b`, and the
range `g` of four already-decoded adjacent counts. The context score is
`max(m − b, 0)` for brightness, or `max(m − b, floor(g / 4), 0)` for
brightness and contrast. The phase without decoded neighbors uses
brightness alone. Breakpoints are 1.5, 3, 6, 12, 24, and 64 times the
frame's central residual width. The width is the half-interval from
the 16th to 84th percentile of a regular residual subsample, rounded to
quarters of a detector count. Integer comparisons reproduce the context
labels exactly.

## Archive format

Body `A` retains the preceding archive's fixed-point network weights
and patch grid. It adds the context strategy, column section count,
and quantized residual width. One compact alphabet supplies the
distribution for each context and detector column section. Empty
contexts use a zero marker. A single range stream visits the same four
causal phases as the existing predictor, processing each phase's
groups in label order. Probabilities are fitted over the full frame.
Available predictors include the one-section model and the section
count selected by the previous archive. The prior count body remains
eligible and the new body is accepted only when its complete stream is
smaller.

| Dataset | Previous archive | Context archive | Bytes saved | Context frames |
| --- | ---: | ---: | ---: | ---: |
| SDSS reference scan | 504,108,169 | 503,110,141 | 998,028 | 282 |
| M51 and NGC 5195 | 851,591,597 | 849,854,140 | 1,737,457 | 489 |
| M101 | 326,519,743 | 325,591,985 | 927,758 | 198 |
| Combined | 1,682,219,465 | 1,678,556,222 | 3,663,243 | 969 |

The codelength reduction comes entirely from count bodies. The existing
metadata, overlap, and exact-word corrections are copied byte for byte.
All 1,043 FITS files decoded byte for byte in the combined archive check.
Four independent verification jobs took 189 seconds including startup
and the SHA-256 calculation.

## Detector Noise view

The explorer displays the original image and a map of residual spread,
ideal coding cost, exact residuals, or the actual probability context.
The ideal cost is `−log₂ p(r | context)` under the empirical archive
distribution. The packed body rate includes the stored model and table
overhead. For a tile, residual standard deviation is measured after
clipping the values to six central widths. The width itself is reported
in detector counts. For comparison, the interface shows the differential
entropy of a Gaussian with that width, `½ log₂(2πeσ²)`. This is a
reference scale for faint detector noise. Image structure, discretization,
and dependencies affect the actual codelength.
[Pence, Seaman, and White (2009)](https://arxiv.org/abs/0903.2140)

## Reproduce

```sh
raw=/opt/rawdata/astro
export OPENBLAS_NUM_THREADS=1
for target in reference m51 m101; do
  python3 pysrc/sdss_archive_refine.py --contexts \
    --baseline "$raw/residual-study/$target-repacked.zip" \
    --archive "$raw/noise-study/$target-conditioned.zip"
done
python3 pysrc/sdss_archive_collection.py --conditioned assemble
python3 pysrc/sdss_archive_collection.py --conditioned --workers 4 verify
```

The `noise-study` data directory holds the held-out screen, source
scripts, candidate archives, and validation report. See the
[screened alternatives](archive/sdss-noise-context-alternatives.md)
for the tile and residual-dependence tests.
