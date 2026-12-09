# Faint residual probability contexts

The coarse-to-fine archive found that pixels at least 12 central
residual widths above the predicted background consume 0.402% of the
ideal detector-body bits. Faint pixels therefore offer a larger
population for testing small changes in probability. The counting
experiment held the detector predictor fixed and tested whether the
distribution of its integer residuals varied with position, decoding
phase, predicted correction, or local background. [Archive budget](sdss-bright-structure.md)

Light shot noise and CCD readout both contribute to the detector
distribution. The measured residual also includes remaining signal
and predictor error. A local background class can describe differences
in that mixture without requiring an independent class map.
[SDSS imaging camera](https://www.sdss4.org/instruments/camera/) ·
[Context modeling in JPEG-LS](https://pubmed.ncbi.nlm.nih.gov/18262969/)

## Statistical screen

The screen reuses disjoint field pairs and takes one exposure per pair.
The 57 eligible development exposures and 59 eligible holdout
exposures already have empirical residual archives. For each candidate,
sum `−log₂ p(r | g)` over the native integer residuals, divide by eight,
then add the encoded empirical tables and stream header. The
encoder also charges one byte to select the subdivision.

| Dataset | Prior holdout stream bytes | Local background gain | Coarse/fine gain | Correction sign gain |
| --- | ---: | ---: | ---: | ---: |
| Reference scan | 13,695,467 | 2,428 | 878 | 214 |
| M51 and NGC 5195 | 58,839,224 | 12,385 | 2,637 | 4,809 |
| M101 | 19,120,407 | 1,864 | 1,719 | 465 |
| Combined | 91,655,098 | 16,677 | 5,234 | 5,488 |

The three columns show the estimated change on applying each candidate
to every eligible exposure, before the selector byte. Taking the best
candidate or the preceding representation on each held-out exposure
saved an estimated 25,489 bytes after the selector. The production
refinement applies to coarse-to-fine bodies.
[Full candidate screen and archive alternatives](archive/sdss-faint-residual-alternatives.md)

## Coding

Body `K` places the subdivision selector immediately after its mode
byte. Its neural weights, integer pedestal, noise scale, section count,
and seven decoding passes follow the same model as body `J`. The
selector subdivides the lowest existing brightness context within
each existing column section. The other brightness contexts shift
their indices to make room for the new tables.

1. **Phase.** Use distinct alphabets for the even-even coarse lattice
   and the three fine phases pooled together.
2. **Local background.** For pedestal `P`, frame median pedestal `b`,
   and stored noise width `q` in quarter counts, use
   `clip(floor((P − b) / max(1, floor(q / 32))), −2, 2) + 2`.
3. **Correction sign.** For count prediction `m`, use
   `sign(m − P) + 1`.

The decoder already knows those values at the relevant pass. The
encoder selects the lowest estimated candidate and writes it only
when its complete packed body is smaller. The FITS metadata, overlap,
predicted counts, and sparse exact-word corrections therefore keep
their original meaning and bytes.

## Packed archive

| Dataset | Preceding bytes | New bytes | Saved bytes | Changed frames |
| --- | ---: | ---: | ---: | ---: |
| Reference scan | 502,477,614 | 502,331,091 | 146,523 | 290 |
| M51 and NGC 5195 | 848,777,116 | 848,548,380 | 228,736 | 488 |
| M101 | 325,026,838 | 324,959,318 | 67,520 | 194 |
| Combined | 1,676,281,524 | 1,675,838,745 | 442,779 | 972 |

All 1,043 decoded FITS files matched the originals byte for byte.
The combined verification and checksum are in
`partition-study/summary.json`. An entry audit confirmed that every
changed count body was shorter and that the three other streams
matched the predecessor bytes. The local background subdivision
accounted for 354,612 saved bytes across 542 exposures. Phase
accounted for 21,149 bytes and correction sign for 67,018 bytes.
The exact selections by dataset are in `partition-study/selection.json`.

The per-exposure detector view can map the change in ideal bits
relative to the predecessor. The residual predictor is identical
between the compared bodies. The Archive Budget prices every count
body pixel using the selected empirical distribution.

## Reproduce

```sh
raw=/opt/rawdata/astro
export OPENBLAS_NUM_THREADS=1
python3 pysrc/sdss_detector_partition_study.py
for target in reference m51 m101; do
  python3 pysrc/sdss_archive_refine.py --partitioned --workers 5 \
    --baseline "$raw/pyramid-study/$target-pyramid.zip" \
    --archive "$raw/partition-study/$target-partitioned.zip"
done
python3 pysrc/sdss_archive_collection.py --partitioned assemble
python3 pysrc/sdss_archive_collection.py --partitioned --workers 5 verify
python3 pysrc/sdss_archive_attribution.py --manifest partition-study/summary.json \
  --output partition-study/attribution.json
```
