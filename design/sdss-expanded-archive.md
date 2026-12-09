# Expanding the lossless archive to Stripe 82

The 1,000 Stripe 82 images use the same calibrated FITS format as
the reference scan, M51, and M101. The 60-image, whole-run holdout
estimated a 46.81% reduction against the downloaded bzip2 frames
before full packing. That screen covered both strips, two
declination rows per run, and every filter.
[Stripe 82 acquisition and statistical screens](sdss-stripe82-m2.md)

The first full structured Stripe 82 archive was 1,801,737,872 bytes.
Its entries included 370 independent exposures and 630 exposures with
an immediately preceding field in the same run, camera column, and
filter. The structured baseline uses detector counts, overlapping
rows, and fully reconstructable FITS calibration. The representative
refinement encoded independent chains in all five filters and
recovered all 15 FITS files byte for byte before the full comparison.

## One pass over the structured archive

The refinement decodes each structured count body once. It measures
the detector grid and evaluates the shared fixed-point network
trained on the earlier archive data. The candidate bodies use
global and column-specific neural residuals, noise-conditioned
histograms, coarse-to-fine interpolation, or a further subdivision
of faint residuals. They reuse the detector body formats already
understood by the decoder. Candidate costs include the complete
empirical tables, weight and pedestal bytes, and body framing.
The refining pass retains a learned stream only when its actual
packed length is smaller.

Where a preceding field is available, calibration bytes use the
existing referenced and template transforms. Overlap streams use
the compact symbol and frequency representation. The exact-word
correction stream keeps the stored words needed for lossless
reconstruction.
[FITS template and probability-table transforms](sdss-residual-codelength.md) ·
[Faint residual contexts](sdss-faint-residual-contexts.md)

The expanded collection places complete decoder chains from each
dataset in one ZIP. Its measured baseline is the verified
1,043-frame archive plus the first structured Stripe 82 archive.
This comparison covers the same corrected FITS inventory.

## Packed sizes

| Dataset | FITS frames | Downloaded bytes | Refined archive bytes |
| --- | ---: | ---: | ---: |
| Reference scan | 320 | 1,013,442,601 | 502,331,091 |
| M51 and NGC 5195 | 525 | 1,688,608,496 | 848,548,380 |
| M101 | 198 | 669,573,591 | 324,959,318 |
| Stripe 82 · M2 | 1,000 | 3,485,207,645 | 1,754,249,422 |
| Combined ZIP | 2,043 | 6,856,832,333 | 3,430,096,969 |

Stripe 82 saves 47,488,450 bytes against its structured baseline.
The count bodies account for 41,520,584 of those bytes and calibration
for 5,907,916. Combining the four datasets adds 8,802 bytes of
net ZIP framing compared with the two archives in the baseline,
leaving a reduction of 47,479,648 bytes for the matched combined
inventory. The frame inspector and Run filter in Archive Budget
show the actual stored lengths by exposure.

The 2,002 bodies that use the fixed-point network each contain
the same 348-byte weight block. The census is in
`stripe82-archive/model-copies.json`. The shared archive replaces
each copy with a two-byte reference and stores one tagged weight
block in the ZIP comment. The stored comment is 370 bytes.
Standalone dataset downloads retain their own weight streams.

The shared ZIP is 3,429,404,647 bytes, saving 692,322 bytes over
the refined combined ZIP and 48,171,970 bytes over the matched
structured baseline. The decoder restores the original weight
stream before reading the detector body, leaving the logical
entry format intact.

All 2,043 decompressed FITS files in the expanded baseline matched
the downloaded sources byte for byte. The shared archive was
reopened and all 2,043 restored member payloads matched that
verified baseline in the same decoder order. The normal archive
decoder also reproduced representative FITS files from every
dataset. The report records both archive digests and the sampled
decoding. Identical payloads retain their measured ideal bits.
Archive Budget charges the shorter weight references inside the
bodies and the shared block to the combined archive.

The subsequent [probability table and sky calibration study](sdss-side-streams.md)
saves another 2,144,392 bytes across the same decoded observations.

## Reproduce

```sh
raw=/opt/rawdata/astro
export OPENBLAS_NUM_THREADS=1
python3 pysrc/sdss_detector_codec.py pack --structured --workers 5 \
  --source "$raw/stripe82-m2" --archive "$raw/stripe82-archive/stripe82-structured.zip"
python3 pysrc/sdss_archive_refine.py --workers 5 \
  --detector-models "$raw/codelength-study/patch-network-weights.npz" \
  --baseline "$raw/stripe82-archive/stripe82-structured.zip" \
  --archive "$raw/stripe82-archive/stripe82-detector.zip"
python3 pysrc/sdss_archive_collection.py --extended assemble
python3 pysrc/sdss_archive_collection.py --extended --workers 6 verify
python3 pysrc/sdss_archive_attribution.py --manifest stripe82-archive/summary.json \
  --output stripe82-archive/attribution.json --workers 5
python3 pysrc/sdss_archive_weights.py
```
