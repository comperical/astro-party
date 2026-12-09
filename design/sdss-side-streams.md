# SDSS probability tables and sky calibration

The combined archive keeps each range-coded residual stream, including
its original probability model. The new packing changes how the archive
stores that model and the embedded FITS calibration. The statistical
screens use the verified 2,043-frame shared-weight archive.
[Expanded archive and shared detector model](sdss-expanded-archive.md)

## Grouped residual probability tables

The census found 24,734 table slots in 1,992 context-coded frames.
Of those slots, 23,957 hold an empirical distribution. Individually
compressed tables occupied 6,467,348 bytes. Many neighboring symbols
have similar frequencies and several contexts in an exposure share
histogram shapes.

A bundle preserves the order of the tables and the exact symbol and
frequency pairs. Each nonempty table stores its length, first symbol,
symbol gaps, and frequency values. An empty table takes one zero.
The frequency-difference layout stores the first value and subsequent
differences using signed zigzag varints. The decoder recovers each
frequency by summing differences. Each exposure can select raw DEFLATE
or raw LZMA2 with absolute or differenced frequencies. The bundle
header adds six bytes.

| Dataset | Existing table bytes | Selected bytes saved |
| --- | ---: | ---: |
| Reference scan | 723,374 | 197,130 |
| M51 and NGC 5195 | 1,154,094 | 304,487 |
| M101 | 556,039 | 142,599 |
| Stripe 82 · M2 | 4,033,841 | 986,052 |
| All context-coded frames | 6,467,348 | 1,630,268 |

## Sky mesh layout

The FITS sky mesh occupies a lower-resolution grid than the detector
image. The existing format predicts its sky words and separates the
four byte lanes. The new option can separate each lane into eight
bit planes, then use raw LZMA2. Each plane holds one bit from every mesh
cell in row order. This brings neighboring bits of the same
significance together. The decoder inverts the permutation before
applying the existing mesh and metadata predictors. The file supplies
the sky and calibration needed to reconstruct the published flux.
[SDSS corrected frames](https://www.sdss4.org/dr17/imaging/images/)

Development and holdout each include 122 frames. The held-out screen
charges the layout selector, metadata header, and compressed stream
for each frame. Per-frame selection saves 32,805 of 1,973,638 held-out
bytes and 30,668 bytes on development. Row-order bit planes with
simpler LZMA2 contexts have the best aggregate cost among the fixed
layouts on holdout. The tested column traversal variants are more
expensive. [Other tested layouts](archive/sdss-side-stream-alternatives.md)

| Dataset | Held-out baseline bytes | Selected bytes saved |
| --- | ---: | ---: |
| Reference scan | 161,962 | 2,619 |
| M51 and NGC 5195 | 645,204 | 11,032 |
| M101 | 214,752 | 3,238 |
| Stripe 82 · M2 | 951,720 | 15,916 |

## Packing and verification

The archive retains the smallest stored representation for each
eligible stream. Mode 10 wraps the original metadata predictor mode
and selected mesh layout. Bundled residual tables use tag `M` in the
existing table position. Readers also accept the previous metadata and
table formats. The archive keeps shared neural weights in the ZIP
comment.

The repack reopens the new ZIP and checks each entry against its
baseline. The check compares exact residual probabilities, restored
calibration bytes, range streams, and the exact-word and overlap
streams. The final validation decodes the full archive and compares
all reconstructed FITS files with the downloaded originals.

The combined ZIP occupies 3,427,260,255 bytes, down 2,144,392 bytes
from the shared-weight baseline. Grouped residual tables save
1,630,268 bytes. Sky calibration layouts save 514,112 bytes and
one shorter ZIP directory entry saves 12 bytes.
The archive is 50.02% smaller than the 6,856,832,333 bytes of
downloaded bzip2 frames. All 2,043 decoded FITS files match the
downloaded originals byte for byte. The six-worker decode check
took 323 seconds.

The webapp shows these measurements under **Compression**. Choose
**Grouped residual tables** or **Sky calibration layout** in
**Codelength experiments** to compare the candidates on the same
observations. **Archive Budget** shows the packed table costs by
dataset, filter, run, and exposure.

## Reproduce

```sh
export OPENBLAS_NUM_THREADS=1
python3 pysrc/sdss_probability_table_study.py --workers 4
python3 pysrc/sdss_calibration_layout_study.py --workers 4
python3 pysrc/sdss_archive_side_streams.py --workers 6
```

The report files live below `/opt/rawdata/astro` in
`probability-table-study/`, `calibration-layout-study/`, and
`side-stream-study/`. Metadata candidates use 512 KiB LZMA2
dictionaries and table bundles use 64 KiB dictionaries. Worker count
controls concurrent candidate encoders and full decode workers.
