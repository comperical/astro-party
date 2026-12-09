# Lossless SDSS observation archive

The [subsequent repack](sdss-residual-codelength.md) reduced this archive
by another 7,041,014 bytes while preserving all 1,043 decoded FITS files.

The archive covers all 1,043 original, native, corrected SDSS FITS frames
in the three observation sets. Run 3712 camera column 6 contributes 320
frames in five filters. M51 and NGC 5195 contribute 525 frames, and M101
contributes 198. Their FITS filenames are disjoint. The data library also
contains mosaics, saved simulations, catalogs, and prior codec artifacts.
Those remain available as separate products.

## Evidence before full encoding

The reference scan came from the same file format as the galaxy data.
The held-out sample contains 20 exposures drawn from consecutive field
pairs. The structured calibration transform reduces its metadata from
2,667,397 to 488,316 bytes. The shared trained network estimates
31,747,477 bytes for the count body including weights and patch grids,
against 32,132,214 bytes for the unconditioned count distribution and
31,855,460 bytes for causal context coding. The corresponding
development split has 20 other frames.

The sky model in the published FITS is smooth over more than a field
width and comes from the SDSS drift-scan background fit.
[SDSS corrected-frame documentation](https://www.sdss4.org/dr17/imaging/images/#Corrected_Frames)
[Blanton et al. (2011)](https://arxiv.org/abs/1105.1960)

We measured the 192 × 256 grid in disjoint pairs of consecutive fields.
The last 22 rows of the predecessor and first 22 rows of the follower
matched word for word in each of the 62 held-out pairs. The transform
subtracts those predecessor words modulo 2³² before the two-dimensional
FITS metadata predictor. It also XORs the differentiated, shuffled
calibration vector and interpolation coordinates against the corresponding
transformed vectors in the preceding field. The inverse undoes the XOR,
recovers the underlying IEEE words, and adds the overlap back. All
other FITS headers and padding retain their exact content.

| Dataset | Held-out dependent frames | Individual metadata | Referenced metadata | Reduction |
| --- | ---: | ---: | ---: | ---: |
| Run 3712 reference | 10 | 244,740 B | 208,262 B | 14.9% |
| M51 and NGC 5195 | 40 | 975,092 B | 825,056 B | 15.4% |
| M101 | 12 | 296,036 B | 250,564 B | 15.4% |

Detector gain and dark variance contribute to the noise model, so
detector sections can have different residual distributions.
[SDSS photometric flux calibration](https://classic.sdss.org/dr7/algorithms/fluxcal.php)

We priced neural residuals with one histogram and separate histograms
for 2, 4, 8, and 16 sections along each detector axis. The strongest
total on the eight M51 holdout frames used two column sections and
saved 27,021 estimated bytes after table cost. Horizontal row sections
increased the estimate. The same column split increased aggregate
codelength in the reference and M101 holdouts. The codec tries two or
four sections and admits each one only when its actual byte stream is
shorter, since multiple nearby bands and scenes share the same camera.

## Archive implementation

Referenced metadata uses mode 8 inside the existing structured entry.
It uses the preceding field in the same band, run, and camera column,
with the same dependency that the count overlap already requires.
Native integer arithmetic preserves both the calibration grid and the
shared vectors. The `G` count body uses the existing encoded patch and
fixed-point neural weights, followed by the number of equal-width
column sections and their length-prefixed range streams. The older
single-histogram neural stream remains available as a fallback. Frame
selection compares complete encoded byte counts for each improvement.

The three dataset archives are combined in decoder order into a ZIP
with a single entry per original exposure. The CLI checks the exact
source inventory before assembling the archive. The verification step
decodes the combined ZIP through `compress_sdss.verify` against the
same source files.

| Dataset | Baseline archive bytes | Current archive bytes | Additional bytes saved |
| --- | ---: | ---: | ---: |
| Run 3712 reference | 810,122,813 | 506,268,660 | 303,854,153 |
| M51 and NGC 5195 | 857,339,500 | 855,023,002 | 2,316,498 |
| M101 | 328,750,046 | 327,968,861 | 781,185 |
| Combined | 1,996,212,359 | 1,689,260,479 | 306,951,880 |

The combined archive omits 44 bytes of redundant ZIP end records.
Its final size is 49.90% below the 3,371,624,688 downloaded bytes and
15.38% below the previous archives for the same 1,043 files.

Referenced calibration saves 3,617,600 bytes in 964 entries. Separate
column distributions save 689,839 bytes in 315 entries. Reference-scan
packing took 63 seconds followed by 58 seconds for the neural pass.
Refinement took 37, 59, and 25 seconds for the reference, M51, and M101
sets respectively while the three jobs ran concurrently.

All 1,043 decoded FITS files matched the downloaded FITS contents
byte for byte. Verification took 572 seconds through the sequential
reader. The combined archive's SHA-256 and per-dataset payload counts
are in `archive-study/summary.json`.

## Reproduce

Run from the repository root in the Astro Python environment.

```sh
raw=/opt/rawdata/astro
out=$raw/archive-study
prior=$raw/codelength-study
export OPENBLAS_NUM_THREADS=1
mkdir -p "$out"

python3 pysrc/sdss_detector_codec.py pack --structured \
  --source "$raw" --archive "$out/reference-structured.zip"
python3 pysrc/sdss_neural_enhance.py --source "$raw" \
  --baseline "$out/reference-structured.zip" \
  --weights "$prior/patch-network-weights.npz" --archive "$out/reference-neural.zip"

python3 pysrc/sdss_archive_refine.py --baseline "$out/reference-neural.zip" \
  --archive "$out/reference-refined.zip"
for target in m51 m101; do
  python3 pysrc/sdss_archive_refine.py --baseline "$prior/$target-structured-neural.zip" \
    --archive "$out/$target-refined.zip"
done
python3 pysrc/sdss_archive_collection.py --root "$raw" assemble
python3 pysrc/sdss_archive_collection.py --root "$raw" verify
```

The [previous galaxy codelength study](sdss-codelength-study.md) records
how to reproduce the shared network and its input archives. In the raw
study directory, `heldout.py` and `metadata-overlaps.py` reproduce the
early screens when run with `PYTHONPATH=pysrc`. The equivalent JSON
records retain per-exposure values. `summary.json` records actual byte
counts, coverage, and combined validation. See the
[screened archive variants](archive/sdss-observation-alternatives.md)
for methods that fell short.
