# Reducing codelength beyond the detector-count codec

This pass targets the combined lossless codelength of the M51 and M101
native SDSS datasets. Version 1 already reconstructs the published FITS
words from integer detector counts, the original calibration extensions,
and exact sparse corrections. Version 2 keeps that representation and
models the spatial structure in both the count raster and FITS metadata.
[Detector-count baseline](sdss-detector-compression.md)

## Statistical screen before archive validation

The screen selects disjoint consecutive field pairs per run. The
development and holdout splits contain 80 M51 exposures and 24 M101
exposures each. A candidate's body cost includes the measured conditional
entropy, the encoded histogram, and any patch grid. The holdout uses
different field pairs to check model-family estimates. Within each
frame, measured parameters are charged as side information.

The calibration extension contains a smooth 192 × 256 sky grid.
The SDSS corrected-frame pipeline fits a smoothly varying background
along each drift scan and records the estimate with the corrected image.
[SDSS corrected frames](https://www.sdss4.org/dr17/imaging/images/#Corrected_Frames)
[Blanton et al. (2011)](https://arxiv.org/abs/1105.1960)

Adjacent fields share 22 rows in the exact-match example from each
target, translated by 170 mesh rows. A modular difference along the
scan, followed by a byte shuffle, reduces much of the metadata even
without that reference. The further mixed predictor removes variation
along both axes. Signed residuals are zigzag mapped before byte shuffling.
As the transform operates on the original IEEE words modulo 2^32, it also
preserves calibration details that would be lost in a new smooth fit.

| Held-out target | Metadata baseline, bytes | Along-scan differences + LZMA | Body baseline, estimated bytes | Best tested body screen |
| --- | ---: | ---: | ---: | ---: |
| M51 | 10,620,885 | 2,121,840 | 131,574,769 | 130,476,665, causal mean contexts |
| M101 | 3,219,199 | 634,572 | 40,871,298 | 39,858,786, 16-pixel patch pedestals |

In a second metadata comparison on the held-out g/i subsets, the mixed
predictor lowered metadata from 419,408 to 385,900 bytes for M51 and
from 207,268 to 193,104 for M101, before the fixed per-frame descriptors.
The shipped format uses the mixed transform with LZMA and retains the
old metadata stream if it is shorter.

For count pixels, spatial predictability is concentrated in the brighter
and more structured frames. Median count pedestals summarize the slowly
varying detector background or diffuse light. Integer interpolation
between the grid nodes gives a continuous approximation with an exact
inverse. A second model groups counts using the brightness of causal
neighbor pixels. The first even-even phase initializes four decoding
passes. The other three phases use already decoded detector samples
and reconstruct the same context labels without a reference image.

An astronomical ablation evaluated galaxy-template and full-scene count
predictions on eight selected exposures. Galaxy structure accounted for
about 99% of the scene-conditioned entropy gain in the three bright
M101 exposures. On the central M51 g/r and NGC 5195 i exposures, it
accounted for about 98%. Adding the detailed Gaia, extended-source,
and diffraction maps yielded a further 1–15 KB per screened exposure.
Their shared serialized scene packages cost about 1.53 MB for M51 and
1.00 MB for M101. The codelength screen isolates the observed entropy
change before a full archive measurement. The new encoder
can sample the fitted diffuse scene onto a native integer grid and
transmit that grid when it earns back its cost. This keeps the
astronomical prediction exact and portable at decode time. Per-frame
selection chose measured patch grids, causal contexts, or compact
global histograms in the full archive experiment.

On sampled frame overlaps, roughly two-thirds of the old/new inferred
counts agree and nearly all differences lie in −1, 0 or +1. Conditioning
on predecessor brightness, count parity, or repeat electronics columns
gave little additional benefit. The selected overlap path retains the
existing 128-row count differences and packs the alphabet more compactly.

## Small patch network

The patch neural trial trains a shared 11 → 16 → 1 ReLU predictor on
294,000 sampled pixels from the development fields. Features come
from four decoder-available neighbors, their mean, absolute mean and
spread, the local pedestal level, and the decoding phase. The first
phase remains a decoded anchor. Subsequent corrections predict native
counts relative to the interpolated 32-pixel pedestal.

After charging the patch grid and the serialized weights, the
float16-weight screen favored the neural trial on all 24 matched
held-out frames against the actual structured body lengths. Estimated
savings were 42,046 bytes on the 12 M51 frames and 81,416 bytes on the
12 M101 frames.

The archive uses a fixed-point version with signed 16-bit weights.
Both dense layers use exact integer sums within the float64 mantissa
when evaluated through native matrix multiplication. Rounding and
activation are explicitly defined integer operations. The 348-byte
compressed weight table is included in each selected frame, so the
archive carries the model along with the count grid. Acceptance uses
the actual encoded bytes and falls back to the preceding structured
entry on ties or regressions.

## Encoding and validation

Version 2 measures complete range streams and keeps the smaller
coded body after including the patch or context side data. The original
version 1 detector entry remains eligible as a fallback. The compressed
histogram and integer-grid formats preserve the existing verification
and extraction entry points. Each archive carries the model parameters
required for decoding.

Run from the repository with the Astro environment activated. The
study files and archives below live outside Git. Use one BLAS thread
per archive worker.

```sh
out=/opt/rawdata/astro/codelength-study
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1
python3 pysrc/sdss_codelength_study.py --output "$out/estimates.json"

for target in m51 m101; do
  python3 pysrc/sdss_detector_codec.py pack --structured \
    --scene "/opt/rawdata/astro/$target-scene/model.json" \
    --source "/opt/rawdata/astro/$target" \
    --archive "$out/$target-structured.zip"
  python3 pysrc/sdss_detector_codec.py verify \
    --source "/opt/rawdata/astro/$target" \
    --archive "$out/$target-structured.zip"
done

python3 pysrc/sdss_patch_network_study.py --archives "$out" \
  --output "$out/patch-network-matched.json" \
  --weights "$out/patch-network-weights.npz"

for target in m51 m101; do
  python3 pysrc/sdss_neural_enhance.py \
    --baseline "$out/$target-structured.zip" \
    --source "/opt/rawdata/astro/$target" \
    --weights "$out/patch-network-weights.npz" \
    --archive "$out/$target-structured-neural.zip"
  python3 pysrc/sdss_detector_codec.py verify \
    --source "/opt/rawdata/astro/$target" \
    --archive "$out/$target-structured-neural.zip"
done
```

For the version 1 reference, pack the same directory without the
`--structured` or `--scene` arguments.

## Full-dataset results

Archive sizes include the ZIP framing, all model parameters, the original
FITS metadata and exact-word corrections. The same model family and the
same neural weights were used on both datasets.

| Dataset | FITS frames | Downloaded bzip2 bytes | Detector v1 bytes | Structured v2 bytes | Final bytes | Saved vs. v1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| M51 and NGC 5195 | 525 | 1,688,608,496 | 929,159,831 | 860,262,674 | 857,339,500 | 7.73% |
| M101 | 198 | 669,573,591 | 361,340,073 | 330,480,322 | 328,750,046 | 9.02% |
| Combined | 723 | 2,358,182,087 | 1,290,499,904 | 1,190,742,996 | 1,186,089,546 | 8.09% |

The two final archives save 104,410,358 bytes over the prior detector
format and 49.70% relative to the downloaded files. Structured FITS
metadata accounts for 78,381,507 bytes of the additional savings. The
neural body saves 4,653,450 bytes beyond the non-neural structured
archive after charging a total of 242,208 bytes for repeated weight
tables. It was selected for 498 M51 frames and all 198 M101 frames.

| Dataset | Structured packing | Neural pass | Final verification |
| --- | ---: | ---: | ---: |
| M51 and NGC 5195 | 135 s | 131 s | 292 s |
| M101 | 70 s | 73 s | 135 s |

Packing measurements use four workers per target on the local machine.
All 723 decoded FITS files matched the downloaded FITS contents byte
for byte. The archive sizes and per-band breakdown are in
`/opt/rawdata/astro/codelength-study/final-comparison.json`. Archive
checksums are in `sha256sums.txt` in the same directory.

## Remaining count codelength

The final count bodies occupy 1,140,421,786 bytes, or 96.15% of the
archive. A follow-up entropy screen on the same 24 held-out exposures
found that 97.3% of the sampled pixels sit on a patch pedestal within
three counts of the frame's median pedestal. Those pixels used 96.6%
of the total estimated residual bytes, which include sensor noise and
any structure the predictors missed. Random noise provides a lower
bound on lossless codelength.
[Pence, Seaman, and White (2009)](https://ntrs.nasa.gov/citations/20090006642)

Splitting the neural residual alphabet by correction magnitude saved
43,822 estimated bytes across the 24 held-out frames, or 0.12% of the
screened bodies after charging the tables. Grouping by pedestal level
saved 17,478 bytes. Separate decoding phases and groups based on the
spread of previously decoded neighbors both increased the estimate.
The detailed estimates and thresholds are recorded with the screened
alternatives.
[Screened codelength alternatives](archive/sdss-codelength-screened-alternatives.md)

A transfer screen trained M51-only, M101-only, and pooled models on
126,000 pixels each. Across both holdouts, the M101-only model had the
lowest estimate, 1,703 bytes below the deployed shared model on a
37.7 MB screen. Choosing the best model independently per target
lowered that result by a further 536 bytes. Both archives use the
shared model.
