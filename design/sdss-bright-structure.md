# Coarse-to-fine prediction of bright SDSS structure

The earlier archive uses causal neural prediction and brightness-aware
residual alphabets. Every other row and column still begins with a
coarse pedestal prediction. This study tests how much more of a bright
galaxy or stellar profile can be predicted before those pixels are
decoded. The source remains the native integer detector count field.
[Noise-context archive](sdss-detector-noise-contexts.md)

The atmosphere and telescope spread a compact source into the measured
point-spread function. Bright astronomical profiles often vary smoothly
across neighboring native pixels. Integer multiresolution prediction
can exploit that smoothness and preserve each pixel's exact residual.
The interpolation is an image predictor. It estimates the local
surface sampled by the camera and makes no assumption about an object's
catalog classification.
[SDSS point-spread functions](https://www.sdss4.org/dr17/imaging/images/)
[Calderbank et al., integer wavelet lifting](https://cm-bell-labs.github.io/who/wim/papers/integer.pdf)

## Held-out statistical screen

The screen retains one exposure from each selected independent field
pair, with 58 development and 59 holdout exposures separated by the
same split used in the noise study. For each proposal, it evaluates the
complete empirical residual alphabet and estimated range codelength.
No interpolation coefficients or source masks are estimated from the
holdout and transmitted. The statistical screen includes linear and
cubic interpolation, coarse and fine phase changes, and blends with
the original neural predictor.

| Dataset | Prior body bytes | Coarse linear gain | Fine cubic gain | Coarse-to-fine cubic gain |
| --- | ---: | ---: | ---: | ---: |
| SDSS reference scan | 13,714,425 | 16,097 | 4,797 | 19,325 |
| M51 and NGC 5195 | 58,908,969 | 55,587 | 21,446 | 71,289 |
| M101 | 19,153,305 | 25,758 | 9,437 | 33,407 |
| Combined | 91,776,699 | 97,442 | 35,680 | 124,021 |

The original even-even anchor grid is decoded in four subphases
instead of one. The first subphase establishes a 4 × 4 lattice. Three
subphases predict the other pixels of the 2 × 2 anchor lattice from
already decoded values. The remaining three passes fill the native
grid. For the odd-odd phases, a separable cubic stencil uses the
integer weights `[-1, 9, 9, -1] / 16` along each axis. For axial phases,
the predictor averages the horizontal and vertical cubic estimates.
Every stencil taps an earlier phase. Reflection preserves that order
at image edges.

The cubic predictor is eligible when all four nearest causal samples
lie about two central residual widths above the frame pedestal. The
prediction is bounded by the observed neighbor range plus four central
widths. Faint pixels keep the prior predictor, including the same
fixed-point neural network in the three fine phases. The integer
subtraction and bounded interpolation are shared by encoder and
decoder.

## Packed archive

Body `J` retains the neural weights, pedestal, residual-width parameter,
and empirical alphabet format from the noise archive. The alphabet
stream visits seven causal passes. Within the former single anchor
phase, the context groups still use predicted brightness alone.
The predictor uses the same quantized residual-width convention as the
preceding archive. Per-frame selection compares the actual byte length
and retains the prior body when it is smaller.

| Dataset | Previous bytes | Coarse-to-fine bytes | Saved bytes | Changed frames |
| --- | ---: | ---: | ---: | ---: |
| SDSS reference scan | 503,110,141 | 502,477,614 | 632,527 | 300 |
| M51 and NGC 5195 | 849,854,140 | 848,777,116 | 1,077,024 | 493 |
| M101 | 325,591,985 | 325,026,838 | 565,147 | 195 |
| Combined | 1,678,556,222 | 1,676,281,524 | 2,274,698 | 988 |

Re-encoding changes the detector body. The metadata, overlap residuals,
and exact-word corrections carry through intact.
The full verification compares each reconstructed FITS file byte for
byte with the input files. All 1,043 files matched. The four-worker
verification and final SHA-256 check took 231 seconds.

For a fixed bright-pixel mask made from the preceding prediction, the
selected M51 r-band exposure in run 3699, camera column 6, field 100
improved from 22.56 to 10.33 detector counts in mean absolute error.
The mask contains 461,738 pixels with predicted signal at least 12
central widths above the median. Ideal codelength on those pixels
dropped from 5.96 to 5.44 bits per pixel. The full packed body saved
30,647 bytes. The full measurements for this and three other galaxy
exposures are in `pyramid-study/bright-examples.json`.

## Archive Budget

For every body pixel, the attribution calculates
`−log₂ p(residual | archive group)` from the archive's empirical
alphabet. It sorts these costs into intervals of predicted count signal
above the frame median, in units of the frame's central residual
width. The summed ideal costs and actual packed body byte counts are
separate. The counts exclude the overlap and other independent streams.
The budget covers every exposure, and it is tied to the verified
combined archive digest. The local detector view shows the change in
absolute prediction error against the preceding codec.

The combined attribution covers 2,927,892,480 body pixels. Signal at
least 12 central widths above the frame median occupies 0.275% of those
pixels and accounts for 0.402% of ideal residual bits. That high-signal
group accounts for about 6.49 MB of ideal cost. The detector count body
contains 1,614,141,412 bytes of packed range streams, 2,095,736 bytes of
alphabets, 833,992 bytes of pedestal grids, 348,696 bytes of weights,
and 5,146 bytes of framing. The exact counts are in `body-costs.json`.

## Reproduce

```sh
raw=/opt/rawdata/astro
export OPENBLAS_NUM_THREADS=1
for target in reference m51 m101; do
  python3 pysrc/sdss_archive_refine.py --pyramid \
    --baseline "$raw/noise-study/$target-conditioned.zip" \
    --archive "$raw/pyramid-study/$target-pyramid.zip"
done
python3 pysrc/sdss_archive_collection.py --pyramid assemble
python3 pysrc/sdss_archive_collection.py --pyramid --workers 4 verify
python3 pysrc/sdss_archive_attribution.py --workers 3
```

The `pyramid-study` data directory holds the prior/updated codelengths,
the attribution, and the complete statistical screen. The
[screened alternatives](archive/sdss-bright-structure-alternatives.md)
record the less effective interpolators.
