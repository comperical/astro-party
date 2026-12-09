# Residual variance from decoded SDSS anchors

The coarse-to-fine decoder reconstructs the even-even lattice in its
first four passes. This screen asks whether residuals on that lattice
predict the mean or variance of the remaining faint pixels.
Spatial variations in read noise, sky counts, and remaining source
structure can all contribute to the measured spread.
[Noise and astronomical compression](https://arxiv.org/abs/0903.2140)

The screen uses 117 eligible development exposures and 119 eligible
holdouts from the verified 2,043-frame archive. Stripe 82 partitions by
whole observing run. The three earlier datasets use disjoint field
pairs. The screen keeps the archived count predictor and the existing
faint subdivisions and column sections. It prices the empirical
conditional entropy, complete stored probability tables with grouping,
and two selector bytes per candidate.
[Current archive and probability tables](../sdss-side-streams.md)

For each tile retain anchors in the existing faint contexts.
With stored noise scale `q`, clip their residuals to
`±max(2, floor(q / 2))` counts. If `n` anchors have clipped sum
`s` and squared sum `t`, use the rounded mean `m = round(s / (n + 32))`
and variance `max(0, floor((t + 32 × max(1, floor(q² / 16))) / (n + 32)) − m²)`.
The variance classes use the two within-frame tercile cutoffs.
The screen tests 32-, 64-, and 128-pixel square tiles, mean correction
in row and column strips, and separate histograms for the three
fine passes. Every candidate uses only anchors known before those passes.

| Dataset | Holdout exposures | Baseline count bytes in screen | Bytes saved with 128 × 128 variance classes |
| --- | ---: | ---: | ---: |
| Reference scan | 9 | 13,685,123 | −1,975 |
| M51 and NGC 5195 | 38 | 58,798,298 | −6,332 |
| M101 | 12 | 19,106,337 | −1,758 |
| Stripe 82 · M2 | 60 | 101,541,220 | 12,465 |
| Combined | 119 | 193,130,978 | 2,401 |

The 128-pixel variance classes save 5,237 estimated bytes on the
Stripe 82 development runs and 12,465 on holdout. In the held-out
Stripe 82 frames, the lowest and highest anchor variance classes
have later residual standard deviations of 0.961× and 1.063× the
faint-pixel standard deviation in the same exposure. The group
spreads are weighted by their pixel counts after normalizing each
exposure. The dependence includes unresolved sky structure.

The 128-pixel variant adds 2,182 bytes over the full development set.
Separate fine phases add 27,467 bytes across the combined holdout.
The mean correction candidates add between 1,195 and 114,755 bytes
on holdout. The same Stripe 82 data suggest a small repeatable
dependence, worth 0.012% of the tested Stripe 82 count cost. The
screen has no packed or decoded archive result.

In Astro Lab, select **Noise from decoded anchors** under
**Compression → Codelength experiments**. Its tile-size control
shows the observed later spread across variance classes. The raw
report includes per-frame candidate costs and exact moment sums.

```sh
OPENBLAS_NUM_THREADS=1 python3 pysrc/sdss_detector_variance_study.py --workers 5
```
