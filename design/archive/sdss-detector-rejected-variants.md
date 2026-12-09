# SDSS detector calibration variants

These measurements are from the development probe in the
[detector compression experiment](../sdss-detector-compression.md).

- Nearest-grid sky lookup reconstructed 82–92% of sampled words across
  the five bands of M51 field 100. The resulting exception burden makes
  it a poor choice even though nearest-grid lookup is cheaper.
- Cubic sky interpolation increased exact matches to 99.3–99.8% on the
  same sample. Bilinear interpolation matched every sampled word and
  is cheaper to evaluate.
- Truncating the re-calibrated mantissa to nine fraction bits matched
  only about half the sampled published words. Rounding to nearest
  reproduced the distribution and nearly all words.
