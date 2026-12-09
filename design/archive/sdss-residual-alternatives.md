# Screened residual and metadata variants

- Applying a further horizontal or vertical difference to the already
  transformed sky grid sharply increased LZMA codelength. On 124
  held-out metadata entries a horizontal difference added 304,588
  bytes and a vertical difference added 546,540. The existing
  mixed-axis difference is retained.
- Splitting the tails at 24 counts saved an estimated 19,627 bytes
  across 59 held-out neural frames. Adding nearest-neighbor tail
  predictions increased code length at that threshold. A higher
  threshold of 256 counts selected strongly clustered outliers but
  saved under 0.01% across the three holdouts. Separating the tails
  introduces a new two-stage decoder and does not reach the gain
  measured by repacking the existing probability tables.
- Reprojecting an independent, earlier same-band observation through
  the FITS WCS found 285 eligible M51 and 99 eligible M101 repeats
  before the archive order of the field being predicted. The
  18 highest-overlap pairs per target were screened with three
  smoothing scales, four signal gates and three blend weights.
  Same-family count codelength was 26,968,738 bytes for the usable
  M51 candidates and 28,302,404 for M101. Even with per-frame
  selection, including a 20-byte allowance for the donor and blend,
  the estimates dropped by 1 and 4,906 bytes respectively. Per-frame
  guide IDs, coverage, and scores are in `repeat-observations.json`
  alongside the studies. The archive keeps its local patch predictor.
