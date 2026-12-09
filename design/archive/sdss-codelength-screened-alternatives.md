# Screened SDSS codelength alternatives

See the [M51 and M101 codelength study](../sdss-codelength-study.md)
for matched splits and full archive verification.

- Raw byte shuffling discovers smooth metadata structure but spends
  more than modeling the grid differences first. Repeated differences
  along one axis also cost more. The selected mixed derivative models
  both neighbors and zigzags signed residuals.
- Brightness, parity and fine column labels on the count overlaps
  saved little after coding their tables. Coarse column labels
  saved about 7 KB on an 851 KB M51 holdout screen and effectively
  zero on the M101 sample. The archive uses compact overlap histograms.
- The fitted galaxy raster improved count entropy on bright target
  fields. Transmitting its coarse grid still lost to a grid estimated
  directly from the detector patches on every encoded frame. The
  astrometric and extended-source layers supplied far less entropy
  gain than the diffuse morphology in these tests.
- The conditional minimum and maximum neighbor predictors gave up
  approximately 95–152 KB to the mean predictor on the M51 and
  M101 held-out body estimates. The mean is the selected context.
- After applying the fixed-point network, grouping the remaining
  residuals by absolute predicted correction with edges at 1, 3, 7,
  and 15 counts lowered the estimate from 37,687,089 to 37,643,267
  bytes. Pedestal offsets grouped at −12, −3, 4, 13, and 49 saved
  17,478 bytes. Four phase-specific alphabets added 35,674 bytes.
  Splitting the last three phases by neighbor spread at 8, 16, 24,
  40, and 64 counts also increased codelength. All estimates include
  the compressed histogram tables. The small gain in the strongest
  grouping remained an estimate. Per-frame numbers are in
  `/opt/rawdata/astro/codelength-study/neural-residual-diagnostics.json`.
- Target-specific neural training provided a marginal difference in
  estimated bytes across the same holdout frames. Exact residuals from
  the three equally sized 126,000-pixel training sets and the deployed
  network were priced with the compressed histogram, patch grid, and
  serialized weights. M101-only weights edged out the deployed shared
  model by 1,703 estimated bytes across both holdouts. Per-frame
  results are in `/opt/rawdata/astro/codelength-study/patch-network-transfer.json`.
