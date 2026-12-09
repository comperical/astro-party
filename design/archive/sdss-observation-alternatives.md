# Screened observation archive alternatives

- Residualizing the patch model against the interpolated FITS sky grid
  changed the reference holdout estimate by +590 bytes. The coarse
  64-pixel variant used an additional 26,635 bytes on the reference
  sample. Its estimate decreased by 1,957 bytes in the M51 holdout,
  with a 19,523-byte increase in M101. Local measured count pedestals
  are the default shared predictor.
- Four sky brightness quartiles supplied a deterministic noise proxy.
  Their tables increased estimated neural codelength by 4,436 bytes
  on the reference holdout and 3,501 bytes on M101 while saving 24
  bytes on M51. Independent tables per detector parity added
  25,200, 12,907, and 5,379 bytes respectively.
- Any row partition increased the estimated codelength on all three
  held-out sets. Eight and sixteen column sections recovered less on
  M51 than two sections and cost more on the other samples. The final
  codec tests two and four column sections with per-frame selection.
- Predicting only the shared sky grid captured about half the metadata
  gain. The calibration vector and interpolation coordinates accounted
  for the rest of the combined improvement. The main study records
  the full overlap transform and the exact payload comparison.
- Conditioning the 128-row count differences on the preceding count's
  fractional pre-rounding value or nearby decoded differences increased
  the estimate in every held-out set. The aligned sky difference
  fell in the central group for these samples. Two detector halves saved
  an estimated 6,375 bytes on 2,639,265 bytes of held-out overlap
  codelength. The count overlap uses its compact global histogram.
- Already decoded anchor pixels were used to estimate the local
  residual offset and spread at three scales. The 32-anchor-pixel
  scale with variance groups saved 2,698 estimated bytes on the M51
  holdout and cost more in both M101 and the reference scan. The
  smaller windows had enough sampling noise to worsen all three
  holdout estimates.
- Predecessor fields contained a weak recurring column signal. The
  clipped column mean had a typical spread below 0.25 counts and
  mean column-to-column correlations of 0.08–0.16 between the held-out
  pairs. Integer shifts based on this mean increased the estimated
  codelength in each set. Predicting variance from the prior frame's
  column spread also cost more than the selected two-half split.
  The underlying measurements and scripts are in the raw study
  directory as `count-overlaps`, `anchor-contexts`, and `electronic-bias`.
