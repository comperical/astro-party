# Screened detector noise models

- Over the same 59 held-out frames, an empirical 16-pixel tail map
  reduced estimated bytes by 184,981. The decoder-derived brightness
  and contrast labels saved 197,810 bytes on the same 91,975,156 bytes
  of count bodies. The spatial map requires independent label data.
- Using local contrast alone saved less in all three datasets. The
  joint score uses contrast near steep boundaries and lets predicted
  brightness carry information in smooth high-signal regions.
- Measured root-mean-square spread on 16-pixel blocks helped, but its
  gain was weaker than the fraction of residuals exceeding four
  central widths. Maps at 64 and 128 pixels made a smaller improvement
  because bright sources and detector background frequently share a
  block. The measurements are in `noise-study/screen.json`.
- Faint residuals were tested at horizontal and vertical distances of
  1–64 pixels. Probability tables learned from alternating 32-pixel
  strips were scored on disjoint strips along the perpendicular axis.
  All 42 dataset and lag combinations increased cross-entropy, by
  0.00072–0.00127 bits per tested pair. This experiment compared a
  one-neighbor empirical model with the fitted faint marginal, before
  charging context-table overhead. Full measurements are in
  `noise-study/lag-dependence.json`.
