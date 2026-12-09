# Screened equivalent detector counts

The published SDSS float raster rounds the calibrated detector
value. More than one integer count can reproduce a quantized
word. Starting from a count that recreates the FITS word,
the screen searches along the integer interval toward the
causal prediction. It keeps the closest matching value and
recomputes the later phases with those earlier counts.

The experiment preserves both overlap margins and leaves any
original exact-word correction in place. It independently
compares every changed pixel's reconstructed word with the
source value. The empirical probability tables are repriced
using the new causal labels.

| Held-out set | Exposures | Counts changed | Estimated bytes saved |
| --- | ---: | ---: | ---: |
| Reference scan | 9 | 4,503 | 32 |
| M51 and NGC 5195 | 38 | 16,567 | 99 |
| M101 | 12 | 10,615 | 20 |
| Stripe 82 · M2 | 60 | 911,437 | 2,496 |

The Stripe 82 savings are 2,496 out of 101,628,688 estimated
body bytes. Multiple equivalent integer counts exist near
bright, quantized values, though the aggregate entropy change
is small. The screen did not lead to an archive variant.
Full per-exposure results include the changed count totals.

```sh
OPENBLAS_NUM_THREADS=1 python3 pysrc/sdss_quantized_preimage_study.py
```
