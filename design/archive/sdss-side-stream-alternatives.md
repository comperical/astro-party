# Screened SDSS metadata and table layouts

The calibration screen applied reversible layouts to the transformed
sky mesh, inside the original full FITS metadata stream. It used
matched development and held-out exposures from the reference scan,
M51, M101, and Stripe 82.

| Fixed layout | Held-out change in metadata bytes |
| --- | ---: |
| Raw LZMA2 on preceding byte layout | −6,865 |
| Raw LZMA2 with no position classes | −15,515 |
| Raw LZMA2 with no literal contexts or position classes | −16,152 |
| Row-order bit planes with default LZMA2 literal contexts | +26,178 |
| Column-order bytes | +68,465 |
| Column-order bit planes | +139,309 |
| Row-order bit planes with no literal contexts or position classes | −29,784 |

The default-parameter bit planes and both column traversals increase
the aggregate size. Row traversal is consistent with the horizontal
prediction already applied to the mesh. With bit planes, fixed
position and literal contexts can divide recurring bit runs into
less useful code populations. This screen measures the complete
compressed streams and the effect of both context settings together.

For residual table bundles, raw LZMA2 has the lowest fixed-method
cost in both the absolute and frequency-difference tests. Frequency
differencing improves the aggregate LZMA2 result by 85,720 bytes
before per-exposure selection. Some exposures favor another method.
The archive evaluates the complete candidate length for each exposure.
[Current format](../sdss-side-streams.md)
