# Screened residual partitions

On 59 eligible held-out exposures, eight column sections added
169,225 estimated bytes to the preceding residual streams. Four
detector row sections added 32,379 bytes even when applied only
to the faintest brightness context. Dividing that context into a
four-by-four spatial grid added 89,057 bytes. The ideal entropy
reduction in these partitions was insufficient to pay for their
tables in the measured sample.

Separate probabilities for all four native parity phases added
11,866 bytes. Pooling the three fine phases into one class and
separating only the coarse lattice saved 5,234 bytes before the
per-frame selector. The experiment data include table bytes and
ideal bits for every candidate and frame, allowing those two effects
to be compared independently. See `partition-study/screen.json`.

Reprojecting the preceding measured overlap flux into the current
frame's detector calibration changed the estimate by 0–5 bytes on
each of eight adjacent pairs across the reference, M51, M101, and
Stripe 82 scans. The inferred sky levels matched to within roughly
one thousandth of a count on these samples, while most differing
overlap pixels changed by about one integer count. This comparison
did not establish the source of those differences.
