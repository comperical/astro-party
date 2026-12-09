# Screened Stripe 82 guide calibration

The scene screen fits a relative flux scale from decoded 4 × 4
anchors. It uses the median ratio of observed flux to guide
flux on bright anchors below the catalog saturation level,
rounds to increments of 1/256, and bounds the result between
0.5 and 2. The model applies the scaled guide only after the
anchors have been decoded. In the M2 core the half-weight r-band
variant adds 35,758 estimated bytes. Run 3427 fits a scale of
1.160 from 8,544 anchors and still adds 30,552 bytes. A scalar
photometric adjustment did little to address the r-band cost.

The local guide variant tests the error on decoded even-even
pixels within 32 × 32 tiles. It activates the guide on fine pixels
when at least 16 coarse pixels enter the comparison and the
aggregate clipped error falls. With seeing matching the local
half-weight guide adds 6,878, 28,866, and 5,911 estimated bytes
on the M2 g, r, and i holdouts. The score on coarse pixels favored
some tiles where the guide raised the fine-pixel code cost.
Per-exposure coverage and costs are in `stripe82-m2/seeing-screen.json`.
