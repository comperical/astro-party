# Astro statistical explorer

Astro Lab opens on a live FITS workspace. The sidebar switches between
Explorer, Data Library, and Research. Research contains the current
compression results, archive budget, detector noise, and scene models.
Each research view has a bookmarkable URL fragment.
The [historical reports](archive/web-reports/index.html) live in the design archive.

The explorer uses native detector coordinates with an origin in the top
left and half-open regions `[x0,x1) × [y0,y1)`. Select a frame, open the
preview, and drag a region or enter the coordinates. Sample either that
frame or a filter-constrained subset of its dataset. Random sampling uses
a seed for both frame selection and unique pixel positions within each
frame. Batch filters can constrain the run, camera column, and field
range. Grid sampling spreads points across the region. The displayed
statistics describe the retained samples. Nonfinite values are counted
and excluded. Multi-frame sampling applies the same detector rectangle
within each frame. It preserves detector coordinates without reprojecting
or averaging sky positions between images.
Each request can sample up to 24 frames and 100,000 positions per frame.

The native FITS mode uses the primary image and available physical units
from the header. Integer count and reconstruction residual views use the
same fit and calibration as the current detector codec. The original
image and the sampled pixels are shown side by side in the source
intensity units, with a shared percentile stretch, palette, and region
zoom. The right pane plots the retained sampled positions and leaves the
remaining image area blank. Use the highlight checkbox to see locations
regardless of their brightness. A batch shows the selected frame when
that frame was sampled, or offers to open the first sampled frame.
Statistics use unmodified values in the selected analysis representation.
The API returns sample distributions, robust
descriptive statistics, per-band and per-frame summaries, and horizontal
and vertical correlation and semivariance at 1, 2, 4 and 8 detector pixels.
Correlation centers the paired values within each frame before pooling
the covariances and variances across sampled frames. Semivariance uses
half the mean squared difference without centering.

Single-frame sampling can compare the same sample points against another
SDSS exposure. Sky alignment maps positions through the FITS WCS and
uses bilinear interpolation in calibrated flux and nearest-pixel lookup
for detector counts and reconstruction residuals. Detector alignment
compares integer detector positions directly. The comparison counts
finite matched pixels and reports Pearson and Spearman correlations.
Export the analysis as JSON or the exact histogram bin counts as CSV.

The data library inventories files under the configured raw-data root,
including FITS, arrays, calibration tables, saved analysis and archives.
The explorer and library identify original SDSS exposures, scene
products, derived mosaics, and supporting files separately.
FITS image files and two-dimensional numeric arrays can be opened for
sampling. Supporting files remain downloadable. Entries are resolved
against the configured root and hidden paths and symlinks leaving that
root are omitted. The client and API share the Flask origin.

Research reads the latest available result files in the same root.
Missing experiment products show an empty state.
The app defaults to `http://127.0.0.1:8005/` for local development.
On Akamon, use the LAN hostname to run the same app at `http://akamon.local:8005/`.

```sh
/opt/rawdata/astro/.astro-web-venv/bin/python pysrc/astro_webapp.py --host akamon.local
```

`AstroEntry.py RunServerTool` is an alternate launcher when using
Tailscale Serve. It defaults to the same port. The local virtual
environment is excluded from the data catalog.

## Archive and frame coding views

Compression selects the latest verified archive summary and
shows total codelength, original observation coverage, dataset downloads,
and the breakdown of detector counts, calibration, overlap, and exact
corrections. The full archive contains only original SDSS exposures.

Choose a dataset, filter, and exposure in the frame coding inspector,
or use **Inspect encoding** from the original image pane. The inspector
shows the calibrated observation alongside its embedded sky background,
inferred detector counts, or sky-subtracted detector counts. The
available archive layers depend on how the frame was encoded. Patch and
neural modes expose the stored prediction and signed residual. Causal
histograms expose their neighbor context labels, and grouped neural
streams show the detector column sections. Referenced calibration and
overlap rows are identified with the archive entry.

Click either image to inspect the flux, sky, calibration scale, and
count at the same native coordinate. The numeric readout uses the
original values. The rendered previews use independent stretches, and
the histogram reports its range and the number of pixels outside it.
The pixel and frame responses are available through
`/api/compression/frame`. The [archive study](sdss-observation-archive.md)
records the encoding mathematics, held-out screens, and reproduction
steps.

## FITS template and residual studies

The [repacked archive](sdss-residual-codelength.md) introduced the FITS
header template comparison. The frame inspector compares old and new
byte costs for each stream. Expand
**Compare primary FITS header cards** on an exposure with a preceding
field to view the same 80-byte cards in both frames. Filtering to changed
cards exposes the WCS, calibration, and timing changes against the
repeating header text. These are observed FITS cards from the original
files. The archive's template applies to all eligible non-array records.

**Codelength experiments** compares candidate models on matched
development and holdout exposures. **Registered repeat observations**
lists the coverage and estimated gain from same-band guides aligned
through the FITS WCS. Both provide downloadable study results.
The **Faint residual contexts** experiment compares detector
partitions against the preceding probability model with the count
predictor fixed. [Faint residual study](sdss-faint-residual-contexts.md)

Compression and Detector Noise include Stripe 82 when the expanded
archive has passed byte-for-byte verification. The Archive Budget
can also filter by observing run when the per-frame measurement
contains run numbers and exact body stream lengths.
The full archive uses one detector-network weight block shared across
entries. The byte summary lists that block separately, and the
frame inspector prices the packed references.
[Expanded archive and shared detector model](sdss-expanded-archive.md)

**Grouped residual tables** compares four bundle methods across all
eligible exposures. **Sky calibration layout** compares reversible
bit and byte layouts on the development and held-out sets. Compression
reports the actual bytes saved by the selected layout for each
stream. Archive Budget includes the new packed probability table
lengths. [Probability tables and sky calibration](sdss-side-streams.md)

**Noise from decoded anchors** compares candidate probability and
mean adjustments on development and held-out exposures. Change the
tile size to see whether the range of early residuals predicts the
later faint-pixel spread within an exposure.
[Decoded-anchor screen](archive/sdss-anchor-variance.md)

## Detector Noise

The [Detector Noise view](sdss-detector-noise-contexts.md) aligns the
original image with its residual spread, residual values, empirical
coding cost, or probability context. Changing the tile size updates
the spatial statistics, and selecting either image highlights the
same detector tile on both sides. The per-frame view reports packed
bits per body pixel, ideal empirical bits, the central residual width,
and a Gaussian reference using that width. The background lag table
uses faint pixels and excludes residuals beyond four central widths.
Held-out comparison data come from `noise-study/screen.json`.
**Ideal coding cost reduction** shows changes in empirical bits per
pixel on exposures that use new faint residual alphabets. The original
count prediction and exact residual values are the same between those
archives.

## Stripe 82 repeat observations

Choose **Stripe 82 · M2** in Scene Models to compare one registered
exposure with a median sky from six independent runs. The table reports
estimated residual bytes for five held-out runs in each filter. Select
the cluster core or the nearby comparison field. Open the median FITS
in Explorer to inspect the derived sky product. [Stripe 82 study](sdss-stripe82-m2.md)

## Archive Budget

The archive budget covers every count-body pixel in the current
verified archive. It compares pixel share and ideal residual
codelength by relative predicted signal, with dataset and filter
controls. The ranked exposure table opens the same frame in Detector
Noise. **Absolute error reduction** colors changes between the
preceding and coarse-to-fine predictors. The packed archive,
the matched test, and the attribution are explained in the
[bright-structure study](sdss-bright-structure.md).

## Synthetic exposure comparison

The right pane defaults to a full synthetic exposure for original M51 and
M101 frames with a saved fit in the selected band. The selected frame
provides the native detector grid, celestial WCS, filter, and SDSS sky
and calibration extensions. The fitted galaxy components supply the
expected source brightness. A coarse subsample of the observation
estimates a detector background offset and noise using the median and
scaled MAD in blank or faintly modeled areas. It does not supply the
pixel-by-pixel residual pattern.

For a given seed, draw each detector count from a Gaussian centered on
the model's calibrated expectation. The variance grows with positive
source counts relative to the sky count level. Round to integer counts
and apply the same quantized calibration transform used by the detector
codec. The app displays the synthetic image with the original's stretch
and can export its full detector grid as a FITS primary image marked
`SYNTHETIC`. The viewer zoom changes only the display.

The draw uses an independent-pixel likelihood. This experiment does
not model detector correlations, a full foreground source catalog,
time-dependent morphology, or exposure-specific seeing. The current
lossless archive uses observed count histograms and does not consume
this scene-conditioned likelihood.

The [Gaia star map](sdss-star-map.md) adds a configurable point-source
layer before the detector draw. The **Gaia stars** toggle compares
exposures with the same seed and detector background fit. Use the
Scene Models panel for held-out position and peak-brightness results.

The [optical diffraction model](sdss-diffraction-spikes.md) projects
four bright-star rays from the telescope orientation. The **Diffraction
spikes** toggle keeps the same halo and detector noise.
