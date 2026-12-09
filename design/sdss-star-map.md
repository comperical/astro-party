# Epoch-aware Gaia point sources in SDSS scenes

A full synthetic exposure needs the positions and brightness of the stars
as well as diffuse galaxy light. The star layer uses Gaia DR3 positions
and proper motions at J2016.0, independently of SDSS peak detection.
The same model and fitter are used for M51 and M101. Their catalog rows
and brightness calibrations are separate.
[Gaia DR3 survey](https://www.aanda.org/articles/aa/pdf/forth/aa43940-22.pdf#page=7)

## Catalog and measurement

Use the Heidelberg TAP mirror of `gaia.dr3lite` to retrieve the source
identifier, ICRS position, proper motion, parallax, parallax uncertainty,
and G/BP/RP magnitudes for Gaia G ≤ 20.5. The query cones are 1.5 degrees
around (202.482, 47.23) for M51 and 1.3 degrees around (210.8023, 54.3489)
for M101. Save the downloaded CSV under `/opt/rawdata/astro/star-maps`.
[Gaia DR3 Lite schema](https://dc.zah.uni-heidelberg.de/tableinfo/gaia.dr3lite?tapinfo=True)

The fit analyzes five near-center fields and up to ten fields spaced
across each run's distance ranking, merging duplicates. All available
bands of each selected field are measured. Advance or rewind each sky
coordinate to `DATE-OBS` with its cataloged proper motion and project it
using the frame's native TAN WCS. Positions without Gaia proper motions
stay at their catalog coordinates. This uses linear angular motion.
Annual parallax, radial motion and the full SDSS astrometric distortion
solution are outside this version.

For photometric and PSF calibration, select catalog candidates at
least 12 pixels from the edge and at least eight pixels from another
catalog source. Fit stars with Gaia G from 14 to 19.5. Exclude
cutouts with strong outer structure, large centroid mismatches, unusual
widths or extreme peaks. Fit a local background and subpixel Moffat PSF
on the 21 × 21 detector cutout. Measure flux within six pixels of the
fitted center. The reports preserve the counts at each screening stage.
Held-out errors describe these measurable, isolated detections.

The renderer uses a common profile family, with FWHM and wing exponent
fitted separately per band. It normalizes each profile to the same
aperture as the observed flux. When the training runs have a direct
measurement for a source, use its median aperture flux. Otherwise
predict SDSS magnitude from Gaia G and a robust quadratic in BP−RP.
Use the median training color if a color is unavailable and clamp to
the empirical color range. Stars fainter than the fit sample can be
rendered to Gaia G = 20.5 through this relation. The validation does
not extend to the faintest objects or to bright saturation.

Predictions are centered at the Gaia-projected location. The fitted SDSS
centroid is retained as an evaluation measurement. For evaluation, hold
out one entire SDSS imaging run at a time. Train the filter-specific PSF,
Gaia color relation, and any direct photometry on the remaining runs.
Compare peak intensity and core MAE with a local background-only
baseline, and compare positions with and without epoch propagation.
The bootstrap resamples Gaia source IDs after grouping repeated
measurements. Its intervals describe source-to-source variation
conditional on the runs in this experiment.

## Reproduce

Run with the repository dependencies installed. Use `m51` or `m101`
for `target`.

```sh
target=m51
python3 pysrc/sdss_star_map.py \
  --target "$target" \
  --source "/opt/rawdata/astro/$target" \
  --catalog "/opt/rawdata/astro/star-maps/$target-gaia-dr3.csv" \
  --output /opt/rawdata/astro/star-maps
```

The ADQL query for M51 is below. Send it to the
[Heidelberg TAP endpoint](https://dc.zah.uni-heidelberg.de/tap) with
CSV output. Substitute the M101 cone for the other field.

```sql
SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag
FROM gaia.dr3lite
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec),
                   CIRCLE('ICRS', 202.482, 47.23, 1.5))
  AND phot_g_mean_mag <= 20.5
```

The lossless detector codec still uses observed frame histograms.
Astro Lab's synthetic comparison adds catalog PSFs to the scene before
drawing detector noise. The Gaia toggle uses the same seed and sky-noise
fit so the visual change isolates the star layer. FITS headers record
the number of catalog points projected onto the exported image.

## Held-out results

| Target | SDSS frames | Clean held-out measurements | Unique Gaia sources | Median centroid error, J2016 → exposure epoch | Median paired peak-error reduction |
| --- | ---: | ---: | ---: | ---: | ---: |
| M51 & NGC 5195 | 250 | 9,050 | 1,916 | 0.411 → 0.149 px | 56.3% |
| M101 | 78 | 3,481 | 1,163 | 0.453 → 0.165 px | 90.2% |

M51 had 17,990 catalog projections within the detector margin across the
survey frames and 10,675 brightness- and isolation-eligible candidates.
M101 had 6,674 and 3,768 respectively. These counts include repeat
detections in different filters and exposures. For projections displaced
more than half a pixel by proper motion, median centroid errors improved
from 0.817 to 0.147 px on M51 and from 0.861 to 0.171 px on M101.
The paired median core MAE reduction was 69.4% and 85.5%, respectively.

Collapsing observations within each Gaia source yielded 56.9% median peak
error reduction for M51 and 90.5% for M101. The source bootstrap 95%
intervals were 54.3–59.8% and 90.0–91.0%. M51 run-level median reductions
ranged from 22.3% to 75.8%, while M101 ranged from 88.2% to 92.3%.
These differences matter more than the source bootstrap intervals for
transfer to a new run. M51's per-band peak reduction ranged from 47.6%
in g to 73.5% in z, with 62.0% in r. The per-band shape calibration
uses all measured stars in a training run and does not adapt to the
seeing of each test exposure.

At identical positions, using earlier SDSS fluxes for the repeat-source
subset was not a consistent win over the Gaia color relation.
For M51's repeat subset the median peak error was 2.326 nanomaggies per
pixel using earlier SDSS fluxes versus 2.250 using Gaia alone.
For M101 the corresponding figures were 0.576 and 0.548.
This measures the combination of flux conversion and PSF transfer.
The model stores both sources of information so the effect can be
tested separately from the astrometric result.

## Bright-star rendering

The original fit cut at Gaia G = 14 accidentally filtered the rendered
catalog as well as the clean Moffat calibration sample. The full stored
catalog now has 14,474 M51 and 12,507 M101 sources. Gaia completeness,
blends, and emission knots within the galaxies still limit visible peak
coverage.

For G < 14, use empirical radial profiles fitted separately from the
ordinary Moffat stars. For each band and magnitude bin, take medians
across isolated Gaia-centered stamps, grouping repeated measurements by
source before fitting. Interpolate the radial intensity in log space
between magnitude bins and taper the rendered patch to zero outside
14 detector pixels. This represents the published SDSS broad or
flattened cores empirically. It leaves asymmetric saturation artifacts,
diffraction spikes, and exposure-specific PSF variations unresolved.

On whole-run holdouts, the empirical bright layer reduced median paired
peak error by 54.2% across 812 M51 measurements and by 65.2% across 274
M101 measurements, relative to an omitted star. The reported missing
star in `frame-r-003705-1-0087.fits.bz2` is Gaia DR3
`1561232814099506432` (G = 12.79), with an observed peak near
native pixel (1789, 647). The background-subtracted observed peak is
58.48 nanomaggies per pixel. A bright model fit on run 3712 alone
predicts 45.21 in held-out run 3705. The full deployment fit predicts
41.81 before detector noise on that exposure. This preserves the
star's visible presence while leaving a measurable brightness error.
