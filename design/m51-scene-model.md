# SDSS scene model on M51 and NGC 5195

This experiment uses the five calibrated SDSS bands to ask which structure in the
Whirlpool pair can be predicted with a small, configurable scene model. Use a
shared renderer for extended galaxies and unresolved sources. A galaxy has its
own center, radial behavior, axis ratio and orientation. The components and
their filter-dependent intensities should be explicit enough to inspect and
serialize.

## Data and statistical survey

The local data directory is `/opt/rawdata/astro/m51`. Its field manifest
enumerates 105 fields across runs 2964, 3650, 3699 and 3716, for 525 FITS
frames. The model footprint and exposure priority are in
[`m51-scene-input.json`](m51-scene-input.json). The center coordinates are
from SIMBAD for [M51](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=NGC+5194)
and [NGC 5195](https://simbad.cds.unistra.fr/simbad/sim-id?Ident=NGC+5195).

The survey measures native pixel quantiles, MAD scale and clipped directional
correlations at separations of 1, 2, 4 and 8 pixels for every frame. Calibrated
values are in nanomaggies per native pixel. It also samples each run on a
common tangent plane using bilinear interpolation and takes the field with
the largest detector-edge margin within each run and band. The gridded values retain native
pixel flux units. They are sampled intensities rather than integrated fluxes
over the larger grid cells.

The galaxy statistics use eight circular annuli and a joint regression for
azimuthal modes 1 through 4. Annular amplitudes and phase can reflect the
companion, foreground sources, missing coverage and disk inclination as well
as arm structure. Compare predictions on complete spatial blocks and on
independent runs wherever their WCS footprints overlap. The point-source
survey takes up to eight offset fields per run and measures native aperture
growth and four adjacent-band colors for isolated peaks. Point-source
selection and apertures limit interpretation of the color distribution.

[M51's multiwavelength decomposition](https://academic.oup.com/mnras/article/528/2/1276/7517099)
motivates testing changes in arm phase with radius. A small Fourier component
tests predictability, with pitch interpreted as an effective description
within the tested radii. [Trujillo et al.](https://arxiv.org/abs/astro-ph/0109067)
motivate a Moffat profile for atmospheric seeing wings. Measured widths
describe the imaging response to unresolved sources. Broad-band colors can be
compared to stellar loci, with metallicity, reddening and source
classification requiring additional constraints.
[Stellar locus metallicity and width](https://arxiv.org/abs/1412.1232)

Run the survey from the repository root.
Use the Astro Python with the dependencies in `pydef/astro__requirements.in`.

```sh
python3 pysrc/sdss_scene_statistics.py \
  --source /opt/rawdata/astro/m51 \
  --config design/m51-scene-input.json \
  --output /opt/rawdata/astro/m51-scene
```

## Survey findings

The table summarizes medians over 105 frames per band. Correlations are
between horizontal or vertical pixel pairs after clipping the flux at the
first and 99th percentiles. The 8-pixel correlation includes diffuse sources
and background gradients in addition to detector-scale effects.

| Band | Robust pixel scale (nanomaggies) | Lag-1 correlation, x / y | Lag-8 correlation, x / y |
| --- | ---: | ---: | ---: |
| u | 0.0384 | 0.023 / 0.011 | 0.012 / 0.007 |
| g | 0.0168 | 0.086 / 0.072 | 0.054 / 0.050 |
| r | 0.0241 | 0.093 / 0.091 | 0.055 / 0.055 |
| i | 0.0454 | 0.102 / 0.105 | 0.070 / 0.067 |
| z | 0.1694 | 0.043 / 0.024 | 0.017 / 0.016 |

The circular (m=2) mode is the largest of the first four in all eight M51
annuli in (r). Its coefficient phase swings from about −2.30 radians in
the 34–69 arcsec annulus to +1.8–2.0 radians across 103–172 arcsec before
reaching +2.6 radians at the outside. These are wrapped phases of the
twofold harmonic. The outer annuli can include light from the companion.
Clipped M51 annular correlations with (r) range from about 0.94 to 0.98
in (g) and 0.95 to 1.00 in (i), versus 0.63 to 0.84 in (u).
This favors varying the harmonic phase and intensity with radius and
sharing the spatial description across filters. The measurements
allow separate photometry by band.

Run 3699 has first priority when all five bands cover a location. Run 3716
fills the remaining footprint and supplies 8,826 independent exposure
pixels where both runs cover it in every band. The cuts exclude repeat
run values from fitting and tuning. Of these pixels, 5,606 are in M51's
outer test region and only 30 are in its inner region. Runs 2964 and 3650
contribute native-frame and point-source measurements and miss this central
mosaic. For the M51 annuli with repeat coverage, the robust scale of the
repeat-minus-reference (r) values is 0.023–0.042 nanomaggies per pixel,
combining noise, calibration, registration, and seeing.

The offset fields yielded 1,153 isolated-peak detections. 343 met the
sky-noise S/N threshold in every band and 337 remained after merging
positional matches within 2 arcsec. Median adjacent-band aperture colors
(u-g, g-r, r-i, i-z) are 1.212, 0.476, 0.181 and 0.077 mag.
A robust quadratic empirical locus using (g-r) reduced median absolute
color prediction errors on 319 detections within the training color range,
with one imaging run left out at a time.

| Color | Constant baseline (mag) | Locus residual (mag) |
| --- | ---: | ---: |
| (u-g) | 0.264 | 0.109 |
| (r-i) | 0.060 | 0.027 |
| (i-z) | 0.057 | 0.032 |

This is a color relation within a bright, (r)-selected aperture sample
with a five-band S/N requirement. The sample can include compact galaxies
and underrepresents objects faint in (u). The observed colors and widths
alone cannot determine physical stellar radii, temperatures or spectral
classes. Cross-matching with spectroscopy and astrometry would supply those
constraints. The model uses independently measured band intensities.

## Shared scene model and validation

[`sdss_scene.py`](../pysrc/sdss_scene.py) renders an additive scene of sky,
galaxy, and point-source components at arbitrary tangent-plane coordinates
or on a native FITS detector grid. Galaxy geometry consists of center,
axis ratio, position angle measured from east toward north, and radial knots
in arcseconds. A galaxy can add azimuthal harmonics through an optional list
of Fourier orders. Their cosine and sine weights vary across the radial
knots, allowing both strength and phase to change. Each filter has its own
coefficients. Point sources use a Gaussian or Moffat seeing profile with
per-band centroid offset, FWHM, peak and, for Moffat, wing exponent.
The fitted point examples are detector-centered stamps from individual
exposures. Their recorded detection sky locations identify the candidate
and the fitted offsets refer to the individual recentered stamps.

Fit radial and harmonic coefficients robustly using 61,400 grid locations.
Use prospective 12-by-12 grid-pixel blocks (24 arcsec on the M51 grid) to
allocate 29,520 tuning locations and 29,520 spatial test locations. Choose
the geometry and complexity using the fit and tuning partitions. Compare
the selected scene with a jointly fitted circular radial scene on the
spatial test blocks and repeat exposure. The repeat includes independent
measurement noise and only partial coverage of the same sky. The survey
informed the model family, so these are within-dataset validation estimates.

The selected [M51 model](m51-scene-fit.json) has a position angle of 60
degrees, effective axis ratio 0.75 and an (m=2) term for M51. The
companion uses a circular profile. The M51 ellipse is a predictor
parameter. Its flattened fit can absorb arm contrast and should not be
converted directly to inclination. The following medians are for (r),
in nanomaggies per native pixel. Inner and outer zones split at one third
of each object's configured radius.

| Evaluation region | Sky pixels | Circular scene median absolute error | Configured scene median absolute error |
| --- | ---: | ---: | ---: |
| M51 outer, spatial blocks | 10,440 | 0.067 | 0.043 |
| M51 outer, repeat exposure | 5,606 | 0.100 | 0.044 |
| NGC 5195 inner, spatial blocks | 279 | 0.530 | 0.501 |
| NGC 5195 outer, spatial blocks | 2,154 | 0.060 | 0.071 |

The paired (r)-band **mean** absolute error reduction in M51's outer
region was 0.031 on spatial holdouts and 0.061 on the repeat. The respective
95% block-bootstrap percentile intervals were [0.018, 0.046] and
[0.038, 0.086] over 83 and 65 blocks. The minor inner improvement and outer
regression for NGC 5195 are uncertain under block resampling. Its outer
region is also where the two objects' light is difficult to separate.
M51 inner median error improved, while its spatial-test mean absolute
error increased by 0.019 and the interval crossed zero. Bright residuals
remain near the nucleus and patchy arm segments.

For 96 point-source stamps across four runs, fitting both profile families
on the same detector pixels and scoring disjoint pixels favored Moffat in
(g,r,i,z). In (r), the median test MAE divided by stamp sky noise went
from 1.93 to 1.23. In (u) the two were effectively tied at 0.89.
Median fitted Moffat FWHM varies from 1.33 arcsec in (u) to 1.10 arcsec
in (i). This measures image seeing and sampling of the unresolved sources.

As a transfer check, the same fitter read 198 (gri) frames from M101 using
[an M101 configuration](m101-scene-input.json). It selected an elliptical
radial profile on the 4-arcsec grid. Its repeat-exposure outer (r) median
error went from 0.0190 to 0.0176 nanomaggies per pixel. The arm modes tested
here did not improve the M101 tuning score. The selection is specific to
this family, grid, and split.

```sh
python3 pysrc/sdss_scene.py fit \
  --config design/m51-scene-input.json \
  --samples /opt/rawdata/astro/m51-scene/samples.npz \
  --output /opt/rawdata/astro/m51-scene

python3 pysrc/sdss_scene.py predict \
  --model design/m51-scene-fit.json \
  --frame /opt/rawdata/astro/m51/frame-r-003699-6-0100.fits.bz2 \
  --output /opt/rawdata/astro/m51-scene/m51-native-r.npy
```

## Lossless backstop

[`sdss_scene_codec_trial.py`](../pysrc/sdss_scene_codec_trial.py) tests
native FITS frames using the repository's spatial range coder as its
baseline. In tiles where the scene predicts sufficient flux variation, the
model divides detector positions into four predicted-intensity groups.
The trial calibrates a small association table on two-thirds of the tiles
and measures code-length changes on the remaining tiles before encoding.
Decoder and encoder use the same serialized scene, FITS WCS, tile palettes,
histograms and causal spatial contexts. The scene table changes the
probabilities of exact pixel words. Both archives carry the original FITS
headers, extension bytes, and padding.

| Trial frame `band-run-camcol-field` | Held-out estimated saved bits | Scene trial byte delta before shared overhead |
| --- | ---: | ---: |
| g-003699-6-0100 | 8,094 | −3,016 |
| r-003699-6-0100 | 9,007 | −3,460 |
| r-003716-6-0117 | 7,278 | −2,848 |
| r-003716-6-0116 | 0 | +64 |
| r-003650-1-0087 | 0 | +64 |

The selected scene trial archive used the spatial codec for both controls.
It finished at 12,188,578 bytes versus 12,195,415 for the spatial-only
archive, a net saving of **6,837 bytes (0.056%)**, including the 2,383-byte
serialized model, per-frame tables and ZIP framing. All five originals and
all five scene candidates were checked byte for byte after decoding.
This tests the galaxy model on representative frames, including M51's
primary run and the frame covering NGC 5195 and part of M51 in the repeat
run. It does not establish a survey-wide gain or validate a point-source
compression mode. The trial uses a dedicated archive and leaves the
production format outside this experiment.

To reproduce, make a temporary input directory with symlinks to the five
listed `frame-*.fits.bz2` originals and pass it as `--source` below.

```sh
python3 pysrc/sdss_scene_codec_trial.py \
  --source "$trial_input" \
  --model design/m51-scene-fit.json \
  --output "$trial_output"
```

The native survey streams five frames at a time. The fitter uses NumPy
and SciPy for linear algebra and profile optimization, SciPy for
interpolation, and the range coder uses the native `constriction` package.
Native-grid prediction renders in 48-row batches to bound working memory.
Python coordinates these compiled operations; this scale did not require
a separate C or C++ implementation.
