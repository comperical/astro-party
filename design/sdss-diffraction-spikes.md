# SDSS optical diffraction spikes

SDSS attributes its four-direction bright-star spikes to the secondary
mirror supports. Their projected direction depends on how the sky and
detector are oriented during a scan. Extended stellar PSFs also contain
two-direction drift-scan asymmetry. This model estimates the four-ray
component.
[SDSS artifact guide](https://voyages.sdss.org/preflight/locating-objects/artifacts/)
[SDSS extended PSFs](https://doi.org/10.1093/MNRAS/STZ3111)

## Statistical screen and geometry

Surveyed all 723 calibrated M51 and M101 frames. The astrometric model
propagated the Gaia positions to each exposure. The survey extracted
1,104 usable bright-source stamps with (G le 12.8) across six runs.
It screened bright neighbors, masked cataloged nearby positions, and
measured the local background outside 54 detector pixels. It fitted
two-, four-, and eight-fold angular harmonics in separate annuli,
including nuisance radial terms. Intensity was scaled by Gaia apparent
flux relative to G = 12.

In the 26–38 pixel annulus, the run median four-fold direction ranged
from −25.8° to +11.9° in detector coordinates. A fixed detector cross
would shift the rays between exposures. Instead compute the position
angle of the local zenith from the exposure's FITS AZ, ALT and
declination, using Apache Point latitude 32.78°. Add 45° modulo 90°
for the four directions, then transform through the inverse TAN
matrix. After applying this projection, the run median residual
orientations in the 26–38 pixel annulus ran from −1.9° to +0.4°.

## Model and validation

The sky-position map still sets the center. Bright stars retain their
fitted circular core. Between 8 and 15 pixels the renderer blends to
an extended circular halo and four ray profiles. The ray strength
ramps in between 12 and 18 pixels and the outer profile tapers to zero
at 52 pixels. Rays use a Gaussian in perpendicular detector distance
with a slightly increasing width. The halo and ray intensities are
interpolated between radial fits separately by band and scaled by Gaia
apparent flux. The star layer uses this model for (G le 12.8).

On whole-run holdouts, estimate the circular baseline from off-ray
pixels and test the additional ray prediction on independent positions
near the projected rays in that run. Across the six runs and the
annuli from 18 to 52 pixels, MAE reduction ranged from **12.6% to 55.5%**.
The inner 8–12 pixel annulus was inconsistent, which motivated the
renderer transition. This validates the additional optical intensity
on ray pixels. It leaves variations in saturation, ghosts, seeing and
individual spike brightness outside the shared model.

## Reproduce

```sh
python3 pysrc/sdss_diffraction.py --output /opt/rawdata/astro/diffraction
```

The Astro Lab **Diffraction spikes** toggle changes the ray component
at fixed seed while preserving the circular halo and the sky fit.
Synthetic FITS exports mark whether the ray layer is enabled.
