# SDSS scene variants that did not generalize

Results refer to the [M51 scene experiment](../m51-scene-model.md).

- **One model complexity for both galaxies.** Adding modes (m=1) through
  (m=4) to both objects lowered the average tuning median absolute error
  to 0.156, versus 0.160 for the circular baseline. Allowing the two
  objects to select their own components lowered it further to 0.144 with
  fewer terms. The selected companion profile still leaves substantial
  residuals in the outskirts.
- **Ellipticity alone for the pair.** Fitting separate ellipses without
  harmonics raised the average tuning score to 0.216. In M51 the
  two-arm term accounts for substantial azimuthal structure beyond the
  radial profile. The same configurable family preferred ellipticity
  alone for M101 at the tested sampling.
- **One global arm angle.** The measured (m=2) phases change with radius
  and the outer profile is affected by the companion. These measurements
  motivated radial harmonic coefficients. A constant-pitch model
  was outside the coded comparison for the pair.
- **Gaussian wings in (g,r,i,z).** A Gaussian left larger held-out
  point-source residuals than the Moffat family. The two fits were tied
  to within 0.004 sky-noise units in (u) for these stamps, so the simpler
  Gaussian remained a reasonable choice there.
- **Force scene conditioning on every frame.** Two off-target trial
  frames had no eligible tiles. Adding the scene table to those frames
  increased each payload by 64 bytes. The trial kept their spatial rank
  coding.
