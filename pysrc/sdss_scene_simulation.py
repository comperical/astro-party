"""Draw a conditional, full-size SDSS detector image from a fitted scene."""

import numpy as np

from compress_sdss import image, image_layout
from sdss_detector_model import calibration, infer_counts, predict_words
from sdss_scene import render_native
from sdss_star_map import add_catalog_stars
from sdss_extended_sources import add_extended_sources


def simulate_exposure(model, data, band, seed, star_map=None, extended_map=None, seeing=None,
                      diffraction=None, spikes=True):
    """Return new calibrated pixels and the fitted parameters of the noise draw."""
    observed_words = image(data)
    start, _, _ = image_layout(data)
    scale, sky = calibration(data[:start] + data[start + observed_words.nbytes:],
                             observed_words.shape)
    scene = render_native(model, data, observed_words.shape, band, include_sky=False)
    observed = observed_words.view(">f4")
    sample = np.s_[::5, ::5]
    # Use blank model pixels when possible. For a close-up, use the faintest
    # modeled quarter and remove its predicted signal before estimating noise.
    signal = scene[sample]
    background = (signal == 0) & np.isfinite(observed[sample])
    if background.sum() < 256:
        background = (signal <= np.percentile(signal, 25)) & np.isfinite(observed[sample])
    if background.sum() < 32:
        raise ValueError("This exposure has too few finite pixels to estimate detector noise.")
    counts = infer_counts(observed_words[sample], scale[::5], sky[sample])
    residual = (counts - sky[sample] - signal / scale[::5])[background]
    offset = float(np.median(residual))
    sigma = max(.5, float(1.4826 * np.median(np.abs(residual - offset))))
    sky_level = max(1., float(np.median(sky[sample][background])))

    extended_positions, extended_sources = None, []
    if extended_map:
        extended_positions, extended_sources = add_extended_sources(
            scene, data, band, extended_map, model, seeing if seeing is not None else 3.,
        )
    point_sources = (add_catalog_stars(scene, data, band, star_map, extended_positions, diffraction, spikes)
                     if star_map else 0)
    signal_counts = scene / scale
    mean = sky + signal_counts + offset
    # A Gaussian approximation in count space. Positive source flux adds
    # variance in proportion to the measured sky noise and sky count level.
    spread = sigma * np.sqrt(1 + np.maximum(signal_counts, 0) / sky_level)
    rng = np.random.default_rng(seed)
    drawn = np.rint(mean + spread * rng.standard_normal(mean.shape))
    synthetic = predict_words(drawn, scale, sky).view(">f4")
    return synthetic, {"seed": seed, "sky_offset_counts": offset, "sky_sigma_counts": sigma,
                       "noise_fit_pixels": int(background.sum()), "point_sources": point_sources,
                       "star_map": star_map is not None, "extended_sources": len(extended_sources),
                       "extended_map": extended_map is not None,
                       "diffraction": bool(star_map and diffraction and spikes)}
