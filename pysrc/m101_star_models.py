"""Fit and cross-validate stellar profiles on native SDSS M101 cutouts."""

import argparse
import bz2
import csv
from datetime import date
from functools import partial
from io import BytesIO
import json
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.ndimage import map_coordinates, spline_filter
from scipy.optimize import least_squares

from compress_sdss import frame_key, image
from m101_experiment import png
from m101_mosaic import frame_wcs, header_values

RADIUS = 20
SIZE = 2 * RADIUS + 1
Y, X = np.indices((SIZE, SIZE), dtype=float) - RADIUS
DISTANCE = np.hypot(X, Y)
FOLDS = 5
FIT_REGION = DISTANCE <= 12
CORE = DISTANCE <= 7
# Three-point Gauss-Legendre integration over the square detector pixel.
NODES, WEIGHTS = np.polynomial.legendre.leggauss(3)
DY, DX = (a.ravel() / 2 for a in np.meshgrid(NODES, NODES, indexing="ij"))
AREA = np.outer(WEIGHTS, WEIGHTS).ravel() / 4
NAMES = {"gaussian": "Circular Gaussian", "elliptical": "Elliptical Gaussian",
         "moffat": "Elliptical Moffat", "halo": "Gaussian core + Moffat halo",
         "asymmetric": "Elliptical core + offset halo",
         "triple": "Core, shoulder, and halo", "sdss": "SDSS pipeline profile",
         "empirical": "Profile learned from nine stars"}


def catalog_pixels(source, catalog):
    basis, center, cd = frame_wcs(source)
    observed = date.fromisoformat(header_values(source)["DATE-OBS"])
    years = (observed - date(2016, 1, 1)).days / 365.25
    with catalog.open(newline="") as handle:
        for row in csv.DictReader(handle):
            keys = ("ra", "dec", "pmra", "pmdec", "parallax_over_error", "phot_g_mean_mag")
            if any(not row.get(key) for key in keys):
                continue
            ra, dec, pmra, pmdec, parallax_snr, magnitude = map(float, (row[key] for key in keys))
            ra_epoch = ra + years * pmra / (3.6e6 * np.cos(np.radians(dec)))
            dec_epoch = dec + years * pmdec / 3.6e6
            lon, lat = np.radians([ra_epoch, dec_epoch])
            direction = [np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)]
            tangent = basis @ direction
            x, y = np.linalg.solve(cd, tangent[:2] / tangent[2]) + center
            yield {"source_id": row["source_id"], "gaia_ra": ra, "gaia_dec": dec,
                   "pmra": pmra, "pmdec": pmdec, "parallax_snr": parallax_snr,
                   "gaia_g": magnitude, "catalog_x": float(x), "catalog_y": float(y)}


def sky_plane(cutout):
    outer = DISTANCE >= 13
    design = np.column_stack([np.ones(outer.sum()), X[outer], Y[outer]])
    values = cutout[outer]
    keep = np.ones(values.size, dtype=bool)
    for _ in range(4):
        coefficients = np.linalg.lstsq(design[keep], values[keep], rcond=None)[0]
        residual = values - design @ coefficients
        median = np.median(residual[keep])
        sigma = max(1e-6, 1.4826 * np.median(np.abs(residual[keep] - median)))
        keep = np.abs(residual - median) < 3.5 * sigma
    return coefficients[0] + coefficients[1] * X + coefficients[2] * Y, float(sigma)


def select_stars(source, catalog):
    pixels = image(source).view(">f4")
    candidates = []
    for row in catalog_pixels(source, catalog):
        x, y = np.rint([row["catalog_x"], row["catalog_y"]]).astype(int)
        if (row["parallax_snr"] < 5 or not 15.4 <= row["gaia_g"] < 18.65
                or not RADIUS + 3 <= x < pixels.shape[1] - RADIUS - 3
                or not RADIUS + 3 <= y < pixels.shape[0] - RADIUS - 3):
            continue
        stamp = pixels[y-3:y+4, x-3:x+4]
        iy, ix = np.unravel_index(np.argmax(stamp), stamp.shape)
        x, y = x + ix - 3, y + iy - 3
        offset = np.hypot(x - row["catalog_x"], y - row["catalog_y"])
        if offset > 2:
            continue
        cutout = pixels[y-RADIUS:y+RADIUS+1, x-RADIUS:x+RADIUS+1].astype(float)
        if not np.isfinite(cutout).all():
            continue
        background, noise = sky_plane(cutout)
        signal = cutout - background
        peak = signal[RADIUS, RADIUS]
        contamination = signal[(DISTANCE > 7) & (DISTANCE < 18)].max()
        if not 100 * noise <= peak <= 100 or contamination > 0.08 * peak:
            continue
        row.update(x=int(x), y=int(y), match_offset_px=float(offset), peak=float(peak),
                   sky_noise=noise)
        candidates.append((row, signal))
    chosen = []
    # Fix the sample using astrometry, isolation, brightness and detector coverage.
    edges = (15.4, 15.8, 16.2, 16.7, 17.4, 18.65)
    for lo, hi in zip(edges[:-1], edges[1:]):
        pool = [item for item in candidates if lo <= item[0]["gaia_g"] < hi]
        for _ in range(2):
            pool = [item for item in pool if all(np.hypot(item[0]["x"] - row["x"],
                                                       item[0]["y"] - row["y"]) > 42
                                               for row, _ in chosen)]
            if not pool:
                raise ValueError(f"Insufficient isolated stars in Gaia G interval {lo}–{hi}")
            if chosen:
                selected = max(pool, key=lambda item: min(
                    np.hypot(item[0]["x"] - row["x"], item[0]["y"] - row["y"])
                    for row, _ in chosen))
            else:
                selected = min(pool, key=lambda item: item[0]["gaia_g"])
            chosen.append(selected)
    return chosen


def squared_radius(x, y, width_x, width_y, angle):
    cosine, sine = np.cos(angle), np.sin(angle)
    return ((cosine * x + sine * y) / width_x)**2 + ((-sine * x + cosine * y) / width_y)**2


def profile(model, params, x, y):
    amplitude, cx, cy, wx = params[:4]
    dx = x[..., None] + DX - cx
    dy = y[..., None] + DY - cy
    if model == "gaussian":
        values = np.exp(-(dx**2 + dy**2) / (2 * wx**2))
    else:
        wy, angle = params[4:6]
        radius = squared_radius(dx, dy, wx, wy, angle)
        if model == "elliptical":
            values = np.exp(-radius / 2)
        elif model == "moffat":
            values = (1 + radius)**-params[6]
        else:
            halo, ratio, beta = params[6:9]
            if model == "halo":
                halo_radius = radius / ratio**2
            else:
                ox, oy, hy, phi = params[9:13]
                halo_radius = squared_radius(dx - ox, dy - oy, wx * ratio, hy, phi)
            values = (1 - halo) * np.exp(-radius / 2) + halo * (1 + halo_radius)**-beta
            if model == "triple":
                fraction, sx, sy, width = params[13:]
                shoulder = np.exp(-((dx - sx)**2 + (dy - sy)**2) / (2 * width**2))
                values = (1 - fraction) * values + fraction * shoulder
    return amplitude * np.sum(values * AREA, axis=-1)


def initial(model, training_peak):
    start = [training_peak * 1.2, 0, 0, 1.3]
    low = [0, -2, -2, .35]
    high = [start[0] * 10, 2, 2, 7]
    if model != "gaussian":
        start += [1.3, 0]
        low += [.35, -np.pi]
        high += [7, np.pi]
    if model == "moffat":
        start[3:5] = [2.4, 2.4]
        start += [3.3]
        low += [1.15]
        high += [12]
    if model in ("halo", "asymmetric", "triple"):
        start += [.22, 2.5, 2.5]
        low += [.001, 1.1, 1.15]
        high += [.85, 8, 10]
    if model in ("asymmetric", "triple"):
        start += [0, 0, 3, 0]
        low += [-1.5, -1.5, .55, -np.pi]
        high += [1.5, 1.5, 12, np.pi]
    if model == "triple":
        start += [.10, .45, .25, 1.5]
        low += [0, -2, -2, .5]
        high += [.50, 2, 2, 4]
    return start, (low, high)


def fit_parameters(model, signal, mask, noise):
    x, y, data = X[mask], Y[mask], signal[mask]
    guess, bounds = initial(model, data.max())
    # Temper the core's leverage without discarding the wings. Weights depend on
    # position rather than on held-out pixel values.
    scale = np.sqrt(1 + 25 * np.exp(-(x*x + y*y) / 12))
    result = least_squares(lambda p: (profile(model, p, x, y) - data) / scale,
                           guess, bounds=bounds, x_scale="jac", loss="soft_l1",
                           f_scale=2 * noise, max_nfev=180)
    return result.x


def fit(model, signal, mask, noise):
    return profile(model, fit_parameters(model, signal, mask, noise), X, Y)


def evaluate(predict, signal, groups, photon_variance, sky_noise):
    held_out = np.zeros_like(signal)
    for fold in range(FOLDS):
        mask = FIT_REGION & (groups != fold)
        predicted = predict(mask)
        held_out[groups == fold] = predicted[groups == fold]
    prediction = predict(FIT_REGION)
    difference = (held_out - signal)[CORE]
    signal_norm = np.linalg.norm(signal[CORE])
    score = np.linalg.norm(difference) / signal_norm
    flux_error = difference.sum() / signal[CORE].sum()
    variance = sky_noise**2 + np.maximum(held_out, 0) * photon_variance
    noise_floor = np.sqrt(variance[CORE].sum()) / signal_norm
    wings = (DISTANCE >= 4) & (DISTANCE <= 10)
    return prediction, {"heldout_error": float(score), "flux_error": float(flux_error),
                        "wing_rmse": float(np.sqrt(np.mean((held_out - signal)[wings]**2))),
                        "noise_floor": float(noise_floor)}


def empirical_templates(stars):
    grid_y, grid_x = np.mgrid[-22:22.125:.25, -22:22.125:.25]
    for metadata, signal in stars:
        params = fit_parameters("triple", signal, FIT_REGION, metadata["sky_noise"])
        normalized = params.copy()
        normalized[:3] = [1, 0, 0]
        surface = profile("triple", normalized, grid_x, grid_y)
        residual = (signal - profile("triple", params, X, Y)) / params[0]
        residual *= np.clip((12 - DISTANCE) / 4, 0, 1)
        surface += map_coordinates(residual, [grid_y + params[2] + RADIUS,
                                              grid_x + params[1] + RADIUS], order=3)
        yield surface


def neighboring_profile(stars, templates, index):
    target = stars[index][0]
    nearby, weights = [], []
    for position, ((metadata, _), template) in enumerate(zip(stars, templates)):
        if position == index:
            continue
        distance = np.hypot(metadata["x"] - target["x"], metadata["y"] - target["y"])
        quality = min(metadata["peak"] / metadata["sky_noise"], 800)
        nearby.append(template)
        weights.append(quality / (350**2 + distance**2))
    return np.maximum(0, np.average(nearby, axis=0, weights=weights))


def sdss_profile(data, x, y):
    """Evaluate the published, detector-position-dependent SDSS eigenimages."""
    rows, cols = data["RNROW"][0], data["RNCOL"][0]
    profile_image = np.zeros((rows, cols))
    for component in data:
        nrow, ncol = component["nrow_b"], component["ncol_b"]
        powers = np.outer(((x + .5) * .001)**np.arange(ncol),
                          ((y + .5) * .001)**np.arange(nrow))
        weight = np.sum(component["c"][:ncol, :nrow] * powers)
        profile_image += weight * component["RROWS"].reshape(rows, cols)
    return profile_image / profile_image.max()


def fit_template(template, grid_scale, flexibility, signal, mask, noise):
    center_y, center_x = (np.array(template.shape) - 1) / 2
    coefficients = spline_filter(template)

    def predict(params, x, y):
        amplitude, cx, cy = params[:3]
        dx, dy = x - cx, y - cy
        if flexibility:
            sx, sy, shear = params[3:]
            dx, dy = (dx - shear * dy) / sx, dy / sy
        return amplitude * map_coordinates(coefficients, [center_y + grid_scale * dy,
                                                           center_x + grid_scale * dx],
                                            order=3, prefilter=False)

    x, y, data = X[mask], Y[mask], signal[mask]
    guess = [data.max() * 1.2, 0, 0]
    lower, upper = [0, -2, -2], [data.max() * 10, 2, 2]
    if flexibility:
        guess += [1, 1, 0]
        lower += [1 - flexibility, 1 - flexibility, -flexibility]
        upper += [1 + flexibility, 1 + flexibility, flexibility]
    scale = np.sqrt(1 + 8 * np.exp(-(x*x + y*y) / 12))
    result = least_squares(lambda p: (predict(p, x, y) - data) / scale,
                           guess, bounds=(lower, upper), x_scale="jac",
                           loss="soft_l1", f_scale=5 * noise)
    return predict(result.x, X, Y)


def signal_rgb(values, peak):
    scaled = np.arcsinh(24 * np.clip(values / peak, 0, 1)) / np.arcsinh(24)
    return np.repeat(np.rint(255 * scaled).astype(np.uint8)[..., None], 3, axis=2)


def residual_rgb(values, scale):
    fraction = np.clip(values / scale, -1, 1)[..., None]
    neutral = np.array([32, 40, 50])
    warm = np.array([255, 151, 104])
    cool = np.array([105, 201, 255])
    return np.rint(neutral + np.maximum(fraction, 0) * (warm - neutral)
                   + np.maximum(-fraction, 0) * (cool - neutral)).astype(np.uint8)


def simulate_exposure(prediction, photon_variance, sky_noise, rng):
    """Draw source photoelectrons and add the measured background scatter."""
    expected_electrons = np.maximum(prediction, 0) / photon_variance
    source_flux = rng.poisson(expected_electrons) * photon_variance
    return source_flux + rng.normal(0, sky_noise, size=prediction.shape)


def run(source_path, catalog, psfield, output):
    source = bz2.decompress(source_path.read_bytes())
    stars = select_stars(source, catalog)
    templates = list(empirical_templates(stars))
    cards = header_values(source)
    run_number, camcol, band, field = frame_key(source_path.stem)
    with fits.open(BytesIO(source)) as frame, fits.open(psfield) as pipeline:
        for key, value in zip(("RUN", "CAMCOL", "FIELD"), (run_number, camcol, field)):
            if int(value) != pipeline[0].header[key]:
                raise ValueError(f"Frame and psField disagree on {key}")
        band_index = "ugriz".index(band)
        gain = float(pipeline[6].data["gain"][0, band_index])
        calibration = frame[1].data.astype(float) / gain
        pipeline_templates = [sdss_profile(pipeline[band_index + 1].data, row["x"], row["y"])
                              for row, _ in stars]
    output.mkdir(parents=True, exist_ok=True)
    report = {"source": source_path.name, "date": cards["DATE-OBS"],
              "stamp_size": SIZE, "folds": FOLDS, "models": NAMES,
              "psfield": psfield.name, "gain_electrons_per_count": gain, "stars": []}
    for index, (metadata, signal) in enumerate(stars, start=1):
        groups = np.random.default_rng(101 + index).permutation(SIZE * SIZE).reshape(SIZE, SIZE) % FOLDS
        observations = signal_rgb(signal, metadata["peak"])
        x = metadata["x"]
        photon_variance = calibration[x-RADIUS:x+RADIUS+1]
        noise = metadata["sky_noise"]
        nearby = neighboring_profile(stars, templates, index - 1)
        # Keep shape fixed for low-S/N stars to avoid fitting fluctuations in their core.
        flexibility = .25 if metadata["peak"] / noise >= 150 else 0
        rows, results = [], {}
        for model_index, model in enumerate(NAMES):
            if model == "empirical":
                predict = partial(fit_template, nearby, 4, flexibility, signal, noise=noise)
            elif model == "sdss":
                predict = partial(fit_template, pipeline_templates[index - 1], 1, 0,
                                  signal, noise=noise)
            else:
                predict = partial(fit, model, signal, noise=noise)
            prediction, metrics = evaluate(predict, signal, groups, photon_variance, noise)
            residual = residual_rgb(signal - prediction, .05 * metadata["peak"])
            rng = np.random.default_rng(1000 * index + model_index)
            simulated = simulate_exposure(prediction, photon_variance, noise, rng)
            rows.append(np.concatenate([observations, signal_rgb(prediction, metadata["peak"]),
                                        signal_rgb(simulated, metadata["peak"]),
                                        residual], axis=1))
            results[model] = metrics
        png(output / f"star-{index:02}.png", np.concatenate(rows, axis=0))
        best = min(results, key=lambda model: results[model]["heldout_error"])
        repeat = np.random.default_rng(816 + index).permutation(SIZE * SIZE)
        repeat = repeat.reshape(SIZE, SIZE) % FOLDS
        empirical = partial(fit_template, nearby, 4, flexibility, signal, noise=noise)
        _, repeat_metrics = evaluate(empirical, signal, repeat, photon_variance, noise)
        report["stars"].append(dict(metadata, number=index, best=best, results=results,
                                    empirical_repeat=repeat_metrics))
        measurements = " ".join(f"{name}={item['heldout_error']:.2%}" for name, item in results.items())
        print(f"Star {index:02} Gaia {metadata['source_id']} G={metadata['gaia_g']:.2f} {measurements}",
              flush=True)
    (output / "measurements.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("catalog", type=Path, help="Gaia DR3 query CSV")
    parser.add_argument("psfield", type=Path, help="SDSS psField calibration FITS")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.source, args.catalog, args.psfield, args.output)
