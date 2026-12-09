"""Measure and render an epoch-aware Gaia point-source layer on SDSS frames."""

import argparse
import bz2
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import date
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from compress_sdss import frame_key, image
from m101_mosaic import frame_wcs, header_values
from sdss_optical_spikes import LIMIT as SPIKE_LIMIT, MAX_G as SPIKE_MAX_G, detector_axis, sample_wings
from sdss_scene import fit_point, point_profile, NATIVE_PIXEL_ARCSEC
from sdss_scene_statistics import BANDS, STAMP_DISTANCE, STAMP_X, STAMP_Y, robust_sigma

EPOCH = date(2016, 1, 1)
CENTERS = {"m51": (202.482, 47.23), "m101": (210.8023, 54.3489)}
MOTION_UNITS = 3_600_000
AUXILIARY = STAMP_DISTANCE >= 8
CORE = STAMP_DISTANCE <= 4
MIN_MAGNITUDE = 14.0
FIT_MAGNITUDE = 19.5
BRIGHT_RADIUS = 16
BRIGHT_Y, BRIGHT_X = np.mgrid[-BRIGHT_RADIUS:BRIGHT_RADIUS + 1, -BRIGHT_RADIUS:BRIGHT_RADIUS + 1]
BRIGHT_KNOTS = np.array([0., 1., 2., 3., 4., 5., 6., 8., 10., 12., 14.])
BRIGHT_BINS = (0, 9, 10, 11, 12, 13, 14)


def load_catalog(path):
    def value(row, name, default=None):
        return float(row[name]) if row.get(name) else default

    catalog = []
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            g = value(row, "phot_g_mean_mag")
            if g is None:
                continue
            bp, rp = value(row, "phot_bp_mean_mag"), value(row, "phot_rp_mean_mag")
            catalog.append([row["source_id"], value(row, "ra"), value(row, "dec"),
                            value(row, "pmra", 0.), value(row, "pmdec", 0.),
                            g, bp - rp if bp is not None and rp is not None else None])
    return sorted(catalog, key=lambda star: star[0])


def project(data, astrometry, *, propagate=True):
    """Project J2016.0 positions and proper motion to the native detector."""
    basis, center, cd = frame_wcs(data)
    ra, dec, pmra, pmdec = np.asarray(astrometry).T
    if propagate:
        observed = date.fromisoformat(header_values(data)["DATE-OBS"])
        years = (observed - EPOCH).days / 365.25
        ra = ra + years * pmra / (MOTION_UNITS * np.cos(np.radians(dec)))
        dec = dec + years * pmdec / MOTION_UNITS
    lon, lat = np.radians([ra, dec])
    directions = np.column_stack((np.cos(lon) * np.cos(lat), np.sin(lon) * np.cos(lat), np.sin(lat)))
    tangent = directions @ basis.T
    return (tangent[:, :2] / tangent[:, 2:] @ np.linalg.inv(cd).T) + center


def normalize_profile(dx, dy, fwhm, beta):
    radius_sq = (STAMP_X - dx)**2 + (STAMP_Y - dy)**2
    profile = point_profile(radius_sq, fwhm, beta)
    return profile / profile[radius_sq <= 36].sum()


def bright_measurement(values, px, py, star):
    """Measure published bright-star profiles, including flattened SDSS cores."""
    x, y = np.rint([px, py]).astype(int)
    radius = BRIGHT_RADIUS
    if not (radius <= x < values.shape[1] - radius and radius <= y < values.shape[0] - radius):
        return None
    stamp = values[y-radius:y+radius+1, x-radius:x+radius+1].astype(float)
    if not np.isfinite(stamp).all():
        return None
    distance = np.hypot(BRIGHT_X - (px - x), BRIGHT_Y - (py - y))
    outer = stamp[distance >= 15]
    background = np.median(outer)
    signal = stamp - background
    peak = float(np.max(signal[distance <= 2.5]))
    if peak < max(4., 10 * robust_sigma(outer)):
        return None
    values_at_knots = [peak]
    for knot in BRIGHT_KNOTS[1:]:
        ring = signal[np.abs(distance - knot) < .5]
        values_at_knots.append(float(np.median(ring)) if ring.size else values_at_knots[-1])
    return {"source": star[0], "g": star[5], "peak": peak, "radial": values_at_knots,
            "subpixel": (px - x, py - y),
            "core": signal[distance <= 4], "core_radii": distance[distance <= 4]}


def fit_bright(rows):
    model = {}
    for band in BANDS:
        # Give each source one vote per band and magnitude bin.
        sources = defaultdict(list)
        for row in rows:
            if row["band"] == band:
                sources[row["source"]].append(row)
        profiles = [(group[0]["g"], np.median([row["radial"] for row in group], axis=0))
                    for group in sources.values()]
        bins = []
        for left, right in zip(BRIGHT_BINS, BRIGHT_BINS[1:]):
            selected = [(mag, radial) for mag, radial in profiles if left <= mag < right]
            if len(selected) < 3:
                continue
            magnitude, radial = zip(*selected)
            median = np.maximum(np.median(radial, axis=0), 1e-5)
            # Smooth the radial envelope without reinstating a sharp saturated peak.
            bins.append({"g": float(np.median(magnitude)), "radial": np.minimum.accumulate(median).tolist(),
                         "sources": len(selected)})
        if bins:
            model[band] = bins
    return model


def bright_profile(bins, magnitude):
    magnitudes = [item["g"] for item in bins]
    radial = np.asarray([item["radial"] for item in bins])
    return np.exp([np.interp(magnitude, magnitudes, np.log(column)) for column in radial.T])


def score_bright(rows, model):
    results = []
    for row in rows:
        bins = model.get(row["band"])
        if not bins:
            continue
        dx, dy = row["subpixel"]
        radii = np.hypot(BRIGHT_X - dx, BRIGHT_Y - dy)
        profile = bright_profile(bins, row["g"])
        predicted_peak = np.interp(radii[radii <= 2.5], BRIGHT_KNOTS, profile).max()
        core_prediction = np.interp(row["core_radii"], BRIGHT_KNOTS, profile)
        results.append({
            "source": row["source"], "band": row["band"], "run": row["run"],
            "g": row["g"], "observed_peak": row["peak"], "predicted_peak": float(predicted_peak),
            "peak_reduction": float(1 - abs(predicted_peak - row["peak"]) / row["peak"]),
            "core_reduction": float(1 - np.mean(np.abs(row["core"] - core_prediction))
                                    / np.mean(np.abs(row["core"]))),
        })
    return results


def screen(data, catalog):
    values = image(data).view(">f4")
    height, width = values.shape
    astrometry = [source[1:5] for source in catalog]
    positions = project(data, astrometry)
    inside = ((positions[:, 0] >= 12) & (positions[:, 0] < width - 12)
              & (positions[:, 1] >= 12) & (positions[:, 1] < height - 12))
    candidates = np.flatnonzero(inside)
    positions_unpropagated = project(data, astrometry, propagate=False)
    # Bright neighbors would confound an isolated-star PSF and aperture measurement.
    distance, _ = cKDTree(positions).query(positions[candidates], k=2)
    result, bright = [], []
    selected = {"footprint": len(candidates), "eligible": 0, "measured": 0, "bright_measured": 0}
    train = STAMP_DISTANCE <= 10
    for index, separations in zip(candidates, distance):
        source = catalog[index]
        if separations[1] < 8 or source[5] > FIT_MAGNITUDE:
            continue
        if source[5] < MIN_MAGNITUDE:
            measured = bright_measurement(values, *positions[index], source)
            if measured:
                bright.append(measured)
            continue
        selected["eligible"] += 1
        x, y = np.rint(positions[index]).astype(int)
        stamp = values[y-10:y+11, x-10:x+11].astype(float)
        if not np.isfinite(stamp).all():
            continue
        sky = float(np.median(stamp[AUXILIARY]))
        noise = max(robust_sigma(stamp[AUXILIARY]), 1e-6)
        peak = np.max(stamp[STAMP_DISTANCE <= 2.5]) - sky
        if peak < 8 * noise or peak > 100:
            continue
        if np.max(stamp[(STAMP_DISTANCE >= 7) & (STAMP_DISTANCE <= 10)]) - sky > max(.20 * peak, 8 * noise):
            continue
        level, fit = fit_point(stamp, train, "moffat")
        dx, dy = np.asarray(fit["offset_arcsec"]) / NATIVE_PIXEL_ARCSEC
        fwhm = fit["fwhm_arcsec"] / NATIVE_PIXEL_ARCSEC
        model_x, model_y = positions[index] - [x, y]
        error = np.hypot(dx - model_x, dy - model_y)
        if error >= 1.8 or not 1.5 < fwhm < 6:
            continue
        flux = float((stamp - level)[(STAMP_X-dx)**2 + (STAMP_Y-dy)**2 <= 36].sum())
        if flux <= 0:
            continue
        epoch_error = float(np.linalg.norm([x + dx, y + dy] - positions_unpropagated[index]))
        result.append({
            "source": source[0], "g": source[5], "color": source[6], "flux": flux,
            "peak": float(peak), "fwhm": float(fwhm), "beta": float(fit["beta"]),
            "centroid_error": float(error), "unpropagated_error": epoch_error,
            "motion_pixels": float(np.linalg.norm(positions[index] - positions_unpropagated[index])),
            "catalog_offset": [float(model_x), float(model_y)],
            "stamp": stamp - level,
        })
    selected["measured"] = len(result)
    selected["bright_measured"] = len(bright)
    return result, bright, selected


def calibration_by_band(rows):
    result = {}
    for band in BANDS:
        stars = [row for row in rows if row["band"] == band]
        if not stars:
            continue
        # Estimate Gaia-to-SDSS colors once per unique star so repeat observations
        # cannot dominate the transformation.
        photometry = defaultdict(list)
        for star in stars:
            photometry[star["source"]].append(star)
        unique = [group[0] for group in photometry.values() if group[0]["color"] is not None]
        if len(unique) < 10:
            continue
        color = np.array([row["color"] for row in unique])
        fluxes = {key: float(np.median([row["flux"] for row in group]))
                  for key, group in photometry.items()}
        delta = np.array([22.5 - 2.5 * np.log10(fluxes[row["source"]]) - row["g"] for row in unique])
        lower, upper = np.percentile(color, [2, 98])
        mask = (color >= lower) & (color <= upper)
        for _ in range(4):
            coefficients = np.polynomial.polynomial.polyfit(color[mask], delta[mask], 2)
            residual = delta - np.polynomial.polynomial.polyval(color, coefficients)
            median = np.median(residual[mask])
            updated = mask & (np.abs(residual - median) < max(.10, 3 * robust_sigma(residual[mask])))
            if updated.sum() < 10:
                break
            mask = updated
        result[band] = {"color_coefficients": coefficients.tolist(),
                        "color_domain": [float(lower), float(upper)],
                        "fallback_color": float(np.median(color[mask])),
                        "fwhm_pixels": float(np.median([row["fwhm"] for row in stars])),
                        "beta": float(np.median([row["beta"] for row in stars])),
                        "measured_fluxes": fluxes}
    return result


def gaia_flux(params, magnitude, color):
    if color is None:
        color = params["fallback_color"]
    color = np.clip(color, *params["color_domain"])
    correction = np.polynomial.polynomial.polyval(color, params["color_coefficients"])
    return float(10 ** ((22.5 - magnitude - correction) / 2.5))


def predict_flux(params, identifier, magnitude, color):
    measured = params["measured_fluxes"].get(identifier)
    return measured if measured is not None else gaia_flux(params, magnitude, color)


def add_catalog_stars(scene, data, band, model, extended_positions=None, diffraction=None, spikes=True):
    """Add aperture-normalized PSFs in place and return the number rendered."""
    params = model["bands"].get(band)
    if not params:
        return 0
    catalog = model["catalog"]
    height, width = scene.shape
    positions = project(data, [source[1:5] for source in catalog])
    wing_fit = (diffraction or {}).get("bands", {}).get(band)
    axis = detector_axis(data) if wing_fit else 0.
    extent = SPIKE_LIMIT if wing_fit else BRIGHT_RADIUS
    on_detector = ((positions[:, 0] >= -extent) & (positions[:, 0] < width + extent)
                   & (positions[:, 1] >= -extent) & (positions[:, 1] < height + extent))
    if extended_positions is not None and len(extended_positions):
        distance, _ = cKDTree(extended_positions).query(positions[on_detector])
        on_detector[on_detector] = distance > 3
    rendered = 0
    bright_bins = model.get("bright_bands", {}).get(band)
    for index in np.flatnonzero(on_detector):
        identifier, _, _, _, _, magnitude, color = catalog[index]
        px, py = positions[index]
        x, y = np.rint([px, py]).astype(int)
        if magnitude < MIN_MAGNITUDE:
            if not bright_bins:
                continue
            use_wings = wing_fit is not None and magnitude <= SPIKE_MAX_G
            if use_wings:
                radius = SPIKE_LIMIT
                yy, xx = np.mgrid[-radius:radius+1, -radius:radius+1]
            else:
                radius = BRIGHT_RADIUS
                yy, xx = BRIGHT_Y, BRIGHT_X
            dx, dy = xx - (px - x), yy - (py - y)
            radii = np.hypot(dx, dy)
            profile = np.interp(radii, BRIGHT_KNOTS, bright_profile(bright_bins, magnitude), right=0.)
            if use_wings:
                blend, wing = sample_wings(dx, dy, axis, magnitude, wing_fit, spikes)
                profile = (1 - blend) * profile + blend * wing
        else:
            radius = STAMP_X.shape[0] // 2
            flux = predict_flux(params, identifier, magnitude, color)
            profile = flux * normalize_profile(px - x, py - y, params["fwhm_pixels"], params["beta"])
        x0, y0 = max(x - radius, 0), max(y - radius, 0)
        x1, y1 = min(x + radius + 1, width), min(y + radius + 1, height)
        if x0 >= x1 or y0 >= y1:
            continue
        scene[y0:y1, x0:x1] += profile[y0-y+radius:y1-y+radius, x0-x+radius:x1-x+radius]
        rendered += 1
    return rendered


def score(rows, model):
    result = []
    for row in rows:
        params = model.get(row["band"])
        if params is None:
            continue
        dx, dy = row["catalog_offset"]
        stamp = row["stamp"]
        flux = predict_flux(params, row["source"], row["g"], row["color"])
        profile = normalize_profile(dx, dy, params["fwhm_pixels"], params["beta"])
        prediction = flux * profile
        gaia_only = gaia_flux(params, row["g"], row["color"])
        peak_region = STAMP_DISTANCE <= 2.5
        result.append(dict(
            band=row["band"], run=row["run"], source=row["source"],
            repeated=row["source"] in params["measured_fluxes"],
            centroid_error=row["centroid_error"], unpropagated_error=row["unpropagated_error"],
            motion_pixels=row["motion_pixels"],
            fwhm=row["fwhm"],
            absolute_log_flux_error=float(abs(np.log10(flux / row["flux"]))),
            gaia_only_log_flux_error=float(abs(np.log10(gaia_only / row["flux"]))),
            baseline_core_mae=float(np.mean(np.abs(stamp[CORE]))),
            predicted_core_mae=float(np.mean(np.abs((stamp - prediction)[CORE]))),
            baseline_peak_error=float(np.max(stamp[peak_region])),
            predicted_peak_error=float(abs(np.max(stamp[peak_region]) - np.max(prediction[peak_region]))),
            gaia_only_peak_error=float(abs(np.max(stamp[peak_region]) - gaia_only * np.max(profile[peak_region]))),
        ))
    return result


def outcomes(rows):
    groups = {"all": rows, "repeat_photometry": [row for row in rows if row["repeated"]],
              "gaia_photometry": [row for row in rows if not row["repeated"]],
              "motion_over_half_pixel": [row for row in rows if row["motion_pixels"] > .5]}
    summary = {}
    for group, sample in groups.items():
        if not sample:
            continue
        metrics = ("centroid_error", "unpropagated_error", "absolute_log_flux_error", "gaia_only_log_flux_error",
                   "gaia_only_peak_error", "fwhm",
                   "baseline_core_mae", "predicted_core_mae", "baseline_peak_error",
                   "predicted_peak_error")
        summary[group] = {"measurements": len(sample), "unique_sources": len({row["source"] for row in sample}),
                          **{f"median_{key}": float(np.median([row[key] for row in sample]))
                             for key in metrics}}
        for region in ("core_mae", "peak_error"):
            baseline = np.asarray([row[f"baseline_{region}"] for row in sample])
            prediction = np.asarray([row[f"predicted_{region}"] for row in sample])
            summary[group][f"median_paired_{region}_reduction"] = float(np.median(1 - prediction / baseline))
    return summary


def bootstrap_sources(rows):
    """Bootstrap median paired reductions after collapsing repeated measurements by source."""
    if not rows:
        return {}
    groups = defaultdict(list)
    for row in rows:
        groups[row["source"]].append(1 - row["predicted_peak_error"] / row["baseline_peak_error"])
    medians = np.asarray([np.median(values) for values in groups.values()])
    rng = np.random.default_rng(719)
    draws = rng.choice(medians, size=(600, medians.size), replace=True)
    interval = np.percentile(np.median(draws, axis=1), [2.5, 97.5])
    return {"unique_sources": len(groups), "median_peak_reduction": float(np.median(medians)),
            "bootstrap_95_interval": interval.tolist()}


def select_frames(source, target):
    from math import cos, radians

    index = json.loads((source / "fields.json").read_text())
    fields = index["fields"] if isinstance(index, dict) else index
    target_ra, target_dec = CENTERS[target]
    runs = defaultdict(list)
    for field in fields:
        distance = np.hypot((field["ra"] - target_ra) * cos(radians(target_dec)),
                            field["dec"] - target_dec)
        runs[field["run"]].append((float(distance), field["camcol"], field["field"]))
    selected = set()
    for run, fields in runs.items():
        ordered = sorted(set(fields))
        indices = {*range(min(5, len(ordered))), *np.linspace(0, len(ordered) - 1, min(10, len(ordered)), dtype=int)}
        for index in indices:
            _, camera, field = ordered[index]
            selected.add((run, camera, field))
    paths = []
    for path in source.glob("frame-*.fits.bz2"):
        run, camera, _, field = frame_key(path.stem)
        if (int(run), int(camera), field) in selected:
            paths.append(path)
    return sorted(paths)


def survey(source, target, catalog_path, output, workers):
    catalog = load_catalog(catalog_path)
    paths = select_frames(source, target)

    def measure(path):
        run, camera, band, field = frame_key(path.stem)
        data = bz2.decompress(path.read_bytes())
        stars, bright, metadata = screen(data, catalog)
        for star in (*stars, *bright):
            star.update(run=run, camera=camera, band=band, field=field)
        return stars, bright, metadata

    rows, bright_rows, coverage = [], [], {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for index, (path, result) in enumerate(zip(paths, pool.map(measure, paths)), 1):
            stars, bright, metadata = result
            rows.extend(stars)
            bright_rows.extend(bright)
            coverage[path.name] = metadata
            if index % 30 == 0 or index == len(paths):
                print(f"{target}: measured {index}/{len(paths)} frames", flush=True)

    scores, bright_scores = [], []
    for run in sorted({row["run"] for row in rows}):
        training = [row for row in rows if row["run"] != run]
        test = [row for row in rows if row["run"] == run]
        scores.extend(score(test, calibration_by_band(training)))
        bright_scores.extend(score_bright([row for row in bright_rows if row["run"] == run],
                                         fit_bright([row for row in bright_rows if row["run"] != run])))
    bright_summary = {"measurements": len(bright_scores),
                      "unique_sources": len({row["source"] for row in bright_scores})}
    if bright_scores:
        for key in ("peak_reduction", "core_reduction"):
            bright_summary[f"median_{key}"] = float(np.median([row[key] for row in bright_scores]))
    summary = {"catalog_sources": len(catalog), "frames": len(paths), "screen": coverage,
               "held_out": outcomes(scores),
               "bright_held_out": bright_summary,
               "source_bootstrap": bootstrap_sources(scores),
               "by_band": {band: outcomes([row for row in scores if row["band"] == band]) for band in BANDS},
               "by_run": {run: outcomes([row for row in scores if row["run"] == run])
                          for run in sorted({row["run"] for row in scores})}}
    model = {"target": target, "reference_epoch": 2016.0,
             "catalog_columns": ["id", "ra", "dec", "pmra", "pmdec", "gaia_g", "bp_minus_rp"],
             "bands": calibration_by_band(rows), "bright_bands": fit_bright(bright_rows), "catalog": catalog}
    output.mkdir(parents=True, exist_ok=True)
    (output / f"{target}-stars.json").write_text(json.dumps(model, separators=(",", ":"), allow_nan=False) + "\n")
    (output / f"{target}-validation.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(target, json.dumps(summary["held_out"], indent=2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--target", required=True, choices=CENTERS)
    parser.add_argument("--catalog", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    survey(args.source, args.target, args.catalog, args.output, args.workers)


if __name__ == "__main__":
    main()
