"""Survey native SDSS frames and measure repeatable structure on a common sky grid."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates, maximum_filter
from scipy.spatial import cKDTree

from compress_sdss import frame_key, image
from m101_mosaic import frame_wcs, sky_basis

BANDS = "ugriz"
ARCSEC = 180 * 3600 / np.pi
STAMP_RADIUS = 10
STAMP_Y, STAMP_X = np.mgrid[-STAMP_RADIUS:STAMP_RADIUS + 1, -STAMP_RADIUS:STAMP_RADIUS + 1]
STAMP_DISTANCE = np.hypot(STAMP_X, STAMP_Y)


def robust_sigma(values):
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def grid(config):
    size = config["grid_size"]
    north, east = (np.indices((size, size)) - (size - 1) / 2) * config["grid_pixel_arcsec"]
    return east, north


def object_offsets(config, obj):
    tangent = (sky_basis(*config["center_deg"]) @ sky_basis(*obj["center_deg"])[2])
    return tangent[:2] / tangent[2] * ARCSEC


def sky_to_pixel(tangent, scene_basis, wcs):
    basis, center, cd = wcs
    direction = tangent @ (scene_basis @ basis.T)
    return (direction[..., :2] / direction[..., 2:] @ np.linalg.inv(cd).T) + center


def pixel_to_sky(pixels, wcs, scene_basis):
    basis, center, cd = wcs
    tangent = (pixels - center) @ cd.T
    direction = np.column_stack((tangent, np.ones(len(pixels)))) @ (basis @ scene_basis.T)
    return direction[:, :2] / direction[:, 2:] * ARCSEC


def frame_statistics(pixels):
    # Regular detector sampling includes about 16,000 positions per frame.
    data = pixels[::13, ::13].astype(np.float64)
    finite = np.isfinite(data)
    sample = data[finite]
    values = np.percentile(sample, [1, 10, 50, 90, 99, 99.9])
    low, high = values[[0, 4]]
    clipped = np.clip(data, low, high)
    correlations = []
    for stride in (1, 2, 4, 8):
        arms = (pixels[::13, stride::13], pixels[stride::13, ::13])
        for arm in arms:
            rows, cols = arm.shape
            anchor = clipped[:rows, :cols]
            valid = np.isfinite(anchor) & np.isfinite(arm)
            correlations.append(np.corrcoef(anchor[valid], np.clip(arm[valid], low, high))[0, 1])
    return {
        "finite_sample": int(finite.sum()),
        "quantiles": values.tolist(),
        "sky_mad_sigma": robust_sigma(sample),
        "clipped_neighbor_correlation_xy": np.asarray(correlations).reshape(-1, 2).tolist(),
    }


def source_candidates(r_pixels):
    median = np.median(r_pixels[::13, ::13])
    sigma = robust_sigma(r_pixels[::13, ::13])
    positions = np.argwhere((r_pixels == maximum_filter(r_pixels, size=7))
                            & (r_pixels > median + 35 * sigma)
                            & (r_pixels < 15))
    accepted = []
    for y, x in positions:
        if min(y, x, r_pixels.shape[0] - y - 1, r_pixels.shape[1] - x - 1) < 15:
            continue
        stamp = r_pixels[y-10:y+11, x-10:x+11].astype(float)
        signal = stamp - np.median(stamp[STAMP_DISTANCE >= 8])
        peak = signal[10, 10]
        if (peak <= 35 * sigma or signal[STAMP_DISTANCE >= 6].max() > 0.12 * peak
                or not 0.10 < signal[STAMP_DISTANCE == 1].mean() / peak < 0.85):
            continue
        accepted.append((x, y))
    return np.asarray(accepted, dtype=float).reshape(-1, 2)


def source_stamps(pixels, locations):
    stamps = np.full((len(locations), 21, 21), np.nan, dtype=np.float32)
    for index, (x, y) in enumerate(np.rint(locations).astype(int)):
        if min(y, x, pixels.shape[0] - y - 1, pixels.shape[1] - x - 1) < 12:
            continue
        stamp = pixels[y-2:y+3, x-2:x+3]
        dy, dx = np.unravel_index(stamp.argmax(), stamp.shape)
        y, x = y + dy - 2, x + dx - 2
        stamps[index] = pixels[y-10:y+11, x-10:x+11]
    return stamps


def aperture_measurements(stamps):
    signals = []
    noises = []
    fluxes = []
    for band in stamps:
        sky = band[:, STAMP_DISTANCE >= 8]
        median = np.median(sky, axis=1)
        noises.append(1.4826 * np.median(np.abs(sky - median[:, None]), axis=1))
        signal = band - median[:, None, None]
        signals.append(signal)
        fluxes.append(signal[:, STAMP_DISTANCE <= 6].sum(axis=1))
    signal = np.stack(signals)
    flux = np.stack(fluxes)
    noise = np.stack(noises)
    snr = flux / np.maximum(noise * np.sqrt((STAMP_DISTANCE <= 6).sum()), 1e-8)
    # Cumulative flux in circular apertures centered at the registered peak.
    radii = np.arange(1, 7)
    growth = np.asarray([signal[:, :, STAMP_DISTANCE <= radius].sum(axis=2) for radius in radii])
    norm = growth / np.maximum(flux, 1e-8)
    return flux, snr, norm


def color_transfer(colors, runs):
    """Cross-validate an empirical broad-band locus on separate imaging runs."""
    result = {}
    predictor = colors[1]
    for label, target in zip(("u-g", "r-i", "i-z"), colors[[0, 2, 3]]):
        errors, baseline = [], []
        for run in np.unique(runs):
            train = runs != run
            test = ~train
            if train.sum() < 10:
                continue
            x, y = predictor[train], target[train]
            model = np.polynomial.Polynomial.fit(x, y, 2)
            for _ in range(3):
                residual = y - model(x)
                keep = np.abs(residual - np.median(residual)) < 3 * robust_sigma(residual)
                if keep.sum() < 10:
                    break
                model = np.polynomial.Polynomial.fit(x[keep], y[keep], 2)
            low, high = np.percentile(x, [2, 98])
            test &= (predictor >= low) & (predictor <= high)
            errors.extend(np.abs(target[test] - model(predictor[test])))
            baseline.extend(np.abs(target[test] - np.median(y)))
        if errors:
            result[label] = {
                "test_sources": len(errors), "polynomial_median_abs_mag": float(np.median(errors)),
                "constant_median_abs_mag": float(np.median(baseline)),
            }
    return result


def measure_sources(stamps, sources, bands):
    flux, snr, norm = aperture_measurements(stamps)
    valid = np.flatnonzero(np.all((snr > 12) & np.isfinite(snr), axis=0))
    # Keep the highest minimum S/N observation among positional matches.
    positions = cKDTree(sources[valid, 3:])
    available = np.ones(len(valid), dtype=bool)
    unique = []
    for index in np.argsort(-snr[:, valid].min(axis=0), kind="stable"):
        if available[index]:
            unique.append(valid[index])
            available[positions.query_ball_point(positions.data[index], 2.)] = False
    result = {"candidates": stamps.shape[1], "all_band_snr_over_12": len(valid),
              "unique_sources_with_all_band_photometry": len(unique)}
    if len(unique) < 3 or len(bands) < 2:
        return result
    colors = -2.5 * np.log10(flux[:-1, unique] / flux[1:, unique])
    result.update({
        "colors": [f"{first}-{second}" for first, second in zip(bands, bands[1:])],
        "color_percentiles_10_50_90": np.percentile(colors, [10, 50, 90], axis=1).T.tolist(),
        "color_correlation": np.corrcoef(colors).tolist(),
        "aperture_growth_median_at_1_to_6_pixels": np.median(norm[:, :, unique], axis=2).T.tolist(),
    })
    if bands == BANDS:
        result["color_transfer_from_g_minus_r"] = color_transfer(colors, sources[unique, 0])
    return result


def split_exposures(scene_by_run, runs):
    """Use the first exposure complete in the configured bands, holding out a repeat."""
    training = np.full_like(scene_by_run[runs[0]], np.nan)
    repeat = training.copy()
    for run in runs:
        exposure = scene_by_run[run]
        present = np.isfinite(exposure).all(axis=0)
        used = np.isfinite(training[0])
        training[:, present & ~used] = exposure[:, present & ~used]
        available = present & used & ~np.isfinite(repeat[0])
        repeat[:, available] = exposure[:, available]
    return training, repeat


def scene_statistics(config, scenes):
    training, validation = split_exposures(scenes, config["scene_runs"])
    east, north = grid(config)
    center_offsets = [object_offsets(config, obj) for obj in config["objects"]]
    object_distances = [np.hypot(east - x, north - y) for x, y in center_offsets]
    output = {
        "coverage": {str(run): np.isfinite(values).sum(axis=(1, 2)).tolist()
                     for run, values in scenes.items()},
        "repeat_pixels": int(np.isfinite(validation[0]).sum()),
        "objects": {},
    }
    for obj, offsets, radius in zip(config["objects"], center_offsets, object_distances):
        theta = np.arctan2(north - offsets[1], east - offsets[0])
        annuli = []
        for low, high in zip(np.linspace(0, obj["radius_arcsec"], 9)[:-1],
                             np.linspace(0, obj["radius_arcsec"], 9)[1:]):
            area = (radius >= low) & (radius < high)
            present = area & np.all(np.isfinite(training), axis=0)
            repeat = present & np.all(np.isfinite(validation), axis=0)
            if present.sum() < 20:
                continue
            sample = training[:, present]
            clipped = np.clip(sample, *np.percentile(sample, [5, 95], axis=1)[:, :, None])
            shape = np.column_stack([np.ones(present.sum())] + [
                function(order * theta[present])
                for order in (1, 2, 3, 4) for function in (np.cos, np.sin)
            ])
            coefficients = np.linalg.lstsq(shape, clipped.T, rcond=None)[0][1:].reshape(4, 2, -1)
            amplitudes = np.linalg.norm(coefficients, axis=1)
            phases = np.arctan2(coefficients[:, 1], coefficients[:, 0])
            annuli.append({
                "arcsec": [float(low), float(high)], "train_pixels": int(present.sum()),
                "independent_pixels": int(repeat.sum()),
                "median_nanomaggies": np.median(sample, axis=1).tolist(),
                "clipped_cross_band_correlation": np.corrcoef(clipped).tolist(),
                "harmonic_amplitude_m1_to_m4": amplitudes.tolist(),
                "harmonic_phase_m1_to_m4_radians": phases.tolist(),
                "independent_difference_mad": [robust_sigma(a) for a in
                                                (validation - training)[:, repeat]]
                                              if repeat.any() else None,
            })
        output["objects"][obj["name"]] = annuli
    return output


def survey(source, config, output):
    output.mkdir(parents=True, exist_ok=True)
    field_index = json.loads((source / "fields.json").read_text())
    if isinstance(field_index, dict):
        field_index = field_index["fields"]
    bands = config.get("bands", BANDS)
    if "r" not in bands or len(set(bands)) != len(bands) or set(bands) - set(BANDS):
        raise ValueError("Configure distinct SDSS bands including r")
    basis = sky_basis(*config["center_deg"])
    east, north = grid(config)
    tangent = np.stack((east / ARCSEC, north / ARCSEC, np.ones_like(east)), axis=-1)
    images = {}
    quality = {}
    summary = {}
    batches = []
    identifiers = []

    def read(path):
        data = bz2.decompress(path.read_bytes())
        return image(data).view(">f4"), frame_wcs(data)

    # Evenly spread controls among the fields on each run and away from the targets.
    selected = set()
    parallel_scale = np.cos(np.radians(config["center_deg"][1]))
    for run in sorted({row["run"] for row in field_index}):
        controls = sorted(
            (row["camcol"], row["field"])
            for row in field_index if row["run"] == run and
            np.hypot((row["ra"] - config["center_deg"][0]) * parallel_scale,
                     row["dec"] - config["center_deg"][1]) > 0.24
        )
        indices = np.unique(np.linspace(0, len(controls) - 1, min(8, len(controls)), dtype=int))
        selected.update((run, *controls[index]) for index in indices)

    with ThreadPoolExecutor(max_workers=5) as pool:
        for index, row in enumerate(field_index, 1):
            run, camera, field = (row[key] for key in ("run", "camcol", "field"))
            if run not in images:
                images[run] = np.full((len(bands), *east.shape), np.nan, dtype=np.float32)
                quality[run] = np.full(images[run].shape, -np.inf, dtype=np.float32)
            paths = [source / f"frame-{band}-{run:06d}-{camera}-{field:04d}.fits.bz2" for band in bands]
            frames = list(pool.map(read, paths))
            for band, (path, (pixels, wcs)) in enumerate(zip(paths, frames)):
                summary[path.name] = frame_statistics(pixels)
                corners = sky_to_pixel(tangent[np.ix_([0, -1], [0, -1])], basis, wcs)
                if np.any(corners.max(axis=(0, 1)) < 0) or np.any(
                    corners.min(axis=(0, 1)) >= np.asarray(pixels.shape[::-1]) - 1
                ):
                    continue
                xx, yy = np.moveaxis(sky_to_pixel(tangent, basis, wcs), -1, 0)
                height, width = pixels.shape
                edge = np.minimum.reduce([xx, yy, width-1-xx, height-1-yy])
                valid = (edge >= 0) & (edge > quality[run][band])
                if valid.any():
                    images[run][band][valid] = map_coordinates(
                        pixels, [yy[valid], xx[valid]], order=1, prefilter=False
                    )
                    quality[run][band][valid] = edge[valid]

            if (run, camera, field) in selected:
                r_pixels, r_wcs = frames[bands.index("r")]
                candidates = source_candidates(r_pixels)
                positions = pixel_to_sky(candidates, r_wcs, basis)
                directions = np.column_stack((positions / ARCSEC, np.ones(len(positions))))
                batches.append(np.stack([
                    source_stamps(pixels, sky_to_pixel(directions, basis, wcs))
                    for pixels, wcs in frames
                ]))
                identifiers.extend([(run, camera, field, *position) for position in positions])
            if index % 15 == 0 or index == len(field_index):
                print(f"Measured {index}/{len(field_index)} fields in {bands}", flush=True)

    stamps = (np.concatenate(batches, axis=1) if batches else
              np.empty((len(bands), 0, *STAMP_DISTANCE.shape), dtype=np.float32))
    sources = np.asarray(identifiers).reshape(-1, 5)
    np.savez_compressed(output / "samples.npz", stamps=stamps, sources=sources,
                        **{f"run_{run}": values for run, values in images.items()})
    result = {"bands": bands, "frame_count": len(summary), "frames": summary,
              "point_sources": measure_sources(stamps, sources, bands),
              "scene": scene_statistics(config, images)}
    result["band_summary"] = {}
    for band in bands:
        rows = [values for name, values in summary.items() if frame_key(name.removesuffix(".bz2"))[2] == band]
        result["band_summary"][band] = {key: np.median([row[key] for row in rows], axis=0).tolist()
                                        for key in rows[0]}
    (output / "statistics.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    survey(args.source, json.loads(args.config.read_text()), args.output)


if __name__ == "__main__":
    main()
