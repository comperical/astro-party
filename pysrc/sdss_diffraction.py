"""Measure detector-aligned diffraction around bright catalog stars."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from compress_sdss import frame_key, image
from sdss_star_map import project
from sdss_optical_spikes import MAX_G, beam, detector_axis
from sdss_scene_statistics import robust_sigma

RADIUS = 60
Y, X = np.mgrid[-RADIUS:RADIUS+1, -RADIUS:RADIUS+1]
RING_EDGES = np.array([8., 12., 18., 26., 38., 52.])


def survey(root, output):
    paths, catalogs = [], {}
    for target in ("m51", "m101"):
        sources = json.loads((root / "star-maps" / f"{target}-stars.json").read_text())["catalog"]
        sources = [source for source in sources if source[5] <= 18]
        astrometry = np.array([source[1:5] for source in sources])
        bright = np.array([source[5] <= MAX_G for source in sources])
        catalogs[target] = (sources, astrometry, bright)
        paths.extend((target, path) for path in sorted((root / target).glob("frame-*.fits.bz2")))

    def extract(job):
        target, path = job
        sources, astrometry, bright = catalogs[target]
        data = bz2.decompress(path.read_bytes())
        values = image(data).view(">f4")
        height, width = values.shape
        xy = project(data, astrometry)
        contained = (bright & (xy[:, 0] >= RADIUS + .5) & (xy[:, 0] < width - RADIUS - .5)
                     & (xy[:, 1] >= RADIUS + .5) & (xy[:, 1] < height - RADIUS - .5))
        if not contained.any():
            return []
        tree = cKDTree(xy)
        run, camera, band, field = frame_key(path.stem)
        result = []
        for index in np.flatnonzero(contained):
            px, py = xy[index]
            x, y = np.rint([px, py]).astype(int)
            stamp = values[y-RADIUS:y+RADIUS+1, x-RADIUS:x+RADIUS+1].astype(np.float32)
            if not np.isfinite(stamp).all():
                continue
            neighbors = [other for other in tree.query_ball_point(xy[index], 65) if other != index]
            distance = np.hypot(X + x - px, Y + y - py)
            if any(sources[i][5] < sources[index][5] + 1 and np.linalg.norm(xy[i]-xy[index]) < 37
                   for i in neighbors):
                continue
            keep = np.ones(stamp.shape, dtype=bool)
            for neighbor in xy[neighbors]:
                keep &= (X+x-neighbor[0])**2 + (Y+y-neighbor[1])**2 > 16
            sky = stamp[(distance >= 54) & keep]
            offset = np.median(sky)
            noise = max(.001, robust_sigma(sky))
            if (np.max(stamp[distance < 3]) - offset) < max(9., 20 * noise):
                continue
            result.append((stamp - offset, keep, [px-x, py-y, sources[index][5], noise],
                           [target, run, camera, band, str(field), sources[index][0]]))
        return result

    records = []
    with ThreadPoolExecutor(max_workers=5) as pool:
        for index, rows in enumerate(pool.map(extract, paths), 1):
            records.extend(rows)
            if index % 150 == 0 or index == len(paths):
                print(f"Scanned {index}/{len(paths)} frames · {len(records)} bright stamps", flush=True)
    stamps, masks, parameters, identifiers = zip(*records)
    np.savez_compressed(output, stamps=np.asarray(stamps), masks=np.asarray(masks),
                        parameters=np.asarray(parameters), identifiers=np.asarray(identifiers))


def ring_grids(parameters):
    cx, cy, magnitude, noise = parameters
    xx, yy = X-cx, Y-cy
    return np.hypot(xx, yy), np.arctan2(yy, xx), 10**(.4*(12-magnitude)), noise


def harmonic_screen(stamps, masks, parameters, identifiers, axes=None):
    moments = []
    orientations = np.zeros(len(stamps)) if axes is None else axes
    for image, usable, params, axis in zip(stamps, masks, parameters, orientations):
        radius, angle, flux_scale, _ = ring_grids(params)
        angle -= axis
        row = []
        for lower, upper in zip(RING_EDGES[:-1], RING_EDGES[1:]):
            select = usable & (radius >= lower) & (radius < upper)
            target = image[select].astype(float) / flux_scale
            # Limit unrelated sources and saturation trails; fit slope terms jointly.
            lo, hi = np.percentile(target, [2, 98])
            design = np.column_stack([np.ones(len(target)), radius[select]] + [
                func(order * angle[select]) for order in (2, 4, 8) for func in (np.cos, np.sin)
            ])
            result = np.linalg.lstsq(design, target.clip(lo, hi), rcond=None)[0]
            row.append(result[2:])
        moments.append(row)
    moments = np.array(moments)
    results = {}
    for name in sorted(set(identifiers[:, 1])):
        indices = identifiers[:, 1] == name
        value = np.median(moments[indices], axis=0)
        fourth = value[:, 2] + 1j * value[:, 3]
        results[name] = {"stamps": int(indices.sum()), "fourfold_angle_deg": np.degrees(np.angle(fourth)/4).tolist(),
                         "fourfold_amplitude": abs(fourth).tolist(),
                         "twofold_amplitude": np.hypot(value[:, 0], value[:, 1]).tolist()}
    return results


def frame_axes(root, identifiers):
    keys = [tuple(row[:5]) for row in identifiers]
    axes = {}
    for target, run, camera, band, field in set(keys):
        path = root / target / f"frame-{band}-{run}-{camera}-{int(field):04d}.fits.bz2"
        with bz2.open(path, "rb") as stream:
            axes[target, run, camera, band, field] = detector_axis(stream.read(28800))
    return np.array([axes[key] for key in keys])


def wing_measurements(stamp, mask, params, axis):
    radius, angle, scale, noise = ring_grids(params)
    strength = beam(radius, angle, axis)
    output = []
    for low, high in zip(RING_EDGES[:-1], RING_EDGES[1:]):
        selection = mask & (radius >= low) & (radius < high)
        position = radius[selection] - (low + high) / 2
        target = stamp[selection].astype(float) / scale
        axis_weight = strength[selection]
        # Estimate the circular background and radial slope off the four rays.
        off = axis_weight <= .12
        terms = np.column_stack((np.ones(len(target)), position))
        background = np.linalg.lstsq(terms[off], target[off], rcond=None)[0]
        for _ in range(3):
            residual = target - terms @ background
            use = off & (np.abs(residual) < max(3.5 * noise / scale, 3 * robust_sigma(residual[off])))
            if use.sum() > 10:
                background = np.linalg.lstsq(terms[use], target[use], rcond=None)[0]
        residual = target - terms @ background
        clipped = np.clip(residual, *np.percentile(residual, [1, 98.5]))
        amplitude = float((axis_weight @ clipped) / (axis_weight @ axis_weight))
        on = axis_weight > .45
        # Keep held-out native values and their normalized distances for scoring.
        output.append((float(background[0]), amplitude, axis_weight[on], residual[on]))
    return output


def fit_wings(rows, bands):
    fit = {}
    for band in sorted(set(bands)):
        params = np.asarray([[(row[0], row[1]) for row in sample]
                             for sample, label in zip(rows, bands) if label == band])
        if len(params) >= 10:
            medians = np.maximum(np.median(params, axis=0), 0)
            fit[band] = {"halo": medians[:, 0].tolist(), "spike": medians[:, 1].tolist()}
    return fit


def validate_wings(stamps, masks, parameters, identifiers, axes):
    rows = [wing_measurements(stamp, mask, params, axis)
            for stamp, mask, params, axis in zip(stamps, masks, parameters, axes)]
    results = {}
    for run in sorted(set(identifiers[:, 1])):
        train = np.flatnonzero(identifiers[:, 1] != run)
        scores = np.array([[0., 0., 0.]] * (len(RING_EDGES) - 1))
        fit = fit_wings([rows[i] for i in train], identifiers[train, 3])
        for i in np.flatnonzero(identifiers[:, 1] == run):
            band = identifiers[i, 3]
            if band not in fit:
                continue
            for ring, (_, _, strength, residual) in enumerate(rows[i]):
                scale = 10**(.4*(12 - parameters[i, 2]))
                predicted = strength * fit[band]["spike"][ring]
                scores[ring] += [np.abs(residual).sum()*scale,
                                 np.abs(residual-predicted).sum()*scale, len(residual)]
        results[run] = {"ray_pixels": scores[:, 2].astype(int).tolist(),
                        "mae_reduction": (1 - scores[:, 1] / scores[:, 0]).tolist()}
    return fit_wings(rows, identifiers[:, 3]), results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    opts = parser.parse_args()
    opts.output.mkdir(parents=True, exist_ok=True)
    dataset = opts.output / "diffraction-stamps.npz"
    if not dataset.exists():
        survey(opts.source, dataset)
    with np.load(dataset) as saved:
        inputs = tuple(saved[key] for key in ("stamps", "masks", "parameters", "identifiers"))
    results = harmonic_screen(*inputs)
    (opts.output / "harmonics.json").write_text(json.dumps(results, indent=2) + "\n")
    axis_file = opts.output / "diffraction-axes.npy"
    if axis_file.exists() and axis_file.stat().st_mtime >= dataset.stat().st_mtime:
        axes = np.load(axis_file)
    else:
        axes = frame_axes(opts.source, inputs[3])
        np.save(axis_file, axes)
    bands, holdout = validate_wings(*inputs, axes)
    aligned = harmonic_screen(*inputs, axes)
    model = {"bands": bands, "held_out_runs": holdout, "stamps": len(inputs[0]),
             "aligned_harmonics": aligned}
    (opts.output / "diffraction-model.json").write_text(json.dumps(model, indent=2, allow_nan=False) + "\n")
    print(json.dumps(model, indent=2))


if __name__ == "__main__":
    main()
