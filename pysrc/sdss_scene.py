"""Fit and render configurable galaxy and point-source components in SDSS images."""

import argparse
import bz2
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from m101_mosaic import frame_wcs, sky_basis
from sdss_scene_statistics import (
    BANDS, STAMP_DISTANCE, STAMP_X, STAMP_Y, grid, object_offsets,
    pixel_to_sky, robust_sigma, split_exposures,
)

NATIVE_PIXEL_ARCSEC = 0.396


def elliptical_coordinates(east, north, center, axis_ratio, angle_deg):
    x, y = east - center[0], north - center[1]
    cosine, sine = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    u = x * cosine + y * sine
    v = (-x * sine + y * cosine) / axis_ratio
    return np.hypot(u, v), np.arctan2(v, u)


def point_profile(radius_squared, width, beta):
    """Unit-peak radial PSF parameterized by full width at half maximum."""
    scaled = 4 * radius_squared / width**2
    if beta is None:
        return np.exp(-np.log(2) * scaled)
    return (1 + np.expm1(np.log(2) / beta) * scaled) ** -beta


def scene_terms(components, east, north):
    """Yield small basis stacks. The same terms serve the fit and the renderer."""
    for component in components:
        kind = component["kind"]
        if kind == "sky":
            yield np.stack((np.ones_like(east), east / 400, north / 400))
        elif kind == "galaxy":
            radius, theta = elliptical_coordinates(
                east, north, component["center_arcsec"], component["axis_ratio"],
                component["angle_deg"],
            )
            knots = np.asarray(component["radial_knots_arcsec"])
            spacing = knots[1] - knots[0]
            terms = [np.maximum(1 - np.abs(radius - knot) / spacing, 0)
                     for knot in knots[:-1]]
            for order in component["harmonics"]:
                # Taper modes at the center and edge. Coefficients may vary with radius.
                for knot in knots[2:-1:2]:
                    envelope = np.maximum(1 - np.abs(radius - knot) / (2 * spacing), 0)
                    terms.extend((envelope * np.cos(order * theta),
                                  envelope * np.sin(order * theta)))
            yield np.stack(terms)
        elif kind == "point":
            # Point-source geometry also depends on the band's instrumental PSF.
            yield None
        else:
            raise ValueError(f"Unknown scene component {kind!r}")


def render(model, east, north, band, *, include_sky=True):
    """Evaluate model intensities per native pixel at tangent-plane arcseconds."""
    east, north = np.broadcast_arrays(east, north)
    brightness = np.zeros(east.shape, dtype=np.float64)
    for component, terms in zip(model["components"], scene_terms(model["components"], east, north)):
        if component["kind"] == "point":
            params = component["bands"].get(band)
            if params is not None:
                x, y = np.asarray(component["center_arcsec"]) + params["offset_arcsec"]
                radius_sq = (east - x)**2 + (north - y)**2
                brightness += params["peak"] * point_profile(
                    radius_sq, params["fwhm_arcsec"], params["beta"]
                )
        elif include_sky or component["kind"] != "sky":
            brightness += np.tensordot(component["coefficients"][band], terms, axes=1)
    return brightness


def render_native(model, data, shape, band, *, include_sky=True):
    """Project a model to a native SDSS FITS frame in bounded row batches."""
    wcs = frame_wcs(data)
    basis = sky_basis(*model["center_deg"])
    result = np.empty(shape, dtype=np.float32)
    for start in range(0, shape[0], 48):
        stop = min(start + 48, shape[0])
        y, x = np.mgrid[start:stop, :shape[1]]
        offsets = pixel_to_sky(np.column_stack((x.ravel(), y.ravel())), wcs, basis)
        result[start:stop] = render(model, *offsets.T, band,
                                    include_sky=include_sky).reshape(x.shape)
    return result


def robust_coefficients(design, target, penalty):
    weights = np.ones(len(target))
    for _ in range(5):
        weighted = design.T * weights
        coefficient = np.linalg.solve(weighted @ design + np.diag(penalty), weighted @ target)
        residual = target - design @ coefficient
        limit = max(1.8 * robust_sigma(residual), 1e-8)
        weights = np.minimum(1, limit / np.maximum(np.abs(residual), 1e-8))
    return coefficient


def fit_extended(components, east, north, observation, mask, bands):
    components = [dict(component, coefficients={}) for component in components]
    terms = list(scene_terms(components, east[mask], north[mask]))
    design = np.concatenate(terms).T
    penalty = np.concatenate([
        np.r_[np.full(len(component["radial_knots_arcsec"]) - 1, 0.4),
              np.full(len(stack) - len(component["radial_knots_arcsec"]) + 1, 8.)]
        if component["kind"] == "galaxy" else np.full(len(stack), 0.01)
        for component, stack in zip(components, terms)
    ])
    split = np.cumsum([len(stack) for stack in terms[:-1]])
    for band, observed in zip(bands, observation):
        values = observed[mask]
        coefficients = robust_coefficients(design, values, penalty)
        for component, weights in zip(components, np.split(coefficients, split)):
            component["coefficients"][band] = weights.tolist()
    return components


def initial_components(config):
    components = [{"kind": "sky", "name": "Local background"}]
    for obj in config["objects"]:
        components.append({
            "kind": "galaxy", "name": obj["name"],
            "center_arcsec": object_offsets(config, obj).tolist(),
            "axis_ratio": 1., "angle_deg": 0.,
            "radial_knots_arcsec": np.linspace(0, obj["radius_arcsec"], 15).tolist(),
            "harmonics": [],
        })
    return components


def select_geometry(components, east, north, observation, training):
    # Coordinate search over each object using only training r pixels.
    sample = np.zeros_like(training)
    sample[::2, ::2] = training[::2, ::2]
    for index in range(1, len(components)):
        component = components[index]
        x, y = component["center_arcsec"]
        radius = np.hypot(east - x, north - y)
        score = sample & (radius < 0.75 * component["radial_knots_arcsec"][-1])
        observed = observation[0]
        best_error = np.inf
        best = component
        for ratio in (1., .9, .75, .6):
            for angle in ((0.,) if ratio == 1 else range(0, 180, 30)):
                candidate = dict(component, axis_ratio=ratio, angle_deg=angle)
                trial = [*components[:index], candidate, *components[index + 1:]]
                fitted = fit_extended(trial, east, north, observation, sample, "r")
                predicted = render({"components": fitted}, east[score], north[score], "r")
                error = np.median(np.abs(observed[score] - predicted))
                if error < best_error:
                    best_error, best = error, candidate
        components[index] = best
    return components


def galaxy_metrics(model, east, north, observation, mask):
    results = {}
    for galaxy in (obj for obj in model["components"] if obj["kind"] == "galaxy"):
        x, y = galaxy["center_arcsec"]
        radius = np.hypot(east - x, north - y)
        # Report independent inner and outer zones so the bright cores do not dominate.
        outer = galaxy["radial_knots_arcsec"][-1]
        for zone, region in (("inner", radius < outer / 3),
                             ("outer", (radius >= outer / 3) & (radius < outer))):
            use = mask & region
            if not use.any():
                continue
            errors = {}
            for band, observed in zip(model["bands"], observation):
                residual = observed[use] - render(model, east[use], north[use], band)
                errors[band] = {
                    "mae": float(np.mean(np.abs(residual))),
                    "median_absolute_error": float(np.median(np.abs(residual))),
                    "mad_sigma": robust_sigma(residual),
                    "bias": float(np.median(residual)),
                }
            results[f"{galaxy['name']} {zone}"] = {"pixels": int(use.sum()), "bands": errors}
    return results


def paired_block_errors(baseline, model, east, north, observed, mask):
    """Bootstrap the paired r-band MAE change over twelve-grid-pixel sky blocks."""
    y, x = np.indices(east.shape)
    blocks = (y // 12) * ((east.shape[1] + 11) // 12) + x // 12
    rng = np.random.default_rng(731)
    result = {}
    for obj in (component for component in model["components"] if component["kind"] == "galaxy"):
        cx, cy = obj["center_arcsec"]
        radius = np.hypot(east - cx, north - cy)
        outer = obj["radial_knots_arcsec"][-1]
        for zone, area in (("inner", radius < outer / 3),
                           ("outer", (radius >= outer / 3) & (radius < outer))):
            use = mask & area
            if not use.any():
                continue
            _, indices, counts = np.unique(blocks[use], return_inverse=True, return_counts=True)
            base = np.abs(observed[use] - render(baseline, east[use], north[use], "r"))
            improved = np.abs(observed[use] - render(model, east[use], north[use], "r"))
            sums = np.bincount(indices, weights=improved - base)
            draws = rng.integers(len(counts), size=(1000, len(counts)))
            changes = sums[draws].sum(axis=1) / counts[draws].sum(axis=1)
            result[f"{obj['name']} {zone}"] = {
                "blocks": len(counts), "model_minus_circular_mae": float(np.mean(improved - base)),
                "block_bootstrap_percentile_95": np.percentile(changes, [2.5, 97.5]).tolist(),
            }
    return result


def fit_point(stamp, train, family):
    sky = stamp[STAMP_DISTANCE >= 8]
    noise = max(robust_sigma(sky), 1e-6)
    background = np.median(sky)
    peak = stamp[10, 10] - background

    def residual(p):
        level, amplitude, x, y, width, *tail = p
        beta = tail[0] if tail else None
        radius_sq = (STAMP_X[train] - x)**2 + (STAMP_Y[train] - y)**2
        return (level + amplitude * point_profile(radius_sq, width, beta) - stamp[train]) / noise

    tail = [3.] if family == "moffat" else []
    result = least_squares(residual, [background, max(peak, noise), 0., 0., 3., *tail], bounds=(
        [-np.inf, 0., -2., -2., 1., *([1.2] if tail else [])],
        [np.inf, np.inf, 2., 2., 10., *([20.] if tail else [])],
    ), loss="soft_l1", f_scale=2., max_nfev=80)
    level, amplitude, x, y, width, *tail = result.x
    params = {"offset_arcsec": [x * NATIVE_PIXEL_ARCSEC, y * NATIVE_PIXEL_ARCSEC],
              "fwhm_arcsec": width * NATIVE_PIXEL_ARCSEC, "peak": amplitude,
              "beta": tail[0] if tail else None}
    return float(level), params


def point_experiment(stamps, sources, bands):
    noise = np.median(np.abs(stamps[:, :, STAMP_DISTANCE >= 8]
                              - np.median(stamps[:, :, STAMP_DISTANCE >= 8], axis=2, keepdims=True)),
                      axis=2) * 1.4826
    signal = stamps[:, :, 10, 10] - np.median(stamps[:, :, STAMP_DISTANCE >= 8], axis=2)
    valid = np.where(np.all(signal > 5 * noise, axis=0))[0]
    # Each run gets five-band examples across the available brightness distribution.
    selected = []
    for run in np.unique(sources[:, 0]):
        indices = valid[sources[valid, 0] == run]
        indices = indices[np.argsort(signal[bands.index("r"), indices])]
        if len(indices):
            selected.extend(indices[np.linspace(0, len(indices) - 1, min(24, len(indices)), dtype=int)])
    core = STAMP_DISTANCE <= 8
    train = (STAMP_X + 2 * STAMP_Y) % 4 != 1
    # Predict disjoint detector pixels, including pixels at different subpixel phases.
    test = core & ~train
    if not selected:
        return {"sources": 0, "metrics": {}, "examples": []}
    scores = {family: {band: [] for band in bands} for family in ("gaussian", "moffat")}
    examples = []
    for index in selected:
        models = {family: {"kind": "point", "name": "Unresolved source",
                           "center_arcsec": [0., 0.], "bands": {}}
                  for family in scores}
        for band_index, band in enumerate(bands):
            stamp = stamps[band_index, index]
            for family, component in models.items():
                level, params = fit_point(stamp, train, family)
                component["bands"][band] = params
                predicted = level + render({"components": [component]},
                                           STAMP_X[test] * NATIVE_PIXEL_ARCSEC,
                                           STAMP_Y[test] * NATIVE_PIXEL_ARCSEC, band)
                mae = np.mean(np.abs(predicted - stamp[test])) / max(noise[band_index, index], 1e-6)
                scores[family][band].append([mae, params["fwhm_arcsec"], params["beta"] or 0.])
        examples.append({"source_field": sources[index, :3].astype(int).tolist(),
                         "detection_scene_arcsec": sources[index, 3:].tolist(),
                         "detector_centered_components": models})
    output = {}
    for family, band_scores in scores.items():
        output[family] = {}
        for band, values in band_scores.items():
            mae, width, beta = np.asarray(values).T
            output[family][band] = {"median_mae_over_sky_sigma": float(np.median(mae)),
                                    "mae_quartiles": np.percentile(mae, [25, 75]).tolist(),
                                    "median_fwhm_arcsec": float(np.median(width)),
                                    "median_beta": float(np.median(beta)) if family == "moffat" else None}
    preferred = {band: min(output, key=lambda family: output[family][band]["median_mae_over_sky_sigma"])
                 for band in bands}
    for example in examples:
        alternatives = example.pop("detector_centered_components")
        component = dict(alternatives["moffat"], bands={
            band: alternatives[family]["bands"][band] for band, family in preferred.items()
        })
        example["model"] = {"version": 1, "bands": bands, "components": [component]}
    return {"sources": len(selected), "metrics": output, "preferred_by_band": preferred,
            "examples": examples}


def fit(config, samples, output):
    bands = config.get("bands", BANDS)
    observations = {int(key[4:]): samples[key] for key in samples.files if key.startswith("run_")}
    observation, repeat = split_exposures(observations, config["scene_runs"])
    east, north = grid(config)
    y, x = np.indices(east.shape)
    # Twelve-grid-pixel blocks, interleaved across the scene with a one-pixel training buffer.
    fold = (x // 12 + 2 * (y // 12)) % 5
    margin = (x % 12 > 0) & (x % 12 < 11) & (y % 12 > 0) & (y % 12 < 11)
    covered = np.isfinite(observation).all(axis=0)
    training = covered & margin & (fold > 1)
    tuning = covered & (fold == 1)
    testing = covered & (fold == 0)
    r = bands.index("r")
    geometry = select_geometry(initial_components(config), east, north, observation[r:r + 1], training)
    models = {}
    variants = {"circular": [[]] * (len(geometry) - 1),
                "elliptical": [[]] * (len(geometry) - 1),
                "m2": [[2]] * (len(geometry) - 1),
                "m1_m2": [[1, 2]] * (len(geometry) - 1),
                "m1_to_m4": [[1, 2, 3, 4]] * (len(geometry) - 1)}
    for name, harmonics in variants.items():
        components = [geometry[0]]
        for galaxy, orders in zip(geometry[1:], harmonics):
            component = dict(galaxy, harmonics=orders)
            if name == "circular":
                component.update(axis_ratio=1., angle_deg=0.)
            components.append(component)
        models[name] = {"version": 1, "center_deg": config["center_deg"], "bands": bands,
                        "components": fit_extended(components, east, north, observation, training, bands)}
        print(f"Fit {name}", flush=True)
    def score_model(model):
        rows = galaxy_metrics(model, east, north, observation, tuning)
        return float(np.mean([
            values["median_absolute_error"] for row in rows.values()
            for values in row["bands"].values()
        ]))

    tuning_scores = {name: score_model(model) for name, model in models.items()}
    selected = min(tuning_scores, key=tuning_scores.get)
    configured = models[selected]
    configured_score = tuning_scores[selected]
    for index in range(1, len(geometry)):
        for name in variants:
            options = [*configured["components"]]
            options[index] = models[name]["components"][index]
            candidate = dict(configured, components=fit_extended(
                options, east, north, observation, training, bands
            ))
            score = score_model(candidate)
            if score < configured_score - 1e-6:
                configured, configured_score = candidate, score
    models["per_object"] = configured
    tuning_scores["per_object"] = configured_score
    selected = min(tuning_scores, key=tuning_scores.get)
    print(f"Selected {selected}; fitting native point-source PSFs", flush=True)
    point = point_experiment(samples["stamps"], samples["sources"], bands)
    tests = {name: galaxy_metrics(model, east, north, observation, testing)
             for name, model in models.items()}
    repeat_mask = np.isfinite(repeat).all(axis=0)
    repeat_tests = {name: galaxy_metrics(model, east, north, repeat, repeat_mask)
                    for name, model in models.items()}
    result = {"selected": selected, "tuning_score": tuning_scores,
              "pixels": {"training": int(training.sum()), "tuning": int(tuning.sum()),
                         "test": int(testing.sum()), "independent_run": int(repeat_mask.sum())},
              "test": tests, "independent_run": repeat_tests,
              "point_sources": {key: val for key, val in point.items() if key != "examples"}}
    result["paired_r_mae_vs_circular"] = {
        name: paired_block_errors(models["circular"], models[selected], east, north, values[r], mask)
        for name, (values, mask) in {
            "test": (observation, testing), "independent_run": (repeat, repeat_mask),
        }.items()
    }
    for name, data in (("model.json", models[selected]), ("model-evaluation.json", result),
                       ("point-source-models.json", point["examples"])):
        (output / name).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    fit_parser = commands.add_parser("fit")
    fit_parser.add_argument("--config", type=Path, required=True)
    fit_parser.add_argument("--samples", type=Path, required=True)
    fit_parser.add_argument("--output", type=Path, required=True)
    predict = commands.add_parser("predict")
    predict.add_argument("--model", type=Path, required=True)
    predict.add_argument("--frame", type=Path, required=True)
    predict.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "fit":
        args.output.mkdir(parents=True, exist_ok=True)
        with np.load(args.samples) as samples:
            fit(json.loads(args.config.read_text()), samples, args.output)
    else:
        from compress_sdss import image
        from m101_mosaic import header_values

        model = json.loads(args.model.read_text())
        data = bz2.decompress(args.frame.read_bytes())
        prediction = render_native(model, data, image(data).shape, header_values(data)["FILTER"])
        np.save(args.output, prediction)


if __name__ == "__main__":
    main()
