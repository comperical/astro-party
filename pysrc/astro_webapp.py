"""Serve the Astro Lab statistical explorer and research workspace."""

import argparse
import base64
import bz2
from io import BytesIO
from itertools import zip_longest
import json
import os
from pathlib import Path, PurePosixPath
import re
import struct
from zipfile import ZipFile
import zlib

from flask import Flask, abort, jsonify, redirect, request, send_file, send_from_directory, url_for
import numpy as np

from compress_sdss import OVERLAP_ROWS, image, image_layout
from sdss_archive_collection import (
    CONDITIONED_PARTS, CONDITIONED_REPORT, EXTENDED_REPORT, PARTS, REPACKED_PARTS, REPACKED_REPORT, REPORT,
    PARTITIONED_PARTS, PARTITIONED_REPORT, PARTITION_STUDY, PYRAMID_PARTS, PYRAMID_REPORT,
    RESIDUAL_STUDY, STRIPE82, STRIPE82_ARCHIVE, STRIPE82_BASELINE, describe_entry, detector_streams, selected_archive,
)
from sdss_archive_side_streams import COLLECTION as SIDE_COLLECTION, REPORT as SIDE_REPORT
from sdss_archive_weights import COLLECTION as SHARED_COLLECTION, REPORT as SHARED_REPORT, restore_entry, shared_weights
from sdss_detector_body import body_diagnostics
from sdss_detector_codec import STRUCTURED_VERSION
from sdss_detector_model import calibration, infer_counts, predict_words
from sdss_detector_structure import DEPENDENT_METADATA, REFERENCED_TEMPLATE, metadata_mode

WEBAPP = Path(__file__).resolve().parents[1] / "webapp"
DEFAULT_RAW = Path("/opt/rawdata/astro")
DEFAULT_PORT = 8005
FRAME = re.compile(r"frame-([ugriz])-(\d+)-(\d)-(\d+)\.fits(?:\.bz2)?$")
FORMATS = {
    ".fits.bz2": "FITS image", ".fit.bz2": "FITS image", ".fits.gz": "FITS image",
    ".fit.gz": "FITS image", ".fits": "FITS image", ".fit": "FITS data",
    ".npy": "NumPy array", ".npz": "NumPy bundle", ".csv": "Table", ".json": "Analysis",
    ".zip": "Archive", ".bin": "Binary data", ".png": "Image", ".jpg": "Image",
    ".jpeg": "Image", ".fz": "FITS image", ".fts": "FITS image",
}
DATASETS = {
    ".": ("SDSS reference scan", "Run 3712 · five-band calibration data"),
    "m51": ("M51 & NGC 5195", "Whirlpool galaxy · four SDSS runs"),
    "m101": ("M101", "Pinwheel galaxy · frames and mosaics"),
    "stripe82-m2": ("Stripe 82 · M2", "Repeat exposures · 25 SDSS runs in five filters"),
    "stripe82-archive": ("Stripe 82 archive", "Detector archives and expanded collection measurements"),
    "shared-model-study": ("Shared detector model", "Combined archive and byte budget"),
    "side-stream-study": ("Calibration and probability tables", "Combined archive with grouped residual tables and sky grid layouts"),
    "m51-detector": ("Detector compression", "Archives and statistical validation"),
    "archive-study": ("SDSS archive study", "Full observation archive and detector experiments"),
    "residual-study": ("FITS template and count alphabet study", "Matched estimates, verified archives, and detector experiments"),
    "noise-study": ("Detector noise study", "Residual distributions, verified context archive, and held-out measurements"),
    "pyramid-study": ("Bright structure study", "Coarse-to-fine archive and full detector codelength attribution"),
    "partition-study": ("Faint residual contexts", "Statistical screens and detector archive"),
    "m51-scene": ("M51 scene products", "Galaxy models and point-source analysis"),
    "m101-scene": ("M101 scene products", "Transfer fit and evaluation"),
    "star-maps": ("Gaia star maps", "Epoch positions, point-source photometry, and validation"),
    "extended-sources": ("SDSS extended sources", "Photometry and shapes for resolved detections"),
    "diffraction": ("SDSS diffraction", "Bright-star spike and halo measurements"),
}
REPRESENTATIONS = {"flux": "Calibrated values", "counts": "Detector counts",
                   "residual": "Calibration residual"}
MOSAIC_BAND = re.compile(r"-([ugriz])\.fits$")
MAX_SAMPLE_FRAMES = 24
CORRELATION_LAGS = (1, 2, 4, 8)
PALETTES = {
    "difference": [[247, 160, 106], [128, 67, 65], [11, 15, 27], [43, 119, 126], [108, 229, 194]],
    "indigo": [[6, 9, 22], [33, 46, 99], [70, 110, 202], [147, 195, 255], [251, 245, 255]],
    "heat": [[8, 7, 18], [71, 31, 101], [169, 59, 116], [244, 132, 98], [255, 241, 181]],
    "gray": [[5, 7, 13], [65, 65, 74], [136, 136, 147], [194, 194, 205], [254, 254, 255]],
}


def file_format(name):
    return next((suffix for suffix in FORMATS if name.lower().endswith(suffix)), None)


def inspect_file(root, path):
    relative = path.relative_to(root)
    if any(part.startswith(".") for part in relative.parts) or path.is_symlink():
        return None
    suffix = file_format(path.name)
    if suffix is None:
        return None
    dataset = relative.parts[0] if len(relative.parts) > 1 else "."
    match = FRAME.fullmatch(path.name)
    band = match[1] if match else None
    if not band and (mosaic := MOSAIC_BAND.search(path.name)):
        band = mosaic[1]
    provenance = ("observation" if match else "scene"
                  if (dataset in {"m51-scene", "m101-scene"} or "stellar-samples" in relative.parts
                      or (dataset in {"star-maps", "extended-sources"} and suffix == ".json"))
                  else "derived" if "mosaics" in relative.parts else "support")
    return {
        "id": relative.as_posix(), "name": path.name, "dataset": dataset, "kind": FORMATS[suffix],
        "bytes": path.stat().st_size, "band": band, "run": int(match[2]) if match else None,
        "camera": int(match[3]) if match else None, "field": int(match[4]) if match else None,
        "sampleable": FORMATS[suffix] in ("FITS image", "FITS data", "NumPy array", "NumPy bundle"),
        "calibration": bool(match), "provenance": provenance,
    }


def inventory(root):
    entries = []
    for directory, subdirectories, filenames in os.walk(root):
        subdirectories[:] = [name for name in subdirectories if not name.startswith(".")]
        for filename in filenames:
            path = Path(directory) / filename
            try:
                entry = inspect_file(root, path) if path.is_file() else None
            except OSError:
                continue
            if entry:
                entries.append(entry)
    entries.sort(key=lambda row: (row["dataset"], row["name"], row["id"]))
    datasets = {}
    for entry in entries:
        key = entry["dataset"]
        label, description = DATASETS.get(key, (key, "Raw data and analysis products"))
        group = datasets.setdefault(key, {
            "id": key, "label": label, "description": description, "files": 0, "samples": 0,
            "bytes": 0, "bands": set(),
        })
        group["files"] += 1
        group["bytes"] += entry["bytes"]
        if entry["sampleable"]:
            group["samples"] += 1
        if entry["band"]:
            group["bands"].add(entry["band"])
    for group in datasets.values():
        group["bands"] = sorted(group["bands"], key="ugriz".index)
    return entries, list(datasets.values())


def resolve_file(root, identifier):
    if not isinstance(identifier, str) or not identifier:
        raise ValueError("Choose a data file.")
    relative = PurePosixPath(identifier)
    if relative.is_absolute() or any(part.startswith(".") for part in relative.parts):
        raise ValueError("Unknown data file.")
    path = root.joinpath(*relative.parts)
    if not path.resolve().is_relative_to(root) or not path.is_file() or not inspect_file(root, path):
        raise ValueError("Unknown data file.")
    return path


def numeric_image(array):
    return (isinstance(array, np.ndarray) and array.ndim == 2 and array.size
            and array.dtype.kind in "buif")


def load_plane(path, plane=None, representation="flux"):
    """Read one numeric raster and its available image planes."""
    from astropy.io import fits

    if path.suffix in (".npy", ".npz"):
        if representation != "flux":
            raise ValueError("Detector calibration requires a calibrated SDSS FITS frame.")
        if path.suffix == ".npy":
            array = np.load(path, mmap_mode="r", allow_pickle=False)
            choices = [{"id": "array", "label": "Stored array"}] if numeric_image(array) else []
            chosen = plane if plane is not None else "array"
        else:
            with np.load(path, allow_pickle=False) as bundle:
                choices = []
                selected = None
                for name in bundle.files:
                    array = bundle[name]
                    if numeric_image(array):
                        choices.append({"id": name, "label": name})
                    elif (array.ndim == 3 and array.dtype.kind in "buif"
                          and 0 < array.shape[0] <= 24):
                        choices.extend({"id": f"{name}:{index}", "label": f"{name} [{index}]"}
                                       for index in range(array.shape[0]))
                chosen = plane if plane is not None else (choices[0]["id"] if choices else None)
                if chosen in {item["id"] for item in choices}:
                    name, colon, index = chosen.rpartition(":")
                    if colon and name in bundle.files and index.isdecimal():
                        selected = bundle[name][int(index)]
                    else:
                        selected = bundle[chosen]
                array = selected
        if not choices or chosen not in {item["id"] for item in choices} or not numeric_image(array):
            raise ValueError("Choose a two-dimensional numeric array.")
        return array, "stored value", choices, chosen, {}

    uncompressed = bz2.decompress(path.read_bytes()) if path.suffix == ".bz2" else None
    source = BytesIO(uncompressed) if uncompressed is not None else path
    with fits.open(source, memmap=False, lazy_load_hdus=False) as hdus:
        choices = [{"id": str(index), "label": f"HDU {index} · {hdu.name or 'IMAGE'}"}
                   for index, hdu in enumerate(hdus)
                   if hdu.is_image and hdu.header.get("NAXIS") == 2]
        chosen = str(plane) if plane is not None else (choices[0]["id"] if choices else None)
        if chosen not in {item["id"] for item in choices}:
            raise ValueError("This FITS file has no selected two-dimensional image HDU.")
        hdu = hdus[int(chosen)]
        values = hdu.data
        header = {key: hdu.header[key] for key in
                  ("BUNIT", "FILTER", "RUN", "CAMCOL", "FIELD", "DATE-OBS", "EXPTIME", "CRVAL1", "CRVAL2")
                  if key in hdu.header}
        unit = str(header.get("BUNIT") or ("nanomaggies / pixel" if FRAME.fullmatch(path.name) else "FITS value"))
    if representation == "flux":
        return values, unit, choices, chosen, header
    if chosen != "0" or not FRAME.fullmatch(path.name):
        raise ValueError("Detector calibration requires the primary SDSS frame.")
    data = uncompressed if uncompressed is not None else path.read_bytes()
    start, _, _ = image_layout(data)
    words = np.asarray(values, dtype=">f4").view(">u4")
    scale, sky = calibration(data[:start] + data[start + words.nbytes:], words.shape)
    counts = infer_counts(words, scale, sky)
    if representation == "counts":
        return counts, "detector counts", choices, chosen, header
    predicted = predict_words(counts, scale, sky).view(">f4")
    return values.astype(np.float64) - predicted, unit, choices, chosen, header


def crop_bounds(shape, roi):
    height, width = shape
    if roi is None:
        return 0, 0, width, height
    if not isinstance(roi, list) or len(roi) != 4 or any(type(value) is not int for value in roi):
        raise ValueError("Region needs four integer coordinates.")
    x0, y0, x1, y1 = roi
    x0, y0, x1, y1 = max(0, x0), max(0, y0), min(width, x1), min(height, y1)
    if x0 >= x1 or y0 >= y1:
        raise ValueError("Selected region does not intersect this image.")
    return x0, y0, x1, y1


def png_uri(rgb):
    height, width, _ = rgb.shape

    def chunk(name, payload):
        return (struct.pack(">I", len(payload)) + name + payload
                + struct.pack(">I", zlib.crc32(name + payload)))

    data = (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
            + chunk(b"IDAT", zlib.compress(b"".join(b"\0" + row.tobytes() for row in rgb), 3))
            + chunk(b"IEND", b""))
    return "data:image/png;base64," + base64.b64encode(data).decode()


def preview(values, stretch, palette, reference=None, *, limits=None):
    height, width = values.shape
    step = max(1, (max(height, width) + 919) // 920)
    sampled = values[::step, ::step].astype(float)
    valid = np.isfinite(sampled)
    if limits is None:
        display_sample = sampled if reference is None else reference[::step, ::step].astype(float)
        finite = display_sample[np.isfinite(display_sample)]
        limits = np.percentile(finite, [4, 99.7]) if finite.size else (0., 1.)
    lo, hi = limits
    scaled = np.divide(sampled - lo, max(float(hi - lo), 1e-15))
    scaled = np.where(valid, np.clip(scaled, 0, 1), 0.)
    if stretch == "asinh":
        scaled = np.arcsinh(12 * scaled) / np.arcsinh(12)
    elif stretch == "sqrt":
        scaled = np.sqrt(scaled)
    rgb = np.stack([np.interp(scaled, np.linspace(0, 1, 5), channel)
                    for channel in np.asarray(PALETTES[palette]).T], axis=-1).astype(np.uint8)
    if palette == "difference":
        rgb[~valid] = (8, 11, 21)
    return png_uri(rgb), [float(lo), float(hi)]


def choose_positions(shape, count, method, rng):
    height, width = shape
    count = min(height * width, count)
    if method == "random":
        return np.divmod(rng.choice(height * width, size=count, replace=False), width)
    # Fractional steps give even coverage, including non-square detector regions.
    rows = int(np.clip(np.sqrt(count * height / width), 1, min(height, count)))
    cols = min(width, max(1, count // rows))
    rows = min(height, count // cols)
    y, x = np.meshgrid((np.arange(rows) + .5) * height / rows,
                       (np.arange(cols) + .5) * width / cols, indexing="ij")
    return y.ravel().astype(int), x.ravel().astype(int)


def sample_metrics(values):
    if not len(values):
        return None
    q = np.percentile(values, [1, 5, 25, 50, 75, 95, 99])
    median = q[3]
    return {
        "count": len(values), "mean": float(np.mean(values)),
        "std": float(np.std(values)), "median": float(median),
        "mad": float(np.median(np.abs(values - median))),
        "min": float(np.min(values)), "max": float(np.max(values)),
        "percentiles": dict(zip(("p01", "p05", "p25", "p50", "p75", "p95", "p99"), q.tolist())),
        "zero_fraction": float(np.mean(values == 0)),
    }


def lag_measurements(raster, y, x, sampled, totals):
    for lag in CORRELATION_LAGS:
        for axis, direction in enumerate(("x", "y")):
            yy, xx = y + (lag if axis else 0), x + (lag if not axis else 0)
            keep = np.isfinite(sampled) & (yy < raster.shape[0]) & (xx < raster.shape[1])
            a, b = sampled[keep], raster[yy[keep], xx[keep]].astype(float)
            finite = np.isfinite(b)
            a, b = a[finite], b[finite]
            if len(a):
                difference = a - b
                a, b = a - a.mean(), b - b.mean()
                totals[lag, direction] += [len(a), a @ a, b @ b, a @ b, difference @ difference]


def correlations(totals):
    result = []
    for (lag, axis), (n, xx, yy, xy, squared_difference) in totals.items():
        var = xx * yy
        r = float(np.clip(xy / np.sqrt(var), -1, 1)) if var > 0 else None
        result.append({"lag": lag, "axis": axis, "pairs": int(n), "r": r,
                       "semivariance": float(squared_difference / (2 * n)) if n else None})
    return result


def compare_pixels(path, reference, representation, alignment, sampled, x, y, rng):
    """Compare a primary SDSS frame with another exposure at the sampled positions."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    from scipy.stats import rankdata

    other, unit, _, _, _ = load_plane(reference, None, representation)
    if alignment == "sky":
        source_wcs = WCS(fits.getheader(path, 0)).celestial
        reference_wcs = WCS(fits.getheader(reference, 0)).celestial
        if not (source_wcs.has_celestial and reference_wcs.has_celestial):
            raise ValueError("Both frames need a celestial WCS for sky alignment.")
        ra, dec = source_wcs.all_pix2world(x, y, 0)
        x, y = reference_wcs.all_world2pix(ra, dec, 0)
        order = 1 if representation == "flux" else 0
        other_values = map_coordinates(other, [y, x], order=order, output=np.float64,
                                       mode="constant", cval=np.nan, prefilter=False)
    else:
        in_frame = (x >= 0) & (y >= 0) & (x < other.shape[1]) & (y < other.shape[0])
        other_values = np.full(x.shape, np.nan)
        other_values[in_frame] = other[y[in_frame], x[in_frame]]
    valid = np.isfinite(sampled) & np.isfinite(other_values)
    a, b = sampled[valid], other_values[valid]
    result = {"count": len(a), "attempted": len(sampled), "unit": unit, "points": [],
              "pearson": None, "spearman": None, "median_difference": None}
    if not len(a):
        return result
    result["median_difference"] = float(np.median(b - a))
    if len(a) > 1 and np.ptp(a) and np.ptp(b):
        result["pearson"] = float(np.corrcoef(a, b)[0, 1])
        result["spearman"] = float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])
    subset = rng.choice(len(a), min(len(a), 1600), replace=False)
    result["points"] = np.column_stack((a[subset], b[subset])).tolist()
    return result


def input_int(params, key, low, high, default):
    value = params.get(key, default)
    if type(value) is not int or not low <= value <= high:
        raise ValueError(f"{key.replace('_', ' ').capitalize()} must be an integer from {low:,} to {high:,}.")
    return value


def option(params, key, choices, default):
    value = params.get(key, default)
    if not isinstance(value, str) or value not in choices:
        raise ValueError(f"Invalid {key.replace('_', ' ')}.")
    return value


def sample(root, params):
    seed = input_int(params, "seed", 0, 2**32 - 1, 42)
    count = input_int(params, "points", 100, 100_000, 12000)
    limit = input_int(params, "frame_count", 1, MAX_SAMPLE_FRAMES, 6)
    bins = input_int(params, "bins", 8, 144, 48)
    method = option(params, "method", ("random", "grid"), "random")
    scope = option(params, "scope", ("frame", "batch"), "frame")
    representation = option(params, "representation", REPRESENTATIONS, "flux")
    histogram_range = option(params, "histogram_range", ("central", "full"), "central")
    selected = resolve_file(root, params.get("id"))
    rng = np.random.default_rng(seed)
    current = inspect_file(root, selected)
    reference = None
    alignment = option(params, "alignment", ("sky", "detector"), "sky")
    if scope == "frame" and params.get("reference"):
        reference = resolve_file(root, params["reference"])
        if not current["calibration"] or not FRAME.fullmatch(reference.name) or reference == selected:
            raise ValueError("Compare two distinct calibrated SDSS frames.")
    if scope == "frame":
        sources = [current]
    else:
        band = option(params, "band", ("all", *"ugriz"), "all")
        run = input_int(params, "run", 0, 999999, 0)
        camera = input_int(params, "camera", 0, 6, 0)
        first = input_int(params, "field_min", 0, 9999, 0)
        last = input_int(params, "field_max", first, 9999, 9999)
        entries, _ = inventory(root)
        available = [item for item in entries if item["dataset"] == current["dataset"]
                     and item["calibration"] and (band == "all" or item["band"] == band)
                     and (not run or item["run"] == run) and (not camera or item["camera"] == camera)
                     and first <= item["field"] <= last]
        if not available:
            raise ValueError("No calibrated frames match this dataset and band. Use single-frame sampling for derived arrays.")
        indices = rng.choice(len(available), min(limit, len(available)), replace=False)
        sources = [available[index] for index in sorted(indices)]
    collected = []
    by_band = {}
    frames = []
    errors = []
    totals = {(lag, axis): np.zeros(5) for lag in CORRELATION_LAGS for axis in ("x", "y")}
    attempted = 0
    unit = None
    comparison = None
    image_sample = None
    for item in sources:
        path = resolve_file(root, item["id"])
        try:
            plane = params.get("plane") if scope == "frame" else None
            values, file_unit, _, chosen_plane, _ = load_plane(path, plane, representation)
            x0, y0, x1, y1 = crop_bounds(values.shape, params.get("roi"))
        except (ValueError, KeyError, OSError) as error:
            if scope == "frame":
                raise
            errors.append({"id": item["id"], "error": str(error)})
            continue
        unit = file_unit if unit in (None, file_unit) else "mixed units"
        raster = values[y0:y1, x0:x1]
        y, x = choose_positions(raster.shape, count, method, rng)
        sampled = raster[y, x].astype(float)
        lag_measurements(raster, y, x, sampled, totals)
        if reference:
            comparison = compare_pixels(path, reference, representation, alignment,
                                        sampled, x + x0, y + y0, rng)
        valid = np.isfinite(sampled)
        finite = sampled[valid]
        if len(finite) and (image_sample is None or item["id"] == current["id"]):
            native_x, native_y = x[valid] + x0, y[valid] + y0
            intensities = finite
            if representation != "flux":
                original, _, _, _, _ = load_plane(path, chosen_plane)
                intensities = original[native_y, native_x]
            indices = native_y * values.shape[1] + native_x
            image_sample = {"id": item["id"], "plane": chosen_plane, "roi": [x0, y0, x1, y1],
                            "width": values.shape[1], "height": values.shape[0], "count": len(finite),
                            "indices_u32le": base64.b64encode(indices.astype("<u4").tobytes()).decode(),
                            "values_f64le": base64.b64encode(intensities.astype("<f8").tobytes()).decode()}
        collected.append(finite)
        by_band.setdefault(item["band"] or "—", []).append(finite)
        attempted += sampled.size
        frames.append({"id": item["id"], "band": item["band"], "roi": [x0, y0, x1, y1],
                       "attempted": sampled.size, "summary": sample_metrics(finite)})
    values = np.concatenate(collected) if collected else np.empty(0)
    if not values.size:
        if not collected and errors:
            raise ValueError(f"No frame could be sampled. {errors[0]['id']}: {errors[0]['error']}")
        raise ValueError("The selection contains no finite sampled pixels.")
    lo, hi = (np.percentile(values, [0.5, 99.5]) if histogram_range == "central"
              else (values.min(), values.max()))
    if hi <= lo:
        lo, hi = lo - .5, hi + .5
    counts, edges = np.histogram(values, bins=bins, range=(lo, hi))
    return {
        "unit": unit, "settings": params, "attempted": attempted,
        "omitted_nonfinite": attempted - values.size, "frames": frames, "skipped": errors,
        "summary": sample_metrics(values),
        "bands": {band: sample_metrics(np.concatenate(parts)) for band, parts in by_band.items()},
        "histogram": {"counts": counts.tolist(), "edges": edges.tolist(),
                      "below": int(np.count_nonzero(values < lo)), "above": int(np.count_nonzero(values > hi))},
        "lags": correlations(totals), "comparison": comparison, "image_sample": image_sample,
    }


def saved_json(root, name):
    try:
        return json.loads(resolve_file(root, name).read_text())
    except (OSError, ValueError):
        return None


def verified_report(root, path):
    report = saved_json(root, path.as_posix())
    if report and report.get("verification") and report["total"].get("verified_frames") == report["total"]["frames"]:
        return report
    return None


def coding_archives(root, dataset):
    shared = SHARED_COLLECTION if verified_report(root, SHARED_REPORT) else None
    current = SIDE_COLLECTION if verified_report(root, SIDE_REPORT) else shared
    if dataset == STRIPE82:
        return STRIPE82_BASELINE, current or STRIPE82_ARCHIVE
    partitioned = PARTITIONED_PARTS[dataset]
    if verified_report(root, PARTITIONED_REPORT) and (root / partitioned).is_file():
        return PYRAMID_PARTS[dataset], current or partitioned
    pyramid = PYRAMID_PARTS[dataset]
    if verified_report(root, PYRAMID_REPORT) and (root / pyramid).is_file():
        return CONDITIONED_PARTS[dataset], pyramid
    conditioned = CONDITIONED_PARTS[dataset]
    if verified_report(root, CONDITIONED_REPORT) and (root / conditioned).is_file():
        return REPACKED_PARTS[dataset], conditioned
    previous = selected_archive(root, dataset)
    current = REPACKED_PARTS[dataset]
    if not verified_report(root, REPACKED_REPORT) or not (root / current).is_file():
        current = previous
    return previous, current


def archive_report(root):
    for path in (SIDE_REPORT, SHARED_REPORT, EXTENDED_REPORT, PARTITIONED_REPORT, PYRAMID_REPORT,
                 CONDITIONED_REPORT, REPACKED_REPORT, REPORT):
        report = verified_report(root, path)
        if report is not None:
            return report
    return saved_json(root, REPORT.as_posix())


def coding_exposure(root, path):
    item = inspect_file(root, path)
    if item is None or not item["calibration"] or path.suffix != ".bz2":
        raise ValueError("Choose an original SDSS exposure from the archive.")
    if item["dataset"] == STRIPE82 and verified_report(root, EXTENDED_REPORT):
        return item
    if item["dataset"] not in PARTS:
        raise ValueError("Choose an original SDSS exposure from the archive.")
    return item


def previous_exposure(root, path, field):
    filename = path.name.replace(f"-{field:04d}.fits", f"-{field - 1:04d}.fits")
    return resolve_file(root, path.with_name(filename).relative_to(root).as_posix())


def header_cards(path):
    data = bz2.decompress(path.read_bytes())
    offset, _, _ = image_layout(data)
    cards = []
    for start in range(0, offset, 80):
        card = data[start:start + 80].decode("ascii", errors="replace")
        cards.append(card)
        if card[:8].strip() == "END":
            break
    return cards


def header_comparison(root, path):
    item = coding_exposure(root, path)
    baseline, archive = coding_archives(root, item["dataset"])
    with ZipFile(root / archive) as stored:
        payload = stored.read(path.stem)
    if payload[:1] != b"E":
        raise ValueError("Choose an entry that uses a preceding field.")
    predecessor = previous_exposure(root, path, item["field"])
    _, streams = detector_streams(payload)
    with ZipFile(root / baseline) as stored:
        _, previous_streams = detector_streams(stored.read(path.stem))
    rows = []
    for prior, current in zip_longest(header_cards(predecessor), header_cards(path), fillvalue=" " * 80):
        rows.append({"key": (current[:8].strip() or prior[:8].strip()), "preceding": prior.rstrip(),
                     "current": current.rstrip(), "changed": sum(a != b for a, b in zip(prior, current))})
    return {"preceding": predecessor.name, "current": path.name, "cards": rows,
            "uses_template": metadata_mode(streams["metadata"]) == REFERENCED_TEMPLATE,
            "metadata_bytes": len(streams["metadata"]), "previous_metadata_bytes": len(previous_streams["metadata"])}


def anchor_spread_summary(frames):
    by_tile = {}
    for frame in frames.values():
        for tile, row in frame["spread"].items():
            size = np.asarray(row["fine_counts"], dtype=np.int64)
            sums = np.asarray(row["fine_sums"])
            squares = np.asarray(row["fine_squares"])
            if size.sum() == 0:
                continue
            overall = squares.sum() / size.sum() - (sums.sum() / size.sum()) ** 2
            if overall <= 0:
                continue
            nonzero = np.maximum(size, 1)
            variance = np.maximum(squares / nonzero - (sums / nonzero) ** 2, 0)
            count, relative = by_tile.setdefault(tile, (np.zeros(3, dtype=np.int64), np.zeros(3)))
            count += size
            relative += size * np.sqrt(variance / overall)
    return {tile: {"pixels": count.tolist(),
                   "relative_width": [float(total / n) if n else None for total, n in zip(relative, count)]}
            for tile, (count, relative) in by_tile.items()}


def codelength_experiments(root):
    report = {}
    for key in ("metadata", "tables", "tails"):
        data = saved_json(root, (RESIDUAL_STUDY / f"{key}.json").as_posix())
        if data:
            report[key] = {dataset: {split: values.get("summary", values) for split, values in splits.items()}
                           for dataset, splits in data.items()}
    partitions = saved_json(root, (PARTITION_STUDY / "screen.json").as_posix())
    if partitions:
        def partition_costs(data):
            baseline = sum(row["estimates"]["current"]["bytes"] for row in data["frames"].values()
                           if "estimates" in row)
            return {"baseline": baseline, **{key: baseline - saved
                                          for key, saved in data["summary"]["net_savings"].items() if key != "current"}}

        report["partitions"] = {dataset: {split: partition_costs(values) for split, values in splits.items()}
                                for dataset, splits in partitions.items()}
    preimages = saved_json(root, "preimage-study/screen.json")
    if preimages:
        report["preimages"] = {}
        for dataset, splits in preimages.items():
            summaries = {key: result["summary"] for key, result in splits.items()}
            report["preimages"][dataset] = {
                key: {"baseline": values["prior_estimated_bytes"],
                      "candidate": values["prior_estimated_bytes"] - values["bytes_saved"]}
                for key, values in summaries.items()
            }
    calibration_layout = saved_json(root, "calibration-layout-study/screen.json")
    if calibration_layout:
        report["calibration_layout"] = {
            dataset: {
                split: {**values["summary"], "selected": values["summary"]["current"] - values["selected_savings"]}
                for split, values in splits.items()
            }
            for dataset, splits in calibration_layout["targets"].items()
        }
    table_bundles = saved_json(root, "probability-table-study/screen.json")
    if table_bundles:
        report["table_bundles"] = {}
        for dataset, results in table_bundles["targets"].items():
            summary = results["summary"]
            selected = summary["current"] - sum(results["selected_savings"].values())
            costs = {key: value for key, value in summary.items() if key not in ("tables", "nonempty")}
            report["table_bundles"][dataset] = {"all": {**costs, "selected": selected}}
    variance = saved_json(root, "detector-variance-study/screen.json")
    if variance:
        report["anchor_variance"] = {
            dataset: {
                split: {**{key: round(value) for key, value in data["summary"]["bytes"].items()},
                        "frames": data["summary"]["frames"], "spread": anchor_spread_summary(data["frames"])}
                for split, data in splits.items()
            }
            for dataset, splits in variance["targets"].items()
        }
    return report


def repeat_observation_summary(root):
    result = saved_json(root, (RESIDUAL_STUDY / "repeat-observations.json").as_posix()) or {}
    return {dataset: {"eligible": report["eligible"], "totals": report["totals"],
                      "frames": [{"id": f"{dataset}/{name}.bz2", "donor": row["guide"],
                                  "coverage": row["covered"] / row["pixels"],
                                  "bytes_saved": row["same_family"] - min(row["same_family"],
                                      *(value for name, value in row.items() if "/" in name))}
                                 for name, row in report["frames"].items()]}
            for dataset, report in result.items()}


def compression_frame(root, path, params):
    from sdss_count_context import label_neighbors, neighbors
    from sdss_residual_context import LEVELS, section_labels

    item = coding_exposure(root, path)
    baseline, archive = coding_archives(root, item["dataset"])
    if not (root / archive).is_file():
        raise ValueError("No lossless archive was found for this dataset.")
    with ZipFile(root / archive) as stored:
        payload = stored.read(path.stem)
        restored = restore_entry(payload, shared_weights(stored))
    model, parts = describe_entry(payload)
    version, streams = detector_streams(restored)
    raw = bz2.decompress(path.read_bytes())
    words = image(raw)
    start, height, width = image_layout(raw)
    scale, sky = calibration(raw[:start] + raw[start + words.nbytes:], words.shape)
    counts = infer_counts(words, scale, sky)
    flux = words.view(">f4")
    layers = {"sky": ("Embedded sky background", "detector counts", sky),
              "counts": ("Inferred detector counts", "detector counts", counts),
              "sky-subtracted": ("Sky-subtracted detector counts", "detector counts", counts - sky)}
    referenced_calibration = version == STRUCTURED_VERSION and metadata_mode(streams["metadata"]) in DEPENDENT_METADATA
    header_template = version == STRUCTURED_VERSION and metadata_mode(streams["metadata"]) == REFERENCED_TEMPLATE
    skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
    if version == STRUCTURED_VERSION:
        stream = streams["counts"]
        tag = bytes(stream[:1])
        body = counts[skip:]
        if tag in (b"N", b"G", b"P", b"A", b"J", b"K"):
            delta, prediction, _, labels, sections = body_diagnostics(stream, body.shape)
            if sections > 1:
                layer = np.broadcast_to(section_labels(width, sections) // LEVELS, counts.shape)
                layers["columns"] = ("Column probability sections", "section index", layer)
            if labels is not None:
                context = np.pad(labels.astype(np.float32), ((skip, 0), (0, 0)), constant_values=np.nan)
                layers["noise-context"] = ("Noise probability context", "context index", context)
            if skip:
                preceding = previous_exposure(root, path, item["field"])
                upper, *_ = load_plane(preceding, representation="counts")
                source = upper[-skip:]
            else:
                source = counts[:0]
            layers["prediction"] = ("Archive count prediction", "detector counts", np.vstack((source, prediction)))
            layers["residual"] = ("Archive count residual", "detector counts", np.vstack((counts[:skip] - source, delta)))
        elif tag == b"C":
            context = np.full(counts.shape, np.nan, dtype=np.float32)
            variant = ("mean", "min", "max")[stream[1]]
            for phase in (1, 2, 3):
                positions, adjacent = neighbors(body, phase)
                context[skip:][positions] = label_neighbors(adjacent, variant)
            layers["context"] = ("Causal neighbor context", "context index", context)

    if params.get("x") is not None or params.get("y") is not None:
        x = int(params.get("x", -1))
        y = int(params.get("y", -1))
        if not (0 <= x < width and 0 <= y < height):
            raise ValueError("Choose a pixel inside the detector frame.")
        return {"x": x, "y": y, "flux": float(flux[y, x]) if np.isfinite(flux[y, x]) else None,
                "scale": float(scale[x]),
                **{name: float(values[y, x]) if np.isfinite(values[y, x]) else None
                   for name, (_, _, values) in layers.items()}}

    layer = option(params, "layer", layers, "sky")
    label, unit, values = layers[layer]
    original, original_limits = preview(flux, "asinh", "indigo")
    picture, limits = preview(values, "linear", "heat")
    finite = values[np.isfinite(values)]
    lo, hi = np.percentile(finite, [1, 99]) if finite.size else (0, 1)
    if hi <= lo:
        hi = lo + 1
    frequencies, edges = np.histogram(finite, 36, (lo, hi))
    previous_parts = None
    if baseline != archive:
        with ZipFile(root / baseline) as stored:
            _, previous_parts = describe_entry(stored.read(path.stem))
    return {"frame": item["id"], "archive": archive.as_posix(), "model": model, "components": parts,
            "entry_bytes": len(payload), "downloaded_bytes": item["bytes"], "overlap_rows": skip,
            "referenced_calibration": referenced_calibration, "header_template": header_template,
            "header_comparison": bool(skip), "noise_view": version == STRUCTURED_VERSION,
            "previous_components": previous_parts,
            "width": width, "height": height, "original": original, "original_limits": original_limits,
            "image": picture, "label": label, "unit": unit, "limits": limits,
            "histogram": {"frequencies": frequencies.tolist(), "low": float(edges[0]), "high": float(edges[-1]),
                          "outside": int(finite.size - frequencies.sum())},
            "layers": [{"id": key, "label": info[0]} for key, info in layers.items()]}


def noise_diagnostics(root, path, params):
    from sdss_noise_metrics import brightness_statistics, central_width, ideal_information, residual_lags, tile_statistics
    from sdss_residual_context import COARSE_PHASE, LOCAL_PEDESTAL, PREDICTOR_SHIFT

    item = coding_exposure(root, path)
    baseline, archive = coding_archives(root, item["dataset"])
    if not (root / archive).is_file():
        raise ValueError("No lossless archive was found for this dataset.")
    with ZipFile(root / archive) as stored:
        payload = stored.read(path.stem)
        restored = restore_entry(payload, shared_weights(stored))
    version, streams = detector_streams(restored)
    if version != STRUCTURED_VERSION:
        raise ValueError("Choose a frame encoded with the structured detector codec.")
    raw = bz2.decompress(path.read_bytes())
    words = image(raw)
    _, height, width = image_layout(raw)
    skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
    residual, prediction, groups, labels, _ = body_diagnostics(streams["counts"], (height - skip, width))
    sigma = central_width(residual)
    information = ideal_information(residual, groups)
    tile = int(option(params, "tile", ("16", "32", "64", "128"), "64"))
    spread, average_bits = tile_statistics(residual, information, tile, max(0.5, sigma))
    options = {"spread": "Local residual spread", "information": "Local ideal coding cost", "residual": "Exact count residual"}
    if labels is not None:
        options["context"] = "Noise probability context"
    tag = bytes(streams["counts"][:1])
    faint_partition = None
    conditioned = CONDITIONED_PARTS.get(item["dataset"], baseline)
    if tag in (b"J", b"K") and (root / conditioned).is_file():
        options["improvement"] = "Absolute error reduction"
    if tag == b"K":
        options["information-change"] = "Ideal coding cost reduction"
        faint_partition = {
            COARSE_PHASE: "Coarse and fine decoding passes",
            LOCAL_PEDESTAL: "Local detector background",
            PREDICTOR_SHIFT: "Sign of the predictor correction",
        }[streams["counts"][1]]
    representation = option(params, "map", options, "spread")
    palette, limits, change = "heat", None, None

    def expanded(matrix):
        return np.repeat(np.repeat(matrix, tile, axis=0), tile, axis=1)[:height - skip, :width]

    if representation == "information":
        values, unit = expanded(average_bits), "bits / pixel"
    elif representation == "spread":
        values, unit = expanded(spread), "detector counts"
    elif representation == "context":
        values, unit = labels, "context index"
    elif representation in ("improvement", "information-change"):
        compare = conditioned if representation == "improvement" else baseline
        with ZipFile(root / compare) as preceding:
            _, old_streams = detector_streams(preceding.read(path.stem))
        old_residual, _, old_groups, *_ = body_diagnostics(old_streams["counts"], (height - skip, width))
        if representation == "improvement":
            values, unit = np.abs(old_residual) - np.abs(residual), "detector counts"
        else:
            values, unit = ideal_information(old_residual, old_groups) - information, "bits / pixel"
        nonzero = np.abs(values[values != 0])
        minimum = 1. if representation == "improvement" else 0.001
        extent = max(minimum, float(np.percentile(nonzero, 98))) if nonzero.size else minimum
        palette, limits = "difference", (-extent, extent)
        change = {"improved": int(np.count_nonzero(values > 0)), "worsened": int(np.count_nonzero(values < 0)),
                  "mean": float(values.mean())}
    else:
        values, unit = residual, "detector counts"
    raster = np.pad(values.astype(np.float32), ((skip, 0), (0, 0)), constant_values=np.nan)
    map_view, limits = preview(raster, "linear", palette, limits=limits)
    original, _ = preview(words.view(">f4"), "asinh", "indigo")
    model, _ = describe_entry(payload)
    stored_body_bytes = len(streams["counts"]) - (len(restored) - len(payload))
    return {"frame": item["id"], "model": model, "original": original, "image": map_view, "limits": limits,
            "height": height, "width": width, "skip": skip, "tile": tile, "map_label": options[representation],
            "absolute_error_change": change if representation == "improvement" else None,
            "ideal_cost_change": change if representation == "information-change" else None,
            "faint_partition": faint_partition,
            "unit": unit, "maps": options, "spread": spread.tolist(), "tile_bits": average_bits.tolist(),
            "sigma": sigma, "gaussian_bpp": float(np.log2(np.sqrt(2 * np.pi * np.e) * sigma)) if sigma else None,
            "ideal_bpp": float(information.mean()), "packed_bpp": stored_body_bytes * 8 / residual.size,
            "brightness": brightness_statistics(residual, prediction, information, max(0.5, sigma)),
            "lags": residual_lags(residual, prediction, max(0.5, sigma))}


def create_app(raw_root=DEFAULT_RAW):
    root = Path(raw_root).resolve()
    app = Flask(__name__, static_folder=None)
    app.config["MAX_CONTENT_LENGTH"] = 32_768

    @app.errorhandler(ValueError)
    @app.errorhandler(KeyError)
    def invalid(error):
        return jsonify(error=str(error)), 400

    @app.get("/api/catalog")
    def catalog():
        files, datasets = inventory(root)
        report = archive_report(root) or {}
        return jsonify(files=files, datasets=datasets, total_bytes=sum(item["bytes"] for item in files),
                       views=["noise", "budget"], archive_datasets=list(report.get("targets", PARTS)))

    @app.get("/api/file/<path:identifier>")
    def raw_file(identifier):
        path = resolve_file(root, identifier)
        return send_from_directory(root, path.relative_to(root).as_posix(), as_attachment=True)

    @app.get("/api/preview")
    def image_preview():
        path = resolve_file(root, request.args.get("id"))
        stretch = option(request.args, "stretch", ("asinh", "linear", "sqrt"), "asinh")
        palette = option(request.args, "palette", PALETTES, "indigo")
        representation = option(request.args, "representation", REPRESENTATIONS, "flux")
        try:
            values, unit, planes, chosen, header = load_plane(path, request.args.get("plane"), representation)
            picture, limits = preview(values, stretch, palette)
        except (OSError, TypeError, OverflowError) as error:
            raise ValueError(f"Cannot read image plane: {error}") from error
        return jsonify(image=picture, limits=limits, width=values.shape[1], height=values.shape[0],
                       unit=unit, planes=planes, plane=chosen, header=header,
                       stretch=stretch, colors=PALETTES[palette])

    @app.post("/api/sample")
    def analyze():
        params = request.get_json()
        if not isinstance(params, dict):
            raise ValueError("Send sampling settings as a JSON object.")
        try:
            return jsonify(sample(root, params))
        except (OSError, TypeError, OverflowError) as error:
            raise ValueError(f"Cannot analyze image plane: {error}") from error

    @app.get("/api/simulate")
    def simulate():
        from astropy.io import fits
        from compress_sdss import image
        from sdss_scene_simulation import simulate_exposure

        path = resolve_file(root, request.args.get("id"))
        item = inspect_file(root, path)
        target = item["dataset"]
        if target not in ("m51", "m101") or not item["calibration"]:
            raise ValueError("Choose an original M51 or M101 SDSS frame with a fitted scene.")
        model = saved_json(root, f"{target}-scene/model.json")
        if not model or item["band"] not in model["bands"]:
            raise ValueError("This filter has no saved scene fit for the selected target.")
        try:
            seed = int(request.args.get("seed", 42))
        except ValueError as error:
            raise ValueError("Seed must be an integer from 0 to 4,294,967,295.") from error
        input_int({"seed": seed}, "seed", 0, 2**32 - 1, 42)
        output = option(request.args, "format", ("preview", "fits"), "preview")
        stars = option(request.args, "stars", ("on", "off"), "on")
        extended = option(request.args, "extended", ("on", "off"), "on")
        spikes = option(request.args, "spikes", ("on", "off"), "on")
        stretch = option(request.args, "stretch", ("asinh", "linear", "sqrt"), "asinh")
        palette = option(request.args, "palette", PALETTES, "indigo")
        raw = bz2.decompress(path.read_bytes()) if path.suffix == ".bz2" else path.read_bytes()
        star_map = saved_json(root, f"star-maps/{target}-stars.json")
        seeing = (star_map or {}).get("bands", {}).get(item["band"], {}).get("fwhm_pixels")
        extended_map = saved_json(root, f"extended-sources/{target}-sdss.json") if extended == "on" else None
        diffraction = saved_json(root, "diffraction/diffraction-model.json")
        synthetic, parameters = simulate_exposure(
            model, raw, item["band"], seed, star_map if stars == "on" else None, extended_map, seeing,
            diffraction, spikes == "on",
        )
        if output == "fits":
            header = fits.getheader(BytesIO(raw))
            for name in ("CHECKSUM", "DATASUM"):
                header.pop(name, None)
            header["IMAGETYP"] = "SYNTHETIC"
            header["SIMSEED"] = seed
            header["SIMSTAR"] = parameters["point_sources"]
            header["SIMEXT"] = parameters["extended_sources"]
            header["SIMSPIKE"] = parameters["diffraction"]
            header["HISTORY"] = "Astro Lab fitted scene with seeded approximate detector noise."
            result = BytesIO()
            fits.PrimaryHDU(synthetic, header=header).writeto(result)
            result.seek(0)
            return send_file(result, mimetype="application/fits", as_attachment=True,
                             download_name=f"synthetic-{seed}-{path.name.removesuffix('.bz2')}")
        picture, _ = preview(synthetic, stretch, palette, reference=image(raw).view(">f4"))
        return jsonify(image=picture, width=synthetic.shape[1], height=synthetic.shape[0],
                       model=target.upper(), parameters=parameters)

    @app.get("/api/project")
    def project():
        archive = saved_json(root, "m51-detector/archive-sizes.json")
        detector = saved_json(root, "m51-detector/statistics.json")
        reference = saved_json(root, "m51-detector/reference-comparison.json")
        if detector:
            detector = {key: value["bands"] for key, value in detector.items()}
        if archive:
            archive = {key: value for key, value in archive.items() if key != "frame_details"}
        models = {}
        for target in ("m51", "m101"):
            result = saved_json(root, f"{target}-scene/model-evaluation.json")
            model = saved_json(root, f"{target}-scene/model.json")
            if result and model:
                models[target] = {"evaluation": result, "model": model}
                stars = saved_json(root, f"star-maps/{target}-validation.json")
                if stars:
                    models[target]["star_validation"] = {key: value for key, value in stars.items()
                                                         if key != "screen"}
        return jsonify(archive=archive, detector=detector, reference=reference, models=models,
                       compression=archive_report(root),
                       codelength_experiments=codelength_experiments(root),
                       partition_selection=saved_json(root, (PARTITION_STUDY / "selection.json").as_posix()),
                       repeat_observations=repeat_observation_summary(root),
                       stripe82_repeat=(saved_json(root, "stripe82-m2/seeing-screen.json")
                                        or saved_json(root, "stripe82-m2/repeat-screen.json")),
                       stripe82_count_screen=saved_json(root, "stripe82-m2/count-screen.json"),
                       scene_compression=saved_json(root, "m51-scene/compression-evaluation.json"))

    @app.get("/api/compression/frame")
    def frame_coding():
        path = resolve_file(root, request.args.get("id"))
        return jsonify(compression_frame(root, path, request.args))

    @app.get("/api/compression/header")
    def frame_header():
        path = resolve_file(root, request.args.get("id"))
        return jsonify(header_comparison(root, path))

    @app.get("/api/compression/noise")
    def frame_noise():
        path = resolve_file(root, request.args.get("id"))
        return jsonify(noise_diagnostics(root, path, request.args))

    @app.get("/api/compression/budget")
    def archive_budget():
        report = archive_report(root)
        collection = report.get("collection") if report else None
        study = Path(collection).parent if collection else None
        budget = saved_json(root, (study / "attribution.json").as_posix()) if study else None
        if (report is None or budget is None or not report.get("verification")
                or budget["collection"] != report["collection"]
                or budget["archive_bytes"] != report["total"]["archive_bytes"]
                or budget.get("sha256") != report["verification"]["sha256"]):
            return jsonify(error="The detector breakdown has not been measured for the current verified archive."), 404
        costs = budget.pop("body_costs", None) or saved_json(root, (study / "body-costs.json").as_posix())
        if costs and costs.keys() == budget["targets"].keys() and all(
            sum(costs[key]["summary"].values()) == target["summary"]["count_body_bytes"]
            and all(sum(costs[key]["by_band"][band].values()) == row["count_body_bytes"]
                    for band, row in target["by_band"].items())
            for key, target in budget["targets"].items()
        ):
            budget["body_costs"] = costs
        return jsonify(budget)

    @app.get("/")
    def home():
        return send_from_directory(WEBAPP, "index.html")

    @app.get("/index.html")
    @app.get("/explorer")
    @app.get("/explorer/")
    @app.get("/explorer/index.html")
    def old_home():
        return redirect(url_for("home", frame=request.args.get("frame")))

    @app.get("/explorer/<asset>")
    def explorer_asset(asset):
        if asset not in {"lab.css", "lab.js"}:
            abort(404)
        return send_from_directory(WEBAPP, asset)

    @app.errorhandler(404)
    def missing(error):
        if request.path.startswith("/api/"):
            return jsonify(error="API route or data file not found."), 404
        return error

    return app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-root", type=Path, default=DEFAULT_RAW)
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=DEFAULT_PORT)
    parser.add_argument("--reload", action="store_true", help="Reload when Python source changes")
    args = parser.parse_args()
    create_app(args.raw_root).run(host=args.host, port=args.port, use_reloader=args.reload)


if __name__ == "__main__":
    main()
