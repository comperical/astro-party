"""Screen decoder-available context models for SDSS range-coded pixel ranks."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, image, tiles
from sdss_range_codec import TILE_SHAPES
from sdss_statistics import BANDS, DEVELOPMENT, HOLDOUT, load_frame

FEATURES = ("left", "above", "left-above", "g-band", "g-band-gradient")
# Fixed flux thresholds expressed in nanomaggies. Store them in any model using them.
THRESHOLDS = np.array([-.16, -.08, -.04, -.02, -.01, 0, .01, .02, .04, .08, .16, .4, 1, 4, 16],
                      dtype=np.float32)
RANK_BUCKETS = 16
CONTEXTS = 16


def flux_bins(data):
    return np.searchsorted(THRESHOLDS, data).astype(np.uint8)


def feature_maps(target, reference):
    flux = target.view(">f4")
    left = np.zeros_like(flux)
    left[:, 1:] = flux[:, :-1]
    above = np.zeros_like(flux)
    above[1:] = flux[:-1]
    maps = {"left": flux_bins(left), "above": flux_bins(above),
            "left-above": flux_bins((left + above) / 2)}
    if reference is not None:
        ref = reference.view(">f4")
        gradient = np.zeros_like(ref)
        gradient[:, 1:] = ref[:, 1:] - ref[:, :-1]
        maps["g-band"] = flux_bins(ref)
        maps["g-band-gradient"] = flux_bins(gradient)
    return maps


def collect(root, field, band, models=None):
    target = image(load_frame(root, band, field))[OVERLAP_ROWS:]
    reference = image(load_frame(root, "g", field))[OVERLAP_ROWS:] if band != "g" else None
    maps = feature_maps(target, reference)
    totals = {name: np.zeros((CONTEXTS, RANK_BUCKETS), dtype=np.int64) for name in maps}
    byte_deltas = dict.fromkeys(maps, 0.0)
    shape = TILE_SHAPES[band]
    feature_tiles = [tiles(values, *shape) for values in maps.values()]
    for tile, *contexts in zip(tiles(target, *shape), *feature_tiles):
        _, ranks, counts = np.unique(tile, return_inverse=True, return_counts=True)
        buckets = np.arange(counts.size) * RANK_BUCKETS // counts.size
        bucket_mass = np.bincount(buckets, weights=counts, minlength=RANK_BUCKETS)
        for (name, total), context in zip(totals.items(), contexts):
            joint = np.bincount(
                context.ravel().astype(np.int32) * RANK_BUCKETS + buckets[ranks.ravel()],
                minlength=CONTEXTS * RANK_BUCKETS,
            ).reshape(CONTEXTS, RANK_BUCKETS)
            if models is None:
                total += joint
                continue
            weights = models[name]
            normalization = weights @ bucket_mass / tile.size
            # Positive delta means the context model reduces the rank stream.
            log_ratio = np.log2(weights) - np.log2(normalization[:, None])
            byte_deltas[name] += float(np.sum(joint * log_ratio)) / 8
    return totals if models is None else byte_deltas


def jobs(blocks):
    return [(field, band) for block in blocks for field in block for band in BANDS]


def run(root):
    with ThreadPoolExecutor(max_workers=5) as pool:
        def stage(blocks, trained, label):
            inputs = jobs(blocks)
            futures = [pool.submit(collect, root, field, band,
                                   None if trained is None else trained[band]) for field, band in inputs]
            result = {}
            for index, (key, future) in enumerate(zip(inputs, futures), 1):
                result[key] = future.result()
                if index % 10 == 0:
                    print(f"{label}: {index}/{len(inputs)} frames", flush=True)
            return result

        development = stage(DEVELOPMENT, None, "Context development")
        models = {}
        sizes = {}
        for band in BANDS:
            models[band], sizes[band] = {}, {}
            for name in FEATURES:
                examples = [table[name] for (_, b), table in development.items()
                            if b == band and name in table]
                if not examples:
                    continue
                joint = np.sum(examples, axis=0).astype(np.float64) + 64
                ratio = (joint / joint.sum(axis=1, keepdims=True)) / (joint.sum(axis=0) / joint.sum())
                log_weights = np.rint(np.log2(ratio) * 32).clip(-127, 127).astype(np.int8)
                models[band][name] = np.exp2(log_weights.astype(np.float64) / 32)
                sizes[band][name] = len(bz2.compress(log_weights.tobytes())) + 5
        holdout = stage(HOLDOUT, models, "Context holdout")

    with ZipFile(root / "sdss-range.zip") as stored:
        baseline = sum(stored.getinfo(f"frame-{band}-003712-6-{field:04d}.fits").file_size
                       for field, band in holdout)
    report = []
    for name in FEATURES:
        table_bytes = THRESHOLDS.nbytes + sum(cost.get(name, 0) for cost in sizes.values())
        observations = [values[name] - 1 for values in holdout.values() if name in values]
        signed = round(sum(observations) - table_bytes)
        with_fallback = round(sum(max(0, value) for value in observations) - table_bytes)
        report.append({"name": name, "model_bytes": table_bytes, "signed_savings": signed,
                       "retained_savings": max(0, with_fallback), "frames": len(observations),
                       "fraction": max(0, with_fallback) / baseline})
    return {"baseline_bytes": baseline, "ranked": sorted(report, key=lambda row: -row["retained_savings"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.source)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    for row in result["ranked"]:
        print(f"{row['name']:20} {row['fraction']:7.2%} {row['signed_savings']:>12,} signed bytes")


if __name__ == "__main__":
    main()
