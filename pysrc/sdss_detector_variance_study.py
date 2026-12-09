"""Measure how early detector samples predict the distribution of later residuals."""

import argparse
import bz2
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, image_layout
from sdss_archive_collection import detector_streams, write_report
from sdss_archive_side_streams import REPORT
from sdss_archive_weights import restore_entry, shared_weights
from sdss_count_alphabet import SIZE, pack
from sdss_detector_network import unpack_weights
from sdss_detector_patches import unpack_grid
from sdss_probability_tables import legacy_tables, pack_candidates
from sdss_quantized_preimage_study import selections
from sdss_residual_context import FAINT_CLASSES, LEVELS, section_labels, unpack_residuals

STUDY = Path("detector-variance-study/screen.json")
TILES = ((32, 32), (64, 64), (128, 128), (2048, 32), (32, 2048))


def anchor_statistics(residual, contexts, faint, noise, size):
    """Pool clipped early residuals over decoder-aligned tiles."""
    dy, dx = size
    values = residual[::2, ::2]
    eligible = contexts[::2, ::2] < faint
    limit = max(2, noise // 2)
    clipped = np.clip(values, -limit, limit) * eligible
    rows = np.arange(0, values.shape[0], dy // 2)
    cols = np.arange(0, values.shape[1], dx // 2)

    def pool(array):
        return np.add.reduceat(np.add.reduceat(array, cols, axis=1), rows, axis=0)

    support, total, squares = pool(eligible), pool(clipped), pool(clipped ** 2)
    divisor = support + 32
    mean = ((2 * total + divisor) // (2 * divisor)).astype(np.int32)
    # A zero-mean prior stabilizes estimates in tiles with few faint anchors.
    variance = (squares + 32 * max(1, noise ** 2 // 16)) // divisor - mean ** 2
    variance = np.maximum(0, variance)
    cuts = np.sort(variance.ravel())[(np.array([1, 2]) * variance.size) // 3]
    categories = np.searchsorted(cuts, variance).astype(np.uint8)
    y = np.arange(residual.shape[0])[:, None] // dy
    x = np.arange(residual.shape[1]) // dx
    return mean[y, x], categories[y, x], variance


def histogram_inputs(residual):
    first, last = int(residual.min()), int(residual.max())
    if last - first < 8192:
        return np.arange(first, last + 1, dtype=np.int32), residual.ravel() - first
    symbols, codes = np.unique(residual, return_inverse=True)
    return symbols, codes.ravel().astype(np.int32)


def price(distribution, labels, levels, sections):
    symbols, codes = distribution
    columns = section_labels(labels.shape[1], sections, levels)
    keys = (labels + columns).ravel().astype(np.int32) * len(symbols) + codes
    histogram = np.bincount(keys, minlength=levels * sections * len(symbols)).reshape(-1, len(symbols))
    entropy = 0.0
    table = bytearray()
    for counts in histogram:
        present = counts > 0
        if not present.any():
            table.append(0)
            continue
        weights = counts[present]
        entropy += float(np.dot(weights, np.log2(weights.sum() / weights))) / 8
        legacy = SIZE.pack(len(weights)) + np.column_stack((symbols[present], weights)).astype(">i4").tobytes()
        table.extend(pack(legacy))
    raw, _ = legacy_tables(table, 0, len(histogram))
    grouped = min(len(packed) for _, packed in pack_candidates(raw))
    return {"ideal_bytes": round(entropy, 3), "table_bytes": min(grouped, len(table))}


def costs(row):
    return row["ideal_bytes"] + row["table_bytes"] + row.get("selector_bytes", 0)


def measure(job):
    path, payload = job
    body = detector_streams(payload)[1]["counts"]
    mode = bytes(body[:1])
    if mode not in (b"J", b"K"):
        return path.name, None
    with bz2.open(path, "rb") as raw:
        _, height, width = image_layout(raw.read(28800))
    if payload[:1] == b"E":
        height -= OVERLAP_ROWS
    prefix, partition = (2, body[1]) if mode == b"K" else (1, 0)
    weights, end = unpack_weights(body[prefix:])
    pedestal, stream = unpack_grid(body[prefix + end:], (height, width))
    _, residual, _, labels, sections, noise = unpack_residuals(
        stream, pedestal, weights, details=True, pyramid=True, partition=partition,
    )
    faint = FAINT_CLASSES[partition]
    levels = LEVELS + faint - 1
    rows, cols = np.arange(height)[:, None], np.arange(width)
    phase = (rows % 2) * 2 + cols % 2
    eligible = (labels < faint) & (phase != 0)
    original = histogram_inputs(residual)
    estimates = {"current": price(original, labels, levels, sections)}

    def candidate(name, dist, refined, count):
        estimates[name] = {**price(dist, refined, count, sections), "selector_bytes": 2}

    def refine(category):
        return np.where(eligible, levels + category * faint + labels, labels).astype(np.uint8)

    candidate("fine-phases", original, refine(np.maximum(phase - 1, 0)), levels + 3 * faint)
    anchor_spread = {}
    for size in TILES:
        mean, category, variance = anchor_statistics(residual, labels, faint, noise, size)
        name = "x".join(map(str, size))
        corrected = histogram_inputs(residual - np.where(eligible, mean, 0))
        candidate(f"mean-{name}", corrected, labels, levels)
        if size[0] == size[1]:
            refined = refine(category)
            candidate(f"variance-{name}", original, refined, levels + 3 * faint)
            candidate(f"mean-variance-{name}", corrected, refined, levels + 3 * faint)
            # Measure variance on the later pixels using the early variance classes.
            samples = category[eligible]
            vals = residual[eligible].astype(np.float64)
            counts = np.bincount(samples, minlength=3)
            sums = np.bincount(samples, weights=vals, minlength=3)
            squares = np.bincount(samples, weights=vals ** 2, minlength=3)
            anchor_spread[name] = {
                "fine_counts": counts.tolist(), "fine_sums": sums.tolist(), "fine_squares": squares.tolist(),
                "anchor_variance": np.percentile(variance, [10, 50, 90]).tolist(),
            }
    return path.name, {"estimates": estimates, "spread": anchor_spread, "pixels": residual.size,
                       "faint_fine_pixels": int(eligible.sum())}


def summarize(rows):
    totals, selected, wins = Counter(), Counter(), Counter()
    for row in rows.values():
        estimates = row["estimates"]
        previous = costs(estimates["current"])
        for name, value in estimates.items():
            gain = previous - costs(value)
            totals[name] += costs(value)
            selected[name] += max(0, gain)
            wins[name] += gain > 0
    return {"frames": len(rows), "pixels": sum(row["pixels"] for row in rows.values()),
            "faint_fine_pixels": sum(row["faint_fine_pixels"] for row in rows.values()),
            "bytes": {key: round(value, 3) for key, value in totals.items()},
            "positive_savings": {key: round(value, 3) for key, value in selected.items()},
            "improved_frames": dict(wins)}


def screen(root, workers):
    report = json.loads((root / REPORT).read_text())
    targets = {}
    with ZipFile(root / report["collection"]) as stored, ThreadPoolExecutor(max_workers=workers) as pool:
        weights = shared_weights(stored)
        for dataset in report["targets"]:
            targets[dataset] = {}
            for split, paths in selections(root, dataset).items():
                jobs = ((path, restore_entry(stored.read(path.stem), weights)) for path in paths)
                rows = {name: row for name, row in pool.map(measure, jobs) if row is not None}
                summary = summarize(rows)
                targets[dataset][split] = {"summary": summary, "frames": rows}
                ranked = sorted(summary["bytes"], key=summary["bytes"].get)[:5]
                print(dataset, split, len(rows),
                      {name: round(summary["bytes"]["current"] - summary["bytes"][name]) for name in ranked}, flush=True)
    return {"baseline": report["collection"], "sha256": report["verification"]["sha256"], "targets": targets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    write_report(args.root, screen(args.root, args.workers), STUDY)


if __name__ == "__main__":
    main()
