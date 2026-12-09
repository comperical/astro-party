"""Measure detector residual distributions on disjoint SDSS exposures."""

import argparse
import bz2
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, image_layout
from sdss_archive_collection import PYRAMID_PARTS, detector_streams, write_report
from sdss_codelength_study import frame_pairs
from sdss_count_alphabet import SIZE, pack
from sdss_detector_network import unpack_weights
from sdss_detector_patches import unpack_grid
from sdss_residual_context import (
    COARSE_PHASE, FAINT_CLASSES, HEADER, LEVELS, LOCAL_PEDESTAL, PREDICTOR_SHIFT,
    faint_subdivision, section_labels, unpack_residuals,
)


def sections_along(length, pieces):
    width, extra = divmod(length, pieces)
    edges = np.cumsum([width + (position < extra) for position in range(pieces - 1)])
    return np.searchsorted(edges, np.arange(length), side="right").astype(np.uint8)


def finer_groups(labels, columns, subclass, classes):
    """Subdivide the faintest existing group and preserve the other groups."""
    width = LEVELS + classes - 1
    return np.where(labels == 0, subclass, labels + classes - 1) + columns * width


def partitions(labels, pedestal, prediction, sections, noise):
    height, width = labels.shape
    y_row = np.arange(height)[:, None]
    x_column = np.arange(width)
    columns = section_labels(width, sections)
    amplifier = columns // LEVELS
    yield "current", labels + columns, LEVELS * sections
    for pieces in (2, 4, 8):
        yield f"columns-{pieces}", labels + sections_along(width, pieces) * LEVELS, LEVELS * pieces
    phase = ((y_row % 2) * 2 + x_column % 2).astype(np.uint8)
    coarse = phase == 0
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    for name, partition in (("coarse-vs-fine", COARSE_PHASE), ("local-pedestal", LOCAL_PEDESTAL),
                            ("predictor-shift", PREDICTOR_SHIFT)):
        split = faint_subdivision(labels, partition, pedestal, prediction, background, noise, coarse)
        levels = LEVELS + FAINT_CLASSES[partition] - 1
        yield name, split + section_labels(width, sections, levels), levels * sections
    for name, subclass, classes in (
        ("four-phases", phase, 4),
        ("rows-4", sections_along(height, 4)[:, None], 4),
        ("rows-8", sections_along(height, 8)[:, None], 8),
        ("grid-4x4", sections_along(height, 4)[:, None] * 4 + sections_along(width, 4), 16),
    ):
        yield name, finer_groups(labels, amplifier, subclass, classes), (LEVELS + classes - 1) * sections


def price(histogram, symbols):
    entropy = 0.0
    table_bytes = 0
    for counts in histogram:
        subset = counts > 0
        if not subset.any():
            table_bytes += 1
            continue
        weights = counts[subset]
        entropy += float(np.dot(weights, np.log2(weights.sum() / weights))) / 8
        legacy = SIZE.pack(len(weights)) + np.column_stack((symbols[subset], weights)).astype(">i4").tobytes()
        table_bytes += len(pack(legacy))
    return {"ideal_bytes": round(entropy, 3), "table_bytes": table_bytes,
            "bytes": round(entropy + table_bytes + HEADER.size + 4)}


def measure(job):
    path, payload = job
    body = detector_streams(payload)[1]["counts"]
    mode = chr(body[0])
    if mode not in ("A", "J"):
        return path.name, {"mode": mode, "body_bytes": len(body)}
    with bz2.open(path, "rb") as raw:
        _, height, width = image_layout(raw.read(28800))
    if payload[:1] == b"E":
        height -= OVERLAP_ROWS
    weights, end = unpack_weights(body[1:])
    pedestal, stream = unpack_grid(body[1 + end:], (height, width))
    _, residual, prediction, labels, sections, noise = unpack_residuals(
        stream, pedestal, weights, details=True, pyramid=mode == "J",
    )
    symbols, codes = np.unique(residual, return_inverse=True)
    codes = codes.ravel().astype(np.int32)
    estimates = {}
    for name, groups, size in partitions(labels, pedestal, prediction, sections, noise):
        keys = groups.ravel().astype(np.int32) * len(symbols) + codes
        histogram = np.bincount(keys, minlength=size * len(symbols)).reshape(size, len(symbols))
        estimates[name] = price(histogram, symbols)
    return path.name, {"mode": mode, "body_bytes": len(body),
                       "stream_bytes": len(stream), "estimates": estimates}


def summarize(rows):
    totals = Counter()
    kept = Counter()
    frames = Counter()
    for row in rows.values():
        if not (estimates := row.get("estimates")):
            continue
        baseline = estimates["current"]["bytes"]
        for name, result in estimates.items():
            saved = baseline - result["bytes"]
            totals[name] += saved
            kept[name] += max(0, saved)
            frames[name] += saved > 0
    return {"eligible": sum("estimates" in row for row in rows.values()),
            "stream_bytes": sum(row.get("stream_bytes", 0) for row in rows.values()),
            "net_savings": dict(totals), "positive_savings": dict(kept), "improved_frames": dict(frames)}


def experiment(root, workers):
    report = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for target, part in PYRAMID_PARTS.items():
            report[target] = {}
            with ZipFile(root / part) as archive:
                for split, pairs in frame_pairs(root / target).items():
                    paths = [pair[index % 2] for index, pair in enumerate(pairs)]
                    rows = dict(pool.map(measure, ((path, archive.read(path.stem)) for path in paths)))
                    summary = summarize(rows)
                    report[target][split] = {"summary": summary, "frames": rows}
                    print(target, split, summary, flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, default=Path("partition-study/screen.json"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    report = experiment(args.root, args.workers)
    write_report(args.root, report, args.output)


if __name__ == "__main__":
    main()
