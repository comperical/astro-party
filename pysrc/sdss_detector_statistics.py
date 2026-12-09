"""Estimate lossless detector-count code lengths on disjoint SDSS field pairs."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
from itertools import groupby
import json
from pathlib import Path
import zlib

import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key
from sdss_detector_model import defects, model_frame


def entropy(values):
    counts = np.bincount((values.astype(np.int32) - values.min()).ravel())
    used = counts[counts > 0]
    return float(np.dot(used, np.log2(values.size / used))), int(used.size)


def frame_estimate(path, previous):
    data = bz2.decompress(path.read_bytes())
    words, counts, predicted, remainder = model_frame(data)
    exceptions, corrections = defects(words, predicted)
    direct, direct_symbols = entropy(counts)
    if previous is not None:
        residual = counts[:OVERLAP_ROWS] - previous
        inside, symbols = entropy(counts[OVERLAP_ROWS:])
        overlap, overlap_symbols = entropy(residual)
        overlap_zero = int(np.count_nonzero(residual == 0))
    else:
        inside, overlap, symbols, overlap_symbols, overlap_zero = direct, 0., direct_symbols, 0, 0
    metadata = len(zlib.compress(remainder, level=6))
    side = len(zlib.compress(corrections, level=6))
    # Exact sparse-table representation before compression, plus range and archive framing.
    estimate = (inside + overlap) / 8 + metadata + side + (symbols + overlap_symbols) * 8 + 256
    return {
        "source_bytes": path.stat().st_size, "fits_bytes": len(data), "pixels": int(words.size),
        "exact_predictor_exceptions": int(exceptions), "global_bits_per_pixel": direct / words.size,
        "count_alphabet": direct_symbols, "estimate_bytes": round(estimate),
        "metadata_bytes": metadata, "correction_bytes": side,
        "overlap_equal": overlap_zero, "overlap_present": previous is not None,
        "overlap_entropy_bits": overlap, "count_entropy_bits": inside,
    }, counts[-OVERLAP_ROWS:].copy()


def select_pairs(source):
    paths = sorted(source.glob("frame-*.fits.bz2"), key=lambda path: frame_key(path.stem))
    if not paths:
        raise ValueError(f"No SDSS FITS frames in {source}")
    fields = {}
    for path in paths:
        run, camera, band, field = frame_key(path.stem)
        fields.setdefault((run, camera, field), {})[band] = path
    by_run = {}
    for (run, camera, field), bands in fields.items():
        following = fields.get((run, camera, field + 1), {})
        if len(bands) == len(following) == 5:
            by_run.setdefault(run, []).append((camera, field, bands, following))
    selected = {"development": [], "holdout": []}
    for run in sorted({run for run, _, _ in fields}):
        # Select four distinct pairs per run and avoid adjacent pairs crossing the split.
        pairs = sorted(by_run.get(run, ()))
        frontier = set()
        eligible = []
        for camera, field, first, second in pairs:
            if (camera, field) in frontier:
                continue
            frontier.add((camera, field + 1))
            eligible.append((first, second))
        if len(eligible) < 4:
            raise ValueError(f"Need four disjoint five-band pairs for run {run}")
        positions = np.linspace(0, len(eligible) - 1, 4, dtype=int)
        for index, location in enumerate(positions):
            first, second = eligible[location]
            selected["development" if index % 2 == 0 else "holdout"].extend(
                (first[band], second[band]) for band in first
            )
    return selected


def survey(source, output):
    def compare(pair):
        a, b = pair
        first, last_rows = frame_estimate(a, None)
        second, _ = frame_estimate(b, last_rows)
        return ((a.name, first), (b.name, second))

    results = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for split, pairs in select_pairs(source).items():
            frames = dict(item for pair in pool.map(compare, pairs) for item in pair)
            grouped = {}
            for band, group in groupby(sorted(frames, key=lambda name: name[6]), key=lambda name: name[6]):
                rows = [frames[name] for name in group]
                grouped[band] = {
                    "frames": len(rows),
                    "median_global_bits_per_pixel": float(np.median([r["global_bits_per_pixel"] for r in rows])),
                    "source_bytes": sum(r["source_bytes"] for r in rows),
                    "estimate_bytes": sum(r["estimate_bytes"] for r in rows),
                    "exceptions_per_million": 1e6 * sum(r["exact_predictor_exceptions"] for r in rows) /
                    sum(r["pixels"] for r in rows),
                    "overlap_equal_fraction": sum(r["overlap_equal"] for r in rows) /
                    (sum(r["overlap_present"] for r in rows) * OVERLAP_ROWS * 2048),
                }
            results[split] = {"bands": grouped, "frames": frames}
            baseline = sum(r["source_bytes"] for r in frames.values())
            estimated = sum(r["estimate_bytes"] for r in frames.values())
            print(f"{split}: {len(frames)} frames, {baseline:,} -> {estimated:,} estimated bytes "
                  f"({1-estimated/baseline:.1%} savings)", flush=True)
    output.write_text(json.dumps(results, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    survey(args.source, args.output)


if __name__ == "__main__":
    main()
