"""Estimate SDSS count/metadata code lengths before full archive validation."""

import argparse
import bz2
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import zlib

import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key
from sdss_detector_model import model_frame
from sdss_detector_structure import metadata_candidates, calibration_layout, geometry
from sdss_count_context import distribution, groups


def frame_pairs(source):
    runs = defaultdict(list)
    for path in sorted(source.glob("frame-*.fits.bz2")):
        run, camera, band, field = frame_key(path.stem)
        if band == "r":
            runs[run].append((camera, field, path))
    splits = {"development": [], "holdout": []}
    for frames in runs.values():
        available = {(camera, field): path for camera, field, path in frames}
        pairs = []
        occupied = set()
        for camera, field, path in sorted(frames):
            if (camera, field) not in occupied and (camera, field + 1) in available:
                pairs.append((path, available[camera, field + 1]))
                occupied.add((camera, field + 1))
        for i, index in enumerate(np.unique(np.linspace(0, len(pairs) - 1, min(4, len(pairs)), dtype=int))):
            if not pairs:
                continue
            first, second = pairs[index]
            group = splits["development" if i % 2 == 0 else "holdout"]
            for band in "ugriz":
                pair = [item.with_name(f"frame-{band}-" + item.name[8:]) for item in (first, second)]
                if all(path.exists() for path in pair):
                    group.append(pair)
    return splits


def count_estimates(counts):
    table = bytearray()
    entropy = distribution(counts, table)
    result = {"reference": round(entropy + len(table) + 8),
              "compressed_histogram": round(entropy + len(zlib.compress(table)) + 13)}
    for variant in ("mean", "min", "max"):
        context = bytearray()
        bits = sum(distribution(values, context) for phase in range(4)
                   for values, _ in groups(counts, phase, variant))
        result[variant] = round(bits + len(zlib.compress(context)) + 13)
    for tile in (16, 32, 64, 128):
        # Estimate a transmitted patch pedestal followed by one global residual model.
        rows, cols = counts.shape
        pad = np.pad(counts, ((0, -rows % tile), (0, -cols % tile)), mode="edge")
        blocks = pad.reshape(pad.shape[0] // tile, tile, pad.shape[1] // tile, tile)
        pedestal = np.rint(np.median(blocks, axis=(1, 3))).astype(np.int32)
        centered = (blocks - pedestal[:, None, :, None]).reshape(pad.shape)[:rows, :cols]
        table = bytearray()
        cost = distribution(centered, table)
        result[f"patch-{tile}"] = round(cost + len(zlib.compress(table))
                                      + len(zlib.compress(pedestal.astype(">i4").tobytes())) + 30)
    return result


def compare(pair):
    rows = {}
    preceding = None
    previous_sky = None
    for path in pair:
        _, counts, _, remainder = model_frame(bz2.decompress(path.read_bytes()))
        estimates = count_estimates(counts if preceding is None else counts[OVERLAP_ROWS:])
        offset, shape = geometry(remainder, calibration_layout(remainder))[1]
        sky = np.frombuffer(remainder, dtype=">u4", count=np.prod(shape), offset=offset).reshape(shape)
        metadata = {name: len(stream) for name, stream in metadata_candidates(remainder).items()}
        metadata["reference"] = len(zlib.compress(remainder))
        overlap = None
        if preceding is not None:
            residuals = counts[:OVERLAP_ROWS] - preceding
            equal = float(np.mean(residuals == 0))
            table = bytearray()
            entropy = distribution(residuals, table)
            overlap = {"equal": equal, "bytes": round(entropy + len(table) + 8),
                       "sky_rows_identical": int(np.all(sky[:22] == previous_sky[-22:], axis=1).sum())}
        rows[path.name] = {"counts": estimates, "metadata": metadata, "overlap": overlap}
        preceding = counts[-OVERLAP_ROWS:].copy()
        previous_sky = sky
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        for target in ("m51", "m101"):
            report[target] = {}
            for split, pairs in frame_pairs(args.source / target).items():
                frames = {name: row for result in pool.map(compare, pairs) for name, row in result.items()}
                summary = {key: {mode: sum(row[key][mode] for row in frames.values())
                                 for mode in next(iter(frames.values()))[key]}
                           for key in ("counts", "metadata")}
                report[target][split] = {"summary": summary, "frames": frames}
                print(target, split, len(frames), summary, flush=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
