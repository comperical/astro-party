"""Price shared compression of the empirical alphabets within each count body."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import json
from pathlib import Path
from zipfile import ZipFile
from compress_sdss import frame_key
from sdss_archive_collection import detector_streams, source_frames, write_report
from sdss_archive_weights import REPORT
from sdss_probability_tables import context_region, legacy_tables, pack_candidates


def measure(body):
    region = context_region(body)
    if region is None:
        return None
    start, count = region
    tables, end = legacy_tables(body, start, count)
    return {
        "tables": len(tables), "nonempty": sum(item is not None for item in tables), "current": end - start,
        **{name: len(packed) for name, packed in pack_candidates(tables)},
    }


def read_body(archive, name):
    _, streams = detector_streams(archive.read(name))
    return streams["counts"]


def report(root, workers):
    baseline = json.loads((root / REPORT).read_text())
    output = {}
    with ZipFile(root / baseline["collection"]) as archive, ThreadPoolExecutor(max_workers=workers) as pool:
        for dataset in baseline["targets"]:
            frames = source_frames(root, dataset)
            rows = {}
            names = iter(frames)
            while batch := list(islice(names, workers * 4)):
                results = pool.map(measure, (read_body(archive, name) for name in batch))
                rows.update((name, row) for name, row in zip(batch, results) if row is not None)
            totals = Counter()
            per_band = defaultdict(Counter)
            net = Counter()
            for name, row in rows.items():
                savings = max(0, row["current"] - min(row[key] for key in ("deflate", "lzma", "delta-deflate", "delta-lzma")))
                totals.update(row)
                band = frame_key(name)[2]
                per_band[band].update(row)
                net[band] += savings
            print(dataset, len(rows), dict(totals), "per-body savings", sum(net.values()), flush=True)
            output[dataset] = {"summary": dict(totals), "frames": rows, "by_band": dict(per_band),
                               "selected_savings": dict(net)}
    return {"baseline": baseline["collection"], "sha256": baseline["verification"]["sha256"], "targets": output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    output = report(args.root, args.workers)
    write_report(args.root, output, Path("probability-table-study/screen.json"))


if __name__ == "__main__":
    main()
