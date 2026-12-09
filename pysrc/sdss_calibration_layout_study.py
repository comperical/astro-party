"""Measure exact alternative byte layouts of the archived SDSS calibration meshes."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from zipfile import ZipFile

from sdss_archive_collection import write_report
from sdss_archive_weights import REPORT
from sdss_detector_codec import HEADER
from sdss_calibration_layout import candidates, metadata_contents
from sdss_quantized_preimage_study import selections

def read_metadata(archive, name):
    with archive.open(name) as entry:
        entry.read(1)
        _, length, *_ = HEADER.unpack(entry.read(HEADER.size))
        return entry.read(length)


def measure(payload):
    if payload[0] not in range(4, 10):
        return None
    source = metadata_contents(payload)
    result = {"current": len(payload)}
    for name, packed in candidates(source):
        if metadata_contents(packed) != source:
            raise ValueError("Sky calibration metadata failed to round trip")
        result[name] = len(packed)
    return result


def report(root, workers):
    manifest = json.loads((root / REPORT).read_text())
    output = {}
    with ZipFile(root / manifest["collection"]) as archive, ThreadPoolExecutor(max_workers=workers) as pool:
        for dataset in manifest["targets"]:
            output[dataset] = {}
            for split, files in selections(root, dataset).items():
                names = [path.stem for path in files]
                rows = {name: costs for name, costs in zip(names, pool.map(measure, (read_metadata(archive, name)
                                                                                  for name in names))) if costs}
                total = Counter()
                savings = 0
                for row in rows.values():
                    total.update(row)
                    savings += row["current"] - min(row.values())
                output[dataset][split] = {"frames": rows, "summary": dict(total), "selected_savings": savings}
                print(dataset, split, len(rows), dict(total), "per-frame savings", savings, flush=True)
    return {"baseline": manifest["collection"], "sha256": manifest["verification"]["sha256"], "targets": output}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    output = report(args.root, args.workers)
    write_report(args.root, output, Path("calibration-layout-study/screen.json"))


if __name__ == "__main__":
    main()
