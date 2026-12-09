"""Attribute an SDSS archive's ideal residual codelength to signal levels."""

import argparse
import bz2
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from hashlib import file_digest
from itertools import islice
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key, image_layout
from sdss_archive_collection import (
    EXTENDED_REPORT, PARTITIONED_REPORT, PYRAMID_REPORT, detector_streams, source_frames, write_report,
)
from sdss_detector_body import body_diagnostics, body_storage
from sdss_detector_codec import STRUCTURED_VERSION
from sdss_noise_metrics import SIGNAL_EDGES, brightness_bins, central_width, ideal_information

LEVELS = len(SIGNAL_EDGES) - 1


def measure(frame):
    path, payload = frame
    version, streams = detector_streams(payload)
    if version != STRUCTURED_VERSION:
        raise ValueError(f"Count attribution requires a structured body in {path.name}")
    with bz2.open(path, "rb") as source:
        _, height, width = image_layout(source.read(28800))
    if payload[:1] == b"E":
        height -= OVERLAP_ROWS
    residual, prediction, groups, _, _ = body_diagnostics(streams["counts"], (height, width))
    information = ideal_information(residual, groups)
    sigma = central_width(residual)
    codes = brightness_bins(prediction, max(0.5, sigma)).ravel()
    pixels = np.bincount(codes, minlength=LEVELS)
    bits = np.bincount(codes, weights=information.ravel(), minlength=LEVELS)
    run, _, band, _ = frame_key(path.stem)
    return {"band": band, "run": int(run), "pixels": pixels.tolist(), "bits": bits.tolist(),
            "count_body_bytes": len(streams["counts"]), "sigma": sigma, "storage": body_storage(streams["counts"])}


def totals(rows):
    pixels = np.zeros(LEVELS, dtype=np.int64)
    bits = np.zeros(LEVELS, dtype=np.float64)
    frames = body_bytes = 0
    for row in rows:
        frames += row.get("frames", 1)
        body_bytes += row["count_body_bytes"]
        pixels += np.asarray(row["pixels"], dtype=np.int64)
        bits += np.asarray(row["bits"], dtype=np.float64)
    return {"frames": frames, "pixels": pixels.tolist(), "bits": bits.tolist(), "count_body_bytes": body_bytes}


def prior_measurements(root, report_path):
    """Use cached ideal costs only when they describe the verified prior ZIP."""
    if report_path is None:
        return None, None
    try:
        manifest = json.loads((root / report_path).read_text())
        atlas = json.loads((root / report_path.with_name("attribution.json")).read_text())
        archive = root / manifest["collection"]
        if (atlas["collection"] != manifest["collection"]
                or atlas["archive_bytes"] != archive.stat().st_size
                or atlas["sha256"] != manifest["verification"]["sha256"]
                or manifest["total"]["verified_frames"] != manifest["total"]["frames"]):
            return None, None
        with archive.open("rb") as source:
            if file_digest(source, "sha256").hexdigest() != atlas["sha256"]:
                return None, None
    except (OSError, KeyError, ValueError):
        return None, None
    return archive, atlas


def archive_account(root, manifest, workers, prior=None):
    targets = {}
    costs = {}
    collection = root / manifest["collection"]
    if collection.stat().st_size != manifest["total"]["archive_bytes"]:
        raise ValueError("Combined archive size differs from manifest")
    with ZipFile(collection) as archive:
        combined = {item.filename: (item.file_size, item.CRC) for item in archive.infolist()}
        if len(combined) != manifest["total"]["frames"] or len(archive.infolist()) != len(combined):
            raise ValueError("Combined archive frame inventory differs from manifest")
    prior_archive, prior_atlas = prior_measurements(root, prior)
    with ExitStack() as resources:
        pool = resources.enter_context(ThreadPoolExecutor(max_workers=workers))
        previous = resources.enter_context(ZipFile(prior_archive)) if prior_archive else None
        prior_names = set(previous.namelist()) if previous else set()
        for key, data in manifest["targets"].items():
            source = source_frames(root, key)
            archive_path = root / data["archive"]
            if archive_path.stat().st_size != data["archive_bytes"]:
                raise ValueError(f"Archive size differs from manifest for {key}")
            rows = {}
            parts = defaultdict(Counter)
            cached = prior_atlas["targets"].get(key, {}).get("frames", {}) if prior_atlas else {}
            with ZipFile(archive_path) as archive:
                names = archive.namelist()
                if len(names) != data["frames"] or set(names) != set(source) or len(names) != len(set(names)):
                    raise ValueError(f"Archive coverage differs from source for {key}")
                if any(combined.get(entry.filename) != (entry.file_size, entry.CRC) for entry in archive.infolist()):
                    raise ValueError(f"Dataset {key} differs from combined archive")
                entries = iter(names)
                reused = 0
                while chunk := list(islice(entries, 2 * workers)):
                    batch, pending_names, jobs = {}, [], []
                    for name in chunk:
                        path = source[name]
                        old = cached.get(path.relative_to(root).as_posix())
                        payload = archive.read(name)
                        if old and name in prior_names and previous.read(name) == payload:
                            _, streams = detector_streams(payload)
                            batch[name] = {**old, "run": int(frame_key(name)[0]),
                                           "storage": body_storage(streams["counts"])}
                            reused += 1
                        else:
                            jobs.append((path, payload))
                            pending_names.append(name)
                    batch.update(zip(pending_names, pool.map(measure, jobs)))
                    for name in chunk:
                        result = batch[name]
                        rows[source[name].relative_to(root).as_posix()] = result
                        parts[result["band"]].update(result["storage"])
            summary = totals(rows.values())
            if summary["count_body_bytes"] != data["components"]["counts"]:
                raise ValueError(f"Measured count-body codelength differs from manifest for {key}")
            bands = sorted({entry["band"] for entry in rows.values()}, key="ugriz".index)
            targets[key] = {"label": data["label"], "summary": summary, "frames": rows,
                            "by_band": {band: totals(row for row in rows.values() if row["band"] == band) for band in bands}}
            costs[key] = {"summary": sum(parts.values(), Counter()), "by_band": dict(parts)}
            print(key, summary["frames"], f'{sum(summary["pixels"]):,} pixels',
                  f'{sum(summary["bits"]):.0f} estimated bits', f'{reused} prior frame measurements reused', flush=True)
    total = totals(item["summary"] for item in targets.values())
    if total["frames"] != manifest["total"]["frames"] or total["count_body_bytes"] != manifest["components"]["counts"]:
        raise ValueError("Combined measured archive codelength differs from manifest")
    with collection.open("rb") as stream:
        checksum = file_digest(stream, "sha256").hexdigest()
    return {"collection": manifest["collection"], "archive_bytes": manifest["total"]["archive_bytes"],
            "sha256": checksum,
            "source_components": manifest["components"], "targets": targets, "total": total, "body_costs": costs,
            "thresholds": [float(value) if np.isfinite(value) else None for value in SIGNAL_EDGES]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--manifest", type=Path, default=PYRAMID_REPORT)
    parser.add_argument("--output", type=Path, default=PYRAMID_REPORT.with_name("attribution.json"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Worker count must be positive")
    root = args.root.resolve()
    manifest = json.loads((root / args.manifest).read_text())
    prior = PARTITIONED_REPORT if args.manifest == EXTENDED_REPORT else None
    report = archive_account(root, manifest, args.workers, prior=prior)
    write_report(root, report, args.output)


if __name__ == "__main__":
    main()
