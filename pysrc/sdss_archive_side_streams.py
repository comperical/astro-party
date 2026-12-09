"""Repack sky calibration and probability tables while preserving the pixel streams."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
import json
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic
from zipfile import ZipFile

import numpy as np

from sdss_archive_attribution import totals
from sdss_archive_collection import EXTENDED_PARTS, detector_streams, verify_collection, write_report
from sdss_archive_weights import REPORT as WEIGHT_REPORT, digest
from sdss_calibration_layout import candidates, metadata_contents
from sdss_detector_codec import HEADER, STRUCTURED_VERSION
from sdss_probability_tables import context_region, legacy_tables, pack_candidates, read_alphabets

STUDY = Path("side-stream-study")
COLLECTION = STUDY / "sdss-observations.zip"
REPORT = STUDY / "summary.json"


def shorter(old, choices):
    name, packed = min(choices, key=lambda choice: len(choice[1]), default=(None, old))
    return (None, old) if len(packed) >= len(old) else (name, packed)


def repack(payload):
    version, streams = detector_streams(payload)
    changes = {}
    if version != STRUCTURED_VERSION:
        return payload, changes
    metadata = streams["metadata"]
    if metadata[0] in range(4, 10):
        name, packed = shorter(metadata, candidates(metadata_contents(metadata)))
        if name is not None:
            streams["metadata"] = packed
            changes["metadata"] = (name, len(metadata) - len(packed))
    body = streams["counts"]
    region = context_region(body)
    if region is not None:
        start, count = region
        tables, end = legacy_tables(body, start, count)
        name, packed = shorter(body[start:end], pack_candidates(tables))
        if name is not None:
            streams["counts"] = bytes(body[:start]) + packed + bytes(body[end:])
            changes["tables"] = (name, end - start - len(packed))
    if not changes:
        return payload, changes
    output = payload[:1] + HEADER.pack(version, *map(len, streams.values())) + b"".join(streams.values())
    return output, changes


def equivalent(before, after):
    if before == after:
        return True
    version, old = detector_streams(before)
    revised, new = detector_streams(after)
    if before[:1] != after[:1] or version != revised or version != STRUCTURED_VERSION:
        return False
    if any(old[key] != new[key] for key in ("corrections", "overlap")):
        return False
    if old["metadata"] != new["metadata"] and metadata_contents(old["metadata"]) != metadata_contents(new["metadata"]):
        return False
    old_body, new_body = old["counts"], new["counts"]
    if old_body == new_body:
        return True
    old_region = context_region(old_body)
    new_region = context_region(new_body)
    if old_region is None or old_region != new_region:
        return False
    start, count = old_region
    old_tables, old_end = read_alphabets(old_body, start, count)
    new_tables, new_end = read_alphabets(new_body, start, count)
    return (old_body[:start] == new_body[:start] and old_body[old_end:] == new_body[new_end:]
            and all(np.array_equal(left, right) for left, right in zip(old_tables, new_tables, strict=True)))


def write_archive(baseline, destination, workers):
    if destination.resolve() == baseline.resolve() or workers < 1:
        raise ValueError("Use distinct archive paths and a positive worker count")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=destination.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    changes = {}
    try:
        with ZipFile(baseline) as before, ZipFile(pending, "w") as after, ThreadPoolExecutor(max_workers=workers) as pool:
            after.comment = before.comment
            names = iter(before.namelist())
            number = 0
            while batch := list(islice(names, 2 * workers)):
                for name, (payload, savings) in zip(batch, pool.map(repack, (before.read(name) for name in batch))):
                    after.writestr(name, payload)
                    if savings:
                        changes[name] = savings
                    number += 1
                if number % 200 == 0:
                    print(f"Repacked {number:,} entries", flush=True)
        with ZipFile(baseline) as before, ZipFile(pending) as after:
            if before.namelist() != after.namelist() or before.comment != after.comment:
                raise ValueError("Archive decoder order or shared weights changed")
            for name in before.namelist():
                if not equivalent(before.read(name), after.read(name)):
                    raise ValueError(f"Repacking changed the decoded input for {name}")
        if pending.stat().st_size >= baseline.stat().st_size:
            raise ValueError("Repacking did not reduce the full archive")
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)
    return changes


def attribution(atlas, report, changes):
    for key, target in atlas["targets"].items():
        cost = atlas["body_costs"][key]
        for path, frame in target["frames"].items():
            _, saved = changes.get(Path(path).stem, {}).get("tables", (None, 0))
            if saved:
                frame["count_body_bytes"] -= saved
                frame["storage"]["tables"] -= saved
                cost["summary"]["tables"] -= saved
                cost["by_band"][frame["band"]]["tables"] -= saved
        target["summary"] = totals(target["frames"].values())
        for band in target["by_band"]:
            target["by_band"][band] = totals(row for row in target["frames"].values() if row["band"] == band)
    atlas["total"] = totals(target["summary"] for target in atlas["targets"].values())
    atlas.update(collection=report["collection"], archive_bytes=report["total"]["archive_bytes"],
                 sha256=report["verification"]["sha256"], source_components=report["components"])
    if atlas["total"]["count_body_bytes"] != report["components"]["counts"]:
        raise ValueError("Packed count-body totals differ from the new report")
    return atlas


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Worker count must be positive")
    root = args.root.resolve()
    report = json.loads((root / WEIGHT_REPORT).read_text())
    atlas = json.loads((root / WEIGHT_REPORT.with_name("attribution.json")).read_text())
    baseline = root / report["collection"]
    archived_frames = report["total"]["frames"]
    if (report["total"]["verified_frames"] != archived_frames
            or atlas["sha256"] != report["verification"]["sha256"]
            or digest(baseline) != report["verification"]["sha256"]):
        raise ValueError("The baseline, verification, and measurements disagree")
    destination = root / COLLECTION
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".verify-", dir=destination.parent) as temporary:
        candidate = Path(temporary) / destination.name
        changes = write_archive(baseline, candidate, args.workers)
        print(f"Equivalent probability and calibration streams confirmed in {archived_frames:,} entries", flush=True)
        start = monotonic()
        frames = verify_collection(root, candidate, args.workers, datasets=EXTENDED_PARTS)
        if frames != archived_frames:
            raise ValueError("Decoded FITS coverage changed")
        seconds = round(monotonic() - start, 2)
        candidate_bytes = candidate.stat().st_size
        sha256 = digest(candidate)
        candidate.replace(destination)
    side_streams = {}
    for field, component in (("tables", "counts"), ("metadata", "metadata")):
        variants = Counter()
        bytes_saved = 0
        for values in changes.values():
            if field in values:
                label, saved = values[field]
                variants[label] += 1
                bytes_saved += saved
        side_streams[field] = {"frames": sum(variants.values()), "saved_bytes": bytes_saved, "variants": dict(variants)}
        report["components"][component] -= bytes_saved
    report["predecessor"] = report["collection"]
    report["collection"] = COLLECTION.as_posix()
    report["total"]["previous_bytes"] = report["total"]["archive_bytes"]
    report["total"]["archive_bytes"] = candidate_bytes
    report["components"]["zip"] = 0
    report["components"]["zip"] = report["total"]["archive_bytes"] - sum(report["components"].values())
    report["verification"] = {"seconds": seconds, "sha256": sha256,
                              "equivalent_payloads": frames, "directly_decoded_frames": frames}
    report["side_streams"] = side_streams
    write_report(root, attribution(atlas, report, changes), STUDY / "attribution.json")
    write_report(root, report, REPORT)
    print(report["total"], report["side_streams"], flush=True)


if __name__ == "__main__":
    main()
