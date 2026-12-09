"""Store one detector-network weight block in the ZIP comment."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic
from zipfile import ZipFile

from sdss_archive_collection import (
    EXTENDED_PARTS, EXTENDED_REPORT, detector_streams, source_frames, write_report,
)
from sdss_detector_codec import HEADER, STRUCTURED_VERSION
from sdss_detector_network import LENGTH, pack_weights, unpack_weights

COMMENT_TAG = b"SDSS detector weights\0"
REFERENCE = LENGTH.pack(0)
MODES = (b"N", b"G", b"A", b"J", b"K")
STUDY = Path("shared-model-study")
COLLECTION = STUDY / "sdss-observations.zip"
REPORT = STUDY / "summary.json"


def shared_weights(archive):
    if not archive.comment.startswith(COMMENT_TAG):
        return None
    weights = archive.comment[len(COMMENT_TAG):]
    _, end = unpack_weights(weights)
    if end != len(weights):
        raise ValueError("Invalid shared archive weight length")
    return weights


def weight_span(body):
    if body[:1] not in MODES:
        return None
    start = 2 if body[:1] == b"K" else 1
    end = start + LENGTH.size + LENGTH.unpack_from(body, start)[0]
    if end > len(body):
        raise ValueError("Truncated detector weight block")
    return start, end


def replace_weights(payload, weights, *, expand):
    version, streams = detector_streams(payload)
    if version != STRUCTURED_VERSION:
        return payload
    body = streams["counts"]
    span = weight_span(body)
    if span is None:
        return payload
    start, end = span
    before, after = (REFERENCE, weights) if expand else (weights, REFERENCE)
    if body[start:end] != before:
        return payload
    streams["counts"] = bytes(body[:start]) + after + bytes(body[end:])
    return payload[:1] + HEADER.pack(version, *map(len, streams.values())) + b"".join(streams.values())


def restore_entry(payload, weights):
    return replace_weights(payload, weights, expand=True) if weights is not None else payload


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def compact(prior, baseline, destination, weights):
    """Check every stored entry against the byte-for-byte verified predecessor."""
    if baseline.resolve() == destination.resolve():
        raise ValueError("Use a separate path for the shared archive")
    if (prior["total"]["verified_frames"] != prior["total"]["frames"]
            or baseline.stat().st_size != prior["total"]["archive_bytes"]
            or digest(baseline) != prior["verification"]["sha256"]):
        raise ValueError("The expanded baseline does not match its verification report")
    destination.parent.mkdir(parents=True, exist_ok=True)
    copy_sizes = {}
    with NamedTemporaryFile(dir=destination.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    try:
        with ZipFile(baseline) as before, ZipFile(pending, "w") as after:
            if before.comment:
                raise ValueError("The baseline already contains a ZIP comment")
            if len(before.infolist()) != prior["total"]["frames"]:
                raise ValueError("The baseline does not contain the reported number of frames")
            after.comment = COMMENT_TAG + weights
            for name in before.namelist():
                original = before.read(name)
                revised = replace_weights(original, weights, expand=False)
                after.writestr(name, revised)
                if len(revised) < len(original):
                    copy_sizes[name] = len(original) - len(revised)
        with ZipFile(baseline) as before, ZipFile(pending) as after:
            if before.namelist() != after.namelist():
                raise ValueError("Frame names or decoder order changed")
            effective = shared_weights(after)
            for name in after.namelist():
                if restore_entry(after.read(name), effective) != before.read(name):
                    raise ValueError(f"Shared weights changed the logical entry for {name}")
        if not copy_sizes or pending.stat().st_size >= baseline.stat().st_size:
            raise ValueError("The shared model did not reduce the complete archive length")
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)
    return copy_sizes


def adjusted_attribution(root, sizes, old_sum, report):
    from sdss_archive_attribution import totals

    atlas = json.loads((root / EXTENDED_REPORT.with_name("attribution.json")).read_text())
    if atlas["sha256"] != old_sum or atlas["collection"] != report["predecessor"]:
        raise ValueError("The prior attribution does not match the expanded baseline")
    for key, target in atlas["targets"].items():
        cost = atlas["body_costs"][key]
        for path, frame in target["frames"].items():
            removed = sizes.get(Path(path).stem, 0)
            if removed:
                frame["count_body_bytes"] -= removed
                frame["storage"]["weights"] -= removed
                cost["summary"]["weights"] -= removed
                cost["by_band"][frame["band"]]["weights"] -= removed
        target["summary"] = totals(target["frames"].values())
        for band in target["by_band"]:
            target["by_band"][band] = totals(row for row in target["frames"].values() if row["band"] == band)
    atlas["total"] = totals(target["summary"] for target in atlas["targets"].values())
    atlas.update(collection=report["collection"], archive_bytes=report["total"]["archive_bytes"],
                 sha256=report["verification"]["sha256"], source_components=report["components"])
    if atlas["total"]["count_body_bytes"] != report["components"]["counts"]:
        raise ValueError("Shared archive count-body costs do not add up")
    return atlas


def verify_sample(destination, root, inventory, sizes):
    """Exercise the decoder's ZIP entry point for independent and dependent chains."""
    from compress_sdss import verify

    count = 0
    for dataset in EXTENDED_PARTS:
        frame_paths = source_frames(root, dataset)
        names = [name for name in inventory if name in frame_paths]
        selected = next((index for index, name in enumerate(names) if name in sizes), None)
        if selected is None:
            continue
        first = selected
        with ZipFile(destination) as archive:
            while first > 0:
                with archive.open(names[first]) as stored:
                    if stored.read(1) not in (b"E", b"X", b"Y", b"S", b"U", b"W"):
                        break
                first -= 1
        count += verify(destination, root / dataset, names[first:selected + 1])
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    args = parser.parse_args()
    root = args.root.resolve()
    start = monotonic()
    prior = json.loads((root / EXTENDED_REPORT).read_text())
    baseline = root / prior["collection"]
    destination = root / COLLECTION
    weights = pack_weights(root / "codelength-study/patch-network-weights.npz")
    sizes = compact(prior, baseline, destination, weights)
    with ZipFile(destination) as stored:
        inventory = stored.namelist()
        model_bytes = len(stored.comment)
    verified_sample = verify_sample(destination, root, inventory, sizes)
    report = prior
    report["predecessor"] = report["collection"]
    report["collection"] = COLLECTION.as_posix()
    report["total"]["previous_bytes"] = report["total"]["archive_bytes"]
    report["total"]["archive_bytes"] = destination.stat().st_size
    report["components"]["counts"] -= sum(sizes.values())
    report["components"]["zip"] = 0
    report["components"]["shared_model"] = model_bytes
    report["components"]["zip"] = report["total"]["archive_bytes"] - sum(report["components"].values())
    old_sum = report["verification"]["sha256"]
    report["verification"] = {"seconds": round(monotonic() - start, 2), "sha256": digest(destination),
                              "equivalent_payloads": len(inventory), "baseline_sha256": old_sum,
                              "decoded_sample_frames": verified_sample}
    report["shared_weights"] = {"frame_copies_replaced": len(sizes), "bytes_removed": sum(sizes.values()),
                                "shared_bytes": model_bytes}
    atlas = adjusted_attribution(root, sizes, old_sum, report)
    write_report(root, atlas, STUDY / "attribution.json")
    write_report(root, report, REPORT)
    print(report["total"], report["shared_weights"], flush=True)


if __name__ == "__main__":
    main()
