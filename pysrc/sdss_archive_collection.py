"""Assemble and measure the lossless archive of the original SDSS frames."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import file_digest
from itertools import repeat
import json
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic
from zipfile import ZipFile

from compress_sdss import frame_key, verify
from sdss_detector_codec import HEADER, STRUCTURED_VERSION, VERSION

STUDY = Path("archive-study")
COLLECTION = STUDY / "sdss-observations.zip"
REPORT = STUDY / "summary.json"
RESIDUAL_STUDY = Path("residual-study")
REPACKED_COLLECTION = RESIDUAL_STUDY / COLLECTION.name
REPACKED_REPORT = RESIDUAL_STUDY / REPORT.name
NOISE_STUDY = Path("noise-study")
CONDITIONED_COLLECTION = NOISE_STUDY / COLLECTION.name
CONDITIONED_REPORT = NOISE_STUDY / REPORT.name
PYRAMID_STUDY = Path("pyramid-study")
PYRAMID_COLLECTION = PYRAMID_STUDY / COLLECTION.name
PYRAMID_REPORT = PYRAMID_STUDY / REPORT.name
PARTITION_STUDY = Path("partition-study")
PARTITIONED_COLLECTION = PARTITION_STUDY / COLLECTION.name
PARTITIONED_REPORT = PARTITION_STUDY / REPORT.name
STRIPE82 = "stripe82-m2"
STRIPE82_STUDY = Path("stripe82-archive")
STRIPE82_BASELINE = STRIPE82_STUDY / "stripe82-structured.zip"
STRIPE82_ARCHIVE = STRIPE82_STUDY / "stripe82-detector.zip"
EXTENDED_COLLECTION = STRIPE82_STUDY / COLLECTION.name
EXTENDED_REPORT = STRIPE82_STUDY / REPORT.name
REPACKED_PARTS = {key: RESIDUAL_STUDY / f"{label}-repacked.zip"
                  for key, label in ((".", "reference"), ("m51", "m51"), ("m101", "m101"))}
CONDITIONED_PARTS = {key: NOISE_STUDY / path.name.replace("repacked", "conditioned") for key, path in REPACKED_PARTS.items()}
PYRAMID_PARTS = {key: PYRAMID_STUDY / path.name.replace("repacked", "pyramid") for key, path in REPACKED_PARTS.items()}
PARTITIONED_PARTS = {key: PARTITION_STUDY / path.name.replace("pyramid", "partitioned") for key, path in PYRAMID_PARTS.items()}
EXTENDED_PARTS = {**PARTITIONED_PARTS, STRIPE82: STRIPE82_ARCHIVE}
PARTS = {
    ".": ("SDSS reference scan", (STUDY / "reference-refined.zip", STUDY / "reference-neural.zip", Path("sdss-range.zip"))),
    "m51": ("M51 & NGC 5195", (STUDY / "m51-refined.zip", Path("codelength-study/m51-structured-neural.zip"))),
    "m101": ("M101", (STUDY / "m101-refined.zip", Path("codelength-study/m101-structured-neural.zip"))),
}
BODY_MODELS = {
    b"C": "Causal count contexts", b"N": "Neural patch predictor", b"P": "Patch predictor",
    b"G": "Neural predictor with column-specific distributions",
    b"A": "Neural predictor with noise contexts",
    b"J": "Coarse-to-fine bright structure",
    b"K": "Coarse-to-fine with faint residual contexts",
    b"Z": "Compact global histogram", b"V": "Compact global histogram", b"R": "Global histogram",
}


def selected_archive(root, dataset):
    _, candidates = PARTS[dataset]
    return next((candidate for candidate in candidates if (root / candidate).is_file()), candidates[-1])


def detector_streams(payload):
    """Return the version and original byte slices of a detector payload."""
    if payload[:1] not in (b"D", b"E"):
        return None, None
    version, *lengths = HEADER.unpack_from(payload, 1)
    offset = 1 + HEADER.size
    if version not in (VERSION, STRUCTURED_VERSION) or offset + sum(lengths) != len(payload):
        raise ValueError("Invalid detector entry layout")
    streams = {}
    view = memoryview(payload)
    for key, length in zip(("metadata", "corrections", "counts", "overlap"), lengths):
        streams[key] = view[offset:offset + length]
        offset += length
    return version, streams


def describe_entry(payload):
    version, streams = detector_streams(payload)
    if streams is None:
        return ("Stored bzip2 stream" if payload[:1] == b"B" else "Previous spatial codec"), {"spatial": len(payload)}
    mode = "Global histogram" if version == VERSION else BODY_MODELS[bytes(streams["counts"][:1])]
    return mode, {"header": 1 + HEADER.size, **{name: len(value) for name, value in streams.items()}}


def source_frames(root, dataset):
    return {path.stem: path for path in (root / dataset).glob("frame-*.fits.bz2")}


def archive_pair(root, dataset, stage):
    if stage == "extended":
        return (STRIPE82_BASELINE, STRIPE82_ARCHIVE) if dataset == STRIPE82 else (
            PARTITIONED_PARTS[dataset], PARTITIONED_PARTS[dataset],
        )
    if stage == "partitioned":
        return PYRAMID_PARTS[dataset], PARTITIONED_PARTS[dataset]
    if stage == "pyramid":
        return CONDITIONED_PARTS[dataset], PYRAMID_PARTS[dataset]
    if stage == "conditioned":
        return REPACKED_PARTS[dataset], CONDITIONED_PARTS[dataset]
    baseline = selected_archive(root, dataset)
    if stage == "repacked":
        return baseline, REPACKED_PARTS[dataset]
    return PARTS[dataset][1][-1], baseline


def summarize_part(root, dataset, output=None, *, stage="initial"):
    label = "Stripe 82 · M2" if dataset == STRIPE82 else PARTS[dataset][0]
    prior, archive = archive_pair(root, dataset, stage)
    source = source_frames(root, dataset)
    by_band, components, modes = defaultdict(Counter), Counter(), Counter()
    with ZipFile(root / archive) as stored:
        names = stored.namelist()
        if set(names) != set(source) or len(names) != len(source):
            raise ValueError(f"Archive entries differ from the {label} source inventory")
        for info in stored.infolist():
            name = info.filename
            payload = stored.read(info)
            mode, streams = describe_entry(payload)
            modes[mode] += 1
            components.update(streams)
            band = frame_key(name)[2]
            by_band[band].update(frames=1, downloaded_bytes=source[name].stat().st_size,
                                 payload_bytes=len(payload))
            if output is not None:
                output.writestr(name, payload)
    archive_size = (root / archive).stat().st_size
    components["zip"] = archive_size - components.total()
    return {"label": label, "frames": len(source), "archive": archive.as_posix(), "modes": modes,
            "downloaded_bytes": sum(band["downloaded_bytes"] for band in by_band.values()),
            "previous_bytes": (root / prior).stat().st_size, "archive_bytes": archive_size,
            "components": components, "bands": by_band}


def summarize(root, archive=None, *, stage="initial"):
    datasets = EXTENDED_PARTS if stage == "extended" else PARTS
    inputs = {key: archive_pair(root, key, stage)[1] for key in datasets}
    available = [key for key, source in inputs.items() if (root / source).is_file()]
    targets = {}
    if archive is None:
        targets = {key: summarize_part(root, key, stage=stage) for key in available}
    else:
        if set(available) != set(datasets):
            raise ValueError("Every dataset needs an archive before building the collection")
        source = [name for key in datasets for name in source_frames(root, key)]
        if len(source) != len(set(source)):
            raise ValueError("The source datasets share FITS filenames")
        parts = {(root / path).resolve() for path in inputs.values()}
        sources = {path.resolve() for key in datasets for path in source_frames(root, key).values()}
        if archive.resolve() in parts | sources:
            raise ValueError("Use a collection path separate from the input files")
        archive.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=archive.parent, delete=False) as temporary:
            pending = Path(temporary.name)
        try:
            with ZipFile(pending, "w") as output:
                targets = {key: summarize_part(root, key, output, stage=stage) for key in datasets}
            pending.replace(archive)
        finally:
            pending.unlink(missing_ok=True)
    totals = Counter()
    components = Counter()
    for dataset in targets.values():
        totals.update({key: dataset[key] for key in ("frames", "downloaded_bytes", "previous_bytes", "archive_bytes")})
        components.update(dataset["components"])
    if archive is not None:
        combined_bytes = archive.stat().st_size
        components["zip"] += combined_bytes - totals["archive_bytes"]
        totals["archive_bytes"] = combined_bytes
        previous = {"partitioned": PYRAMID_COLLECTION, "pyramid": CONDITIONED_COLLECTION,
                    "conditioned": REPACKED_COLLECTION, "repacked": COLLECTION}.get(stage)
        if previous is not None and (root / previous).is_file():
            totals["previous_bytes"] = (root / previous).stat().st_size
        if stage == "extended" and (root / PARTITIONED_COLLECTION).is_file():
            totals["previous_bytes"] = (root / PARTITIONED_COLLECTION).stat().st_size + targets[STRIPE82]["previous_bytes"]
    return {"targets": targets, "total": totals, "components": components,
            "collection": archive.relative_to(root).as_posix() if archive else None}


def write_report(root, report, destination=REPORT):
    path = root / destination
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as temporary:
        pending = Path(temporary.name)
        try:
            json.dump(report, temporary, indent=2)
            temporary.write("\n")
        except (TypeError, ValueError, OSError):
            pending.unlink(missing_ok=True)
            raise
    pending.replace(path)


def verification_batches(archive, sources, workers):
    """Only divide at entries that begin an independent decoder chain."""
    with ZipFile(archive) as stored:
        entries = stored.infolist()
        if len(entries) != len(sources) or set(stored.namelist()) != sources:
            raise ValueError("Combined ZIP differs from the source inventory")
        groups = []
        for entry in entries:
            with stored.open(entry) as payload:
                mode = payload.read(1)
            if mode not in (b"E", b"X", b"Y", b"S", b"U", b"W") or not groups:
                groups.append([])
            groups[-1].append(entry)
    batches = [[] for _ in range(min(workers, len(groups)))]
    sizes = [0] * len(batches)
    for group in groups:
        index = min(range(len(batches)), key=sizes.__getitem__)
        batches[index].extend(entry.filename for entry in group)
        sizes[index] += sum(entry.file_size for entry in group)
    return batches


def verify_collection(root, archive, workers=1, *, datasets=PARTS):
    with TemporaryDirectory(prefix="sdss-verification-") as temporary:
        staged = Path(temporary)
        for key in datasets:
            for frame in source_frames(root, key).values():
                (staged / frame.name).symlink_to(frame.resolve())
        if workers == 1:
            return verify(archive, staged)
        sources = {path.stem for path in staged.iterdir()}
        batches = verification_batches(archive, sources, workers)
        with ProcessPoolExecutor(max_workers=workers) as pool:
            return sum(pool.map(verify, repeat(archive), repeat(staged), batches))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    versions = parser.add_mutually_exclusive_group()
    versions.add_argument("--repacked", action="store_const", dest="stage", const="repacked", help="Assemble or verify the repacked candidate")
    versions.add_argument("--conditioned", action="store_const", dest="stage", const="conditioned", help="Assemble or verify the noise-context candidate")
    versions.add_argument("--pyramid", action="store_const", dest="stage", const="pyramid", help="Assemble or verify the coarse-to-fine candidate")
    versions.add_argument("--partitioned", action="store_const", dest="stage", const="partitioned", help="Assemble or verify the faint-context candidate")
    versions.add_argument("--extended", action="store_const", dest="stage", const="extended",
                          help="Assemble or verify the collection including Stripe 82")
    parser.set_defaults(stage="initial")
    parser.add_argument("--workers", type=int, default=1, help="Parallel independent chains for verification")
    parser.add_argument("action", choices=("report", "assemble", "verify"))
    args = parser.parse_args()
    root = args.root.resolve()
    if args.workers < 1:
        parser.error("Worker count must be positive")
    collection, destination = {"extended": (EXTENDED_COLLECTION, EXTENDED_REPORT),
                               "partitioned": (PARTITIONED_COLLECTION, PARTITIONED_REPORT),
                               "repacked": (REPACKED_COLLECTION, REPACKED_REPORT),
                               "conditioned": (CONDITIONED_COLLECTION, CONDITIONED_REPORT),
                               "pyramid": (PYRAMID_COLLECTION, PYRAMID_REPORT),
                               "initial": (COLLECTION, REPORT)}[args.stage]
    archive = root / collection
    if args.action == "verify":
        report = json.loads((root / destination).read_text())
        if report.get("collection") != collection.as_posix() or report["total"]["archive_bytes"] != archive.stat().st_size:
            raise ValueError("The report does not describe the current combined archive")
        start = monotonic()
        datasets = EXTENDED_PARTS if args.stage == "extended" else PARTS
        frames = verify_collection(root, archive, args.workers, datasets=datasets)
        seconds = monotonic() - start
        if frames != report["total"]["frames"]:
            raise ValueError("Verified coverage differs from the report")
        report["total"]["verified_frames"] = frames
        for dataset in report["targets"].values():
            dataset["verified_frames"] = dataset["frames"]
        with archive.open("rb") as stored:
            report["verification"] = {"seconds": round(seconds, 2), "sha256": file_digest(stored, "sha256").hexdigest()}
    else:
        report = summarize(root, archive if args.action == "assemble" else None, stage=args.stage)
    write_report(root, report, destination)
    print(dict(report["total"]))


if __name__ == "__main__":
    main()
