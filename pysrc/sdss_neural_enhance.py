"""Keep only neural count streams that shrink an existing structured archive."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

from compress_sdss import OVERLAP_ROWS, frame_key
from sdss_detector_body import compact_table, estimate
from sdss_detector_codec import HEADER, STRUCTURED_VERSION, encode_plane, prepare
from sdss_detector_network import pack_weights, transform, unpack_weights
from sdss_detector_patches import INTERPOLATED, median_grid, pack_grid, predict_grid


def candidate(payload, path, weights, packed_weights):
    if payload[:1] not in (b"D", b"E"):
        return payload
    version, *lengths = HEADER.unpack_from(payload, 1)
    if version != STRUCTURED_VERSION:
        return payload
    offset = 1 + HEADER.size
    metadata, corrections, body, overlap = lengths
    body_start = offset + metadata + corrections
    body_end = body_start + body
    counts = prepare(path)[1]
    if counts is None:
        return payload
    if payload[:1] == b"E":
        counts = counts[OVERLAP_ROWS:]
    if min(counts.shape) < 2:
        return payload
    spacing = 32
    grid = median_grid(counts, spacing)
    predictor = predict_grid(grid, counts.shape, spacing, INTERPOLATED)
    delta = transform(counts, predictor, weights)
    side = b"N" + packed_weights + pack_grid(grid, spacing, INTERPOLATED)
    if len(side) + estimate(delta) >= body:
        return payload
    compressed = side + compact_table(encode_plane(delta))
    if len(compressed) >= body:
        return payload
    return (payload[:1] + HEADER.pack(version, metadata, corrections, len(compressed), overlap)
            + payload[offset:body_start] + compressed + payload[body_end:])


def enhance(baseline, source, archive, model, workers=4):
    destination = archive.resolve()
    if destination == baseline.resolve() or destination == model.resolve():
        raise ValueError("Use an archive path separate from the baseline and weights")
    if destination in (path.resolve() for path in source.glob("frame-*.fits.bz2")):
        raise ValueError("Archive path must be separate from the input frames")
    if workers <= 0:
        raise ValueError("Worker count must be positive")
    weights_blob = pack_weights(model)
    weights, _ = unpack_weights(weights_blob)
    archive.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=archive.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    try:
        with ZipFile(baseline) as old, ZipFile(pending, "w") as new, ThreadPoolExecutor(max_workers=workers) as pool:
            names = iter(old.namelist())
            selected = saved = processed = 0
            while batch := list(islice(names, workers)):
                for name in batch:
                    frame_key(name)
                entries = [(name, old.read(name)) for name in batch]

                def run(entry):
                    name, payload = entry
                    return candidate(payload, source / f"{name}.bz2", weights, weights_blob)

                for (name, original), payload in zip(entries, pool.map(run, entries)):
                    new.writestr(name, payload)
                    processed += 1
                    selected += len(payload) < len(original)
                    saved += len(original) - len(payload)
                    if processed % 40 == 0 or processed == len(old.infolist()):
                        print(f"Neural trial {processed}/{len(old.infolist())} frames · "
                              f"{selected} selected · {saved:,} bytes saved", flush=True)
            if not processed:
                raise ValueError("The structured archive is empty")
        pending.replace(archive)
    finally:
        pending.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    enhance(args.baseline, args.source, args.archive, args.weights, args.workers)


if __name__ == "__main__":
    main()
