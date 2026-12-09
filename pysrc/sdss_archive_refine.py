"""Refine structured archives with repeated calibrations and detector column contexts."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key, image_layout
from sdss_archive_collection import detector_streams
from sdss_detector_body import LENGTH, compact_table, decode_columns, estimate, expand_table, repack_body, repack_table
from sdss_detector_codec import HEADER, STRUCTURED_VERSION, decode_plane, encode_plane
from sdss_detector_network import LENGTH as WEIGHT_LENGTH, pack_weights, unpack_weights
from sdss_detector_patches import GRID_HEADER, unpack_grid
from sdss_detector_structure import decode_metadata, encode_referenced_metadata, repack_metadata


def encode_columns(body, shape):
    weight_end = 1 + WEIGHT_LENGTH.size + WEIGHT_LENGTH.unpack_from(body, 1)[0]
    _, _, grid_length = GRID_HEADER.unpack_from(body, weight_end)
    start = weight_end + GRID_HEADER.size + grid_length
    residual_stream = body[start:]
    residual = decode_plane(expand_table(residual_stream), shape)
    best_size = len(residual_stream)
    best = None
    for sections in (2, 4):
        if shape[1] < sections:
            continue
        columns = np.array_split(residual, sections, axis=1)
        overhead = 1 + sections * LENGTH.size
        if overhead + sum(estimate(part) for part in columns) < best_size:
            groups = [compact_table(encode_plane(part)) for part in columns]
            size = overhead + sum(map(len, groups))
            if size < best_size:
                best_size = size
                best = bytes([sections]) + b"".join(LENGTH.pack(len(group)) + group for group in groups)
    return body if best is None else b"G" + bytes(body[1:start]) + best


def encode_contexts(body, shape):
    from sdss_residual_context import MODE, pack_residuals

    weights, offset = unpack_weights(body[1:])
    pedestal, stream = unpack_grid(body[1 + offset:], shape)
    sections = stream[0] if body[:1] == b"G" else 1
    residuals = (decode_columns(stream, shape, decode_plane) if sections > 1
                 else decode_plane(expand_table(stream), shape))
    updated = pack_residuals(residuals, pedestal, weights, sections, len(stream))
    if updated is None or len(updated) >= len(stream):
        return body
    return MODE + bytes(body[1:len(body) - len(stream)]) + updated


def encode_pyramid(body, shape):
    from sdss_count_pyramid import MODE
    from sdss_detector_network import transform
    from sdss_residual_context import noise_scale, pack_pyramid, unpack_residuals

    if min(shape) < 4:
        return body
    weights, offset = unpack_weights(body[1:])
    pedestal, stream = unpack_grid(body[1 + offset:], shape)
    if body[:1] == b"A":
        counts, _, mean, _, sections, noise = unpack_residuals(stream, pedestal, weights, details=True)
    else:
        sections = stream[0] if body[:1] == b"G" else 1
        residual = (decode_columns(stream, shape, decode_plane) if sections > 1
                    else decode_plane(expand_table(stream), shape))
        counts = transform(residual, pedestal, weights, inverse=True)
        mean = counts - residual
        noise = noise_scale(residual)
    updated = pack_pyramid(counts, mean, pedestal, noise, sections, len(stream))
    if updated is None or len(updated) >= len(stream):
        return body
    return MODE + bytes(body[1:len(body) - len(stream)]) + updated


def encode_partitioned(body, shape):
    from sdss_residual_context import HEADER as CONTEXT_HEADER, PARTITIONED_MODE, pack_partitioned, unpack_residuals

    weights, offset = unpack_weights(body[1:])
    pedestal, stream = unpack_grid(body[1 + offset:], shape)
    mode = CONTEXT_HEADER.unpack_from(stream)[0]
    _, residuals, mean, labels, sections, noise = unpack_residuals(stream, pedestal, weights, details=True, pyramid=True)
    updated = pack_partitioned(residuals, labels, pedestal, mean, mode, sections, noise, len(stream))
    if updated is None:
        return body
    partition, coded = updated
    if len(coded) + 1 >= len(stream):
        return body
    return PARTITIONED_MODE + bytes([partition]) + bytes(body[1:len(body) - len(stream)]) + coded


def refine_entry(job, *, repack=False, contexts=False, pyramid=False, partitioned=False, model=None):
    payload, version, streams, original, previous = job
    if version != STRUCTURED_VERSION:
        return payload, 0, 0, 0
    metadata, body = streams["metadata"], streams["counts"]
    overlap = streams["overlap"]
    old_sizes = (len(metadata), len(body), len(overlap))
    if model is not None:
        from sdss_detector_models import select_body

        if previous is not None:
            try:
                metadata = encode_referenced_metadata(original, previous, metadata)
            except (KeyError, OSError, ValueError):
                pass
        metadata = repack_metadata(metadata, previous)
        _, height, width = image_layout(original)
        skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
        body = select_body(body, (height - skip, width), *model)
        overlap = repack_table(overlap)
    elif contexts or pyramid or partitioned:
        eligible = {encode_partitioned: (b"J",), encode_pyramid: (b"N", b"G", b"A"),
                    encode_contexts: (b"N", b"G")}
        encode = encode_partitioned if partitioned else encode_pyramid if pyramid else encode_contexts
        if body[:1] in eligible[encode]:
            _, height, width = image_layout(original)
            skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
            body = encode(body, (height - skip, width))
    elif repack:
        metadata = repack_metadata(metadata, previous)
        body = repack_body(body)
        overlap = repack_table(overlap)
    else:
        if previous is not None:
            try:
                metadata = encode_referenced_metadata(original, previous, metadata)
            except (KeyError, OSError, ValueError):
                pass
        if body[:1] == b"N":
            _, height, width = image_layout(original)
            skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
            body = encode_columns(body, (height - skip, width))
    sizes = (len(metadata), len(body), len(overlap))
    if sizes == old_sizes:
        return payload, 0, 0, 0
    pieces = metadata, streams["corrections"], body, overlap
    new = payload[:1] + HEADER.pack(version, *map(len, pieces)) + b"".join(pieces)
    return (new, *(old - current for old, current in zip(old_sizes, sizes)))


def refine(baseline, archive, workers=4, *, repack=False, contexts=False, pyramid=False,
           partitioned=False, weights_path=None):
    if archive.resolve() == baseline.resolve() or workers < 1:
        raise ValueError("Use separate archive paths and a positive worker count")
    archive.parent.mkdir(parents=True, exist_ok=True)
    model = None
    if weights_path is not None:
        packed = pack_weights(weights_path)
        model = unpack_weights(packed)[0], packed
    with NamedTemporaryFile(dir=archive.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    last_key = last_metadata = None
    processed = calibration_saved = body_saved = overlap_saved = calibration_frames = body_frames = 0
    try:
        with ZipFile(baseline) as old, ZipFile(pending, "w") as new, ThreadPoolExecutor(max_workers=workers) as pool:
            entries = iter(old.infolist())
            while batch := list(islice(entries, workers)):
                jobs = []
                for entry in batch:
                    key = frame_key(entry.filename)
                    payload = old.read(entry)
                    version, streams = detector_streams(payload)
                    reference = last_metadata if payload[:1] == b"E" and last_key == (*key[:3], key[3] - 1) else None
                    if version == STRUCTURED_VERSION:
                        metadata = decode_metadata(streams["metadata"], reference)
                    else:
                        metadata = None
                    jobs.append((payload, version, streams, metadata, reference))
                    last_key, last_metadata = key, metadata
                refined = pool.map(lambda job: refine_entry(
                    job, repack=repack, contexts=contexts, pyramid=pyramid, partitioned=partitioned, model=model,
                ), jobs)
                for entry, (payload, calibration, counts, overlap) in zip(batch, refined):
                    new.writestr(entry.filename, payload)
                    processed += 1
                    calibration_saved += calibration
                    body_saved += counts
                    overlap_saved += overlap
                    calibration_frames += calibration > 0
                    body_frames += counts > 0
                    if processed % 80 == 0 or processed == len(old.infolist()):
                        print(f"{processed}/{len(old.infolist())} · calibration {calibration_saved:,} bytes in "
                              f"{calibration_frames} frames · count bodies {body_saved:,} bytes in {body_frames} frames"
                              f" · overlap {overlap_saved:,} bytes", flush=True)
            if not processed:
                raise ValueError("Cannot refine an empty archive")
        pending.replace(archive)
    finally:
        pending.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--repack", action="store_true", help="Use FITS templates and delta-coded count alphabets")
    modes.add_argument("--contexts", action="store_true", help="Condition neural residuals on predicted brightness and local contrasts")
    modes.add_argument("--pyramid", action="store_true", help="Predict bright structure in coarse-to-fine detector order")
    modes.add_argument("--partitioned", action="store_true", help="Subdivide faint residuals using decoder-known structure")
    modes.add_argument("--detector-models", type=Path, metavar="WEIGHTS",
                       help="Compare learned detector models and compact side streams in one pass")
    args = parser.parse_args()
    refine(args.baseline, args.archive, args.workers, repack=args.repack, contexts=args.contexts,
           pyramid=args.pyramid, partitioned=args.partitioned, weights_path=args.detector_models)


if __name__ == "__main__":
    main()
