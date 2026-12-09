"""Pack SDSS FITS frames losslessly using their embedded detector calibration."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from itertools import islice
from pathlib import Path
import struct
from tempfile import NamedTemporaryFile
from zipfile import ZipFile
import zlib

import constriction
import numpy as np

from compress_sdss import OVERLAP_ROWS, extract, frame_key, image_layout, verify
from sdss_detector_model import COUNT_MAX, COUNT_MIN, calibration, defects, model_frame, predict_words

MODES = (b"D", b"E")
HEADER = struct.Struct(">BIIII")
VERSION = 1
STRUCTURED_VERSION = 2
SYMBOL_COUNT = struct.Struct(">I")


def encode_plane(counts):
    flat = counts.ravel()
    low = int(flat.min())
    ranks = flat - low
    dense = np.bincount(ranks)
    present = np.flatnonzero(dense)
    weights = dense[present]
    table = np.column_stack((present + low, weights)).astype(">i4").tobytes()
    if present.size == 1:
        coded = b""
    else:
        lookup = np.empty(dense.size, dtype=np.int32)
        lookup[present] = np.arange(present.size, dtype=np.int32)
        encoder = constriction.stream.queue.RangeEncoder()
        model = constriction.stream.model.Categorical(weights.astype(np.float32), perfect=False)
        encoder.encode(lookup[ranks], model)
        coded = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return SYMBOL_COUNT.pack(present.size) + table + coded


def decode_plane(data, shape):
    if len(data) < SYMBOL_COUNT.size:
        raise ValueError("Missing detector-count alphabet")
    size = SYMBOL_COUNT.unpack_from(data)[0]
    length = shape[0] * shape[1]
    offset = SYMBOL_COUNT.size + size * 8
    if not 0 < size <= length or offset > len(data) or (len(data) - offset) % 4:
        raise ValueError("Invalid detector-count stream layout")
    values, weights = np.frombuffer(data[SYMBOL_COUNT.size:offset], dtype=">i4").reshape(-1, 2).T
    if (weights <= 0).any() or weights.sum() != length or (values[1:] <= values[:-1]).any():
        raise ValueError("Invalid detector-count alphabet")
    if size == 1:
        if offset != len(data):
            raise ValueError("Unexpected symbols in constant count stream")
        return np.full(shape, values[0], dtype=np.int32)
    decoder = constriction.stream.queue.RangeDecoder(
        np.frombuffer(data[offset:], dtype="<u4").astype(np.uint32, copy=False)
    )
    model = constriction.stream.model.Categorical(weights.astype(np.float32), perfect=False)
    return values[decoder.decode(model, length)].reshape(shape).astype(np.int32)


def prepare(path):
    source = path.read_bytes()
    original = bz2.decompress(source)
    # A future frame variant without the calibration extensions still has a raw option.
    try:
        words, counts, predicted, remainder = model_frame(original)
    except (KeyError, OSError, ValueError):
        return source, None, b"", b"", b""
    _, corrections = defects(words, predicted)
    return source, counts, zlib.compress(remainder), zlib.compress(corrections), remainder


def pack_frame(prepared, predecessor, name=None, *, structured=False, model=None):
    source, counts, remainder, corrections, raw_metadata = prepared
    if counts is None:
        return b"B" + source, None
    if (predecessor is None or counts.shape[0] <= OVERLAP_ROWS
            or predecessor.shape != (OVERLAP_ROWS, counts.shape[1])):
        mode = MODES[0]
        skip_rows = 0
        overlap = b""
    else:
        mode = MODES[1]
        skip_rows = OVERLAP_ROWS
        overlap = encode_plane(counts[:OVERLAP_ROWS] - predecessor)

    body = counts[skip_rows:]
    content = encode_plane(body)
    streams = remainder, corrections, content, overlap
    payload = mode + HEADER.pack(VERSION, *map(len, streams)) + b"".join(streams)
    if structured and min(body.shape) >= 2:
        from sdss_detector_body import choose_body, compact_table
        from sdss_detector_structure import encode_metadata

        modeled_metadata = encode_metadata(raw_metadata, remainder)
        modeled_body = choose_body(body, content, raw_metadata, skip_rows, name, model)
        modeled_overlap = compact_table(overlap) if overlap else b""
        refined = modeled_metadata, corrections, modeled_body, modeled_overlap
        candidate = mode + HEADER.pack(STRUCTURED_VERSION, *map(len, refined)) + b"".join(refined)
        if len(candidate) < len(payload):
            payload = candidate
    if len(payload) >= len(source) + 1:
        return b"B" + source, None
    return payload, counts[-OVERLAP_ROWS:].copy()


def decode_frame(payload, predecessor, previous_data=None):
    version, *lengths = HEADER.unpack_from(payload)
    if version not in (VERSION, STRUCTURED_VERSION) or sum(lengths) + HEADER.size != len(payload):
        raise ValueError("Invalid detector codec header")
    offset = HEADER.size
    streams = []
    for length in lengths:
        streams.append(payload[offset:offset + length])
        offset += length
    if version == STRUCTURED_VERSION:
        from sdss_detector_body import decode_body, expand_table
        from sdss_detector_structure import DEPENDENT_METADATA, decode_metadata, metadata_mode

        reference = None
        if metadata_mode(streams[0]) in DEPENDENT_METADATA and predecessor is not None and previous_data is not None:
            start, height, width = image_layout(previous_data)
            reference = previous_data[:start] + previous_data[start + height * width * 4:]
        remainder = decode_metadata(streams[0], reference)
        decode_content = decode_body
        if streams[3]:
            streams[3] = expand_table(streams[3])
    else:
        remainder = zlib.decompress(streams[0])
        decode_content = decode_plane
    start, rows, width = image_layout(remainder)
    overlap = bool(streams[3])
    if overlap != (predecessor is not None):
        raise ValueError("Unexpected detector overlap reference")
    if overlap:
        if predecessor.shape != (OVERLAP_ROWS, width) or rows <= OVERLAP_ROWS:
            raise ValueError("Detector overlap shape mismatch")
        upper = decode_plane(streams[3], predecessor.shape)
        # Accumulate in wide integers before validating the specified count range.
        upper = upper.astype(np.int64) + predecessor
        lower = decode_content(streams[2], (rows - OVERLAP_ROWS, width))
        counts = np.concatenate((upper, lower))
    else:
        counts = decode_content(streams[2], (rows, width))
    if counts.min() < COUNT_MIN or counts.max() > COUNT_MAX:
        raise ValueError("Detector count out of range")

    scale, sky = calibration(remainder, counts.shape)
    words = predict_words(counts, scale, sky)
    corrections = zlib.decompress(streams[1])
    size, extra = divmod(len(corrections), 8)
    if extra or size > words.size:
        raise ValueError("Invalid detector exception stream size")
    if size:
        gaps, original = np.frombuffer(corrections, dtype=">u4").reshape(2, size)
        indices = np.cumsum(gaps, dtype=np.int64) - 1
        if np.any(gaps == 0) or indices[-1] >= words.size:
            raise ValueError("Invalid detector exception position")
        words.ravel()[indices] = original
    return remainder[:start] + words.tobytes() + remainder[start:], counts[-OVERLAP_ROWS:].astype(np.int32)


def pack(source, archive, workers=4, *, structured=False, model=None):
    if workers < 1:
        raise ValueError("Worker count must be positive")
    paths = sorted(source.glob("frame-*.fits.bz2"), key=lambda path: frame_key(path.stem))
    if not paths:
        raise ValueError(f"No SDSS FITS frames in {source}")
    if archive.resolve() in (path.resolve() for path in paths):
        raise ValueError("Archive path must be separate from the input frames")
    archive.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=archive.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    previous_key, previous_counts = None, None
    modes = {b"B": 0, **dict.fromkeys(MODES, 0)}
    try:
        with ZipFile(pending, "w") as output, ThreadPoolExecutor(max_workers=workers) as pool:
            remaining = iter(paths)
            index = 0
            while batch := list(islice(remaining, workers)):
                prepared = list(pool.map(prepare, batch))
                keys = [frame_key(path.stem) for path in batch]
                trial_key, trial_counts = previous_key, previous_counts
                references = []
                for key, item in zip(keys, prepared):
                    references.append(trial_counts if trial_key == (*key[:3], key[3] - 1) else None)
                    trial_key = key
                    trial_counts = item[1][-OVERLAP_ROWS:] if item[1] is not None else None

                def encode_one(job):
                    path, item, reference = job
                    return pack_frame(item, reference, path.stem, structured=structured, model=model)

                packed = pool.map(encode_one, zip(batch, prepared, references))
                for path, key, item, reference, (payload, tail) in zip(batch, keys, prepared, references, packed):
                    # A raw fallback invalidates the tentative reference for the next entry.
                    if reference is not None and previous_counts is None:
                        payload, tail = encode_one((path, item, None))
                    previous_counts = tail
                    output.writestr(path.stem, payload)
                    modes[payload[:1]] += 1
                    previous_key = key
                    index += 1
                    if index % 40 == 0 or index == len(paths):
                        print(f"Packed {index}/{len(paths)} frames", flush=True)
        pending.replace(archive)
    finally:
        pending.unlink(missing_ok=True)
    return modes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    encode_cmd = commands.add_parser("pack")
    encode_cmd.add_argument("--source", type=Path, required=True)
    encode_cmd.add_argument("--archive", type=Path, required=True)
    encode_cmd.add_argument("--workers", type=int, default=4)
    encode_cmd.add_argument("--structured", action="store_true")
    encode_cmd.add_argument("--scene", type=Path, help="Optional fitted scene for structured patch prediction")
    verify_cmd = commands.add_parser("verify")
    verify_cmd.add_argument("--source", type=Path, required=True)
    verify_cmd.add_argument("--archive", type=Path, required=True)
    extract_cmd = commands.add_parser("extract")
    extract_cmd.add_argument("--archive", type=Path, required=True)
    extract_cmd.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "pack":
        if args.scene and not args.structured:
            parser.error("--scene requires --structured")
        model = json.loads(args.scene.read_text()) if args.scene else None
        modes = pack(args.source, args.archive, args.workers, structured=args.structured, model=model)
        print(f"{args.archive.stat().st_size:,} bytes, mode counts {modes}")
    elif args.command == "verify":
        verify(args.archive, args.source)
    else:
        count = extract(args.archive, args.output)
        print(f"Extracted {count} FITS frames")


if __name__ == "__main__":
    main()
