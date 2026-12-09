"""Lossless SDSS FITS archives using adjacent overlaps and local palettes."""

import bz2
import re
import struct
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZipFile

import numpy as np

FRAME_NAME = re.compile(r"frame-([ugriz])-(\d{6})-(\d)-(\d{4})\.fits")
OVERLAP_ROWS = 128
FITS_BLOCK = 2880
CARD_SIZE = 80
PALETTE_HEADER = struct.Struct(">HHIII")
PALETTE_ESCAPE = 255
TILE_SHAPES = {"u": (32, 64), "g": (16, 32), "r": (32, 64),
               "i": (16, 32), "z": (16, 64)}


def image_layout(data):
    header = {}
    for offset in range(0, len(data), CARD_SIZE):
        card = bytes(data[offset:offset + CARD_SIZE])
        key = card[:8].strip()
        if key == b"END":
            start = (offset // FITS_BLOCK + 1) * FITS_BLOCK
            break
        if card[8:10] == b"= ":
            header[key] = card[10:].split(b"/", 1)[0].strip()
    else:
        raise ValueError("FITS header has no END card")
    if header.get(b"BITPIX") != b"-32" or header.get(b"NAXIS") != b"2":
        raise ValueError("Expected a two-dimensional 32-bit float FITS image")
    width, height = (int(header[key]) for key in (b"NAXIS1", b"NAXIS2"))
    if width <= 0 or height < OVERLAP_ROWS:
        raise ValueError("Invalid FITS image dimensions")
    return start, height, width


def image(data):
    """Return the primary image as integer words, preserving every pixel bit."""
    start, height, width = image_layout(data)
    return np.frombuffer(data, dtype=">u4", count=width * height, offset=start).reshape(
        height, width
    )


def frame_key(name):
    match = FRAME_NAME.fullmatch(name)
    if match is None:
        raise ValueError(f"Invalid SDSS frame name: {name}")
    band, run, camera, field = match.groups()
    return run, camera, band, int(field)


def overlap_transform(data, reference_rows):
    transformed = bytearray(data)
    pixels = image(transformed)[:OVERLAP_ROWS]
    if pixels.shape != reference_rows.shape:
        raise ValueError("Reference rows do not match the target image")
    np.bitwise_xor(pixels, reference_rows, out=pixels)
    return transformed


def tiles(pixels, tile_height, tile_width):
    height, width = pixels.shape
    for row in range(0, height, tile_height):
        for column in range(0, width, tile_width):
            yield pixels[row:row + tile_height, column:column + tile_width]


def palette_encode(data, skip_rows, tile_height, tile_width):
    start, height, width = image_layout(data)
    start += skip_rows * width * 4
    end = start + (height - skip_rows) * width * 4
    palettes, common, rare = bytearray(), bytearray(), bytearray()
    for tile in tiles(image(data)[skip_rows:], tile_height, tile_width):
        values, inverse, counts = np.unique(tile, return_inverse=True, return_counts=True)
        order = np.argsort(-counts, kind="stable")
        ranks = np.argsort(order)[inverse]
        palettes.extend(struct.pack(">H", len(values)))
        palettes.extend(values[order].astype(">u4").tobytes())
        common.extend(np.minimum(ranks, PALETTE_ESCAPE).astype("u1").tobytes())
        rare.extend(ranks[ranks >= PALETTE_ESCAPE].astype(">u2").tobytes())
    remainder = bz2.compress(struct.pack(">I", len(palettes)) + palettes + data[:start] + data[end:])
    common_stream = bz2.compress(common)
    rare_stream = bz2.compress(rare)
    return (
        PALETTE_HEADER.pack(tile_height, tile_width, len(remainder),
                            len(common_stream), len(rare_stream))
        + remainder + common_stream + rare_stream
    )


def palette_decode(payload, skip_rows):
    tile_height, tile_width, remainder_size, common_size, rare_size = PALETTE_HEADER.unpack_from(payload)
    if not tile_height or not tile_width:
        raise ValueError("Invalid palette tile dimensions")
    remainder_end = PALETTE_HEADER.size + remainder_size
    common_end = remainder_end + common_size
    if common_end + rare_size != len(payload):
        raise ValueError("Invalid palette stream lengths")
    metadata = bz2.decompress(payload[PALETTE_HEADER.size:remainder_end])
    palette_end = 4 + struct.unpack_from(">I", metadata)[0]
    remainder = metadata[palette_end:]
    start, height, width = image_layout(remainder)
    start += skip_rows * width * 4
    ranks = np.frombuffer(bz2.decompress(payload[remainder_end:common_end]), dtype="u1")
    ranks = ranks.astype(">u2")
    if ranks.size != (height - skip_rows) * width:
        raise ValueError("Invalid palette image dimensions")
    rare = np.frombuffer(bz2.decompress(payload[common_end:]), dtype=">u2")
    escapes = ranks == PALETTE_ESCAPE
    if np.count_nonzero(escapes) != rare.size:
        raise ValueError("Invalid palette escape count")
    ranks[escapes] = rare
    pixels = np.empty((height - skip_rows, width), dtype=">u4")
    rank_offset, palette_offset = 0, 4
    for tile in tiles(pixels, tile_height, tile_width):
        size = struct.unpack_from(">H", metadata, palette_offset)[0]
        palette_offset += 2
        palette = np.frombuffer(metadata, dtype=">u4", offset=palette_offset, count=size)
        palette_offset += size * 4
        tile[:] = palette[ranks[rank_offset:rank_offset + tile.size]].reshape(tile.shape)
        rank_offset += tile.size
    if palette_offset != palette_end:
        raise ValueError("Invalid palette table lengths")
    return remainder[:start] + pixels.tobytes() + remainder[start:]


def improve_entry(entry):
    name, original, reference_rows, baseline = entry
    uses_overlap = reference_rows is not None
    data = overlap_transform(original, reference_rows) if uses_overlap else original
    tile_height, tile_width = TILE_SHAPES[frame_key(name)[2]]
    candidate = palette_encode(bytes(data), OVERLAP_ROWS if uses_overlap else 0,
                               tile_height, tile_width)
    if len(candidate) + 1 < len(baseline):
        return name, (b"Y" if uses_overlap else b"P") + candidate
    return name, baseline


def enhancement_entries(archive):
    previous_key, previous_rows = None, None
    with ZipFile(archive) as stored:
        for name, original in decode(archive):
            key = frame_key(name)
            reference = previous_rows if previous_key == (*key[:3], key[3] - 1) else None
            yield name, original, reference, stored.read(name)
            previous_key = key
            previous_rows = image(original)[-OVERLAP_ROWS:].copy()


def enhance(baseline, output_archive, *, range_coding=False, spatial=False, stellar=False):
    if range_coding or spatial or stellar:
        from sdss_range_codec import (RANGE_MODES, SPATIAL_MODES, STELLAR_MODES,
                                      improve_entry as improve_range_entry)

        improve = partial(improve_range_entry, spatial=spatial, stellar=stellar)
        label, modes = ("range", RANGE_MODES)
        if stellar:
            label, modes = ("stellar", STELLAR_MODES)
        elif spatial:
            label, modes = ("spatial", SPATIAL_MODES)
    else:
        improve = improve_entry
        modes = (b"P", b"Y")
        label = "palette"
    if baseline.resolve() == output_archive.resolve():
        raise ValueError("Use a different output path for the enhanced archive")
    count = selected = 0
    with NamedTemporaryFile(dir=output_archive.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    try:
        with ZipFile(pending, "w") as output, ThreadPoolExecutor(max_workers=4) as pool:
            entries = enhancement_entries(baseline)
            while batch := list(islice(entries, 8)):
                for name, payload in pool.map(improve, batch):
                    output.writestr(name, payload)
                    count += 1
                    selected += payload[:1] in modes
                if count % 40 == 0 or len(batch) < 8:
                    print(f"Encoded {count} frames ({selected} {label} encodings)", flush=True)
        if not count:
            raise ValueError("Baseline archive contains no frames")
        pending.replace(output_archive)
    finally:
        pending.unlink(missing_ok=True)
    return selected


def encode(source_dir, archive, *, use_overlap=True):
    paths = sorted(source_dir.glob("frame-*.fits.bz2"), key=lambda p: frame_key(p.stem))
    if not paths:
        raise ValueError(f"No SDSS FITS frames in {source_dir}")
    previous_key, previous_rows = None, None
    predicted = 0
    with NamedTemporaryFile(dir=archive.parent, delete=False) as temporary:
        pending = Path(temporary.name)
    try:
        with ZipFile(pending, "w") as output:
            for index, path in enumerate(paths, start=1):
                name = path.stem
                key = frame_key(name)
                original = path.read_bytes()
                if use_overlap:
                    data = bz2.decompress(original)
                    pixels = image(data)
                    if previous_key == (*key[:3], key[3] - 1):
                        residual = bz2.compress(overlap_transform(data, previous_rows))
                        if len(residual) < len(original):
                            output.writestr(name, b"X" + residual)
                            predicted += 1
                        else:
                            output.writestr(name, b"B" + original)
                    else:
                        output.writestr(name, b"B" + original)
                    previous_rows = pixels[-OVERLAP_ROWS:].copy()
                else:
                    output.writestr(name, b"B" + original)
                previous_key = key
                if index % 40 == 0 or index == len(paths):
                    print(f"Encoded {index}/{len(paths)} frames ({predicted} overlap residuals)", flush=True)
        pending.replace(archive)
    finally:
        pending.unlink(missing_ok=True)
    return predicted


def decode(archive, members=None):
    """Yield pairs of original FITS filenames and reconstructed bytes."""
    previous_key, previous_rows, previous_counts, previous_data = None, None, None, None
    seen = set()
    with ZipFile(archive) as stored:
        weights = None
        if stored.comment:
            from sdss_archive_weights import restore_entry, shared_weights

            weights = shared_weights(stored)
        entries = stored.infolist() if members is None else (stored.getinfo(name) for name in members)
        for entry in entries:
            name = entry.filename
            key = frame_key(name)
            if name in seen:
                raise ValueError(f"Duplicate frame: {name}")
            seen.add(name)
            payload = stored.read(entry)
            if weights is not None:
                payload = restore_entry(payload, weights)
            mode, compressed = payload[:1], payload[1:]
            if mode not in (b"B", b"X", b"P", b"Y", b"R", b"S", b"T", b"U", b"V", b"W", b"D", b"E"):
                raise ValueError(f"Unknown frame encoding: {name}")
            counts = None
            if mode in (b"D", b"E"):
                from sdss_detector_codec import decode_frame

                if mode == b"E" and (previous_counts is None or previous_key != (*key[:3], key[3] - 1)):
                    raise ValueError(f"Missing detector overlap reference for {name}")
                data, counts = decode_frame(compressed, previous_counts if mode == b"E" else None, previous_data)
            elif mode in (b"P", b"Y"):
                data = palette_decode(compressed, OVERLAP_ROWS if mode == b"Y" else 0)
            elif mode in (b"R", b"S", b"T", b"U", b"V", b"W"):
                from sdss_range_codec import decode as decode_range

                data = decode_range(compressed, OVERLAP_ROWS if mode in (b"S", b"U", b"W") else 0,
                                    spatial=mode in (b"T", b"U"), stellar=mode in (b"V", b"W"))
            else:
                data = bz2.decompress(compressed)
            if mode in (b"X", b"Y", b"S", b"U", b"W"):
                if previous_key != (*key[:3], key[3] - 1):
                    raise ValueError(f"Missing overlap reference for {name}")
                data = overlap_transform(data, previous_rows)
            previous_key = key
            previous_rows = image(data)[-OVERLAP_ROWS:].copy()
            previous_counts = counts
            previous_data = data if counts is not None else None
            yield name, data


def verify(archive, source_dir, members=None):
    expected = ({path.stem: path for path in source_dir.glob("frame-*.fits.bz2")} if members is None
                else {name: source_dir / f"{name}.bz2" for name in members})
    if not expected:
        raise ValueError(f"No SDSS FITS frames in {source_dir}")
    count = len(expected)
    for index, (name, data) in enumerate(decode(archive, members), start=1):
        source = expected.pop(name, None)
        if source is None or data != bz2.decompress(source.read_bytes()):
            raise ValueError(f"Byte-for-byte verification failed for {name}")
        if index % 40 == 0 or index == count:
            print(f"Verified {index}/{count} FITS frames byte-for-byte", flush=True)
    if expected:
        raise ValueError(f"{len(expected)} source frames missing from archive")
    return count


def extract(archive, destination):
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(f"Destination already exists: {destination}")
    with TemporaryDirectory(dir=destination.parent) as temporary:
        staging = Path(temporary) / "frames"
        staging.mkdir()
        count = 0
        for count, (name, data) in enumerate(decode(archive), start=1):
            (staging / name).write_bytes(data)
        if not count:
            raise ValueError("Archive contains no frames")
        staging.rename(destination)
    return count
