"""Fit inspectable M101 templates and measure their exact predictive code lengths."""

import bz2
import struct

import constriction
import numpy as np

from compress_sdss import image, image_layout, tiles
from m101_mosaic import PIXEL_DEGREES
from sdss_range_codec import DICTIONARY_SIZE, HEADER, TILE_SIZE, tile_model

RADIAL_EDGES = np.linspace(0, .26, 23)
RANK_BUCKETS = 16
CONTEXTS = 4
SHAPE = (24, 32)


def grid(shape):
    y, x = np.indices(shape, dtype=np.float64)
    east = ((shape[1] - 1) / 2 - x) * PIXEL_DEGREES
    north = ((shape[0] - 1) / 2 - y) * PIXEL_DEGREES
    return np.hypot(east, north), np.arctan2(north, east)


def smooth_profile(values, radius):
    result = []
    for left, right in zip(RADIAL_EDGES[:-1], RADIAL_EDGES[1:]):
        valid = (radius >= left) & (radius < right) & np.isfinite(values)
        result.append(float(np.median(values[valid])) if np.any(valid) else 0.)
    return result


def geometry(radius, angle, pitch):
    phase = 2 * angle - 2 * np.log(np.maximum(radius, .015) / .1) / np.tan(np.radians(pitch))
    taper = np.clip((radius - .025) / .025, 0., 1.) * np.clip((.23 - radius) / .045, 0., 1.)
    return np.cos(phase) * taper, np.sin(phase) * taper


def disk_map(radius, profile):
    return np.interp(radius, (RADIAL_EDGES[:-1] + RADIAL_EDGES[1:]) / 2, profile)


def template(params, shape):
    radius, angle = grid(shape)
    disk = disk_map(radius, params[3:])
    if params[0] == 0:
        return disk
    cosine, sine = geometry(radius, angle, params[0])
    return disk + params[1] * cosine + params[2] * sine


def fit_scene(bands):
    radius, angle = grid(bands["r"].shape)
    profiles = {band: smooth_profile(data, radius) for band, data in bands.items()}
    by_band = {band: data - disk_map(radius, profiles[band]) for band, data in bands.items()}
    on_disk = (radius > .035) & (radius < .20)
    checker = np.indices(radius.shape).sum(axis=0) % 2 == 0

    def fit(residual, pitch):
        valid = on_disk & checker & np.isfinite(residual)
        cosine, sine = geometry(radius, angle, pitch)
        design = np.column_stack((cosine[valid], sine[valid]))
        observed = residual[valid]
        low, high = np.percentile(observed, [5, 95])
        observed = np.clip(observed, low, high)
        coefficient, *_ = np.linalg.lstsq(design, observed, rcond=None)
        score = float(np.sum(observed**2) - np.sum((observed - design @ coefficient)**2))
        return coefficient, score

    candidates = [*range(-35, -9, 5), *range(10, 36, 5)]
    pitch = max(candidates, key=lambda value: fit(by_band["r"], value)[1])
    fitted = {}
    for band, values in by_band.items():
        coefficient, _ = fit(values, pitch)
        # Rotating a two-arm template by 90 degrees changes both coefficient signs.
        fitted[band] = {
            "disk": np.array([0, 0, 0, *profiles[band]], dtype="<f4"),
            "spiral": np.array([pitch, *coefficient, *profiles[band]], dtype="<f4"),
            "rotated": np.array([pitch, *(-coefficient), *profiles[band]], dtype="<f4"),
        }
    return fitted, pitch


def contexts(tile):
    # Tie order is fixed by the logical row-major ordering of the mosaic tile.
    order = np.argsort(tile.ravel(), kind="stable")
    labels = np.empty(tile.size, dtype=np.int32)
    labels[order] = np.arange(tile.size) * CONTEXTS // tile.size
    return labels


def buckets(words):
    order = np.argsort(words.astype(">u4").view(">f4"), kind="stable")
    result = np.empty(words.size, dtype=np.int32)
    result[order] = np.arange(words.size) * RANK_BUCKETS // words.size
    return result


def table_for(words, predictions):
    contingency = np.full((CONTEXTS, RANK_BUCKETS), 32, dtype=np.int64)
    for index, (tile, prediction) in enumerate(zip(tiles(words, *SHAPE), tiles(predictions, *SHAPE))):
        if index % 2 or np.any(~np.isfinite(tile.view(">f4"))):
            continue
        labels = contexts(prediction)
        values, ranks = np.unique(tile, return_inverse=True)
        pairs = labels * RANK_BUCKETS + buckets(values)[ranks.ravel()]
        contingency += np.bincount(pairs, minlength=CONTEXTS * RANK_BUCKETS).reshape(
            CONTEXTS, RANK_BUCKETS
        )
    prevalence = contingency.sum(axis=0) / contingency.sum()
    ratios = (contingency / contingency.sum(axis=1, keepdims=True)) / prevalence
    return np.clip(np.rint(np.log2(ratios) * 32), -127, 127).astype(np.int8)


def fits_for(values, center):
    height, width = values.shape
    fields = [
        ("SIMPLE", "T"), ("BITPIX", "-32"), ("NAXIS", "2"),
        ("NAXIS1", str(width)), ("NAXIS2", str(height)),
        ("CTYPE1", "'RA---TAN'"), ("CTYPE2", "'DEC--TAN'"),
        ("CRPIX1", f"{(width + 1)/2:.6f}"), ("CRPIX2", f"{(height + 1)/2:.6f}"),
        ("CRVAL1", f"{center[0]:.9f}"), ("CRVAL2", f"{center[1]:.9f}"),
        ("CD1_1", f"{-PIXEL_DEGREES:.12f}"), ("CD1_2", "0"),
        ("CD2_1", "0"), ("CD2_2", f"{-PIXEL_DEGREES:.12f}"),
        ("BUNIT", "'nanomaggy'"),
    ]
    header = "".join(f"{key:8}= {value:>20}".ljust(80) for key, value in fields)
    header = (header + "END".ljust(80)).ljust(2880).encode("ascii")
    body = values.astype(">f4").tobytes()
    return header + body + bytes((-len(body)) % 2880)


def unpack(payload):
    tile_height, tile_width, *lengths = HEADER.unpack_from(payload)
    streams = []
    start = HEADER.size
    for size in lengths:
        streams.append(payload[start:start + size])
        start += size
    if start != len(payload):
        raise ValueError("Invalid stream lengths")
    return (tile_height, tile_width), streams


def tile_tables(streams, shape):
    dictionaries, counts = [bz2.decompress(stream) for stream in streams[:2]]
    size = DICTIONARY_SIZE.unpack_from(dictionaries)[0]
    values = np.frombuffer(dictionaries, ">u4", count=size, offset=DICTIONARY_SIZE.size)
    palette_offset = DICTIONARY_SIZE.size + values.nbytes
    count_offset = 0
    ntiles = ((shape[0] + SHAPE[0] - 1) // SHAPE[0]) * ((shape[1] + SHAPE[1] - 1) // SHAPE[1])
    for _ in range(ntiles):
        n = TILE_SIZE.unpack_from(dictionaries, palette_offset)[0]
        palette_offset += TILE_SIZE.size
        gaps = np.frombuffer(dictionaries, ">u2", count=n, offset=palette_offset)
        palette_offset += gaps.nbytes
        hist = np.frombuffer(counts, ">u2", count=n, offset=count_offset)
        count_offset += hist.nbytes
        yield values[np.cumsum(gaps, dtype=np.uint32)], hist


def groups(prediction, palette, counts, weights):
    if np.any(~np.isfinite(palette.astype(">u4").view(">f4"))):
        yield np.ones(prediction.size, dtype=bool), counts
        return
    labels = contexts(prediction)
    ranks = buckets(palette)
    for group in range(CONTEXTS):
        mask = labels == group
        if np.any(mask):
            yield mask, counts * weights[group, ranks]


def predictive_encode(data, baseline, params):
    shape, streams = unpack(baseline)
    if shape != SHAPE:
        raise ValueError("Unexpected baseline tile shape")
    words = image(data)
    predictions = template(params, words.shape)
    table = table_for(words, predictions)
    weights = np.exp2(table.astype(np.float64) / 32)
    encoder = constriction.stream.queue.RangeEncoder()
    for tile, prediction, (palette, counts) in zip(
        tiles(words, *SHAPE), tiles(predictions, *SHAPE), tile_tables(streams, words.shape)
    ):
        if palette.size == 1:
            continue
        ranks = np.searchsorted(palette, tile.ravel()).astype(np.int32)
        for mask, distribution in groups(prediction, palette, counts, weights):
            encoder.encode(ranks[mask], tile_model(distribution))

    # A single shared geometry and its trained probability table are transmitted for this band.
    model = bz2.compress(params.astype("<f4").tobytes() + table.tobytes())
    streams[3] = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return struct.pack(">I", len(model)) + model + HEADER.pack(*shape, *map(len, streams)) + b"".join(streams)


def predictive_decode(payload):
    model_length = struct.unpack_from(">I", payload)[0]
    model = bz2.decompress(payload[4:4 + model_length])
    params = np.frombuffer(model[:-CONTEXTS * RANK_BUCKETS], dtype="<f4")
    table = np.frombuffer(model[-CONTEXTS * RANK_BUCKETS:], dtype=np.int8).reshape(
        CONTEXTS, RANK_BUCKETS
    )
    weights = np.exp2(table.astype(np.float64) / 32)
    _, streams = unpack(payload[4 + model_length:])
    remainder = bz2.decompress(streams[2])
    start, rows, columns = image_layout(remainder)
    pixels = np.empty((rows, columns), dtype=">u4")
    predictions = template(params, pixels.shape)
    compressed = np.frombuffer(streams[3], dtype="<u4").astype(np.uint32, copy=False)
    decoder = constriction.stream.queue.RangeDecoder(compressed)
    for tile, prediction, (palette, counts) in zip(
        tiles(pixels, *SHAPE), tiles(predictions, *SHAPE), tile_tables(streams, pixels.shape)
    ):
        if palette.size == 1:
            tile.fill(palette[0])
            continue
        restored = np.empty(tile.size, dtype=">u4")
        for mask, distribution in groups(prediction, palette, counts, weights):
            restored[mask] = palette[decoder.decode(tile_model(distribution), int(mask.sum()))]
        tile[:] = restored.reshape(tile.shape)
    return remainder[:start] + pixels.tobytes() + remainder[start:]
