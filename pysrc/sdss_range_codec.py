"""Encode local tile ranks using a shared frame dictionary and range coding."""

import bz2
import struct

import constriction
import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key, image, image_layout, overlap_transform, tiles
import sdss_spatial_model as spatial_model

HEADER = struct.Struct(">HHIIII")
DICTIONARY_SIZE = struct.Struct(">I")
TILE_SIZE = struct.Struct(">H")
TILE_SHAPES = {"u": (32, 32), "g": (24, 32), "r": (24, 32),
               "i": (16, 32), "z": (32, 32)}
RANGE_MODES = (b"R", b"S")
SPATIAL_MODES = (b"T", b"U")
STELLAR_MODES = (b"V", b"W")
STELLAR_SIZE = struct.Struct(">H")
SPATIAL_TABLE_BYTES = int(np.prod(spatial_model.TABLE_SHAPE))


def tile_model(counts):
    return constriction.stream.model.Categorical(counts.astype(np.float32), perfect=False)


def encode(data, skip_rows, tile_height, tile_width, *, spatial=False):
    payload, _ = _encode(data, skip_rows, tile_height, tile_width, spatial=spatial)
    return payload


def _encode(data, skip_rows, tile_height, tile_width, *, spatial, stellar=False):
    """Return the smallest eligible payload and whether it uses stellar profiles."""
    start, _, width = image_layout(data)
    start += skip_rows * width * 4
    pixels = image(data)[skip_rows:]
    values = np.unique(pixels)
    if values.size > 65536 or not values.size:
        return None, False

    dictionaries = bytearray(DICTIONARY_SIZE.pack(values.size))
    dictionaries.extend(values.astype(">u4").tobytes())
    histograms = bytearray()
    encoder = constriction.stream.queue.RangeEncoder()
    records = []
    for tile in tiles(pixels, tile_height, tile_width):
        words, ranks, counts = np.unique(tile, return_inverse=True, return_counts=True)
        indices = np.searchsorted(values, words)
        dictionaries.extend(TILE_SIZE.pack(words.size))
        dictionaries.extend(np.diff(indices, prepend=0).astype(">u2").tobytes())
        histograms.extend(counts.astype(">u2").tobytes())
        if spatial:
            records.append((tile.shape, ranks.astype(np.int32).ravel(), words, counts))
        elif words.size > 1:
            encoder.encode(ranks.astype(np.int32).ravel(), tile_model(counts))

    prefix = side = b""
    if spatial:
        table = spatial_model.fit(records)
        prefix = table.tobytes()
        weights = np.exp2(table.astype(np.float64) / 32)
        regions = {}
        if stellar:
            import sdss_stellar_model as stellar_model

            side, regions = stellar_model.select(pixels, (tile_height, tile_width),
                                                 records, weights)
        if regions:
            alternative = constriction.stream.queue.RangeEncoder()
        tiles_wide = (width + tile_width - 1) // tile_width
        for index, (shape, ranks, words, counts) in enumerate(records):
            if words.size > 1:
                region = regions.get(divmod(index, tiles_wide))
                for group, distribution in spatial_model.groups(ranks, shape, words, counts,
                                                                 weights):
                    model = tile_model(distribution)
                    encoder.encode(ranks[group], model)
                    if regions and not region:
                        alternative.encode(ranks[group], model)
                if region:
                    for group, distribution in stellar_model.groups(
                        ranks, shape, words, counts, weights, region
                    ):
                        alternative.encode(ranks[group], tile_model(distribution))

    end = start + pixels.nbytes
    ranks_stream = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    if side:
        candidate = alternative.get_compressed().astype("<u4", copy=False).tobytes()
        side = STELLAR_SIZE.pack(len(side)) + side
        if len(candidate) + len(side) < len(ranks_stream):
            prefix = side + prefix
            ranks_stream = candidate
        else:
            side = b""
    streams = (
        bz2.compress(dictionaries),
        bz2.compress(histograms),
        bz2.compress(bytes(data[:start]) + bytes(data[end:])),
        ranks_stream,
    )
    payload = prefix + HEADER.pack(tile_height, tile_width, *map(len, streams)) + b"".join(streams)
    return payload, bool(side)


def decode(payload, skip_rows, *, rng=None, spatial=False, stellar=False):
    """Decode a range payload, or sample its rank distributions with a NumPy RNG."""
    if stellar:
        import sdss_stellar_model as stellar_model

        side_end = STELLAR_SIZE.size + STELLAR_SIZE.unpack_from(payload)[0]
        side, payload = payload[STELLAR_SIZE.size:side_end], payload[side_end:]
        spatial = True
    if spatial:
        table = np.frombuffer(payload[:SPATIAL_TABLE_BYTES], dtype=np.int8)
        weights = np.exp2(table.reshape(spatial_model.TABLE_SHAPE).astype(np.float64) / 32)
        payload = payload[SPATIAL_TABLE_BYTES:]
    tile_height, tile_width, *lengths = HEADER.unpack_from(payload)
    if not tile_height or not tile_width or sum(lengths) + HEADER.size != len(payload):
        raise ValueError("Invalid range stream layout")
    dictionaries_end = HEADER.size + lengths[0]
    histograms_end = dictionaries_end + lengths[1]
    remainder_end = histograms_end + lengths[2]
    dictionaries = bz2.decompress(payload[HEADER.size:dictionaries_end])
    histograms = bz2.decompress(payload[dictionaries_end:histograms_end])
    remainder = bz2.decompress(payload[histograms_end:remainder_end])
    compressed = np.frombuffer(payload, dtype="<u4", offset=remainder_end)
    if rng is None:
        decoder = constriction.stream.queue.RangeDecoder(compressed.astype(np.uint32, copy=False))

    size = DICTIONARY_SIZE.unpack_from(dictionaries)[0]
    if not 0 < size <= 65536:
        raise ValueError("Invalid frame dictionary size")
    values = np.frombuffer(dictionaries, dtype=">u4", count=size, offset=DICTIONARY_SIZE.size)
    dictionary_offset = DICTIONARY_SIZE.size + values.nbytes
    histogram_offset = 0
    start, height, width = image_layout(remainder)
    start += skip_rows * width * 4
    if start > len(remainder):
        raise ValueError("Truncated FITS remainder")
    pixels = np.empty((height - skip_rows, width), dtype=">u4")
    regions = stellar_model.unpack(side, pixels.shape, (tile_height, tile_width)) if stellar else {}
    tiles_wide = (width + tile_width - 1) // tile_width
    for index, tile in enumerate(tiles(pixels, tile_height, tile_width)):
        size = TILE_SIZE.unpack_from(dictionaries, dictionary_offset)[0]
        dictionary_offset += TILE_SIZE.size
        if not 0 < size <= tile.size:
            raise ValueError("Invalid tile dictionary size")
        gaps = np.frombuffer(dictionaries, dtype=">u2", count=size, offset=dictionary_offset)
        counts = np.frombuffer(histograms, dtype=">u2", count=size, offset=histogram_offset)
        dictionary_offset += gaps.nbytes
        histogram_offset += counts.nbytes
        indices = np.cumsum(gaps, dtype=np.uint32)
        if indices[-1] >= values.size or np.any(gaps[1:] == 0):
            raise ValueError("Invalid tile dictionary indices")
        if counts.sum() != tile.size or np.any(counts == 0):
            raise ValueError("Invalid tile histogram")
        palette = values[indices]
        if size == 1:
            tile.fill(palette[0])
        else:
            if spatial:
                ranks = np.empty(tile.size, dtype=np.int32)
                region = regions.get(divmod(index, tiles_wide))
                groups = (stellar_model.groups(ranks, tile.shape, palette, counts, weights, region)
                          if region else spatial_model.groups(ranks, tile.shape, palette,
                                                               counts, weights))
                for group, distribution in groups:
                    if rng is None:
                        ranks[group] = decoder.decode(tile_model(distribution), group.size)
                    else:
                        ranks[group] = rng.choice(size, size=group.size,
                                                  p=distribution / distribution.sum())
            elif rng is None:
                ranks = decoder.decode(tile_model(counts), tile.size)
            else:
                ranks = rng.choice(size, size=tile.size, p=counts / tile.size)
            tile[:] = palette[ranks].reshape(tile.shape)
    if dictionary_offset != len(dictionaries) or histogram_offset != len(histograms):
        raise ValueError("Unexpected data after tile tables")
    return remainder[:start] + pixels.tobytes() + remainder[start:]


def improve_entry(entry, *, spatial=False, stellar=False):
    name, original, reference_rows, baseline = entry
    uses_overlap = reference_rows is not None
    data = overlap_transform(original, reference_rows) if uses_overlap else original
    skip_rows = OVERLAP_ROWS if uses_overlap else 0
    candidate, used_stellar = _encode(data, skip_rows, *TILE_SHAPES[frame_key(name)[2]],
                                      spatial=spatial or stellar, stellar=stellar)
    if candidate is None or len(candidate) + 1 >= len(baseline):
        return name, baseline
    modes = SPATIAL_MODES if spatial or stellar else RANGE_MODES
    if used_stellar:
        modes = STELLAR_MODES
    return name, modes[uses_overlap] + candidate
