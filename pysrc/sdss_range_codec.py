"""Encode local tile ranks using a shared frame dictionary and range coding."""

import bz2
import struct

import constriction
import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key, image, image_layout, overlap_transform, tiles

HEADER = struct.Struct(">HHIIII")
DICTIONARY_SIZE = struct.Struct(">I")
TILE_SIZE = struct.Struct(">H")
TILE_SHAPES = {"u": (32, 32), "g": (24, 32), "r": (24, 32),
               "i": (16, 32), "z": (32, 32)}
RANGE_MODES = (b"R", b"S")


def tile_model(counts):
    return constriction.stream.model.Categorical(counts.astype(np.float32), perfect=False)


def encode(data, skip_rows, tile_height, tile_width):
    start, _, width = image_layout(data)
    start += skip_rows * width * 4
    pixels = image(data)[skip_rows:]
    values = np.unique(pixels)
    if values.size > 65536 or not values.size:
        return None

    dictionaries = bytearray(DICTIONARY_SIZE.pack(values.size))
    dictionaries.extend(values.astype(">u4").tobytes())
    histograms = bytearray()
    encoder = constriction.stream.queue.RangeEncoder()
    for tile in tiles(pixels, tile_height, tile_width):
        words, ranks, counts = np.unique(tile, return_inverse=True, return_counts=True)
        indices = np.searchsorted(values, words)
        dictionaries.extend(TILE_SIZE.pack(words.size))
        dictionaries.extend(np.diff(indices, prepend=0).astype(">u2").tobytes())
        histograms.extend(counts.astype(">u2").tobytes())
        if words.size > 1:
            encoder.encode(ranks.astype(np.int32).ravel(), tile_model(counts))

    end = start + pixels.nbytes
    streams = (
        bz2.compress(dictionaries),
        bz2.compress(histograms),
        bz2.compress(bytes(data[:start]) + bytes(data[end:])),
        encoder.get_compressed().astype("<u4", copy=False).tobytes(),
    )
    return HEADER.pack(tile_height, tile_width, *map(len, streams)) + b"".join(streams)


def decode(payload, skip_rows):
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
    for tile in tiles(pixels, tile_height, tile_width):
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
            ranks = decoder.decode(tile_model(counts), tile.size)
            tile[:] = palette[ranks].reshape(tile.shape)
    if dictionary_offset != len(dictionaries) or histogram_offset != len(histograms):
        raise ValueError("Unexpected data after tile tables")
    return remainder[:start] + pixels.tobytes() + remainder[start:]


def improve_entry(entry):
    name, original, reference_rows, baseline = entry
    uses_overlap = reference_rows is not None
    data = overlap_transform(original, reference_rows) if uses_overlap else original
    skip_rows = OVERLAP_ROWS if uses_overlap else 0
    candidate = encode(data, skip_rows, *TILE_SHAPES[frame_key(name)[2]])
    if candidate is not None and len(candidate) + 1 < len(baseline):
        return name, (b"S" if uses_overlap else b"R") + candidate
    return name, baseline
