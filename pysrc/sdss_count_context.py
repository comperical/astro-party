"""Predict count distributions from detector neighbors shared with the decoder."""

from functools import lru_cache
import struct
import zlib

import constriction
import numpy as np

HEADER = struct.Struct(">BI")
ALPHABET = struct.Struct(">I")

# Early phases form anchors at each two-pixel spacing. Both axial phases
# then have immediate horizontal and vertical neighbors already decoded.
PHASES = ((0, 0), (1, 1), (0, 1), (1, 0))
NEIGHBORS = (
    (),
    ((-1, -1), (-1, 1), (1, -1), (1, 1)),
    ((0, -1), (0, 1), (-1, 0), (1, 0)),
    ((0, -1), (0, 1), (-1, 0), (1, 0)),
)
PERCENTILES = [10, 30, 50, 70, 90, 97, 99]


@lru_cache(maxsize=32)
def geometry(shape, phase):
    height, width = shape
    iy, ix = PHASES[phase]
    y, x = np.arange(iy, height, 2), np.arange(ix, width, 2)
    views = []
    for dy, dx in NEIGHBORS[phase]:
        yy, xx = y + dy, x + dx
        # At an edge reflect to the same parity, which was already decoded.
        if len(yy) and height > 1:
            yy = np.where(yy < 0, -yy, np.where(yy >= height, 2 * (height - 1) - yy, yy))
        if len(xx) and width > 1:
            xx = np.where(xx < 0, -xx, np.where(xx >= width, 2 * (width - 1) - xx, xx))
        views.append(np.ix_(yy, xx))
    return np.ix_(y, x), views


def neighbors(counts, phase):
    positions, views = geometry(counts.shape, phase)
    if not views:
        return positions, None
    return positions, np.stack([counts[view] for view in views])


def label_neighbors(values, variant):
    if values is None:
        return None
    if variant == "min":
        context = values.min(axis=0)
    elif variant == "max":
        context = values.max(axis=0)
    else:
        context = values.sum(axis=0)
    flat = context.ravel()
    quantiles = (np.asarray(PERCENTILES) * (len(flat) - 1)) // 100
    edges = np.partition(flat, quantiles)[quantiles]
    return np.searchsorted(edges, context, side="left")


def groups(counts, phase, variant):
    positions, values = neighbors(counts, phase)
    labels = label_neighbors(values, variant)
    plane = counts[positions]
    if labels is None:
        yield plane, None
    else:
        for i in range(len(PERCENTILES) + 1):
            mask = labels == i
            if mask.any():
                yield plane[mask], mask


def distribution(values, table):
    """Ideal byte length, plus a record of the exact transmitted alphabet."""
    minimum = int(values.min())
    counts = np.bincount(values.ravel() - minimum)
    used = np.flatnonzero(counts)
    counts = counts[used]
    cost = np.dot(counts, np.log2(values.size / counts)) / 8
    table.extend(ALPHABET.pack(used.size))
    table.extend(np.column_stack((used + minimum, counts)).astype(">i4").tobytes())
    return float(cost)


def encode_counts(counts, variant):
    # Integer alphabets and counts are transmitted in a common compressed stream.
    # Range models are charged separately from these bytes in the size screen.
    variants = ("mean", "min", "max")
    encoder = constriction.stream.queue.RangeEncoder()
    tables = bytearray()
    for phase in range(len(PHASES)):
        for values, _ in groups(counts, phase, variant):
            values = values.ravel()
            low = int(values.min())
            frequency = np.bincount(values - low)
            used = np.flatnonzero(frequency)
            weights = frequency[used]
            tables += ALPHABET.pack(used.size)
            tables += np.column_stack((used + low, weights)).astype(">i4").tobytes()
            if used.size > 1:
                lookup = np.empty(frequency.size, dtype=np.int32)
                lookup[used] = np.arange(used.size, dtype=np.int32)
                encoder.encode(lookup[values - low],
                               constriction.stream.model.Categorical(weights.astype(np.float32), perfect=False))
    side = zlib.compress(tables)
    coded = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return HEADER.pack(variants.index(variant), len(side)) + side + coded


def decode_counts(payload, shape):
    mode, size = HEADER.unpack_from(payload)
    variant = ("mean", "min", "max")[mode]
    end = HEADER.size + size
    tables = zlib.decompress(payload[HEADER.size:end])
    decoder = constriction.stream.queue.RangeDecoder(
        np.frombuffer(payload[end:], dtype="<u4").astype(np.uint32, copy=False)
    )
    counts = np.empty(shape, dtype=np.int32)
    offset = 0
    for phase in range(len(PHASES)):
        positions, values = neighbors(counts, phase)
        labels = label_neighbors(values, variant)
        plane = counts[positions]
        masks = (None,) if labels is None else (labels == i for i in range(len(PERCENTILES) + 1))
        for mask in masks:
            length = plane.size if mask is None else int(mask.sum())
            if not length:
                continue
            unique = ALPHABET.unpack_from(tables, offset)[0]
            offset += ALPHABET.size
            if not 0 < unique <= length or offset + unique * 8 > len(tables):
                raise ValueError("Invalid count context alphabet")
            symbols, weights = np.frombuffer(tables, dtype=">i4", count=2 * unique,
                                             offset=offset).reshape(-1, 2).T
            offset += unique * 8
            if np.any(weights <= 0) or weights.sum() != length or np.any(symbols[1:] <= symbols[:-1]):
                raise ValueError("Invalid count context histogram")
            if unique == 1:
                prediction = symbols[0]
            else:
                model = constriction.stream.model.Categorical(weights.astype(np.float32), perfect=False)
                prediction = symbols[decoder.decode(model, length)]
            if mask is None:
                plane[:] = prediction if unique == 1 else prediction.reshape(plane.shape)
            else:
                plane[mask] = prediction
        counts[positions] = plane
    if offset != len(tables):
        raise ValueError("Unexpected count context table bytes")
    return counts
