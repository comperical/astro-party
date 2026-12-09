"""Reversible sky-mesh layouts for detector archive metadata."""

import lzma

import numpy as np

from sdss_detector_structure import LAYOUT_MODE, METADATA_LAYOUT
FILTERS = {
    "raw": {"id": lzma.FILTER_LZMA2, "dict_size": 1 << 19},
    "row-literals": {"id": lzma.FILTER_LZMA2, "dict_size": 1 << 19, "pb": 0},
    "bit-literals": {"id": lzma.FILTER_LZMA2, "dict_size": 1 << 19, "lc": 0, "pb": 0},
}
VARIANTS = (
    ("raw", None, "raw"),
    ("row-literals", None, "row-literals"),
    ("bit-literals", None, "bit-literals"),
    ("bits", "bits", "raw"),
    ("columns", "columns", "raw"),
    ("column-bits", "column-bits", "raw"),
    ("bits-zero-context", "bits", "bit-literals"),
)


def shuffle_bits(grid, *, inverse=False):
    """Reorder a byte-shuffled word plane into 32 contiguous bit planes."""
    if inverse:
        cells = grid.size // 4
        lanes = np.unpackbits(grid).reshape(4, 8, cells).transpose(0, 2, 1)
        return np.packbits(lanes, axis=2).ravel()
    lanes = np.unpackbits(grid.reshape(4, -1, 1), axis=2).transpose(0, 2, 1)
    return np.packbits(lanes.ravel())


def reorder_mesh(data, layout, kind, *, inverse=False):
    _, offset, rows, cols = layout
    end = offset + rows * cols * 4
    if end > len(data):
        raise ValueError("Truncated sky calibration plane")
    grid = np.frombuffer(data[offset:end], dtype=np.uint8)
    if inverse and kind in ("bits", "column-bits"):
        grid = shuffle_bits(grid, inverse=True)
    if kind in ("columns", "column-bits"):
        shape = (4, cols, rows) if inverse else (4, rows, cols)
        grid = grid.reshape(shape).swapaxes(1, 2).ravel()
    if not inverse and kind in ("bits", "column-bits"):
        grid = shuffle_bits(grid)
    return data[:offset] + grid.tobytes() + data[end:]


def metadata_contents(payload):
    """Return the original predictor mode, layout, and its exact transformed bytes."""
    if payload[0] != LAYOUT_MODE:
        layout = METADATA_LAYOUT.unpack_from(payload, 1)
        data = lzma.decompress(payload[1 + METADATA_LAYOUT.size:])
        return payload[0], layout, data
    original, variant = divmod(payload[1], 8)
    if original >= 6 or variant >= len(VARIANTS):
        raise ValueError("Unknown sky calibration layout")
    _, kind, mode = VARIANTS[variant]
    layout = METADATA_LAYOUT.unpack_from(payload, 2)
    data = lzma.decompress(
        payload[2 + METADATA_LAYOUT.size:], format=lzma.FORMAT_RAW, filters=[FILTERS[mode]],
    )
    if kind is not None:
        data = reorder_mesh(data, layout, kind, inverse=True)
    return original + 4, layout, data


def candidates(contents):
    original, layout, transformed = contents
    if original not in range(4, 10):
        return
    header = METADATA_LAYOUT.pack(*layout)
    for index, (name, kind, mode) in enumerate(VARIANTS):
        data = transformed if kind is None else reorder_mesh(transformed, layout, kind)
        packed = lzma.compress(data, format=lzma.FORMAT_RAW, filters=[FILTERS[mode]])
        yield name, bytes((LAYOUT_MODE, (original - 4) * 8 + index)) + header + packed


