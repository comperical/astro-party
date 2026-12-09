"""Reversible integer patch pedestals, including grids derived from a sky scene."""

import struct
import zlib

import numpy as np

GRID_HEADER = struct.Struct(">BBI")
FLAT = 0
INTERPOLATED = 1
ASTRONOMICAL = 2


def grid_shape(shape, spacing):
    return tuple((size + spacing - 1) // spacing for size in shape)


def median_grid(counts, spacing):
    rows, cols = counts.shape
    height, width = grid_shape(counts.shape, spacing)
    padded = np.pad(counts, ((0, height * spacing - rows), (0, width * spacing - cols)), mode="edge")
    blocks = padded.reshape(height, spacing, width, spacing)
    return np.rint(np.median(blocks, axis=(1, 3))).astype(np.int32)


def scene_grid(counts, remainder, skip_rows, spacing, name, model):
    from m101_mosaic import frame_wcs, sky_basis
    from sdss_detector_structure import calibration_layout
    from sdss_scene import render
    from sdss_scene_statistics import pixel_to_sky

    band = name[6]
    if band not in model["bands"]:
        return None
    height, width = grid_shape(counts.shape, spacing)
    y, x = np.mgrid[:height, :width] * spacing + spacing // 2
    positions = np.column_stack((x.ravel(), y.ravel() + skip_rows))
    wcs = frame_wcs(remainder)
    basis = sky_basis(*model["center_deg"])
    sky = pixel_to_sky(positions, wcs, basis)
    prediction = render(model, *sky.T, band, include_sky=False).reshape(height, width)
    if np.max(np.abs(prediction)) < .025:
        return None
    calibrate, *_ = calibration_layout(remainder)
    response = np.frombuffer(remainder, dtype=">f4", offset=calibrate, count=counts.shape[1])
    response = response[np.minimum(x, len(response) - 1)]
    background = int(np.rint(np.median(counts[::13, ::13])))
    return np.clip(np.rint(prediction / response + background), -32768, 65535).astype(np.int32)


def predict_grid(grid, shape, spacing, mode):
    height, width = shape
    if mode == FLAT:
        return grid[np.arange(height)[:, None] // spacing, np.arange(width) // spacing]
    if mode not in (INTERPOLATED, ASTRONOMICAL):
        raise ValueError("Unknown patch interpolation mode")
    x = np.clip(np.arange(width) - spacing // 2, 0, (grid.shape[1] - 1) * spacing)
    y = np.clip(np.arange(height) - spacing // 2, 0, (grid.shape[0] - 1) * spacing)
    left, dx = np.divmod(x, spacing)
    top, dy = np.divmod(y, spacing)
    right = np.minimum(left + 1, grid.shape[1] - 1)
    bottom = np.minimum(top + 1, grid.shape[0] - 1)
    horizontal = grid[:, left] * (spacing - dx) + grid[:, right] * dx
    surface = horizontal[top] * (spacing - dy[:, None]) + horizontal[bottom] * dy[:, None]
    scale = spacing**2
    return ((surface + scale // 2) // scale).astype(np.int32)


def pack_grid(grid, spacing, mode):
    coded = zlib.compress(grid.astype(">i4").tobytes())
    return GRID_HEADER.pack(mode, spacing, len(coded)) + coded


def unpack_grid(payload, shape):
    mode, spacing, length = GRID_HEADER.unpack_from(payload)
    if spacing not in (16, 32, 64):
        raise ValueError("Invalid detector patch spacing")
    end = GRID_HEADER.size + length
    dimensions = grid_shape(shape, spacing)
    grid = np.frombuffer(zlib.decompress(payload[GRID_HEADER.size:end]), ">i4").reshape(dimensions)
    return predict_grid(grid, shape, spacing, mode), payload[end:]
