"""Build north-up SDSS mosaics using calibrated FITS pixels and TAN WCS."""

import bz2
from pathlib import Path

import numpy as np

from compress_sdss import image

PIXEL_DEGREES = 3 / 3600


def sky_basis(ra, dec):
    ra, dec = np.radians([ra, dec])
    east = [-np.sin(ra), np.cos(ra), 0.]
    north = [-np.cos(ra) * np.sin(dec), -np.sin(ra) * np.sin(dec), np.cos(dec)]
    normal = [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    return np.array([east, north, normal])


def header_values(data):
    result = {}
    for offset in range(0, len(data), 80):
        card = data[offset:offset + 80].decode("ascii")
        name = card[:8].strip()
        if name == "END":
            return result
        if card[8:10] == "= ":
            result[name] = card[10:].split("/", 1)[0].strip().strip("'").strip()
    raise ValueError("Missing FITS END card")


def frame_wcs(data):
    cards = header_values(data)
    if (cards["CTYPE1"], cards["CTYPE2"]) != ("RA---TAN", "DEC--TAN"):
        raise ValueError("Expected SDSS TAN projection")
    basis = sky_basis(float(cards["CRVAL1"]), float(cards["CRVAL2"]))
    center = np.array([float(cards["CRPIX1"]), float(cards["CRPIX2"])]) - 1
    cd = np.radians([[float(cards[f"CD{i}_{j}"]) for j in (1, 2)] for i in (1, 2)])
    return basis, center, cd


def draw_frame(output, quality, data, mosaic_basis):
    basis, center, cd = frame_wcs(data)
    pixels = image(data).view(">f4")
    rows, cols = pixels.shape
    border = np.array([[-.5, -.5], [cols - .5, -.5],
                       [-.5, rows - .5], [cols - .5, rows - .5]])
    native = (border - center) @ cd.T
    corners = np.column_stack((native, np.ones(4))) @ basis @ mosaic_basis.T
    projected = np.degrees(corners[:, :2] / corners[:, 2:])
    origin = (output.shape[0] - 1) / 2
    cartesian = origin - projected / PIXEL_DEGREES
    x0, y0 = np.maximum(0, np.floor(cartesian.min(axis=0)).astype(int) - 1)
    x1, y1 = np.minimum(output.shape[0], np.ceil(cartesian.max(axis=0)).astype(int) + 2)
    if x0 >= x1 or y0 >= y1:
        return False
    y, x = np.mgrid[y0:y1, x0:x1]
    east = np.radians((origin - x) * PIXEL_DEGREES)
    north = np.radians((origin - y) * PIXEL_DEGREES)
    transforms = mosaic_basis @ basis.T
    coords = np.stack((east, north, np.ones_like(east)), axis=-1) @ transforms
    sample = coords[..., :2] / coords[..., 2:] @ np.linalg.inv(cd).T + center
    xx, yy = np.moveaxis(np.rint(sample).astype(np.int32), -1, 0)
    valid = (xx >= 0) & (xx < cols) & (yy >= 0) & (yy < rows)
    local = quality[y0:y1, x0:x1]
    edge = np.minimum.reduce([xx, cols - 1 - xx, yy, rows - 1 - yy])
    valid &= edge > local
    if not np.any(valid):
        return False
    local[valid] = edge[valid]
    output[y0:y1, x0:x1][valid] = pixels[yy[valid], xx[valid]]
    return True


def build(source, centers, sizes):
    images = {name: {band: np.full((sizes[name], sizes[name]), np.nan, dtype=np.float32)
                     for band in "gri"} for name in centers}
    qualities = {name: {band: np.full(im.shape, -1, dtype=np.int16) for band, im in bands.items()}
                 for name, bands in images.items()}
    bases = {name: sky_basis(*center) for name, center in centers.items()}
    paths = sorted(Path(source).glob("frame-*.fits.bz2"))
    if not paths:
        raise ValueError(f"No frames in {source}")
    used = {name: {band: [] for band in "gri"} for name in centers}
    for index, path in enumerate(paths, 1):
        band = path.name.split("-")[1]
        if band not in "gri":
            continue
        data = bz2.decompress(path.read_bytes())
        for name in centers:
            if draw_frame(images[name][band], qualities[name][band], data, bases[name]):
                used[name][band].append(path.name)
        if index % 30 == 0 or index == len(paths):
            print(f"Projected {index}/{len(paths)} calibrated frames", flush=True)
    return images, used
