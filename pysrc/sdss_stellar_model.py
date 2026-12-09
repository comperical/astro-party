"""Frame-local stellar PSF side information for the spatial range codec."""

from collections import defaultdict
import struct
import zlib

import numpy as np
from scipy.ndimage import maximum_filter, map_coordinates
from scipy.optimize import least_squares

import sdss_spatial_model as spatial

RADIUS = 7
GRID_RADIUS = RADIUS + 2
GRID_WIDTH = 2 * GRID_RADIUS + 1
STAR = struct.Struct(">HHbbfff")
MAX_STARS = 40
GRID_BYTES = GRID_WIDTH**2
STAMP_Y, STAMP_X = np.indices((2 * RADIUS + 1,) * 2) - RADIUS
CORE = np.hypot(STAMP_X, STAMP_Y) <= RADIUS
DX, DY = STAMP_X[CORE], STAMP_Y[CORE]


def candidates(pixels):
    import m101_star_models as stellar

    finite = np.isfinite(pixels)
    values = np.where(finite, pixels, -np.inf)
    # A global threshold limits work. Each proposed source also faces a local cut.
    sample = pixels[::4, ::4]
    sample = sample[np.isfinite(sample)]
    if not sample.size:
        return []
    sky = np.median(sample)
    sigma = max(1e-6, 1.4826 * np.median(np.abs(sample - sky)))
    y, x = np.where((values > sky + 40 * sigma) & (values < sky + 100)
                    & (values == maximum_filter(values, size=19)))
    order = np.argsort(values[y, x])[::-1]
    stars = []
    radius = stellar.RADIUS
    surroundings = (stellar.DISTANCE > RADIUS) & (stellar.DISTANCE < 18)
    neighbors = (stellar.DISTANCE > 0) & (stellar.DISTANCE < 1.5)
    for i in order[:256]:
        row, col = int(y[i]), int(x[i])
        if not (radius <= row < pixels.shape[0] - radius
                and radius <= col < pixels.shape[1] - radius):
            continue
        if any((row - star["y"])**2 + (col - star["x"])**2 <= (2 * RADIUS)**2
               for star, _ in stars):
            continue
        cutout = pixels[row - radius:row + radius + 1, col - radius:col + radius + 1].astype(float)
        if not np.isfinite(cutout).all():
            continue
        background, noise = stellar.sky_plane(cutout)
        signal = cutout - background
        peak = signal[radius, radius]
        if peak < 50 * noise or signal[surroundings].max() > .08 * peak:
            continue
        if not .15 < np.median(signal[neighbors]) / peak < .85:
            continue
        stars.append((dict(x=col, y=row, sky_noise=noise, peak=peak,
                           background=background[radius, radius]), signal))
        if len(stars) == MAX_STARS:
            break
    return stars


def profile(grid, dx, dy):
    return map_coordinates(grid, [GRID_RADIUS + dy, GRID_RADIUS + dx],
                           order=1, prefilter=False)


def star_prediction(grid, params):
    _, _, cx, cy, amplitude, sky, noise = params
    signal = amplitude * profile(grid, DX - cx / 64, DY - cy / 64)
    return sky + signal, np.hypot(1.5 * noise, .02 * signal)


def star_model(base, flux, mean, sigma):
    # Retain part of the spatial prior for profile mismatch and outliers.
    local = base / (1 + ((flux - mean) / sigma)**2)
    return .05 * base + .95 * base.sum() * local / local.sum()


def build(pixels):
    import m101_star_models as stellar

    if max(pixels.shape) > 65536:
        return b"", []
    stars = candidates(pixels)
    if len(stars) < 3:
        return b"", []
    training = stars[:8]
    templates = np.asarray(list(stellar.empirical_templates(training)))
    center = templates.shape[1] // 2
    indices = center + 4 * np.arange(-GRID_RADIUS, GRID_RADIUS + 1)
    shared = np.median(templates[:, indices[:, None], indices], axis=0)
    grid_bytes = np.rint(255 * np.sqrt(np.clip(shared, 0, 1))).astype(np.uint8).tobytes()
    grid = decode_grid(grid_bytes)
    params = []
    for row, signal in stars:
        peak, noise = row["peak"], row["sky_noise"]
        values = signal[DY + stellar.RADIUS, DX + stellar.RADIUS]
        scale = np.hypot(2 * noise, .025 * np.maximum(values, 0))
        fit = least_squares(lambda p: (p[0] * profile(grid, DX - p[1], DY - p[2]) - values) / scale,
                            (peak, 0, 0), bounds=((0., -1., -1.), (3 * peak, 1., 1.)),
                            loss="soft_l1", x_scale="jac")
        amplitude, cx, cy = fit.x
        params.append(STAR.pack(row["x"], row["y"], round(64 * cx), round(64 * cy),
                                amplitude, row["background"], noise))
    return grid_bytes, params


def decode_grid(data):
    return (np.frombuffer(data, dtype=np.uint8).reshape(GRID_WIDTH, GRID_WIDTH) / 255)**2


def predictions(grid_bytes, params, shape, tile_shape):
    grid = decode_grid(grid_bytes)
    regions = defaultdict(dict)
    th, tw = tile_shape
    for i, encoded in enumerate(params):
        x, y, cx, cy, amplitude, sky, noise = row = STAR.unpack(encoded)
        if (not RADIUS <= x < shape[1] - RADIUS
                or not RADIUS <= y < shape[0] - RADIUS
                or abs(cx) > 64 or abs(cy) > 64
                or not np.isfinite([amplitude, sky, noise]).all()
                or amplitude < 0 or noise <= 0):
            raise ValueError("Invalid stellar profile parameters")
        mean, sigma = star_prediction(grid, row)
        for py, px, m, s in zip(y + DY, x + DX, mean, sigma):
            ty, iy = divmod(py, th)
            tx, ix = divmod(px, tw)
            width = min(tw, shape[1] - tx * tw)
            region = regions[ty, tx]
            index = iy * width + ix
            if index in region:
                raise ValueError("Overlapping stellar profiles")
            region[index] = (i, m, s)
    return regions


def select(pixels, tile_shape, records, weights):
    """Estimate the rank savings, then charge the actual compressed model bytes."""
    grid, params = build(pixels.view(">f4"))
    if not params:
        return b"", {}
    regions = predictions(grid, params, pixels.shape, tile_shape)
    tiles_wide = (pixels.shape[1] + tile_shape[1] - 1) // tile_shape[1]
    savings = np.zeros(len(params))
    for (ty, tx), region in regions.items():
        shape, ranks, words, counts = records[ty * tiles_wide + tx]
        flux = words.astype(">u4", copy=False).view(">f4").astype(float)
        if words.size < 2 or not np.isfinite(flux).all():
            continue
        for group, base in spatial.groups(ranks, shape, words, counts, weights):
            for idx in group:
                if idx in region:
                    i, mean, sigma = region[idx]
                    new = star_model(base, flux, mean, sigma)
                    rank = ranks[idx]
                    savings[i] += np.log2(new[rank] / base[rank])
    keep = savings > 8 * (STAR.size + 1)
    chosen = [param for param, retain in zip(params, keep) if retain]
    side = zlib.compress(grid + b"".join(chosen), level=9)
    gross = savings[keep].sum() / 8
    if gross <= len(side) + 2:
        return b"", {}
    return side, predictions(grid, chosen, pixels.shape, tile_shape)


def unpack(side, shape, tile_shape):
    decoder = zlib.decompressobj()
    limit = GRID_BYTES + MAX_STARS * STAR.size
    try:
        data = decoder.decompress(side, limit + 1)
    except zlib.error as error:
        raise ValueError("Invalid compressed stellar profiles") from error
    size = len(data) - GRID_BYTES
    if (not decoder.eof or decoder.unused_data
            or not 0 < size <= MAX_STARS * STAR.size or size % STAR.size):
        raise ValueError("Invalid stellar profile table")
    params = [data[i:i + STAR.size] for i in range(GRID_BYTES, len(data), STAR.size)]
    return predictions(data[:GRID_BYTES], params, shape, tile_shape)


def groups(ranks, shape, words, counts, weights, region):
    """Apply the PSF likelihood within each of the existing spatial passes."""
    flux = words.astype(">u4", copy=False).view(">f4").astype(float)
    if not np.isfinite(flux).all():
        yield from spatial.groups(ranks, shape, words, counts, weights)
        return
    for group, base in spatial.groups(ranks, shape, words, counts, weights):
        ordinary = [idx for idx in group if idx not in region]
        if ordinary:
            yield np.asarray(ordinary), base
        for idx in group:
            if idx in region:
                _, mean, sigma = region[idx]
                yield np.array([idx]), star_model(base, flux, mean, sigma)
