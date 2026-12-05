"""Generate and compare independent and spatial draws from an M101 range model."""

import argparse
import bz2
from pathlib import Path

import numpy as np

from compress_sdss import OVERLAP_ROWS, frame_key, image, tiles
from m101_experiment import png
from sdss_range_codec import TILE_SHAPES, decode, encode


def neighbor_statistics(pixels, shape):
    centered = np.empty_like(pixels)
    for tile, output in zip(tiles(pixels, *shape), tiles(centered, *shape)):
        output[:] = tile - tile.mean()

    statistics = []
    for axis, width in enumerate(shape):
        values = np.moveaxis(centered, axis, 0)
        interior = np.arange(1, values.shape[0]) % width != 0
        correlation = np.corrcoef(values[:-1][interior].ravel(),
                                  values[1:][interior].ravel())[0, 1]
        jumps = np.abs(np.diff(np.moveaxis(pixels, axis, 0), axis=0))
        statistics.append((correlation, jumps[interior].mean(), jumps[~interior].mean()))
    return statistics


def spatial_draw(independent, shape, correlations, rng):
    """Order the sampled values by a shared, spatially correlated Gaussian field."""
    field = rng.standard_normal(independent.shape)
    for axis, correlation in enumerate(correlations):
        values = np.moveaxis(field, axis, 0)
        scale = np.sqrt(1 - correlation**2)
        for index in range(1, len(values)):
            values[index] = correlation * values[index - 1] + scale * values[index]

    output = np.empty_like(independent)
    for sample, field_tile, tile in zip(tiles(independent, *shape), tiles(field, *shape),
                                        tiles(output, *shape)):
        ordered = np.empty(sample.size, dtype=sample.dtype)
        ordered[np.argsort(field_tile, axis=None)] = np.sort(sample, axis=None)
        tile[:] = ordered.reshape(tile.shape)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original M101 frame (.fits.bz2)")
    parser.add_argument("output", type=Path, help="Output spatial preview (.png)")
    parser.add_argument("--conditional", action="store_true",
                        help="Sample the lossless codec's coarse-to-fine probability model")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for the draw")
    args = parser.parse_args()

    source = bz2.decompress(args.source.read_bytes())
    shape = TILE_SHAPES[frame_key(args.source.stem)[2]]
    payload = encode(source, OVERLAP_ROWS, *shape)
    if payload is None:
        raise ValueError("Frame cannot be represented by the range codec")
    observed = image(source)[OVERLAP_ROWS:].view(">f4").astype(np.float64)
    independent = image(decode(payload, OVERLAP_ROWS, rng=np.random.default_rng(args.seed)))
    independent = independent[OVERLAP_ROWS:].view(">f4").astype(np.float64)
    original_stats = neighbor_statistics(observed, shape)
    if args.conditional:
        conditional = encode(source, OVERLAP_ROWS, *shape, spatial=True)
        sampled = decode(conditional, OVERLAP_ROWS, rng=np.random.default_rng(args.seed),
                         spatial=True)
        refined = image(sampled)[OVERLAP_ROWS:].view(">f4").astype(np.float64)
    else:
        coefficients = [np.clip(row[0], 0, 0.98) for row in original_stats]
        refined = spatial_draw(independent, shape, coefficients, np.random.default_rng(args.seed + 1))
    low, high = np.percentile(observed, [1, 99.8])
    levels = np.clip((refined - low) / (high - low), 0, 1)
    stretched = np.uint8(np.arcsinh(levels * 10) / np.arcsinh(10) * 255)
    png(args.output, np.repeat(stretched[..., None], 3, axis=2))

    print("Axis statistics (vertical, horizontal): correlation, within-tile jump, boundary jump")
    print("Original:", original_stats)
    print("Independent:", neighbor_statistics(independent, shape))
    print("Conditional:" if args.conditional else "Spatial:", neighbor_statistics(refined, shape))


if __name__ == "__main__":
    main()
