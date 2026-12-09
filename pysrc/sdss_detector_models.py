"""Compare detector body models using one decoded count plane per exposure."""

import numpy as np

from sdss_count_alphabet import pack as pack_alphabet
from sdss_count_pyramid import MODE as PYRAMID_MODE, improve
from sdss_detector_body import LENGTH, decode_body, repack_body
from sdss_detector_codec import encode_plane
from sdss_detector_network import transform
from sdss_detector_patches import INTERPOLATED, median_grid, pack_grid, predict_grid
from sdss_residual_context import (
    BRIGHTNESS, MODE, NEARBY, PARTITIONED_MODE, alphabet, encode_prepared,
    noise_labels, noise_scale, pack_partitioned, prepare,
)


def neural_body(residual, side, baseline):
    best = baseline
    for sections in (1, 2, 4):
        parts = np.array_split(residual, sections, axis=1)
        framing = 0 if sections == 1 else 1 + sections * LENGTH.size
        measurements = [alphabet(values.ravel()) for values in parts]
        expected = framing + sum(len(table) + ideal + 4 for _, table, ideal in measurements)
        if len(side) + 1 + expected >= len(best):
            continue
        streams = [pack_alphabet(encode_plane(part)) for part in parts]
        if sections == 1:
            candidate = b"N" + side + streams[0]
        else:
            candidate = b"G" + side + bytes([sections]) + b"".join(
                LENGTH.pack(len(stream)) + stream for stream in streams
            )
        if len(candidate) < len(best):
            best = candidate
    return best


def best_context(residual, alternatives):
    """Return the prepared model with the shortest entropy-plus-table estimate."""
    best = None
    for mode, sections, labels in alternatives:
        groups, alphabets, table, expected = prepare(residual, labels, sections)
        if best is None or expected < best[0]:
            best = expected, mode, sections, groups, alphabets, table
    return best


def select_body(body, shape, weights, packed_weights):
    """Keep the existing stream whenever it is no longer than the tested models."""
    best = repack_body(body)
    if min(shape) < 4:
        return best
    counts = decode_body(best, shape)
    spacing = 32
    grid = median_grid(counts, spacing)
    pedestal = predict_grid(grid, shape, spacing, INTERPOLATED)
    side = packed_weights + pack_grid(grid, spacing, INTERPOLATED)
    residual = transform(counts, pedestal, weights)
    best = neural_body(residual, side, best)
    mean = counts - residual
    noise = noise_scale(residual)
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    sections = (1, 2, 4) if best[:1] == b"G" else (1, 2)
    prepared = best_context(residual, (
        (mode, count, labels)
        for mode in (NEARBY, BRIGHTNESS)
        for labels in (noise_labels(counts, mean, background, noise, mode),)
        for count in sections
    ))
    expected, mode, count, groups, alphabets, table = prepared
    if 1 + len(side) + expected < len(best):
        coded = MODE + side + encode_prepared(residual, groups, alphabets, table, mode, count, noise)
        if len(coded) < len(best):
            best = coded

    prediction = improve(counts, mean, background, noise)
    residual = counts - prediction
    labels = noise_labels(counts, prediction, background, noise, NEARBY)
    expected, mode, count, groups, alphabets, table = best_context(
        residual, ((NEARBY, count, labels) for count in sections),
    )
    if 1 + len(side) + expected < len(best):
        coded = PYRAMID_MODE + side + encode_prepared(
            residual, groups, alphabets, table, mode, count, noise, pyramid=True,
        )
        if len(coded) < len(best):
            best = coded
    updated = pack_partitioned(residual, labels, pedestal, prediction, mode, count, noise,
                               len(best) - 1 - len(side))
    if updated is not None:
        partition, stream = updated
        coded = PARTITIONED_MODE + bytes([partition]) + side + stream
        if len(coded) < len(best):
            best = coded
    return best
