"""Integer coarse-to-fine interpolation for bright detector structure."""

import numpy as np

from sdss_count_context import PHASES, neighbors

MODE = b"J"
CUBIC = ((-3, -1), (-1, 9), (1, 9), (3, -1))
FINE_PASSES = tuple((False, phase) for phase in range(1, 4))
PASSES = tuple((True, phase) for phase in range(4)) + FINE_PASSES


def reflect(axis, length):
    if length < 2:
        return np.zeros_like(axis)
    edge = length - 1
    folded = axis % (2 * edge)
    return np.minimum(folded, 2 * edge - folded)


def bright_prediction(counts, index, adjacent, phase, baseline, background, noise):
    low, high = adjacent.min(axis=0), adjacent.max(axis=0)
    selected = low - background >= (noise + 1) // 2
    if not selected.any():
        return baseline
    row, col = np.where(selected)
    y, x = index
    yy, xx = y.ravel()[row], x.ravel()[col]
    height, width = counts.shape
    if phase == 1:
        cubic = np.zeros(yy.size, dtype=np.int32)
        for dy, weight_y in CUBIC:
            for dx, weight_x in CUBIC:
                cubic += (weight_y * weight_x) * counts[reflect(yy + dy, height), reflect(xx + dx, width)]
        cubic = (cubic + 128) // 256
    else:
        far = (counts[yy, reflect(xx - 3, width)] + counts[yy, reflect(xx + 3, width)]
               + counts[reflect(yy - 3, height), xx] + counts[reflect(yy + 3, height), xx])
        cubic = (9 * adjacent[:, selected].sum(axis=0) - far + 16) // 32
    revised = baseline.copy()
    revised[selected] = np.clip(cubic, low[selected] - noise, high[selected] + noise)
    return revised


def improve(counts, prediction, background, noise):
    """Evaluate the same causal stencil on known counts before encoding."""
    revised = prediction.copy()
    for coarse, phase in PASSES:
        if phase:
            observed = counts[::2, ::2] if coarse else counts
            estimate = revised[::2, ::2] if coarse else revised
            index, adjacent = neighbors(observed, phase)
            estimate[index] = bright_prediction(observed, index, adjacent, phase, estimate[index], background, noise)
    return revised


def pixel_passes(pyramid):
    if not pyramid:
        return [(slice(y, None, 2), slice(x, None, 2)) for y, x in PHASES]
    old_anchors = [(slice(y * 2, None, 4), slice(x * 2, None, 4)) for y, x in PHASES]
    return old_anchors + [(slice(y, None, 2), slice(x, None, 2)) for y, x in PHASES[1:]]
