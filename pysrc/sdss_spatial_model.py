"""Condition tile-rank probabilities on neighbors decoded in earlier passes."""

from functools import lru_cache

import numpy as np

BINS = 16
REFINEMENT_STEPS = (2, 1)
TABLE_SHAPE = (2 * len(REFINEMENT_STEPS), BINS, BINS)


@lru_cache(maxsize=32)
def passes(shape):
    """Refine a four-pixel grid at two scales, diagonals before axial sites."""
    y, x = np.indices(shape)
    flat = np.arange(y.size).reshape(shape)
    stride = 2 * REFINEMENT_STEPS[0]
    result = [flat[(y % stride == 0) & (x % stride == 0)]]
    for step in REFINEMENT_STEPS:
        active = (y % step == 0) & (x % step == 0)
        odd_y = y % (2 * step) == step
        odd_x = x % (2 * step) == step
        for mask, offsets in (
            (active & odd_y & odd_x, ((-1, -1), (-1, 1), (1, -1), (1, 1))),
            (active & (odd_y ^ odd_x), ((-1, 0), (1, 0), (0, -1), (0, 1))),
        ):
            row, col = y[mask], x[mask]
            neighbors_y = row[:, None] + step * np.array([dy for dy, _ in offsets])
            neighbors_x = col[:, None] + step * np.array([dx for _, dx in offsets])
            valid = ((0 <= neighbors_y) & (neighbors_y < shape[0])
                     & (0 <= neighbors_x) & (neighbors_x < shape[1]))
            neighbors = np.where(valid, neighbors_y * shape[1] + neighbors_x, 0)
            result.append((flat[mask], neighbors, valid))
    return result


def palette_context(words, counts):
    flux = words.astype(">u4", copy=False).view(">f4").astype(np.float64)
    order = np.argsort(flux, kind="stable")
    quantile = np.empty(words.size, dtype=np.int32)
    ordered_counts = counts[order]
    quantile[order] = ((2 * np.cumsum(ordered_counts) - ordered_counts) * BINS
                       // (2 * counts.sum()))
    return flux, order, quantile


def contexts(ranks, neighbors, valid, flux, order, quantile):
    values = flux[ranks[neighbors]]
    average = np.where(valid, values, 0).sum(axis=1) / valid.sum(axis=1)
    indices = np.searchsorted(flux[order], average).clip(0, order.size - 1)
    return quantile[order[indices]]


def fit(records):
    """Fit quantized probability multipliers and account for tile-level priors."""
    joints, priors = [], []
    for shape, ranks, words, counts in records:
        if words.size <= 1:
            continue
        flux, order, quantile = palette_context(words, counts)
        if not np.isfinite(flux).all():
            continue
        priors.append(np.bincount(quantile, weights=counts, minlength=BINS) / ranks.size)
        joint = []
        for targets, neighbors, valid in passes(shape)[1:]:
            labels = contexts(ranks, neighbors, valid, flux, order, quantile)
            indices = labels * BINS + quantile[ranks[targets]]
            joint.append(np.bincount(indices, minlength=BINS * BINS).reshape(BINS, BINS))
        joints.append(joint)
    if not joints:
        return np.zeros(TABLE_SHAPE, dtype=np.int8)
    joint = np.asarray(joints).transpose(1, 0, 2, 3)
    prior = np.asarray(priors)
    weights = np.ones(TABLE_SHAPE)
    totals = joint.sum(axis=-1)
    observed = joint.sum(axis=1) + 8
    for _ in range(12):
        normalization = np.einsum("tb,pcb->ptc", prior, weights)
        expected = np.einsum("ptc,tb->pcb", totals / normalization, prior) * weights + 8
        weights *= observed / expected
    return np.rint(np.log2(weights) * 32).clip(-127, 127).astype(np.int8)


def groups(ranks, shape, words, counts, weights):
    """Yield index sets in an order shared by the range encoder and decoder."""
    flux, order, quantile = palette_context(words, counts)
    if not np.isfinite(flux).all():
        yield np.arange(ranks.size), counts
        return
    anchor, *refinements = passes(shape)
    yield anchor, counts
    for (targets, neighbors, valid), table in zip(refinements, weights):
        if not targets.size:
            continue
        labels = contexts(ranks, neighbors, valid, flux, order, quantile)
        order_by_label = np.argsort(labels, kind="stable")
        grouped = targets[order_by_label]
        sorted_labels = labels[order_by_label]
        edges = np.r_[0, np.flatnonzero(np.diff(sorted_labels)) + 1, grouped.size]
        for start, end in zip(edges[:-1], edges[1:]):
            yield grouped[start:end], counts * table[sorted_labels[start], quantile]
