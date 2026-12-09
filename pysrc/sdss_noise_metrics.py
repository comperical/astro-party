"""Measure and map residual spread and ideal probabilities on the detector grid."""

import numpy as np

SIGNAL_EDGES = (0, 1.5, 3, 6, 12, 24, 64, np.inf)


def central_width(values):
    lower, upper = np.percentile(values, (16, 84))
    return float(upper - lower) / 2


def ideal_information(residual, groups):
    """Calculate -log2(p) from empirical histograms used by the archive."""
    info = np.empty(residual.shape, np.float32)
    for label in np.unique(groups):
        selected = groups == label
        sample = residual[selected]
        ranks = sample - sample.min()
        counts = np.bincount(ranks)
        info[selected] = np.log2(sample.size / counts[ranks])
    return info


def tile_statistics(residual, information, tile, sigma):
    height, width = residual.shape
    y, x = np.arange(0, height, tile), np.arange(0, width, tile)
    sizes = np.outer(np.diff(y, append=height), np.diff(x, append=width))

    def sums(values):
        return np.add.reduceat(np.add.reduceat(values, y, axis=0), x, axis=1)

    clipped = np.clip(residual, -6 * sigma, 6 * sigma).astype(np.float64)
    center = sums(clipped) / sizes
    spread = np.sqrt(np.maximum(sums(clipped * clipped) / sizes - center**2, 0))
    return spread, sums(information) / sizes


def brightness_bins(predicted, sigma):
    center = np.median(predicted[::19, ::19])
    score = np.maximum(predicted - center, 0)
    return np.searchsorted(np.asarray(SIGNAL_EDGES[1:-1]) * sigma, score, side="right").astype(np.uint8)


def brightness_statistics(residual, predicted, information, sigma):
    codes = brightness_bins(predicted, sigma)
    summary = []
    for index, (low, high) in enumerate(zip(SIGNAL_EDGES, SIGNAL_EDGES[1:])):
        allowed = codes == index
        if allowed.any():
            data = residual[allowed]
            summary.append({"low": low, "high": high if np.isfinite(high) else None, "pixels": data.size,
                            "spread": central_width(data), "bits": float(information[allowed].mean())})
    return summary


def residual_lags(residual, predicted, sigma, lags=(1, 2, 4, 8, 16, 32)):
    """Inspect faint pixels whose residuals lie within four central widths."""
    center = np.median(predicted[::19, ::19])
    faint = (np.abs(predicted - center) <= sigma) & (np.abs(residual) <= 4 * sigma)
    rows = []
    for lag in lags:
        row = {"lag": lag}
        for axis, before, after in (("x", np.s_[::2, :-lag:2], np.s_[::2, lag::2]),
                                     ("y", np.s_[:-lag:2, ::2], np.s_[lag::2, ::2])):
            mask = faint[before] & faint[after]
            first, second = residual[before][mask], residual[after][mask]
            correlation = None
            if len(first) > 1 and np.ptp(first) and np.ptp(second):
                correlation = float(np.corrcoef(first, second)[0, 1])
            row[axis] = {"pairs": int(mask.sum()), "correlation": correlation}
        rows.append(row)
    return rows
