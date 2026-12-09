"""A portable fixed-point causal predictor for a structured detector count plane."""

import struct
import zlib

import numpy as np

from sdss_count_context import neighbors

QUANTIZATION = 256
AMPLITUDE = 12
FEATURES = 11
WIDTH = 16
SIZE = (FEATURES * WIDTH + WIDTH * 2 + 1) * 2
LENGTH = struct.Struct(">H")


def pack_weights(path):
    with np.load(path) as data:
        weights = [data[f"arr_{i}"] for i in range(4)]
    if [x.shape for x in weights] != [(FEATURES, WIDTH), (WIDTH,), (WIDTH,), (1,)]:
        raise ValueError("Unexpected patch network dimensions")
    fixed = np.rint(np.concatenate([x.astype(float).ravel() for x in weights]) * QUANTIZATION)
    if not (np.isfinite(fixed).all() and (abs(fixed) <= 32767).all()):
        raise ValueError("Invalid patch network weights")
    data = zlib.compress(fixed.astype(">i2").tobytes())
    return LENGTH.pack(len(data)) + data


def unpack_weights(payload):
    length = LENGTH.unpack_from(payload)[0]
    end = LENGTH.size + length
    data = zlib.decompress(payload[LENGTH.size:end])
    if len(data) != SIZE:
        raise ValueError("Invalid patch network weight length")
    weights = np.frombuffer(data, dtype=">i2").astype(np.float64)
    separator = FEATURES * WIDTH
    matrix = weights[:separator].reshape(FEATURES, WIDTH)
    offset, vector, intercept = np.split(weights[separator:], [WIDTH, WIDTH * 2])
    return (matrix, offset, vector, intercept), end


def correction(near, local, phase, median, weights):
    fixed = QUANTIZATION
    x = np.clip(((near - local) * fixed + AMPLITUDE // 2) // AMPLITUDE, -16 * fixed, 16 * fixed)
    inputs = np.empty((x.shape[1], FEATURES), dtype=np.float64)
    inputs[:, :4] = x.T
    inputs[:, 4] = (x.sum(axis=0) + 2) // 4
    inputs[:, 5] = (np.abs(x).sum(axis=0) + 2) // 4
    inputs[:, 6] = x.max(axis=0) - x.min(axis=0)
    inputs[:, 7] = np.clip(((local - median) * fixed + 32) // 64, -8 * fixed, 8 * fixed)
    inputs[:, 8:] = 0.
    inputs[:, 7 + phase] = fixed
    matrix, offset, vector, intercept = weights
    # Float64 serves as an exact integer accumulator here. All products
    # and sums in both dense layers are bounded below the 53-bit mantissa.
    hidden = np.maximum(inputs @ matrix + offset * fixed, 0.).astype(np.int64)
    hidden = (hidden + fixed // 2) // fixed
    output = (hidden.astype(np.float64) @ vector + intercept * fixed).astype(np.int64)
    return np.clip((AMPLITUDE * output + fixed**2 // 2) // fixed**2, -65536, 65536).astype(np.int32)


def phase_correction(adjacent, local, phase, median, weights):
    flat = local.ravel()
    known = adjacent.reshape(4, -1)
    prediction = np.empty_like(flat)
    # Bound the lifetime of the dense feature and hidden-layer arrays.
    for start in range(0, flat.size, 32768):
        stop = min(flat.size, start + 32768)
        prediction[start:stop] = correction(known[:, start:stop], flat[start:stop], phase, median, weights)
    return prediction.reshape(local.shape)


def transform(counts, pedestal, weights, *, inverse=False):
    """Transform the three causal phases, starting with decoded pedestal anchors."""
    replay = np.asarray(counts + pedestal if inverse else counts - pedestal, dtype=np.int32)
    median = int(np.rint(np.median(pedestal[::17, ::17])))
    for phase in (1, 2, 3):
        indices, adjacent = neighbors(replay if inverse else counts, phase)
        prediction = phase_correction(adjacent, pedestal[indices], phase, median, weights)
        replay[indices] += prediction if inverse else -prediction
    return replay
