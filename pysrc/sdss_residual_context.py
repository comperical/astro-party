"""Share count alphabets between detector pixels with similar predicted noise."""

import struct

import constriction
import numpy as np

from sdss_count_alphabet import SIZE, pack as pack_alphabet
from sdss_count_context import PHASES, neighbors
from sdss_count_pyramid import PASSES, bright_prediction, improve, pixel_passes
from sdss_detector_network import phase_correction, transform
from sdss_probability_tables import read_alphabets

MODE = b"A"
HEADER = struct.Struct(">BBH")
CUTS = np.array([3, 6, 12, 24, 48, 128], dtype=np.int32)
LEVELS = len(CUTS) + 1
BRIGHTNESS, NEARBY = range(2)
PARTITIONED_MODE = b"K"
COARSE_PHASE, LOCAL_PEDESTAL, PREDICTOR_SHIFT = range(1, 4)
FAINT_CLASSES = {0: 1, COARSE_PHASE: 2, LOCAL_PEDESTAL: 5, PREDICTOR_SHIFT: 3}


def noise_scale(residuals):
    low, high = np.percentile(residuals[::19, ::19], [16, 84])
    return min(65535, max(4, round(2 * float(high - low))))


def section_labels(width, sections, levels=LEVELS):
    stride, remainder = divmod(width, sections)
    boundaries = np.cumsum([stride + (i < remainder) for i in range(sections - 1)])
    return (np.searchsorted(boundaries, np.arange(width), side="right") * levels).astype(np.uint8)


def faint_subdivision(labels, partition, pedestal, mean, background, noise, coarse):
    """Split context zero using information available before the current pass."""
    if partition == 0:
        return labels
    if partition == COARSE_PHASE:
        category = coarse
    elif partition == LOCAL_PEDESTAL:
        category = np.clip((pedestal - background) // max(1, noise // 32), -2, 2) + 2
    elif partition == PREDICTOR_SHIFT:
        category = np.sign(mean - pedestal) + 1
    else:
        raise ValueError("Unknown faint detector context")
    return np.where(labels == 0, category, labels + FAINT_CLASSES[partition] - 1).astype(np.uint8)


def bucket(prediction, background, adjacent, mode, noise):
    score = np.maximum(prediction - background, 0)
    if mode == NEARBY and adjacent is not None:
        score = np.maximum(score, np.ptp(adjacent, axis=0) // 4)
    return np.searchsorted(CUTS * noise, score * 8).astype(np.uint8)


def noise_labels(counts, prediction, background, noise, mode):
    labels = np.empty(counts.shape, dtype=np.uint8)
    for phase in range(len(PHASES)):
        index, adjacent = neighbors(counts, phase)
        labels[index] = bucket(prediction[index], background, adjacent, mode, noise)
    return labels


def alphabet(values):
    if not values.size:
        return None, b"\0", 0.0
    first = int(values.min())
    counts = np.bincount(values - first)
    present = np.flatnonzero(counts)
    weights = counts[present]
    symbols = present + first
    legacy = SIZE.pack(len(symbols)) + np.column_stack((symbols, weights)).astype(">i4").tobytes()
    table = pack_alphabet(legacy)
    entropy = float(np.dot(weights, np.log2(values.size / weights)) / 8)
    return (symbols, weights), table, entropy


def prepare(residuals, labels, sections, levels=LEVELS):
    table = bytearray()
    alphabets = []
    estimate = HEADER.size + 4
    groups = labels + section_labels(residuals.shape[1], sections, levels)
    for label in range(levels * sections):
        items, packed, entropy = alphabet(residuals[groups == label])
        table.extend(packed)
        alphabets.append(items)
        estimate += entropy + len(packed)
    return groups, alphabets, table, estimate


def pack_residuals(residuals, pedestal, weights, sections, baseline):
    counts = transform(residuals, pedestal, weights, inverse=True)
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    prediction = counts - residuals
    noise = noise_scale(residuals)
    best = None
    for mode in (NEARBY, BRIGHTNESS):
        labels = noise_labels(counts, prediction, background, noise, mode)
        for count in sorted({1, sections}):
            groups, alphabets, packed, estimate = prepare(residuals, labels, count)
            if estimate < baseline:
                baseline = estimate
                best = mode, count, groups, alphabets, packed
    if best is None:
        return None
    mode, sections, groups, alphabets, table = best
    return encode_prepared(residuals, groups, alphabets, table, mode, sections, noise)


def encode_prepared(residuals, groups, alphabets, table, mode, sections, noise, *, pyramid=False):
    models = []
    for items in alphabets:
        if items is None or len(items[0]) <= 1:
            models.append(None)
            continue
        symbols, frequencies = items
        lookup = np.empty(int(symbols[-1] - symbols[0] + 1), dtype=np.int32)
        lookup[symbols - symbols[0]] = np.arange(symbols.size, dtype=np.int32)
        models.append((lookup, int(symbols[0]), constriction.stream.model.Categorical(frequencies.astype(np.float32), perfect=False)))
    encoder = constriction.stream.queue.RangeEncoder()
    for index in pixel_passes(pyramid):
        labels = groups[index]
        values = residuals[index]
        for label, model in enumerate(models):
            if model is not None:
                lookup, first, distribution = model
                codes = lookup[values[labels == label] - first]
                if codes.size:
                    encoder.encode(codes, distribution)
    stream = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return HEADER.pack(mode, sections, noise) + table + stream


def pack_pyramid(counts, mean, pedestal, noise, sections, baseline):
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    prediction = improve(counts, mean, background, noise)
    residuals = counts - prediction
    labels = noise_labels(counts, prediction, background, noise, NEARBY)
    groups, alphabets, table, estimated = prepare(residuals, labels, sections)
    if estimated >= baseline:
        return None
    return encode_prepared(residuals, groups, alphabets, table, NEARBY, sections, noise, pyramid=True)


def pack_partitioned(residuals, labels, pedestal, mean, mode, sections, noise, baseline):
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    coarse = np.zeros(residuals.shape, dtype=np.uint8)
    coarse[::2, ::2] = 1
    best = None
    for partition in (LOCAL_PEDESTAL, COARSE_PHASE, PREDICTOR_SHIFT):
        contexts = faint_subdivision(labels, partition, pedestal, mean, background, noise, coarse)
        levels = LEVELS + FAINT_CLASSES[partition] - 1
        groups, alphabets, table, predicted = prepare(residuals, contexts, sections, levels)
        if predicted + 1 < baseline:
            baseline = predicted + 1
            best = partition, groups, alphabets, table
    if best is None:
        return None
    partition, groups, alphabets, table = best
    stream = encode_prepared(residuals, groups, alphabets, table, mode, sections, noise, pyramid=True)
    return partition, stream


def unpack_alphabets(payload, shape, levels):
    mode, sections, noise = HEADER.unpack_from(payload)
    if mode not in (BRIGHTNESS, NEARBY) or sections not in (1, 2, 4) or sections > shape[1] or noise < 4:
        raise ValueError("Invalid detector noise context header")
    tables, offset = read_alphabets(payload, HEADER.size, levels * sections)
    alphabets = []
    for table in tables:
        if table is None:
            alphabets.append((None, None, 0))
            continue
        symbols, frequencies = table.T
        model = constriction.stream.model.Categorical(frequencies.astype(np.float32), perfect=False) if symbols.size > 1 else None
        alphabets.append((symbols, model, int(frequencies.sum())))
    if sum(size for _, _, size in alphabets) != shape[0] * shape[1]:
        raise ValueError("Detector noise alphabets disagree with frame dimensions")
    decoder = constriction.stream.queue.RangeDecoder(np.frombuffer(payload[offset:], dtype="<u4").astype(np.uint32, copy=False))
    return mode, sections, noise, alphabets, decoder


def unpack_residuals(payload, pedestal, weights, *, details=False, pyramid=False, partition=0):
    if partition not in FAINT_CLASSES or (partition and not pyramid):
        raise ValueError("Invalid detector context partition")
    levels = LEVELS + FAINT_CLASSES[partition] - 1
    mode, sections, noise, alphabets, decoder = unpack_alphabets(payload, pedestal.shape, levels)
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    columns = section_labels(pedestal.shape[1], sections, levels)
    counts = np.empty(pedestal.shape, dtype=np.int32)
    residuals = np.empty_like(counts) if details else None
    prediction = np.empty_like(counts) if details else None
    contexts = np.empty(counts.shape, dtype=np.uint8) if details else None
    remaining = [size for _, _, size in alphabets]
    steps = PASSES if pyramid else tuple((False, phase) for phase in range(len(PHASES)))
    for (coarse, phase), position in zip(steps, pixel_passes(pyramid)):
        observed = counts[::2, ::2] if coarse else counts
        index, adjacent = neighbors(observed, phase)
        local = pedestal[position]
        mean = local if coarse or phase == 0 else local + phase_correction(adjacent, local, phase, background, weights)
        if pyramid and phase:
            mean = bright_prediction(observed, index, adjacent, phase, mean, background, noise)
        labels = bucket(mean, background, None if coarse else adjacent, mode, noise)
        labels = faint_subdivision(labels, partition, local, mean, background, noise, int(coarse))
        groups = labels + columns[position[1]]
        delta = np.empty_like(mean)
        for label, (symbols, model, _) in enumerate(alphabets):
            selected = groups == label
            n = int(selected.sum())
            if not n:
                continue
            remaining[label] -= n
            if remaining[label] < 0 or symbols is None:
                raise ValueError("Detector noise context used more pixels than expected")
            delta[selected] = symbols[0] if model is None else symbols[decoder.decode(model, n)]
        counts[position] = mean + delta
        if details:
            residuals[position] = delta
            prediction[position] = mean
            contexts[position] = labels
    if any(remaining):
        raise ValueError("Detector noise context omitted pixels from its probability tables")
    if details:
        return counts, residuals, prediction, contexts, sections, noise
    return counts
