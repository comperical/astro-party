"""Choose compact count-plane coding with all prediction side data charged."""

import struct
import zlib
from collections import Counter

import numpy as np

from sdss_count_alphabet import TAG as ALPHABET_TAG, expand as expand_alphabet, pack as pack_alphabet
from sdss_count_context import decode_counts, distribution, encode_counts, groups
from sdss_detector_patches import (
    ASTRONOMICAL, FLAT, INTERPOLATED, median_grid, pack_grid, predict_grid, scene_grid, unpack_grid,
)

LENGTH = struct.Struct(">I")


def compact_table(legacy):
    alphabet = LENGTH.unpack_from(legacy)[0]
    end = LENGTH.size + 8 * alphabet
    table = zlib.compress(legacy[:end])
    compact = b"Z" + LENGTH.pack(len(table)) + table + legacy[end:]
    raw = b"R" + legacy
    return compact if len(compact) < len(raw) else raw


def expand_table(payload):
    if payload[:1] == b"R":
        return payload[1:]
    if payload[:1] == ALPHABET_TAG:
        return expand_alphabet(payload)
    if payload[:1] != b"Z":
        raise ValueError("Unknown detector alphabet packing")
    length = LENGTH.unpack_from(payload, 1)[0]
    end = 1 + LENGTH.size + length
    if end > len(payload):
        raise ValueError("Truncated detector alphabet")
    return zlib.decompress(payload[1 + LENGTH.size:end]) + payload[end:]


def repack_table(payload):
    if not payload or payload[:1] == ALPHABET_TAG:
        return payload
    candidate = pack_alphabet(expand_table(payload))
    return candidate if len(candidate) < len(payload) else payload


def repack_body(payload):
    mode = payload[:1]
    if mode in (b"P", b"N", b"G"):
        from sdss_detector_network import LENGTH as WEIGHT_LENGTH
        from sdss_detector_patches import GRID_HEADER

        header = 1 if mode == b"P" else 1 + WEIGHT_LENGTH.size + WEIGHT_LENGTH.unpack_from(payload, 1)[0]
        _, _, length = GRID_HEADER.unpack_from(payload, header)
        offset = header + GRID_HEADER.size + length
        stream = payload[offset:]
        if mode != b"G":
            return bytes(payload[:offset]) + bytes(repack_table(stream))
        cursor = 1
        parts = [bytes(stream[:1])]
        for _ in range(stream[0]):
            length = LENGTH.unpack_from(stream, cursor)[0]
            cursor += LENGTH.size
            revised = repack_table(stream[cursor:cursor + length])
            parts.extend((LENGTH.pack(len(revised)), revised))
            cursor += length
        if cursor != len(stream):
            raise ValueError("Invalid detector amplifier stream lengths")
        return bytes(payload[:offset]) + b"".join(parts)
    if mode in (b"C", b"A", b"J", b"K"):
        return payload
    return repack_table(payload)


def estimate(values):
    histogram = bytearray()
    entropy = distribution(values, histogram)
    return entropy + min(len(histogram), len(zlib.compress(histogram)) + LENGTH.size) + 10


def choose_body(counts, legacy, remainder, skip_rows, name, model):
    """Select by estimated code length, then compare the actual range streams."""
    from sdss_detector_codec import encode_plane

    reference = compact_table(legacy)
    candidate_estimate = len(reference)
    candidate = None

    # Test the coarse patch pedestal and its continuous integer interpolation.
    for spacing in (16, 32):
        measured = median_grid(counts, spacing)
        choices = [(FLAT, measured), (INTERPOLATED, measured)]
        if model and spacing == 16:
            astronomical = scene_grid(counts, remainder, skip_rows, spacing, name, model)
            if astronomical is not None:
                choices.append((ASTRONOMICAL, astronomical))
        for mode, grid in choices:
            side = pack_grid(grid, spacing, mode)
            delta = counts - predict_grid(grid, counts.shape, spacing, mode)
            expected = len(side) + estimate(delta) + 1
            if expected < candidate_estimate:
                candidate = (side, delta)
                candidate_estimate = expected

    # Contexts use only decoded neighbors. Global sky pixels tend to pool,
    # while brighter pixels acquire their own conditional histograms.
    table = bytearray()
    entropy = sum(distribution(values, table) for phase in range(4)
                  for values, _ in groups(counts, phase, "mean"))
    expected_context = entropy + len(zlib.compress(table)) + 10
    if expected_context < candidate_estimate:
        packed = b"C" + encode_counts(counts, "mean")
    elif candidate is not None:
        side, delta = candidate
        packed = b"P" + side + compact_table(encode_plane(delta))
    else:
        packed = reference
    return packed if len(packed) < len(reference) else reference


def decode_columns(payload, shape, decode_plane):
    sections = payload[0]
    if sections not in (2, 4) or shape[1] < sections:
        raise ValueError("Invalid detector amplifier partition")
    offset = 1
    width, remainder = divmod(shape[1], sections)
    parts = []
    for index in range(sections):
        length = LENGTH.unpack_from(payload, offset)[0]
        offset += LENGTH.size
        end = offset + length
        parts.append(decode_plane(expand_table(payload[offset:end]), (shape[0], width + (index < remainder))))
        offset = end
    if offset != len(payload):
        raise ValueError("Invalid detector amplifier stream lengths")
    return np.concatenate(parts, axis=1)


def body_storage(payload):
    """Count exact model, alphabet, and range stream bytes without decoding pixels."""
    from sdss_count_context import HEADER as CAUSAL_HEADER
    from sdss_detector_network import LENGTH as WEIGHT_LENGTH
    from sdss_detector_patches import GRID_HEADER
    from sdss_probability_tables import BUNDLE, bundle_end
    from sdss_residual_context import FAINT_CLASSES, HEADER as CONTEXT_HEADER, LEVELS

    def table_length(stream):
        if stream[:1] == b"R":
            return 1 + LENGTH.size + 8 * LENGTH.unpack_from(stream, 1)[0]
        if stream[:1] in (b"Z", ALPHABET_TAG):
            return 1 + LENGTH.size + LENGTH.unpack_from(stream, 1)[0]
        raise ValueError("Unknown detector alphabet packing")

    mode = bytes(payload[:1])
    if mode == b"C":
        framing = 1 + CAUSAL_HEADER.size
        table_bytes = CAUSAL_HEADER.unpack_from(payload, 1)[1]
        return Counter(framing=framing, tables=table_bytes, range_coded=len(payload) - framing - table_bytes)
    if mode not in (b"N", b"G", b"P", b"A", b"J", b"K"):
        table_bytes = table_length(payload)
        return Counter(tables=table_bytes, range_coded=len(payload) - table_bytes)

    start = 2 if mode == b"K" else 1
    partition = payload[1] if mode == b"K" else 0
    parts = Counter(framing=start)
    if mode != b"P":
        parts["weights"] = WEIGHT_LENGTH.size + WEIGHT_LENGTH.unpack_from(payload, start)[0]
        start += parts["weights"]
    parts["pedestal"] = GRID_HEADER.size + GRID_HEADER.unpack_from(payload, start)[2]
    stream = payload[start + parts["pedestal"]:]
    if mode in (b"A", b"J", b"K"):
        _, sections, _ = CONTEXT_HEADER.unpack_from(stream)
        offset = CONTEXT_HEADER.size
        parts["framing"] += offset
        if stream[offset:offset + 1] == BUNDLE:
            end = bundle_end(stream, offset)
            parts["tables"] = end - offset
            offset = end
        else:
            for _ in range(sections * (LEVELS + FAINT_CLASSES[partition] - 1)):
                size = 1 if stream[offset] == 0 else table_length(stream[offset:])
                parts["tables"] += size
                offset += size
        parts["range_coded"] = len(stream) - offset
    elif mode == b"G":
        offset = 1
        parts["framing"] += 1
        for _ in range(stream[0]):
            size = LENGTH.unpack_from(stream, offset)[0]
            offset += LENGTH.size
            table_bytes = table_length(stream[offset:offset + size])
            parts.update(framing=LENGTH.size, tables=table_bytes, range_coded=size - table_bytes)
            offset += size
    else:
        table_bytes = table_length(stream)
        parts.update(tables=table_bytes, range_coded=len(stream) - table_bytes)
    if parts.total() != len(payload):
        raise ValueError("Invalid detector count body lengths")
    return parts


def decode_body(payload, shape):
    from sdss_detector_codec import decode_plane

    mode = payload[:1]
    if mode == b"C":
        return decode_counts(payload[1:], shape)
    if mode == b"P":
        grid, stream = unpack_grid(payload[1:], shape)
        return grid + decode_plane(expand_table(stream), shape)
    if mode in (b"N", b"G", b"A", b"J", b"K"):
        from sdss_detector_network import transform, unpack_weights

        start = 2 if mode == b"K" else 1
        weights, offset = unpack_weights(payload[start:])
        grid, stream = unpack_grid(payload[start + offset:], shape)
        if mode in (b"A", b"J", b"K"):
            from sdss_residual_context import unpack_residuals

            return unpack_residuals(stream, grid, weights, pyramid=mode != b"A",
                                    partition=payload[1] if mode == b"K" else 0)
        if mode == b"G":
            residual = decode_columns(stream, shape, decode_plane)
        else:
            residual = decode_plane(expand_table(stream), shape)
        return transform(residual, grid, weights, inverse=True)
    return decode_plane(expand_table(payload), shape)


def body_diagnostics(payload, shape):
    """Read exact residuals, means, and probability groups from an archive body."""
    from sdss_count_context import label_neighbors, neighbors
    from sdss_detector_codec import decode_plane
    from sdss_detector_network import transform, unpack_weights
    from sdss_residual_context import FAINT_CLASSES, LEVELS, section_labels, unpack_residuals

    mode = payload[:1]
    sections = 1
    context = None
    if mode in (b"N", b"G", b"A", b"J", b"K"):
        start = 2 if mode == b"K" else 1
        weights, offset = unpack_weights(payload[start:])
        grid, stream = unpack_grid(payload[start + offset:], shape)
        if mode in (b"A", b"J", b"K"):
            partition = payload[1] if mode == b"K" else 0
            _, residual, mean, context, sections, _ = unpack_residuals(
                stream, grid, weights, details=True, pyramid=mode != b"A", partition=partition,
            )
            groups = context + section_labels(shape[1], sections, LEVELS + FAINT_CLASSES[partition] - 1)
        else:
            if mode == b"G":
                sections = stream[0]
                residual = decode_columns(stream, shape, decode_plane)
            else:
                residual = decode_plane(expand_table(stream), shape)
            mean = transform(residual, grid, weights, inverse=True) - residual
            groups = np.broadcast_to(section_labels(shape[1], sections) // LEVELS, shape)
    elif mode == b"P":
        mean, stream = unpack_grid(payload[1:], shape)
        residual = decode_plane(expand_table(stream), shape)
        groups = np.zeros(shape, dtype=np.uint8)
    else:
        counts = decode_body(payload, shape)
        mean = np.full(shape, int(np.rint(np.median(counts[::17, ::17]))), np.int32)
        residual = counts - mean
        groups = np.zeros(shape, dtype=np.uint8)
        if mode == b"C":
            variant = ("mean", "min", "max")[payload[1]]
            for phase in (1, 2, 3):
                index, adjacent = neighbors(counts, phase)
                groups[index] = 1 + (phase - 1) * 8 + label_neighbors(adjacent, variant)
    return residual, mean, groups, context, sections
