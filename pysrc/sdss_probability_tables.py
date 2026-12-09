"""Store empirical detector alphabets in a shared compressed block."""

import lzma
import struct
import zlib

import numpy as np

from sdss_count_alphabet import ANCHOR, SIZE, TAG, expand_raw, read_unsigned, write_unsigned

BUNDLE = b"M"
BUNDLE_HEADER = struct.Struct(">cBI")
METHODS = ("deflate", "lzma", "delta-deflate", "delta-lzma")
FILTERS = [{"id": lzma.FILTER_LZMA2, "dict_size": 65536}]


def context_region(body):
    from sdss_archive_weights import weight_span
    from sdss_detector_patches import GRID_HEADER
    from sdss_residual_context import FAINT_CLASSES, HEADER, LEVELS

    mode = bytes(body[:1])
    if mode not in (b"A", b"J", b"K"):
        return None
    _, end = weight_span(body)
    _, _, grid_bytes = GRID_HEADER.unpack_from(body, end)
    offset = end + GRID_HEADER.size + grid_bytes
    _, sections, _ = HEADER.unpack_from(body, offset)
    partition = body[1] if mode == b"K" else 0
    count = sections * (LEVELS + FAINT_CLASSES[partition] - 1)
    return offset + HEADER.size, count


def legacy_tables(payload, start, count):
    """Return the existing variable-length tables and the start of the range stream."""
    end = start
    tables = []
    for _ in range(count):
        marker = payload[end:end + 1]
        if marker == b"\0":
            tables.append(None)
            end += 1
            continue
        if marker != TAG:
            raise ValueError("Missing detector noise context alphabet")
        begin = end + 1 + SIZE.size
        end = begin + SIZE.unpack_from(payload, end + 1)[0]
        if end > len(payload):
            raise ValueError("Truncated detector noise context alphabet")
        tables.append(zlib.decompress(payload[begin:end]))
    return tables, end


def zigzag(values):
    return (values << 1) ^ (values >> 63)


def unzigzag(values):
    return (values >> 1) ^ -(values & 1)


def concatenate_tables(tables, difference=False):
    output = bytearray()
    for table in tables:
        if table is None:
            output.append(0)
            continue
        count, first = ANCHOR.unpack_from(table)
        write_unsigned(output, np.array((count, zigzag(first)), dtype=np.int64))
        values = table[ANCHOR.size:]
        if difference:
            unpacked = np.fromiter(read_unsigned(values), dtype=np.int64)
            freqs = unpacked[count - 1:]
            write_unsigned(output, unpacked[:count - 1])
            write_unsigned(output, zigzag(np.diff(freqs, prepend=0)))
        else:
            output.extend(values)
    return output


def deflate(data):
    encoder = zlib.compressobj(level=9, wbits=-15)
    return encoder.compress(data) + encoder.flush()


def pack_candidates(tables):
    absolute = concatenate_tables(tables)
    delta = concatenate_tables(tables, difference=True)
    for method, (data, xz) in enumerate(((absolute, False), (absolute, True), (delta, False), (delta, True))):
        packed = lzma.compress(data, format=lzma.FORMAT_RAW, filters=FILTERS) if xz else deflate(data)
        yield METHODS[method], BUNDLE_HEADER.pack(BUNDLE, method, len(packed)) + packed


def bundle_end(payload, offset):
    marker, method, size = BUNDLE_HEADER.unpack_from(payload, offset)
    end = offset + BUNDLE_HEADER.size + size
    if marker != BUNDLE or method >= len(METHODS) or not size or end > len(payload):
        raise ValueError("Invalid detector probability table block")
    return end


def read_alphabets(payload, start, count):
    """Read identical symbol and frequency pairs from either stored format."""
    if payload[start:start + 1] != BUNDLE:
        raw, end = legacy_tables(payload, start, count)
        tables = [np.frombuffer(expand_raw(table), dtype=">i4", offset=SIZE.size).reshape(-1, 2)
                  if table is not None else None for table in raw]
        return tables, end
    end = bundle_end(payload, start)
    _, method, _ = BUNDLE_HEADER.unpack_from(payload, start)
    packed = payload[start + BUNDLE_HEADER.size:end]
    raw = (lzma.decompress(packed, format=lzma.FORMAT_RAW, filters=FILTERS) if method % 2
           else zlib.decompress(packed, wbits=-15))
    values = np.fromiter(read_unsigned(raw), dtype=np.int64)
    tables = []
    offset = 0
    for _ in range(count):
        if offset >= values.size:
            raise ValueError("Truncated detector probability table block")
        symbols = int(values[offset])
        offset += 1
        if not symbols:
            tables.append(None)
            continue
        if offset + 2 * symbols > values.size:
            raise ValueError("Truncated detector probability table values")
        first = unzigzag(values[offset])
        freqs = values[offset + symbols:offset + 2 * symbols]
        if method >= 2:
            freqs = np.cumsum(unzigzag(freqs))
        codes = np.cumsum(np.concatenate(([first], values[offset + 1:offset + symbols] + 1)))
        if (codes[-1] > 0x7fffffff or freqs.max() >= 0x7fffffff or freqs.min() < 0):
            raise ValueError("Detector probability table values exceed integer bounds")
        tables.append(np.column_stack((codes, freqs + 1)).astype(">i4"))
        offset += 2 * symbols
    if offset != values.size:
        raise ValueError("Unexpected trailing detector probability table values")
    return tables, end
