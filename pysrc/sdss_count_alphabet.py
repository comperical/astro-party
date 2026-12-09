"""Repack empirical count tables while preserving their existing range streams."""

import struct
import zlib

import numpy as np

SIZE = struct.Struct(">I")
ANCHOR = struct.Struct(">Ii")
TAG = b"V"


def write_unsigned(output, values):
    for value in values.tolist():
        while value >= 128:
            output.append(128 | (value & 127))
            value >>= 7
        output.append(value)


def read_unsigned(data):
    value = shift = 0
    for character in data:
        value |= (character & 127) << shift
        if character < 128:
            if value > 0xffffffff:
                raise ValueError("Overflow in count alphabet integer")
            yield value
            value = shift = 0
        else:
            shift += 7
            if shift >= 35:
                raise ValueError("Overlong count alphabet integer")
    if shift:
        raise ValueError("Truncated count alphabet integer")


def pack(legacy):
    count = SIZE.unpack_from(legacy)[0]
    end = SIZE.size + 8 * count
    codes, frequencies = np.frombuffer(legacy[SIZE.size:end], dtype=">i4").reshape(count, 2).T
    table = bytearray(ANCHOR.pack(count, int(codes[0])))
    write_unsigned(table, np.diff(codes.astype(np.int64)) - 1)
    write_unsigned(table, frequencies - 1)
    packed = zlib.compress(table, level=9)
    return TAG + SIZE.pack(len(packed)) + packed + bytes(legacy[end:])


def expand(stream):
    size = SIZE.unpack_from(stream, 1)[0]
    start = 1 + SIZE.size
    end = start + size
    if end > len(stream):
        raise ValueError("Truncated compact count alphabet")
    return expand_raw(zlib.decompress(stream[start:end])) + bytes(stream[end:])


def expand_raw(raw):
    count, first = ANCHOR.unpack_from(raw)
    if not count or 2 * count - 1 > len(raw) - ANCHOR.size:
        raise ValueError("Invalid compact count alphabet size")
    values = np.fromiter(read_unsigned(raw[ANCHOR.size:]), dtype=np.int64)
    if values.size != 2 * count - 1:
        raise ValueError("Wrong number of compact count alphabet values")
    codes = np.cumsum(np.concatenate(([first], values[:count - 1] + 1)))
    frequencies = values[count - 1:] + 1
    if codes[-1] > 0x7fffffff or frequencies.max() > 0x7fffffff:
        raise ValueError("Compact count alphabet values exceed signed 32-bit bounds")
    table = np.column_stack((codes, frequencies)).astype(">i4").tobytes()
    return SIZE.pack(count) + table
