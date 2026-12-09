"""Reversible structural models for the SDSS detector-count archive."""

from io import BytesIO
import lzma
import struct
import zlib

from astropy.io import fits
import numpy as np

from compress_sdss import FITS_BLOCK, image_layout
from sdss_detector_model import EMPTY_PRIMARY

# Byte ranges in the original FITS remainder, followed by the sky mesh shape.
METADATA_LAYOUT = struct.Struct(">IIHH")
REFERENCED = 8
REFERENCED_TEMPLATE = 9
LAYOUT_MODE = 10
DEPENDENT_METADATA = (REFERENCED, REFERENCED_TEMPLATE)
SKY_OVERLAP_ROWS = 22


def calibration_layout(remainder):
    start, rows, columns = image_layout(remainder)
    extension = start + (-rows * columns * 4) % FITS_BLOCK
    with fits.open(BytesIO(EMPTY_PRIMARY + remainder[extension:]), memmap=False) as hdus:
        table = hdus[2]
        names = table.columns.names
        mesh = table.data["ALLSKY"][0]
        if (hdus[1].data.shape != (columns,) or names != ["ALLSKY", "XINTERP", "YINTERP"]
                or len(table.data) != 1 or mesh.ndim != 2 or mesh.dtype.itemsize != 4
                or table.data["XINTERP"][0].shape != (columns,)
                or table.data["YINTERP"][0].shape != (rows,)):
            raise ValueError("Unexpected SDSS metadata layout")
        base = extension - len(EMPTY_PRIMARY)
        calibrate = hdus[1].fileinfo()["datLoc"] + base
        sky = table.fileinfo()["datLoc"] + base
    return calibrate, sky, *mesh.shape


def geometry(remainder, layout):
    calibrate, sky, mesh_rows, mesh_columns = layout
    _, rows, columns = image_layout(remainder)
    xinterp = sky + mesh_rows * mesh_columns * 4
    yinterp = xinterp + columns * 4
    return ((calibrate, (1, columns)), (sky, (mesh_rows, mesh_columns)),
            (xinterp, (1, columns)), (yinterp, (1, rows)))


def difference(words, axis):
    """Modulo-2**32 difference, keeping the first element as an anchor."""
    result = words.copy()
    if axis == 0:
        result[1:] -= words[:-1]
    else:
        result[:, 1:] -= words[:, :-1]
    return result


def transform_metadata(remainder, layout, sky_order, *, inverse=False):
    result = bytearray(remainder)
    for index, (offset, shape) in enumerate(geometry(remainder, layout)):
        length = shape[0] * shape[1]
        end = offset + 4 * length
        if end > len(remainder):
            raise ValueError("Invalid detector metadata range")
        axes = ((0, 1) if sky_order == 3 else (0,) * sky_order) if index == 1 else (1,)
        if inverse:
            words = np.frombuffer(remainder[offset:end], dtype=np.uint8).reshape(4, length).T.copy()
            words = words.view(">u4").reshape(shape).astype(np.uint32)
            if sky_order == 3:
                words = (words >> 1) ^ (np.uint32(0) - (words & 1))
            for axis in reversed(axes):
                words = np.cumsum(words, axis=axis, dtype=np.uint32)
            result[offset:end] = words.astype(">u4").tobytes()
        else:
            words = np.frombuffer(remainder, dtype=">u4", count=length, offset=offset).reshape(shape)
            words = words.astype(np.uint32)
            for axis in axes:
                words = difference(words, axis)
            if sky_order == 3:
                words = (words << 1) ^ (np.uint32(0) - (words >> 31))
            result[offset:end] = words.astype(">u4").view(np.uint8).reshape(length, 4).T.tobytes()
    return result


def metadata_candidates(remainder):
    layout = calibration_layout(remainder)
    header = METADATA_LAYOUT.pack(*layout)
    results = {}
    for order in (0, 1, 2, 3):
        data = transform_metadata(remainder, layout, order)
        results[f"zlib-{order}"] = bytes([order]) + header + zlib.compress(data)
        results[f"lzma-{order}"] = bytes([order + 4]) + header + lzma.compress(data, preset=1)
    return results


def encode_metadata(remainder, baseline):
    """Store a compact exact model when the saved FITS bytes pay for it."""
    try:
        layout = calibration_layout(remainder)
    except (ValueError, OSError, KeyError, IndexError):
        return b"\xff" + baseline
    # Selected by held-out metadata estimates.
    order = 3
    transformed = transform_metadata(remainder, layout, order)
    candidate = bytes([order + 4]) + METADATA_LAYOUT.pack(*layout) + lzma.compress(transformed, preset=1)
    return candidate if len(candidate) < len(baseline) + 1 else b"\xff" + baseline


def referenced_transform(remainder, layout, previous, *, inverse=False):
    past_layout = calibration_layout(previous)
    past = transform_metadata(previous, past_layout, 3)
    components = list(zip(geometry(previous, past_layout), geometry(remainder, layout)))
    if any(before[1] != after[1] for before, after in components):
        raise ValueError("Mismatched calibration reference dimensions")
    (past_sky, (rows, cols)), (sky, _) = components[1]
    if rows < SKY_OVERLAP_ROWS:
        raise ValueError("Sky grid is smaller than the overlap")
    size = SKY_OVERLAP_ROWS * cols
    reference = np.frombuffer(previous, dtype=">u4", count=size, offset=past_sky + (rows * cols - size) * 4)

    def align_sky(metadata):
        words = np.frombuffer(metadata, dtype=">u4", count=size, offset=sky)
        if inverse:
            words += reference
        else:
            words -= reference

    data = bytearray(remainder)
    if not inverse:
        align_sky(data)
        data = transform_metadata(data, layout, 3)
    for index in (0, 2, 3):
        (before, (height, width)), (after, _) = components[index]
        length = height * width * 4
        reference_bytes = np.frombuffer(past, dtype=np.uint8, count=length, offset=before)
        np.frombuffer(data, dtype=np.uint8, count=length, offset=after)[:] ^= reference_bytes
    if inverse:
        data = transform_metadata(data, layout, 3, inverse=True)
        align_sky(data)
    return data


def encode_referenced_metadata(remainder, previous, baseline):
    layout = calibration_layout(remainder)
    data = referenced_transform(remainder, layout, previous)
    candidate = bytes([REFERENCED]) + METADATA_LAYOUT.pack(*layout) + lzma.compress(data, preset=1)
    return candidate if len(candidate) < len(baseline) else baseline


def xor_metadata_template(data, previous, layout):
    """Predict bytes outside the calibrated arrays with the preceding FITS layout."""
    if len(data) != len(previous):
        raise ValueError("Metadata template length mismatch")
    output = bytearray(data)
    cursor = 0
    regions = geometry(previous, layout)
    for start, (rows, columns) in (*regions, (len(data), (0, 0))):
        length = start - cursor
        if length < 0 or start + rows * columns * 4 > len(data):
            raise ValueError("Invalid metadata template span")
        target = np.frombuffer(output, dtype=np.uint8, count=length, offset=cursor)
        target ^= np.frombuffer(previous, dtype=np.uint8, count=length, offset=cursor)
        cursor = start + rows * columns * 4
    return output


def repack_metadata(payload, previous):
    """Price the FITS template and a stronger LZMA level against the stored entry."""
    mode = payload[0]
    if mode not in (7, REFERENCED):
        return payload
    offset = 1 + METADATA_LAYOUT.size
    layout = METADATA_LAYOUT.unpack_from(payload, 1)
    native = lzma.decompress(payload[offset:])
    candidates = [payload, bytes(payload[:offset]) + lzma.compress(native, preset=6)]
    if (mode == REFERENCED and previous is not None and len(native) == len(previous)
            and calibration_layout(previous) == layout and geometry(native, layout) == geometry(previous, layout)):
        predicted = xor_metadata_template(native, previous, layout)
        candidates.append(bytes([REFERENCED_TEMPLATE]) + bytes(payload[1:offset]) + lzma.compress(predicted, preset=6))
    return min(candidates, key=len)


def metadata_mode(payload):
    if not payload:
        raise ValueError("Missing detector metadata")
    return 4 + payload[1] // 8 if payload[0] == LAYOUT_MODE else payload[0]


def decode_metadata(payload, previous=None):
    mode = metadata_mode(payload)
    if mode == 255:
        return zlib.decompress(payload[1:])
    if mode not in range(10):
        raise ValueError("Unknown detector metadata model")
    if payload[0] == LAYOUT_MODE:
        from sdss_calibration_layout import metadata_contents

        _, layout, data = metadata_contents(payload)
    else:
        layout = METADATA_LAYOUT.unpack_from(payload, 1)
        packed = payload[1 + METADATA_LAYOUT.size:]
        data = lzma.decompress(packed) if mode >= 4 else zlib.decompress(packed)
    if mode in DEPENDENT_METADATA:
        if previous is None:
            raise ValueError("Missing preceding detector calibration reference")
        if mode == REFERENCED_TEMPLATE:
            data = xor_metadata_template(data, previous, layout)
        return bytes(referenced_transform(data, layout, previous, inverse=True))
    return bytes(transform_metadata(data, layout, mode % 4, inverse=True))
