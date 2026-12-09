"""Invert the calibrated SDSS primary raster to a compact detector-count model."""

from io import BytesIO

from astropy.io import fits
import numpy as np

from compress_sdss import FITS_BLOCK, image, image_layout

COUNT_MIN = -32768
COUNT_MAX = 65535
MANTISSA_FRACTION_BITS = 9
EMPTY_PRIMARY = fits.PrimaryHDU().header.tostring().encode("ascii")


def calibration(remainder, shape):
    """Read the calibration and bilinearly reconstruct the sky in detector counts."""
    start, rows, width = image_layout(remainder)
    if shape != (rows, width):
        raise ValueError("Detector plane does not match the FITS primary header")
    # Keep original primary padding in the archive, but open the extensions
    # behind a zero-data primary HDU when recovering the calibration.
    extension = start + (-rows * width * 4) % FITS_BLOCK
    with fits.open(BytesIO(EMPTY_PRIMARY + remainder[extension:]), memmap=False) as hdus:
        if (len(hdus) < 3 or hdus[1].data is None or hdus[2].data is None
                or len(hdus[2].data) != 1):
            raise ValueError("Missing SDSS calibration or sky extension")
        scale = np.asarray(hdus[1].data, dtype=np.float32)
        table = hdus[2].data[0]
        mesh = np.asarray(table["ALLSKY"], dtype=np.float64)
        x = np.asarray(table["XINTERP"], dtype=np.float64)
        y = np.asarray(table["YINTERP"], dtype=np.float64)
    if scale.shape != (width,) or x.shape != (width,) or y.shape != (rows,) or mesh.ndim != 2:
        raise ValueError("SDSS calibration dimensions disagree with the raster")
    if (not np.all(np.isfinite(scale) & (scale > 0)) or not np.isfinite(x).all()
            or not np.isfinite(y).all() or not np.isfinite(mesh).all()):
        raise ValueError("Invalid SDSS calibration values")

    x = np.clip(x, 0, mesh.shape[1] - 1)
    y = np.clip(y, 0, mesh.shape[0] - 1)
    left, top = x.astype(np.intp), y.astype(np.intp)
    right = np.minimum(left + 1, mesh.shape[1] - 1)
    bottom = np.minimum(top + 1, mesh.shape[0] - 1)
    dx, dy = x - left, (y - top)[:, None]
    horizontal = mesh[:, left] * (1 - dx) + mesh[:, right] * dx
    sky = (horizontal[top] * (1 - dy) + horizontal[bottom] * dy).astype(np.float32)
    return scale, sky


def infer_counts(words, scale, sky):
    """Choose a nearby integer preimage for each published IEEE word."""
    with np.errstate(over="ignore", invalid="ignore"):
        values = words.view(">f4").astype(np.float32)
        counts = np.rint(values / scale + sky)
        valid = np.isfinite(counts) & (counts >= COUNT_MIN) & (counts <= COUNT_MAX)
    return np.where(valid, counts, 0).astype(np.int32)


def predict_words(counts, scale, sky):
    """Round the float32 re-calibration to the published nine fraction bits."""
    values = (counts.astype(np.float32) - sky) * scale
    shift = 23 - MANTISSA_FRACTION_BITS
    words = values.view(np.uint32)
    # In IEEE sign-magnitude float words, adding half a discarded unit
    # rounds the magnitude, including a carry into the next exponent.
    rounded = (words + (1 << (shift - 1))) & np.uint32(0xffffffff ^ ((1 << shift) - 1))
    return rounded.astype(">u4")


def model_frame(data):
    words = image(data)
    start, _, _ = image_layout(data)
    remainder = data[:start] + data[start + words.nbytes:]
    scale, sky = calibration(remainder, words.shape)
    counts = infer_counts(words, scale, sky)
    return words, counts, predict_words(counts, scale, sky), remainder


def defects(words, predicted):
    """Serialize the positions and original IEEE words missed by the model."""
    mismatch = np.flatnonzero(words.ravel() != predicted.ravel())
    distances = np.diff(mismatch, prepend=-1).astype(">u4")
    return mismatch.size, distances.tobytes() + words.ravel()[mismatch].tobytes()
