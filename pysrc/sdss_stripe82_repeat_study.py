"""Screen repeated sky structure on native pixels from held-out Stripe 82 runs."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from compress_sdss import image, image_layout
from sdss_archive_collection import write_report
from sdss_count_pyramid import improve
from sdss_detector_model import calibration, infer_counts
from sdss_detector_network import pack_weights, transform, unpack_weights
from sdss_detector_patches import INTERPOLATED, median_grid, predict_grid
from sdss_residual_context import alphabet, noise_scale

WIDTH = 384
PIXEL_SCALE = 0.396
BLENDS = (.25, .5, 1.)


def exposure_path(directory, row, band):
    return directory / f"frame-{band}-{row['run']:06d}-{row['camcol']}-{row['field']:04d}.fits.bz2"


def open_flux(path):
    data = bz2.decompress(path.read_bytes())
    offset, _, _ = image_layout(data)
    word_image = image(data)
    wcs = WCS(fits.Header.fromstring(data[:offset].decode("ascii"))).celestial
    return wcs, word_image, data[:offset] + data[offset + word_image.nbytes:]


def sky_grid(center):
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.cunit = ["deg", "deg"]
    wcs.wcs.crpix = [(WIDTH + 1) / 2] * 2
    wcs.wcs.crval = center
    wcs.wcs.cdelt = [-PIXEL_SCALE / 3600, PIXEL_SCALE / 3600]
    return wcs


def project(path, sky_coordinates):
    wcs, words, _ = open_flux(path)
    x, y = wcs.all_world2pix(*sky_coordinates, 0)
    flux = words.view(">f4").astype(np.float32)
    return map_coordinates(flux, [y, x], order=1, mode="constant", cval=np.nan, prefilter=False)


def median_sky(samples, required):
    coverage = np.isfinite(samples).sum(axis=0)
    stack = np.full(samples.shape[1:], np.nan, dtype=np.float32)
    valid = coverage >= required
    stack[valid] = np.nanmedian(samples[:, valid], axis=0)
    return stack, coverage


def match_seeing(guides, donor_widths, target_width):
    """Blur only sharper donor images to the published effective target FWHM."""
    matched = []
    for image, width in zip(guides, donor_widths):
        if width is None or target_width is None or width > target_width:
            continue
        sigma = np.sqrt(target_width**2 - width**2) / (2.35482 * PIXEL_SCALE)
        if sigma < 0.05:
            matched.append(image)
            continue
        finite = np.isfinite(image)
        support = gaussian_filter(finite.astype(np.float32), sigma, mode="constant")
        flux = gaussian_filter(np.where(finite, image, 0), sigma, mode="constant")
        blurred = np.full(image.shape, np.nan, dtype=np.float32)
        np.divide(flux, support, out=blurred, where=support > 0.999)
        matched.append(blurred)
    if len(matched) < 2:
        return np.full(guides[0].shape, np.nan, dtype=np.float32), len(matched)
    guide, _ = median_sky(np.stack(matched), required=2)
    return guide, len(matched)


def price(residual):
    _, table, entropy = alphabet(residual)
    return {"central_width": float(np.diff(np.percentile(residual, [16, 84]))[0] / 2),
            "mae_counts": float(np.abs(residual).mean()),
            "ideal_bpp": 8 * entropy / residual.size, "estimated_bytes": round(entropy + len(table) + 4)}


def local_guide_mask(actual, prior, revised, signal, x, y, width, noise):
    """Accept the guide on fine pixels where decoded coarse pixels support it."""
    tile = y // 32 * ((width + 31) // 32) + x // 32
    coarse = (x % 2 == 0) & (y % 2 == 0)
    sampled = coarse & signal
    pixels = np.bincount(tile[sampled], minlength=int(tile.max()) + 1)
    improvement = np.abs(actual[sampled] - prior[sampled]) - np.abs(actual[sampled] - revised[sampled])
    gain = np.bincount(tile[sampled], weights=np.clip(improvement, -2 * noise, 2 * noise), minlength=len(pixels))
    return signal & ~coarse & (pixels[tile] >= 16) & (gain[tile] > 0)


def compare(path, wcs, stack, single, weights, seeing=None):
    detector, words, remainder = open_flux(path)
    scale, sky = calibration(remainder, words.shape)
    counts = infer_counts(words, scale, sky)
    pedestal = predict_grid(median_grid(counts, 32), words.shape, 32, INTERPOLATED)
    residual = transform(counts, pedestal, weights)
    noise = noise_scale(residual)
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    mean = improve(counts, counts - residual, background, noise)

    _, height, width = image_layout(remainder)
    limits = wcs.all_pix2world(np.array([0, 0, WIDTH - 1, WIDTH - 1]), np.array([0, WIDTH - 1, 0, WIDTH - 1]), 0)
    px, py = detector.all_world2pix(*limits, 0)
    xs = np.arange(max(0, int(np.floor(px.min()))), min(width, int(np.ceil(px.max())) + 1))
    ys = np.arange(max(0, int(np.floor(py.min()))), min(height, int(np.ceil(py.max())) + 1))
    y, x = np.meshgrid(ys, xs, indexing="ij")
    ra, dec = detector.all_pix2world(x, y, 0)
    xx, yy = wcs.all_world2pix(ra, dec, 0)
    guides = {"stack": stack, "single": single}
    if seeing is not None:
        guides["seeing"] = seeing["guide"]
    predictions = {name: map_coordinates(grid, [yy, xx], order=1, cval=np.nan, prefilter=False)
                   for name, grid in guides.items()}
    matched = np.isfinite(predictions["stack"]) & np.isfinite(predictions["single"])
    if not matched.any():
        raise ValueError(f"No common sky pixels in {path.name}")
    x, y = x[matched], y[matched]
    actual, prior = counts[y, x], mean[y, x]
    baseline = price(actual - prior)
    result = {"pixels": int(actual.size), "baseline": baseline}
    if seeing is not None:
        result["psf_width_arcsec"] = seeing["width"]
        result["psf_matched_donors"] = seeing["donors"]
        result["psf_matched_pixels"] = int(np.count_nonzero(np.isfinite(predictions["seeing"][matched])))
    signals = {name: guide[matched] / scale[x] for name, guide in predictions.items()}
    anchor = (x % 4 == 0) & (y % 4 == 0)
    if seeing is not None:
        observed_flux = actual - sky[y, x]
        selected = (anchor & (signals["stack"] >= 2 * noise) & (observed_flux > 0)
                    & (actual < seeing["saturation"]))
        scale_fit = 1.
        if np.count_nonzero(selected) >= 64:
            ratio = np.median(observed_flux[selected] / signals["stack"][selected])
            scale_fit = float(np.clip(np.rint(ratio * 256) / 256, 0.5, 2.))
        result["anchor_flux_scale"] = scale_fit
        result["calibration_anchor_pixels"] = int(np.count_nonzero(selected))
        signals["anchor_scaled"] = signals["stack"] * scale_fit
    for name, sky_flux in signals.items():
        modeled = sky[y, x] + sky_flux
        signal = sky_flux >= 0.5 * noise
        if name == "anchor_scaled":
            signal &= ~anchor
        result[name] = {}
        if seeing is not None and name in ("stack", "seeing"):
            result[f"{name}_local"] = {}
        for blend in BLENDS:
            revised = prior + np.where(signal, np.rint(blend * (modeled - prior)), 0).astype(np.int32)
            result[name][str(blend)] = price(actual - revised)
            if seeing is not None and name in ("stack", "seeing"):
                trusted = local_guide_mask(actual, prior, revised, signal, x, y, width, noise)
                adjusted = np.where(trusted, revised, prior)
                result[f"{name}_local"][str(blend)] = {**price(actual - adjusted), "used_pixels": int(trusted.sum())}
    return result


def run_study(root, workers, seeing=None):
    directory = root / "stripe82-m2"
    index = json.loads((directory / "fields.json").read_text())
    ra, dec = index["center"]
    outputs = directory / "mosaics"
    outputs.mkdir(exist_ok=True)
    packed = pack_weights(root / "codelength-study/patch-network-weights.npz")
    weights, _ = unpack_weights(packed)
    report = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for name, anchor_dec, center_dec in (("m2", dec, dec), ("comparison", -0.42, -0.35)):
            fields = sorted((row for row in index["fields"] if row["strip"] == "S"
                             and row["anchor_ra"] == ra and row["anchor_dec"] == anchor_dec),
                            key=lambda row: row["run"])
            donors, held_out = fields[::2], fields[1::2]
            wcs = sky_grid((ra, center_dec))
            sky_coordinates = wcs.all_pix2world(*np.meshgrid(np.arange(WIDTH), np.arange(WIDTH)), 0)
            results = {}
            for band in "gri":
                paths = [exposure_path(directory, row, band) for row in donors]
                guides = list(pool.map(lambda path: project(path, sky_coordinates), paths))
                stack, coverage = median_sky(np.stack(guides), required=3)
                single = max(guides, key=lambda guide: np.isfinite(guide).sum())
                hdu = fits.PrimaryHDU(stack, header=wcs.to_header())
                hdu.header["BUNIT"] = "nanomaggy"
                export = outputs / f"{name}-repeat-median-{band}.fits"
                if seeing is None or not export.is_file():
                    hdu.writeto(export, overwrite=True)
                test_paths = [exposure_path(directory, row, band) for row in held_out]
                if seeing is not None:
                    donor_widths = [seeing[path.name]["psf_width_arcsec"] for path in paths]

                def score(path):
                    if seeing is None:
                        return compare(path, wcs, stack, single, weights)
                    width = seeing[path.name]["psf_width_arcsec"]
                    guide, donors = match_seeing(guides, donor_widths, width)
                    return compare(path, wcs, stack, single, weights, {
                        "guide": guide, "donors": donors, "width": width,
                        "saturation": seeing[path.name]["saturation_counts"],
                    })

                records = dict(zip((path.name for path in test_paths), pool.map(
                    score, test_paths)))
                results[band] = {"scene": export.relative_to(root).as_posix(), "frames": records,
                                 "coverage_pixels": int(np.count_nonzero(coverage >= 3))}
                baseline = sum(record["baseline"]["estimated_bytes"] for record in records.values())
                saved_bytes = {str(blend): baseline - sum(record["stack"][str(blend)]["estimated_bytes"]
                                                         for record in records.values()) for blend in BLENDS}
                print(name, band, len(records), "exposures", baseline, "baseline bytes", saved_bytes, flush=True)
                if seeing is not None:
                    for method in ("seeing", "anchor_scaled", "stack_local", "seeing_local"):
                        savings = baseline - sum(record[method]["0.5"]["estimated_bytes"] for record in records.values())
                        print(name, band, method, "median savings", savings, "estimated bytes", flush=True)
            report[name] = {"center_deg": [ra, center_dec], "training_runs": [row["run"] for row in donors],
                            "holdout_runs": [row["run"] for row in held_out], "bands": results}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--seeing", type=Path, help="Field-level SDSS PSF metadata in JSON")
    opts = parser.parse_args()
    warnings.filterwarnings("ignore", category=FITSFixedWarning)
    seeing = json.loads(opts.seeing.read_text()) if opts.seeing else None
    destination = Path("stripe82-m2/seeing-screen.json" if seeing is not None else "stripe82-m2/repeat-screen.json")
    write_report(opts.root, run_study(opts.root, opts.workers, seeing), destination)


if __name__ == "__main__":
    main()
