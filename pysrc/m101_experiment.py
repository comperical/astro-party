"""Assemble the M101 mosaic, compare object models, and render their evidence."""

import argparse
import json
import math
from pathlib import Path
import struct
import zlib

import numpy as np

from download_m101 import CENTER, CONTROL_OFFSET
from m101_mosaic import PIXEL_DEGREES, build
import m101_structure as structure
import sdss_range_codec as baseline_codec

TARGET_SIZE = 1140
TEST_SIZE = 624


def png(path, pixels):
    height, width, _ = pixels.shape

    def chunk(tag, data):
        return (struct.pack(">I", len(data)) + tag + data
                + struct.pack(">I", zlib.crc32(tag + data)))

    header = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    rows = b"".join(b"\x00" + row.tobytes() for row in pixels)
    path.write_bytes(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", header)
                     + chunk(b"IDAT", zlib.compress(rows)) + chunk(b"IEND", b""))


def color_image(bands):
    rgb = np.stack([bands[band] for band in "irg"], axis=-1)
    rgb = np.maximum(0, np.nan_to_num(rgb, nan=0., posinf=0., neginf=0.))
    intensity = rgb.mean(axis=2, keepdims=True)
    scaling = np.arcsinh(intensity * 14) / np.maximum(intensity, 1e-8) / 3.6
    return np.uint8(np.clip(rgb * scaling, 0, 1) * 255)


def gray_image(data, high):
    intensity = np.arcsinh(np.maximum(0, np.nan_to_num(data)) * 14)
    values = np.uint8(np.clip(intensity / high, 0, 1) * 255)
    return np.repeat(values[..., None], 3, axis=2)


def residual_image(data):
    limit = np.nanpercentile(abs(data), 98)
    value = np.nan_to_num(np.clip(data / limit, -1, 1))
    neutral = np.array([20., 27., 36.])
    positive = np.array([238., 160., 104.])
    negative = np.array([93., 183., 222.])
    return np.uint8(
        neutral + np.maximum(value[..., None], 0) * (positive - neutral)
        + np.maximum(-value[..., None], 0) * (negative - neutral)
    )


def crop(data):
    margin = (TARGET_SIZE - TEST_SIZE) // 2
    return data[margin:margin + TEST_SIZE, margin:margin + TEST_SIZE].copy()


def run(source, output, display):
    control_ra = CENTER[0] + CONTROL_OFFSET[0] / math.cos(math.radians(CENTER[1]))
    centers = {"m101": CENTER, "control": (control_ra, CENTER[1])}
    sizes = {"m101": TARGET_SIZE, "control": TEST_SIZE}
    images, used = build(source, centers, sizes)
    output.mkdir(parents=True, exist_ok=True)
    display.mkdir(parents=True, exist_ok=True)

    for region, bands in images.items():
        png(display / f"m101-{region}-color.png", color_image(bands))
        for band, data in bands.items():
            path = output / f"{region}-{band}.fits"
            path.write_bytes(structure.fits_for(data, centers[region]))

    patches = {
        "m101": {band: crop(data) for band, data in images["m101"].items()},
        "control": {band: data.copy() for band, data in images["control"].items()},
    }
    coverage = {region: {band: float(np.isfinite(data).mean()) for band, data in bands.items()}
                for region, bands in images.items()}
    common = np.logical_and.reduce([np.isfinite(data) for bands in patches.values()
                                    for data in bands.values()])
    if common.mean() < .5:
        raise ValueError(f"Only {common.mean():.1%} common comparison coverage")
    results = {}
    for region, bands in patches.items():
        for data in bands.values():
            data[~common] = np.nan
        models, pitch = structure.fit_scene(bands)
        results[region] = {
            "center": centers[region],
            "pitch_degrees": pitch,
            "model_parameters": {band: {name: params.tolist() for name, params in variants.items()}
                                 for band, variants in models.items()},
            "bands": {},
        }
        for band, data in bands.items():
            fits = structure.fits_for(data, centers[region])
            (output / f"{region}-comparison-{band}.fits").write_bytes(fits)
            baseline = baseline_codec.encode(fits, 0, *structure.SHAPE)
            if baseline is None or baseline_codec.decode(baseline, 0) != fits:
                raise ValueError(f"Baseline round trip failed on {region} {band}")
            sizes_by_model = {"baseline": len(baseline)}
            for name, params in models[band].items():
                payload = structure.predictive_encode(fits, baseline, params)
                if structure.predictive_decode(payload) != fits:
                    raise ValueError(f"{name} round trip failed on {region} {band}")
                sizes_by_model[name] = len(payload)
            results[region]["bands"][band] = sizes_by_model
            print(f"{region} {band}: {sizes_by_model}, all decoded exactly", flush=True)
        if region == "m101":
            observed = bands["r"]
            disk = structure.template(models["r"]["disk"], observed.shape)
            spiral = structure.template(models["r"]["spiral"], observed.shape)
            high = np.arcsinh(np.nanpercentile(observed, 99.7) * 14)
            for name, data in (("observed", observed), ("disk", disk), ("spiral", spiral)):
                png(display / f"m101-{name}.png", gray_image(data, high))
            png(display / "m101-residual.png", residual_image(observed - spiral))
            png(display / "m101-arm-component.png", residual_image(spiral - disk))

    report = {"pixel_scale_arcsec": PIXEL_DEGREES * 3600, "mosaic_pixels": TARGET_SIZE,
              "comparison_pixels": TEST_SIZE, "coverage": coverage,
              "common_coverage": float(common.mean()), "results": results,
              "source_frames": used}
    (display / "m101-results.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"Common comparison coverage: {common.mean():.2%}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro/m101"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--display", type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.output, args.display)


if __name__ == "__main__":
    main()
