"""Test astronomical structure shared across independent SDSS filter images."""

import argparse
import bz2
import json
from pathlib import Path
import struct

import constriction
import numpy as np

from compress_sdss import image, image_layout, tiles
from m101_experiment import png, gray_image
from m101_structure import SHAPE, contexts, tile_tables, unpack
from sdss_range_codec import HEADER, decode as range_decode, encode as range_encode, tile_model

BUCKETS = 16
CONTEXTS = 4
GATES = 3
MODELS = ("raw", "9-arcsec", "21-arcsec", "45-arcsec", "93-arcsec", "detail", "multiscale")
SPLIT_SIZE = 4
PACK = struct.Struct(">BBI")
TRIPLET = struct.Struct(">III")
REFERENCES = ("aligned", "shifted", "rotated")


def smooth(values, width):
    pad = width // 2
    extended = np.pad(values, pad, mode="edge")
    sums = np.pad(extended, ((1, 0), (1, 0))).cumsum(axis=0).cumsum(axis=1)
    return (sums[width:, width:] - sums[:-width, width:]
            - sums[width:, :-width] + sums[:-width, :-width]) / width**2


def predictors(reference):
    clean = np.nan_to_num(reference.astype(np.float64), nan=0.)
    maps = {f"{3 * width}-arcsec": smooth(clean, width) for width in (3, 7, 15, 31)}
    maps["raw"] = clean
    maps["detail"] = maps["9-arcsec"] - maps["45-arcsec"]
    maps["multiscale"] = .7 * maps["9-arcsec"] + .3 * maps["45-arcsec"]
    return maps


def gates(reference_smoothed):
    median = np.median(reference_smoothed)
    sigma = max(float(np.median(abs(reference_smoothed - median))) * 1.4826, 1e-6)
    mesh = np.empty(reference_smoothed.shape, dtype=np.uint8)
    for patch, result in zip(tiles(reference_smoothed, *SHAPE), tiles(mesh, *SHAPE)):
        level = (float(np.median(patch)) - median) / sigma
        result.fill(2 if level >= 5 else 1 if level >= 2 else 0)
    return mesh


def reference_view(reference, kind):
    if kind == "shifted":
        return np.roll(reference, (127, 173), axis=(0, 1))
    if kind == "rotated":
        return np.rot90(reference)
    return reference


def quantile_buckets(palette, counts):
    order = np.argsort(palette.astype(">u4").view(">f4"), kind="stable")
    ordered = counts[order]
    midcounts = np.cumsum(ordered) - .5 * ordered
    out = np.empty(palette.size, dtype=np.int32)
    out[order] = np.minimum(BUCKETS - 1, (midcounts * BUCKETS / counts.sum()).astype(np.int32))
    return out


def cases(words, streams, maps, gate):
    map_tiles = [tiles(values, *SHAPE) for values in maps.values()]
    columns = (words.shape[1] + SHAPE[1] - 1) // SHAPE[1]
    for i, (tile, gate_tile, (palette, counts), *predictions) in enumerate(zip(
        tiles(words, *SHAPE), tiles(gate, *SHAPE), tile_tables(streams, words.shape), *map_tiles
    )):
        key = (i // columns // SPLIT_SIZE, i % columns // SPLIT_SIZE)
        training = (sum(key) % 2 == 0)
        rank = np.searchsorted(palette, tile.ravel())
        bands = quantile_buckets(palette, counts)
        observed = bands[rank]
        mass = np.bincount(bands, weights=counts, minlength=BUCKETS)
        quality = int(gate_tile[0, 0])
        joints = {}
        for name, prediction in zip(maps, predictions):
            labels = contexts(prediction)
            joints[name] = np.bincount(labels * BUCKETS + observed,
                                       minlength=CONTEXTS * BUCKETS).reshape(CONTEXTS, BUCKETS)
        yield key, training, quality, mass, joints


def fit_models(samples, names, gated):
    observed = {name: np.full((GATES, CONTEXTS, BUCKETS), 32.) for name in names}
    expected = {name: np.full((GATES, CONTEXTS, BUCKETS), 32.) for name in names}
    for _, training, quality, mass, joints in samples:
        if not training:
            continue
        slot = quality if gated else 0
        prior = mass / mass.sum()
        for name in names:
            joint = joints[name]
            observed[name][slot] += joint
            expected[name][slot] += joint.sum(axis=1, keepdims=True) * prior
    return {name: np.clip(np.rint(32 * np.log2(observed[name] / expected[name])),
                          -127, 127).astype(np.int8) for name in names}


def cost_changes(samples, tables, gated, select_training=False):
    weights = {name: np.exp2(table.astype(np.float64) / 32) for name, table in tables.items()}
    result = {name: {} for name in tables}
    for key, training, quality, mass, joints in samples:
        if training != select_training:
            continue
        slot = quality if gated else 0
        for name, model in weights.items():
            factors = model[slot]
            normalizers = factors @ mass / mass.sum()
            likelihood = np.log2(factors) - np.log2(normalizers[:, None])
            saving = np.sum(joints[name] * likelihood) / 8
            result[name][key] = result[name].get(key, 0.) + float(saving)
    return result


def payload_header(model, gated, table, reference_kind="aligned"):
    code = MODELS.index(model) * 2 + int(gated)
    model_data = bz2.compress(table.tobytes())
    return PACK.pack(code, REFERENCES.index(reference_kind), len(model_data)) + model_data


def model_groups(prediction, gate, palette, counts, weights):
    labels = contexts(prediction)
    ranks = quantile_buckets(palette, counts)
    for label in range(CONTEXTS):
        mask = labels == label
        if np.any(mask):
            yield mask, counts * weights[gate, label, ranks]


def encode_predictive(data, baseline, reference, model, gated, table, reference_kind="aligned"):
    shape, streams = unpack(baseline)
    words = image(data)
    predicted = predictors(reference_view(reference, reference_kind))
    quality = gates(predicted["21-arcsec"]) if gated else np.zeros(words.shape, np.uint8)
    weights = np.exp2(table.astype(np.float64) / 32)
    encoder = constriction.stream.queue.RangeEncoder()
    for tile, feature, gates_tile, (palette, counts) in zip(
        tiles(words, *shape), tiles(predicted[model], *shape), tiles(quality, *shape),
        tile_tables(streams, words.shape)
    ):
        if palette.size > 1:
            ranks = np.searchsorted(palette, tile.ravel()).astype(np.int32)
            for mask, distribution in model_groups(feature, int(gates_tile[0, 0]), palette,
                                                   counts, weights):
                encoder.encode(ranks[mask], tile_model(distribution))
    streams[3] = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return (payload_header(model, gated, table, reference_kind) + HEADER.pack(*shape, *map(len, streams))
            + b"".join(streams))


def decode_predictive(payload, reference):
    code, reference_code, size = PACK.unpack_from(payload)
    model, gated = MODELS[code // 2], bool(code % 2)
    end = PACK.size + size
    table = np.frombuffer(bz2.decompress(payload[PACK.size:end]), dtype=np.int8)
    weights = np.exp2(table.reshape(GATES, CONTEXTS, BUCKETS).astype(np.float64) / 32)
    shape, streams = unpack(payload[end:])
    remainder = bz2.decompress(streams[2])
    start, rows, cols = image_layout(remainder)
    pixels = np.empty((rows, cols), dtype=">u4")
    predicted = predictors(reference_view(reference, REFERENCES[reference_code]))
    quality = gates(predicted["21-arcsec"]) if gated else np.zeros(pixels.shape, dtype=np.uint8)
    compressed = np.frombuffer(streams[3], dtype="<u4").astype(np.uint32, copy=False)
    decoder = constriction.stream.queue.RangeDecoder(compressed)
    for tile, feature, gates_tile, (palette, counts) in zip(
        tiles(pixels, *shape), tiles(predicted[model], *shape), tiles(quality, *shape),
        tile_tables(streams, pixels.shape)
    ):
        if palette.size == 1:
            tile.fill(palette[0])
            continue
        ranks = np.empty(tile.size, dtype=np.int32)
        for mask, distribution in model_groups(feature, int(gates_tile[0, 0]), palette,
                                               counts, weights):
            ranks[mask] = decoder.decode(tile_model(distribution), int(mask.sum()))
        tile[:] = palette[ranks].reshape(tile.shape)
    return remainder[:start] + pixels.tobytes() + remainder[start:]


def savings_map(words, streams, prediction, quality, table, gated):
    weights = np.exp2(table.astype(np.float64) / 32)
    output = np.full(words.shape, np.nan, dtype=np.float64)
    columns = (words.shape[1] + SHAPE[1] - 1) // SHAPE[1]
    for index, (tile, feature, gate_tile, target, (palette, counts)) in enumerate(zip(
        tiles(words, *SHAPE), tiles(prediction, *SHAPE), tiles(quality, *SHAPE),
        tiles(output, *SHAPE), tile_tables(streams, words.shape)
    )):
        if (index // columns // SPLIT_SIZE + index % columns // SPLIT_SIZE) % 2 == 0:
            continue
        ranks = np.searchsorted(palette, tile.ravel())
        for mask, distribution in model_groups(feature, int(gate_tile[0, 0]) if gated else 0,
                                               palette, counts, weights):
            selected = ranks[mask]
            ratios = np.log2(distribution[selected] / counts[selected] * counts.sum()
                             / distribution.sum())
            target[mask.reshape(target.shape)] = ratios
    return output


def band_trial(data, baseline, reference):
    words = image(data)
    _, streams = unpack(baseline)
    maps = predictors(reference)
    quality = gates(maps["21-arcsec"])
    # A large translation preserves reference statistics and breaks sky alignment.
    samples = list(cases(words, streams, maps, quality))
    ranked = []
    for gated in (False, True):
        tables = fit_models(samples, MODELS, gated)
        selection = cost_changes(samples, tables, gated, select_training=True)
        test = cost_changes(samples, tables, gated)
        for model in MODELS:
            table = tables[model]
            overhead = len(payload_header(model, gated, table))
            ranked.append({
                "model": model, "gated": gated, "table": table, "model_bytes": overhead,
                "development_saving": sum(selection[model].values()) - overhead,
                "heldout_saving": sum(test[model].values()) - overhead,
                "heldout_block_savings": {f"{a},{b}": x for (a, b), x in test[model].items()},
            })
    selected = max(ranked, key=lambda model: model["development_saving"])
    model, gated, table = (selected[key] for key in ("model", "gated", "table"))
    encoded = encode_predictive(data, baseline, reference, model, gated, table)
    if decode_predictive(encoded, reference) != data:
        raise ValueError("Cross-band range payload did not reconstruct FITS pixels")
    result = dict(selected)
    result.pop("table")
    result["baseline_bytes"] = len(baseline)
    result["actual_bytes"] = len(encoded)
    result["controls"] = {}
    for kind in REFERENCES[1:]:
        transformed = predictors(reference_view(reference, kind))
        control_samples = cases(words, streams, {model: transformed[model]},
                                gates(transformed["21-arcsec"]))
        savings = sum(cost_changes(control_samples, {model: table}, gated)[model].values())
        control = encode_predictive(data, baseline, reference, model, gated, table, kind)
        if decode_predictive(control, reference) != data:
            raise ValueError("Control range payload did not reconstruct FITS pixels")
        result["controls"][kind] = {
            "heldout_saving": savings - result["model_bytes"], "bytes": len(control),
        }
    result["screen"] = [{k: v for k, v in row.items() if k not in ("table", "heldout_block_savings")}
                        for row in sorted(ranked, key=lambda item: -item["development_saving"])]
    spatial = savings_map(words, streams, maps[model], quality, table, gated)
    return result, encoded, spatial


def pack_triplet(g, r, i):
    return TRIPLET.pack(len(g), len(r), len(i)) + g + r + i


def decode_triplet(payload):
    g_size, r_size, i_size = TRIPLET.unpack_from(payload)
    g_end = TRIPLET.size + g_size
    r_end = g_end + r_size
    if r_end + i_size != len(payload):
        raise ValueError("Invalid three-band payload")
    g = range_decode(payload[TRIPLET.size:g_end], 0)
    reference = image(g).view(">f4")
    return (g, decode_predictive(payload[g_end:r_end], reference),
            decode_predictive(payload[r_end:], reference))


def run(source, display, archive_dir=None):
    output = {}
    for region in ("m101", "control"):
        data = {band: (source / f"{region}-comparison-{band}.fits").read_bytes() for band in "gri"}
        baseline = {band: range_encode(fits, 0, *SHAPE) for band, fits in data.items()}
        decoded_g = range_decode(baseline["g"], 0)
        if decoded_g != data["g"]:
            raise ValueError("Reference g band did not round trip")
        reference = image(decoded_g).view(">f4")
        output[region] = {"g_baseline_bytes": len(baseline["g"]), "bands": {}}
        representations = {}
        spatial_by_band = {}
        for band in "ri":
            result, representations[band], spatial_by_band[band] = band_trial(
                data[band], baseline[band], reference
            )
            output[region]["bands"][band] = result
            print(f"{region} {band} {result['model']} gated={result['gated']}: "
                  f"{result['baseline_bytes']:,} → {result['actual_bytes']:,}, "
                  f"held-out estimate {result['heldout_saving']:+,.0f} bytes", flush=True)
        packed = pack_triplet(baseline["g"], representations["r"], representations["i"])
        if decode_triplet(packed) != tuple(data[band] for band in "gri"):
            raise ValueError("Three-band payload did not reconstruct FITS data")
        output[region]["triplet_baseline_bytes"] = TRIPLET.size + sum(map(len, baseline.values()))
        output[region]["triplet_actual_bytes"] = len(packed)
        if archive_dir is not None:
            archive_dir.mkdir(parents=True, exist_ok=True)
            (archive_dir / f"{region}-crossband.bin").write_bytes(packed)

        spatial = spatial_by_band["r"] + spatial_by_band["i"]
        row, col = np.indices(spatial.shape)
        radius = np.hypot(row - (spatial.shape[0] - 1) / 2,
                          col - (spatial.shape[1] - 1) / 2) * .05
        output[region]["radial_heldout"] = [
            {"inner_arcmin": low, "outer_arcmin": high, "pixels": int(selected.sum()),
             "gross_saving_bytes": float(np.nansum(spatial[selected])) / 8}
            for low, high in ((0, 3), (3, 8), (8, 14), (14, 24))
            for selected in [(radius >= low) & (radius < high) & np.isfinite(spatial)]
        ]

        if region == "m101":
            maps = predictors(reference)
            high = np.arcsinh(np.percentile(reference, 99.7) * 14)
            png(display / "m101-shared-predictor.png",
                gray_image(maps[output[region]["bands"]["r"]["model"]], high))
            gate = gates(maps["21-arcsec"])
            palette = np.array([[24, 34, 48], [106, 174, 179], [236, 169, 109]], dtype=np.uint8)
            png(display / "m101-brightness-gates.png", palette[gate])
            # Show mean estimated bits saved per pixel on held-out tiles.
            heat = np.zeros((*spatial.shape, 3), dtype=np.uint8)
            heat[:] = [19, 26, 35]
            red, green, blue = np.moveaxis(heat, -1, 0)
            channels = [tiles(channel, *SHAPE) for channel in (red, green, blue)]
            for patch, *rgb in zip(tiles(spatial, *SHAPE), *channels):
                if np.any(np.isfinite(patch)):
                    intensity = np.clip(np.nanmean(patch) / .7, -1, 1)
                    origin = np.array([36, 48, 61])
                    end = np.array([106, 221, 194] if intensity >= 0 else [248, 151, 117])
                    for channel, color in zip(rgb, origin + abs(intensity) * (end - origin)):
                        channel.fill(color)
            png(display / "m101-crossband-savings.png", heat)

    (display / "m101-crossband-results.json").write_text(json.dumps(output, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro/m101/mosaics"))
    parser.add_argument("--display", type=Path, required=True)
    parser.add_argument("--archive-dir", type=Path)
    args = parser.parse_args()
    run(args.source, args.display, args.archive_dir)


if __name__ == "__main__":
    main()
