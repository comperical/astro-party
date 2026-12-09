"""Check whether a serialized scene improves native SDSS spatial rank coding."""

import argparse
import bz2
import json
from pathlib import Path
from zipfile import ZipFile

import constriction
import numpy as np

from compress_sdss import image, image_layout, tiles, verify
from m101_mosaic import header_values
from m101_structure import SHAPE, tile_tables, unpack
import sdss_spatial_model as spatial
from sdss_range_codec import HEADER, SPATIAL_TABLE_BYTES, decode, encode, tile_model
from sdss_scene import render_native

CONTEXTS = 4
ASSOCIATION_BYTES = CONTEXTS * spatial.BINS
THRESHOLDS = {"g": .008, "r": .012}  # Roughly half the measured median sky MAD scale.


def scene_labels(tile, threshold):
    if np.ptp(tile) < threshold:
        return None
    # Stable ties, with a fixed small quantization of the predicted intensities.
    flattened = np.rint(tile.ravel().astype(float) * 65536)
    order = np.argsort(flattened, kind="stable")
    labels = np.empty(len(order), dtype=np.int32)
    labels[order] = np.arange(len(order)) * CONTEXTS // len(order)
    return labels


def active_records(data, prediction, streams, threshold):
    for index, (tile, scene, (words, counts)) in enumerate(zip(
        tiles(image(data), *SHAPE), tiles(prediction, *SHAPE), tile_tables(streams, prediction.shape),
    )):
        if words.size < 2 or (labels := scene_labels(scene, threshold)) is None:
            continue
        flux, _, buckets = spatial.palette_context(words, counts)
        if np.isfinite(flux).all():
            ranks = np.searchsorted(words, tile.ravel()).astype(np.int32)
            yield index, tile.shape, ranks, words, counts, labels, buckets


def calibrate(data, prediction, streams, threshold, weights):
    observed = np.full((CONTEXTS, spatial.BINS), 96., dtype=float)
    expected = observed.copy()
    for index, shape, ranks, words, counts, labels, buckets in active_records(
        data, prediction, streams, threshold
    ):
        if index % 3 == 0:
            continue
        for positions, base in spatial.groups(ranks, shape, words, counts, weights):
            if not positions.size:
                continue
            context_count = np.bincount(labels[positions], minlength=CONTEXTS)
            probability = np.bincount(buckets, weights=base, minlength=spatial.BINS) / base.sum()
            expected += np.outer(context_count, probability)
            joint = labels[positions] * spatial.BINS + buckets[ranks[positions]]
            observed += np.bincount(joint, minlength=ASSOCIATION_BYTES).reshape(observed.shape)
    return np.clip(np.rint(32 * np.log2(observed / expected)), -48, 48).astype(np.int8)


def refined_groups(ranks, shape, words, counts, weights, labels, association, buckets):
    for positions, base in spatial.groups(ranks, shape, words, counts, weights):
        if labels is None:
            yield positions, base
            continue
        for label in range(CONTEXTS):
            members = positions[labels[positions] == label]
            if members.size:
                yield members, base * association[label, buckets]


def estimate(data, prediction, streams, threshold, weights, association):
    """Score disjoint tiles using the scene adjustment fitted on the other tiles."""
    savings = 0.
    pixels = tile_count = 0
    for index, shape, ranks, words, counts, labels, buckets in active_records(
        data, prediction, streams, threshold
    ):
        if index % 3 != 0:
            continue
        tile_count += 1
        pixels += ranks.size
        for positions, base in spatial.groups(ranks, shape, words, counts, weights):
            for label in range(CONTEXTS):
                selected = positions[labels[positions] == label]
                if selected.size:
                    adjustment = association[label, buckets]
                    savings += np.log2(adjustment[ranks[selected]]).sum()
                    savings += selected.size * np.log2(base.sum() / (base @ adjustment))
    return {"tiles": tile_count, "pixels": pixels, "estimated_saved_bits": float(savings)}


def spatial_weights(prefix):
    table = np.frombuffer(prefix, dtype=np.int8).reshape(spatial.TABLE_SHAPE)
    return np.exp2(table.astype(float) / 32)


def rank_stream(pixels, prediction, streams, threshold, weights, association, decoder=None):
    encoder = constriction.stream.queue.RangeEncoder() if decoder is None else None
    saving = encoder is not None
    for tile, scene, (words, counts) in zip(tiles(pixels, *SHAPE), tiles(prediction, *SHAPE),
                                           tile_tables(streams, pixels.shape)):
        if words.size == 1:
            if not saving:
                tile.fill(words[0])
            continue
        labels = scene_labels(scene, threshold)
        flux, _, buckets = spatial.palette_context(words, counts)
        if not np.isfinite(flux).all():
            labels = None
        ranks = (np.searchsorted(words, tile.ravel()).astype(np.int32) if saving
                 else np.empty(tile.size, dtype=np.int32))
        for indices, probabilities in refined_groups(
            ranks, tile.shape, words, counts, weights, labels, association, buckets
        ):
            if not indices.size:
                continue
            model = tile_model(probabilities)
            if saving:
                encoder.encode(ranks[indices], model)
            else:
                ranks[indices] = decoder.decode(model, len(indices))
        if not saving:
            tile[:] = words[ranks].reshape(tile.shape)
    if saving:
        return encoder.get_compressed().astype("<u4", copy=False).tobytes()
    return None


def decode_candidate(payload, model):
    prefix = payload[:SPATIAL_TABLE_BYTES]
    table_end = SPATIAL_TABLE_BYTES + ASSOCIATION_BYTES
    table = np.frombuffer(payload[SPATIAL_TABLE_BYTES:table_end], dtype=np.int8)
    association = np.exp2(table.reshape(CONTEXTS, spatial.BINS).astype(float) / 32)
    shape, streams = unpack(payload[table_end:])
    if shape != SHAPE:
        raise ValueError("Unexpected scene trial tile dimensions")
    remainder = bz2.decompress(streams[2])
    start, rows, cols = image_layout(remainder)
    band = header_values(remainder)["FILTER"]
    prediction = render_native(model, remainder, (rows, cols), band, include_sky=False)
    pixels = np.empty((rows, cols), dtype=">u4")
    decoder = constriction.stream.queue.RangeDecoder(np.frombuffer(streams[3], dtype="<u4"))
    rank_stream(pixels, prediction, streams, THRESHOLDS[band],
                spatial_weights(prefix), association, decoder)
    return remainder[:start] + pixels.tobytes() + remainder[start:]


def trial(source, model_path, output, filenames):
    output.mkdir(parents=True, exist_ok=True)
    model = json.loads(model_path.read_text())
    serialized = bz2.compress(json.dumps(model, separators=(",", ":")).encode())
    report = {"shared_scene_bytes": len(serialized), "frames": {}}
    # The comparison uses identical FITS remainders, palettes, counts and spatial tables.
    reference_path = output / "spatial.zip"
    scene_path = output / "scene.zip"
    with ZipFile(reference_path, "w") as reference, ZipFile(scene_path, "w") as archive:
        archive.writestr("scene.json.bz2", serialized)
        for filename in filenames:
            path = source / filename
            original = bz2.decompress(path.read_bytes())
            pixels = image(original)
            band = header_values(original)["FILTER"]
            print(f"Assessing {filename}", flush=True)
            baseline = encode(original, 0, *SHAPE, spatial=True)
            if baseline is None:
                raise ValueError(f"{filename} has too many distinct pixel words")
            prefix = baseline[:SPATIAL_TABLE_BYTES]
            weights = spatial_weights(prefix)
            shape, streams = unpack(baseline[SPATIAL_TABLE_BYTES:])
            prediction = render_native(model, original, pixels.shape, band, include_sky=False)
            table = calibrate(original, prediction, streams, THRESHOLDS[band], weights)
            adjustment = np.exp2(table.astype(float) / 32)
            validation = estimate(original, prediction, streams, THRESHOLDS[band], weights, adjustment)
            print(f"  held-out tile savings estimate: {validation['estimated_saved_bits']:.0f} bits",
                  flush=True)
            streams[3] = rank_stream(pixels, prediction, streams, THRESHOLDS[band], weights, adjustment)
            candidate = prefix + table.tobytes() + HEADER.pack(*shape, *map(len, streams)) + b"".join(streams)
            if decode_candidate(candidate, model) != original:
                raise ValueError(f"Scene-model FITS round-trip failed for {filename}")
            reference.writestr(path.stem, b"T" + baseline)
            use_scene = len(candidate) < len(baseline) and validation["estimated_saved_bits"] > 0
            archive.writestr(path.stem, (b"M" + candidate) if use_scene else b"T" + baseline)
            report["frames"][filename] = {
                "spatial_bytes": len(baseline), "scene_trial_bytes": len(candidate),
                "scene_trial_difference_bytes": len(candidate) - len(baseline),
                "selected_scene": use_scene, "held_out_tiles": validation,
            }
            print(f"  exact trial delta: {len(candidate) - len(baseline):+,} bytes", flush=True)
    verify(reference_path, source)
    with ZipFile(scene_path) as archive:
        stored_model = json.loads(bz2.decompress(archive.read("scene.json.bz2")))
        for name in filenames:
            payload = archive.read(Path(name).stem)
            restored = (decode_candidate(payload[1:], stored_model) if payload[:1] == b"M"
                        else decode(payload[1:], 0, spatial=True))
            if restored != bz2.decompress((source / name).read_bytes()):
                raise ValueError(f"Stored trial FITS round-trip failed for {name}")
    report["spatial_archive_bytes"] = reference_path.stat().st_size
    report["scene_archive_bytes"] = scene_path.stat().st_size
    report["net_saved_bytes"] = report["spatial_archive_bytes"] - report["scene_archive_bytes"]
    (output / "compression-evaluation.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Directory containing the trial subset")
    parser.add_argument("--model", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    trial(args.source, args.model, args.output, sorted(path.name for path in args.source.glob("*.fits.bz2")))


if __name__ == "__main__":
    main()
