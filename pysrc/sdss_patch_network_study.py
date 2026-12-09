"""Screen a small causal patch network by held-out count codelength."""

import argparse
import bz2
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile
import zlib

import numpy as np

from sdss_codelength_study import frame_pairs
from sdss_count_context import distribution, neighbors
from sdss_detector_model import model_frame
from sdss_detector_codec import HEADER
from sdss_detector_patches import INTERPOLATED, median_grid, pack_grid, predict_grid

SPACING = 32
HIDDEN = 16
SCALE = 12


def frame_data(path, skip_rows=0):
    counts = model_frame(bz2.decompress(path.read_bytes()))[1]
    counts = counts[skip_rows:]
    grid = median_grid(counts, SPACING)
    predictor = predict_grid(grid, counts.shape, SPACING, INTERPOLATED)
    return counts, predictor, len(pack_grid(grid, SPACING, INTERPOLATED))


def examples(counts, predictor, phase, positions=None):
    indices, adjacent = neighbors(counts, phase)
    local = predictor[indices].ravel()
    observed = counts[indices].ravel()
    near = adjacent.reshape(4, -1)
    if positions is not None:
        local = local[positions]
        observed = observed[positions]
        near = near[:, positions]
    delta = np.clip((near - local) / SCALE, -16, 16).astype(np.float32)
    feature = np.column_stack([
        delta.T, delta.mean(axis=0), np.abs(delta).mean(axis=0),
        (delta.max(axis=0) - delta.min(axis=0)),
        np.clip((local - np.median(predictor[::17, ::17])) / 64, -8, 8),
        np.broadcast_to(np.eye(3, dtype=np.float32)[phase - 1], (len(local), 3)),
    ]).astype(np.float32)
    return indices, feature, (observed - local) / SCALE


def learn(x, y, rng):
    parameters = [
        rng.normal(0, .1, (x.shape[1], HIDDEN)).astype(np.float32),
        np.zeros(HIDDEN, dtype=np.float32),
        rng.normal(0, .1, HIDDEN).astype(np.float32),
        np.zeros(1, dtype=np.float32),
    ]
    momentum = [np.zeros_like(value) for value in parameters]
    variance = [np.zeros_like(value) for value in parameters]
    for step in range(1, 1001):
        sample = rng.integers(len(x), size=1024)
        inputs, target = x[sample], y[sample]
        matrix, offset, vector, intercept = parameters
        pre = inputs @ matrix + offset
        hidden = np.maximum(pre, 0.)
        error = np.clip((hidden @ vector + intercept - target), -1., 1.).astype(np.float32)
        hidden_gradient = error[:, None] * vector * (pre > 0)
        gradients = [inputs.T @ hidden_gradient / len(sample), hidden_gradient.mean(axis=0),
                     hidden.T @ error / len(sample), np.asarray([error.mean()])]
        for index, gradient in enumerate(gradients):
            momentum[index] *= .9
            momentum[index] += .1 * gradient
            variance[index] *= .999
            variance[index] += .001 * gradient * gradient
            numerator = momentum[index] / (1 - .9**step)
            denominator = np.sqrt(variance[index] / (1 - .999**step)) + 1e-8
            parameters[index] -= .002 * numerator / denominator
    return [value.astype(np.float16) for value in parameters]


def select(pairs, samples):
    indices = np.unique(np.linspace(0, len(pairs)-1, min(samples, len(pairs)), dtype=int))
    return [pairs[i][j % 2] for j, i in enumerate(indices)]


def evaluate(counts, predictor, parameters):
    matrix, offset, vector, intercept = (value.astype(np.float32) for value in parameters)
    residual = counts - predictor
    base_table = bytearray()
    base = distribution(residual, base_table)
    for phase in (1, 2, 3):
        indices, inputs, _ = examples(counts, predictor, phase)
        hidden = np.maximum(inputs @ matrix + offset, 0.)
        correction = np.rint(SCALE * (hidden @ vector + intercept)).astype(np.int32)
        residual[indices] -= correction.reshape(residual[indices].shape)
    table = bytearray()
    neural = distribution(residual, table)
    return round(base + len(zlib.compress(base_table))), round(neural + len(zlib.compress(table)))


def study(root, archives=None, weights_path=None):
    rng = np.random.default_rng(314159)
    splits = {target: frame_pairs(root / target) for target in ("m51", "m101")}
    inputs, outputs = [], []
    for split in splits.values():
        for path in select(split["development"], 16):
            counts, predictor, _ = frame_data(path)
            for phase in (1, 2, 3):
                indices, _ = neighbors(counts, phase)
                length = counts[indices].size
                _, x, y = examples(counts, predictor, phase, rng.choice(length, 3500, replace=False))
                inputs.append(x)
                outputs.append(y)
    feature_count = sum(len(x) for x in inputs)
    print(f"Training the patch network on {feature_count:,} sampled pixels", flush=True)
    parameters = learn(np.concatenate(inputs), np.concatenate(outputs), rng)
    if weights_path:
        np.savez_compressed(weights_path, *parameters)
    stored = BytesIO()
    np.savez_compressed(stored, *parameters)
    result = {"training_pixels": feature_count, "weight_bytes": stored.tell(), "targets": {}}
    for target, split in splits.items():
        records = {}
        for path in select(split["holdout"], 12):
            stored_bytes = None
            skip_rows = 0
            if archives:
                with ZipFile(archives / f"{target}-structured.zip") as archive:
                    payload = archive.read(path.stem)
                _, _, _, stored_bytes, _ = HEADER.unpack_from(payload, 1)
                skip_rows = 128 if payload[:1] == b"E" else 0
            counts, predictor, overhead = frame_data(path, skip_rows)
            base, neural = evaluate(counts, predictor, parameters)
            records[path.name] = {"patch_only_bytes": base + overhead, "patch_network_bytes": neural + overhead}
            if stored_bytes is not None:
                candidate = neural + overhead + result["weight_bytes"] + 8
                records[path.name].update(structured_body_bytes=stored_bytes, neural_total_bytes=candidate)
        result["targets"][target] = records
        print(target, sum(row["patch_only_bytes"] for row in records.values()),
              sum(row["patch_network_bytes"] for row in records.values()), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--archives", type=Path, help="Compare body estimates against existing structured archives")
    parser.add_argument("--weights", type=Path, help="Save trained weights for the fixed-point trial")
    args = parser.parse_args()
    args.output.write_text(json.dumps(study(args.source, args.archives, args.weights), indent=2) + "\n")


if __name__ == "__main__":
    main()
