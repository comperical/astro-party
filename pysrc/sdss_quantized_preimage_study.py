"""Screen count predictions that preserve the released quantized FITS words."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, image, image_layout
from sdss_archive_collection import EXTENDED_PARTS, STRIPE82, detector_streams, write_report
from sdss_codelength_study import frame_pairs
from sdss_count_context import neighbors
from sdss_count_pyramid import PASSES, bright_prediction, pixel_passes
from sdss_detector_model import COUNT_MAX, COUNT_MIN, calibration, predict_words
from sdss_detector_network import phase_correction, unpack_weights
from sdss_detector_patches import unpack_grid
from sdss_residual_context import FAINT_CLASSES, HEADER, LEVELS, bucket, faint_subdivision, prepare, unpack_residuals


def nearest_preimage(counts, mean, words, scale, sky, eligible):
    """Project the prediction onto the original word's integer preimage."""
    target = np.clip(mean, COUNT_MIN, COUNT_MAX)
    distance = np.abs(target - counts)
    selected = eligible & (distance > 0)
    if not selected.any():
        return counts
    current = counts[selected]
    direction = np.sign(target[selected] - current)
    word, factor, background = words[selected], scale[selected], sky[selected]
    can_move = predict_words(current + direction, factor, background) == word
    if not can_move.any():
        return counts
    current, direction = current[can_move], direction[can_move]
    word, factor, background = word[can_move], factor[can_move], background[can_move]
    low = np.ones(current.shape, dtype=np.int32)
    high = distance[selected][can_move] + 1
    while np.any(high - low > 1):
        middle = (low + high) // 2
        equal = predict_words(current + direction * middle, factor, background) == word
        low = np.where(equal, middle, low)
        high = np.where(equal, high, middle)
    result = counts.copy()
    selected[selected] = can_move
    result[selected] = current + direction * low
    return result


def measure(job):
    path, payload = job
    body = detector_streams(payload)[1]["counts"]
    mode = bytes(body[:1])
    if mode not in (b"J", b"K"):
        return path.name, None
    raw = bz2.decompress(path.read_bytes())
    full = image(raw)
    start, height, width = image_layout(raw)
    scale, sky = calibration(raw[:start] + raw[start + full.nbytes:], full.shape)
    skip = OVERLAP_ROWS if payload[:1] == b"E" else 0
    words, sky = full[skip:], sky[skip:]
    scale = np.broadcast_to(scale, words.shape)
    prefix, partition = (2, body[1]) if mode == b"K" else (1, 0)
    weights, offset = unpack_weights(body[prefix:])
    pedestal, stream = unpack_grid(body[prefix + offset:], words.shape)
    context_mode, _, _ = HEADER.unpack_from(stream)
    counts, residual, _, labels, sections, noise = unpack_residuals(
        stream, pedestal, weights, details=True, pyramid=True, partition=partition,
    )
    levels = LEVELS + FAINT_CLASSES[partition] - 1
    old = prepare(residual, labels, sections, levels)[3]
    eligible = predict_words(counts, scale, sky) == words
    eligible[:OVERLAP_ROWS - skip] = False
    eligible[height - skip - OVERLAP_ROWS:] = False
    revised = counts.copy()
    background = int(np.rint(np.median(pedestal[::17, ::17])))
    next_labels = np.empty_like(labels)
    next_residual = np.empty_like(residual)
    for (coarse, phase), position in zip(PASSES, pixel_passes(True)):
        observed = revised[::2, ::2] if coarse else revised
        index, adjacent = neighbors(observed, phase)
        local = pedestal[position]
        mean = local if coarse else local + phase_correction(adjacent, local, phase, background, weights)
        if phase:
            mean = bright_prediction(observed, index, adjacent, phase, mean, background, noise)
        revised[position] = nearest_preimage(
            counts[position], mean, words[position], scale[position], sky[position], eligible[position],
        )
        next_residual[position] = revised[position] - mean
        labels = bucket(mean, background, None if coarse else adjacent, context_mode, noise)
        next_labels[position] = faint_subdivision(labels, partition, local, mean, background, noise, int(coarse))
    changed = revised != counts
    if not np.array_equal(predict_words(revised[changed], scale[changed], sky[changed]), words[changed]):
        raise ValueError(f"Count substitution changed the original FITS words in {path.name}")
    new = prepare(next_residual, next_labels, sections, levels)[3]
    return path.name, {"prior_estimated_bytes": round(old), "candidate_estimated_bytes": round(new),
                       "bytes_saved": round(old - new), "counts_changed": int(changed.sum()), "pixels": counts.size}


def selections(root, dataset):
    if dataset != STRIPE82:
        return {split: [pair[index % 2] for index, pair in enumerate(pairs)]
                for split, pairs in frame_pairs(root / dataset).items()}
    screen = json.loads((root / dataset / "count-screen.json").read_text())
    return {split: [root / dataset / name for name in result["frames"]] for split, result in screen.items()}


def screen(root, workers):
    report = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for dataset, archive in EXTENDED_PARTS.items():
            report[dataset] = {}
            with ZipFile(root / archive) as stored:
                for split, paths in selections(root, dataset).items():
                    jobs = ((path, stored.read(path.stem)) for path in paths)
                    rows = {name: row for name, row in pool.map(measure, jobs) if row is not None}
                    summary = {key: sum(row[key] for row in rows.values()) for key in
                               ("prior_estimated_bytes", "bytes_saved", "counts_changed", "pixels")}
                    summary["improved_frames"] = sum(row["bytes_saved"] > 0 for row in rows.values())
                    report[dataset][split] = {"summary": summary, "frames": rows}
                    print(dataset, split, len(rows), summary, flush=True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    write_report(args.root, screen(args.root, args.workers), Path("preimage-study/screen.json"))


if __name__ == "__main__":
    main()
