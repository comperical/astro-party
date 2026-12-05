"""Compare countable SDSS code-length hypotheses on separate field blocks."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import json
import lzma
from pathlib import Path
import struct
from zipfile import ZipFile

import numpy as np

from compress_sdss import OVERLAP_ROWS, image, image_layout, overlap_transform, tiles
from sdss_range_codec import HEADER, TILE_SHAPES

BANDS = "ugriz"
DEVELOPMENT = ((154, 155), (177, 178))
HOLDOUT = ((160, 161), (169, 170), (198, 199), (209, 210))
GEOMETRIES = ((8, 16), (12, 24), (16, 16), (16, 24), (16, 32), (24, 32),
              (24, 48), (32, 32), (32, 48), (32, 64), (48, 48), (64, 32))
PAIR = struct.Struct(">H")
WORD = struct.Struct(">I")


def compressed_size(data):
    return len(bz2.compress(data))


def u16(values):
    return values.astype(">u2").tobytes()


def u32(values):
    return values.astype(">u4").tobytes()


def model_cost(counts, weights, total):
    used = counts > 0
    return float(np.dot(counts[used], np.log2(total / weights[used]))) / 8


@dataclass
class Observation:
    field: int
    band: str
    baseline: int
    reference: float
    components: dict
    candidates: dict


def geometry_estimates(pixels, values, shape, *, variants=False):
    lists = bytearray()
    histograms = bytearray()
    cost = 0.0
    if variants:
        model_tables = {name: bytearray() for name in
                        ("sqrt", "log", "row-parity", "column-parity", "checkerboard")}
        model_costs = dict.fromkeys(model_tables, 0.0)
        gaps_small = bytearray()
        gaps_large = bytearray()
    for tile in tiles(pixels, *shape):
        words, ranks, counts = np.unique(tile, return_inverse=True, return_counts=True)
        indices = np.searchsorted(values, words)
        gaps = np.diff(indices, prepend=0)
        lists.extend(PAIR.pack(words.size))
        lists.extend(u16(gaps))
        histograms.extend(u16(counts))
        cost += model_cost(counts, counts, tile.size)
        if not variants:
            continue

        gaps_small.extend(PAIR.pack(words.size))
        gaps_small.extend(np.minimum(gaps, 255).astype("u1").tobytes())
        gaps_large.extend(u16(gaps[gaps >= 255]))
        for name, codes, weights in (
            ("sqrt", np.rint(np.sqrt(counts)), None),
            ("log", np.rint(4 * np.log2(counts)), None),
        ):
            weights = codes**2 if name == "sqrt" else np.exp2(codes / 4)
            model_tables[name].extend(codes.astype("u1").tobytes())
            model_costs[name] += model_cost(counts, weights, weights.sum())

        row, column = np.ogrid[:tile.shape[0], :tile.shape[1]]
        ranks = ranks.reshape(tile.shape)
        for name, selector in (
            ("row-parity", row % 2),
            ("column-parity", column % 2),
            ("checkerboard", (row + column) % 2),
        ):
            mask = np.broadcast_to(selector == 0, tile.shape)
            even = np.bincount(ranks[mask], minlength=words.size)
            model_tables[name].extend(u16(even))
            odd = counts - even
            model_costs[name] += model_cost(even, even, even.sum())
            model_costs[name] += model_cost(odd, odd, odd.sum())

    dictionary = WORD.pack(values.size) + u32(values)
    dictionary_size = compressed_size(dictionary + lists)
    histogram_size = compressed_size(histograms)
    estimates = {"exact": dictionary_size + histogram_size + cost}
    if variants:
        for name, table in model_tables.items():
            parity = name.endswith("parity") or name == "checkerboard"
            stored = histograms + table if parity else table
            estimates[name] = dictionary_size + compressed_size(stored) + model_costs[name] + 1
        estimates["byte-gaps"] = (
            compressed_size(dictionary + gaps_small + gaps_large)
            + histogram_size + cost + 5
        )
    return estimates, (dictionary, lists, dictionary_size, histogram_size, cost)


def overlap_estimates(residual, start, end):
    header, tail = bytes(residual[:start]), bytes(residual[end:])
    image_start, _, width = image_layout(residual)
    words = np.frombuffer(residual, dtype=">u4", count=width * OVERLAP_ROWS, offset=image_start)
    fits_metadata = header[:image_start] + tail
    nonzero = words != 0
    symbols = words[nonzero]
    mask = np.packbits(nonzero).tobytes()
    planes = symbols.view("u1").reshape(-1, 4).T.tobytes()
    plain = compressed_size(header + tail)
    return plain, {
        "overlap-mask": compressed_size(fits_metadata + mask + symbols.tobytes()) + 5,
        "overlap-mask-planes": compressed_size(fits_metadata + mask + planes) + 5,
        "overlap-lzma": len(lzma.compress(header + tail, preset=2)) + 1,
    }


def load_frame(root, band, field):
    return bz2.decompress((root / f"frame-{band}-003712-6-{field:04d}.fits.bz2").read_bytes())


def analyze(root, archive_sizes, field, band, shapes, *, variants):
    raw = load_frame(root, band, field)
    previous_raw = load_frame(root, band, field - 1)
    pixels = image(raw)[OVERLAP_ROWS:]
    previous = image(previous_raw)
    residual = overlap_transform(raw, previous[-OVERLAP_ROWS:])
    start, _, width = image_layout(raw)
    start += OVERLAP_ROWS * width * 4
    plain, overlap = overlap_estimates(residual, start, start + pixels.nbytes)
    values = np.unique(pixels)
    overhead = HEADER.size + 1 + 8
    estimates = {}
    base = TILE_SHAPES[band]
    reference = None
    for shape in sorted(set(shapes) | {base}):
        estimates_for_shape, pieces = geometry_estimates(
            pixels, values, shape, variants=variants and shape == base
        )
        exact = estimates_for_shape.pop("exact")
        estimates[f"tile-{shape[0]}x{shape[1]}"] = overhead + plain + exact
        if shape == base:
            reference = overhead + plain + exact
            dictionary, lists, dictionary_size, histogram_size, cost = pieces
            estimates.update({key: overhead + plain + value
                              for key, value in estimates_for_shape.items()})
    if variants:
        estimates.update({key: reference + value - plain for key, value in overlap.items()})
        previous_values = np.unique(previous[OVERLAP_ROWS:])
        in_previous = np.isin(previous_values, values)
        novel = values[~np.isin(values, previous_values)]
        reused_dict = (WORD.pack(novel.size) + np.packbits(in_previous).tobytes()
                       + u32(novel))
        estimates["previous-dictionary"] = (
            reference - dictionary_size + compressed_size(reused_dict + lists) + 5
        )
        split_dict = compressed_size(dictionary) + compressed_size(lists)
        estimates["separate-dictionaries"] = reference - dictionary_size + split_dict + 4
        estimates["dictionary-lzma"] = (
            reference - dictionary_size + len(lzma.compress(dictionary + lists, preset=2)) + 1
        )
        estimates["histogram-lzma"] = reference - histogram_size + 1
        # Keep the exact same counts when testing a different side-stream compressor.
        raw_histograms = bytearray()
        for tile in tiles(pixels, *base):
            _, counts = np.unique(tile, return_counts=True)
            raw_histograms.extend(u16(counts))
        estimates["histogram-lzma"] += len(lzma.compress(raw_histograms, preset=2))

    return Observation(
        field, band, archive_sizes[(field, band)], reference,
        {"dictionary_bytes": dictionary_size, "histogram_bytes": histogram_size,
         "rank_bytes": round(cost), "overlap_and_fits_bytes": plain, "framing_bytes": overhead},
        estimates,
    )


def block_interval(rows, estimates, *, draws=4000):
    blocks = []
    for block in HOLDOUT:
        selected = [(row, value) for row, value in zip(rows, estimates) if row.field in block]
        blocks.append([sum(row.baseline for row, _ in selected),
                       sum(row.baseline - value for row, value in selected)])
    blocks = np.array(blocks)
    rng = np.random.default_rng(479)
    totals = blocks[rng.integers(len(blocks), size=(draws, len(blocks)))].sum(axis=1)
    return [float(value) for value in np.quantile(totals[:, 1] / totals[:, 0], [0.025, .975])]


def run(root):
    with ZipFile(root / "sdss-range.zip") as archive:
        usable = {item.filename: item.file_size for item in archive.infolist()}
    archive_sizes = {
        (field, band): usable[f"frame-{band}-003712-6-{field:04d}.fits"]
        for block in DEVELOPMENT + HOLDOUT for field in block for band in BANDS
    }
    with ThreadPoolExecutor(max_workers=5) as pool:
        def stage(blocks, shapes_by_band, label):
            futures = [
                pool.submit(analyze, root, archive_sizes, field, band, shapes_by_band[band],
                            variants=True)
                for block in blocks for field in block for band in BANDS
            ]
            rows = []
            for completed, future in enumerate(futures, start=1):
                rows.append(future.result())
                if completed % 5 == 0:
                    print(f"{label}: {completed}/{len(futures)} frames", flush=True)
            return rows

        development = stage(DEVELOPMENT, dict.fromkeys(BANDS, GEOMETRIES), "Development")
        shortlist = {}
        for band in BANDS:
            subset = [row for row in development if row.band == band]
            shortlist[band] = sorted(
                GEOMETRIES,
                key=lambda shape: sum(row.candidates[f"tile-{shape[0]}x{shape[1]}"]
                                      for row in subset),
            )[:3]
        holdout = stage(HOLDOUT, shortlist, "Holdout")

    common = set.intersection(*(set(row.candidates) for row in holdout))
    policies = {
        "tile-fit": [row.candidates[f"tile-{shortlist[row.band][0][0]}x{shortlist[row.band][0][1]}"]
                     for row in holdout],
    }
    for name in sorted(common):
        if not name.startswith("tile-"):
            policies[name] = [row.candidates[name] for row in holdout]

    # Select a policy independently in each band using only development fields.
    choices = {}
    for band in BANDS:
        subset = [row for row in development if row.band == band]
        options = ["baseline", f"tile-{shortlist[band][0][0]}x{shortlist[band][0][1]}"]
        options.extend(name for name in common if not name.startswith("tile-"))
        choices[band] = min(
            options, key=lambda name: (
                sum(row.reference if name == "baseline" else row.candidates[name] for row in subset),
                name,
            )
        )
    policies["development-winner"] = [
        row.reference if choices[row.band] == "baseline" else row.candidates[choices[row.band]]
        for row in holdout
    ]

    baseline = sum(row.baseline for row in holdout)
    combined = []
    for name, predictions in policies.items():
        # Calibrate to stored bytes and retain a production entry when a candidate loses.
        estimates = [min(row.baseline, row.baseline + value - row.reference)
                     for row, value in zip(holdout, predictions)]
        combined.append({
            "name": name,
            "bytes": round(sum(estimates)),
            "saved": round(baseline - sum(estimates)),
            "fraction": (baseline - sum(estimates)) / baseline,
            "block_interval": block_interval(holdout, estimates),
            "frames_improved": sum(value < row.baseline for row, value in zip(holdout, estimates)),
            "signed_savings": round(sum(row.reference - value for row, value in zip(holdout, predictions))),
        })
    return {
        "development_blocks": DEVELOPMENT, "holdout_blocks": HOLDOUT,
        "baseline_bytes": baseline,
        "reference_error_bytes": round(sum(row.reference - row.baseline for row in holdout)),
        "shortlist": shortlist, "band_policy": choices,
        "development": [vars(row) for row in development], "holdout": [vars(row) for row in holdout],
        "ranked": sorted(combined, key=lambda row: -row["saved"]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = run(args.source)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    for row in report["ranked"]:
        print(f"{row['name']:24} {row['fraction']:7.2%} {row['saved']:>12,} bytes", flush=True)


if __name__ == "__main__":
    main()
