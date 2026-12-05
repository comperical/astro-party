"""Refine quantized histogram models and verify the selected model on new fields."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from zipfile import ZipFile

import constriction
import numpy as np

from compress_sdss import OVERLAP_ROWS, image, image_layout, overlap_transform, tiles
from sdss_range_codec import DICTIONARY_SIZE, HEADER, TILE_SHAPES, TILE_SIZE, tile_model
from sdss_statistics import BANDS, DEVELOPMENT, load_frame, model_cost, u16, u32

CONFIRMATION = ((162, 163), (203, 204))
MODELS = {
    "sqrt": (.5, 1.0),
    "sqrt-fine": (.5, 2.0),
    "sqrt-coarse": (.5, .5),
    "cube-root": (1 / 3, 1.0),
    "cube-root-fine": (1 / 3, 2.0),
    "three-quarter": (.75, 1.0),
}


def symbols_for(counts, power, scale):
    codes = np.clip(np.rint(counts**power * scale), 1, 255).astype(np.uint8)
    return codes, weights_for(codes, power)


def weights_for(codes, power):
    return codes.astype(np.float64)**(1 / power)


def evaluate(root, archive_sizes, field, band, selected=None):
    original = load_frame(root, band, field)
    predecessor = image(load_frame(root, band, field - 1))[-OVERLAP_ROWS:]
    transformed = overlap_transform(original, predecessor)
    pixels = image(original)[OVERLAP_ROWS:]
    frame_values = np.unique(pixels)
    dictionaries = bytearray(DICTIONARY_SIZE.pack(frame_values.size) + u32(frame_values))
    models = MODELS if selected is None else {selected: MODELS[selected]}
    tables = {name: bytearray() for name in models}
    costs = dict.fromkeys(models, 0.0)
    encoder = constriction.stream.queue.RangeEncoder() if selected is not None else None
    shape = TILE_SHAPES[band]
    for tile in tiles(pixels, *shape):
        words, ranks, counts = np.unique(tile, return_inverse=True, return_counts=True)
        ids = np.searchsorted(frame_values, words)
        dictionaries.extend(TILE_SIZE.pack(words.size) + u16(np.diff(ids, prepend=0)))
        for name, (power, scale) in models.items():
            codes, weights = symbols_for(counts, power, scale)
            tables[name].extend(codes.tobytes())
            costs[name] += model_cost(counts, weights, weights.sum())
            if selected == name and words.size > 1:
                encoder.encode(ranks.astype(np.int32).ravel(), tile_model(weights))
    start, _, width = image_layout(original)
    start += OVERLAP_ROWS * width * 4
    end = start + pixels.nbytes
    dictionary_stream = bz2.compress(dictionaries)
    rest_stream = bz2.compress(bytes(transformed[:start]) + bytes(transformed[end:]))
    compressed_tables = {name: bz2.compress(table) for name, table in tables.items()}
    fixed = HEADER.size + 2 + len(dictionary_stream) + len(rest_stream)
    estimates = {name: round(fixed + len(compressed_tables[name]) + cost + 8)
                 for name, cost in costs.items()}
    result = {"field": field, "band": band, "baseline": archive_sizes[(field, band)],
              "estimates": estimates}
    if encoder is None:
        return result

    rank_stream = encoder.get_compressed().astype("<u4", copy=False).tobytes()
    mode = b"Q" + bytes([tuple(MODELS).index(selected)])
    streams = (dictionary_stream, compressed_tables[selected], rest_stream, rank_stream)
    payload = mode + HEADER.pack(*shape, *map(len, streams)) + b"".join(streams)
    restored = decode_trial(payload, predecessor)
    if restored != original:
        raise ValueError(f"Quantized histogram trial failed on {band} field {field}")
    result["actual"] = len(payload)
    result["model"] = selected
    return result


def decode_trial(payload, predecessor):
    model = tuple(MODELS)[payload[1]]
    power, _ = MODELS[model]
    height, width, *lengths = HEADER.unpack_from(payload, 2)
    offset = 2 + HEADER.size
    streams = []
    for length in lengths:
        streams.append(payload[offset:offset + length])
        offset += length
    dictionaries, table, remainder = (bz2.decompress(stream) for stream in streams[:3])
    rank_data = np.frombuffer(streams[3], dtype="<u4").astype(np.uint32, copy=False)
    decoder = constriction.stream.queue.RangeDecoder(rank_data)
    dictionary_size = DICTIONARY_SIZE.unpack_from(dictionaries)[0]
    frame_values = np.frombuffer(dictionaries, ">u4", offset=DICTIONARY_SIZE.size,
                                 count=dictionary_size)
    dictionary_offset = DICTIONARY_SIZE.size + frame_values.nbytes
    table_offset = 0
    start, rows, columns = image_layout(remainder)
    start += OVERLAP_ROWS * columns * 4
    pixels = np.empty((rows - OVERLAP_ROWS, columns), dtype=">u4")
    for tile in tiles(pixels, height, width):
        size = TILE_SIZE.unpack_from(dictionaries, dictionary_offset)[0]
        dictionary_offset += TILE_SIZE.size
        gaps = np.frombuffer(dictionaries, ">u2", offset=dictionary_offset, count=size)
        dictionary_offset += gaps.nbytes
        indices = np.cumsum(gaps, dtype=np.uint32)
        codes = np.frombuffer(table, np.uint8, count=size, offset=table_offset)
        table_offset += codes.nbytes
        values = frame_values[indices]
        if size == 1:
            tile.fill(values[0])
        else:
            ranks = decoder.decode(tile_model(weights_for(codes, power)), tile.size)
            tile[:] = values[ranks].reshape(tile.shape)
    return overlap_transform(remainder[:start] + pixels.tobytes() + remainder[start:], predecessor)


def run(root):
    def jobs(blocks):
        return [(field, band) for block in blocks for field in block for band in BANDS]

    with ZipFile(root / "sdss-range.zip") as stored:
        sizes = {(field, band): stored.getinfo(f"frame-{band}-003712-6-{field:04d}.fits").file_size
                 for field, band in jobs(DEVELOPMENT + CONFIRMATION)}
    with ThreadPoolExecutor(max_workers=5) as pool:
        development = list(pool.map(lambda item: evaluate(root, sizes, *item), jobs(DEVELOPMENT)))
        scores = {name: sum(row["estimates"][name] for row in development) for name in MODELS}
        selected = min(scores, key=scores.get)
        print(f"Development winner: {selected}", flush=True)
        confirmation = list(pool.map(lambda item: evaluate(root, sizes, *item, selected),
                                     jobs(CONFIRMATION)))
    return {"model": selected, "development_sizes": scores, "confirmation": confirmation,
            "baseline_bytes": sum(row["baseline"] for row in confirmation),
            "actual_bytes": sum(row["actual"] for row in confirmation),
            "estimated_bytes": sum(row["estimates"][selected] for row in confirmation)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("/opt/rawdata/astro"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.source)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(f"{len(result['confirmation'])} exact round trips: "
          f"{result['baseline_bytes']:,} → {result['actual_bytes']:,} bytes")


if __name__ == "__main__":
    main()
