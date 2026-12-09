"""Download a matched set of Stripe 82 corrected frames around M2."""

import argparse
import bz2
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from urllib.parse import urlencode

from download_sdss_image import fetch

DESTINATION = Path("/opt/rawdata/astro/stripe82-m2")
CENTER = (323.362583, -0.82325)
FIELD_API = "https://skyserver.sdss.org/dr17/SkyServerWS/SDSSFields/FieldArray"
ARCHIVE = "https://data.sdss.org/sas/dr17/eboss/photoObj/frames/"
MIRROR = "https://dr20.sdss.org/sas/dr20/prior-surveys/sdss4-dr17-eboss/photoObj/frames/"
BANDS = "ugriz"
ANCHOR_RA = (323.02, 323.20, CENTER[0], 323.54)
ANCHOR_DEC = {"S": (CENTER[1], -0.42), "N": (-0.84, -0.42)}
RUN_COUNTS = {"S": 11, "N": 14}


def covers(row, ra, dec):
    return row["raMin"] <= ra <= row["raMax"] and row["decMin"] <= dec <= row["decMax"]


def field_index():
    query = FIELD_API + "?" + urlencode(dict(ra=CENTER[0], dec=CENTER[1], radius=55, format="json"))
    response = subprocess.check_output(["curl", "-fsSL", "--retry", "2", "--max-time", "45", query])
    runs = {}
    for row in json.loads(response)[0]["Rows"]:
        if row["stripe"] == 82 and row["rerun"] == 301 and row["strip"] in ANCHOR_DEC:
            runs.setdefault((row["strip"], row["run"]), []).append(row)

    candidates = {"S": [], "N": []}
    for (strip, run), rows in sorted(runs.items()):
        selected = []
        for dec in ANCHOR_DEC[strip]:
            for ra in ANCHOR_RA:
                matches = [row for row in rows if covers(row, ra, dec)]
                if not matches:
                    continue
                row = min(matches, key=lambda item: (item["ra"] - ra) ** 2 + (item["dec"] - dec) ** 2)
                selected.append({
                    **{key: row[key] for key in ("run", "rerun", "camcol", "field", "fieldId",
                                                "strip", "ra", "dec", "quality")},
                    "anchor_ra": ra, "anchor_dec": dec, "covers_m2_center": covers(row, *CENTER),
                })
        if len({row["fieldId"] for row in selected}) == 8:
            candidates[strip].append((sum(row["quality"] for row in selected), run, selected))

    fields = []
    for strip, count in RUN_COUNTS.items():
        ranked = sorted(candidates[strip], key=lambda item: (-item[0], item[1]))
        if len(ranked) < count:
            raise ValueError(f"Only {len(ranked)} {strip} runs cover all eight matching fields, expected {count}")
        for _, _, rows in sorted(ranked[:count], key=lambda item: item[1]):
            fields.extend(rows)
    return {"field_query": query, "center": CENTER, "bands": BANDS, "fields": fields}


def save(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".download-", delete=False) as temporary:
        pending = Path(temporary.name)
        try:
            temporary.write(data)
            temporary.close()
            pending.replace(path)
        finally:
            pending.unlink(missing_ok=True)


def fetch_frame(destination, row, band, verified):
    run, camera, field = (row[key] for key in ("run", "camcol", "field"))
    name = f"frame-{band}-{run:06d}-{camera}-{field:04d}.fits.bz2"
    relative = f"{row['rerun']}/{run}/{camera}/{name}"
    url = ARCHIVE + relative
    path = destination / name
    if path.is_file():
        data = path.read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        if previous := verified.get(name):
            if previous["bytes"] == len(data) and previous["sha256"] == digest:
                return previous
        else:
            try:
                if bz2.decompress(data).startswith(b"SIMPLE  ="):
                    return {"file": name, "url": url, "bytes": len(data), "sha256": digest}
            except (OSError, ValueError):
                pass

    _, data, error = fetch((url, name))
    if data is None:
        url = MIRROR + relative
        _, data, mirror_error = fetch((url, name))
        if data is None:
            return {"file": name, "url": url, "error": f"{error} | {mirror_error}"}
    save(path, data)
    return {"file": name, "url": url, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def download(destination, workers):
    destination.mkdir(parents=True, exist_ok=True)
    index_path = destination / "fields.json"
    if index_path.is_file():
        index = json.loads(index_path.read_text())
    else:
        index = field_index()
        save(index_path, (json.dumps(index, indent=2) + "\n").encode())
    manifest_path = destination / "manifest.json"
    verified = {}
    if manifest_path.is_file():
        verified = {item["file"]: item for item in json.loads(manifest_path.read_text())["files"]
                    if "sha256" in item}
    jobs = [(row, band) for row in index["fields"] for band in index["bands"]]
    print(f"Downloading {len(jobs):,} frames from {len(index['fields']):,} fields to {destination}", flush=True)
    results = []
    failures = 0
    total_bytes = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(fetch_frame, destination, row, band, verified) for row, band in jobs]
        for result in (future.result() for future in futures):
            results.append(result)
            if "error" in result:
                failures += 1
                print(f"{result['file']}: {result['error']}", flush=True)
            else:
                total_bytes += result["bytes"]
            if len(results) % 50 == 0 or len(results) == len(jobs):
                print(f"{len(results) - failures:,}/{len(jobs):,} frames, {total_bytes:,} bytes, "
                      f"{failures:,} failed", flush=True)
    manifest = {"count": len(results) - failures, "bytes": total_bytes,
                "failed": failures, "files": results}
    save(manifest_path, (json.dumps(manifest, indent=2) + "\n").encode())
    return bool(failures)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, default=DESTINATION)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    return download(args.destination, args.workers)


if __name__ == "__main__":
    raise SystemExit(main())
