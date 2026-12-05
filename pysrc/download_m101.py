"""Download calibrated SDSS frames for M101 and an offset comparison region."""

from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import tempfile
from urllib.parse import urlencode

from download_sdss_image import fetch

CENTER = (210.8023, 54.3489)
CONTROL_OFFSET = (-0.77, 0.0)
FIELDS_API = "https://skyserver.sdss.org/dr20/SkyServerWS/SDSSFields/FieldArray"
MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:SDSS/sdss/imaging/"
BANDS = "gri"


def field_index():
    query = urlencode({"ra": CENTER[0], "dec": CENTER[1], "radius": 75, "format": "json"})
    response = subprocess.check_output(["curl", "-fsSL", "--max-time", "30", FIELDS_API + "?" + query])
    rows = json.loads(response)[0]["Rows"]
    selected = []
    for row in rows:
        east = (row["ra"] - CENTER[0]) * math.cos(math.radians(CENTER[1]))
        north = row["dec"] - CENTER[1]
        target = abs(east) < .65 and abs(north) < .65
        control = abs(east - CONTROL_OFFSET[0]) < .39 and abs(north) < .39
        if target or control:
            selected.append({"run": row["run"], "camcol": row["camcol"], "field": row["field"],
                             "ra": row["ra"], "dec": row["dec"],
                             "target_candidate": target, "control_candidate": control})
    if not selected:
        raise ValueError("No M101 fields returned")
    return selected


def download(destination):
    destination.mkdir(parents=True, exist_ok=True)
    fields = field_index()
    (destination / "fields.json").write_text(json.dumps(fields, indent=2) + "\n")

    def download_one(job):
        row, band = job
        run, camera, field = (row[key] for key in ("run", "camcol", "field"))
        name = f"frame-{band}-{run:06d}-{camera}-{field:04d}.fits.bz2"
        path = destination / name
        if path.is_file():
            return path.stat().st_size, ""
        _, data, error = fetch((f"{MAST}{run}/{camera}/{field}/{name}", name))
        if data is None:
            return 0, f"{name}: {error}"
        with tempfile.NamedTemporaryFile(dir=destination, delete=False) as temporary:
            pending = Path(temporary.name)
            try:
                temporary.write(data)
                temporary.close()
                pending.replace(path)
            finally:
                pending.unlink(missing_ok=True)
        return len(data), ""

    jobs = [(row, band) for row in fields for band in BANDS]
    count = total = failed = 0
    with ThreadPoolExecutor(max_workers=8) as pool:
        for size, error in pool.map(download_one, jobs):
            count += 1
            total += size
            if error:
                failed += 1
                print(error, flush=True)
            if count % 15 == 0 or count == len(jobs):
                print(f"{count - failed}/{len(jobs)} FITS frames, {total:,} bytes, "
                      f"{failed} failures", flush=True)
    return bool(failed)
