"""Download full calibrated SDSS imaging frames from MAST."""

from concurrent.futures import ThreadPoolExecutor
from itertools import chain, islice
import math
import shutil

from download_sdss_image import DESTINATION, fetch, save_image

MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:SDSS/sdss/imaging/3712/6/"


def download_frame(job):
    field, band = job
    name = f"frame-{band}-003712-6-{field:04d}.fits.bz2"
    path = DESTINATION / name
    try:
        if path.is_file():
            return path.stat().st_size, ""
        url = f"{MAST}{field}/{name}"
        _, data, error = fetch((url, name))
        if data is None:
            return 0, f"{name}: {error}"
        save_image(name, data)
        return len(data), ""
    except OSError as error:
        return 0, f"{name}: {error}"


def download_batch(target_gb=1.0):
    if not math.isfinite(target_gb) or target_gb <= 0:
        print("targetgb must be a finite positive number.", flush=True)
        return 1
    target = int(target_gb * 1_000_000_000)
    if target == 0:
        print("targetgb must represent at least one byte.", flush=True)
        return 1

    fields = chain([181], chain.from_iterable(
        (181 + distance, 181 - distance) for distance in range(1, 91)
    ))
    jobs = ((field, band) for field in fields for band in "ugriz")
    total = count = failures = 0
    print(f"Target: {target:,} compressed FITS bytes in {DESTINATION}", flush=True)
    with ThreadPoolExecutor(max_workers=8) as workers:
        while total < target:
            group = list(islice(jobs, 10))
            if not group:
                break
            free_bytes = shutil.disk_usage(DESTINATION).free
            if free_bytes < 150_000_000:
                print("Insufficient disk space for the next batch.", flush=True)
                return 1
            batch_count = 0
            for size, error in workers.map(download_frame, group):
                total += size
                count += bool(size)
                batch_count += bool(size)
                if error:
                    failures += 1
                    print(error, flush=True)
            print(
                f"{count} FITS frames, {total:,}/{target:,} compressed bytes, "
                f"{failures} failures",
                flush=True,
            )
            if not batch_count:
                print("No frames available in the last batch.", flush=True)
                return 1
    if total < target:
        print("The field list ended before reaching the requested size.", flush=True)
        return 1
    return 0
