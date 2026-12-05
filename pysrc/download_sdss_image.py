"""Download one SDSS image, preferring a calibrated FITS frame."""

import bz2
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlsplit

DESTINATION = Path("/opt/rawdata/astro")
IMAGE_LIST = Path(__file__).resolve().parents[1] / "sdss-images.txt"
FITS_CONNECT_TIMEOUT = 30
FITS_TRANSFER_TIMEOUT = 120
FRAME = "frame-r-002505-3-0038.fits.bz2"
CUTOUT = "sdss-m51.jpg"
ARCHIVE = (
    "https://dr20.sdss.org/sas/dr20/prior-surveys/"
    "sdss4-dr17-eboss/photoObj/frames/301/2505/3/"
)
CUTOUT_QUERY = (
    "SkyServerWS/ImgCutout/getjpeg?"
    "ra=202.4696&dec=47.1952&scale=0.396&width=512&height=512"
)
SOURCES = [
    (ARCHIVE + FRAME, FRAME),
    ("https://skyserver.sdss.org/dr17/" + CUTOUT_QUERY, CUTOUT),
    ("https://skyserver.sdss.org/dr20/" + CUTOUT_QUERY, CUTOUT),
]


def fetch(source):
    url, name = source
    is_fits = name.endswith(".fits.bz2")
    connect_timeout = FITS_CONNECT_TIMEOUT if is_fits else 8
    transfer_timeout = FITS_TRANSFER_TIMEOUT if is_fits else 18
    with tempfile.NamedTemporaryFile() as temporary:
        result = subprocess.run(
            [
                "curl", "-fsSL", "--connect-timeout", str(connect_timeout),
                "--max-time", str(transfer_timeout),
                "-o", temporary.name, url,
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode:
            return name, None, result.stderr.strip()
        data = Path(temporary.name).read_bytes()

    if is_fits:
        try:
            valid = bz2.decompress(data).startswith(b"SIMPLE  =")
        except (OSError, ValueError):
            valid = False
    else:
        valid = data.startswith(b"\xff\xd8\xff") and data.endswith(b"\xff\xd9")
    return name, data if valid else None, "" if valid else "Invalid image"


def save_image(name, data):
    destination = DESTINATION / name
    with tempfile.NamedTemporaryFile(dir=DESTINATION, delete=False) as temporary:
        path = Path(temporary.name)
        try:
            temporary.write(data)
            temporary.close()
            path.replace(destination)
        finally:
            path.unlink(missing_ok=True)
    print(f"Saved {destination} ({len(data):,} bytes)")


def download_next_image():
    try:
        urls = [
            url for line in IMAGE_LIST.read_text().splitlines()
            if (url := line.strip()) and not url.startswith("#")
        ]
        print(f"Checking {len(urls)} listed images in {DESTINATION}", flush=True)
        for index, url in enumerate(urls, start=1):
            name = Path(urlsplit(url).path).name
            status = f"[{index}/{len(urls)}]"
            if not name.endswith(".fits.bz2"):
                print(f"{status} Expected a .fits.bz2 URL in {IMAGE_LIST}: {url}", flush=True)
                return 1
            if (DESTINATION / name).is_file():
                print(f"{status} Already downloaded: {name}", flush=True)
                continue
            print(
                f"{status} Downloading {name} "
                f"(connection up to {FITS_CONNECT_TIMEOUT}s, "
                f"total up to {FITS_TRANSFER_TIMEOUT}s)",
                flush=True,
            )
            _, data, error = fetch((url, name))
            if data is None:
                print(f"{status} Download failed for {name}: {error}", flush=True)
                return 1
            save_image(name, data)
            return 0
    except (OSError, ValueError) as error:
        print(f"Could not download the next image: {error}", flush=True)
        return 1
    print("No pending images in the list.", flush=True)
    return 0


def main():
    with ThreadPoolExecutor() as pool:
        candidates = list(pool.map(fetch, SOURCES))

    for name, data, error in candidates:
        if data is None:
            print(f"{name}: {error}")
            continue

        save_image(name, data)
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
