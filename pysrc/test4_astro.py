#!/opt/rawdata/pyworld/astro/bin/python3
"""Run all Astro tests, or pass a test class name to run one."""

import bz2
from pathlib import Path
from random import Random
import socket
import sys
from tempfile import TemporaryDirectory
import traceback

sys.path.append("/opt/userdata/crm/src/python/opsutil")

import CodeSetup as SETUP


class HighPortBindTest:
    def run_op(self, argmap):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as listener:
            listener.bind(("127.0.0.1", 0))
            _, port = listener.getsockname()
            assert 1024 <= port <= 65535, f"Expected a high-number port, got {port}"


class SdssRoundTripTest:
    def run_op(self, argmap):
        import compress_sdss

        width = 32
        height = compress_sdss.OVERLAP_ROWS
        cards = [
            "SIMPLE  =                    T",
            "BITPIX  =                  -32",
            "NAXIS   =                    2",
            f"NAXIS1  = {width:20d}",
            f"NAXIS2  = {height:20d}",
            "END",
        ]
        block = compress_sdss.FITS_BLOCK
        header = "".join(card.ljust(80) for card in cards).encode("ascii").ljust(block)
        pixels = Random(0).randbytes(width * height * 4)
        frame = header + pixels + bytes(-len(pixels) % block)

        with TemporaryDirectory() as directory:
            source = Path(directory)
            archive = source / "frames.zip"
            # Two adjacent fields with identical pixels exercise overlap encoding.
            for field in (1, 2):
                path = source / f"frame-r-000001-1-{field:04d}.fits.bz2"
                path.write_bytes(bz2.compress(frame))

            predicted = compress_sdss.encode(source, archive)
            assert predicted == 1, f"Expected one overlap residual, got {predicted}"
            verified = compress_sdss.verify(archive, source)
            assert verified == 2, f"Expected two verified frames, got {verified}"


class SpatialRangeRoundTripTest:
    def run_op(self, argmap):
        import numpy as np

        from m101_structure import fits_for
        from sdss_range_codec import decode, encode

        generator = Random(0)
        pixels = np.array([[generator.randrange(8) for _ in range(33)] for _ in range(131)],
                          dtype=np.float32)
        pixels[:8, :8] = 0
        pixels[8, 8] = np.nan
        original = fits_for(pixels, (210.8, 54.3))
        payload = encode(original, 0, 8, 8, spatial=True)
        assert payload is not None
        assert decode(payload, 0, spatial=True) == original
        sampled = decode(payload, 0, spatial=True, rng=np.random.default_rng(42))
        assert sampled != original


def main():
    SETUP.configure(globals())
    tests, argmap = SETUP.test_list_and_argmap()
    failures = []
    for test in tests:
        name = type(test).__name__
        print(f"Running {name}", flush=True)
        try:
            test.run_op(argmap)
        except Exception:
            failures.append(name)
            traceback.print_exc()

    if failures:
        print(f"{len(failures)} of {len(tests)} Astro tests failed ({', '.join(failures)})",
              file=sys.stderr)
        return 1
    print(f"All {len(tests)} Astro tests passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
