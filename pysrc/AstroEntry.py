#!/opt/rawdata/pyworld/astro/bin/python3
"""Entry point for astro-party tools."""

import sys

sys.path.append("/opt/userdata/crm/src/python/opsutil")

import CodeSetup as SETUP


class DownloadSdssImageTool:
    """./AstroEntry.py DownloadSdssImageTool"""

    def run_op(self, argmap):
        import download_sdss_image

        return download_sdss_image.main()


class DownloadNextImageTool:
    """./AstroEntry.py DownloadNextImageTool"""

    def run_op(self, argmap):
        import download_sdss_image

        return download_sdss_image.download_next_image()


class DownloadMastBatchTool:
    """./AstroEntry.py DownloadMastBatchTool [targetgb=1.0]"""

    def run_op(self, argmap):
        import download_mast_batch

        return download_mast_batch.download_batch(argmap.getDbl("targetgb", 1.0))


class CompressSdssTool:
    """./AstroEntry.py CompressSdssTool [srcdir=/opt/rawdata/astro] [archive=/opt/rawdata/astro/sdss-overlap.zip]"""

    def run_op(self, argmap):
        from pathlib import Path

        import compress_sdss

        source = Path(argmap.getStr("srcdir", "/opt/rawdata/astro"))
        archive = Path(argmap.getStr("archive", str(source / "sdss-overlap.zip")))
        original_bytes = sum(path.stat().st_size for path in source.glob("frame-*.fits.bz2"))
        compress_sdss.encode(source, archive)
        count = compress_sdss.verify(archive, source)
        archive_bytes = archive.stat().st_size
        print(f"{count} frames: {original_bytes:,} source bytes → {archive_bytes:,} archive bytes")
        print(f"Savings: {original_bytes - archive_bytes:,} bytes")


class EnhanceSdssTool:
    """./AstroEntry.py EnhanceSdssTool [srcdir=/opt/rawdata/astro]"""

    def run_op(self, argmap):
        from pathlib import Path

        import compress_sdss

        source = Path(argmap.getStr("srcdir", "/opt/rawdata/astro"))
        baseline = Path(argmap.getStr("baseline", str(source / "sdss-overlap.zip")))
        archive = Path(argmap.getStr("archive", str(source / "sdss-palette.zip")))
        count = compress_sdss.enhance(baseline, archive)
        compress_sdss.verify(archive, source)
        print(f"{count} palette entries; {baseline.stat().st_size:,} → {archive.stat().st_size:,} bytes")


class RangeCompressSdssTool:
    """./AstroEntry.py RangeCompressSdssTool [srcdir=/opt/rawdata/astro]"""

    def run_op(self, argmap):
        from pathlib import Path

        import compress_sdss

        source = Path(argmap.getStr("srcdir", "/opt/rawdata/astro"))
        baseline = Path(argmap.getStr("baseline", str(source / "sdss-palette.zip")))
        archive = Path(argmap.getStr("archive", str(source / "sdss-range.zip")))
        count = compress_sdss.enhance(baseline, archive, range_coding=True)
        compress_sdss.verify(archive, source)
        print(f"{count} range entries; {baseline.stat().st_size:,} → {archive.stat().st_size:,} bytes")


class DownloadM101Tool:
    """./AstroEntry.py DownloadM101Tool [destdir=/opt/rawdata/astro/m101]"""

    def run_op(self, argmap):
        from pathlib import Path

        import download_m101

        return download_m101.download(
            Path(argmap.getStr("destdir", "/opt/rawdata/astro/m101"))
        )


class M101StructureTool:
    """./AstroEntry.py M101StructureTool [srcdir=/opt/rawdata/astro/m101]"""

    def run_op(self, argmap):
        from pathlib import Path

        import m101_experiment

        source = Path(argmap.getStr("srcdir", "/opt/rawdata/astro/m101"))
        output = Path(argmap.getStr("output", str(source / "mosaics")))
        default_display = Path(__file__).resolve().parents[1] / "display" / "m101"
        display = Path(argmap.getStr("display", str(default_display)))
        m101_experiment.run(source, output, display)


class ExtractSdssTool:
    """./AstroEntry.py ExtractSdssTool destdir=/path/to/new-directory [archive=/opt/rawdata/astro/sdss-overlap.zip]"""

    def run_op(self, argmap):
        from pathlib import Path

        import compress_sdss

        archive = Path(argmap.getStr("archive", "/opt/rawdata/astro/sdss-overlap.zip"))
        destination = Path(argmap.getStr("destdir"))
        count = compress_sdss.extract(archive, destination)
        print(f"Restored {count} FITS frames to {destination}")


if __name__ == "__main__":
    SETUP.configure(globals())
    tool, argmap = SETUP.driver_and_argmap()
    raise SystemExit(tool.run_op(argmap))
