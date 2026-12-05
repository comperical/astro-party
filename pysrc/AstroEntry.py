#!/opt/rawdata/pyworld/astro/bin/python3
"""Entry point for astro-party tools."""

import sys

sys.path.append("/opt/userdata/crm/src/python/opsutil")

import CodeSetup as SETUP


class RunServerTool:
    """./AstroEntry.py RunServerTool [host=127.0.0.1] [port=8000]"""

    @staticmethod
    def check_tailscale_serve(port):
        import json
        from pathlib import Path
        import shlex
        import shutil
        import subprocess

        cli = shutil.which("tailscale")
        mac_cli = Path("/Applications/Tailscale.app/Contents/MacOS/Tailscale")
        if cli is None and mac_cli.is_file():
            cli = str(mac_cli)

        target = f"http://127.0.0.1:{port}"
        config = {}
        try:
            result = subprocess.run(
                [cli or "tailscale", "serve", "status", "--json"],
                capture_output=True, text=True, check=True, timeout=5,
            )
            config = json.loads(result.stdout) or {}
        except subprocess.CalledProcessError as error:
            print(f"Tailscale Serve status failed ({error.stderr.strip() or error.returncode})",
                  file=sys.stderr)
        except (OSError, subprocess.TimeoutExpired, ValueError) as error:
            print(f"Could not check Tailscale Serve status ({error})", file=sys.stderr)

        configs = [config, *config.get("Foreground", {}).values()]
        used_ports = set()
        for serve_config in configs:
            used_ports.update(serve_config.get("TCP", {}))
            for address, site in serve_config.get("Web", {}).items():
                proxy = site.get("Handlers", {}).get("/", {}).get("Proxy")
                if proxy in (target, f"http://localhost:{port}"):
                    hostname, _, serve_port = address.rpartition(":")
                    listener = serve_config.get("TCP", {}).get(serve_port, {})
                    scheme = "https" if listener.get("HTTPS") else "http"
                    default_port = "443" if scheme == "https" else "80"
                    authority = hostname if serve_port == default_port else address
                    print(f"Tailscale URL: {scheme}://{authority}/", flush=True)
                    return True

        command = [cli or "tailscale", "serve", "--bg"]
        if "443" in used_ports:
            https_port = next(candidate for candidate in range(8443, 65536)
                              if str(candidate) not in used_ports)
            command.append(f"--https={https_port}")
        command.append(target)
        print(f"Set up Tailscale Serve for Flask, then rerun RunServerTool.\n"
              f"  {shlex.join(command)}", file=sys.stderr)
        return False

    def run_op(self, argmap):
        host = argmap.getStr("host", "127.0.0.1")
        port = argmap.getInt("port", 8000)
        if not 1 <= port <= 65535:
            print("RunServerTool requires a fixed port from 1 to 65535 for Tailscale Serve.",
                  file=sys.stderr)
            return 1
        if not self.check_tailscale_serve(port):
            return 1

        from pathlib import Path

        from flask import Flask, send_from_directory

        display = Path(__file__).resolve().parents[1] / "display"
        app = Flask(__name__, static_folder=None)

        @app.get("/", defaults={"asset": ""})
        @app.get("/<path:asset>")
        def report(asset):
            if not asset or asset.endswith("/"):
                asset += "index.html"
            return send_from_directory(display, asset)

        local_host = "akamon.local" if host == "0.0.0.0" else host
        if ":" in local_host:
            local_host = f"[{local_host}]"
        print(f"Local URL: http://{local_host}:{port}/", flush=True)
        app.run(host=host, port=port)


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


class SpatialCompressSdssTool:
    """./AstroEntry.py SpatialCompressSdssTool [srcdir=/opt/rawdata/astro] [baseline=PATH] [archive=PATH]"""

    def run_op(self, argmap):
        from pathlib import Path

        import compress_sdss

        source = Path(argmap.getStr("srcdir", "/opt/rawdata/astro"))
        baseline = Path(argmap.getStr("baseline", str(source / "sdss-range.zip")))
        archive = Path(argmap.getStr("archive", str(source / "sdss-spatial.zip")))
        count = compress_sdss.enhance(baseline, archive, spatial=True)
        compress_sdss.verify(archive, source)
        print(f"{count} spatial entries; {baseline.stat().st_size:,} → {archive.stat().st_size:,} bytes")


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
