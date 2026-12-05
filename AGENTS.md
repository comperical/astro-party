# Repository Guidelines

## Project Structure

- `pysrc/` contains Python tools for downloading SDSS and MAST data, compressing SDSS FITS frames, and running M101 mosaic and cross-band experiments. `pysrc/AstroEntry.py` registers tools for the shared `opsutil` runner.
- `display/` contains static HTML reports, generated JSON summaries, and M101 preview PNGs. `design/lossless-compression-design.md` records the format, experiments, and reproduction commands.
- `pydef/astro__requirements.in` lists Python dependencies. `sdss-images.txt` lists SDSS image sources. Keep raw FITS files and experimental archives outside Git under `/opt/rawdata/astro`.

## Setup and Development

Run commands from the repository root. Use the Astro environment at `/opt/rawdata/pyworld/astro/bin/python3` when available, or install dependencies in an activated virtual environment with `python3 -m pip install -r pydef/astro__requirements.in`.

- `python3 pysrc/sdss_statistics.py --help` shows options for the SDSS compression analysis. Pass `--source` to select the dataset and `--output` to write the JSON report.
- `python3 -m http.server 8000 --directory display` serves the reports locally. Open `http://localhost:8000/`.

## Coding Style

Use four spaces for Python indentation and `snake_case` for modules, functions, and variables. Follow the existing `PascalCase` naming for tool classes and use `pathlib.Path` for filesystem arguments. When regenerating reports, keep the JSON keys and relative asset paths consistent with their HTML consumers.

## Verification

The repository has no configured test runner or coverage threshold. For codec changes, encode a representative set of SDSS frames and call `compress_sdss.verify(archive, source_dir)` to confirm every decoded FITS frame matches the original byte for byte. Write trial output to a temporary location. For report changes, load the affected page and check that its JSON and image assets resolve.

## Commits and Pull Requests

The initial commit uses a short, descriptive subject (`Moving Astro to separate repo`). Keep subjects focused on the change. In pull requests, explain the purpose, list the commands and datasets used for verification, and link relevant issues when available. Include screenshots for visible report changes and before-and-after size figures for compression changes.
