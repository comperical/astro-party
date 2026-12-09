# Repository Guidelines

## Project Structure

- `pysrc/` contains Python tools for downloading SDSS and MAST data, compressing SDSS FITS frames, and running M101 mosaic and cross-band experiments. `pysrc/AstroEntry.py` registers tools for the shared `opsutil` runner.
- `webapp/` contains the Astro Lab interface. `design/archive/web-reports/` contains retired HTML reports and their assets. `design/lossless-compression-design.md` records the format, experiments, and reproduction commands.
- `pydef/astro__requirements.in` lists Python dependencies. `sdss-images.txt` lists SDSS image sources. Keep raw FITS files and experimental archives outside Git under `/opt/rawdata/astro`.

## Setup and Development

Run commands from the repository root. Use the Astro environment at `/opt/rawdata/pyworld/astro/bin/python3` when available, or install dependencies in an activated virtual environment with `python3 -m pip install -r pydef/astro__requirements.in`.

- `python3 pysrc/sdss_statistics.py --help` shows options for the SDSS compression analysis. Pass `--source` to select the dataset and `--output` to write the JSON report.
- `python3 pysrc/astro_webapp.py --host akamon.local` serves Astro Lab at `http://akamon.local:8005/`. For local development omit `--host` and open `http://127.0.0.1:8005/`. Use `--raw-root` to point the app to a different data directory.
- Always run a single Astro Lab webapp on port `8005`, including for local development. Add new pages and logic as routes and endpoints in the same webapp. Link each new page or user-facing feature from the splash page.

## Coding Style

Use four spaces for Python indentation and `snake_case` for modules, functions, and variables. Follow the existing `PascalCase` naming for tool classes and use `pathlib.Path` for filesystem arguments. When regenerating reports, keep the JSON keys and relative asset paths consistent with their HTML consumers.

## Research and Modeling

- Do extensive statistical analysis before attempting a full modeling or encoding pass. Use the analysis to test assumptions, measure effects, and examine residuals on representative data. Run the final compression validation once the evidence gives high confidence in the model. Treat lossless compression as a backstop that tests whether the model captures structure after accounting for all the information needed to reconstruct the original data.
- Aim for substantial percentage savings across datasets of hundreds of megabytes or more. Extracted structures and models can be large when they pay for themselves across the dataset. Measure net savings against the baseline for the same files, including the full storage cost of shared models, per-object parameters, and any other information required for lossless decoding.
- Use the work to extract structure from the images and build models that explain the objects being observed. Pursue astronomical understanding where the data supports it, including typical stellar spectra and how observations vary with star size and type. Use compression to test whether that understanding yields measurable gains.
- Search the astrophysics literature for modeling ideas and compare published results with the data. Test published assumptions, investigate discrepancies, and follow unexpected structures even when they fall outside existing models.
- Update the relevant design files as the work progresses. Record hypotheses, datasets, methods, results, and how to reproduce the work. Document ideas that did not work, including the evidence and what was learned, under `design/archive/` or `pysrc/archive/`.
- Account for runtime and memory costs when choosing methods. Measure bottlenecks and use C or C++ when needed to speed up processing.

## Verification

The repository has no configured test runner or coverage threshold. For codec changes, encode a representative set of SDSS frames and call `compress_sdss.verify(archive, source_dir)` to confirm every decoded FITS frame matches the original byte for byte. Write trial output to a temporary location. For report changes, load the affected page and check that its JSON and image assets resolve.

## Commits and Pull Requests

The initial commit uses a short, descriptive subject (`Moving Astro to separate repo`). Keep subjects focused on the change. In pull requests, explain the purpose, list the commands and datasets used for verification, and link relevant issues when available. Include screenshots for visible report changes and before-and-after size figures for compression changes.
