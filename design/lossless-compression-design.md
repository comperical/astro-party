# Lossless compression of SDSS imaging

The goal of astro-party is to develop lossless data compression by extracting shared structure across related Sloan Digital Sky Survey (SDSS) images. The compressor should store common structure once and encode the differences needed to reconstruct every input FITS frame exactly.

The initial dataset contains 320 calibrated FITS frames from SDSS run 3712, camera column 6. It covers 64 neighboring fields with five filters per field (`u`, `g`, `r`, `i`, `z`). Images of the same field share sky structure across filters, while adjacent fields in the same filter overlap along the scan. These relationships provide two starting points for joint compression.

Use estimated code lengths for routine experiments and measure savings against compressing each frame independently. Count all shared data and metadata needed for reconstruction. For validation runs, compare each reconstructed FITS file byte-for-byte with its decompressed source, including headers and extensions.

## Code-length estimates and validation

A close code-length estimate is sufficient for most experiments. Report estimates as estimates and include the full cost of the reference frames, shared representation, model parameters, residuals, and any metadata or framing required to decode. Use an accounting method consistent with the intended coder and apply the same assumptions to the baseline.

Use actual encoding and byte-for-byte decoding as a backstop. Run those checks when validating a new representation or checking that a reported gain survives coder overhead and includes everything the decoder needs. Report measured archive sizes separately from estimates.

## Compression plan

1. **Fix the corpus and baselines.** Record input filenames, sizes, and hashes. The full archive must use fewer than 1,013,442,601 bytes, the total size of the original 320 downloaded `.fits.bz2` files. Also measure a baseline that encodes each decompressed FITS frame independently with the same entropy coder. This isolates the savings from sharing structure.
2. **Predict overlaps between neighboring fields.** In each filter, encode an initial frame independently. Use FITS coordinate information and decoded pixels from the previous frame to predict the overlap in the next field. Encode the exact residuals in the overlap and encode the remaining region independently. Include the alignment metadata and reference frame in the size measurement.
3. **Predict across filters.** For each field, encode a reference band and use it to predict the other four. Start with a simple per-band predictor. One reversible residual representation is the XOR of predicted and original pixel bit patterns, which preserves the original floating-point bits. Use `constriction` to range-code residual symbols.
4. **Count every byte required to decode.** Include reference frames, shared representations, model parameters or weights, probability tables, alignment data, residual streams, FITS metadata, and archive headers and indexes. Include the full size of any separately stored model. For validation runs, measure the actual byte length and verify reconstruction using only the archive, its counted companion files if any, and the decoder software.
5. **Evaluate on contiguous held-out fields.** Tune on one block and evaluate on another. Compare independent coding, overlap prediction, cross-filter prediction, and a combination of both. Report estimated costs for routine comparisons and measured sizes and reconstruction results for validation runs. Keep a shared component only when its savings exceed its full encoded cost.

## First milestone

Round-trip the five bands of one field. Report the byte counts for the reference frame, predictor, residuals, and metadata. Then test overlap prediction on a neighboring pair and scale the approach that reduces the total archive size.

## Overlap codec prototype

The archive orders frames by run, camera column, filter, and field. The first frame in each consecutive sequence serves as a reference. For each following frame, the codec XORs the first 128 rows with the last 128 rows of its predecessor using the exact 32-bit FITS pixel representations. The decoder applies the same XOR to recover those rows. Headers, extensions, padding, and pixels outside the overlap pass through unchanged before entropy coding.

Each ZIP entry stores the FITS filename, a mode byte, and either the original bzip2 stream or a bzip2 stream of the transformed frame. The encoder picks the residual only when its bzip2 stream is smaller. The archive size includes the reference frames, mode bytes, names, and ZIP directory. The shared pixel data comes from already decoded frames, so the decoder needs no separate model or alignment file.

On fields 181 and 182, the two-field archive was 30,634,064 bytes against 31,072,308 source bytes. All ten FITS files reconstructed byte-for-byte. Direct XOR against the `r` band in field 181 increased all four tested payload sizes, so this prototype uses same-filter overlap and bzip2.

## Full-corpus result

| Measurement | Bytes |
| --- | ---: |
| Original bzip2 files | 1,013,442,601 |
| Independent bzip2 streams with the same archive framing | 1,013,483,903 |
| Overlap archive, including all references and metadata | 984,473,720 |
| Savings against the original files | 28,968,881 (2.86%) |

The encoder selected overlap residuals for 315 frames and stored five independent references. All 320 frames were decoded and compared byte-for-byte against their decompressed FITS sources. The archive is `/opt/rawdata/astro/sdss-overlap.zip`.

Run from the repository root to encode and verify the archive, then extract to a new directory.

```bash
./astro-party/pysrc/AstroEntry.py CompressSdssTool
./astro-party/pysrc/AstroEntry.py ExtractSdssTool destdir=/opt/rawdata/astro/restored-fits
```

## Human-readable structure

Extracting structure has two goals. The codec should reuse shared information to reduce total archive size, and the project should make that information inspectable by humans. Keep visualizations and descriptions in [the display directory](archive/web-reports/). Open new or updated displays in the `astro` Playwright session as the work progresses.

Show extracted structures alongside their source data and explain what viewers are seeing. Identify the frame IDs, filters, alignment, and display transformations wherever they affect interpretation. Use images, diagrams, and concise measurements to distinguish shared structure from residuals. Count any representation required by the decoder in the archive size. The display can visualize that representation and can also include explanatory material that the decoder does not require.

The first display compares the shared rows of two adjacent SDSS frames and maps where the original pixel bits agree. [Explore the overlap](archive/web-reports/index.html).

## Second pass: local palettes

Nearby pixels often repeat exact 32-bit words. For example, in the non-overlap portion of the held-out field 184 in the `r` band, the median 64 × 32 tile has 164 distinct words. The [local palette explorer](archive/web-reports/local-palettes.html) shows how the dictionary size varies across the frame.

The encoder tiles the rows outside the inherited overlap. Each tile stores the original words in order of decreasing frequency. Pixel ranks below 255 fit in a byte, while rank 255 marks an escape to a separate stream of 16-bit ranks. Tiling dimensions were selected by band from the pilot fields 182 and 183 and checked on field 184 before the full run. Headers, extensions, padding, overlap residuals, tile dimensions, and dictionaries are all present in the archive. For each frame the encoder compares the complete candidate payload with the existing overlap entry and keeps the smaller entry.

Run the second pass from the repository root after creating the overlap archive.

```bash
./astro-party/pysrc/AstroEntry.py EnhanceSdssTool
./astro-party/pysrc/AstroEntry.py ExtractSdssTool archive=/opt/rawdata/astro/sdss-palette.zip destdir=/opt/rawdata/astro/restored-palette-fits
```

| Full-corpus result | Bytes |
| --- | ---: |
| Original bzip2 files | 1,013,442,601 |
| Overlap archive | 984,473,720 |
| Overlap and tiled palettes | 910,983,292 |
| Savings against the original files | 102,459,309 (10.11%) |
| Additional savings against overlap alone | 73,490,428 (7.46%) |

The measured archive includes all decoder-required data. The encoder selected the tiled palette for all 320 frames, and all 320 recovered FITS files matched their decompressed sources byte-for-byte.

## Third-pass pilot: shared value dictionary and range coding

The candidate stores one sorted dictionary of exact 32-bit pixel words per frame. Each tile refers into it using gaps between sorted dictionary indices. A compressed tile histogram supplies the probability model for range coding the pixel ranks. The estimate includes the frame dictionary, tile lists, all histograms, residual overlap rows, FITS headers and extensions, and stream framing. The same ZIP entry framing applies to the original and candidate payloads.

On six evaluation fields (190–192 and 200–202, 30 frames), the palette archive payloads totaled 86,259,163 bytes. The candidate estimated 77,126,235 bytes, a **10.59% additional reduction**. For field 190, all five bands were encoded and reconstructed byte-for-byte. Their measured payloads plus framing totaled 12,597,388 bytes, **11.46% smaller** than the palette baseline and 188 bytes above the estimate. These measurements describe the pilot sample.

### Full-corpus implementation

The archive stores range-coded entries in a fixed byte order. Each entry carries its tile dimensions, stream lengths, frame dictionary, tile index gaps, histograms, and FITS data outside the coded tiles. Neighboring overlap rows still use the existing reversible XOR transform. The codec is pinned to constriction 0.5.0 and keeps the palette entry whenever the complete range-coded candidate is larger.

Run from the repository root after creating the palette archive.

```bash
./astro-party/pysrc/AstroEntry.py RangeCompressSdssTool
./astro-party/pysrc/AstroEntry.py ExtractSdssTool archive=/opt/rawdata/astro/sdss-range.zip destdir=/opt/rawdata/astro/restored-range-fits
```

The [dictionary reuse display](archive/web-reports/local-palettes.html#dictionary-reuse) shows how exact pixel words are reused across tiles in one frame.

| Full-corpus result | Bytes |
| --- | ---: |
| Original bzip2 files | 1,013,442,601 |
| Overlap archive | 984,473,720 |
| Tiled palette archive | 910,983,292 |
| Range-coded archive | 810,122,813 |
| Additional savings against the palette archive | 100,860,479 (11.07%) |
| Total savings against the original files | 203,319,788 (20.06%) |

The range encoder was selected for all 320 frames. The measured archive includes every decoder-required stream and all ZIP framing. All 320 reconstructed FITS files matched their decompressed inputs byte-for-byte. The completed archive is `/opt/rawdata/astro/sdss-range.zip`. See the [full-corpus display](archive/web-reports/local-palettes.html#range-full-corpus) for measured savings by filter.

## Statistical screening for the next codec change

Use the verified range archive as the paired baseline. The screen uses 20 development frames from fields 154–155 and 177–178, and 40 held-out frames from fields 160–161, 169–170, 198–199, and 209–210. All five bands are represented in each field. Keep contiguous fields together when resampling. The block intervals are descriptive estimates from four held-out blocks.

The main screen compares 25 configurations, including 12 tile geometries, probability-table quantization, spatial parity classes, exact dictionary reuse and packing, side-stream compressors, and alternate overlap representations. A second benchmark trains five decoder-available context models and charges their model tables and thresholds. It tests left and above pixels, their mean, and flux and gradient in the earlier g-band frame. The screening reports signed costs as well as a per-frame fallback policy. Code-length estimates are calibrated against the same baseline formula applied to each existing archive entry. That formula came within 1,528 bytes of the 100,086,730-byte held-out baseline in aggregate.

| Leading screening candidates | Estimated held-out savings |
| --- | ---: |
| Square-root histogram | 3.01% |
| Log histogram | 1.03% |
| Tile geometry selected by band | 0.60% |
| Previous frame dictionary | 0.31% |
| Separate dictionary streams | 0.21% |
| Best neighbor model | 0.05% |

The square-root model improved all 40 held-out entries. The descriptive block-resampling interval was 2.94% to 3.09%. Neither cross-filter context model recovered its cost. The tested parity models increased estimated sizes once their extra tables were charged.

A refinement compared six histogram transforms on the development fields. The winner stores one byte per symbol, using a rounded half-square-root of its count, clipped to at least one. The decoder rebuilds positive probability weights by squaring the stored values. This approximates the probabilities while preserving the exact symbols.

The selected transform was encoded and decoded on two further blocks, 162–163 and 203–204. It saved bytes on all 20 frames and reconstructed all 20 FITS files byte-for-byte. Fully accounted frame payloads fell from **51,059,394 to 49,215,397 bytes**, a **3.61% measured reduction**. Actual bytes exceeded the estimate by 780. The production range archive remains the baseline for this experiment.

The next codec change is to add the validated coarse square-root histogram mode and compare it with the existing exact histogram mode on the complete corpus. [View the compression lab](archive/web-reports/compression-lab.html).

```bash
/opt/rawdata/pyworld/astro/bin/python3 astro-party/pysrc/sdss_statistics.py --output astro-party/design/archive/web-reports/compression-statistics.json
/opt/rawdata/pyworld/astro/bin/python3 astro-party/pysrc/sdss_context_statistics.py --output astro-party/design/archive/web-reports/context-statistics.json
/opt/rawdata/pyworld/astro/bin/python3 astro-party/pysrc/sdss_quantized_trial.py --output astro-party/design/archive/web-reports/quantized-histogram-confirmation.json
```

## Astronomical structure experiment: M101

The project's scientific goal is to extract inspectable astronomical structure and use net code-length savings as one test of its predictive value. M101 is the first target because its face-on disk and spiral arms span several SDSS fields. We downloaded 198 calibrated g, r, and i exposures from the MAST SDSS archive, using the SkyServer field index. The 669,573,591 bytes of source frames are in `/opt/rawdata/astro/m101`.

The north-up, east-left target mosaic covers 57′ × 57′. It uses nearest native pixel samples on a 3″ tangent-plane grid and prioritizes samples farther from their frame edges. All three bands cover the complete target mosaic. The exact coding comparison uses equal 31.2′ crops centered on M101 and a west control approximately 46′ away. Both crops have full three-band coverage. The source observations remain available separately. The losslessness test applies to the derived mosaic FITS files.

The models fit a smooth radial median profile, then add a tapered two-arm logarithmic component with a common pitch across bands. A 90° rotation of the arm component provides a geometric comparison. The model reweights the existing per-tile rank distribution using quartiles of predicted brightness and a small learned table. All model parameters, learned probabilities, dictionaries, residual streams, and framing are charged.

| Three-band region | Baseline bytes | Extra bytes, disk | Extra bytes, disk and arms | Extra bytes, rotated arms |
| --- | ---: | ---: | ---: | ---: |
| M101 | 1,594,312 | +3 | +26 | +80 |
| West control | 1,565,836 | +472 | +514 | +536 |

All 24 baseline and object-model payloads decoded byte-for-byte. The fitted arms beat the rotated template on M101 by 54 bytes, but the baseline still wins. The pitch search selected its −35° boundary on M101, so the selected pitch should not be interpreted as a physical measurement. The result gives no net compression validation for this particular disk-plus-spiral representation. The [M101 display](archive/web-reports/m101/) shows the calibrated mosaic, fitted components, residuals, and full accounting.

```bash
./astro-party/pysrc/AstroEntry.py DownloadM101Tool
./astro-party/pysrc/AstroEntry.py M101StructureTool
```

### Compression validation of shared light across filters

A second M101 experiment uses the already-decoded g-band mosaic as an empirical model of the same sky in r and i. Seven reference representations were screened, spanning raw flux, four box-filter scales, a detail map, and a two-scale mixture. Each was tested with and without brightness-adaptive tables. Alternating spatial blocks were used for model selection and for held-out estimates.

The selected M101 predictor uses 70% of the 9″ average and 30% of the 45″ average. Within each tile, the predicted g-band brightness quartile reweights the baseline probability of each exact r- or i-band pixel rank. The model uses separate probability tables for sky, intermediate, and bright tiles. The decoder recovers the predictor from the stored g-band pixels. The archive counts that reference, both learned tables, both residual rank streams, and all headers.

| Three-band archive | Independent bytes | Aligned bytes | Savings | Shifted savings | Rotated savings |
| --- | ---: | ---: | ---: | ---: | ---: |
| M101 | 1,594,324 | 1,589,326 | 4,998 | −6,342 | −3,042 |
| West control | 1,565,848 | 1,565,668 | 180 | −392 | −344 |

The aligned predictor reduces the full M101 payload by 0.31% and saves an estimated 1,719 net bytes on held-out M101 blocks. Both triplets reconstruct their six comparison FITS files byte-for-byte. On held-out M101 blocks, 1,099 of 2,173 gross estimated saved bytes are outside the central 3′, with most of those between 3′ and 8′. The alignment controls and spatial concentration support shared astronomical brightness structure. This test does not isolate specific spiral arms, separate diffuse light from point sources, or establish a new astronomical discovery.

The standalone payloads are `/opt/rawdata/astro/m101/mosaics/{m101,control}-crossband.bin`. Use `decode_triplet` in `m101_crossband.py` to recover the g, r, and i FITS byte streams. The [shared-light display](archive/web-reports/m101/crossband.html) includes the fitted reference, brightness classes, held-out savings map, and control comparison.

```bash
/opt/rawdata/pyworld/astro/bin/python3 astro-party/pysrc/m101_crossband.py --display astro-party/design/archive/web-reports/m101 --archive-dir /opt/rawdata/astro/m101/mosaics
```

### Coarse-to-fine spatial range coding

The spatial pass starts with each tile's pixels on a four-pixel grid. At spacings of two and one, it decodes the diagonal centers, then the axial sites. The decoder averages the available neighbors from prior passes and maps that brightness to a bin using the tile's stored histogram. Each of the four refinement passes has a 16 × 16 table of quantized log₂ probability multipliers. An exact rank's weight is its tile count multiplied by the factor for its brightness bin and its neighbors' context. Normalizing those weights yields the categorical distribution for the range coder.

Mode `T` uses the spatial model without frame overlap and mode `U` applies it after overlap prediction. Each entry stores the 1,024 signed table bytes before the usual range payload. The enhancement compares complete entries and retains the old entry whenever the new one is no smaller. Verification decodes the archive and compares every FITS byte with the source.

Given an existing range archive, run the spatial pass and verify with `./pysrc/AstroEntry.py SpatialCompressSdssTool srcdir=/opt/rawdata/astro/m101 baseline=/path/to/range.zip archive=/path/to/spatial.zip`.

On all 198 M101 source frames, spatial coding reduced the range archive from 537,787,158 to 537,166,442 bytes, saving 620,716 bytes after all model tables and ZIP framing. Total savings against the downloaded bzip2 files were 132,407,149 bytes (19.77%). All 198 entries selected a spatial mode. The [M101 results page](archive/web-reports/m101/results.html) includes the full size comparison and a sample from the conditional model.

The [M101 sampling and stellar modeling design](m101-stellar-modeling.md) records the sampling diagnostics, eight profile models, and held-out results for ten isolated stars.

## Detector calibration experiment on the M51 batch

The detector model uses the original FITS calibration extensions to
represent the published raster as range-coded integer counts with exact
word corrections. See the [statistical screen, archive format, and
validation results](sdss-detector-compression.md).
