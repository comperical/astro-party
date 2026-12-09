# Compressing SDSS by reversing the detector calibration

The [subsequent codelength study](sdss-codelength-study.md) adds
lossless metadata predictors, detector patches and a small causal network
to this codec.

## Hypothesis and statistical screen

The M51 and NGC 5195 batch contains 525 already bzip2-compressed FITS
frames across four SDSS runs. Object morphology improves prediction on
the bright galaxies, but those regions occupy little of the batch.
[The earlier M51 scene experiment](m51-scene-model.md) measured a
0.056% archive gain above spatial coding on five frames. A batch-wide
model needs to explain the values in the sky-dominated fields as well.

The published FITS primary images store sky-subtracted, calibrated flux
in nanomaggies per pixel. The calibration vector and coarse sky grid
are in the original FITS extensions. SDSS also documents that the
archive applied a bounded precision reduction before bzip2.
[SDSS DR17 corrected frame documentation](https://www.sdss4.org/dr17/imaging/images/#Corrected_Frames)

Estimates were measured before compressing candidate FITS files.
The development and held-out sets each use eight disjoint pairs of
consecutive fields, two per run, and all five bands. The selector orders
non-overlapping field pairs by camera column and field within each run
and interleaves the two splits at four evenly spaced pair indices.
Each split contains 80 files and about 258 MB of downloaded data.

On the development sample we compared alternative sky interpolation and
quantization rules. The observed words have nine fraction bits.
Bilinear interpolation and round-to-nearest on the magnitude consistently
reconstructed sampled words. On M51's field 100, nearest-grid interpolation
predicted only 82–92% of exact words, depending on band. Cubic interpolation
predicted 99.3–99.8%, but bilinear matched every sampled word in this
initial five-frame probe. Full-image comparisons then measured potential
exceptions. The principal representation is:

```text
sky = bilinear(ALLSKY, XINTERP, YINTERP)
counts = round_even(flux / calibration + sky)
predicted = round_float_fraction_bits((counts - sky) * calibration, 9)
```

The predictor is a model of the released raster. Integer preimages can
be ambiguous after SDSS quantization, particularly for bright pixels.
The implied counts need only predict the published word. An exception
stream stores the authoritative word wherever they do not.

The estimated byte count includes separate histogram entropies for the
body and overlap residual, eight bytes per transmitted histogram symbol,
compressed unchanged FITS metadata and exceptions, and 256 bytes of
framing allowance per file. The holdout has no codec training dependency.
Each stored histogram is charged to that frame. This screen estimates
the entropy stream without writing a candidate archive.

| Split | Frames | Downloaded bytes | Estimated bytes | Savings |
| --- | ---: | ---: | ---: | ---: |
| Development | 80 | 257,796,247 | 144,058,589 | 44.1% |
| Held out | 80 | 258,445,703 | 143,927,826 | 44.3% |

| Held-out band | Median count entropy (bits/pixel) | Identical overlap counts | Estimated savings |
| --- | ---: | ---: | ---: |
| u | 4.23 | 65.27% | 46.0% |
| g | 4.11 | 65.15% | 43.0% |
| r | 4.46 | 65.36% | 42.1% |
| i | 4.89 | 66.59% | 45.4% |
| z | 4.53 | 65.06% | 44.8% |

There were four predictor exceptions across 243,957,760 pixels in
development and five across the same number of pixels in holdout.
The codec retains all exact corrections. In the bright (r) image
containing M51's nucleus the estimated count entropy is 6.39 bits/pixel,
so savings vary across individual frames.

## Archive format

The [detector codec](../pysrc/sdss_detector_codec.py) stores a ZIP with
one entry per FITS frame. It uses the same filename and dispatch rules as
the existing SDSS archive. Mode `D` encodes independent detector counts.
Mode `E` depends on the immediately prior field in the same run,
camera column, and band. It codes the top 128 rows as integer differences
against the prior field's last 128 counts and uses a separate histogram
for the rest. A gap or a raw entry resets the count reference.

Both modes transmit the original FITS bytes outside the primary image,
including the calibration extensions and all padding. Exceptions store
position gaps and exact 32-bit words, including any special IEEE encodings.
A version byte and four lengths frame the metadata, exceptions, count
plane and optional overlap plane. Each count plane stores a sorted sparse
histogram followed by range-coded ranks. A constant plane only requires
one histogram entry. The encoder retains the original bzip2 stream
whenever the detector payload is no smaller or the calibration is
unsuitable for the model. The shared archive validator compares the
entire decompressed FITS stream with the downloaded original.

Vectorized NumPy handles sky interpolation with double-precision weights,
then applies the float32 calibration in separate operations. The
implementation uses native NumPy, zlib, and the repository's compiled
`constriction` coder. Worker batches bound the number of frames in memory.
The numerical model is versioned with the integer and IEEE word layout.

## Reproduce

Run from the repository root in the Astro Python with the dependencies
listed in `pydef/astro__requirements.in`.

```sh
mkdir -p /opt/rawdata/astro/m51-detector
python3 pysrc/sdss_detector_statistics.py \
  --source /opt/rawdata/astro/m51 \
  --output /opt/rawdata/astro/m51-detector/statistics.json

python3 pysrc/sdss_detector_codec.py pack \
  --source /opt/rawdata/astro/m51 \
  --archive /opt/rawdata/astro/m51-detector/m51-detector.zip

python3 pysrc/sdss_detector_codec.py verify \
  --source /opt/rawdata/astro/m51 \
  --archive /opt/rawdata/astro/m51-detector/m51-detector.zip
```

## Full-batch result

The complete 525-frame archive occupies **929,159,831 bytes**. The
downloaded bzip2 files total **1,688,608,496 bytes**, so the reduction is
**759,448,665 bytes (44.97%)**. There are 50 independent entries and 475
overlap entries. All 525 decompressed FITS files, including their original
headers and extensions, passed byte-for-byte validation. Packing took
51 seconds with four workers and sequential verification took 205
seconds on the local machine. The source-size comparison is against the
downloaded compressed files, with ZIP framing and overhead included in
the new size.

| Band | Downloaded bytes | New entry payload bytes | Reduction |
| --- | ---: | ---: | ---: |
| u | 326,983,146 | 175,286,863 | 46.39% |
| g | 311,706,681 | 177,652,667 | 43.01% |
| r | 326,494,176 | 185,503,057 | 43.18% |
| i | 374,670,216 | 200,804,921 | 46.40% |
| z | 348,754,277 | 189,845,101 | 45.56% |

Primary count streams plus their histograms account for 839.0 MB.
Overlap streams account for 20.4 MB and unchanged FITS remainder
streams for 69.7 MB. There were 50 corrected primary words across
1,600,972,800 pixels. All of the compressed exception streams together
use 4,575 bytes, including empty streams. The (g) and (r) frames
containing M51's core saved 17.64% and 19.28% individually. In their
respective bands the batch reductions are over 43%.

### Matched codec comparison

The comparison uses one held-out consecutive field pair per run in
all five bands, for 40 files. The selected run, camera-column and field
tuples are `(2964, 1, 399–400)`, `(3650, 1, 87–88)`,
`(3699, 5, 99–100)`, and `(3716, 5, 113–114)`.
The existing codec pass tries bzip2 and overlap, palettes, range
coding, then spatial coding with the optional stellar model. Each pass
keeps the prior payload if it is smaller.

| Storage method | Total bytes for the 40 files |
| --- | ---: |
| Downloaded bzip2 files | 129,695,476 |
| Existing overlap archive | 127,673,156 |
| Existing local palette archive | 117,493,855 |
| Existing range archive | 104,705,341 |
| Existing spatial/stellar archive | 104,637,729 |
| Detector archive | 73,135,568 |

The detector archive is **30.11% smaller** than the strongest existing
archive on the same held-out files. The total includes every histogram,
calibration extension, exact correction, and ZIP framing byte.

With those files symlinked in a temporary directory, the comparison can
be reproduced through the existing archive functions. Let `trial_source`
and `trial_output` be the temporary input and output directories.

```python
from pathlib import Path
from compress_sdss import encode, enhance, verify
from sdss_detector_codec import pack

source, output = Path(trial_source), Path(trial_output)
overlap, palette, ranges, stellar, detector = (
    output / f"{label}.zip"
    for label in ("overlap", "palette", "range", "spatial-stellar", "detector")
)
encode(source, overlap)
enhance(overlap, palette)
enhance(palette, ranges, range_coding=True)
enhance(ranges, stellar, spatial=True, stellar=True)
pack(source, detector)
verify(stellar, source)
verify(detector, source)
```
