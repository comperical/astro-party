# FITS templates and count alphabet codelength

The [detector noise context study](sdss-detector-noise-contexts.md)
considers how to reduce the count bodies in this archive further.

The baseline is the byte-for-byte verified 1,043-frame
[SDSS observation archive](sdss-observation-archive.md). Its range-coded
count bodies occupy 1,625,801,405 of 1,689,260,479 bytes. The study
separates the cost of count values, their coding probabilities, and the
calibration needed to reconstruct the published frame.

Photon and electronic noise dominate the codelength of faint CCD
regions. SDSS includes original sky and calibration extensions, so a
codec can remove structure from their representation losslessly and
test whether the remaining detector samples contain useful dependence.
[SDSS imaging data](https://www.sdss4.org/dr17/imaging/images/)
[Pence, Seaman, and White (2009)](https://arxiv.org/abs/0903.2140)

## Matched measurements

The metadata and alphabet tests use the same development and holdout
pairs as the observation archive study. The 124 holdout frames include
20 reference, 80 M51, and 24 M101 exposures. The metadata screen
compares exact transformed lengths. The alphabet screen includes the
existing, identical range streams and measures the alternative cost to
store their probability tables.

| Dataset | Held-out metadata baseline | Best template candidate | Held-out count and overlap baseline | Best alphabet candidate |
| --- | ---: | ---: | ---: | ---: |
| Run 3712 reference | 415,300 B | 324,180 B | 31,154,908 B | 31,109,319 B |
| M51 and NGC 5195 | 1,652,384 B | 1,292,080 B | 127,302,431 B | 127,135,025 B |
| M101 | 524,100 B | 430,126 B | 39,329,236 B | 39,242,919 B |

**FITS templates.** The strips between the calibration arrays contain
repeating FITS cards, structural records, and padding. Along each
decoding chain, XOR the remaining transformed byte at each position
with its counterpart in the original preceding FITS metadata. This
maps identical bytes to zero. The transform is eligible when the array
layouts and metadata lengths match. It shares the existing preceding
field dependency. The new metadata tag carries the same descriptor and
LZMA stream. The old independently predicted metadata, the older
referenced metadata, and LZMA level 6 without the template are also
eligible. The byte comparison includes their complete stored framing.

**Count alphabets.** The ordered integer symbols and their empirical
frequencies were previously stored as pairs of 32-bit words, usually
compressed with Deflate. The new table retains the alphabet size and
first signed symbol and codes nonnegative gaps `s[i] − s[i−1] − 1`
and `frequency[i] − 1` as separate sequences of variable-length
integers. Deflate sees long stretches of zeros for dense symbols and
rare frequencies. The range-coded pixel stream is copied byte for byte.
The decoder recovers the same symbols and frequencies before decoding
the range stream. Count bodies, column partitions, and overlap tables
are each priced using their actual representation.

The large-residual test isolated the count values outside a central
interval and measured whether decoded neighbors predicted their
magnitudes. The independent tail above 24 counts improved the holdout
estimate by 19,627 bytes across 59 frames. Nearest-tail prediction had
smaller gains after the extra tables were included. The final repack
saves more by applying the alphabet transform directly to the original
symbol stream.

## Full archive validation

| Dataset | Previous bytes | Repacked bytes | Saved |
| --- | ---: | ---: | ---: |
| Run 3712 reference | 506,268,660 | 504,108,169 | 2,160,491 |
| M51 and NGC 5195 | 855,023,002 | 851,591,597 | 3,431,405 |
| M101 | 327,968,861 | 326,519,743 | 1,449,118 |
| Combined | 1,689,260,479 | 1,682,219,465 | 7,041,014 |

The net reduction is 4,524,140 bytes in FITS metadata, 2,438,482 in
count bodies, and 78,392 in overlap tables. All 1,043 decompressed FITS
files match the source byte for byte. Four separate decoder jobs
verified the combined ZIP in 200 seconds. The verifier checks the
entire ZIP inventory before distributing independent decoder chains.
Each job reads the actual combined archive and still resolves every
preceding-field dependency in order.

The packing audit independently compared all 2,467 range streams,
expanded alphabets, and stored frequencies with the preceding archive.
They match byte for byte. The FITS header template is used in 964
entries. The final archive is 50.11% smaller than the downloaded bzip2
collection.

## Reproduce

```sh
raw=/opt/rawdata/astro
export OPENBLAS_NUM_THREADS=1
for target in reference m51 m101; do
  python3 pysrc/sdss_archive_refine.py --repack \
    --baseline "$raw/archive-study/$target-refined.zip" \
    --archive "$raw/residual-study/$target-repacked.zip"
done
python3 pysrc/sdss_archive_collection.py --repacked assemble
python3 pysrc/sdss_archive_collection.py --repacked --workers 4 verify
```

The raw study directory `residual-study/` holds the study scripts,
JSON results, and archive validation manifest. The explorer reads the
latest report after the complete verifier writes its verified frame
count and archive digest.
