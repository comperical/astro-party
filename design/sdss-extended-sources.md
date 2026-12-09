# Extended sources in the SDSS synthetic exposure

The SDSS imaging catalog supplies measured centers, model shapes and
multiband fluxes for extended sources in the M51 and M101 frames.
These are morphological classifications. Each can include a galaxy,
a blend, or another detection that deviates from a point-spread function.
[SDSS morphological classification](https://www.sdss4.org/dr17/algorithms/classify)

Retrieve `PhotoObjAll` for the run, camera-column and field IDs in each
local manifest. The catalog layer uses extended detections with
(10 < r_{cModel} < 21), clean or secondary leaf detections, and
bright fallback deblends. Repeated detections within one arcsecond
are grouped with primary and leaf detections preferred. The renderer
uses the matching run and field when available. Cross-run validation
uses another run's catalog measurements.

The model shares the SDSS r-band exponential and de Vaucouleurs geometry
across filters and takes total flux from each filter's cModel magnitude.
The two profiles are weighted by their r-band fluxes and fracDeV.
The position angle is east of north and is projected onto the detector
through the native TAN WCS. Each detector pixel integrates a 3-by-3
subgrid with a Gaussian seeing approximation derived from the point-source
FWHM. The finite postage stamp has at most 109 pixels on each side.
[SDSS model magnitudes and geometric parameters](https://www.sdss4.org/dr17/algorithms/magnitudes/)

An extended profile replaces any projected Gaia point source within
three detector pixels of its center. Catalog profiles are suppressed
inside the configured main galaxy radii to avoid duplicating light from
galaxy nuclei and arm deblends. The Gaia and SDSS layers can be toggled
independently. Exported synthetic FITS headers count both source types.
The lossless detector codec uses its existing histogram model.

## Results

For the five underpredicted peaks previously identified in
`frame-r-003705-1-0087.fits.bz2`, the extended layer rendered all five
locations. The table measures local maxima after smoothing each frame by
a 1.2-pixel Gaussian, in nanomaggies per native pixel. Model columns are
deterministic expectations before detector noise.

| Detector center | Observed | Galaxy scene + Gaia | With SDSS extended sources |
| --- | ---: | ---: | ---: |
| (1681, 821) | 2.20 | 0.33 | 2.57 |
| (1424, 1330) | 1.59 | 0.27 | 1.86 |
| (1095, 1180) | 1.28 | 0.00 | 1.55 |
| (1353, 1395) | 1.18 | 0.00 | 1.42 |
| (877, 417) | 1.03 | 0.00 | 1.28 |

On four selected r-band frames per target, score the absolute pixel error
within five pixels of each source after subtracting a local annular
median at radii 9–17 pixels. The screened comparison requires smoothed
peaks above 0.12 nanomaggies per pixel and at least 13 pixels from the
frame edge. The M101 fields were 3705/1/87, 3705/1/90, 3712/3/187 and
3712/3/190. The M51 fields were 3699/6/100, 3716/6/117, 3650/1/87 and
2964/1/395.

| Source of catalog photometry | M101 | M51 |
| --- | ---: | ---: |
| Same frame when available | 84% median error reduction on 264 stamps | 78% on 160 |
| Other run only | 83% median error reduction on 17 stamps | 80% on 38 |

The first row largely tests reconstruction from SDSS measurements on the
same image. The second checks transfer to repeat exposures and has a
smaller sample. The simple seeing approximation overpredicts the five
example peak intensities by about 17–24%. Faint or unclassified objects
and small structures inside the primary galaxy models remain open.

## Reproduce the catalogs

```sh
mkdir -p /opt/rawdata/astro/extended-sources
for target in m51 m101; do
  python3 pysrc/sdss_extended_sources.py \
    --source "/opt/rawdata/astro/$target" \
    --output "/opt/rawdata/astro/extended-sources/$target-sdss.json"
done
```
