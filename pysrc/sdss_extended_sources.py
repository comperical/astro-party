"""Retrieve SDSS extended detections and render seeing-convolved profiles."""

import argparse
import csv
import io
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

from m101_mosaic import frame_wcs, header_values
from sdss_star_map import project

BANDS = "ugriz"
ARCHIVE = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch"
ANGULAR = 180 * 3600 / np.pi
FWHM_TO_SIGMA = 2.354820045
COLUMNS = (
    "objID", "ra", "dec", "run", "camcol", "field", "mode", "clean", "nChild",
    "expRad_r", "expAB_r", "expPhi_r", "devRad_r", "devAB_r", "devPhi_r",
    "fracDeV_r", "expMag_r", "devMag_r", *(f"cModelMag_{band}" for band in BANDS),
)


def download(source):
    manifest = json.loads((source / "fields.json").read_text())
    fields = manifest["fields"] if isinstance(manifest, dict) else manifest
    by_run = {}
    for row in fields:
        by_run.setdefault(row["run"], {}).setdefault(row["camcol"], set()).add(row["field"])
    for run, cameras in sorted(by_run.items()):
        terms = ["(camcol = %d AND field IN (%s))" %
                 (camera, ",".join(map(str, sorted(numbers)))) for camera, numbers in sorted(cameras.items())]
        sql = (f"SELECT {','.join(COLUMNS)} FROM PhotoObjAll WHERE run={int(run)} "
               f"AND ({' OR '.join(terms)}) AND type=3 AND cModelMag_r BETWEEN 10 AND 21 "
               "AND (nChild=0 AND (clean=1 OR mode=2) OR mode=3 AND cModelMag_r<19)")
        with urlopen(f"{ARCHIVE}?{urlencode({'cmd': sql, 'format': 'csv'})}", timeout=30) as response:
            lines = response.read().decode("utf-8-sig").splitlines()
        rows = csv.DictReader(line for line in lines if not line.startswith("#"))
        if rows.fieldnames is None or set(COLUMNS) != set(rows.fieldnames):
            raise ValueError(f"Missing SDSS photometry columns for run {run}")
        yield from rows


def angular_separations(ra, dec, other_ra, other_dec):
    east = (ra - other_ra) * np.cos(np.radians(other_dec))
    return np.hypot(east, dec - other_dec) * 3600


def group_detections(rows):
    """Group repeated catalog detections within one arcsecond on the sky."""
    if not rows:
        return []
    ra, dec = np.array([[float(row["ra"]), float(row["dec"])] for row in rows]).T
    positions = np.column_stack((ra * np.cos(np.radians(np.median(dec))), dec)) * 3600
    tree = cKDTree(positions)
    remaining = np.ones(len(rows), dtype=bool)
    groups = []
    # Primary photometry anchors groups first, then brighter detections.
    order = sorted(range(len(rows)), key=lambda i: (
        int(rows[i]["mode"]) != 1, int(rows[i]["nChild"]) != 0, float(rows[i]["cModelMag_r"]),
    ))
    for index in order:
        if remaining[index]:
            members = [i for i in tree.query_ball_point(positions[index], 1.) if remaining[i]]
            remaining[members] = False
            groups.append([rows[index]] + [rows[i] for i in members if i != index])
    return groups


def select_sources(model, data, *, independent=False):
    header = header_values(data)
    run = int(header["RUN"])
    camera = int(header["CAMCOL"])
    field = int(header["FRAME"])
    sources = []
    for group in model["groups"]:
        eligible = [item for item in group if not independent or int(item["run"]) != run]
        if eligible:
            sources.append(min(eligible, key=lambda item: (
                int(item["run"]) != run, int(item["camcol"]) != camera,
                abs(int(item["field"]) - field), int(item["nChild"]) != 0, int(item["clean"]) != 1,
            )))
    return sources


def ellipse_profile(east, north, radius, axis_ratio, angle, index):
    sin, cos = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    major = east * sin + north * cos
    minor = east * cos - north * sin
    distance = np.hypot(major, minor / np.clip(axis_ratio, .08, 1.)) / max(radius, .02)
    coefficient = 1.67835 if index == 1 else 7.66925
    profile = np.exp(-coefficient * distance ** (1 / index))
    profile[distance > (8 if index == 4 else 6)] = 0
    return profile / max(profile.sum(), np.finfo(float).tiny)


def source_stamp(row, px, py, cd, seeing, band):
    magnitude = float(row[f"cModelMag_{band}"])
    if not 9 < magnitude < 26:
        return None
    flux = 10 ** ((22.5 - magnitude) / 2.5)
    exp_radius, dev_radius = (max(.02, float(row[key])) for key in ("expRad_r", "devRad_r"))
    frac_dev = np.clip(float(row["fracDeV_r"]), 0, 1)
    fraction = np.array([1 - frac_dev, frac_dev])
    magnitudes = np.array([float(row["expMag_r"]), float(row["devMag_r"])])
    usable = (magnitudes > 9) & (magnitudes < 26)
    weights = np.where(usable, fraction * 10 ** ((22.5 - magnitudes.clip(9, 26)) / 2.5), 0.)
    weights = weights / weights.sum() if weights.sum() else fraction
    scale = np.sqrt(abs(np.linalg.det(cd)))
    radius = max(7, min(54, int(np.ceil(max(6 * exp_radius, 8 * dev_radius) / scale + 3 * seeing))))
    x, y = np.rint([px, py]).astype(int)
    oversample = 3
    step = (np.arange((2 * radius + 1) * oversample) + .5) / oversample - radius - .5
    yy, xx = np.meshgrid(step + y - py, step + x - px, indexing="ij")
    east = cd[0, 0] * xx + cd[0, 1] * yy
    north = cd[1, 0] * xx + cd[1, 1] * yy
    profile = np.zeros_like(east)
    for weight, key, size, index in zip(weights, ("exp", "dev"), (exp_radius, dev_radius), (1, 4)):
        if weight > 0:
            profile += weight * ellipse_profile(east, north, size, float(row[f"{key}AB_r"]),
                                                float(row[f"{key}Phi_r"]), index)
    profile = gaussian_filter(profile, seeing * oversample / FWHM_TO_SIGMA, mode="constant")
    pixels = profile.reshape(2 * radius + 1, oversample, 2 * radius + 1, oversample).sum(axis=(1, 3))
    return x - radius, y - radius, pixels * (flux / pixels.sum()) if pixels.sum() else pixels


def add_extended_sources(scene, data, band, model, galaxy_model, seeing, *, independent=False):
    rows = select_sources(model, data, independent=independent)
    if not rows:
        return np.empty((0, 2)), []
    coordinates = np.array([[float(row["ra"]), float(row["dec"]), 0., 0.] for row in rows])
    outside = np.ones(len(rows), dtype=bool)
    # Avoid re-adding catalog deblends already represented by the nearby galaxy scene.
    for component in galaxy_model["components"]:
        if component["kind"] != "galaxy":
            continue
        ra, dec = galaxy_model["center_deg"]
        east, north = component["center_arcsec"]
        ra += east / (3600 * np.cos(np.radians(dec)))
        dec += north / 3600
        radius = component["radial_knots_arcsec"][-1]
        outside &= angular_separations(*coordinates[:, :2].T, ra, dec) > radius
    positions = project(data, coordinates, propagate=False)
    _, _, cd = frame_wcs(data)
    cd *= ANGULAR
    height, width = scene.shape
    on_detector = ((positions[:, 0] >= -12) & (positions[:, 0] < width + 12)
                   & (positions[:, 1] >= -12) & (positions[:, 1] < height + 12))
    rendered, identifiers = [], []
    for index in np.flatnonzero(outside & on_detector):
        px, py = positions[index]
        result = source_stamp(rows[index], px, py, cd, seeing, band)
        if result is None:
            continue
        x, y, pixels = result
        x0, y0 = max(0, x), max(0, y)
        x1, y1 = min(width, x + pixels.shape[1]), min(height, y + pixels.shape[0])
        if x0 < x1 and y0 < y1:
            scene[y0:y1, x0:x1] += pixels[y0-y:y1-y, x0-x:x1-x]
            rendered.append((px, py))
            identifiers.append(rows[index]["objID"])
    return np.asarray(rendered).reshape(-1, 2), identifiers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = list(download(args.source))
    groups = group_detections(rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"groups": groups}, separators=(",", ":")) + "\n")
    print(f"{len(rows):,} catalog detections grouped into {len(groups):,} sources")


if __name__ == "__main__":
    main()
