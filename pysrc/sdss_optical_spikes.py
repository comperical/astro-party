"""Detector projection and radial profiles for SDSS four-ray diffraction."""

import numpy as np

from m101_mosaic import frame_wcs, header_values

APACHE_POINT_LATITUDE = np.radians(32.78)
RADII = np.array([10., 15., 22., 32., 45.])
LIMIT = 52
MAX_G = 12.8
AXIS_WIDTH = 1.2


def detector_axis(data):
    """Project a pupil axis 45 degrees from the local zenith onto the detector."""
    cards = header_values(data)
    az, alt, dec = np.radians([float(cards[name]) for name in ("AZ", "ALT", "CRVAL2")])
    latitude = APACHE_POINT_LATITUDE
    zenith_pa = np.arctan2(-np.cos(latitude) * np.cos(alt) * np.sin(az),
                           np.sin(latitude) - np.sin(dec) * np.sin(alt))
    pa = zenith_pa + np.pi / 4
    _, _, cd = frame_wcs(data)
    x, y = np.linalg.solve(cd, [np.sin(pa), np.cos(pa)])
    return (np.arctan2(y, x) + np.pi / 4) % (np.pi / 2) - np.pi / 4


def beam(radius, angle, axis, width=AXIS_WIDTH):
    nearest = (angle - axis + np.pi / 4) % (np.pi / 2) - np.pi / 4
    distance = radius * np.sin(nearest)
    return np.exp(-.5 * (distance / (width + .018 * radius))**2)


def sample_wings(x, y, axis, magnitude, fit, include_spikes):
    radius, angle = np.hypot(x, y), np.arctan2(y, x)
    scale = 10**(.4 * (12 - magnitude))
    blend = np.clip((radius - 8.) / 7., 0., 1.)
    taper = np.clip((LIMIT - radius) / 7., 0., 1.)
    halo = scale * np.interp(radius, RADII, fit["halo"])
    strength = scale * np.interp(radius, RADII, fit["spike"])
    spike_blend = np.clip((radius - 12.) / 6., 0., 1.)
    value = halo + (spike_blend * strength * beam(radius, angle, axis) if include_spikes else 0.)
    return blend, value * taper
