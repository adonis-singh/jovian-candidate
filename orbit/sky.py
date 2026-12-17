from pathlib import Path

import numpy as np
from jplephem.spk import SPK

AU = 149597870.7
C = 173.144632674
ARC = 180 * 3600 / np.pi
DE = SPK.open("cache/de440s.bsp")


def tracks():
    return np.memmap(
        "cache/night.bin",
        mode="r",
        dtype=[
            ("t", "d"),
            ("ra", "d"),
            ("dec", "d"),
            ("mag", "f"),
            ("span", "f"),
            ("vx", "f"),
            ("vy", "f"),
            ("rms", "f"),
            ("start", "i"),
            ("n", "i"),
            ("st", "S4"),
        ],
    ).view(np.recarray)


def observations():
    return np.memmap(
        "cache/obs.bin",
        mode="r",
        dtype=[
            ("t", "d"),
            ("ra", "d"),
            ("dec", "d"),
            ("mag", "f"),
            ("line", "i"),
            ("tag", "S12"),
            ("st", "S3"),
            ("band", "S1"),
        ],
    ).view(np.recarray)


def unit(ra, dec):
    return np.stack(
        (np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)), axis=-1
    )


def axes(ra, dec):
    east = unit(ra + np.pi / 2, dec * 0)
    return east, np.cross(unit(ra, dec), east)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def norm(a):
    return np.sqrt(dot(a, a))


def planet(body, t):
    return DE[0, body].compute(t).T / AU


def earth(t):
    return planet(3, t) + DE[3, 399].compute(t).T / AU


def site_params():
    data = {}
    for line in Path(__file__).with_name("sites.txt").read_bytes().splitlines():
        data[line[:3]] = [float(line[i:j]) for i, j in [(4, 13), (13, 21), (21, 30)]]
    return data


def observatory(raw):
    import erfa

    db = site_params()
    t = raw.t
    tai = erfa.utctai(t, 0.0)
    tt = erfa.taitt(*tai)
    tdb = tt[0] + tt[1]
    lon, rho, z = np.array([db[x] for x in raw.st]).T
    l = np.radians(lon)
    v = np.stack((rho * np.cos(l), rho * np.sin(l), z), axis=1) * 6378.137 / AU
    # Mean polar motion neglected, UT1 ~= UTC.
    rot = erfa.c2t06a(*tt, t, 0.0, 0.0, 0.0)
    return tdb, earth(tdb) + np.einsum("nji,nj->ni", rot, v)
