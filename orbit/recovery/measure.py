"""Measure fixed predictions at CFHT using Gaia astrometry, no orbital optimization."""

import csv
import hashlib
from pathlib import Path

import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

HERE = Path(__file__).parent


def basis(p):
    x, y = (p - [1056, 2322]).T / 2000
    return np.column_stack(
        (x * 0 + 1, x, y, x * y, x * x, y * y, x**3, y**3, x * x * y, x * y * y)
    )


def plate(im, h, gaia, t):
    bg = sep.Background(im)
    sep.set_extract_pixstack(1800000)
    objs = sep.extract(im - bg.back(), 6, err=bg.globalrms)
    objs = objs[(objs["b"] > 0.9) & (objs["a"] < 12) & (objs["a"] < 3 * objs["b"])]
    xy = np.column_stack([objs["x"], objs["y"]])
    ra, dec, pra, pdec, _g = gaia[np.isfinite(gaia).all(axis=1)].T
    years = (t - 57388) / 365.25
    ra += years * pra / 3.6e6 / np.cos(np.radians(dec))
    dec += years * pdec / 3.6e6
    w = WCS(h, naxis=2)
    p = w.all_world2pix(np.column_stack([ra, dec]), 0)
    mask = np.all((p > -350) & (p < [2460, 5000]), axis=1)
    p = p[mask]
    edges = np.arange(-750, 750, 14)
    delta = (xy[:, None, :] - p[None, :, :]).reshape(-1, 2)
    hist = np.histogram2d(*delta.T, bins=edges)[0]
    offset = edges[np.array(np.unravel_index(hist.argmax(), hist.shape))] + 7
    tree = cKDTree(xy)
    fit = p + offset
    for radius in [24, 12, 6, 3, 2, 1.3, 1]:
        dist, match = tree.query(fit)
        use = dist < radius
        coeff, _, rank, _ = np.linalg.lstsq(
            basis(p[use]), xy[match[use]] - p[use], rcond=None
        )
        if rank < 10 or sum(use) < 20:
            raise ValueError(f"insufficient references {sum(use)}")
        fit = p + basis(p) @ coeff

    def transform(rd):
        q = w.all_world2pix(rd, 0)
        return q + basis(q) @ coeff

    return (
        transform,
        int(sum(use)),
        float(np.median(dist[use])),
        np.median(objs["b"][match[use]]) * 2.35,
    )


def measure(r):
    n = r["exposure"]
    file = Path("cache") / f"{n}_{r['ext']}.fits"
    with fits.open(file) as hdus:
        h = hdus[1].header
        im = hdus[1].data.astype("f4")
    t = h["MJD-OBS"] + h["EXPTIME"] / 172800
    if abs(t - float(r["mid_utc_mjd"])) * 86400 > 0.2:
        raise ValueError("midpoint")
    catalog = {
        "07-07": "07",
        "07-08": "07",
        "03-03": "mar",
        "03-04": "apr",
        "03-06": "jun",
        "10-07": "10",
        "11-08": "11",
        "11-09": "11",
    }[h["DATE-OBS"][2:7]]
    gaia = np.genfromtxt(HERE / f"gaia{catalog}.csv", delimiter=",", skip_header=1)
    transform, count, med, fwhm = plate(im, h, gaia, t)
    ra, dec = map(float, [r["ra_deg"], r["dec_deg"]])
    ref = np.array([ra, dec])
    points = transform(
        ref + np.array([[0, 0], [1 / np.cos(np.deg2rad(dec)), 0], [0, 1]]) / 3600
    )
    x, y = points[0]
    m = points[1:] - points[0]
    print(
        n,
        h["DATE-OBS"],
        h["EXTNAME"],
        count,
        round(med, 2),
        np.round(points[0], 2),
        round(fwhm, 1),
        flush=True,
    )
    xc, yc = round(x), round(y)
    if not (32 <= x < 2080 and 0 <= y < 4612):
        print(f"{n} prediction outside DATASEC")
        return None
    if not (133 <= xc <= 1979 and 104 <= yc <= 4509):
        raise ValueError("edge")
    region = im[yc - 100 : yc + 101].copy()
    region -= np.median(region, axis=0)
    region -= np.median(region[:, 100:-100], axis=1)[:, None]
    return {
        "patch": region[:, xc - 90 : xc + 91],
        "xy": [x, y],
        "basis": m,
        "nref": count,
        "err": med,
        "fwhm": fwhm,
        "sha": hashlib.sha256(file.read_bytes()).hexdigest(),
        "date": h["DATE-OBS"],
        "id": n,
        "run": h["RUNID"],
        "t": t,
        "sky": ref,
    }


def process(name, output):
    rows = list(csv.DictReader((HERE / name).open()))
    data = [a for r in rows if (a := measure(r)) is not None]
    np.savez_compressed(
        HERE / output, **{k: np.stack([r[k] for r in data]) for k in data[0]}
    )


if __name__ == "__main__":
    process("summer.csv", "summer.npz")
    process("spring.csv", "spring.npz")
    process("targets.csv", "cfht.npz")
