"""Inspect a subset of DECam 2017A-0367, including off-night comparison fields."""

import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from analysis import dog
from astropy.io import fits
from astropy.wcs import WCS
from measure import HERE, plate
from scipy.ndimage import map_coordinates


def check(i, fields):
    r = fields[i - 1]
    file = Path(f"cache/de{i}.fz")
    with file.open("rb") as src:
        assert hashlib.file_digest(src, "md5").hexdigest() == r["md5"]
    ra, dec = map(float, [r["ra_deg"], r["dec_deg"]])
    ref = np.array([ra, dec])
    with fits.open(file) as h:
        t = h[0].header["MJD-OBS"] + h[0].header["EXPTIME"] / 172800
        assert abs(float(r["mid_utc_mjd"]) - t) < 0.2 / 86400
        margins = []
        for c, hdu in enumerate(h[1:], 1):
            x, y = WCS(hdu.header, naxis=2).all_world2pix(ref[None, :], 0)[0]
            margins.append((min(x, y, hdu.shape[1] - 1 - x, hdu.shape[0] - 1 - y), c))
        _, c = max(margins)
        hdr = h[c].header
        im = h[c].data.astype("f4")
    gaia = np.genfromtxt(HERE / "gaia17.csv", delimiter=",", skip_header=1)
    trans, n, err, fwhm = plate(im, hdr, gaia, t)
    x, y = trans(ref[None, :])[0]
    info = {
        "image": r["image"],
        "chip": hdr["EXTNAME"],
        "xy": [x, y],
        "size": list(im.shape),
        "nref": n,
        "err": err,
        "fwhm": float(fwhm),
        "mjd": t,
    }
    if min(x, y, im.shape[1] - x, im.shape[0] - y) < 0:
        return info, {}
    stamps = {}
    v = -np.arange(-60, 61) * 0.262
    # Compare identical sky coordinates before and during the 24 March visit.
    for j in [1, 2, 3, 6, 11] if i in (1, 2) else [3, 6, 11]:
        rd = np.array([float(fields[j - 1][k]) for k in ["ra_deg", "dec_deg"]])
        grid = rd + np.stack(np.meshgrid(v, v), axis=2) / [
            3600 * np.cos(np.deg2rad(rd[1])),
            3600,
        ]
        xy = trans(grid.reshape(-1, 2)).reshape(*grid.shape)
        if np.all(xy >= 0) and np.all(xy < np.array(im.shape[::-1]) - 1):
            stamps[f"f{i}_pos{j}"] = map_coordinates(
                im, [xy[:, :, 1], xy[:, :, 0]], order=1
            )
    return info, stamps


def main():
    fields = list(csv.DictReader((HERE / "chile.csv").open()))
    reports = []
    images = {}
    for i in [1, 2, 3, 6, 11, 12]:
        info, stamps = check(i, fields)
        if stamps:
            info["fixed_contrast"] = float(dog(stamps[f"f{i}_pos{i}"])[60, 60])
            images.update(stamps)
        print(i, info, flush=True)
        reports.append(info)
    (HERE / "decam.json").write_text(json.dumps(reports, indent=2) + "\n")
    np.savez_compressed(HERE / "decam.npz", **images)


if __name__ == "__main__":
    main()
