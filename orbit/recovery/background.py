"""Measure the 2011 positions in the other images of the same field."""

import numpy as np
from astropy.io import fits
from measure import HERE, plate
from scipy.ndimage import map_coordinates


def run():
    data = np.load(HERE / "cfht.npz")
    indices = np.flatnonzero(np.char.startswith(data["date"], "2011"))
    stars = np.genfromtxt(HERE / "gaia11.csv", delimiter=",", skip_header=1)
    results = []
    for i in indices:
        n = data["id"][i]
        with fits.open(f"cache/{n}_5.fits") as hdus:
            hdr = hdus[1].header
            im = hdus[1].data.astype("f4")
        trans, _, _, _ = plate(im, hdr, stars, data["t"][i])
        # Each row samples all seven coordinates on a *single* exposure.
        v = np.arange(-44, 45)
        east, north = np.meshgrid(-v * 0.186, -v * 0.186)
        coords = data["sky"][indices, None, None, :] + np.stack(
            [east, north], axis=2
        ) / [3600 * np.cos(np.deg2rad(13.69)), 3600]
        pix = trans(coords.reshape(-1, 2)).reshape(*coords.shape)
        good = (
            (pix[..., 0] > 32)
            & (pix[..., 0] < 2080)
            & (pix[..., 1] > 0)
            & (pix[..., 1] < 4611)
        )
        stamps = map_coordinates(im, [pix[..., 1], pix[..., 0]], order=1, cval=np.nan)
        stamps[~good] = np.nan
        print(n, np.round(good.mean(axis=(1, 2)), 2))
        results.append(stamps)
    np.savez_compressed(
        HERE / "comparison.npz",
        stamps=np.array(results),
        ids=data["id"][indices],
        dates=data["date"][indices],
        sky=data["sky"][indices],
    )


if __name__ == "__main__":
    run()
