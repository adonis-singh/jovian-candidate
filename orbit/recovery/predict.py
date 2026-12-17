"""Calculate archive positions from the original 16 observations."""

import json
from pathlib import Path

import numpy as np
from astropy.time import Time
from scipy.interpolate import CubicSpline
from verify import AU, DE, C, integrate, model, observer

HERE = Path(__file__).parent
FIT = json.loads((HERE.parent / "fits.json").read_text())["A"]


def path():
    epoch = FIT["epoch_jd_tdb"]
    t = np.arange(50400.0, 61460.0, 0.5) + 2400000.5
    vectors = integrate(model(epoch), FIT["jupiter_relative_icrf_au_day"], t - epoch)
    return CubicSpline(
        t, DE[0, 5].compute(t).T / AU + vectors[:, :3], extrapolate=False
    )


def predict(spline, mjd, station=None):
    utc = Time(mjd, format="mjd", scale="utc")
    if station:
        t, site = observer(utc, [station] * len(mjd))
    else:
        t = utc.tdb.jd
        site = (DE[0, 3].compute(t) + DE[3, 399].compute(t)).T / AU
    tau = t.copy()
    for _ in range(4):
        r = spline(tau) - site
        tau = t - np.linalg.norm(r, axis=1) / C
    x, y, z = r.T
    return np.column_stack(
        (np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arctan2(z, np.hypot(x, y))))
    )


def verify_tables():
    import csv

    spline = path()
    for table in ("targets", "spring", "summer", "chile"):
        with (HERE / (table + ".csv")).open() as f:
            rows = list(csv.DictReader(f))
        t = np.array([float(r["mid_utc_mjd"]) for r in rows])
        coords = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in rows])
        delta = predict(spline, t, "807" if table == "chile" else "T14") - coords
        maximum = np.abs(delta).max() * 3600
        print(table, len(rows), "max coordinate discrepancy (arcsec)", maximum)
        assert maximum < 0.001


if __name__ == "__main__":
    verify_tables()
