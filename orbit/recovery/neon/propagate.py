"""Recalculate the archived review predictions from its two saved states."""

import json
from pathlib import Path

import numpy as np
from astropy.utils import iers
from engine import EphemerisEngine

HERE = Path(__file__).parent


def check():
    iers.conf.auto_download = False
    eng = EphemerisEngine("cache/de440s.bsp", "orbit/sites.txt")
    plan = json.loads((HERE / "preregistration_predictions.json").read_text())
    original = plan["orbit_model"]
    updated = json.loads((HERE / "clean_confirm_and_refit.json").read_text())[
        "refit_orbit"
    ]
    first = plan["predictions"]
    second = [r for r in first if r["utc_mid_iso"].startswith("2010-07")]
    for state, rows, saved in [
        (original["y0_jup_icrf_au_auday"], first, first),
        (
            updated["y0"],
            second,
            np.genfromtxt(
                HERE / "refit2010.csv",
                delimiter=",",
                names=True,
                dtype=None,
                encoding="utf-8",
            ),
        ),
    ]:
        a, b, _, _ = eng.predict_astrometry_batch(
            original["t0_tdb"],
            np.array(state),
            np.array([r["jd_mid_utc"] for r in rows]),
            [r["obs_code"] for r in rows],
        )
        assert [x["frame_id"] for x in saved] == [x["frame_id"] for x in rows]
        error = (
            np.hypot(
                (a - [r["ra_deg"] for r in saved]) * np.cos(np.deg2rad(b)),
                b - [r["dec_deg"] for r in saved],
            )
            * 3600
        )
        print(
            f"Review predictions for {len(rows)} exposures agree within {error.max():.6f} arcsec"
        )
        np.testing.assert_array_less(error, 0.001)
    eng.kernel.close()


if __name__ == "__main__":
    check()
