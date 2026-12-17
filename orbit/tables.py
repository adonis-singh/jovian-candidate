"""Export individual observations, exposure predictions and stacked measurements."""

import csv
import json
from math import hypot
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.time import Time

HERE = Path(__file__).parent
OBS = HERE / "recovery"
TABLES = HERE.parent / "tables"


def save(name, rows):
    with (TABLES / name).open("w") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def positions():
    fit = json.loads((HERE / "fits.json").read_text())["A"]
    data = json.loads((HERE / "priority/wamo.json").read_text())
    ids = {r["obs80"]: r["obsid"] for r in data["exact"]}
    rows = []
    for line, (east, north) in zip(
        (HERE / "A.mpc").read_text().splitlines(),
        fit["residuals_east_north_arcsec"],
        strict=True,
    ):
        year, month, day = line[15:32].split()
        t = Time(f"{year}-{month}-{int(float(day)):02}", scale="utc")
        t = Time(t.jd + float(day) % 1, format="jd", scale="utc")
        sky = SkyCoord(line[32:44], line[44:56], unit=("hourangle", "deg"))
        rows.append(
            {
                "tag": line[:12].strip(),
                "station": line[77:80],
                "utc": t.isot,
                "ra_deg": round(sky.ra.deg, 9),
                "dec_deg": round(sky.dec.deg, 9),
                "calc_minus_obs_east_arcsec": round(east, 6),
                "calc_minus_obs_north_arcsec": round(north, 6),
                "radial_arcsec": round(hypot(east, north), 6),
                "mpc_obs_id": ids[line],
            }
        )
    return rows


def archives():
    pre = json.loads((OBS / "neon/preregistration_predictions.json").read_text())[
        "predictions"
    ]
    review = json.loads((OBS / "neon/clean_confirm_and_refit.json").read_text())
    inc = review["refit_orbit"]["archival_included"]
    used = {fid: k for k in inc for fid in review["clean_stacks"][k]["frame_ids"]}
    orig = {}
    for name in ("targets", "spring", "summer", "chile"):
        with (OBS / (name + ".csv")).open() as fp:
            for r in csv.DictReader(fp):
                key = r["image"] if name == "chile" else r["exposure"] + "p"
                orig[key] = r
    coverage = {
        "934982p": "bias section",
        "c4d_170325_052834_ooi_VR_v1.fits.fz": "chip gap",
    }
    rows = []
    for p in pre:
        fid = p["frame_id"]
        old = orig[fid]
        left = SkyCoord(float(old["ra_deg"]), float(old["dec_deg"]), unit="deg")
        right = SkyCoord(p["ra_deg"], p["dec_deg"], unit="deg")
        rows.append(
            {
                "frame_id": fid,
                "instrument": p["archive"],
                "mid_utc": p["utc_mid_iso"],
                "filter": p["filter"],
                "seconds": p["exptime_s"],
                "original_station": "807" if p["archive"] == "DECam" else "T14",
                "original_ra_deg": old["ra_deg"],
                "original_dec_deg": old["dec_deg"],
                "review_station": p["obs_code"],
                "review_ra_deg": p["ra_deg"],
                "review_dec_deg": p["dec_deg"],
                "difference_arcsec": round(left.separation(right).arcsec, 6),
                "coverage": coverage.get(fid, "active"),
                "stationary_blend_excluded": (
                    fid == "c4d_170324_062642_ooi_VR_v1.fits.fz"
                ),
                "stack_in_review_refit": used.get(fid, ""),
            }
        )
    measurements = []
    for name, stack in review["clean_stacks"].items():
        measurements.append(
            {
                "stack": name,
                "used_in_review_refit": name in inc,
                **{
                    k: stack[k]
                    for k in (
                        "obs_code",
                        "n_frames",
                        "utc_mid_ref",
                        "ra_meas_deg",
                        "dec_meas_deg",
                        "astrom_sigma_arcsec",
                        "dxi_arcsec",
                        "deta_arcsec",
                        "snr",
                        "ctrl_max",
                    )
                },
                "members": " ".join(stack["frame_ids"]),
            }
        )
    return rows, measurements


if __name__ == "__main__":
    save("observations.csv", positions())
    frames, peaks = archives()
    save("exposures.csv", frames)
    save("stack-centers.csv", peaks)
