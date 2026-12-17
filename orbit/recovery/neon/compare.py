"""Reconcile the two reductions in a common tangent plane, in arcseconds."""

import csv
import json
from math import cos, hypot, radians, sqrt
from pathlib import Path
from statistics import median

from astropy.coordinates import SkyCoord

HERE = Path(__file__).parent
ORIGINAL = HERE.parent


def load(path):
    return json.loads((HERE / path).read_text())


def offset(a, b):
    return (
        (float(a["ra_deg"]) - float(b["ra_deg"]))
        * cos(radians(float(b["dec_deg"])))
        * 3600,
        (float(a["dec_deg"]) - float(b["dec_deg"])) * 3600,
    )


def radial_rms(errors):
    return sqrt(sum(v**2 for v in errors) / (len(errors) / 2))


def catalogue():
    # The original review retained the closest eight objects at each epoch
    # and the IDs of all failed queries. Complete the latter with JPL CSV rows.
    first = load("known_satellites_check.json")
    followup = load("horizons-recheck.json")
    assert set(followup) == {str(row[0]) for row in first["errors"]}
    result = {}
    for i, (name, pos) in enumerate(first["tracklets"].items()):
        obs = SkyCoord(pos["ra_deg"], pos["dec_deg"], unit="deg")
        new = {}
        for sid, (label, lines, url) in followup.items():
            ra, dec = map(float, lines[i].split(",")[3:5])
            new[sid] = obs.separation(SkyCoord(ra, dec, unit="deg")).arcsec
        result[name] = {
            "initial_nearest": first["closest_known"][name][0],
            "rechecked": new,
        }
    return result


def compare():
    old = {}
    for filename in ["targets", "spring", "summer", "chile"]:
        with (ORIGINAL / f"{filename}.csv").open() as fp:
            for row in csv.DictReader(fp):
                key = row["image"] if filename == "chile" else row["exposure"] + "p"
                old[key] = row
    predictions = load("preregistration_predictions.json")["predictions"]
    new = {p["frame_id"]: p for p in predictions}
    delta = [hypot(*offset(p, old[k])) for k, p in new.items()]
    times = [
        abs(p["jd_mid_utc"] - 2400000.5 - float(old[k]["mid_utc_mjd"])) * 86400
        for k, p in new.items()
    ]
    first = load("../../fits.json")["A"]
    second = load("orbit_search.json")["sols_1234"][0]
    review = load("clean_confirm_and_refit.json")
    jul = review["clean_stacks"]["2010_Jul08_12_clean25"]
    east, north = load("../diagnostics.json")["2010"]["east_north_arcsec"]
    # Each peak is a *single* common offset fitted across many images.
    # Per-frame projections below are correlated, not separate detections.
    checks = []
    with (HERE / "refit2010.csv").open() as fp:
        for row in csv.DictReader(fp):
            key = row["frame_id"]
            x, y = offset(row, old[key])
            u, v = offset(row, new[key])
            checks.append(
                {
                    "frame": key,
                    "date": new[key]["utc_mid_iso"][:10],
                    "in_review_stack": key in jul["frame_ids"],
                    "shift_from_original": [x, y],
                    "distance_to_original_peak": hypot(x - east, y - north),
                    "distance_to_review_peak": hypot(
                        u - jul["dxi_arcsec"], v - jul["deta_arcsec"]
                    ),
                }
            )
    return {
        "radial_rms_arcsec": {
            "original": first["rms_arcsec"],
            "review": radial_rms(second["res_raw"]),
        },
        "predictions": {
            "n": len(delta),
            "median_arcsec": median(delta),
            "max_arcsec": max(delta),
            "max_midtime_difference_s": max(times),
        },
        "added_to_refit": review["refit_orbit"]["archival_included"],
        "july_2010": checks,
        "catalogue_arcsec": catalogue(),
    }


if __name__ == "__main__":
    (HERE / "comparison.json").write_text(json.dumps(compare(), indent=2) + "\n")
