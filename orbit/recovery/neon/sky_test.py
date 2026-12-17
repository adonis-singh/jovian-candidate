"""Exploratory time swaps on the original reduction using the review's search radius."""

import csv
import json
from itertools import permutations

import numpy as np
from analysis import dog, grouped_2011
from compare import HERE, ORIGINAL, load, offset
from scipy.ndimage import map_coordinates


def test(cells, pixel_scale, center, peak):
    n = len(cells)
    c = cells.shape[-1] // 2
    north, east = (c - np.indices(cells.shape[-2:])) * pixel_scale
    radius = np.hypot(east - center[0], north - center[1])
    mask = radius <= 1.5
    trials = []
    for assignment in permutations(range(n)):
        field = cells[range(n), assignment].mean(axis=0)
        trials.append(float(field[mask].max()))
    matched = cells[range(n), range(n)].mean(axis=0)
    y, x = np.unravel_index(np.where(mask, matched, -np.inf).argmax(), mask.shape)
    at_review = c - np.array(peak[::-1])[:, None] / pixel_scale
    return {
        "assignments": len(trials),
        "correct_rank": sum(t >= trials[0] for t in trials),
        "matched_max": trials[0],
        "strongest_swap": max(trials[1:]),
        "matched_peak_east_north": [float(east[y, x]), float(north[y, x])],
        "review_peak_east_north": peak,
        "separation_arcsec": float(
            np.hypot(east[y, x] - peak[0], north[y, x] - peak[1])
        ),
        "at_review_peak": [
            [float(map_coordinates(im, at_review)[0]) for im in row] for row in cells
        ],
    }


def run():
    stacks = load("clean_confirm_and_refit.json")["clean_stacks"]
    cfht, _ = grouped_2011()
    raw = np.load(ORIGINAL / "decam.npz")
    decam = np.array([[dog(raw[f"f{i}_pos{j}"]) for j in (1, 2)] for i in (1, 2)])
    out = {}
    for key, cells, scale, filename in [
        ("2011_Sep_all7", cfht, 0.186, "targets.csv"),
        ("2017_03_23_clean2", decam, 0.262, "chile.csv"),
    ]:
        stack = stacks[key]
        with (ORIGINAL / filename).open() as fp:
            ref = next(
                row
                for row in csv.DictReader(fp)
                if row.get("exposure") == "1332631"
                or row.get("image") == stack["frame_ids"][0]
            )
        center = offset(
            {"ra_deg": stack["ra_pred_deg"], "dec_deg": stack["dec_pred_deg"]}, ref
        )
        peak = offset(
            {"ra_deg": stack["ra_meas_deg"], "dec_deg": stack["dec_meas_deg"]}, ref
        )
        out[key] = test(cells, scale, center, peak)
    (HERE / "sky_test.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    run()
