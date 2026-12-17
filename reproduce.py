"""Refit the original positions and replay the image tests without editing the data."""

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parent
ORBIT = ROOT / "orbit"
IMAGES = ORBIT / "recovery"
REVIEW = IMAGES / "neon"
sys.path[:0] = [str(ORBIT), str(IMAGES), str(REVIEW)]


def read(path):
    return json.loads(path.read_text())


def refit():
    from fetch import planets

    planets()
    # Both propagators read the pinned DE440s file.
    from predict import verify_tables
    from propagate import check
    from verify import run

    fit = run("A", read(ORBIT / "seeds.json")["A"])
    frozen = read(ORBIT / "fits.json")["A"]
    np.testing.assert_allclose(
        fit["residuals_east_north_arcsec"],
        frozen["residuals_east_north_arcsec"],
        atol=0.001,
    )
    np.testing.assert_allclose(
        [r["omitted_rms"] for r in fit["omitted_season"]],
        [r["omitted_rms"] for r in frozen["omitted_season"]],
        atol=0.005,
    )
    print(f"Radial RMS {fit['rms_arcsec']:.6f} arcsec over {fit['span_days']:.2f} days")
    verify_tables()
    check()


def images():
    from analysis import dog, grouped_2011, tests
    from compare import compare
    from stacks import main as replay_stacks

    with ZipFile(IMAGES / "review.zip") as blind:
        assert blind.read("input.mpc") == (ORBIT / "A.mpc").read_bytes()
        ids = (blind.read("CFHT.txt") + blind.read("DECam.txt")).decode().splitlines()
    plan = REVIEW / "preregistration_predictions.json"
    assert (
        hashlib.sha256(plan.read_bytes()).hexdigest()
        == (REVIEW / "preregistration.sha256").read_text().splitlines()[1].split()[0]
    )
    with (ROOT / "tables/exposures.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    assert len(set(ids)) == len(rows) == 65
    assert (
        set(ids)
        == {r["frame_id"] for r in rows}
        == {p["frame_id"] for p in read(plan)["predictions"]}
    )
    assert sum(r["coverage"] == "active" for r in rows) == 63
    assert sum(bool(r["stack_in_review_refit"]) for r in rows) == 11
    comparison = compare()
    delta = comparison["predictions"]
    np.testing.assert_allclose(
        delta["max_arcsec"], max(float(r["difference_arcsec"]) for r in rows), atol=1e-6
    )
    print(
        f"The two predictions differ by at most {delta['max_arcsec']:.6f} arcsec across {len(rows)} exposures."
    )
    with (IMAGES / "scores.csv").open() as fp:
        expected = {r["date"]: r for r in csv.DictReader(fp)}
    for group in ("spring", "summer", "cfht"):
        with np.load(IMAGES / (group + ".npz")) as z:
            for r in tests(dict(z)):
                np.testing.assert_allclose(
                    r["at_prediction"],
                    float(expected[r["date"]]["at_prediction"]),
                    atol=1e-4,
                )
    _, rank = grouped_2011()
    assert rank["rank"] == 1 and rank["assignments"] == 120
    print(
        f"2011 date test, actual {rank['matched_mean']:.3f}, closest alternative {rank['best_reshuffle']:.3f}"
    )
    chile = read(IMAGES / "chile-check.json")["center_scores"]
    with np.load(IMAGES / "decam.npz") as z:
        for key in chile:
            np.testing.assert_allclose(dog(z[key])[60, 60], chile[key], atol=1e-4)
    replay_stacks()


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument(
        "--images-only",
        action="store_true",
        help="Use the included cutouts without downloading the planetary ephemeris",
    )
    if not args.parse_args().images_only:
        refit()
    images()
