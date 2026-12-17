"""Measure the unchanged sky predictions, followed by separately labeled diagnostic tests."""

import csv
import json
from itertools import permutations
from pathlib import Path

import numpy as np
from pixels import filtered, mad, score, stack
from scipy.ndimage import gaussian_filter, map_coordinates

HERE = Path(__file__).parent
SCALE = 0.186


def align(z, idx):
    # Tangent-plane display. North up, increasing RA to the left.
    east, north = np.meshgrid(*[-np.arange(-78, 79) * SCALE] * 2)
    result = []
    for i in idx:
        dx, dy = z["xy"][i] - np.rint(z["xy"][i])
        offset = np.stack([east, north], axis=2) @ z["basis"][i]
        result.append(
            map_coordinates(
                z["patch"][i],
                [100 + dy + offset[:, :, 1], 90 + dx + offset[:, :, 0]],
                order=3,
            )
        )
    return np.array(result)


def shift(im, off):
    v = np.arange(len(im))
    return map_coordinates(
        im,
        np.broadcast_arrays(v[:, None] + off[1], v[None, :] + off[0]),
        order=1,
        mode="nearest",
    )


def dog(im):
    x = gaussian_filter(im, 2.3) - gaussian_filter(im, 7)
    return (x - np.median(x)) / mad(x)


def moving(z, idx):
    # A template following fixed stars instead of the moon. Work on the central
    # area, away from the boundary where dithering changes the coverage.
    frames = align(z, idx)
    xy = z["sky"][idx].copy()
    xy -= xy.mean(axis=0)
    xy *= np.array([np.cos(np.radians(z["sky"][idx[0], 1])), 1]) * (-3600 / SCALE)
    still = np.array([shift(im, -p) for im, p in zip(frames, xy, strict=True)])
    template = np.median(still, axis=0)
    return np.array([im - shift(template, p) for im, p in zip(frames, xy, strict=True)])


def tests(z):
    results = []
    frames = np.stack(
        [
            filtered(s, p, b[0, 0] > 0, True)
            for s, p, b in zip(z["patch"], z["xy"], z["basis"], strict=True)
        ]
    )
    for d in [*np.unique(z["date"]), *np.unique([day[:4] for day in z["date"]])]:
        idx = np.flatnonzero(np.char.startswith(z["date"], d))
        combined = stack(frames[idx])
        early, late = np.array_split(frames[idx], 2)
        results.append(
            dict(
                date=str(d),
                frames=len(idx),
                **score(combined),
                early=float(stack(early)[90, 90]) if len(late) else None,
                late=float(stack(late)[90, 90]) if len(late) else None,
            )
        )
    return results


def grouped_2011():
    # Time-by-sky matrix. For Sep 4 average its three exposures and three
    # predicted coordinates together so each date carries the same weight.
    z = np.load(HERE / "comparison.npz")
    unique, groups = np.unique(z["dates"], return_inverse=True)
    imgs = np.array([[dog(x) for x in row] for row in z["stamps"]])
    cells = np.array(
        [
            [
                imgs[groups == i][:, groups == j].mean(axis=(0, 1))
                for j in range(len(unique))
            ]
            for i in range(len(unique))
        ]
    )
    grid = cells[:, :, 44, 44]
    all_scores = np.array(
        [grid[range(len(grid)), ix].mean() for ix in permutations(range(len(grid)))]
    )
    return cells, {
        "dates": unique.tolist(),
        "center_scores": grid.tolist(),
        "matched_mean": float(all_scores[0]),
        "best_reshuffle": float(all_scores[1:].max()),
        "rank": int((all_scores >= all_scores[0]).sum()),
        "assignments": len(all_scores),
    }


def july(z):
    dates = np.unique(z["date"])[:3]
    divided = []
    for date in dates:
        im = moving(z, np.flatnonzero(z["date"] == date))
        divided.append(
            [dog(part.mean(axis=0)) for part in [im, *np.array_split(im, 2)]]
        )
    all_days = np.array(divided)
    common = all_days[:, 0].mean(axis=0)
    # Choose one shared offset across dates, after seeing the original stacks.
    y, x = np.unravel_index(common[70:87, 70:87].argmax(), (17, 17))
    i, j = int(y) + 70, int(x) + 70
    off = np.array([j - 78, i - 78])
    ctrl = common[48:109, 48:109]
    result = {
        "dates": dates.tolist(),
        "east_north_arcsec": (-SCALE * off).tolist(),
        "score_at_offset": all_days[:, :, i, j].tolist(),
        "score_at_frozen_center": all_days[:, :, 78, 78].tolist(),
        "mean_at_offset": float(common[i, j]),
        "maximum_in_61_by_61": float(ctrl.max()),
    }
    return all_days, result


def main():
    z = dict(np.load(HERE / "cfht.npz"))
    primary = (
        tests(np.load(HERE / "spring.npz"))
        + tests(np.load(HERE / "summer.npz"))
        + tests(z)
    )
    with (HERE / "scores.csv").open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=primary[0], lineterminator="\n")
        out.writeheader()
        out.writerows(primary)
    _, jul = july(z)
    _, sep = grouped_2011()
    (HERE / "diagnostics.json").write_text(
        json.dumps({"2010": jul, "2011": sep}, indent=2) + "\n"
    )
    print(primary[-2:], jul, sep["rank"])


if __name__ == "__main__":
    main()
