"""Do the two-season solutions predict earlier tracks closer than angle-scrambled ones?"""

import json
from pathlib import Path

import numpy as np
from jove import ARC, Arc, C, axes, dot, nights, norm, obs, prop


def run():
    earlier = nights[nights.t < 2460310.5]
    sample = Arc(np.concatenate([np.arange(r.start, r.start + r.n) for r in earlier]))
    center = sample.j / sample.d[:, None]
    e, n = axes(np.arctan2(center[:, 1], center[:, 0]), np.arcsin(center[:, 2]))

    def plane(u):
        return ARC * (dot(u, e) + 1j * dot(u, n)) / dot(center, u)

    data = np.load("cache/results61059.npz")
    predictions = []
    keep = []
    for pair, row in zip(data["tags"], data["fits"], strict=True):
        if row[-1] > 0.32:
            continue
        t0, x = row[0], row[1:7]
        order = np.argsort(sample.t)
        state = prop(x, t0, sample.t[order], 0.6)[0, np.argsort(order)]
        r = state[:, :3] + sample.j
        r += (sample.d - norm(r))[:, None] / C * (sample.v + state[:, 3:])
        predictions.append(plane(r))
        keep.append("/".join(pair))
    actual = plane(sample.u)
    # A roll rotates both components of the offset by the same angle and
    # preserves the observed planet-centric angular distances within a track.
    rotations = np.exp(2j * np.pi * np.arange(360) / 360)
    distances = []
    for angle in rotations:
        err = abs(np.array(predictions) - actual * angle)
        distances.append(
            np.sqrt(
                np.add.reduceat(err**2, earlier.n.cumsum() - earlier.n, axis=1)
                / earlier.n
            )
        )
    distances = np.array(distances)
    print(distances.shape)
    rows = []
    for k, j in np.argwhere(distances[0] < 120):
        r = earlier[j]
        rows.append(
            [
                keep[k],
                obs[r.start].tag.decode().strip(),
                round(r.t - 2400000.5, 4),
                round(distances[0, k, j], 3),
            ]
        )
    report = {
        "tracks": len(earlier),
        "seeds": keep,
        "within_120_arcsec": rows,
        "controls": [],
    }
    for cutoff in [3, 10, 30, 120]:
        counts = (distances < cutoff).sum(axis=(1, 2))
        report["controls"].append(
            {
                "radius_arcsec": cutoff,
                "real_pairs": int(counts[0]),
                "rotations": len(counts) - 1,
                "angles_with_at_least_as_many": int(np.sum(counts[1:] >= counts[0])),
                "median_rotated": float(np.median(counts[1:])),
                "max_rotated": int(max(counts[1:])),
            }
        )
    print(report)
    (Path(__file__).parent / "controls.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )


if __name__ == "__main__":
    run()
