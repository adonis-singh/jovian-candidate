import csv
import sys

import numpy as np
from jplephem.spk import SPK
from sky import ARC, AU, C, norm, observations, observatory, planet, tracks, unit


def read(body):
    starts = np.loadtxt(f"cache/{body}.tsv", usecols=-1, dtype=int, ndmin=1)
    group = tracks()
    return group[np.searchsorted(group.start, starts)]


def predict(body, seg, t, o):
    tau = t.copy()
    for _ in range(3):
        vec = planet(body, tau) + seg.compute(tau).T / AU - o
        d = norm(vec)
        tau = t - d / C
    return vec / d[:, None]


def check(body):
    nights = read(body)
    raw = observations()
    obs = np.concatenate([raw[i : i + n] for i, n in zip(nights.start, nights.n)]).view(
        np.recarray
    )
    t, o = observatory(obs)
    los = unit(obs.ra, obs.dec)
    start = nights.n.cumsum() - nights.n
    spks = (
        ["jup347", "jup348", "jup349"]
        if body == 5
        else ["sat456", "sat457", "sat458", "sat459", "sat481", "sat482"]
    )
    hits = {}
    for name in spks:
        kernel = SPK.open(f"cache/{name}.bsp")
        targets = {s.target for s in kernel.segments if s.center == body}
        print(name, len(targets), min(targets), max(targets))
        for seg in kernel.segments:
            if seg.center != body:
                continue
            mask = (t >= seg.start_jd + 0.075) & (t < seg.end_jd)
            if not mask.any():
                continue
            hits.setdefault(seg.target, np.full(len(t), np.inf))[mask] = (
                norm(predict(body, seg, t[mask], o[mask]) - los[mask]) * ARC
            )
        kernel.close()
    residual = np.stack(
        [np.sqrt(np.add.reduceat(err**2, start) / nights.n) for err in hits.values()]
    )
    best = np.argmin(residual, axis=0)
    print(
        body,
        len(hits),
        [
            (cut, (residual.min(axis=0) < cut).sum().item())
            for cut in (1, 5, 30, 120, 600)
        ],
    )
    with open(f"cache/matches{body}.csv", "w") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["start", "tag", "st", "mjd", "n", "mag", "body", "error", "next"]
        )
        for i, k in enumerate(best):
            row = nights[i]
            writer.writerow(
                [
                    row.start,
                    raw[row.start].tag.decode().strip(),
                    row.st.decode(),
                    round(row.t - 2400000.5, 4),
                    row.n,
                    round(float(row.mag), 1),
                    list(hits)[k],
                    round(residual[k, i], 3),
                    round(np.sort(residual[:, i])[1], 3),
                ]
            )


if __name__ == "__main__":
    check(int(sys.argv[1]))
