"""Cross-check every archived direction with each of JPL's irregular-moon trajectories."""

import csv
import json

import numpy as np
from jplephem.spk import SPK
from verify import ARC, AU, DE, HERE, C, parse


def errors(lines):
    rx, o, sky = parse(lines)
    ra, dec = sky.T
    unit = np.column_stack(
        [np.cos(ra) * np.cos(dec), np.sin(ra) * np.cos(dec), np.sin(dec)]
    )
    offsets = {}
    for file in ("jup347", "jup348", "jup349"):
        kernel = SPK.open(f"cache/{file}.bsp")
        for segment in kernel.segments:
            if segment.center != 5:
                continue
            tau = rx - 0.03
            use = (tau >= segment.start_jd) & (tau < segment.end_jd)
            if not np.any(use):
                continue
            tau = tau[use]
            for _ in range(3):
                r = (DE[0, 5].compute(tau) + segment.compute(tau)).T / AU - o[use]
                d = np.linalg.norm(r, axis=1)
                tau = rx[use] - d / C
            diff = np.linalg.norm(unit[use] - r / d[:, None], axis=1)
            offsets.setdefault(segment.target, np.full(len(lines), np.nan))[use] = (
                2 * ARC * np.arcsin(diff / 2)
            )
        kernel.close()
    assert len(offsets) == 108 and np.isfinite(list(offsets.values())).all()
    return offsets


def main():
    rows = {k: (HERE / f"{k}.mpc").read_text().splitlines() for k in ["A", "control"]}
    status = json.loads((HERE / "priority/wamo.json").read_text())
    lookup = {r["obs80"]: r for group in ("exact", "ctrl") for r in status[group]}
    with (HERE / "crosscheck.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(
            [
                "candidate",
                "tag",
                "stn",
                "date_utc",
                "wamo_status",
                "iau_desig",
                "obsid",
                "nearest_jpl_id",
                "sep_arcsec",
            ]
        )
        for name, lines in rows.items():
            hits = errors(lines)
            for i, line in enumerate(lines):
                key = min(hits, key=lambda k: hits[k][i])
                attrs = lookup[line]
                out.writerow(
                    [
                        name,
                        line[5:12].strip(),
                        line[77:],
                        line[15:32].strip(),
                        attrs["status"],
                        attrs["iau_desig"],
                        attrs["obsid"],
                        key,
                        f"{hits[key][i]:.4f}",
                    ]
                )
            print(
                name,
                len(lines),
                sum(r in lookup for r in lines),
                np.min(list(hits.values())),
                np.max(np.min(list(hits.values()), axis=0)),
            )


if __name__ == "__main__":
    main()
