"""Reproduce the selected extensions to the two-season sweep.

We chose the extra tags after examining earlier observations.
All original measurements, including singletons, enter the separate IAS15 check.
"""

import json
from pathlib import Path

import numpy as np
from jove import Arc, indices, nights, norm, obs

HERE = Path(__file__).parent


def main():
    data = np.load("cache/results61059.npz")
    labels = json.loads((HERE / "seeds.json").read_text())
    all_tracks = Arc(nights.start)
    evidence = {}
    for name, candidate in labels.items():
        tags = candidate["tracks"]
        (row,) = data["fits"][np.all(data["tags"] == tags[:2], axis=1)]
        t = row[0]
        x = row[1:7]
        attempts = []
        for i, k in enumerate(tags[2:], 2):
            # Score the first position of every earlier track before adding this tag.
            err = norm(all_tracks.error(x, t, 0.6))

            def tag(j):
                return obs[nights.start[j]].tag.decode().strip()

            options = [int(j) for j in np.argsort(err) if tag(j) not in tags[:i]]
            positions = [j for j in options if tag(j) == k]
            fit = Arc(indices(tags[: i + 1]))
            x, rms = fit.solve(x, t, h=0.6, n=100)
            attempts.append(
                {
                    "add": k,
                    "forecast_error_arcsec": err[positions].tolist(),
                    "best_remaining": [[tag(j), err[j]] for j in options[:6]],
                    "postfit_rms": rms,
                }
            )
        evidence[name] = attempts
        print(
            name,
            [
                (a["add"], a["forecast_error_arcsec"], float(a["postfit_rms"]))
                for a in attempts
            ],
        )
    (HERE / "extensions.json").write_text(json.dumps(evidence, indent=2) + "\n")


if __name__ == "__main__":
    main()
