"""Compare the published JMRD258 positions to the frozen v1.0.0 orbit.

Run at the repository root with uv run --locked python orbit/jmrd258.py.
"""

import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.time import Time
from fetch import planets

ORBIT = Path(__file__).parent
EARLY = "eb61e440e661c0071d424055a27bac0bc2005eb7"
LATER = "7b146771687be70d3e6ec963a1f33cdf186f87d0"
DIGESTS = {
    EARLY: "2f6140a9e6bbc5be4636a1e3d22437b6937d97bf1b546eb9de35398d16c0db62",
    LATER: "9002fb2be48297f84d96935db181ec10eda4a36f7b76b2a6f1b77dbb62c6c0fa",
}
FROZEN = "04e69ba53eb09e3018ab8883952ee0175e940a49b0c6242f6ea1963d053e225d"


def measurements(revision):
    url = f"https://raw.githubusercontent.com/thunkii/jovian-moon-hunt/{revision}/data/astrometry/jmrd_all_combined.txt"
    with urlopen(url, timeout=60) as source:
        data = source.read()
    assert hashlib.sha256(data).hexdigest() == DIGESTS[revision]
    return {
        i: s
        for i, s in enumerate(data.decode().splitlines(), 1)
        if s[5:12] == "JMRD258"
    }


def main():
    planets()
    from verify import Fit, characterize, rms

    data = (ORBIT / "fits.json").read_bytes()
    assert hashlib.sha256(data).hexdigest() == FROZEN
    frozen = json.loads(data)["A"]
    state = np.array(frozen["jupiter_relative_icrf_au_day"])
    epoch = frozen["epoch_jd_tdb"]
    early = measurements(EARLY)
    later = measurements(LATER)
    old_lines = {s: i for i, s in early.items()}
    new = list(later.values())
    assert len(early) == 10 and len(new) == 11 and set(early.values()) <= set(new)

    # Evaluate at the time and observing site of each external record.
    external = Fit(new, epoch)
    residuals = external.residual(state)
    distances = np.linalg.norm(residuals, axis=1)
    original = (ORBIT / "A.mpc").read_text().splitlines()
    initial = Fit(original[:4], epoch)
    # Both Maunakea station codes refer to Subaru for these exposures.
    seconds = abs(external.times[:, None] - initial.times) * 86400
    shared = seconds.min(axis=1) < 1.0
    assert shared.sum() == 3
    rows = []
    for j, (ln, s) in enumerate(later.items()):
        t = Time(external.times[j], format="jd", scale="tdb").utc
        rows.append(
            {
                "line_dec16": old_lines.get(s, ""),
                "line_dec17": ln,
                "station": s[77:80],
                "utc": t.isot,
                "original_mpc_row": int(seconds[j].argmin() + 1) if shared[j] else "",
                "calc_minus_obs_east_arcsec": round(residuals[j, 0], 6),
                "calc_minus_obs_north_arcsec": round(residuals[j, 1], 6),
                "radial_arcsec": round(distances[j], 6),
            }
        )
    with (ORBIT.parent / "tables/jmrd258.csv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    # Keep one reduction per exposure. Use the 11 published JMRD258
    # measurements in place of the entire original 2003 block.
    combined = Fit(new + original[4:], epoch)
    fitted, errors = combined.solve(state, np.ones(len(combined.times), bool))
    report = {
        "source_commits": [EARLY, LATER],
        "original_fit_sha256": FROZEN,
        "frozen": {
            "n": len(new),
            "rms_arcsec": rms(distances),
            "max_arcsec": max(distances),
            "distinct_from_original_fit": int((~shared).sum()),
            "distinct_rms_arcsec": rms(distances[~shared]),
        },
        "separate_refit": dict(
            n=len(errors),
            span_days=np.ptp(combined.times),
            rms_arcsec=rms(errors),
            max_arcsec=max(errors),
            epoch_jd_tdb=epoch,
            jupiter_relative_icrf_au_day=fitted.tolist(),
            **characterize(fitted),
            residuals_east_north_arcsec=combined.residual(fitted).tolist(),
        ),
    }
    (ORBIT / "jmrd258.json").write_text(json.dumps(report, indent=2) + "\n")
    print(
        f"Frozen orbit, {len(new)} JMRD258 positions, RMS {rms(distances):.6f} arcsec, maximum {max(distances):.6f}"
    )
    print(f"Separate fit, {len(errors)} positions, RMS {rms(errors):.6f} arcsec")


if __name__ == "__main__":
    main()
