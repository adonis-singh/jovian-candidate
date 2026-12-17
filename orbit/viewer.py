"""Generate the offline Jupiter-centered trajectory viewer."""

import json
from pathlib import Path

import numpy as np
from verify import AU, integrate, model, parse

HERE = Path(__file__).parent


def make():
    data = json.loads((HERE / "fits.json").read_text())
    out = {}
    for key, item in data.items():
        lines = (HERE / f"{key}.mpc").read_text().splitlines()
        epoch = item["epoch_jd_tdb"]
        x = item["jupiter_relative_icrf_au_day"]
        t, _, _ = parse(lines)
        days = np.linspace(t.min(), t.max(), int(np.ceil(np.ptp(t) / 3)) + 1)
        p = integrate(model(epoch), x, days - epoch)[:, :3] * AU / 1e6
        eps = np.radians(23.4392911)
        c, s = np.cos(eps), np.sin(eps)
        ecliptic = np.column_stack(
            [p[:, 0], p[:, 1] * c + p[:, 2] * s, p[:, 2] * c - p[:, 1] * s]
        )
        groups = np.split(t, np.flatnonzero(np.diff(t) > 150) + 1)
        out[key] = {
            "path": np.round(ecliptic, 4).tolist(),
            "start": t.min(),
            "end": t.max(),
            "observations": [int(np.argmin(abs(days - g.mean()))) for g in groups],
            "n": item["n"],
            "rms": round(item["rms_arcsec"], 3),
            "inc": round(item["inclination_deg"], 1),
            "period": round(item["kepler_days"]),
        }
    template = (HERE / "viewer.html.in").read_text()
    (HERE / "jupiter.html").write_text(
        template.replace("ORBIT_DATA", json.dumps(out, separators=(",", ":")))
    )


if __name__ == "__main__":
    make()
