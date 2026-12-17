"""Generate a self-contained two-position blink test from the DECam reduction."""

import base64
import csv
import io
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from analysis import dog
from PIL import Image

HERE = Path(__file__).parent


def run():
    data = np.load(HERE / "decam.npz")
    scores = {k: float(dog(data[k])[60, 60]) for k in data.files}
    rows = list(csv.DictReader((HERE / "chile.csv").open()))
    center = np.array([[float(r["ra_deg"]), float(r["dec_deg"])] for r in rows[:2]])
    delta = (center[1] - center[0]) * [
        3600 * np.cos(np.deg2rad(center[:, 1].mean())),
        3600,
    ]
    info = {
        "east_north_arcsec": delta.tolist(),
        "separation_arcsec": float(np.linalg.norm(delta)),
        "center_scores": scores,
    }
    (HERE / "chile-check.json").write_text(json.dumps(info, indent=2) + "\n")
    panels = []
    for i, r in enumerate(rows[:2], 1):
        # Both images centered on the *first* fixed coordinate. Do not shift with the target.
        crop = dog(data[f"f{i}_pos1"])[34:87, 44:111]
        im = Image.fromarray(np.uint8(np.clip(65 + 29 * crop, 0, 255)))
        buf = io.BytesIO()
        im.save(buf, format="PNG")
        panels.append(
            {
                "png": base64.b64encode(buf.getvalue()).decode(),
                "time": datetime.fromtimestamp(
                    (float(r["mid_utc_mjd"]) - 40587) * 86400, UTC
                ).strftime("%H:%M:%S"),
                "scores": [round(scores[f"f{i}_pos{j}"], 2) for j in (1, 2)],
            }
        )
    args = {
        "images": panels,
        "positions": [[16.5, 26.5], list(np.array([16.5, 26.5]) - delta / 0.262)],
    }
    (HERE / "blink.html").write_text(
        (HERE / "blink.html.in").read_text().replace("INPUT_DATA", json.dumps(args))
    )
    print(info)


if __name__ == "__main__":
    run()
