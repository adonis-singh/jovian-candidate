"""Exploratory offset controls on one image per UTC night. No recentring."""

import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from pixels import filtered, stack

HERE = Path(__file__).parent


def nights():
    for name in ["spring", "summer", "cfht"]:
        z = np.load(HERE / f"{name}.npz")
        for d in np.unique(z["date"]):
            mask = z["date"] == d
            images = np.stack(
                [
                    filtered(s, p, b[0, 0] > 0, True)
                    for s, p, b in zip(
                        z["patch"][mask], z["xy"][mask], z["basis"][mask], strict=True
                    )
                ]
            )
            yield d, stack(images)[::-1, :][20:-20, 20:-20]


def controls(arr):
    med = np.median(arr, axis=0)
    out = {}
    for name, mask in [
        ("positive_every_night", np.all(arr > 0, axis=0)),
        ("median_at_least_as_high", med >= med[70, 70]),
    ]:
        pts = np.argwhere(mask) - 70
        out[name] = {
            "count": len(pts),
            "max_radius_px": float(np.linalg.norm(pts, axis=1).max()),
            "offsets_yx": pts.tolist(),
        }
    out["center_median"] = float(med[70, 70])
    out["positions"] = med.size
    out["nights"] = len(arr)
    out["center_scores"] = arr[:, 70, 70].tolist()
    return out


def draw(dates, arr):
    im = Image.new("RGB", (1260, 991), "#0c1521")
    ctx = ImageDraw.Draw(im)

    def label(x, y, s, size=21, ink="#edf2fb"):
        ctx.text(
            (x, y),
            s,
            font=ImageFont.truetype("LiberationSans-Regular.ttf", size),
            fill=ink,
        )

    def plot(x, y, a, side, marks):
        # Only the central 31 pixels across. Show the fixed comparison radius
        # on the combined image. Same linear intensity scale for all nights.
        img = Image.fromarray(np.uint8(np.clip(56 + 36 * a[55:86, 55:86], 0, 255)))
        im.paste(img.resize((side, side), Image.Resampling.BICUBIC), (x, y))
        r = side / 2
        for sign in [-1, 1]:
            for dx, dy in [(1, 0), (0, 1)]:
                ctx.line(
                    (
                        x + r + dx * r * sign * 0.40,
                        y + r + dy * r * sign * 0.40,
                        x + r + dx * r * sign * 0.62,
                        y + r + dy * r * sign * 0.62,
                    ),
                    width=2 if marks else 1,
                    fill="#ffc659",
                )

    label(26, 18, "Candidate A on 16 nights outside the orbit fit", 34)
    label(
        26,
        68,
        "We centered each image on the original prediction and gave each night equal weight.",
        22,
        "#bbccda",
    )
    for i, (date, a) in enumerate(zip(dates, arr, strict=True)):
        x = 26 + 164 * (i % 4)
        y = 118 + 196 * (i // 4)
        plot(x, y, a, 152, False)
        label(x, y + 156, date, 18)
    plot(707, 118, np.median(arr, axis=0), 526, True)
    label(707, 655, "Median of all 16 nights", 26)
    label(707, 703, "All 16 scores at the prediction were positive.", 21)
    label(707, 735, "Brighter stars can dominate individual images.", 21)
    label(707, 767, "Nearby pixels share much of the same light.", 21)
    label(707, 817, "31 pixels across, about 5.8 arcseconds", 19, "#bbccda")
    label(707, 846, "North up, east left, approximate chip orientation", 19, "#bbccda")
    label(
        26,
        933,
        "CFHT MegaPrime   /   58 exposures   /   CADC   /   Gaia DR3 registration   /   background-filtered images",
        20,
        "#bbccda",
    )
    im.save(HERE / "persistence.png")


if __name__ == "__main__":
    dates, arr = zip(*nights(), strict=True)
    arr = np.array(arr)
    stats = controls(arr)
    stats["dates"] = list(dates)
    (HERE / "persistence.json").write_text(json.dumps(stats, indent=2) + "\n")
    draw(dates, arr)
