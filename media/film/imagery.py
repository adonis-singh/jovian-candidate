"""Observatory images, the fitted track on the sky, and the two display stacks."""

import csv
import json
from pathlib import Path

import numpy as np
from analysis import dog, mad
from PIL import Image
from predict import path, predict
from scipy.ndimage import binary_dilation, gaussian_filter, map_coordinates

HERE = Path(__file__).parent
OBS = HERE.parents[1] / "orbit" / "recovery"


def contrast(x, sigma):
    sm = gaussian_filter(x, sigma)
    return (sm - np.median(sm)) / mad(sm)


def combine(frames, cal):
    # All crops are already centered at the *prediction*. There is no peak fitting.
    data = frames - np.median(frames, axis=(1, 2), keepdims=True)
    seeing = np.array([r["fwhm_px"] for r in cal])[:, None, None]
    scale = 10 ** (0.4 * (30 - np.array([r["zp_mag"] for r in cal])[:, None, None]))
    noise = np.array([mad(x) for x in data])[:, None, None]
    # Reject very bright stars and bleed, with the same rule at all positions.
    good = np.stack(
        [
            ~binary_dilation(contrast(im, w / 2.35) > 8, iterations=round(1.5 * w))
            for im, w in zip(data, seeing[:, 0, 0], strict=True)
        ]
    )
    weight = good / (seeing * scale * noise) ** 2
    num = (weight * scale * data).cumsum(0)
    den = weight.cumsum(0)
    mean = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    sigma = np.median(seeing) / 2.35482

    def display(a):
        return [tone(contrast(x, sigma)) for x in a]

    return display(data), display(mean)


def tone(x):
    # Monochrome, linear in local contrast up to display clipping.
    return Image.fromarray(np.uint8(np.clip(32 + x * 36, 3, 255)))


def tracks(z, times, spline):
    # Same tangent plane for Sep 3, 4 and 5, north up. All three are real frames.
    a = [np.where(z["id"] == q)[0].item() for q in ["1332631", "1332806", "1332977"]]
    sky = z["sky"][a]
    scale = np.array([np.cos(np.deg2rad(sky[:, 1].mean())), 1]) * 3600 / 0.186
    pos = -(sky - sky[0]) * scale
    y, x = np.mgrid[-40:72, -79:33]
    grid = np.dstack((x, y))
    images = []
    for i, point in zip(a, pos, strict=True):
        off = ((grid - point) * -0.186) @ z["basis"][i]
        xy = z["xy"][i]
        px = off + xy - np.rint(xy) + [90, 100]
        patch = z["patch"][i]
        assert (px >= 0).all() and (px < np.array(patch.shape[::-1]) - 1).all()
        im = map_coordinates(patch, px[:, :, ::-1].transpose(2, 0, 1), order=1)
        images.append(tone(dog(im) * 1.12))
    t = z["t"][a]
    sample = np.sort(np.r_[np.linspace(t[0], t[-1], times), t[1]])
    curve = -(predict(spline, sample, "T14") - sky[0]) * scale
    idx = np.searchsorted(sample, t)
    assert np.abs(curve[idx] - pos).max() < 0.001
    return images, (curve + [79.5, 40.5]) / 112, idx


def load():
    cal = json.loads((HERE / "calibration.json").read_text())
    review = json.loads((OBS / "neon/clean_confirm_and_refit.json").read_text())[
        "clean_stacks"
    ]
    cfht = np.load(OBS / "comparison.npz")
    dec = np.load(OBS / "decam.npz")
    with (OBS / "chile.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    ids = [
        i + 1
        for i, r in enumerate(rows)
        if r["image"] in review["2017_Mar_clean4"]["frame_ids"]
    ]
    assert ids == [1, 2, 6, 11]
    assert [s + "p" for s in cfht["ids"]] == review["2011_Sep_all7"]["frame_ids"]
    output = {}
    for name, key, frames in [
        ("hawaii", "2011_Sep_all7", np.stack([cfht["stamps"][j, j] for j in range(7)])),
        ("chile", "2017_Mar_clean4", np.stack([dec[f"f{i}_pos{i}"] for i in ids])),
    ]:
        records = [cal[k] for k in review[key]["frame_ids"]]
        output[name] = (*combine(frames, records), [r["utc_mid_iso"] for r in records])
    spline = path()
    output["sky"] = tracks(np.load(OBS / "cfht.npz"), 401, spline)
    # First two DECam stamps use the first frame's sky position in BOTH images.
    t = np.array([float(r["mid_utc_mjd"]) for r in rows[:2]])
    rd = predict(spline, np.linspace(*t, 81), "807")
    curve = -(rd - rd[0]) * [np.cos(np.deg2rad(rd[:, 1].mean())), 1] * 3600 / 0.262
    assert abs(np.linalg.norm(curve[-1]) - 35.83) < 0.05
    output["pair"] = (
        [tone(dog(dec[f"f{i}_pos1"]) * 1.25).crop((13, 1, 121, 109)) for i in (1, 2)],
        (curve + [47.5, 59.5]) / 108,
        [0, 80],
    )
    wide = np.load(HERE / "field.npz")["wide"].astype("f4") / 64
    sm = gaussian_filter(wide, 1.35)
    sm -= gaussian_filter(sm, 26)
    output["wide"] = Image.fromarray(
        np.uint8(np.clip(16 + 42 * np.arcsinh(sm * 1.6), 2, 255))
    )
    return output
