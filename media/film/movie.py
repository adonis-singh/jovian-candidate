"""Build the X film locally. See METHODS.md for the command and provenance."""

import argparse
import subprocess
from datetime import datetime
from functools import lru_cache

import numpy as np
from imagery import load
from PIL import Image, ImageDraw
from scene import (
    BG,
    CACHE,
    GOLD,
    GREY,
    MINT,
    WHITE,
    H,
    R,
    W,
    cross,
    opening,
    ramp,
    text,
)
from sound import mix

FPS = 24
DURATION = 36
OUT = CACHE / "launch.mp4"


@lru_cache
def archive():
    return load()


def canvas():
    return Image.new("RGB", (W, H), BG)


def focus(im, side, center=(0.5, 0.5), width=1):
    a = im.width * width
    x, y = center[0] * im.width, center[1] * im.height
    return im.resize(
        (side, side),
        R.BICUBIC,
        box=(
            max(0, x - a / 2),
            max(0, y - a / 2),
            min(im.width, x + a / 2),
            min(im.height, y + a / 2),
        ),
    )


def header(im, overline, lines):
    text(im, 56, 86, overline, 34, MINT, "mono")
    for i, line in enumerate(lines):
        text(im, 52, 182 + i * 71, line, 64, WHITE, 30)


def shade(im, top, bottom):
    # Legibility gradients only over the margins of the full-field shot.
    y = np.arange(H)
    v = np.interp(
        y,
        [0, top * 0.6, top, H - bottom, H - bottom * 0.45, H - 1],
        [0.96, 0.79, 0, 0, 0.81, 0.97],
    )
    dark = Image.fromarray(np.uint8(v * 255)[:, None]).resize((W, H))
    im.paste(BG, (0, 0, W, H), dark)


def field(t):
    # Continuous camera zoom into the Sep 3 exposure. Then cut to the
    # filtered, wider-on-the-left September sequence at the same plate scale.
    z = ramp(t, 0.55, 3.55)
    im = canvas()
    a = archive()["wide"]
    frac = np.exp(np.log(112 * 0.186 / (a.width * 0.185)) * z)
    center = np.array([0.5, 0.5]) + frac * z * np.array(
        [(0.5 - 79.5 / 112), (0.5 - 40.5 / 112)]
    )
    im.paste(focus(a, 1080, center, frac), (0, 135))
    shade(im, 385, 295)
    header(
        im,
        "HAWAII   /   CFHT   /   2011",
        ["We tested the orbit on", "11 more images."],
    )
    x, y = (np.array([0.5, 0.5]) - center) * 1080 / frac + [540, 675]
    cross(im, x, y, 49 + 33 * z)
    text(im, 56, 1250, "Predicted position", 40, GOLD, 12)
    text(im, W - 56, 1250, "03 SEP", 36, GREY, "mono", "rm")
    return im


def draw_path(im, p, pts):
    # Dashed model curve, never positions interpolated from image detections.
    region = Image.new("RGBA", (W * 2, H * 2))
    pen = ImageDraw.Draw(region)
    dist = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    for start in np.arange(0, dist[-1], 33):
        d = np.linspace(start, min(start + 18, dist[-1]), 14)
        q = np.column_stack([np.interp(d, dist, axis) for axis in pts.T])
        q = q[np.linalg.norm(q - p, axis=1) > 88]
        if len(q) > 1:
            xy = list(map(tuple, q * 2))
            pen.line(xy, fill=(5, 8, 12, 204), width=14, joint="curve")
            pen.line(xy, fill=GOLD, width=7, joint="curve")
    x, y = p * 2
    for radius, col, width in [(159, BG, 16), (156, GOLD, 9)]:
        pen.ellipse(
            (x - radius, y - radius, x + radius, y + radius), outline=col, width=width
        )
    overlay = region.resize(im.size, R.LANCZOS)
    im.paste(overlay, mask=overlay.getchannel("A"))


@lru_cache
def exposure(hawaii, i):
    images, curve, idx = archive()["sky" if hawaii else "pair"]
    im = canvas()
    im.paste(focus(images[i], 1080), (0, 135))
    shade(im, 345, 195)
    if hawaii:
        text(im, 56, 82, "HAWAII   /   CFHT", 34, MINT, "mono")
        text(im, 54, 170, f"{3 + i} September 2011", 63)
        text(im, 56, 1262, "Predicted sky path", 41, GOLD, 12)
        text(
            im,
            W - 56,
            1262,
            ("10:49", "13:02", "13:35")[i] + " UTC",
            36,
            GREY,
            "mono",
            "rm",
        )
    else:
        text(im, 56, 82, "CHILE   /   DECAM   /   23 MAR 2017", 34, MINT, "mono")
        text(im, 54, 170, "32 minutes apart", 64)
        text(im, 56, 1262, "Predicted motion", 41, GOLD, 12)
        text(
            im,
            W - 56,
            1262,
            ("06:02:18", "06:34:29")[i] + " UTC",
            36,
            GREY,
            "mono",
            "rm",
        )
    pts = curve * 1080 + [0, 135]
    draw_path(im, pts[idx[i]], pts)
    return im


def sequence(hawaii, t):
    # Discrete cuts between registered exposures at their actual times.
    if hawaii:
        i = min(2, int(t / 1.25))
    else:
        i = int(t / 0.875) % 2
    return exposure(hawaii, i)


@lru_cache
def plates(key):
    separate, stacks, utc = archive()[key]

    def crop(a):
        return focus(a, 468, width=53 / 97).convert("RGB")

    return list(map(crop, separate)), list(map(crop, stacks)), utc


@lru_cache
def stack_frame(key, n):
    single, maps, dates = plates(key)
    count = len(dates)
    im = canvas()
    place = (
        "HAWAII   /   CFHT   /   2011"
        if key == "hawaii"
        else "CHILE   /   DECAM   /   2017"
    )
    header(
        im,
        place,
        ["We lined up the predictions", "and stacked the images."]
        if key == "hawaii"
        else ["We repeated the test", "with four Chilean images."],
    )
    for j, (img, caption) in enumerate(
        [(single[n - 1], "Single exposure"), (maps[n - 1], f"Stack   {n} / {count}")]
    ):
        x = 54 + 504 * j
        text(im, x, 381, caption, 42, WHITE if j == 0 else GOLD, 12)
        im.paste(img, (x, 437))
        cross(im, x + 234, 671, 73)
    gap = 10
    size = min(194, (972 - gap * (count - 1)) // count)
    l = (W - count * size - (count - 1) * gap) // 2
    for j, a in enumerate(single):
        x = l + (size + gap) * j
        thumb = a.resize((size, size), R.LANCZOS)
        if j >= n:
            thumb = Image.blend(Image.new("RGB", thumb.size, BG), thumb, 0.38)
        im.paste(thumb, (x, 978))
        if j == n - 1:
            ImageDraw.Draw(im).rectangle(
                (x - 3, 975, x + size + 2, 980 + size), outline=WHITE, width=4
            )
    date = datetime.fromisoformat(dates[n - 1])
    text(im, 53, 1262, date.strftime("%d %b   %H:%M UTC").upper(), 34, GREY, "mono")
    text(im, 1026, 1262, "Filtered images", 34, GREY, 10, "rm")
    return im


def stack(key, t):
    count = 7 if key == "hawaii" else 4
    step = 0.625 if key == "hawaii" else 0.875
    n = min(count, 1 + int(t / step))
    im = stack_frame(key, n).copy()
    s = min(194, (972 - 10 * (count - 1)) // count)
    l = (W - count * s - (count - 1) * 10) // 2
    d = ImageDraw.Draw(im)
    progress = min(count, (n - 1) + ramp(t - (n - 1) * step, 0, 0.32))
    d.line(
        (l, 996 + s, l + max(0, int((s + 10) * progress) - 10), 996 + s),
        fill=GOLD,
        width=5,
    )
    return im


def result(t):
    im = canvas()
    header(
        im,
        "HAWAII   /   CHILE",
        ["Both stacks show a faint spot", "near the predicted position."],
    )
    for j, (key, label, name) in enumerate(
        [("hawaii", "Hawaii", "7 exposures"), ("chile", "Chile", "4 exposures")]
    ):
        x = 44 + j * 504
        side = 488
        text(im, x, 375, label, 46, WHITE, 12)
        text(im, x + side - 18, 375, ("2011", "2017")[j], 37, GREY, "mono", "rm")
        a = archive()[key][1][-1]
        im.paste(focus(a, side, width=(61 - 13 * ramp(t, 0, 4)) / 97), (x, 429))
        cross(im, x + side / 2, 429 + side / 2, 71, ramp(t, 0.3, 0.75))
        text(im, x, 974, name, 36, GREY, 10)
    ImageDraw.Draw(im).line((46, 1042, 1034, 1042), fill=(59, 73, 90), width=2)
    text(im, 49, 1124, "The candidate is unconfirmed.", 54, GOLD)
    text(im, 50, 1234, "Filtered telescope data   ·   CFHT and NOIRLab", 32, GREY, 10)
    return im


def render(t):
    if t < 10:
        return opening(t)
    if t < 13.5:
        return Image.blend(field(t - 10), exposure(True, 0), ramp(t, 13.16, 13.5))
    if t < 17.25:
        return sequence(True, t - 13.5)
    if t < 22.5:
        return stack("hawaii", t - 17.25)
    if t < 26:
        return sequence(False, t - 22.5)
    if t < 30.5:
        return stack("chile", t - 26)
    return Image.blend(result(t - 30.5), canvas(), ramp(t, 35.42, 36))


def sheet():
    samples = [
        0,
        2.4,
        3.8,
        5.6,
        8.2,
        9.7,
        10.2,
        11.8,
        12.9,
        13.6,
        15,
        16.3,
        17.4,
        18.3,
        20,
        22,
        22.7,
        23.5,
        26.2,
        27,
        28,
        30,
        31,
        34,
    ]
    im = Image.new("RGB", (4 * 270, 6 * 338))
    for j, t in enumerate(samples):
        im.paste(
            render(t).resize((270, 338), R.LANCZOS), (270 * (j % 4), 338 * (j // 4))
        )
    im.save(CACHE / "sheet.jpg", quality=95)


def encode():
    wav = CACHE / "music.wav"
    mix(wav, DURATION)
    cmd = [
        "ffmpeg",
        "-v",
        "error",
        "-y",
        "-f",
        "rawvideo",
        "-pix_fmt",
        "rgb24",
        "-s",
        f"{W}x{H}",
        "-r",
        str(FPS),
        "-i",
        "-",
        "-i",
        str(wav),
        "-c:a",
        "aac",
        "-b:a",
        "160k",
        "-c:v",
        "libx264",
        "-threads",
        "4",
        "-preset",
        "fast",
        "-crf",
        "16",
        "-pix_fmt",
        "yuv420p",
        "-movflags",
        "+faststart",
        str(OUT),
    ]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as pipe:
        for i in range(FPS * DURATION):
            im = render(i / FPS)
            if i == 0:
                im.save(OUT.with_suffix(".png"))
            if not i % (FPS * 4):
                print(f"{i // FPS} s", flush=True)
            pipe.stdin.write(im.tobytes())
        pipe.stdin.close()
        if pipe.wait():
            raise RuntimeError("ffmpeg failed")


if __name__ == "__main__":
    CACHE.mkdir(parents=True, exist_ok=True)
    opt = argparse.ArgumentParser()
    opt.add_argument("--sheet", action="store_true")
    if opt.parse_args().sheet:
        sheet()
    else:
        encode()
