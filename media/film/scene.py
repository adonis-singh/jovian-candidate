"""Film graphics. NASA/JPL/Space Science Institute, Cassini PIA07782."""

import hashlib
import json
from functools import lru_cache
from math import cos, pi, sin
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from PIL import Image, ImageDraw, ImageFilter, ImageFont

HERE = Path(__file__).parent
CACHE = Path("cache/film")
W, H = 1080, 1350
BG = (6, 10, 16)
WHITE = (249, 247, 240)
GREY = (179, 192, 207)
GOLD = (255, 199, 92)
MINT = (108, 232, 210)
R = Image.Resampling


def ramp(t, a, b):
    v = max(0, min(1, (t - a) / (b - a)))
    return v * v * (3 - 2 * v)


@lru_cache(maxsize=60)
def font(size, style):
    if style == "mono":
        return ImageFont.truetype(
            "/usr/share/fonts/TTF/JetBrainsMonoNerdFont-Regular.ttf", size
        )
    return ImageFont.truetype("/usr/share/fonts/inter/Inter.ttc", size, index=style)


def text(im, x, y, s, size, col=WHITE, style=30, anchor="lm"):
    draw = ImageDraw.Draw(im)
    f = font(size, style)
    box = draw.textbbox((x, y), s, font=f, anchor=anchor)
    if box[0] < 0 or box[2] > W:
        raise ValueError((s, box))
    draw.text((x, y), s, font=f, fill=col, anchor=anchor)


def cross(im, x, y, r=70, alpha=1, col=GOLD):
    layer = Image.new("RGBA", (W, H))
    d = ImageDraw.Draw(layer)
    for dx, dy in [(1, 0), (0, 1), (-1, 0), (0, -1)]:
        pts = [(x + dx * v * r, y + dy * v * r) for v in (1, 1.43)]
        d.line(pts, fill=(*BG, int(205 * alpha)), width=9)
        d.line(pts, fill=(*col, int(255 * alpha)), width=5)
    im.paste(layer, mask=layer.getchannel("A"))


@lru_cache
def space():
    # A quiet illustrative backdrop, used only in the model and credits.
    rng = np.random.default_rng(42)
    a = Image.new("RGB", (W, H), BG)
    b = ImageDraw.Draw(a)
    for x, y, z in rng.random((1050, 3)):
        l = int(17 + 117 * z**7)
        b.ellipse(
            (W * x, H * y, W * x + 1 + 1.5 * z, H * y + 1 + 1.5 * z),
            fill=(l, l + 5, l + 12),
        )
    return a.filter(ImageFilter.GaussianBlur(0.52))


@lru_cache
def globe():
    file = CACHE / "map.jpg"
    if not file.exists():
        urlretrieve(
            "https://images-assets.nasa.gov/image/PIA07782/PIA07782~orig.jpg", file
        )
    assert (
        hashlib.sha256(file.read_bytes()).hexdigest()
        == "337781c2ca209f62b209b34b9a6646f7d3cf30d3d1c8e8a3f9ed13e3554d389f"
    )
    with Image.open(file) as im:
        tex = np.array(im.convert("RGB"))
    # Orthographic projection of an oblate rotating globe with a tilted pole.
    rr = 693
    v = (np.arange(2 * rr, dtype="f4") + 0.5 - rr) / rr
    xx, yy = np.meshgrid(v, v)
    angle = -0.23
    x = xx * cos(angle) + yy * sin(angle)
    y = (-xx * sin(angle) + yy * cos(angle)) / 0.935
    z = np.sqrt(np.clip(1 - x * x - y * y, 0, 1))
    u = np.arctan2(x, z) / (2 * pi) * 3600
    lat = np.rint(900 + np.arcsin(np.clip(y, -1, 1)) * 1800 / pi).astype("i4")
    # Illuminate from the upper left. Darken the limb and keep cloud detail.
    light = np.clip(-0.59 * xx - 0.55 * yy + 0.59 * z, 0, 1)
    shade = (0.046 + 1.04 * light**0.62) * z**0.24
    rim = (1 - z) ** 5 * light**0.6
    alpha = Image.fromarray(np.uint8(np.clip(z * 18, 0, 1) * 255))
    return tex, u, lat, shade, rim, alpha


def planet(t):
    tex, u, lat, shade, rim, alpha = globe()
    # The map wraps around a fixed latitude grid. Rotation is illustrative.
    lon = (u + 3600 * (0.384 - 0.038 * t)) % 3600
    ix = np.minimum(lon.astype("i4"), 3599)
    a = tex[lat, ix].astype("f4")
    b = tex[lat, ix + 1].astype("f4")
    rgb = a + (b - a) * (lon - ix)[..., None]
    grey = rgb.mean(axis=2)
    rgb = (rgb - grey[..., None]) * 1.38 + grey[..., None]
    rgb = (
        rgb * shade[..., None] * np.array([1.13, 1.02, 0.92], dtype="f4")
        + rim[..., None] * 145
    )
    im = Image.fromarray(np.uint8(np.clip(rgb, 0, 255)))
    im.putalpha(alpha)
    return im


@lru_cache
def elements():
    raw = (HERE.parents[1] / "orbit" / "jupiter.html").read_text().split("const data=", 1)[1]
    track = json.JSONDecoder().raw_decode(raw)[0]["A"]
    return np.array(track["path"]), track["observations"]


def opening(t):
    im = space().copy()
    move = ramp(t, 2.4, 4.7)
    r = round((790 - 65 * min(t, 2.4)) * (1 - move) + 19 * move)
    cx = int(570 + 58 * move)
    cy = int((1140 - 65 * t) * (1 - move) + 690 * move)
    if r > 21:
        disc = planet(t).resize((r * 2, r * 2), R.BILINEAR)
        im.paste(disc, (cx - r, cy - r), disc.getchannel("A"))
    if t < 3.75:
        a = 1 - ramp(t, 2.9, 3.75)
        top = im.copy()
        y = int(163 - 19 * t - 98 * move)
        text(top, 65, y, "Jupiter moon", 112, WHITE, 30)
        text(top, 58, y + 149, "candidate", 146, GOLD, 32)
        text(top, 66, 1257, "Cassini map   ·   NASA / JPL / SSI", 31, WHITE, 10)
        im = Image.blend(im, top, a)
    if t < 3.55:
        return im
    drawing = im.copy()
    # View rotates to ecliptic north while the integrated ephemeris is traced.
    motion = ramp(t, 3.55, 4.57)
    angle = (1 - motion) * 1.13
    orbit, obs = elements()
    q = orbit.copy()
    q[:, 1] = orbit[:, 1] * cos(angle) + orbit[:, 2] * sin(angle)
    xy = q[:, :2] * [17.45, -17.45] * (1 + 1.7 * (1 - motion)) + [628, 690]
    f = np.interp(
        t,
        [3.55, 4.55, 7.45, 8.5, 9.15],
        [0, 0.057, obs[1] / (len(xy) - 1), obs[2] / (len(xy) - 1), 1],
    )
    n = round(f * (len(xy) - 1))
    k = 2
    layer = Image.new("RGBA", (W * k, H * k))
    d = ImageDraw.Draw(layer)
    for j in (10, 20, 30):
        radius = 17.45 * j
        d.ellipse(
            (
                (628 - radius) * k,
                (690 - radius * cos(angle)) * k,
                (628 + radius) * k,
                (690 + radius * cos(angle)) * k,
            ),
            outline=(52, 65, 84),
            width=2,
        )
    points = list(map(tuple, xy * k))
    d.line(points, fill=(57, 75, 92), width=3)
    d.line(points[: n + 1], fill=(139, 179, 210), width=4)
    d.line(points[max(n - 80, 0) : n + 1], fill=GOLD, width=7)
    layer = layer.resize(im.size, R.LANCZOS)
    drawing.paste(layer, mask=layer.getchannel("A"))
    pen = ImageDraw.Draw(drawing)
    if r <= 21:
        pen.ellipse((cx - 16, cy - 16, cx + 16, cy + 16), fill=(230, 197, 158))
        text(drawing, cx, cy + 57, "Jupiter", 34, WHITE, 10, "mm")
    for index, name, dx, dy in zip(
        obs,
        ["2003", "2021", "2024", "2026"],
        [-45, -133, 62, 20],
        [50, 32, -51, -69],
        strict=True,
    ):
        if index > n:
            continue
        x, y = xy[index]
        pen.ellipse((x - 13, y - 13, x + 13, y + 13), fill=GOLD, outline=BG, width=3)
        if motion > 0.97:
            x0, y0 = x + dx, y + dy
            pen.rounded_rectangle(
                (x0 - 50, y0 - 23, x0 + 50, y0 + 23), radius=6, fill=BG
            )
            text(drawing, x0, y0, name, 35, GOLD, 12, "mm")
    x, y = xy[n]
    pen.ellipse((x - 11, y - 11, x + 11, y + 11), fill=(255, 231, 174))
    # Clear the moving linework under the two captions during the pullback.
    if motion < 1:
        drawing.paste(space().crop((0, 0, W, 208)), (0, 0))
        drawing.paste(space().crop((0, 1195, W, H)), (0, 1195))
    text(drawing, 55, 90, "Codex linked 16 sightings", 70)
    text(drawing, 55, 162, "across 23 years.", 70)
    text(drawing, 54, 1233, "Orbit model   ·   Jupiter enlarged", 34, GREY, 10)
    text(drawing, W - 54, 1233, str(int(2003.10 + 22.96 * f)), 48, WHITE, "mono", "rm")
    return Image.blend(im, drawing, ramp(t, 4.1, 4.7))
