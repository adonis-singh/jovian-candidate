from collections import Counter

import numpy as np
from scipy.interpolate import CubicSpline
from sky import ARC, C, axes, dot, earth, norm, observations, planet, tracks, unit

rows = tracks()
obs = observations()
g = np.arange(2447880.0, 2461500.0, 0.5)
e = CubicSpline(g, earth(g))


def view(p, t):
    v = p(t) - e(t)
    v = p(t - norm(v) / C) - e(t)
    return v / norm(v)[:, None], norm(v)


for body, radius, mu in [
    (5, 0.36, 0.000955),
    (6, 0.44, 0.000286),
    (7, 0.48, 0.00004365),
    (8, 0.78, 0.0000515),
]:
    p = CubicSpline(g, planet(body, g))
    q = rows[
        (rows.span > 0.02)
        & (rows.rms < 1.5)
        & (np.hypot(rows.vx, rows.vy) < 70 / body * 3)
    ]
    u = unit(q.ra, q.dec)
    v, d = view(p, q.t)
    sep = norm(u - v) * d
    ii = sep < radius
    a, b = axes(q.ra[ii], q.dec[ii])
    x = q[ii]
    dv = (view(p, x.t + 0.01)[0] - view(p, x.t - 0.01)[0]) * ARC / 0.48
    rx = x.vx - dot(a, dv)
    ry = x.vy - dot(b, dv)
    r = sep[ii]
    speed = np.hypot(rx, ry)
    limit = 0.0172021 * np.sqrt(2 * mu / r) * ARC / d[ii] / 24
    keep = speed < limit + 1.5 / d[ii] + 0.35 / x.span
    print(body, "all", len(x), "pass", sum(keep), Counter(x.st[keep]).most_common(10))
    with open(f"cache/{body}.tsv", "w") as f:
        for i in np.argsort(x.t):
            if not keep[i]:
                continue
            j = x[i]
            print(
                j.st.decode(),
                obs[j.start].tag.decode().strip(),
                round(j.t - 2400000.5, 4),
                j.n,
                round(float(j.span), 2),
                round(r[i], 4),
                round(speed[i], 2),
                round(limit[i], 2),
                round(float(j.mag), 1),
                round(float(j.rms), 2),
                j.start,
                sep="\t",
                file=f,
            )
