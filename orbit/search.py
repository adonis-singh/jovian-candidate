import sys

import numpy as np
from jove import Arc, elements, ids, obs, prop
from sky import ARC, dot, norm


def cloud(A):
    # Parameterize by distance offset at the first track's midpoint and its radial speed.
    z, v = np.meshgrid(np.linspace(-0.19, 0.19, 151), np.linspace(-0.0021, 0.0021, 161))
    x0 = A.guess(0, 0)
    initial = (
        x0
        + z.reshape(-1, 1) * (A.guess(1, 0) - x0)
        + v.reshape(-1, 1) * (A.guess(0, 1) - x0)
    )
    a, e, _i = elements(initial).T
    return initial[(a > 0.043) & (a < 0.239) & (e < 0.65) & (a * (1 - e) > 0.035)]


def get_arcs(lower, upper, days=0.6):
    out = {}
    for k, j in ids.items():
        ix = [i for i in j if lower < obs[i].t - 2400000.5 < upper]
        if len(ix) < 3 or np.ptp(obs[ix].t) < days:
            continue
        out[k] = Arc(np.array(sorted(ix, key=lambda i: obs[i].t)))
    return out


def test(group1, group2):
    # Propagate each sample once, then evaluate the short arcs locally.
    epoch = np.mean([v.t0 for v in group2.values()])
    out = []
    for i, (tag, A) in enumerate(group1.items()):
        init = cloud(A)
        if not len(init):
            continue
        st = prop(init, A.t0, np.array([epoch]), 3.5)[:, 0]
        for tag2, B in group2.items():
            r = B.j + st[:, None, :3] + st[:, None, 3:] * (B.t - epoch)[None, :, None]
            err = np.stack((dot(r, B.e), dot(r, B.n)), axis=2) * ARC / B.d[:, None]
            pos = norm(err.mean(axis=1))
            delta = B.t - B.t0
            vel = norm(np.einsum("ijk,j->ik", err, delta) / (delta @ delta))
            scores = np.hypot(pos / 130, vel / 1.6)
            if scores.min() < 2.5:
                combined = Arc(np.r_[A.ix, B.ix])
                best = 10000
                for _ in range(3):
                    j = scores.argmin()
                    if scores[j] > 3:
                        break
                    fit, rms = combined.solve(init[j], A.t0, h=2.8, n=18)
                    if rms < best:
                        best = rms
                        state = fit
                    scores[norm(init[:, 0:3] - init[j, 0:3]) < 0.008] = 1e6
                if best < 0.45:
                    fit, rms = combined.solve(state, A.t0, h=0.75)
                    print(
                        tag,
                        tag2,
                        round(rms, 4),
                        np.round(elements(fit), 4),
                        np.round(obs[A.ix].mag.mean(), 2),
                        np.round(obs[B.ix].mag.mean(), 2),
                        flush=True,
                    )
                    out.append((tag, tag2, A.t0, fit, rms))
        if i % 20 == 0:
            print("step", i, flush=True)
    return out


if __name__ == "__main__":
    a, b, c, d = map(float, sys.argv[1:])
    first, second = get_arcs(a, b), get_arcs(c, d)
    print(len(first), len(second))
    result = test(first, second)
    np.savez(
        "cache/results" + str(int(c)),
        tags=np.array([(k, l) for k, l, *_ in result]),
        fits=np.array([np.r_[t, x, rms] for k, l, t, x, rms in result]),
    )
