import ctypes
from collections import defaultdict

import numpy as np
from check import read
from scipy.optimize import least_squares
from sky import ARC, AU, DE, C, axes, dot, norm, observations, observatory, planet, unit

mu = 126712764.1 * 86400**2 / AU**3
start = 2447800.0
grid = np.arange(start, 2461600.0)
external = np.ascontiguousarray(
    np.hstack([planet(i, grid) - planet(5, grid) for i in [10, 6]])
)
lib = ctypes.CDLL("./cache/gravity.so")
pointer = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
lib.propagate.argtypes = [
    pointer,
    ctypes.c_int,
    ctypes.c_double,
    pointer,
    ctypes.c_int,
    ctypes.c_double,
    pointer,
    pointer,
]
lib.propagate.restype = None


def prop(x, t0, t, h=2):
    x = np.ascontiguousarray(np.atleast_2d(x), float)
    if (
        x.shape[1] != 6
        or np.any(np.diff(t) < 0)
        or t[0] < grid[0]
        or t[-1] >= grid[-1]
        or not grid[0] <= t0 < grid[-1]
    ):
        raise ValueError("State shape or time grid outside propagation domain")
    out = np.empty((len(x), len(t), 6))
    lib.propagate(
        x, len(x), t0 - start, np.ascontiguousarray(t - start), len(t), h, external, out
    )
    return out


obs = observations()
nights = read(5)
ids = defaultdict(list)
for n in nights:
    tag = obs[n.start].tag.decode().strip()
    ids[tag].extend(range(n.start, n.start + n.n))


def indices(tags):
    return np.array(sorted([i for k in tags for i in ids[k]], key=lambda i: obs[i].t))


class Arc:
    def __init__(self, ix):
        self.ix = ix
        raw = obs[ix]
        self.rx, self.o = observatory(raw)
        self.u = unit(raw.ra, raw.dec)
        self.e, self.n = axes(raw.ra, raw.dec)
        t = self.rx
        for _ in range(3):
            r, v = DE[0, 5].compute_and_differentiate(t)
            self.j = r.T / AU - self.o
            self.v = v.T / AU
            self.d = norm(self.j)
            t = self.rx - self.d / C
        self.t = t
        self.t0 = np.mean(t)

    def guess(self, z, dz):
        dt = self.t - self.t0
        # Depth measured relative to Jupiter, first-order angular displacement.
        pos = self.u * (self.d + z + dz * dt)[:, None] - self.j
        return np.r_[pos.mean(axis=0), dt @ pos / (dt @ dt)]

    def error(self, x, t0, h=2):
        order = np.argsort(self.t)
        a = prop(x, t0, self.t[order], h)[0, np.argsort(order)]
        r = self.j + a[:, :3]
        dt = (self.d - norm(r)) / C
        r += (a[:, 3:] + self.v) * dt[:, None]
        return (
            np.stack((dot(r, self.e), dot(r, self.n)), axis=1) * ARC / norm(r)[:, None]
        )

    def solve(self, x, t0=None, h=2, n=35):
        if t0 is None:
            t0 = self.t0
        res = least_squares(
            lambda y: self.error(y, t0, h).ravel(),
            x,
            x_scale="jac",
            max_nfev=n,
            ftol=1e-10,
        )
        return res.x, np.sqrt(2 * res.cost / len(self.ix))


def elements(x):
    p = x[..., :3]
    v = x[..., 3:]
    a = 1 / (2 / norm(p) - dot(v, v) / mu)
    l = np.cross(p, v)
    e = norm(np.cross(v, l) / mu - p / norm(p)[..., None])
    inc = np.degrees(np.arccos(dot(l, np.array([0.0, -0.397777, 0.917482])) / norm(l)))
    return np.stack((a, e, inc), axis=-1)
