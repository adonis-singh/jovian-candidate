"""Refit the original MPC positions with a separate IAS15 integrator."""

import json
from pathlib import Path

import numpy as np
import rebound
from astropy.coordinates import EarthLocation
from astropy.time import Time
from astropy.utils import iers
from jplephem.spk import SPK
from scipy.optimize import least_squares

iers.conf.auto_download = False
HERE = Path(__file__).parent
AU = 149597870.7
C = 299792.458 * 86400 / AU
ARC = 3600 * 180 / np.pi
DE = SPK.open("cache/de440s.bsp")
GM = (
    np.array(
        [
            132712440041.27942,
            22031.868551,
            324858.592,
            398600.435507 + 4902.800118,
            42828.375816,
            126712764.1,
            37940584.8418,
            5794556.4,
            6836527.10058,
            975.5,
        ]
    )
    * 86400**2
    / AU**3
)


def parse(lines):
    date = []
    positions = []
    for row in lines:
        y, m, d = row[15:32].split()
        date.append(Time(f"{y}-{m}-{int(float(d)):02}").jd + float(d) % 1)
        a, b, c = map(float, row[32:44].split())
        i, j, k = map(float, row[45:56].split())
        positions.append(
            [
                (a + b / 60 + c / 3600) * 15,
                (-1 if row[44] == "-" else 1) * (i + j / 60 + k / 3600),
            ]
        )
    t, obs = observer(
        Time(date, format="jd", scale="utc"), [row[77:80] for row in lines]
    )
    return t, obs, np.deg2rad(positions)


def observer(time, codes):
    sites = {
        row[:3]: (float(row[4:13]), float(row[13:21]), float(row[21:30]))
        for row in (HERE / "observatories.txt").read_text().splitlines()
    }
    xyz = []
    for code in codes:
        lon, rc, rs = sites[code]
        xyz.append([rc * np.cos(np.deg2rad(lon)), rc * np.sin(np.deg2rad(lon)), rs])
    station = EarthLocation.from_geocentric(*(np.array(xyz).T * 6378.137), unit="km")
    offset = station.get_gcrs_posvel(time)[0].xyz.value
    t = time.tdb.jd
    obs = (DE[0, 3].compute(t) + DE[3, 399].compute(t) + offset).T / AU
    return t, obs


def model(epoch):
    s = rebound.Simulation()
    s.integrator = "ias15"
    s.G = 1.0
    for mass, id in zip(GM, [10, *range(1, 10)], strict=True):
        p, v = DE[0, id].compute_and_differentiate(epoch)
        s.add(
            m=mass,
            x=p[0] / AU,
            y=p[1] / AU,
            z=p[2] / AU,
            vx=v[0] / AU,
            vy=v[1] / AU,
            vz=v[2] / AU,
        )
    return s


def integrate(s, x, times):
    # Work in the solar system barycentric frame. Return Jupiter-relative states.
    out = np.empty((len(times), 6))
    for sign in (-1, 1):
        ind = (
            np.flatnonzero(times * sign >= 0) if sign > 0 else np.flatnonzero(times < 0)
        )
        if not len(ind):
            continue
        system = s.copy()
        j = system.particles[5]
        system.add(
            x=j.x + x[0],
            y=j.y + x[1],
            z=j.z + x[2],
            vx=j.vx + x[3],
            vy=j.vy + x[4],
            vz=j.vz + x[5],
        )
        for k in ind[np.argsort(abs(times[ind]))]:
            system.integrate(float(times[k]))
            body = system.particles[-1] - system.particles[5]
            out[k, :3] = body.xyz
            out[k, 3:] = body.vxyz
    return out


class Fit:
    def __init__(self, lines, epoch):
        self.epoch = epoch
        self.s = model(epoch)
        self.times, self.observer, self.pos = parse(lines)
        tau = self.times.copy()
        for _ in range(3):
            p, v = DE[0, 5].compute_and_differentiate(tau)
            self.base = p.T / AU - self.observer
            self.v = v.T / AU
            self.delay = np.linalg.norm(self.base, axis=1) / C
            tau = self.times - self.delay
        self.times_emit = tau - epoch

    def residual(self, x):
        states = integrate(self.s, x, self.times_emit)
        r = self.base + states[:, :3]
        dt = self.delay - np.linalg.norm(r, axis=1) / C
        # The differential light time to a satellite is at most a few minutes.
        u, v, w = (r + (states[:, 3:] + self.v) * dt[:, None]).T
        a, d = self.pos.T
        return ARC * np.column_stack(
            [
                ((np.arctan2(v, u) - a + np.pi) % (2 * np.pi) - np.pi) * np.cos(d),
                np.arctan2(w, np.hypot(u, v)) - d,
            ]
        )

    def solve(self, init, mask):
        def fn(x):
            return self.residual(x)[mask].flatten()

        def jac(x):
            steps = np.array([1e-8] * 3 + [2e-11] * 3)
            return np.column_stack(
                [
                    (fn(x + dx) - fn(x - dx)) / (2 * h)
                    for dx, h in zip(np.diag(steps), steps, strict=True)
                ]
            )

        opt = least_squares(
            fn, init, jac=jac, x_scale="jac", max_nfev=25, ftol=1e-8, xtol=1e-10
        )
        return opt.x, np.linalg.norm(self.residual(opt.x), axis=1)


def rms(x):
    return np.sqrt(np.mean(x * x))


def characterize(x):
    p, v = x[:3], x[3:]
    h = np.cross(p, v)
    eps = np.radians(23.4392911)
    inc = np.arccos(h @ [0, -np.sin(eps), np.cos(eps)] / np.linalg.norm(h))
    a = 1 / (2 / np.linalg.norm(p) - v @ v / GM[5])
    return {
        "a_km": float(a * AU),
        "ecc": float(np.linalg.norm(np.cross(v, h) / GM[5] - p / np.linalg.norm(p))),
        "inclination_deg": float(np.degrees(inc)),
        "kepler_days": float(2 * np.pi * np.sqrt(a**3 / GM[5])),
    }


def run(name, seed):
    lines = (HERE / f"{name}.mpc").read_text().splitlines()
    fit = Fit(lines, seed["epoch"])
    x, r = fit.solve(seed["state"], np.ones(len(lines), bool))
    groups = np.r_[0, (np.diff(fit.times) > 150).cumsum()]
    record = {
        "n": len(lines),
        "span_days": np.ptp(fit.times),
        "utc_dates": len({row[15:25] for row in lines}),
        "epoch_jd_tdb": seed["epoch"],
        "jupiter_relative_icrf_au_day": x.tolist(),
        **characterize(x),
        "rms_arcsec": rms(r),
        "max_arcsec": max(r),
        "residuals_east_north_arcsec": fit.residual(x).tolist(),
        "omitted_season": [],
    }
    print(name, len(lines), record["rms_arcsec"], flush=True)
    for group in np.unique(groups):
        keep = groups != group
        _, r1 = fit.solve(x, keep)
        record["omitted_season"].append(
            {
                "first_date": lines[np.flatnonzero(~keep)[0]][15:25],
                "refit_rms": rms(r1[keep]),
                "omitted_rms": rms(r1[~keep]),
            }
        )
    times = np.arange(0.0, 36525.0, 10.0)
    samples = integrate(fit.s, x, times)
    dist = np.linalg.norm(samples[:, :3], axis=1) * AU
    record["sampled_100yr_min_max_km"] = [float(min(dist)), float(max(dist))]
    return record


if __name__ == "__main__":
    data = json.loads((HERE / "seeds.json").read_text())
    result = {name: run(name, seed) for name, seed in data.items()}
    (HERE / "fits.json").write_text(json.dumps(result, indent=2) + "\n")
