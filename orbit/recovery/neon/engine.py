"""Propagate the independent review solution with an effective Jovian quadrupole."""

import math
from typing import List, Optional, Tuple

import astropy.units as u
import numpy as np
import rebound
from astropy.coordinates import EarthLocation
from astropy.time import Time
from jplephem.spk import SPK

AU_KM = 149597870.700
DAY_SEC = 86400.0
C_KM_S = 299792.458
C_AU_DAY = C_KM_S * DAY_SEC / AU_KM

# Converted to AU^3 / day^2: GM_au = GM_km3_s2 * (DAY_SEC^2 / AU_KM^3)
KM3S2_TO_AU3D2 = (DAY_SEC**2) / (AU_KM**3)

# DE440 GM values (km^3/s^2) from Park et al. 2021 (AJ 161, 105)
GM_KM3_S2 = {
    10: 132712440041.279419,  # Sun
    1: 22031.868551,  # Mercury barycenter
    2: 324858.592000,  # Venus barycenter
    3: 403503.235625,  # Earth-Moon barycenter
    399: 398600.435507,  # Earth
    301: 4902.800118,  # Moon
    4: 42828.375816,  # Mars barycenter
    5: 126712764.100000,  # Jupiter system barycenter
    6: 37940584.841800,  # Saturn system barycenter
    7: 5794556.400000,  # Uranus system barycenter
    8: 6836527.100580,  # Neptune system barycenter
}
GM_AU = {k: v * KM3S2_TO_AU3D2 for k, v in GM_KM3_S2.items()}

# Equatorial radius of Earth in km (WGS84 / MPC standard for rho*cos(phi'), rho*sin(phi'))
R_EARTH_KM = 6378.137
R_EARTH_AU = R_EARTH_KM / AU_KM

# Jupiter north pole in ICRF (IAU 2015: alpha0 = 268.056595 deg, delta0 = 64.495303 deg)
_JUP_RA0 = math.radians(268.056595)
_JUP_DEC0 = math.radians(64.495303)
JUP_POLE_ICRF = np.array(
    [
        math.cos(_JUP_DEC0) * math.cos(_JUP_RA0),
        math.cos(_JUP_DEC0) * math.sin(_JUP_RA0),
        math.sin(_JUP_DEC0),
    ]
)
# Effective Jupiter quadrupole J2*R^2 (km^2):
#   Jupiter oblateness: J2 = 0.0146964, R_J = 71492 km -> 0.75115e8 km^2
#   Galilean satellites ring quadrupole: 0.5 * sum((GM_i/GM_J) * a_i^2) -> 1.5502e8 km^2
#   Total J2_eff * R^2 = 2.3014e8 km^2
JUP_J2R2_AU2 = 2.3014e8 / (AU_KM**2)


def parse_obscodes(path):
    with open(path) as f:
        return {r[:3]: (float(r[4:13]), float(r[13:21]), float(r[21:30])) for r in f}


class EphemerisEngine:
    def __init__(self, spk_path: str, obscodes_path: str):
        self.kernel = SPK.open(spk_path)
        self.obscodes = parse_obscodes(obscodes_path)
        # Bodies for perturbation: Sun (10), Mercury (1), Venus (2), EMB (3), Mars (4),
        # Jupiter (5), Saturn (6), Uranus (7), Neptune (8)
        self.perturbers = [10, 1, 2, 3, 4, 6, 7, 8]

    def ssb_pos_km(self, body: int, jd_tdb: float) -> np.ndarray:
        """Position of body relative to Solar System Barycenter (ICRF) in km."""
        if body == 399:
            return self.kernel[0, 3].compute(jd_tdb) + self.kernel[3, 399].compute(
                jd_tdb
            )
        elif body == 301:
            return self.kernel[0, 3].compute(jd_tdb) + self.kernel[3, 301].compute(
                jd_tdb
            )
        else:
            return self.kernel[0, body].compute(jd_tdb)

    def ssb_pos_au(self, body: int, jd_tdb: float) -> np.ndarray:
        return self.ssb_pos_km(body, jd_tdb) / AU_KM

    def ssb_state_au(self, body: int, jd_tdb: float) -> Tuple[np.ndarray, np.ndarray]:
        """Return (pos_au, vel_au_per_day) relative to SSB."""
        if body == 399:
            p1, v1 = self.kernel[0, 3].compute_and_differentiate(jd_tdb)
            p2, v2 = self.kernel[3, 399].compute_and_differentiate(jd_tdb)
            return (p1 + p2) / AU_KM, (v1 + v2) / AU_KM
        p, v = self.kernel[0, body].compute_and_differentiate(jd_tdb)
        return p / AU_KM, v / AU_KM

    def observer_ssb_au(self, jd_utc: float, obs_code: str) -> Tuple[np.ndarray, float]:
        """
        Return observer position in SSB ICRF (AU) and jd_tdb.
        Uses exact Astropy ITRS->GCRS transformation for MPC parallax constants.
        """
        t = Time(jd_utc, format="jd", scale="utc")
        jd_tdb = float(t.tdb.jd)
        r_earth_ssb = self.ssb_pos_au(399, jd_tdb)
        if obs_code == "500":
            return r_earth_ssb, jd_tdb

        lon_deg, rcos, rsin = self.obscodes[obs_code]
        lon_rad = math.radians(lon_deg)
        # Geocentric ITRS vector in km
        x_itrs = rcos * R_EARTH_KM * math.cos(lon_rad)
        y_itrs = rcos * R_EARTH_KM * math.sin(lon_rad)
        z_itrs = rsin * R_EARTH_KM
        loc = EarthLocation.from_geocentric(x_itrs * u.km, y_itrs * u.km, z_itrs * u.km)
        gcrs = loc.get_gcrs(obstime=t)
        r_topo_au = gcrs.cartesian.xyz.to(u.au).value
        return r_earth_ssb + r_topo_au, jd_tdb

    def propagate_batch_particles(
        self,
        t0_tdb: float,
        y0_batch: np.ndarray,
        t_eval_tdb: np.ndarray,
        include_j2: bool = True,
        include_inner: bool = True,
    ) -> np.ndarray:
        """
        Propagate M Jupiter-relative test particles simultaneously using REBOUND IAS15
        with exact DE440s planetary initial states in SSB ICRF.
        y0_batch: shape (M, 6)
        t_eval_tdb: shape (K,)
        Returns array of shape (M, K, 6) in Jupiter-relative ICRF (AU, AU/day).
        """
        y0_batch = np.atleast_2d(np.asarray(y0_batch, dtype=float))
        M = y0_batch.shape[0]
        t_eval_tdb = np.asarray(t_eval_tdb, dtype=float)
        K = len(t_eval_tdb)
        out = np.zeros((M, K, 6), dtype=float)

        if include_inner:
            bodies = [10, 1, 2, 3, 4, 5, 6, 7, 8]
            jup_idx = 5
        else:
            bodies = [10, 3, 4, 5, 6, 7, 8]
            jup_idx = 3
        n_act = len(bodies)
        p_init = [self.ssb_state_au(b, t0_tdb) for b in bodies]
        rj0, vj0 = p_init[jup_idx]
        px, py, pz = JUP_POLE_ICRF
        j2_coeff = -1.5 * GM_AU[5] * JUP_J2R2_AU2

        def run_dir(times_sorted):
            sim = rebound.Simulation()
            sim.G = 1.0
            sim.integrator = "ias15"
            sim.t = float(t0_tdb)
            for b, (p, v) in zip(bodies, p_init):
                sim.add(
                    m=GM_AU[b],
                    x=float(p[0]),
                    y=float(p[1]),
                    z=float(p[2]),
                    vx=float(v[0]),
                    vy=float(v[1]),
                    vz=float(v[2]),
                )
            for m_i in range(M):
                ps = rj0 + y0_batch[m_i, :3]
                vs = vj0 + y0_batch[m_i, 3:]
                sim.add(
                    m=0.0,
                    x=float(ps[0]),
                    y=float(ps[1]),
                    z=float(ps[2]),
                    vx=float(vs[0]),
                    vy=float(vs[1]),
                    vz=float(vs[2]),
                )
            sim.N_active = n_act

            if include_j2:

                def extra_force(reb_sim):
                    ps_arr = sim.particles
                    pj = ps_arr[jup_idx]
                    jx, jy, jz = pj.x, pj.y, pj.z
                    for idx_t in range(n_act, n_act + M):
                        pt = ps_arr[idx_t]
                        rx, ry, rz = pt.x - jx, pt.y - jy, pt.z - jz
                        r2 = rx * rx + ry * ry + rz * rz
                        r = math.sqrt(r2)
                        z = rx * px + ry * py + rz * pz
                        r5 = r2 * r2 * r
                        fac = j2_coeff / r5
                        c1 = 1.0 - 5.0 * (z * z) / r2
                        c2 = 2.0 * z
                        pt.ax += fac * (c1 * rx + c2 * px)
                        pt.ay += fac * (c1 * ry + c2 * py)
                        pt.az += fac * (c1 * rz + c2 * pz)

                sim.additional_forces = extra_force

            res = np.zeros((M, len(times_sorted), 6), dtype=float)
            for k_i, t_target in enumerate(times_sorted):
                sim.integrate(float(t_target), exact_finish_time=1)
                pj = sim.particles[jup_idx]
                jx, jy, jz, jvx, jvy, jvz = pj.x, pj.y, pj.z, pj.vx, pj.vy, pj.vz
                for m_i in range(M):
                    pt = sim.particles[n_act + m_i]
                    res[m_i, k_i] = [
                        pt.x - jx,
                        pt.y - jy,
                        pt.z - jz,
                        pt.vx - jvx,
                        pt.vy - jvy,
                        pt.vz - jvz,
                    ]
            return res

        fwd_idx = np.where(t_eval_tdb >= t0_tdb)[0]
        if len(fwd_idx) > 0:
            order = np.argsort(t_eval_tdb[fwd_idx])
            t_sorted = t_eval_tdb[fwd_idx[order]]
            t_u, inv = np.unique(t_sorted, return_inverse=True)
            vals = run_dir(t_u)
            out[:, fwd_idx[order], :] = vals[:, inv, :]

        bwd_idx = np.where(t_eval_tdb < t0_tdb)[0]
        if len(bwd_idx) > 0:
            order = np.argsort(t_eval_tdb[bwd_idx])[::-1]
            t_sorted = t_eval_tdb[bwd_idx[order]]
            t_u_asc, inv_asc = np.unique(t_sorted, return_inverse=True)
            t_u_desc = t_u_asc[::-1]
            vals_desc = run_dir(t_u_desc)
            vals_asc = vals_desc[:, ::-1, :]
            out[:, bwd_idx[order], :] = vals_asc[:, inv_asc, :]

        return out

    def propagate_state(
        self,
        t0_tdb: float,
        y0: np.ndarray,
        t_eval_tdb: np.ndarray,
        rtol: float = 1e-12,
        atol: float = 1e-14,
        include_j2: bool = True,
        include_inner: bool = True,
    ) -> np.ndarray:
        """
        Integrate Jupiter-relative state y0 = [x, y, z, vx, vy, vz] (AU, AU/day, ICRF)
        from t0_tdb to arbitrary array of times t_eval_tdb using REBOUND IAS15.
        """
        return self.propagate_batch_particles(
            t0_tdb,
            y0[None, :],
            t_eval_tdb,
            include_j2=include_j2,
            include_inner=include_inner,
        )[0]

    def predict_astrometry_batch(
        self,
        t0_tdb: float,
        y0: np.ndarray,
        obs_times_utc: np.ndarray,
        obs_codes: List[str],
        obs_pos_cache: Optional[Tuple[np.ndarray, np.ndarray]] = None,
        include_j2: bool = True,
        include_inner: bool = True,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Predict astrometric ICRF RA, Dec (deg), topocentric range (AU), and
        Jupiter-relative states using two light-time iterations.
        """
        n = len(obs_times_utc)
        if obs_pos_cache is None:
            obs_ssb = np.zeros((n, 3))
            t_tdb = np.zeros(n)
            for i in range(n):
                obs_ssb[i], t_tdb[i] = self.observer_ssb_au(
                    obs_times_utc[i], obs_codes[i]
                )
        else:
            obs_ssb, t_tdb = obs_pos_cache

        # Initial light-time guess from Jupiter distance
        tau = np.zeros(n)
        for i in range(n):
            r_j = self.ssb_pos_au(5, t_tdb[i])
            tau[i] = np.linalg.norm(r_j - obs_ssb[i]) / C_AU_DAY

        # Two light-time iterations
        for _ in range(2):
            t_emit = t_tdb - tau
            states = self.propagate_state(
                t0_tdb, y0, t_emit, include_j2=include_j2, include_inner=include_inner
            )
            rho_vecs = np.zeros((n, 3))
            for i in range(n):
                r_j = self.ssb_pos_au(5, t_emit[i])
                r_sat = r_j + states[i, :3]
                rho_vecs[i] = r_sat - obs_ssb[i]
                tau[i] = np.linalg.norm(rho_vecs[i]) / C_AU_DAY

        rho = np.linalg.norm(rho_vecs, axis=1)
        uvec = rho_vecs / rho[:, None]
        ra_rad = np.arctan2(uvec[:, 1], uvec[:, 0]) % (2.0 * np.pi)
        dec_rad = np.arcsin(np.clip(uvec[:, 2], -1.0, 1.0))
        return np.degrees(ra_rad), np.degrees(dec_rad), rho, states
