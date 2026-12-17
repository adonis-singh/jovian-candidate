"""Re-evaluate the independent image stacks with their original calibrated plate fits."""

import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import binary_dilation, gaussian_filter, map_coordinates
from scipy.optimize import least_squares

HERE = Path(__file__).parent


def radec_to_tan_arcsec(ra_deg, dec_deg, ra0_deg, dec0_deg):
    """Exact gnomonic tangent-plane projection (xi East, eta North) in arcsec."""
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    ra0 = math.radians(ra0_deg)
    dec0 = math.radians(dec0_deg)
    dra = ra - ra0
    sd, cd = np.sin(dec), np.cos(dec)
    sd0, cd0 = math.sin(dec0), math.cos(dec0)
    denom = sd * sd0 + cd * cd0 * np.cos(dra)
    xi = cd * np.sin(dra) / denom
    eta = (sd * cd0 - cd * sd0 * np.cos(dra)) / denom
    return np.degrees(xi) * 3600.0, np.degrees(eta) * 3600.0


def tan_arcsec_to_radec(xi_arcsec, eta_arcsec, ra0_deg, dec0_deg):
    """Inverse gnomonic tangent-plane projection from (xi, eta) arcsec to (RA, Dec) deg."""
    xi = math.radians(xi_arcsec / 3600.0)
    eta = math.radians(eta_arcsec / 3600.0)
    ra0 = math.radians(ra0_deg)
    dec0 = math.radians(dec0_deg)
    sd0, cd0 = math.sin(dec0), math.cos(dec0)
    rho = math.hypot(xi, eta)
    if rho == 0.0:
        return ra0_deg, dec0_deg
    c = math.atan(rho)
    sc, cc = math.sin(c), math.cos(c)
    dec = math.asin(cc * sd0 + (eta * sc * cd0) / rho)
    ra = ra0 + math.atan2(xi * sc, rho * cd0 * cc - eta * sd0 * sc)
    return (math.degrees(ra) % 360.0), math.degrees(dec)


def invert_poly_wcs_grid(
    xi_grid, eta_grid, x_ref, y_ref, cx, cy, x_init=None, y_init=None
):
    """Vectorized Newton-Raphson inversion of local quadratic/affine Gaia WCS on a 2D grid."""
    x = np.full_like(xi_grid, x_ref if x_init is None else x_init, dtype=np.float64)
    y = np.full_like(eta_grid, y_ref if y_init is None else y_init, dtype=np.float64)
    quad = len(cx) == 6
    for _ in range(8):
        u = (x - x_ref) / 1000.0
        v = (y - y_ref) / 1000.0
        if quad:
            xi = (
                cx[0]
                + cx[1] * u
                + cx[2] * v
                + cx[3] * u * u
                + cx[4] * u * v
                + cx[5] * v * v
            )
            eta = (
                cy[0]
                + cy[1] * u
                + cy[2] * v
                + cy[3] * u * u
                + cy[4] * u * v
                + cy[5] * v * v
            )
            j00 = (cx[1] + 2 * cx[3] * u + cx[4] * v) / 1000.0
            j01 = (cx[2] + cx[4] * u + 2 * cx[5] * v) / 1000.0
            j10 = (cy[1] + 2 * cy[3] * u + cy[4] * v) / 1000.0
            j11 = (cy[2] + cy[4] * u + 2 * cy[5] * v) / 1000.0
        else:
            xi = cx[0] + cx[1] * u + cx[2] * v
            eta = cy[0] + cy[1] * u + cy[2] * v
            j00 = np.full_like(u, cx[1] / 1000.0)
            j01 = np.full_like(u, cx[2] / 1000.0)
            j10 = np.full_like(u, cy[1] / 1000.0)
            j11 = np.full_like(u, cy[2] / 1000.0)
        det = j00 * j11 - j01 * j10
        dxi = xi_grid - xi
        deta = eta_grid - eta
        dx = (j11 * dxi - j01 * deta) / det
        dy = (-j10 * dxi + j00 * deta) / det
        x += dx
        y += dy
        if np.max(np.abs(dx)) < 1e-5 and np.max(np.abs(dy)) < 1e-5:
            break
    return x, y


def resample_cutout(
    img, rec, xi_center_arcsec, eta_center_arcsec, half_px=80, scale_arcsec=0.185
):
    """
    Resample a (2*half_px+1) x (2*half_px+1) north-up, east-left cutout centered at
    tangent-plane offset (xi_center_arcsec, eta_center_arcsec) relative to frame's pred (ra0, dec0).
    Column index ix increases from east to west (so xi = xi_center - (ix - half_px)*scale),
    row iy increases South -> North (so eta = eta_center + (iy - half_px)*scale).
    Returns (cutout_bgsub, valid_mask, bg_med, sig_bg).
    """
    n = 2 * half_px + 1
    iy, ix = np.mgrid[0:n, 0:n]
    xi_grid = xi_center_arcsec - (ix - half_px) * scale_arcsec
    eta_grid = eta_center_arcsec + (iy - half_px) * scale_arcsec

    x_img, y_img = invert_poly_wcs_grid(
        xi_grid,
        eta_grid,
        rec["x_ref_raw"],
        rec["y_ref_raw"],
        rec["poly_cx"],
        rec["poly_cy"],
        x_init=rec["x_gaia"],
        y_init=rec["y_gaia"],
    )
    ny, nx = img.shape
    valid = (x_img >= 5.0) & (x_img <= nx - 6.0) & (y_img >= 5.0) & (y_img <= ny - 6.0)
    # Replace NaNs in raw image before spline interpolation
    img_clean = np.where(np.isfinite(img), img, rec["bg_med_adu"])
    cut = map_coordinates(img_clean, [y_img, x_img], order=3, mode="nearest")
    bad_raw = (~np.isfinite(img)) | (img == 0.0)
    if np.any(bad_raw):
        bad_interp = map_coordinates(
            bad_raw.astype(np.float32),
            [y_img, x_img],
            order=1,
            mode="constant",
            cval=1.0,
        )
        valid &= bad_interp < 0.01

    # Local robust sky subtraction (sigma-clipped median of valid cutout pixels)
    vpix = cut[valid]
    if len(vpix) < 100:
        raise ValueError("Too few unmasked pixels")
    bg = float(np.median(vpix))
    sig = float(1.4826 * np.median(np.abs(vpix - bg)))
    # Second pass rejecting stars (>3 sigma)
    vpix2 = vpix[np.abs(vpix - bg) < 3.0 * sig]
    if len(vpix2) > 50:
        bg = float(np.median(vpix2))
        sig = float(1.4826 * np.median(np.abs(vpix2 - bg)))
    return cut - bg, valid, bg, max(sig, 1e-6)


def matched_filter_snr(img_stack, fwhm_px, valid_mask, extra_mask=None):
    """
    Compute empirically calibrated (MAD-normalized) Gaussian PSF-matched filter SNR map.
    """
    sig_psf = max(fwhm_px / 2.35482, 0.8)
    mask = valid_mask.copy()
    if extra_mask is not None:
        mask &= ~extra_mask
    work = np.where(mask, img_stack, 0.0)
    w_img = mask.astype(np.float64)
    # Normalized convolution (handles masked pixels gracefully without edge ringing)
    num = gaussian_filter(work, sigma=sig_psf, mode="constant", cval=0.0)
    den = gaussian_filter(w_img, sigma=sig_psf, mode="constant", cval=0.0)
    mf = np.where(den > 0.25, num / np.maximum(den, 1e-6), 0.0)

    # Empirical MAD noise calibration on outer unmasked background annulus (r in [18, half-10])
    n = img_stack.shape[0]
    c = n // 2
    yy, xx = np.mgrid[0:n, 0:n]
    rr = np.hypot(xx - c, yy - c)
    bg_region = (den > 0.8) & mask & (rr >= 18.0) & (rr <= c - 8.0)
    vals = mf[bg_region]
    if len(vals) < 100:
        vals = mf[(den > 0.5) & mask]
    if len(vals) < 30:
        raise ValueError("Too few background samples")
    med = float(np.median(vals))
    mad = float(1.4826 * np.median(np.abs(vals - med)))
    vals2 = vals[np.abs(vals - med) < 3.0 * mad]
    if len(vals2) > 50:
        med = float(np.median(vals2))
        mad = float(1.4826 * np.median(np.abs(vals2 - med)))
    mad = max(mad, 1e-9)
    snr = np.where(den > 0.25, (mf - med) / mad, 0.0)
    return snr, mad


def elliptical_mask(
    n, c, scale_arcsec, center_xi, center_eta, a_arcsec, b_arcsec, pa_deg
):
    """Boolean mask of pixels inside pre-registered search ellipse (PA East of North)."""
    iy, ix = np.mgrid[0:n, 0:n]
    dxi = -(ix - c) * scale_arcsec - center_xi
    deta = (iy - c) * scale_arcsec - center_eta
    pa = math.radians(pa_deg)
    # Measure the position angle east of north.
    u = dxi * math.sin(pa) + deta * math.cos(pa)
    v = dxi * math.cos(pa) - deta * math.sin(pa)
    return (u / a_arcsec) ** 2 + (v / b_arcsec) ** 2 <= 1.0


def fit_detection_centroid_and_phot(
    flux_img, valid_mask, px_init, py_init, fwhm_star_px, scale_arcsec, zp_eff
):
    """Fit 2D circular Gaussian around (px_init, py_init) to measure centroid, FWHM, and magnitude."""
    n = flux_img.shape[0]
    c = n // 2
    box = max(8, int(round(2.5 * fwhm_star_px)))
    ix, iy = int(round(px_init)), int(round(py_init))
    if ix - box < 2 or ix + box >= n - 2 or iy - box < 2 or iy + box >= n - 2:
        return None
    stamp = flux_img[iy - box : iy + box + 1, ix - box : ix + box + 1]
    vmask = valid_mask[iy - box : iy + box + 1, ix - box : ix + box + 1]
    yy, xx = np.mgrid[-box : box + 1, -box : box + 1]
    rr = np.hypot(xx, yy)
    bg_sel = vmask & (rr >= max(5.0, 1.8 * fwhm_star_px))
    bg = float(np.median(stamp[bg_sel])) if np.sum(bg_sel) > 10 else 0.0
    sig_bg = (
        float(1.4826 * np.median(np.abs(stamp[bg_sel] - bg)))
        if np.sum(bg_sel) > 10
        else 1.0
    )
    sig_psf0 = fwhm_star_px / 2.35482

    fit_mask = vmask & (rr <= max(5.0, 1.5 * fwhm_star_px))
    xm, ym, zm = xx[fit_mask], yy[fit_mask], stamp[fit_mask]
    peak0 = max(float(np.max(zm - bg)), 1e-6)

    def resid(p):
        amp, cx, cy, sig, b = p
        return (
            b
            + amp * np.exp(-0.5 * ((xm - cx) ** 2 + (ym - cy) ** 2) / (sig * sig))
            - zm
        )

    sol = least_squares(
        resid,
        [peak0, 0.0, 0.0, sig_psf0, bg],
        bounds=(
            [0.0, -3.5, -3.5, 0.4 * sig_psf0, bg - 3 * sig_bg],
            [peak0 * 5.0, 3.5, 3.5, 2.5 * sig_psf0, bg + 3 * sig_bg],
        ),
        max_nfev=80,
    )
    amp, cx, cy, sig, b = sol.x

    px_fit = ix + float(cx)
    py_fit = iy + float(cy)
    fwhm_fit = 2.35482 * float(sig)
    dxi = -(px_fit - c) * scale_arcsec
    deta = (py_fit - c) * scale_arcsec

    # Optimal PSF-fitted flux (and aperture flux inside r=1.0*FWHM with Gaussian aperture correction)
    flux_psf = float(2.0 * math.pi * amp * sig * sig)
    r_ap = max(3.0, 1.0 * fwhm_star_px)
    ap_mask = vmask & (((xx - cx) ** 2 + (yy - cy) ** 2) <= r_ap**2)
    # Gaussian aperture correction for r = 1.0 * FWHM (2.3548 sigma) -> encloses 1 - exp(-0.5*2.3548^2) = 0.9375
    frac_ap = 1.0 - math.exp(-0.5 * (r_ap / sig_psf0) ** 2)
    flux_ap = float(np.sum(stamp[ap_mask] - b)) / max(frac_ap, 0.5)
    # Use aperture flux if positive, else PSF flux
    flux_use = flux_ap if flux_ap > 0 else flux_psf
    mag = (
        float(zp_eff - 2.5 * math.log10(flux_use))
        if (zp_eff is not None and flux_use > 0)
        else None
    )

    return {
        "px": px_fit,
        "py": py_fit,
        "dxi_arcsec": dxi,
        "deta_arcsec": deta,
        "fwhm_px": fwhm_fit,
        "fwhm_ratio": fwhm_fit / fwhm_star_px,
        "amp": float(amp),
        "flux_ap": flux_ap,
        "flux_psf": flux_psf,
        "mag": mag,
    }


def build_gaia_star_mask(
    n, c, scale_arcsec, ra0, dec0, jd_utc, gaia_stars, fwhm_arcsec
):
    """Mask known Gaia DR3 stars on a cutout centered at (ra0, dec0)."""
    mask = np.zeros((n, n), dtype=bool)
    epoch_yr = 2000.0 + (jd_utc - 2451545.0) / 365.25
    dt = epoch_yr - 2016.0
    iy, ix = np.mgrid[0:n, 0:n]
    max_r_deg = (c * scale_arcsec * 1.6) / 3600.0
    nearby = []
    for st in gaia_stars:
        if abs(st["dec"] - dec0) > max_r_deg:
            continue
        if (
            abs(((st["ra"] - ra0 + 180) % 360 - 180) * math.cos(math.radians(dec0)))
            > max_r_deg
        ):
            continue
        dec_ep = st["dec"] + (st["pmde"] * dt) / 3600000.0
        ra_ep = st["ra"] + (st["pmra"] * dt) / (
            3600000.0 * math.cos(math.radians(dec_ep))
        )
        xi, eta = radec_to_tan_arcsec(ra_ep, dec_ep, ra0, dec0)
        sx = c - xi / scale_arcsec
        sy = c + eta / scale_arcsec
        dist_ctr = math.hypot(xi, eta)
        if dist_ctr < 15.0:
            nearby.append(
                {
                    "xi": float(xi),
                    "eta": float(eta),
                    "sep_arcsec": float(dist_ctr),
                    "gmag": st["gmag"],
                }
            )
        # Brighter stars need larger mask radius
        r_arc = max(1.5 * fwhm_arcsec, 1.8)
        if st["gmag"] < 17.0:
            r_arc = max(r_arc, 3.0 * fwhm_arcsec)
        if st["gmag"] < 14.0:
            r_arc = max(r_arc, 6.0 * fwhm_arcsec)
        r_px = r_arc / scale_arcsec
        mask |= ((ix - sx) ** 2 + (iy - sy) ** 2) <= r_px**2
    nearby.sort(key=lambda x: x["sep_arcsec"])
    return mask, nearby


def shift_array(arr, dx, dy, cval=0.0):
    """Subpixel shift of 2D array by (+dx, +dy) using cubic spline (or nearest for masks)."""
    n = arr.shape[0]
    yy, xx = np.mgrid[0:n, 0:n]
    if arr.dtype == bool:
        out = map_coordinates(
            arr.astype(np.float32),
            [yy - dy, xx - dx],
            order=1,
            mode="constant",
            cval=0.0,
        )
        return out > 0.5
    return map_coordinates(arr, [yy - dy, xx - dx], order=3, mode="constant", cval=cval)


def stack_weighted(cuts, valids, masks, weights, flux_scales):
    """
    Inverse-variance weighted stack normalized to a common flux scale (ZP_ref = 30.0).
    Each frame i has flux_scale_i = 10^(0.4 * (30.0 - zp_i)) so cut_i * flux_scale_i is in ZP=30 ADU.
    """
    n = cuts[0].shape[0]
    num = np.zeros((n, n), dtype=np.float64)
    den = np.zeros((n, n), dtype=np.float64)
    for cut, val, msk, w, fs in zip(cuts, valids, masks, weights, flux_scales):
        good = val & (~msk)
        num += np.where(good, w * cut * fs, 0.0)
        den += np.where(good, w, 0.0)
    stk = np.where(den > 0, num / np.maximum(den, 1e-12), 0.0)
    return stk, (den > 0)


def clip_cosmic_rays_single(cut, val, sig_bg, fwhm_px):
    """Identify sharp cosmic-ray hits (single/few bright pixels >> smoothed neighborhood)."""
    from scipy.ndimage import median_filter

    med3 = median_filter(cut, size=3)
    # A cosmic ray spikes sharply above the 3x3 median (> 5*sig_bg and > 1.8 * med3)
    cr = (
        val
        & ((cut - med3) > 5.0 * sig_bg)
        & (cut > 4.0 * sig_bg)
        & (cut > 1.8 * np.maximum(med3, sig_bg))
    )
    if np.any(cr):
        cr = binary_dilation(cr, iterations=1)
    return cr


def run_clean_stack(
    name,
    fids,
    pr,
    red,
    stamps,
    scale_arcsec,
    mask_bright_halo=True,
    per_night_stat=True,
    n_ctrl=100,
    seed=42,
):
    """Run clean stationary-masked, CR-clipped shift-and-stack with 100 controls."""
    n_fr = len(fids)
    n = 161
    c = 80
    rng = np.random.default_rng(seed)

    jds = np.array([pr[f]["jd_mid_utc"] for f in fids])
    ref_idx = int(np.argmin(np.abs(jds - np.mean(jds))))
    ref_p = pr[fids[ref_idx]]
    ra_ref, dec_ref = ref_p["ra_deg"], ref_p["dec_deg"]

    # Group by night for per-night stationary masking
    by_night = {}
    for i, f in enumerate(fids):
        by_night.setdefault(pr[f]["utc_mid_iso"][:10], []).append(i)

    cuts, vals, masks, weights, fscales, fwhms, sigs = [], [], [], [], [], [], []
    for i, f in enumerate(fids):
        r = red[f]
        p = pr[f]
        gaia_st = r["stars"]
        cut, val, sig = stamps[f], stamps[f + "-valid"], stamps[f + "-noise"].item()
        gm, _ = build_gaia_star_mask(
            n,
            c,
            scale_arcsec,
            p["ra_deg"],
            p["dec_deg"],
            p["jd_mid_utc"],
            gaia_st,
            r["fwhm_arcsec"],
        )
        # The review applied the bright-source mask outside the central 3.5 arcsec.
        if mask_bright_halo:
            snr_f, _ = matched_filter_snr(cut, r["fwhm_arcsec"] / scale_arcsec, val)
            yy, xx = np.mgrid[0:n, 0:n]
            rr_arc = np.hypot(xx - c, yy - c) * scale_arcsec
            bright = (snr_f > 4.5) & (rr_arc > 3.5)
            gm |= binary_dilation(
                bright, iterations=int(round(1.5 * r["fwhm_arcsec"] / scale_arcsec))
            )
        # Single-frame sharp cosmic-ray mask
        cr = clip_cosmic_rays_single(cut, val, sig, r["fwhm_arcsec"] / scale_arcsec)
        gm |= cr

        fs = 10.0 ** (0.4 * (30.0 - r["zp_mag"]))
        w = 1.0 / max((sig * fs * (r["fwhm_arcsec"] / scale_arcsec)) ** 2, 1e-12)
        cuts.append(cut)
        vals.append(val)
        masks.append(gm)
        weights.append(w)
        fscales.append(fs)
        fwhms.append(r["fwhm_arcsec"])
        sigs.append(sig)

    fwhm_med = float(np.median(fwhms))
    fwhm_med_px = fwhm_med / scale_arcsec

    # Per-night stationary median masking (for nights with motion >= 2.2 * FWHM and N >= 2)

    if per_night_stat:
        for night, idxs in by_night.items():
            if len(idxs) < 2:
                continue
            r0_p = pr[fids[idxs[len(idxs) // 2]]]
            xis, etas = [], []
            for ii in idxs:
                xi_i, eta_i = radec_to_tan_arcsec(
                    pr[fids[ii]]["ra_deg"],
                    pr[fids[ii]]["dec_deg"],
                    r0_p["ra_deg"],
                    r0_p["dec_deg"],
                )
                xis.append(xi_i)
                etas.append(eta_i)
            mot = math.hypot(xis[-1] - xis[0], etas[-1] - etas[0])
            if mot >= 2.2 * fwhm_med and len(idxs) >= 2:
                c_st = [
                    shift_array(
                        cuts[ii] * fscales[ii],
                        -xis[k] / scale_arcsec,
                        +etas[k] / scale_arcsec,
                        0.0,
                    )
                    for k, ii in enumerate(idxs)
                ]
                v_st = [
                    shift_array(
                        vals[ii], -xis[k] / scale_arcsec, +etas[k] / scale_arcsec, False
                    )
                    for k, ii in enumerate(idxs)
                ]
                if len(idxs) == 2:
                    # Suppress sources visible in only one of the two images.
                    st_med = np.minimum(c_st[0], c_st[1])
                    st_val = v_st[0] & v_st[1]
                else:
                    st_med = np.median(np.array(c_st), axis=0)
                    st_val = np.sum(np.array(v_st), axis=0) >= len(idxs) // 2
                snr_st, _ = matched_filter_snr(st_med, fwhm_med_px, st_val)
                st_src = binary_dilation(
                    snr_st > 2.8, iterations=max(2, int(round(1.0 * fwhm_med_px)))
                )
                for k, ii in enumerate(idxs):
                    masks[ii] |= shift_array(
                        st_src, +xis[k] / scale_arcsec, -etas[k] / scale_arcsec, False
                    )

    if n_fr >= 4:
        norm_3d = np.array([cuts[i] * fscales[i] for i in range(n_fr)])
        med_3d = np.median(norm_3d, axis=0)
        for i in range(n_fr):
            sig_i = sigs[i] * fscales[i]
            hi = (norm_3d[i] - med_3d) > 4.5 * sig_i
            masks[i] |= binary_dilation(hi, iterations=1)

    stk, val_s = stack_weighted(cuts, vals, masks, weights, fscales)
    snr_map, _ = matched_filter_snr(stk, fwhm_med_px, val_s)

    sa, sb, spa = ref_p["search_window_arcsec"]
    win = elliptical_mask(n, c, scale_arcsec, 0.0, 0.0, sa, sb, spa)
    py, px = np.unravel_index(np.argmax(np.where(win, snr_map, -1e9)), snr_map.shape)
    pk = float(snr_map[py, px])
    fit = fit_detection_centroid_and_phot(
        stk, val_s, px, py, fwhm_med_px, scale_arcsec, 30.0
    )

    # Measured Gaia-calibrated RA/Dec and uncertainty
    ra_meas, dec_meas = tan_arcsec_to_radec(
        fit["dxi_arcsec"], fit["deta_arcsec"], ra_ref, dec_ref
    )
    sig_cent = fwhm_med / (2.35482 * max(pk, 1.0))
    sig_wcs = float(
        np.median([red[f]["wcs_rms_tot_arcsec"] for f in fids])
    ) / math.sqrt(max(1, n_fr))
    # Add small systematic floor (0.04") for PSF/interpolation
    sig_tot = math.sqrt(sig_cent**2 + sig_wcs**2 + 0.04**2)

    # Largest flux share within a common aperture (for N >= 3)
    loo_max = None
    if n_fr >= 3:
        r_ap = max(2.5, 0.8 * fwhm_med_px)
        yy, xx = np.mgrid[0:n, 0:n]
        ap = ((xx - px) ** 2 + (yy - py) ** 2) <= r_ap**2
        shares = []
        for i in range(n_fr):
            g = vals[i] & (~masks[i]) & ap
            shares.append(
                float(np.sum(cuts[i][g] * fscales[i])) * weights[i]
                if np.any(g)
                else 0.0
            )
        tot = sum(shares)
        loo_max = float(max(shares) / tot) if tot > 0 else None

    # Split-half check
    mid = n_fr // 2
    stk_h1, vh1 = stack_weighted(
        cuts[:mid], vals[:mid], masks[:mid], weights[:mid], fscales[:mid]
    )
    stk_h2, vh2 = stack_weighted(
        cuts[mid:], vals[mid:], masks[mid:], weights[mid:], fscales[mid:]
    )
    sh1, _ = matched_filter_snr(stk_h1, fwhm_med_px, vh1)
    sh2, _ = matched_filter_snr(stk_h2, fwhm_med_px, vh2)
    snr_h1 = float(np.max(sh1[py - 2 : py + 3, px - 2 : px + 3]))
    snr_h2 = float(np.max(sh2[py - 2 : py + 3, px - 2 : px + 3]))

    ctrl_peaks = []
    norm_cuts = [cuts[i] * fscales[i] for i in range(n_fr)]
    good_masks = [vals[i] & (~masks[i]) for i in range(n_fr)]
    t_rel = jds - np.mean(jds)
    t_norm = t_rel / max(float(np.ptp(t_rel)), 1e-6)
    vra_px_d = -ref_p["vra_cosd_arcsec_hr"] * 24.0 / scale_arcsec
    vdec_px_d = ref_p["vdec_arcsec_hr"] * 24.0 / scale_arcsec

    can_intra_shuffle = all(len(idxs) >= 5 for idxs in by_night.values())

    for _ in range(n_ctrl):
        if can_intra_shuffle:
            dxs = np.zeros(n_fr)
            dys = np.zeros(n_fr)
            for night, idxs in by_night.items():
                tn = jds[idxs] - np.mean(jds[idxs])
                perm = rng.permutation(len(idxs))
                dxs[idxs] = (tn[perm] - tn) * vra_px_d
                dys[idxs] = (tn[perm] - tn) * vdec_px_d
        else:
            ang = rng.uniform(0, 2 * math.pi)
            span_px = rng.uniform(3.0 * fwhm_med_px, 12.0 * fwhm_med_px)
            dxs = t_norm * span_px * math.cos(ang)
            dys = t_norm * span_px * math.sin(ang)
        num_c = np.zeros((n, n), dtype=np.float64)
        den_c = np.zeros((n, n), dtype=np.float64)
        for i in range(n_fr):
            sc = shift_array(norm_cuts[i], dxs[i], dys[i], cval=0.0)
            sm = shift_array(good_masks[i], dxs[i], dys[i], cval=False)
            num_c += np.where(sm, weights[i] * sc, 0.0)
            den_c += np.where(sm, weights[i], 0.0)
        stk_c = np.where(den_c > 0, num_c / np.maximum(den_c, 1e-12), 0.0)
        snr_c, _ = matched_filter_snr(stk_c, fwhm_med_px, den_c > 0)
        ctrl_peaks.append(float(np.max(np.where(win, snr_c, -1e9))))

    ctrl_arr = np.array(ctrl_peaks)
    p_emp = float((1 + np.sum(ctrl_arr >= pk)) / (len(ctrl_arr) + 1))

    return np.array(
        [
            ra_meas,
            dec_meas,
            sig_tot,
            pk,
            snr_h1,
            snr_h2,
            ctrl_arr.max(),
            p_emp,
            loo_max if loo_max is not None else np.nan,
        ]
    )


def prepare(plates):
    """Resample the review CCDs once. Save only the area used for the tests."""
    inputs = {}
    for name in ["targets", "chile"]:
        with (HERE.parent / f"{name}.csv").open() as fp:
            for i, r in enumerate(csv.DictReader(fp), 1):
                if name == "targets":
                    inputs[r["exposure"] + "p"] = (
                        f"cache/{r['exposure']}_{r['ext']}.fits",
                        1,
                        0.185,
                    )
                elif r["image"] in plates:
                    inputs[r["image"]] = (
                        f"cache/de{i}.fz",
                        plates[r["image"]]["hdu_idx"],
                        0.263,
                    )
    out = {}
    for fid, plate in plates.items():
        path, index, scale = inputs[fid]
        img = fits.getdata(path, index).astype(np.float32)
        cut, valid, _, noise = resample_cutout(img, plate, 0.0, 0.0, scale_arcsec=scale)
        out[fid] = cut
        out[fid + "-valid"] = valid
        out[fid + "-noise"] = noise
    np.savez_compressed(HERE / "stamps.npz", **out)


def main(from_fits=False):
    plates = json.loads((HERE / "plates.json").read_text())
    if from_fits:
        prepare(plates)
    pr = {
        p["frame_id"]: p
        for p in json.loads((HERE / "preregistration_predictions.json").read_text())[
            "predictions"
        ]
    }
    records = json.loads((HERE / "clean_confirm_and_refit.json").read_text())[
        "clean_stacks"
    ]
    seeds = {
        "2011_Sep_all7": 101,
        "2011_Sep01_05_clean6": 102,
        "2011_09_04_N3": 103,
        "2017_Mar_clean4": 201,
        "2017_03_23_clean2": 202,
        "2017_03_24_clean2": 203,
        "2010_Jul08_12_clean25": 301,
    }
    with np.load(HERE / "stamps.npz") as data:
        for name, seed in seeds.items():
            r = records[name]
            actual = run_clean_stack(
                name, r["frame_ids"], pr, plates, data, r["scale"], seed=seed
            )
            expected = [
                r["ra_meas_deg"],
                r["dec_meas_deg"],
                r["astrom_sigma_arcsec"],
                r["snr"],
                *r["split_half_snr"],
                r["ctrl_max"],
                r["p_emp"],
                r["loo_max_share"] if r["loo_max_share"] is not None else np.nan,
            ]
            print(
                f"{name}   S/N {actual[3]:.2f}   RA {actual[0]:.7f}   Dec {actual[1]:+.7f}"
            )
            np.testing.assert_allclose(actual[:2], expected[:2], atol=1e-6, rtol=0)
            np.testing.assert_allclose(actual[2:], expected[2:], atol=1e-4, rtol=1e-4)


if __name__ == "__main__":
    main(sys.argv[1:] == ["--from-fits"])
