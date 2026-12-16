"""Measure a faint moving object on one CCD image against Gaia DR3.

Steps
1. Read image (+ optional mask) and WCS from the given HDU.
2. Query Gaia DR3 around the predicted position and propagate stars to the exposure epoch.
3. Centroid unsaturated Gaia stars, fit a local linear pixel correction to the image WCS.
4. Search for the target near the predicted position, fit a 2D Gaussian centroid, compute S/N
   against an empirical noise floor from random blank-sky apertures (a control).
5. Write JSON with the measured RA/Dec, uncertainties, and the star-fit residual RMS, plus a PNG.

Usage:
  measure_mover.py IMAGE HDU RA_PRED DEC_PRED MID_UTC OUT_PREFIX [--mask MASK] [--search 8]
                   [--gaia-cache FILE] [--fwhm-guess 4]
"""
import argparse
import json
import os
import warnings

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import astropy.units as u
from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry
from photutils.centroids import centroid_2dg
from scipy.ndimage import gaussian_filter
from scipy.optimize import curve_fit

warnings.simplefilter("ignore", FITSFixedWarning)
warnings.simplefilter("ignore", RuntimeWarning)

ap = argparse.ArgumentParser()
ap.add_argument("image")
ap.add_argument("hdu", type=int)
ap.add_argument("ra", type=float)
ap.add_argument("dec", type=float)
ap.add_argument("utc")
ap.add_argument("out")
ap.add_argument("--mask")
ap.add_argument("--search", type=float, default=8.0, help="search radius, arcsec")
ap.add_argument("--gaia-cache")
ap.add_argument("--fwhm-guess", type=float, default=4.0, help="pixels")
ap.add_argument("--fit-radius", type=float, default=500.0, help="pixels around target for WCS fit")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--forced", action="store_true", help="aperture at the given RA/Dec, no search or centroid")
ap.add_argument("--elliptical", action="store_true",
                help="trailed/elongated PSF: fit stars with a free elliptical Gaussian, then fit the target "
                     "with the median star shape held fixed (only amplitude, centre and sky free)")
args = ap.parse_args()

hdul = fits.open(args.image)
hdr = hdul[args.hdu].header
data = hdul[args.hdu].data.astype(float)
wcs = WCS(hdr)
mask = np.zeros(data.shape, bool)
if args.mask:
    mask = fits.open(args.mask)[args.hdu].data != 0
mask |= ~np.isfinite(data)
ny, nx = data.shape
pixscale = np.sqrt(np.abs(np.linalg.det(wcs.pixel_scale_matrix))) * 3600.0
t = Time(args.utc, scale="utc")

x0, y0 = wcs.all_world2pix([[args.ra, args.dec]], 0)[0]
print(f"predicted pixel x={x0:.1f} y={y0:.1f} (image {nx}x{ny}, {pixscale:.4f}\"/px)")

# ---------------- Gaia DR3 -----------------
radius_deg = args.fit_radius * pixscale / 3600.0 * 1.2
if args.gaia_cache and os.path.exists(args.gaia_cache):
    g = json.load(open(args.gaia_cache))
else:
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    q = f"""SELECT source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag
            FROM gaiadr3.gaia_source
            WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {args.ra}, {args.dec}, {radius_deg}))
              AND phot_g_mean_mag < 21"""
    tab = Gaia.launch_job_async(q).get_results()
    g = {c: [None if np.ma.is_masked(v) else float(v) for v in tab[c]] for c in
         ("ra", "dec", "pmra", "pmdec", "parallax", "phot_g_mean_mag")}
    g["source_id"] = [int(s) for s in tab["source_id"]]
    if args.gaia_cache:
        json.dump(g, open(args.gaia_cache, "w"))
dt_yr = (t.jd - Time(2016.0, format="jyear").jd) / 365.25
gra = np.array(g["ra"]); gdec = np.array(g["dec"])
pmra = np.array([0.0 if v is None else v for v in g["pmra"]])
pmdec = np.array([0.0 if v is None else v for v in g["pmdec"]])
gmag = np.array(g["phot_g_mean_mag"], dtype=float)
gra_t = gra + pmra * dt_yr / 3.6e6 / np.cos(np.radians(gdec))
gdec_t = gdec + pmdec * dt_yr / 3.6e6
print(f"Gaia DR3 stars in {radius_deg*3600:.0f}\" radius: {len(gra)} (propagated {dt_yr:+.3f} yr)")


def local_bkg(cx, cy, r_in, r_out):
    ann = CircularAnnulus((cx, cy), r_in, r_out)
    m = ann.to_mask("center")
    vals = m.get_values(np.where(mask, np.nan, data))
    vals = vals[np.isfinite(vals)]
    _, med, std = sigma_clipped_stats(vals, sigma=3)
    return med, std


def gauss2d(xy, amp, xc, yc, sig, off):
    x, y = xy
    return (amp * np.exp(-((x - xc) ** 2 + (y - yc) ** 2) / (2 * sig ** 2)) + off).ravel()


def fit_gauss(cx, cy, half=7, sig0=None):
    ix, iy = int(round(cx)), int(round(cy))
    if ix - half < 0 or iy - half < 0 or ix + half + 1 > nx or iy + half + 1 > ny:
        return None
    sub = data[iy - half:iy + half + 1, ix - half:ix + half + 1]
    msub = mask[iy - half:iy + half + 1, ix - half:ix + half + 1]
    if msub.any():
        return None
    yy, xx = np.mgrid[iy - half:iy + half + 1, ix - half:ix + half + 1]
    off0 = np.median(sub)
    p0 = [sub.max() - off0, cx, cy, sig0 or args.fwhm_guess / 2.355, off0]
    try:
        popt, pcov = curve_fit(gauss2d, (xx, yy), sub.ravel(), p0=p0, maxfev=4000)
    except Exception:
        return None
    if not np.all(np.isfinite(pcov)):
        return None
    perr = np.sqrt(np.diag(pcov))
    if abs(popt[1] - cx) > half or abs(popt[2] - cy) > half or popt[3] <= 0.3 or popt[3] > 6:
        return None
    return popt, perr


def gauss_ell(xy, amp, xc, yc, sa, sb, th, off):
    x, y = xy
    c, s = np.cos(th), np.sin(th)
    u_ = (x - xc) * c + (y - yc) * s
    v_ = -(x - xc) * s + (y - yc) * c
    return (amp * np.exp(-0.5 * ((u_ / sa) ** 2 + (v_ / sb) ** 2)) + off).ravel()


def fit_ell(cx, cy, half=11, shape=None):
    """Elliptical Gaussian. shape=None: all free; shape=(sa, sb, th): shape fixed."""
    ix, iy = int(round(cx)), int(round(cy))
    if ix - half < 0 or iy - half < 0 or ix + half + 1 > nx or iy + half + 1 > ny:
        return None
    sub = data[iy - half:iy + half + 1, ix - half:ix + half + 1]
    if mask[iy - half:iy + half + 1, ix - half:ix + half + 1].any():
        return None
    yy, xx = np.mgrid[iy - half:iy + half + 1, ix - half:ix + half + 1]
    off0 = np.median(sub)
    try:
        if shape is None:
            p0 = [sub.max() - off0, cx, cy, 3.0, 2.0, 0.0, off0]
            popt, pcov = curve_fit(gauss_ell, (xx, yy), sub.ravel(), p0=p0, maxfev=6000)
        else:
            sa, sb, th = shape
            f = lambda xy, amp, xc, yc, off: gauss_ell(xy, amp, xc, yc, sa, sb, th, off)
            p0 = [max(sub.max() - off0, 1.0), cx, cy, off0]
            q, qc = curve_fit(f, (xx, yy), sub.ravel(), p0=p0, maxfev=6000)
            popt = np.array([q[0], q[1], q[2], sa, sb, th, q[3]])
            pcov = np.zeros((7, 7)); idx = [0, 1, 2, 6]
            pcov[np.ix_(idx, idx)] = qc
    except Exception:
        return None
    if not np.all(np.isfinite(pcov)):
        return None
    perr = np.sqrt(np.diag(pcov))
    if abs(popt[1] - cx) > half or abs(popt[2] - cy) > half:
        return None
    if shape is None and not (0.5 < abs(popt[3]) < 10 and 0.5 < abs(popt[4]) < 10):
        return None
    return popt, perr


# ---------------- star centroids and WCS correction -----------------
sx, sy = wcs.all_world2pix(np.c_[gra_t, gdec_t], 0).T
near = (np.hypot(sx - x0, sy - y0) < args.fit_radius) & (sx > 10) & (sy > 10) & (sx < nx - 10) & (sy < ny - 10)
rows = []
for i in np.where(near)[0]:
    if not np.isfinite(gmag[i]) or gmag[i] < 15.5 or gmag[i] > 20.5:
        continue
    f = fit_ell(sx[i], sy[i]) if args.elliptical else fit_gauss(sx[i], sy[i])
    if f is None:
        continue
    popt, perr = f
    if perr[1] > 0.3 or perr[2] > 0.3:
        continue
    if args.elliptical:
        sa, sb, th = abs(popt[3]), abs(popt[4]), popt[5]
        if sb > sa:  # put the major axis first
            sa, sb, th = sb, sa, th + np.pi / 2
        th = (th + np.pi / 2) % np.pi - np.pi / 2
        rows.append((sx[i], sy[i], popt[1], popt[2], np.sqrt(sa * sb), gmag[i], sa, sb, th))
    else:
        rows.append((sx[i], sy[i], popt[1], popt[2], popt[3], gmag[i]))
rows = np.array(rows)
print(f"stars centroided: {len(rows)}")
dx = rows[:, 2] - rows[:, 0]
dy = rows[:, 3] - rows[:, 1]
A = np.c_[np.ones(len(rows)), rows[:, 0] - x0, rows[:, 1] - y0]
keep = np.ones(len(rows), bool)
for _ in range(5):
    cx_, *_ = np.linalg.lstsq(A[keep], dx[keep], rcond=None)
    cy_, *_ = np.linalg.lstsq(A[keep], dy[keep], rcond=None)
    rx = dx - A @ cx_
    ry = dy - A @ cy_
    rr = np.hypot(rx, ry)
    s = 1.4826 * np.median(rr[keep]) / 0.8326 if keep.sum() > 3 else rr.std()
    newkeep = rr < 3 * max(s, 0.02)
    if (newkeep == keep).all():
        break
    keep = newkeep
rms_x = np.std(rx[keep]) * pixscale
rms_y = np.std(ry[keep]) * pixscale
fwhm_star = 2.355 * np.median(rows[keep, 4])
print(f"WCS correction stars used {keep.sum()}/{len(rows)}; offset at target dx={cx_[0]*pixscale:+.3f}\" "
      f"dy={cy_[0]*pixscale:+.3f}\"; star residual RMS x={rms_x:.3f}\" y={rms_y:.3f}\"; FWHM={fwhm_star:.2f}px "
      f"({fwhm_star*pixscale:.2f}\")")
shape = None
if args.elliptical:
    shape = (float(np.median(rows[keep, 6])), float(np.median(rows[keep, 7])), float(np.median(rows[keep, 8])))
    print(f"star PSF (elliptical): sigma_major={shape[0]:.2f}px sigma_minor={shape[1]:.2f}px "
          f"theta={np.degrees(shape[2]):+.1f} deg from +x; implied trail length "
          f"{np.sqrt(max(shape[0]**2 - shape[1]**2, 0) * 12) * pixscale:.2f}\"")


def corrected_world(px, py):
    corr_x = cx_[0] + cx_[1] * (px - x0) + cx_[2] * (py - y0)
    corr_y = cy_[0] + cy_[1] * (px - x0) + cy_[2] * (py - y0)
    return wcs.all_pix2world([[px - corr_x, py - corr_y]], 0)[0]


# ---------------- target search -----------------
sig = fwhm_star / 2.355
if shape is not None:  # matched filter elongated like the stars (theta is near 0 or 90 deg here)
    ax_sig = (shape[1], shape[0]) if abs(np.cos(shape[2])) > 0.7 else (shape[0], shape[1])
    sm = gaussian_filter(np.where(mask, 0, data), ax_sig)
else:
    sm = gaussian_filter(np.where(mask, 0, data), sig)
_, bmed, bstd = sigma_clipped_stats(sm[int(y0) - 150:int(y0) + 150, int(x0) - 150:int(x0) + 150], sigma=3)
r_s = args.search / pixscale
yy, xx = np.mgrid[0:ny, 0:nx]
win = (np.abs(xx - x0) <= r_s + 2) & (np.abs(yy - y0) <= r_s + 2)
sub_idx = np.where(win & (np.hypot(xx - x0, yy - y0) <= r_s))
peak_i = np.argmax(sm[sub_idx])
py_, px_ = sub_idx[0][peak_i], sub_idx[1][peak_i]
peak_sig = (sm[py_, px_] - bmed) / bstd
print(f"brightest smoothed peak within {args.search}\": x={px_} y={py_} ({(sm[py_, px_]-bmed)/bstd:.1f} sigma smoothed), "
      f"{np.hypot(px_-x0, py_-y0)*pixscale:.2f}\" from prediction")

# aperture photometry and empirical noise from random blank apertures (control)
r_ap = max(1.0 * fwhm_star, 3.0)
if args.forced:
    fit = None
elif shape is not None:
    fit = fit_ell(px_, py_, half=max(8, int(3 * shape[0])), shape=shape)
    if fit is not None:
        fit = (np.array([fit[0][0], fit[0][1], fit[0][2], np.sqrt(shape[0] * shape[1]), fit[0][6]]),
               np.array([fit[1][0], fit[1][1], fit[1][2], 0.0, fit[1][6]]))
else:
    fit = fit_gauss(px_, py_, half=max(5, int(2 * fwhm_star)), sig0=sig)
if args.forced:
    # world = wcs(p - corr(p)); corr is ~constant over a pixel, so p = p0 + corr(p0)
    tx, ty = x0 + cx_[0], y0 + cy_[0]
    perr = [np.nan] * 5
    popt = [np.nan] * 5
elif fit is not None:
    popt, perr = fit
    tx, ty = popt[1], popt[2]
else:
    tx, ty = centroid_2dg(data[py_ - 6:py_ + 7, px_ - 6:px_ + 7]) + np.array([px_ - 6, py_ - 6])
    perr = [np.nan] * 5
    popt = [np.nan] * 5
bmed_t, _ = local_bkg(tx, ty, 3 * fwhm_star, 5 * fwhm_star)
flux_t = aperture_photometry(np.where(mask, 0, data) - bmed_t, CircularAperture((tx, ty), r_ap))["aperture_sum"][0]

rng = np.random.default_rng(args.seed)
rand_flux = []
attempts = 0
while len(rand_flux) < 300 and attempts < 5000:
    attempts += 1
    rx_ = x0 + rng.uniform(-200, 200)
    ry_ = y0 + rng.uniform(-200, 200)
    if rx_ < 20 or ry_ < 20 or rx_ > nx - 20 or ry_ > ny - 20:
        continue
    if np.hypot(rx_ - tx, ry_ - ty) < 4 * fwhm_star:
        continue
    if np.min(np.hypot(sx - rx_, sy - ry_)) < 4 * fwhm_star:
        continue
    iy, ix = int(ry_), int(rx_)
    if mask[iy - 8:iy + 9, ix - 8:ix + 9].any():
        continue
    b, _ = local_bkg(rx_, ry_, 3 * fwhm_star, 5 * fwhm_star)
    rand_flux.append(aperture_photometry(data - b, CircularAperture((rx_, ry_), r_ap))["aperture_sum"][0])
rand_flux = np.array(rand_flux)
_, rmed, rstd = sigma_clipped_stats(rand_flux, sigma=3)
snr = (flux_t - rmed) / rstd
n_above = int(np.sum(rand_flux - rmed >= flux_t - rmed))
print(f"target aperture S/N (empirical, {len(rand_flux)} blank apertures) = {snr:.2f}; blank apertures >= target: {n_above}")

# relative photometric zero point from Gaia G of the fitted stars (same aperture), for depth comparison
zps = []
for (gx, gy, mx, my, s_, gm) in rows[keep][:, :6]:
    b, _ = local_bkg(mx, my, 3 * fwhm_star, 5 * fwhm_star)
    fs = aperture_photometry(data - b, CircularAperture((mx, my), r_ap))["aperture_sum"][0]
    if fs > 0:
        zps.append(gm + 2.5 * np.log10(fs))
zp_g = float(np.median(zps))
mag_t = float(zp_g - 2.5 * np.log10(flux_t - rmed)) if flux_t - rmed > 0 else None
lim5 = float(zp_g - 2.5 * np.log10(5 * rstd))
print(f"Gaia-G-relative ZP={zp_g:.3f} ({len(zps)} stars); target mag(G-scale)={mag_t if mag_t is None else round(mag_t, 2)}; "
      f"5-sigma aperture limit={lim5:.2f}")

ra_m, dec_m = corrected_world(tx, ty)
ra_raw, dec_raw = wcs.all_pix2world([[tx, ty]], 0)[0]
# centroid uncertainty: max(fit error, FWHM/(2.355*SNR)) in each axis, plus star-fit systematics
cen_sig = fwhm_star / 2.355 / max(snr, 1) * pixscale
cen_x = cen_y = cen_sig
if shape is not None:  # per-axis floor: x is along the trail when theta is near 0
    big, small = shape[0] / max(snr, 1) * pixscale, shape[1] / max(snr, 1) * pixscale
    cen_x, cen_y = (big, small) if abs(np.cos(shape[2])) > 0.7 else (small, big)
fx = (perr[1] * pixscale) if np.isfinite(perr[1]) else cen_x
fy = (perr[2] * pixscale) if np.isfinite(perr[2]) else cen_y
sig_ra = float(np.hypot(max(fx, cen_x), rms_x / np.sqrt(keep.sum())))
sig_dec = float(np.hypot(max(fy, cen_y), rms_y / np.sqrt(keep.sum())))
pred = SkyCoord(args.ra * u.deg, args.dec * u.deg)
meas = SkyCoord(ra_m * u.deg, dec_m * u.deg)
dra = (meas.ra - pred.ra).wrap_at(180 * u.deg).to(u.arcsec).value * np.cos(np.radians(args.dec))
ddec = (meas.dec - pred.dec).to(u.arcsec).value
print(f"MEASURED RA={ra_m:.7f} Dec={dec_m:.7f}  sigma_RA*cosDec={sig_ra:.3f}\" sigma_Dec={sig_dec:.3f}\"")
print(f"offset from prediction: dRA*cosDec={dra:+.2f}\" dDec={ddec:+.2f}\"; raw-WCS vs corrected: "
      f"{SkyCoord(ra_raw*u.deg, dec_raw*u.deg).separation(meas).arcsec:.3f}\"")
print(f"target Gaussian sigma={popt[3]:.2f}px vs stars {sig:.2f}px")

out = dict(image=os.path.basename(args.image), hdu=args.hdu, mid_utc=args.utc, ra=ra_m, dec=dec_m,
           sigma_ra_arcsec=sig_ra, sigma_dec_arcsec=sig_dec, snr_empirical=float(snr),
           n_blank_apertures=int(len(rand_flux)), blank_ge_target=n_above,
           pred_ra=args.ra, pred_dec=args.dec, dra_arcsec=float(dra), ddec_arcsec=float(ddec),
           x=float(tx), y=float(ty), target_sigma_px=float(popt[3]), star_sigma_px=float(sig),
           n_stars_fit=int(keep.sum()), star_rms_x=float(rms_x), star_rms_y=float(rms_y),
           pixscale=float(pixscale), smoothed_peak_sigma=float(peak_sig), fwhm_arcsec=float(fwhm_star * pixscale),
           zp_gaiaG=zp_g, mag_gaiaG_scale=mag_t, lim5_gaiaG_scale=lim5, forced=bool(args.forced))
json.dump(out, open(args.out + ".json", "w"), indent=1)

# ---------------- figure -----------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
h = int(20 / pixscale)
cx, cy = int(round(x0)), int(round(y0))
cut = data[max(cy - h, 0):cy + h, max(cx - h, 0):cx + h]
_, cm, cs = sigma_clipped_stats(cut, sigma=3)
fig, ax = plt.subplots(1, 2, figsize=(8, 4))
for a, im, title in ((ax[0], cut, "image"), (ax[1], sm[max(cy - h, 0):cy + h, max(cx - h, 0):cx + h], "smoothed")):
    _, m2, s2 = sigma_clipped_stats(im, sigma=3)
    a.imshow(im, origin="lower", cmap="gray_r", vmin=m2 - 2 * s2, vmax=m2 + 6 * s2,
             extent=[max(cx - h, 0) - 0.5, cx + h - 0.5, max(cy - h, 0) - 0.5, cy + h - 0.5])
    a.plot(x0, y0, "b+", ms=14, label="prediction")
    a.add_patch(plt.Circle((tx, ty), 3 * sig, fill=False, color="r", label="measured"))
    a.set_title(title)
ax[0].legend(loc="upper right", fontsize=7)
fig.suptitle(f"{os.path.basename(args.image)} {args.utc}  S/N={snr:.1f}", fontsize=9)
fig.tight_layout()
fig.savefig(args.out + ".png", dpi=110)
print("wrote", args.out + ".json", args.out + ".png")
