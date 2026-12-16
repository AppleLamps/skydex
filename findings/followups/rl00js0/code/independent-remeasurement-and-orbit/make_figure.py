"""Diagnostic figure for the RL00js0 follow-up.

Top row: our detections (N up, E left, 16" field, centred on our measured position), and the mean of the
three 2023 CFHT frames centred on the blind prediction of the fit that leaves 2023 out.
Bottom row: off-epoch DECam frames at the 2019-05-14 position (static-sky controls), the Legacy Survey DR10
r coadd at the 2023 position, and the O-C residuals of the independent orbit fit (2026 Fink alerts held out).

Usage: make_figure.py OUT_DIR(with measurement JSONs + fit_v2*.json) DATA_DIR OUT.webp
"""
import json
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates

warnings.simplefilter("ignore", FITSFixedWarning)
outdir, datadir, outfile = sys.argv[1], sys.argv[2], sys.argv[3]
HALF = 8.0   # arcsec
NPIX = 81


def stamp(fitsfile, ra, dec, hdu=1):
    hl = fits.open(fitsfile)
    h = hl[hdu] if len(hl) > hdu and hl[hdu].data is not None else [x for x in hl if x.data is not None][0]
    w = WCS(h.header)
    d = h.data.astype(float)
    off = np.linspace(-HALF, HALF, NPIX) / 3600.0
    ex, ny_ = np.meshgrid(-off, off)            # east to the left: x increases westward
    dd = dec + ny_
    rr = ra + ex / np.cos(np.radians(dec))
    px, py = w.all_world2pix(rr.ravel(), dd.ravel(), 0)
    img = map_coordinates(d, [py, px], order=1, mode="nearest").reshape(NPIX, NPIX)
    _, m, s = sigma_clipped_stats(img, sigma=3)
    return img, m, s


def show(ax, fitsfile, js, title, ra=None, dec=None, ring=True, img=None, label=None):
    j = json.load(open(f"{outdir}/{js}.json")) if js else {}
    ra = j["ra"] if ra is None else ra
    dec = j["dec"] if dec is None else dec
    if img is None:
        img, m, s = stamp(fitsfile, ra, dec)
    else:
        _, m, s = sigma_clipped_stats(img, sigma=3)
    ax.imshow(img, origin="lower", cmap="gray_r", vmin=m - 1.5 * s, vmax=m + 6 * s,
              extent=[HALF, -HALF, -HALF, HALF])
    if ring:
        ax.add_patch(plt.Circle((0, 0), 1.6, fill=False, color="#dc2626", lw=1.2))
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, fontsize=7.5)
    ax.text(0.03, 0.04, label or f"S/N {j['snr_empirical']:.1f}", transform=ax.transAxes, fontsize=7,
            color="#1d4ed8", bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))


fig, axes = plt.subplots(2, 5, figsize=(12.0, 5.3))
show(axes[0, 0], f"{datadir}/cfht/1938240p_ccd17.fits", "cfht_1938240", "CFHT 1938240p  2016-06-07 09:14\nw (gri), 60 s")
show(axes[0, 1], f"{datadir}/cfht/1938250p_ccd17.fits", "cfht_1938250", "CFHT 1938250p  2016-06-07 09:32\nw (gri), 60 s")
show(axes[0, 2], f"{datadir}/decam/ooi_857769_S18.fits.fz", "decam_857769", "DECam 857769 S18  2019-05-14\ni, 90 s")
show(axes[0, 3], f"{datadir}/decam/ooi_0608a.fits.fz", "decam_863505", "DECam 863505 S7  2019-06-08\ng, 90 s")

# 2023: mean of the three trailed frames, each resampled at the blind prediction of the fit without 2023
d23 = json.load(open(f"{outdir}/fit_v2_drop2023.json"))["held_out"]
imgs = []
for h_, e in zip(d23, ("2880160p", "2880169p", "2880173p")):
    j = json.load(open(f"{outdir}/cfht2023_{e}.json"))
    pra = j["ra"] - h_["dra"] / 3600 / np.cos(np.radians(j["dec"]))
    pdec = j["dec"] - h_["ddec"] / 3600
    imgs.append(stamp(f"{datadir}/cfht2023/{e}_ccd18.fits", pra, pdec)[0])
show(axes[0, 4], None, "cfht2023_2880160p", "CFHT 2880160p+169p+173p  2023-06-22\nw (gri), 3 x 40 s, mean", 0, 0,
     img=np.mean(imgs, axis=0), label="centred on blind prediction")

ra19, dec19 = 245.3050639, -10.3658233
show(axes[1, 0], f"{datadir}/decam/ctl_d6127abc1a9121eb5e390936addf7541.fits.fz", "ctl_987952",
     "Same sky as 2019-05-14, 2021-04-23\n(987952) i, 90 s: empty", ra19, dec19)
show(axes[1, 1], f"{datadir}/decam/ctl_bec1279f51cf7265ab2b27cfdc4c8d38.fits.fz", "ctl_1194310",
     "Same sky as 2019-05-14, 2023-04-14\n(1194310) i, 90 s: empty", ra19, dec19)
show(axes[1, 2], f"{datadir}/decam/ctl_105a0dc16d0344ab22bb6d71fc714a5a.fits.fz", "ctl_413735",
     "Same sky as 2019-05-14, 2015-02-24\n(413735) r, 150 s: empty", ra19, dec19)
j23 = json.load(open(f"{outdir}/cfht2023_2880169p.json"))
show(axes[1, 3], f"{datadir}/ls/cut_2023_r.fits", None, "Same sky as 2023-06-22\nLegacy Survey DR10 r coadd: empty",
     j23["ra"], j23["dec"], label="static-sky check")

fit = json.load(open(f"{outdir}/fit_v2.json"))
ax = axes[1, 4]
groups = [("1938", "#f59e0b", "CFHT 2016 (ours)"), ("ooi", "#2563eb", "DECam 2019 (ours)"),
          ("2880", "#9333ea", "CFHT 2023 (ours)"), ("ITF", "#16a34a", "Rubin ITF 2025")]
for pre, col, name in groups:
    r = [x for x in fit["resid"] if x["label"].startswith(pre)]
    ax.scatter([x["dra"] for x in r], [x["ddec"] for x in r], s=14, color=col, label=name, zorder=3)
r = fit["held_out"]
ax.scatter([x["dra"] for x in r], [x["ddec"] for x in r], s=22, facecolor="none", edgecolor="#dc2626", lw=1.2,
           label="Rubin/Fink 2026, held out", zorder=4)
ax.axhline(0, color="0.7", lw=0.6); ax.axvline(0, color="0.7", lw=0.6)
ax.set_xlim(0.45, -0.45); ax.set_ylim(-0.45, 0.45); ax.set_aspect("equal")
ax.tick_params(labelsize=6.5)
ax.set_xlabel("O-C  RA cos Dec (arcsec)", fontsize=7); ax.set_ylabel("O-C  Dec (arcsec)", fontsize=7)
el = fit["elements"]; sg = fit["sigma"]
ax.set_title(f"Independent N-body fit, {fit['n_obs']} obs\nq = {el['q']:.4f} ± {sg['q']:.4f} au, RMS {fit['rms_1d_arcsec']:.3f}\"",
             fontsize=7.5)
ax.legend(fontsize=5.6, loc="lower left", frameon=False)
fig.text(0.5, 0.005, "Stamps 16\" x 16\", North up, East left; red ring (1.6\" radius) marks our measured position "
         "(top, except the 2023 mean, centred on the blind prediction) and the measured 2019-05-14 and 2023-06-22 "
         "positions (bottom).", ha="center", fontsize=7)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(outfile.replace(".webp", ".png"), dpi=110)
from PIL import Image
im = Image.open(outfile.replace(".webp", ".png")).convert("RGB")
for q in (85, 78, 70, 60):
    im.save(outfile, "WEBP", quality=q, method=6)
    import os
    if os.path.getsize(outfile) <= 150_000:
        break
print("wrote", outfile, os.path.getsize(outfile), "bytes")
