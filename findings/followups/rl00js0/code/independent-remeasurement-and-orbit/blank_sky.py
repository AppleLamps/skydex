"""Static-sky check at a measured mover position.

1. Parse Legacy Survey viewer cat.json (HTML table) and list catalogued sources within R arcsec.
2. For each coadd cutout (FITS, target at centre), measure forced aperture S/N at the centre
   against random blank apertures, and render a panel PNG.

Usage: blank_sky.py RA DEC CAT_HTML OUT_PNG CUT1.fits [CUT2.fits ...]
"""
import re
import sys

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from photutils.aperture import CircularAperture, aperture_photometry

ra0, dec0, cat, outpng = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
cuts = sys.argv[5:]

html = open(cat, encoding="utf-8", errors="replace").read()
if "Server Error" in html or "<tr>" not in html:
    # the viewer answers an empty box with HTTP 500, so an error page never counts as "no source"
    sys.exit(f"{cat}: catalogue query returned no table (server error or empty box); widen the box and retry")
rows = re.findall(r"<tr>(.*?)</tr>", html, flags=re.S)
table = [[re.sub(r"<.*?>", "", c).strip() for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", r, flags=re.S)] for r in rows]
cols = {t[0]: t[1:] for t in table if t}
print("catalog columns:", list(cols)[:20])
if "ra" in cols and "dec" in cols:
    ra = np.array(cols["ra"], float)
    dec = np.array(cols["dec"], float)
    sep = np.hypot((ra - ra0) * np.cos(np.radians(dec0)), dec - dec0) * 3600
    order = np.argsort(sep)
    for i in order[:5]:
        extra = {k: cols[k][i] for k in ("type", "flux_g", "flux_r", "flux_i", "flux_z") if k in cols}
        print(f"  DR10 source sep={sep[i]:.2f}\" {extra}")
    print(f"nearest DR10 catalog source: {sep.min():.2f}\" (catalogue box returned {len(ra)} sources)")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, axes = plt.subplots(1, len(cuts), figsize=(3 * len(cuts), 3.2))
axes = np.atleast_1d(axes)
rng = np.random.default_rng(2)
for a, f in zip(axes, cuts):
    d = fits.getdata(f).astype(float)
    d = np.nan_to_num(d)
    ny, nx = d.shape
    c = ((nx - 1) / 2, (ny - 1) / 2)
    r = 4.0
    _, med, std = sigma_clipped_stats(d, sigma=3)
    fc = aperture_photometry(d - med, CircularAperture(c, r))["aperture_sum"][0]
    rf = []
    for _ in range(400):
        p = (rng.uniform(10, nx - 10), rng.uniform(10, ny - 10))
        if np.hypot(p[0] - c[0], p[1] - c[1]) < 10:
            continue
        rf.append(aperture_photometry(d - med, CircularAperture(p, r))["aperture_sum"][0])
    rf = np.array(rf)
    _, rmed, rstd = sigma_clipped_stats(rf, sigma=3)
    snr = (fc - rmed) / rstd
    print(f"{f}: forced centre aperture S/N = {snr:+.2f} (vs {len(rf)} random apertures)")
    a.imshow(d, origin="lower", cmap="gray_r", vmin=med - 2 * std, vmax=med + 8 * std)
    a.add_patch(plt.Circle(c, 6, fill=False, color="r"))
    a.set_title(f"{f.split('_')[-1].replace('.fits','')}  S/N {snr:+.1f}", fontsize=9)
    a.set_xticks([]); a.set_yticks([])
fig.suptitle(f"Legacy Survey DR10 coadd at measured position {ra0:.5f} {dec0:+.5f}", fontsize=9)
fig.tight_layout()
fig.savefig(outpng, dpi=100)
print("wrote", outpng)
