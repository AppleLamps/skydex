"""TIC 19015141. Python 3.12, numpy, scipy, astropy, matplotlib, requests, pillow.
Run from a writable directory. All inputs and outputs stay in tic19015141-reduction.
Use a fresh working directory for a new download. Limit BLAS threads to one.
"""

import numpy as np, glob, json, csv
from astropy.io import fits
from astropy.wcs import WCS
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
from pathlib import Path
import os
from fetch import download


def retime(n, t, corr):
    ss = json.load(open(f"vec{n}.json"))["result"]
    assert (
        "TESS (spacecraft)" in ss and "Solar System Barycenter" in ss and "ICRF" in ss
    )
    lines = ss.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()
    samples = np.array(
        [[float(line.split(",")[k]) for k in (0, 2, 3, 4)] for line in lines]
    )
    # Remove the FFI correction, then project the TESS position toward this star.
    sc = t - corr
    unit = SkyCoord(138.342, -29.914888, unit="deg").cartesian.xyz.value
    delay = CubicSpline(
        samples[:, 0] - 2457000, samples[:, 1:] @ unit / 299792.458, extrapolate=False
    )(sc)
    assert np.isfinite(delay).all()
    return sc + delay / 86400


def getcut(n):
    (f,) = glob.glob(f"tess-s{n:04d}*fits")
    with fits.open(f) as a:
        z = a[1].data
        m = (
            (z["QUALITY"] == 0)
            & np.isfinite(z["TIME"])
            & np.isfinite(z["FLUX"]).all((1, 2))
        )
        # Preserve the partial S111 boundary if MAST appends more exposures.
        if n == 111:
            m &= z["TIME"] < 4383.753
        raw = z["TIME"][m].astype(float)
        assert (
            len(raw) == {35: 2815, 99: 8408, 110: 9114, 111: 4555}[n]
        ), "Archive sampling changed. Check quality flags and time cutoff."
        t = retime(n, raw, z["TIMECORR"][m].astype(float))
        print("Timing change in seconds", np.median(t - raw) * 86400)
        F = z["FLUX"][m].astype(float)
        w = WCS(a[2].header)
        x, y = w.all_world2pix([[138.342, -29.914888]], 0)[0]
        print(n, f, len(t), a[1].header.get("1CRV5P"), a[1].header.get("2CRV5P"), x, y)
    return t, F, w, x, y, raw


def clean(t, y):
    # piecewise linear trends in 0.20 d intervals, also cut at gaps
    b = np.cumsum((np.diff(np.floor((t - t.min()) * 5)) > 0) | (np.diff(t) > 0.03))
    b = np.r_[0, b]
    keep = np.ones(len(t), bool)
    for _ in range(3):
        r = np.zeros_like(y)
        for g in np.unique(b):
            i = np.where(b == g)[0]
            j = i[keep[i]]
            if len(j) < 10:
                keep[i] = False
                continue
            r[i] = y[i] - np.polyval(
                np.polyfit(t[j] - t[i[0]], y[j], 1), t[i] - t[i[0]]
            )
        keep &= abs(r) < 5 * 1.4826 * np.median(abs(r[keep]))
    return keep, r


def ext(t, F, x, y, k):
    Y, X = np.indices((11, 11))
    bg = np.median(F[:, (X == 0) | (Y == 0) | (X == 10) | (Y == 10)], axis=1)
    ap = (abs(X - x) <= k / 2) & (abs(Y - y) <= k / 2)
    P = F - bg[:, None, None]
    f = P[:, ap].sum(1)
    m, r = clean(t, (f / np.median(f) - 1) * 1e6)
    return t[m], r[m], P[m]


def fit(t, r, f, epoch=None):
    p = 2 * np.pi * (t - (t.mean() if epoch is None else epoch)) * f
    u = np.array([np.ones_like(t), np.cos(p), np.sin(p)]).T
    v = np.linalg.lstsq(u, r, rcond=None)[0]
    return np.hypot(v[1], v[2]), v, u


def fixed(t, r):
    a, v, u = fit(t, r, 64.97)
    alias = fit(t, r, 79.03)[0]
    ls = LombScargle(t, r, normalization="psd")
    f = np.arange(55, 71, 0.01)
    amp = (4 * ls.power(f) / len(t)) ** 0.5
    noise = np.median(amp[abs(f - 64.97) > 1])
    return [len(t), a, alias, noise, a / noise]


def flips(t, r):
    a, v, u = fit(t, r, 64.97)
    block = np.floor(2 * (t - t[0])).astype(int)
    B = np.array([np.bincount(block, weights=h * r) for h in np.linalg.pinv(u)[1:]])
    rng = np.random.default_rng(19015141)
    return sum(
        int(
            np.sum(
                np.linalg.norm(B @ rng.choice([-1.0, 1.0], (B.shape[1], 5000)), axis=0)
                >= a - 1e-8
            )
        )
        for _ in range(20)
    )


def spatial(n, tt, r, P, w, x, y):
    f = glob.glob(f"tess-s{n:04d}*fits")[0]
    h = fits.getheader(f, 1)
    c, d = f.split("-")[2], f.split("-")[3][0]
    X, Y = h["1CRV5P"] + x, h["2CRV5P"] + y
    files = sorted(glob.glob(f"prf/*-prf-{c}-{d}-*.fits"))
    assert len(files) == 4
    rows = [int(j[-17:-13]) for j in files]
    cols = [int(j[-9:-5]) for j in files]
    img = sum(
        fits.getdata(fn)
        * (1 - abs(X - cc) / np.ptp(cols))
        * (1 - abs(Y - rr) / np.ptp(rows))
        for fn, cc, rr in zip(files, cols, rows)
    )
    j, i = np.indices((11, 11))
    inside = (abs(i - x) < 2.5) & (abs(j - y) < 2.5)
    i = i[inside]
    j = j[inside]

    def template(a, b):
        return map_coordinates(img, [58 + 9 * (j - b), 58 + 9 * (i - a)], order=1)

    # Each pixel independently detrended, using times retained in the aperture fit.
    pix = P[:, inside]
    maps = []
    err = []
    for col in pix.T:
        good, v = clean(tt, col)
        u = tt[good]
        v = v[good]
        maps.append(fit(u, v, 64.97, tt.mean())[1][1:])
        foff = np.arange(55, 71, 0.06)
        foff = foff[abs(foff - 64.97) > 1]
        noise = np.sqrt(
            4
            * LombScargle(u, v, normalization="psd").power(foff, method="cython")
            / len(u)
        )
        err.append(np.median(noise) / np.sqrt(2 * np.log(2)))
    maps = np.array(maps)
    err = np.array(err)

    def cost(p, maps=maps, err=err):
        A = np.column_stack((template(*p), np.ones(len(i)))) / err[:, None]
        b = maps / err[:, None]
        return np.sum((b - A @ np.linalg.lstsq(A, b, rcond=None)[0]) ** 2)

    best = minimize(cost, [x, y], method="Nelder-Mead").x
    pos = minimize(
        lambda p: cost(p, np.median(pix, axis=0)[:, None], np.ones(len(i))),
        [x, y],
        method="Nelder-Mead",
    ).x

    target = SkyCoord(138.342, -29.914888, unit="deg")
    off = lambda p: target.separation(w.pixel_to_world(*p)).arcsec
    print("pos", best, off(best), "constant light", pos, off(pos))
    vals = []
    for a in cat["gaia_dr4_neighbors_60arcsec"]:
        xy = w.all_world2pix([[a["ra"], a["dec"]]], 0)[0]
        vals.append(cost(xy))
    print("best ids", np.argsort(vals)[:3], np.sort(vals)[:3])
    return off(best), np.array(vals)


def signal(t, r, center):
    peak = minimize_scalar(
        lambda v: -fit(t, r, v)[0],
        bounds=(center - 0.016, center + 0.016),
        method="bounded",
        options={"xatol": 1e-9},
    )
    return np.array([peak.x, -peak.fun, fit(t, r, 64.97)[0]])


def phase(a, b):
    # Predict S111 using only the frequency and phase fitted to S110.
    t, r = a
    ref = t.mean()
    freq = signal(t, r, 64.97)[0]
    h = fit(t, r, freq, ref)[1][1:]
    q = fit(*b, freq, ref)[1][1:]
    return np.angle(complex(*q) / complex(*h)) / (2 * np.pi)


def omit(t, r):
    g = np.floor(2 * (t - t[0])).astype(int)
    for k in np.unique(g):
        yield t[g != k], r[g != k]


def jackerr(samples):
    v = np.array(samples)
    return np.std(v, axis=0) * np.sqrt(len(v) - 1)


def phase_check(a, b):
    estimate = phase(a, b)

    def wrap(p):
        return (p - estimate + 0.5) % 1 - 0.5

    e1 = jackerr([wrap(phase(x, b)) for x in omit(*a)])
    e2 = jackerr([wrap(phase(a, x)) for x in omit(*b)])
    return estimate, np.hypot(e1, e2), b[0].mean() - a[0].mean()


work = Path("tic19015141-reduction")
work.mkdir(exist_ok=True)
os.chdir(work)
download()
LC = {}
orig = {}
cat = json.load(open("gaia_galah_catalog_snapshot.json"))
scores = []
rows = []
for n in (35, 99, 110, 111):
    t, F, w, x, y, raw = getcut(n)
    tt, r, P = ext(t, F, x, y, 3)
    LC[n] = (tt, r)
    orig[n] = ext(raw, F, x, y, 3)[:2]
    alternate_lcs = [ext(t, F, x, y, k)[:2] for k in [1, 2, 4]]
    alternatives = [fixed(*lc)[1] for lc in alternate_lcs]
    alternate_freqs = [signal(*lc, 64.967)[0] for lc in alternate_lcs]
    halves = [fit(tt[i], r[i], 64.97)[0] for i in np.array_split(np.arange(len(tt)), 2)]
    a = fixed(tt, r)
    b = flips(tt, r)
    f = np.arange(40, 71.9 if n == 35 else 215, 0.002)
    ls = LombScargle(tt, r, normalization="psd")
    amp = np.sqrt(4 * ls.power(f) / len(tt))
    pk = f[amp.argmax()]
    peak = minimize_scalar(
        lambda v: -fit(tt, r, v)[0],
        bounds=(pk - 0.006, pk + 0.006),
        method="bounded",
        options={"xatol": 1e-9},
    )
    print(n, a, b, peak.x, -peak.fun, 1440 / peak.x)
    np.savetxt(
        f"lc{n}.csv",
        np.column_stack([tt, r]),
        fmt=["%.10f", "%.6f"],
        delimiter=",",
        header="time_BTJD,flux_residual_ppm",
        comments="",
    )
    dist, s = spatial(n, tt, r, P, w, x, y)
    scores.append(s)
    err = jackerr([signal(u, v, peak.x) for u, v in omit(tt, r)])
    rows.append(
        [
            n,
            *a,
            b,
            peak.x,
            -peak.fun,
            1440 / peak.x,
            dist,
            *err,
            *alternatives,
            *halves,
            *alternate_freqs,
        ]
    )
with open("sectors.csv", "w") as out:
    writer = csv.writer(out)
    writer.writerow(
        "sector,N,ppm64.97,ppm79.03,median_noise_ppm,amp_over_noise,exceedances_100000,broad_peak_per_day,peak_ppm,period_min,PRF_offset_arcsec,se_freq,se_peak_ppm,se_fixed_ppm,ppm_1x1,ppm_2x2,ppm_4x4,ppm_first_half,ppm_second_half,freq_1x1,freq_2x2,freq_4x4".split(
            ","
        )
    )
    writer.writerows(rows)
with open("positions.csv", "w") as out:
    writer = csv.writer(out)
    writer.writerow(
        "gaia_id,G,separation_arcsec,score35,score99,score110,score111,total".split(",")
    )
    for z, s in zip(cat["gaia_dr4_neighbors_60arcsec"], np.array(scores).T):
        writer.writerow(
            [z["source_id"], z["phot_g_mean_mag"], z["sep_arcsec"], *s, sum(s)]
        )

with open("phase.csv", "w") as out:
    wr = csv.writer(out)
    wr.writerow(
        ["time_basis", "lag_cycles", "jackknife_se_cycles", "mean_time_gap_days"]
    )
    for key, lcs in [("TESScut", orig), ("target", LC)]:
        vals = phase_check(lcs[110], lcs[111])
        print(key, vals)
        wr.writerow([key, *vals])

import matplotlib.pyplot as plt

ink = "#11263b"
mute = "#476078"
blue = "#005e9d"
amber = "#ae4a04"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": mute,
        "xtick.color": mute,
        "ytick.color": mute,
        "axes.edgecolor": "#c3d2df",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
    }
)
fig = plt.figure(figsize=(12, 7.6), facecolor="white")
fig.text(
    0.062,
    0.933,
    "TIC 19015141   /   TESS PHOTOMETRY                                         16 DEC 2026",
    color=blue,
    size=11,
    weight="bold",
)
fig.text(
    0.06,
    0.865,
    "The 22.16-minute signal returns in two later sectors",
    size=23,
    weight="bold",
)
fig.text(
    0.061,
    0.822,
    "Each sector peaks near 64.97 cycles per day. The curve at right uses the same Sector 110 fit in both rows.",
    color=mute,
    size=12,
)
gs = fig.add_gridspec(
    2, 2, left=0.095, right=0.966, bottom=0.16, top=0.73, hspace=0.47, wspace=0.28
)
for k, n in enumerate([110, 111]):
    t, r = np.loadtxt(f"lc{n}.csv", delimiter=",", skiprows=1).T
    col = [blue, amber][k]
    ax = fig.add_subplot(gs[k, 0])
    bx = fig.add_subplot(gs[k, 1])
    f = np.arange(64.55, 65.39001, 0.0005)
    a = np.sqrt(
        4 * LombScargle(t, r, normalization="psd").power(f, method="cython") / len(t)
    )
    ax.plot(f, a, color=col, lw=1.8)
    ax.fill_between(f, 0, a, color=col, alpha=0.08)
    ax.set(
        xlim=(64.55, 65.39),
        ylim=(0, 680),
        xticks=[64.6, 64.8, 64.97, 65.15, 65.35],
        ylabel="Semi-amplitude (ppm)",
    )
    ax.set_title(
        [
            "Sector 110   ·   Oct 31 – Nov 26",
            "Sector 111   ·   Nov 26 – Dec 9  (partial)",
        ][k],
        loc="left",
        fontsize=13,
        pad=9,
    )
    ax.text(
        0.96,
        0.88,
        f"{rows[k+2][7]:.4f} / day",
        transform=ax.transAxes,
        color=col,
        ha="right",
        va="top",
        weight="bold",
    )
    if k == 0:
        ref = t.mean()
        freq = np.loadtxt("sectors.csv", delimiter=",", skiprows=1)[2, 7]
        amp, v, _ = fit(t, r, freq, ref)
        phi0 = np.arctan2(v[2], v[1]) / (2 * np.pi)
    ph = ((t - ref) * freq - phi0 + 0.5) % 1 - 0.5
    bins = np.linspace(-0.5, 0.5, 17)
    loc = (bins[1:] + bins[:-1]) / 2
    vals = [r[(ph >= l) & (ph < h)] for l, h in zip(bins, bins[1:])]
    q = np.linspace(-0.5, 0.5, 251)
    bx.plot(q, amp * np.cos(2 * np.pi * q), color=ink, lw=1.9, ls="--")
    bx.errorbar(
        loc,
        [z.mean() for z in vals],
        yerr=[z.std() / np.sqrt(len(z)) for z in vals],
        fmt="o",
        color=col,
        ms=5.7,
        capsize=2,
        lw=1.2,
    )
    bx.set_title(
        ["Sector 110 fit", "Sector 111 with no phase adjustment"][k],
        loc="left",
        fontsize=13,
        pad=9,
    )
    bx.set(
        xlim=(-0.5, 0.5),
        ylim=(-1100, 1100),
        xticks=[-0.5, -0.25, 0, 0.25, 0.5],
        ylabel="Relative flux (ppm)",
    )
    for b in [ax, bx]:
        b.grid(axis="y", alpha=0.27)
        b.set_axisbelow(True)
    if k:
        ax.set_xlabel("Frequency (cycles per day)")
        bx.set_xlabel("Phase from Sector 110 maximum (cycles)")
fig.text(
    0.06,
    0.048,
    "MAST TESScut  •  200 s cadence  •  3 × 3 pixels  •  Points show 16 phase-bin means with standard errors. The source is unresolved.",
    color=mute,
    fontsize=10,
)
fig.savefig("phase.webp", dpi=140, pil_kwargs={"quality": 90})
