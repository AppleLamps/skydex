"""Fixed-sample GCT0010 image audit. Run with Python 3.13 and a writable cache.
Dependencies tested: astropy 8.0.3, numpy 2.5.5, scipy 1.18.1, matplotlib
3.11.2, requests 2.34.2, Pillow 13.0.0. Allow about 600 MB of scratch space.
The optional first argument specifies a cache directory. Network errors stop
the run. Previously retrieved inputs are reused. Keep this cache private.

Parent elements from cb371266b6e478f4d660b5ddba67adc74f955b47, heliocentric
ecliptic J2000. Rotate to equatorial, add the barycentric Sun, integrate a
massless particle against Astropy's builtin Sun and four giant planets.
Use geometric topocentric coordinates with iterated light time. No fit or
empirical shift of the published orbit. This is an approximate propagator.
All scores are diagnostics on real fields and share correlated pixels.
"""

import sys
import warnings
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy.coordinates import EarthLocation
from astropy.coordinates import get_body_barycentric as pos
from astropy.coordinates import get_body_barycentric_posvel as pv
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS, FITSFixedWarning
from PIL import Image
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter, shift
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.spatial.transform import Rotation

plt.switch_backend("Agg")
iers.conf.auto_download = False
epoch = 2460654.5


def orbit():
    a, e, M = 56.1100661, 0.2672475, np.radians(262.29657)
    E = M
    for _ in range(15):
        E = M + e * np.sin(E)
    mu = 0.01720209895**2
    rot = Rotation.from_euler("x", 23.43929111, degrees=True) * Rotation.from_euler(
        "zxz", [203.22807, 10.68925, 321.53856], degrees=True
    )
    r = rot.apply([np.cos(E) - e, np.sin(E) * np.sqrt(1 - e * e), 0]) * a
    v = (
        rot.apply([-np.sin(E), np.cos(E) * np.sqrt(1 - e * e), 0])
        * np.sqrt(mu / a)
        / (1 - e * np.cos(E))
    )
    sun, vel = pv("sun", Time(epoch, format="jd", scale="tdb"))
    state = np.r_[r + sun.xyz.value, v + vel.xyz.value]
    t = Time(np.arange(2454000, 2464000, 5), format="jd", scale="tdb")
    bodies = CubicSpline(
        t.jd,
        np.stack(
            [
                pos(b, t).xyz.value.T
                for b in ["sun", "jupiter", "saturn", "uranus", "neptune"]
            ],
            axis=1,
        ),
    )
    mass = mu / np.array([1, 1047.3486, 3497.898, 22902.98, 19412.24])

    def rate(t, q):
        d = bodies(t) - q[:3]
        return np.r_[q[3:], (mass / np.linalg.norm(d, axis=1) ** 3) @ d]

    return [
        solve_ivp(
            rate,
            (epoch, end),
            state,
            rtol=1e-12,
            atol=1e-14,
            dense_output=True,
            max_step=50,
        ).sol
        for end in [2454000, 2463995]
    ]


sol = orbit()


def sky(t, site=(-70.8065, -30.169, 2200)):
    jd = t.tdb.jd
    obs = (
        pos("earth", t).xyz.value.T
        + EarthLocation.from_geodetic(*site).get_gcrs_posvel(t)[0].xyz.to_value("au").T
    )
    lt = 0.33
    for j in range(3):
        d = np.array([sol[int(ti > epoch)](ti)[:3] for ti in jd - lt]) - obs
        delta = np.linalg.norm(d, axis=1)
        lt = delta / 173.1446327
    r = np.linalg.norm(obs + d - pos("sun", t).xyz.value.T, axis=1)
    return np.c_[
        np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 360,
        np.degrees(np.arcsin(d[:, 2] / delta)),
        delta,
        r,
    ]


warnings.simplefilter("ignore", FITSFixedWarning)
cache = Path(sys.argv[1] if len(sys.argv) > 1 else "gct0010-cache")
cache.mkdir(exist_ok=True, parents=True)
detectors = [
    "779900-N18",
    "780740-N18",
    "789419-N22",
    "790941-N18",
    "808538-N25",
    "347141-S10",
    "694971-N26",
    "695690-N26",
    "768846-N14",
    "768839-N18",
    "790906-N22",
    "783576-S8",
    "554293-S9",
    "808540-S10",
    "695695-N14",
    "779900-N17",
    "695690-N18",
]


def fetch(name, url, params=None):
    f = cache / name
    if not f.exists():
        res = requests.get(url, params=params, timeout=20)
        res.raise_for_status()
        f.write_bytes(res.content)
    return f


def frame(i, k):
    path = fetch(
        f"{i}{k}.fits",
        f"https://www.legacysurvey.org/viewer/{k}-data/ls-dr10/decam-{detectors[i]}",
    )
    with fits.open(path) as hd:
        h = hd[0].header.copy()
        h.update(hd[1].header)
        assert h["EXPNUM"] == int(detectors[i].split("-")[0])
        return h, hd[1].data


def gaia(i, ra, dec, t):
    q = f"SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.1)) AND phot_g_mean_mag BETWEEN 16 AND 20 AND pmra IS NOT NULL ORDER BY source_id"
    f = fetch(
        f"{i}gaia.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        {"request": "doQuery", "lang": "adql", "format": "csv", "query": q},
    )
    a, b, u, v = np.loadtxt(f, delimiter=",", skiprows=1, usecols=(1, 2, 3, 4)).T
    dt = (t.jyear - 2016) / 3.6e6
    return np.c_[a + dt * u / np.cos(np.radians(b)), b + dt * v]


def mad(z):
    return 1.4826 * np.nanmedian(abs(z - np.nanmedian(z)))


def cut(im, xy, n):
    x, y = np.rint(xy).astype(int)
    return im[y - n : y + n + 1, x - n : x + n + 1]


def grid(n):
    return np.mgrid[-n : n + 1, -n : n + 1][::-1]


def profile(im, bad, xy, sig):
    x, y = grid(13)
    centers = []
    stars = []
    for p in xy:
        if np.min(np.r_[p, np.array(im.shape[::-1]) - p]) < 18 or cut(bad, p, 13).any():
            continue
        z = cut(im, p, 13).astype(float)
        z -= np.median(z)
        if z.max() < 15 * mad(z) or z.max() > 30000:
            continue
        dx, dy = p - np.round(p)
        for _ in range(9):
            w = z * np.exp(-((x - dx) ** 2 + (y - dy) ** 2) / (2 * sig**2))
            dx, dy = (w * x).sum() / w.sum(), (w * y).sum() / w.sum()
        cen = np.round(p) + [dx, dy]
        if not np.linalg.norm(cen - p) < 3:
            continue
        z = shift(z, (-dy, -dx))[3:-3, 3:-3]
        centers.append(cen - p)
        stars.append(z / z[10, 10])
    delta = np.median(centers, axis=0)
    good = np.linalg.norm(centers - delta, axis=1) < 0.8
    assert good.sum() >= 4
    kernel = np.median(np.array(stars)[good], axis=0)
    kernel = np.maximum(kernel, 0)
    return np.median(np.array(centers)[good], axis=0), kernel / kernel.sum(), good.sum()


def analyse(i):
    h, im = frame(i, "image")
    bad = frame(i, "dq")[1] != 0
    w = WCS(h, naxis=2)
    t = Time([h["MJD-OBS"] + h["EXPTIME"] / 172800], format="mjd")
    point = sky(t)[0]
    if i >= 11:
        target = {14: 1, 15: 2, 16: 2}.get(i, 5)
        point = np.load(cache / f"{target}cut.npz")["point"]
    ra, dec = point[:2]
    if i < 5:
        assert abs((t[0] - Time(rows[i][3])).sec) < 0.1
        ra, dec = map(float, rows[i][4:6])
    elif i <= 10:
        ra, dec = [
            [26.98295378, 21.97892066],
            [27.88715256, 22.5509144],
            [27.86015686, 22.5398306],
            [29.42178607, 23.05561397],
            [29.42190191, 23.05562025],
            [28.62856255, 22.85422168],
        ][i - 5]
    else:
        ra, dec = round(ra, 8), round(dec, 8)
    stars = gaia(i, ra, dec, t[0])
    delta, k, n = profile(im, bad, w.all_world2pix(stars, 0), h["FWHM"] / 2.355)
    p = w.all_world2pix([point[:2]], 0)[0] + delta
    ref = p.copy()
    if min(*p, *(im.shape[::-1] - p)) < 61:
        print(i, "edge", p)
        if i == 9:
            return
        p = p + 62
        im = np.pad(im, 62)
        bad = np.pad(bad, 62, constant_values=True)

    b = cut(bad, p, 60)
    z = cut(im, p, 60).astype(float)
    z -= np.median(z[~b])
    z[b] = 0
    x, y = grid(60)
    x, y = x - p[0] + round(p[0]), y - p[1] + round(p[1])
    rad = np.hypot(x, y)

    def conv(a):
        return fftconvolve(a, k[::-1, ::-1], mode="same")

    valid = conv(b.astype(float)) < 0.025
    bg = valid & (rad > 25) & (rad < 50)
    smooth = conv(z)
    noise = mad(smooth[bg])
    score = (smooth - np.median(smooth[bg])) / noise

    def evalpos(dx, dy):
        return map_coordinates(k, [10 + y - dy, 10 + x - dx], order=3)

    f0 = np.sum(evalpos(0, 0) * z) / np.sum(k * k)
    core = (rad < 9) & ~b

    def err(par):
        dx, dy, f, c = par
        return (
            f * map_coordinates(k, [10 + y[core] - dy, 10 + x[core] - dx]) + c - z[core]
        )

    dx, dy, f, _ = least_squares(
        err, [0, 0, f0, 0], bounds=([-3, -3, -np.inf, -np.inf], [3, 3, np.inf, np.inf])
    ).x
    offset = (w.all_pix2world([ref - delta + [dx, dy]], 0)[0] - point[:2]) * [
        3600 * np.cos(np.radians(dec)),
        3600,
    ]
    if i < 11:
        coord = point[:2] + offset / [3600 * np.cos(np.radians(point[1])), 3600]
        print("measured RA Dec, separation (arcsec)", coord, np.linalg.norm(offset))
    print(
        i,
        detectors[i],
        t[0].isot,
        point[:2],
        np.round(p, 2),
        n,
        delta.round(2),
        "masked",
        b[rad < 6].sum(),
        "score",
        round(score[60, 60], 2),
        "offset",
        offset.round(3),
        "flux",
        round(f),
        flush=True,
    )
    np.savez(
        cache / f"{i}cut.npz",
        z=z,
        b=b,
        x=x,
        y=y,
        k=k,
        score=score,
        noise=noise,
        dx=dx,
        dy=dy,
        f=f,
        mjd=t.mjd[0],
        n=n,
        point=point,
        offset=offset,
        delta=delta,
    )


def stack():
    maps = []
    times = []
    bands = []
    # Fixed r/i sample from STScI ps1filenames.py type=warp along the orbit.
    # False flags are retrieval timeouts, never counted as non-detections.
    visits = [
        (
            "55467.54917",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.55467_54917.fits",
            24.05127608859811,
            20.83891605128364,
            True,
        ),
        (
            "55467.54984",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.55467_54984.fits",
            24.051267512174192,
            20.838913680397237,
            True,
        ),
        (
            "55467.56069",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.55467_56069.fits",
            24.051128701776538,
            20.838875291838193,
            True,
        ),
        (
            "55467.5617863",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.55467_56179.fits",
            24.051114684089026,
            20.83887141366925,
            True,
        ),
        (
            "55472.53955",
            "/rings.v3.skycell/1770/029/rings.v3.skycell.1770.029.wrp.r.55472_53955.fits",
            23.985883178861748,
            20.820604011445017,
            True,
        ),
        (
            "55472.55058",
            "/rings.v3.skycell/1770/029/rings.v3.skycell.1770.029.wrp.r.55472_55058.fits",
            23.985737328839853,
            20.820560606820354,
            True,
        ),
        (
            "55512.26693",
            "/rings.v3.skycell/1769/010/rings.v3.skycell.1769.010.wrp.r.55512_26693.fits",
            23.447955662530113,
            20.623260408998263,
            False,
        ),
        (
            "55512.26883",
            "/rings.v3.skycell/1769/010/rings.v3.skycell.1769.010.wrp.r.55512_26883.fits",
            23.44793165816767,
            20.623249649835355,
            True,
        ),
        (
            "55512.28846",
            "/rings.v3.skycell/1769/010/rings.v3.skycell.1769.010.wrp.r.55512_28846.fits",
            23.447683927529187,
            20.623138433916203,
            False,
        ),
        (
            "55512.28988",
            "/rings.v3.skycell/1769/010/rings.v3.skycell.1769.010.wrp.r.55512_28988.fits",
            23.447666026940805,
            20.623130385018683,
            True,
        ),
        (
            "55815.44485",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.i.55815_44485.fits",
            24.876657627289696,
            21.160297652640903,
            False,
        ),
        (
            "55815.45708",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.i.55815_45708.fits",
            24.87652742081831,
            21.160274783004652,
            False,
        ),
        (
            "55842.56066",
            "/rings.v3.skycell/1770/027/rings.v3.skycell.1770.027.wrp.r.55842_56066.fits",
            24.542048734398087,
            21.07778402852045,
            True,
        ),
        (
            "55842.57148",
            "/rings.v3.skycell/1770/027/rings.v3.skycell.1770.027.wrp.r.55842_57148.fits",
            24.54190255736489,
            21.077738418921776,
            True,
        ),
        (
            "56234.46122",
            "/rings.v3.skycell/1770/037/rings.v3.skycell.1770.037.wrp.i.56234_46122.fits",
            24.797633657010635,
            21.223937375238794,
            True,
        ),
        (
            "56288.29703",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.56288_29703.fits",
            24.285020898540694,
            20.945054285426927,
            True,
        ),
        (
            "56288.29769",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.56288_29769.fits",
            24.285018449255546,
            20.94505160885931,
            True,
        ),
        (
            "56288.31071",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.56288_31071.fits",
            24.284970273532487,
            20.944998828442888,
            True,
        ),
        (
            "56288.31137",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.i.56288_31137.fits",
            24.284967838575458,
            20.944996154060874,
            True,
        ),
        (
            "56290.27804",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.r.56290_27804.fits",
            24.27804159331896,
            20.937313664171494,
            True,
        ),
        (
            "56290.27865",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.r.56290_27865.fits",
            24.278039633345827,
            20.937311282510343,
            False,
        ),
        (
            "56290.29064",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.r.56290_29064.fits",
            24.278001231953354,
            20.937264484183725,
            True,
        ),
        (
            "56290.29124",
            "/rings.v3.skycell/1770/028/rings.v3.skycell.1770.028.wrp.r.56290_29124.fits",
            24.277999316409282,
            20.937262143112605,
            True,
        ),
        (
            "56589.32025",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.r.56589_32025.fits",
            25.57080931922044,
            21.554390392660178,
            True,
        ),
        (
            "56589.33243",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.r.56589_33243.fits",
            25.570636136684055,
            21.55432849640421,
            True,
        ),
        (
            "56589.47977",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.i.56589_47977.fits",
            25.56855704257573,
            21.55357746780878,
            False,
        ),
        (
            "56589.4923",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.i.56589_49230.fits",
            25.56838165181244,
            21.55351357794849,
            True,
        ),
        (
            "56674.24718",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.r.56674_24718.fits",
            24.87997955589499,
            21.15402887425836,
            True,
        ),
        (
            "56674.24978",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.r.56674_24978.fits",
            24.87998401236834,
            21.15402289264147,
            True,
        ),
        (
            "56674.2598354",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.r.56674_25984.fits",
            24.880001348772325,
            21.153999776443047,
            True,
        ),
        (
            "56674.26207",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.r.56674_26207.fits",
            24.880005223021904,
            21.153994643317606,
            True,
        ),
        (
            "56701.23457",
            "/rings.v3.skycell/1770/026/rings.v3.skycell.1770.026.wrp.r.56701_23457.fits",
            25.021440367089085,
            21.131728510956012,
            True,
        ),
        (
            "56970.41053",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.i.56970_41053.fits",
            25.985616762283733,
            21.745074672666252,
            True,
        ),
        (
            "56970.42355",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.i.56970_42355.fits",
            25.98544383545057,
            21.745001777829852,
            True,
        ),
        (
            "56970.43654",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.i.56970_43654.fits",
            25.985271559053412,
            21.744929068228426,
            True,
        ),
        (
            "56970.44956",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.i.56970_44956.fits",
            25.985099131728045,
            21.74485621465694,
            True,
        ),
        (
            "56973.40716",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.r.56973_40716.fits",
            25.94610465864559,
            21.728451998284477,
            True,
        ),
        (
            "56973.42021",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.r.56973_42021.fits",
            25.945935247234644,
            21.72837830545819,
            True,
        ),
        (
            "56973.43293",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.r.56973_43293.fits",
            25.9457703646266,
            21.728306496230065,
            True,
        ),
        (
            "56973.44545",
            "/rings.v3.skycell/1770/044/rings.v3.skycell.1770.044.wrp.r.56973_44545.fits",
            25.94560830487512,
            21.728235841471378,
            True,
        ),
        (
            "57000.3494549",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.i.57000_34945.fits",
            25.64789267110883,
            21.580261225098834,
            True,
        ),
        (
            "57000.36274",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.i.57000_36274.fits",
            25.64777937610158,
            21.580191408619008,
            True,
        ),
        (
            "57000.37653",
            "/rings.v3.skycell/1770/035/rings.v3.skycell.1770.035.wrp.i.57000_37653.fits",
            25.647662063913135,
            21.58011898107794,
            True,
        ),
    ]
    print("PS1 requested, retrieved", len(visits), sum(v[-1] for v in visits))
    for label, path, ra, dec, available in visits:
        if not available:
            continue
        fn = fetch(
            "ps" + label + ".fits",
            "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
            {"ra": ra, "dec": dec, "size": 241, "format": "fits", "red": path},
        )
        z, h = fits.getdata(fn, header=True)
        z = z.astype(float)
        mjd = h["MJD-OBS"] + h["EXPTIME"] / 172800
        t = Time([mjd], format="mjd")
        p = sky(t, (-156.257, 20.707, 3050))[0]
        xy = WCS(h).all_world2pix([p[:2]], 0)[0]
        if not np.isfinite(cut(z, xy, 6)).all() or np.isfinite(z).mean() < 0.5:
            print("mask", fn)
            continue
        good = np.isfinite(z)
        a = np.where(good, z - np.nanmedian(z), 0)
        sm = gaussian_filter(a, 2) - gaussian_filter(a, 9)
        sm[gaussian_filter(good.astype(float), 2) < 0.98] = np.nan
        sn = (sm - np.nanmedian(sm)) / mad(sm)
        x, y = grid(95)
        out = map_coordinates(sn, [y + xy[1], x + xy[0]], order=1, cval=np.nan)
        print(
            fn.stem,
            h["FPA.FILTER"][0],
            round(mjd, 6),
            xy.round(1),
            round(out[95, 95], 2),
        )
        maps.append(np.clip(out, -4, 4))
        times.append(mjd)
        bands.append(h["FPA.FILTER"][0])

    def combine(ok):
        data = np.array(maps)[ok]
        count = np.isfinite(data).sum(axis=0)
        res = np.nansum(data, axis=0) / np.sqrt(np.maximum(count, 1))
        res[count < 0.8 * len(data)] = np.nan
        v = res[5::10, 5::10].ravel()
        v = np.delete(v, len(v) // 2)
        v = v[np.isfinite(v)]
        print(
            len(data),
            len(v),
            np.sum(v >= res[95, 95]),
            np.nanmax(v),
            res[95, 95],
            np.median(v),
            mad(v),
            (res[95, 95] - np.median(v)) / mad(v),
            np.array(np.unravel_index(np.nanargmax(res), res.shape)) - 95,
        )
        return res

    tm = np.array(times)
    bb = np.array(bands)
    print(
        "Subsets r, i, early, late, first season, all. Columns: N, controls, >=center, max control, center, median, scaled MAD, robust score, peak pixel offset"
    )
    for ok in [bb == "r", bb == "i", tm < 56200, tm >= 56200, tm < 55800, tm > 0]:
        if ok.any():
            result = combine(ok)
    np.savez(cache / "stack.npz", result=result, maps=maps, times=times, bands=bands)


def inject(x, y, z, b, k, f, noise, rng, counts):
    y0, x0 = y[30:91, 30:91], x[30:91, 30:91]
    z0, b0 = z[30:91, 30:91], b[30:91, 30:91]
    rr = np.hypot(x0, y0)
    core = (rr < 6) & ~b0

    def model(xc, yc):
        return map_coordinates(k, [10 + y0 - yc, 10 + x0 - xc], order=3)

    def conv(a):
        return fftconvolve(a, k[::-1, ::-1], mode="same")

    available = conv(b0.astype(float)) < 0.025

    def search(image):
        # Re-estimate primary amplitude and centroid for every trial.
        cx, cy = 0.0, 0.0
        for _ in range(5):
            w = image[core] * np.exp(-((x0[core] - cx) ** 2 + (y0[core] - cy) ** 2) / 8)
            cx = w @ x0[core] / w.sum()
            cy = w @ y0[core] / w.sum()
        psf = model(cx, cy)
        scale = np.sum(psf[core] * image[core]) / np.sum(psf[core] ** 2)
        residual = np.where(b0, 0, image - scale * psf)
        stat = conv(residual) / noise
        ok = available & (rr * 0.262 >= 2) & (rr * 0.262 <= 5)
        peaks = ok & (stat == maximum_filter(stat, 5)) & (stat >= 5)
        return x0[peaks], y0[peaks], stat[peaks], stat[ok].max()

    real = search(z0)
    print("real", real, "neg", search(-z0))
    for sep in [2.5, 3.5, 4.5]:
        print("sep", sep, end=" ")
        for contrast in [0, 1, 1.5, 2]:
            count = 0
            for angle in np.arange(36) * np.pi / 18:
                xx, yy = sep * np.array([np.cos(angle), np.sin(angle)]) / 0.262
                sim = f * 10 ** (-0.4 * contrast) * np.maximum(model(xx, yy), 0)
                im = z0 + np.where(b0, 0, rng.poisson(4 * sim) / 4)
                xp, yp, _, _ = search(im)
                # A pre-existing peak at the injected location counts as a miss.
                matched = np.any(np.hypot(xp - xx, yp - yy) * 0.262 < 0.55)
                confused = np.any(np.hypot(real[0] - xx, real[1] - yy) * 0.262 < 0.55)
                count += int(matched and not confused)
            counts.append(count)
            print(count, end=" ")
        print()


def test():
    counts = []
    rng = np.random.default_rng(347141)
    for i in [5, 12, 11, 13, 0, 1, 2, 3, 4]:
        d = np.load(cache / f"{i}cut.npz")
        z, b, k, x, y, score, noise, dx, dy, f = [
            d[key]
            for key in ["z", "b", "k", "x", "y", "score", "noise", "dx", "dy", "f"]
        ]
        r = np.hypot(x, y)
        u, v = grid(9)
        rr = np.hypot(u, v)
        a = (rr <= 4).astype(float)
        ann = (rr >= 6) & (rr <= 9)
        a -= ann * a.sum() / ann.sum()
        ap = fftconvolve(z, a, "same")
        valid = fftconvolve(b.astype(float), (rr <= 9).astype(float), "same") < 0.5
        ref = valid & (r > 16) & (r < 50)
        val = (ap[60, 60] - np.median(ap[ref])) / mad(ap[ref])
        print(
            i,
            "aperture",
            round(val, 2),
            "peak",
            np.round([dx, dy], 2),
            "max",
            round(score[ref].max(), 2),
            "higher",
            sum(score[ref] >= score[60, 60]),
            ref.sum(),
        )
        if i == 5:
            print(
                "diameters",
                1329 * 10 ** (-4.47 / 5) / np.sqrt([0.15, 0.05]),
                "pos",
                d["point"][:2]
                + d["offset"] / [3600 * np.cos(np.radians(d["point"][1])), 3600],
            )
        if i > 3:
            continue
        inject(x, y, z, b, k, f, noise, rng, counts)

    trials = np.array(counts).reshape(4, 3, 4)
    print(
        "recovered, rows by radius, columns by contrast",
        trials.sum(0),
        trials.sum((0, 1)),
        "of",
        4 * 36 * 3,
    )
    np.save(cache / "injections.npy", trials)
    for hv in [4.41, 4.47, 4.53]:
        diam = 1329 * 10 ** (-hv / 5) / np.sqrt([0.15, 0.05])
        print(
            "H, diameter, equal pair components, albedo for D=400",
            hv,
            diam,
            diam / np.sqrt(2),
            (1329 * 10 ** (-hv / 5) / 400) ** 2,
        )
    dist = np.array([np.load(cache / f"{i}cut.npz")["point"][2] for i in range(4)])
    print(
        "Projected range km",
        np.array([2 * dist.min(), 5 * dist.max()]) * 149597870.7 * np.pi / 648000,
    )


def neighbors():
    for i, ref in [(1, 14), (2, 15), (2, 16)]:

        def read(j):
            d = np.load(cache / f"{j}cut.npz")
            return d["x"], d["y"], d["score"]

        x, y, s = read(i)
        r = np.hypot(x, y) * 0.262
        peak = np.unravel_index(
            np.argmax(np.where((r > 2) & (r <= 5), s, -99)), r.shape
        )
        u, v, h = read(ref)
        dis = np.hypot(u - x[peak], v - y[peak]) * 0.262
        print(
            "neighbor",
            i,
            ref,
            r[peak],
            s[peak],
            h[dis < 0.55].max(),
            h[dis < 0.55].min(),
            dis[np.unravel_index(np.argmax(np.where(dis < 0.8, h, -99)), h.shape)],
        )


def blend():
    d = np.load(cache / "5cut.npz")
    x, y, z, k, b = [d[a] for a in ["x", "y", "z", "k", "b"]]
    # Fix the neighboring source at the mean position of three later peaks.
    posns = []
    for j in [11, 12, 13]:
        c = np.load(cache / f"{j}cut.npz")
        r = np.hypot(c["x"], c["y"])
        peak = np.unravel_index(
            np.argmax(np.where((r > 6) & (r < 13), c["score"], -99)), r.shape
        )
        posns.append([c["x"][peak], c["y"][peak]])
    sx, sy = np.mean(posns, axis=0)
    keep = (np.hypot(x, y) < 15) & ~b

    def template(cx, cy):
        return map_coordinates(k, [10 + y[keep] - cy, 10 + x[keep] - cx])

    def error(p):
        a, b0, f1, f2, bg = p
        return f1 * template(a, b0) + f2 * template(sx, sy) + bg - z[keep]

    a, b0, f1, _f2, _ = least_squares(
        error,
        [0, 0, d["f"], d["f"], 0],
        bounds=([-3, -3, 0, 0, -np.inf], [3, 3, np.inf, np.inf, np.inf]),
    ).x
    print(
        "neighbor pixels",
        posns,
        "distance, deblended offset (arcsec), flux ratio",
        0.262 * np.hypot(sx, sy),
        0.262 * np.hypot(a, b0),
        f1 / d["f"],
    )
    # Check 2013 motion by swapping the early and late pointing predictions.
    pack = np.load(cache / "stack.npz")
    select = pack["times"].astype(int) == 56589
    tm = pack["times"][select]
    p = sky(Time(tm, format="mjd"), (-156.257, 20.707, 3050))
    xy = (p[:, :2] - p[0, :2]) * [-3600 * np.cos(np.radians(p[0, 1])), 3600]
    ij = (xy[::-1] - xy) / 0.25
    wrong = np.array(
        [
            map_coordinates(m, [np.array([95 + dy]), np.array([95 + dx])], order=1)[0]
            for m, (dx, dy) in zip(pack["maps"][select], ij)
        ]
    )
    print("Oct 2013 displacement and time reversal", xy, np.linalg.norm(xy[-1]), wrong)


def checks():
    d = np.load(cache / "stack.npz")
    maps, times = d["maps"], d["times"]
    nights = times.astype(int)

    # Preserve within-night covariance in the off-track comparisons.
    def rank(m):
        val = np.sum(m, axis=0) / np.sqrt(len(m))
        v = val[5::10, 5::10].ravel()
        v = np.delete(v, len(v) // 2)
        v = v[np.isfinite(v)]
        return len(v), int((v >= val[95, 95]).sum()), round(val[95, 95], 3)

    print("full coverage", rank(maps))
    for n in np.unique(nights):
        print(
            n,
            Time(n, format="mjd").isot[:10],
            sum(nights == n),
            rank(maps[nights == n]),
            rank(maps[nights != n]),
        )
    print("nights", len(np.unique(nights)))
    for i in range(5):
        d = np.load(cache / f"{i}cut.npz")
        pred = d["point"][:2]
        dr = (np.array(rows[i][4:6], float) - pred) * [
            3600 * np.cos(np.radians(pred[1])),
            3600,
        ]
        print("NSC", i, np.linalg.norm(dr), np.linalg.norm(dr - d["offset"]))
    d = np.load(cache / "5cut.npz")
    x, y, z, k, b = [d[a] for a in ["x", "y", "z", "k", "b"]]
    score = d["score"]

    # Compare precovery with other sources disappearing in three reference frames.
    def registered(j):
        data = np.load(cache / f"{j}cut.npz")
        out = map_coordinates(
            data["score"],
            [y - data["y"][0, 0], x - data["x"][0, 0]],
            order=1,
            cval=np.nan,
        )
        return out

    refs = np.stack([registered(j) for j in (11, 12, 13)])
    diff = score - refs.mean(0)
    mask = (np.hypot(x, y) < 47) & (np.hypot(x, y) > 12)
    print(
        "fixed-sky check",
        diff[60, 60],
        diff[mask].max(),
        (diff[mask] >= diff[60, 60]).sum(),
        mask.sum(),
        refs[:, 60, 60],
    )
    print("independent timings", Time(d["mjd"], format="mjd").isot)
    # Inject a fitted source into neighboring 2014 pixels. Conditional random errors only.
    errs = []
    u, v = grid(8)
    use = np.hypot(u, v) < 8
    u, v = u[use], v[use]

    def stamp(a, b):
        return map_coordinates(k, [10 + v - b, 10 + u - a])

    rng = np.random.default_rng(15)
    for a, b0 in rng.uniform(-48, 48, (500, 2)):
        if not 18 < np.hypot(a, b0) < 48:
            continue
        xp, yp = np.rint([a, b0]).astype(int) + 60
        if b[yp + v, xp + u].any() or np.max(abs(cut(score, [xp, yp], 6))) > 4:
            continue
        px, py = a - round(a), b0 - round(b0)
        zz = (
            z[yp + v, xp + u]
            + rng.poisson(np.maximum(4 * d["f"] * stamp(px, py), 0)) / 4
        )

        def resid(par, zz=zz):
            cx, cy, f, sky = par
            return zz - f * stamp(cx, cy) - sky

        cx, cy, _, _ = least_squares(
            resid,
            [0, 0, d["f"], 0],
            bounds=([-3, -3, -np.inf, -np.inf], [3, 3, np.inf, np.inf]),
        ).x
        errs.append(0.262 * np.hypot(cx - px, cy - py))
    print("blank injections", len(errs), np.percentile(errs, [50, 68, 95]))


def figures(out):
    out.mkdir(exist_ok=True, parents=True)
    ink = "#162d42"
    teal = "#08766e"
    orange = "#b1502b"
    plt.rcParams.update(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.titlecolor": ink,
            "axes.titleweight": "bold",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#a6bac6",
            "xtick.color": ink,
            "ytick.color": ink,
        }
    )

    def save(fig, name):
        buf = BytesIO()
        fig.savefig(buf, format="png", dpi=137, bbox_inches="tight", pad_inches=0.17)
        Image.open(buf).convert("RGB").save(out / name, quality=88, method=6)
        plt.close(fig)

    def stamp(ax, im, title, limit, scale=0.262):
        half = len(im) * scale / 2
        ax.imshow(
            im,
            cmap=plt.get_cmap("magma").with_extremes(bad="#445063"),
            vmin=-2,
            vmax=limit,
            extent=[-half, half, -half, half],
            origin="upper",
            interpolation="bilinear",
        )
        ax.set(xlim=(-6, 6), ylim=(-6, 6))
        for sign in (-1, 1):
            ax.plot([sign * 1.3, sign * 2], [0, 0], color="cyan", lw=1.15)
            ax.plot([0, 0], [sign * 1.3, sign * 2], color="cyan", lw=1.15)
        ax.plot([-5.2, -3.2], [-5, -5], color="white", lw=2)
        ax.text(-2.9, -5, "2″", va="center", color="white")
        ax.set_title(title, fontsize=11, pad=7)
        ax.axis("off")

    def decam(i):
        d = np.load(cache / f"{i}cut.npz")
        return shift(d["score"], [d["y"][60, 60], d["x"][60, 60]]).T[:, ::-1]

    fig, axes = plt.subplots(2, 3, figsize=(10.5, 7.6))
    fig.subplots_adjust(
        wspace=0.31, hspace=0.37, top=0.86, bottom=0.12, left=0.04, right=0.98
    )
    fig.text(
        0.04,
        0.963,
        "GCT0010   /   Testing the orbit in earlier images",
        size=19,
        weight="bold",
    )
    fig.text(
        0.04,
        0.919,
        "DECam z band at the 2014 prediction   •   Same sky and score scale   •   North up, east left",
        size=11,
    )
    for ax, i, title in zip(
        axes[0],
        [5, 12, 13],
        [
            "12 Aug 2014   ·   candidate",
            "24 Jul 2016   ·   control",
            "03 Jan 2019   ·   control",
        ],
    ):
        stamp(ax, decam(i), title, 6)
    data = np.load(cache / "stack.npz")
    stamp(axes[1, 0], data["result"][::-1], "Pan-STARRS   ·   moving stack", 7, 0.25)
    ax = axes[1, 1]
    nights = data["times"].astype(int)
    labels = [Time(n, format="mjd").isot[2:10] for n in np.unique(nights)]
    values = [
        data["maps"][nights == n, 95, 95].sum() / np.sqrt((nights == n).sum())
        for n in np.unique(nights)
    ]
    ax.barh(
        labels, values, color=[teal if v > 0 else orange for v in values], height=0.65
    )
    ax.axvline(0, color=ink, lw=0.8)
    ax.invert_yaxis()
    ax.tick_params(axis="y", labelsize=9)
    ax.set_title("Pan-STARRS by night", fontsize=11)
    ax.set_xlabel("Summed score / √N")
    ax = axes[1, 2]
    inj = np.load(cache / "injections.npy")
    for j, (c, m) in enumerate(zip([teal, "#3e6ba2", orange], ["o", "s", "^"])):
        ax.plot(
            [0, 1, 1.5, 2],
            inj[:, j, :].sum(0) / 144 * 100,
            marker=m,
            color=c,
            label=f"{2.5 + j}″",
            lw=2,
        )
    ax.set_ylim(-4, 105)
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_title("DECam companion recovery", fontsize=11)
    ax.set_xlabel("Contrast (mag)")
    ax.set_ylabel("Recovered (%)")
    ax.legend(loc="lower left", frameon=False)
    fig.text(
        0.04,
        0.013,
        "Crosses mark predictions. Gray masks low coverage. Each recovery point uses 144 injections.",
        size=10,
    )
    save(fig, "earlier.webp")
    fig, axes = plt.subplots(2, 4, figsize=(11, 6.0))
    fig.subplots_adjust(
        wspace=0.05, hspace=0.28, top=0.82, bottom=0.08, left=0.02, right=0.98
    )
    fig.text(
        0.025,
        0.943,
        "GCT0010   /   Two apparent neighbors recur on fixed sky",
        size=17,
        weight="bold",
    )
    fig.text(
        0.025,
        0.882,
        "Same sky within each pair   •   Cyan marks the 2018 prediction   •   Circles show nearby peaks   •   North up, east left",
        size=10,
    )
    for ax, i, title in zip(
        axes.flat,
        [1, 14, 2, 16, 0, 3, 4, 7],
        [
            "05 Oct 2018  g",
            "13 Nov 2017  g",
            "31 Oct 2018  r",
            "13 Nov 2017  r",
            "02 Oct 2018  r",
            "05 Nov 2018  g",
            "03 Jan 2019  z",
            "13 Nov 2017  r",
        ],
    ):
        stamp(ax, decam(i), title, 13)
        if i in [1, 14, 2, 16]:
            d = np.load(cache / ("1cut.npz" if i in [1, 14] else "2cut.npz"))
            rr = np.hypot(d["x"], d["y"]) * 0.262
            p = np.unravel_index(
                np.where((rr > 2) & (rr < 5), d["score"], -99).argmax(), rr.shape
            )
            ax.add_patch(
                plt.Circle(
                    (-0.262 * d["y"][p], -0.262 * d["x"][p]),
                    1.03,
                    fill=False,
                    color="#8eff82",
                    lw=1.4,
                )
            )
    fig.text(
        0.025,
        0.015,
        "Bottom row shows four additional recoveries at their own predicted positions. Each panel spans 12 arcseconds.",
        size=10,
    )
    save(fig, "neighbors.webp")


if __name__ == "__main__":
    ades = fetch(
        "gct0010.psv",
        "https://raw.githubusercontent.com/macrogrants/skydex/cb371266b6e478f4d660b5ddba67adc74f955b47/findings/code/gct0010/gct0010_ades_sent.psv",
    )
    rows = [
        line.split("|")
        for line in ades.read_text().splitlines()
        if line.startswith("GCT0010")
    ]
    assert len(rows) == 5
    for i in range(len(detectors)):
        analyse(i)
    stack()
    test()
    neighbors()
    checks()
    blend()
    figures(Path(__file__).resolve().parents[2] / "assets" / "decam-2014-ps1")
