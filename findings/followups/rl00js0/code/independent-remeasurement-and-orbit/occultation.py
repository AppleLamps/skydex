"""Geocentric closest approach of RL00js0 to a Gaia DR3 star, from a fit_orbit.py state + covariance.

Usage: occultation.py FIT_PREFIX GAIA_SOURCE_ID T_GUESS_UTC OUT.json [--ndraw 400] [--star-cache FILE]

Model: the same N-body integration as fit_orbit.py (Sun with inner-planet mass, Jupiter..Neptune from DE440s),
geocentric observer, light-time iteration, astrometric (no aberration) positions for both bodies.
Star: Gaia DR3 position propagated with proper motion; parallax applied from the geocentre when positive.
Outputs: nominal closest-approach time, separation (mas and km at the object's distance), shadow velocity
on the sky plane, and Monte Carlo spreads in time and signed cross-track offset (orbit covariance + star error).
"""
import argparse
import json
import os

import numpy as np
import rebound
from astropy import units as u
from astropy.coordinates import get_body_barycentric, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time, TimeDelta

ap = argparse.ArgumentParser()
ap.add_argument("fit")
ap.add_argument("source_id")
ap.add_argument("t_guess")
ap.add_argument("out")
ap.add_argument("--ndraw", type=int, default=400)
ap.add_argument("--star-cache")
args = ap.parse_args()

solar_system_ephemeris.set("de440s")
EPOCH = Time(2460862.0, format="jd", scale="tdb")
C_AU_D = 173.144632674
AU_KM = 149597870.7
MAS = np.radians(1 / 3.6e6)
GM_SUN = 0.01720209895 ** 2
MASS = {"sun": 1.0 + 1 / 6023600 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708.0,
        "jupiter": 1 / 1047.3486, "saturn": 1 / 3497.898, "uranus": 1 / 22902.98, "neptune": 1 / 19412.24}
PL = {}
for b in MASS:
    p, v = get_body_barycentric_posvel(b, EPOCH)
    PL[b] = (p.xyz.to(u.au).value, v.xyz.to(u.au / u.day).value)

# ---- star ----
if args.star_cache and os.path.exists(args.star_cache):
    star = json.load(open(args.star_cache))
else:
    from astroquery.gaia import Gaia
    q = (f"SELECT source_id, ra, dec, ra_error, dec_error, pmra, pmdec, pmra_error, pmdec_error, parallax, "
         f"parallax_error, phot_g_mean_mag, ruwe, ref_epoch FROM gaiadr3.gaia_source WHERE source_id={args.source_id}")
    r = Gaia.launch_job(q).get_results()[0]
    star = {k: (None if np.ma.is_masked(r[k]) else float(r[k])) for k in r.colnames if k != "source_id"}
    star["source_id"] = str(r["source_id"])
    if args.star_cache:
        json.dump(star, open(args.star_cache, "w"), indent=1)
print("star:", star)

t0 = Time(args.t_guess, scale="utc")
dt_yr = (t0.tdb.jd - Time(star["ref_epoch"], format="jyear", scale="tdb").jd) / 365.25
ra_s = np.radians(star["ra"]); dec_s = np.radians(star["dec"])
ra_s += np.radians(star["pmra"] * dt_yr / 3.6e6) / np.cos(dec_s)
dec_s += np.radians(star["pmdec"] * dt_yr / 3.6e6)
plx = star["parallax"] if (star["parallax"] or 0) > 0 else 0.0
star_unit = np.array([np.cos(dec_s) * np.cos(ra_s), np.cos(dec_s) * np.sin(ra_s), np.sin(dec_s)])
sig_star_ra = np.hypot(star["ra_error"], star["pmra_error"] * dt_yr)    # mas, RA*cos(dec)
sig_star_dec = np.hypot(star["dec_error"], star["pmdec_error"] * dt_yr)
print(f"star propagated {dt_yr:.3f} yr; position error at event RA*cos={sig_star_ra:.2f} mas Dec={sig_star_dec:.2f} mas")


def star_dir(o):
    """Unit vector to the star from barycentric observer position o (au), parallax included."""
    if plx <= 0:
        return star_unit
    d_au = 1.0 / np.radians(plx / 3.6e6)
    v = star_unit * d_au - o
    return v / np.linalg.norm(v)


def make_sim(state):
    sim = rebound.Simulation(); sim.G = GM_SUN; sim.integrator = "ias15"
    for b, m in MASS.items():
        p, v = PL[b]; sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.add(m=0, x=state[0], y=state[1], z=state[2], vx=state[3], vy=state[4], vz=state[5])
    sim.N_active = 5
    return sim


TIMES = t0 + TimeDelta(np.linspace(-1800, 1800, 7), format="sec")
OBS = [get_body_barycentric("earth", t).xyz.to(u.au).value for t in TIMES]
DTS = [t.tdb.jd - EPOCH.jd for t in TIMES]


def geo_vectors(state):
    """Geocentric astrometric vectors (au) to the object at TIMES, with light-time."""
    sim = make_sim(state)
    out = []
    for dt, o in zip(DTS, OBS):
        # integrate to the emission time; IAS15 handles back-and-forth steps
        tau = 0.0
        for _ in range(3):
            sim.integrate(dt - tau)
            q = sim.particles[5]
            p = np.array([q.x, q.y, q.z])
            tau = np.linalg.norm(p - o) / C_AU_D
        out.append(p - o)
    return np.array(out)


def tangent(vec, sd):
    """Tangent-plane (xi east, eta north) offsets in radians of vec relative to star direction sd."""
    ra0, dec0 = np.arctan2(sd[1], sd[0]), np.arcsin(sd[2])
    e = np.array([-np.sin(ra0), np.cos(ra0), 0.0])
    n = np.array([-np.sin(dec0) * np.cos(ra0), -np.sin(dec0) * np.sin(ra0), np.cos(dec0)])
    w = vec / np.linalg.norm(vec, axis=-1)[..., None]
    return np.c_[w @ e / (w @ sd), w @ n / (w @ sd)]


def closest(state, star_off=(0.0, 0.0)):
    v = geo_vectors(state)
    xy = np.array([tangent(v[i], star_dir(OBS[i]))[0] for i in range(len(v))])
    xy -= np.array(star_off) * MAS
    ts = np.array([(t - t0).sec for t in TIMES])
    # quadratic in time is plenty over +-30 min
    cx = np.polyfit(ts, xy[:, 0], 2); cy = np.polyfit(ts, xy[:, 1], 2)
    tt = np.linspace(ts[0], ts[-1], 72001)
    X = np.polyval(cx, tt); Y = np.polyval(cy, tt)
    k = np.argmin(np.hypot(X, Y))
    vx = np.polyval(np.polyder(cx), tt[k]); vy = np.polyval(np.polyder(cy), tt[k])
    dist_au = np.linalg.norm(v[len(v) // 2])
    rate = np.hypot(vx, vy)  # rad/s
    # signed cross-track: positive when the object passes north-ish (left of motion direction)
    cross = (X[k] * (-vy) + Y[k] * vx) / rate * -1
    return dict(t=tt[k], sep_rad=float(np.hypot(X[k], Y[k])), cross_rad=float(cross), rate=rate, dist_au=dist_au,
                pa_motion=float(np.degrees(np.arctan2(vx, vy)) % 360))


state = np.load(args.fit + "_state.npy"); cov = np.load(args.fit + "_cov.npy")
nom = closest(state)
km_per_rad = nom["dist_au"] * AU_KM
t_ca = t0 + TimeDelta(nom["t"], format="sec")
res = dict(fit=os.path.basename(args.fit), star=star, t_ca_utc=t_ca.utc.isot,
           sep_mas=nom["sep_rad"] / MAS, sep_km=nom["sep_rad"] * km_per_rad, cross_track_km=nom["cross_rad"] * km_per_rad,
           geocentric_distance_au=nom["dist_au"], shadow_velocity_kms=nom["rate"] * km_per_rad,
           motion_pa_deg=nom["pa_motion"], km_per_mas=km_per_rad * MAS)
print(f"nominal closest approach {t_ca.utc.isot} UTC  sep={res['sep_mas']:.2f} mas = {res['sep_km']:.0f} km "
      f"(signed cross-track {res['cross_track_km']:+.0f} km); distance {nom['dist_au']:.4f} au; "
      f"shadow velocity {res['shadow_velocity_kms']:.2f} km/s; motion PA {nom['pa_motion']:.1f} deg; "
      f"{res['km_per_mas']:.1f} km/mas")

rng = np.random.default_rng(11)
draws = rng.multivariate_normal(state, cov, size=args.ndraw)
ts, cr = [], []
for i, d in enumerate(draws):
    so = (rng.normal(0, sig_star_ra), rng.normal(0, sig_star_dec))
    c = closest(d, so)
    ts.append(c["t"] - nom["t"]); cr.append(c["cross_rad"] * km_per_rad)
ts = np.array(ts); cr = np.array(cr)
res.update(sigma_time_s=float(np.std(ts)), sigma_cross_track_km=float(np.std(cr)),
           sigma_cross_track_mas=float(np.std(cr) / res["km_per_mas"]),
           mean_cross_track_km_mc=float(np.mean(cr)), ndraw=args.ndraw,
           star_pos_err_mas=[float(sig_star_ra), float(sig_star_dec)])
print(f"Monte Carlo ({args.ndraw} draws, orbit covariance + star position error): sigma(time)={res['sigma_time_s']:.1f} s, "
      f"sigma(cross-track)={res['sigma_cross_track_km']:.0f} km = {res['sigma_cross_track_mas']:.1f} mas")
json.dump(res, open(args.out, "w"), indent=1)
