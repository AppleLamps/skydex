"""Predict topocentric RA/Dec (and 1-sigma ellipse size) from a fit_orbit.py state + covariance.

Usage: predict_fit.py FIT_PREFIX STN UTC [UTC ...]
Uses the same N-body model as fit_orbit.py (Sun+inner-planet mass, J, S, U, N from DE440s).
"""
import sys

import numpy as np
import rebound
from astropy import units as u
from astropy.coordinates import EarthLocation, get_body_barycentric, get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time

solar_system_ephemeris.set("de440s")
EPOCH = Time(2460862.0, format="jd", scale="tdb")
C_AU_D = 173.144632674
SITES = {"T14": (-155.46806, 19.82525, 4204.0), "W84": (-70.80653, -30.16967, 2207.0),
         "X05": (-70.74942, -30.24464, 2647.0)}
GM_SUN = 0.01720209895 ** 2
MASS = {"sun": 1.0 + 1 / 6023600 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708.0,
        "jupiter": 1 / 1047.3486, "saturn": 1 / 3497.898, "uranus": 1 / 22902.98, "neptune": 1 / 19412.24}
PL = {}
for b in MASS:
    p, v = get_body_barycentric_posvel(b, EPOCH)
    PL[b] = (p.xyz.to(u.au).value, v.xyz.to(u.au / u.day).value)


def pos_at(state, dt):
    sim = rebound.Simulation(); sim.G = GM_SUN; sim.integrator = "ias15"
    for b, m in MASS.items():
        p, v = PL[b]; sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.add(m=0, x=state[0], y=state[1], z=state[2], vx=state[3], vy=state[4], vz=state[5])
    sim.N_active = 5
    sim.integrate(dt)
    q = sim.particles[5]
    return np.array([q.x, q.y, q.z])


def radec(state, t, o):
    dt = t.tdb.jd - EPOCH.jd
    p = pos_at(state, dt)
    for _ in range(2):
        p = pos_at(state, dt - np.linalg.norm(p - o) / C_AU_D)
    d = p - o
    return np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2] / np.linalg.norm(d)))


prefix, stn = sys.argv[1], sys.argv[2]
state = np.load(prefix + "_state.npy"); cov = np.load(prefix + "_cov.npy")
draws = np.random.default_rng(5).multivariate_normal(state, cov, size=60)
lon, lat, h = SITES[stn]
loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
for utc in sys.argv[3:]:
    t = Time(utc, scale="utc")
    g, _ = loc.get_gcrs_posvel(t)
    o = (get_body_barycentric("earth", t).xyz + g.xyz).to(u.au).value
    ra, dec = radec(state, t, o)
    s = np.array([radec(d, t, o) for d in draws])
    sra = np.std(s[:, 0]) * np.cos(np.radians(dec)) * 3600; sdec = np.std(s[:, 1]) * 3600
    print(f"{utc} {stn} RA={ra:.7f} Dec={dec:.7f} sigma_RA*cos={sra:.3f}\" sigma_Dec={sdec:.3f}\"")
