"""Independent orbit fit for RL00js0.

Model: barycentric N-body in the ICRF (equatorial) frame with REBOUND/IAS15: Sun (with the inner
planets' mass added), Jupiter, Saturn, Uranus, Neptune from JPL DE440s; test particle.
Observations: topocentric astrometric RA/Dec with light-time iteration (no aberration, as for
catalog-referenced astrometry). Fit: 6-parameter least squares on the state at EPOCH (TDB).

Usage: fit_orbit.py OBS.csv OUT_PREFIX [--drop-year YYYY ...]
OBS.csv columns: label,stn,utc,ra,dec,sig_ra_arcsec,sig_dec_arcsec
"""
import argparse
import csv
import json

import numpy as np
import rebound
from astropy import units as u
from astropy.coordinates import (EarthLocation, get_body_barycentric, get_body_barycentric_posvel,
                                 solar_system_ephemeris)
from astropy.time import Time
from scipy.optimize import least_squares

ap = argparse.ArgumentParser()
ap.add_argument("obs")
ap.add_argument("out")
ap.add_argument("--drop-year", type=int, nargs="*", default=[])
ap.add_argument("--mc", type=int, default=300)
ap.add_argument("--start-a", type=float, default=99.525046, help="starting a (AU) for convergence tests")
args = ap.parse_args()

solar_system_ephemeris.set("de440s")
EPOCH = Time(2460862.0, format="jd", scale="tdb")
C_AU_D = 173.144632674  # speed of light, au/day
OBL = np.radians(84381.448 / 3600.0)
SITES = {  # MPC codes -> geodetic (lon E deg, lat deg, height m)
    "T14": (-155.46806, 19.82525, 4204.0),   # CFHT, Maunakea
    "W84": (-70.80653, -30.16967, 2207.0),   # Blanco/DECam, CTIO
    "X05": (-70.74942, -30.24464, 2647.0),   # Rubin, Cerro Pachon
}
GM_SUN = 0.01720209895 ** 2  # au^3/day^2
MASS = {"sun": 1.0 + 1 / 6023600 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708.0,
        "jupiter": 1 / 1047.3486, "saturn": 1 / 3497.898, "uranus": 1 / 22902.98, "neptune": 1 / 19412.24}

all_rows = list(csv.DictReader(open(args.obs)))
held = [r for r in all_rows if Time(r["utc"], scale="utc").datetime.year in args.drop_year]
rows = [r for r in all_rows if Time(r["utc"], scale="utc").datetime.year not in args.drop_year]
t_obs = Time([r["utc"] for r in rows], scale="utc")
ra_o = np.radians([float(r["ra"]) for r in rows])
dec_o = np.radians([float(r["dec"]) for r in rows])
sra = np.array([float(r["sig_ra_arcsec"]) for r in rows])
sdec = np.array([float(r["sig_dec_arcsec"]) for r in rows])
print(f"{len(rows)} observations; dropped years {args.drop_year}")

# observer barycentric positions (au, ICRF)
obs_pos = []
for r, t in zip(rows, t_obs):
    lon, lat, h = SITES[r["stn"]]
    loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    gcrs, _ = loc.get_gcrs_posvel(t)
    e = get_body_barycentric("earth", t)
    obs_pos.append((e.xyz + gcrs.xyz).to(u.au).value)
obs_pos = np.array(obs_pos)
t_tdb = (t_obs.tdb.jd - EPOCH.jd)  # days from epoch


def planet_states(t):
    out = {}
    for b in MASS:
        p, v = get_body_barycentric_posvel(b, t)
        out[b] = (p.xyz.to(u.au).value, v.xyz.to(u.au / u.day).value)
    return out


PL = planet_states(EPOCH)


def make_sim(state):
    sim = rebound.Simulation()
    sim.G = GM_SUN
    sim.integrator = "ias15"
    for b, m in MASS.items():
        p, v = PL[b]
        sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.add(m=0, x=state[0], y=state[1], z=state[2], vx=state[3], vy=state[4], vz=state[5])
    sim.N_active = 5
    return sim


def positions(state, times):
    """Barycentric positions of the particle at the given times (days from epoch)."""
    order = np.argsort(times)
    out = np.zeros((len(times), 3))
    sim_f = make_sim(state)
    sim_b = make_sim(state)
    for i in order:
        tt = times[i]
        s = sim_f if tt >= 0 else sim_b
        s.integrate(tt)
        p = s.particles[5]
        out[i] = (p.x, p.y, p.z)
    return out


def model_radec(state):
    # light time: two iterations using the particle velocity approximation via re-integration
    tt = t_tdb.copy()
    pos = positions(state, tt)
    for _ in range(2):
        rho = np.linalg.norm(pos - obs_pos, axis=1)
        pos = positions(state, t_tdb - rho / C_AU_D)
    d = pos - obs_pos
    ra = np.arctan2(d[:, 1], d[:, 0]) % (2 * np.pi)
    dec = np.arcsin(d[:, 2] / np.linalg.norm(d, axis=1))
    return ra, dec


def resid(state):
    ra, dec = model_radec(state)
    dra = ((ra_o - ra + np.pi) % (2 * np.pi) - np.pi) * np.cos(dec_o) * 206264.806
    ddec = (dec_o - dec) * 206264.806
    return np.r_[dra / sra, ddec / sdec], dra, ddec


def elements_to_state(a, e, inc, node, peri, M):
    """Barycentric ecliptic elements (deg) -> ICRF state, mu = G*(total mass)."""
    sim = rebound.Simulation()
    sim.G = GM_SUN
    mtot = sum(MASS.values())
    sim.add(m=mtot)
    sim.add(primary=sim.particles[0], m=0, a=a, e=e, inc=np.radians(inc), Omega=np.radians(node),
            omega=np.radians(peri), M=np.radians(M))
    p = sim.particles[1]
    r = np.array([p.x, p.y, p.z]); v = np.array([p.vx, p.vy, p.vz])
    R = np.array([[1, 0, 0], [0, np.cos(OBL), -np.sin(OBL)], [0, np.sin(OBL), np.cos(OBL)]])
    return np.r_[R @ r, R @ v]


def state_to_elements(state):
    R = np.array([[1, 0, 0], [0, np.cos(OBL), np.sin(OBL)], [0, -np.sin(OBL), np.cos(OBL)]])
    r = R @ state[:3]; v = R @ state[3:]
    sim = rebound.Simulation()
    sim.G = GM_SUN
    sim.add(m=sum(MASS.values()))
    sim.add(m=0, x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    o = sim.particles[1].orbit(primary=sim.particles[0])
    return dict(a=o.a, e=o.e, q=o.a * (1 - o.e), i=np.degrees(o.inc), node=np.degrees(o.Omega) % 360,
                peri=np.degrees(o.omega) % 360, M=np.degrees(o.M) % 360, r=np.linalg.norm(state[:3]))


# start from the author's published barycentric elements (only a starting point; the fit is free)
x0 = elements_to_state(args.start_a, 0.4071758, 39.79829, 78.29174, 124.51256, 17.69267)
r0, _, _ = resid(x0)
print(f"start chi2={np.sum(r0**2):.1f}")
scale = np.r_[np.full(3, 1e-3), np.full(3, 1e-6)]
prev = np.inf
for it in range(8):  # restart from the current best until chi2 stops improving
    fit = least_squares(lambda s: resid(x0 + s * scale)[0], np.zeros(6), method="trf", diff_step=1e-4,
                        x_scale=1.0, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400)
    x0 = x0 + fit.x * scale
    c2 = float(np.sum(fit.fun ** 2))
    print(f"  iter {it}: chi2={c2:.6f}")
    if prev - c2 < 1e-6:
        break
    prev = c2
best = x0.copy()
chi, dra, ddec = resid(best)
# central-difference Jacobian in scaled units (step 1e-3 -> 1e-6 au, 1e-9 au/day)
J = np.zeros((len(chi), 6))
for k in range(6):
    h = np.zeros(6); h[k] = 1e-3
    J[:, k] = (resid(best + h * scale)[0] - resid(best - h * scale)[0]) / 2e-3
cov_s = np.linalg.inv(J.T @ J)
cov = cov_s * np.outer(scale, scale)
chi2 = float(np.sum(chi ** 2)); dof = 2 * len(rows) - 6
rms1d = float(np.sqrt(np.mean(np.r_[dra, ddec] ** 2)))
el = state_to_elements(best)
rng = np.random.default_rng(3)
draws = rng.multivariate_normal(best, cov, size=args.mc)
els = [state_to_elements(d) for d in draws]
sig = {k: float(np.std([e[k] for e in els])) for k in ("a", "e", "q", "i")}
print(f"chi2={chi2:.2f} dof={dof} RMS_1D={rms1d:.3f}\"  max|resid|={np.max(np.hypot(dra, ddec)):.3f}\"")
print("barycentric osculating elements at JD 2460862.0 TDB (ecliptic J2000):")
for k in ("a", "e", "q", "i", "node", "peri", "M"):
    s = f" +/- {sig[k]:.5f}" if k in sig else ""
    print(f"  {k:4s} = {el[k]:.5f}{s}")
for r, a_, b_ in zip(rows, dra, ddec):
    print(f"  {r['label']:>22s} {r['stn']} {r['utc'][:19]} dRA*cos={a_:+.3f}\" dDec={b_:+.3f}\"")
json.dump(dict(n_obs=len(rows), dropped=args.drop_year, chi2=chi2, dof=dof, rms_1d_arcsec=rms1d,
               elements=el, sigma=sig, state=best.tolist(),
               resid=[dict(label=r["label"], stn=r["stn"], utc=r["utc"], dra=float(a_), ddec=float(b_))
                      for r, a_, b_ in zip(rows, dra, ddec)]),
          open(args.out + ".json", "w"), indent=1)


def predict(state, utc, stn):
    """Predict topocentric RA/Dec for held-out checks."""
    t = Time(utc, scale="utc")
    lon, lat, h = SITES[stn]
    loc = EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    g, _ = loc.get_gcrs_posvel(t)
    o = (get_body_barycentric("earth", t).xyz + g.xyz).to(u.au).value
    dt = t.tdb.jd - EPOCH.jd
    pos = positions(state, np.array([dt]))[0]
    for _ in range(2):
        pos = positions(state, np.array([dt - np.linalg.norm(pos - o) / C_AU_D]))[0]
    d = pos - o
    return np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2] / np.linalg.norm(d)))


if held:
    print("held-out (blind) predictions:")
    seps = []
    mds = []
    held_out = []
    pdraws = rng.multivariate_normal(best, cov, size=40)
    for r in held:
        pra, pdec = predict(best, r["utc"], r["stn"])
        d_ra = (float(r["ra"]) - pra) * np.cos(np.radians(pdec)) * 3600
        d_dec = (float(r["dec"]) - pdec) * 3600
        s = np.array([predict(d, r["utc"], r["stn"]) for d in pdraws])
        off = np.c_[(s[:, 0] - pra) * np.cos(np.radians(pdec)) * 3600, (s[:, 1] - pdec) * 3600]
        pc = np.cov(off.T) + np.diag([float(r["sig_ra_arcsec"]) ** 2, float(r["sig_dec_arcsec"]) ** 2])
        v = np.array([d_ra, d_dec])
        md = float(np.sqrt(v @ np.linalg.solve(pc, v)))
        seps.append(np.hypot(d_ra, d_dec)); mds.append(md)
        held_out.append(dict(label=r["label"], stn=r["stn"], utc=r["utc"], dra=float(d_ra), ddec=float(d_dec),
                             pred_sigma_ra=float(np.sqrt(pc[0, 0])), pred_sigma_dec=float(np.sqrt(pc[1, 1])),
                             mahalanobis=md))
        print(f"  {r['label']:>22s} {r['stn']} {r['utc'][:19]} O-C dRA*cos={d_ra:+.3f}\" dDec={d_dec:+.3f}\" "
              f"(pred 1-sigma {np.sqrt(pc[0,0]):.2f}\" x {np.sqrt(pc[1,1]):.2f}\"; Mahalanobis {md:.2f})")
    print(f"  held-out median sep={np.median(seps):.3f}\" max={np.max(seps):.3f}\"; max Mahalanobis={max(mds):.2f}")
    j = json.load(open(args.out + ".json"))
    j["held_out"] = held_out
    json.dump(j, open(args.out + ".json", "w"), indent=1)

np.save(args.out + "_state.npy", best)
np.save(args.out + "_cov.npy", cov)
