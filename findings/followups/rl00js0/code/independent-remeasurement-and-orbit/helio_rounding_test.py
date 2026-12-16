"""Test whether the ~2" offset of predictions from the published heliocentric elements is rounding.
Converts the fitted barycentric state to heliocentric osculating ecliptic elements, then asks Horizons
for the 2016-06-07 CFHT position with (a) full-precision and (b) published-precision elements,
and compares both with our measured 1938240p position.
Usage: helio_rounding_test.py FIT_STATE.npy"""
import sys

import numpy as np
import rebound
import requests
from astropy import units as u
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
from astropy.time import Time

solar_system_ephemeris.set("de440s")
EPOCH = Time(2460862.0, format="jd", scale="tdb")
OBL = np.radians(84381.448 / 3600.0)
st = np.load(sys.argv[1])
p, v = get_body_barycentric_posvel("sun", EPOCH)
r = st[:3] - p.xyz.to(u.au).value
vv = st[3:] - v.xyz.to(u.au / u.day).value
R = np.array([[1, 0, 0], [0, np.cos(OBL), np.sin(OBL)], [0, -np.sin(OBL), np.cos(OBL)]])
r, vv = R @ r, R @ vv
sim = rebound.Simulation(); sim.G = 0.01720209895 ** 2
sim.add(m=1.0)
sim.add(m=0, x=r[0], y=r[1], z=r[2], vx=vv[0], vy=vv[1], vz=vv[2])
o = sim.particles[1].orbit(primary=sim.particles[0])
el = dict(A=o.a, EC=o.e, IN=np.degrees(o.inc), OM=np.degrees(o.Omega) % 360, W=np.degrees(o.omega) % 360,
          MA=np.degrees(o.M) % 360)
print("fitted heliocentric:", {k: round(x, 6) for k, x in el.items()})
print("published:           A 98.8707 EC 0.40408 IN 39.9071 OM 78.258 W 124.074 MA 18.059")
pub = dict(A=98.8707, EC=0.40408, IN=39.9071, OM=78.258, W=124.074, MA=18.059)
rounded = dict(A=round(el["A"], 4), EC=round(el["EC"], 5), IN=round(el["IN"], 4), OM=round(el["OM"], 3),
               W=round(el["W"], 3), MA=round(el["MA"], 3))
meas = (243.2392173, -8.4321095)  # our 1938240p position


def hz(e):
    prm = {"format": "json", "COMMAND": "';'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES", "EPHEM_TYPE": "OBSERVER",
           "CENTER": "'T14@399'", "QUANTITIES": "'1'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES", "CSV_FORMAT": "YES",
           "TLIST": "'2016-06-07 09:14:29.192'", "TLIST_TYPE": "CAL", "EPOCH": "'2460862.0'", "ECLIP": "'J2000'"}
    for k, x in e.items():
        prm[k] = f"'{x:.10f}'"
    res = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=prm, timeout=120).json()["result"]
    f = [s.strip() for s in res.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")]
    return float(f[3]), float(f[4])


for name, e in (("full-precision fitted", el), ("fitted rounded like published", rounded), ("published", pub)):
    ra, dec = hz(e)
    dra = (meas[0] - ra) * np.cos(np.radians(dec)) * 3600
    ddec = (meas[1] - dec) * 3600
    print(f"{name:32s} measured minus Horizons: dRA*cos={dra:+.3f}\" dDec={ddec:+.3f}\"")
