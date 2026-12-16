"""Ephemeris from JPL Horizons for a user-supplied heliocentric J2000 ecliptic orbit.

Usage: horizons_user_orbit.py SITE UTC [UTC ...]
SITE is an MPC code (W84, T14, 568, X05, 500). Times are UTC ISO strings.
Orbit: RL00js0 heliocentric osculating elements as published in the Skydex finding.
"""
import json
import sys

import requests

EL = dict(EPOCH="2460862.0", ECLIP="J2000", EC="0.40408", A="98.8707", IN="39.9071",
          OM="78.258", W="124.074", MA="18.059")

site = sys.argv[1]
times = sys.argv[2:]
center = "500@399" if site == "500" else f"{site}@399"
params = {
    "format": "json", "COMMAND": "';'", "OBJ_DATA": "NO", "MAKE_EPHEM": "YES",
    "EPHEM_TYPE": "OBSERVER", "CENTER": f"'{center}'", "QUANTITIES": "'1,19,20'",
    "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES", "CSV_FORMAT": "YES", "TIME_TYPE": "UT",
    "TLIST": " ".join(f"'{t}'" for t in times), "TLIST_TYPE": "CAL",
}
for k, v in EL.items():
    params[k] = f"'{v}'"
r = requests.get("https://ssd.jpl.nasa.gov/api/horizons.api", params=params, timeout=120)
r.raise_for_status()
res = r.json()["result"]
if "$$SOE" not in res:
    print(res[:3000])
    sys.exit(1)
body = res.split("$$SOE")[1].split("$$EOE")[0].strip()
hdr = [l for l in res.splitlines() if "Date__(UT)" in l]
print(hdr[0] if hdr else "")
print(body)
