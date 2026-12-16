"""Turn the Fink/LSST conesearch rows for RL00js0 into observation CSV rows (build_obs.py format).

Usage: fink_positions.py CONESEARCH.json OUT.csv
midpointMjdTai is converted to UTC with astropy (TAI-UTC = 37 s in 2026).
raErr is treated as an error in the RA coordinate and multiplied by cos(Dec).
"""
import csv
import json
import sys

import numpy as np
from astropy.time import Time

d = json.load(open(sys.argv[1]))
rows = []
for sid, rec in d.items():
    for r in rec["conesearch"]:
        if str(r["r:diaSourceId"]) != sid:
            continue
        t = Time(r["r:midpointMjdTai"], format="mjd", scale="tai").utc.isot
        dec = r["r:dec"]
        rows.append({"label": f"fink_{sid}", "stn": "X05", "utc": t,
                     "ra": f"{r['r:ra']:.10f}", "dec": f"{dec:.10f}",
                     "sig_ra_arcsec": f"{r['r:raErr'] * 3600 * np.cos(np.radians(dec)):.4f}",
                     "sig_dec_arcsec": f"{r['r:decErr'] * 3600:.4f}"})
        print(sid, t, r["r:ra"], dec, r["r:band"], f"snr={r['r:snr']:.1f}",
              f"psfFlux={r['r:psfFlux']:.0f} nJy -> AB {31.4 - 2.5 * np.log10(r['r:psfFlux']):.2f}",
              f"visit={r['r:visit']} det={r['r:detector']}")
rows.sort(key=lambda x: x["utc"])
with open(sys.argv[2], "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
