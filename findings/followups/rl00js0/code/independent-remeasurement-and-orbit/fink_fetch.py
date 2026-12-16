"""Fetch Fink/LSST alerts near the two RL00js0 2026 positions and print diaSource rows.
Usage: fink_fetch.py OUT.json
"""
import json
import sys

import requests

API = "https://api.lsst.fink-portal.org/api/v1"
TARGETS = [
    ("170507921720868918", 248.9068263, -14.6297959),
    ("170525486288470420", 248.8495606, -14.6287828),
]

out = {}
for sid, ra, dec in TARGETS:
    rec = {}
    r = requests.post(f"{API}/conesearch", json={"ra": ra, "dec": dec, "radius": 5,
                                                 "output-format": "json"}, timeout=120)
    rec["conesearch_status"] = r.status_code
    try:
        rec["conesearch"] = r.json()
    except Exception:
        rec["conesearch_text"] = r.text[:2000]
    out[sid] = rec
    print(sid, r.status_code, (r.text[:1500] if r.status_code != 200 else f"{len(rec.get('conesearch', []))} rows"))

with open(sys.argv[1], "w") as f:
    json.dump(out, f, indent=1)
