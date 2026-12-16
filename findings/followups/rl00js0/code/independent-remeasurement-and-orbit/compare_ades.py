"""Compare our measured positions with the author's ADES rows matched by obsTime (within 1 s).
Usage: compare_ades.py ADES.psv OUT.csv MEAS1.json [...]"""
import csv, json, sys
import numpy as np
from astropy.time import Time
ades, out, meas = sys.argv[1], sys.argv[2], sys.argv[3:]
rows = []
hdr = None
for line in open(ades, encoding="utf-8"):
    if line.startswith(("!", "#")) or not line.strip(): continue
    f = [x.strip() for x in line.split("|")]
    if f[0] == "trkSub": hdr = f; continue
    rows.append(dict(zip(hdr, f)))
res = []
for m in meas:
    d = json.load(open(m)); t = Time(d["mid_utc"], scale="utc")
    best = min(rows, key=lambda r: abs((Time(r["obsTime"].rstrip("Z"), scale="utc") - t).sec))
    dt = (Time(best["obsTime"].rstrip("Z"), scale="utc") - t).sec
    dra = (d["ra"] - float(best["ra"])) * np.cos(np.radians(d["dec"])) * 3600
    ddec = (d["dec"] - float(best["dec"])) * 3600
    res.append(dict(image=d["image"], utc=d["mid_utc"], author_time_offset_s=round(dt, 3), our_ra=d["ra"], our_dec=d["dec"],
                    author_ra=float(best["ra"]), author_dec=float(best["dec"]), dra_arcsec=round(dra, 3), ddec_arcsec=round(ddec, 3),
                    sep_arcsec=round(float(np.hypot(dra, ddec)), 3), our_sigma=round(max(d["sigma_ra_arcsec"], 0.05), 3),
                    author_rms=float(best["rmsRA"]), our_snr=round(d["snr_empirical"], 2), author_remark=best["remarks"][-12:]))
w = csv.DictWriter(open(out, "w", newline=""), fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
for r in res: print(f"{r['image']:>22s} dt={r['author_time_offset_s']:+.3f}s  dRA*cos={r['dra_arcsec']:+.3f}\" dDec={r['ddec_arcsec']:+.3f}\" sep={r['sep_arcsec']:.3f}\"  our S/N {r['our_snr']} vs author {r['author_remark']}")
s = np.array([r["sep_arcsec"] for r in res]); print(f"median sep {np.median(s):.3f}\", max {s.max():.3f}\"")
