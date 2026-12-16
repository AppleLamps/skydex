"""Build the fit input CSV from our own measurement JSONs plus MPC ITF 80-column lines.
Usage: build_obs.py OUT.csv ITF80.txt MEAS1.json:STN [...]"""
import csv, json, sys
from astropy.time import Time, TimeDelta
out, itf, meas = sys.argv[1], sys.argv[2], sys.argv[3:]
rows = []
for m in meas:
    f, stn = m.rsplit(":", 1)
    d = json.load(open(f))
    rows.append(dict(label=d["image"].split(".")[0], stn=stn, utc=d["mid_utc"], ra=f"{d['ra']:.7f}", dec=f"{d['dec']:.7f}",
                     sig_ra_arcsec=f"{max(d['sigma_ra_arcsec'], 0.05):.3f}", sig_dec_arcsec=f"{max(d['sigma_dec_arcsec'], 0.05):.3f}"))
for line in open(itf):
    if len(line) < 80: continue
    y, mo, dd = line[15:19], line[20:22], line[23:32]
    t = Time(f"{y}-{mo}-01T00:00:00", scale="utc") + TimeDelta((float(dd) - 1), format="jd")
    h, m_, s = line[32:44].split(); ra = 15 * (int(h) + int(m_) / 60 + float(s) / 3600)
    sg = -1 if line[44] == "-" else 1
    D, M, S = line[45:56].split(); dec = sg * (int(D) + int(M) / 60 + float(S) / 3600)
    rows.append(dict(label="ITF " + line[5:12].strip(), stn=line[77:80], utc=t.isot, ra=f"{ra:.7f}", dec=f"{dec:.7f}",
                     sig_ra_arcsec="0.100", sig_dec_arcsec="0.100"))
w = csv.DictWriter(open(out, "w", newline=""), fieldnames=list(rows[0]))
w.writeheader(); w.writerows(rows)
for r in rows: print(r)
