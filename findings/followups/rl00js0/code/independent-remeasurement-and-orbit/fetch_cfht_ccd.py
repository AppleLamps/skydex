"""Download the single CFHT MegaCam CCD containing RA/Dec from CADC (via raven presigned URL).

Usage: fetch_cfht_ccd.py PRODUCT RA DEC OUTDIR      (PRODUCT like 1938240p)
Writes OUTDIR/PRODUCT_ccdNN.fits and prints JSON with exposure timing and pixel position.
"""
import json
import re
import sys
import warnings

import requests
from astropy.io.fits import Header
from astropy.time import Time, TimeDelta
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
prod, ra, dec, outdir = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
s = requests.Session()
r = s.get(f"https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/raven/files/cadc:CFHT/{prod}.fits.fz",
          headers={"Range": "bytes=0-10"}, timeout=120, allow_redirects=True)
url = r.url
meta = s.get(url + "?META=true", timeout=600).text
blocks = [b for b in re.split(r"(?m)^END\s*$", meta) if b.strip()]
hdrs = [Header.fromstring(b.strip("\n") + "\nEND", sep="\n") for b in blocks]
p = hdrs[0]
t0 = p.get("DATE-OBS") + "T" + p.get("UTC-OBS") if p.get("UTC-OBS") else p.get("DATE-OBS")
exptime = float(p.get("EXPTIME"))
mid = Time(t0, scale="utc") + TimeDelta(exptime / 2, format="sec")
hit = None
for idx, h in enumerate(hdrs[1:], start=1):
    try:
        x, y = WCS(h).all_world2pix([[ra, dec]], 0)[0]
    except Exception:
        continue
    nx, ny = h.get("ZNAXIS1", h.get("NAXIS1")), h.get("ZNAXIS2", h.get("NAXIS2"))
    if nx and 20 <= x <= nx - 20 and 20 <= y <= ny - 20:
        hit = (idx, h.get("EXTNAME"), x, y, nx, ny)
        break
info = dict(product=prod, expnum=p.get("EXPNUM"), filter=p.get("FILTER"), exptime=exptime,
            start_utc=t0, mid_utc=mid.isot, mjd_obs=p.get("MJD-OBS"),
            obj=p.get("OBJECT"), runid=p.get("RUNID"),
            ra_rate=p.get("RA_RATE", p.get("RARATE")), dec_rate=p.get("DEC_RATE", p.get("DECRATE")),
            tracking=p.get("TRACKING", p.get("TRAKMODE")),
            hdu=hit and hit[0], extname=hit and hit[1], x=hit and round(hit[2], 1), y=hit and round(hit[3], 1))
print(json.dumps(info))
if hit:
    out = f"{outdir}/{prod}_ccd{hit[0]:02d}.fits"
    d = s.get(url + f"?SUB=[{hit[0]}]", timeout=900)
    d.raise_for_status()
    open(out, "wb").write(d.content)
    json.dump(info, open(out.replace(".fits", ".json"), "w"))
    print("wrote", out, len(d.content))
