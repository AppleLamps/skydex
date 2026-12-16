"""Download the single DECam InstCal CCD (plus primary header) that contains RA/Dec.

Usage: fetch_decam_ccd.py MD5 RA DEC OUTFILE
Prints EXPNUM, mid-exposure UTC, EXTNAME and pixel position; writes OUTFILE (hdus 0 and the CCD).
"""
import json
import sys
import warnings

import requests
from astropy.io.fits import Header
from astropy.time import Time, TimeDelta
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
md5, ra, dec, out = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
hdrs = requests.get(f"https://astroarchive.noirlab.edu/api/header/{md5}/?format=json", timeout=120).json()
p = hdrs[0]
mid = Time(p["DATE-OBS"], scale="utc") + TimeDelta(float(p["EXPTIME"]) / 2, format="sec")
hit = None
for idx, h in enumerate(hdrs[1:], start=1):
    hh = Header()
    for k, v in h.items():
        if k in ("COMMENT", "HISTORY", "") or isinstance(v, (list, dict)):
            continue
        try:
            hh[k] = v
        except Exception:
            pass
    try:
        x, y = WCS(hh).all_world2pix([[ra, dec]], 0)[0]
    except Exception:
        continue
    nx, ny = hh.get("ZNAXIS1", 2046), hh.get("ZNAXIS2", 4094)
    if 20 <= x <= nx - 20 and 20 <= y <= ny - 20:
        hit = (idx, h.get("EXTNAME"), x, y)
        break
print(json.dumps(dict(md5=md5, expnum=p.get("EXPNUM"), filter=str(p.get("FILTER"))[:1],
                      exptime=p.get("EXPTIME"), mid_utc=mid.isot, hdu=hit and hit[0],
                      extname=hit and hit[1], x=hit and round(hit[2], 1), y=hit and round(hit[3], 1))))
if hit:
    r = requests.get(f"https://astroarchive.noirlab.edu/api/retrieve/{md5}/?hdus=0,{hit[0]}", timeout=600)
    r.raise_for_status()
    open(out, "wb").write(r.content)
