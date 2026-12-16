"""For a DECam InstCal exposure (by md5), report the nearest CCD to RA/Dec and how far outside it is.
Usage: ccd_distance.py MD5 RA DEC"""
import sys
import warnings

import requests
from astropy.io.fits import Header
from astropy.wcs import WCS, FITSFixedWarning

warnings.simplefilter("ignore", FITSFixedWarning)
md5, ra, dec = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
hdrs = requests.get(f"https://astroarchive.noirlab.edu/api/header/{md5}/?format=json", timeout=120).json()
best = None
for h in hdrs[1:]:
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
    dx = max(0 - x, 0, x - (nx - 1)); dy = max(0 - y, 0, y - (ny - 1))
    d = (dx ** 2 + dy ** 2) ** 0.5
    if best is None or d < best[0]:
        best = (d, h.get("EXTNAME"), x, y)
print(f"EXPNUM {hdrs[0].get('EXPNUM')} {str(hdrs[0].get('FILTER'))[:1]}: nearest CCD {best[1]} at pixel "
      f"({best[2]:.0f},{best[3]:.0f}); {'ON CCD' if best[0] == 0 else f'{best[0]:.0f} px ({best[0]*0.263:.1f}\") outside'}"
      f"; {len(hdrs)-1} CCD headers")
