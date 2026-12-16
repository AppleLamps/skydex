"""Recompute the same-row orbit comparison and render calibrated, motion-aligned pixels.

Requirements: numpy, scipy, astropy, matplotlib. Fetches public files only.
Usage: python replay.py --cache ./tootie-cache --figure ./tootie-trails.png
"""
import argparse
import csv
import importlib.util
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--cache', type=Path, default=Path('tootie-cache'))
parser.add_argument('--figure', type=Path, default=Path('tootie-trails.png'))
p = parser.parse_args()
p.cache.mkdir(parents=True, exist_ok=True)
base = 'https://raw.githubusercontent.com/macrogrants/skydex/main/findings/code/tootie-dec2014-c33/'
def source(name, url):
    target = p.cache / name
    if not target.exists():
        urlretrieve(url, target)
    return target

def readcsv(path):
    with open(path, newline='') as fp:
        return list(csv.DictReader(fp))

rows = readcsv(here / 'measurements.csv')
old = readcsv(source('astrometry.csv', base + 'astrometry.csv'))
spec = importlib.util.spec_from_file_location('tootie_fit', source('fit.py', base + 'fit.py'))
orbit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(orbit)
retained = [row for row in old if row['exposure'] != 'tu2219070']
rmap = {row['exposure']: row for row in rows if row['role'] == 'remeasured'}
updated = [dict(row, ra_obs=rmap[row['exposure']]['ra_deg'], dec_obs=rmap[row['exposure']]['dec_deg'])
           if row['exposure'] in rmap else row for row in retained]
print('Same 11 rows: catalog RMS %.5f, remeasured RMS %.5f arcsec' % (orbit.solve(retained)[0][0], orbit.solve(updated)[0][0]))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 5, figsize=(10.7, 2.85), constrained_layout=True)
v = np.linspace(-4.1, 4.1, 87)
u, w = np.meshgrid(v, v[::-1])
for ax, row in zip(axes, rows):
    h = row['archive_md5']
    path = source(row['utc'][11:16].replace(':','')+'.fits',
                  f"https://astroarchive.noirlab.edu/api/retrieve/{h}/?hdus={row['hdu']}")
    with fits.open(path) as hd:
        img = hd[1]
        midpoint = Time(hd[0].header['MJD-OBS'] + hd[0].header['EXPTIME']/172800, format='mjd')
        expected = Time(row['utc'], format='isot', scale='utc')
        assert abs((midpoint-expected).sec) < .02, (midpoint.isot, row['utc'])
        wc = WCS(img.header)
        r,d = float(row['ra_deg']),float(row['dec_deg'])
        x,y = wc.all_world2pix(r-u/(3600*np.cos(np.deg2rad(d))),d+w/3600,0)
        x0,y0 = int(x.min())-2,int(y.min())-2
        patch = np.array(img.section[y0:int(y.max())+3,x0:int(x.max())+3],float)
        z = map_coordinates(patch,[y-y0,x-x0],order=1,cval=np.nan)
        # The display is background-subtracted and linearly stretched; no trail filter applied.
        ann = z[np.hypot(u,w)>3.2]
        m = np.nanmedian(ann); mad = 1.4826*np.nanmedian(abs(ann-m))
        ax.imshow(z-m,extent=[-4.1,4.1,-4.1,4.1],cmap='gray',vmin=-1.9*mad,vmax=5.7*mad)
        ax.plot([0,0],[-3.55,-2.8],c='white',lw=.9)
        ax.plot([-.35,.35],[-3.55,-3.55],c='white',lw=.9)
        ax.plot([-3.5,-2.5],[3.48,3.48],c='white',lw=1.15)
        label = 'Additional candidate' if row['role']=='additional_candidate' else 'Remeasured'
        ax.set_title(row['utc'][11:16]+' UTC\n'+label,fontsize=8)
        ax.set_axis_off()
fig.suptitle('Tootie | DECam r-band · 2014 Mar 10\nNorth up, east left · bars = 1 arcsec · calibrated pixels',fontsize=11)
fig.savefig(p.figure, dpi=115,facecolor='white')
