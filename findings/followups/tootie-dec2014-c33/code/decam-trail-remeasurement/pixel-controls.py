"""Fixed-center matched trail and shifted sky controls for the published cutouts.
Run replay.py first to download public inputs, then give --cache the same directory.
Uses the original measured position for the weak 01:31 exposure.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--cache',type=Path,default=Path('tootie-cache'))
args=parser.parse_args()
here=Path(__file__).resolve().parent
with (here/'measurements.csv').open() as f:
    rows=list(csv.DictReader(f))
with (args.cache/'astrometry.csv').open() as f:
    weak=next(r for r in csv.DictReader(f) if r['exposure']=='tu2219070')
rows.append(dict(utc='2014-03-10T01:31:16',ra_deg=weak['ra_obs'],dec_deg=weak['dec_obs'],role='weak_original',archive_md5='8a2459e16813dc2d3933a8cfdaa10903',hdu='17'))
pos=np.arange(-48,48.01,2)
E,N=np.meshgrid(pos,pos)
dist=np.hypot(E,N)
null=(dist>=8)&(dist<=47)
response={}
for row in rows:
    hh=row['utc'][11:16].replace(':','')
    f=args.cache/(hh+'.fits')
    if not f.exists():
        from urllib.request import urlretrieve
        urlretrieve('https://astroarchive.noirlab.edu/api/retrieve/'+row['archive_md5']+'/?hdus='+row['hdu'],f)
    with fits.open(f) as hd:
        h=hd[1]; wc=WCS(h.header); r=float(row['ra_deg']); d=float(row['dec_deg'])
        rx=np.cos(np.deg2rad(d))*3600; x,y=wc.all_world2pix(r,d,0)
        x0,y0=max(0,int(x)-220),max(0,int(y)-220)
        data=np.array(h.section[y0:int(y)+221,x0:int(x)+221], float)
        med=np.nanmedian(data)
        data=np.where(np.isfinite(data),data-med,0)
        xp,yp=wc.all_world2pix(r+E/rx,d+N/3600,0); xp-=x0;yp-=y0
        rate=np.linspace(-.5,.5,31)*hd[0].header['EXPTIME']/3600
        sig=float(h.header['FWHM'])/2.35482
        K,L=np.meshgrid(np.arange(-20,21),np.arange(-20,21))
        ring=((K*K+L*L>=14**2)&(K*K+L*L<=19**2)).astype(float)
        per=[]
        for e,n in [(-26.3,18.45),(0,0),(-18.45,-26.3)]:
            tx,ty=wc.all_world2pix(r+e*rate/rx,d+n*rate/3600,0)
            model=np.exp(-.5*((K[:,:,None]-tx+x)**2+(L[:,:,None]-ty+y)**2)/sig**2).mean(-1)
            kernel=model/model.sum()-ring/ring.sum()
            filtered=fftconvolve(data,kernel[::-1,::-1],mode='same')
            s=map_coordinates(filtered,[yp,xp],order=1,mode='constant',cval=np.nan)
            s[(xp<21)|(yp<21)|(xp>=data.shape[1]-21)|(yp>=data.shape[0]-21)]=np.nan
            m=np.nanmedian(s[null]); mad=1.4826*np.nanmedian(abs(s[null]-m))
            z=(s-m)/mad
            per.append(z)
        response[hh]=per[0]
        print(hh,row['role'],'center scores (trail, point, perpendicular):',*[round(z[len(pos)//2,len(pos)//2],2) for z in per])
for label,ids,k in [('existing-three',['0439','0508','0625'],2),('additional-pair',['0314','0425'],2)]:
    z=np.stack([response[i] for i in ids]); mask=null&np.all(np.isfinite(z),axis=0); q=np.sum(z>=5,axis=0)
    print(label, 'shifted >=2 at score >=5:',int(np.sum((q>=k)&mask)),'of',int(mask.sum()))
