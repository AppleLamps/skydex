from orbit import *
from astropy.io import fits
from astropy.wcs import WCS
from pathlib import Path
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares
import warnings
warnings.simplefilter('ignore')
def lead_state():
    ep=2460103.5
    return ep,from_el(ep,214.669879,.8938037,110.38132,198.54692,51.71898,358.98376039)
def examine(path):
    try:
        hd=fits.open(path,lazy_load_hdus=True)
    except Exception as e: print(path,'open',e);return
    H=hd[0].header
    date=(H.get('DATE-OBS') or '').rstrip('Z')
    if 'T' not in date and H.get('UTC-OBS'):date+='T'+H['UTC-OBS']
    if not date: print(path,'no date'); return
    tt=Time([date])+float(H.get('EXPTIME',80))/2*u.s
    ep,x=lead_state()
    pp=sky(integrate(x,ep,tt.tdb.jd),tt.tdb.jd,obs(tt))[0]
    s=[]
    for hh in hd[1:]:
        if not hh.is_image:continue
        try:w=WCS(hh.header);px,py=w.all_world2pix(*pp,0)
        except Exception:continue
        nx,ny=hh.header['NAXIS1'],hh.header['NAXIS2']
        if not np.isfinite(px+py):continue
        if -50<px<nx+50 and -50<py<ny+50:s.append((hh.name,float(px),float(py)))
        if not 20<px<nx-21 or not 20<py<ny-21:continue
        x0,y0=int(round(float(px))),int(round(float(py))); L=19
        d=np.asarray(hh.data[y0-L:y0+L+1,x0-L:x0+L+1],float)
        if not np.any(np.isfinite(d)):continue
        yy,xx=np.mgrid[-L:L+1,-L:L+1];rr=np.hypot(xx,yy);zz=d[(rr>12)&(rr<18)];m=np.nanmedian(zz);sig=1.4826*np.nanmedian(abs(zz-m))
        stamp=d-m
        fom=gaussian_filter(np.nan_to_num(stamp,nan=0.),1.6)/(sig*np.sqrt(np.sum((gaussian_filter((rr==0).astype(float),1.6))**2)))
        # Search fixed 2.4 arcsec radius, show all candidates for contamination review.
        scan=np.where(rr<=9,fom,-np.inf)
        yp,xp=np.unravel_index(np.argmax(scan),scan.shape);dx=xp-L;dy=yp-L
        mm=np.hypot(xx-dx,yy-dy)<5.5
        def resid(v):
            off,amp,xc,yc,psf=v
            return (off+amp*np.exp(-((xx[mm]-xc)**2+(yy[mm]-yc)**2)/(2*psf**2))-stamp[mm])/sig
        fit=least_squares(resid,[0,max(0,stamp[yp,xp]),dx,dy,1.7],bounds=([-np.inf,0,dx-3,dy-3,.7],[np.inf,np.inf,dx+3,dy+3,4.]))
        aper=np.hypot(xx-fit.x[2],yy-fit.x[3])<5
        ra,dec=w.all_pix2world(x0+fit.x[2],y0+fit.x[3],0)
        sep=3600*np.hypot((ra-pp[0])*np.cos(np.deg2rad(dec)),dec-pp[1])
        result={'file':Path(path).name,'ccd':hh.name,'utc':tt.isot[0],'prediction':pp.tolist(),'peak':float(fom[yp,xp]),'forced':float(fom[L,L]),'fwhm_px':float(2.355*fit.x[4]),'centroid':[float(ra),float(dec)],'sep':float(sep),'sep_xy':[float((ra-pp[0])*3600*np.cos(np.deg2rad(dec))),float((dec-pp[1])*3600)],'x0':x0,'y0':y0,'offset_xy':[float(fit.x[2]),float(fit.x[3])],'rms':float(np.sqrt(np.mean(fit.fun**2)))}
        np.savez(Path(path).name+'.cut.npz',pix=stamp,noise=sig)
        print(json.dumps(result),flush=True)
        return result
    print(path,'no usable WCS coverage',pp,s,flush=True)
if __name__=='__main__':
    for path in sys.argv[1:]:examine(path)
