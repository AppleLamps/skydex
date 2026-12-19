import numpy as np, rebound
from astropy.time import Time
from astropy.coordinates import EarthLocation
from astropy.utils import iers
iers.conf.auto_download=False
from astropy import units as u
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import glob,csv,sys,json
AU=149597870.7
AS=206264.806247
C=173.144632674
GM=np.array([132712440041.279419,22031.868551,324858.592,403503.235503,42828.375816,126712764.1,37940584.84,5794556.4,6836527.1])*86400**2/AU**3
K=SPK.open('de440s.bsp')
def state(i,t):
    a,b=K[0,i].compute_and_differentiate(t)
    if i==399: raise ValueError()
    return np.array([np.asarray(a).T/AU,np.asarray(b).T/AU])
def earth(t):
    return state(3,t)[0]+K[3,399].compute(t).T/AU
def obs(t):
    site=EarthLocation.from_geodetic(-70.806525*u.deg,-30.169661*u.deg,2207*u.m)
    return earth(t.tdb.jd)+site.get_gcrs_posvel(t)[0].xyz.to(u.au).value.T
obliq=np.deg2rad(23.439291111)
R=np.array([[1,0,0],[0,np.cos(obliq),-np.sin(obliq)],[0,np.sin(obliq),np.cos(obliq)]])
def simbase():
    s=rebound.Simulation();s.G=GM[0];s.add(m=1);return s
def from_el(epoch,a,e,i,node,peri,M):
    s=simbase();s.add(a=a,e=e,inc=np.deg2rad(i),Omega=np.deg2rad(node),omega=np.deg2rad(peri),M=np.deg2rad(M),primary=s.particles[0])
    return np.r_[np.array(s.particles[1].xyz)@R.T,np.array(s.particles[1].vxyz)@R.T]+state(10,epoch).flatten()
def integrate(x,epoch,dates):
    grid=np.arange(min(np.min(dates)-2,epoch)-10,max(np.max(dates),epoch)+12,2.)
    planets=CubicSpline(grid,np.moveaxis(np.asarray([state(i,grid)[0] for i in [10,1,2,3,4,5,6,7,8]]),1,0))
    def f(t,z):
        d=planets(t+epoch)-z[:3]
        return np.r_[z[3:],np.sum((GM/np.linalg.norm(d,axis=1)**3)[:,None]*d,axis=0)]
    b=solve_ivp(f,[0,min(-1,np.min(dates)-epoch-2)],x,rtol=3e-12,atol=1e-13,dense_output=True,method='DOP853',max_step=30)
    a=solve_ivp(f,[0,max(1,np.max(dates)-epoch+1)],x,rtol=3e-12,atol=1e-13,dense_output=True,method='DOP853',max_step=30)
    def at(t):
        t=np.atleast_1d(t)-epoch
        return np.asarray([b.sol(j) if j<0 else a.sol(j) for j in t])
    return at
def sky(at,jd,observer):
    t=jd.copy()
    for _ in range(3):
        d=at(t)[:,:3]-observer
        t=jd-np.linalg.norm(d,axis=1)/C
    return np.rad2deg(np.c_[np.arctan2(d[:,1],d[:,0])%(2*np.pi),np.arctan2(d[:,2],np.hypot(d[:,0],d[:,1]))])
def rows(ID):
    dd={}
    for file in glob.glob("ades/*.psv")+glob.glob("*.psv"):
        for row in open(file):
            p=row.strip().split('|')
            if ID not in p or 'W84' not in p:continue
            j=p.index('W84')
            date,ra,dec,sx,sy=p[j+1:j+6]
            key=(date,ra,dec)
            dd[key]=(date,float(ra),float(dec),max(0.15,float(sx or .2)),max(.15,float(sy or .2)))
    return sorted(dd.values())
def leads():
    r=rows('GCT0136')
    ep=2460103.5;x=from_el(ep,214.669879,.8938037,110.38132,198.54692,51.71898,358.98376039)
    dates=Time(np.arange(Time('2003-01-01').jd,Time('2027-03-01').jd,3.),format='jd')
    t=Time([q[0].rstrip('Z') for q in r])
    at=integrate(x,ep,dates.tdb.jd)
    print('lead offset arcsec', (sky(at,t.tdb.jd,obs(t))-np.array([q[1:3] for q in r]))*3600)
    p=sky(at,dates.tdb.jd,obs(dates))
    with open('lead_path.csv','w') as f:
        w=csv.writer(f);w.writerow(['utc','ra','dec']);w.writerows(zip(dates.isot,p[:,0],p[:,1]))
def fit(ID):
    a=list(csv.DictReader(open('catalog.csv')));q=next(q for q in a if q['id']==ID)
    r=rows(ID);t=Time([z[0].rstrip('Z') for z in r]);jd=t.tdb.jd;ep=np.mean(jd);ob=obs(t); data=np.array([z[1:] for z in r]); ca=np.cos(np.deg2rad(data[:,1]))
    def rr(x):
        s=sky(integrate(x,ep,jd),jd,ob)-data[:,:2];s[:,0]=(s[:,0]+180)%360-180;s[:,0]*=ca
        return s*3600
    def fun(x):return (rr(x*scale)/data[:,2:]).ravel()
    aa,e,i,node,peri=[float(q[k]) for k in ['a_au','e','i_deg','node_deg','peri_deg']]
    scale=np.array([20.,20.,20.,.003,.003,.003])
    best=1e30
    for m in range(0,360,2):
        xx=from_el(ep,aa,e,i,node,peri,m);dd=xx[:3]-ob[len(ob)//2];ra=np.degrees(np.arctan2(dd[1],dd[0]))%360; dec=np.degrees(np.arctan2(dd[2],np.hypot(*dd[:2])))
        v=((ra-data[len(ob)//2,0]+180)%360-180)**2+(dec-data[len(ob)//2,1])**2
        if v<best:best=v; x0=xx
    print('start', ID,len(r),np.sqrt(best),flush=True)
    fit=least_squares(fun,x0/scale,diff_step=2e-5,x_scale='jac',max_nfev=90,ftol=1e-10,xtol=1e-10)
    x=fit.x*scale;s=simbase();h=(x-state(10,ep).flatten()).reshape(2,3)@R;s.add(x=h[0,0],y=h[0,1],z=h[0,2],vx=h[1,0],vy=h[1,1],vz=h[1,2]); el=s.particles[1].orbit()
    cov=np.linalg.inv(fit.jac.T@fit.jac)*np.outer(scale,scale)
    resid=rr(x)
    print(ID,'n',len(r),'arc',np.ptp(jd),'rms',np.sqrt(np.mean(np.sum(resid**2,axis=1))),'a',el.a,'e',el.e,'i',np.degrees(el.inc),flush=True)
    np.savez(ID+'.npz',x=x,cov=cov,ep=ep,resid=resid,jd=jd)
    with open(ID+'_public.csv','w') as f:
        w=csv.writer(f);w.writerow(['utc','ra','dec','sx','sy']);w.writerows(r)
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x=='lead':leads()
        else:fit(x)
