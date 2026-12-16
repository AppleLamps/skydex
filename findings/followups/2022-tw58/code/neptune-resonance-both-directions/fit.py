"""Independent fit to published positions with DE440s restricted dynamics.
Uses scipy 1.18, astropy 8.0.3 and dependencies in integrate.py.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from astropy.time import Time
from astropy.coordinates import EarthLocation
from astropy.utils import iers
from integrate import PREV, T0, GM, AU, CACHE, HERE, kernel, setup, initial

iers.conf.auto_download = False
# East longitude, rho cos(phi), rho sin(phi), as in previous orbitlib.SITES.
sites = {'645':(254.17942,.841945,.538563), 'W84':(289.19358,.865572,-.499793),
         'X05':(289.25058,.864981,-.500958), 'F51':(203.74409,.936241,.351543)}

def model():
    rows = json.loads((PREV/'mpc_obs.json').read_text())[0]['ADES_DF']
    data = [(x['obstime'].rstrip('Z'),x['stn'],x['ra'],x['dec'],x['rmsra'],x['rmsdec']) for x in rows]
    for x in json.loads((PREV/'new_obs.json').read_text()):
        data.append(tuple(x[k] for k in ('utc','stn','ra','dec','sig_ra','sig_dec')))
    assert len(data)==28
    t = Time([x[0] for x in data],scale='utc')
    jd = t.tdb.jd
    lon,rc,rs = np.array([sites[x[1]] for x in data]).T
    loc = EarthLocation.from_geocentric(*(6378.137*np.array([rc*np.cos(np.deg2rad(lon)),
             rc*np.sin(np.deg2rad(lon)),rs])),unit='km')
    k = kernel()
    obs = ((k[0,3].compute(jd)+k[3,399].compute(jd))/AU + loc.get_gcrs(t).cartesian.xyz.to_value('au')).T
    grid = np.arange(-6800.,21.,1.)
    pos = CubicSpline(grid,np.stack([k[0,b].compute(T0+grid).T/AU for b in [10,*range(1,9)]],axis=1))
    k.close()
    ra,dec,se,sn = np.array([x[2:] for x in data],float).T
    a,b = np.deg2rad([ra,dec])
    east = np.stack([-np.sin(a),np.cos(a),a*0],axis=1)
    north = np.stack([-np.cos(a)*np.sin(b),-np.sin(a)*np.sin(b),np.cos(b)],axis=1)
    sigma = np.column_stack([se,sn])
    def rhs(t,y):
        d = pos(t)-y[:3]
        return np.concatenate((y[3:],(GM/np.linalg.norm(d,axis=1)**3)@d))
    def residual(state):
        r = np.empty_like(obs)
        for sign in (-1,1):
            sol = solve_ivp(rhs,[0,sign*(6700 if sign<0 else 12)],state,method='DOP853',
                            rtol=2e-13,atol=1e-15,max_step=90,dense_output=True)
            assert sol.success
            mask = ((jd-T0-.36)*sign)>0
            t = jd[mask]-T0
            te = t-.36
            for _ in range(4):
                r[mask] = sol.sol(te)[:3].T-obs[mask]
                te = t-np.linalg.norm(r[mask],axis=1)/173.1446326846693
            assert (te*sign>0).all() and np.max(abs(te))<abs(sol.t[-1])
        u = r/np.linalg.norm(r,axis=1,keepdims=True)
        return (np.rad2deg(np.column_stack([(u*east).sum(1),(u*north).sum(1)]))*3600/sigma).ravel()
    return residual,sigma,data

def elements(y):
    r,v = y[:3],y[3:]
    a = 1/(2/np.linalg.norm(r)-v@v/GM.sum())
    e = np.linalg.norm(np.cross(v,np.cross(r,v))/GM.sum()-r/np.linalg.norm(r))
    return np.array([a,e,a*(1-e)])

def fit():
    fun,sig,rows = model()
    x = initial()[0].copy()
    h = np.array([1e-6]*3+[1e-10]*3)
    for _ in range(3):
        r = fun(x)
        jac = np.stack([(fun(x+d)-fun(x-d))/2 for d in np.diag(h)],axis=1)
        x += h*np.linalg.lstsq(jac,-r,rcond=None)[0]
    r = fun(x)
    cov = np.linalg.inv(jac.T@jac)*np.outer(h,h)
    grad = np.stack([(elements(x+d)-elements(x-d))/2 for d in np.diag(h)],axis=1)/h
    err = np.sqrt(np.diag(grad@cov@grad.T))
    result = dict(chi2=r@r,dof=len(r)-6,epoch_JD_TDB=T0,state_au_auPerDay=x.tolist(),
                  covariance=cov.tolist(),a_e_q=elements(x).tolist(),formal_sigma=err.tolist(),
                  residuals_pred_minus_obs_arcsec=[[row[0],row[1],*d] for row,d in zip(rows,r.reshape(-1,2)*sig)])
    (HERE/'fit.json').write_text(json.dumps(result,indent=2)+'\n')
    print('chi2, dof, a/e/q, sigma',r@r,len(r)-6,elements(x),err,flush=True)
    return x,cov

def check(x,cov):
    z = np.random.default_rng(440).standard_normal((24,6))
    s = setup(np.vstack([x,x+z@np.linalg.cholesky(cov).T]))
    s.integrator = 'whfast'
    s.dt = .25*365.25
    s.ri_whfast.safe_mode = 0
    s.ri_whfast.keep_unsynchronized = 1
    s.ri_whfast.corrector = 11
    out = np.empty((2001,25))
    for j in range(len(out)):
        if j:
            s.steps(2000)
            s.synchronize()
        h = s.orbits(primary=s.particles[0])
        out[j] = [(23*o.l-3*h[3].l-20*o.pomega)%(2*np.pi) for o in h[4:]]
    np.save(CACHE/'refit.npy',out)
    print('refit angle ranges (deg)',np.ptp(np.rad2deg(np.unwrap(out,axis=0)),axis=0))

if __name__=='__main__':
    check(*fit())
