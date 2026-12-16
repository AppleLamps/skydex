"""Matched planetary-state substitutions and independent IAS15 check.
Requires astropy 8.0.3 and integrate.py dependencies. Run after integrate.py.
"""
import sys
from integrate import (PREV, T0, CACHE, AU, kernel, initial, add, ecliptic,
                       setup, np, rebound, json, os, ProcessPoolExecutor)
from astropy.time import Time
sys.path.insert(0,str(PREV))
import orbitlib as O

def mixed(mode, clones):
    """Hold previous GMs, epoch, TNO states and central-body construction fixed."""
    k = kernel()
    t = Time(T0, format='jd', scale='tdb')
    de = np.array([ecliptic(k[0,i].compute_and_differentiate(T0))/AU for i in [10,*range(1,9)]])
    k.close()
    x = np.array([ecliptic(O.bary_body(b,t)) for b in O.BODIES])
    if mode in ('exceptN','de'):
        x[:8] = de[:8]
    if mode in ('onlyN','de'):
        x[8] = de[8]
    gm = np.array([O.GM[b] for b in O.BODIES])
    s = rebound.Simulation()
    s.G = 1.
    add(s,gm[:5].sum(),np.average(x[:5],axis=0,weights=gm[:5]))
    for i in range(5,9):
        add(s,gm[i],x[i])
    s.N_active = 5
    fit = json.loads((PREV/'refit_final.json').read_text())['combined']
    states = [fit['state']]
    if clones:
        states.extend(np.random.default_rng(11).multivariate_normal(fit['state'],fit['cov'],24))
    for state in states:
        add(s,0,ecliptic(state))
    s.move_to_com()
    return s

def control(job):
    mode, clones = job
    if mode == 'ias':
        s = setup(initial()[:1])
        s.integrator = 'ias15'
        years, step = 350000, 100
    else:
        s = mixed(mode,clones)
        s.integrator = 'whfast'
        s.dt = .25*365.25
        s.ri_whfast.safe_mode = 0
        s.ri_whfast.keep_unsynchronized = 1
        s.ri_whfast.corrector = 11
        years, step = (1000000,500) if clones else (10000000,500)
    name = mode + ('25' if clones else '1')
    out = np.empty((years//step+1,s.N-5,3))
    print(name,'initial Neptune a, TNO a',s.orbits()[3].a,s.orbits()[4].a,flush=True)
    for j in range(len(out)):
        if j and mode=='ias':
            s.integrate(j*step*365.25)
        elif j:
            s.steps(int(step/.25))
            s.synchronize()
        jac = s.orbits()
        hel = s.orbits(primary=s.particles[0])
        for i in range(s.N-5):
            for f,osc in enumerate([jac,hel]):
                o = osc[i+4]
                out[j,i,f] = (23*o.l - 3*osc[3].l - 20*o.pomega) % (2*np.pi)
            out[j,i,2] = jac[i+4].a
    np.save(CACHE/(name+'.npy'),out)
    print(name,'range',np.ptp(np.rad2deg(np.unwrap(out[:,:,:2],axis=0)),axis=0)[0],flush=True)

if __name__ == '__main__':
    kernel().close()
    jobs = [('ias',False)] + [(m,c) for c in (True,False) for m in ('builtin','onlyN','exceptN','de')]
    with ProcessPoolExecutor(max_workers=int(os.getenv('WORKERS','6'))) as pool:
        list(pool.map(control,jobs))
