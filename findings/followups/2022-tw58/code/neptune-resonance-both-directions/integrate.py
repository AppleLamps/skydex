"""Run with Python 3.12, numpy 2.3.5, jplephem 2.24, rebound 4.6.0.
From the repository root, run this script, then analyze.py. Set WORKERS
to limit parallelism. Private intermediate arrays go in a cache directory.
"""
import os, hashlib, json, urllib.request
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import rebound
from jplephem.spk import SPK

HERE = Path(__file__).resolve().parent
CACHE = Path(os.getenv('TW_CACHE', HERE / 'cache')).resolve()
PREV = HERE.parent / 'archival-precovery-sdss-ps1'
AU = 149597870.7
# NAIF generic_kernels/pck/gm_de440.tpc, Sun then system barycentres 1..8.
GM = np.array([1.3271244004127942e11, 2.20318685514e4, 3.24858592e5,
               4.0350323562548019e5, 4.2828375815756102e4, 1.267127641e8,
               3.79405848418e7, 5.7945564e6, 6.836527100580399e6])*86400**2/AU**3
T0 = 2461043.5
SPAN, SAMPLE = 20_000_000, 500
C, S = np.cos(np.deg2rad(23.43927944)), np.sin(np.deg2rad(23.43927944))
ROT = np.array([[1,0,0],[0,C,S],[0,-S,C]])

def kernel():
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / 'de440s.bsp'
    if not f.exists():
        urllib.request.urlretrieve('https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp', f)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2'
    return SPK.open(str(f))

def ecliptic(x):
    return (np.asarray(x).reshape(-1,3) @ ROT.T).ravel()

def initial():
    fit = json.loads((PREV/'refit_final.json').read_text())['combined']
    assert fit['t0_tdb'] == T0
    state = np.array(fit['state'])
    # Sample the full Cartesian covariance via its positive Cholesky factor.
    cov = np.array(fit['cov'])
    z = np.random.default_rng(20221258).standard_normal((48,6))
    return np.vstack([state, state + z @ np.linalg.cholesky((cov+cov.T)/2).T])

def add(sim, m, r):
    sim.add(m=m,x=r[0],y=r[1],z=r[2],vx=r[3],vy=r[4],vz=r[5])

def setup(states):
    k = kernel()
    x = np.array([ecliptic(k[0,i].compute_and_differentiate(T0))/AU for i in [10,*range(1,9)]])
    k.close()
    s = rebound.Simulation()
    s.G = 1.
    add(s, GM[:5].sum(), np.average(x[:5], axis=0, weights=GM[:5]))
    for i in range(5,9):
        add(s, GM[i], x[i])
    s.N_active = 5
    for r in states:
        add(s, 0., ecliptic(r))
    s.move_to_com()
    return s

def run(job):
    direction, group = job
    name = ('future','past')[direction < 0] + str(group)
    dt = .25 if group == 3 else .5
    states = initial()
    if group < 3:
        s = setup(np.vstack([states[0],states[1+16*group:17+16*group]]))
    else:
        s = setup(states[:1])
        # Two deliberately detuned controls. Preserve e, i and angular elements.
        centre = s.com()
        o = s.particles[5].orbit(primary=centre)
        for delta in [-1.,1.]:
            s.add(primary=centre,a=o.a+delta,e=o.e,inc=o.inc,Omega=o.Omega,omega=o.omega,M=o.M)
    s.integrator = 'whfast'
    s.dt = direction*dt*365.25
    s.ri_whfast.corrector = 11
    s.ri_whfast.safe_mode = 0
    s.ri_whfast.keep_unsynchronized = 1
    n = SPAN//SAMPLE
    out = np.empty((n+1,s.N-5,5))
    for j in range(n+1):
        if j:
            s.steps(int(SAMPLE/dt))
            s.synchronize()
        # Jacobi orbits: Neptune relative to interior COM, massless bodies
        # relative to the five massive bodies' COM, in the J2000 ecliptic.
        orbits = s.orbits()
        ln = orbits[3].l
        for i,o in enumerate(orbits[4:]):
            phi = (23*o.l - 3*ln - 20*o.pomega) % (2*np.pi)
            out[j,i] = o.a, o.a*(1-o.e), phi, o.omega, o.inc
        if j%5000 == 0:
            print(name,j*SAMPLE,'yr',out[j,0,:3],flush=True)
        if j in (2000,10000,20000,n):
            np.save(CACHE/(name+'.tmp.npy'),out[:j+1])
            (CACHE/(name+'.tmp.npy')).replace(CACHE/(name+'.npy'))
    assert abs(s.t-direction*SPAN*365.25)<.01

if __name__ == '__main__':
    kernel().close()
    with ProcessPoolExecutor(max_workers=int(os.getenv('WORKERS','8'))) as pool:
        list(pool.map(run,[(d,g) for g in (3,0,1,2) for d in (1,-1)]))
