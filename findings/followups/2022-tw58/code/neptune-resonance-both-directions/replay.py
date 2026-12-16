"""Replay the earlier 10 Myr calculation unchanged, then swap just the
planetary state provider. Run from a checkout with previous scripts present.
"""
import sys, os, runpy, json
from concurrent.futures import ProcessPoolExecutor
from integrate import PREV, CACHE, AU, kernel, np, T0

def replay(provider):
    sys.path.insert(0,str(PREV))
    import orbitlib as O
    output = CACHE.resolve()/provider
    output.mkdir(exist_ok=True)
    os.chdir(output)
    f = json.loads((PREV/'refit_final.json').read_text())['combined']
    np.savez('start.npz',state=f['state'],cov=f['cov'],t0=f['t0_tdb'])
    if provider=='jpl':
        k = kernel()
        def de440s(name, time):
            assert time.tdb.jd == T0
            i = O.BODIES.index(name) or 10
            return np.array(k[0,i].compute_and_differentiate(T0))/AU
        O.bary_body = de440s
    script = str(PREV/'dyn_class.py')
    sys.argv = [script,'start.npz','24']
    runpy.run_path(script,run_name='__main__')
    if provider=='jpl':
        k.close()

if __name__=='__main__':
    kernel().close()
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(replay,['builtin','jpl']))
