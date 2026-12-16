"""Semimajor-axis scan around the published orbit, DE440s starting states.
Same model as integrate.py. Plain WHFast with fixed 0.25-year steps and no
symplectic corrector, so this file also runs on rebound 5. The published
scan.json came from rebound 5.2.4. Run after integrate.py has fetched the
kernel. Writes scan.json beside this file.
"""
from integrate import HERE, setup, initial, np, json, rebound

YEARS, SAMPLE, DT = 5_000_000, 500, .25
WINDOW, LIMIT = 200_000, 300.
OFFSETS = np.round(np.arange(-.40, .601, .02), 2)

def scan():
    s = setup(initial()[:1])
    centre = s.com()
    o = s.particles[5].orbit(primary=centre)
    # Displace a alone. Preserve e, i and the angular elements, as in integrate.py.
    for delta in OFFSETS:
        s.add(primary=centre,a=o.a+delta,e=o.e,inc=o.inc,Omega=o.Omega,omega=o.omega,M=o.M)
    s.integrator = 'whfast'
    s.dt = DT*365.25
    n = YEARS//SAMPLE
    out = np.empty((n+1,s.N-5,2))
    for j in range(n+1):
        if j:
            s.steps(int(SAMPLE/DT))
        orbits = s.orbits()
        ln = orbits[3].l
        for i,b in enumerate(orbits[4:]):
            out[j,i] = b.a, (23*b.l - 3*ln - 20*b.pomega) % (2*np.pi)
    return out

def reduce(out):
    a = out[:,:,0]
    p = np.rad2deg(np.unwrap(out[:,:,1],axis=0))
    reached = np.maximum.accumulate(p,axis=0)-np.minimum.accumulate(p,axis=0)>=360
    first = np.where(reached.any(axis=0),np.argmax(reached,axis=0)*SAMPLE,-1)
    # Share of sliding windows in which the unwrapped angle stays within LIMIT degrees.
    w = np.lib.stride_tricks.sliding_window_view(p,WINDOW//SAMPLE,axis=0)
    share = ((w.max(axis=-1)-w.min(axis=-1))<LIMIT).mean(axis=0)
    rows = [dict(offset_au=None if i==0 else float(OFFSETS[i-1]),a0_au=float(a[0,i]),
                 mean_a_au=float(a[:,i].mean()),first_360_yr=int(first[i]),
                 span_1Myr_deg=float(np.ptp(p[:1_000_000//SAMPLE+1,i])),
                 span_5Myr_deg=float(np.ptp(p[:,i])),window_share=float(share[i]))
            for i in range(a.shape[1])]
    return dict(rebound=rebound.__version__,years=YEARS,sample_yr=SAMPLE,step_yr=DT,
                window_yr=WINDOW,window_limit_deg=LIMIT,
                max_adjacent_deg=float(abs(np.diff(p,axis=0)).max()),
                never_reaches_360=int((first<0).sum()),orbits=rows)

if __name__ == '__main__':
    result = reduce(scan())
    (HERE/'scan.json').write_text(json.dumps(result,indent=1)+'\n')
    for r in result['orbits']:
        print('nominal' if r['offset_au'] is None else f"{r['offset_au']:+.2f}",
              f"{r['a0_au']:.3f} {r['mean_a_au']:.3f} {r['first_360_yr']:8d}"
              f" {r['span_1Myr_deg']:7.0f} {r['span_5Myr_deg']:8.0f} {r['window_share']:.2f}")
