"""Replay the published frequency in ESA Gaia DR4 observations; NumPy + Astropy."""
import csv, hashlib, json
from pathlib import Path
import numpy as np
from astropy.time import Time

ROOT=Path(__file__).resolve().parent
source=ROOT/'gaia-g-transits.csv'
receipt=json.loads((ROOT/'audit-summary.json').read_text())
assert hashlib.sha256(source.read_bytes()).hexdigest()==receipt['extract_csv_sha256']
frequency=receipt['frequency_cpd']
target=2845218578639288576
groups={}
for row in csv.DictReader(source.open()):
    try:
        a,b=float(row['g_obs_time']),float(row['g_flux'])
        if np.isfinite(a+b) and b>0 and int(row['g_n_obs'])>=5:
            groups.setdefault(int(row['source_id']),[]).append((a,b))
    except (ValueError, TypeError):
        pass

def fit(t,y,seasonal=False,block=1,seed=17):
    phase=2*np.pi*frequency*(t-2459000.5)
    x=np.column_stack((np.cos(phase),np.sin(phase)))
    if seasonal:
        year=np.digitize(t,np.arange(2456800,2459201,182.625))
    else:
        year=np.zeros(len(t),int)
    yc=y.copy()
    for k in np.unique(year):
        take=year==k
        yc[take]-=yc[take].mean()
        x[take]-=x[take].mean(axis=0)
    b=np.linalg.lstsq(x,yc,rcond=None)[0]
    model=x@b
    residual=yc-model
    _,day=np.unique(np.floor(t),return_inverse=True)
    Xinv=np.linalg.pinv(x)
    S=np.stack([np.bincount(day,weights=q*residual) for q in Xinv])
    v=np.linalg.norm(b)
    error=np.linalg.norm(b@S)/v
    _,grp=np.unique(np.floor((t-t.min())/block),return_inverse=True)
    q=np.linalg.qr(x)[0]
    obs=np.linalg.norm(q.T@yc)**2
    V=np.stack([np.bincount(grp,weights=qj*yc) for qj in q.T])
    sign=np.random.default_rng(seed).choice((-1.,1.),size=(20_000,V.shape[1]))
    exceed=np.count_nonzero(np.sum((sign@V.T)**2,axis=1)>=obs)
    return 100*v,100*error,exceed

for ident,rows in groups.items():
    t,flux=np.array(rows).T
    t=Time(t+2455197.5,format='jd',scale='tcb').tdb.jd
    y=flux/np.median(flux)-1
    keep=abs(y-np.median(y))<6*1.4826*np.median(abs(y-np.median(y)))
    normal=fit(t[keep],y[keep],seasonal=True)
    print(f"{ident} n={keep.sum()} seasonal {normal[0]:.3f} +/- {normal[1]:.3f}%")
    if ident==target:
        assert keep.sum()==73 and abs(normal[0]-1.632)<.002
        earlier=t<2458246.5
        pre=fit(t[earlier],y[earlier])
        assert sum(earlier)==49 and abs(pre[0]-1.674)<.002
        print(f"Pre-ZTF n={sum(earlier)} {pre[0]:.3f} +/- {pre[1]:.3f}%; {pre[2]} of 20000 nulls exceed")
        for k in (1,7,30,60):
            full=fit(t,y,block=k)
            print(f"Full no-clip, {k}-day blocks: {full[0]:.3f} +/- {full[1]:.3f}%; {full[2]} of 20000 nulls exceed")
            assert full[2]==0
