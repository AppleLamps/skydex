#!/usr/bin/env python3
"""Independent audit of the 3.962-d transit candidate on TIC 375035131.

Uses none of the parent's code. Own detrending (least squares: stellar-rotation harmonics with
quadratic amplitude drift plus a broken B-spline), own box search (bls.c), and a null made by
cyclically shifting every sector by an independent random time. The shift keeps each sector's
correlated noise and destroys any sector-to-sector coherence. No transit is masked anywhere.

  python3 audit.py                 # download 41 SPOC 2-min files (~80 MB) and run the main tests (~5 min)
  python3 audit.py --reductions    # add TESS-SPOC, QLP, TARS, CDIPS, TGLC, eleanor-lite, T16
  python3 audit.py --comparison    # same ephemeris on 22 neighbouring 2-min stars (~1 GB streamed)
  python3 audit.py --nulls 200     # repeat the full blind search on N shuffles (~15 s each)
Needs numpy, scipy, astropy, requests and gcc. Cache directory: $AUDIT_CACHE or ./cache
"""
import argparse, csv, ctypes, glob, io, json, os, subprocess, sys, tempfile, time
import numpy as np, requests
from numpy.ctypeslib import ndpointer as nd
HERE=os.path.dirname(os.path.abspath(__file__)); CACHE=os.environ.get('AUDIT_CACHE','cache')
TIC='375035131'; BLS=(3.962088279,1328.724249,2.185980); FIT=(3.9620626,2560.94480,2.324)  # parent: discovery BLS; all-data fit (P d, T0 BTJD, hours)
from astropy.io import fits
from scipy.interpolate import BSpline
PROT=0.9281
def read_spoc(f,col='PDCSAP_FLUX'):
    with fits.open(f) as h:
        d=h[1].data; s=h[0].header['SECTOR']
        ok=(d['QUALITY']==0)&np.isfinite(d[col])&np.isfinite(d['TIME'])
        return s,np.array(d['TIME'][ok],float),np.array(d[col][ok],float)
def binit(t,f,w):
    """Bin to width w (d), median-clipped mean; returns t,f,n"""
    k=np.floor((t-t[0])/w).astype(np.int64); u,i,n=np.unique(k,return_inverse=True,return_counts=True)
    return np.bincount(i,t)/n,np.bincount(i,f)/n,n
def design(t,prot=PROT,nh=6,knot=0.6):
    """Columns for one contiguous sector: spline trend (knots broken at gaps>0.4 d) + harmonics x quadratic drift."""
    x=2*(t-t[0])/(t[-1]-t[0])-1; C=[]
    for k in range(1,nh+1):
        a=2*np.pi*k*t/prot
        for p in range(3): C+= [np.cos(a)*x**p,np.sin(a)*x**p]
    g=np.r_[0,np.where(np.diff(t)>0.4)[0]+1,len(t)]
    for a,b in zip(g[:-1],g[1:]):
        ts=t[a:b]; span=ts[-1]-ts[0]
        n=max(1,int(round(span/knot))) if len(ts)>8 else 0
        if n==0:
            c=np.zeros(len(t)); c[a:b]=1; C.append(c); continue
        kn=np.linspace(ts[0],ts[-1]+1e-9,n+1); kk=np.r_[[kn[0]]*3,kn,[kn[-1]]*3]
        B=BSpline.design_matrix(ts,kk,3).toarray()
        for j in range(B.shape[1]):
            c=np.zeros(len(t)); c[a:b]=B[:,j]; C.append(c)
    return np.array(C).T
def detrend(t,f,binw=10/1440.,knot=0.6,nh=6,prot=PROT,it=6):
    """median-normalise, bin to 10 min, fit, clip. Returns t, residual, sigma(MAD)"""
    f=f/np.median(f)
    if np.median(np.diff(t))<binw*0.7:
        # reject 2-min flare points/outliers against a running 10-min median first
        tb,fb,n=binit(t,f,binw); k=np.floor((t-t[0])/binw).astype(np.int64); _,i=np.unique(k,return_inverse=True)
        o=np.lexsort((f,i)); st=np.r_[0,np.cumsum(n)[:-1]]; med=f[o][st+n//2]; r=f-med[i]
        s=1.4826*np.median(np.abs(r)); ok=np.abs(r)<4*s
        tb,fb,n=binit(t[ok],f[ok],binw); m=n>=max(1,0.5*np.median(n)); t,f=tb[m],fb[m]
    A=design(t,prot,nh,knot); sc=np.sqrt((A**2).sum(0)); A=A[:,sc>1e-8]/sc[sc>1e-8]; ok=np.ones(len(t),bool)
    for _ in range(it):
        # tiny ridge for numerical stability
        M=A[ok]; c=np.linalg.solve(M.T@M+1e-6*np.eye(A.shape[1]),M.T@f[ok]); r=f-A@c
        s=1.4826*np.median(np.abs(r[ok]-np.median(r[ok]))); new=(r<3*s)&(r>-4*s)
        if (new==ok).all(): break
        ok=new
    r=r[ok]; 
    return t[ok],r-np.median(r),s
def stack(segs):
    """segs: list of (sector,t,r,s) -> arrays"""
    t=np.concatenate([x[1] for x in segs]); r=np.concatenate([x[2] for x in segs])
    w=np.concatenate([np.full(len(x[1]),1/x[3]**2) for x in segs]); k=np.concatenate([np.full(len(x[1]),i) for i,x in enumerate(segs)])
    return t,r,w,k
def depth(t,r,w,P,T0,dur_h,frac=0.8):
    ph=(t-T0+P/2)%P-P/2; m=np.abs(ph)<frac*dur_h/48
    W=w[m].sum(); return -(w[m]*r[m]).sum()/W*1e6,1e6/np.sqrt(W)
def roll_null(segs,P,T0,dur_h,n,seed,frac=0.8):
    """Independent random cyclic time shift per sector; box depth at the fixed ephemeris."""
    rng=np.random.default_rng(seed); h=frac*dur_h/48; num=np.zeros(n); den=np.zeros(n); g=10/1440.
    for s,t,r,sg in segs:
        span=t[-1]-t[0]+g; sh=rng.uniform(0,span,n)
        # in-box sums as a function of shift, tabulated on a 10-min grid
        ng=int(np.ceil(span/g)); grid=np.arange(ng)*g; N=np.empty(ng);D=np.empty(ng)
        for i,d in enumerate(grid):
            tt=t[0]+(t-t[0]+d)%span; ph=(tt-T0+P/2)%P-P/2; m=np.abs(ph)<h; N[i]=-r[m].sum()/sg**2; D[i]=m.sum()/sg**2
        j=np.minimum((sh/g).astype(int),ng-1); num+=N[j]; den+=D[j]
    return num/den*1e6

_so=os.path.join(tempfile.mkdtemp(),'bls.so')
subprocess.run(['gcc','-O3','-march=native','-ffast-math','-shared','-fPIC',os.path.join(HERE,'bls.c'),'-o',_so,'-lm'],check=True)
L=ctypes.CDLL(_so); D=ctypes.c_double
L.bls.argtypes=[nd(D)]*3+[ctypes.c_int]+[nd(D)]*2+[ctypes.c_int]+[nd(D)]*3
R,M=0.431,0.42   # TIC radius / parent mass-track value, sets only the box-duration grid
def grid(T,pmin=0.5,pmax=40.,os=1.6):
    P=[pmin]
    while P[-1]<pmax: P.append(P[-1]*(1+0.0758*R*M**(-1/3)*P[-1]**(1/3)/(os*T)))
    P=np.array(P)[::-1].copy(); return 1/P,0.0758*R*M**(-1/3)*P**(1/3)
def run(segs,f,tc,top=1):
    ts,rs,ws=[],[],[]
    for s,t,r,sg in segs:
        tb,rb,n=binit(t,r,30/1440.); ts.append(tb);rs.append(rb);ws.append(n/sg**2)
    t,r,w=map(np.concatenate,(ts,rs,ws)); t=t-T00; a=[np.empty(len(f)) for _ in range(3)]
    L.bls(t,r,w,len(t),f,tc,len(f),*a); return a
T00=1300.
def sde(s):
    from scipy.ndimage import median_filter
    n=2001; x=s[:: max(1,len(s)//40000)]; m=max(101,n//max(1,len(s)//40000)|1)
    med=median_filter(x,m); mad=1.4826*median_filter(np.abs(x-med),m); g=1.4826*np.median(np.abs(x-med))
    i=np.arange(len(s))/max(1,len(s)//40000); j=np.arange(len(x)); return (s-np.interp(i,j,med))/np.interp(i,j,np.maximum(mad,g/2))
def peaks(f,a,n=5):
    S=sde(a[0]); o=[]; u=S.copy(); P=1/f
    for _ in range(n):
        i=np.argmax(u); o.append(dict(P=P[i],SDE=S[i],SNR=a[0][i],T0=a[1][i]+T00,dur_h=a[2][i]*24)); u[np.abs(P/P[i]-1)<0.005]=-9
    return o
def rolled(segs,rng):
    o=[]
    for s,t,r,sg in segs:
        sp=t[-1]-t[0]+10/1440; tt=t[0]+(t-t[0]+rng.uniform(0,sp))%sp; i=np.argsort(tt); o.append((s,tt[i],r[i],sg))
    return o

def invoke(service,params):
    for z in range(6):
        try:
            return requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(dict(service=service,params=params,format='json',pagesize=50000,page=1))},timeout=300).json()['data']
        except Exception: time.sleep(4*(z+1))
    raise RuntimeError('MAST query failed')
def fetch(uri):
    fn=os.path.join(CACHE,os.path.basename(uri)); os.makedirs(CACHE,exist_ok=True)
    if os.path.exists(fn): return fn
    for z in range(6):
        try:
            r=requests.get('https://mast.stsci.edu/api/v0.1/Download/file',params={'uri':uri},timeout=120)
            if r.status_code==200:
                open(fn,'wb').write(r.content); return fn
        except Exception: pass
        time.sleep(3*(z+1))
    raise RuntimeError('download failed: '+uri)
def products():
    d=invoke('Mast.Caom.Filtered',{'columns':'provenance_name,sequence_number,dataproduct_type,dataURL','filters':[{'paramName':'target_name','values':[TIC,'TIC '+TIC]},{'paramName':'obs_collection','values':['TESS','HLSP']}]})
    o={}
    for x in d:
        u=x['dataURL'] or ''
        if x['dataproduct_type']=='timeseries' and (x['provenance_name']!='SPOC' or u.endswith('s_lc.fits')): o.setdefault(x['provenance_name'],{})[x['sequence_number']]=u
    return o
def summarise(S,E,n,seed):
    t,r,w,_=stack(S); d,e=depth(t,r,w,*E); N=roll_null(S,*E,n,seed)
    return dict(n_sectors=len(S),depth_ppm=round(d,1),white_ppm=round(e,1),null_mean_ppm=round(float(N.mean()),1),null_std_ppm=round(float(N.std()),1),null_max_ppm=round(float(N.max()),1),z=round(float((d-N.mean())/N.std()),2),p=float((np.sum(N>=d)+1)/(n+1)))
def events(segs,P,T0,dur):
    t,r,w,k=stack(segs); h=.8*dur/48
    def ev(T):
        E=np.round((t-T)/P).astype(int); m=np.abs(t-T-E*P)<h; u,i,n=np.unique(E[m],return_inverse=True,return_counts=True)
        W=np.bincount(i,w[m]); d=-np.bincount(i,w[m]*r[m])/W*1e6; g=n>=6; return u[g],d[g],W[g]
    wm=lambda d,W:float((d*W).sum()/W.sum()); u,d,W=ev(T0); mean=wm(d,W)
    def rot(T,u,d,W): # chi2 of depth in four stellar-rotation-phase quadrants
        q=((((T+u*P)/PROT)%1)*4).astype(int); mm=wm(d,W); return sum((wm(d[q==j],W[q==j])-mm)**2*W[q==j].sum()/1e12 for j in range(4))
    oe=lambda u,d,W:wm(d[u%2==1],W[u%2==1])-wm(d[u%2==0],W[u%2==0])
    off=np.linspace(.06,.94,200); off=off[abs(off-.5)>.03]; N=[]
    for o in off:
        a=ev(T0+o*P); N.append(((a[1]>0).mean(),np.median(a[1]),wm(*a[1:]),oe(*a),rot(T0+o*P,*a)))
    N=np.array(N); c=np.argsort(-d*W); q=((((T0+u*P)/PROT)%1)*4).astype(int); ix=np.arange(len(segs)); E=np.round((t-T0)/P); m=np.abs(t-T0-E*P)<h
    jk=[-(w[m&(k!=i)]*r[m&(k!=i)]).sum()/w[m&(k!=i)].sum()*1e6 for i in ix]
    with open('events.csv','w') as f:
        f.write('epoch,t_mid_btjd,depth_ppm,white_ppm,rotation_phase\n')
        for a,b,e in zip(u,d,W): f.write(f'{a},{T0+a*P:.5f},{b:.0f},{1e6/np.sqrt(e):.0f},{((T0+a*P)/PROT)%1:.3f}\n')
    return dict(n_events=len(u),fraction_positive=float((d>0).mean()),fraction_positive_shifted_mean_std_max=[float(N[:,0].mean()),float(N[:,0].std()),float(N[:,0].max())],median_event_ppm=float(np.median(d)),
        deepest_shifted_phase_ppm=float(N[:,2].max()),depth_without_10_deepest_events=wm(d[c[10:]],W[c[10:]]),leave_one_sector_out=[min(jk),max(jk)],odd_minus_even=[oe(u,d,W),float(N[:,3].std())],
        rotation_quadrants_ppm=[[wm(d[q==j],W[q==j]),float(1e6/np.sqrt(W[q==j].sum()))] for j in range(4)],rotation_chi2=rot(T0,u,d,W),rotation_chi2_fraction_of_shifted_phases_larger=float((N[:,4]>=rot(T0,u,d,W)).mean()))
def trap(x,D): return np.clip((D/48-np.abs(x))/(D/48-2.08/48),0,1)
def timing(segs):
    P,T0,D_=FIT; t,r,w,_=stack(segs); ph=(t-T0+P/2)%P-P/2; n=np.abs(ph)<.35; t,r,w=t[n],r[n],w[n]; A=np.arange(-.06,.0601,.002); B=np.arange(-1.2e-4,1.21e-4,6e-6); Z=np.zeros((len(A),len(B)))
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            q=trap((t-T0-a+(P+b)/2)%(P+b)-(P+b)/2,D_); k=-(w*q*r).sum()/(w*q*q).sum(); Z[i,j]=k*k*(w*q*q).sum() if k>0 else 0
    X=np.exp((Z-Z.max())/2/1.15); X/=X.sum(); a=(X.sum(1)*A).sum(); b=(X.sum(0)*B).sum()
    return dict(P=P+b,P_err=float(np.sqrt((X.sum(0)*(B-b)**2).sum())),T0=T0+a,T0_err=float(np.sqrt((X.sum(1)*(A-a)**2).sum())))
def injection(raw,segs):
    P,T0,D_=FIT; o=[]
    for x in (.15,.22,.38,.62,.71,.85):
        S=[(s,)+detrend(t,f*(1-1225e-6*trap((t-T0-x*P+P/2)%P-P/2,D_))) for s,t,f in raw]; o.append(depth(*stack(S)[:3],P,T0+x*P,D_)[0]-depth(*stack(segs)[:3],P,T0+x*P,D_)[0])
    return dict(injected_mid_depth_ppm=1225,recovered_box_depth_ppm=float(np.mean(o)),scatter=float(np.std(o)))
def generic(p,f,s):
    with fits.open(f) as h:
        d=h[1].data; N=d.names; mag=lambda c:10**(-.4*(d[c]-np.nanmedian(d[c]))); q=None
        if p=='TESS-SPOC': t,x,q=d['TIME'],d['PDCSAP_FLUX'],d['QUALITY']
        elif p=='QLP': t,x,q=d['TIME'],d['SAP_FLUX'],d['QUALITY']
        elif p=='TARS': t,x=d['TIME'],d['FLUX']
        elif p=='TGLC': t,x,q=d['time'],d['cal_aper_flux'],(d['TESS_flags']!=0)|(d['TGLC_flags']!=0)
        elif p in('CDIPS','T16'): t,x=d['TMID_BJD'],mag('IRM2')
        else: t,x,q=d['TIME'],d['CORR_FLUX'],d['QUALITY']
        t=np.array(t,float); x=np.array(x,float); t=t-2457000 if np.nanmedian(t)>2.4e6 else t; ok=np.isfinite(t)&np.isfinite(x)&(t>1000)
        if q is not None: ok&=(np.array(q)==0)
    i=np.argsort(t[ok]); return t[ok][i],x[ok][i]
def rotation(t,x):
    x=x/np.median(x); i=np.abs(x-1)<.2; t,x=t[i],x[i]; a=2*np.pi*t/PROT; z=t-t.mean(); Q=np.c_[np.ones_like(t),z,z*z,np.cos(a),np.sin(a),np.cos(2*a),np.sin(2*a)]
    c=np.linalg.lstsq(Q,x,rcond=None)[0]; g=np.abs(x-Q@c)<3*(x-Q@c).std(); return np.linalg.lstsq(Q[g],x[g],rcond=None)[0][3:]
def reductions(pr,raw,segs):
    S0={x[0]:x for x in segs}; RT={s:rotation(t,f) for s,t,f in raw}; o=[]
    for p in ('TESS-SPOC','QLP','TARS','CDIPS','TGLC','GSFC-ELEANOR-LITE','T16'):
        S=[];q=[]
        for s in sorted(pr[p]):
            t,x=generic(p,fetch(pr[p][s]),s)
            if len(t)<300 or s not in S0: continue
            S.append((s,)+detrend(t,x)); c=rotation(t,x); q.append((c@RT[s])/(RT[s]@RT[s]))
        m=summarise(S,FIT,50000,5); m0=summarise([S0[x[0]] for x in S],FIT,50000,5); m.update(reduction=p,spoc_2min_same_sectors_ppm=m0['depth_ppm'],spoc_2min_null_std=m0['null_std_ppm'],rotation_amplitude_vs_spoc=round(float(np.median(q)),2)); o.append(m); print(m,flush=True)
    with open('reductions.csv','w') as f: w=csv.DictWriter(f,o[0].keys()); w.writeheader(); w.writerows(o)
def comparison():
    d=invoke('Mast.Caom.Filtered.Position',{'columns':'target_name,sequence_number,dataURL','position':'99.647292, -62.560469, 1.5','filters':[{'paramName':'provenance_name','values':['SPOC']},{'paramName':'dataproduct_type','values':['timeseries']},{'paramName':'obs_collection','values':['TESS']}]}); T={}
    mine=set(products()['SPOC'])
    for x in d:
        if x['dataURL'] and x['dataURL'].endswith('s_lc.fits') and x['sequence_number'] in mine: T.setdefault(x['target_name'],{})[x['sequence_number']]=x['dataURL']
    ids=[k for k,v in T.items() if len(v)>=25 and k!=TIC]; q=invoke('Mast.Catalogs.Filtered.Tic',{'columns':'ID,Tmag,Teff','filters':[{'paramName':'ID','values':ids}]}); o=[]
    for x in q:
        if not x['Tmag'] or x['Tmag']<=10.8: continue
        S=[]
        for s,u in sorted(T[str(x['ID'])].items()):
            f=fetch(u); a,t,y=read_spoc(f); S.append((a,)+detrend(t,y)); os.remove(f)
        m=summarise(S,FIT,20000,3); m.update(tic=x['ID'],tmag=x['Tmag'],teff=x['Teff']); o.append(m); print(m,flush=True)
    with open('comparison.csv','w') as f: w=csv.DictWriter(f,o[0].keys()); w.writeheader(); w.writerows(o)
def main():
    a=argparse.ArgumentParser(); a.add_argument('--reductions',action='store_true'); a.add_argument('--comparison',action='store_true'); a.add_argument('--nulls',type=int,default=0); a.add_argument('--seed',type=int,default=21); a=a.parse_args()
    if a.comparison: return comparison()
    pr=products(); raw=[read_spoc(fetch(u)) for s,u in sorted(pr['SPOC'].items())]; segs=[(s,)+detrend(t,f) for s,t,f in raw]
    if a.reductions: return reductions(pr,raw,segs)
    IN=[x for x in segs if x[0]<87]; OUT=[x for x in segs if x[0]>=87]; span=lambda S:grid(S[-1][1][-1]-S[0][1][0])
    if a.nulls:
        rng=np.random.default_rng(a.seed)
        for nm,S in (('S87-98',OUT),('S1-69',IN)):
            f,tc=span(S); s=run(S,f,tc)[0]; r0=(s.max(),sde(s).max()); N=[]
            for _ in range(a.nulls): s=run(rolled(S,rng),f,tc)[0]; N.append((s.max(),sde(s).max()))
            N=np.array(N); print(nm,'real SNR, SDE',r0,'shuffles reaching them',(N[:,0]>=r0[0]).sum(),(N[:,1]>=r0[1]).sum(),'of',a.nulls,'null maxima',N.max(0))
        return
    res=dict(held_out_S87_98_at_discovery_ephemeris=summarise(OUT,BLS,200000,1),all_41_sectors=summarise(segs,FIT,200000,1),phase_half=summarise(segs,(FIT[0],FIT[1]+FIT[0]/2,FIT[2]),200000,1))
    for nm,lo,hi in (('S1_13',1,13),('S27_39',27,39),('S62_69',62,69),('S87_98',87,98)): res['season_'+nm]=summarise([x for x in segs if lo<=x[0]<=hi],FIT,20000,7)
    for nm,S in (('S1_69',IN),('S87_98',OUT)):
        f,tc=span(S)
        for lab,q in (('',S),('_inverted',[(x,y,-z,s) for x,y,z,s in S])): res['blind_search_'+nm+lab]=[{k:round(float(v),5) for k,v in p.items()} for p in peaks(f,run(q,f,tc),3)]
    res['events']=events(segs,*FIT); res['timing']=timing(segs); res['injection']=injection(raw,segs); json.dump(res,open('results.json','w'),indent=1); print(json.dumps(res,indent=1))
if __name__=='__main__': main()
