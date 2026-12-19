from orbit import *
from pathlib import Path
def setup(epoch):
    s=rebound.Simulation(); s.units=('yr','AU','Msun');s.G=GM[0]*365.25**2
    # Giants only; terrestrial masses and momenta incorporated into central particle.
    yy=[state(j,epoch).reshape(2,3) for j in [10,1,2,3,4,5,6,7,8]]
    cent=np.average(yy[:5],axis=0,weights=GM[:5])
    def add(y,m=0):
        p,v=y@R
        s.add(m=m,x=p[0],y=p[1],z=p[2],vx=v[0]*365.25,vy=v[1]*365.25,vz=v[2]*365.25)
    add(cent,GM[:5].sum()/GM[0]) if not s.N else None
    if s.N==1:
        p,v=cent@R
        ss=s.particles[0];ss.m=GM[:5].sum()/GM[0];ss.xyz=p;ss.vxyz=v*365.25
    for y,m in zip(yy[5:],GM[5:]):add(y,m/GM[0])
    return s,add
def run(year,dt,seed=42,n=12):
    z=np.load('GCT0053.npz');x=z['x'];cov=z['cov'];ep=float(z['ep'])
    rng=np.random.default_rng(seed)
    u=np.linalg.cholesky(cov)
    draws=np.vstack([x,x+rng.normal(size=(n,6))@u.T])
    s,add=setup(ep)
    for w in draws:add(w.reshape(2,3))
    o=s.particles[5].orbit(primary=s.particles[0]);p=o.a
    # Circulation control, change only osculating semimajor axis.
    s.add(a=p+3,e=o.e,inc=o.inc,Omega=o.Omega,omega=o.omega,M=o.M,primary=s.particles[0])
    s.N_active=5;s.move_to_com();s.integrator='whfast';s.dt=dt
    print('init a',[(j,s.particles[j].orbit(primary=s.particles[0]).a) for j in range(5,s.N)],flush=True)
    E=s.energy(); out=[]; selfa=[]
    for time in range(0,year+1,200):
        s.integrate(time,exact_finish_time=0)
        c=s.com()
        N=s.particles[4].orbit(primary=c)
        oo=[s.particles[j].orbit(primary=c) for j in range(5,s.N)]
        out.append([(7*o.l-2*N.l-(5-2*k)*o.pomega-2*k*o.Omega)%(2*np.pi) for o in oo for k in range(3)])
        selfa.append([o.a for o in oo])
    print('relative energy error',abs((s.energy()-E)/E),flush=True)
    a,b=np.rad2deg(np.asarray(out).reshape(-1,n+2,3)),np.asarray(selfa)
    f='res_%s_%s'%(year,dt)
    np.savez(f+'.npz',phi=a,a=b,year=np.arange(len(a))*200)
    # Measure circulation and span in 0.1-Myr windows, using unwrapped angles.
    B=500
    for k in range(3):
        winding=np.unwrap(a[:,:,k],axis=0,period=360)
        span=np.array([np.ptp(winding[j:j+B],axis=0) for j in range(0,len(a)-B+1,B)])
        print('angle',k,'fraction windows span <360:',np.round(np.mean(span<360,axis=0),3),'total turns',np.round((winding[-1]-winding[0])/360,2),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),n=int(sys.argv[3]))
