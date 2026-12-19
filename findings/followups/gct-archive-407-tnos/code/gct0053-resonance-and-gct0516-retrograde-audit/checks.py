from orbit import *
def helio(x,jd):
    h=(x-state(10,jd).flatten()).reshape(2,3)@R
    s=simbase();s.add(x=h[0,0],y=h[0,1],z=h[0,2],vx=h[1,0],vy=h[1,1],vz=h[1,2])
    o=s.particles[1].orbit()
    return [o.a,o.e,np.degrees(o.inc),o.a*(1-o.e)]
def test(ID):
    z=np.load(ID+'.npz'); base=z['x'];epoch=float(z['ep'])
    r=rows(ID);t=Time([q[0].rstrip('Z') for q in r]);jd=t.tdb.jd;ob=obs(t)
    data=np.array([q[1:] for q in r]);ca=np.cos(np.deg2rad(data[:,1]))
    scale=np.array([20,20,20,.004,.004,.004])
    def rr(x):
        m=sky(integrate(x,epoch,jd),jd,ob)-data[:,:2];m[:,0]=(m[:,0]+180)%360-180
        return m*np.c_[ca,np.ones(len(ca))]*3600
    nights=np.array([q[0][:10] for q in r])
    result=[]
    for n in sorted(set(nights)):
        good=nights!=n
        res=least_squares(lambda x:(rr(x*scale)[good]/data[good,2:]).ravel(),base/scale,x_scale='jac',diff_step=2e-5,max_nfev=35)
        new=res.x*scale
        ex=np.linalg.norm(rr(new)[~good],axis=1)
        result.append(dict(night=n,n=int(np.sum(~good)),offsets=ex.tolist(),elements=helio(new,epoch)))
    json.dump(result,open(ID+'_holdout.json','w'),indent=2)
    print(ID, 'all',helio(base,epoch), 'holdout a/e/i/q', np.min([r['elements'] for r in result],axis=0),np.max([r['elements'] for r in result],axis=0), 'max offset',max(max(r['offsets']) for r in result),flush=True)
if __name__=='__main__':
    for ID in sys.argv[1:]:test(ID)
