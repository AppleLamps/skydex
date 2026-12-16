"""Reduce the cached trajectories, write a small diagnostic table and plot."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from integrate import CACHE, HERE, SAMPLE, SPAN, PREV, kernel, AU, T0
from controls import mixed, O, Time

def series(tag):
    return np.load(CACHE/(tag+'.npy'))

def angles(raw):
    return np.rad2deg(np.unwrap(raw,axis=0))

def first_span(p,dt):
    # Time from epoch when the sampled continuous range first reaches a turn.
    reached = np.maximum.accumulate(p,axis=0)-np.minimum.accumulate(p,axis=0)>=360
    return np.where(reached.any(axis=0),np.argmax(reached,axis=0)*dt,-1)

def extrema(v):
    return [float(np.min(v)),float(np.max(v))]

def audit_angles(raw,dt):
    p = angles(raw)
    first = first_span(p,dt)
    return dict(n=len(first),span_deg=extrema(np.ptp(p,axis=0)),
                range_under_340=int((np.ptp(p,axis=0)<340).sum()),
                reaches_360=int((first>=0).sum()),first_360_yr=first.tolist(),
                max_adjacent_deg=float(abs(np.diff(p,axis=0)).max()))

def ensemble(tag):
    blocks = [series(tag+str(g)) for g in range(3)]
    for b in blocks:
        assert b.shape==(SPAN//SAMPLE+1,17,5)
        assert np.allclose(b[:,0],blocks[0][:,0],rtol=1e-9,atol=1e-9)
    return np.concatenate([blocks[0],blocks[1][:,1:],blocks[2][:,1:]],axis=1)

def dynamics(x):
    a,q = x[:,:,0],x[:,:,1]
    frac = np.ptp(a,axis=0)/a[0]
    return dict(a_au=extrema(a),q_au=extrema(q),max_fraction=float(frac.max()),
                scattering_count=int((frac>=.015).sum()),fractions=frac.tolist())

def replay_summary(tag):
    d = json.loads((CACHE/tag/'dyn_class.json').read_text())
    v = d['resonances']['23:3']
    return dict(ranges=v['angle_range_deg'],under_340=sum(v['librating']),
                frac_max=max(d['da_frac']),scatter=sum(d['scattering']))

def summary():
    res = {}
    k = kernel()
    dr,dv = np.array(O.bary_body('neptune',Time(T0,format='jd',scale='tdb')))*AU - k[0,8].compute_and_differentiate(T0)
    k.close()
    res['neptune'] = dict(position_diff_km=float(np.linalg.norm(dr)),velocity_diff_m_s=float(np.linalg.norm(dv)/86.4))
    for name in ('builtin','onlyN','exceptN','de'):
        x = series(name+'25')
        y = series(name+'1')
        res[name] = dict(neptune_jacobi_a=mixed(name,False).orbits()[3].a,
                         jacobi_1M=audit_angles(x[:,:,0],500),
                         helio_1M=audit_angles(x[:,:,1],500),
                         nominal_10M_helio_covered_deg=360-float(np.diff(np.sort(
                             np.rad2deg(y[:,0,1])),append=np.rad2deg(y[:,0,1]).min()+360).max()))
    res['refit_1M_helio'] = audit_angles(series('refit'),500)
    ias = series('ias1')
    res['IAS15_Jacobi'] = audit_angles(ias[:,:,0],100)
    res['IAS15_helio'] = audit_angles(ias[:,:,1],100)
    res['WHFast_IAS15_max_deg_350k'] = float(abs(angles(ias[::5,0,0])-angles(series('future3')[:701,0,2])).max())
    for tag in ('past','future'):
        x = ensemble(tag)
        y = series(tag+'3')
        # Additional inclination harmonics. omega is the argument of perihelion.
        harmonics = []
        for k in range(11):
            h = audit_angles(x[:2001,:,2]+2*k*x[:2001,:,3],SAMPLE)
            harmonics.append(dict(k=k,span_deg=h['span_deg'],reaches_360=h['reaches_360'],
                                  max_step_deg=h['max_adjacent_deg']))
        res[tag] = dict(harmonics_1Myr=harmonics,first_Myr=audit_angles(x[:2001,:,2],SAMPLE),
                        first_10Myr=dynamics(x[:20001]),full_20Myr=dynamics(x),
                        nominal_quarter_step=audit_angles(y[:2001,:1,2],SAMPLE),
                        detuned_quarter_step=audit_angles(y[:2001,1:,2],SAMPLE),
                        full_max_step_deg=float(abs(np.diff(angles(x[:,:,2]),axis=0)).max()))
    for tag in ('builtin','jpl'):
        res['replay_'+tag] = replay_summary(tag)
    published = json.loads((PREV/'dyn_class.json').read_text())['resonances']['23:3']
    res['published'] = dict(under_340=sum(published['librating']),ranges=published['angle_range_deg'])
    return res

def plot(res):
    ink,blue,ochre,grid = '#132d43','#075794','#ad4a07','#dae4eb'
    plt.rcParams.update({'font.size':10.5,'axes.labelcolor':ink,'axes.titlecolor':ink,
                         'text.color':ink,'xtick.color':ink,'ytick.color':ink,
                         'axes.spines.right':False,'axes.spines.top':False,
                         'axes.edgecolor':'#9aafbe','axes.titleweight':'bold'})
    fig = plt.figure(figsize=(11.6,7.7))
    gs = fig.add_gridspec(2,2,left=.093,right=.966,top=.822,bottom=.113,
                          height_ratios=[1.3,1],hspace=.61,wspace=.29)
    ax,b,c = fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])
    fig.text(.045,.936,'2022 TW58   /   Testing the 23:3 resonance with Neptune',fontsize=19,weight='bold')
    fig.text(.046,.895,'The critical angle oscillates near the present epoch, then spans multiple turns in both time directions.',fontsize=11.8)
    for p in (ax,b,c):
        p.grid(axis='y',color=grid,lw=.75)
        p.set_axisbelow(True)
    ax.set_title('A    The nominal orbit and 48 covariance clones',loc='left',pad=9)
    x = np.concatenate([ensemble('past')[300:0:-1],ensemble('future')[:701]])
    t = np.arange(-300,701)*.5
    phi = angles(x[:,:,2])/360
    phi -= np.round(phi[300]-.66)
    ax.plot(t,phi[:,1:],color='#8baabe',alpha=.44,lw=.72)
    ax.plot(t,phi[:,0],color=blue,lw=2.3,label='DE440s nominal')
    ax.axvline(0,ymax=.82,color=ink,ls=':',lw=1.2)
    ax.text(4,2.95,'2026',size=10)
    ax.plot(t[300:],angles(series('builtin1')[:701,0,0])/360,color=ochre,lw=1.8,ls='--',label='Built-in nominal (forward)')
    ax.set(xlim=(-150,350),ylabel='Unwrapped angle (turns)',xlabel='Thousands of years from the fit epoch')
    ax.legend(loc='upper left',frameon=False,ncol=2,fontsize=9.6)
    b.set_title('B    Earlier script, years 5–10 million',loc='left',pad=10)
    for idx,(tag,col,mark) in enumerate([('builtin',ochre,'s'),('jpl',blue,'o')]):
        a = np.array(res['replay_'+tag]['ranges'])
        b.scatter(np.arange(len(a)),a,c=col,s=20,marker=mark,zorder=4)
    b.axhline(340,color=ink,ls=':',lw=1.3)
    b.text(24,328,'340° cutoff',ha='right',va='top',size=9)
    b.text(0,311,'DE440s',color=blue,weight='bold',size=10)
    b.text(0,256,'Built-in',color=ochre,weight='bold',size=10)
    b.set(xlim=(-1,25),ylim=(145,374),ylabel='Occupied arc (degrees)',xlabel='Orbit index  (0 = nominal)',xticks=[0,6,12,18,24])
    c.set_title('C    Orbital size over 10 million years',loc='left',pad=10)
    for tag,col,mark in [('future',blue,'o'),('past',ochre,'+')]:
        vals = res[tag]['first_10Myr']['fractions']
        c.scatter(np.arange(49),vals,label=tag.title(),marker=mark,s=20,c=col)
    c.axhline(.015,color=ink,ls=':',lw=1.3)
    c.text(48,.0144,'1.5% scattering cutoff',ha='right',va='top',size=9)
    c.set(xlim=(-2,50),ylim=(0,.0165),xlabel='Orbit index  (0 = nominal)',ylabel='Range of a / initial a',xticks=[0,12,24,36,48])
    c.yaxis.set_major_formatter(PercentFormatter(1,decimals=1))
    c.legend(loc='lower left',ncol=2,frameon=False,fontsize=9)
    fig.text(.046,.022,'A and C use the independent DE440s ensemble. B repeats the original 25-orbit test with each planetary initialization.',size=9.5)
    dst = HERE.parents[1]/'assets'/HERE.name/'resonance.png'
    dst.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(dst,dpi=140,pil_kwargs={'optimize':True})
    plt.close(fig)
    from PIL import Image
    with Image.open(dst) as im:
        image = im.convert('RGB').quantize(colors=192, dither=Image.Dither.NONE)
    image.save(dst,optimize=True)

if __name__=='__main__':
    result = summary()
    (HERE/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    plot(result)
