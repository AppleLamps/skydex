import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json,sys
def draw(filename):
    d=np.load(filename); t=d['year']/1e6;a=d['phi'][:,:,0]
    bounds=json.load(open('GCT0516_holdout.json'))
    fig,ax=plt.subplots(3,1,figsize=(9,8),layout='constrained',gridspec_kw={'height_ratios':[1.1,1,1]})
    fig.suptitle('GCT survey: independent orbit checks',fontweight='bold',fontsize=16)
    step=500
    z=a[:len(a)//step*step,:-1].reshape(-1,step,a.shape[1]-1)
    tt=t[:len(z)*step:step]
    ax[0].fill_between(tt,z.min(axis=(1,2)),z.max(axis=(1,2)),color='#a4a4a4',alpha=.38,label='Range per 100,000 years')
    ax[0].plot(t[::50],np.full_like(t[::50],180),ls=':',color='#555',lw=1)
    ax[0].set(ylabel='7:2 angle (°)',xlabel='Integration time (Myr)',ylim=(0,360));ax[0].set_yticks([0,90,180,270,360])
    ax[0].text(.01,1.06,'A   GCT0053 oscillates around 180°',transform=ax[0].transAxes,fontweight='bold')
    ax[0].legend(frameon=False,loc='upper right')
    ins=ax[0].inset_axes([.08,.20,.34,.57])
    show=t<=.18
    ins.plot(t[show]*1e3,a[show,0],color='black',lw=.8)
    ins.set(xlim=(0,180),ylim=(0,360),xticks=[0,90,180],yticks=[90,270],xlabel='First 180,000 years')
    ins.tick_params(labelsize=7);ins.xaxis.label.set_size(7)
    mask=t<=.015
    for j,label,linestyle in [(0,'GCT0053','-'),(-1,'Control: +3 AU','--')]:
        ph=np.unwrap(a[mask,j],period=360);ax[1].plot(t[mask]*1000,(ph-ph[0])/360,ls=linestyle,color=('black' if j==0 else '#686868'),label=label)
    ax[1].set(xlabel='Integration time (thousand years)',ylabel='Angle change (turns)');ax[1].legend(frameon=False);ax[1].text(.01,1.06,'B   The nonresonant control keeps turning',transform=ax[1].transAxes,fontweight='bold')
    ii=[x['elements'][2] for x in bounds]; mx=[max(x['offsets']) for x in bounds]; ix=np.arange(1,len(ii)+1)
    ax[2].plot(ix,mx,'ko',label='Largest miss that night')
    ax[2].set(xlabel='Withheld DECam night',ylabel='Prediction miss (″)',ylim=(0,.36),xticks=ix)
    ax[2].text(.01,1.06,f'C   GCT0516 stays retrograde: i = {min(ii):.2f}–{max(ii):.2f}°',transform=ax[2].transAxes,fontweight='bold')
    for aa in ax:aa.grid(alpha=.2);aa.spines[['right','top']].set_visible(False)
    fig.savefig('gct-diagnostics.webp',dpi=160,pil_kwargs={'quality':80})
if __name__=='__main__':draw(sys.argv[1])
