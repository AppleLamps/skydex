import csv,numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from pathlib import Path
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from collections import defaultdict
rows=list(csv.DictReader(open('forced.csv')))
maps=defaultdict(list)
sigs=[0,.65,1.15,1.7,2.3]
Y,X=np.mgrid[-60:61,-60:61]; rr=np.hypot(X,Y)
for q in rows:
 tag=q['tag']; ph=Path('refs')/(tag+'.fits')
 if not ph.exists():print('missing',tag);continue
 h=fits.getheader('warps/'+q['file']); im=fits.getdata('warps/'+q['file']).astype(float)
 ref=fits.getdata(ph).astype(float); rw=WCS(fits.getheader(ph)); w=WCS(h)
 x,y=map(float,w.all_world2pix(float(q['pred_ra']),float(q['pred_dec']),0))
 yy,xx=np.indices(im.shape); a,b=w.all_pix2world(xx,yy,0); sx,sy=rw.all_world2pix(a,b,0)
 # Resample the static reference into the native warp grid. Keep the native science pixels.
 ref=map_coordinates(ref,[sy,sx],order=1,cval=np.nan); good=np.isfinite(ref)&np.isfinite(im)
 R=np.hypot(xx-x,yy-y); noise=1.4826*np.nanmedian(abs(im[good&(R>15)]-np.nanmedian(im[good&(R>15)])))
 vb=np.isfinite(ref); refm=np.nanmedian(ref); done=[]
 for s in sigs:
  v=gaussian_filter(vb.astype(float),s)
  m=(v>.997)&good
  tpl=gaussian_filter(np.where(vb,ref-refm,0),s)/np.maximum(v,1e-6)
  gy,gx=np.gradient(tpl)
  a=np.stack([tpl,gx,gy,np.ones_like(tpl),(xx-x)/90,(yy-y)/90],axis=-1)
  m&=(R>16)&(R<78)
  # Disjoint blocks for fitting and scoring, with the candidate masked in both sets.
  tr=m&(((xx//10+yy//10)%3)!=0);va=m&~tr
  if min(tr.sum(),va.sum())<150:continue
  A=a[tr];f=im[tr]
  lam=least_squares(lambda p:(A@p-f)/noise,np.linalg.lstsq(A,f,rcond=None)[0],loss='soft_l1',f_scale=3).x
  d=im-a@lam
  # Avoid choosing the kernel by looking at the object.
  score=np.mean(np.minimum((d[va]/noise)**2,36))
  done.append((score,s,d,(v>.997)&good,va))
 if not done:continue
 score,s,d,valid,va=min(done,key=lambda z:z[0])
 p=float(q['psf_sigpix'])
 wt=gaussian_filter(valid.astype(float),p); matched=gaussian_filter(np.where(valid,d,0),p)/np.maximum(wt,1e-6)
 ann=(R>14)&(R<65)&(wt>.99)
 med=np.median(matched[ann]); mad=1.4826*np.median(abs(matched[ann]-med))
 ne=(matched-med)/mad
 z=map_coordinates(ne,[Y+y,X+x],order=1,cval=np.nan)
 n=map_coordinates(wt,[Y+y,X+x],order=1,cval=0);z[n<.99]=np.nan
 raw=map_coordinates(d,[Y+y,X+x],order=1,cval=np.nan)
 raw[map_coordinates(valid.astype(float),[Y+y,X+x],order=1,cval=0)<.999]=np.nan
 print(tag,'smooth',s,'holdout score',round(score,3),'finite central',np.isfinite(z[60,60]),'forced',round(z[60,60],2),'at common offset',round(z[58,60],2),flush=True)
 maps[q['day']].append((q,z,raw/noise))
cm=plt.get_cmap('gray').copy();cm.set_bad('#666666')
fig,axs=plt.subplots(3,3,figsize=(9.6,8.65),facecolor='white')
stacks=[]
for i,(day,each) in enumerate(sorted(maps.items())):
 M=np.stack([z for _,z,_ in each]); stack=np.sum(M,axis=0)/np.sqrt(len(M)); al=(rr>14)&(rr<55)&np.isfinite(stack)
 stack=(stack-np.median(stack[al]))/(1.4826*np.median(abs(stack[al]-np.median(stack[al]))))
 stacks.append(stack)
 lim2=rr<=5;ind=np.unravel_index(np.nanargmax(np.where(lim2,stack,np.nan)),stack.shape)
 print('NIGHT',day,len(each),'peak',stack[ind],'forced',stack[60,60],'common offset',stack[58,60],flush=True)
 ax=axs[i,0];ax.imshow(stack,origin='lower',extent=[-15.125,15.125,-15.125,15.125],cmap=cm,vmin=-2.5,vmax=8)
 ax.set_title(day+' · '+str(len(each))+'-image stack',size=10)
 for j,(q,z,raw) in enumerate([each[0],each[-1]],1):
  ax=axs[i,j];ax.imshow(raw,origin='lower',extent=[-15.125,15.125,-15.125,15.125],cmap=cm,vmin=-2.2,vmax=6)
  ax.set_title(q['mid_utc'][11:19]+' UTC · single difference',size=10)
 for j,ax in enumerate(axs[i]):
  lim=3.25 if j==0 else 4.8
  ax.set(xlim=(-lim,lim),ylim=(-lim,lim),xticks=[],yticks=[])
  for dx,dy in [(0,1),(0,-1),(1,0),(-1,0)]:
   ax.plot([dx*1.2,dx*1.95],[dy*1.2,dy*1.95],c='white',lw=2.0)
   ax.plot([dx*1.2,dx*1.95],[dy*1.2,dy*1.95],c='black',lw=.65)
fig.suptitle('2022 OC candidate after removing background stars',fontsize=18,weight='bold',y=.978)
fig.text(.5,.030,'Crosshairs show predictions made without 2014 data. The left panels are motion-aligned stacks.\nGray wedges have no usable pixels. North up, east left. Pan-STARRS1 i-band, MAST.',ha='center',fontsize=9.6)
fig.subplots_adjust(left=.045,right=.955,top=.926,bottom=.09,wspace=.12,hspace=.20)
fig.savefig('2022-OC-background-subtracted.png',dpi=174)
S=np.stack(stacks);good=np.all(np.isfinite(S),axis=0); st=np.where(good,np.min(S,axis=0),-999); ix=np.unravel_index(np.argmax(np.where(rr<=5,st,-999)),st.shape)
c=maximum_filter(st,footprint=(np.hypot(*np.mgrid[-5:6,-5:6])<=5)); mask=good&(rr>=8)&(rr<=54)
print('THREE-NIGHT',ix,S[:,ix[0],ix[1]],'matching local offsets',np.sum(mask&(c>=st[ix])),np.sum(mask))
np.savez('diff-results.npz',stacks=S,stat=st)
