from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from plot import render
import sys
home=Path.cwd()
inputs=Path(__file__).parent
images=pd.read_csv(inputs/'images.csv')
assert images.exp.nunique()==len(images)==131
lookup={}
for filename in Path(sys.argv[1]).rglob('*.fits.fz'):
 try:
  exp=fits.getval(filename,'EXPNUM')
  if exp in set(images.exp):lookup[exp]=filename
 except (KeyError,OSError):pass
images['path']=images.exp.map(lookup)
if images.path.isna().any():raise ValueError('Missing exposures: '+str(images[images.path.isna()].exp.tolist()))
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import least_squares
import warnings
warnings.filterwarnings('ignore')
def medscale(u):
 s=np.nanmedian(u)
 return (u-s)/(1.4826*np.nanmedian(abs(u-s)))
def cut(r,ra,dec):
 with fits.open(r.path) as hd:
  d=[hd[0],next(ch for ch in hd[1:] if ch.header.get('CCDNUM')==r.chip)]
  h=d[0].header
  assert h['EXPNUM']==r.exp and abs(h['MJD-OBS']+h['EXPTIME']/172800-r.mjd)<1e-8
  w=WCS(d[1].header)
  x,y=map(float,w.all_world2pix(ra,dec,0))
  ix,iy=round(x),round(y)
  v,u=np.mgrid[-90:91:6,-90:91:6]
  xx,yy=w.all_world2pix(ra+u*.263/3600/np.cos(np.radians(dec)),dec+v*.263/3600,0)
  t,p=np.mgrid[0:181,0:181]/6
  x0=max(0,ix-122);y0=max(0,iy-122)
  c=d[1].section[y0:iy+123,x0:ix+123].astype(float)
  z=map_coordinates(medscale(c),[map_coordinates(a,[t,p],order=1)-off for a,off in [(yy,y0),(xx,x0)]],order=1,cval=np.nan)
  return z
def peaks(images,rate):
 v,u=np.mgrid[-45:46,-45:46]
 res=[]
 for motion in [rate,2*rate.mean(0)-rate,rate.mean(0)+(rate-rate.mean(0))[:,::-1]*[1,-1]]:
  mov=np.stack([map_coordinates(z,[v+90+y,u+90+x],order=1,cval=np.nan) for z,(x,y) in zip(images,motion)])
  im=np.nanmean(mov.clip(-10,10),axis=0)
  bg=im[(u*u+v*v>14**2)&(u*u+v*v<44**2)]
  im=(im-np.nanmedian(bg))/(1.4826*np.nanmedian(abs(bg-np.nanmedian(bg))))
  sel=(u*u+v*v<=9**2)
  score=np.nanmax(im[sel])
  res.append([score,im])
 im=res[0][1]
 iy,ix=np.unravel_index(np.nanargmax(np.where(sel,im,np.nan)),im.shape)
 x,y=ix-45,iy-45
 use=((u-x)**2+(v-y)**2<7**2)&np.isfinite(im)
 def fn(q):
  dx,dy,a,s,b=q
  return a*np.exp(-((u[use]-dx)**2+(v[use]-dy)**2)/(2*s*s))+b-im[use]
 fit=least_squares(fn,[x,y,res[0][0],2.2,0],bounds=([x-3,y-3,0,.8,-5],[x+3,y+3,200,6,5]),loss='soft_l1')
 return fit.x,np.array([a[0] for a in res]),np.array([a[1] for a in res])
def main():
 rows=[]
 for date,w in images[images.mjd>59000].groupby('date'):
  ra,dec=w.ra.mean(),w.dec.mean()
  shift=(w[['ra','dec']].values-[ra,dec])*[np.cos(np.radians(dec)),1]*3600/.263
  store=home/(date+'-block.npy')
  np.save(store,np.stack([cut(r,ra,dec) for r in w.itertuples()]))
  ims=np.load(store)
  for tag,k in [('first',slice(None,len(w)//2)),('second',slice(len(w)//2,None)),('full',slice(None))]:
   # Each half uses only its own frames for the reference image.
   m=ims[k]-np.nanmedian(ims[k],axis=0)
   im=np.stack([medscale(gaussian_filter(np.nan_to_num(f).clip(-5,5),1.25)) for f in m])
   (dx,dy,a,s,b),scores,arr=peaks(im,shift[k])
   rat=w.iloc[k].ra.mean()+dx*.263/3600/np.cos(np.radians(dec))
   det=w.iloc[k].dec.mean()+dy*.263/3600
   rows.append([date,tag,w.iloc[k].mjd.mean(),rat,det,len(im),dx*.263,dy*.263,s,*scores])
   np.save(home/(date+tag+'.npy'),arr)
   print(date,tag,'offset',round(dx*.263,3),round(dy*.263,3),np.round(scores,1),flush=True)
 f=pd.DataFrame(rows,columns='date part mjd ra dec frames dx dy width forward reverse rotate'.split())
 f.to_csv(home/'stack.csv',index=False)
 f[f.part!='full'].to_csv(home/'fresh.csv',index=False)

main()
ref=pd.read_csv(inputs/'scores.csv')
got=pd.read_csv(home/'stack.csv')
np.testing.assert_allclose(ref[['ra','dec']],got[['ra','dec']],atol=0.03/3600,rtol=0)
d=images[images.mjd<59000]
y,x=np.mgrid[-90:91,-90:91]
rows=[];stack=[];off=[]
for r in d.itertuples():
 bg=[]
 for j in d.itertuples():
  path=j.path
  with fits.open(path) as hd:
   w=WCS(next(ch for ch in hd[1:] if ch.header.get("CCDNUM")==j.chip).header)
   a,b=map(float,w.all_world2pix(r.ra,r.dec,0))
   if not (110<a<1936 and 110<b<3984):continue
  z=cut(j,r.ra,r.dec)
  u=medscale(gaussian_filter(z.clip(-5,8),1.85))
  if j.exp==r.exp:
   active=u
  else:bg.append(u)
  print(r.exp,j.exp,'center',round(u[90,90],2),'peak',round(np.max(u[x*x+y*y<9]),2))
 v=np.mean(bg,axis=0);off.append(v)
 stack.append(active)

np.savez(home/'2017.npz',on=stack,off=off)
render(home)
