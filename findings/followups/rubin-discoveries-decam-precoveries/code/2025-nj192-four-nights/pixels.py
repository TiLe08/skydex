"""Restack the listed CP images at the supplied trial motion.
Run python pixels.py DIRECTORY with the 71 named frames beneath DIRECTORY.
Accepts multi-CCD images or a single extracted chip per file.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import least_squares
from astropy.io import fits
from astropy.wcs import WCS
from figure import plot
import sys
home=Path(__file__).parent
def mad(a):
 return np.median(abs(a-np.median(a)))*1.4826
def tile(fn,r):
 with fits.open(fn,memmap=True) as hd:
  assert hd[0].header['EXPNUM']==r.exp
  chip=next(z for z in hd[1:] if z.header.get('CCDNUM')==r.chip)
  w=WCS(chip.header)
  ra,dec=r.ra0,r.dec0
  x,y=map(float,w.all_world2pix(ra,dec,0))
  assert np.hypot(x-r.x,y-r.y)<.01
  ix,iy=round(x),round(y)
  R=123;ny,nx=chip.shape
  if min(ix,iy,ny-iy,nx-ix)<22:return
  x0=max(0,ix-R);x1=min(nx,ix+R+1);y0=max(0,iy-R);y1=min(ny,iy+R+1)
  dat=chip.section[y0:y1,x0:x1].astype(float)
  m=np.nanmedian(dat);s=1.4826*np.nanmedian(abs(dat-m))
  if s<=0:return
  ax=np.arange(-90,91,10);v,u=np.meshgrid(ax,ax,indexing='ij')
  X,Y=w.all_world2pix(ra+u*.263/3600/np.cos(np.radians(dec)),dec+v*.263/3600,0)
  yy,xx=np.mgrid[0:181,0:181]/10.
  co=[map_coordinates(A,[yy,xx],order=1)-off for A,off in [(Y,y0),(X,x0)]]
  z=map_coordinates((dat-m)/s,co,order=1,cval=np.nan)
  return z
def filter_stack(data,w,rate):
 from scipy.ndimage import binary_erosion
 d=data.copy()
 for b in w.band.unique():
  mask=(w.band==b).values
  if mask.sum()>1:d[mask]-=np.nanmedian(d[mask],axis=0)
 sm=[]
 for u in d:
  ok=binary_erosion(np.isfinite(u),iterations=6)
  z=gaussian_filter(np.nan_to_num(u).clip(-4.5,4.5),1.6)
  z=(z-np.median(z[ok]))/mad(z[ok]);z[~ok]=np.nan;sm.append(z)
 yy,xx=np.mgrid[-48:49,-48:49]
 result=[]
 for label,vec in [('real',rate),('reverse',2*rate.mean(0)-rate),('rotate',rate.mean(0)+(rate-rate.mean(0))[:,::-1]*[1,-1])]:
  ims=np.stack([map_coordinates(v,[yy+90+dy,xx+90+dx],order=1,cval=np.nan) for v,(dx,dy) in zip(sm,vec)])
  cov=np.isfinite(ims).sum(0)
  z=np.nanmean(ims.clip(-5,5),0);z[cov<.85*len(w)]=np.nan
  reg=(np.hypot(xx,yy)>12)&(np.hypot(xx,yy)<46)&np.isfinite(z)
  z=(z-np.median(z[reg]))/mad(z[reg])
  peak=np.nanmax(z[np.hypot(xx,yy)<=5])
  result.append([label,peak,cov[48,48],z])
 return result

def run(folder,out):
 frames=pd.read_csv(home/'frames.csv')
 assert len(frames)==frames.exp.nunique()==71
 lookup={'c4d_'+f.name.split('c4d_')[-1]:f for f in folder.rglob('*c4d_*.fits.fz')}
 rows=[]
 for date,w in frames.groupby('night'):
  ra,dec=w.iloc[0][['ra0','dec0']]
  ims=np.stack([tile(lookup[r.name],r) for r in w.itertuples()])
  rate=w[['dx','dy']].values
  for lab,ix in [('full',slice(None)),('early',slice(None,len(w)//2)),('late',slice(len(w)//2,None))]:
   res=filter_stack(ims[ix],w.iloc[ix],rate[ix])
   np.savez_compressed(out/('nj-'+date+lab+'.npz'),**{key:z for key,peak,cov,z in res})
   y,x=np.mgrid[-48:49,-48:49];z=res[0][-1];sel=(x*x+y*y<=7**2)&np.isfinite(z)
   def fn(q):
    u,r,amp,s,b=q
    return b+amp*np.exp(-((x[sel]-u)**2+(y[sel]-r)**2)/(2*s*s))-z[sel]
   m=least_squares(fn,[0,0,9,2,0],bounds=([-5,-5,0,1.15,-3],[5,5,50,5,3]),loss='soft_l1')
   u,r,amp,s,bg=m.x
   A,D=(rate[ix].mean(0)+[u,r])*.263
   rows.append([date,lab,len(w.iloc[ix]),w.iloc[ix].time.mean(),ra+A/3600/np.cos(np.radians(dec)),dec+D/3600,amp,s,res[0][2],*[q[1] for q in res]])

 got=pd.DataFrame(rows,columns='date part count mjd_utc ra_deg dec_deg amplitude sigma valid peak rev rot'.split())
 got.to_csv(out/'recovered.csv',index=False)
 ref=pd.read_csv(home/'scores.csv')
 np.testing.assert_allclose(got[['peak','rev','rot']],ref[['peak','rev','rot']],atol=.02)
 np.testing.assert_allclose(got[['ra_deg','dec_deg']],ref[['ra_deg','dec_deg']],atol=.02/3600,rtol=0)
 plot(out,out/'recovered.webp')
 print('All stacked peaks and centroids reproduced.')
if __name__=='__main__':
 run(Path(sys.argv[1]),Path.cwd())
