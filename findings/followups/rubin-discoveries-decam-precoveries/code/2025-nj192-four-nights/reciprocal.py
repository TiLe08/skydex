"""Reproduce the candidate 2025 NJ192 link with NumPy, SciPy, Astropy.
Barycentric equatorial AU and days. The perturbing bodies follow Astropy's
built-in ephemeris. These are screening residuals, not an MPC orbit solution.
"""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from astropy.coordinates import get_body_barycentric, EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
home=Path(__file__).parent
d=np.genfromtxt(home/'joint.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
utc=Time(d['mjd'],format='mjd',scale='utc')
t=utc.tdb.mjd
early=d['source']=='stack'
old=d['source']=='rubin'
prior=d['source']=='cerati'
assert sum(early)==8 and sum(old)==24 and sum(prior)==3 and len(set(t))==35
sites={'W84':(-70.815,-30.165,2200),'X05':(-70.749,-30.245,2660)}
observer=get_body_barycentric('earth',utc).xyz.to_value('au').T.copy()
for code,(lon,lat,h) in sites.items():
    use=d['site']==code
    obs=EarthLocation.from_geodetic(lon,lat,h)
    observer[use]+=obs.get_gcrs_posvel(utc[use])[0].xyz.to_value('au').T
grid=np.arange(58359.,60937.,2.)
ep=Time(grid,format='mjd',scale='tdb')
names=['sun','mercury','venus','earth-moon-barycenter','mars','jupiter','saturn','uranus','neptune']
mu=.01720209895**2/np.array([1.,6023600.,408523.7,328900.6,3098708.,1047.3486,3497.9,22902.98,19412.24])
ephem=CubicSpline(grid,np.stack([get_body_barycentric(k,ep).xyz.to_value('au').T for k in names],axis=1))
t0=58360.
def rhs(s,p):
    r=ephem(s)-p[:3]
    acc=(mu/(r*r).sum(axis=1)**1.5)@r
    return np.concatenate([p[3:],acc])
def calc(p):
    sol=solve_ivp(rhs,(t0,t.max()+.1),p,method='DOP853',dense_output=True,rtol=2e-11,atol=2e-13,max_step=160)
    assert sol.success
    dt=.24
    for _ in range(3):
        vec=sol.sol(t-dt)[:3].T-observer
        dt=np.linalg.norm(vec,axis=1)/173.1446327
    a,b,c=vec.T
    return np.degrees(np.column_stack([np.arctan2(b,a)% (2*np.pi),np.arctan2(c,np.hypot(a,b))]))
data=np.column_stack([d['ra'],d['dec']])
units=np.array([.1]*3+[.0001]*3)
def errors(p,sky):
    r=(calc(p)-sky+180)%360-180
    r[:,0]*=np.cos(np.radians(sky[:,1]))
    return r*3600
def refit(seed,mask,sky=data,iterations=14):
    def residual(p):
        return errors(p,sky)[mask].ravel()
    def f(z):
        return residual(seed+units*z)
    def jac(z):
        # Fixed increments keep derivatives well above the integration tolerance.
        y=f(z)
        return np.stack([(f(z+v)-y)*1e6 for v in np.eye(6)*1e-6],axis=1)
    m=least_squares(f,np.zeros(6),jac=jac,x_scale='jac',max_nfev=iterations,ftol=1e-7)
    p=seed+units*m.x
    return p,np.linalg.norm(errors(p,sky),axis=1)
def rms(y):return np.sqrt(np.mean(y*y))
def elements(p):
    """Approximate barycentric osculating elements, ecliptic J2000 at t0."""
    ecl=np.deg2rad(23.43928)
    def rot(vec):
        x,y,z=vec
        return np.array([x,y*np.cos(ecl)+z*np.sin(ecl),z*np.cos(ecl)-y*np.sin(ecl)])
    r=rot(p[:3]);v=rot(p[3:]);gm=mu.sum();rn=np.linalg.norm(r)
    h=np.cross(r,v);h=h/np.linalg.norm(h)
    ecc=np.cross(v,np.cross(r,v))/gm-r/rn
    a=1/(2/rn-v@v/gm);e=np.linalg.norm(ecc)
    node=np.cross([0,0,1],h);node/=np.linalg.norm(node)
    peri=np.arctan2(np.cross(node,ecc)@h,node@ecc)
    E=np.arctan2(r@v/np.sqrt(gm*a),1-rn/a)
    return np.array([a,e,np.degrees(np.arccos(h[2])),np.degrees(np.arctan2(node[1],node[0]))%360,
                     np.degrees(peri)%360,np.degrees(E-e*np.sin(E))%360,np.degrees(np.sqrt(gm/a**3)),t0+2400000.5])

if __name__=='__main__':
    fits={}
    for label,group,test in [('stack',early,prior),('cerati',prior,early)]:
        seed=np.loadtxt(home/(label+'-seed.txt'))
        use=group|old
        p,r=refit(seed,use)
        fits[label]=p
        n=group.sum()
        assert np.isclose(rms(r[use])**2,(n*rms(r[group])**2+24*rms(r[old])**2)/(n+24))
        print(label, 'plus Rubin, arc (days)',np.ptp(d['mjd'][use]))
        print('DECam / Rubin / combined radial RMS (arcsec)',rms(r[group]),rms(r[old]),rms(r[use]))
        print('Held out radial RMS, maximum, individual errors (arcsec)',rms(r[test]),max(r[test]),r[test])
        print('Barycentric a, e, i, node, peri, M0, n, epoch',elements(p).tolist(),flush=True)
    for night in np.unique(d['night'][early]):
        test=early&(d['night']==night)
        fitted,e=refit(fits['stack'],(early|old)&~test)
        print('Omit',night,'errors',e[test],'elements',elements(fitted)[:3],flush=True)
    for offset in (-60.,60.):
        mock=data.copy()
        mock[early,1]+=offset/3600
        _,err=refit(fits['stack'],early|old,mock)
        print('2019 declination shift',offset,'arcsec, refitted RMS',rms(err[early|old]),flush=True)
