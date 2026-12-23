"""Fit one barycentric two-body orbit to twelve DECam positions from seven nights and test the 2017-2025 link.

Usage: python3 refit.py [positions.csv]      needs numpy, scipy, astropy
Tests: (1) fit to everything, (2) predict each night left out of the fit, (3) leave out 2019, move the 2017
positions to random places within 0.5 degrees and count how often a fit as good appears by chance.
Each position is weighted with its own measured error plus FLOOR in quadrature.
"""
import csv
import json
import os
import sys
from multiprocessing import Pool

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

iers.conf.auto_download = False
GM = 0.01720209895**2 * 1.0013418   # Sun plus planets, au^3/day^2
LIGHT = 173.1446                    # au/day
EPS = np.radians(23.43928)
FLOOR = 0.03                        # arcsec per coordinate, for the star catalog tie
SITE = EarthLocation.from_geodetic(-70.80653*u.deg, -30.169661*u.deg, 2215*u.m)  # W84
SCALE = np.r_[np.ones(3)*.01, np.ones(3)*1e-5]


def observer(mjd):
    t = Time(mjd, format='mjd', scale='utc')
    earth = get_body_barycentric_posvel('earth', t)[0].xyz.to_value(u.au).T
    return t.tdb.mjd, earth + SITE.get_gcrs_posvel(t)[0].xyz.to_value(u.au).T


def step(r0, v0, dt):
    """Two-body motion for a bound orbit, by eccentric anomaly difference."""
    r = np.linalg.norm(r0)
    a = 1/(2/r - v0@v0/GM)
    n = np.sqrt(GM/a**3)
    s, c = r0@v0/np.sqrt(GM*a), 1 - r/a
    e = n*dt
    for _ in range(50):
        d = (e - c*np.sin(e) + s*(1-np.cos(e)) - n*dt)/(1 - c*np.cos(e) + s*np.sin(e))
        e -= d
        if abs(d) < 1e-14:
            break
    f = 1 - a/r*(1-np.cos(e))
    g = dt + (np.sin(e)-e)/n
    q = f*r0 + g*v0
    rn = np.linalg.norm(q)
    return q, -np.sqrt(GM*a)/(rn*r)*np.sin(e)*r0 + (1 - a/rn*(1-np.cos(e)))*v0


def residuals(state, t0, tdb, site, sky):
    out = []
    for t, s, (ra, dec) in zip(tdb, site, sky):
        d = 43.
        for _ in range(3):
            q = step(state[:3], state[3:], t-t0-d/LIGHT)[0] - s
            d = np.linalg.norm(q)
        a, b = np.degrees(np.arctan2(q[1], q[0])) % 360, np.degrees(np.arcsin(q[2]/d))
        out.append([(a-ra)*np.cos(np.radians(dec))*3600, (b-dec)*3600])
    return np.array(out)


def fit(tdb, site, sky, sigma, starts=((40, -.1), (40, .1), (44, -.1), (44, .1))):
    t0, best = tdb[-1], None
    ra, dec = np.radians(sky[-1])
    line = np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
    for dist, radial in starts:
        r = site[-1] + dist*line
        out = r/np.linalg.norm(r)
        v = (np.cross([0, -np.sin(EPS), np.cos(EPS)], out) + radial*out)*np.sqrt(GM/dist)
        x0 = np.r_[r, v]
        m = least_squares(lambda z: (residuals(x0+z*SCALE, t0, tdb, site, sky)/sigma).ravel(), np.zeros(6),
                          x_scale='jac', max_nfev=200, xtol=1e-15, ftol=1e-13, gtol=1e-15)
        if best is None or 2*m.cost < best[0]:
            best = 2*m.cost, x0+m.x*SCALE, m.jac
    return *best, t0


def elements(state, t0):
    """Barycentric ecliptic J2000 elements in degrees, au and days."""
    turn = np.array([[1, 0, 0], [0, np.cos(EPS), np.sin(EPS)], [0, -np.sin(EPS), np.cos(EPS)]])
    r, v = turn@state[:3], turn@state[3:]
    rn, h = np.linalg.norm(r), np.cross(r, v)
    a = 1/(2/rn - v@v/GM)
    ev = np.cross(v, h)/GM - r/rn
    e, node = np.linalg.norm(ev), np.arctan2(h[0], -h[1])
    x = np.array([np.cos(node), np.sin(node), 0])
    y = np.cross(h/np.linalg.norm(h), x)
    peri, true = np.arctan2(ev@y, ev@x), np.arctan2(r@y, r@x)
    big = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan((true-peri)/2))
    deg = lambda q: float(np.degrees(q) % 360)
    return dict(a=float(a), e=float(e), i=float(np.degrees(np.arccos(h[2]/np.linalg.norm(h)))), node=deg(node), peri=deg(peri),
                M0=deg(big-e*np.sin(big)), n=float(np.degrees(np.sqrt(GM/a**3))), epoch=float(t0+2400000.5)), float(rn)


def moved_fit(job):
    """Chi2 after moving the 2017 positions; a trial orbit that is not bound counts as no fit."""
    tdb, site, sky, sigma, old, shift = job
    sky = sky.copy()
    sky[old] += shift
    try:
        return fit(tdb, site, sky, sigma, ((43, 0.), (41, -.1), (44, .1)))[0]
    except (ValueError, np.linalg.LinAlgError):
        return np.inf


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'positions.csv')
    rows = list(csv.DictReader(open(path)))
    mjd = np.array([float(r['mjd_utc_mid']) for r in rows])
    sky = np.array([[float(r['ra_deg']), float(r['dec_deg'])] for r in rows])
    sigma = np.hypot([[float(r['rms_ra_arcsec']), float(r['rms_dec_arcsec'])] for r in rows], FLOOR)
    tdb, site = observer(mjd)
    chi2, state, jac, t0 = fit(tdb, site, sky, sigma)
    el, r = elements(state, t0)
    rng = np.random.default_rng(1)
    half = np.linalg.cholesky(np.linalg.inv(jac.T@jac))
    spread = [elements(state+(half@rng.normal(size=6))*SCALE, t0)[0] for _ in range(400)]
    err = {k: float(np.std([s[k] for s in spread])) for k in ('a', 'e', 'i', 'node')}
    res = residuals(state, t0, tdb, site, sky)
    left_out, night = {}, mjd.astype(int)
    for k in np.unique(night):
        keep, out = night != k, night == k
        _, s, _, t = fit(tdb[keep], site[keep], sky[keep], sigma[keep])
        left_out[Time(k, format='mjd').strftime('%Y-%m-%d')] = residuals(s, t, tdb[out], site[out], sky[out]).round(2).tolist()
    use = (mjd < 58000) | (mjd > 60000)
    base = fit(tdb[use], site[use], sky[use], sigma[use])[0]
    trials = 700
    jobs = [(tdb[use], site[use], sky[use], sigma[use], mjd[use] < 58000, rng.uniform(-.5, .5, 2)) for _ in range(trials)]
    with np.errstate(all='ignore'), Pool() as pool:
        tried = np.array(pool.map(moved_fit, jobs))
    out = dict(elements_barycentric=el, one_sigma=err, sun_distance_au=r, chi2=float(chi2), degrees_of_freedom=2*len(mjd)-6,
               error_floor_arcsec=FLOOR, residuals_arcsec=res.round(3).tolist(), miss_when_night_left_out_arcsec=left_out,
               chance_test_without_2019=dict(trials=trials, chi2_real=float(base), as_good=int((tried < base+4).sum()),
                                             best_chi2_by_chance=float(tried.min())))
    json.dump(out, open('results.json', 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
