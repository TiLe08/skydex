"""Orbits and checks for four distant objects measured in DECam images of February-March 2025.

Usage: python3 refit.py      needs numpy, scipy, astropy; about two minutes on four cores; writes orbits.csv, results.json
Barycentric two-body motion with light time (Sun plus planets as one mass). Every orbit carries a weak preference for
low eccentricity (Gaussian, width 0.25), which matters only for TNO-CAND-21 with its 37-day arc. Its ranges of a and e come
from a direct scan (chi2 rising by 1 and 4); the ranges of the others come from the covariance of the fit.
Position errors in positions.csv have floors of 0.05 arcsec (2025 stacks) and 0.07 to 0.1 arcsec (older images).
Tests: (1) each 2025 night left out of the fit and predicted, and for TNO-CAND-22 each older year too,
(2) 2015 FJ401: its March 2015 positions predicted from 2017-2025 alone,
(3) 2019 CZ30: the 2025 positions moved to 300 random places, counting fits as good as the real one.
"""
import csv
import json
import os
from multiprocessing import Pool

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

iers.conf.auto_download = False
HERE = os.path.dirname(os.path.abspath(__file__))
GM = 0.01720209895**2 * 1.0013418   # au^3/day^2
LIGHT = 173.1446                    # au/day
EPS = np.radians(23.43928)
E_WIDTH = 0.25
SCALE = np.r_[np.ones(3)*.1, np.ones(3)*1e-4]
SITES = {'W84': (-70.80653, -30.169661, 2215), '568': (-155.4747, 19.8258, 4205), 'T09': (-155.4760, 19.8255, 4163)}
SITES = {k: EarthLocation.from_geodetic(x*u.deg, y*u.deg, z*u.m) for k, (x, y, z) in SITES.items()}
STEPS = (36000, 7200, 1500, 300, 60, 12, 3, 0)   # arcsec: how loosely a second epoch is held while it is brought in


def observer(mjd, code):
    t = Time(mjd, format='mjd', scale='utc')
    earth = get_body_barycentric_posvel('earth', t)[0].xyz.to_value(u.au).T
    site = [SITES[c].get_gcrs_posvel(Time(m, format='mjd'))[0].xyz.to_value(u.au) for m, c in zip(mjd, code)]
    return t.tdb.mjd, earth + np.array(site)


def stumpff(z):
    if z > 1e-8:
        q = np.sqrt(z)
        return (1-np.cos(q))/z, (q-np.sin(q))/q**3
    if z < -1e-8:
        q = np.sqrt(-z)
        return (1-np.cosh(q))/z, (np.sinh(q)-q)/q**3
    return .5, 1/6


def step(r0, v0, dt):
    """Two-body position after dt days (universal variable, any eccentricity)."""
    r, k = np.linalg.norm(r0), np.sqrt(GM)
    al, rv = 2/r - v0@v0/GM, r0@v0/k
    x = k*dt*max(al, 1e-4)
    for _ in range(60):
        c, s = stumpff(al*x*x)
        dx = (rv*x*x*c + (1-al*r)*x**3*s + r*x - k*dt)/(rv*x*(1-al*x*x*s) + (1-al*r)*x*x*c + r)
        x -= dx
        if abs(dx) < 1e-12:
            break
    c, s = stumpff(al*x*x)
    return (1-x*x/r*c)*r0 + (dt-x**3/k*s)*v0


def residuals(p, t0, tdb, site, sky):
    """Observed minus computed, arcsec: RA times cos Dec, Dec."""
    out = []
    for t, s, (ra, dec) in zip(tdb, site, sky):
        d = 42.
        for _ in range(3):
            q = step(p[:3], p[3:], t-t0-d/LIGHT) - s
            d = np.linalg.norm(q)
        a, b = np.degrees(np.arctan2(q[1], q[0])), np.degrees(np.arcsin(q[2]/d))
        out.append([((ra-a+180) % 360-180)*np.cos(np.radians(dec))*3600, (dec-b)*3600])
    return np.array(out)


def elements(p, t0):
    """Barycentric ecliptic J2000 elements in degrees, au and days."""
    turn = np.array([[1, 0, 0], [0, np.cos(EPS), np.sin(EPS)], [0, -np.sin(EPS), np.cos(EPS)]])
    r, v = turn@p[:3], turn@p[3:]
    rn, h = np.linalg.norm(r), np.cross(r, v)
    a = 1/(2/rn - v@v/GM)
    ev = np.cross(v, h)/GM - r/rn
    e, node = np.linalg.norm(ev), np.arctan2(h[0], -h[1])
    x = np.array([np.cos(node), np.sin(node), 0])
    y = np.cross(h/np.linalg.norm(h), x)
    out = dict(a=a, e=e, i=np.degrees(np.arccos(h[2]/np.linalg.norm(h))), node=np.degrees(node) % 360, r=rn)
    if e < 1:
        peri, true = np.arctan2(ev@y, ev@x), np.arctan2(r@y, r@x)
        big = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan((true-peri)/2))
        out.update(peri=np.degrees(peri) % 360, M0=np.degrees(big-e*np.sin(big)) % 360,
                   n=np.degrees(np.sqrt(GM/a**3)), epoch=t0+2400000.5)
    return {k: float(q) for k, q in out.items()}


def solve(x, t0, tdb, site, sky, sig):
    f = lambda z: np.r_[(residuals(x+z*SCALE, t0, tdb, site, sky)/sig).ravel(), elements(x+z*SCALE, t0)['e']/E_WIDTH]
    m = least_squares(f, np.zeros(6), x_scale='jac', max_nfev=80)
    return x+m.x*SCALE, 2*m.cost, m.jac


def fit(tdb, site, sky, sig, core):
    """Fit the core positions from several starting distances, then bring in the others step by step."""
    t0, best = tdb[core][-1], None
    ra, dec = np.radians(sky[core][-1])
    line = np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
    for dist in (36, 40, 44, 50):
        r = site[core][-1] + dist*line
        v = np.cross([0, -np.sin(EPS), np.cos(EPS)], r/np.linalg.norm(r))*np.sqrt(GM/dist)
        got = solve(np.r_[r, v], t0, tdb[core], site[core], sky[core], sig[core])
        if best is None or got[1] < best[1]:
            best = got
    if not core.all():
        for loose in STEPS:
            best = solve(best[0], t0, tdb, site, sky, np.hypot(sig, np.where(core, 0, loose)[:, None]))
    return *best, t0


def scan(p, t0, tdb, site, sky, sig, key, grid, width=E_WIDTH):
    """Best chi2 (including the eccentricity preference) when one element is held at each grid value; ranges where it rises by 1 and 4."""
    cost, start = np.full(len(grid), np.nan), int(np.argmin(np.abs(grid-elements(p, t0)[key])))
    for way in (range(start, len(grid)), range(start, -1, -1)):
        x = p
        for j in way:
            f = lambda z: np.r_[(residuals(x+z*SCALE, t0, tdb, site, sky)/sig).ravel(), elements(x+z*SCALE, t0)['e']/width,
                                (elements(x+z*SCALE, t0)[key]-grid[j])/1e-4/grid[j]]
            m = least_squares(f, np.zeros(6), x_scale='jac', max_nfev=200)
            x, cost[j] = x+m.x*SCALE, 2*m.cost
    low = np.nanmin(cost)
    ends = {}
    for name, rise in (('68_percent', 1), ('95_percent', 4)):
        inside = np.where(cost < low+rise)[0]
        ends[name] = [round(float(grid[inside[0]]), 3), round(float(grid[inside[-1]]), 3)]
    return dict(**ends, grid=[round(float(grid[0]), 3), round(float(grid[-1]), 3)],
                chi2_at_grid_ends=[round(float(cost[0]), 1), round(float(cost[-1]), 1)])


def moved(job):
    tdb, site, sky, sig, core, shift = job
    sky = sky.copy()
    sky[~core] += shift
    try:
        return fit(tdb, site, sky, sig, core)[1]
    except (ValueError, np.linalg.LinAlgError):
        return np.inf


def main():
    rows = list(csv.DictReader(open(os.path.join(HERE, 'positions.csv'))))
    results, table = {}, []
    for name in dict.fromkeys(r['object'] for r in rows):
        o = [r for r in rows if r['object'] == name]
        mjd = np.array([float(r['mjd_utc_mid']) for r in o])
        sky = np.array([[float(r['ra_deg']), float(r['dec_deg'])] for r in o])
        sig = np.array([[float(r['sigma_ra_arcsec']), float(r['sigma_dec_arcsec'])] for r in o])
        tdb, site = observer(mjd, [r['station'] for r in o])
        new, night = mjd > 60000, mjd.astype(int)
        p, chi2, jac, t0 = fit(tdb, site, sky, sig, new)
        el, res = elements(p, t0), residuals(p, t0, tdb, site, sky)
        rng = np.random.default_rng(1)
        _, sv, vt = np.linalg.svd(jac, full_matrices=False)
        cov = (vt.T/sv**2)@vt
        draw = [elements(p+z*SCALE, t0) for z in rng.multivariate_normal(np.zeros(6), cov, 3000, check_valid='ignore')]
        draw = [d for d in draw if d['a'] > 0 and d['e'] < .9]
        rng68 = {k: np.percentile([d[k] for d in draw], [16, 84]).round(5).tolist() for k in ('a', 'e', 'i', 'node', 'r')}
        out = dict(elements_barycentric=el, range_68_percent=rng68, chi2=round(chi2, 1), degrees_of_freedom=2*len(o)-6,
                   nights=len(set(night)), positions=len(o), rms_arcsec=round(float(np.sqrt((res**2).mean())), 3),
                   residuals_arcsec=res.round(2).tolist(), miss_when_night_left_out_arcsec={})
        for k in np.unique(night[new]):
            keep = night != k
            q, _, _, t = fit(tdb[keep], site[keep], sky[keep], sig[keep], new[keep])
            miss = residuals(q, t, tdb[~keep], site[~keep], sky[~keep])
            out['miss_when_night_left_out_arcsec'][Time(k, format='mjd').strftime('%Y-%m-%d')] = miss.round(2).tolist()
        if name == 'TNO-CAND-21':     # short arc: errors are not symmetric, so a and e are scanned directly
            out['scan'] = {'a': scan(p, t0, tdb, site, sky, sig, 'a', np.arange(37, 80.1, .25)),
                           'e': scan(p, t0, tdb, site, sky, sig, 'e', np.arange(.01, .6, .01)),
                           'a_without_preference': scan(p, t0, tdb, site, sky, sig, 'a', np.arange(37, 80.1, .25), 1e3)}
            rng68.update({k: out['scan'][k]['68_percent'] for k in ('a', 'e')})
        if name == 'TNO-CAND-22':
            year = np.array([int(Time(m, format='mjd').strftime('%Y')) for m in mjd])
            out['miss_when_year_left_out_arcsec'] = {}
            for k in np.unique(year[~new]):
                keep = year != k
                q, _, _, t = fit(tdb[keep], site[keep], sky[keep], sig[keep], new[keep])
                miss = residuals(q, t, tdb[~keep], site[~keep], sky[~keep])
                out['miss_when_year_left_out_arcsec'][int(k)] = miss.round(2).tolist()
        if name == '2015 FJ401':
            keep = mjd > 57500
            q, _, _, t = fit(tdb[keep], site[keep], sky[keep], sig[keep], new[keep])
            miss = residuals(q, t, tdb[~keep], site[~keep], sky[~keep])
            out['blind_miss_of_2015_positions_arcsec'] = miss.round(2).tolist()
        if name == '2019 CZ30':
            jobs = [(tdb, site, sky, sig, ~new, s) for s in np.r_[[[0, 0]], np.random.default_rng(8).uniform(-1.5, 1.5, (300, 2))]]
            with np.errstate(all='ignore'), Pool() as pool:
                tried = np.array(pool.map(moved, jobs, chunksize=4))
            out['chance_test'] = dict(moves=300, box_deg=3, chi2_real=round(float(tried[0]), 1), as_good=int((tried[1:] < tried[0]+10).sum()),
                                      best_chi2_by_chance=round(float(tried[1:].min()), 0))
        results[name] = out
        table.append(dict(label=name, a_au=round(el['a'], 3), e=round(el['e'], 4), i_deg=round(el['i'], 4), node_deg=round(el['node'], 3),
                          peri_deg=round(el['peri'], 2), M0_deg=round(el['M0'], 2), epoch_jd=round(el['epoch'], 4), r_au=round(el['r'], 2),
                          a_68_low=round(rng68['a'][0], 3), a_68_high=round(rng68['a'][1], 3), e_68_low=round(rng68['e'][0], 4),
                          e_68_high=round(rng68['e'][1], 4), nights=len(set(night)), positions=len(o), chi2=round(chi2, 1), dof=2*len(o)-6))
    json.dump(results, open(os.path.join(HERE, 'results.json'), 'w'), indent=1)
    with open(os.path.join(HERE, 'orbits.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, table[0])
        w.writeheader()
        w.writerows(table)
    print(json.dumps(results, indent=1))


if __name__ == '__main__':
    main()
