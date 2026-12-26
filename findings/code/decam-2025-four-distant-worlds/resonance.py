"""Follow TNO-CAND-22 for 10 million years and record its 2:1 resonance angle with Neptune.

Usage: python3 resonance.py      needs numpy, astropy, rebound; run refit.py first; writes resonance.json
The Sun and the four giant planets pull on eight massless copies: the best orbit, and seven drawn from its errors
(a, e and the angles moved independently, which is wider than the real, correlated errors).
Angle: 2 x mean longitude of the object - mean longitude of Neptune - longitude of perihelion of the object.
"""
import csv
import json
import os
from multiprocessing import Pool

import astropy.units as u
import numpy as np
import rebound
from astropy.coordinates import get_body_barycentric_posvel
from astropy.time import Time

HERE = os.path.dirname(os.path.abspath(__file__))
G = 0.01720209895**2
MASS = {'sun': 1.0000060, 'jupiter': 1/1047.3486, 'saturn': 1/3497.898, 'uranus': 1/22902.98, 'neptune': 1/19412.24}
ERROR = dict(a=.004, e=.0001, i=.0002, node=.0002, peri=.03, M0=.03)
YEARS = 1e7


def run(copy):
    row = next(r for r in csv.DictReader(open(os.path.join(HERE, 'orbits.csv'))) if r['label'] == 'TNO-CAND-22')
    el = {k: float(row[c]) for k, c in dict(a='a_au', e='e', i='i_deg', node='node_deg', peri='peri_deg', M0='M0_deg').items()}
    if copy:
        rng = np.random.default_rng(copy)
        el = {k: v + rng.normal()*ERROR[k] for k, v in el.items()}
    t = Time(float(row['epoch_jd']), format='jd', scale='tdb')
    sim = rebound.Simulation()
    sim.G = G
    for name, mass in MASS.items():
        r, v = get_body_barycentric_posvel(name, t)
        r, v = r.xyz.to_value(u.au), v.xyz.to_value(u.au/u.d)
        sim.add(m=mass, x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    sim.rotate(rebound.Rotation(angle=-np.radians(23.43928), axis=[1, 0, 0]))
    sim.move_to_com()
    rad = {k: np.radians(el[k]) for k in ('i', 'node', 'peri', 'M0')}
    sim.add(m=0, primary=sim.com(), a=el['a'], e=el['e'], inc=rad['i'], Omega=rad['node'], omega=rad['peri'], M=rad['M0'])
    sim.N_active = 5
    sim.integrator = 'whfast'
    sim.dt = 180
    angle, axis = [], []
    for when in np.linspace(0, YEARS*365.25, 4000):
        sim.integrate(when, exact_finish_time=0)
        o = sim.particles[5].orbit(primary=sim.com(0, 5))
        n = sim.particles[4].orbit(primary=sim.com(0, 4))
        angle.append(np.degrees(2*o.l - n.l - o.pomega) % 360)
        axis.append(o.a)
    return dict(copy=copy, angle_min_deg=round(min(angle), 1), angle_max_deg=round(max(angle), 1),
                a_min_au=round(min(axis), 3), a_max_au=round(max(axis), 3))


if __name__ == '__main__':
    with Pool() as pool:
        out = dict(years=YEARS, copies=pool.map(run, range(8)))
    json.dump(out, open(os.path.join(HERE, 'resonance.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
