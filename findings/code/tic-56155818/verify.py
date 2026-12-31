"""Reproduce the eclipse solutions with Python 3, NumPy and pandas.
Inputs are derived tables. No web access or archive credentials are required.
"""
from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(base / (name + '.csv'), dtype={'source_id': str})

d = read('events')
triple = (base/'outer.csv').exists()
assert len(d) == (7 if triple else 48)
assert not d.duplicated(['kind', 'cycle']).any()
t = d.btjd.to_numpy()
x = np.column_stack([np.ones(len(t)), d.cycle, d.kind.eq('B').astype(int)])

def fit(keep):
    return np.linalg.lstsq(x[keep], t[keep], rcond=None)[0]

ep, per, off = p = fit(d.sector > 0)
loo = np.array([fit(d.sector != k) for k in d.sector.unique()])
print('Epoch BTJD, cycle and offset in days', p)
print('Omitting one sector', loo.min(axis=0), loo.max(axis=0))
print('Time span, days', np.ptp(t), 'second phase', off/per)
print('Second event relative to midpoint, hours', 24*(off-per/2))
print('Timing RMS, minutes', 1440*np.mean((t-x@p)**2)**.5)
print('TESS radial offsets, pixels', np.percentile(np.hypot(d.dx,d.dy),[50,100]))
for kind, sub in d.groupby('kind'):
    print(kind, len(sub), 'duration, hours', sub.duration_h.median(),
          'separate period, days', np.polyfit(sub.cycle, sub.btjd, 1)[0])
x0 = np.column_stack([x[:,0], x[:,1]+x[:,2]/2])
linear = np.linalg.lstsq(x0, t, rcond=None)[0]
print('Equal spacing RMS, minutes', 1440*np.mean((t-x0@linear)**2)**.5)

def phases(frame, time):
    dt = (time.to_numpy()[:,None] - ep - np.array([0,off]) + per/2)%per - per/2
    which = abs(dt).argmin(axis=1)
    frame['kind'] = np.array(['A','B'])[which]
    frame['hours'] = dt[np.arange(len(frame)),which]*24
    width = d.groupby('kind').duration_h.median()
    frame['inside'] = frame.hours.abs() <= frame.kind.map(width)/2

g = read('gaia')
main = '5946634872788140416' if triple else '5643118806793783552'
g['rel'] = 10**(-.4*(g.g_mag-g.groupby('source_id').g_mag.transform('median')))
phases(g, g.g_obs_time-1802.5)
host = g[g.source_id == main]
print('Faintest four Gaia measurements')
print(host.nsmallest(4, 'rel')[['g_obs_time','kind','hours','rel','inside']])
for epoch in host.nsmallest(2,'rel').g_obs_time:
    print('Simultaneous G flux within 0.001 day of', epoch)
    print(g[abs(g.g_obs_time-epoch)<.001][['source_id','rel']])

if triple:
    h = read('ground')
    h = h[(h.n>=2)&(h.amp<.16)].copy()
    phases(h, h.t-1802.5)
    low = h[h.flux<.80]
    print('Retained nights, deep nights and deep nights inside',len(h),len(low),low.inside.sum())
    print('Largest deep-night offset, hours',low.hours.abs().max())
    o = read('outer').iloc[0]
    print('Astrometric period and error, days', o.period, o.period_error)
    print('Astrometric inclination and error, degrees', o.inclination, o.inclination_error)
    print('Photocentre semimajor axis, au', o.semi_major_axis/o.parallax)
    print('Period ratio', o.period/per)
    print('Valid Gaia velocities',len(read('velocities')))

w = read('windows')
# Mission timing and the fitted clock are both in BTJD.
phases(w,w.btjd)
w = w[w.hours.abs() < (9 if triple else 5)].copy()
w['bin'] = np.rint(w.hours*(3 if triple else 6))
med = w.groupby(['kind','bin'],as_index=False)[['hours','loss']].median()
chart = pd.DataFrame(dict(series='Eclipse '+med.kind,x=med.hours,y=-med.loss)).round(6)
file = base/'chart.csv'
if file.is_file():
    pd.testing.assert_frame_equal(pd.read_csv(file),chart,rtol=0,atol=1e-6)
    print('Chart reproduced',len(chart))
else:
    chart.to_csv(file,index=False)
