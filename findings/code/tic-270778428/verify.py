"""Rebuild the timing solution and chart from the supplied measurements.
Run with Python 3, numpy and pandas. The dates in events.csv are BTJD.
A is the short event for TIC 270778428. B follows it in the same cycle.
"""
from pathlib import Path
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parent
def read(name):
    return pd.read_csv(base / (name + '.csv'))

events = read('events')
pair = 'B' in set(events.kind)
assert len(events) == (16 if pair else 5)
assert not events.duplicated(['kind', 'cycle']).any()
terms = [np.ones(len(events)), events.cycle]
if pair:
    terms.append(events.kind.eq('B').astype(int))
X = np.column_stack(terms)
times = events.btjd.to_numpy()
def fit(use):
    return np.linalg.lstsq(X[use], times[use], rcond=None)[0]

model = fit(events.sector > 0)
epoch, period = model[:2]
jack = np.array([fit(events.sector != s) for s in events.sector.unique()])
print('Epoch BTJD, period and optional offset in days', model)
print('Sector omission minima and maxima', jack.min(axis=0), jack.max(axis=0))
print('Span in days', times.max() - times.min())
print('Median durations (h)', events.groupby('kind').duration_h.median().to_dict())
print('Maximum absolute timing residual (min)', np.max(abs(X @ model - times)) * 1440)
print('Largest position offset (pixels)', np.hypot(events.dx, events.dy).max())
if pair:
    print('Second phase, hours early', model[2]/period, 24*(period/2-model[2]))
    early = events.sector <= 11
    print('Earlier residuals (min)', 1440*(times - X @ fit(~early))[early])
    for kind, group in events.groupby('kind'):
        print(kind, 'separate period', np.polyfit(group.cycle, group.btjd, 1)[0])
    w = read('windows')
    w['series'] = w.kind.map({'A':'Short eclipse','B':'Long eclipse'})
    w['bin'] = np.rint(w.hours * 3)
    mid = w.groupby(['series', 'bin'], as_index=False)[['hours','electrons_per_s']].median()
    chart = pd.DataFrame(dict(series=mid.series, x=mid.hours, y=-mid.electrons_per_s))
    a = read('ground')
    a = a[(a.n >= 2) & (a.rel < .70) & ((a['max']-a['min']) < .16)]
    h = (a.time.to_numpy()[:,None] - 1802.5 - epoch - np.array([0,model[2]]))
    print('Ground night offsets (h)', np.min(abs((h+period/2)%period-period/2),axis=1)*24)
else:
    print('Min offset from other star (pixels)',
          np.hypot(events.dx-events.other_dx,events.dy-events.other_dy).min())
    print('Minimum central pixel loss ratio', (events.near_target/events.near_other).min())
    print('Last eclipse residual (min)', (times - X @ fit(events.sector < 99))[-1]*1440)

g = read('gaia')
g['dt'] = (g.g_obs_time - 1802.5 - epoch - (model[2] if pair else 0) + period/2)%period - period/2
g['change'] = g.g_mag - g.groupby('series').g_mag.transform('median')
g['rel'] = 10**(-.4*g.change)
print('Gaia points near predicted eclipses')
print(g[abs(g.dt)*24 < (6.71 if pair else 4.14)][['series','g_obs_time','dt','change','rel']])
if not pair:
    chart = pd.DataFrame(dict(series=g.series, x=g.dt, y=g.rel))
v = read('velocities')
print('Valid individual velocities',len(v))
if not pair:
    t = v.obs_time_rv.to_numpy() - 1802.5 - epoch
    w = 1/v.radial_velocity_error.to_numpy()
    y = w*v.radial_velocity.to_numpy()
    for mult in [1,2]:
        A = np.column_stack([w, w*np.sin(2*np.pi*t/(period*mult))])
        coeff = np.linalg.lstsq(A,y,rcond=None)[0]
        print('Trial orbital period, signed amplitude, formal error (km/s)',
              mult*period, coeff[1], np.linalg.inv(A.T@A)[1,1]**.5)
chart = chart.round(6)
saved = base/'chart.csv'
if saved.exists():
    pd.testing.assert_frame_equal(pd.read_csv(saved),chart,atol=1e-6,rtol=0)
    print('Chart reproduced',len(chart))
else:
    chart.to_csv(saved,index=False)
