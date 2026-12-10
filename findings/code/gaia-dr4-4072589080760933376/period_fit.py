"""Joint eclipse-timing fit for Gaia DR4 4072589080760933376 (ASAS-SN V3 + Gaia DR4 + ZTF).
Run from this folder:  python period_fit.py
"""
import numpy as np, pandas as pd
from scipy.optimize import least_squares

a = pd.read_csv('asassn_v3_68079318.csv', comment='#')
a = a[(a.quality == 0) & (a.detected == 1)].copy()
a['dm'] = a.mag - a.groupby(['band', 'camera']).mag.transform('median')
a['night'] = np.floor(a.bjd - 0.5)
n = a.groupby(['night', 'band']).agg(t=('bjd', 'mean'), dm=('dm', 'median'), n=('dm', 'size'), sd=('dm', 'std')).reset_index()
n = n[n.n >= 2]
ev = n[(n.dm > 0.2) & (n.sd < 0.12)].copy()          # internally consistent faint nights

GAIA_EVENT = 2458247.85                                # mid-time of the 6-transit Gaia dip
P0, T00, S0 = 99.343, 2458247.80, 16.3                 # starting guesses: period, primary epoch, secondary offset
x = ((ev.t - T00) / P0) % 1 * P0
ev['ecl'] = (np.abs(x - S0) < np.minimum(np.abs(x), np.abs(x - P0))).astype(int)   # 0 primary, 1 secondary
allev = pd.concat([ev[['t', 'ecl']], pd.DataFrame({'t': [GAIA_EVENT], 'ecl': [0]})])

def resid(p):
    P, T0, S = p
    ref = T0 + S * allev.ecl.values
    k = np.round((allev.t.values - ref) / P)
    return allev.t.values - (ref + k * P)

sol = least_squares(resid, [P0, T00, S0])
P, T0, S = sol.x
print(f'P = {P:.4f} d, T0 = BJD {T0:.3f}, secondary at +{S:.3f} d (phase {S/P:.4f}), '
      f'timing rms = {np.std(resid(sol.x))*24:.1f} h, N events = {len(allev)}')
print('ZTF faint g point (BJD 2459356.92) lies', round(((2459356.92 - T0) / P) % 1 * P, 2), 'd after a primary')

# false-alarm check: shuffle which nights are "faint", rescan 20-400 d, count primary matches within 0.3 d
# of the Gaia event. Secondary eclipses are not counted here, so the real score is conservative.
rng = np.random.default_rng(1)
Ps = np.arange(20, 400, 0.005)
def best_score(times):
    ph = ((times[None, :] - GAIA_EVENT) / Ps[:, None] + 0.5) % 1 - 0.5
    return int((np.abs(ph * Ps[:, None]) < 0.3).sum(1).max())
real = best_score(ev.t.values)
fakes = [best_score(rng.choice(n.t.values, len(ev), replace=False)) for _ in range(200)]
print('real data, blind best score:', real, '| 200 shuffles: max', max(fakes),
      ', fraction >= real:', np.mean(np.array(fakes) >= real))

# Two-eclipse test: at each trial period, primary matches + the largest group of the remaining
# faint nights that share any other phase (within +-0.3 d), i.e. a secondary eclipse at a free phase.
def best_two(times):
    best = 0
    for P in Ps:
        x = ((times - GAIA_EVENT) / P) % 1 * P
        prim = (np.minimum(x, P - x) < 0.3)
        rest = np.sort(x[~prim])
        sec = 0
        if len(rest):
            j = np.searchsorted(rest, rest + 0.6, side='right')
            sec = int((j - np.arange(len(rest))).max())
        best = max(best, int(prim.sum()) + sec)
    return best
real2 = best_two(ev.t.values)
fakes2 = [best_two(rng.choice(n.t.values, len(ev), replace=False)) for _ in range(100)]
print('two-eclipse score: real', real2, '| 100 shuffles: max', max(fakes2), ', median', int(np.median(fakes2)))
