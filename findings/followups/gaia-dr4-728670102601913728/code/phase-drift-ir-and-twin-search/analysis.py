"""Follow-up checks for Gaia DR4 728670102601913728 (the "veiled star").
Run from this folder:  python analysis.py
Needs ../orbital-period-and-audit/crts_dr3.csv (attached to the earlier follow-up).

1. Blind dip-rate period scan (20-400 d) on CRTS + ASAS-SN + ZTF + Gaia, and on each half of the data.
2. Phase of every dip night against the published ephemeris (P = 108.82 d, T0 = MJD 61408.6), per era.
3. WISE/NEOWISE trend of the out-of-dip infrared level, 2010-2024.
4. Dimming colour (A_BP / A_RP) from Gaia epoch photometry.
5. Dust colour temperature from the W2 and W3 excess.
Writes plot_points.json (dip phase vs year) for the follow-up plot.
"""
import json
import numpy as np, pandas as pd
from scipy.optimize import brentq

P_PUB, T0_PUB = 108.82, 61408.6 + 2400000.5
DIP = 0.5   # mag

# --- optical light curves: one value per night per survey (dm = fade relative to the normal level)
a = pd.read_csv('asassn_v3_11448001.csv', comment='#')
med = a[a.detected == 1].groupby(['band', 'camera']).mag.median().rename('m0')
a = a.join(med, on=['band', 'camera'])
# non-detections: the limit gives a lower bound on the fade
a['dm'] = np.where(a.detected == 1, a.mag, a.limit) - a.m0
a = a.dropna(subset=['dm']); a['jd'] = a.bjd; a['s'] = 'ASAS-SN'
z = pd.read_csv('ztf.csv'); z = z[z.catflags == 0].copy(); z['jd'] = z.mjd + 2400000.5
z['dm'] = z.mag - z.groupby('filtercode').mag.transform(lambda x: x.quantile(0.8)); z['s'] = 'ZTF'
g = pd.read_csv('gaia_dr4_epoch_photometry.csv').dropna(subset=['g_mag']); g['jd'] = g.g_obs_time + 2455197.5
g['dm'] = g.g_mag - g.g_mag.quantile(0.8); g['s'] = 'Gaia'
c = pd.read_csv('../orbital-period-and-audit/crts_dr3.csv'); c['jd'] = c.MJD + 2400000.5
c['dm'] = c.Mag - c.Mag.median(); c['s'] = 'CRTS'
L = pd.concat([d[['jd', 'dm', 's']] for d in (c, a, z, g)])
L['night'] = np.floor(L.jd - 0.5)
# ASAS-SN non-detection limits only count as a dip when no detection that night says otherwise
N = L.groupby(['night', 's']).agg(jd=('jd', 'mean'), dm=('dm', 'median')).reset_index()
N['yr'] = (N.jd - 2451544.5) / 365.25 + 2000
N['ph'] = (((N.jd - T0_PUB) / P_PUB) + 0.5) % 1 - 0.5
N['dip'] = N.dm > DIP

# --- 1. blind period scan on nights (any survey) with a dip
A = N.groupby('night').agg(jd=('jd', 'mean'), dip=('dip', 'max')).reset_index()
Ps = 1 / np.linspace(1 / 400, 1 / 20, 20000)
def z_at(P, t, d):
    best = -9
    for off in np.linspace(0, 1, 8, endpoint=False):
        w = np.abs((((t / P - off) % 1) + 0.5) % 1 - 0.5) < 0.25
        n1, n2 = w.sum(), (~w).sum()
        if not n1 or not n2: continue
        p = d.mean()
        best = max(best, (d[w].mean() - d[~w].mean()) / np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)))
    return best
t, d = A.jd.values, A.dip.values
zs = np.array([z_at(P, t, d) for P in Ps]); i = int(np.argmax(zs))
order = np.argsort(zs)[::-1]; peaks = []
for j in order:
    if all(abs(Ps[j] - q) / q > 0.02 for q, _ in peaks): peaks.append((round(Ps[j], 2), round(zs[j], 1)))
    if len(peaks) == 4: break
h = t < np.median(t)
print(f'1. nights {len(A)}, dip nights {d.sum()}; best period {Ps[i]:.2f} d (z = {zs[i]:.1f}); top peaks {peaks}')
for nm, s in (('first half', h), ('second half', ~h)):
    zz = np.array([z_at(P, t[s], d[s]) for P in Ps]); k = int(np.argmax(zz))
    print(f'   {nm}: best {Ps[k]:.2f} d (z = {zz[k]:.1f})')

# --- 2. where do the dips fall against the published ephemeris?
print('2. fraction of dip nights inside the published active window |phase| < 0.25:')
for lab, sel in (('2005-2024', N.yr < 2025), ('2025-2026', N.yr >= 2025)):
    S = N[sel]; dd = S[S.dip]
    print(f'   {lab}: {int(dd.ph.abs().lt(0.25).sum())}/{len(dd)} dip nights in window; '
          f'dip rate in window {S[S.ph.abs() < 0.25].dip.mean():.3f}, outside {S[S.ph.abs() >= 0.25].dip.mean():.3f}')
cyc = np.floor((N.jd - T0_PUB) / P_PUB + 0.5).astype(int)
for k in sorted(set(cyc[N.yr > 2023.5])):
    S = N[(cyc == k)]; dd = S[S.dip]
    if len(S) >= 10:
        print(f'   orbit starting {S.yr.min():.2f}: {len(S)} nights, phases covered {S.ph.min():+.2f}..{S.ph.max():+.2f}, '
              f'dip phases {sorted(np.round(dd.ph, 2).tolist())}')

# --- 3. infrared level
nw = pd.read_csv('neowise.csv'); nw = nw[(nw.qual_frame > 0) & (nw.moon_masked == 0)]
aw = pd.read_csv('allwise_mep.csv')
W = pd.concat([aw.rename(columns={'w1mpro_ep': 'w1', 'w2mpro_ep': 'w2'})[['mjd', 'w1', 'w2']],
               nw.rename(columns={'w1mpro': 'w1', 'w2mpro': 'w2'})[['mjd', 'w1', 'w2']]])
W['v'] = np.floor((W.mjd - 55000) / 60)
V = W.groupby('v').agg(mjd=('mjd', 'mean'), w1=('w1', 'median'), w2=('w2', 'median')).reset_index()
V['yr'] = (V.mjd - 51544.5) / 365.25 + 2000
B = V[V.w1 < V.w1.quantile(0.6)]
for col in ('w1', 'w2'):
    p, cv = np.polyfit(B.yr, B[col], 1, cov=True)
    print(f'3. {col}: out-of-dip trend over 2010-2024 = {p[0]*14:+.3f} +- {np.sqrt(cv[0,0])*14:.3f} mag ({len(V)} visits, {len(B)} out of dip)')
print('   visits with W1 > 0.3 mag faint:', np.round(V[V.w1 - V.w1.median() > 0.3].yr, 2).tolist())

# --- 4. dimming colour
for b in ('g', 'bp', 'rp'):
    g[f'd{b}'] = g[f'{b}_mag'] - g[f'{b}_mag'].quantile(0.8)
dd = g[g.dg > 0.3].dropna(subset=['dbp', 'drp'])
print(f'4. A_BP/A_RP on {len(dd)} dimmed Gaia epochs = {np.polyfit(dd.drp, dd.dbp, 1)[0]:.2f} (interstellar dust ~1.7)')

# --- 5. dust colour temperature from the W2/W3 excess (photosphere scaled from 2MASS K = 13.111)
h_, c_, k_ = 6.626e-34, 2.998e8, 1.381e-23
ZP = {'W2': (4.60, 171.8), 'W3': (11.56, 31.67)}
jy = lambda b, m: ZP[b][1] * 10 ** (-m / 2.5)
phot = {'W2': 13.111 - 0.06, 'W3': 13.111 - 0.08}
obs = {'W2': float(B.w2.median()), 'W3': float(aw.w3mpro_ep.median())}
ex = {b: jy(b, obs[b]) - jy(b, phot[b]) for b in obs}
Bn = lambda l, T: (c_ / (l * 1e-6)) ** 3 / (np.exp(h_ * c_ / (l * 1e-6) / (k_ * T)) - 1)
T = brentq(lambda T: Bn(11.56, T) / Bn(4.60, T) - ex['W3'] / ex['W2'], 100, 3000)
a_au = (0.86 * (P_PUB / 365.25) ** 2) ** (1 / 3)
print(f'5. W2 excess {ex["W2"]*1e3:.2f} mJy, W3 excess {ex["W3"]*1e3:.2f} mJy -> colour T ~ {T:.0f} K; '
      f'blackbody at a = {a_au:.3f} AU (M = 0.86, L = 0.60) ~ {278.3*0.60**0.25/np.sqrt(a_au):.0f} K')

# --- plot points: phase of each dip night vs year
pts = {s: [[round(y, 3), round(p, 3)] for y, p in zip(S.yr, S.ph)] for s, S in N[N.dip].groupby('s')}
pts['all nights (coverage)'] = [[round(y, 3), round(p, 3)] for y, p in zip(N[~N.dip].yr, N[~N.dip].ph)]
json.dump(pts, open('plot_points.json', 'w'))
