"""Run with NumPy, pandas, matplotlib and Pillow. Output is written to the current directory."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).parent
ga = pd.read_csv(root / 'visits.csv').groupby('v').median()
ga['dt'] = pd.to_datetime(ga.g_obs_time + 2455197.5, unit='D', origin='julian')
baseline = ga.g_obs_time < 3400
high = ga.g_obs_time > 3433
assert baseline.sum() == 41 and high.sum() == 7
for col in ['g_mag', 'bp_mag', 'rp_mag']:
    ga[col] -= ga.loc[baseline, col].median()
    print('Gaia median gain', col, ga.loc[high, col].median())
print('High-state visit span in days', np.ptp(ga.g_obs_time[high].values))

target = 494700894
s = pd.read_csv(root / 'field.csv')
s['dt'] = pd.to_datetime(s.image_id.astype(str), format='%Y%m%d%H%M%S')
for band in ['g', 'r', 'i', 'z']:
    sample = s[s['filter'] == band]
    pre = sample[sample.dt < '2019-01-01'].groupby('object_id')[['mag_psf', 'x', 'y']].median()
    during = sample[sample.dt.dt.date == pd.Timestamp('2019-08-15').date()].set_index('object_id')
    delta = (pre - during[['mag_psf', 'x', 'y']]).dropna()
    ref = delta.drop(target)
    gain, x, y = delta.loc[target] - ref.median()
    print('SkyMapper', band, 'references', len(ref), 'gain', gain, 'offset', np.hypot(x, y))

month = pd.read_csv(root / 'months.csv', parse_dates=['dt']).set_index('dt')
month = month[month['size'] >= 5]
ir = pd.read_csv(root / 'infrared.csv')
ir['dt'] = pd.to_datetime(ir.mjd + 2400000.5, unit='D', origin='julian')
ir['season'] = ir.dt.dt.year * 2 + (ir.dt.dt.month > 7).astype(int)
for cut in [1, 2, 4]:
    j = ir[ir.dist < cut]
    base = j.loc[j.dt < '2019-01-01', 'w1mpro'].median()
    b = j.groupby('season').agg(w1=('w1mpro','median'), n=('mjd','size'), t=('dt','median'))
    b['gain'] = base - b.w1
    print('Radius', cut, 'arcsec, N', len(j), 'baseline', base, 'peak', b.gain.max())
    if cut == 2:
        w = b.copy()
        print('Peak flux ratio', 10**(0.4 * w.gain.max()))
        print(w.tail(11))
        assert len(j) == 3015 and np.isclose(w.gain.max(), 0.8685)
controls = pd.read_csv(root / 'controls.csv')
print('Other W1 sources', controls[controls.x != 0].gain20.values)

fig, axs = plt.subplots(4, 1, figsize=(10, 9.5), sharex=True)
fig.subplots_adjust(left=.095, right=.965, top=.856, bottom=.10, hspace=.31)
fig.text(.095, .944, 'TIC 389564766   /   Two infrared brightenings', weight='bold', size=18, color='#162f42')
fig.text(.095, .904, 'Gold marks the seven bright Gaia visits. Positive values mean more light than the earlier baseline.', size=10, color='#395266')
blue, teal, red = '#3165a0', '#00776e', '#c05832'
for col, label, colour in [('bp_mag','BP',blue), ('g_mag','G',teal), ('rp_mag','RP',red)]:
    axs[0].plot(ga.dt, ga[col], 'o', ms=4, color=colour, label=label)
axs[0].set_ylim(-.085, .69)
for band, colour in [('g',blue), ('i',red)]:
    a = s[(s['filter'] == band) & (s.object_id == target)]
    gain = a[a.dt < '2019-01-01'].mag_psf.median() - a.mag_psf
    axs[1].errorbar(a.dt, gain, yerr=a.e_mag_psf, fmt='o', ms=4, capsize=2, color=colour, label=band)
axs[2].plot(month.index + pd.Timedelta(days=14), month['median'], 'o', ms=3.7, color=teal, label='g, monthly median')
axs[2].set_ylim(-.03, .225)
axs[3].plot(w.t, w.gain, 'o-', lw=1, ms=4, color='#814593', label='W1, seasonal median')
axs[3].set_ylim(-.12, 1.18)
for ax, title in zip(axs, ['Gaia  /  field-corrected visits', 'SkyMapper  /  PSF photometry',
                           'ASAS-SN  /  camera baselines', 'NEOWISE  /  3.4 µm']):
    ax.axhline(0, color='#98acb9', lw=.8, zorder=-2)
    ax.axvspan(ga.dt[high].min(), ga.dt[high].max(), color='#ecdca6', alpha=.42, zorder=-3)
    ax.set_ylabel('Gain (mag)')
    ax.set_title(title, loc='left', size=10, weight='bold', color='#274459')
    ax.spines[['right','top','left']].set_visible(False)
    ax.grid(axis='y', color='#e5edf0', zorder=-4)
    ax.legend(frameon=False, loc='upper right', ncol=3, fontsize=9)
axs[-1].set_xlim(pd.Timestamp('2014-06-01'), pd.Timestamp('2027-01-01'))
fig.text(.095, .039, 'The final Gaia RP point is discrepant.  •  ESA / Gaia / DPAC, SkyMapper DR4, ASAS-SN Sky Patrol V3, NASA / IPAC', fontsize=8.5, color='#395266')
fig.savefig('rise.webp', dpi=125, pil_kwargs={'quality': 90})
