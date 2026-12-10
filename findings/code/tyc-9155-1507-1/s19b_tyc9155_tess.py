"""Fold 32 TESS sectors of TYC 9155-1507-1 at the Gaia P=37.7083 d; measure ellipsoidal amplitude, eclipse depth/phase, colour-free."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d = pd.read_csv('D:/CSETI/results/binaries/tess_TYC9155.csv')
d = d[(d.f > 0.5) & (d.f < 1.5)].copy()
d['f'] = d.groupby('sector').f.transform(lambda x: x / np.nanmedian(x))
# robust per-sector clip
d = d[d.groupby('sector').f.transform(lambda x: np.abs(x - x.median()) < 6 * 1.4826 * np.median(np.abs(x - x.median())) + 0.3)]
from astropy.timeseries import BoxLeastSquares, LombScargle
t, f = d.t.values, d.f.values
per = np.linspace(10, 45, 30001)
fr = np.sort(1/per); ls = LombScargle(t, f).power(fr); Pls = 1/fr[np.argmax(ls)]
print('LS best period (ellipsoidal = P/2 expected):', round(Pls, 4))
fr2 = np.linspace(1/39.0, 1/36.5, 25001); ls2 = LombScargle(t, f, nterms=2).power(fr2); P = 1/fr2[np.argmax(ls2)]
print('2-harmonic LS best P', round(P, 5))
ph = ((t - t.min()) / P) % 1
b = np.linspace(0, 1, 201); idx = np.digitize(ph, b) - 1
med = np.array([np.nanmedian(f[idx == k]) if (idx == k).sum() > 5 else np.nan for k in range(200)])
cen = (b[:-1] + b[1:]) / 2
print('binned min at phase', cen[np.nanargmin(med)].round(3), 'depth', (1 - np.nanmin(med)).round(4), 'max', np.nanmax(med).round(4))
o = np.argsort(med); print('lowest bins:', list(zip(cen[o[:8]].round(3), med[o[:8]].round(4))))
pd.DataFrame({'phase': cen, 'flux': med}).to_csv('D:/CSETI/results/binaries/tyc9155_tess_fold.csv', index=False)
fig, ax = plt.subplots(2, 1, figsize=(12, 8))
ax[0].plot(ph, f, ',', color='0.6', alpha=.3); ax[0].plot(cen, med, 'r-'); ax[0].set_ylim(0.7, 1.15); ax[0].set_title(f'TYC 9155-1507-1 TESS 32 sectors folded P={P:.4f} d')
for s, g in list(d.groupby('sector'))[::6]: ax[1].plot(g.t, g.f, '.', ms=1, label=s)
ax[1].legend(fontsize=6); plt.tight_layout(); plt.savefig('D:/CSETI/results/binaries/tyc9155_fold.png', dpi=65)
print('P used', P, 'T0', t.min())
