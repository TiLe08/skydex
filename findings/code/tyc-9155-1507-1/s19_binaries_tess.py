"""Independent TESS check of Gemini's three binaries (TYC 9155-1507-1, Gaia DR4 6211778390953898752, 4072589080760933376).
Downloads TESS light curves (SPOC / TESS-SPOC / QLP), saves stitched CSVs and quick-look plots in results/binaries/."""
import truststore; truststore.inject_into_ssl()
import warnings, numpy as np, pandas as pd, lightkurve as lk, matplotlib
warnings.filterwarnings('ignore'); matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = 'D:/CSETI/results/binaries/'
import os; os.makedirs(OUT, exist_ok=True)
T = [('TYC9155', 'TIC 31963492', 37.71316, 40), ('G6211778', 'TIC 76318810', 22.1945, 12), ('G4072589', 'TIC 154693803', None, 12)]
for name, tic, P, maxn in T:
    sr = lk.search_lightcurve(tic)
    print(name, tic, 'products:', len(sr), sorted(set(sr.author)) if len(sr) else '')
    if not len(sr): continue
    tab = sr.table.to_pandas()
    pref = [a for a in ('SPOC', 'TESS-SPOC', 'QLP', 'TGLC', 'GSFC-ELEANOR-LITE') if a in set(sr.author)]
    rows = []
    for s in sorted(set(tab.mission)):
        sub = [i for i in range(len(sr)) if sr.mission[i] == s and sr.author[i] in pref]
        if sub: rows.append(sorted(sub, key=lambda i: pref.index(sr.author[i]))[0])
    rows = rows[:maxn]
    lcs = []
    for i in rows:
        try:
            lc = sr[i].download(quality_bitmask='default')
            col = 'pdcsap_flux' if 'pdcsap_flux' in lc.colnames and np.isfinite(lc['pdcsap_flux']).sum() > 100 else 'flux'
            lc = lc.select_flux(col).remove_nans().normalize()
            lcs.append(pd.DataFrame({'t': lc.time.value, 'f': np.asarray(lc.flux.value), 'sector': sr.mission[i], 'author': sr.author[i]}))
        except Exception as e:
            print('  fail', sr.mission[i], str(e)[:60])
    if not lcs: continue
    d = pd.concat(lcs); d.to_csv(OUT + f'tess_{name}.csv', index=False)
    print('  sectors used', d.sector.nunique(), 'points', len(d), 'authors', d.author.unique())
    fig, ax = plt.subplots(2, 1, figsize=(12, 7))
    ax[0].plot(d.t, d.f, 'k.', ms=1); ax[0].set_title(f'{name} {tic}')
    if P:
        ph = ((d.t - d.t.min()) / P) % 1
        ax[1].plot(ph, d.f, 'k.', ms=1); ax[1].set_xlabel(f'phase, P={P}')
    plt.tight_layout(); plt.savefig(OUT + f'tess_{name}.png', dpi=60); plt.close()
print('done')
