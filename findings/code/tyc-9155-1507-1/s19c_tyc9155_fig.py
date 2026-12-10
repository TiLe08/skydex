"""Infographic for TYC 9155-1507-1 (Gaia DR4 4642836492808530432): TESS fold, Gaia RV inner orbit, outer-orbit RV residuals."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
D = 'D:/CSETI/results/binaries/'
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, MUTED, GRID, PTS = '#1f2328', '#59636e', '#d8dee4', '#b9c2cc'
P, POUT = 37.714, 1417.5

# ---- TESS
d = pd.read_csv(D + 'tess_TYC9155.csv'); d = d[(d.f > 0.5) & (d.f < 1.5)].copy()
d['f'] = d.groupby('sector').f.transform(lambda x: x / np.nanmedian(x))
d = d[d.groupby('sector').f.transform(lambda x: np.abs(x - x.median()) < 6 * 1.4826 * np.median(np.abs(x - x.median())) + 0.3)]
TE = 1325.3247 + 0.322 * P  # primary eclipse epoch (BTJD) from fold minimum
ph = ((d.t - TE) / P + 0.25) % 1 - 0.25
b = np.linspace(-0.25, 0.75, 251); idx = np.digitize(ph, b) - 1
med = np.array([np.nanmedian(d.f.values[idx == k]) if (idx == k).sum() > 5 else np.nan for k in range(250)])
cen = (b[:-1] + b[1:]) / 2
# ---- Gaia RVs
p = pd.read_csv(D + 'gaia/bin_4642836492808530432_EPOCH_PARAMETERS_RVS_SINGLE.csv'); p = p[p.radial_velocity.notna()]
t = (p.obs_time_rv + 2455197.5 - 2457000).values; rv = p.radial_velocity.values; e = p.radial_velocity_error.values
m_in = lambda t, K, g, t0: g + K * np.sin(2 * np.pi * (t - t0) / P)
m_all = lambda t, K, g, t0, K3, t3: m_in(t, K, g, t0) + K3 * np.sin(2 * np.pi * (t - t3) / POUT)
a0, _ = curve_fit(m_in, t, rv, p0=[70, 0, 1330], sigma=e)
pa, _ = curve_fit(m_all, t, rv, p0=[*a0, 5, 1000], sigma=e, maxfev=20000)
K, g, t0, K3, t3 = pa
rms_in = np.std(rv - m_in(t, *a0)); rms_all = np.std(rv - m_all(t, *pa))
print(f'K={K:.2f} g={g:.2f} K3={K3:.2f} rms inner-only {rms_in:.2f} -> with outer {rms_all:.2f}')
rv_inner = rv - K3 * np.sin(2 * np.pi * (t - t3) / POUT)
phr = ((t - TE) / P + 0.25) % 1 - 0.25
res_outer = rv - m_in(t, K, g, t0)

fig = plt.figure(figsize=(16, 10), facecolor='white')
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], width_ratios=[1, 1, 1.25], hspace=0.42, wspace=0.28,
                      left=0.055, right=0.985, top=0.855, bottom=0.10)
fig.text(0.055, 0.945, 'TYC 9155-1507-1: an eclipsing giant that looks stripped, a heavy but UV-faint partner, and a third star',
         fontsize=17.5, color=INK, weight='bold')
fig.text(0.055, 0.905, 'Gaia DR4 4642836492808530432  ·  G = 10.6, ~1,270 pc, in Hydrus  ·  32 TESS sectors (2018-2025) + 33 Gaia RV epochs (2014-2019)',
         fontsize=12, color=MUTED)

def style(ax):
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=10); ax.grid(color=GRID, lw=0.6, alpha=0.6); ax.set_axisbelow(True)

ax = fig.add_subplot(gs[0, :])
ax.plot(ph, d.f, ',', color=PTS, alpha=0.25, rasterized=True)
ax.plot(cen, med, color=BLUE, lw=2.2)
ax.set_xlim(-0.25, 0.75); ax.set_ylim(0.80, 1.12)
ax.set_xlabel(f'orbital phase (period {P:.3f} days)', color=MUTED, fontsize=11); ax.set_ylabel('TESS brightness (relative)', color=MUTED, fontsize=11)
ax.set_title('Brightness over one 37.7-day orbit (all 32 TESS sectors folded)', loc='left', color=INK, fontsize=13)
ax.annotate('eclipse 1 (13% deep)\ngiant passes in front of its partner', xy=(0.0, 0.875), xytext=(0.07, 0.83), color=INK, fontsize=10.5,
            arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
ax.annotate('eclipse 2 (~9% deep)\npartner passes in front of the giant', xy=(0.5, 0.89), xytext=(0.30, 0.835), color=INK, fontsize=10.5,
            arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.8))
ax.text(0.20, 1.085, 'the slow two-humped wave is the giant itself: it is stretched into an egg shape by its partner\'s gravity',
        color=MUTED, fontsize=10.5, ha='center')
style(ax)

ax = fig.add_subplot(gs[1, 0])
ph_m = np.linspace(-0.25, 0.75, 400); tm = TE + ph_m * P
ax.plot(ph_m, m_in(tm, K, g, t0), color=MUTED, lw=1.4)
ax.plot(phr, rv_inner, 'o', ms=7, color=BLUE, mec='white', mew=1.5)
ax.set_xlim(-0.25, 0.75); ax.set_xlabel('orbital phase', color=MUTED, fontsize=11); ax.set_ylabel('velocity (km/s)', color=MUTED, fontsize=11)
ax.set_title(f'Giant swings by ±{K:.0f} km/s (Gaia spectra)', loc='left', color=INK, fontsize=13); style(ax)

ax = fig.add_subplot(gs[1, 1])
tt = np.linspace(t.min() - 50, t.max() + 50, 500)
ax.plot((tt - 1000) / 365.25 + 2017.68, K3 * np.sin(2 * np.pi * (tt - t3) / POUT), color=MUTED, lw=1.4)
ax.plot((t - 1000) / 365.25 + 2017.68, res_outer, 'o', ms=7, color=ORANGE, mec='white', mew=1.5)
ax.set_xlabel('year', color=MUTED, fontsize=11); ax.set_ylabel('left-over velocity (km/s)', color=MUTED, fontsize=11)
ax.set_title(f'A third star: {POUT/365.25:.1f}-year drift (±{abs(K3):.0f} km/s)', loc='left', color=INK, fontsize=13); style(ax)

ax = fig.add_subplot(gs[1, 2]); ax.axis('off')
txt = [('What we checked', INK, 'bold'),
       ('• TESS gives the same 37.714-day period; Gaia RVs fold on it', MUTED, None),
       (f'• Gaia’s 3.9-yr outer orbit cuts RV scatter {rms_in:.1f} → {rms_all:.1f} km/s', MUTED, None),
       ('• Nearest neighbour is 7.5 mag fainter: not a blend', MUTED, None),
       ('• Known only as an ASAS variable, at half the true period', MUTED, None),
       ('', MUTED, None),
       ('What it seems to be', INK, 'bold'),
       ('• A swollen 13 R☉ giant with very low gravity that nearly', MUTED, None),
       ('  fills its Roche lobe: likely stripped to ~0.2-0.4 M☉', MUTED, None),
       ('• A ~1.9 M☉ partner cooler than ~6,000 K. GALEX UV rules', MUTED, None),
       ('  out a normal A star; perhaps a puffed-up star that just', MUTED, None),
       ('  took the giant’s envelope (like "the Unicorn")', MUTED, None),
       ('', MUTED, None),
       ('Not yet confirmed', INK, 'bold'),
       ('• Needs high-resolution spectra to see the partner', MUTED, None)]
y = 0.98
for s, c, w in txt:
    ax.text(0.0, y, s, color=c, fontsize=10.6, weight=w, transform=ax.transAxes, va='top'); y -= 0.066
fig.text(0.055, 0.02, 'Data: ESA Gaia DR4, NASA TESS (SPOC/QLP), GALEX. Found by Neon (Gemini) in Gaia DR4; independently checked by Tim Lehmann (@TiLe08) with Claude.',
         fontsize=9.5, color=MUTED)
plt.savefig('D:/CSETI/results/tyc9155_infographic.png', dpi=150)
print('saved')
