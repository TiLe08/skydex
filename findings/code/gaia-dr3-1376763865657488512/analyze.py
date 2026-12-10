"""Reproduce the numbers in the Skydex entry gaia-dr3-1376763865657488512.

Star: Gaia DR3 1376763865657488512 (M dwarf, 73 pc). It shows a mid-infrared (WISE W3/W4) excess that a
Dyson-sphere-style SED model reads as ~0.9% of starlight re-emitted at ~210 K. Legacy Survey DR10 residual
images show an extended background galaxy right under / next to the star, inside the 6.5" W3 beam.

Steps (all public data, no login):
 1. Gaia DR3 + AllWISE/2MASS photometry from IRSA TAP.
 2. Star-only blackbody vs star + warm blackbody fit (energy-conserving 'gamma' model, Hephaistos-style).
 3. Legacy Survey DR10 image + Tractor residual FITS cutouts (grz, 0.262"/pix), residual flux 1.6-7" from the star.
Run: python analyze.py   (needs numpy scipy astropy pyvo requests)
"""
import io, json, numpy as np, requests, pyvo
from astropy.io import fits
from scipy.optimize import least_squares

SID, RA, DEC = 1376763865657488512, 237.250649, 38.990026      # Gaia DR3, epoch 2016.0
h, c, k = 6.626e-34, 2.998e8, 1.381e-23
B = {'G': (0.622, 3228.75), 'BP': (0.511, 3552.01), 'RP': (0.777, 2554.95), 'J': (1.235, 1594), 'H': (1.662, 1024),
     'Ks': (2.159, 666.7), 'W1': (3.35, 309.54), 'W2': (4.60, 171.79), 'W3': (11.56, 31.676), 'W4': (22.09, 8.36)}

def bb(lam, T):
    nu = c / (lam * 1e-6); return 2 * h * nu ** 3 / c ** 2 / np.expm1(np.minimum(h * nu / (k * T), 700))

def model(p, lam):
    ls, Ts, Td, g = p
    return 10 ** ls * ((1 - g) * bb(lam, Ts) + g * (Ts / Td) ** 4 * bb(lam, Td))

tap = pyvo.dal.TAPService('https://irsa.ipac.caltech.edu/TAP')
w = tap.run_sync(f"""SELECT w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,w4sigmpro,j_m_2mass,j_msig_2mass,
    h_m_2mass,h_msig_2mass,k_m_2mass,k_msig_2mass,ph_qual FROM allwise_p3as_psd
    WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},{3/3600}))=1""").to_table()[0]
g = tap.run_sync(f"SELECT phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,parallax FROM gaia_dr3_source WHERE source_id={SID}").to_table()[0]
mags = {'G': (g['phot_g_mean_mag'], .02), 'BP': (g['phot_bp_mean_mag'], .03), 'RP': (g['phot_rp_mean_mag'], .02),
        'J': (w['j_m_2mass'], w['j_msig_2mass']), 'H': (w['h_m_2mass'], w['h_msig_2mass']), 'Ks': (w['k_m_2mass'], w['k_msig_2mass']),
        'W1': (w['w1mpro'], w['w1sigmpro']), 'W2': (w['w2mpro'], w['w2sigmpro']), 'W3': (w['w3mpro'], w['w3sigmpro']), 'W4': (w['w4mpro'], w['w4sigmpro'])}
bands = list(B)
lam = np.array([B[b][0] for b in bands]); fl = np.array([B[b][1] * 10 ** (-0.4 * float(mags[b][0])) for b in bands])
er = np.array([fl[i] * max(float(mags[b][1]), .03) * .921 for i, b in enumerate(bands)])
i0 = int(np.argmin(abs(lam - 1.2))); ls0 = np.log10(fl[i0] / bb(lam[i0], 3300))
def res(p, dust):
    q = p if dust else [p[0], p[1], 300, 0]
    return (np.log10(model(q, lam)) - np.log10(fl)) / (er / fl / np.log(10))
star = least_squares(res, [ls0, 3300], args=(False,), bounds=([ls0 - 3, 2300], [ls0 + 3, 7000]))
dust = min((least_squares(res, [ls0, 3300, t, .01], args=(True,), bounds=([ls0 - 3, 2300, 50, 0], [ls0 + 3, 7000, 1200, .9]))
            for t in (150, 300, 600)), key=lambda r: r.cost)
phot = model(list(star.x) + [300, 0], lam)
out = dict(distance_pc=1000 / float(g['parallax']), ph_qual=str(w['ph_qual']),
           flux_mJy={b: float(f * 1e3) for b, f in zip(bands, fl)}, photosphere_mJy={b: float(f * 1e3) for b, f in zip(bands, phot)},
           W3_excess_ratio=float(fl[8] / phot[8]), W4_excess_ratio=float(fl[9] / phot[9]),
           star_only=dict(T=float(star.x[1]), chi2=float(2 * star.cost)),
           star_plus_warm=dict(T_star=float(dust.x[1]), T_warm=float(dust.x[2]), gamma=float(dust.x[3]), chi2=float(2 * dust.cost)))
# Legacy Survey DR10 image + residual cutouts
yy, xx = np.mgrid[:80, :80]; r = np.hypot(xx - 39.5, yy - 39.5) * 0.262
for layer in ('ls-dr10', 'ls-dr10-resid'):
    d = fits.getdata(io.BytesIO(requests.get('https://www.legacysurvey.org/viewer/fits-cutout', timeout=60,
        params=dict(ra=RA, dec=DEC, layer=layer, pixscale=0.262, size=80, bands='grz')).content))
    if layer == 'ls-dr10-resid':
        resid = {}
        for i, b in enumerate('grz'):
            sky = np.median(d[i][r > 9]); m = (r > 1.6) & (r < 7)
            f = d[i][m].sum() - sky * m.sum(); resid[b] = dict(nanomaggies=float(f), mag=float(22.5 - 2.5 * np.log10(f)))
        out['ls_dr10_residual_1p6_to_7arcsec'] = resid
print(json.dumps(out, indent=1))
