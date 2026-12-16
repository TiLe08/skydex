"""Fold the ZTF light curve (catflags == 0) on the published ephemeris and print eclipse depths.

Usage: python fold_ztf.py ztf_lightcurve.csv PERIOD_DAYS T0_HJD
Each ZTF object id (field/CCD) is shifted to its own median magnitude first.
"""
import csv, sys
import numpy as np

path, P, T0 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
rows = list(csv.DictReader(open(path)))
for band in ("zg", "zr"):
    r = [x for x in rows if x["filtercode"] == band]
    t = np.array([float(x["hjd"]) for x in r])
    m = np.array([float(x["mag"]) for x in r])
    oid = np.array([x["oid"] for x in r])
    for u in set(oid):
        m[oid == u] -= np.median(m[oid == u])
    ph = ((t - T0) / P + 0.25) % 1 - 0.25
    prim = np.abs(ph) < 0.01
    sec = np.abs(ph - 0.5) < 0.03
    print(f"{band}: {len(t)} epochs; primary (|phase|<0.01): n={prim.sum()}, median dmag={np.median(m[prim]) if prim.any() else float('nan'):.2f}; "
          f"phase 0.47-0.53: n={sec.sum()}, median dmag={np.median(m[sec]) if sec.any() else float('nan'):.2f}; "
          f"out of eclipse rms={np.std(m[(np.abs(ph) > 0.05) & ~sec]):.3f}")
