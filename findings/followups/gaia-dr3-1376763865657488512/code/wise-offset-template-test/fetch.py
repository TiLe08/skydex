"""Fetch public survey inputs for J154900.14+385924.1. No login or API key."""
import argparse
import time
from pathlib import Path
import requests
from astropy.io import fits
from astropy.wcs import WCS

RA, DEC = 237.250649, 38.990026
TILE = "2380p393_ac51"


def inputs():
    yield ("legacy.fits", "https://www.legacysurvey.org/viewer/fits-cutout",
           dict(ra=RA, dec=DEC, layer="ls-dr10-resid", pixscale=.262,
                size=80, bands="grz"))
    for band in "gri":
        path = f"/rings.v3.skycell/2132/070/rings.v3.skycell.2132.070.stk.{band}.unconv.fits"
        yield (f"ps1-{band}.fits", "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
               dict(ra=RA, dec=DEC, size=160, format="fits", red=path))
    for band in (1, 3):
        base = "https://irsa.ipac.caltech.edu/ibe/data/wise/allwise/p3am_cdd"
        yield (f"w{band}.fits", f"{base}/23/2380/{TILE}/{TILE}-w{band}-int-3.fits",
               dict(center=f"{RA},{DEC}", size="1440arcsec", gzip="false"))


def validate(name, file):
    image, h = fits.getdata(file, header=True)
    if name.startswith("w"):
        if h["COADDID"] != TILE or int(h["BAND"]) != int(name[1]):
            raise ValueError(f"{name}: unexpected Atlas tile or band")
    elif name.startswith("legacy"):
        if image.shape != (3, 80, 80) or h["BANDS"] != "grz":
            raise ValueError("Check Legacy band ordering and size")
    elif image.shape != (160, 160):
        raise ValueError("Check PS1 stack size")
    x, y = WCS(h).celestial.all_world2pix([[RA, DEC]], 0)[0]
    if not (10 < x < image.shape[-1]-10 and 10 < y < image.shape[-2]-10):
        raise ValueError(f"{name}: sky position outside cutout")


def fetch(folder):
    folder.mkdir(exist_ok=True, parents=True)
    for name, url, params in inputs():
        file = folder / name
        if file.exists():
            validate(name, file)
            continue
        print("Retrieving", name, flush=True)
        for delay in (0, 8, 24):
            time.sleep(delay)
            try:
                r = requests.get(url, params=params, timeout=(15, 110))
                r.raise_for_status()
                tmp = file.with_suffix(".part")
                tmp.write_bytes(r.content)
                validate(name, tmp)
                tmp.replace(file)
                break
            except (requests.RequestException, OSError, ValueError):
                if delay == 24:
                    raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("j1549-run"))
    fetch(parser.parse_args().out / "data")
