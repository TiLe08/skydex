# Testing displaced W3 emission near Gaia DR3 1376763865657488512

Tim Lehmann (@TiLe08), 17 December 2026. Analysis and code prepared with OpenAI Codex (Astra).

## Reproduce

Run from the root of the SkyDex repository with Python 3 and the packages below. The analysis writes survey images and results to a separate directory. It only requests missing files. If a survey is temporarily unavailable, rerun the same command later. An existing complete data directory works offline.

```sh
python3 -m pip install numpy scipy astropy matplotlib pillow requests
python3 findings/followups/gaia-dr3-1376763865657488512/code/wise-offset-template-test/audit.py --out j1549-run
```

Tested with Python 3.13.7, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3, Matplotlib 3.10.6 and Requests 2.34.2. The figure requires Pillow with WebP support. The output comprises six CSV files, the figure and the FITS cache. Small numerical or image-encoding differences may occur across software versions.

## Inputs and geometry

- [Legacy Surveys viewer](https://www.legacysurvey.org/viewer?ra=237.250649&dec=38.990026&layer=ls-dr10&zoom=16), ls-dr10-resid, grz, 80 pixels at 0.262 arcsec per pixel. I use g and r. The 1.6–7 arcsec residual sums include a western feature. They do not isolate the northeast light.
- [Pan-STARRS1](https://ps1images.stsci.edu/cgi-bin/ps1cutouts?pos=237.250649+38.990026), 160-pixel g, r and i stacks, skycell 2132.070. A Gaussian fit locates the stellar core in each stack. Subtracting the half-turn image suppresses symmetric stellar light and creates a negative reflection of real asymmetric structure.
- [AllWISE Atlas](https://irsa.ipac.caltech.edu/Missions/wise.html), W1 and W3 intensity cutouts requested at 1440 arcsec from tile 2380p393_ac51. The field ends at the tile boundary. Both images share a 1.375 arcsec grid.

Angles are degrees east of north. Offsets are arcseconds. The optical search uses the previously reported northeast quadrant, from 2 to 5 arcsec. The Legacy reference is the input Gaia coordinate (237.250649°, +38.990026°). PS1 uses the fitted center. No precise common-epoch optical astrometry is implied. The primary offset uses the smoothed Legacy g peak, chosen independently of W3. The direction scan reuses the same W3 pixels.

## Reference selection and fitting

1. Find W3 maxima above eight robust field scatters (1.4826 times the median absolute deviation), using a 13 pixel square maximum filter. Retain finite interior stamps with W1 peak above two image units, core widths between 1.7 and 5 arcsec, and fitted centers within 5 arcsec (W1) and 3 arcsec (W3) of the W3 maximum. These are exploratory quality cuts. No threshold on relative shift was used.
2. Select reference sources with W1 peak above 50 image units and peak signal in the 8–13 pixel annulus below 10% of the central peak. No assumption that every reference is a single star is required. The field median offset is subtracted component by component for the position diagram.
3. Separately, resample each W3 stamp about its own W1 center. Subtract the median over 14–17 arcsec and normalize within 11 arcsec, then median-stack the references. This template already contains the local band registration. Do not subtract the field shift again. The target never contributes to a template. Each control is omitted from its own template.
4. Fit signed amplitudes with ordinary least squares plus a constant or planar sky. Fraction is the coefficient of the offset template divided by the sum of both coefficients. Negative values in the controls quantify scatter about zero. The primary fit uses a 12 arcsec radius, a planar sky, and the Legacy g peak. Multiply by 2.76 mJy only for a rough scale, since catalog photometry can be biased by blending.
5. For a single component allow position changes up to 3 arcsec per axis and optional circular or elliptical convolution with Gaussian widths up to 4 arcsec. An ellipse with free center has five shape and position parameters in addition to its amplitude and sky. This flexibility can absorb a close pair, extended emission or imperfections in the template. The residuals are descriptive and have no formal probability interpretation.

## Output tables

| File | Contents |
|---|---|
| optical.csv | Filter, peak location, separation and Legacy annular photometry in nanomaggies |
| field.csv | Candidate references and target, fitted W1 coordinates in degrees, selection and Gaussian W3 minus W1 offsets before registration |
| controls.csv | Reference two-component fit and leave-one-out null tests at the same relative displacement |
| leaveout.csv | Refit of the target omitting each reference in turn |
| fits.csv | Three optical positions, three fitting radii and two sky models. Single-profile rows repeat across optical positions. RMS is in native image units. Additional blur sigma and fitted displacements are in arcseconds |
| directions.csv | Fixed-separation scan in 5° steps. Select the minimum RMS among fits with both amplitudes positive |

The range across settings is a model sensitivity check. It excludes neither a more complex background source nor a contribution from dust at the star. The templates assume W1 traces the star. Eleven references, correlated Atlas pixels, survey color differences and spatial variation of the point-spread function preclude a precise deblend or a rare-event false-alarm rate. No W4 decomposition or redshift measurement was attempted.

## Credits

The parent finding and the first image checks are credited on [SkyDex](https://skydex.org/gaia-dr3-1376763865657488512). Ricardo Pinho reported the automated classification and subsequent residual-image check in the [December scorecard](https://skydex.org/technosignature-claims-scorecard-2026). Survey data come from the [DESI Legacy Imaging Surveys](https://www.legacysurvey.org/acknowledgment/), [Pan-STARRS1 at STScI](https://outerspace.stsci.edu/display/PANSTARRS/Pan-STARRS1+data+archive+home+page) and AllWISE at NASA/IPAC IRSA. WISE is a joint project of UCLA and JPL/Caltech funded by NASA.
