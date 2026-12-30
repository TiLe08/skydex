# 2025 NJ192 on four additional DECam nights

## Refit the two orbits

Run `python reciprocal.py` here with Python 3, Astropy, NumPy and SciPy. It reads only the included files. Both solutions use equal angular weights, topocentric parallax, iterated light time, and perturbations from the Sun and eight planets with the Earth and Moon treated together. The reported RMS is the square root of the mean of squared angular separations on the tangent plane. The elements are approximate barycentric values at MJD 58360 TDB in the J2000 ecliptic frame.

Each seed file contains a separate approximate two-body starting vector (equatorial positions in au, velocities in au/day at that epoch) calculated with the corresponding DECam group and Rubin. The six coordinates are then fitted freely. The tests that omit one night use the converged four-night solution as a starting point. The two artificial declination shifts test how easily a six-year fit can absorb a wrong position. Even shifting all four nights by 60″ leaves a combined RMS below 0.6″. The useful check is the prediction from the other archive positions.

In joint.csv, mjd gives UTC, ra and dec are degrees and site is the MPC observatory code. For stack rows, night means the local observing night at CTIO. The other dates are UTC. Use mjd for all calculations. Decimal precision preserves the fit inputs and does not indicate accuracy.

- stack — Eight disjoint half-night centroids from this reduction. The times average the exposure midpoints. Centroids within one night share the same astrometric calibration environment.
- rubin — All 24 X05 positions returned for 2025 NJ192 by the [Minor Planet Center](https://data.minorplanetcenter.net/api/get-obs) on 2026-12-30 (ADES_DF). Both fits share these observations.
- cerati — The three probable W84 positions in Gioele Cerati’s [published table](https://github.com/macrogrants/skydex/blob/3c27592dab36ddc0239d8ed20adeded4bb5b6b7f/findings/code/rubin-discoveries-decam-precoveries/psv/archival_positions_ades.psv), [arXiv:2611.38833](https://arxiv.org/abs/2611.38833). They were excluded from our four-night fit and image search.

## Repeat the image measurement

Use [NOIRLab Astro Data Archive](https://astroarchive.noirlab.edu/) program 2019B-0403, DECam on the Blanco 4 m telescope at Cerro Tololo. Retrieve the science images named in frames.csv. Put one copy of each in an input directory. Either the original file or a chip extraction preserving the primary header, named CCD and WCS works. From a separate empty output directory run `python /path/to/pixels.py /path/to/input` with pandas, Matplotlib and Pillow in addition to the packages above. The program writes recovered.csv, the stack arrays, and recovered.webp. It checks all twelve measurements against scores.csv.

frames.csv gives the exposure number, start MJD UTC, duration in seconds, midpoint MJD UTC, filter, filename, CCDNUM, zero-based trial center x and y, observing night, trial center in degrees and predicted shifts in pixels east and north. Each night’s motion came from a preliminary two-body fit to the other 2019 nights in the search. These fixed tracks let readers reproduce the targeted stacks. The original search selected the field and the positions before this test.

Each time block has its own stationary median per filter. Resample at 0.263″ per pixel, smooth with a 1.6 pixel Gaussian, clip and average along each track. Mask pixels covered by fewer than 85% of frames. Within 5 pixels of center measure the maximum relative to the median and 1.4826 times the median absolute deviation in the 12–46 pixel annulus. In scores.csv, peak, rev and rot refer to predicted, reversed and perpendicular motion. Peaks are correlated and have a search radius. They do not measure false alarm probabilities. The Gaussian centroid uses a 7 pixel fitting radius. Sigma is its width in pixels, valid counts images at center, and amplitude is in normalized image units.

Gemini identified the possible association. The reanalysis used Codex for image measurement and numerical integration and Claude’s orbital fitting utilities for initial tracks and starting vectors. These are candidate archival positions. No measurements were submitted to the MPC.
