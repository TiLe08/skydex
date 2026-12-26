# Notes on the measurements

**2025 images.** Each night of DECam program 2024B-614257 was split into two stacks that share no image. Stacks from other nights at the same places and motions show nothing. The exception is 2019 CZ30 on 2025-03-10, which had no such comparison. Its halves that night reach only signal-to-noise 5.8 and 4.6.

**TNO-CAND-22 in older images.**
- 2014 (i) and 2016 (r, g): stacks along the predicted motion. The weakest are the second r half (4.9) and the g stack (4.3) of 2016.
- 2017 and 2020: single exposures. Each detection had to be absent from images of the same spot at other times, and look like a star rather than a cosmic ray in the raw pixels.
- Not used: the second 2017 image, where a cosmic ray crosses the object, and the image of 2020-02-28 05:00 UT, where a faint star lies underneath.
- Leaving out one year at a time, the rest predict it within about 0.4 arcsec (`results.json`).

**2015 FJ401.** The 2017 and 2019 positions come from single exposures.

**2019 CZ30.** Chance test: the 2025 positions were shifted together to 300 random places within 1.5 degrees in each axis and refitted. The best chi2 was 3,326, against 33.7 for the real positions.

**TNO-CAND-21.**
- Its a and e come from a direct scan. The 68% ranges are a 43-47 au and e 0.08-0.30. At 95%, a is 43-53 au, or 43-62 au without the weak preference for round orbits.
- Older images searched without a convincing detection: 2014 images covering about half of its possible path, and shallower ones from 2018 to 2021. This does not rule the object out.

**Resonances.** Eight integrations of 10 million years per object with the four giant planets (`resonance.py`, `resonance.json`).
- TNO-CAND-22, 2:1: the angle stays between 62.9 and 118.3 degrees in all eight.
- 2015 FJ401, 5:3: the angle takes all values evenly, so it is not in this resonance. With e 0.035 and i 1.6 degrees it is a cold classical object.
- 2019 CZ30, 5:3: in seven of eight runs the angle spends more than 80% of the time within 120 degrees of 180 (67% would be random), but it passes through nearly all values in every run. It is at the edge of the resonance.

**Fit quality.** chi2 / degrees of freedom: TNO-CAND-22 36.6/34, TNO-CAND-21 10.5/10, 2015 FJ401 25.6/48, 2019 CZ30 33.7/30.

**Brightness.** i magnitudes are the means of the two half-night stacks of 2025-02-20 in `positions.csv`, from image zero points.

**Known-object check.** Our positions were fitted together with the published ones of poorly tracked objects near each path. A search by distance on the sky alone misses these, because their predicted places can be off by a degree or more.

**Left out.** Two more objects from the same images, because their evidence is incomplete.
