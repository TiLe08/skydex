---
id: decam-2025-four-distant-worlds
name: "Four distant worlds in DECam images: TNO-CAND-21, TNO-CAND-22, 2015 FJ401 and 2019 CZ30"
batch_count: 4
short_description: "Two possibly new icy worlds beyond Neptune, and two known ones found again years after they were last seen"
claim: "Four trans-Neptunian objects measured on four nights (2025-02-01 to 2025-03-10) in public DECam images. TNO-CAND-22 (a 47.63 au, e 0.141, i 11.87 deg), traced back to 2014, stays in Neptune's 2:1 resonance in 10-million-year runs; it and TNO-CAND-21 (39.7 au from the Sun, i 22.6 deg, 37-day arc) match no object or unlinked sighting we could find and are discovery candidates. The other two are recoveries: 2015 FJ401 (arc 11 days to 10.0 years, including the unlinked 2017 tracklet GqrQ1K4) and 2019 CZ30 (59 days to 6.1 years)."
claim_type: "discovery candidates and recoveries"
status: candidate
kind: trans-neptunian-object
uat:
- Trans-Neptunian objects
- Classical Kuiper belt objects
- Resonant Kuiper belt objects
- Astrometry
- Orbit determination
moving: true
discoverer: "Tim Lehmann (@TiLe08), with Gemini (Google) and Claude (Anthropic). 2015 FJ401 and 2019 CZ30 were first seen by earlier observers on Mauna Kea, see credit"
discovered_date: '2026-12-26'
viewer: solar-orbit
images:
  cutouts:
  - src: findings/assets/decam-2025-four-distant-worlds/cand21.webp
    label: "TNO-CAND-21 · DECam i · 2025-02-20 · 42 images stacked"
  - src: findings/assets/decam-2025-four-distant-worlds/cand22.webp
    label: "TNO-CAND-22 · DECam i · 2025-02-20 · 37 images stacked"
  - src: findings/assets/decam-2025-four-distant-worlds/cand22_2017.webp
    label: "TNO-CAND-22 · DECam VR · 2017-03-26 · single image"
  - src: findings/assets/decam-2025-four-distant-worlds/fj401.webp
    label: "2015 FJ401 · DECam i · 2025-02-20 · 34 images stacked"
  - src: findings/assets/decam-2025-four-distant-worlds/cz30.webp
    label: "2019 CZ30 · DECam i · 2025-02-20 · 31 images stacked"
  crosshair: false
  fov_arcsec: 20
coords:
  ra_deg: 192.194569
  dec_deg: -2.463642
  epoch_mjd: 60726.350790
identifiers:
- TNO-CAND-21 (our label)
- TNO-CAND-22 (our label)
- 2015 FJ401
- GqrQ1K4 (MPC isolated tracklet, now linked to 2015 FJ401)
- 2019 CZ30
summary_rows:
- label: TNO-CAND-21
  value: 39.68 au from the Sun, i 22.6 deg
  dim: "a 43-47 au (68%), 43-53 au (95%); 4 nights, 37 days"
- label: TNO-CAND-22
  value: a 47.63 au, e 0.141, i 11.87 deg
  dim: "2:1 resonance with Neptune; 10 nights, 2014-2025"
- label: 2015 FJ401
  value: a 42.68 au, e 0.035, i 1.561 deg
  dim: "12 nights, 2015-2025; the MPC orbit had an a of 81.1 au"
- label: 2019 CZ30
  value: a 42.26 au, e 0.109, i 14.60 deg
  dim: "7 nights, 2019-2025; the MPC orbit had an a of 52.5 au"
- label: brightness
  value: i 23.4 to 24.0
  dim: on 2025-02-20, image zero points
viewer_data:
  export_pill: Two candidates and two recoveries beyond Neptune
  orbits_file: findings/code/decam-2025-four-distant-worlds/orbits.csv
reproduce:
  command: python3 findings/code/decam-2025-four-distant-worlds/refit.py
  files:
  - path: findings/code/decam-2025-four-distant-worlds/refit.py
    label: Orbit fits, scan of a and e, left-out nights and years, blind prediction and chance test
  - path: findings/code/decam-2025-four-distant-worlds/positions.csv
    label: Our 49 measured positions and the 24 published ones used
  - path: findings/code/decam-2025-four-distant-worlds/orbits.csv
    label: The four orbits with 68% ranges
  - path: findings/code/decam-2025-four-distant-worlds/results.json
    label: Output of the fits and tests
  - path: findings/code/decam-2025-four-distant-worlds/resonance.py
    label: TNO-CAND-22 followed for 10 million years
  - path: findings/code/decam-2025-four-distant-worlds/resonance.json
    label: Resonance angle in eight test runs
  repo: null
  data_inputs: NOIRLab Astro Data Archive, DECam programs 2024B-614257, 2014A-0415, 2016A-0397, 2017A-0367, 2019A-0332 and 2020A-0353; MPC observations of 2015 FJ401 and 2019 CZ30
credit:
  observed_by: "2025: DECam program 2024B-614257 (PI R. Monteiro-Oliveira, observer A. Zenteno). 2017 and 2019: DECam programs 2017A-0367 and 2019A-0332 (PI S. S. Sheppard; T. Abbott also observed on 2017-03-23). Older images of TNO-CAND-22: 2014A-0415 (A. von der Linden, A. Wright), 2016A-0397 (A. Wright), 2017A-0367 (S. S. Sheppard) and 2020A-0353 (T. Puzia). First sightings: 2015 FJ401 on Mauna Kea in March 2015 (MPC codes T09, Subaru, and 568); 2019 CZ30 with Subaru (T09) in February 2019. Tracklet GqrQ1K4 was reported to the MPC under the W84 program code of F. Valdes"
  measured_by: "Claude (Anthropic), after first measurements by Gemini (Google), working with T. Lehmann"
  found_by: "2025 images, and the 2017 and 2019 images of 2015 FJ401: Gemini (Google). Older images of TNO-CAND-22, matches to 2015 FJ401 and 2019 CZ30, and orbits: Claude (Anthropic). Project: T. Lehmann"
data:
  survey: DECam (W84)
  release: NOIRLab Astro Data Archive
  usage_rules: Public archival data
known_check:
  date: '2026-12-26'
  sources:
  - MPC distant-object list (10,387 objects), with joint orbit fits to the poorly tracked ones near each path
  - MPC isolated tracklet file
  - Skydex main, its orbit tables, and the 80 newest pull requests
  result: "TNO-CAND-12 and TNO-CAND-5 from our search turned out to be 2019 CZ30 and 2015 FJ401. TNO-CAND-21 and 22 match nothing: the best joint fits to known objects have chi2 above 86,000. With the 2014-2025 orbit of TNO-CAND-22, no poorly tracked object in a similar orbital plane was seen within 30 arcmin of its path, and no slow unlinked tracklet within 7 arcmin. Objects found by others but not yet published can't be checked."
reported_to: "not yet"
---

## Plain-language summary
We added up dozens of public telescope images along the paths of slow-moving objects, and four faint icy worlds beyond Neptune appeared. Two match nothing we could find in public lists, so they may be new. The other two had been seen for only 11 days in 2015 and two months in 2019, too briefly to find them easily again. One of the possibly new ones also shows up in images back to 2014. On average, it circles the Sun once for every two orbits of Neptune.

## Introduction
Many distant objects are designated from weeks of data and then effectively lost. The same images that show new objects can also bring lost ones back.

## Methods
Gemini shifted and stacked images from DECam program 2024B-614257. Claude measured every position again from the raw images, with each 2025 night split into two stacks that share no image. Stacks from other nights at the same places and motions show nothing (2019 CZ30 on 2025-03-10 had no such comparison).

For TNO-CAND-22 we searched older DECam images along its possible paths. Each detection had to be absent from images of the same spot at other times, and look like a star rather than a cosmic ray in the raw pixels. To look for known objects, we fitted our positions together with published ones of poorly tracked objects near each path.

## Results
All four objects appear in both halves of all four 2025 nights. The orbits fit with typical errors of 0.05 to 0.13 arcsec.

| Object | Sun distance 2025 (au) | a (au) | e | i (deg) | chi2 / dof |
|---|---|---|---|---|---|
| TNO-CAND-21 | 39.68 ± 0.02 | 43-47 | 0.08-0.30 | 22.57 ± 0.10 | 10.5 / 10 |
| TNO-CAND-22 | 50.41 | 47.628 ± 0.004 | 0.1411 | 11.8724 | 36.6 / 34 |
| 2015 FJ401 | 43.35 | 42.682 ± 0.004 | 0.0351 | 1.5612 | 25.6 / 48 |
| 2019 CZ30 | 39.05 | 42.260 ± 0.004 | 0.109 | 14.595 | 33.7 / 30 |

Ranges are 68%. TNO-CAND-22 was found in 2014, 2016, 2017 and 2020. Each year lies within about 0.4 arcsec of where the other years put it. In eight 10-million-year runs, its 2:1 resonance angle with Neptune swings only between 63 and 118 degrees.

The 2017-2025 orbit of 2015 FJ401 predicts its 2015 positions to within 0.3 arcsec. For 2019 CZ30, none of 300 random shifts of the 2025 positions came close to fitting (best chi2 3,326, against 33.7).

## Discussion
TNO-CAND-21 has only 37 days of data. Its distance and tilt are solid, but its orbit size is not: the 95% range is 43 to 53 au, and 43 to 62 au without our weak preference for round orbits. We therefore don't assign it to a class. A search of 2014 images covering about half of its possible path, and of shallower ones from 2018 to 2021, found nothing convincing. That doesn't rule it out. New images in spring 2027 would settle its orbit.

The weakest stacks reach only signal-to-noise 4.3 to 5.8 (2019 CZ30 in 2025, TNO-CAND-22 in 2016). Older positions of 2015 FJ401 and TNO-CAND-22 come mostly from single exposures. For TNO-CAND-22, 2017 rests on one image, because a cosmic ray crosses the object in the second. One 2020 image was dropped because of a faint star underneath. We left out two more objects from the same images because their evidence is still incomplete.

## Corrections
- 2026-12-26: TNO-CAND-22 now has an orbit from 2014 to 2025 instead of a 37-day arc. The first version gave a 47-50 au and e 0.08-0.25, and the new values lie inside those ranges. The ranges of TNO-CAND-21 now come from a direct scan (e 0.08-0.30, before 0.10-0.30).
