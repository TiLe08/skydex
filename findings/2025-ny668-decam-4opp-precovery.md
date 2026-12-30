---
id: 2025-ny668-decam-4opp-precovery
name: "2025 NY668"
short_description: "DECam images from 2021 and 2022 could extend this Kuiper belt object's observed arc from 498 to 1,888 days"
claim: "Six positions from three DECam nights match the orbit of 2025 NY668. A joint fit with 17 Rubin measurements gives a radial RMS of 0.13 arcsec."
claim_type: precovery
kind: trans-neptunian-object
uat:
  - Trans-Neptunian objects
  - Astrometry
moving: true
discoverer: Tim Lehmann (@TiLe08)
discovered_date: '2026-12-30'
viewer: figure
images:
  survey: auto
  fov_arcsec: 90
  figure: findings/assets/2025-ny668-decam-4opp-precovery/ny668.webp
  figure_caption: "Each row at left shows the source in both halves of a night and a reversed-motion control. The right columns show tentative 2017 detections and comparison images at the same sky positions. Only the 2021 and 2022 DECam measurements enter the joint fit."
  crosshair: false
coords:
  ra_deg: 351.98151122
  dec_deg: -5.86014943
  epoch_mjd: 59467.13702523
identifiers:
  - "2025 NY668"
  - "_PN00Jj"
summary_rows:
  - label: Proposed observation arc
    value: "1,888 days from September 2021 to November 2026"
  - label: Estimated orbital period
    value: "274 years"
  - label: Semimajor axis
    value: "42.23 au"
  - label: Joint radial RMS
    value: "0.13 arcsec across 23 positions"
reproduce:
  command: python3 findings/code/2025-ny668-decam-4opp-precovery/orbit.py
  files:
    - path: findings/code/2025-ny668-decam-4opp-precovery/orbit.py
      label: "Fit the orbit and predict withheld observations"
    - path: findings/code/2025-ny668-decam-4opp-precovery/README.md
      label: "Reproduction steps, selection effects and credits"
    - path: findings/code/2025-ny668-decam-4opp-precovery/positions.csv
      label: "Rubin astrometry, DECam centroids and tentative 2017 positions"
    - path: findings/code/2025-ny668-decam-4opp-precovery/seed.txt
      label: "Initial state from Rubin astrometry"
    - path: findings/code/2025-ny668-decam-4opp-precovery/measure.py
      label: "Measure the DECam images"
    - path: findings/code/2025-ny668-decam-4opp-precovery/images.csv
      label: "Archive identifiers and image search coordinates"
    - path: findings/code/2025-ny668-decam-4opp-precovery/scores.csv
      label: "Motion tests for each DEEP stack"
    - path: findings/code/2025-ny668-decam-4opp-precovery/plot.py
      label: "Draw the image comparisons"
  data_inputs: "MPC astrometry for 2025 NY668 and public NOIRLab DECam exposures from DEEP and DECaLS. The image table lists the exposures and trial positions."
credit:
  observed_by: Vera C. Rubin Observatory and CTIO Blanco 4 m DECam teams
  measured_by: Rubin astrometry via MPC and archival DECam measurements by Tim Lehmann with Codex.
  found_by: Rubin discovered 2025 NY668. Tim Lehmann (@TiLe08) used Gemini to identify the archival match and Codex to check the images and orbit with help from Claude's orbit tools.
data:
  survey: DEEP, DECaLS and Rubin
  release: "NOIRLab 2019A-0337 and 2014B-0404, MPC observations retrieved 2026-12-30"
  usage_rules: "Credit NOIRLab, DECam, DEEP, DECaLS, Rubin and the MPC. The README cites OrbitSift-D25 for the exposure cross-check."
known_check:
  date: '2026-12-30'
  sources:
    - MPC observations and isolated tracklet file
    - DEEP VI
    - SkyDex
    - OrbitSift-D25
  result: "Known Rubin object. The MPC observation list contained only 17 Rubin positions. A screen of 110 published DEEP VI orbits and a restricted isolated-tracklet search gave no close match. No earlier SkyDex entry located under either designation. Other teams could have measured these images."
reported_to: not yet
---

## Plain-language summary

The Kuiper belt object 2025 NY668 appears in Chilean telescope images taken nearly four years before Rubin first recorded it. Those earlier positions would more than triple the time covered by observations and help predict where to look for it next.

## Introduction

The [Minor Planet Center](https://data.minorplanetcenter.net/) listed 17 Rubin observations from 1 July 2025 to 11 November 2026. We used those positions to predict where 2025 NY668 should appear in the [DEEP survey](https://doi.org/10.3847/1538-3881/ad1524).

## Methods

We divided each of three nights into two halves. Within each half we subtracted the stationary sky, shifted the images by the predicted motion and averaged them. Across 128 exposures we measured six positions. We fitted one orbit to those positions and the Rubin measurements, then repeated the fit withholding each DECam year in turn.

## Results

The source appears in both halves on 10 and 11 September 2021 and 28 August 2022 UTC. All six positions lie within 1.43″ of the Rubin-only prediction. The largest error in predicting a withheld year was 0.06″. Positions from the same night share calibration errors.

The fitted orbit has eccentricity 0.098 and inclination 2.53°. Its estimated period is 274 years. The proposed observation arc covers 5.17 years.

## Discussion

The [OrbitSift-D25 catalogue](https://doi.org/10.5281/zenodo.25800843) recovers the moving source in the same DECam data. Three faint peaks in September 2017 DECaLS images fall within 0.46″ of the combined prediction. We exclude those tentative peaks from the orbit and the reported span. We have not submitted these positions to the MPC.
