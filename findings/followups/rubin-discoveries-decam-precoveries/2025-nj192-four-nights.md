---
parent: rubin-discoveries-decam-precoveries
id: 2025-nj192-four-nights
title: "Four more DECam nights support the 2019 identification of trans-Neptunian object 2025 NJ192"
kind: follow-up
author: Tim Lehmann (@TiLe08)
date: 2026-12-30
summary: "An orbit fitted to Cerati’s three probable detections and Rubin’s 2025 astrometry predicts all eight additional positions within 0.28″. The observations fall inside the published 2,566-day arc."
evidence:
  - label: Additional observations
    value: "71 DECam exposures on 12 and 19 August and 7 and 15 September 2019, local observing nights at Cerro Tololo."
  - label: Prediction from the published positions
    value: "Eight withheld half-night centroids have a radial RMS error of 0.170″ and a maximum error of 0.272″."
  - label: Reverse prediction
    value: "The four-night fit with Rubin predicts the three published DECam positions to 0.79″, 0.13″ and 0.96″, in date order."
images:
  figure: findings/followups/rubin-discoveries-decam-precoveries/assets/2025-nj192-four-nights/stacks.webp
  figure_caption: "Each row shows the first half, second half and full night aligned on the predicted motion, then the full night with motion reversed. Cyan marks bracket the predicted position. Each panel spans 15″."
  crosshair: false
reproduce:
  command: python3 findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/reciprocal.py
  files:
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/README.md
      label: "Measurement procedure, data sources and limitations"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/reciprocal.py
      label: "Fit the two orbits and predict the withheld observations"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/joint.csv
      label: "Eight new centroids, 24 Rubin positions and three published positions"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/stack-seed.txt
      label: "Starting vector from four DECam nights plus Rubin"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/cerati-seed.txt
      label: "Starting vector from Cerati’s three positions plus Rubin"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/frames.csv
      label: "71 unique exposures, CCD numbers, times and predicted shifts"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/scores.csv
      label: "Centroids and three motion tests per stack"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/pixels.py
      label: "Measure the source in the archived images"
    - path: findings/followups/rubin-discoveries-decam-precoveries/code/2025-nj192-four-nights/figure.py
      label: "Display the measured stacks and reversed motion controls"
  data_inputs: "DECam 2019B-0403, MPC X05 observations of 2025 NJ192 and the parent article’s archival_positions_ades.psv."
---

## Findings

[Gioele Cerati](https://arxiv.org/abs/2611.38833) reported three probable detections of 2025 NJ192 in DECam images from 2018, 2019 and 2023. We found a moving source on **four other nights in 2019**. It appears in both halves of each night when the images are aligned at the predicted speed and direction. Reversing or rotating the motion removes the central peak.

The strongest test was to leave all eight new positions out of the orbit fit. Cerati’s three positions and 24 Rubin measurements predicted them with a typical error of 0.17″ (radial RMS), less than one DECam pixel. Both orbit fits share the Rubin measurements.

| DECam observations fitted with Rubin | Semimajor axis | Radial RMS on withheld DECam data |
|---|---:|---:|
| Cerati’s three positions | 43.66 au | 0.17″ on eight new positions |
| Our four nights | 43.67 au | 0.72″ on Cerati’s three positions |

The reverse prediction is less precise. All four new nights lie within 34 days, so extrapolating to 2018 and 2023 is a harder test. The additional observations support the proposed link and leave the 2018–2025 observation span unchanged.

### Image checks

We used 71 distinct exposures from [NOIRLab](https://astroarchive.noirlab.edu/), program 2019B-0403. We excluded a fifth night because the track approached the detector edge. Only the two disjoint halves of each retained night entered the fit. Peaks in those eight stacks reached 6.85–14.27 times the local background scatter. The strongest reversed or perpendicular control reached 4.62. These are targeted measurements, and the scores have no calibrated false alarm probability.

Gemini flagged the match. We used Claude’s orbit tools for starting estimates and Codex for the image and orbit checks. The eight positions remain provisional. We have not submitted them to the Minor Planet Center.
