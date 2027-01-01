---
id: orbitsift31-id41-decam-5night-jupiter-l5-trojan
name: "OrbitSift31-ID41: Unreported high-inclination Jupiter L5 Trojan candidate (5 nights, 13.07 d, a = 5.14 AU, i = 17.08°, 0.118″ 1D RMS)"
batch_count: null
short_description: "Five-night (13.07 d, 18 DECam exp) unreported Jupiter L5 Trojan candidate (a=5.14 AU, i=17.08°, 1D RMS 0.118″)"
claim: "Cross-night linking of the OrbitSift-D25 DECam transient catalog (rank_index 298 in OrbitSift31 review59.csv) followed by blind backward archival recovery on raw CTIO DECam (W84) InstCal images reveals an unreported, high-inclination Jupiter L5 Trojan candidate (OrbitSift31-ID41, V ≈ 22.7) tracked across 5 clean nights and 18 EXPNUM-deduplicated exposures spanning 13.070 days (2024-10-29 to 2024-11-11) across three independent DECam proposals (2023B-184194, 2024A-755342, 2024B-388081) and five filters (M490, M517, g, r, i). A topocentric barycentric N-body orbit fit yields a = 5.144 AU, e = 0.172, q = 4.261 AU, i = 17.08°, r = 4.980 AU, heliocentric ecliptic longitude 33.98° vs. Jupiter 73.37° (Δλ = -39.38°, placing it in the Jupiter L5 Trojan cloud), with 2D radial RMS = 0.167″ (per-coordinate 1D RMS = 0.118″, max 0.470″) and sub-arcsecond leave-one-night-out blind predictions on all five nights (0.126″–0.352″ mean). Every night is verified as a crisp point source (6.5σ–10.0σ) over empty Legacy Surveys DR10 static sky, with zero matches in MPCORB (1.60M orbits), Distant.txt, JPL Small-Body Identification, MPC ITF, or SkyDex (36,161 files). As a 13.07-day single-opposition arc, long-term libration stability and multi-opposition recovery remain to be established."
claim_type: candidate
kind: Jupiter Trojan
uat:
  - Jupiter trojans
  - Asteroids
  - Astrometry
  - Orbit determination
moving: true

discoverer: "Tim (@timle), with AI agents (Gemini, Astra, Claude)"
discovered_date: "2027-01-01"

viewer: figure

coords:
  ra_deg: 35.922144
  dec_deg: -6.638217
  epoch_mjd: 60622.209242

identifiers:
  - "OrbitSift31-ID41"

images:
  cutout: "findings/assets/orbitsift31-id41-decam-5night-jupiter-l5-trojan/orbitsift31_id41_5night_proof.webp"
  cutout_label: "Five-night (2024-10-29 to 2024-11-11) DECam single-exposure cutouts (6.5σ–10.0σ) of Jupiter L5 Trojan candidate OrbitSift31-ID41 above empty Legacy Surveys DR10 static-sky controls"
  crosshair: false
  figure: "findings/assets/orbitsift31-id41-decam-5night-jupiter-l5-trojan/orbitsift31_id41_5night_proof.webp"
  figure_caption: "Top row: single-exposure CTIO DECam (W84) InstCal cutouts (-2σ to +8σ) of OrbitSift31-ID41 across five nights spanning 13.07 days (2024-10-29 M490 6.5σ, 2024-10-30 M517 8.8σ, 2024-11-05 i 10.0σ, 2024-11-08 i 8.0σ, 2024-11-11 r 6.9σ). Bottom row: matching Legacy Surveys DR10 static-sky cutouts confirming blank sky beneath the green 1.1″ aperture on every night."

summary_rows:
  - label: "Observation arc"
    value: "13.070 d (5 clean nights, 18 unique exposures)"
    dim: "2024-10-29 to 2024-11-11 across 3 independent DECam proposals & 5 filters (M490, M517, g, r, i)"
  - label: "Preliminary N-body orbit"
    value: "a = 5.144 AU · e = 0.172 · q = 4.261 AU · i = 17.08°"
    dim: "r = 4.980 AU · Δλ = -39.4° behind Jupiter (L5 cloud) · orbital period ~11.7 yr (single-opp arc)"
  - label: "Astrometric fit & LONO"
    value: "2D RMS 0.167″ (1D 0.118″) · LONO 0.126″–0.352″"
    dim: "All 5 leave-one-night-out blind predictions < 0.62″ max; base 3-night 2D RMS 0.086″"
  - label: "Raw-pixel & static controls"
    value: "6.5σ–10.0σ single-exposure detections on all 5 nights"
    dim: "Blank Legacy Surveys DR10 sky on all 5 nights (galaxy-blended 2024-11-02 excluded)"
  - label: "Catalog & prior-art screen"
    value: "0 matches in MPCORB, Distant.txt, JPL, MPC ITF, or SkyDex"
    dim: "Checked 2026-12-31 / 2027-01-01 across 1.60M MPCORB, full ITF, JPL sb_ident, and 36,161 SkyDex files"

reproduce:
  command: "python3 -I -B findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/verify.py"
  files:
    - path: findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/verify.py
      label: "Zero-dependency stdlib verifier checking 18 unique W84 rows, MPC80/ADES formats, and SHA256 digests"
    - path: findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/measurements.csv
      label: "18-exposure, 5-night exposure-midpoint W84 astrometry and N-body residuals"
    - path: findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/mpc80_w84.txt
      label: "80-column MPC optical astrometry (OS31041, W84)"
    - path: findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/ades_w84.psv
      label: "MPC ADES 2022 PSV astrometry (W84)"
    - path: findings/code/orbitsift31-id41-decam-5night-jupiter-l5-trojan/manifest.json
      label: "File sizes and SHA256 integrity digests"
  data_inputs: "OrbitSift-D25 v1 catalog (Gioele Cerati, doi:10.5281/zenodo.25800843, CC BY 4.0), public NOIRLab Astro Data Archive CTIO DECam InstCal exposures (2023B-184194, 2024A-755342, 2024B-388081), and Legacy Surveys DR10 cutouts."

credit:
  observed_by: "NOIRLab CTIO Blanco 4 m / DECam Proposals 2023B-184194 (IBIS Deep XMM), 2024A-755342, and 2024B-388081 (MPC W84)"
  measured_by: "Tim (@timle), with AI agents (Gemini, Astra, Claude); initial 3-night catalog detections from Gioele Cerati, OrbitSift-D25 v1 (doi:10.5281/zenodo.25800843)"
  found_by: "Tim (@timle), with AI agents (Gemini, Astra, Claude)"

data:
  survey: "NOIRLab Astro Data Archive — CTIO DECam & OrbitSift-D25 v1 (doi:10.5281/zenodo.25800843) & Legacy Surveys DR10"
  release: "Public InstCal single-epoch calibrated images (ooi) and OrbitSift-D25 v1"
  usage_rules: "OrbitSift-D25 v1 is CC BY 4.0 (with Gaia noncommercial exception); NOIRLab DECam and Legacy Surveys DR10 are public archival data."

known_check:
  date: "2027-01-01"
  sources:
    - "MPCORB.DAT.gz (1,602,382 common-epoch K2669 orbits via 12° velocity-prioritized DOP853 N-body integration + 1,805 non-K2669 orbits)"
    - "MPC Distant.txt (10,438 distant minor planets)"
    - "Live MPC MPChecker (cgi.minorplanetcenter.net/cgi-bin/mpcheck.cgi, 15′ radius down to V = 25.0 on 2024-11-08, W84)"
    - "NASA/JPL Small-Body Identification API (ssd-api.jpl.nasa.gov/sb_ident.api, W84 topocentric)"
    - "MPC Isolated Tracklet File (itf.txt.gz, full 30″ position/motion search)"
    - "SkyDex repository full recursive cone & text search across all 36,161 .md/.csv/.psv/.txt/.json files"
  result: "Zero matches in MPCORB (nearest N-body orbit > 3,059″), Distant.txt (> 3,446″), JPL Small-Body Identification (nearest velocity-compatible object > 157″ with dv = 8.7″/hr), MPC ITF (0 tracklets within 30″), or SkyDex (0 hits within 300″)."

reported_to: "not yet (SkyDex candidate post; MPC submission pending multi-opposition recovery or further follow-up)"
---

## Plain-language summary

While triaging the 59 unmatched 3-night moving-object combinations from our `OrbitSift31` scan of Gioele Cerati's **OrbitSift-D25** DECam transient catalog (`doi:10.5281/zenodo.25800843`), we identified an unreported, faint (`mag ≈ 22.7`), high-inclination **Jupiter L5 Trojan candidate** (**`OrbitSift31-ID41`**). Starting from its 3-night (`6.09 d`, `14`-exposure) `2024-11-05..11-11` OrbitSift link, we visually verified the moving point source on raw CTIO DECam pixels and blindly recovered it on **two earlier archival DECam nights (`2024-10-29` and `2024-10-30`)** from an independent IBIS survey proposal (`2023B-184194`). Across all **5 clean blank-sky nights (`18` unique exposures, `13.070 d`)**, a topocentric barycentric N-body fit gives **`a = 5.144 AU`, `e = 0.172`, `i = 17.08°`, `r = 4.980 AU`** (`39.4°` behind Jupiter in the L5 cloud) with **1D RMS = `0.118″`** (`2D RMS = 0.167″`) and sub-arcsecond leave-one-night-out blind predictions on every night.

## Discovery & Archival Extension

1. **Initial 3-night OrbitSift-D25 link (`2024-11-05`, `2024-11-08`, `2024-11-11`):** `OrbitSift31` (`review59.csv`, `rank_index = 298`, `detections_ra_030.parquet`) linked `14` unique `EXPNUM` detections (`g`/`r`/`i`, `mag = 22.6–22.9`, `6.09 d` arc, sky velocity `(-18.37, -5.12)″/hr`). A topocentric N-body fit to these 14 points gave `a = 5.164 AU, i = 17.11°, r = 4.995 AU` with **2D RMS = `0.0860″`** (`1D RMS = 0.0608″`).
2. **Wide known-object & ITF screening:** Out of 55 unique objects in `review59.csv`, our widened `12°` velocity-prioritized `DOP853` N-body screen resolved `11` to known `MPCORB` asteroids and our `itf.txt.gz` cross-match resolved `14` to unlinked `W84`/`F51` ITF tracklets (including two other Trojan-like objects, `ID=15` = `JmMu1NE` and `ID=30` = `JkWc1Lo + JknA1Kt`). **`OrbitSift31-ID41`** remained completely unmatched across `MPCORB`, `Distant.txt`, JPL `sb_ident.api`, `itf.txt.gz`, and SkyDex (`36,161` files).
3. **Blind backward recovery on raw DECam pixels (`2024-10-29` & `2024-10-30`):** Querying the NOIRLab Astro Data Archive along the backward N-body ephemeris uncovered independent IBIS medium-band (`M490`, `M517`) DECam exposures from proposal `2023B-184194`. Stepping backward recovered `OrbitSift31-ID41` cleanly on **`2024-10-30`** (`3` exposures: `exp=1336649` `6.8σ` at `0.19″`, `exp=1336645` `8.8σ` at `0.43″`, `exp=1336637` `5.4σ` at `0.62″`) and **`2024-10-29`** (`exp=1336386` `6.5σ` at `0.55″`), extending the clean arc to **`13.070 days` (`5` nights, `18` exposures)**.

## Astrometry & Orbit Summary

Full 18-exposure table is in `orbitsift31_id41_5night_clean.csv`. Representative per-night measurements and leave-one-night-out (LONO) blind predictions:

| UTC Night | Proposal | Band (Exptime) | N_exp | Representative EXPNUM | Single-Exp S/N | LS-DR10 Static Sky | Mean LONO Blind Error |
|---|---|---|---|---|---|---|---|
| `2024-10-29` | `2023B-184194` | `M490` (`225 s`) | `1` | `1336386` (`HDU 43`) | `6.5σ` | Blank sky | `0.287″` |
| `2024-10-30` | `2023B-184194` | `M490`/`M517` (`337–500 s`) | `3` | `1336645` (`HDU 55`) | `8.8σ` | Blank sky | `0.352″` |
| `2024-11-05` | `2024A-755342` | `g`/`r`/`i` (`90 s`) | `6` | `1338324` (`HDU 37`) | `10.0σ` | Blank sky | `0.172″` |
| `2024-11-08` | `2024A-755342` | `i` (`90 s`) | `4` | `1339066` (`HDU 42`) | `8.0σ` | Blank sky | `0.126″` |
| `2024-11-11` | `2024B-388081` | `r` (`90 s`) | `4` | `1339977` (`HDU 20`) | `6.9σ` | Blank sky | `0.272″` |

- **Topocentric N-body barycentric elements (`18` obs, `13.070 d` arc):** `a = 5.1443 AU`, `e = 0.1716`, `q = 4.2614 AU`, `i = 17.080°`, `r = 4.9802 AU` (orbital period `~11.67 yr`, distinct from the `13.07 d` observation arc).
- **L5 Trojan geometry (`MJD 60622.2`):** Heliocentric ecliptic longitude `33.98°` vs. Jupiter `73.37°` (`Δλ = -39.38°`, inside the Jupiter L5 Trojan cloud).
- **Residuals (`18` obs):** **2D radial RMS = `0.1666″`** (**per-coordinate 1D RMS = `0.1178″`**), max `0.470″`.

## Caveats & Left Out

- **Excluded galaxy-blended night (`2024-11-02`):** Two `90 s r` exposures (`exp=1337471/1337470`) showed `13.0σ/11.5σ` detections within `0.31″/0.76″` of the predicted track, but the Legacy Surveys DR10 cutout revealed a faint, fuzzy orange background galaxy at that exact position. Both exposures were excluded from the clean 5-night astrometric solution to avoid centroid bias.
- **Single-opposition arc (`13.07 d`):** Although the 5-night N-body solution tightly constrains the instantaneous distance (`r = 4.98 AU`), inclination (`17.08°`), and L5 longitude (`Δλ = -39.4°`), a 13-day arc still allows moderate eccentricity uncertainty (`e ~ 0.17`). Multi-opposition recovery (e.g., 2023 or 2025–2026 archival frames) and long-term resonant libration integration are needed to confirm permanent 1:1 Trojan membership.
- **Attribution:** Initial 3-night catalog detections originate from Gioele Cerati's OrbitSift-D25 v1 (`doi:10.5281/zenodo.25800843`, CC BY 4.0); raw images are from NOIRLab CTIO DECam proposals `2023B-184194`, `2024A-755342`, and `2024B-388081`.
