---
id: mpc705-four-unmirrored-tnos
name: "S82NEW3 + 3 Un-Mirrored MPC 705 TNOs"
batch_count: 4
short_description: "Four 100 to 280 km icy worlds tracked 12 to 23 years after fixing the MPC 705 RA mirror bug"
claim: "Un-mirroring the 71.3% Right-Ascension reflection (alpha -> 360 deg - alpha) in SDSS Stripe 82 (MPC 705) ITF tracklets and measuring raw 32-bit FITS cutouts from CFHT, SDSS, and DECam yields four uncataloged multi-opposition Trans-Neptunian object candidates spanning 12.2 to 23.1 years (0.122\" to 0.141\" 1D RMS across 108 observations), led by a 23.15-year leading 2:1 Neptune Twotino candidate (S82NEW3, 137/137 10-Myr resonant clones)."
claim_type: link
kind: trans-neptunian-object
uat:
  - Trans-Neptunian objects
  - Twotinos
  - Classical Kuiper belt objects
  - Scattered disk objects
moving: true
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
viewer: solar-orbit
images:
  cutouts:
    - src: findings/assets/mpc705-four-unmirrored-tnos/s82new3_cfht_2008_i.webp
      label: "S82NEW3 | CFHT MegaCam i | 2008-01-05 (35.6 sigma, 24\" N-up E-left)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc705-four-unmirrored-tnos/s82new1_cfht_2006_r.webp
      label: "S82NEW1 | CFHT MegaCam r | 2006-05-31 (39.7 sigma, 24\" N-up E-left)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc705-four-unmirrored-tnos/s82new2_decam_2017_r.webp
      label: "S82NEW2 | CTIO DECam r | 2017-10-25 (7.8 sigma, 24\" N-up E-left)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc705-four-unmirrored-tnos/s82new4_decam_2017_r.webp
      label: "S82NEW4 | CTIO DECam r | 2017-11-13 (16.2 sigma, 24\" N-up E-left)"
      crosshair: [0.50, 0.50]
  fov_arcsec: 24
  scale_label: '24" (N up, E left)'
coords:
  ra_deg: 64.35669
  dec_deg: 14.31447
  epoch_mjd: 61328.0
identifiers:
  - "S82NEW3 (MPC 705 ITF: 05a9f7, 074284, 07f2e4, 095790)"
  - "S82NEW1 (MPC 705 ITF: 062e91, 09fc95, 0b06e9, 0cd4e3, 11a2dc, 12e2e8, 187b9f, 1c2b90, 1e20fc)"
  - "S82NEW2 (MPC 705 ITF + 695:MA62666)"
  - "S82NEW4 (MPC 705 ITF: 0e9ba8, 10df50, 122275, 12f9b0 + 568:ALA0UA)"
summary_rows:
  - label: S82NEW3 (2:1 Twotino)
    value: "23.15 yr, 9 opp, 25 obs"
    dim: "a=47.418 AU, e=0.374, i=6.91 deg | 0.141\" RMS | 137/137 10-Myr clones locked"
  - label: S82NEW1 (Hot Classical)
    value: "21.29 yr, 9 opp, 47 obs"
    dim: "a=40.751 AU, e=0.072, i=21.45 deg | 0.122\" RMS | single-band swing 0.56 to 0.79 mag"
  - label: S82NEW2 (105-AU SDO)
    value: "13.12 yr, 4 opp, 17 obs"
    dim: "a=104.894 AU, q=33.06 AU, Q=176.7 AU | 0.140\" RMS | 24/24 SDO"
  - label: S82NEW4 (49.7-AU SDO)
    value: "12.16 yr, 4 opp, 19 obs"
    dim: "a=49.673 AU, q=32.86 AU, i=12.19 deg | 0.139\" RMS | 19.1 sigma raw DECam stack"
  - label: novelty & controls
    value: "0 catalog or Skydex overlaps"
    dim: "9,674 MPCORB distant objs (min sep 0.303 deg), live 2026 MPChecker, 161/161 Dec 14 to 21 Skydex posts"
viewer_data:
  el:
    a: 47.417882
    e: 0.373766
    i: 6.91496
    node: 142.95408
    peri: 217.57615
    M0: 6.82764
    n: 0.0030185
    epoch: 2453669.60956
  obs_jd: [2452522.84304, 2452522.84387, 2452931.75291, 2452931.75373, 2453286.83247, 2453639.86287, 2453639.8637, 2453644.80959, 2453644.81292, 2453669.77703, 2453669.77785, 2453680.76979, 2453680.77311, 2453699.79156, 2453699.7924, 2454470.72235, 2454747.92048, 2454747.92089, 2454747.92379, 2459162.99257, 2459162.99445, 2459861.77137, 2459861.77549, 2460336.5533, 2460977.84164]
  orbits_file: findings/code/mpc705-four-unmirrored-tnos/orbits.csv
reproduce:
  command: python3 findings/code/mpc705-four-unmirrored-tnos/verify_all4_orbits.py
  files:
    - path: findings/code/mpc705-four-unmirrored-tnos/orbits.csv
      label: 6-body fitted orbital elements, 10-Myr classes, and 2026 ephemerides for all 4 TNOs
    - path: findings/code/mpc705-four-unmirrored-tnos/astrometry_all4_mpc80.txt
      label: 108 strict 80-column observations across S82NEW3, S82NEW1, S82NEW2, and S82NEW4
    - path: findings/code/mpc705-four-unmirrored-tnos/astrometry_all4_ades.psv
      label: ADES PSV 2022 astrometry (Gaia DR3 WCS + PS1 DR2 AB mags, contact emails stripped)
    - path: findings/code/mpc705-four-unmirrored-tnos/verify_all4_orbits.py
      label: Self-contained verification script for MPC80/ADES integrity and orbital summaries
  repo: null
  data_inputs: "Public MPC itf.txt.gz (MPC 705, 568, 695), SDSS DR17 fpC, CADC CFHT MegaCam, CTIO DECam / Legacy Survey DR10 raw float32 CCDs, Gaia DR3, Pan-STARRS1 DR2, JPL DE440."
credit:
  observed_by: "SDSS (MPC 645/705), CFHT MegaCam (MPC 568), KPNO 4m Mayall (MPC 695), CTIO 4m Blanco/DECam (MPC W84)"
  measured_by: "Karan Singh (@krn17, X: @kagniea), building directly on David Jiménez Alba (@Belzedar94)'s Dec 14 MPC 705 RA-reflection discovery"
  found_by: "Karan Singh (@krn17, X: @kagniea), assisted by Google Antigravity (Gemini Helium XHigh and Gemini 4 Neon XHigh)"
data:
  survey: "SDSS Stripe 82, CFHT MegaCam, KPNO Mayall, CTIO DECam (Legacy Survey DR10)"
  release: "Public archival releases (SDSS DR17, CADC CFHT, NOIRLab/LS-DR10 raw float32 CCDs, MPC ITF 2026-12-20)"
  usage_rules: "All astrometry and cutouts come strictly from public, non-embargoed archival data."
known_check:
  date: "2026-12-21"
  sources:
    - "MPC MPCORB.DAT.gz (all 9,674 distant objects a >= 15 AU at exact epoch; known-positive 1997 SZ10 = 0.000\")"
    - "Live MPC MPChecker (2026-10-15 and 2026-12-21 for all 4 worlds)"
    - "Live MPC WAMO for all upstream 568/695/705 ITF tracklets"
    - "100% of Dec 14 to 21 Skydex solar-system entries (161/161 bodies checked)"
  result: "0 known-object or prior-claim matches (nearest cataloged distant object >= 0.303 deg = 1,092\" away)."
reported_to: "Accepted into MPC archival pipeline on 2026-12-21 (W84: 2026-12-21T07:59:44.438_0000CRLd, 568: 2026-12-21T07:59:47.761_0000CRLe, 645: 2026-12-21T07:59:51.110_0000CRLf), pending MPC archival verification"
---

## Plain-language summary

Last week, David Jiménez Alba discovered that 71.3% of SDSS Stripe 82 (MPC 705) moving-object sightings in the live Minor Planet Center Isolated Tracklet File were stored mirror-flipped backwards in Right Ascension. We flipped those positions back, searched across 23 years of public telescope images from Hawaii, Arizona, and Chile, and recovered four uncataloged icy worlds beyond Neptune: a 106 to 205 km world locked in Neptune's 2:1 resonance, a steeply tilted spinning Kuiper Belt object, and two distant scattering-disk worlds reaching up to 177 AU from the Sun.

## Introduction

Because 161,268 Stripe 82 tracklets sat at the wrong coordinates (`360 deg - alpha`), standard orbit-linking pipelines could not connect them to later surveys. Fixing the sign lets us link old 2002 to 2008 SDSS detections straight into CFHT MegaCam, Kitt Peak Mayall, and CTIO DECam exposures through late 2025 without needing new telescope time.

## Methods

We un-mirrored the affected MPC 705 tracklets and ran a C++ OpenMP shift-and-cluster linker requiring at least 3 to 4 tracklets per candidate, calibrated against blind recoveries of known TNOs and a 10x rotated-sky null test that produced 0 false links. We then fit 6-body JPL DE440 orbits and measured fresh raw 32-bit float (`BITPIX = -32`) SDSS, CFHT, and DECam cutouts calibrated to proper-motion-propagated Gaia DR3 stars and Pan-STARRS1 DR2 AB magnitudes. Long-term orbits were checked with 10-million-year barycentric REBOUND WHFast clone runs (cross-checked with an independent CUDA FP64 integrator plus known controls Pluto, `(20161) 1997 SZ10`, and a non-resonant 44 AU object), and all four worlds were screened against all 9,674 distant objects in `MPCORB.DAT.gz`, live 2026 `MPChecker`, `WAMO`, and all 161 Dec 14 to 21 Skydex solar-system posts.

## Results

All four candidates fit cleanly across 4 to 9 oppositions (`0.122"` to `0.141"` 1D RMS across 108 observations) with 0 known-object or Skydex matches (nearest cataloged distant object is at least `0.303 deg` away). Diameter ranges below assume standard TNO albedos `p_V = 0.04` to `0.15`:

| Candidate | Arc (Opp, Obs) | Orbit (`a`, `e`, `q`, `i`) | 1D RMS / WRMS | $H_V$ & Diameter (`p_V = 4 to 15%`) | 10-Myr Dynamical Class |
|---|---|---|---|---|---|
| **S82NEW3** | 23.15 yr (9, 25) | `47.418 AU`, `0.374`, `29.69 AU`, `6.91 deg` | `0.141"` / `0.125"` | `7.56` (`106 to 205 km`) | Leading 2:1 Twotino (`137/137` clones, `phi ~ +68 deg`) |
| **S82NEW1** | 21.29 yr (9, 47) | `40.751 AU`, `0.072`, `37.83 AU`, `21.45 deg` | `0.122"` / `0.088"` | `6.96` (`139 to 269 km`) | Hot Classical KBO (`113/113` clones; `dg/dr/di = 0.56 to 0.79 mag`) |
| **S82NEW2** | 13.12 yr (4, 17) | `104.894 AU`, `0.685`, `33.06 AU`, `18.64 deg` | `0.140"` / `0.133"` | `6.88` (`145 to 280 km`) | Scattering Disk (`24/24` clones; `Q = 176.7 AU`) |
| **S82NEW4** | 12.16 yr (4, 19) | `49.673 AU`, `0.338`, `32.86 AU`, `12.19 deg` | `0.139"` / `0.124"` | `7.62` (`103 to 199 km`) | Scattering Disk (`23/24` SDO, `1/24` detached; `19.1 sigma` raw stack) |

## Discussion

We dropped a few bad frames cleanly instead of hiding them: a blended 2008-10-03 SDSS pair (`1.6"` neighbor) on `S82NEW1` (`49 -> 47` obs), a null-FWHM `2018-11-14 z` DECam outlier on `S82NEW4` (`20 -> 19` obs, which dropped DECam RMS from `0.140"` to `0.093"`), and three unverified 2023-10-18 CFHT `S82NEW4` frames waiting on off-epoch checks. Raw CFHT frames also show that the `+1.1 mag` `r/i` jump in upstream `568:ALA0UA` (`2010-11-04`) comes from the glare of an `r = 13.79` star `8.4"` away. On `S82NEW3`'s `2025-10-29 DECam r` image, destriping moves the centroid by just `0.017"` (`12.84 sigma` vs `0/200` masked random sky apertures above `5 sigma`), while 11 archival 2018 Subaru/HSC frames sit behind a login wall and private queued MPC/Rubin submissions cannot be checked publicly. Follow-up imaging around `2026-10-15` (`r ~ 22.6 to 23.5`, `1 sigma = 0.08"` to `0.59"`) and formal MPC archival review will settle all four orbits permanently.
