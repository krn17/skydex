---
id: horizon5-2026dt64-4opp-and-dec22-euclid273-itf
name: "Horizon-5: 2026 DT64 (4-Opp, 9.94 yr Hot Classical KBO, MPC 0000CRXa) and Dec 22 Euclid 273 / Subaru T09 ITF Drop"
batch_count: 2
short_description: "2026 DT64 4-opp Gaia-DR3 lock (57 obs, 0.0502 as RMS, MPC 0000CRXa) + Dec 22 Euclid 273 ELW001* & T09 ITF diff"
claim: "Mining the December 22, 2026 MPC ITF update (2026-12-20 to 2026-12-22 13:27 GMT; +26,642 / -16,524 lines) yields: (1) a 4-opposition, 3-telescope, 9.94-year, 57-observation Hot Classical KBO linkage for Rubin object 2026 DT64 (K26D64T), uniting 49 Rubin X05 observations (2026), 5 unlinked Subaru HSC T09 observations (H473696, 2016-06-04, WAMO status I), and 3 Gaia-DR3-recalibrated CTIO Blanco DECam W84 InstCal precoveries across two separate oppositions (2018-05-11 VR 550s EXP 744781, 2018-05-12 VR 480s EXP 745228, and 2021-03-17 i 90s EXP 974288; 10-body REBOUND IAS15 RMS_1D = 0.0502 arcsec, 108-dof 0.0516 arcsec, W84 true O-C = -0.0357/-0.0715, +0.0132/+0.0518, +0.1398/+0.2125 arcsec; blind LOOO 2016+2018+2026 -> 2021 = 0.297 arcsec and 2018+2021+2026 -> 2016 = 0.156 arcsec; live MPC submit_psv ID 2026-12-22T15:23:28.639_0000CRXa; barycentric a = 44.64 AU, e = 0.1541, q = 37.76 AU, i = 11.39 deg, T_N = 3.034; NOIRLab CP DQ=7 diff-detect flags both 2018 detections with 0/108 static Gaia DR3 stars flagged and 0 defects 1..6 across all three frames); and (2) 24,610 newly added Euclid Space Telescope (MPC 273) lines containing 10 slow ELW001* outer Solar System candidates (v <= 3.5 arcsec/hr, mag 23.8-25.3, Dec 2023, L2 s-vectors, 0 MPCORB hits), alongside 1,873 fresh Subaru T09 lines and six zero-overlap 2-opposition companion candidate linkages."
claim_type: link
kind: trans-neptunian-object
uat:
  - Trans-Neptunian objects
  - Kuiper belt
  - Astrometry
  - Sky surveys
moving: true
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-22"
reported_to: "MPC live archival ADES 2022 submission for 2026 DT64 (2026-12-22T15:23:28.639_0000CRXa, HTTP 200, Gaia3/PS1 DR2); Zenodo DOI https://doi.org/10.5281/zenodo.25533004; code at https://github.com/krn17/horizon5-2026dt64-and-dec22-itf-drop"
viewer: solar-orbit
images:
  cutouts:
    - src: findings/assets/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/fig1_dt64_4opp_on_vs_off.webp
      label: "2026 DT64 | CTIO DECam W84 2018-05-11/12 VR (DQ=7 diff-detect, 0/108 Gaia stars) & 2021-03-17 i (DQ=0) vs blank LS DR10 r"
      crosshair: [0.50, 0.50]
    - src: findings/assets/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/fig2_dt64_shifts_and_looo.webp
      label: "2026 DT64 | Symmetric +/-10 arcsec shift controls on EXP 974288 & blind LOOO (0.16-0.96 arcsec)"
      crosshair: [0.50, 0.50]
  fov_arcsec: 13
  scale_label: '13.4" DECam W84 North-up'
coords:
  ra_deg: 186.97651
  dec_deg: -3.48885
  epoch_mjd: 58250.02435
identifiers:
  - "2026 DT64 (K26D64T; 49 X05 Rubin + 5 T09 Subaru H473696 + 3 W84 DECam [MPC 0000CRXa])"
  - "Euclid MPC 273 ELW001Q..ELW001c (10 slow Dec 2023 candidates, L2 s-vectors, 0 MPCORB hits)"
  - "Dec 22 2-opp companion candidates: 2025 OR345, 2025 NR549, 2026 ER135, 2025 NZ551, 2026 ED131, 2026 EN129"
summary_rows:
  - label: "2026 DT64 (K26D64T)"
    value: "4 opp, 9.94 yr, 0.0502 as RMS"
    dim: "57 obs (49 X05 + 5 T09 + 3 W84); 108-dof 0.0516 as; barycentric a=44.640 AU, e=0.1541, q=37.760 AU, i=11.39 deg, T_N=3.034; MPC 0000CRXa"
  - label: "Gaia DR3 WCS & DECam DQ"
    value: "0/108 static stars hit DQ=7"
    dim: "Full-CCD quad WCS (LOO 0.034-0.056 as) removed 6/6 negative InstCal bias to 2/6; 2018 N10 bright+DQ7 KFC: 8/5000 & 2/5000 (0.79 as box)"
  - label: "Blind LOOO Convergence"
    value: "0.156 as (2016) / 0.297 as (2021)"
    dim: "2016+2018+2026 -> 2021 W84 = 0.297 as (1.1 px); 2018+2021+2026 -> 2016 T09 = 0.156 as; 2018+2026 -> 2016 = 0.907 as"
  - label: "Dec 22 ITF Diff (Euclid 273)"
    value: "24,610 new lines / 10 ELW001*"
    dim: "+26,642 / -16,524 total diff; 1,206 Euclid tracklets (Dec 2023) + 1,873 Subaru T09 lines; 0 Cerati/GCT/Skydex overlaps"
viewer_data:
  el:
    a: 44.716267
    e: 0.155279
    i: 11.38634
    node: 6.63305
    peri: 239.8549
    M0: 325.90471
    n: 0.0032961
    epoch: 2461126.55346
  obs_jd: [2457543.74853, 2457543.80006, 2457543.81627, 2457543.82978, 2457543.83248, 2458249.54852, 2458250.52713, 2459290.74452, 2461095.80958, 2461095.8409, 2461098.87624, 2461111.77397]
reproduce:
  command: python3 findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/verify_horizon5_skydex.py
  files:
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dt64_57obs_residuals.csv
      label: 57-observation true O-C residual table for 2026 DT64 (Gaia DR3 10-body REBOUND IAS15)
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dt64_v2_final_gaia3.json
      label: Orbit fit, blind LOOO, symmetric shift curves, and calibrated PS1 DR2 photometry
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dt64_v2_stability_and_ephem.json
      label: 50-kyr dynamical stability bounds, T_N, H/D estimates, and 2027 Rubin X05 ephemeris
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dq7_kfc_and_static_star_control.json
      label: Full-CCD 5,000-box KFC and 0/108 Gaia DR3 static-star DQ=7 controls
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dec22_euclid273_elw_candidates.json
      label: 10 slow Euclid 273 ELW001* tracklets from the Dec 22, 2026 MPC ITF diff
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/dec22_companion_candidates.json
      label: 6 zero-overlap 2-opposition companion candidates (candidate tier)
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/mpc_submit_W84_2026DT64_v2_gaia3_ades2022.psv
      label: Live MPC ADES 2022 PSV submission for 2026 DT64 (0000CRXa)
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/mpc_live_receipt_2026DT64_v2.json
      label: Live MPC HTTP 200 receipt (2026-12-22T15:23:28.639_0000CRXa)
    - path: findings/code/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/verify_horizon5_skydex.py
      label: Offline stdlib verification script
---

![2026 DT64 4-opp ON vs OFF](findings/assets/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/fig1_dt64_4opp_on_vs_off.webp)

![2026 DT64 symmetric shifts and blind LOOO](findings/assets/horizon5-2026dt64-4opp-and-dec22-euclid273-itf/fig2_dt64_shifts_and_looo.webp)

## Summary

Diffing the MPC Isolated Tracklet File across `2026-12-20` to `2026-12-22 13:27 GMT` (`+26,642` added, `-16,524` removed lines) produced one live-submitted 4-opposition Kuiper Belt Object linkage and one fresh Euclid/Subaru ITF extract:

1. **`2026 DT64` (`K26D64T`, 4 opp, 9.94 yr, 57 obs):** Links `49` Rubin `X05` (2026), `5` unlinked Subaru HSC `T09` (`H473696`, 2016-06-04, WAMO `status: I`), and `3` newly measured CTIO DECam `W84` raw InstCal frames across two oppositions (`2018-05-11`, `2018-05-12`, `2021-03-17`). Live MPC ADES 2022 submission: **`2026-12-22T15:23:28.639_0000CRXa`** (HTTP 200).
   - **Orbit (10-body REBOUND IAS15):** `RMS_1D = 0.0502"` (`0.0516"` for `108` dof; `X05 = 0.0445"`, `T09 = 0.0442"`, `W84 = 0.1110"`). Barycentric ecliptic `a = 44.6399 AU` (heliocentric viewer `44.7163 AU`), `e = 0.1541`, `q = 37.7596 AU`, `i = 11.386 deg`, `T_N = 3.034`. Stable 50-kyr Hot Classical KBO (`a = 44.603..44.663 AU`, `q = 37.717..37.780 AU`, `i = 11.22..11.39 deg`, max resonant `R = 0.0252`).
   - **Gaia DR3 WCS & DECam `DQ=7` controls:** Full-CCD quadratic Gaia DR3 fits (`76/77 LOO 0.0563"`, `70/71 LOO 0.0338"`, `107/107 LOO 0.0454"`) removed the `6/6` negative InstCal bias (`2/6` negative; true `O - C`: `-0.0357/-0.0715`, `+0.0132/+0.0518`, `+0.1398/+0.2125"`). Both 2018 `N10` frames (`VR = 23.83, 23.65`) carry `0` defects (`1..6`) and sit inside NOIRLab CP `DQ=7` diff-detect islands (`0/108` Gaia static stars flagged; `47"` / `215 px` motion; `bright+DQ7` `0.79"` KFC `8/5000` and `2/5000`; both brighter `EXP 745228` neighbors carry `DQ=0`). The 2021 `S9` frame (`i = 22.94`) is `DQ=0` clean with `frac_dq7 = 0.0` (raw all-CCD `102/5000`, `p95 <= 0.0240`).
   - **Blind LOOO & dedup:** `2016+2018+2026 -> 2021 W84 = 0.297"` (`1.1 px`), `2018+2021+2026 -> 2016 T09 = 0.156"`, `2018+2026 -> 2016 = 0.907"`. Symmetric `+/-10"` shifts on `2021 W84` rise to `0.8108"/0.8555"` (Dec) and `0.6729"/0.7085"` (RA). Zero matches in `1,602,923` `MPCORB` orbits (`< 94"`), Cerati `526`, GCT `main` + PR `#2944`, or Skydex `llms.txt`. Excluded `2021-03-14 N26` (edge-fill `x = 1.6 px`).
2. **Dec 22 Euclid (`MPC 273`) & Subaru (`T09`) drop:** `24,610` new Euclid lines (`1,206` tracklets, Dec 2023, L2 `s`-vectors) include `10` slow `ELW001Q..ELW001c` candidates (`v <= 3.5"/hr`, `mag 23.8-25.3`, `0` MPCORB hits; single-night arcs). Also `1,873` fresh `T09` lines and six zero-overlap 2-opp candidate-tier companions (`2025 OR345`, `2025 NR549`, `2026 ER135`, `2025 NZ551`, `2026 ED131`, `2026 EN129`, WAMO `I`); DECam retry confirmed existing `W84 u303806` for `2026 ER135` (`2024-03-17 VR 410s`, `pk_share = 0.089`, blank LS DR10).

## Caveats & 2027 Recovery

Cutout-local `3x3` SNRs (`6.60, 12.97, 4.34`) differ slightly from global-CCD-median KFC SNRs (`7.25, 14.04, 5.86`). DECam `VR` magnitudes use `PS1 DR2 r` zero-points without a `VR - r` term (`H_VR = 7.73`, `H_i = 6.98`, approx `H_V ~ 7.5-7.9`, `D ~ 79-176 km`). All residuals, scripts, and 2027 Rubin recovery coordinates (`2027-05-01`: `198.69833, -11.29381`, `38.31 AU`) are attached in `findings/code/` and the companion GitHub/Zenodo archive.
