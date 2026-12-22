---
id: horizon1-2025nk560-2015ky418-mpc608-forensics
name: "Horizon-1 MPC 309 Mining: 2025 NK560 (11.05 yr, MPC 0000CRPd) & 2015 KY418 (5:2 SDO, 6x CFHT) + MPC 608 Forensic Crack (34.3% ITF)"
batch_count: 3
short_description: "Two 3-opp TNO rescues (2025 NK560 11.05 yr DECam; 2015 KY418 55.3 AU CFHT) plus MPC 608 +3.000 hr & 34.3% ITF audit"
claim: "Mining the rescued 110,196-observation Cerro Paranal VST/KiDS (MPC 309 M00*) catalog with 11-body REBOUND IAS15 and 1D Line-of-Variation needle scanning yields two new 3-opposition TNO rescues and resolves the MPC 608 daytime ITF cluster: (1) Rubin TNO 2025 NK560 links to rescued MPC 309 K309_21577 (M002501, 2014-07-20) and 3 deep 2016 DECam VR exposures (ON SNR 11.9-22.5 vs same-filter OFF -0.97..-0.07; 11.0505 yr, 20 obs, 0.0785 arcsec RMS, a=47.204 AU, e=0.283, i=28.67 deg; MPC vmsops ACCEPTED under 0000CRPd, obsIDs LxpJOd110000CRPd010000001..3); (2) high-eccentricity candidate 5:2-resonant SDO 2015 KY418 links to rescued MPC 309 K309_19933 (M002302, 2014-03-26) and 6 consecutive Gaia-DR3-recalibrated 2017-04-27 CFHT MegaPrime exposures (3x320s g + 3x300s r, ON SNR 16.9-23.3 vs Gaia3-registered 2007 CFHT OFF -1.29..+1.42 / ap -3.10..-0.67; 3.089 yr, 29 obs, 0.0901 arcsec RMS, 568 RMS 0.0262 arcsec, blind LOO 2014 309 = 0.372 arcsec, a=55.3085 AU, e=0.4408, q=30.93 AU); and (3) MPC 608 (2004-04-21, 153 obs / 51 tracklets, 100% of MPC 608 daytime SunAlt>0 obs) suffers an exact +3.000 hr PDT/HST timestamp error (49/51 verified on JPL Horizons 608@399: 0.597 vs 72.82 arcsec raw KFC, 122x collapse), alongside 6 WCS-shifted nights totaling 936/2,726 (34.3%) affected MPC 608 ITF observations."
claim_type: link
kind: trans-neptunian-object
uat:
  - Trans-Neptunian objects
  - Scattered disk objects
  - Astrometry
  - Sky surveys
moving: true
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
reported_to: "MPC live archival ADES 2022 submissions: 2025 NK560 (2026-12-21T20:42:43.063_0000CRPd, vmsops accepted, 3/3 obsIDs) and 2015 KY418 (2026-12-22T04:17:01.220_0000CRT9, vmsops accepted, 6/6 obsIDs); Zenodo DOI https://doi.org/10.5281/zenodo.25513030; code at https://github.com/krn17/horizon1-mpc309-tno-goldmine"
viewer: solar-orbit
images:
  cutouts:
    - src: findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/nk560_decam_20160901_vr.webp
      label: "2025 NK560 | CTIO DECam VR N23 | 2016-09-01 (22.5 sigma, OFF -0.27, MPC 0000CRPd)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/nk560_decam_20160905_vr.webp
      label: "2025 NK560 | CTIO DECam VR N22 | 2016-09-05 (14.6 sigma, OFF -0.07, 330 arcsec motion)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/ky418_cfht_20170427_r.webp
      label: "2015 KY418 | CFHT MegaPrime r | 2017-04-27 2100883p (23.3 sigma, Gaia3 2007 OFF -1.17, bg 0/200)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/ky418_cfht_20170427_g.webp
      label: "2015 KY418 | CFHT MegaPrime g | 2017-04-27 2100881p (18.8 sigma, Gaia3 2007 OFF -0.51, 1.84 arcsec/31m)"
      crosshair: [0.50, 0.50]
  fov_arcsec: 16
  scale_label: '14-16" DECam W84 / CFHT 568'
coords:
  ra_deg: 331.55385
  dec_deg: -29.48556
  epoch_mjd: 57632.09944
identifiers:
  - "2025 NK560 (K25Nu0K, MPC 309 K309_21577 + 3 W84 DECam VR [MPC 0000CRPd] + 12 X05 Rubin)"
  - "2015 KY418 (K15Kf8Y, MPC 309 K309_19933 + 6 CFHT 568 g/r [MPC 0000CRT9] + 19 T09 HSC)"
  - "MPC 608 Haleakala-AMOS (2004-04-21 +3.000 hr 153 obs; 2000-04-29 +88.016 s RA 54 obs; 936/2,726 = 34.3% ITF)"
summary_rows:
  - label: "2025 NK560 (K25Nu0K)"
    value: "3 opp, 11.05 yr, 0.0785 arcsec RMS"
    dim: "a=47.204 AU, e=0.283, q=33.84 AU, i=28.67 deg; 3 DECam VR (ON 11.9-22.5 vs OFF -0.97..-0.07); MPC vmsops ACCEPTED 0000CRPd"
  - label: "2015 KY418 (K15Kf8Y)"
    value: "3 opp, 3.09 yr, 0.0901 arcsec RMS"
    dim: "a=55.3085 AU (cand. 5:2 SDO), e=0.4408, q=30.93 AU, i=14.92 deg; 6 Gaia3 CFHT g/r (ON 16.9-23.3 vs 2007 OFF; 568 RMS 0.0262 arcsec; blind LOO 2014 309 = 0.372 arcsec; MPC vmsops ACCEPTED 0000CRT9, 6/6 obsIDs)"
  - label: "MPC 608 (2004-04-21)"
    value: "153 obs (+3.000 hr PDT/HST bug)"
    dim: "140/140 daytime SunAlt>0 -> 153/153 night; 49/51 (96.1%) JPL Horizons 608@399: 0.597 vs 72.82 arcsec raw (122x); parallax 0.561 vs 1.94-2.76 arcsec"
  - label: "MPC 608 Full ITF Audit"
    value: "936 / 2,726 obs (34.3%, 7 nights)"
    dim: "Includes 2003-08-09 (651/657 WCS shift +82.9s RA/rot), 2000-04-29 (54 obs +88.016s RA -> 874.9 to 0.764 arcsec), and 4 ~1-arcmin WCS nights (78 obs)"
viewer_data:
  el:
    a: 47.203622
    e: 0.283108
    i: 28.66612
    node: 355.59343
    peri: 306.33316
    M0: 7.86355
    n: 0.0030391
    epoch: 2457000.5
  obs_jd: [2456858.70384, 2456858.70853, 2456858.71321, 2456858.71788, 2456858.72257, 2457632.60175, 2457635.55683, 2457636.56256]
  orbits_file: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/orbits.csv
reproduce:
  command: python3 findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/verify_horizon1_skydex.py
  files:
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/orbits.csv
      label: 11-body REBOUND barycentric J2000 orbital elements for 2025 NK560 and 2015 KY418
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/astrometry_w84_2025NK560_ades2022.psv
      label: MPC vmsops-accepted (0000CRPd) ADES 2022 PSV for 2025 NK560 (3 DECam VR)
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/astrometry_568_2015KY418_ades2022.psv
      label: Strict ADES 2022 PSV for 2015 KY418 (6 CFHT MegaPrime g/r)
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/astrometry_309_repaired_mpc80.txt
      label: 9 repaired 2014 MPC 309 MPC80 lines (M002501 + M002302)
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/mpc608_20040421_repaired_minus3h_153obs.mpc80
      label: Repaired 153-obs MPC 608 (2004-04-21, -3.000 hr) MPC80 catalog
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/mpc608_20000429_repaired_minus88p016s_54obs.mpc80
      label: Repaired 54-obs MPC 608 (2000-04-29, -88.016 s RA) MPC80 catalog
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/table_mpc608_20040421_horizons.csv
      label: 49/51 live JPL Horizons (608@399) verification receipts for MPC 608 (2004-04-21)
    - path: findings/code/horizon1-2025nk560-2015ky418-mpc608-forensics/verify_horizon1_skydex.py
      label: Offline verification script
---

![2025 NK560 Proof Sheet](findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/proof_sheet_1_2025nk560.webp)

![2015 KY418 Proof Sheet](findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/proof_sheet_3_2015ky418.webp)

![MPC 608 Forensics Proof Sheet](findings/assets/horizon1-2025nk560-2015ky418-mpc608-forensics/proof_sheet_2_mpc608.webp)
