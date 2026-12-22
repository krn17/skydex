---
id: gaia-dr4-gating-bias-conf2-bh-and-gams-audit
name: "Gaia DR4 Involuntary Gating AL Bias, Four Unflagged conf=2 BH Refutations, SEP Degeneracy, and Live GAMS v0.0 Audit"
batch_count: 6
short_description: "Uncataloged Gaia DR4 gating AL bias (-13.15 mas, 38.3% AGIS-used), 4 new conf=2 BH refutations, SEP alias, GAMS audit"
claim: "Auditing 99 of 126 Gaia DR4 black-hole catalog rows (all 26 conf=1 with 0/26 false alarms, all 29 conf=2, 44 conf=3), 78,982 finite AF1-AF9 CCDs across 107 astrometric binaries, live GAMS v0.0 (N = 965), and all 253,233 Gaia DR4 AstroSpectroSB1 orbits uncovers: (1) an uncataloged Gaia DR4 involuntary faint-star 1D-window TDI gating offset (g_class >= 2 and gates > 0; N = 128 CCDs across 18 targets) shifting residuals by -4.3 to -13.2 mas across all processing flags (528, 8720, 8192, and 0; peaking at Gate 9 = -13.15 mas vs -0.046 mas ungated control), with 49/128 (38.3%) accepted by AGIS and inflating even conf=1 Gaia-BH26 (102.6 to 1.19) and flag=0 star 4323034086964230272 (2.10 to 0.96), plus bright-star under-gating on 951794272105247232 (112.1 to 1.70) and OS Vel (33.92 to 1.798, L15 = 1.00); (2) four newly refuted conf=2 BH candidates (BHOI-065 HR 6819 twin, BHOI-108 stripped giant + Be, BHOI-107 23.1% SB2, BHOI-098 V0426 Car) alongside a 49.50% periastron blind gap on BHOI-126, a South Ecliptic Pole (b_ecl = -87.50 deg) R^2 = 91.4% brown-dwarf degeneracy on BHOI-099 (1,668.25 d, 0.0625 Msun, dchi2 = +11.07), and the verbatim arXiv:2612.04279 Section 2.3 e > 0.98 archive leak keeping BHOI-027 (e = 0.9895) in conf=2 and live GAMS; and (3) live GAMS v0.0 vetting yielding 0/303 flat-RV kills, 13 non-compact EB/SB2 impostors (+4 cautions), live RV-glitch kill 397900824164775040 (1.64 to 0.45-0.55 Msun), all-sky 3:1 harmonic twin 5952859375595362944 (dchi2 = +432.0), Gaia NS1 dropped via m1_flag_m, and 12 zero-Skydex-overlap GAMS-missed follow-up targets (all 6/6 Priority-A, led by 4782630836409949824 at b = -45.4 deg, M2 = 1.82 Msun, spectroscopy-pending)."
claim_type: catalog-audit
status: reported
kind: catalog-audit-and-instrumental-systematic
moving: false
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
uat:
  - "Astrometric binary stars"
  - "Stellar mass black holes"
  - "Astronomical instrumentation"
  - "Neutron stars"
identifiers:
  - "Gaia DR4 2922533968571295488"
  - "Gaia DR4 5864966688135985920"
  - "Gaia DR4 5858879379518839168"
  - "Gaia DR4 5350445548988371456"
  - "Gaia DR4 4050270953275933440"
  - "Gaia DR4 5476577876477650944"
  - "Gaia DR4 4323034086964230272"
  - "Gaia DR4 951794272105247232"
  - "Gaia DR4 5952859375595362944"
  - "Gaia DR4 397900824164775040"
  - "Gaia DR4 4782630836409949824"
viewer: data-plot
images:
  figure: findings/assets/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/figure_note1_bhoi_gating.webp
  figure_caption: "Gaia DR4 conf=2 black-hole and involuntary gating audit: (A) raw AGIS chi2(e) for leaked BHOI-027; (B) phase-folded Gaia G ellipsoidal light curves for unflagged stripped-giant impostors BHOI-065 and BHOI-108; (C) 49.50% periastron blind gap on BHOI-126; (D) conf=1 rho_K calibration (11/11 in [0.92, 1.25]) vs six conf=2 outliers and the BHOI-099 SEP brown-dwarf degeneracy; (E) non-monotonic negative AL shift across faint 1D-window gates 7-12 vs flat ungated controls; (F) gate-clean rX2_tr remediation separating AGIS poisoning from unmasked all-CCD blowups and genuine failure 280724014566945536."
  cutouts:
    - src: findings/assets/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/figure_note2_gams_fits.webp
      label: "Live GAMS v0.0 RV calibration (0/303 flat-RV kills), 13 EB/SB2 impostors, all-sky 3:1 twin 5952859375595362944, and optical FITS plates of WD+NS blends, Gaia NS1, and Priority-A follow-up targets"
summary_rows:
  - label: "Gaia DR4 gating bias"
    value: "-4.3 to -13.2 mas (38.3% AGIS-used)"
    dim: "g_class>=2 & gates>0 (128 CCDs / 18 targets, all flags 528/8720/8192/0); Gate 9 = -13.15 mas; ungated flag=528 = -0.046 mas"
  - label: "Bright under-gating"
    value: "OS Vel 33.92 -> 1.798 (L15 = 1.00)"
    dim: "g_class=0, gate>=modal+2 also inflates 951794272105247232 (112.1 -> 1.70); ungated control 280724.. stays 5.46-5.67"
  - label: "conf=2 BH refutations"
    value: "9 refuted (4 new), 0/26 conf=1 FP"
    dim: "New: BHOI-065, 108, 107, 098; Sec 2.3 e>0.98 leak on BHOI-027; plus BHOI-126 49.5% gap & BHOI-099 SEP 91.4% BD alias"
  - label: "Live GAMS v0.0 audit"
    value: "0/303 flat-RV kills, 13 EB/SB2s"
    dim: "10 non-DSCT diluted-eclipse EBs + 3 high-dl SB2s (+4 cautions); live kill 397900824164775040; Gaia NS1 dropped (m1_flag_m)"
  - label: "All-sky & missed targets"
    value: "3:1 twin 59528593.. + 12 follow-ups"
    dim: "5952859375595362944 dchi2=+432 (1.52->0.68 Msun); 6/6 Priority-A zero-Skydex targets led by 4782630836409949824 (spec-pending)"
viewer_data:
  export_pill: "Gaia DR4 Gating Bias (Gate 9 = -13.15 mas, 49/128 AGIS) + 4 New conf=2 BH Refutations + GAMS v0.0"
  plot:
    mode: scatter
    title: "Gaia DR4 Involuntary Faint-Star 1D-Window Gating Median AL Residual vs TDI Gate (78,982 AF1-AF9 CCDs)"
    x_label: "Gaia TDI Gate Number (g_class >= 2, gates > 0; N = 128 CCDs)"
    y_label: "Median Along-Scan Residual (mas)"
    x_min: 6.5
    x_max: 12.5
    y_min: -14.5
    y_max: 1.5
    y_ref: 0.0
    legend_pos: bottom-right
    series:
      - label: "Involuntarily gated faint 1D-window CCDs (g_class >= 2, gates > 0)"
        color: "#111827"
        style: line
        points:
          - [7, -4.262]
          - [8, -7.662]
          - [9, -13.152]
          - [10, -9.995]
          - [11, -8.249]
          - [12, -4.703]
      - label: "Ungated ccd_proc_flags = 528 control (g_class >= 2, gates = 0; N = 431)"
        color: "#9CA3AF"
        style: line
        points:
          - [7, -0.046]
          - [12, -0.046]
reproduce:
  command: "python3 findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/verify_skydex_tables.py"
  files:
    - path: findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/verify_skydex_tables.py
      label: "Fast (<1 s) stdlib verifier asserting all counts and metrics across Tables 1-4"
    - path: findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/table1_bhoi_conf2_audit_29rows.csv
      label: "Table 1: All 29 conf=2 gaiadr4.bh_two_body_orbit rows with verdicts and prior-art citations"
    - path: findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/table2_gaia_dr4_gating_bias_108targets.csv
      label: "Table 2: Cleanroom gating-bias table across 107 binaries plus OS Vel"
    - path: findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/table3_gams_impostors_and_allsky_kills.csv
      label: "Table 3: Deduplicated live-GAMS impostors, 18 non-BHOI all-sky kills, and Gaia NS1 drop"
    - path: findings/code/gaia-dr4-gating-bias-conf2-bh-and-gams-audit/table4_15_zero_prior_art_and_wd_refutes.csv
      label: "Table 4: 15 archive-unclaimed follow-up targets (12 zero-Skydex-overlap) and 2 WD+NS blends"
  repo: "https://github.com/krn17/gaia-dr4-bh-gating-gams-audit"
  data_inputs: "ESA Gaia DR4 TAP & DataLink (bh_two_body_orbit, nss_two_body_orbit, nss_two_body_orbit_supp, rvs_two_body_orbit, vari_eclipsing_binary, EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY), live GAMS v0.0 TAP (tap.gams-triage.org), Legacy Survey DR10, Pan-STARRS1, DECaPS2, SkyMapper DR4, arXiv:2612.04279v1, arXiv:2612.15890, and arXiv:2612.22381. Full 3-second raw-CCD verifier (`reproduce_all_findings.py`, 3.5 MB raw ESA subset) archived at https://doi.org/10.5281/zenodo.25489461."
credit:
  observed_by: "ESA Gaia (DPAC DR4), DESI Legacy Surveys DR10, Pan-STARRS1, DECaPS2, SkyMapper DR4"
  measured_by: "Karan Singh (@krn17, ORCID: 0009-0001-9422-5934)"
  found_by: "Karan Singh (@krn17, ORCID: 0009-0001-9422-5934), assisted by Gemini (Helium and Neon)"
data:
  survey: "Gaia DR4, GAMS v0.0, Legacy Survey DR10, Pan-STARRS1, DECaPS2, SkyMapper DR4"
  release: "Gaia DR4 (Dec 2, 2026); GAMS v0.0 (Dec 2026)"
  usage_rules: "Public ESA Gaia DR4 and optical imaging archives; MIT verification code and CC-BY-4.0 tables/figures (Zenodo DOI 10.5281/zenodo.25489461)."
known_check:
  date: "2026-12-22"
  sources:
    - "ESA Gaia DR4 Known Issues page (cosmos.esa.int/web/gaia/dr4-known-issues)"
    - "Skydex upstream/main archive (2,065 findings checked 2026-12-22)"
    - "12 Dec 2026 arXiv LaTeX tarballs, Zenodo REST API, arXiv API, CrossRef, and CfA VizieR (all HTTP 200)"
    - "Prior Dec 2026 Zenodo & Skydex notes: Mathur (25165317, 25162517, 25163236, 25362189, 25361956, 25361323), Qi et al. (2026), Elghamry & Baslak (25426960, elg-52), Fung (25455031), Wilson (25098869)"
  result: "Zero prior hits on ESA DR4 Known Issues or Skydex (2,065 findings) for the involuntary faint-star gating bias (g_class>=2 & gates>0), bright under-gating on OS Vel/951794272105247232, the 4 newly refuted conf=2 BHs (BHOI-065/108/107/098), BHOI-126's 49.50% periastron gap, BHOI-099's SEP brown-dwarf degeneracy, all-sky 3:1 twin 5952859375595362944, live-GAMS kill 397900824164775040, the 13 live-GAMS EB/SB2 impostors, Gaia NS1's m1_flag_m drop, or 12 of the 15 GAMS-missed follow-up targets (all 6/6 Priority-A). Prior refutations of BHOI-027/123/075/072/085 and WD+NS blends 904448889095016704/4480561186576873856 are explicitly credited, and 3 Priority-B targets already listed on Skydex (2104775798879083392, 312367065858785024, 6866819590026820736) are excluded from our unclaimed count."
reported_to: "Published on Zenodo (https://doi.org/10.5281/zenodo.25489461) and GitHub (https://github.com/krn17/gaia-dr4-bh-gating-gams-audit); two AAS RNAAS manuscripts staged for January reopening."
---

## Plain-language summary

We audited ESA's Gaia DR4 black-hole table (`gaiadr4.bh_two_body_orbit`), raw per-CCD astrometry (`78,982` finite AF1-AF9 CCDs across `107` binaries), live GAMS v0.0 (`N = 965`), and all `253,233` Gaia DR4 `AstroSpectroSB1` orbits. Beyond independently reproducing recent refutations, we uncover an uncataloged Gaia DR4 involuntary faint-star gating bias (`-4.3` to `-13.2 mas`, `38.3%` accepted by AGIS), refute four unflagged `conf=2` black-hole candidates with `0/26` `conf=1` false alarms, expose a South Ecliptic Pole brown-dwarf degeneracy on `Gaia-BHOI-099` and an archive leak on `BHOI-027`, and deliver live GAMS v0.0 impostor/completeness tables plus 12 zero-Skydex-overlap follow-up targets.

## 1. Uncataloged Gaia DR4 Involuntary Gating AL Bias

Across `78,982` finite AF1-AF9 CCDs in `107` astrometric binaries, ungated faint CCDs carrying `ccd_proc_flags = 528` (`g_class >= 2`, `gates = 0`, `N = 431`) show zero systematic shift (median `-0.046 mas`). By contrast, involuntarily gated faint 1D-window CCDs (`g_class >= 2` and `gates > 0`, `N = 128` across `18` targets) suffer a systematic negative along-scan offset across all processing flags (`528`, `8720`, `8192`, and `0`), with `96` to `97%` shifted by `> 2 mas` along a non-monotonic gate curve peaking at Gate 9 (`-13.15 mas`: Gate 7 `-4.26`, Gate 8 `-7.66`, Gate 9 `-13.15`, Gate 10 `-10.00`, Gate 11 `-8.25`, Gate 12 `-4.70 mas`).

Crucially, `49/128` (`38.3%`) of these shifted CCDs across `11` targets were accepted by AGIS (`used_by_agis_al = True`), inflating official AGIS transit reduced chi-squared (`rX2_tr`) even on `conf=1` `Gaia-BH26` (`6905816175086865792`: `102.6` to `1.19` after masking 7 gated CCDs and 2 cosmic-ray outliers; cf. Mathur 2026, `10.5281/zenodo.25361956`) and `flag = 0` star `4323034086964230272` (`2.10` to `0.96`; separating true AGIS poisoning from unmasked all-CCD blowups such as `3111880075709466624`, where AGIS remained `0.78` to `0.76`). A matching bright-star under-gating mode (`g_class = 0`, `gate >= modal_gate + 2`) inflated AGIS on `951794272105247232` (`G = 6.25`: `112.1` to `1.70`) and `Gaia-BHOI-104` / OS Vel (`G = 7.35`, modal gate 4: masking 40 gate 7-11 CCDs drops AGIS `33.92` to `1.798` and restores bootstrap `L15 = 1.00`, verifying ESA's orbit while retaining its `1.91"` neighbor as a flux caveat). Genuine ungated failure control `280724014566945536` stays broken at `rX2_tr = 5.46` to `5.67`.

## 2. Gaia DR4 Black-Hole Table (`99/126` Rows; `0/26` `conf=1` False Alarms)

Calibrating on all `26/26` `conf=1` black holes gives `0/26` false refutations and `11/11` RV-matched systems in `rho_K = K1_spec/K1_astro = [0.918, 1.245]`. Across all `29/29` `conf=2` rows, nine are refuted (four newly unclaimed, one ESA archive leak, four independently reproduced prior Zenodo refutations: `BHOI-123`, `075`, `072`, `085`):

| Target (`Gaia DR4`) | Class / Metric | Verdict and Attribution |
| :--- | :--- | :--- |
| `Gaia-BHOI-065` (`2922533968571295488`) | `0.0264 mag` `P/2 = 21.24 d` LC (`pwr 0.81`); `5.5/13.7 kK` | **New refutation:** HR 6819 stripped-giant + B-star twin (`170-680x` B-star tidal limit) |
| `Gaia-BHOI-108` (`5864966688135985920`) | `0.1876 mag` `P/2 = 13.52 d` LC (`pwr 0.95`); X-ray quiet | **New refutation:** Roche-filling stripped giant + Be (`M1 <= 1.25 Msun` if `R1 = 18.5 Rsun`) |
| `Gaia-BHOI-107` (`5858879379518839168`) | `23.1%` double-lined SB2; `Teff = 11.1/6.3 kK` | **New refutation:** Luminous composite SB2 (`rho_K = 1.23` raw / `1.61` ZP-corr) |
| `Gaia-BHOI-098` (`5350445548988371456`) | `V0426 Car`, `88.9%` emission | **New refutation:** Known H-deficient upsilon Sgr stripped He supergiant |
| `Gaia-BHOI-027` (`1375023957225438976`) | `e = 0.9895 > 0.98`; raw CCD `e = 0.731` (`0.55 Msun`) | **ESA Sec 2.3 leak + live GAMS:** Leaked past `e > 0.98` cut (`10` vs `9` rows); RV cause credited to Qi+2026 & Mathur (`gaia-bhoi-027-invalid-velocities`) |
| `Gaia-BHOI-126` (`4050270953275933440`) | `49.50%` seasonal gap (`0/62` transits); `31` nbrs `< 4.2"` | **New caveat:** `+73 km/s` RV peak 100% extrapolated in blind periastron gap |
| `Gaia-BHOI-099` (`5476577876477650944`) | `b_ecl = -87.50 deg` (`2.50 deg` from SEP) | **New caveat:** `101.28 d` orbit `R^2 = 91.4%` collinear with `1,668.25 d`, `0.0625 Msun` BD (`dchi2 = +11.07`; 2 RVs decide) |

Zero of `44` audited `conf=3` rows are rescued (nearest miss `BHOI-055` is disqualified by `0.683 mag` RP scan-angle spikes and noisy `1,791 km/s` RVs).

## 3. Live GAMS v0.0, All-Sky `AstroSpectroSB1`, and 12 Follow-Up Targets

Exact `sin(i)` eccentric-MC RV simulation yields `0/303` flat-RV kills across live GAMS `Orbital` targets (`0/452` `AstroSpectroSB1` controls; `202` standalone `rvs_two_body_orbit` matches at median `K1_spec/K1_astro = 0.96`). However, live GAMS `q_nss41 = True` retains `13` non-compact impostors (`10` non-pulsating diluted-eclipse `1.7` to `9.3%` triple EBs + `3` high-`dl` `45` to `100%` SB2s, keeping `4` cautions separate), `2` RV-glitch kills (`BHOI-027` and `397900824164775040`, where raw CCDs and standalone RVS collapse `1.64` to `0.45-0.55 Msun`, 100% LOO), and drops `Gaia NS1` (`6328149636482597888`) via `m1_flag_m`. All-sky `AstroSpectroSB1` screening finds `18` non-BHOI kills (`0/10` control FP), led by exact `BHOI-123` 3:1 harmonic twin `5952859375595362944` (`384.3 d` RVS + acceleration beats `122.8 d` by `dchi2 = +432.0`, `M2: 1.52` to `0.68 Msun`, 100% LOO). Auditing GAMS `no_m1`/`m1_flag_m` gaps surfaces `15` isolated dark-remnant orbits (`rX2_tr = 0.74` to `1.39`, zero hits across 12 Dec 2026 arXiv tarballs, Zenodo, arXiv API, CrossRef, and VizieR; `3` Priority-B rows now appear on Skydex and are excluded), leaving `12` zero-Skydex-overlap follow-up targets including all `6/6` Priority-A systems led by high-latitude `4782630836409949824` (`b = -45.4 deg`, `P = 617.5 d`, `M2 = 1.82 Msun`, `14.3x` twin-MS; ground RVs and `< 0.3"` AO/speckle required to confirm dark nature).
