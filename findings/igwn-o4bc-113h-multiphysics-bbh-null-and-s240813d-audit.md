---
id: igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit
name: "Disjoint 112.7-Hour O4b+O4c Eccentric & Precessing IMBH Blind Search, Rate Limits, and S240813d Audit"
claim_type: null-result
status: candidate
kind: gravitational-wave-search-null
hunt: public-igwn-missed-bbh-mergers
short_description: "112.7-h O4b+O4c eccentric/IMBH search: 6/6 high-mass GWTC BBHs recovered, 0 missed mergers, S240813d audited"
claim: "A disjoint 112.662 h multi-physics blind search of public LIGO O4b+O4c strain (100 H1+L1 pairs, 64 circular/eccentric/precessing templates, 5.1409 yr 40,000-slide background) blindly recovers 8/16 cataloged GWTC-5.0/6.0 events (6/6 with M_det >= 89 M_sun), finds zero uncataloged BBH mergers at rho_coh_rw >= 8.0, and sets veto-in-the-loop source-frame Cousins-Highland rate bounds of R_90 <= 3.642 Gpc^-3 yr^-1 (120 M_sun precessing IMBH), <= 16.88 Gpc^-3 yr^-1 (70 M_sun high-q), and <= 136.9 Gpc^-3 yr^-1 (60 M_sun e=0.30 eccentric BBH, bank-gap limited); an accompanying L1+V1 forensic audit of uncataloged O4b alert S240813d resolves its Bilby timing (+20.825 ms) and finds 0 matching L1 glitches in 118.03 unique O4b hours, while leaving it unconfirmed due to a Bayesian tie against a 5-parameter chirplet (ln B = -0.204)."
discovered_date: "2026-12-22"
discoverer: "Karan Singh (@krn17)"
uat:
  - "Gravitational wave sources"
  - "Gravitational wave astronomy"
  - "Stellar mass black holes"
  - "Compact binary stars"
reported_to: "archived on Zenodo (https://doi.org/10.5281/zenodo.25513585) and GitHub (https://github.com/krn17/igwn-o4bc-multiphysics-bbh-audit)"
viewer: figure
images:
  figure: findings/assets/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/figure.webp
  figure_caption: "(A) 40,000-slide O4b+O4c empirical rate (5.14 yr), 8/16 blind GWTC recoveries, and 3/3 rejected glitches. (B) Veto-in-the-loop recovery (2,760 real-strain injections, n=120/shell, 0/200 neg FP). (C) Source-frame Cousins-Highland R_90 bounds."
label:
  observing_run: "LIGO-Virgo O4b and O4c (GWTC-5.0 / GWTC-6.0)"
  live_exposure: "112.662 h primary H1+L1 (141.275 h cumulative with R1)"
  background: "5.1409 yr (40,000 inverted-index full-bank slides)"
  positive_benchmark: "8/16 GWTC-5.0/6.0 (6/6 high-mass M_det >= 89 M_sun; 8/8 veto pass)"
  negative_control: "0/200 real-noise zero-injection FP (max rho_coh_rw = 6.465)"
  missed_mergers: "0 uncataloged survivors at rho_coh_rw >= 8.0 (and >= 7.6)"
  best_rate_limit: "R_90 <= 3.642 Gpc^-3 yr^-1 (120 M_sun source-frame IMBH)"
  outlier_audit: "S240813d unconfirmed rare O4b outlier (ln B = -0.204 vs chirplet)"
credit:
  observed_by: "LIGO Scientific, Virgo, and KAGRA Collaborations (GWOSC O4b_4KHZ_R1 and O4c_4KHZ_R1 public strain releases)"
  measured_by: "Karan Singh (@krn17) (AI-assisted analysis and independent contrarian validation; not human peer-reviewed)"
  found_by: "Karan Singh (@krn17) (AI-assisted analysis and independent contrarian validation; not human peer-reviewed)"
data:
  archive: "Gravitational Wave Open Science Center (GWOSC)"
  release: "O4b_4KHZ_R1 (doi:10.7935/8emv-ag54) and O4c_4KHZ_R1, 100 disjoint coincident H1+L1 4096-s frame pairs plus 105 stratified O4b L1 frames (118.03 h) for the S240813d background census"
  detectors: "LIGO Hanford (H1), LIGO Livingston (L1), Virgo (V1 follow-up)"
  usage_rules: "Public GWOSC open gravitational-wave strain data (CC-BY-4.0); derived tables, figures, and verification scripts only."
known_check:
  date: "2026-12-22"
  sources:
    - "All 19 GWOSC Event Portal catalogs (GWTC-1 through GWTC-6.0; 536 events)"
    - "GWTC-5.0 (arXiv:2605.27225) and GWTC-6.0 (arXiv:2612.23563, arXiv:2612.29074)"
    - "GWTC-4.0 Lurkers catalog (arXiv:2611.16985) and 5,419 O4 GraceDB superevents"
    - "All 8 prior submissions to public-igwn-missed-bbh-mergers (verified 0 s overlap across all 100 pairs)"
  result: "Zero temporal overlap with all 8 prior Skydex hunt entries; all 8 recovered blind triggers match published GWTC-5.0/6.0 mergers; zero uncataloged BBH mergers survive at rho_coh_rw >= 8.0."
reproduce:
  command: "python3 findings/code/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/verify_summary.py"
  files:
    - path: findings/code/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/verify_summary.py
      label: "Independent verification of Planck-2018 quad <VT>, Cousins-Highland R_90, and 16-event GWTC accounting"
    - path: findings/code/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/blind_and_vt_summary.json
      label: "Complete 112.662-h blind search, 2,760 veto-in-the-loop injections, and 200 negative controls"
    - path: findings/code/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/gwtc16_accounting.json
      label: "Per-event accounting of all 16 GWTC-5.0/6.0 events and lock-loss gap verification"
    - path: findings/code/igwn-o4bc-113h-multiphysics-bbh-null-and-s240813d-audit/s240813d_pe_and_118h_census.json
      label: "S240813d 32,768-cell coherent L1+V1 PE controls and 118.03-h O4b L1 census"
  repo: "https://github.com/krn17/igwn-o4bc-multiphysics-bbh-audit"
  data_inputs: "GWOSC O4b_4KHZ_R1 and O4c_4KHZ_R1 public 4096-Hz HDF5 strain files (DATA + CBC_CAT1 + CBC_CAT2 + NO_CBC_HW_INJ + NO_BURST_HW_INJ) streamed over OSDF Pelican CDN and gwosc.org."
---

## Plain-language summary

We searched 112.7 hours of untouched public LIGO O4b and O4c data for eccentric, strongly precessing, and intermediate-mass binary black hole mergers that standard searches can miss. We blindly recovered all 6 high-mass cataloged mergers inside our window, found zero missed mergers, set verified rate upper limits from 2,760 real-data simulations, and audited the uncataloged O4b outlier S240813d as an unresolved Bayesian tie against a chirping glitch.

## Introduction

Standard gravitational-wave template banks assume quasi-circular, aligned-spin binaries and lose sensitivity to orbital eccentricity, strong spin precession, and short intermediate-mass black hole (IMBH) mergers. Here we search disjoint O4b and O4c strain with an eccentric and precessing template bank and perform a forensic follow-up of uncataloged O4 GraceDB alerts.

## Methods

We scanned 100 coincident H1+L1 4096-s frame pairs (112.662 h clean livetime: 56.558 h O4b, 56.104 h O4c; 141.275 h cumulative with an earlier 28.613 h block) with zero GPS overlap against all 8 prior hunt entries. A 64-template LALSuite bank (24 `IMRPhenomXAS`, 24 `EccentricTD` + Kerr ringdown `e = 0.15, 0.30, 0.45`, and 16 `IMRPhenomXPHM`) screened 1024-Hz `resample_poly` strain (20 to 480 Hz) using coherent H1-L1 SNR with `p = 16` Allen `chi^2_r` re-weighting (`rho_coh_rw >= 8.0`), amplitude balance (`snr_ratio >= 0.35`), and a 12-template Sine-Gaussian glitch veto (`dBIC_vs_glitch > 0`, `dBIC_vs_noise > 5.0`), calibrated with 40,000 inverted-index time slides (5.1409 yr background). Source-frame sensitive volume `<VT>` under Planck-2018 flat LCDM (`scipy.integrate.quad`, inverse-CDF `dV_T/dz` sampling, Cousins-Highland marginalization) was measured by running all search vetoes inside the injection loop across 2,760 real-strain injections (`n = 120`/shell in 8 GWTC-free O4b+O4c frames) plus 200 un-zeroed real-noise negative controls.

## Results

All 16 cataloged GWTC-5.0/6.0 events in the 112.662 h footprint are accounted for: 8 were blindly recovered (6/6 high-mass `M_det >= 89 M_sun`, 7/11 PE-published, 1/5 marginal no-PE; 8/8 veto pass), while the 8 misses are 4 marginal no-PE alerts (`FAR = 2.2 to 6.0 yr^-1`) and 4 low-secondary-mass (`8.4 to 10.9 M_sun`) three-detector binaries in bank gaps. Zero uncataloged triggers survive at `rho_coh_rw >= 8.0` or `>= 7.6` (3 glitches `>= 8.0` rejected at `dBIC_vs_glitch = -627` to `-257,445`; max clean `7.513`), and 0/200 real-noise negative controls trigger (max `6.465`; one-sided 90% UL `<= 1.15%`). Re-testing all 5 rejected blind glitches confirms raw Sine-Gaussian `dBIC_vs_glitch` is safer than `chi^2`-reweighted `sg_rw`, which flips 4/5 glitches positive on `dBIC_g`.

| Source-Frame Population (`n = 120`/shell) | Outer Tail (`eff`/`V`) | Veto Surv. | `V_sens` (`Gpc^3`) | R2 `112.7 h` `R_90,CH` (`Gpc^-3 yr^-1`) | Cum. `141.3 h` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Precessing IMBH (`120 M_sun`, `chi_p=0.45`) | `0.83%`/`1.01%` | `87.3%` | `49.36 +/- 2.68` | **`<= 3.642`** (`3.985` 95%-low) | `<= 2.904` |
| Precessing High-`q` (`70 M_sun`, `q=0.28`) | `0.00%`/`0.00%` | `80.5%` | `10.72 +/- 0.99` | **`<= 16.88`** (`19.70` 95%-low) | `<= 13.46` |
| Eccentric BBH (`60 M_sun`, `e=0.30`) | `1.67%`/`14.43%*` | `26.3%` | `1.356 +/- 0.231` | **`<= 136.9`** (`183.6` 95%-low) | `<= 109.2` |

Separately, auditing 23 clean uncataloged O4 GraceDB alerts rejects 8 as glitches and places 4 multi-pipeline triggers (`S251017at`, `S250214bv`, `S251011ax`, `S240513cx`) above `FAR = 1 yr^-1` after bank trials. The O4b `L1+V1` outlier `S240813d` (`H1` offline, GPS `1407559171.35`) matches Bilby timing (`+20.825 ms` vs `+20.85 ms`) and distance (`2152 Mpc`) in 32,768-cell `IMRPhenomXPHM` inference with 0 matching L1 glitches in 118.03 unique O4b hours (90% UL `<= 171 yr^-1`), yet remains unconfirmed due to a Bayesian tie against a 5-parameter chirplet (`ln B_coh = -0.204 +/- 0.408`, `ln B_CI = -0.452`).

## Discussion

At high SNR (`< 1.2 Gpc`), coarse-bank `chi^2_r` saturation lets raw-SG `dBIC_vs_glitch` reject ~41% of nearby precessing injections and ~90% of nearby `ecc60` injections across the `56 to 78 M_sun` gap; veto-in-the-loop calibration captures this loss conservatively (`Shells 2 to 8` retain `94% to 98%` for precessing systems). Outermost shells converge below 5% for `IMBH_120` and `highq_70`, while `ecc60` keeps a conservative `14.43%` in Shell 7 (`eff = 1.67%`). Binary inspection of cutout `1446770371.14` confirms its trailing L1 zeros arise from a `137 s` lock-loss gap starting `+4.01 s` after the scanned 64 s block (0 dropout samples scanned). Denser eccentric tiling and private LVK PEM checks on `S240813d` are the decisive next steps.
