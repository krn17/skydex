---
id: euclid-dr1-deep-survey-faint-lens-candidates
name: "J034915-492312 + 3 Uncataloged Euclid DR1 Deep Survey Faint Strong-Lens Candidates"
batch_count: 4
short_description: "Four uncataloged, spectroscopy-pending non-Gaia faint strong-lens candidates (VIS 22.8-23.9) in Euclid DR1 Deep"
claim: "Searching the 1,343-tile multi-visit Euclid DR1 Deep Survey (51.8M objects across EDF-N, EDF-S, and EDF-F, excluded from both ECLIPSE arXiv:2611.15883 and arXiv:2612.10219) against a 38,474-entry lens exclusion wall (>15\") and live Gaia DR4 veto (>10\"=0) yields four uncataloged, spectroscopy-pending faint candidates (zero Grade-A lenses claimed): Grade B/C binary elliptical group + tangential blue arc W2_B2_0765 (J034915-492312; joint D1+D2 subtraction removes 99.82% of D2 core flux, isolating a z_m1=2.10 arc at 1.72\" from the pair midpoint, 24.6 deg off tangential, sigma_v=333 to 380 km/s), plus three Grade C systems W2_B1_0031 (anomalous twin-knot AGN-color host with severe mass tension), W2_B2_0800 (neighbor-masked single arc without counter-image), and W2_B1_0040 (uncataloged z_NISP=1.053 cluster core), calibrated against 48 controls (10 Q1 Grade-A lenses vs 38 non-lens controls across EDF-N/S/F) with 29 audited finalists honestly rejected."
claim_type: new discovery
kind: gravitational-lens
uat:
  - Strong gravitational lensing
  - Galaxy groups
  - Galaxy clusters
  - Gravitational lensing
moving: false
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
reported_to: "Zenodo DOI https://doi.org/10.5281/zenodo.25537232; code, 48-control benchmark, and 29-object ledger at https://github.com/krn17/euclid-dr1-deep-survey-faint-lenses"
viewer: figure
images:
  cutouts:
    - src: findings/assets/euclid-dr1-deep-survey-faint-lens-candidates/w2_b2_0765_euclid_rgb.webp
      label: "W2_B2_0765 (J034915-492312, EDF-S) | Grade B/C | Binary z~0.87 ellipticals + z=2.10 blue arc (6.1\" Euclid RGB)"
    - src: findings/assets/euclid-dr1-deep-survey-faint-lens-candidates/w2_b1_0031_euclid_rgb.webp
      label: "W2_B1_0031 (J041027-484459, EDF-S) | Grade C | Faint red AGN-color host + twin blue knots (6.1\" Euclid RGB)"
    - src: findings/assets/euclid-dr1-deep-survey-faint-lens-candidates/w2_b2_0800_euclid_rgb.webp
      label: "W2_B2_0800 (J181737+654544, EDF-N) | Grade C | Isolated z=1.05 elliptical + z=3.15 blue arc (6.1\" Euclid RGB)"
    - src: findings/assets/euclid-dr1-deep-survey-faint-lens-candidates/w2_b1_0040_euclid_rgb.webp
      label: "W2_B1_0040 (J042112-460525, EDF-S) | Grade C | Uncataloged z_NISP=1.053 cluster core (6.1\" Euclid RGB)"
  fov_arcsec: 6.1
  scale_label: '6.1" (0.1"/px Euclid DR1 Deep Survey, N up, E left)'
  figure: findings/assets/euclid-dr1-deep-survey-faint-lens-candidates/WAVE2_EUCLID_DEEP_LENSES_PLATE.webp
  figure_caption: "Euclid DR1 Deep Survey faint strong-lens candidates: 12.1\" wide RGB, 6.1\" zoom RGB, elliptical-Sersic VIS residuals (99.82% D1+D2 subtraction on W2_B2_0765, right-edge neighbor mask on W2_B2_0800), null disk models, and noise-calibrated SIE / 2-SIE reconstructions."
coords:
  ra_deg: 57.31530
  dec_deg: -49.38680
  epoch_mjd: null
identifiers:
  - "W2_B2_0765"
  - "WISEA J034915.73-492312.3"
  - "W2_B1_0031"
  - "WISEA J041027.72-484458.7"
  - "W2_B2_0800"
  - "WISEA J181737.71+654544.7"
  - "W2_B1_0040"
  - "WISEA J042112.47-460525.6"
summary_rows:
  - label: W2_B2_0765 (Grade B/C)
    value: "Binary z~0.87 + z=2.10 blue arc"
    dim: "EDF-S; 99.82% D2 sub; arc 1.72\" from pair mid (24.6 deg off tan); sigma_v 333-380 km/s; 1-Disk R2=0.77 vs 2-SIE 0.76"
  - label: W2_B1_0031 (Grade C)
    value: "Twin knots + W1-W2=+1.26 host"
    dim: "EDF-S; r=2.0\" detached blue knots; 2-Disks R2=0.78 beats SIE 0.39 (dBIC2=-3,131); severe 564-707 km/s mass tension"
  - label: W2_B2_0800 (Grade C)
    value: "z=1.05 ell + z=3.15 single arc"
    dim: "EDF-N; ~3\" W neighbor masked (185 px); chi2r~0.85, unpinned SIE R2=0.86 vs 1-Disk 0.86 (dBIC1=-83); no counter-image"
  - label: W2_B1_0040 (Grade C)
    value: "Uncataloged z=1.053 cluster core"
    dim: "EDF-S; 0 Wen+Han24/eRASS1 <90\"; 2-Disks beats SIE (dBIC2=-2,048); bright r~2.1\" neighbors z=0.29-0.41"
  - label: 48-Control Calibration
    value: "5/10 Q1 lenses vs 0/38 non-lenses"
    dim: "Strict dBIC2>+200, R2>0.5, unpinned bar (95% 1-sided <=7.58%); 0/4 Wave-2 targets clear Grade-A bar; 29/33 rejected"
---

## Discovery Context

Both the Euclid DR1 ECLIPSE strong-lens catalog (`arXiv:2611.15883`, `26,662` lenses) and the December 2026 faint Wide search (`arXiv:2612.10219`, `4,432` candidates) explicitly exclude the `1,343`-tile multi-visit stacked Euclid Deep Survey (`dr1.mer_catalogue_deep_survey`, `51.8M` objects across EDF-N, EDF-S, and EDF-F), which was previously searched only at shallow single-visit Q1 depth.

Filtering the Deep Survey for non-Gaia (`> 3"` initial veto, live ESA Gaia DR4 `< 10" = 0` on all retained targets) faint red-deflector systems (`VIS = 20.5 to 24.5`) at `> 15"` from a `38,474`-entry multi-archive exclusion wall yielded `1,109` valid 4-band cutouts. Using `MAGZERO`-calibrated physical `uJy` photometry (`VIS = 24.5, Y = 29.8, J = 30.1, H = 30.0`), free elliptical Sersic subtraction, and noise-calibrated `1-Disk`, `2-Disks`, and `SIE / 2-SIE` modeling (`k_corr = 1.115, f_sys = 0.08`, isolated-elliptical median `chi2_red = 0.993`), we calibrated against `48` controls (`10` Euclid Q1 Grade-A lenses, `20` original non-lens controls, and `18` faint `VIS = 22.5 to 24.5` multi-field controls across 18 distinct tiles in EDF-N, EDF-S, and EDF-F).

## Retained Spectroscopy-Pending Candidates (Zero Grade-A Lenses Claimed)

1. **W2_B2_0765 (`57.31530, -49.38680`, EDF-S, Grade B/C):** Passive binary red elliptical pair (`z_m1 = 0.868, 0.854`, `H = 20.85, 21.50`, `W1-W2 = -0.04`) with a curved blue arc (`VIS = 24.07`, `z_m1 = 2.10`, `z90 = [0.76, 2.54]`) `233.2"` from the nearest Q1 lens. Simultaneous `D1 + D2` elliptical subtraction removes `99.82%` of `D2` core flux (`0.512 -> 0.0009 uJy`), isolating a `99`-pixel arc at `r = 1.83"` from `D1` (`1.72"` from the `D1+D2` midpoint, elongation `2.02`, `24.6 deg` off tangential to the midpoint, calibrated VIS SNR `72.9`, PSF-matched `V-H = +0.067` unsubtracted / `-0.561` subtracted vs MER `+0.684`). Implied Einstein kinematics (`sigma_v = 333 to 380 km/s`, `406 km/s` at `z_med`) fit a binary elliptical group halo, while fair multi-start `1-Disk` (`R2 = 0.77, chi2r = 1.47`) matches `2-SIE` (`R2 = 0.76, chi2r = 1.53, dBIC1 = -168`, `f2 = 1.40` pinned) with no counter-image. An unrelated `eRASS1` source sits `57.5"` away.
2. **W2_B1_0031 (`62.61539, -48.74981`, EDF-S, Grade C):** Faint red host (`VIS = 23.87, H = 21.98, q = 0.80, n = 0.6`, CatWISE `W1-W2 = +1.263`, `z_m1 = 1.95`, `z_med = 2.04`, low-reliability NISP `z = 1.1258, rel = 0.035`) `255.1"` from Q1 with two detached northern blue knots at `r = 2.00"` and `1.97"` (`0.495 mag` chromatic tilt across 8 bands; `K2 z90 = [0.22, 3.22]`). PSF-matched photometry (`V-H = -0.005, +0.306` unsubtracted vs MER `+0.613, +0.719` and subtracted `-2.26, -1.21`) resolves the red-host `0.50"` H-PSF blending offset; inner `0.8" to 0.95"` residuals turn negative in subtracted NIR. `2-Disks` (`R2 = 0.78`) strongly beats `SIE` (`R2 = 0.39, dBIC2 = -3,131`), and `tE = 1.72"` creates severe `564 to 707 km/s` (`374 km/s` at `z = 1.13`) single-galaxy mass tension.
3. **W2_B2_0800 (`274.40790, +65.76240`, EDF-N, Grade C):** Isolated `z_d = 1.05 [1.05, 1.18]` elliptical (`H = 21.23, q = 0.63, n = 3.4`) `242.4"` from Q1 with a single curved blue arc at `1.88"` (`z_m1 = 3.15 [75%]`, `m2 = 0.25 [14%]`, `z90 = [0.21, 3.27]`, `sigma_v = 372 km/s`). Masking an unrelated galaxy `~3"` west (`185 px`) yields an unpinned fit (`tE = 1.34", q_mass = 0.34`, `SIE R2 = 0.86` vs `1-Disk 0.86`, `dBIC1 = -83`) with no counter-image.
4. **W2_B1_0040 (`65.30172, -46.09042`, EDF-S, Grade C cluster-core):** Uncataloged `z_NISP = 1.0527 (rel = 0.46)` cluster core `471.0"` from Q1 (`0` Wen+Han 2024 or eRASS1 hits `< 90"`, absent from `arXiv:2503.15330`). `2-Disks` (`R2 = 0.78`) beats `SIE` (`R2 = 0.66, dBIC2 = -2,048`), and bright `r ~ 2.1"` neighbors have `z_med = 0.29` and `0.41`.

## Controls, Look-Elsewhere Statistics, and Rejections

On the calibrated 48-control suite, requiring `dBIC_SIE_vs_2disks > +200`, `R2_SIE > 0.50`, and zero pinned parameters achieves `5/10` recall on known Euclid Q1 Grade-A lenses and `0/38` false positives (`one-sided 95% Clopper-Pearson <= 7.58%`, `two-sided <= 9.25%`; the unpinned guard catches binary-star control #2 and faint EDF-N control #4). Because `dr1.mer_catalogue_deep_survey` contains `2,523,928` non-Gaia red deflectors, single-target chance rates of `2e-5` still predict `~50.5` tangential chance alignments across the full survey. `29` of `33` audited finalists were rejected, including foreground projection `W2_B1_0019` (`z_med = 0.20`, `88.4%` PDF at `0.14 to 0.23`), five NISP detector-gap artifacts (`873 to 2,627` exact-zero pixels), six faint-quasar false positives, and `W2_B2_0671` (arc `z_med = 0.36`). SIMBAD mirrors were `UNAVAILABLE`, four of eight parsed 2025 to 2026 Euclid arXiv papers yielded zero HTML coordinates, and all four retained systems require 4 to 8 m or JWST spectroscopy.

## Reproducibility and Open Archive

- **Code, 48-control tables, 29-object demotion ledger, and offline verifier (`21/21` checks, `0` errors):** https://github.com/krn17/euclid-dr1-deep-survey-faint-lenses
- **Permanent Zenodo Archive (ORCID `0009-0001-9422-5934`):** https://doi.org/10.5281/zenodo.25537232
