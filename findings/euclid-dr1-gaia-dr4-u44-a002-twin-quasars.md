---
id: euclid-dr1-gaia-dr4-u44-a002-twin-quasars
name: "J032625-381441 + 3 Uncataloged Euclid DR1 x Gaia DR4 Twin Quasars"
batch_count: 4
short_description: "Four uncataloged Euclid DR1 x Gaia DR4 twin quasars (0.36\" to 3.04\") plus first space deflector of [HLC2023] 01115672"
claim: "Cross-matching all 10,990 unique Euclid DR1-Foundation VIS tiles (137,560 stationary Gaia DR4 quasars) while accounting for Gaia DR4 grav_lens_component 0.15\" over-fragmentation and missed bright quasar lenses yields four uncataloged, spectroscopy-pending twin-quasar candidates: J032625-381441 (0.738\", both cores independently stationary and variable after removing six G~19.89 scan-angle blend spikes, inside a smooth red halo rising VIS +2.4% to H +13.5%), WISEA J051049.44-434655.0 (0.356\" twin core, dchi2=5,769, 7.3x worst PSF), J030505-455239 (3.039\" variable CatWISE AGN pair), and J125546+693635 (2.660\" variable QSO pair, H_lim=24.29), plus the first Euclid 0.1\"/px space-resolved red elliptical deflector of ground-flagged candidate [HLC2023] 01115672 (38x binary-star null, >20 sigma vs third star, missed by ECLIPSE)."
claim_type: new discovery
kind: double-quasar
uat:
  - Double quasars
  - Strong gravitational lensing
  - Quasars
  - Active galactic nuclei
moving: false
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
viewer: data-plot
images:
  cutouts:
    - src: findings/assets/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/u44_a002_euclid_vis_zoom.webp
      label: "J032625-381441 | Euclid VIS 2.7\" (N-up E-left) | 0.738\" twin variable QSOs + smooth red NIR halo"
    - src: findings/assets/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/w6_08_euclid_vis_zoom.webp
      label: "WISEA J051049.44-434655.0 | Euclid VIS 2.5\" (N-up E-left) | 0.356\" twin core (PA 112.4 deg, dchi2=5,769)"
    - src: findings/assets/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/u44_p013_euclid_rgb.webp
      label: "[HLC2023] 01115672 | Euclid RGB 5.7\" | First space-resolved red elliptical deflector (missed by ECLIPSE)"
    - src: findings/assets/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/u44_p013_nirh_deflector_resid.webp
      label: "[HLC2023] 01115672 | 41x41 NISP-H 2-PSF residual | Isolated deflector G (SNR +76.4, 38x star null)"
  fov_arcsec: 2.7
  scale_label: '2.7" (0.1"/px Euclid DR1, N up, E left)'
  figure: findings/assets/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/euclid_gaia_lens_survey_summary.webp
  figure_caption: "Euclid DR1 x Gaia DR4 all-footprint summary: [HLC2023] 01115672 4-band deflector decomposition and 9-band SED, J032625-381441 VIS zoom and de-blended Gaia DR4 light curves, J031202-543239 2-Sersic fit, DESJ0526-3933 Gaia DR4 time-delay recovery, and binary-star null comparison."
coords:
  ra_deg: 51.605064
  dec_deg: -38.244654
  epoch_mjd: null
identifiers:
  - "J032625-381441"
  - "Gaia DR4 4853591427080710144"
  - "Gaia DR4 4853591431375404544"
  - "WISEA J051049.44-434655.0"
  - "Gaia DR4 4812259719840619904"
  - "J030505-455239"
  - "J125546+693635"
  - "[HLC2023] 01115672"
summary_rows:
  - label: J032625-381441 (0.74" new)
    value: "Both var, halo V+2.4% to H+13.5%"
    dim: "Zero QSO/lens art; de-blended A(n=57 chi2r=9.7) & B(n=31 chi2r=17.1); smooth red halo (4 quads)"
  - label: WISEA J051049 (0.36" new)
    value: "0.356\", PA 112.4 deg, dchi2 5,769"
    dim: "Zero QSO/lens art; 7.3x worst of 10 VIS PSF stars; W1-W2=+0.92; AO/spec needed (star E=13.2)"
  - label: J030505 & J125546 (new pairs)
    value: "3.04\" & 2.66\" variable QSO pairs"
    dim: "Zero QSO/lens art; J030505 both CatWISE AGN (+1.25/+0.95); J125546 5s H_lim=24.29"
  - label: "[HLC2023] 01115672 (1st space G)"
    value: "2.713\", netH +0.072 (38x star null)"
    dim: "Prior ground cand (He+2023, no z/spec), missed by ECLIPSE (418\"); >20s vs 3-PSF; (V-H)_G=+2.55"
  - label: Catalog completeness check
    value: "5 known lenses missed by ECLIPSE"
    dim: "Incl. DESJ0526-3933 (Gaia DR4 delay p=0.011) & SDSS J0907+6224; 0/1,920 Skydex overlaps"
viewer_data:
  plot:
    mode: scatter
    title: "J032625-381441 Diffuse Red Halo vs [HLC2023] 01115672 4-Band Deflector Fraction"
    x_label: "Euclid Effective Wavelength (microns)"
    y_label: "Extended Diffuse / Deflector Flux Fraction (%)"
    series:
      - label: "J032625-381441 companion-masked 41x41 halo (0.7\" to 2.0\", 4 quads)"
        color: "#38BDF8"
        style: line
        points:
          - [0.71, 2.4]
          - [1.08, 8.5]
          - [1.37, 12.8]
          - [1.77, 13.5]
      - label: "[HLC2023] 01115672 red elliptical deflector fraction"
        color: "#F59E0B"
        style: line
        points:
          - [0.71, 3.1]
          - [1.08, 8.9]
          - [1.37, 15.3]
          - [1.77, 20.3]
      - label: "Unsaturated 41x41 binary-star null ceiling (NISP-H)"
        color: "#EF4444"
        style: markers
        points:
          - [1.77, 0.19]
reproduce:
  command: python3 findings/code/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/verify_euclid_gaia_lenses.py
  files:
    - path: findings/code/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/verify_euclid_gaia_lenses.py
      label: Standalone verifier (tile accounting, Dec 2026 arXiv & Eq.1 base-ID exclusion, DES colors, SIE cosmology, optional --live Gaia DR4 check)
    - path: findings/code/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/candidates_and_controls.csv
      label: Catalog of 4 uncataloged twin quasars, first Euclid space deflector of [HLC2023] 01115672, missed-lens benchmarks, demotions, and binary-star null
    - path: findings/code/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/results_summary.json
      label: Wide 41x41 PSF fits, J032625-381441 companion-masked 4-band halo & de-blended LC stats, J031202-543239 2-Sersic fit, and footprint counts
    - path: findings/code/euclid-dr1-gaia-dr4-u44-a002-twin-quasars/dec2026_arxiv_exclusion_clean.json
      label: Structured HTML-table exclusion wall (26 Table-4 lenses from arXiv:2611.39459; 82 coord rows and 108 Eq.1 decoded base Gaia IDs from arXiv:2612.05683)
  repo: "https://github.com/krn17/euclid-dr1-gaia-dr4-lens-inversion"
  data_inputs: "Public ESA Euclid DR1-Foundation (VIS, NIR_Y, NIR_J, NIR_H via NASA-IRSA S3), ESA Gaia DR4 TAP & DataLink EPOCH_PHOTOMETRY, DES DR2 (VizieR II/371), CatWISE2020 (II/365), AllWISE, ECLIPSE DR1 (Zenodo 19654904), arXiv:2611.39459v1, arXiv:2612.05683v1, and Zenodo archive https://doi.org/10.5281/zenodo.25486820."
credit:
  observed_by: "ESA Euclid Consortium (DR1-Foundation), ESA Gaia (DR4), Dark Energy Survey (DES DR2), NASA WISE/NEOWISE (AllWISE & CatWISE2020)"
  measured_by: "Karan Singh (@krn17, X: @kagniea)"
  found_by: "Karan Singh (@krn17, X: @kagniea), assisted by Gemini (Helium and Neon)"
data:
  survey: "Euclid DR1-Foundation, Gaia DR4, DES DR2, CatWISE2020/AllWISE"
  release: "Public Dec 2026 releases (Euclid DR1 Nov 12, 2026; Gaia DR4 Dec 2, 2026)"
  usage_rules: "Public ESA/NASA/NOIRLab archival releases; CC-BY-4.0 derived tables & MIT verification code (Zenodo DOI 10.5281/zenodo.25486820)."
known_check:
  date: "2026-12-21"
  sources:
    - "Live NED cone search across all 10 candidates"
    - "ECLIPSE Euclid DR1 lens catalog (26,662 systems)"
    - "arXiv:2611.39459v1 (Euclid DR1-Foundation I, 26 Table-4 lensed quasars)"
    - "arXiv:2612.05683v1 (ESA Gaia DR4 GravLens, 82 coord rows / 108 decoded Eq.1 base Gaia IDs)"
    - "ESA Gaia FPR lens_candidates & Gaia DR4 grav_lens_component"
    - "SIMBAD, VizieR (Milliquas v8, Lemon+23, Dawes+23, Storfer+24)"
    - "Skydex live archive (1,920 findings, 60-arcsec cone check)"
  result: "Zero QSO or lens prior art for all four new discoveries (J032625-381441, WISEA J051049.44-434655.0, J030505-455239, J125546+693635): live NED lists only uncategorized GALEXASC/WISEA points; 0/1,920 Skydex overlaps; >145\" from ECLIPSE; >15,000\" from arXiv:2611.39459 and arXiv:2612.05683 with zero decoded Eq.1 base Gaia ID match; absent from Gaia FPR. Space-deflector highlight [HLC2023] 01115672 is explicitly credited to He et al. (2023, A&A 672, A123; no z/spec; missed by ECLIPSE at 418\"); benchmark DR4Gaia044652 hits arXiv:2612.05683 on both coords (1.8\") and decoded base ID; J031202-543239, J030532-522433, and J021310-484708 are credited to Gaia FPR."
reported_to: "Zenodo (10.5281/zenodo.25486820)"
---

## Plain-language summary
Searching all `10,990` unique VIS tiles of ESA's new Euclid DR1-Foundation space-telescope release against Gaia DR4 turns up four previously uncataloged twin-quasar candidates, led by `J032625-381441`, a `0.74"` pair of independently variable quasars sitting inside a diffuse red infrared halo. The same search also provides the first `0.1"/px` space-telescope resolution of the isolated red elliptical lensing galaxy inside ground-flagged candidate `[HLC2023] 01115672`, which was missed by Euclid's `26,662`-lens ECLIPSE catalog.

## Introduction
Automated Euclid DR1 CNN lens catalogs (ECLIPSE, `26,662` lenses) and the initial Euclid DR1 lensed-quasar release (`arXiv:2611.39459`, `26` systems) still miss bright multiply-imaged quasars, while ESA Gaia DR4's `grav_lens_component` table frequently splits single companions into overlapping `~0.15"` sub-components. Addressing both issues across all `10,990` unique Euclid DR1 VIS tiles (`137,560` stationary Gaia DR4 quasars) recovers five known HST or Gaia lensed quasars missed by ECLIPSE and surfaces four uncataloged twin-quasar candidates alongside space-resolved deflector models.

## Methods
We mapped all `10,990` unique Euclid DR1 VIS tiles (`6,169` tiles in an initial sweep plus `4,821` remaining tiles across 8 sky boxes), merged Gaia DR4 `grav_lens_component` entries with a `0.35"` single-linkage threshold while vetoing foreground proper-motion stars (removing `777` entries and leaving `1` genuine triple and `236` clean high-Hesiod doubles), and scored `527` unsaturated `0.1"/px` Euclid VIS and NISP-H cutouts alongside known lenses (`DESJ0501`, `DR4Gaia044652`, `SDSS J0907+6224`, `DESJ0526-3933`) and Milky Way binary-star null controls. Top candidates were modeled in all 4 Euclid bands (`2-PSF` vs `3-PSF` vs `2-PSF + Sersic`) using clean same-tile PSF stars, cross-matched against DES DR2, CatWISE2020, and live NED, tested with 2,000-trial damped random walk (DRW) light-curve Monte Carlo simulations on raw 5.3-yr Gaia DR4 `EPOCH_PHOTOMETRY`, and checked against structured HTML tables extracted from `arXiv:2611.39459` (`26` lenses) and `arXiv:2612.05683` (`82` coordinate rows and `108` Eq.-1 decoded base Gaia IDs, `lens_source_id = source_id & ~127`).

## Results
| Target | R.A., Decl. (J2000) | Sep / PA (E of N) | Euclid 4-Band Measurements | Gaia DR4, DES DR2, and Prior Art |
|---|---|---|---|---|
| **J032625-381441** (new) | `51.60506, -38.24465` | `0.738"`, `8.2 deg` | Twin cores beat `1-Sersic` (`dchi2 = +21,828`), matched `(V-H) = [+0.41, +0.58]`; companion-masked `41x41` PSF shows a smooth red halo (`0.7" to 2.0"`) rising `VIS +2.4% -> Y +8.5% -> J +12.8% -> H +13.5%` (`+8.08 uJy`, all 4 quads) | Both zero-PM (`1.07, 1.72 sigma`) and variable after removing 6 `G ~ 19.89` scan-angle blend spikes (`A: n=57 chi2_r=9.73`; `B: n=31 chi2_r=17.10`); **zero QSO/lens prior art** (NED `GALEXASC` only) |
| **WISEA J051049.44-434655.0** (new) | `77.70602, -43.78192` | `0.356"`, `112.4 deg` | VIS twin cores beat `1-PSF` (`dchi2 = 5,769`, `7.3x` worst of 10 PSF stars); 4-band PA locked at `108.9 to 113.0 deg` | Blended `G = 19.89` variable (`chi2_r = 15.22`), `W1-W2 = +0.919`; **zero QSO/lens prior art** (NED `WISEA` only) |
| **J030505-455239** (new) | `46.27189, -45.87756` | `3.039"`, `44.5 deg` | Off-axis host residual on A (`d_AG = 0.30" to 0.34"`), distinct Gaia colors (`bp_rp = 1.04 vs 0.08`) | Both zero-PM variable (`n=86 chi2_r=5.90`; `n=39 chi2_r=16.22`), both CatWISE AGN (`+1.251, +0.946`), uncorrelated LCs (`p = 0.14 to 0.47`); **zero QSO/lens prior art** |
| **J125546+693635** (new) | `193.94566, +69.60965` | `2.660"`, `169.1 deg` | No bright central deflector down to `5 sigma H_lim = 24.29` | Both zero-PM variable (`chi2_r = 100.6, 12.0`), `W1-W2 = +0.862`, uncorrelated LCs; **zero QSO/lens prior art** |
| **[HLC2023] 01115672** (1st space G) | `59.31754, -56.66248` | `2.713"`, `49.2 deg` | Isolated red elliptical `G` (`d_AG = 1.70"`, `d_BG = 1.05"`, `angle AGB = 160.8 deg`): `41x41` `netH = +0.0716` (`38x` star null `+0.0019`), radial `G/PSF` `+49 to +67 sigma`, beats `3-PSF+c0` (`>20 sigma` H, `>12 sigma` VIS); `(V-H)_G = +2.55 to +2.76`; SIE `sigma_v = 272 [247 to 319] km/s` | Both zero-PM (`1.60, 0.37 sigma`), A variable (`chi2_r = 14.13`), DES 5-band colors match `0.014 to 0.078 mag` + `z-Y` dip, `CatWISE +1.022`; prior ground cand (He+2023, no z/spec), **missed by ECLIPSE (`418"`)** |

In calibration benchmarks, our DRW light-curve analysis independently recovered `DESJ0526-3933`'s Gaia DR4 time delay (`r_det = +0.941`, `p_DRW = 0.011`), and our `z_d = 0.8` SIE prediction for `DR4Gaia044652` (`604 to 619 d`) agrees with `arXiv:2612.05683`'s measured `599 +/- 17 d`.

## Discussion
All unconfirmed candidates remain **spectroscopy-pending**. On `J032625-381441`, removing six `G ~ 19.89` Gaia AF-window scan-angle blending spikes (matching `20.53 (+) 20.78 = 19.89 mag`) leaves both cores cleanly variable while making any time-delay lag inconclusive (`p_DRW = 0.13 to 0.26`), and Gaia DSC assigns `pqso = 5.4e-5` to B because of `22%` multi-peak close-pair blending. AO IFU spectroscopy is needed to separate a compact `theta_E = 0.37"` strong lens from a `~6 kpc` dual AGN (and on `0.356"` `WISEA J051049.44-434655.0`, to rule out a chance Galactic star with expected background `E = 13.2`). Supporting candidates `J031202-543239` (prior Gaia FPR/DR4; diffuse `Host A` plus compact red `G`, with B carrying `pqso = 0.018` and `pm_sig = 2.73 to 3.20 sigma`) and `J021310-484708` (prior Gaia FPR) are archived on Zenodo (`https://doi.org/10.5281/zenodo.25486820`) alongside demoted merger `J030532-522433` (`DES S/Gi = 0.017, 0.024`) and excluded crowded field `J035501-493701` (`chi2_r = 1.57`, no NISP-H). Decisive confirmation requires AO IFU spectroscopy on `J032625-381441` (`Dec = -38.2 deg`) and a single 15-minute 4 to 8 m long-slit optical spectrum along `PA = 49.2 deg` covering A, G, and B together on `[HLC2023] 01115672` (`Dec = -56.7 deg`).
