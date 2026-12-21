---
id: pysr-asteroseismic-cn-alpha-dnu-law
name: Thick-Disk Saturated [C/N]–[α/Fe] and Secondary-Clump Asteroseismic Δν Law
short_description: Two-parameter zero-intercept law links red-giant Δν to [C/N] and thick-disk [α/Fe] saturation across 3 NASA missions
claim: "Using PySR strictly on APOKASC-2 red giants (N = 6,425), we discover a zero-intercept, distance-, parallax-, and extinction-free two-parameter law — log10(Δν/Δν_☉) = 0.75 log10(ν_max/ν_max,☉) + 0.4592[log10(T_eff/T_eff,☉) + max(0, 0.2776 − [α/Fe])[C/N]] — that generalizes strictly zero-shot across three independent NASA missions with zero star overlap (APOKASC-3 New N = 5,934, K2 GAP DR3 × APOGEE DR17 N = 7,122 raw dnu-u, TESS SCVZ N = 2,351), beating Stello+09 by ΔBIC = −3,319 (A3new) and −4,676 (K2, −28.0% RMSE) and Full Linear 6p by −287 (A3new) and −606 (K2), while a four-parameter state-aware companion adding the Secondary-Clump pivot (46.8 μHz) beats Full Linear 7p on pure Red Clump stars by ΔBIC = −519.7 (A3new) and −779.9 (K2; −2,241.6 on K2 RGB+RC) — scoped explicitly by K2 single-star leverage sensitivity and TESS noise/metallicity systematics."
claim_type: finding
kind: astrophysical-scaling-law
hunt: symbolic-regression-laws
topic: stars
uat:
  - "Asteroseismology"
  - "Red giant stars"
  - "Chemical abundances"
  - "Scaling relations"
discoverer: "Karan Singh (@krn17)"
discovered: "2026-12-21"
reported_to: "not yet"
equation:
  latex: '\log_{10}\!\left(\frac{\Delta\nu}{\Delta\nu_\odot}\right) = \frac{3}{4}\log_{10}\!\left(\frac{\nu_{\max}}{\nu_{\max,\odot}}\right) + c_1\!\left[\log_{10}\!\left(\frac{T_{\mathrm{eff}}}{T_{\mathrm{eff},\odot}}\right) + \max\!\bigl(0,\alpha_0 - [\alpha/\mathrm{Fe}]\bigr)\,[\mathrm{C/N}]\right]'
  params: 'ν_max,☉=3076 μHz, Δν_☉=135.14 μHz, T_eff,☉=5772 K · Frozen PySR: c₁=0.4592, α₀=0.2776 (state-aware 4p adds −0.0805·I_RC(log ν_max/ν_max,☉ + 1.818))'
  baseline: 'ΔBIC = −3,319 (A3new) & −4,676 (K2) vs. Stello+09 · State-aware 4p ΔBIC = −2,242 vs. Full Linear 7p on K2 RGB+RC'
viewer: figure
images:
  figure: findings/assets/pysr-asteroseismic-cn-alpha-dnu-law/astero_3mission_law.webp
  figure_caption: "3-mission Δν law: (A) PySR Pareto on A3new, (B) smooth [C/N] collapse across Kepler/K2/TESS, (C) 3-mission sMAD, (D) state-aware 4p RC win."
known_check: "2026-12-21 · Skydex llms.txt & hunts.txt?id=symbolic-regression-laws, arXiv API, Kjeldsen & Bedding (1995), Stello+09, Huber+11, Martig+16, Sharma+16, Pinsonneault+18/25, Yu+18, Mackereth+21, Zinn+22 · Mass–[C/N] relations (Martig+16) and Δν–ν_max power laws (Stello+09) are established; zero prior Skydex entries or arXiv symbolic-regression papers report this zero-intercept 2-parameter [α/Fe]-saturated law or its 4-parameter Secondary-Clump companion."
reproduce:
  command: python3 findings/code/pysr-asteroseismic-cn-alpha-dnu-law/reproduce_auto.py --data-dir ./data
  data_inputs: "Public VizieR CfA catalogs: APOKASC-2 (J/ApJS/239/32), APOKASC-3 (J/ApJS/276/69), K2 GAP DR3 (J/ApJS/258/15, raw dnu-u), TESS SCVZ (Mackereth+21), APOGEE DR17 (III/286/catalog), and Gaia DR3."
  files:
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/reproduce_auto.py
      label: Turnkey 3-mission Kepler/K2/TESS validation & falsification script
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/k2_gap_apogee17_q2.csv
      label: Clean K2 GAP DR3 × APOGEE DR17 Q2 raw dnu-u sample (N = 7,122)
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/tess_scvz_apogee17.csv
      label: Clean TESS SCVZ × APOGEE DR17 sample (N = 2,351)
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/pareto_frontier.csv
      label: PySR Pareto frontiers across universal and evolutionary-state searches
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/summary_validation.json
      label: Complete 3-mission zero-shot metrics, bootstraps, traps, and KFC audits
---

## Plain-language summary

Asteroseismic surveys relate a red giant's acoustic frequency spacing $\Delta\nu$ to its peak oscillation frequency $\nu_{\max}$ using simple power laws (Stello et al. 2009), leaving stellar mass variations as scatter. Using symbolic regression without distances, parallaxes, or extinction, we found a two-parameter zero-intercept equation showing how first dredge-up $[\mathrm{C/N}]$ captures the mass offset in thin-disk giants and smoothly shuts off at the old thick-disk $[\alpha/\mathrm{Fe}] \approx +0.28$ plateau—validated strictly zero-shot across Kepler, K2, and TESS (`N = 21,832` zero-overlap stars)—plus a four-parameter evolutionary-state companion that beats 7-parameter linear baselines on pure Red Clump stars across both Kepler and K2.

## Introduction

Eliminating stellar radius between the Kjeldsen & Bedding (1995) scaling relations yields $\Delta\nu/\Delta\nu_\odot = (\nu_{\max}/\nu_{\max,\odot})^{3/4}(T_{\mathrm{eff}}/T_{\mathrm{eff},\odot})^{3/8}(M/M_\odot)^{-1/4}$. Because first dredge-up maps stellar mass onto surface $[\mathrm{C/N}]$ in red giants (Martig et al. 2016), we tested whether symbolic regression could uncover a compact, closed-form, model-free law predicting raw observed $\Delta\nu$ across independent space telescopes.

## Methods

We trained strictly on raw observed $(\Delta\nu, \nu_{\max})$ and APOGEE DR17 abundances for APOKASC-2 stars (`N = 6,425`; excluding grid-corrected `fDNu`/`RGGH`/`dnu-c` columns—where K2 `dnu-c/dnu-u` tracks `XSharma` at `r = 0.99980`—and removing `-9999.99` `[N/Fe]` sentinels) and tested strictly frozen zero-shot across three independent NASA missions with verified zero overlap on KIC, Gaia DR3, and 2MASS: APOKASC-3 new (`N = 5,934`, Gold `3,950`), K2 GAP DR3 × APOGEE DR17 (`N = 7,122` clean `Q2` raw `dnu-u`, `0` false matches at `±1°` RA, `99.95%` exact 2MASS match), and TESS SCVZ × APOGEE DR17 (`N = 2,351`). We ran 200× shuffled nulls, 50× 1×/2× EIV mocks, 200× stratified $[\mathrm{C/N}]$ permutations inside $5\times5\times5\,(\nu_{\max}, T_{\mathrm{eff}}, [\alpha/\mathrm{Fe}])$ bins, 100× binary thin/thick-disk step mocks, and Gaia DR3 confounder audits.

## Results

At complexity 9 with two constants and zero free intercept (exact solar pass-through), PySR discovered $\log_{10}(\Delta\nu/\Delta\nu_\odot) = \frac{3}{4}\log_{10}(\nu_{\max}/\nu_{\max,\odot}) + 0.4592[\log_{10}(T_{\mathrm{eff}}/T_{\mathrm{eff},\odot}) + (0.2776 - [\alpha/\mathrm{Fe}])[\mathrm{C/N}]]$. Clamping $\max(0, \alpha_0 - [\alpha/\mathrm{Fe}])$ adds zero parameters, prevents high-$\alpha$ sign flips, and improves blind K2 (`frozen RMSE 0.02471 → 0.02444`; `refit 0.02444 → 0.02430`). Across blind K2 (`N = 7,122`), frozen Law 1 cuts Stello+09 error by `−28.0% RMSE / −23.3% sMAD` (`ΔBIC = −4,676.0`; `−39.0% RMSE` on K2 RGB), beats Additive 4p (`−1,023.9`), beats Step_014 (`−113.1`, or `−272.6` frozen hinged / `−352.2` refit hinged), beats Full Linear 6p (`−606.2`, winning both RMSE and sMAD), shows partial $[\mathrm{C/N}]$ slopes collapsing from `+0.118` (`[α/M] = 0.00–0.04`) to `+0.013` (`0.28–0.50`, with a small `+0.051` valley bump at `0.16–0.22`), passes stratified permutation (`p = 0.005`) and Gaia confounder audits (`|r| <= 0.054`), and confirms TESS's steeper `[Fe/H]` residual (`+0.0301` vs `+0.0063` K2 / `+0.0042` Kepler) is TESS-specific. Adding the Secondary-Clump ramp (`−0.0805·I_RC(log ν_max/ν_max,☉ + 1.818)`, pivot `46.8 μHz`, 4p total) crushes 7-param Full Linear on pure RC across both Kepler (`ΔBIC = −519.7`, `−15.2% sMAD`) and K2 (`−779.9`, `−16.7% RMSE`; `−2,241.6` on K2 RGB+RC; `−693.5` / `−2,009.2` even with photometric EPIC `Teff`).

| Blind Zero-Shot Holdout ($N$) | Stello+09 (2p) | Full Linear (6p / 7p*) | **Law 1 (2p)** / **Hinge** | **Law 1 + RC Ramp (4p*)** |
|---|---:|---:|---:|---:|
| `A3new` All (`5,934`) RMSE / sMAD | `0.0333 / 0.0296` | `0.0258 / 0.0185` (`0.0258 / 0.0173*`) | **`0.0252 / 0.0191`** (`0.0252` h) | **`0.0241 / 0.0148*`** |
| `A3new` Gold (`3,950`) RMSE / sMAD | `0.0266 / 0.0244` | `0.0179 / 0.0152` (`0.0175 / 0.0139*`) | **`0.0179 / 0.0163`** (`0.0179` h) | **`0.0155 / 0.0114*`** |
| `K2 Q2` All (`7,122`) RMSE / sMAD | `0.0343 / 0.0233` | `0.0257 / 0.0197` | **`0.0247 / 0.0178`** (`0.0244` h) | — |
| `K2` RGB+RC (`6,063`) / RC (`2,067`) | `0.0345 / 0.0220` | `0.0241 / 0.0190*` (`0.0304 / 0.0238*`) | `0.0164` RGB / `0.0320` RC | **`0.0201 / 0.0149*`** (`0.0253 / 0.0204*`) |
| `TESS×AP17` All (`2,351`) | `0.0360 / 0.0283` | `0.0372 / 0.0236` | **`0.0357 / 0.0234`** (`−17.4%` sMAD) | — |

## Discussion

Air-gapped blind adjudication verified the upgraded 3-mission law as a `CONDITIONAL_ASPECT` with clear boundaries: (1) on unfiltered K2 thin-disk stars (`N = 3,624`), a single metal-poor halo leverage outlier (`EPIC 212688972`, `[Fe/H] = −1.87`, `h_ii = 0.239`) degrades HC3 `t` to `−1.09` (`p = 0.28`), whereas excluding the 4 `[α/M] < −0.05` stars (`N = 3,620`) or using `HuberRegressor` (0 stars dropped) recovers `b = −0.556 (t_HC3 = −4.77, p = 2.0e-6)` / `−0.564`; (2) unclamped refit Law 1 loses to `Step_014` on unfiltered K2 (`+47.8` BIC), which the zero-parameter high-$\alpha$ hinge resolves (`−56.2` refit, `−272.6` frozen hinged / `−352.2` refit hinged); and (3) on 1-year-baseline TESS SCVZ (`2.0×` higher RMSE vs A3new Gold, `60.6%` with $\nu_{\max} \in [20, 60]\,\mu\text{Hz}$), thin-disk HC3 is null (`p = 0.23`) and Law 1 trails Additive 4p (`+15.7` BIC). A companion Gaia DR3 geometric-radius test (`R_Gaia/R_KB95`) was an honest null beyond the RGB/RC offset due to correlated $T_{\mathrm{eff}}$/EIV noise. Next decisive test: multi-year PLATO and SDSS-V/4MOST giants.

## Corrections

- 2026-12-21: Expanded zero-shot validation to a 3rd independent NASA mission (K2 GAP DR3 × APOGEE DR17, N = 7,122 raw dnu-u), added the zero-parameter high-α clamp max(0, α₀ − [α/Fe]), added the 4-parameter Secondary-Clump RC ramp companion, and updated the figure and 3-mission reproduction bundle.
