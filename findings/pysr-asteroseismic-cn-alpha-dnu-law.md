---
id: pysr-asteroseismic-cn-alpha-dnu-law
name: Thick-Disk Saturated [C/N]-[α/Fe] Asteroseismic Δν Scaling Law for Red Giants
short_description: Two-parameter zero-intercept law links red-giant Δν to [C/N] and its thick-disk [α/Fe] saturation
claim: "Using PySR strictly on APOKASC-2 red giants (N = 6,425), we find a zero-intercept, distance-, parallax-, and extinction-free two-parameter law, log10(Δν/Δν_☉) = 0.75 log10(ν_max/ν_max,☉) + 0.4592[log10(T_eff/T_eff,☉) + (0.2776 - [α/Fe])[C/N]], showing that first dredge-up [C/N] mass sensitivity drops smoothly toward the thick-disk plateau [α/Fe] ≈ +0.28. It beats Stello+09 (ΔBIC = -3,318.8, -24.4% RMSE), Additive 4p (-448.5), binary thin/thick step (-182.6), and Full Linear 6p (-287.1) on zero-overlap blind APOKASC-3 (N = 5,934) and cuts TESS SCVZ sMAD by 17.4%, scoped to thin-disk and RGB regimes where smooth modulation is strong (p = 3.4e-20), while noting state-dependent RC coefficients and TESS [Fe/H] residuals."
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
  latex: '\log_{10}\!\left(\frac{\Delta\nu}{\Delta\nu_\odot}\right) = \frac{3}{4}\log_{10}\!\left(\frac{\nu_{\max}}{\nu_{\max,\odot}}\right) + c_1\!\left[\log_{10}\!\left(\frac{T_{\mathrm{eff}}}{T_{\mathrm{eff},\odot}}\right) + \bigl(\alpha_0 - [\alpha/\mathrm{Fe}]\bigr)\,[\mathrm{C/N}]\right]'
  params: 'ν_max,☉=3076 μHz, Δν_☉=135.14 μHz, T_eff,☉=5772 K · PySR frozen: c₁ = 0.4592, α₀ = 0.2776 (zero intercept, no ev_state)'
  baseline: 'ΔBIC = -3,318.8 vs. Stello+09 · -448.5 vs. Additive 4p · -182.6 vs. Disk Step (blind APOKASC-3 N = 5,934)'
viewer: figure
images:
  figure: findings/assets/pysr-asteroseismic-cn-alpha-dnu-law/astero_cn_alpha_law.webp
  figure_caption: "Thick-disk [C/N]-[α/Fe] Δν law: (A) PySR Pareto on blind APOKASC-3, (B) smooth thin-disk slope collapse at [α/Fe]≈0.28, (C) Kepler/TESS sMAD, (D) null controls & RC boundary."
known_check: "2026-12-21 · Skydex llms.txt & hunts.txt?id=symbolic-regression-laws, arXiv API, Kjeldsen & Bedding (1995), Stello+09, Huber+11, Martig+16, Sharma+16, Pinsonneault+18/25, Yu+18, Mackereth+21 · Mass-[C/N] relations (Martig+16) and Δν-ν_max power laws (Stello+09) are well known; zero prior Skydex entries or arXiv symbolic-regression papers report this zero-intercept 2-parameter [α/Fe]-modulated Δν scaling law."
reproduce:
  command: python3 findings/code/pysr-asteroseismic-cn-alpha-dnu-law/reproduce_track3_asteroseismology.py
  data_inputs: "APOKASC-2 (Pinsonneault+18, VizieR J/ApJS/239/32), APOKASC-3 (Pinsonneault+25, J/ApJS/276/69), TESS SCVZ (Mackereth+21) × APOGEE DR17 (III/286/catalog) × Gaia DR3."
  files:
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/reproduce_track3_asteroseismology.py
      label: Full cross-mission validation, EIV mocks, shuffled null, and bootstrap suite
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/pareto_frontier.csv
      label: PySR Pareto frontiers across universal and evolutionary-state searches
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/summary_validation.json
      label: Complete blind metrics, CIs, traps caught, and confounder audits
    - path: findings/code/pysr-asteroseismic-cn-alpha-dnu-law/contrarian_claim1_astero.py
      label: Independent falsification suite (step mock, within-alpha slopes, stratified perm, TESS audit)
---

## Plain-language summary

Asteroseismic surveys estimate a red giant's density from its acoustic frequency spacing $\Delta\nu$ using a simple power law in peak frequency $\nu_{\max}$ (Stello et al. 2009), ignoring how stellar mass shifts the relation. Using symbolic regression without evolutionary-state labels, distances, or extinction, we found a two-parameter zero-intercept equation showing how first dredge-up carbon-to-nitrogen ratio $[\mathrm{C/N}]$ captures the mass offset in thin-disk giants and smoothly shuts off at the old thick-disk $[\alpha/\mathrm{Fe}] \approx +0.28$ plateau.

## Introduction

Eliminating stellar radius between the Kjeldsen & Bedding (1995) asteroseismic relations predicts $\Delta\nu/\Delta\nu_\odot = (\nu_{\max}/\nu_{\max,\odot})^{3/4}(T_{\mathrm{eff}}/T_{\mathrm{eff},\odot})^{3/8}(M/M_\odot)^{-1/4}$, whereas empirical $\Delta\nu$-$\nu_{\max}$ laws (Stello et al. 2009; Huber et al. 2011) absorb the unmeasured mass spread into scatter. Meanwhile, first dredge-up makes surface $[\mathrm{C/N}]$ a spectroscopic mass proxy (Martig et al. 2016), raising the question of whether a compact closed-form law couples $(\nu_{\max}, T_{\mathrm{eff}}, [\mathrm{C/N}], [\alpha/\mathrm{Fe}])$ directly to raw observed $\Delta\nu$.

## Methods

We trained strictly on raw observed $(\Delta\nu, \nu_{\max})$ and APOGEE DR17 abundances for APOKASC-2 KIC stars (`N = 6,425`, excluding grid-corrected `fDNu`/`RGGH`/`dnu-c` columns and removing 13 `-9999.99` `[N/Fe]` sentinels) and tested strictly frozen zero-shot on brand-new APOKASC-3 stars (`N = 5,934`, Gold `3,950`; verified zero KIC, 2MASS, or Gaia overlap) and independent TESS SCVZ x APOGEE DR17 giants (`N = 2,351`, `ν_max >= 18`: `1,853`). Serial PySR searched on $y_{\mathrm{res}} = \log_{10}(\Delta\nu/\Delta\nu_\odot) - \frac{3}{4}\log_{10}(\nu_{\max}/\nu_{\max,\odot})$ without evolutionary-state labels. We ran 200x shuffled nulls, 50x 1x/2x EIV mocks, a 40x stratified permutation of $[\mathrm{C/N}]$ within $5\times5\times5\,(\nu_{\max}, T_{\mathrm{eff}}, [\alpha/\mathrm{Fe}])$ bins, and a 30x binary thin/thick-disk step mock. Analysis and falsification scripts were developed with PySR alongside Gemini (Helium and Neon).

## Results

At complexity 9 with two constants and zero free intercept (exact solar pass-through), PySR discovered:

$$\log_{10}\!\left(\frac{\Delta\nu}{\Delta\nu_\odot}\right) = \frac{3}{4}\log_{10}\!\left(\frac{\nu_{\max}}{\nu_{\max,\odot}}\right) + 0.4592\!\left[\log_{10}\!\left(\frac{T_{\mathrm{eff}}}{T_{\mathrm{eff},\odot}}\right) + \bigl(0.2776 - [\alpha/\mathrm{Fe}]\bigr)\,[\mathrm{C/N}]\right]$$

The temperature exponent $0.459$ tracks homology's $3/8 = 0.375$, while $0.4592\times0.2776 = +0.128\,[\mathrm{C/N}]$ matches $-\frac{1}{4}\partial\log_{10}M/\partial[\mathrm{C/N}] \approx +0.149$. Directly testing the smooth interaction against step models shows that $(0.2776 - [\alpha/\mathrm{Fe}])$ beats binary thin/thick-disk step baselines on blind APOKASC-3 (`ΔBIC = -182.6` vs `Step_014`, `-199.4` vs optimal step; step-truth mocks favor the step 100%), beats unfactored 4- and 5-parameter variants with free intercepts on blind `A3new` (`RMSE = 0.02520` vs `0.02523/0.02524`), holds smoothly *inside* the thin disk (`[α/Fe] < 0.10`: `t = -8.01, p = 1.4e-15`; Gold `t = -9.27, p = 3.4e-20`), flattens in the thick disk (`p = 0.42`), is not an RGB/RC proxy (`r = -0.175`, significant inside pure RGB `t = -10.73` and RC `t = -11.62`), even improves the 6-parameter Full Linear hyperplane when added as a 7th term (`sMAD 0.01846` to `0.01712`, `ΔBIC = -150` vs Law 1), and passes stratified $[\mathrm{C/N}]$ permutation (`-29.4σ`) and 1x/2x EIV mocks (`R²_real = 0.560` vs `0.024` null).

| Blind Holdout ($N$) | Stello+09 Refit (2p) | Additive (4p) | Disk Step (3p) | Full Linear (6p) | **PySR Law 1 (2p)** |
|---|---:|---:|---:|---:|---:|
| `A3new` All (`5,934`) RMSE / sMAD | `0.0333 / 0.0296` | `0.0261 / 0.0207` | `0.0256 / 0.0196` | `0.0258 / 0.0185` | **`0.0252 / 0.0191`** |
| `A3new` Gold (`3,950`) RMSE / sMAD | `0.0266 / 0.0244` | `0.0188 / 0.0178` | `0.0183 / 0.0170` | `0.0179 / 0.0152` | **`0.0179 / 0.0163`** |
| `TESS×AP17` All (`2,351`) RMSE / sMAD | `0.0360 / 0.0283` | `0.0355 / 0.0230` | `0.0357 / 0.0235` | `0.0372 / 0.0236` | **`0.0357 / 0.0234`** |

## Discussion

Three explicit domain boundaries define where Law 1 holds and where it stops: (1) smooth within-bin $[\alpha/\mathrm{Fe}]\cdot[\mathrm{C/N}]$ modulation lives in the thin disk (`[α/Fe] < 0.10`), turning flat above `0.10` (with a mild sign flip in Gold intermediate-$\alpha$, `p = 0.035`), so Law 1 should not be extrapolated beyond $[\alpha/\mathrm{Fe}] > +0.35$; (2) state-specific parameters differ between RGB (`c₁=0.487, α₀=0.261`) and Red Clump (`c₁=0.287, α₀=0.534`), causing frozen Law 1 to beat `FullLinear_6p` strongly on RGB (`ΔBIC = -361.3`) while trailing `FullLinear_6p` on pure RC (`ΔBIC = +81.2`); and (3) on 1-year-baseline TESS SCVZ giants, where seismic residual scatter is `2.3x` larger (`0.0356` vs `0.0152 dex` on RGB `ν_max > 55`) and `61.1%` of stars sit in the RC bump `[22, 45] μHz`, Law 1 cuts `sMAD` by `17.4%` vs Stello+09 (`14.1%` for $\nu_{\max} \ge 18\,\mu\mathrm{Hz}$) and preserves the negative `[α/Fe]·[C/N]` sign (`-0.107` RGB, `-0.097` RC) but trails `Additive 4p` (`ΔBIC = +15.7`), shows flat within-thin-disk modulation (`p = 0.94`), and retains a residual $[\mathrm{Fe/H}]$ trend (`r = +0.202` vs `+0.046` in APOKASC-3). A companion Gaia DR3 geometric-radius test (`R_Gaia/R_KB95`) yielded an honest null beyond the known RGB/RC offset due to correlated $T_{\mathrm{eff}}$/EIV noise. Next decisive test: multi-year PLATO and SDSS-V/4MOST giants separating high-SNR RGB and RC stars across full $[\mathrm{Fe/H}]$ and $[\alpha/\mathrm{Fe}]$ grids.
