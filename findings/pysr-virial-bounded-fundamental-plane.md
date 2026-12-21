---
id: pysr-virial-bounded-fundamental-plane
name: Age-Gated Virial-Bounded Tilting Fundamental Plane Law for Early-Type Galaxies
short_description: Five-parameter Virial-bounded logistic tilt law cuts early-type galaxy color and age distance biases in half
claim: "Motivated by unbiased PySR discovery of a color-by-surface-brightness interaction in SDSS (N = 34,059), we formulate a five-parameter Virial-bounded logistic tilting Fundamental Plane (upper slope asymptote locked to b = -1 by the Virial Theorem) that beats the 1987 Linear FP by ΔBIC = -1,001.6, Linear Hyperplane by -876.7, and Quadratic FP by -425.9 on blind SDSS (N = 17,030), pins unconstrained κ_max = 0.998 [0.966, 1.016], survives error-deconvolved 3D-orthogonal and inverse-σ fits (b: -0.686 to -0.874), cuts color and age distance bias ~2x, and replicates across all three independent 6dFGSv NIR bands (J/H/K) when driven by spectroscopic log(Age) (ΔBIC_test = -35.9 / -34.5 / -33.3) while failing cleanly on [Fe/H] (+8.2 / +8.0 / +7.7), with explicit scope limits in volume-limited SDSS cuts and upper κ_max in 6dFGSv."
claim_type: finding
kind: astrophysical-scaling-law
hunt: symbolic-regression-laws
topic: extragalactic
uat:
  - "Early-type galaxies"
  - "Elliptical galaxies"
  - "Galaxy distances"
  - "Scaling relations"
discoverer: "Karan Singh (@krn17)"
discovered: "2026-12-21"
reported_to: "not yet"
equation:
  latex: '\log_{10} R_e = r_0 + \frac{\lambda(\log_{10}\sigma - \bar{s}) - (\log_{10} I_e - \bar{i}) + \mu}{1 + \exp\!\bigl[a - k\,(x - \bar{x})\bigr]}'
  params: 'x = (g - r)₀ [SDSS] or log₁₀(Age/Gyr) [6dFGSv] · SDSS: r₀=0.439, a=-1.134, k=7.38, λ=1.308, μ=-0.161 (κ_max=1 locked)'
  baseline: 'ΔBIC = -1,001.6 vs. 1987 Linear FP · -876.7 vs. Linear Hyperplane (blind SDSS N = 17,030)'
viewer: figure
images:
  figure: findings/assets/pysr-virial-bounded-fundamental-plane/fp_virial_sigmoid.webp
  figure_caption: "Virial-bounded FP law: (A) SDSS blind RMSE/ΔBIC & PySR Pareto, (B) slope b->-1 & κ_max=0.998, (C) 6dFGSv J/H/K Age vs [Fe/H] & het mocks, (D) ~2x bias cut."
known_check: "2026-12-21 · Skydex llms.txt & hunts.txt?id=symbolic-regression-laws, arXiv API, Djorgovski & Davis (1987), Zaritsky+06, D'Onofrio+08, Hyde & Bernardi (2009), Graves & Faber (2010), Cappellari+13, Campbell+14, Springob+14, Bernardi+20, Howlett+22 · Stellar-population FP tilt is well established; zero existing Skydex entries or arXiv symbolic-regression papers report this PySR-motivated Virial-bounded logistic law with κ_max=1 and cross-survey NIR Age vs [Fe/H] negative control."
reproduce:
  command: python3 findings/code/pysr-virial-bounded-fundamental-plane/reproduce_track1_fp.py
  data_inputs: "SDSS Peculiar Velocity Catalogue (Howlett+2022, Zenodo 6824749, N = 34,059); 6dFGSv FP & Stellar Populations (Campbell+2014, VizieR J/MNRAS/443/1231) and log-distances (Springob+2014, J/MNRAS/445/2677)."
  files:
    - path: findings/code/pysr-virial-bounded-fundamental-plane/reproduce_track1_fp.py
      label: End-to-end SDSS/6dFGSv benchmark, 500x bootstraps, and 5 selection/het mocks
    - path: findings/code/pysr-virial-bounded-fundamental-plane/pareto_frontier.csv
      label: Unbiased PySR Pareto frontier on SDSS train split
    - path: findings/code/pysr-virial-bounded-fundamental-plane/summary_validation.json
      label: Complete validation metrics, CIs, SHA-256 hashes, and mock audits
    - path: findings/code/pysr-virial-bounded-fundamental-plane/contrarian_claim3_fp.py
      label: Independent falsification suite (vol-lim, free κ_max, 6dF het mocks)
---

## Plain-language summary

The 1987 Fundamental Plane estimates distances to elliptical galaxies using a flat linear relation between velocity dispersion and surface brightness, leaving systematic distance biases across galaxy color and age. Guided by symbolic regression on 34,059 SDSS galaxies, we formulate a five-parameter logistic law whose slope smoothly approaches the exact Virial Theorem limit ($b = -1$) for old, passively evolved galaxies, cutting color and age distance biases roughly in half across SDSS and southern-sky 6dFGSv near-infrared surveys.

## Introduction

Early-type galaxy distance catalogs (Springob et al. 2014; Howlett et al. 2022) rely on the linear Fundamental Plane ($\log_{10} R_e = a\log_{10}\sigma + b\log_{10} I_e + c$), even though stellar population age and mass-to-light variations tilt the plane away from the Virial Theorem ($b = -1$; Zaritsky et al. 2006; Graves & Faber 2010; Bernardi et al. 2020). Standard patches either add linear color/age terms that cannot rotate the slope or fit unconstrained multi-parameter polynomials without physical bounds.

## Methods

We used strictly distance-independent predictors ($s = \log_{10}\sigma$, $i = \log_{10} I_e$, and optical $(g-r)_0$ in SDSS or spectroscopic $\log_{10}(\mathrm{Age/Gyr})$ in 6dFGSv; zero $z$, $m_r$, $M_r$, or `logdist` on the RHS) on group-disjoint spatial hemisphere splits of Howlett et al. (2022) SDSS (`N_tr = 17,029`, `N_te = 17,030`) and Campbell et al. (2014) / Springob et al. (2014) 6dFGSv `J, H, K` (`N_te = 3,336 / 3,237 / 3,228`). Unbiased serial PySR on SDSS jumped directly from the linear FP (complexity 9) to the $\Delta(g-r)_0 \cdot \Delta i$ tilting interaction (complexity 11), while terminating at a flat constant on target-shuffled data. We verified the resulting Virial-bounded form against five Malmquist, PSF, EIV, and heteroskedasticity mocks (both SDSS and 6dFGSv), stratified permutations within $6\times6\,(s,i)$ bins, unconstrained $\kappa_{\max}$ profile likelihoods, and a direct spectroscopic $[\mathrm{Fe/H}]$ negative control in 6dFGSv. Analysis and falsification scripts were developed with PySR alongside Gemini (Helium and Neon).

## Results

Writing $M_{\mathrm{dyn}}/L \propto R_e^{\eta(x)}\sigma^{2-\lambda}$ with $\eta(x) = e^{a - k(x-\bar{x})} > 0$ locks $\kappa(x) = [1+\eta(x)]^{-1} \in (0, 1)$, yielding:

$$\log_{10} R_e = r_0 + \frac{\lambda(\log_{10}\sigma - \bar{s}) - (\log_{10} I_e - \bar{i}) + \mu}{1 + \exp\!\bigl[a - k\,(x - \bar{x})\bigr]}$$

On blind SDSS (`N = 17,030`), globally converged `VirialSigmoid_5p` (`ftol = 0, gtol = 1e-12`, invariant across four starting points `k in {1, 5, 7, 15}`) achieves `RMSE = 0.08149` (`sMAD = 0.07980`), beating the 1987 Linear FP (`0.08397`, $\Delta\mathrm{BIC} = -1{,}001.6$), Linear Hyperplane (`0.08364`, $-876.7$), and Quadratic $(s,i)$ (`0.08250`, $-425.9$; 100% of 500 bootstraps), matching nonparametric HGBR (`0.08141`), and beating HGBR on bright/resolved (`0.07581` vs `0.07670`) and low-$z$ (`0.08908` vs `0.09145`) subsets. To rule out OLS regression dilution from correlated photometric errors ($\delta r \approx -\frac{1}{2}\delta i$), we confirmed that the surface-brightness slope $b$ still shifts monotonically toward $-1$ under error-deconvolved 3D-orthogonal FP fits (`-0.692` to `-0.869` across SDSS quintiles; `-0.686` to `-0.874` in Double-Clean; `-0.757` to `-0.852` in 6dFGSv `J`) and inverse-$\sigma$ fits (`-0.663` to `-0.853`), while unconstrained SDSS fits pin $\kappa_{\max} = 0.998\,[0.966, 1.016]$ ($\Delta\chi^2 = +23.8$ at $1.15$). Across independent 6dFGSv blind RA holdouts, spectroscopic `logAge` improves all three NIR bands (`J/H/K` $\Delta\mathrm{BIC}_{\mathrm{te}} = -35.9, -34.5, -33.3$), while `[Fe/H]` fails in every band (`+8.2, +8.0, +7.7`) and 1.5x extreme heteroskedastic linear mocks produce `+6.6` to `+9.8` (`0%` false signal). Peak-to-trough systematic distance bias drops from `4.08%` to `1.98%` in SDSS `logdist` and `11.59 pp` to `4.47 pp` in 6dFGSv `J`.

| Blind Holdout ($N_{\mathrm{te}}$) | Linear FP (3p) | Linear+Cov (4p) | Quad$(s,i)$ (6p) | **VirSig5p (5p)** | $\Delta\mathrm{BIC}_{\mathrm{te}}$ vs Linear+Cov |
|---|---:|---:|---:|---:|---:|
| SDSS RA $r$ (`17,030`) | 0.08397 | 0.08364 | 0.08250 | **0.08149** | **-876.7** |
| SDSS `logdist` (`17,030`) | 0.09145 | 0.09116 | 0.08973 | **0.08875** | **-869.4** |
| SDSS Double-Clean (`4,009`) | 0.07898 | 0.07837 | 0.07798 | **0.07581** | **-281.3** |
| 6dFGSv `J` `logAge` (`3,336`) | 0.09625 | 0.09416 | N/A | **0.09354** | **-35.9** (`[Fe/H]`: +8.2) |
| 6dFGSv `H` `logAge` (`3,237`) | 0.09658 | 0.09464 | N/A | **0.09402** | **-34.5** (`[Fe/H]`: +8.0) |
| 6dFGSv `K` `logAge` (`3,228`) | 0.09569 | 0.09388 | N/A | **0.09328** | **-33.3** (`[Fe/H]`: +7.7) |

## Discussion

Five clear domain boundaries remain and should be noted explicitly: (1) while error-deconvolved 3D-orthogonal fits confirm the surface-brightness shift $b \to -1$, the intrinsic velocity-dispersion slope $a$ stays nearly flat (`1.266` to `1.289` in SDSS; `1.328` to `1.251` in 6dFGSv `J`), meaning the joint $s$-slope modulation in direct OLS partly reflects $\sigma$-error attenuation; (2) inside hard $M_r$-cut volume-limited SDSS boxes, `VirialSigmoid_5p` still beats `Linear+Color` (`p <= 0.014`, $\Delta\mathrm{BIC} = -24$ to $-208$), but trails color-free `Quad(s,i)` (`+0.00070` to `+0.00215`) and linear-tilt `FreeTilt6p` (`+0.00011` to `+0.00042`); (3) 6dFGSv cannot bound $\kappa_{\max} = 1$ from above (flat $\Delta\chi^2 \in [-0.3, +0.3]$ across `1.0` to `2.2`); (4) optical $(g-r)_0$ conflates low metallicity with young age in faint Coma dwarf ellipticals (`std` `0.0751` to `0.0808`); and (5) absolute peculiar-velocity scatter reduction is modest (`21.06%` to `20.43%`), while OLS residuals retain $r(z) \approx +0.328$. The decisive next test is embedding `VirialSigmoid_5p` inside a full 3D selection-corrected likelihood on DESI DR1/DR2 Fundamental Plane distances (`N > 100,000`).
