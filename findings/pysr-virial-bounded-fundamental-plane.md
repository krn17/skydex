---
id: pysr-virial-bounded-fundamental-plane
name: Age-Gated Virial-Bounded Tilting Fundamental Plane Law for Early-Type Galaxies
short_description: Five-parameter Virial-bounded logistic FP law cuts color/age distance bias across SDSS, 6dFGSv NIR, and MaNGA IFU
claim: "Motivated by unbiased PySR discovery of a color-by-surface-brightness interaction in SDSS (N = 34,059), we formulate a five-parameter Virial-bounded logistic tilting Fundamental Plane that beats Linear FP by ΔBIC_te = −1,001.6 (OLS) and −1,484.5 (3D-MLE), Linear+Color by −876.7 (OLS) and −612.6 (3D Het), and FreeTilt_Het by −176.0 on blind SDSS (N_te = 17,030), cutting Red−Blue logdist color bias 5.3×–5.4× vs Howlett+22 (−0.0650 → −0.0123/−0.0120 dex). Converged 3D-MLE (20/20 unweighted + 7/7 1/S_n + 37/37 κ_max profiles, zero at bound) also uncovers heteroskedastic saturation at κ_max ≈ 0.875–0.880 (JFree_Het ΔBIC_te = −1,498.5 / −626.6; bFree_Het +33.2 over locked bOnly_Het), matching MaNGA IFU's oldest bin (b_FP = −0.860, η_MFL: +0.313 → −0.020) and SDSS Double-Clean (−0.874) rather than pure b = −1.0, replicates across 6dFGSv J/H/K on log(Age) (ΔBIC_te = −35.6 / −34.5 / −33.2) vs [Fe/H] (+8.3 / +8.0 / +7.7), and passes SDSS→MaNGA frozen zero-shot transfer (−40.3 vs LinFP, −31.0 vs LinHyp, N = 1,011), with five explicit caveats."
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
  latex: '\log_{10} R_e = r_0 + \kappa_{\max}\,\frac{\lambda(\log_{10}\sigma - \bar{s}) - (\log_{10} I_e - \bar{i}) + \mu}{1 + \exp\!\bigl[a - k\,(x - \bar{x})\bigr]}'
  params: 'x = (g−r)₀ [SDSS] or log₁₀(Age/Gyr) [6dFGSv/MaNGA]; κ_max=1 locked (SDSS 3D Joint_Het: r₀=0.442, a=−1.335, k=7.082, λ=1.444, μ=−0.191) or free (JFree_Het: κ_max=0.875)'
  baseline: 'ΔBIC_te = −1,484.5 (Joint_Het) / −1,498.5 (JFree_Het) vs 3D_LinFP · −612.6 / −626.6 vs 3D_LinHyp_Het (blind SDSS N_te = 17,030)'
viewer: figure
images:
  figure: findings/assets/pysr-virial-bounded-fundamental-plane/fp_virial_3d_manga.webp
  figure_caption: "Virial-bounded FP law: (A) 3D-MLE ΔBIC & het mock, (B) MaNGA IFU JAM η(Age)→0, (C) 6dFGSv & MaNGA transfer, (D) logdist bias cut."
known_check: "2026-12-21 · Skydex llms.txt & hunts.txt?id=symbolic-regression-laws, arXiv API, Djorgovski & Davis (1987), Zaritsky+06, D'Onofrio+08, Hyde & Bernardi (2009), Graves & Faber (2010), Cappellari+13, Campbell+14, Springob+14, Bernardi+20, Howlett+22, Zhu+23 (MaNGA DynPop), Said+24 · Stellar-population FP tilt is established; zero prior Skydex entries or arXiv symbolic-regression papers report this PySR-motivated Virial-bounded logistic law validated across converged SDSS 3D-MLE, 6dFGSv NIR Age vs [Fe/H], and MaNGA IFU JAM decomposition."
reproduce:
  command: python3 findings/code/pysr-virial-bounded-fundamental-plane/reproduce_auto.py --data-dir ./data
  data_inputs: "SDSS PV Catalogue (Howlett+22, Zenodo 6824749, N = 34,059), 6dFGSv FP & Stellar Pops (Campbell+14, J/MNRAS/443/1231; Springob+14, J/MNRAS/445/2677), and MaNGA DynPop I+II (Zhu+23, J/MNRAS/522/6326; Lu+23, Zenodo 15742825)."
  files:
    - path: findings/code/pysr-virial-bounded-fundamental-plane/reproduce_auto.py
      label: Turnkey SDSS OLS + exact 3D-MLE + 6dFGSv + MaNGA IFU reproduction script
    - path: findings/code/pysr-virial-bounded-fundamental-plane/manga_dynpop_etg.csv
      label: Verified MaNGA DynPop I+II passive ETG & SDSS-matched table (N = 3,400; 3,396 ETG, 2,389 zero-overlap, 1,011 matched)
    - path: findings/code/pysr-virial-bounded-fundamental-plane/pareto_frontier.csv
      label: Unbiased PySR Pareto frontier on SDSS train split
    - path: findings/code/pysr-virial-bounded-fundamental-plane/summary_validation.json
      label: Merged R3-verified SDSS OLS, converged 3D-MLE, 1/S_n, 111-pt logdist, KFC mocks, MaNGA IFU, and DESI audit metrics
---

## Plain-language summary

The 1987 Fundamental Plane uses a flat plane for elliptical-galaxy distances, leaving color- and age-dependent biases. Guided by symbolic regression on 34,059 SDSS galaxies, we propose a five-parameter Virial-bounded logistic tilting law ($b \to -1$) that beats linear and free-tilting baselines in an exact 3D selection-corrected likelihood, cuts Red−Blue distance bias 5.3×–5.4×, replicates on 6dFGSv NIR stellar age (not metallicity), and matches MaNGA IFU dynamical tilt ($\eta_{\mathrm{MFL}} \to 0$).

## Introduction

Peculiar-velocity surveys (Springob+14; Howlett+22) fit a linear Fundamental Plane ($\log_{10} R_e = a\log_{10}\sigma + b\log_{10} I_e + c$), despite stellar-population tilt away from the Virial limit ($b=-1$; Zaritsky+06; Graves & Faber 2010; Bernardi+20). Linear color terms shift the zero-point without rotating the plane's slope as galaxies age.

## Methods

Using distance-independent predictors ($s=\log_{10}\sigma$, $i=\log_{10} I_e$, and $(g-r)_0$ or spectroscopic $\log_{10}\mathrm{Age}$; zero $z, m_r, M_r$, or `logdist`), we evaluate group-disjoint spatial holdouts of SDSS (`N_tr=17,029`, `N_te=17,030`), 6dFGSv `J/H/K` (`N_te=3,336/3,237/3,228`), and MaNGA DynPop I+II passive ETGs (`N=3,396`; `2,389` zero-overlap; `1,011` SDSS-matched; fixing VizieR `table1`'s swapped `Rmax`/`DA` headers). Unbiased PySR jumped from Linear FP (C=9) to $\Delta(g-r)_0\cdot\Delta i$ (C=11) and returned a constant on shuffled targets. Our exact 3D error-deconvolved, truncation-normalized Gaussian likelihood enforces `m_r<=17.0`, `σ>=70 km/s`, `Cov(r,i)=-2e_r²`, and a 36-node Gauss-Legendre tail verified to `5.024e-10`. All fits converged with zero parameters at bounds (`20/20` unweighted, `7/7` `1/S_n`, `37/37` `κ_max` profiles), backed by homoskedastic/het (`γ=-3.73`) 3D linear mocks and 111-point `logdist` posteriors on `[-0.55,+0.55]`.

## Results

Writing $M_{\mathrm{dyn}}/L \propto R_e^{\eta(x)}\sigma^{2-\lambda}$ with $\eta(x)=e^{a-k(x-\bar{x})}>0$ yields the locked ($\kappa_{\max}=1$) law above. On blind SDSS OLS (`N_te=17,030`), `VirialSigmoid_5p` (`RMSE=0.08149`) beats Linear FP (`−1,001.6`), Linear+Color (`−876.7`), and Quad$(s,i)$ (`−426.0`), and survives 3D-orthogonal (`b: −0.686→−0.874` Double-Clean) and inverse-$\sigma$ (`−0.663→−0.853`) checks.

In exact 3D-MLE (shared `p(s,i|x)`), `3D_VirSig_Joint_Het` (`NLL_te=−38,120.88`) beats `3D_LinFP` (`−1,484.5`), `3D_LinHyp_Het` (`−612.6`), and `3D_FreeTilt_Het` (`−176.0`); orthogonal-scatter `3D_VirSig_J_Orth_Het` beats `3D_LinHyp_Orth_Het` (`−556.7`). Matched `1/S_n` OOS favors `sn_3D_VirSig_Joint_Het` over `sn_3D_LinHyp_Het` (`−680.0` `wraw`/`−115.4` `weff`). Linear 3D mocks show zero false positives (`+22.0` homo, `+9.6` real-het `γ=−3.73`). Blind 111-pt `logdist` cuts Red−Blue bias `5.3×–5.4×` vs `Howlett_pub` (`−0.0650→−0.0123/−0.0120`; `2.9×` vs `3D_LinFP`, `1.6×` vs `3D_LinHyp_Het`), lowers `sMAD` (`0.09355→0.08800/0.08795`), and zeroes `r(g−r)` (`−0.2194→+0.0015/+0.0019`), with `partial r(η,z|g−r)=+0.0608` (`+0.0584` `Howlett_pub`, `+0.0401` `LinHyp_Het`).

Whereas homoskedastic 3D-MLE favors locked $\kappa_{\max}=1$ (free `0.961`), **heteroskedastic** 3D-MLE saturates at $\kappa_{\max}=0.875$ (`JFree_Het`, `ΔBIC_te=−1,498.5/−626.6/−189.9`; CI vs locked `[-18.6,+48.2]`) and $0.880$ (`bFree_Het`, `+33.2 [+0.2,+71.4]` over locked `bOnly_Het`), matching MaNGA's oldest bin (`−0.860`) and SDSS Double-Clean (`−0.874`) rather than pure $b=-1.0$.

On 6dFGSv `J/H/K`, `log(Age)` yields `ΔBIC_te=−35.6/−34.5/−33.2` vs `[Fe/H]` (`+8.3/+8.0/+7.7`). In MaNGA IFU (`N=3,396`), JAM tilt drops `η_MFL: +0.313→−0.020` (`b_FP: −0.633→−0.860`; `δ_NFW: +0.488→+0.209`, DM + IMF/non-homology over SPS `M*/L`), `LW_Age_Re` leads 6 drivers (`t=−12.00`; zero-ov `−9.60`) vs single-driver `LW_Metal_Re` (`+1.50`), and SDSS-frozen zero-shot transfer beats `LinFP` (`−40.3`) and `LinHyp` (`−31.0`, `N=1,011`).

| Blind Holdout ($N_{\mathrm{te}}$) | Linear FP | Linear+Cov | **VirSig5p/3D-MLE** | $\Delta\mathrm{BIC}_{\mathrm{te}}$ vs Linear+Cov |
|---|---:|---:|---:|---:|
| SDSS OLS $r$ (`17,030`) | `0.08397` | `0.08364` | **`0.08149`** | **−876.7** (`−1,001.6` LinFP) |
| SDSS 3D Joint_Het (`17,030`) | `−37,364.01` | `−37,809.69` | **`−38,120.88`** | **−612.6** (`−1,484.5` LinFP) |
| SDSS 3D JFree_Het (`17,030`) | `−37,364.01` | `−37,809.69` | **`−38,132.74`** (`κ=0.875`) | **−626.6** (`−1,498.5` LinFP) |
| 6dFGSv `J/H/K` (`~3.3k`) | `0.0963/0.0966/0.0957` | `0.0942/0.0946/0.0939` | **`0.0935/0.0940/0.0933`** | **−35.6/−34.5/−33.2** |
| SDSS→MaNGA (`1,011`) | `0.09624` | `0.09580` | **`0.09434`** (`Δr₀`) | **−31.0** (`−40.3` LinFP) |

## Discussion

Blind adjudication verified this as `CONDITIONAL_ASPECT` with five caveats: (1) heteroskedastic `κ_max≈0.875–0.880` (`b_sat≈−0.875`), not strict `b=−1.0`; (2) mismatched `1/S_n`-train/unweighted-eval flips ranking (`LinHyp_Het>Joint_Het`) and `sn_bOnly_Het` leads train NLL (`−72,771.28` vs `−72,732.65`), though matched `1/S_n` OOS favors `Joint_Het`; (3) `partial r(η,z|g−r)` for `Joint_Het` (`+0.0608`) exceeds `LinHyp_Het` (`+0.0401`), `1/S_n` models give negative `r(z)` (`−0.0535..−0.0729`), and sub-box drifts remain; (4) on zero-overlap MaNGA (`N=2,389`), `bOnly_5p` beats `Joint_5p` (`−45.1`), `Quad_six` leads (`0.08805` vs `0.09062`), and `bFree_6p` hits `κ_max=3.0`; (5) DESI EDR (`Zenodo 13363598`) and DR1 (`17784593`) lack public per-galaxy FP tables yet.

## Corrections

- 2026-12-21: Added converged exact 3D selection-corrected SDSS MLE (20/20 unweighted + 7/7 1/S_n models, apples-to-apples Orth_Het, KFC linear mocks, and 111-pt logdist bias/partial-r_z audit), MaNGA DynPop I+II IFU JAM dynamical decomposition (N = 3,396), the heteroskedastic κ_max ≈ 0.88 saturation finding, and updated figure and turnkey reproduction bundle.
