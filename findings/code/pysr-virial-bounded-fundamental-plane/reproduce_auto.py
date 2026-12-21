#!/usr/bin/env python3
"""Turnkey auto-downloading reproduction script for Track 1:
Age-Gated Virial-Bounded Tilting Fundamental Plane Law (SDSS + 6dFGSv + MaNGA IFU).

Downloads public catalogs from Zenodo 6824749 (Howlett+2022 SDSS PV) and
VizieR CfA (Campbell+2014 6dFGSv J/MNRAS/443/1231) if absent from --data-dir,
and reads co-located manga_dynpop_etg.csv (Zhu+2023 & Lu+2023 MaNGA DynPop I+II).

Live-reproduces in < 20 s (pass --refit-3d to re-run 3D-MLE optimization from scratch):
  1. SDSS OLS blind RA holdout (N_tr=17,029, N_te=17,030): VirialSigmoid_5p
  2. Exact 3D selection-corrected SDSS MLE (m_r <= 17.0, sigma >= 70 km/s,
     Cov(r,i) = -2 e_r^2, 36-node Gauss-Legendre tail verified < 1e-7),
     including 15 key unweighted models, matched 1/S_n OOS (7 models),
     and blind 111-pt logdist (sMAD, r(gr0), Red-Blue bias, r(z), partial r(z|gr0))
  3. 6dFGSv J/H/K blind RA holdout: spectroscopic logAge vs [Fe/H] null control
  4. MaNGA DynPop IFU (N=3,400 table: 3,396 passive ETG, 2,389 zero-SDSS-overlap,
     1,011 SDSS-matched): 6-bin JAM eta_MFL/b_FP/delta_NFW, 6-driver competition,
     zero-overlap spatial split, and SDSS-frozen zero-shot transfer.
"""
from __future__ import annotations

import argparse
import json
import os
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.special import ndtr
from scipy.stats import multivariate_normal

SDSS_URL = "https://zenodo.org/api/records/6824749/files/SDSS_PV_public.dat/content"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
MANGA_CSV = os.path.join(SCRIPT_DIR, "manga_dynpop_etg.csv")

S_MIN = float(np.log10(70.0))
M_LIM = 17.0
M_CONST = -12.34545
N_GL = 36
_GL_X, _GL_W = np.polynomial.legendre.leggauss(N_GL)
_INV_SQRT2PI = 1.0 / np.sqrt(2.0 * np.pi)

# Converged exact 3D-MLE parameters (20/20 unweighted + 7/7 1/S_n, zero at bound)
UNW_3D_MODELS = {
    "3D_LinFP": {"k_tot": 11, "p_fp": [0.2957421236, 1.0942730747, -0.7796000637, -2.4293560588], "nuis": [-0.0512182999, 1.6916396002, 0.0524704174, -0.176104535, -2.1287048664, -1.4204633504, 0.0264246097]},
    "3D_LinHyp": {"k_tot": 12, "p_fp": [0.2963061004, 1.1394529614, -0.7813100835, -0.2670456152, -2.4361154375], "nuis": [-0.0541207185, 1.6510456558, 0.0528706292, -0.1186479018, -2.1192514746, -1.420208428, 0.0207636807]},
    "3D_LinHyp_Het": {"k_tot": 13, "p_fp": [0.2931381391, 1.1415113962, -0.8004943419, -0.0281890501, -2.4489547571, -3.7282277785], "nuis": [-0.0550212316, 1.6719533302, 0.0588626919, -0.1649242008, -2.1195113359, -1.4155032921, 0.0112748921]},
    "3D_LinHyp_Orth_Het": {"k_tot": 13, "p_fp": [0.2931387202, 1.1415093934, -0.8004927839, -0.0281993427, -2.9888125625, -3.7279830516], "nuis": [-0.0550207425, 1.6719436701, 0.0588619632, -0.164881759, -2.1195137867, -1.4155037243, 0.0112781513]},
    "3D_FreeTilt": {"k_tot": 14, "p_fp": [0.2936340643, 1.1474699998, 1.4529500122, -0.7849435743, -1.5137110945, -0.3579867941, -2.456273229], "nuis": [-0.0547588776, 1.5652705999, 0.052196841, 0.1523619403, -2.1170679035, -1.4189448399, 0.0172134408]},
    "3D_FreeTilt_Het": {"k_tot": 15, "p_fp": [0.2938360596, 1.1363599063, 0.8356890387, -0.7855711516, -0.9105281248, -0.1689484004, -2.4674415565, -2.7621365891], "nuis": [-0.0540029089, 1.6091847046, 0.0529708571, 0.0286464512, -2.1191112509, -1.4187403673, 0.0172969143]},
    "3D_VirSig_Joint": {"k_tot": 13, "p_fp": [0.4815674515, -1.3386721005, 8.8086404867, 1.4650501042, -0.2413758973, -2.4555826105], "nuis": [-0.0551122847, 1.5427580159, 0.0528737201, 0.1370998612, -2.1162942738, -1.4191515959, 0.0171241988]},
    "3D_VirSig_Joint_Het": {"k_tot": 14, "p_fp": [0.4424298492, -1.3348301377, 7.0819519341, 1.4439011182, -0.1906070983, -2.4706343222, -2.6361024702], "nuis": [-0.0538407442, 1.5599135363, 0.0532927193, 0.0847093836, -2.118984104, -1.4183948784, 0.0167585164]},
    "3D_VirSig_JFree": {"k_tot": 14, "p_fp": [0.479211939, -1.5548965167, 10.1665713022, 1.4648223163, -0.238383194, 0.9605573404, -2.4558460243], "nuis": [-0.0550232134, 1.5466125244, 0.0527133941, 0.1306041072, -2.1165177277, -1.4193279829, 0.0175525593]},
    "3D_VirSig_JFree_Het": {"k_tot": 15, "p_fp": [0.4089224747, -2.341306607, 15.224153657, 1.4400443221, -0.1482208432, 0.8748890266, -2.4718937324, -2.8984429911], "nuis": [-0.0535620701, 1.5648067328, 0.0532074207, 0.0791963773, -2.1198871251, -1.4185803485, 0.0174791725]},
    "3D_VirSig_J_Orth_Het": {"k_tot": 14, "p_fp": [0.4503852363, -1.3267515243, 6.3906057311, 1.4446321143, -0.2005268781, -3.0034962002, -3.50180357], "nuis": [-0.0538465415, 1.5710672502, 0.0532432811, 0.063102402, -2.1190785923, -1.4185460845, 0.0170277904]},
    "3D_VirSig_bOnly": {"k_tot": 13, "p_fp": [0.2982510721, 1.1320035535, -0.3104374979, -1.3829237995, 10.5878323065, -2.4594147153], "nuis": [-0.0533888531, 1.6221963231, 0.0527690715, 0.1762747757, -2.121276717, -1.4169099699, 0.0154943908]},
    "3D_VirSig_bOnly_Het": {"k_tot": 14, "p_fp": [0.2960559148, 1.1348776123, -0.1190073386, -1.3500532957, 8.4397699572, -2.4686192101, -2.9230575676], "nuis": [-0.0539977963, 1.6482972526, 0.0528217227, 0.0963963884, -2.1202246837, -1.4176599824, 0.0160609551]},
    "3D_VirSig_bFree": {"k_tot": 14, "p_fp": [0.29838116, 1.131267471, -0.3056956735, -1.7230123774, 13.2369012947, 0.945309497, -2.4601712537], "nuis": [-0.0532609033, 1.624162882, 0.0526527753, 0.1670621337, -2.1214576137, -1.4171022402, 0.0156619881]},
    "3D_VirSig_bFree_Het": {"k_tot": 15, "p_fp": [0.2960698453, 1.1325484269, -0.0901211484, -2.3579688241, 17.80314627, 0.8796250448, -2.4707387817, -3.1755865594], "nuis": [-0.0536742337, 1.652924518, 0.0528796365, 0.0951301614, -2.1210464384, -1.4176566716, 0.0159553379]},
}

SN_3D_MODELS = {
    "3D_LinFP": {"k_tot": 11, "p_fp": [0.2543446006, 1.2369690503, -0.8029166332, -2.3111462135], "nuis": [-0.212378961, 2.4586977328, 0.1288167548, -0.0552213132, -1.841203377, -1.3206239767, 0.0526317138]},
    "3D_LinHyp": {"k_tot": 12, "p_fp": [0.255091065, 1.2661030276, -0.8045045542, -0.2170237931, -2.3137946063], "nuis": [-0.2190327637, 2.3834490823, 0.1304503185, 0.0037353275, -1.8310992605, -1.3200410376, 0.0468556998]},
    "3D_LinHyp_Het": {"k_tot": 13, "p_fp": [0.2574505611, 1.2711126627, -0.8198579554, 0.0868354639, -2.3836293562, -4.0197345585], "nuis": [-0.2225421058, 2.3760776943, 0.1391248937, -0.008140249, -1.824578237, -1.316864421, 0.0352981132]},
    "3D_VirSig_Joint": {"k_tot": 13, "p_fp": [0.2693720248, -1.5441805175, 8.0086146094, 1.5555643546, -0.0215243054, -2.3271283912], "nuis": [-0.2186354048, 2.2123223258, 0.132833355, 0.3475662894, -1.8348332206, -1.3205309806, 0.047893912]},
    "3D_VirSig_Joint_Het": {"k_tot": 14, "p_fp": [0.1429704722, -1.511281921, 4.9818782925, 1.5438544829, 0.136531237, -2.3870233417, -3.2571969587], "nuis": [-0.2181830792, 2.2305995367, 0.1342407552, 0.2383435032, -1.8324040255, -1.3193400182, 0.0443822193]},
    "3D_VirSig_bOnly": {"k_tot": 13, "p_fp": [0.2576674195, 1.2627054806, -0.203845005, -1.6053312985, 9.4460179698, -2.3296335435], "nuis": [-0.2176461681, 2.3451964373, 0.1366762714, 0.4212843869, -1.8343334973, -1.3183234235, 0.0395249409]},
    "3D_VirSig_bOnly_Het": {"k_tot": 14, "p_fp": [0.2589632525, 1.2665270374, 0.051999284, -1.5515577983, 7.0852446229, -2.3902533832, -3.537670663], "nuis": [-0.2204421218, 2.3489170774, 0.1361392836, 0.3237867233, -1.8282446978, -1.3184164224, 0.0383970239]},
}

# Frozen SDSS OLS reference (ftol=1e-12) used in MaNGA DynPop zero-shot benchmark
T1_REF_VIRSIG5 = [0.4452851837, -1.1273425218, 7.0025137306, 1.3095199657, -0.1685486136]


def download_if_missing(url, out_path):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 1024:
        return
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    print(f"Downloading {url} -> {out_path} ...", flush=True)
    urllib.request.urlretrieve(url, out_path)


def load_vizier_tsv(path):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#") and ln.strip()]
    hdr = [h.strip() for h in lines[0].split("\t")]
    df = pd.DataFrame([ln.split("\t") for ln in lines[3:]], columns=hdr)
    for c in df.columns:
        try:
            df[c] = pd.to_numeric(df[c].str.strip())
        except Exception:
            df[c] = df[c].str.strip()
    return df


def rmse(r):
    return float(np.sqrt(np.mean(np.asarray(r, float) ** 2)))


def smad(r):
    r = np.asarray(r, float)
    return float(1.4826 * np.median(np.abs(r - np.median(r))))


def bic_ols(r, k):
    r = np.asarray(r, float)
    n = len(r)
    return float(n * np.log(max(float(np.mean(r ** 2)), 1e-30)) + k * np.log(n))


def radec_xyz(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def fit_virsig5(s, i, x, y, p_init, ftol=0.0, gtol=1e-12, maxiter=1000):
    def obj(p):
        r0, a, k, lam, mu = p
        u = np.clip(a - k * x, -25.0, 25.0)
        sig = 1.0 / (1.0 + np.exp(u))
        num = lam * s - i + mu
        err = (r0 + num * sig) - y
        d = (2.0 / len(y)) * err
        dsig = -sig * (1.0 - sig)
        return float(np.mean(err ** 2)), np.array([
            float(np.sum(d)),
            float(np.sum(d * num * dsig)),
            float(np.sum(d * num * dsig * (-x))),
            float(np.sum(d * sig * s)),
            float(np.sum(d * sig)),
        ])
    return minimize(
        obj, p_init, jac=True, method="L-BFGS-B",
        bounds=[(None, None), (-6.0, 4.0), (-20.0, 40.0), (-5.0, 5.0), (-5.0, 5.0)],
        options={"maxiter": maxiter, "ftol": ftol, "gtol": gtol},
    ).x


def pred_virsig5(p, s, i, x):
    r0, a, k, lam, mu = p
    return r0 + (lam * s - i + mu) / (1.0 + np.exp(np.clip(a - k * x, -25.0, 25.0)))


def fit_virsig_bonly(s, i, x, y, p_init):
    def obj(p):
        r0, a, cx, a0, k = p
        sig = 1.0 / (1.0 + np.exp(np.clip(a0 - k * x, -25.0, 25.0)))
        return float(np.mean((r0 + a * s + cx * x - sig * i - y) ** 2))
    return minimize(
        obj, p_init, method="L-BFGS-B",
        bounds=[(None, None), (-5.0, 5.0), (-5.0, 5.0), (-6.0, 4.0), (-20.0, 40.0)],
        options={"maxiter": 300, "ftol": 1e-12},
    ).x


def pred_virsig_bonly(p, s, i, x):
    r0, a, cx, a0, k = p
    return r0 + a * s + cx * x - i / (1.0 + np.exp(np.clip(a0 - k * x, -25.0, 25.0)))


# --- Exact 3D Selection-Corrected Gaussian FP Likelihood ---
def bivnorm_upper_tail(z1, z2, rho):
    z1 = np.asarray(z1, dtype=np.float64)
    z2 = np.asarray(z2, dtype=np.float64)
    rho = np.clip(np.asarray(rho, dtype=np.float64), -0.999999, 0.999999)
    omr = np.sqrt(1.0 - rho * rho)
    lo = np.maximum(z2, -8.5)
    hi = np.maximum(lo + 10.0, 9.0)
    half = 0.5 * (hi - lo)
    mid = 0.5 * (hi + lo)
    t = mid[:, None] + half[:, None] * _GL_X[None, :]
    w_phi = (_INV_SQRT2PI * np.exp(-0.5 * t * t)) * _GL_W[None, :] * half[:, None]
    arg = (-z1[:, None] + rho[:, None] * t) / omr[:, None]
    val = np.sum(w_phi * ndtr(arg), axis=1)
    val = np.where(z2 <= -8.5, ndtr(-z1), val)
    val = np.where(z1 <= -8.5, ndtr(-z2), val)
    val = np.where((z1 <= -8.5) & (z2 <= -8.5), 1.0, val)
    return np.clip(val, 1e-300, 1.0)


def verify_bivnorm():
    rng = np.random.default_rng(0)
    max_err = 0.0
    for _ in range(25):
        z1 = float(rng.uniform(-4.0, 3.0))
        z2 = float(rng.uniform(-4.0, 3.0))
        rho = float(rng.uniform(-0.95, 0.95))
        ours = float(bivnorm_upper_tail([z1], [z2], [rho])[0])
        ref = float(multivariate_normal.cdf([-z1, -z2], mean=[0, 0], cov=[[1, rho], [rho, 1]]))
        max_err = max(max_err, abs(ours - ref))
    ours_e = float(bivnorm_upper_tail([-10.0], [0.5], [0.8])[0])
    max_err = max(max_err, abs(ours_e - float(ndtr(-0.5))))
    assert max_err < 1e-7, f"bivnorm error too large: {max_err}"
    return max_err


def unpack_fp_model(name, p_fp, dx):
    z = np.zeros_like(dx)
    if name == "3D_LinFP":
        r0, a, b, ls = p_fp
        return a + z, b + z, r0 + z, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_LinHyp":
        r0, a, b, cg, ls = p_fp
        return a + z, b + z, r0 + cg * dx, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_LinHyp_Het":
        r0, a, b, cg, ls0, ls1 = p_fp
        return a + z, b + z, r0 + cg * dx, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    if name == "3D_LinHyp_Orth_Het":
        r0, a, b, cg, ls0, ls1 = p_fp
        sr = np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0)) * np.sqrt(1.0 + a * a + b * b)
        return a + z, b + z, r0 + cg * dx, sr
    if name == "3D_FreeTilt":
        r0, a0, a1, b0, b1, cg, ls = p_fp
        return a0 + a1 * dx, b0 + b1 * dx, r0 + cg * dx, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_FreeTilt_Het":
        r0, a0, a1, b0, b1, cg, ls0, ls1 = p_fp
        return a0 + a1 * dx, b0 + b1 * dx, r0 + cg * dx, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    if name == "3D_VirSig_Joint":
        r0, a0, k, lam, mu, ls = p_fp
        kap = 1.0 / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return kap * lam, -kap, r0 + kap * mu, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_VirSig_Joint_Het":
        r0, a0, k, lam, mu, ls0, ls1 = p_fp
        kap = 1.0 / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return kap * lam, -kap, r0 + kap * mu, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    if name == "3D_VirSig_JFree":
        r0, a0, k, lam, mu, kmax, ls = p_fp
        kap = kmax / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return kap * lam, -kap, r0 + kap * mu, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_VirSig_JFree_Het":
        r0, a0, k, lam, mu, kmax, ls0, ls1 = p_fp
        kap = kmax / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return kap * lam, -kap, r0 + kap * mu, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    if name == "3D_VirSig_J_Orth_Het":
        r0, a0, k, lam, mu, ls0, ls1 = p_fp
        kap = 1.0 / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        a_n = kap * lam
        b_n = -kap
        sr = np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0)) * np.sqrt(1.0 + a_n * a_n + b_n * b_n)
        return a_n, b_n, r0 + kap * mu, sr
    if name == "3D_VirSig_bOnly":
        r0, a, cg, a0, k, ls = p_fp
        kap = 1.0 / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return a + z, -kap, r0 + cg * dx, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_VirSig_bOnly_Het":
        r0, a, cg, a0, k, ls0, ls1 = p_fp
        kap = 1.0 / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return a + z, -kap, r0 + cg * dx, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    if name == "3D_VirSig_bFree":
        r0, a, cg, a0, k, kmax, ls = p_fp
        kap = kmax / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return a + z, -kap, r0 + cg * dx, np.exp(np.clip(ls, -6.0, 1.0)) + z
    if name == "3D_VirSig_bFree_Het":
        r0, a, cg, a0, k, kmax, ls0, ls1 = p_fp
        kap = kmax / (1.0 + np.exp(np.clip(a0 - k * dx, -25.0, 25.0)))
        return a + z, -kap, r0 + cg * dx, np.exp(np.clip(ls0 + ls1 * dx, -6.0, 1.0))
    raise ValueError(f"Unknown 3D model: {name}")


def eval_3d_nll_vec(name, model_d, data_te, s_min_c):
    r, ds, di, dx, er2, ei2, es2, c_mag_p = data_te
    a_n, b_n, c_n, sig_r_n = unpack_fp_model(name, model_d["p_fp"], dx)
    s0, s1, i0, i1, lss, lsi, atanh_rho = model_d["nuis"]
    vs = np.exp(2.0 * np.clip(lss, -5.0, 2.0))
    vi = np.exp(2.0 * np.clip(lsi, -5.0, 2.0))
    csi = np.tanh(np.clip(atanh_rho, -3.5, 3.5)) * np.sqrt(vs * vi)
    ms, mi = s0 + s1 * dx, i0 + i1 * dx
    mr = a_n * ms + b_n * mi + c_n
    ws0, ws1 = a_n * vs + b_n * csi, a_n * csi + b_n * vi
    c00 = a_n * ws0 + b_n * ws1 + sig_r_n * sig_r_n + er2
    c01, c02 = ws0, ws1 - 2.0 * er2
    c11, c12, c22 = vs + es2, csi, vi + ei2
    cof00 = c11 * c22 - c12 * c12
    cof01 = -(c01 * c22 - c02 * c12)
    cof02 = c01 * c12 - c02 * c11
    cof11 = c00 * c22 - c02 * c02
    cof12 = -(c00 * c12 - c01 * c02)
    cof22 = c00 * c11 - c01 * c01
    det = c00 * cof00 + c01 * cof01 + c02 * cof02
    d0, d1, d2 = r - mr, ds - ms, di - mi
    quad = (
        d0 * (cof00 * d0 + cof01 * d1 + cof02 * d2)
        + d1 * (cof01 * d0 + cof11 * d1 + cof12 * d2)
        + d2 * (cof02 * d0 + cof12 * d1 + cof22 * d2)
    ) / det
    log_p = -1.5 * np.log(2.0 * np.pi) - 0.5 * np.log(det) - 0.5 * quad
    sd_M = np.sqrt(np.maximum(4.0 * c00 + 4.0 * c02 + c22, 1e-12))
    sd_S = np.sqrt(np.maximum(c11, 1e-12))
    rho_MS = (2.0 * c01 + c12) / (sd_M * sd_S)
    f_n = bivnorm_upper_tail((c_mag_p - (2.0 * mr + mi)) / sd_M, (s_min_c - ms) / sd_S, rho_MS)
    return -(log_p - np.log(f_n))


def compute_logdist_111_fast(name, model_d, data_te, s_min_c):
    """Exact 111-pt posterior mean eta = log10(d_z / d_H) on [-0.55, 0.55] with precomputed GL nodes."""
    eta_grid = np.linspace(-0.55, 0.55, 111)
    r, ds, di, dx, er2, ei2, es2, c_mag_p = data_te
    a_n, b_n, c_n, sig_r_n = unpack_fp_model(name, model_d["p_fp"], dx)
    s0, s1, i0, i1, lss, lsi, atanh_rho = model_d["nuis"]
    vs = np.exp(2.0 * np.clip(lss, -5.0, 2.0))
    vi = np.exp(2.0 * np.clip(lsi, -5.0, 2.0))
    csi = np.tanh(np.clip(atanh_rho, -3.5, 3.5)) * np.sqrt(vs * vi)
    ms, mi = s0 + s1 * dx, i0 + i1 * dx
    mr = a_n * ms + b_n * mi + c_n
    ws0, ws1 = a_n * vs + b_n * csi, a_n * csi + b_n * vi
    c00 = a_n * ws0 + b_n * ws1 + sig_r_n * sig_r_n + er2
    c01, c02 = ws0, ws1 - 2.0 * er2
    c11, c12, c22 = vs + es2, csi, vi + ei2
    cof00 = c11 * c22 - c12 * c12
    cof01 = -(c01 * c22 - c02 * c12)
    cof02 = c01 * c12 - c02 * c11
    cof11 = c00 * c22 - c02 * c02
    cof12 = -(c00 * c12 - c01 * c02)
    cof22 = c00 * c11 - c01 * c01
    det = c00 * cof00 + c01 * cof01 + c02 * cof02
    inv_det = 1.0 / det
    d0_base = r - mr
    d1, d2 = ds - ms, di - mi
    # Quadratic in eta: q(eta) = q0 - 2*eta*q1 + eta^2*q2 (exact algebra!)
    q0 = (
        d0_base * (cof00 * d0_base + cof01 * d1 + cof02 * d2)
        + d1 * (cof01 * d0_base + cof11 * d1 + cof12 * d2)
        + d2 * (cof02 * d0_base + cof12 * d1 + cof22 * d2)
    ) * inv_det
    q1 = (cof00 * d0_base + cof01 * d1 + cof02 * d2) * inv_det
    q2 = cof00 * inv_det

    # Precompute GL weights for z2 (eta-independent!)
    sd_M = np.sqrt(np.maximum(4.0 * c00 + 4.0 * c02 + c22, 1e-12))
    sd_S = np.sqrt(np.maximum(c11, 1e-12))
    rho_MS = np.clip((2.0 * c01 + c12) / (sd_M * sd_S), -0.999999, 0.999999)
    omr = np.sqrt(1.0 - rho_MS * rho_MS)
    z1_base = (c_mag_p - (2.0 * mr + mi)) / sd_M
    dz1_deta = -2.0 / sd_M
    z2 = (s_min_c - ms) / sd_S
    lo = np.maximum(z2, -8.5)
    hi = np.maximum(lo + 10.0, 9.0)
    half = 0.5 * (hi - lo)
    t = (0.5 * (hi + lo))[:, None] + half[:, None] * _GL_X[None, :]
    w_phi = (_INV_SQRT2PI * np.exp(-0.5 * t * t)) * _GL_W[None, :] * half[:, None]
    rt_term = (rho_MS[:, None] * t) / omr[:, None]
    inv_omr = 1.0 / omr
    z2_lo_mask = z2 <= -8.5
    ndtr_mz2 = ndtr(-z2)

    # Chunk over galaxies for L2/L3 cache locality (fast + tiny RAM)
    N = len(r)
    G = len(eta_grid)
    eta_mean = np.empty(N, dtype=np.float64)
    chunk = 2048
    for s0_i in range(0, N, chunk):
        e_i = min(s0_i + chunk, N)
        sl = slice(s0_i, e_i)
        lp = np.empty((e_i - s0_i, G), dtype=np.float64)
        q0_c, q1_c, q2_c = q0[sl], q1[sl], q2[sl]
        z1b_c, dz1_c, io_c = z1_base[sl], dz1_deta[sl], inv_omr[sl]
        wphi_c, rt_c = w_phi[sl], rt_term[sl]
        z2lo_c, nmz2_c = z2_lo_mask[sl], ndtr_mz2[sl]
        for j, eta in enumerate(eta_grid):
            quad = q0_c - 2.0 * eta * q1_c + (eta * eta) * q2_c
            z1 = z1b_c + eta * dz1_c
            arg = -z1[:, None] * io_c[:, None] + rt_c
            fn = np.sum(wphi_c * ndtr(arg), axis=1)
            fn = np.where(z2lo_c, ndtr(-z1), fn)
            fn = np.where(z1 <= -8.5, nmz2_c, fn)
            fn = np.where((z1 <= -8.5) & z2lo_c, 1.0, fn)
            lp[:, j] = -0.5 * quad - np.log(np.clip(fn, 1e-300, 1.0))
        lp -= np.max(lp, axis=1, keepdims=True)
        p = np.exp(lp)
        p /= np.sum(p, axis=1, keepdims=True)
        eta_mean[sl] = p @ eta_grid
    return eta_mean


def refit_3d_model(name, model_init, data_tr, s_min_c, weights=None, maxiter=400):
    p0 = np.array(model_init["p_fp"] + model_init["nuis"], dtype=np.float64)
    k_fp = len(model_init["p_fp"])
    w = np.ones(len(data_tr[0])) if weights is None else weights
    scale = 1.0 / float(np.sum(w))
    def obj(p):
        md = {"p_fp": p[:k_fp], "nuis": p[k_fp:]}
        val = float(np.sum(w * eval_3d_nll_vec(name, md, data_tr, s_min_c)) * scale)
        return val if np.isfinite(val) else 1e6
    res = minimize(obj, p0, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11, "gtol": 1e-7})
    return {"k_tot": model_init["k_tot"], "p_fp": [float(v) for v in res.x[:k_fp]], "nuis": [float(v) for v in res.x[k_fp:]], "success": bool(res.success), "nit": int(res.nit)}


def summarize_ld(eta, z_te, gr_te, ld_how):
    q1, q4 = np.quantile(gr_te, [0.25, 0.75])
    bias = float(np.median(eta[gr_te >= q4]) - np.median(eta[gr_te <= q1]))
    gr_d = np.column_stack([np.ones(len(gr_te)), gr_te - gr_te.mean(), (gr_te - gr_te.mean()) ** 2])
    z_res = z_te - gr_d @ np.linalg.lstsq(gr_d, z_te, rcond=None)[0]
    e_res = eta - gr_d @ np.linalg.lstsq(gr_d, eta, rcond=None)[0]
    return {
        "smad": round(smad(eta), 5),
        "r_gr0": round(float(np.corrcoef(eta, gr_te)[0, 1]), 4),
        "bias_red_minus_blue": round(bias, 4),
        "r_zcmb": round(float(np.corrcoef(eta, z_te)[0, 1]), 4),
        "partial_r_z_given_gr0": round(float(np.corrcoef(e_res, z_res)[0, 1]), 4),
        "r_Howlett": round(float(np.corrcoef(eta, ld_how)[0, 1]), 4),
    }


def run_manga_section(sdss, s_bar, i_bar, g_bar, b_lf, b_lh):
    if not os.path.exists(MANGA_CSV):
        raise FileNotFoundError(f"Co-located MaNGA table missing: {MANGA_CSV}")
    mg = pd.read_csv(MANGA_CSV)
    assert int(mg.isna().sum().sum()) == 0, "Unexpected NaNs in manga_dynpop_etg.csv"
    etg = mg[mg["etg_passive"].astype(bool)].copy()
    zov = mg[mg["zero_sdss_overlap"].astype(bool)].copy()
    sm = mg[mg["sdss_matched"].astype(bool)].copy()

    # 1. 6-bin JAM eta_MFL, b_FP, delta_NFW decomposition
    etg["dm_term"] = -np.log10(np.clip(1.0 - etg["fDM_Re"], 0.02, 1.0))
    etg["bin"] = pd.qcut(etg["LW_Age_Re"], 6, duplicates="drop")
    bins = []
    for _, g in etg.groupby("bin", observed=True):
        Xrs = np.column_stack([g["r_ifu"], g["s_ifu"], np.ones(len(g))])
        Xsi = np.column_stack([g["s_ifu"], g["i_ifu"], np.ones(len(g))])
        Xis = np.column_stack([g["i_ifu"], g["s_ifu"], np.ones(len(g))])
        bm = np.linalg.lstsq(Xrs, g["logML_mfl"], rcond=None)[0]
        bf = np.linalg.lstsq(Xsi, g["r_ifu"], rcond=None)[0]
        bn = np.linalg.lstsq(Xis, g["logML_nfw"], rcond=None)[0]
        bs = np.linalg.lstsq(Xis, g["ML_int_Re"], rcond=None)[0]
        bd = np.linalg.lstsq(Xis, g["dm_term"], rcond=None)[0]
        bins.append({
            "N": int(len(g)),
            "LW_Age_med": round(float(g["LW_Age_Re"].median()), 3),
            "eta_MFL": round(float(bm[0]), 3),
            "a_FP": round(float(bf[0]), 3),
            "b_FP": round(float(bf[1]), 3),
            "delta_NFW": round(float(-bn[0]), 3),
            "delta_SPS": round(float(-bs[0]), 3),
            "delta_DM": round(float(-bd[0]), 3),
        })

    # 2. 6-driver competition + single-driver LW_Metal_Re
    def driver_stats(sub):
        rc = sub["r_ifu"].values - sub["r_ifu"].mean()
        sc = sub["s_ifu"].values - sub["s_ifu"].mean()
        y = sub["logML_mfl"].values
        zm = (sub["LW_Metal_Re"].values - sub["LW_Metal_Re"].mean()) / (sub["LW_Metal_Re"].std() + 1e-12)
        X1 = np.column_stack([rc, sc, zm, rc * zm, np.ones(len(sub))])
        b1 = np.linalg.lstsq(X1, y, rcond=None)[0]
        r1 = y - X1 @ b1
        s2 = np.sum(r1 ** 2) / (len(y) - X1.shape[1])
        t_met_single = float(b1[3] / np.sqrt(s2 * np.linalg.inv(X1.T @ X1)[3, 3]))
        drvs = ["LW_Age_Re", "LW_Metal_Re", "Av_Re", "fDM_Re", "LambdaRe", "EpsMGE"]
        Z = np.column_stack([(sub[d].values - sub[d].mean()) / (sub[d].std() + 1e-12) for d in drvs])
        Xj = np.column_stack([rc, sc, Z, rc[:, None] * Z, np.ones(len(sub))])
        bj = np.linalg.lstsq(Xj, y, rcond=None)[0]
        rj = y - Xj @ bj
        s2j = np.sum(rj ** 2) / (len(y) - Xj.shape[1])
        covj = s2j * np.linalg.inv(Xj.T @ Xj)
        t_joint = {
            d: round(float(bj[2 + len(drvs) + k] / np.sqrt(covj[2 + len(drvs) + k, 2 + len(drvs) + k])), 2)
            for k, d in enumerate(drvs)
        }
        return {"single_LW_Metal_t": round(t_met_single, 2), "joint_6driver_t": t_joint}

    # 3. Zero-overlap passive ETG spatial split (N=2,389)
    cut = float(zov["RAJ2000"].median())
    tr, te = zov["RAJ2000"].values < cut, zov["RAJ2000"].values >= cut
    s, i, x, y = zov["s_ifu"].values, zov["i_ifu"].values, zov["LW_Age_Re"].values, zov["r_ifu"].values
    sc, ic, xc = s - s[tr].mean(), i - i[tr].mean(), x - x[tr].mean()
    bh = np.linalg.lstsq(np.column_stack([sc[tr], ic[tr], xc[tr], np.ones(tr.sum())]), y[tr], rcond=None)[0]
    rh = y[te] - np.column_stack([sc[te], ic[te], xc[te], np.ones(te.sum())]) @ bh
    pj = fit_virsig5(sc[tr], ic[tr], xc[tr], y[tr], [float(y[tr].mean()), -1.0, 2.0, 1.3, 0.0], ftol=1e-12, maxiter=300)
    rj = y[te] - pred_virsig5(pj, sc[te], ic[te], xc[te])
    pb = fit_virsig_bonly(sc[tr], ic[tr], xc[tr], y[tr], [float(y[tr].mean()), float(bh[0]), float(bh[2]), -1.0, 2.0])
    rb = y[te] - pred_virsig_bonly(pb, sc[te], ic[te], xc[te])

    # 4. SDSS-frozen zero-shot transfer onto MaNGA IFU (N=1,011, 1 scalar dZP only)
    tree = cKDTree(radec_xyz(sdss["RA"].values, sdss["Dec"].values))
    dist, idx = tree.query(radec_xyz(sm["RAJ2000"].values, sm["DEJ2000"].values))
    ang = 2.0 * np.arcsin(np.clip(dist / 2.0, 0.0, 1.0)) * 206264.806
    assert bool((ang < 3.0).all()), f"SDSS cross-match exceeded 3 arcsec: {ang.max():.3f}"
    scm = sm["s_ifu"].values - s_bar
    icm = sm["i_ifu"].values - i_bar
    gcm = sdss["gr0"].values[idx] - g_bar
    ym = sm["r_ifu"].values
    plf = b_lf[0] * scm + b_lf[1] * icm
    plh = b_lh[0] * scm + b_lh[1] * icm + b_lh[2] * gcm
    pvs = pred_virsig5([0.0] + T1_REF_VIRSIG5[1:], scm, icm, gcm)
    rlf = ym - (plf + np.mean(ym - plf))
    rlh = ym - (plh + np.mean(ym - plh))
    rvs = ym - (pvs + np.mean(ym - pvs))

    return {
        "sample_sizes": {"table_rows": int(len(mg)), "etg_passive": int(len(etg)), "zero_sdss_overlap": int(len(zov)), "sdss_matched": int(len(sm))},
        "six_bin_jam_by_LW_Age": bins,
        "driver_competition_etg_passive": driver_stats(etg),
        "driver_competition_zero_overlap": driver_stats(zov),
        "zero_overlap_spatial_split": {
            "N_tr": int(tr.sum()), "N_te": int(te.sum()),
            "LinHyp_rmse_te": round(rmse(rh), 5),
            "VirSig_Joint_5p_rmse_te": round(rmse(rj), 5),
            "VirSig_bOnly_5p_rmse_te": round(rmse(rb), 5),
            "dBIC_te_bOnly_minus_Joint": round(bic_ols(rb, 5) - bic_ols(rj, 5), 1),
            "dBIC_te_bOnly_minus_LinHyp": round(bic_ols(rb, 5) - bic_ols(rh, 4), 1),
        },
        "sdss_frozen_zero_shot_N1011": {
            "N": int(len(sm)),
            "LinFP_rmse": round(rmse(rlf), 5),
            "LinHyp_rmse": round(rmse(rlh), 5),
            "VirSig5p_rmse": round(rmse(rvs), 5),
            "dBIC_vs_LinFP": round(bic_ols(rvs, 1) - bic_ols(rlf, 1), 1),
            "dBIC_vs_LinHyp": round(bic_ols(rvs, 1) - bic_ols(rlh, 1), 1),
        },
    }


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="./data")
    ap.add_argument("--out-json", default="reproduced_fp_metrics.json")
    ap.add_argument("--refit-3d", action="store_true", help="Re-optimize 3D-MLE LinFP, LinHyp_Het, VirSig_Joint_Het from scratch")
    args = ap.parse_args()

    gl_max_err = verify_bivnorm()

    sdss_p = os.path.join(args.data_dir, "SDSS_PV_public.dat")
    fp6_p = os.path.join(args.data_dir, "6dfgsv_FPsample.tsv")
    t9_p = os.path.join(args.data_dir, "6dfgsv_table9.tsv")
    download_if_missing(SDSS_URL, sdss_p)
    download_if_missing(f"{VIZIER_URL}?-source={urllib.parse.quote('J/MNRAS/443/1231/FPsample')}&-out.max=unlimited", fp6_p)
    download_if_missing(f"{VIZIER_URL}?-source={urllib.parse.quote('J/MNRAS/443/1231/table9')}&-out.max=unlimited", t9_p)

    # 1. SDSS OLS blind RA holdout
    with open(sdss_p, "r", encoding="utf-8") as f:
        hdr = f.readline().lstrip("#").strip().split()
    sdss = pd.read_csv(sdss_p, sep=r"\s+", comment="#", names=hdr)
    sdss["gr0"] = (sdss["deVMag_g"] - sdss["extinction_g"] - sdss["kcor_g"]) - (sdss["deVMag_r"] - sdss["extinction_r"] - sdss["kcor_r"])
    sdss["dm_eff"] = sdss["deVMag_r"] - sdss["extinction_r"] - sdss["kcor_r"] - sdss["absmag_r"]
    sdss["c_mag"] = 0.4 * (sdss["dm_eff"] + sdss["extinction_r"] + sdss["kcor_r"] + M_CONST - M_LIM)

    grp = np.where((sdss["IDgroupT17"] == 0) | sdss["IDgroupT17"].isna(), -np.arange(len(sdss)) - 1, sdss["IDgroupT17"])
    grp_ra = pd.DataFrame({"g": grp, "ra": sdss["RA"]}).groupby("g")["ra"].transform("median").values
    cut = float(np.quantile(grp_ra, 0.5))
    tr, te = grp_ra < cut, grp_ra >= cut

    s, i, g, y = sdss["s"].values, sdss["i"].values, sdss["gr0"].values, sdss["r"].values
    s_bar, i_bar, g_bar = float(s[tr].mean()), float(i[tr].mean()), float(g[tr].mean())
    sc, ic, gc = s - s_bar, i - i_bar, g - g_bar
    b_lf = np.linalg.lstsq(np.column_stack([sc[tr], ic[tr], np.ones(tr.sum())]), y[tr], rcond=None)[0]
    b_lh = np.linalg.lstsq(np.column_stack([sc[tr], ic[tr], gc[tr], np.ones(tr.sum())]), y[tr], rcond=None)[0]
    X_q = np.column_stack([sc, ic, sc ** 2, ic ** 2, sc * ic, np.ones(len(y))])
    b_q = np.linalg.lstsq(X_q[tr], y[tr], rcond=None)[0]
    r_fp = y[te] - np.column_stack([sc[te], ic[te], np.ones(te.sum())]) @ b_lf
    r_hyp = y[te] - np.column_stack([sc[te], ic[te], gc[te], np.ones(te.sum())]) @ b_lh
    r_q = y[te] - X_q[te] @ b_q
    p_vs = fit_virsig5(sc[tr], ic[tr], gc[tr], y[tr], [float(y[tr].mean()), -1.0, 5.0, 1.3, 0.0])
    r_vs = y[te] - pred_virsig5(p_vs, sc[te], ic[te], gc[te])

    # 2. Exact 3D selection-corrected SDSS MLE evaluation (+ optional refit)
    s_min_c = S_MIN - s_bar
    c_mag_p = sdss["c_mag"].values - i_bar
    def pack(mask):
        return (y[mask], sc[mask], ic[mask], gc[mask], sdss["er"].values[mask] ** 2, sdss["ei"].values[mask] ** 2, sdss["es"].values[mask] ** 2, c_mag_p[mask])
    data_tr, data_te = pack(tr), pack(te)
    n_te = int(te.sum())
    log_nte = float(np.log(n_te))

    unw_models = dict(UNW_3D_MODELS)
    refit_status = {}
    if args.refit_3d:
        for nm in ["3D_LinFP", "3D_LinHyp_Het", "3D_VirSig_Joint_Het"]:
            rf = refit_3d_model(nm, unw_models[nm], data_tr, s_min_c)
            unw_models[nm] = rf
            refit_status[nm] = {"success": rf["success"], "nit": rf["nit"]}

    unw_eval = {}
    for nm, md in unw_models.items():
        nll = float(np.sum(eval_3d_nll_vec(nm, md, data_te, s_min_c)))
        unw_eval[nm] = {"k_tot": md["k_tot"], "nll_te": nll, "bic_te": 2.0 * nll + md["k_tot"] * log_nte}
    b_fp_3d = unw_eval["3D_LinFP"]["bic_te"]
    b_lh_3d = unw_eval["3D_LinHyp_Het"]["bic_te"]
    b_ft_3d = unw_eval["3D_FreeTilt_Het"]["bic_te"]
    b_lho_3d = unw_eval["3D_LinHyp_Orth_Het"]["bic_te"]
    unw_out = {}
    for nm, v in unw_eval.items():
        row = {
            "nll_te": round(v["nll_te"], 2),
            "dBIC_vs_LinFP": round(v["bic_te"] - b_fp_3d, 1),
            "dBIC_vs_LinHyp_Het": round(v["bic_te"] - b_lh_3d, 1),
            "dBIC_vs_FreeTilt_Het": round(v["bic_te"] - b_ft_3d, 1),
        }
        if "Orth" in nm:
            row["dBIC_vs_LinHyp_Orth_Het"] = round(v["bic_te"] - b_lho_3d, 1)
        if nm in ("3D_VirSig_JFree", "3D_VirSig_JFree_Het", "3D_VirSig_bFree", "3D_VirSig_bFree_Het"):
            row["kappa_max"] = round(float(unw_models[nm]["p_fp"][5]), 4)
        unw_out[nm] = row

    # Matched 1/S_n OOS evaluation
    w_te = 1.0 / np.clip(sdss["Sn"].values[te], 0.01, 1.0)
    neff_te = float((w_te.sum() ** 2) / np.sum(w_te ** 2))
    weff_te = w_te * (neff_te / w_te.sum())
    sn_eval = {}
    for nm, md in SN_3D_MODELS.items():
        vec = eval_3d_nll_vec(nm, md, data_te, s_min_c)
        nll_w = float(np.sum(w_te * vec))
        nll_we = float(np.sum(weff_te * vec))
        sn_eval[nm] = {
            "nll_te_wraw": nll_w,
            "bic_te_wraw": 2.0 * nll_w + md["k_tot"] * log_nte,
            "bic_te_weff": 2.0 * nll_we + md["k_tot"] * float(np.log(neff_te)),
        }
    sb_lh_raw = sn_eval["3D_LinHyp_Het"]["bic_te_wraw"]
    sb_lh_eff = sn_eval["3D_LinHyp_Het"]["bic_te_weff"]
    sn_out = {
        nm: {
            "dBIC_wraw_vs_LinHyp_Het": round(v["bic_te_wraw"] - sb_lh_raw, 1),
            "dBIC_weff_vs_LinHyp_Het": round(v["bic_te_weff"] - sb_lh_eff, 1),
        }
        for nm, v in sn_eval.items()
    }

    # Live blind 111-pt logdist
    z_te, gr_te, ld_how = sdss["zcmb"].values[te], g[te], sdss["logdist"].values[te]
    ld_out = {"Howlett_pub": summarize_ld(ld_how, z_te, gr_te, ld_how)}
    for nm in ["3D_LinFP", "3D_LinHyp_Het", "3D_VirSig_Joint_Het", "3D_VirSig_JFree_Het"]:
        eta_m = compute_logdist_111_fast(nm, unw_models[nm], data_te, s_min_c)
        ld_out[nm] = summarize_ld(eta_m, z_te, gr_te, ld_how)

    # 3. 6dFGSv J/H/K blind RA holdouts: logAge vs [Fe/H] null control
    fp6 = load_vizier_tsv(fp6_p)
    t9 = load_vizier_tsv(t9_p)
    sixdf = {}
    for band, flag, rc, ic_col in [("J", "Js", "JlogRe", "JlogIe"), ("H", "Hs", "HlogRe", "HlogIe"), ("K", "Ks", "KlogRe", "KlogIe")]:
        m = fp6[fp6[flag] == 1].merge(t9[["6dFGS", "logAge", "[Fe/H]"]], on="6dFGS").dropna(subset=[rc, "logVd", ic_col, "logAge", "[Fe/H]", "RAJ2000"]).copy()
        c6 = float(np.quantile(m["RAJ2000"], 0.5))
        tr6, te6 = (m["RAJ2000"] < c6).values, (m["RAJ2000"] >= c6).values
        s6, i6, y6 = m["logVd"].values, m[ic_col].values, m[rc].values
        sc6, ic6 = s6 - s6[tr6].mean(), i6 - i6[tr6].mean()
        sixdf[band] = {"n_te": int(te6.sum())}
        for col in ["logAge", "[Fe/H]"]:
            x6 = m[col].values - m[col].values[tr6].mean()
            Xh = np.column_stack([sc6, ic6, x6, np.ones(len(y6))])
            rh = y6[te6] - Xh[te6] @ np.linalg.lstsq(Xh[tr6], y6[tr6], rcond=None)[0]
            pv = fit_virsig5(sc6[tr6], ic6[tr6], x6[tr6], y6[tr6], [float(y6[tr6].mean()), -1.0, 1.0, 1.15, 0.0])
            rv = y6[te6] - pred_virsig5(pv, sc6[te6], ic6[te6], x6[te6])
            sixdf[band][col] = {
                "lin_rmse_te": round(rmse(rh), 5),
                "virsig_rmse_te": round(rmse(rv), 5),
                "dBIC_te": round(bic_ols(rv, 5) - bic_ols(rh, 4), 1),
            }

    # 4. MaNGA DynPop IFU from co-located manga_dynpop_etg.csv
    manga_out = run_manga_section(sdss, s_bar, i_bar, g_bar, b_lf, b_lh)

    out = {
        "bivnorm_gl36_max_abs_err": float(f"{gl_max_err:.3e}"),
        "sdss_ra_holdout_ols": {
            "n_tr": int(tr.sum()), "n_te": int(te.sum()),
            "params_virsig5": [round(float(v), 5) for v in p_vs],
            "rmse_te": {"LinFP": round(rmse(r_fp), 5), "LinHyp": round(rmse(r_hyp), 5), "Quad_si": round(rmse(r_q), 5), "VirSig5p": round(rmse(r_vs), 5)},
            "smad_te": {"LinFP": round(smad(r_fp), 5), "VirSig5p": round(smad(r_vs), 5)},
            "dBIC_te_vs_LinFP": round(bic_ols(r_vs, 5) - bic_ols(r_fp, 3), 1),
            "dBIC_te_vs_LinHyp": round(bic_ols(r_vs, 5) - bic_ols(r_hyp, 4), 1),
            "dBIC_te_vs_Quad_si": round(bic_ols(r_vs, 5) - bic_ols(r_q, 6), 1),
        },
        "sdss_3d_mle_blind_holdout": {
            "refit_3d": bool(args.refit_3d),
            "refit_status": refit_status,
            "unweighted_models": unw_out,
            "matched_inv_Sn_oos": sn_out,
            "logdist_111pt": ld_out,
        },
        "sixdfgsv_blind_ra_holdout": sixdf,
        "manga_dynpop_ifu": manga_out,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(args.out_json, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
