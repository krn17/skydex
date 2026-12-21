#!/usr/bin/env python3
"""Turnkey 3-mission reproduction script for Track 3:
Thick-Disk Saturated [C/N]-[alpha/Fe] and Secondary-Clump Asteroseismic Delta-nu Law.

One command reproduces ALL three independent NASA space missions strictly zero-shot:
  1. Kepler APOKASC-3 New (auto-downloads APOKASC-2 & APOKASC-3 from VizieR CfA if absent)
  2. K2 GAP DR3 x APOGEE DR17 clean Q2 raw dnu-u (co-located k2_gap_apogee17_q2.csv, N=7,122)
  3. TESS SCVZ x APOGEE DR17 (co-located tess_scvz_apogee17.csv, N=2,351)

Usage:
  python3 findings/code/pysr-asteroseismic-cn-alpha-dnu-law/reproduce_auto.py --data-dir ./data
"""
from __future__ import annotations

import argparse
import json
import os
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import least_squares
from sklearn.linear_model import HuberRegressor, LinearRegression

NUM_SUN = 3076.0
DNU_SUN = 135.1416
TEFF_SUN = 5772.0
SEED = 42
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

# Frozen PySR complexity-9 constants discovered strictly on APOKASC-2 (N=6,425)
PYSR_L1_C1 = 0.45917884
PYSR_L1_A0 = 0.27758247


def download_vizier(source: str, out_path: str) -> None:
    if os.path.exists(out_path) and os.path.getsize(out_path) > 1024:
        return
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    url = f"{VIZIER_URL}?-source={urllib.parse.quote(source)}&-out.max=unlimited"
    print(f"Downloading {source} -> {out_path} ...", flush=True)
    urllib.request.urlretrieve(url, out_path)


def load_vizier_tsv(path: str) -> pd.DataFrame:
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#") and ln.strip()]
    hdr = [h.strip() for h in lines[0].split("\t")]
    rows = [ln.split("\t") for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=hdr)
    for c in df.columns:
        try:
            df[c] = pd.to_numeric(df[c].str.strip())
        except Exception:
            df[c] = df[c].str.strip()
    return df


def rmse(r) -> float:
    r = np.asarray(r, float)
    return float(np.sqrt(np.mean(r ** 2)))


def smad(r) -> float:
    r = np.asarray(r, float)
    return float(1.4826 * np.median(np.abs(r - np.median(r))))


def bic(r, k: int) -> float:
    r = np.asarray(r, float)
    n = len(r)
    return float(n * np.log(max(float(np.mean(r ** 2)), 1e-30)) + k * np.log(n))


def pct_delta(val: float, base: float) -> float:
    return round(100.0 * (val - base) / max(base, 1e-12), 2)


def prep_apokasc3(df: pd.DataFrame) -> pd.DataFrame:
    d = df[df["EvolSt"].isin(["RGB", "RC"]) & df["CatTab"].isin(["Gold", "Silver"])].copy()
    req = ["Numax", "DNu", "Teff", "[Fe/H]", "[a/Fe]", "[C/Fe]", "[N/Fe]"]
    d = d.dropna(subset=req)
    d = d[(d["Numax"] > 1.0) & (d["DNu"] > 0.1) & (d["Teff"] > 3500) & (d["Teff"] < 6000)]
    d = d[
        (d["[C/Fe]"].abs() < 2.0)
        & (d["[N/Fe]"].abs() < 2.0)
        & (d["[Fe/H]"].abs() < 2.5)
        & (d["[a/Fe]"].abs() < 1.0)
    ]
    d["ln"] = np.log10(d["Numax"].astype(float) / NUM_SUN)
    d["ld"] = np.log10(d["DNu"].astype(float) / DNU_SUN)
    d["lt"] = np.log10(d["Teff"].astype(float) / TEFF_SUN)
    d["feh"] = d["[Fe/H]"].astype(float)
    d["afe"] = d["[a/Fe]"].astype(float)
    d["cn"] = (d["[C/Fe]"] - d["[N/Fe]"]).astype(float)
    d["isrc"] = (d["EvolSt"] == "RC").astype(float)
    d["y_res"] = d["ld"] - 0.75 * d["ln"]
    return d.reset_index(drop=True)


def prep_k2_csv(csv_path: str) -> pd.DataFrame:
    d = pd.read_csv(csv_path)
    req = ["EPIC", "numax", "dnu_u", "teff_ap", "teff_epic", "feh", "afe", "cn", "ev_state"]
    assert list(d.columns) == req, f"Unexpected K2 CSV columns: {list(d.columns)}"
    assert d.notna().all().all(), "NaN found in K2 CSV"
    d["ln"] = np.log10(d["numax"].astype(float) / NUM_SUN)
    d["ld"] = np.log10(d["dnu_u"].astype(float) / DNU_SUN)
    d["lt"] = np.log10(d["teff_ap"].astype(float) / TEFF_SUN)
    d["lt_epic"] = np.log10(d["teff_epic"].astype(float) / TEFF_SUN)
    d["feh"] = d["feh"].astype(float)
    d["afe"] = d["afe"].astype(float)
    d["cn"] = d["cn"].astype(float)
    d["isrc"] = np.where(d["ev_state"] == "RC", 1.0, np.where(d["ev_state"] == "RGB", 0.0, np.nan))
    d["y_res"] = d["ld"] - 0.75 * d["ln"]
    return d.reset_index(drop=True)


def prep_tess_csv(csv_path: str) -> pd.DataFrame:
    d = pd.read_csv(csv_path)
    req = ["TIC", "numax", "dnu", "teff", "feh", "afe", "cn", "ev_state"]
    assert list(d.columns) == req, f"Unexpected TESS CSV columns: {list(d.columns)}"
    assert d.notna().all().all(), "NaN found in TESS CSV"
    d["ln"] = np.log10(d["numax"].astype(float) / NUM_SUN)
    d["ld"] = np.log10(d["dnu"].astype(float) / DNU_SUN)
    d["lt"] = np.log10(d["teff"].astype(float) / TEFF_SUN)
    d["feh"] = d["feh"].astype(float)
    d["afe"] = d["afe"].astype(float)
    d["cn"] = d["cn"].astype(float)
    d["y_res"] = d["ld"] - 0.75 * d["ln"]
    return d.reset_index(drop=True)


def pf_law1(p, d, lt_col="lt"):
    return p[0] * (d[lt_col].values + (p[1] - d["afe"].values) * d["cn"].values)


def pf_law1_hinge(p, d, lt_col="lt"):
    return p[0] * (d[lt_col].values + np.maximum(0.0, p[1] - d["afe"].values) * d["cn"].values)


def pf_step014(p, d, lt_col="lt"):
    c1, b_thin, b_thick = p
    slope = np.where(d["afe"].values < 0.14, b_thin, b_thick)
    return c1 * d[lt_col].values + slope * d["cn"].values


def pf_rc_ramp4(p, d, lt_col="lt"):
    return pf_law1(p[:2], d, lt_col=lt_col) + d["isrc"].values * (p[2] + p[3] * d["ln"].values)


def law1_frozen_pred(d, hinge=False, lt_col="lt"):
    mod = np.maximum(0.0, PYSR_L1_A0 - d["afe"].values) if hinge else (PYSR_L1_A0 - d["afe"].values)
    return 0.75 * d["ln"].values + PYSR_L1_C1 * (d[lt_col].values + mod * d["cn"].values)


def eval_univ_split(sub, m_st, m_add, m_l6, p_step, p_l1r, p_l1h):
    y = sub["ld"].values
    ln = sub["ln"].values
    r_st = y - m_st.predict(sub[["ln"]])
    r_add = y - (0.75 * ln + m_add.predict(sub[["cn", "afe", "lt"]]))
    r_s14 = y - (0.75 * ln + pf_step014(p_step, sub))
    r_l6 = y - m_l6.predict(sub[["ln", "lt", "feh", "afe", "cn"]])
    r_l1f = y - law1_frozen_pred(sub, hinge=False)
    r_l1fh = y - law1_frozen_pred(sub, hinge=True)
    r_l1r = y - (0.75 * ln + pf_law1(p_l1r, sub))
    r_l1h = y - (0.75 * ln + pf_law1_hinge(p_l1h, sub))
    return {
        "n": int(len(sub)),
        "Stello09_rmse_smad": [round(rmse(r_st), 5), round(smad(r_st), 5)],
        "Add4_rmse_smad": [round(rmse(r_add), 5), round(smad(r_add), 5)],
        "Step014_z0_rmse_smad": [round(rmse(r_s14), 5), round(smad(r_s14), 5)],
        "Full6_rmse_smad": [round(rmse(r_l6), 5), round(smad(r_l6), 5)],
        "Law1_frozen_2p_rmse_smad": [round(rmse(r_l1f), 5), round(smad(r_l1f), 5)],
        "Law1_frozen_hinge_2p_rmse_smad": [round(rmse(r_l1fh), 5), round(smad(r_l1fh), 5)],
        "Law1_refit_2p_rmse_smad": [round(rmse(r_l1r), 5), round(smad(r_l1r), 5)],
        "Law1_refit_hinge_2p_rmse_smad": [round(rmse(r_l1h), 5), round(smad(r_l1h), 5)],
        "Law1_frozen_pct_vs_Stello09": [pct_delta(rmse(r_l1f), rmse(r_st)), pct_delta(smad(r_l1f), smad(r_st))],
        "Law1_frozen_pct_vs_Full6": [pct_delta(rmse(r_l1f), rmse(r_l6)), pct_delta(smad(r_l1f), smad(r_l6))],
        "dBIC_Law1_frozen_vs_Stello09": round(bic(r_l1f, 2) - bic(r_st, 2), 1),
        "dBIC_Law1_frozen_vs_Add4": round(bic(r_l1f, 2) - bic(r_add, 4), 1),
        "dBIC_Law1_frozen_vs_Step014": round(bic(r_l1f, 2) - bic(r_s14, 3), 1),
        "dBIC_Law1_frozen_vs_Full6": round(bic(r_l1f, 2) - bic(r_l6, 6), 1),
        "dBIC_Law1_frozen_hinge_vs_Step014": round(bic(r_l1fh, 2) - bic(r_s14, 3), 1),
        "dBIC_Law1_refit_vs_Step014": round(bic(r_l1r, 2) - bic(r_s14, 3), 1),
        "dBIC_Law1_refit_hinge_vs_Step014": round(bic(r_l1h, 2) - bic(r_s14, 3), 1),
    }


def eval_es_split(sub, m_l7, p_rc4, lt_col="lt"):
    y = sub["ld"].values
    X7 = sub[["ln", lt_col, "feh", "afe", "cn", "isrc"]].rename(columns={lt_col: "lt"})
    r_l7 = y - m_l7.predict(X7)
    r_rc4 = y - (0.75 * sub["ln"].values + pf_rc_ramp4(p_rc4, sub, lt_col=lt_col))
    return {
        "n": int(len(sub)),
        "teff_col": lt_col,
        "Full7_rmse_smad": [round(rmse(r_l7), 5), round(smad(r_l7), 5)],
        "Law1_RC_ramp_4p_rmse_smad": [round(rmse(r_rc4), 5), round(smad(r_rc4), 5)],
        "RC4_pct_vs_Full7": [pct_delta(rmse(r_rc4), rmse(r_l7)), pct_delta(smad(r_rc4), smad(r_l7))],
        "dBIC_RC4_vs_Full7": round(bic(r_rc4, 4) - bic(r_l7, 7), 1),
    }


def ols_with_hc3(X: np.ndarray, y: np.ndarray):
    n, p = X.shape
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ (X.T @ y)
    r = y - X @ beta
    s2 = float(np.sum(r ** 2) / max(n - p, 1))
    se_ols = np.sqrt(np.diag(s2 * xtx_inv))
    h = np.sum((X @ xtx_inv) * X, axis=1)
    denom = np.maximum(1.0 - h, 1e-6)
    meat = X.T @ ((r / denom)[:, None] ** 2 * X)
    se_hc3 = np.sqrt(np.diag(xtx_inv @ meat @ xtx_inv))
    t_ols = beta / se_ols
    t_hc3 = beta / se_hc3
    df_ = max(n - p, 1)
    p_ols = 2.0 * stats.t.sf(np.abs(t_ols), df=df_)
    p_hc3 = 2.0 * stats.t.sf(np.abs(t_hc3), df=df_)
    return beta, t_ols, p_ols, t_hc3, p_hc3, h, r


def thin_disk_test(df: pd.DataFrame, thresh: float = 0.10, id_col: str | None = None) -> dict:
    s = df[df["afe"] < thresh].dropna(subset=["lt", "cn", "afe", "y_res"]).reset_index(drop=True)
    X = np.column_stack([np.ones(len(s)), s["lt"].values, s["cn"].values, s["afe"].values, s["afe"].values * s["cn"].values])
    y = s["y_res"].values
    beta, t_ols, p_ols, t_hc3, p_hc3, h, r = ols_with_hc3(X, y)
    hm = HuberRegressor(epsilon=1.35, max_iter=500).fit(X[:, 1:], y)
    imax = int(np.argmax(h))
    out = {
        "n_thin": int(len(s)),
        "b_afecn": round(float(beta[4]), 4),
        "t_ols": round(float(t_ols[4]), 2),
        "p_ols": float(f"{p_ols[4]:.3e}"),
        "t_hc3": round(float(t_hc3[4]), 2),
        "p_hc3": float(f"{p_hc3[4]:.3e}"),
        "huber_b_afecn": round(float(hm.coef_[3]), 4),
        "max_leverage_h_ii": round(float(h[imax]), 4),
        "max_leverage_resid": round(float(r[imax]), 4),
    }
    if id_col and id_col in s.columns:
        out["max_leverage_id"] = int(s.loc[imax, id_col])
    return out


def residual_feh_stats(df: pd.DataFrame) -> dict:
    r = df["ld"].values - law1_frozen_pred(df, hinge=False)
    feh = df["feh"].values
    return {
        "r_feh": round(float(np.corrcoef(feh, r)[0, 1]), 4),
        "slope_feh": round(float(np.polyfit(feh, r, 1)[0]), 4),
    }


def stratified_cn_permutation(df: pd.DataFrame, pred_yres_fn, n_perm: int = 200, seed: int = SEED, n_bins: int = 5) -> dict:
    rng = np.random.default_rng(seed)
    d = df.copy().reset_index(drop=True)
    b1 = pd.qcut(d["ln"].rank(method="first"), n_bins, labels=False)
    b2 = pd.qcut(d["lt"].rank(method="first"), n_bins, labels=False)
    b3 = pd.qcut(d["afe"].rank(method="first"), n_bins, labels=False)
    groups = [idx.to_numpy() for _, idx in d.groupby([b1, b2, b3]).groups.items() if len(idx) >= 2]
    y = d["y_res"].to_numpy(float)
    real_rmse = rmse(y - pred_yres_fn(d))
    cn_orig = d["cn"].to_numpy(float)
    perm_rmse = np.empty(n_perm)
    for i in range(n_perm):
        cn_p = cn_orig.copy()
        for g in groups:
            cn_p[g] = rng.permutation(cn_p[g])
        dp = d.copy()
        dp["cn"] = cn_p
        perm_rmse[i] = rmse(y - pred_yres_fn(dp))
    p_val = float((np.sum(perm_rmse <= real_rmse) + 1) / (n_perm + 1))
    return {
        "n": int(len(d)),
        "n_bins": int(len(groups)),
        "n_perm": int(n_perm),
        "real_rmse_yres": round(real_rmse, 5),
        "perm_rmse_mean": round(float(np.mean(perm_rmse)), 5),
        "perm_rmse_min": round(float(np.min(perm_rmse)), 5),
        "perm_rmse_std": round(float(np.std(perm_rmse)), 5),
        "empirical_p_rmse": round(p_val, 4),
    }


def alpha_partial_slopes(df: pd.DataFrame) -> list[dict]:
    bins = [(0.00, 0.04), (0.04, 0.08), (0.08, 0.12), (0.12, 0.16), (0.16, 0.22), (0.22, 0.28), (0.28, 0.50)]
    rows = []
    for lo, hi in bins:
        b = df[(df["afe"] >= lo) & (df["afe"] < hi)]
        if len(b) >= 40:
            m = LinearRegression().fit(b[["lt", "cn"]], b["y_res"])
            raw_sl = float(np.polyfit(b["cn"].values, b["y_res"].values, 1)[0])
            rows.append({
                "bin": [lo, hi],
                "n": int(len(b)),
                "median_afe": round(float(b["afe"].median()), 3),
                "partial_slope_cn": round(float(m.coef_[1]), 4),
                "raw_slope_cn": round(raw_sl, 4),
            })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Reproduce all 3 NASA mission metrics for the Track 3 asteroseismic law.")
    ap.add_argument("--data-dir", default="./data", help="Cache directory for VizieR APOKASC-2/3 downloads")
    ap.add_argument("--out-json", default="reproduced_astero_metrics.json", help="Output JSON summary path")
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    k2_csv = os.path.join(here, "k2_gap_apogee17_q2.csv")
    tess_csv = os.path.join(here, "tess_scvz_apogee17.csv")

    # --- 1. Kepler APOKASC-2 (train) & APOKASC-3 New (blind holdout) ---
    a2_p = os.path.join(args.data_dir, "apokasc2_t5.tsv")
    a3_t4_p = os.path.join(args.data_dir, "apokasc3_t4.tsv")
    a3_t5_p = os.path.join(args.data_dir, "apokasc3_t5.tsv")
    download_vizier("J/ApJS/239/32/table5", a2_p)
    download_vizier("J/ApJS/276/69/table4", a3_t4_p)
    download_vizier("J/ApJS/276/69/table5", a3_t5_p)

    a2 = load_vizier_tsv(a2_p)
    t4 = load_vizier_tsv(a3_t4_p)
    t5 = load_vizier_tsv(a3_t5_p)
    t4 = t4.loc[:, ~t4.columns.duplicated()].copy()
    t5 = t5.loc[:, ~t5.columns.duplicated()].copy()
    if "[C/Fe]" not in t4.columns or "[N/Fe]" not in t4.columns:
        c_cols = ["KIC"] + [c for c in ["[C/Fe]17", "[N/Fe]17"] if c in t5.columns]
        t4 = t4.drop(columns=[c for c in ["[C/Fe]", "[N/Fe]"] if c in t4.columns], errors="ignore")
        a3 = t4.merge(t5[c_cols], on="KIC", how="left").rename(columns={"[C/Fe]17": "[C/Fe]", "[N/Fe]17": "[N/Fe]"})
    else:
        a3 = t4

    a2_kic = set(a2["KIC"].dropna().astype(int))
    tr = prep_apokasc3(a3[a3["KIC"].isin(a2_kic)])
    te_a3 = prep_apokasc3(a3[~a3["KIC"].isin(a2_kic)])
    kic_overlap = int(len(set(tr["KIC"].astype(int)) & set(te_a3["KIC"].astype(int))))
    assert kic_overlap == 0, f"KIC overlap detected: {kic_overlap}"

    # Fit ALL baselines & companion laws strictly on APOKASC-2 (zero test peeking)
    m_st = LinearRegression().fit(tr[["ln"]], tr["ld"])
    m_add = LinearRegression().fit(tr[["cn", "afe", "lt"]], tr["y_res"])
    m_l6 = LinearRegression().fit(tr[["ln", "lt", "feh", "afe", "cn"]], tr["ld"])
    m_l7 = LinearRegression().fit(tr[["ln", "lt", "feh", "afe", "cn", "isrc"]], tr["ld"])
    p_step = least_squares(lambda p: tr["y_res"].values - pf_step014(p, tr), [0.43, 0.13, 0.02], max_nfev=2000).x
    p_l1r = least_squares(lambda p: tr["y_res"].values - pf_law1(p, tr), [0.43, 0.31], max_nfev=2000).x
    p_l1h = least_squares(lambda p: tr["y_res"].values - pf_law1_hinge(p, tr), [0.43, 0.30], max_nfev=2000).x
    p_rc4 = least_squares(lambda p: tr["y_res"].values - pf_rc_ramp4(p, tr), [0.48, 0.26, -0.15, -0.08], max_nfev=2000).x
    rc_pivot_uHz = float(NUM_SUN * 10.0 ** (-p_rc4[2] / p_rc4[3]))

    a3_splits = {}
    for nm, sub in [
        ("A3new_All", te_a3),
        ("A3new_Gold", te_a3[te_a3["CatTab"] == "Gold"]),
        ("A3new_RC", te_a3[te_a3["isrc"] == 1]),
    ]:
        entry = eval_univ_split(sub, m_st, m_add, m_l6, p_step, p_l1r, p_l1h)
        entry["state_aware"] = eval_es_split(sub, m_l7, p_rc4, lt_col="lt")
        a3_splits[nm] = entry

    # --- 2. K2 GAP DR3 x APOGEE DR17 clean Q2 raw dnu-u ---
    k2 = prep_k2_csv(k2_csv)
    assert len(k2) == 7122, f"Expected 7,122 K2 rows, got {len(k2)}"
    k2_rgbrc = k2[k2["ev_state"].isin(["RGB", "RC"])].copy()
    k2_rgb = k2[k2["ev_state"] == "RGB"].copy()
    k2_rc = k2[k2["ev_state"] == "RC"].copy()
    assert len(k2_rgbrc) == 6063 and len(k2_rc) == 2067

    k2_splits = {
        "K2_Q2_All": eval_univ_split(k2, m_st, m_add, m_l6, p_step, p_l1r, p_l1h),
        "K2_Q2_RGB": eval_univ_split(k2_rgb, m_st, m_add, m_l6, p_step, p_l1r, p_l1h),
        "K2_Q2_RC": eval_univ_split(k2_rc, m_st, m_add, m_l6, p_step, p_l1r, p_l1h),
    }

    # Functional-form check refitting directly on K2 (unclamped Law1 vs Step_014 vs hinged Law1)
    ok_l1 = least_squares(lambda p: k2["y_res"].values - pf_law1(p, k2), [0.43, 0.31], max_nfev=2000).x
    ok_h = least_squares(lambda p: k2["y_res"].values - pf_law1_hinge(p, k2), [0.43, 0.30], max_nfev=2000).x
    ok_st = least_squares(lambda p: k2["y_res"].values - pf_step014(p, k2), [0.43, 0.13, 0.02], max_nfev=2000).x
    ok_rc_l1 = least_squares(lambda p: k2_rgbrc["y_res"].values - pf_law1(p, k2_rgbrc), [0.43, 0.31], max_nfev=2000).x
    ok_rc_st = least_squares(lambda p: k2_rgbrc["y_res"].values - pf_step014(p, k2_rgbrc), [0.43, 0.13, 0.02], max_nfev=2000).x
    k2_refit_step_chk = {
        "dBIC_refit_Law1_minus_Step014_All": round(
            bic(k2["y_res"].values - pf_law1(ok_l1, k2), 2) - bic(k2["y_res"].values - pf_step014(ok_st, k2), 3), 1
        ),
        "dBIC_refit_Law1_hinge_minus_Step014_All": round(
            bic(k2["y_res"].values - pf_law1_hinge(ok_h, k2), 2) - bic(k2["y_res"].values - pf_step014(ok_st, k2), 3), 1
        ),
        "dBIC_refit_Law1_minus_Step014_RGBRC": round(
            bic(k2_rgbrc["y_res"].values - pf_law1(ok_rc_l1, k2_rgbrc), 2)
            - bic(k2_rgbrc["y_res"].values - pf_step014(ok_rc_st, k2_rgbrc), 3),
            1,
        ),
    }

    k2_state_aware = {
        "K2_RGBRC_teff_ap": eval_es_split(k2_rgbrc, m_l7, p_rc4, lt_col="lt"),
        "K2_RC_teff_ap": eval_es_split(k2_rc, m_l7, p_rc4, lt_col="lt"),
        "K2_RGBRC_teff_epic": eval_es_split(k2_rgbrc, m_l7, p_rc4, lt_col="lt_epic"),
        "K2_RC_teff_epic": eval_es_split(k2_rc, m_l7, p_rc4, lt_col="lt_epic"),
    }

    k2_thin = {
        "unfiltered_afe_lt_010": thin_disk_test(k2, thresh=0.10, id_col="EPIC"),
        "ex4_afe_ge_m005": thin_disk_test(k2[k2["afe"] >= -0.05], thresh=0.10, id_col="EPIC"),
        "K2_RGB": thin_disk_test(k2_rgb, thresh=0.10, id_col="EPIC"),
        "K2_RC": thin_disk_test(k2_rc, thresh=0.10, id_col="EPIC"),
    }
    k2_perm_refit = stratified_cn_permutation(k2, lambda d: pf_law1(p_l1r, d), n_perm=200, seed=SEED)
    k2_perm_frozen = stratified_cn_permutation(
        k2, lambda d: PYSR_L1_C1 * (d["lt"].values + (PYSR_L1_A0 - d["afe"].values) * d["cn"].values), n_perm=200, seed=SEED
    )

    # --- 3. TESS SCVZ x APOGEE DR17 ---
    tess = prep_tess_csv(tess_csv)
    assert len(tess) == 2351, f"Expected 2,351 TESS rows, got {len(tess)}"
    tess_all = eval_univ_split(tess, m_st, m_add, m_l6, p_step, p_l1r, p_l1h)
    tess_l1_rmse = rmse(tess["ld"].values - law1_frozen_pred(tess, hinge=False))
    tess_l1_smad = smad(tess["ld"].values - law1_frozen_pred(tess, hinge=False))
    a2_l1_rmse = rmse(tr["ld"].values - law1_frozen_pred(tr, hinge=False))
    a2_l1_smad = smad(tr["ld"].values - law1_frozen_pred(tr, hinge=False))
    a3g_l1_rmse = rmse(
        te_a3[te_a3["CatTab"] == "Gold"]["ld"].values
        - law1_frozen_pred(te_a3[te_a3["CatTab"] == "Gold"], hinge=False)
    )

    results = {
        "solar_constants": {"numax_sun_uHz": NUM_SUN, "dnu_sun_uHz": DNU_SUN, "teff_sun_K": TEFF_SUN},
        "frozen_pysr_law1_params": {"c1": PYSR_L1_C1, "alpha0": PYSR_L1_A0},
        "kepler": {
            "n_train_a2": int(len(tr)),
            "n_a3new": int(len(te_a3)),
            "n_a3new_gold": int((te_a3["CatTab"] == "Gold").sum()),
            "n_a3new_rc": int((te_a3["isrc"] == 1).sum()),
            "kic_overlap": kic_overlap,
            "apokasc2_fitted_params": {
                "Law1_2p_refit": [round(float(x), 6) for x in p_l1r],
                "Law1_hinge_2p": [round(float(x), 6) for x in p_l1h],
                "Step_014_z0": [round(float(x), 6) for x in p_step],
                "Law1_RC_ramp_4p": [round(float(x), 6) for x in p_rc4],
                "rc_ramp_pivot_log_offset": round(float(-p_rc4[2] / p_rc4[3]), 4),
                "rc_ramp_pivot_uHz": round(rc_pivot_uHz, 2),
            },
            "splits": a3_splits,
            "thin_disk_afecn": thin_disk_test(te_a3, thresh=0.10, id_col="KIC"),
            "residual_feh_Law1_frozen": residual_feh_stats(te_a3),
        },
        "k2": {
            "csv_file": os.path.basename(k2_csv),
            "n_q2": int(len(k2)),
            "n_rgbrc": int(len(k2_rgbrc)),
            "n_rgb": int(len(k2_rgb)),
            "n_rc": int(len(k2_rc)),
            "n_agb": int((k2["ev_state"] == "RGB/AGB").sum()),
            "splits": k2_splits,
            "k2_refit_vs_step014": k2_refit_step_chk,
            "state_aware": k2_state_aware,
            "alpha_partial_slopes": alpha_partial_slopes(k2),
            "thin_disk_afecn": k2_thin,
            "stratified_cn_permutation_5x5x5": {
                "Law1_2p_refit": k2_perm_refit,
                "Law1_2p_frozen": k2_perm_frozen,
            },
            "residual_feh_Law1_frozen": residual_feh_stats(k2),
        },
        "tess": {
            "csv_file": os.path.basename(tess_csv),
            "n_all": int(len(tess)),
            "frac_numax_20_50_pct": round(100.0 * float(((tess["numax"] >= 20) & (tess["numax"] <= 50)).mean()), 1),
            "frac_numax_20_60_pct": round(100.0 * float(((tess["numax"] >= 20) & (tess["numax"] <= 60)).mean()), 1),
            "rmse_ratio_vs_a3new_gold": round(tess_l1_rmse / a3g_l1_rmse, 2),
            "rmse_ratio_vs_a2_train": round(tess_l1_rmse / a2_l1_rmse, 2),
            "smad_ratio_vs_a2_train": round(tess_l1_smad / a2_l1_smad, 2),
            "splits": {"TESS_ALL": tess_all},
            "thin_disk_afecn": thin_disk_test(tess, thresh=0.10, id_col="TIC"),
            "residual_feh_Law1_frozen": residual_feh_stats(tess),
        },
    }

    out_dir = os.path.dirname(os.path.abspath(args.out_json))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
