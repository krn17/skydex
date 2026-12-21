"""
Hostile Contrarian Falsification Script 1 — Track 3 Asteroseismology Law 1
H0 = False: Law 1 is a thin/thick-disk step mixture, RGB/RC proxy, outlier fluke,
or inferior to simpler step/linear baselines until proven otherwise on raw disk data.

Strictly loads RAW files from track3_asteroseismology/data/ (zero pickle caches).
Writes JSON results to epistemic_audit/contrarian_claim1_astero.json.
"""
import json
import os
import warnings
warnings.filterwarnings("ignore")

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
from sklearn.metrics import roc_auc_score

T3_DATA = "./data"
OUT_JSON = "./contrarian_claim1_astero.json"
NUM_SUN = 3076.0
DNU_SUN = 135.1416
TEFF_SUN = 5772.0
C1_FRZ = 0.45917884
A0_FRZ = 0.27758247
SEED = 20261221


def read_vizier_raw(path, id_cols=("KIC", "EPIC", "TIC", "GaiaDR2", "Out")):
    skip = 0
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                skip += 1
            else:
                cols = [c.strip() for c in line.rstrip("\n").split("\t")]
                break
    df = pd.read_csv(
        path, sep="\t", skiprows=skip + 3, names=cols,
        comment="#", dtype=str, na_values=["", " "], keep_default_na=True,
        on_bad_lines="skip", low_memory=False
    )
    while len(df) > 0:
        first = str(df.iloc[0, 0]).strip()
        if set(first).issubset({"-", ""}) or (cols[0] in id_cols and not first.isdigit()):
            df = df.iloc[1:].reset_index(drop=True)
        else:
            break
    return df


def to_num(df, cols=None, exclude=()):
    target_cols = cols if cols is not None else [c for c in df.columns if c not in exclude]
    for c in target_cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def rmse(r):
    r = np.asarray(r, float)
    return float(np.sqrt(np.mean(r ** 2)))


def smad(r):
    r = np.asarray(r, float)
    return float(1.4826 * np.median(np.abs(r - np.median(r))))


def bic_gauss(r, k):
    r = np.asarray(r, float)
    n = len(r)
    rss = max(float(np.sum(r ** 2)), 1e-30)
    return float(n * np.log(rss / n) + k * np.log(n))


def ols_fit(X, y, intercept=True):
    A = np.column_stack([np.ones(len(X)), X]) if intercept else X
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    return b


def ols_pred(X, b, intercept=True):
    A = np.column_stack([np.ones(len(X)), X]) if intercept else X
    return A @ b


def ols_tstats(X, y):
    A = np.column_stack([np.ones(len(X)), X])
    n, p = A.shape
    b, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    r = y - A @ b
    s2 = float(np.sum(r ** 2)) / max(n - p, 1)
    cov = s2 * np.linalg.pinv(A.T @ A)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    t = b / se
    pval = 2.0 * stats.t.sf(np.abs(t), df=max(n - p, 1))
    return b, se, t, pval, r


def paired_boot(y, p_cand, p_base, k_cand, k_base, n_boot=400, seed=SEED):
    rng = np.random.default_rng(seed)
    rc = np.asarray(y - p_cand, float)
    rb = np.asarray(y - p_base, float)
    n = len(y)
    dr = np.empty(n_boot)
    ds = np.empty(n_boot)
    chunk = 100
    for s0 in range(0, n_boot, chunk):
        s1 = min(s0 + chunk, n_boot)
        idx = rng.integers(0, n, size=(s1 - s0, n))
        rci, rbi = rc[idx], rb[idx]
        dr[s0:s1] = np.sqrt(np.mean(rci ** 2, axis=1)) - np.sqrt(np.mean(rbi ** 2, axis=1))
        ds[s0:s1] = 1.4826 * (
            np.median(np.abs(rci - np.median(rci, axis=1, keepdims=True)), axis=1)
            - np.median(np.abs(rbi - np.median(rbi, axis=1, keepdims=True)), axis=1)
        )
    d_rmse = rmse(rc) - rmse(rb)
    d_smad = smad(rc) - smad(rb)
    d_bic = bic_gauss(rc, k_cand) - bic_gauss(rb, k_base)
    p_one = float((np.sum(dr >= 0) + 1) / (n_boot + 1)) if d_rmse < 0 else float((np.sum(dr <= 0) + 1) / (n_boot + 1))
    return {
        "dRMSE": float(d_rmse),
        "dRMSE_ci95": [float(np.percentile(dr, 2.5)), float(np.percentile(dr, 97.5))],
        "dsMAD": float(d_smad),
        "dsMAD_ci95": [float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))],
        "dBIC": float(d_bic),
        "p_boot_1s": p_one,
    }


def prep_a3(df):
    d = df[df["EvolSt"].isin(["RGB", "RC"]) & df["CatTab"].isin(["Gold", "Silver"])].copy()
    d = d.dropna(subset=["Numax", "DNu", "Teff", "[Fe/H]", "[a/Fe]", "[C/Fe]", "[N/Fe]"])
    d = d[(d["Numax"] > 1.0) & (d["DNu"] > 0.1) & (d["Teff"] > 3500) & (d["Teff"] < 6000)]
    d = d[(d["[C/Fe]"].abs() < 2.0) & (d["[N/Fe]"].abs() < 2.0) & (d["[Fe/H]"].abs() < 2.5) & (d["[a/Fe]"].abs() < 1.0)]
    d["lnumax"] = np.log10(d["Numax"] / NUM_SUN)
    d["ldnu"] = np.log10(d["DNu"] / DNU_SUN)
    d["lteff"] = np.log10(d["Teff"] / TEFF_SUN)
    d["feh"] = d["[Fe/H]"].astype(float)
    d["afe"] = d["[a/Fe]"].astype(float)
    d["cn"] = (d["[C/Fe]"] - d["[N/Fe]"]).astype(float)
    d["isrc"] = (d["EvolSt"] == "RC").astype(float)
    d["y_res"] = d["ldnu"] - 0.75 * d["lnumax"]
    return d.reset_index(drop=True)


def law1_pred(df, c1=C1_FRZ, a0=A0_FRZ):
    return 0.75 * df["lnumax"].values + c1 * (df["lteff"].values + (a0 - df["afe"].values) * df["cn"].values)


def fit_law1(df):
    # Exact global optimum! c1*(lt + (a0 - afe)*cn) = c1*(lt - afe*cn) + (c1*a0)*cn
    lt = df["lteff"].values
    afe = df["afe"].values
    cn = df["cn"].values
    X = np.column_stack([lt - afe * cn, cn])
    b = np.linalg.lstsq(X, df["y_res"].values, rcond=None)[0]
    c1 = float(b[0])
    a0 = float(b[1] / b[0]) if abs(b[0]) > 1e-12 else 0.0
    return c1, a0


def fit_step_model(df, thr, with_int=False):
    ind = (df["afe"].values > thr).astype(float)
    cn = df["cn"].values
    lt = df["lteff"].values
    if with_int:
        X = np.column_stack([lt, (1.0 - ind) * cn, ind * cn, ind])
        b = ols_fit(X, df["y_res"].values, intercept=False)
        return b, 4
    X = np.column_stack([lt, (1.0 - ind) * cn, ind * cn])
    b = ols_fit(X, df["y_res"].values, intercept=False)
    return b, 3


def pred_step_model(df, b, thr, with_int=False):
    ind = (df["afe"].values > thr).astype(float)
    cn = df["cn"].values
    lt = df["lteff"].values
    if with_int:
        X = np.column_stack([lt, (1.0 - ind) * cn, ind * cn, ind])
    else:
        X = np.column_stack([lt, (1.0 - ind) * cn, ind * cn])
    return 0.75 * df["lnumax"].values + X @ b


def stratified_perm_cn(df, rng, n_bins=5):
    cn = df["cn"].values.copy()
    b1 = pd.qcut(df["lnumax"], n_bins, labels=False, duplicates="drop").to_numpy()
    b2 = pd.qcut(df["lteff"], n_bins, labels=False, duplicates="drop").to_numpy()
    b3 = pd.qcut(df["afe"], n_bins, labels=False, duplicates="drop").to_numpy()
    keys = b1 * 100 + b2 * 10 + b3
    n_moved = 0
    for k in np.unique(keys):
        idx = np.where(keys == k)[0]
        if len(idx) >= 2:
            old = cn[idx].copy()
            cn[idx] = rng.permutation(old)
            n_moved += int(len(idx))
    return cn, n_moved / len(cn)


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    def to_xyz(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
    tree = cKDTree(to_xyz(ra2, dec2))
    dists, _ = tree.query(to_xyz(ra1, dec1), k=1)
    ang = 2.0 * np.arcsin(np.clip(dists / 2.0, 0.0, 1.0))
    return np.rad2deg(ang) * 3600.0


def main():
    out = {}

    # === 0. RAW DATA LOAD (ZERO PICKLES) ===
    a2 = to_num(read_vizier_raw(f"{T3_DATA}/apokasc2_t5.tsv"), cols=["KIC"])
    a3t4 = to_num(
        read_vizier_raw(f"{T3_DATA}/apokasc3_t4.tsv"),
        cols=["KIC", "Numax", "DNu", "Teff", "[Fe/H]", "[a/Fe]", "[C/Fe]", "[N/Fe]", "GaiaDR3", "_RA", "_DE"],
    )
    a3t4["EvolSt"] = a3t4["EvolSt"].astype(str).str.strip()
    a3t4["CatTab"] = a3t4["CatTab"].astype(str).str.strip()
    a3t4["2MASS"] = a3t4["2MASS"].astype(str).str.strip()
    a3t5 = to_num(read_vizier_raw(f"{T3_DATA}/apokasc3_t5.tsv"), cols=["KIC", "plx", "RG17", "RGGH", "fDNuSH"])
    ga3 = pd.read_csv(f"{T3_DATA}/gaia_dr3_apokasc3.csv")
    a3 = a3t4.merge(a3t5[["KIC", "plx", "RG17", "RGGH", "fDNuSH"]], on="KIC", how="left").merge(
        ga3[["source_id", "parallax", "ruwe"]], left_on="GaiaDR3", right_on="source_id", how="left"
    )

    tm21 = to_num(
        read_vizier_raw(f"{T3_DATA}/tess_m21.tsv"),
        cols=["TIC", "Nsec", "RA_ICRS", "DE_ICRS", "numaxmean", "dnumean", "GaiaDR2"],
    )
    ap17 = to_num(
        read_vizier_raw(f"{T3_DATA}/apogee_dr17_scvz.tsv"),
        cols=["RAJ2000", "DEJ2000", "Teff", "[Fe/H]", "[a/M]", "[C/Fe]", "[N/Fe]", "SNR", "GaiaEDR3"],
    )
    ap17["APOGEE"] = ap17["APOGEE"].astype(str).str.strip()
    gt = pd.read_csv(f"{T3_DATA}/gaia_dr3_tess_apogee17.csv")
    n_tm_dup = int(tm21["TIC"].dropna().duplicated().sum())
    n_ap_dup = int(ap17["APOGEE"].dropna().duplicated().sum())
    # Deduplicate APOGEE DR17 by highest SNR, then coordinate crossmatch (< 1.5 arcsec)
    tm_clean = tm21.dropna(subset=["RA_ICRS", "DE_ICRS"]).reset_index(drop=True)
    ap_clean = ap17.dropna(subset=["RAJ2000", "DEJ2000"]).sort_values("SNR", ascending=False).drop_duplicates("APOGEE").reset_index(drop=True)
    def _xyz(ra, dec):
        r, d = np.deg2rad(ra), np.deg2rad(dec)
        return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
    tree_ap = cKDTree(_xyz(ap_clean["RAJ2000"].values, ap_clean["DEJ2000"].values))
    d_nn, idx_nn = tree_ap.query(_xyz(tm_clean["RA_ICRS"].values, tm_clean["DE_ICRS"].values), k=1)
    ang_nn = np.rad2deg(2.0 * np.arcsin(np.clip(d_nn / 2.0, 0.0, 1.0))) * 3600.0
    d_sh, _ = tree_ap.query(_xyz(tm_clean["RA_ICRS"].values + 1.0, tm_clean["DE_ICRS"].values), k=1)
    n_false_1deg = int((np.rad2deg(2.0 * np.arcsin(np.clip(d_sh / 2.0, 0.0, 1.0))) * 3600.0 < 1.5).sum())
    m_rad = ang_nn < 1.5
    tm_m = tm_clean.loc[m_rad].reset_index(drop=True)
    ap_m = ap_clean.iloc[idx_nn[m_rad]].reset_index(drop=True)
    ap_m["APOGEE_key"] = ap_m["APOGEE"]
    ap_m = ap_m.drop(columns=["APOGEE"])
    ta = pd.concat([tm_m, ap_m], axis=1)
    ta["match_sep_arcsec"] = ang_nn[m_rad]
    ta["GaiaEDR3_str"] = ta["GaiaEDR3"].apply(lambda x: str(int(x)) if pd.notna(x) else "")
    gt["sid_str"] = gt["source_id"].astype(str).str.strip()
    ta = ta.merge(gt[["sid_str", "source_id"]], left_on="GaiaEDR3_str", right_on="sid_str", how="left")

    # Sentinel counts BEFORE filtering
    sent_a3 = {c: int((a3[c].dropna().abs() > 100).sum()) for c in ["[Fe/H]", "[a/Fe]", "[C/Fe]", "[N/Fe]"]}
    sent_a3["Teff_bad"] = int(((a3["Teff"] < 1000) | (a3["Teff"] > 20000)).sum())
    sent_ta = {c: int((ta[c].dropna().abs() > 100).sum()) for c in ["[Fe/H]", "[a/M]", "[C/Fe]", "[N/Fe]"]}

    a2_kic = set(a2["KIC"].dropna().astype(int))
    tr = prep_a3(a3[a3["KIC"].isin(a2_kic)])
    te_a3n = prep_a3(a3[~a3["KIC"].isin(a2_kic)])
    te_gold = te_a3n[te_a3n["CatTab"] == "Gold"].copy().reset_index(drop=True)
    te_rgb = te_a3n[te_a3n["isrc"] == 0].copy().reset_index(drop=True)
    te_rc = te_a3n[te_a3n["isrc"] == 1].copy().reset_index(drop=True)
    te_gold_rgb = te_gold[te_gold["isrc"] == 0].copy().reset_index(drop=True)
    te_gold_rc = te_gold[te_gold["isrc"] == 1].copy().reset_index(drop=True)

    # TESS raw filter matching track3
    te_tess = ta[(ta["numaxmean"] > 1.0) & (ta["dnumean"] > 0.1) & (ta["Teff"] > 3500) & (ta["Teff"] < 6000) & (ta["SNR"] > 50)].dropna(
        subset=["[C/Fe]", "[N/Fe]", "[a/M]", "[Fe/H]"]
    ).copy()
    te_tess = te_tess[(te_tess["[C/Fe]"].abs() < 2.0) & (te_tess["[N/Fe]"].abs() < 2.0) & (te_tess["[Fe/H]"].abs() < 2.5) & (te_tess["[a/M]"].abs() < 1.0)]
    te_tess["lnumax"] = np.log10(te_tess["numaxmean"] / NUM_SUN)
    te_tess["ldnu"] = np.log10(te_tess["dnumean"] / DNU_SUN)
    te_tess["lteff"] = np.log10(te_tess["Teff"] / TEFF_SUN)
    te_tess["feh"] = te_tess["[Fe/H]"].astype(float)
    te_tess["afe"] = te_tess["[a/M]"].astype(float)
    te_tess["cn"] = (te_tess["[C/Fe]"] - te_tess["[N/Fe]"]).astype(float)
    te_tess["y_res"] = te_tess["ldnu"] - 0.75 * te_tess["lnumax"]
    te_tess = te_tess.reset_index(drop=True)
    te_tess18 = te_tess[te_tess["numaxmean"] >= 18.0].copy().reset_index(drop=True)

    # === ATTACK 5: EXACT RAW DATA RE-VERIFICATION ===
    ov_kic = len(set(tr["KIC"].astype(int)) & set(te_a3n["KIC"].astype(int)))
    ov_2m = len(set(tr["2MASS"].dropna().astype(str)) & set(te_a3n["2MASS"].dropna().astype(str)))
    ov_gaia_a2_a3n = len(set(tr["GaiaDR3"].dropna().astype(int)) & set(te_a3n["GaiaDR3"].dropna().astype(int)))
    ov_gaia_a3_tess = len(set(a3["GaiaDR3"].dropna().astype(int)) & set(te_tess["source_id"].dropna().astype(int)))
    ov_ap_tess = len(set(a3["2MASS"].dropna().astype(str)) & set(te_tess["APOGEE_key"].str.lstrip("2M").astype(str)))
    dup_tess_tic = int(te_tess["TIC"].duplicated().sum())
    dup_tess_ap = int(te_tess["APOGEE_key"].duplicated().sum())
    # Coordinate crossmatch (< 2 arcsec) between tr and te_a3n (sampled fast via RA/Dec box)
    ang_a2_a3n = ang_sep_arcsec(te_a3n["_RA"].values, te_a3n["_DE"].values, tr["_RA"].values, tr["_DE"].values)
    n_coord_2as = int((ang_a2_a3n < 2.0).sum())
    # Raw DNu vs fDNu sanity: verify DNu is NOT already multiplied by fDNu
    med_dnu_ratio_kb = float(np.median(10 ** (te_a3n["ldnu"] - 0.75 * te_a3n["lnumax"] - 0.375 * te_a3n["lteff"])))
    out["attack5_raw_audit"] = {
        "N_tr_A2KIC": int(len(tr)), "N_A3new": int(len(te_a3n)), "N_A3new_Gold": int(len(te_gold)),
        "N_A3new_RGB": int(len(te_rgb)), "N_A3new_RC": int(len(te_rc)),
        "N_TESS_raw_join": int(len(te_tess)), "N_TESS_ge18": int(len(te_tess18)),
        "n_tm21_APOGEE_dups": n_tm_dup, "n_ap17_APOGEE_dups": n_ap_dup,
        "dup_tess_TIC": dup_tess_tic, "dup_tess_APOGEE": dup_tess_ap,
        "overlap_KIC_tr_A3new": ov_kic, "overlap_2MASS_tr_A3new": ov_2m,
        "overlap_GaiaDR3_tr_A3new": ov_gaia_a2_a3n, "coord_lt2arcsec_tr_A3new": n_coord_2as,
        "overlap_GaiaDR3_A3_TESS": ov_gaia_a3_tess, "overlap_2MASS_A3_TESS": ov_ap_tess,
        "sentinels_raw_a3": sent_a3, "sentinels_raw_ta": sent_ta,
        "sentinels_post_filter_abs_ge2": int(((tr[["[C/Fe]", "[N/Fe]"]].abs() >= 2).any(axis=1).sum()) + ((te_a3n[["[C/Fe]", "[N/Fe]"]].abs() >= 2).any(axis=1).sum())),
        "tess_coord_false_match_1deg_shift": n_false_1deg,
        "tess_match_sep_med_p99_arcsec": [float(ta["match_sep_arcsec"].median()), float(ta["match_sep_arcsec"].quantile(0.99))],
        "med_DNu_KB95_ratio_raw_check": med_dnu_ratio_kb,
        "min_ang_sep_a2_a3n_arcsec": float(ang_a2_a3n.min()),
    }

    # Check K2 dnu-u vs dnu-c just to verify we know what raw column is contaminated
    k2t2 = to_num(read_vizier_raw(f"{T3_DATA}/k2gap_t2.tsv"), cols=["dnu-c", "dnu-u", "XSharma"]).dropna(subset=["dnu-c", "dnu-u", "XSharma"])
    out["attack5_raw_audit"]["k2_dnuc_over_dnuu_corr_XSharma"] = float(np.corrcoef(k2t2["dnu-c"] / k2t2["dnu-u"], k2t2["XSharma"])[0, 1])

    # === FIT ALL CANDIDATE & STEP MODELS ON APOKASC-2 TRAIN ===
    c1_fit, a0_fit = fit_law1(tr)
    b_step014, _ = fit_step_model(tr, 0.14, with_int=False)
    b_step014i, _ = fit_step_model(tr, 0.14, with_int=True)
    # Optimal threshold search on train only
    best_thr, best_sse, best_bopt = 0.14, np.inf, None
    for thr in np.linspace(0.06, 0.24, 37):
        bt, _ = fit_step_model(tr, thr, with_int=False)
        rt = tr["ldnu"].values - pred_step_model(tr, bt, thr, with_int=False)
        sse = float(np.sum(rt ** 2))
        if sse < best_sse:
            best_sse, best_thr, best_bopt = sse, float(thr), bt
    b_noafe = ols_fit(tr[["lteff", "cn"]].values, tr["y_res"].values, intercept=False)
    b_add4 = ols_fit(tr[["lteff", "cn", "afe"]].values, tr["y_res"].values, intercept=True)
    b_bilin = ols_fit(np.column_stack([tr["lteff"], tr["cn"], tr["afe"], tr["afe"] * tr["cn"]]), tr["y_res"].values, intercept=True)
    b_bilin3 = ols_fit(np.column_stack([tr["lteff"], tr["cn"], tr["afe"] * tr["cn"]]), tr["y_res"].values, intercept=False)
    b_full = ols_fit(tr[["lnumax", "lteff", "feh", "afe", "cn"]].values, tr["ldnu"].values, intercept=True)
    b_st = ols_fit(tr[["lnumax"]].values, tr["ldnu"].values, intercept=True)
    b_lt_only = ols_fit(tr[["lteff"]].values, tr["y_res"].values, intercept=False)
    b_l1_feh_lin = ols_fit(
        np.column_stack([tr["lteff"] - tr["afe"] * tr["cn"], tr["cn"], tr["feh"]]),
        tr["y_res"].values, intercept=False
    )
    b_l1_feh = np.array([b_l1_feh_lin[0], b_l1_feh_lin[1] / b_l1_feh_lin[0], b_l1_feh_lin[2]])

    def model_preds(d):
        return {
            "Stello09_refit": (ols_pred(d[["lnumax"]].values, b_st, True), 2),
            "lt_only_1p": (0.75 * d["lnumax"].values + d["lteff"].values * b_lt_only[0], 1),
            "Lin_lt_cn_noafe_2p": (0.75 * d["lnumax"].values + ols_pred(d[["lteff", "cn"]].values, b_noafe, False), 2),
            "Step_014_3p": (pred_step_model(d, b_step014, 0.14, False), 3),
            "Step_014_int_4p": (pred_step_model(d, b_step014i, 0.14, True), 4),
            "Step_opt_4p": (pred_step_model(d, best_bopt, best_thr, False), 4),
            "Bilin_noint_3p": (0.75 * d["lnumax"].values + ols_pred(np.column_stack([d["lteff"], d["cn"], d["afe"] * d["cn"]]), b_bilin3, False), 3),
            "Additive_4p": (0.75 * d["lnumax"].values + ols_pred(d[["lteff", "cn", "afe"]].values, b_add4, True), 4),
            "Bilinear_5p": (0.75 * d["lnumax"].values + ols_pred(np.column_stack([d["lteff"], d["cn"], d["afe"], d["afe"] * d["cn"]]), b_bilin, True), 5),
            "FullLinear_6p": (ols_pred(d[["lnumax", "lteff", "feh", "afe", "cn"]].values, b_full, True), 6),
            "Law1_frozen_2p": (law1_pred(d, C1_FRZ, A0_FRZ), 2),
            "Law1_refit_2p": (law1_pred(d, c1_fit, a0_fit), 2),
            "Law1_plus_FeH_3p": (law1_pred(d, b_l1_feh[0], b_l1_feh[1]) + b_l1_feh[2] * d["feh"].values, 3),
        }

    # === ATTACK 1: BIMODAL STEP vs SMOOTH (a0 - [a/Fe]) + WITHIN-DISK SLOPES ===
    a1 = {
        "train_fits": {
            "Law1_refit": {"c1": c1_fit, "a0": a0_fit},
            "Bilin_noint_3p": {"c_lt": float(b_bilin3[0]), "c_cn": float(b_bilin3[1]), "c_afecn": float(b_bilin3[2]),
                               "ratio_neg_cafecn_over_clt": float(-b_bilin3[2] / b_bilin3[0]),
                               "implied_a0": float(-b_bilin3[1] / b_bilin3[2])},
            "Step_014_3p": {"c_lt": float(b_step014[0]), "b_thin": float(b_step014[1]), "b_thick": float(b_step014[2])},
            "Step_opt_4p": {"thr": best_thr, "c_lt": float(best_bopt[0]), "b_thin": float(best_bopt[1]), "b_thick": float(best_bopt[2])},
            "Law1_plus_FeH_3p": {"c1": float(b_l1_feh[0]), "a0": float(b_l1_feh[1]), "c_feh": float(b_l1_feh[2])},
        },
        "blind_tables": {},
        "boot_Law1_vs_steps": {},
        "within_disk_smoothness": {},
    }
    for sname, df_s in [("A3new", te_a3n), ("A3new_Gold", te_gold), ("TESS_ALL", te_tess), ("TESS_ge18", te_tess18)]:
        mp = model_preds(df_s)
        y = df_s["ldnu"].values
        a1["blind_tables"][sname] = {
            mn: {"rmse": rmse(y - p), "smad": smad(y - p), "bic": bic_gauss(y - p, k), "k": k}
            for mn, (p, k) in mp.items()
        }
        p_l1, k_l1 = mp["Law1_frozen_2p"]
        a1["boot_Law1_vs_steps"][sname] = {
            bn: paired_boot(y, p_l1, mp[bn][0], k_l1, mp[bn][1])
            for bn in ["Step_014_3p", "Step_opt_4p", "Step_014_int_4p", "Bilin_noint_3p", "Lin_lt_cn_noafe_2p", "Additive_4p", "FullLinear_6p", "Law1_plus_FeH_3p"]
        }

    # Within thin disk ([a/Fe] < 0.10) and within thick disk ([a/Fe] > 0.18) AND ultra-high-alpha ([a/Fe] > 0.28)
    for sname, df_s in [("A3new", te_a3n), ("A3new_Gold", te_gold), ("TESS_ge18", te_tess18)]:
        a1["within_disk_smoothness"][sname] = {}
        for rname, mask in [
            ("thin_afe_lt_0.10", df_s["afe"] < 0.10),
            ("thick_afe_gt_0.18", df_s["afe"] > 0.18),
            ("mid_0.10_0.18", (df_s["afe"] >= 0.10) & (df_s["afe"] <= 0.18)),
            ("ultrahigh_afe_gt_0.28", df_s["afe"] > 0.28),
        ]:
            q = df_s[mask]
            if len(q) < 40:
                a1["within_disk_smoothness"][sname][rname] = {"N": int(len(q))}
                continue
            X = np.column_stack([q["lteff"], q["cn"], q["afe"], q["afe"] * q["cn"]])
            b, se, t, pv, _ = ols_tstats(X, q["y_res"].values)
            # Also partial slope of y_res on cn in 3 sub-bins of afe
            sub_bins = []
            if rname in ("thin_afe_lt_0.10", "thick_afe_gt_0.18"):
                for _, qb in q.groupby(pd.qcut(q["afe"], 3, duplicates="drop"), observed=True):
                    if len(qb) >= 20:
                        bb, _, tt, pp, _ = ols_tstats(np.column_stack([qb["lteff"], qb["cn"]]), qb["y_res"].values)
                        sub_bins.append({"afe_med": float(qb["afe"].median()), "N": int(len(qb)), "d_yres_d_cn": float(bb[2]), "p": float(pp[2])})
            # Check Law1 vs Lin_noafe inside ultra-high-alpha or subpopulation
            r_l1 = q["ldnu"].values - law1_pred(q, C1_FRZ, A0_FRZ)
            r_no = q["ldnu"].values - (0.75 * q["lnumax"].values + ols_pred(q[["lteff", "cn"]].values, b_noafe, False))
            r_st = q["ldnu"].values - pred_step_model(q, b_step014, 0.14, False)
            a1["within_disk_smoothness"][sname][rname] = {
                "N": int(len(q)),
                "b_afecn": float(b[4]), "se_afecn": float(se[4]), "t_afecn": float(t[4]), "p_afecn": float(pv[4]),
                "b_cn": float(b[2]), "b_lt": float(b[1]),
                "rmse_Law1_frz": rmse(r_l1), "rmse_Step014": rmse(r_st), "rmse_noafe": rmse(r_no),
                "sub_bins_slope_cn": sub_bins,
            }
    out["attack1_step_vs_smooth"] = a1

    # === ATTACK 2: STRATIFIED PERMUTATION KFC + STEP-MOCK KFC ===
    rng = np.random.default_rng(SEED)
    n_perm = 40
    # Compare Law1_refit vs lt_only_1p on permuted [C/N] within (numax, teff, afe) 5x5x5 strata
    real_drmse_vs_lt = rmse(te_a3n["ldnu"].values - law1_pred(te_a3n, c1_fit, a0_fit)) - rmse(te_a3n["ldnu"].values - (0.75 * te_a3n["lnumax"].values + te_a3n["lteff"].values * b_lt_only[0]))
    perm_drmse_refit = []
    perm_drmse_frz = []
    perm_c1_a0_prod = []
    perm_fracs = []
    for _ in range(n_perm):
        cn_tr_p, f1 = stratified_perm_cn(tr, rng, n_bins=5)
        cn_te_p, f2 = stratified_perm_cn(te_a3n, rng, n_bins=5)
        perm_fracs.append(0.5 * (f1 + f2))
        Xp_tr = np.column_stack([tr["lteff"].values - tr["afe"].values * cn_tr_p, cn_tr_p])
        bp = np.linalg.lstsq(Xp_tr, tr["y_res"].values, rcond=None)[0]
        pred_p = 0.75 * te_a3n["lnumax"].values + bp[0] * (te_a3n["lteff"].values - te_a3n["afe"].values * cn_te_p) + bp[1] * cn_te_p
        pred_frz_p = 0.75 * te_a3n["lnumax"].values + C1_FRZ * (te_a3n["lteff"].values + (A0_FRZ - te_a3n["afe"].values) * cn_te_p)
        pred_lt = 0.75 * te_a3n["lnumax"].values + te_a3n["lteff"].values * b_lt_only[0]
        perm_drmse_refit.append(rmse(te_a3n["ldnu"].values - pred_p) - rmse(te_a3n["ldnu"].values - pred_lt))
        perm_drmse_frz.append(rmse(te_a3n["ldnu"].values - pred_frz_p) - rmse(te_a3n["ldnu"].values - pred_lt))
        perm_c1_a0_prod.append(float(bp[1]))

    # Step-mock KFC: generate synthetic y from Step_014_3p + Gaussian noise matching train residual std
    step_std = float(np.std(tr["ldnu"].values - pred_step_model(tr, b_step014, 0.14, False)))
    step_mock_wins_step = 0
    step_mock_d = []
    Xl_tr = np.column_stack([tr["lteff"] - tr["afe"] * tr["cn"], tr["cn"]])
    Xl_te = np.column_stack([te_a3n["lteff"] - te_a3n["afe"] * te_a3n["cn"], te_a3n["cn"]])
    Xm_tr = np.column_stack([tr["lteff"], (tr["afe"] <= 0.14).astype(float) * tr["cn"], (tr["afe"] > 0.14).astype(float) * tr["cn"]])
    Xm_te = np.column_stack([te_a3n["lteff"], (te_a3n["afe"] <= 0.14).astype(float) * te_a3n["cn"], (te_a3n["afe"] > 0.14).astype(float) * te_a3n["cn"]])
    P_l = np.linalg.pinv(Xl_tr)
    P_m = np.linalg.pinv(Xm_tr)
    y_base_tr_m = pred_step_model(tr, b_step014, 0.14, False) - 0.75 * tr["lnumax"].values
    y_base_te_m = pred_step_model(te_a3n, b_step014, 0.14, False) - 0.75 * te_a3n["lnumax"].values
    for _ in range(30):
        yr_tr_m = y_base_tr_m + rng.normal(0, step_std, len(tr))
        yr_te_m = y_base_te_m + rng.normal(0, step_std, len(te_a3n))
        rl = yr_te_m - Xl_te @ (P_l @ yr_tr_m)
        rs = yr_te_m - Xm_te @ (P_m @ yr_tr_m)
        diff = rmse(rl) - rmse(rs)  # >0 means step wins
        step_mock_d.append(diff)
        if diff > 0:
            step_mock_wins_step += 1

    out["attack2_strat_perm_kfc"] = {
        "n_perm": n_perm,
        "mean_frac_shuffled_within_5x5x5": float(np.mean(perm_fracs)),
        "real_dRMSE_Law1_vs_lt_only": float(real_drmse_vs_lt),
        "perm_refit_dRMSE_mean": float(np.mean(perm_drmse_refit)),
        "perm_refit_dRMSE_std": float(np.std(perm_drmse_refit)),
        "perm_refit_dRMSE_min": float(np.min(perm_drmse_refit)),
        "perm_frozen_dRMSE_mean": float(np.mean(perm_drmse_frz)),
        "perm_frozen_dRMSE_min": float(np.min(perm_drmse_frz)),
        "perm_emp_p": float((np.sum(np.array(perm_drmse_refit) <= real_drmse_vs_lt) + 1) / (n_perm + 1)),
        "perm_c1_a0_mean": float(np.mean(perm_c1_a0_prod)),
        "step_mock_kfc_30trials": {
            "frac_step_beats_Law1_on_step_truth": float(step_mock_wins_step / 30.0),
            "mean_dRMSE_Law1_minus_Step": float(np.mean(step_mock_d)),
            "std_dRMSE_Law1_minus_Step": float(np.std(step_mock_d)),
            "real_dRMSE_Law1refit_minus_Step014": float(a1["blind_tables"]["A3new"]["Law1_refit_2p"]["rmse"] - a1["blind_tables"]["A3new"]["Step_014_3p"]["rmse"]),
        },
    }

    # === ATTACK 3: RGB-ONLY vs RC-ONLY SPLIT ATTACK ===
    term_l1 = (A0_FRZ - te_a3n["afe"].values) * te_a3n["cn"].values
    isrc = te_a3n["isrc"].values
    a3_out = {
        "proxy_check_A3new": {
            "r_law1_term_vs_isrc": float(np.corrcoef(term_l1, isrc)[0, 1]),
            "auc_law1_term_for_isrc": float(roc_auc_score(isrc, term_l1)),
            "r_cn_vs_isrc": float(np.corrcoef(te_a3n["cn"], isrc)[0, 1]),
            "r_afe_vs_isrc": float(np.corrcoef(te_a3n["afe"], isrc)[0, 1]),
            "r_lteff_vs_isrc": float(np.corrcoef(te_a3n["lteff"], isrc)[0, 1]),
            "frac_RC_in_A3new": float(isrc.mean()),
            "frac_RC_in_train": float(tr["isrc"].mean()),
        },
        "splits": {},
    }
    for sname, df_s, tr_mask_val in [
        ("A3new_RGB", te_rgb, 0),
        ("A3new_RC", te_rc, 1),
        ("A3new_Gold_RGB", te_gold_rgb, 0),
        ("A3new_Gold_RC", te_gold_rc, 1),
    ]:
        # Frozen universal models (trained on combined A2)
        mp = model_preds(df_s)
        y = df_s["ldnu"].values
        # Within-state refits (trained on A2 RGB or A2 RC only!)
        tr_st = tr[tr["isrc"] == tr_mask_val]
        c1_s, a0_s = fit_law1(tr_st)
        bst_s = ols_fit(tr_st[["lnumax"]].values, tr_st["ldnu"].values, True)
        badd_s = ols_fit(tr_st[["lteff", "cn", "afe"]].values, tr_st["y_res"].values, True)
        bfull_s = ols_fit(tr_st[["lnumax", "lteff", "feh", "afe", "cn"]].values, tr_st["ldnu"].values, True)
        p_l1s = law1_pred(df_s, c1_s, a0_s)
        p_sts = ols_pred(df_s[["lnumax"]].values, bst_s, True)
        p_adds = 0.75 * df_s["lnumax"].values + ols_pred(df_s[["lteff", "cn", "afe"]].values, badd_s, True)
        p_fulls = ols_pred(df_s[["lnumax", "lteff", "feh", "afe", "cn"]].values, bfull_s, True)

        # Direct test of afe*cn interaction strictly inside this evolutionary state!
        X_int = np.column_stack([df_s["lteff"], df_s["cn"], df_s["afe"], df_s["afe"] * df_s["cn"]])
        b_i, se_i, t_i, pv_i, _ = ols_tstats(X_int, df_s["y_res"].values)
        # Also test controlling for lnumax & feh!
        X_int2 = np.column_stack([df_s["lnumax"], df_s["lteff"], df_s["feh"], df_s["cn"], df_s["afe"], df_s["afe"] * df_s["cn"]])
        b_i2, se_i2, t_i2, pv_i2, _ = ols_tstats(X_int2, df_s["ldnu"].values)

        a3_out["splits"][sname] = {
            "N_test": int(len(df_s)), "N_tr_state": int(len(tr_st)),
            "within_state_fit_Law1": {"c1": c1_s, "a0": a0_s},
            "frozen_universal": {
                k: {"rmse": rmse(y - mp[k][0]), "smad": smad(y - mp[k][0]), "bic": bic_gauss(y - mp[k][0], mp[k][1])}
                for k in ["Stello09_refit", "Step_014_3p", "Additive_4p", "FullLinear_6p", "Law1_frozen_2p"]
            },
            "frozen_Law1_vs_Add4": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Additive_4p"][0], 2, 4),
            "frozen_Law1_vs_Full6": paired_boot(y, mp["Law1_frozen_2p"][0], mp["FullLinear_6p"][0], 2, 6),
            "frozen_Law1_vs_Step014": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Step_014_3p"][0], 2, 3),
            "state_refit_rmse": {
                "Stello_state": rmse(y - p_sts), "Add4_state": rmse(y - p_adds),
                "Full6_state": rmse(y - p_fulls), "Law1_state": rmse(y - p_l1s),
            },
            "state_refit_smad": {
                "Stello_state": smad(y - p_sts), "Add4_state": smad(y - p_adds),
                "Full6_state": smad(y - p_fulls), "Law1_state": smad(y - p_l1s),
            },
            "direct_afecn_test_yres": {"b_afecn": float(b_i[4]), "t": float(t_i[4]), "p": float(pv_i[4]), "b_cn": float(b_i[2])},
            "direct_afecn_test_ctrl_ln_feh": {"b_afecn": float(b_i2[6]), "t": float(t_i2[6]), "p": float(pv_i2[6]), "b_feh": float(b_i2[3])},
        }
    out["attack3_rgb_vs_rc"] = a3_out

    # === ATTACK 4: TESS [Fe/H] CONFOUNDER & OUTLIER AUDIT ===
    r_st_t = te_tess["ldnu"].values - ols_pred(te_tess[["lnumax"]].values, b_st, True)
    r_l1_t = te_tess["ldnu"].values - law1_pred(te_tess, C1_FRZ, A0_FRZ)
    # Neutral trim: numax >= 18 AND |res_Stello09 - med| < 3*sMAD_Stello09
    sm_st = smad(r_st_t)
    m_st3 = np.abs(r_st_t - np.median(r_st_t)) < 3.0 * sm_st
    m_l13 = np.abs(r_l1_t - np.median(r_l1_t)) < 3.0 * smad(r_l1_t)
    subsets_tess = {
        "TESS_ALL": te_tess,
        "TESS_numax_ge18": te_tess18,
        "TESS_ge18_SNR100": te_tess[(te_tess["numaxmean"] >= 18) & (te_tess["SNR"] >= 100)].reset_index(drop=True),
        "TESS_ge18_Nsec10": te_tess[(te_tess["numaxmean"] >= 18) & (te_tess["Nsec"] >= 10)].reset_index(drop=True),
        "TESS_ge18_trim3sMAD_neutral_St09": te_tess[(te_tess["numaxmean"] >= 18) & m_st3].reset_index(drop=True),
        "TESS_ge18_trim3sMAD_Law1_biased": te_tess[(te_tess["numaxmean"] >= 18) & m_l13].reset_index(drop=True),
        "TESS_20_120_SNR100": te_tess[(te_tess["numaxmean"] >= 20) & (te_tess["numaxmean"] <= 120) & (te_tess["SNR"] >= 100)].reset_index(drop=True),
    }
    a4 = {"distributions": {
        "feh_mean_std": {
            "A2_tr": [float(tr["feh"].mean()), float(tr["feh"].std())],
            "A3new": [float(te_a3n["feh"].mean()), float(te_a3n["feh"].std())],
            "TESS_ge18": [float(te_tess18["feh"].mean()), float(te_tess18["feh"].std())],
        },
        "afe_mean_std": {
            "A2_tr": [float(tr["afe"].mean()), float(tr["afe"].std())],
            "A3new": [float(te_a3n["afe"].mean()), float(te_a3n["afe"].std())],
            "TESS_ge18": [float(te_tess18["afe"].mean()), float(te_tess18["afe"].std())],
        },
        "r_Law1_resid_vs_feh": {
            "A2_tr": float(np.corrcoef(tr["ldnu"] - law1_pred(tr), tr["feh"])[0, 1]),
            "A3new": float(np.corrcoef(te_a3n["ldnu"] - law1_pred(te_a3n), te_a3n["feh"])[0, 1]),
            "TESS_ALL": float(np.corrcoef(r_l1_t, te_tess["feh"])[0, 1]),
            "TESS_ge18": float(np.corrcoef(te_tess18["ldnu"] - law1_pred(te_tess18), te_tess18["feh"])[0, 1]),
        },
    }, "subsets": {}}
    for nm, q in subsets_tess.items():
        mp = model_preds(q)
        y = q["ldnu"].values
        X_t = np.column_stack([q["lteff"], q["cn"], q["afe"], q["afe"] * q["cn"], q["feh"]])
        bt, _, tt, pt, _ = ols_tstats(X_t, q["y_res"].values)
        a4["subsets"][nm] = {
            "N": int(len(q)),
            "models": {
                k: {"rmse": rmse(y - mp[k][0]), "smad": smad(y - mp[k][0]), "bic": bic_gauss(y - mp[k][0], mp[k][1])}
                for k in ["Stello09_refit", "Lin_lt_cn_noafe_2p", "Step_014_3p", "Additive_4p", "FullLinear_6p", "Law1_frozen_2p", "Law1_plus_FeH_3p"]
            },
            "Law1_vs_Stello09": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Stello09_refit"][0], 2, 2),
            "Law1_vs_Law1_plus_FeH": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Law1_plus_FeH_3p"][0], 2, 3),
            "Law1_vs_Step014": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Step_014_3p"][0], 2, 3),
            "Law1_vs_noafe": paired_boot(y, mp["Law1_frozen_2p"][0], mp["Lin_lt_cn_noafe_2p"][0], 2, 2),
            "resid_r_feh_Law1": float(np.corrcoef(y - mp["Law1_frozen_2p"][0], q["feh"])[0, 1]),
            "in_sample_t_afecn": float(tt[4]), "in_sample_p_afecn": float(pt[4]),
            "in_sample_t_feh": float(tt[5]), "in_sample_p_feh": float(pt[5]),
        }
    out["attack4_tess_audit"] = a4

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    # Crisp summary stdout (< 120 lines)
    print("=== CONTRARIAN CLAIM 1: TRACK 3 ASTEROSEISMOLOGY LAW 1 ===")
    ra = out["attack5_raw_audit"]
    print(f"[5] RAW AUDIT: tr={ra['N_tr_A2KIC']} A3n={ra['N_A3new']} Gold={ra['N_A3new_Gold']} TESS={ra['N_TESS_raw_join']} (ge18={ra['N_TESS_ge18']})")
    print(f"    Overlaps: KIC={ra['overlap_KIC_tr_A3new']} 2M={ra['overlap_2MASS_tr_A3new']} Gaia(A2,A3n)={ra['overlap_GaiaDR3_tr_A3new']} coord<2\"={ra['coord_lt2arcsec_tr_A3new']} Gaia(A3,TESS)={ra['overlap_GaiaDR3_A3_TESS']} 2M(A3,TESS)={ra['overlap_2MASS_A3_TESS']}")
    print(f"    Dups: tm21={ra['n_tm21_APOGEE_dups']} ap17={ra['n_ap17_APOGEE_dups']} TESS_TIC={ra['dup_tess_TIC']} SentA3={ra['sentinels_raw_a3']} SentTA={ra['sentinels_raw_ta']} med_KB_ratio={ra['med_DNu_KB95_ratio_raw_check']:.4f}")
    bf = a1["train_fits"]["Bilin_noint_3p"]
    print(f"[1] FACTORIZATION CHECK (A2 train): c_lt={bf['c_lt']:.4f} c_cn={bf['c_cn']:.4f} c_afecn={bf['c_afecn']:.4f} | -c_afecn/c_lt={bf['ratio_neg_cafecn_over_clt']:.3f} (Law1 locks 1.000) a0_imp={bf['implied_a0']:.3f}")
    print(f"    Step_014={a1['train_fits']['Step_014_3p']} | Step_opt thr={a1['train_fits']['Step_opt_4p']['thr']:.3f}")
    for sn in ["A3new", "A3new_Gold", "TESS_ge18"]:
        bt = a1["blind_tables"][sn]
        print(f"    BLIND {sn:10s}: L1={bt['Law1_frozen_2p']['rmse']:.5f}/{bt['Law1_frozen_2p']['smad']:.5f} | St014={bt['Step_014_3p']['rmse']:.5f}/{bt['Step_014_3p']['smad']:.5f} | StOpt={bt['Step_opt_4p']['rmse']:.5f}/{bt['Step_opt_4p']['smad']:.5f} | noAfe={bt['Lin_lt_cn_noafe_2p']['rmse']:.5f}/{bt['Lin_lt_cn_noafe_2p']['smad']:.5f} | Bilin5={bt['Bilinear_5p']['rmse']:.5f}/{bt['Bilinear_5p']['smad']:.5f} | L1+FeH={bt['Law1_plus_FeH_3p']['rmse']:.5f}/{bt['Law1_plus_FeH_3p']['smad']:.5f}")
        for bn in ["Step_014_3p", "Step_opt_4p", "Lin_lt_cn_noafe_2p", "Additive_4p", "FullLinear_6p"]:
            bb = a1["boot_Law1_vs_steps"][sn][bn]
            print(f"      L1 - {bn:18s}: dRMSE={bb['dRMSE']:+.5f} {np.round(bb['dRMSE_ci95'],5).tolist()} dsMAD={bb['dsMAD']:+.5f} dBIC={bb['dBIC']:+7.1f} p={bb['p_boot_1s']:.4f}")
    print("    WITHIN-DISK afe*cn TEST:")
    for sn in ["A3new", "A3new_Gold", "TESS_ge18"]:
        for rn, d in a1["within_disk_smoothness"][sn].items():
            if "t_afecn" in d:
                print(f"      {sn:10s} {rn:22s} N={d['N']:4d} b_afecn={d['b_afecn']:+.4f} t={d['t_afecn']:+.2f} p={d['p_afecn']:.2e} | L1={d['rmse_Law1_frz']:.5f} St014={d['rmse_Step014']:.5f} noAfe={d['rmse_noafe']:.5f}")
    kp = out["attack2_strat_perm_kfc"]
    print(f"[2] STRAT-PERM KFC ({kp['n_perm']}x, {kp['mean_frac_shuffled_within_5x5x5']*100:.1f}% moved): real dRMSE={kp['real_dRMSE_Law1_vs_lt_only']:+.5f} | perm_refit={kp['perm_refit_dRMSE_mean']:+.5f}+/-{kp['perm_refit_dRMSE_std']:.5f} (extra_real={kp['real_dRMSE_Law1_vs_lt_only']-kp['perm_refit_dRMSE_mean']:+.5f}, z={(kp['real_dRMSE_Law1_vs_lt_only']-kp['perm_refit_dRMSE_mean'])/kp['perm_refit_dRMSE_std']:.1f}sig, p={kp['perm_emp_p']:.4f}) | perm_frz={kp['perm_frozen_dRMSE_mean']:+.5f}")
    smk = kp["step_mock_kfc_30trials"]
    print(f"    STEP-MOCK KFC (30x): step beats L1 {smk['frac_step_beats_Law1_on_step_truth']*100:.0f}% (mean L1-Step={smk['mean_dRMSE_Law1_minus_Step']:+.5f}+/-{smk['std_dRMSE_Law1_minus_Step']:.5f}, real={smk['real_dRMSE_Law1refit_minus_Step014']:+.5f})")
    px = out["attack3_rgb_vs_rc"]["proxy_check_A3new"]
    print(f"[3] RGB vs RC PROXY: r(term,isrc)={px['r_law1_term_vs_isrc']:+.3f} AUC={px['auc_law1_term_for_isrc']:.3f} r(cn,isrc)={px['r_cn_vs_isrc']:+.3f} r(afe,isrc)={px['r_afe_vs_isrc']:+.3f}")
    for sn, d in out["attack3_rgb_vs_rc"]["splits"].items():
        fu = d["frozen_universal"]
        print(f"    {sn:14s} N={d['N_test']:4d} | L1={fu['Law1_frozen_2p']['rmse']:.5f}/{fu['Law1_frozen_2p']['smad']:.5f} St014={fu['Step_014_3p']['rmse']:.5f} Add4={fu['Additive_4p']['rmse']:.5f} Full6={fu['FullLinear_6p']['rmse']:.5f} | afecn t={d['direct_afecn_test_yres']['t']:+.2f}(p={d['direct_afecn_test_yres']['p']:.2e}) ctrl_ln_feh t={d['direct_afecn_test_ctrl_ln_feh']['t']:+.2f}(p={d['direct_afecn_test_ctrl_ln_feh']['p']:.2e}) | state_L1(c1={d['within_state_fit_Law1']['c1']:.3f},a0={d['within_state_fit_Law1']['a0']:.3f})")
        for bn in ["frozen_Law1_vs_Add4", "frozen_Law1_vs_Full6", "frozen_Law1_vs_Step014"]:
            bb = d[bn]
            print(f"      {bn:24s}: dRMSE={bb['dRMSE']:+.5f} {np.round(bb['dRMSE_ci95'],5).tolist()} dsMAD={bb['dsMAD']:+.5f} dBIC={bb['dBIC']:+7.1f} p={bb['p_boot_1s']:.4f}")
    print(f"[4] TESS AUDIT: resid_r(FeH) A2={a4['distributions']['r_Law1_resid_vs_feh']['A2_tr']:+.3f} A3n={a4['distributions']['r_Law1_resid_vs_feh']['A3new']:+.3f} TESS18={a4['distributions']['r_Law1_resid_vs_feh']['TESS_ge18']:+.3f}")
    for nm, d in a4["subsets"].items():
        m = d["models"]
        b_f = d["Law1_vs_Law1_plus_FeH"]
        b_s = d["Law1_vs_Stello09"]
        b_n = d["Law1_vs_noafe"]
        print(f"    {nm:32s} N={d['N']:4d} | St09={m['Stello09_refit']['rmse']:.5f}/{m['Stello09_refit']['smad']:.5f} L1={m['Law1_frozen_2p']['rmse']:.5f}/{m['Law1_frozen_2p']['smad']:.5f} L1+FeH={m['Law1_plus_FeH_3p']['rmse']:.5f}/{m['Law1_plus_FeH_3p']['smad']:.5f} | L1-St09={b_s['dRMSE']:+.5f}(p={b_s['p_boot_1s']:.3f}) L1-(L1+FeH)={b_f['dRMSE']:+.5f}(p={b_f['p_boot_1s']:.3f}) L1-noAfe={b_n['dRMSE']:+.5f}(p={b_n['p_boot_1s']:.3f}) | t_afecn={d['in_sample_t_afecn']:+.2f}(p={d['in_sample_p_afecn']:.2e}) rFeH={d['resid_r_feh_Law1']:+.3f}")


if __name__ == "__main__":
    main()
