"""
Hostile Contrarian Falsification Script 3 — Track 1 Fundamental Plane VirialSigmoid_5p
H0 = False: VirialSigmoid_5p is a Malmquist artifact, heteroskedasticity fluke,
an unjustified Virial lock (kappa_max != 1 or degenerate), or practically negligible
for cosmology / color-dependent distance bias.

Strictly loads RAW files from track1_fundamental_plane/data/.
Target runtime: <= 35s. Writes JSON to epistemic_audit/contrarian_claim3_fp.json.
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
from scipy.optimize import minimize
from sklearn.preprocessing import PolynomialFeatures

T1_DATA = "./data"
OUT_JSON = "./contrarian_claim3_fp.json"
LN10 = np.log(10.0)
C_KMS = 299792.458
SEED = 20261221


def load_vizier_tsv(path):
    with open(path, "r") as f:
        lines = [ln.rstrip("\n") for ln in f if not ln.startswith("#") and ln.strip() != ""]
    header = lines[0].split("\t")
    rows = [ln.split("\t") for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=header)
    for c in df.columns:
        try:
            df[c] = pd.to_numeric(df[c].str.strip())
        except Exception:
            df[c] = df[c].str.strip()
    return df


def rmse(r): return float(np.sqrt(np.mean(np.asarray(r, float) ** 2)))
def smad(r):
    r = np.asarray(r, float)
    return float(1.4826 * np.median(np.abs(r - np.median(r))))
def bic(r, k):
    r = np.asarray(r, float)
    n = len(r)
    return float(n * np.log(max(float(np.mean(r ** 2)), 1e-30)) + k * np.log(n))


def spatial_group_split(ra, grp_id, frac=0.5):
    grp_key = np.where((grp_id == 0) | np.isnan(grp_id), -np.arange(len(ra)) - 1, grp_id)
    grp_ra = pd.DataFrame({"grp": grp_key, "ra": ra}).groupby("grp")["ra"].transform("median").values
    cut = float(np.quantile(grp_ra, frac))
    tr = grp_ra < cut
    return tr, ~tr, cut


def fit_virsig(s, i, x, y, kmax_fixed=1.0, p_init=None, maxiter=180):
    n = len(y)
    if p_init is None:
        p_init = [float(y.mean()), -1.0, 2.0, 1.2, -0.1]
    if kmax_fixed is not None:
        km = float(kmax_fixed)
        def og(p):
            r0, a, k, lam, mu = p
            u = np.clip(a - k * x, -25.0, 25.0)
            sig = 1.0 / (1.0 + np.exp(u))
            num = lam * s - i + mu
            err = r0 + km * num * sig - y
            dp = (2.0 / n) * err
            dsdu = -sig * (1.0 - sig)
            return float(np.mean(err ** 2)), np.array([
                float(np.sum(dp)),
                float(np.sum(dp * km * num * dsdu)),
                float(np.sum(dp * km * num * dsdu * (-x))),
                float(np.sum(dp * km * sig * s)),
                float(np.sum(dp * km * sig)),
            ])
        res = minimize(og, p_init, jac=True, method="L-BFGS-B",
                       bounds=[(None, None), (-7.0, 5.0), (-20.0, 40.0), (-5.0, 5.0), (-5.0, 5.0)],
                       options={"maxiter": maxiter, "ftol": 1e-12})
        return np.array([res.x[0], res.x[1], res.x[2], res.x[3], res.x[4], km]), float(res.fun)
    else:
        best_x, best_f = None, np.inf
        k_inits = [0.75, 1.0, 1.35, 2.0]
        for ki in k_inits:
            p0 = [p_init[0], p_init[1] + np.log(max(ki, 0.2)), p_init[2], p_init[3], p_init[4], ki]
            def og6(p):
                r0, a, k, lam, mu, km = p
                u = np.clip(a - k * x, -25.0, 25.0)
                sig = 1.0 / (1.0 + np.exp(u))
                num = lam * s - i + mu
                err = r0 + km * num * sig - y
                dp = (2.0 / n) * err
                dsdu = -sig * (1.0 - sig)
                return float(np.mean(err ** 2)), np.array([
                    float(np.sum(dp)),
                    float(np.sum(dp * km * num * dsdu)),
                    float(np.sum(dp * km * num * dsdu * (-x))),
                    float(np.sum(dp * km * sig * s)),
                    float(np.sum(dp * km * sig)),
                    float(np.sum(dp * num * sig)),
                ])
            res = minimize(og6, p0, jac=True, method="L-BFGS-B",
                           bounds=[(None, None), (-7.0, 5.0), (-20.0, 40.0), (-5.0, 5.0), (-5.0, 5.0), (0.2, 4.0)],
                           options={"maxiter": maxiter, "ftol": 1e-12})
            if res.fun < best_f:
                best_f, best_x = float(res.fun), res.x.copy()
        return best_x, best_f


def pred_virsig(p, s, i, x):
    r0, a, k, lam, mu, km = p
    return r0 + km * (lam * s - i + mu) / (1.0 + np.exp(np.clip(a - k * x, -25.0, 25.0)))


def paired_boot(rc, rb, kc, kb, n_boot=500, seed=SEED):
    rng = np.random.default_rng(seed)
    rc, rb = np.asarray(rc, float), np.asarray(rb, float)
    n = len(rc)
    dr, ds = np.empty(n_boot), np.empty(n_boot)
    chunk = 100 if n > 5000 else 250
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
    p1 = float((np.sum(dr >= 0) + 1) / (n_boot + 1)) if d_rmse < 0 else float((np.sum(dr <= 0) + 1) / (n_boot + 1))
    return {
        "n": int(n),
        "dRMSE": float(d_rmse), "dRMSE_ci95": [float(np.percentile(dr, 2.5)), float(np.percentile(dr, 97.5))],
        "dsMAD": float(d_smad), "dsMAD_ci95": [float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5))],
        "dBIC": float(bic(rc, kc) - bic(rb, kb)), "p_1s": p1,
    }


def eval_models_generic(sc, ic, xc, y, tr, te, k_init=5.0):
    X_fp = np.column_stack([sc, ic, np.ones(len(y))])
    X_hy = np.column_stack([sc, ic, xc, np.ones(len(y))])
    X_ft = np.column_stack([sc, ic, xc, sc * xc, ic * xc, np.ones(len(y))])
    X_q2 = PolynomialFeatures(2, include_bias=True).fit_transform(np.column_stack([sc, ic]))
    X_q3 = PolynomialFeatures(2, include_bias=True).fit_transform(np.column_stack([sc, ic, xc]))
    res_tr, res_te, ks = {}, {}, {}
    for nm, X, k in [("LinFP", X_fp, 3), ("LinHyp", X_hy, 4), ("FreeTilt6p", X_ft, 6), ("Quad_si", X_q2, 6), ("Quad_six", X_q3, 10)]:
        b = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]
        res_tr[nm] = y[tr] - X[tr] @ b
        res_te[nm] = y[te] - X[te] @ b
        ks[nm] = k
    p_vs, _ = fit_virsig(sc[tr], ic[tr], xc[tr], y[tr], kmax_fixed=1.0, p_init=[float(y[tr].mean()), -1.0, k_init, 1.2, -0.1])
    res_tr["VirSig5p"] = y[tr] - pred_virsig(p_vs, sc[tr], ic[tr], xc[tr])
    res_te["VirSig5p"] = y[te] - pred_virsig(p_vs, sc[te], ic[te], xc[te])
    ks["VirSig5p"] = 5
    p_fk, _ = fit_virsig(sc[tr], ic[tr], xc[tr], y[tr], kmax_fixed=None, p_init=p_vs[:5].tolist())
    res_tr["FreeKmax6p"] = y[tr] - pred_virsig(p_fk, sc[tr], ic[tr], xc[tr])
    res_te["FreeKmax6p"] = y[te] - pred_virsig(p_fk, sc[te], ic[te], xc[te])
    ks["FreeKmax6p"] = 6
    return res_tr, res_te, ks, p_vs, p_fk


def fit_virsig_warm(s, i, x, y, p_init, maxiter=60):
    n = len(y)
    def og6(p):
        r0, a, k, lam, mu, km = p
        u = np.clip(a - k * x, -25.0, 25.0)
        sig = 1.0 / (1.0 + np.exp(u))
        num = lam * s - i + mu
        err = r0 + km * num * sig - y
        dp = (2.0 / n) * err
        dsdu = -sig * (1.0 - sig)
        return float(np.mean(err ** 2)), np.array([
            float(np.sum(dp)),
            float(np.sum(dp * km * num * dsdu)),
            float(np.sum(dp * km * num * dsdu * (-x))),
            float(np.sum(dp * km * sig * s)),
            float(np.sum(dp * km * sig)),
            float(np.sum(dp * num * sig)),
        ])
    res = minimize(og6, p_init, jac=True, method="L-BFGS-B",
                   bounds=[(None, None), (-7.0, 5.0), (-20.0, 40.0), (-5.0, 5.0), (-5.0, 5.0), (0.2, 4.0)],
                   options={"maxiter": maxiter, "ftol": 1e-10})
    return res.x, float(res.fun)


def strat_perm_x(s, i, x, rng, n_bins=6):
    xp = x.copy()
    bs = np.asarray(pd.qcut(s, n_bins, labels=False, duplicates="drop"))
    bi = np.asarray(pd.qcut(i, n_bins, labels=False, duplicates="drop"))
    keys = bs * 100 + bi
    moved = 0
    for k in np.unique(keys):
        idx = np.where(keys == k)[0]
        if len(idx) >= 2:
            xp[idx] = rng.permutation(xp[idx])
            moved += len(idx)
    return xp, moved / len(xp)


def main():
    out = {}
    # === LOAD RAW DATA DIRECTLY ===
    sdss_path = f"{T1_DATA}/SDSS_PV_public.dat"
    with open(sdss_path) as f:
        hdr = f.readline().lstrip("#").strip().split()
    sdss = pd.read_csv(sdss_path, sep=r"\s+", skiprows=1, names=hdr)
    sdss["gr0"] = (sdss["deVMag_g"] - sdss["extinction_g"] - sdss["kcor_g"]) - (sdss["deVMag_r"] - sdss["extinction_r"] - sdss["kcor_r"])

    fp = load_vizier_tsv(f"{T1_DATA}/6dfgsv_FPsample.tsv")
    sp = load_vizier_tsv(f"{T1_DATA}/6dfgsv_table9.tsv")
    dv = load_vizier_tsv(f"{T1_DATA}/6dfgsv_full.tsv")
    fp["RA_deg"] = fp["RAJ2000"] * 15.0
    dv_sub = dv[["6dFGS", "log(Dz/DH)", "e_log(Dz/DH)"]].rename(columns={"log(Dz/DH)": "logdist_6df"})

    # === ATTACK 1: STRICTLY VOLUME-LIMITED ZERO-MALMQUIST SDSS ===
    vl_boxes = [
        ("z02_055_Mr208", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.055) & (sdss["absmag_r"] <= -20.8)),
        ("z02_050_Mr205", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.050) & (sdss["absmag_r"] <= -20.5)),
        ("z02_055_Mr208_th15", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.055) & (sdss["absmag_r"] <= -20.8) & (sdss["deVRad_r"] >= 1.5)),
        ("z02_060_Mr212", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.060) & (sdss["absmag_r"] <= -21.2)),
        ("z02_050_Mr202_th15", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.050) & (sdss["absmag_r"] <= -20.2) & (sdss["deVRad_r"] >= 1.5)),
        ("z02_050_Mr208_th15", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.050) & (sdss["absmag_r"] <= -20.8) & (sdss["deVRad_r"] >= 1.5)),
        ("z02_055_Mr210_th15", (sdss["zcmb"] >= 0.02) & (sdss["zcmb"] <= 0.055) & (sdss["absmag_r"] <= -21.0) & (sdss["deVRad_r"] >= 1.5)),
    ]
    a1 = {}
    best_vl_df = None
    best_vl_info = None
    for bnm, mask in vl_boxes:
        q = sdss[mask].reset_index(drop=True)
        tr_q, te_q, _ = spatial_group_split(q["RA"].values, q["IDgroupT17"].values, 0.5)
        sc = q["s"].values - q.loc[tr_q, "s"].mean()
        ic = q["i"].values - q.loc[tr_q, "i"].mean()
        gc = q["gr0"].values - q.loc[tr_q, "gr0"].mean()
        y = q["r"].values
        rtr, rte, ks, pvs, pfk = eval_models_generic(sc, ic, gc, y, tr_q, te_q, k_init=6.0)
        rz_fp = float(np.corrcoef(rte["LinFP"], q.loc[te_q, "zcmb"])[0, 1])
        rz_vs = float(np.corrcoef(rte["VirSig5p"], q.loc[te_q, "zcmb"])[0, 1])
        # Tilt b(gr0) across 4 color bins in this volume-limited box
        b_bins = []
        for _, qb in q.groupby(pd.qcut(q["gr0"], 4, duplicates="drop"), observed=True):
            bb = np.linalg.lstsq(np.column_stack([qb["s"], qb["i"], np.ones(len(qb))]), qb["r"], rcond=None)[0]
            b_bins.append({"gr0_med": float(qb["gr0"].median()), "b": float(bb[1]), "N": int(len(qb))})
        a1[bnm] = {
            "N_tot": int(len(q)), "N_tr": int(tr_q.sum()), "N_te": int(te_q.sum()),
            "max_mr": float(q["deVMag_r"].max()), "min_theta": float(q["deVRad_r"].min()),
            "r_resid_zcmb_LinFP": rz_fp, "r_resid_zcmb_VirSig5p": rz_vs,
            "rmse_te": {k: rmse(v) for k, v in rte.items()},
            "smad_te": {k: smad(v) for k, v in rte.items()},
            "dBIC_tr_VS_vs_LinFP": bic(rtr["VirSig5p"], 5) - bic(rtr["LinFP"], 3),
            "dBIC_tr_VS_vs_LinHyp": bic(rtr["VirSig5p"], 5) - bic(rtr["LinHyp"], 4),
            "VS_vs_LinFP": paired_boot(rte["VirSig5p"], rte["LinFP"], 5, 3),
            "VS_vs_LinHyp": paired_boot(rte["VirSig5p"], rte["LinHyp"], 5, 4),
            "VS_vs_Quad_si": paired_boot(rte["VirSig5p"], rte["Quad_si"], 5, 6),
            "VS_vs_FreeTilt6p": paired_boot(rte["VirSig5p"], rte["FreeTilt6p"], 5, 6),
            "kmax_free": float(pfk[5]), "b_gr0_4bins": b_bins,
            "delta_b": float(b_bins[-1]["b"] - b_bins[0]["b"]) if len(b_bins) >= 2 else None,
        }
        if bnm == "z02_055_Mr208_th15":
            best_vl_df = (q, tr_q, te_q, sc, ic, gc, y)
    out["attack1_volume_limited_sdss"] = a1

    # === ATTACK 2: UNCONSTRAINED UPPER ASYMPTOTE kappa_max TEST + PROFILE ===
    a2 = {}
    tr_ra, te_ra, _ = spatial_group_split(sdss["RA"].values, sdss["IDgroupT17"].values, 0.5)
    sc_s = sdss["s"].values - sdss.loc[tr_ra, "s"].mean()
    ic_s = sdss["i"].values - sdss.loc[tr_ra, "i"].mean()
    gc_s = sdss["gr0"].values - sdss.loc[tr_ra, "gr0"].mean()
    y_s = sdss["r"].values

    dc = sdss[(sdss["deVRad_r"] > 2.0) & (sdss["deVMag_r"] < 15.5)].reset_index(drop=True)
    tr_dc, te_dc, _ = spatial_group_split(dc["RA"].values, dc["IDgroupT17"].values, 0.5)

    datasets_kmax = [
        ("SDSS_Full_RA", sc_s, ic_s, gc_s, y_s, tr_ra, te_ra, 7.0),
        ("SDSS_DoubleClean", dc["s"].values - dc.loc[tr_dc, "s"].mean(), dc["i"].values - dc.loc[tr_dc, "i"].mean(),
         dc["gr0"].values - dc.loc[tr_dc, "gr0"].mean(), dc["r"].values, tr_dc, te_dc, 7.0),
        ("SDSS_VolLim_z055_Mr208_th15", best_vl_df[3], best_vl_df[4], best_vl_df[5], best_vl_df[6], best_vl_df[1], best_vl_df[2], 7.0),
    ]
    sixdf_data = {}
    for band, flag, rc_c, ic_c in [("K", "Ks", "KlogRe", "KlogIe"), ("J", "Js", "JlogRe", "JlogIe"), ("H", "Hs", "HlogRe", "HlogIe")]:
        sub = fp[fp[flag] == 1].merge(sp[["6dFGS", "logAge", "[Fe/H]", "Q"]], on="6dFGS", how="inner")
        sub = sub.merge(dv_sub, on="6dFGS", how="left").dropna(subset=[rc_c, ic_c, "logVd", "logAge"]).reset_index(drop=True)
        trk, tek, _ = spatial_group_split(sub["RA_deg"].values, sub["Group"].fillna(0).values, 0.5)
        sck = sub["logVd"].values - sub.loc[trk, "logVd"].mean()
        ick = sub[ic_c].values - sub.loc[trk, ic_c].mean()
        ack = sub["logAge"].values - sub.loc[trk, "logAge"].mean()
        yk = sub[rc_c].values
        sixdf_data[band] = (sub, trk, tek, sck, ick, ack, yk)
        datasets_kmax.append((f"6dFGSv_{band}", sck, ick, ack, yk, trk, tek, 0.8))

    rng = np.random.default_rng(SEED)
    km_grid = [0.70, 0.85, 1.00, 1.15, 1.30, 1.60, 2.20]
    for nm, sc, ic, xc, y, trm, tem, ki in datasets_kmax:
        rtr, rte, ks, p_vs, p_fk = eval_models_generic(sc, ic, xc, y, trm, tem, k_init=ki)
        # Profile RSS/dBIC at fixed kappa_max grid on TRAIN
        prof = {}
        mse_1 = float(np.mean(rtr["VirSig5p"] ** 2))
        n_tr = int(trm.sum())
        for kg in km_grid:
            _, f_g = fit_virsig(sc[trm], ic[trm], xc[trm], y[trm], kmax_fixed=kg, p_init=p_vs[:5].tolist(), maxiter=120)
            prof[f"{kg:.2f}"] = float(n_tr * np.log(f_g / mse_1))  # 2*deltaNLL = deltaChi2 vs kmax=1.0
        # Bootstrap 95% CI on free kappa_max (60 fast warm-start draws)
        km_bs, eff_slope_p95 = [], []
        idx_tr = np.where(trm)[0]
        x95 = float(np.percentile(xc[trm], 95))
        for _ in range(60):
            bi = rng.choice(idx_tr, size=n_tr, replace=True)
            pb, _ = fit_virsig_warm(sc[bi], ic[bi], xc[bi], y[bi], p_init=p_fk.copy(), maxiter=50)
            km_bs.append(float(pb[5]))
            eff_slope_p95.append(float(pb[5] / (1.0 + np.exp(np.clip(pb[1] - pb[2] * x95, -25, 25)))))
        km_bs = np.array(km_bs)
        # Effective slope kappa(x) at 5th, 50th, 95th percentile of x for locked vs free
        x05, x50, x95 = np.percentile(xc[trm], [5, 50, 95])
        eff_lock = [float(p_vs[5] / (1.0 + np.exp(np.clip(p_vs[1] - p_vs[2] * xv, -25, 25)))) for xv in (x05, x50, x95)]
        eff_free = [float(p_fk[5] / (1.0 + np.exp(np.clip(p_fk[1] - p_fk[2] * xv, -25, 25)))) for xv in (x05, x50, x95)]
        a2[nm] = {
            "N_tr": int(trm.sum()), "N_te": int(tem.sum()),
            "VirSig5p_kmax1": {"a": float(p_vs[1]), "k": float(p_vs[2]), "lam": float(p_vs[3]), "eff_kappa_p5_50_95": eff_lock},
            "FreeKmax6p": {"kmax": float(p_fk[5]), "a": float(p_fk[1]), "k": float(p_fk[2]), "lam": float(p_fk[3]), "eff_kappa_p5_50_95": eff_free},
            "kmax_boot80_ci95": [float(np.percentile(km_bs, 2.5)), float(np.percentile(km_bs, 97.5))],
            "kmax_1_inside_ci95": bool(np.percentile(km_bs, 2.5) <= 1.0 <= np.percentile(km_bs, 97.5)),
            "kmax_at_upper_bound_4": bool(p_fk[5] > 3.9),
            "profile_dChi2_vs_kmax1": prof,
            "rmse_te": {k: rmse(rte[k]) for k in ["LinFP", "LinHyp", "FreeTilt6p", "VirSig5p", "FreeKmax6p"]},
            "VS5_vs_FreeKmax6": paired_boot(rte["VirSig5p"], rte["FreeKmax6p"], 5, 6),
            "VS5_vs_FreeTilt6": paired_boot(rte["VirSig5p"], rte["FreeTilt6p"], 5, 6),
            "VS5_vs_LinHyp": paired_boot(rte["VirSig5p"], rte["LinHyp"], 5, 4),
        }
    out["attack2_unconstrained_kmax"] = a2

    # === ATTACK 3: 6dFGSv EXTREME HETEROSKEDASTIC LINEAR SELECTION MOCK ===
    a3 = {}
    for band, mag_col, cut_mag in [("J", "Jtot", 13.75), ("H", "Htot", 13.05), ("K", "Ktot", 12.75)]:
        sub, trk, tek, sck, ick, ack, yk = sixdf_data[band]
        # Measure real heteroskedasticity: OLS on |res_LinAge| * sqrt(pi/2)
        X1 = np.column_stack([sck, ick, ack, np.ones(len(yk))])
        b1 = np.linalg.lstsq(X1[trk], yk[trk], rcond=None)[0]
        r1 = yk - X1 @ b1
        # Real residual std in age quintiles
        age_stds = [float(np.std(r1[q.index])) for _, q in sub.groupby(pd.qcut(sub["logAge"], 5, duplicates="drop"), observed=True)]
        coef_sig = np.linalg.lstsq(X1[trk], np.abs(r1[trk]) * np.sqrt(np.pi / 2.0), rcond=None)[0]
        # Empirical selection parameters from real 6dFGSv data
        mu_v = sub[["logVd", f"{band}logIe", "logAge"]].mean().values
        cov_v = np.cov(sub[["logVd", f"{band}logIe", "logAge"]].values.T)
        cz_min, cz_max = float(sub["cz"].quantile(0.01)), float(sub["cz"].quantile(0.995))
        mag_cut_emp = float(sub[mag_col].quantile(0.98))
        s_cut_emp = float(sub["logVd"].quantile(0.01))
        # Calibrate apparent magnitude zero-point: mag = zp - 2.5*(2*logRe + logIe) + 5*log10(cz)
        # Note logRe = log10(R_kpc), cz in km/s -> D_Mpc = cz/70
        mag_pred_raw = -2.5 * (2.0 * yk + sub[f"{band}logIe"].values) + 5.0 * np.log10(np.maximum(sub["cz"].values, 500.0))
        zp_emp = float(np.median(sub[mag_col].values - mag_pred_raw))

        rtr_real, rte_real, _, pvs_real, _ = eval_models_generic(sck, ick, ack, yk, trk, tek, k_init=0.8)
        real_drmse = rmse(rte_real["VirSig5p"]) - rmse(rte_real["LinHyp"])
        real_dbic_tr = bic(rtr_real["VirSig5p"], 5) - bic(rtr_real["LinHyp"], 4)
        real_db_bins = []
        for _, qb in sub.groupby(pd.qcut(sub["logAge"], 5, duplicates="drop"), observed=True):
            bb = np.linalg.lstsq(np.column_stack([qb["logVd"], qb[f"{band}logIe"], np.ones(len(qb))]), qb[f"{band}logRe"], rcond=None)[0]
            real_db_bins.append(float(bb[1]))

        # Use real distribution with moderate over-sampling for selection cuts
        # Shift intrinsic means slightly down/fainter to mimic flux limit cutting faint tail
        n_gen = 55000
        mock_modes = {}
        for mode in ["homosked_linear", "real_het_linear", "extreme_1.5x_het_linear", "known_positive_virsig5"]:
            drmse_list, dbic_list, db_list = [], [], []
            n_rep = 2 if "het" in mode else 1
            for rep in range(n_rep):
                rmg = np.random.default_rng(SEED + 100 * rep + ord(band))
                # Draw z uniformly in volume
                zmin, zmax = cz_min / C_KMS, cz_max / C_KMS
                z = (zmin ** 3 + rmg.uniform(0, 1, n_gen) * (zmax ** 3 - zmin ** 3)) ** (1.0 / 3.0)
                cz_g = z * C_KMS
                # Slight mean shift downward to trigger flux cut realistically
                mu_int = mu_v.copy()
                mu_int[0] -= 0.03
                mu_int[1] -= 0.06
                Xg = rmg.multivariate_normal(mu_int, cov_v * 1.15, size=n_gen)
                sg, ig, ag = Xg[:, 0], Xg[:, 1], Xg[:, 2]
                scm = sg - mu_v[0]
                icm = ig - mu_v[1]
                acm = ag - mu_v[2]
                mean_r = b1[0] * scm + b1[1] * icm + b1[2] * acm + b1[3]
                if mode == "homosked_linear":
                    sig_g = np.full(n_gen, float(np.std(r1)))
                    rg = mean_r + rmg.normal(0, sig_g)
                elif mode == "real_het_linear":
                    sig_g = np.clip(coef_sig[0] * scm + coef_sig[1] * icm + coef_sig[2] * acm + coef_sig[3], 0.04, 0.22)
                    rg = mean_r + rmg.normal(0, sig_g)
                elif mode == "extreme_1.5x_het_linear":
                    sig_g = np.clip(1.5 * (coef_sig[0] * scm + coef_sig[1] * icm + coef_sig[2] * acm) + coef_sig[3], 0.035, 0.26)
                    rg = mean_r + rmg.normal(0, sig_g)
                else:
                    rg = pred_virsig(pvs_real, scm, icm, acm) + rmg.normal(0, float(np.std(rtr_real["VirSig5p"])))
                # Add realistic EIV
                es, ei, er, ea = 0.025, 0.02, 0.01, 0.08
                so, io, ro, ao = sg + rmg.normal(0, es, n_gen), ig - 2 * rmg.normal(0, er, n_gen), rg + rmg.normal(0, er, n_gen), ag + rmg.normal(0, ea, n_gen)
                mag_g = zp_emp - 2.5 * (2.0 * rg + ig) + 5.0 * np.log10(cz_g)
                sel = (mag_g <= mag_cut_emp) & (so >= s_cut_emp)
                idx_s = np.where(sel)[0]
                if len(idx_s) > len(sub):
                    idx_s = rmg.choice(idx_s, size=len(sub), replace=False)
                sm_o, im_o, am_o, rm_o = so[idx_s], io[idx_s], ao[idx_s], ro[idx_s]
                half = len(sm_o) // 2
                tr_m = np.zeros(len(sm_o), dtype=bool); tr_m[:half] = True; te_m = ~tr_m
                s0, i0, a0 = sm_o[tr_m].mean(), im_o[tr_m].mean(), am_o[tr_m].mean()
                sc0, ic0, ac0 = sm_o - s0, im_o - i0, am_o - a0
                X1m = np.column_stack([sc0, ic0, ac0, np.ones(len(rm_o))])
                b1m = np.linalg.lstsq(X1m[tr_m], rm_o[tr_m], rcond=None)[0]
                pvsm, _ = fit_virsig(sc0[tr_m], ic0[tr_m], ac0[tr_m], rm_o[tr_m], kmax_fixed=1.0, p_init=[float(rm_o[tr_m].mean()), -1.0, 0.8, 1.15, 0.0], maxiter=120)
                r1_tr_m = rm_o[tr_m] - X1m[tr_m] @ b1m
                r1_te_m = rm_o[te_m] - X1m[te_m] @ b1m
                rv_tr_m = rm_o[tr_m] - pred_virsig(pvsm, sc0[tr_m], ic0[tr_m], ac0[tr_m])
                rv_te_m = rm_o[te_m] - pred_virsig(pvsm, sc0[te_m], ic0[te_m], ac0[te_m])
                drmse_list.append(rmse(rv_te_m) - rmse(r1_te_m))
                dbic_list.append(bic(rv_tr_m, 5) - bic(r1_tr_m, 4))
                # Tilt delta b
                q_df = pd.DataFrame({"s": sm_o, "i": im_o, "a": am_o, "r": rm_o})
                bs_m = [float(np.linalg.lstsq(np.column_stack([qq["s"], qq["i"], np.ones(len(qq))]), qq["r"], rcond=None)[0][1])
                        for _, qq in q_df.groupby(pd.qcut(q_df["a"], 5, duplicates="drop"), observed=True)]
                db_list.append(float(bs_m[-1] - bs_m[0]))
            mock_modes[mode] = {
                "dRMSE_mean": float(np.mean(drmse_list)), "dRMSE_min": float(np.min(drmse_list)),
                "dBIC_tr_mean": float(np.mean(dbic_list)), "dBIC_tr_min": float(np.min(dbic_list)),
                "delta_b_mean": float(np.mean(db_list)),
            }
        a3[band] = {
            "N_real": int(len(sub)), "real_age_quintile_stds": age_stds,
            "het_coefs_s_i_age_c": [float(v) for v in coef_sig],
            "real_dRMSE_VS_minus_LinAge": float(real_drmse),
            "real_dBIC_tr_VS_minus_LinAge": float(real_dbic_tr),
            "real_delta_b_age": float(real_db_bins[-1] - real_db_bins[0]),
            "mocks": mock_modes,
        }
    out["attack3_6df_het_mocks"] = a3

    # === ATTACK 4: EFFECT-SIZE & PRACTICAL COSMOLOGY UTILITY (BIAS & % DIST ERROR) ===
    a4 = {}
    for target in ["r", "logdist", "logdist_corr"]:
        y_t = sdss[target].values
        if target in ("logdist", "logdist_corr"):
            X_h = np.column_stack([sdss["s"].values, sdss["i"].values, np.ones(len(sdss))])
            b_h = np.linalg.lstsq(X_h[tr_ra], (sdss["r"].values - y_t)[tr_ra], rcond=None)[0]
            base_h = X_h @ b_h
            y_eff = y_t + base_h
            p_vs_t, _ = fit_virsig(sc_s[tr_ra], ic_s[tr_ra], gc_s[tr_ra], y_eff[tr_ra], kmax_fixed=1.0, p_init=[float(y_eff[tr_ra].mean()) + 0.1, -1.1, 7.0, 1.3, -0.15])
            rv_te = y_t[te_ra] - (pred_virsig(p_vs_t, sc_s[te_ra], ic_s[te_ra], gc_s[te_ra]) - base_h[te_ra])
        else:
            p_vs_t, _ = fit_virsig(sc_s[tr_ra], ic_s[tr_ra], gc_s[tr_ra], y_t[tr_ra], kmax_fixed=1.0, p_init=[float(y_t[tr_ra].mean()) + 0.1, -1.1, 7.0, 1.3, -0.15])
            rv_te = y_t[te_ra] - pred_virsig(p_vs_t, sc_s[te_ra], ic_s[te_ra], gc_s[te_ra])
        X_fp = np.column_stack([sc_s, ic_s, np.ones(len(y_t))])
        X_hy = np.column_stack([sc_s, ic_s, gc_s, np.ones(len(y_t))])
        bfp = np.linalg.lstsq(X_fp[tr_ra], y_t[tr_ra], rcond=None)[0]
        bhy = np.linalg.lstsq(X_hy[tr_ra], y_t[tr_ra], rcond=None)[0]
        rf_te = y_t[te_ra] - X_fp[te_ra] @ bfp
        rh_te = y_t[te_ra] - X_hy[te_ra] @ bhy
        # Color-bin systematic distance bias (convert dex -> % distance bias = 100*ln10*med)
        g_te = sdss.loc[te_ra, "gr0"].values
        z_te = sdss.loc[te_ra, "zcmb"].values
        qbins = pd.qcut(g_te, 5, labels=False)
        color_bias = []
        for qi in range(5):
            m = qbins == qi
            color_bias.append({
                "gr0_med": float(np.median(g_te[m])),
                "LinFP_med_pct": float(100.0 * LN10 * np.median(rf_te[m])),
                "LinHyp_med_pct": float(100.0 * LN10 * np.median(rh_te[m])),
                "VirSig5_med_pct": float(100.0 * LN10 * np.median(rv_te[m])),
                "LinFP_std_pct": float(100.0 * LN10 * np.std(rf_te[m])),
                "VirSig5_std_pct": float(100.0 * LN10 * np.std(rv_te[m])),
            })
        a4[f"SDSS_{target}"] = {
            "dist_err_rmse_pct_LinFP": float(100.0 * LN10 * rmse(rf_te)),
            "dist_err_rmse_pct_LinHyp": float(100.0 * LN10 * rmse(rh_te)),
            "dist_err_rmse_pct_VirSig5": float(100.0 * LN10 * rmse(rv_te)),
            "dist_err_smad_pct_LinFP": float(100.0 * LN10 * smad(rf_te)),
            "dist_err_smad_pct_VirSig5": float(100.0 * LN10 * smad(rv_te)),
            "rel_pct_reduction_RMSE_vs_LinFP": float(100.0 * (rmse(rv_te) - rmse(rf_te)) / rmse(rf_te)),
            "abs_pctpt_reduction_RMSE_vs_LinFP": float(100.0 * LN10 * (rmse(rv_te) - rmse(rf_te))),
            "r_resid_zcmb_LinFP": float(np.corrcoef(rf_te, z_te)[0, 1]),
            "r_resid_zcmb_VirSig5": float(np.corrcoef(rv_te, z_te)[0, 1]),
            "max_abs_color_bias_pct_LinFP": float(max(abs(c["LinFP_med_pct"]) for c in color_bias)),
            "max_abs_color_bias_pct_VirSig5": float(max(abs(c["VirSig5_med_pct"]) for c in color_bias)),
            "color_quintiles": color_bias,
        }
    # 6dFGSv J Springob+2014 logdist utility
    jj = fp[fp["Js"] == 1].merge(sp[["6dFGS", "logAge"]], on="6dFGS").merge(dv_sub, on="6dFGS").dropna(subset=["JlogRe", "JlogIe", "logVd", "logAge", "logdist_6df"]).reset_index(drop=True)
    trj, tej, _ = spatial_group_split(jj["RA_deg"].values, jj["Group"].fillna(0).values, 0.5)
    scj = jj["logVd"].values - jj.loc[trj, "logVd"].mean()
    icj = jj["JlogIe"].values - jj.loc[trj, "JlogIe"].mean()
    acj = jj["logAge"].values - jj.loc[trj, "logAge"].mean()
    ldj = jj["logdist_6df"].values
    X_s14 = np.column_stack([jj["logVd"].values, jj["JlogIe"].values, np.ones(len(ldj))])
    b_s14 = np.linalg.lstsq(X_s14[trj], (jj["JlogRe"].values - ldj)[trj], rcond=None)[0]
    base_s14 = X_s14 @ b_s14
    yej = ldj + base_s14
    pvs_j, _ = fit_virsig(scj[trj], icj[trj], acj[trj], yej[trj], kmax_fixed=1.0, p_init=[float(yej[trj].mean()), -1.0, 0.8, 1.15, -0.4])
    bfpj = np.linalg.lstsq(np.column_stack([scj[trj], icj[trj], np.ones(trj.sum())]), ldj[trj], rcond=None)[0]
    rfj = ldj[tej] - np.column_stack([scj[tej], icj[tej], np.ones(tej.sum())]) @ bfpj
    rvj = ldj[tej] - (pred_virsig(pvs_j, scj[tej], icj[tej], acj[tej]) - base_s14[tej])
    abins = pd.qcut(jj.loc[tej, "logAge"].values, 5, labels=False)
    age_bias = [
        {"age_med": float(np.median(jj.loc[tej, "logAge"].values[abins == qi])),
         "LinFP_med_pct": float(100.0 * LN10 * np.median(rfj[abins == qi])),
         "VirSig5_med_pct": float(100.0 * LN10 * np.median(rvj[abins == qi]))}
        for qi in range(5)
    ]
    a4["6dFGSv_J_logdist"] = {
        "dist_err_rmse_pct_LinFP": float(100.0 * LN10 * rmse(rfj)),
        "dist_err_rmse_pct_VirSig5": float(100.0 * LN10 * rmse(rvj)),
        "abs_pctpt_reduction_RMSE": float(100.0 * LN10 * (rmse(rvj) - rmse(rfj))),
        "max_abs_age_bias_pct_LinFP": float(max(abs(c["LinFP_med_pct"]) for c in age_bias)),
        "max_abs_age_bias_pct_VirSig5": float(max(abs(c["VirSig5_med_pct"]) for c in age_bias)),
        "age_quintiles": age_bias,
    }
    out["attack4_cosmology_utility"] = a4

    # === ATTACK 5: STRATIFIED PERMUTATION KFC (within (s, i) 6x6 bins) ===
    a5 = {}
    for nm, sc, ic, xc, y, trm, tem, ki in [
        ("SDSS_Full_RA", sc_s, ic_s, gc_s, y_s, tr_ra, te_ra, 7.0),
        ("6dFGSv_J", sixdf_data["J"][3], sixdf_data["J"][4], sixdf_data["J"][5], sixdf_data["J"][6], sixdf_data["J"][1], sixdf_data["J"][2], 0.8),
        ("6dFGSv_K", sixdf_data["K"][3], sixdf_data["K"][4], sixdf_data["K"][5], sixdf_data["K"][6], sixdf_data["K"][1], sixdf_data["K"][2], 0.8),
    ]:
        # Real delta vs LinHyp and LinFP
        X_fp = np.column_stack([sc, ic, np.ones(len(y))])
        bfp = np.linalg.lstsq(X_fp[trm], y[trm], rcond=None)[0]
        rfp_te = y[tem] - X_fp[tem] @ bfp
        X_hy = np.column_stack([sc, ic, xc, np.ones(len(y))])
        bhy = np.linalg.lstsq(X_hy[trm], y[trm], rcond=None)[0]
        rhy_te = y[tem] - X_hy[tem] @ bhy
        p_real, _ = fit_virsig(sc[trm], ic[trm], xc[trm], y[trm], kmax_fixed=1.0, p_init=[float(y[trm].mean()), -1.0, ki, 1.2, -0.1])
        rvs_te = y[tem] - pred_virsig(p_real, sc[tem], ic[tem], xc[tem])
        real_vs_hyp = rmse(rvs_te) - rmse(rhy_te)
        real_vs_fp = rmse(rvs_te) - rmse(rfp_te)

        n_perm = 20
        d_hyp, d_fp, moved = [], [], []
        for _ in range(n_perm):
            xp_tr, m1 = strat_perm_x(sc[trm], ic[trm], xc[trm], rng, 6)
            xp_te, m2 = strat_perm_x(sc[tem], ic[tem], xc[tem], rng, 6)
            moved.append(0.5 * (m1 + m2))
            Xh_tr = np.column_stack([sc[trm], ic[trm], xp_tr, np.ones(trm.sum())])
            Xh_te = np.column_stack([sc[tem], ic[tem], xp_te, np.ones(tem.sum())])
            bh_p = np.linalg.lstsq(Xh_tr, y[trm], rcond=None)[0]
            pv_p, _ = fit_virsig(sc[trm], ic[trm], xp_tr, y[trm], kmax_fixed=1.0, p_init=[float(y[trm].mean()), -1.0, 0.5, 1.2, -0.1], maxiter=60)
            rh_p = y[tem] - Xh_te @ bh_p
            rv_p = y[tem] - pred_virsig(pv_p, sc[tem], ic[tem], xp_te)
            d_hyp.append(rmse(rv_p) - rmse(rh_p))
            d_fp.append(rmse(rv_p) - rmse(rfp_te))
        a5[nm] = {
            "n_perm": n_perm, "mean_frac_shuffled": float(np.mean(moved)),
            "real_dRMSE_vs_LinHyp": float(real_vs_hyp),
            "perm_dRMSE_vs_LinHyp_mean_std": [float(np.mean(d_hyp)), float(np.std(d_hyp))],
            "perm_dRMSE_vs_LinHyp_min": float(np.min(d_hyp)),
            "real_dRMSE_vs_LinFP": float(real_vs_fp),
            "perm_dRMSE_vs_LinFP_mean_std": [float(np.mean(d_fp)), float(np.std(d_fp))],
            "emp_p_vs_LinHyp": float((np.sum(np.array(d_hyp) <= real_vs_hyp) + 1) / (n_perm + 1)),
        }
    out["attack5_strat_perm_kfc"] = a5

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    # Crisp stdout (< 120 lines)
    print("=== CONTRARIAN CLAIM 3: TRACK 1 FUNDAMENTAL PLANE VIRIALSIGMOID_5P ===")
    print("[1] VOLUME-LIMITED ZERO-MALMQUIST SDSS:")
    for bn, d in a1.items():
        b_h = d["VS_vs_LinHyp"]; b_q = d["VS_vs_Quad_si"]; b_f = d["VS_vs_FreeTilt6p"]
        print(f"    {bn:22s} N={d['N_tot']:5d}(te={d['N_te']:4d}) r(z)={d['r_resid_zcmb_VirSig5p']:+.3f} | db={d['delta_b']:+.3f} | VS-Hyp={b_h['dRMSE']:+.5f}(dBIC={b_h['dBIC']:+6.1f},p={b_h['p_1s']:.4f}) VS-Qsi={b_q['dRMSE']:+.5f}(p={b_q['p_1s']:.4f}) VS-FT6={b_f['dRMSE']:+.5f}(p={b_f['p_1s']:.4f}) kmax={d['kmax_free']:.2f}")
    print("[2] UNCONSTRAINED kappa_max TEST (Virial Theorem locks kmax=1.0):")
    for nm, d in a2.items():
        fk = d["FreeKmax6p"]; vs = d["VirSig5p_kmax1"]; bb = d["VS5_vs_FreeKmax6"]
        print(f"    {nm:28s} kmax={fk['kmax']:.3f} bootCI={np.round(d['kmax_boot80_ci95'],3).tolist()} inCI={d['kmax_1_inside_ci95']} atBound={d['kmax_at_upper_bound_4']} | VS5-FK6 dRMSE={bb['dRMSE']:+.5f} dBIC={bb['dBIC']:+5.1f} p={bb['p_1s']:.3f}")
        print(f"      eff_kappa(p5,50,95): lock={np.round(vs['eff_kappa_p5_50_95'],3).tolist()} free={np.round(fk['eff_kappa_p5_50_95'],3).tolist()} | prof_dChi2={ {k: round(v,1) for k,v in d['profile_dChi2_vs_kmax1'].items()} }")
    print("[3] 6dFGSv HET LINEAR SELECTION MOCKS:")
    for band, d in a3.items():
        print(f"    {band}-band (N={d['N_real']}) real_age_stds={np.round(d['real_age_quintile_stds'],4).tolist()} | REAL dRMSE={d['real_dRMSE_VS_minus_LinAge']:+.5f} dBIC={d['real_dBIC_tr_VS_minus_LinAge']:+5.1f} db={d['real_delta_b_age']:+.3f}")
        for mk, mv in d["mocks"].items():
            print(f"      {mk:24s}: dRMSE={mv['dRMSE_mean']:+.5f} dBIC={mv['dBIC_tr_mean']:+6.1f} db={mv['delta_b_mean']:+.3f}")
    print("[4] COSMOLOGY UTILITY (% Distance Error & Color/Age Bias):")
    for nm, d in a4.items():
        if "color_quintiles" in d:
            print(f"    {nm:18s}: RMSE% {d['dist_err_rmse_pct_LinFP']:.2f}%->{d['dist_err_rmse_pct_VirSig5']:.2f}% ({d['abs_pctpt_reduction_RMSE_vs_LinFP']:+.2f} pp, {d['rel_pct_reduction_RMSE_vs_LinFP']:+.1f}%) | sMAD% {d['dist_err_smad_pct_LinFP']:.2f}%->{d['dist_err_smad_pct_VirSig5']:.2f}% | max|colorBias| {d['max_abs_color_bias_pct_LinFP']:.2f}%->{d['max_abs_color_bias_pct_VirSig5']:.2f}% | r(z)={d['r_resid_zcmb_LinFP']:+.3f}->{d['r_resid_zcmb_VirSig5']:.3f}")
        else:
            print(f"    {nm:18s}: RMSE% {d['dist_err_rmse_pct_LinFP']:.2f}%->{d['dist_err_rmse_pct_VirSig5']:.2f}% ({d['abs_pctpt_reduction_RMSE']:+.2f} pp) | max|ageBias| {d['max_abs_age_bias_pct_LinFP']:.2f}%->{d['max_abs_age_bias_pct_VirSig5']:.2f}%")
    print("[5] STRAT-PERM KFC (within 6x6 (s,i) bins):")
    for nm, d in a5.items():
        print(f"    {nm:14s} ({d['mean_frac_shuffled']*100:.1f}% moved): real_vs_Hyp={d['real_dRMSE_vs_LinHyp']:+.5f} | perm={d['perm_dRMSE_vs_LinHyp_mean_std'][0]:+.5f}+/-{d['perm_dRMSE_vs_LinHyp_mean_std'][1]:.5f} (min={d['perm_dRMSE_vs_LinHyp_min']:+.5f}, p={d['emp_p_vs_LinHyp']:.4f}) | real_vs_FP={d['real_dRMSE_vs_LinFP']:+.5f} perm_FP={d['perm_dRMSE_vs_LinFP_mean_std'][0]:+.5f}")


if __name__ == "__main__":
    main()
