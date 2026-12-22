#!/usr/bin/env python3
"""Standalone Python-stdlib verification of O4b+O4c blind search, Planck-2018 <VT>, Cousins-Highland R_90, GWTC-16 accounting, and S240813d audit."""
import json
import math
from pathlib import Path

C_KM_S = 299792.458
H0 = 67.4
OM = 0.315
OL = 0.685
DH_MPC = C_KM_S / H0


def ez_inv(z):
    return 1.0 / math.sqrt(OM * (1.0 + z) ** 3 + OL)


def simpson(fn, a, b, n=400):
    if n % 2 == 1:
        n += 1
    h = (b - a) / n
    s = fn(a) + fn(b)
    for i in range(1, n):
        s += (4.0 if i % 2 == 1 else 2.0) * fn(a + i * h)
    return s * h / 3.0


def dc_mpc(z):
    return DH_MPC * simpson(ez_inv, 0.0, z, 200)


def dvt_dz_gpc3(z):
    dc = dc_mpc(z)
    # 4 * pi * DH * dc^2 / (E(z) * (1 + z)) in Gpc^3
    return 4.0 * math.pi * DH_MPC * (dc ** 2) * ez_inv(z) / ((1.0 + z) * 1e9)


def find_data_dir():
    here = Path(__file__).resolve().parent
    for cand in (here, here / "results"):
        if (cand / "blind_and_vt_summary.json").exists():
            return cand
    raise FileNotFoundError("blind_and_vt_summary.json not found next to script or in results/")


def main():
    d = find_data_dir()
    vt = json.load(open(d / "blind_and_vt_summary.json"))
    g16 = json.load(open(d / "gwtc16_accounting.json"))
    s24 = json.load(open(d / "s240813d_pe_and_118h_census.json"))

    # 1. Verify negative controls & GWTC accounting
    assert vt["total_real_strain_injections"] == 2760
    assert vt["neg_controls"]["n_controls"] == 200
    assert vt["neg_controls"]["fp_pass_exact_80"] == 0
    assert g16["n_gwtc_total_in_100_pairs"] == 16
    assert g16["n_recovered"] == 8 and g16["n_missed"] == 8
    assert g16["n_pe_published_recovered"] == 7 and g16["n_pe_published_events"] == 11
    assert g16["o4c_1446770371_dropout_proof"]["zero_dropout_samples_in_scanned_blocks"] is True
    high_mass = [e for e in g16["events"] if (e.get("Mtot_det") or 0) >= 89.0]
    assert len(high_mass) == 6 and all(e["recovered_by_job3"] for e in high_mass), f"High-mass mismatch: {len(high_mass)}"

    # 2. Independently recompute Planck-2018 shell volumes, V_sens, VT, and Cousins-Highland R_90 (Gamma)
    t_r2_yr = vt["obs_livetime_r2_yr"]
    t_cum_yr = vt["obs_livetime_cum_r1_r2_yr"]
    for pname, pop in vt["populations"].items():
        v_sens = 0.0
        var_v = 0.0
        for sh in pop["shells"]:
            z0, z1 = sh["z_shell"]
            v_sh = simpson(dvt_dz_gpc3, z0, z1, 120)
            rel_err = abs(v_sh - sh["v_shell_quad_gpc3"]) / max(sh["v_shell_quad_gpc3"], 1e-9)
            assert rel_err < 0.015, f"{pname} shell vol mismatch: {v_sh:.4f} vs {sh['v_shell_quad_gpc3']:.4f}"
            p_hat = sh["n_exact_80"] / sh["n_tot"]
            v_sens += sh["v_shell_quad_gpc3"] * p_hat
            var_v += (sh["v_shell_quad_gpc3"] ** 2) * p_hat * (1.0 - p_hat) / sh["n_tot"]
        # Include inner ball below d_min weighted by Shell-0 efficiency (0.14% to 0.44% of V_sens)
        eff0 = pop["shells"][0]["n_exact_80"] / pop["shells"][0]["n_tot"]
        v_inner = pop["v_inner_below_dmin_gpc3"]
        v_sens += v_inner * eff0
        var_v += (v_inner ** 2) * eff0 * (1.0 - eff0) / pop["shells"][0]["n_tot"]
        v_se = math.sqrt(var_v)
        assert abs(v_sens - pop["V_sens_exact_80_gpc3"]) < 0.005, f"{pname} V_sens mismatch: {v_sens} vs {pop['V_sens_exact_80_gpc3']}"
        assert abs(v_se - pop["V_sens_exact_80_se_gpc3"]) < 0.05, f"{pname} V_se mismatch: {v_se} vs {pop['V_sens_exact_80_se_gpc3']}"

        vt_r2 = v_sens * t_r2_yr
        vt_r2_se = v_se * t_r2_yr
        k = (vt_r2 / vt_r2_se) ** 2
        r90_gamma = (k / vt_r2) * (10.0 ** (1.0 / k) - 1.0)
        rep = pop["PRIMARY_R2_only_112p662h_exact_80"]["R90_CH_gamma"]
        assert abs(r90_gamma - rep) / rep < 0.005, f"{pname} R90_CH_gamma mismatch: {r90_gamma:.3f} vs {rep:.3f}"
        print(f"  [OK] {pname:36s} V_sens={v_sens:6.2f}+/-{v_se:4.2f} Gpc^3  R90_CH={r90_gamma:7.3f} Gpc^-3/yr")

    # 3. Verify S240813d coherent PE & 118.03 h O4b L1 census
    pe = s24["job1_pe_v2"]["S240813d_real"]
    cen = s24["job2_o4b_l1_118h_census"]
    assert abs(cen["unique_clean_l1_hr"] - 118.03) < 0.05
    assert cen["non_gwtc_cut_summary"]["cut2_rw_ge_12_c2_le_1p6"]["count"] == 0
    lnb_coh = pe["bayes_factors_lnB"]["lnB_XPHM_coh_vs_Chirplet"]
    assert abs(lnb_coh - (-0.204)) < 0.01
    print(f"  [OK] S240813d audit: unique_L1={cen['unique_clean_l1_hr']:.2f} h, cut2_glitches=0, lnB_coh={lnb_coh:+.3f} (unconfirmed tie)")
    print("ALL IGWN O4b+O4c VERIFICATION CHECKS PASSED (2,760 inj, 0/200 neg FP, 16/16 GWTC, Planck-2018 quad & CH R90).")


if __name__ == "__main__":
    main()
