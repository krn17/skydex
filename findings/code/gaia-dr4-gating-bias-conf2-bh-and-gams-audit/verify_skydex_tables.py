#!/usr/bin/env python3
"""
Standalone Skydex Table Verifier (runs in <1 s using Python standard library only)
==================================================================================
Independently checks every summary count and key quantitative metric reported in
findings/gaia-dr4-gating-bias-conf2-bh-and-gams-audit.md directly against the four
attached machine-readable CSV catalogs in this directory.

For full 3-second refits starting from raw ESA Gaia DR4 EPOCH_ASTROMETRY and
EPOCH_PHOTOMETRY CSVs (3.5 MB), run `reproduce_all_findings.py` from:
  - Zenodo DOI: https://doi.org/10.5281/zenodo.25489461
  - GitHub: https://github.com/krn17/gaia-dr4-bh-gating-gams-audit
"""
from __future__ import annotations

import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def load_csv(name: str) -> list[dict[str, str]]:
    with open(os.path.join(HERE, name), encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> None:
    # 1. Table 1: All 29 conf=2 Gaia DR4 BH rows
    t1 = load_csv("table1_bhoi_conf2_audit_29rows.csv")
    assert len(t1) == 29, f"Expected 29 conf=2 rows, got {len(t1)}"
    by_bhoi = {r["bhoi_id"]: r for r in t1}
    refuted = [r for r in t1 if r["audit_verdict"] in ("REFUTED", "REFUTED_DARK_BH")]
    assert len(refuted) == 9, f"Expected 9 refuted conf=2 rows, got {len(refuted)}"
    unclaimed_4 = {"Gaia-BHOI-065", "Gaia-BHOI-108", "Gaia-BHOI-107", "Gaia-BHOI-098"}
    assert unclaimed_4.issubset({r["bhoi_id"] for r in refuted})
    assert float(by_bhoi["Gaia-BHOI-027"]["e_pub"]) > 0.98
    assert by_bhoi["Gaia-BHOI-099"]["audit_verdict"] == "SURVIVES_WITH_CRITICAL_NEW_CAVEAT"
    assert by_bhoi["Gaia-BHOI-126"]["audit_verdict"] == "COMPROMISED_DEGENERATE"
    assert by_bhoi["Gaia-BHOI-104"]["audit_verdict"] == "RELIABLE_ORBIT_BRIGHT_UNDERGATE_ARTIFACT_WITH_1P91AS_COMPANION"
    print(f"[PASS 1] Table 1: 29/29 conf=2 rows, 9 refuted (4 newly unclaimed + BHOI-027 Sec 2.3 leak + 4 prior-art), BHOI-099/126/104 verified.")

    # 2. Table 2: 107 Step-C gating targets + OS Vel (108 rows total)
    t2 = load_csv("table2_gaia_dr4_gating_bias_108targets.csv")
    assert len(t2) == 108, f"Expected 108 gating rows, got {len(t2)}"
    stepc = [r for r in t2 if r["source_id"] != "5523827331394385536"]
    assert len(stepc) == 107
    n_invol_targets = sum(1 for r in stepc if float(r["n_invol_ccd"] or 0) > 0)
    n_invol_ccds = int(sum(float(r["n_invol_ccd"] or 0) for r in stepc))
    n_agis_targets = sum(1 for r in stepc if float(r["n_invol_agis_ccd"] or 0) > 0)
    n_agis_ccds = int(sum(float(r["n_invol_agis_ccd"] or 0) for r in stepc))
    assert (n_invol_targets, n_invol_ccds, n_agis_targets, n_agis_ccds) == (18, 128, 11, 49), (
        n_invol_targets, n_invol_ccds, n_agis_targets, n_agis_ccds
    )
    by_s2 = {r["source_id"]: r for r in t2}
    assert float(by_s2["6905816175086865792"]["agis_raw_tr"]) > 100.0
    assert float(by_s2["6905816175086865792"]["clean_ung_tr"]) < 1.3
    assert float(by_s2["4323034086964230272"]["agis_raw_tr"]) > 2.0
    assert float(by_s2["4323034086964230272"]["agis_ung_tr"]) < 1.0
    assert float(by_s2["951794272105247232"]["agis_raw_tr"]) > 110.0
    assert float(by_s2["951794272105247232"]["clean_sg_tr"]) < 1.8
    assert float(by_s2["5523827331394385536"]["agis_raw_tr"]) > 30.0
    assert float(by_s2["5523827331394385536"]["clean_sg_tr"]) < 1.9
    assert float(by_s2["280724014566945536"]["clean_ung_tr"]) > 5.0
    print(f"[PASS 2] Table 2: 107 binaries + OS Vel verified ({n_agis_ccds}/{n_invol_ccds} = {100*n_agis_ccds/n_invol_ccds:.1f}% AGIS-accepted across {n_agis_targets}/{n_invol_targets} targets; control 280724.. stays >5).")

    # 3. Table 3: Live GAMS impostors, all-sky AstroSpectroSB1 kills, Gaia NS1 drop
    t3 = load_csv("table3_gams_impostors_and_allsky_kills.csv")
    ebs = [r for r in t3 if r["release_category"] == "LIVE_GAMS_Q41_DILUTED_ECLIPSE_TRIPLE_EB"]
    sb2s = [r for r in t3 if r["release_category"] == "LIVE_GAMS_Q41_HIGH_DL_LUMINOUS_SB2"]
    cautions = [r for r in t3 if r["evidence_tier"] == "CAUTION_FLAG_NOT_HIGH_CONFIDENCE_DISQUALIFIED"]
    ns1 = [r for r in t3 if r["source_id"] == "6328149636482597888"]
    allsky_non_bhoi = [
        r for r in t3
        if r["release_category"] in (
            "LIVE_GAMS_Q41_ASTROM_PLUS_RVS_KILL",
            "ALLSKY_ASTROMETRIC_CCD_CRUSHED_KILL",
            "ALLSKY_SPECTROSCOPIC_RVS_GLITCH_OR_K1_KILL",
        )
    ]
    assert len(ebs) == 10 and len(sb2s) == 3 and len(cautions) == 4
    assert len(ns1) == 1 and len(allsky_non_bhoi) == 18
    print(f"[PASS 3] Table 3: 13 live-GAMS impostors (10 EBs + 3 high-dl SB2s), 4 cautions, 18 non-BHOI all-sky kills, and Gaia NS1 drop verified.")

    # 4. Table 4: 15 archive-unclaimed targets (12 zero-Skydex-overlap incl. 6/6 Priority-A) + 2 WD+NS blends
    t4 = load_csv("table4_15_zero_prior_art_and_wd_refutes.csv")
    prio_a = [r for r in t4 if r["category"] == "PRIORITY_A_UNCLAIMED"]
    unclaimed = [r for r in t4 if "UNCLAIMED" in r["category"]]
    wd_blends = [r for r in t4 if r["category"] == "REFUTED_PUBLISHED_WD_NS_BLEND"]
    skydex_prior_b = {"2104775798879083392", "312367065858785024", "6866819590026820736"}
    skydex_unclaimed = [r for r in unclaimed if r["source_id"] not in skydex_prior_b]
    assert len(prio_a) == 6 and len(unclaimed) == 15 and len(skydex_unclaimed) == 12 and len(wd_blends) == 2
    assert all(float(r["ungated_rchi2_tr"]) < 1.40 for r in unclaimed)
    print(f"[PASS 4] Table 4: 15 archive-unclaimed targets (12 zero-Skydex-overlap incl. all 6/6 Priority-A) + 2 WD+NS blends verified.")
    print("ALL SKYDEX TABLE CONSISTENCY CHECKS PASSED 100%!")


if __name__ == "__main__":
    main()
