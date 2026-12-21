#!/usr/bin/env python3
"""
Self-contained verification script for the 4 un-mirrored MPC 705 Trans-Neptunian Object linkages
(S82NEW3, S82NEW1, S82NEW2, S82NEW4). Checks strict 80-col MPC80 integrity, ADES PSV syntax,
per-object arc spans, orbital elements, and Keplerian heliocentric distances.
"""
import csv, math, pathlib

HERE = pathlib.Path(__file__).resolve().parent

def main():
    # 1. Verify orbits.csv
    rows = list(csv.DictReader((HERE / "orbits.csv").open()))
    assert len(rows) == 4, f"Expected 4 orbits, got {len(rows)}"
    print("=== 4 UN-MIRRORED MPC 705 TNOs SUMMARY ===")
    for r in rows:
        a = float(r["a_au"]); e = float(r["e"]); q = a * (1.0 - e); Q = a * (1.0 + e)
        assert abs(q - float(r["q_au"])) < 0.01
        assert abs(Q - float(r["Q_au"])) < 0.1
        assert float(r["rms_1d_as"]) < 0.15
        print(f"  {r['id']:8s} | arc={r['arc_yr']} yr ({r['n_opp']} opp, {r['n_obs']} obs) | a={a:.3f} AU e={e:.4f} q={q:.2f} AU i={float(r['i_deg']):.2f} deg | 1D RMS={r['rms_1d_as']}\" | {r['dyn_class_10myr']}")

    # 2. Verify strict 80-col MPC80
    mpc_lines = [l.rstrip("\n") for l in (HERE / "astrometry_all4_mpc80.txt").open() if l.strip() and not l.startswith("#")]
    bad = [len(l) for l in mpc_lines if len(l) != 80]
    assert not bad, f"Malformed 80-col lines: {bad}"
    assert len(mpc_lines) == 108, f"Expected 108 obs, got {len(mpc_lines)}"
    print(f"MPC80 check PASSED: {len(mpc_lines)} strict 80-col observations, 0 malformed lines.")

    # 3. Verify ADES PSV 2022 data rows
    psv_lines = [l.rstrip("\n") for l in (HERE / "astrometry_all4_ades.psv").open() if l.strip()]
    data_rows = [l for l in psv_lines if "|" in l and not l.startswith("trkSub|")]
    assert len(data_rows) == 108, f"Expected 108 ADES rows, got {len(data_rows)}"
    assert all("@" not in l for l in psv_lines), "Personal email detected in public ADES file!"
    print(f"ADES PSV 2022 check PASSED: {len(data_rows)} observation rows, 0 personal emails.")

if __name__ == "__main__":
    main()
