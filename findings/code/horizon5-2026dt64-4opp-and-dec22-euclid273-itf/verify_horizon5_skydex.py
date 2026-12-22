#!/usr/bin/env python3
"""Offline stdlib verifier for Skydex Horizon-5 2026 DT64 & Dec 22 ITF drop finding."""
import csv, json, math
from pathlib import Path

D = Path(__file__).resolve().parent
v2 = json.loads((D / "dt64_v2_final_gaia3.json").read_text())
dq = json.loads((D / "dq7_kfc_and_static_star_control.json").read_text())
rows = list(csv.reader((D / "dt64_57obs_residuals.csv").read_text().splitlines()))[1:]
assert len(rows) == 57
sq = sum(float(r[6]) ** 2 + float(r[7]) ** 2 for r in rows)
rms_1d = math.sqrt(sq / 114.0)
rms_dof = math.sqrt(sq / 108.0)
assert abs(rms_1d - v2["rms_1d_as"]) < 0.0005
assert abs(rms_dof - v2["rms_dof108_as"]) < 0.0005
assert sum(1 for r in rows[54:] for c in (6, 7) if float(r[c]) < 0) == 2
assert dq["exp744781_N10"]["gaia_static_control"]["n_dq7"] == 0
assert dq["exp745228_N10"]["gaia_static_control"]["n_dq7"] == 0
psv = (D / "mpc_submit_W84_2026DT64_v2_gaia3_ades2022.psv").read_text()
assert "@" not in psv
print(f"OK: 57 obs, RMS_1D={rms_1d:.4f} as, 108-dof={rms_dof:.4f} as, W84 neg=2/6, 0/108 Gaia DQ=7")
