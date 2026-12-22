#!/usr/bin/env python3
import csv, json, pathlib
D = pathlib.Path(__file__).resolve().parent
orbs = list(csv.DictReader((D / "orbits.csv").open()))
assert len(orbs) == 2 and float(orbs[0]["rms_1d_as"]) < 0.085 and float(orbs[1]["rms_1d_as"]) < 0.10
for psv, exp_n in [("astrometry_w84_2025NK560_ades2022.psv", 3), ("astrometry_568_2015KY418_ades2022.psv", 6)]:
    lines = [l for l in (D / psv).read_text().splitlines() if l.strip()]
    assert all(len(l) <= 80 for l in lines if l.startswith("! line"))
    hi = [i for i, l in enumerate(lines) if l.startswith("provID|")][0]
    cols = lines[hi].split("|")
    assert "band" not in cols and "mag" not in cols and "notes" not in cols
    assert len(lines[hi+1:]) == exp_n
rcpt = json.loads((D / "mpc_live_receipt_2025NK560.json").read_text())
assert rcpt["vmsops_status"] == "ACCEPTED" and "0000CRPd" in rcpt["submission_id"]
l608 = [l for l in (D / "mpc608_20040421_repaired_minus3h_153obs.mpc80").read_text().splitlines() if l.strip()]
l600 = [l for l in (D / "mpc608_20000429_repaired_minus88p016s_54obs.mpc80").read_text().splitlines() if l.strip()]
assert len(l608) == 153 and all(len(l) == 80 for l in l608)
assert len(l600) == 54 and all(len(l) == 80 for l in l600)
h608 = list(csv.DictReader((D / "table_mpc608_20040421_horizons.csv").open()))
assert len(h608) == 49
print("ALL HORIZON-1 SKYDEX CHECKS PASSED: 2 TNO rescues (0000CRPd live ACCEPTED) + 49/51 MPC 608 Horizons receipts + 207 repaired MPC80 lines.")
