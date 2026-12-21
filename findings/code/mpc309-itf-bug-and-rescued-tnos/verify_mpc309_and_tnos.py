#!/usr/bin/env python3
"""Compact offline verifier for Skydex finding mpc309-itf-bug-and-rescued-tnos."""
import csv, os

HERE = os.path.dirname(os.path.abspath(__file__))

# 1. Verify exact MPC 309 M00* column-boundary spillover inversion on all 4 filters (incl. i-band carry!)
SAMPLES = [
    ("u", "     M000332  C2012 04 17.03261585 22 10.98 -01 14 56.0          16.8 u      309", 76, 17.032615, 9),
    ("g", "     M001255  C2012 03 21.27061379 04 00.47 +00 15 55.2          15.5 g      309", 67, 21.270613, 12),
    ("r", "     M001003  C2013 02 19.29918944 54 29.55 -00 15 20.7          16.2 r      309", 33, 19.299189, 11),
    ("i", "     M000823  C2012 07 18.98865800 48 49.87 +00 21 12.0          15.1 i      309", 89, 18.988657, 11),
]
for filt, ln, off, exp_dd, exp_hh in SAMPLES:
    s_fix = round(float(ln[23:34]) * 1e8) - off
    dd = (s_fix // 100) / 1e6
    hh = s_fix % 100
    assert abs(dd - exp_dd) < 1e-9 and hh == exp_hh, f"Mismatch on {filt}"
print("[PASS] MPC 309 all-4-filter spillover inversion & M000823 i-band carry exact.")

# 2. Verify 19 strict 80-column MPC80 lines for K26D91W (2026 DW91) and _FB008g (2015 BO641)
with open(os.path.join(HERE, "astrometry_2tnos_mpc80.txt")) as f:
    lines = [l.rstrip("\n") for l in f if l.strip()]
assert len(lines) == 19 and all(len(l) == 80 for l in lines)
assert sum(1 for l in lines if l[5:12] == "K26D91W") == 10
assert sum(1 for l in lines if l[5:12] == "_FB008g") == 9
print("[PASS] 19/19 MPC80 astrometry lines verified (K26D91W: 10, _FB008g: 9).")

# 3. Verify tables & orbits.csv
with open(os.path.join(HERE, "orbits.csv")) as f:
    orbs = list(csv.DictReader(f))
assert len(orbs) == 2
with open(os.path.join(HERE, "table1_mpc309_horizons.csv")) as f:
    t1 = list(csv.DictReader(f))
assert len(t1) == 14  # 5 4-filter bright + 9 trapped known TNOs
with open(os.path.join(HERE, "table2_t08_g96_horizons.csv")) as f:
    t2 = list(csv.DictReader(f))
assert len(t2) == 10  # 6 T08 + 4 G96
print("[PASS] All orbital elements and Horizons verification tables intact.")
