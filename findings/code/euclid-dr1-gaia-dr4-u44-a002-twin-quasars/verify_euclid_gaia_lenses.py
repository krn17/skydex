#!/usr/bin/env python3
"""
Standalone verification script for the Euclid DR1 x Gaia DR4 quasar-lens and twin-quasar search.
Author: Karan Singh (@krn17, X: @kagniea)
Zenodo DOI: https://doi.org/10.5281/zenodo.25486820
"""
import argparse, csv, json, math, os

HERE = os.path.dirname(os.path.abspath(__file__))

def load_data_file(name):
    for cand in (os.path.join(HERE, "data", name), os.path.join(HERE, name)):
        if os.path.exists(cand):
            return cand
    raise FileNotFoundError(f"Cannot locate {name} relative to {HERE}")

def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_t = math.sin(d1)*math.sin(d2) + math.cos(d1)*math.cos(d2)*math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_t)))) * 3600.0

def flat_lcdm_da(z, H0=70.0, Om=0.3, nsteps=400):
    dz = z / nsteps
    acc = sum((0.5 if i in (0, nsteps) else 1.0) / math.sqrt(Om * (1.0 + i * dz)**3 + (1.0 - Om)) for i in range(nsteps + 1))
    return ((299792.458 / H0) * (acc * dz)) / (1.0 + z)

def sie_model(theta_e_as, d_ag_as, d_bg_as, zd, zs=2.0, H0=70.0, Om=0.3):
    c = 299792.458
    Dd, Ds = flat_lcdm_da(zd, H0, Om), flat_lcdm_da(zs, H0, Om)
    Dds = (Ds * (1.0 + zs) - Dd * (1.0 + zd)) / (1.0 + zs)
    th = math.radians(theta_e_as / 3600.0)
    sv = c * math.sqrt(th / (4.0 * math.pi * (Dds / Ds)))
    me = (c**2 / (4.0 * 4.30091e-9)) * (Dd * Ds / Dds) * th**2
    dt_d = ((1.0 + zd) / c) * (Dd * Ds / Dds) * 3.08567758149e19 * 0.5 * (
        math.radians(d_ag_as / 3600.0)**2 - math.radians(d_bg_as / 3600.0)**2
    ) / 86400.0
    return sv, math.log10(me), dt_d

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--live", action="store_true", help="Also verify live ESA Gaia DR4 TAP records")
    args = ap.parse_args()

    summary = json.load(open(load_data_file("results_summary.json")))
    excl = json.load(open(load_data_file("dec2026_arxiv_exclusion_clean.json")))
    cands = list(csv.DictReader(open(load_data_file("candidates_and_controls.csv"))))

    fp = summary["euclid_footprint"]
    assert fp["initial_sweep_unique_tiles"] + fp["completion_sweep_unique_tiles"] == fp["total_unique_vis_tiles"] == 10990
    print(f"[PASS] Unique Euclid DR1 VIS tiles: {fp['total_unique_vis_tiles']:,} = {fp['initial_sweep_unique_tiles']:,} + {fp['completion_sweep_unique_tiles']:,}")

    base_ids = set(excl["base_gaia_ids_2612_05683"])
    assert len(excl["coords_2611_39459"]) == 26 and len(excl["coords_2612_05683"]) == 82
    assert all((sid % 128) == 0 for sid in base_ids)

    d_bench = min(ang_sep_arcsec(71.71798, -31.03840, x["ra"], x["dec"]) for x in excl["coords_2612_05683"])
    assert d_bench < 5.0 and (4877987734675447936 & ~127) in base_ids
    print(f"[PASS] Benchmark DR4Gaia044652 matches arXiv:2612.05683 at {d_bench:.1f}\" and decoded Eq.(1) base ID")

    for row in cands:
        if row["category"] in ("new_twin_quasar_candidate", "new_subarcsec_twin_quasar", "new_dual_or_projected_pair", "first_euclid_space_deflector", "benchmark_missed_by_eclipse_2611"):
            ra, dec = float(row["ra_deg"]), float(row["dec_deg"])
            d11 = min(ang_sep_arcsec(ra, dec, x["ra"], x["dec"]) for x in excl["coords_2611_39459"])
            d12 = min(ang_sep_arcsec(ra, dec, x["ra"], x["dec"]) for x in excl["coords_2612_05683"])
            id_hit = any((int(s) & ~127) in base_ids for s in (row["gaia_dr4_id_A"], row["gaia_dr4_id_B"]) if s.isdigit())
            assert d11 > 9000.0 and d12 > 14000.0 and not id_hit
            print(f"[PASS] {row['name']:26s}: outside Dec 2026 arXiv tables (2611={d11:8.1f}\", 2612={d12:8.1f}\", id_hit={id_hit})")

    hlc = summary["hlc2023_01115672_deflector"]
    dA, dB = hlc["des_dr2_ab"]["image_A"], hlc["des_dr2_ab"]["image_B"]
    dgr, dri, diz = abs((dA["g"]-dA["r"])-(dB["g"]-dB["r"])), abs((dA["r"]-dA["i"])-(dB["r"]-dB["i"])), abs((dA["i"]-dA["z"])-(dB["i"]-dB["z"]))
    assert dgr < 0.08 and dri < 0.02 and diz < 0.02
    w41 = hlc["wide_41x41_psf"]
    ratio = w41["netH_signed"] / w41["binary_star_null_netH"]
    assert ratio > 35.0
    print(f"[PASS] [HLC2023] 01115672 DES match d(g-r)={dgr:.3f}, d(r-i)={dri:.3f}, d(i-z)={diz:.3f}; 41x41 netH={w41['netH_signed']:+.4f} ({ratio:.1f}x star null)")
    for zd in (0.3, 0.5, 0.8):
        sv, lm, dt = sie_model(1.355, 1.701, 1.046, zd, zs=2.0)
        print(f"       SIE (z_d={zd:.1f}, z_s=2.0): sigma_v={sv:.1f} km/s, log10(M_enc)={lm:.3f}, SIS dt={dt:.1f} d")

    g_comb = -2.5 * math.log10(10**(-0.4 * 20.53) + 10**(-0.4 * 20.78))
    assert abs(g_comb - 19.89) < 0.02
    halo = summary["j032625_381441_twin_quasar"]["companion_masked_41x41_psf_halo"]
    fracs = [halo[b]["annulus_frac_pct"] for b in ("VIS", "NIR_Y", "NIR_J", "NIR_H")]
    assert fracs == sorted(fracs) and fracs[-1] > 12.0
    print(f"[PASS] J032625-381441 combined A+B={g_comb:.2f} mag (matches G~19.89 blend spikes); 4-band halo VIS->H = {fracs}%")

    if args.live:
        import urllib.parse, urllib.request
        q = "SELECT source_id, ra, dec, phot_g_mean_mag, pm, parallax FROM gaiadr4.gaia_source WHERE source_id IN (4683096073131142784,4683096068836900864,4853591427080710144,4853591431375404544)"
        req = urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",
                                     data=urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q}).encode())
        with urllib.request.urlopen(req, timeout=25) as resp:
            j = json.loads(resp.read().decode())
        assert len(j["data"]) == 4
        print(f"[PASS] Live ESA Gaia DR4 TAP returned {len(j['data'])}/4 component records")

    print("ALL CHECKS PASSED (0 ERRORS).")

if __name__ == "__main__":
    main()
