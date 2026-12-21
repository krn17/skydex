---
id: mpc309-itf-bug-and-rescued-tnos
name: "MPC 309 M00* (110,196 obs), T08 & G96 ITF Bugs + 2026 DW91 & 2015 BO641 Rescues"
batch_count: 2
short_description: "Three new MPC ITF structural bugs (110,566 obs) and two multi-opp TNOs locked across 10 raw DECam precoveries"
claim: "A global 875-observatory geometry audit of all 8,930,405 lines in live MPC itf.txt.gz identifies three previously unreported structural bugs: a 100% column-boundary spillover in Cerro Paranal VST/KiDS (MPC 309 M00*, 110,196 obs / 24,303 clean tracklets reaching r = 25.2, ~3 mag deeper than SDSS 705, including 16,840 silent i-band wraps), a +10.000 hr Hawaii Standard Time offset in ATLAS-Mauna Loa (T08, 178 obs), and a compound -10 hr plus 102-134x cadence compression in Mt. Lemmon (G96 9U99*, 192 obs). Inverting MPC 309 recovers 9/9 trapped known TNOs (0.040 to 0.202 arcsec RMS) and extends Vera Rubin TNO 2026 DW91 to 5 oppositions (13.22 yr, 0.079 arcsec RMS) and 2015 BO641 to 4 oppositions (12.98 yr, 0.100 arcsec RMS) across 10 independent raw DECam precoveries."
claim_type: link
kind: trans-neptunian-object
uat:
  - Trans-Neptunian objects
  - Classical Kuiper belt objects
  - Astrometry
  - Sky surveys
moving: true
discoverer: "Karan Singh (@krn17)"
discovered_date: "2026-12-21"
reported_to: "MPC W84 ADES 2022 accepted (2026-12-21T15:48:41.659_0000CRNk); Zenodo https://doi.org/10.5281/zenodo.25496743"
viewer: solar-orbit
images:
  cutouts:
    - src: findings/assets/mpc309-itf-bug-and-rescued-tnos/dw91_decam_2021_i_n3.webp
      label: "2026 DW91 | CTIO DECam i N3 | 2021-03-04 (7.4 sigma, O-C +0.04,-0.05 arcsec, empty LSDR10)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc309-itf-bug-and-rescued-tnos/dw91_decam_2016_r_n18.webp
      label: "2026 DW91 | CTIO DECam r N18 | 2016-04-08 (5.1 sigma, O-C -0.27,+0.09 arcsec, empty LSDR10)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc309-itf-bug-and-rescued-tnos/bo641_decam_2021_n708_s13.webp
      label: "2015 BO641 | CTIO DECam N708 S13 | 2021-03-17 (9.8 sigma, O-C -0.01,-0.01 arcsec, empty LSDR10)"
      crosshair: [0.50, 0.50]
    - src: findings/assets/mpc309-itf-bug-and-rescued-tnos/bo641_decam_2021_n708_s16.webp
      label: "2015 BO641 | CTIO DECam N708 S16 | 2021-03-18 (9.0 sigma, O-C -0.07,+0.13 arcsec, empty LSDR10)"
      crosshair: [0.50, 0.50]
  fov_arcsec: 16
  scale_label: '16" DECam W84'
coords:
  ra_deg: 179.54000
  dec_deg: -8.65516
  epoch_mjd: 59298.15026
identifiers:
  - "2026 DW91 (K26D91W, MPC 309 M000463 + 5 W84 DECam + 13 X05 Rubin)"
  - "2015 BO641 (_FB008g, MPC 309 K309_00814 + 5 W84 DECam + 15 T09 + 409 X05)"
  - "MPC 309 M00* (110,196 obs, 2,661 tile IDs)"
  - "MPC T08 2018-12 (178 obs, 39 tracklets)"
  - "MPC G96 9U99* 2009-10-30 (192 early obs, 90 tracklets)"
summary_rows:
  - label: "Bug 1: MPC 309 M00*"
    value: "110,196 obs (100% inverted)"
    dim: "r:+33, g:+67, u:+76, i:+89 spillover; 16,840 silent i-wraps; 9/9 known TNOs 0.040-0.202 arcsec RMS"
  - label: "Bug 2: MPC T08 (2018-12)"
    value: "178 obs (+10.000 hr HST->UTC)"
    dim: "0/178 -> 178/178 night; 6 tracklets 0.201-0.970 arcsec Horizons RMS vs 156-484 arcsec raw"
  - label: "Bug 3: MPC G96 9U99*"
    value: "192 obs (diagnosed compound)"
    dim: "-10 hr drop + 102-134x dt compression (4-5s vs ~555s); 4 tracklets 0.15-0.63 arcsec; needs FITS headers"
  - label: "2026 DW91 (K26D91W)"
    value: "5 opp, 13.22 yr, 0.0785 arcsec RMS"
    dim: "a=41.874 AU, e=0.095, i=24.42 deg; 5 DECam frames over empty LSDR10 (trials-corr 95% CL p_FP < 2.1e-4)"
  - label: "2015 BO641 (_FB008g)"
    value: "4 opp, 12.98 yr, 0.1004 arcsec RMS"
    dim: "a=45.869 AU, e=0.168, i=27.82 deg; 5 DECam frames (4 clean empty LSDR10, S11 +3.3s blend excl; p_FP < 3.2e-4)"
viewer_data:
  el:
    a: 41.873645
    e: 0.094529
    i: 24.41622
    node: 345.23165
    peri: 271.32548
    M0: 289.83249
    n: 0.0036374
    epoch: 2457000.5
  obs_jd: [2456342.74049, 2456342.74517, 2456342.74984, 2456342.75451, 2456342.7592, 2457486.64097, 2457814.73753, 2459277.66999, 2459277.67283, 2459298.65063]
  orbits_file: findings/code/mpc309-itf-bug-and-rescued-tnos/orbits.csv
reproduce:
  command: python3 findings/code/mpc309-itf-bug-and-rescued-tnos/verify_mpc309_and_tnos.py
  files:
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/orbits.csv
      label: 11-body REBOUND barycentric orbital elements for 2026 DW91 and 2015 BO641
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/astrometry_2tnos_mpc80.txt
      label: 19 strict 80-column MPC80 observations (rescued 309 + precovered W84)
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/astrometry_w84_ades2022.psv
      label: ADES 2022 PSV astrometry for all 10 raw CTIO DECam W84 precoveries
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/table1_mpc309_horizons.csv
      label: MPC 309 four-filter calibrations and 9/9 trapped known multi-opposition TNOs
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/table2_t08_g96_horizons.csv
      label: MPC T08 (+10h) and G96 9U99* JPL Horizons verification table
    - path: findings/code/mpc309-itf-bug-and-rescued-tnos/verify_mpc309_and_tnos.py
      label: Offline verification script checking MPC 309 spillover inversion and MPC80 integrity
---

![Summary Figure](findings/assets/mpc309-itf-bug-and-rescued-tnos/mpc_itf_forensics_fig1.webp)

## Overview

Building on David Jimenez Alba's discovery of the SDSS Stripe 82 (`MPC 705`) right-ascension mirror bug (`https://skydex.org/mpc-itf-stripe82-ra-reflection`) and our four rescued `MPC 705` TNOs (`https://skydex.org/mpc705-four-unmirrored-tnos`, Zenodo `10.5281/zenodo.25479319`), we audited topocentric target altitude, solar altitude, and solar elongation across all `8,930,405` lines (`875` observatory codes) in live `itf.txt.gz`.

## Three Newly Discovered Structural ITF Bugs (`110,566` Observations)

1. **MPC `309` (`M00*`, Cerro Paranal VST/KiDS, `110,196` observations, `2011-2016`):** Concatenated `DD.ddddddHH` (`line[23:34]`) had `HALF_EXP_DAYS[filt]` added as an 8-decimal float (`r: +33`, `g: +67`, `u: +76`, `i: +89`), producing `93,356` (`84.72%`) illegal RA hours `33-99` and `16,840` (`15.28%`) silent `i`-band wraps into `00-12h` (`-11h = -165 deg` error plus `+0.000001 d` carry). Exact integer subtraction of `(33, 67, 76, 89) * 1e-8` restores `110,196/110,196` (`100.00%`) to legal `00-23h`, `alt > 15 deg`, and `elong > 45 deg`, verified across all 4 filters (`0.109"` to `0.238"`, `0/20` raw controls), `75/115` (`65.2%`) bright recovery vs `1/115` (`0.9%`) raw, `24,303` clean linear tracklets (`731` slow), and `9/9` known multi-opposition TNO tracklets (`0.040"` to `0.202"` RMS, including two tracklets of `a = 204 AU, e = 0.889` SDO `(652920) 2014 GR53`).
2. **MPC `T08` (`ATLAS-Mauna Loa`, `2018-12-06..10`, `178` observations / `39` tracklets):** Hawaii Standard Time (`UTC - 10h`) submitted as UTC on blank-magnitude 6-decimal lines (`0/178` raw -> `178/178` night after `+10.000h`), verified on 6 multi-observation tracklets (`0.201"` to `0.970"` Horizons RMS vs `155.9"` to `483.9"` raw).
3. **MPC `G96` (`Mt. Lemmon`, `2009-10-30 9U99*`, `192` early observations / `90` tracklets):** Compound clock corruption combining `-10.0h` (`10:xx -> 00:xx`) with `102.4x` to `133.7x` inter-frame cadence compression (`4.3-5.2s` stamped vs `531-578s` true spacing), verified on 4 numbered asteroids (`0.15"` to `0.63"` vs `42"` to `52"` at `+7h` and `129"` to `163"` raw). Requires original FITS headers for full multi-frame repair.

## Two Rescued Multi-Opposition TNOs (`10` Raw CTIO DECam `W84` Precoveries)

- **`2026 DW91` (`K26D91W`):** 1-opposition Vera Rubin (`X05`, `n=13`) + rescued 2013 `MPC 309` (`M000463`, `n=5`) + 5 independent raw DECam precoveries across `2016`, `2017`, and `2021` (5 CCDs, empty Legacy DR10 sky `-0.8` to `+0.8 sigma`; matched-radius `2.0 px` trials-corrected 95% CL pixel-only `p_FP = 2.08e-4 < 2.1e-4`) -> **5 oppositions (`13.224 yr`, `n=23`), `0.0785"` 1D RMS**.
- **`2015 BO641` (`_FB008g`):** 2-opposition MPC (`2015 T09 + 2026 X05`, `n=424`) + rescued 2013 `MPC 309` (`K309_00814`, `n=4`) breaks a `+-1.4"` blind degeneracy and predicts 5 raw DECam detections across `2021-03-17..19` and 5 CCDs (`SNR = 5.2-9.8`; `S11` overlaps a faint `+3.3 sigma` Legacy DR10 knot and is excluded from clean statistics; 4 empty-sky frames give trials-corrected 95% CL pixel-only `p_FP = 3.11e-4 < 3.2e-4`) -> **4 oppositions (`12.978 yr`, `n=433`), `0.1004"` 1D RMS**.

## Archival Acknowledgments & Caveats

Raw DECam imagery comes from NOIRLab Astro Data Archive programs `2014B-0404` (DECaLS), `2019A-0305` (DELVE), `2020A-0906`, `2020B-0288`, and `2021A-0149`. Three 2-opposition `309+MPC` candidates lacking 3rd-opposition DECam precoveries (`2026 ED131`, `2015 FY489`, `2015 KY418`) and an unresolved 140-observation daytime cluster in `MPC 608` (2004-04-21) remain unconfirmed. Full 110,196-line repaired `MPC 309` catalog, 24,303 clustered tracklets, and AASTeX631 *RNAAS* manuscript are archived in `https://github.com/krn17/mpc-itf-global-forensics`.
