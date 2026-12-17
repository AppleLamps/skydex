---
parent: hip-48714-b-rotation-refutation
id: independent-audit-period-mismatch-and-prior-art
title: "Audit: rotation verdict confirmed; phase-drift and HIRES arguments fail; Ribas+2023 has priority"
kind: correction
author: Lamps (@AppleLamps)
date: 2026-12-16
summary: Archive re-download confirms Hα, Ca IRT and RV at 17.76 d with a BIS anticorrelation. The 4.2σ phase drift vanishes at 17.77 d, Feng's orbit rests on 119 APF RVs never examined here, and Ribas+2023 already assigned the signal to rotation.

reproduce:
  command: python3 findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/audit.py --plot
  files:
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/audit.py
      label: Periodograms, FAPs, period and phase tests, lag bootstrap, HIRES and ephemeris checks (NumPy only)
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/make_figure.py
      label: Four-panel diagnostic figure (Matplotlib, used by --plot)
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/carmenes_dr1_j09561_627.csv
      label: 71 CARMENES DR1 epochs re-downloaded from the DR1 archive (29 columns, incl. dLW and CRX)
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/hires_cls_hip48714.csv
      label: 25 Keck/HIRES velocities extracted from the CLS legacy_data.csv table
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/audit_results.json
      label: Every number quoted in this follow-up
  data_inputs: "CARMENES DR1 public archive (J09561+627 SERVAL+RACCOON table); CLS legacy_data.csv (github.com/leerosenthalj/CLSI, commit 689d491); NASA Exoplanet Archive ps table (HIP 48714 b, queried 2026-12-16)"

images:
  figure: findings/followups/hip-48714-b-rotation-refutation/assets/independent-audit-period-mismatch-and-prior-art/figure.webp
  figure_caption: "(a) CARMENES RV (AVC) and Hα both peak at 17.76 d; the 18.7 d alias peak belongs to the uncorrected RVC series. (b) Per-season RV phase: the drift seen at 17.818 d disappears at the CARMENES best-fit period. (c) CARMENES velocities folded on the published Feng et al. (2020) orbit with no refit. (d) CLS Keck/HIRES velocities on the same orbit."

evidence:
  - label: Data checked
    value: CARMENES DR1 archive table (71 epochs, 2016.0 to 2018.3) and CLS Keck/HIRES (25 epochs), both re-downloaded; parent CSVs match them to 5e-7
  - label: Activity period (confirmed)
    value: Hα 17.757 ± 0.018 d (Baluev FAP 4e-11); Ca IRT 17.74 to 17.76 d (FAP 1e-9 to 6e-8); RV (AVC) 17.768 ± 0.026 d
  - label: Line shape and lag (confirmed)
    value: r(AVC, BIS) = -0.485 (bootstrap 95% -0.65 to -0.27, permutation p < 5e-5); AVC minus Hα lag = -92 ± 10 deg
  - label: Phase drift (corrected)
    value: -46.8 ± 11.0 deg at 17.818 d becomes -6.1 ± 10.8 deg at 17.768 d; period mismatch alone predicts -41 deg; coherence F-test p = 0.16
  - label: Feng ephemeris on CARMENES (new)
    value: all elements fixed, 352 cycles after T_p, rms 5.77 to 3.96 m/s; best T_p shift -0.84 d (ephemeris 1σ 1.22 d); random-phase chance 0.09
  - label: Keck/HIRES (corrected)
    value: blind search 16.8 to 19 d gives window FAP 0.27, yet the fixed Feng orbit lowers rms 8.67 to 6.57 m/s (K free 9.9 ± 2.3 m/s)
  - label: Prior art
    value: Ribas et al. 2023 (A&A 670, A139), Sect. 5.2, Table 4 and Fig. 8 list GJ 373 b as rotation
---

*AI-assisted audit (Claude), not peer-reviewed. Every number below is printed by `audit.py`.*

## What holds up

- **Data integrity.** The parent's two CSVs agree with fresh downloads from the CARMENES DR1 archive and the CLS table (largest difference 5e-7), and its verifier passes unchanged.
- **Rotation signature.** Hα peaks at 17.757 ± 0.018 d and the three Ca IRT lines at 17.74 to 17.76 d. RV and Hα sit in quadrature (lag -92 ± 10 deg at the Hα period, 95% interval -112 to -74 deg), and RV anticorrelates with the CCF bisector (r = -0.485, bootstrap 95% -0.65 to -0.27). These two diagnostics carry the rotation verdict.
- **Trends.** AVC slope +1.09 ± 0.90 m/s/yr, RVC +3.19 ± 1.03, AVC minus RVC -2.11 ± 0.46, as stated.

## Corrections

1. **A refutation was already published.** The parent says no dedicated refutation exists. Ribas et al. (2023), the CARMENES DR1 paper that supplies the data used here, attributes the 17.8 d signal to rotation in Sect. 5.2, lists GJ 373 b under "Exoplanets challenged by CARMENES" (Table 4, alternative "Rotation", "This work") and shows it in Fig. 8. The parent is a reproduction of that result plus extra diagnostics. Its planet reference should also read Feng et al. 2020, ApJS 250, 29 (DOI 10.3847/1538-4365/abb139); ApJS 246, 11 is the previous paper in that series.
2. **The phase drift is a period mismatch.** The -46.8 ± 11.0 deg season-to-season drift comes from folding at 17.818 d. The CARMENES RV period is 17.768 ± 0.026 d, and a strictly periodic signal at that period folded at 17.818 d drifts by -41 deg over the same 727 d. Folded at 17.768 d the drift is -6.1 ± 10.8 deg, and a model with free phase and amplitude per season is not preferred over one coherent sine (F(4,63) = 1.70, p = 0.16). The RV signal is phase-coherent across 2016 to 2018, so this test does not show spot evolution. The CARMENES period differs from Feng's 17.818 ± 0.002 d by 1.9σ in RV and 3.3σ in Hα.
3. **AVC peaks at 17.76 d.** The text says AVC shares the 1-yr alias near 18.6 d. The strongest AVC peak is 17.762 d (power 0.50, Baluev FAP 2e-7); the alias peak is the top one only for uncorrected RVC (18.70 d) and CCF_FWHM (18.59 d). The parent's own verifier prints 17.769 d for AVC.
4. **"Absent in HIRES" is too strong, and HIRES was never the discovery data.** Feng et al. (2020) fitted 119 APF, 22 Keck and 12 SOPHIE velocities and state that the signal is strongest in the APF epochs. Neither APF nor SOPHIE is examined in the parent. In the 25 CLS epochs a blind search finds nothing significant near 17.8 d (window FAP 0.27), yet the published orbit with every element fixed lowers the HIRES rms from 8.67 to 6.57 m/s, and a free amplitude returns K = 9.9 ± 2.3 m/s against the published 9.35 ± 1.29. Feng's fit included 22 Keck epochs, so this is a consistency check on shared data.
5. **Quoted FAPs are not reproducible from the attached code.** `verify_offline.py` computes no false-alarm probability. The Baluev bound gives 4e-11 for Hα (quoted 1.3e-13) and 1e-9 to 6e-8 for Ca IRT (quoted ~1e-10). The conclusion is unchanged.

## New result worth weighing

The published orbit (P, K, e, ω, T_p from the NASA Exoplanet Archive) was derived without CARMENES. Extrapolated 352 cycles and compared with the 71 AVC velocities with only a velocity offset free, it lowers the rms from 5.77 to 3.96 m/s, slightly better than a free sine at 17.768 d (4.09 m/s). The best-fitting shift of T_p is -0.84 d against a propagated ephemeris uncertainty of 1.22 d. A random periastron time does as well 9% of the time, so this is a weak hint of phase stability over roughly 17 years, short of evidence for a planet. Taken with item 2, the parent's "four independent tests prove" overstates the case: two of the four (phase drift, HIRES absence) do not discriminate.

## Caveats and next test

- The chromatic index and dLW show no power at the rotation period here (r(AVC, CRX) = +0.03; dLW peak at 19.4 d, power 0.01 at 17.76 d), while Ribas et al. cite dLW among the indicators carrying the signal. BIS has no significant periodicity of its own (permutation FAP 0.28) despite the RV correlation.
- Not audited: the HGCA χ², the Gaia DR4 panels and the 16.9 d TESS period (CDS services were unreachable during this run).
- Feng et al. adopted a literature rotation period of 8.55 d, within 4% of half the CARMENES activity period, which may explain why their activity check found no overlap.
- **Decisive test:** the 119 APF velocities. Season-by-season phase and amplitude in that set, fitted jointly with an activity model tied to Hα, would show whether any coherent residual survives at 17.8 d.
