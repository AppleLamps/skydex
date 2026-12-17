---
parent: hip-48714-b-rotation-refutation
id: independent-audit-period-mismatch-and-prior-art
title: "Audit with APF and Gaia data: photometry confirms 17.76 d rotation; RV phase jumps in 2019; Ribas+2023 has priority"
kind: correction
author: Lamps (@AppleLamps)
date: 2026-12-16
summary: Gaia DR4 photometry gives 17.763 ± 0.017 d, matching Hα, and CARMENES RV leads brightness by 101 ± 9 deg as spots predict. Adding the 129 APF discovery RVs, no single period keeps phase (p = 0.0005). Ribas+2023 already assigned the signal to rotation.

reproduce:
  command: python3 findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/audit.py --plot && python3 findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/apf_gaia_test.py --plot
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
      label: Numbers from the CARMENES and HIRES stage
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/apf_gaia_test.py
      label: APF nightly binning, joint CARMENES+APF period and coherence test, Gaia photometry and lags
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/make_figure2.py
      label: Three-panel APF and Gaia figure (Matplotlib, used by --plot)
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/feng2020_table2_hip48714.csv
      label: 164 published velocities (129 APF, 23 Keck, 12 SOPHIE) from VizieR J/ApJS/250/29 table2
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/gaia_dr4_g_epoch_phot.csv
      label: 158 Gaia DR4 G-band epoch photometry transits
    - path: findings/followups/hip-48714-b-rotation-refutation/code/independent-audit-period-mismatch-and-prior-art/apf_gaia_results.json
      label: Numbers from the APF and Gaia stage
  data_inputs: "CARMENES DR1 public archive (J09561+627 SERVAL+RACCOON table); CLS legacy_data.csv (github.com/leerosenthalj/CLSI, commit 689d491); NASA Exoplanet Archive ps table (HIP 48714 b, queried 2026-12-16); VizieR J/ApJS/250/29 table2 (Feng et al. 2020 velocities); Gaia DR4 epoch photometry for source 1051547052218220160"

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
  - label: Gaia photometry (new)
    value: 158 G transits, 2014.7 to 2020.0; period 17.763 ± 0.017 d (Baluev FAP 2e-9), semi-amplitude 4.0 mmag; RV minus brightness lag +101 ± 9 deg, Hα minus brightness -166 ± 9 deg
  - label: APF discovery velocities (new)
    value: 129 exposures on 52 nights; published orbit fixed, rms 7.91 to 5.46 m/s; blind peak 18.01 d (permutation FAP 0.015)
  - label: CARMENES + APF coherence (new)
    value: one sine at free period versus free phase and amplitude per season gives F(10,108) = 3.48, p = 0.0005; at 17.768 d the 2019 APF season sits about 77 deg from the 2016 to 2018 phase
  - label: Feng ephemeris on CARMENES (new)
    value: all elements fixed, 352 cycles after T_p, rms 5.77 to 3.96 m/s; best T_p shift -0.84 d (ephemeris 1σ 1.22 d); random-phase chance 0.09
  - label: Keck/HIRES (corrected)
    value: blind search 16.8 to 19 d gives window FAP 0.27, yet the fixed Feng orbit lowers rms 8.67 to 6.57 m/s (K free 9.9 ± 2.3 m/s)
  - label: Prior art
    value: Ribas et al. 2023 (A&A 670, A139), Sect. 5.2, Table 4 and Fig. 8 list GJ 373 b as rotation
---

*AI-assisted audit (Claude), not peer-reviewed. Every number below is printed by `audit.py` or `apf_gaia_test.py`.*

## What holds up

- **Data integrity.** The parent's two CSVs agree with fresh downloads from the CARMENES DR1 archive and the CLS table (largest difference 5e-7), and its verifier passes unchanged.
- **Rotation signature.** Hα peaks at 17.757 ± 0.018 d and the three Ca IRT lines at 17.74 to 17.76 d. RV and Hα sit in quadrature (lag -92 ± 10 deg at the Hα period, 95% interval -112 to -74 deg), and RV anticorrelates with the CCF bisector (r = -0.485, bootstrap 95% -0.65 to -0.27). These two diagnostics carry the rotation verdict.
- **Trends.** AVC slope +1.09 ± 0.90 m/s/yr, RVC +3.19 ± 1.03, AVC minus RVC -2.11 ± 0.46, as stated.

## Corrections

1. **A refutation was already published.** The parent says no dedicated refutation exists. Ribas et al. (2023), the CARMENES DR1 paper that supplies the data used here, attributes the 17.8 d signal to rotation in Sect. 5.2, lists GJ 373 b under "Exoplanets challenged by CARMENES" (Table 4, alternative "Rotation", "This work") and shows it in Fig. 8. The parent is a reproduction of that result plus extra diagnostics. Its planet reference should also read Feng et al. 2020, ApJS 250, 29 (DOI 10.3847/1538-4365/abb139); ApJS 246, 11 is the previous paper in that series.
2. **The phase drift is a period mismatch.** The -46.8 ± 11.0 deg season-to-season drift comes from folding at 17.818 d. The CARMENES RV period is 17.768 ± 0.026 d, and a strictly periodic signal at that period folded at 17.818 d drifts by -41 deg over the same 727 d. Folded at 17.768 d the drift is -6.1 ± 10.8 deg, and a model with free phase and amplitude per season is not preferred over one coherent sine (F(4,63) = 1.70, p = 0.16). The RV signal is phase-coherent across 2016 to 2018, so the CARMENES data alone do not show spot evolution. The CARMENES period differs from Feng's 17.818 ± 0.002 d by 1.9σ in RV and 3.3σ in Hα. The APF data below do show a phase change, in 2019.
3. **AVC peaks at 17.76 d.** The text says AVC shares the 1-yr alias near 18.6 d. The strongest AVC peak is 17.762 d (power 0.50, Baluev FAP 2e-7); the alias peak is the top one only for uncorrected RVC (18.70 d) and CCF_FWHM (18.59 d). The parent's own verifier prints 17.769 d for AVC.
4. **"Absent in HIRES" is too strong, and HIRES was never the discovery data.** Feng et al. (2020) fitted 119 APF, 22 Keck and 12 SOPHIE velocities and state that the signal is strongest in the APF epochs. Their VizieR table carries 129 APF, 23 Keck and 12 SOPHIE rows for this star. Neither APF nor SOPHIE is examined in the parent. In the 25 CLS epochs a blind search finds nothing significant near 17.8 d (window FAP 0.27), yet the published orbit with every element fixed lowers the HIRES rms from 8.67 to 6.57 m/s, and a free amplitude returns K = 9.9 ± 2.3 m/s against the published 9.35 ± 1.29. Feng's fit included 22 Keck epochs, so this is a consistency check on shared data.
5. **Quoted FAPs are not reproducible from the attached code.** `verify_offline.py` computes no false-alarm probability. The Baluev bound gives 4e-11 for Hα (quoted 1.3e-13) and 1e-9 to 6e-8 for Ca IRT (quoted ~1e-10). The conclusion is unchanged.

## New results from the discovery velocities and Gaia

![(a) Gaia DR4 G photometry folded at 17.76 d. (b) Phase of the RV sine in each CARMENES (filled) and APF (open) season at the CARMENES period and at the joint best period. (c) APF nightly velocities on the published orbit.](findings/followups/hip-48714-b-rotation-refutation/assets/independent-audit-period-mismatch-and-prior-art/figure_apf_gaia.webp)

- **Photometric rotation period.** Gaia DR4 G-band epoch photometry (158 transits, 2014.7 to 2020.0) peaks at 17.763 ± 0.017 d with a 4.0 mmag semi-amplitude (Baluev FAP 2e-9). This matches Hα (17.757 d) and CARMENES RV (17.768 d) and sits 3.2σ below 17.818 d. It replaces the 16.9 d TESS value as the photometric anchor.
- **Photometric spot test.** At the Gaia period, CARMENES RV leads Gaia brightness by 101 ± 9 deg and Hα is offset by -166 ± 9 deg. Dark spots predict +90 deg and about 180 deg. A 0.37% flux semi-amplitude on a star rotating at 1.8 km/s (R = 0.63 R_sun) allows an RV term up to 6.7 m/s, the size of the observed 6 m/s signal. Period, phase and amplitude of the CARMENES RV signal are all accounted for by the photometric spot signal.
- **APF, the discovery data.** The 129 APF exposures fall on 52 nights (2016.9 to 2020.1). The published orbit, fixed, lowers the nightly rms from 7.91 to 5.46 m/s, as expected for the data it was fitted to. A blind search peaks at 18.01 d (permutation FAP 0.015); the APF period is loose (18.02 ± 0.12 d).
- **No single period keeps phase across 2016 to 2019.** CARMENES and APF together (123 points, 1492 d) prefer 17.826 ± 0.013 d as one sine, yet a model with free phase and amplitude per season is strongly preferred at any period between 17.3 and 18.3 d (F(10,108) = 3.48, p = 0.0005). At 17.768 d the three CARMENES seasons and the overlapping APF season sit at 285 to 300 deg, and the 2019 APF season (32 nights) sits at 9 ± 10 deg. At 17.826 d the 2019 season returns to 289 deg while the CARMENES seasons run from 289 to 236 deg. This is the season-to-season phase instability the parent argued for, shown here with data that span the change.
- **Published ephemeris on CARMENES.** The orbit (P, K, e, ω, T_p from the NASA Exoplanet Archive) extrapolated 352 cycles with only an offset free lowers the CARMENES rms from 5.77 to 3.96 m/s; a random periastron time does as well 9% of the time. With the 2019 phase change this carries little weight.

## Caveats and next test

- A planet at 17.818 d plus spots at 17.76 d of similar amplitude would also wander in phase (beat period near 15 yr). These data cannot exclude that mixture; they show that spots alone reproduce what is seen.
- The chromatic index and dLW show no power at the rotation period (r(AVC, CRX) = +0.03; dLW peak at 19.4 d), while Ribas et al. cite dLW among the indicators carrying the signal. BIS has no significant periodicity of its own (permutation FAP 0.28) despite the RV correlation.
- The HGCA row for HIP 48714 lists χ² = 2.14 as the parent states. A supplied Gaia DR4 non-single-star extract lists an acceleration solution with significance 5.3; it was read from the catalogue row and not re-derived, and it has no bearing on a 17.8 d signal. The TESS sectors and the parent's Gaia frame-spin panels were not re-run.
- Feng et al. adopted a literature rotation period of 8.55 d, within 4% of half the activity period, which may explain why their activity check found no overlap.
- **Decisive test:** a joint fit of CARMENES, APF, Keck and SOPHIE with a quasi-periodic activity model tied to Hα and the Gaia light curve, asking whether a strictly periodic 17.818 d term survives.
