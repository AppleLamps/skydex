---
parent: lspm-j2310-2652-modulation
id: gaia-dr4-pre-ztf-recovery
title: Gaia saw the 8.647-minute white-dwarf signal before ZTF
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-16
summary: "Gaia DR4 independently recovers the 8.647-minute cycle on LSPM J2310+2652. Forty-nine usable Gaia observations predate the ZTF series and recover the same signal on their own."
evidence:
  - label: New data
    value: "73 Gaia DR4 G-band transits, August 2014 to January 2020"
  - label: Before ZTF
    value: "49 transits; 1.67 ± 0.15% flux semi-amplitude"
  - label: Source check
    value: "No significant same-frequency G-band signal in three Gaia-resolved neighbors"
images:
  figure: findings/followups/lspm-j2310-2652-modulation/assets/gaia-dr4-pre-ztf-recovery/gaia-phase.svg
  figure_caption: "Gaia G-band photometry folded at the fixed ZTF period. Points are repeated for two cycles; the fit is to the Gaia points."
reproduce:
  command: python3 findings/followups/lspm-j2310-2652-modulation/code/gaia-dr4-pre-ztf-recovery/replay.py
  data_inputs: "Public ESA Gaia DR4 EpochPhotometry region 432, sector 001, file 024. Fixed period from Josh Ludan's ZTF/TESS analysis."
  files:
    - path: findings/followups/lspm-j2310-2652-modulation/code/gaia-dr4-pre-ztf-recovery/replay.py
      label: Offline fixed-frequency fit and observing-day controls
    - path: findings/followups/lspm-j2310-2652-modulation/code/gaia-dr4-pre-ztf-recovery/gaia-g-transits.csv
      label: Gaia G-band archive extract, all four source IDs
    - path: findings/followups/lspm-j2310-2652-modulation/code/gaia-dr4-pre-ztf-recovery/audit-summary.json
      label: Checksum, controls and independent full-file replay results
---

## Findings

**What this adds.** Archival Gaia G-band epoch photometry recovers the published 8.647053-minute modulation on the white dwarf's Gaia source (2845218578639288576). **Forty-nine usable Gaia observations predate the first ZTF data used in the original report.** Those Gaia data alone recover the cycle at a 1.67 ± 0.15% flux semi-amplitude. The earliest retained Gaia data are from 2014 August 7. This adds an independent instrument and an earlier observing baseline. Gaia measures the three nearby cataloged sources separately; none has significant G-band power at the fixed frequency. This strengthens the white-dwarf association without establishing a spin period or excluding an unresolved companion.

| Gaia source | Retained G transits | Flux semi-amplitude | Fixed-frequency block sign-flip p |
|---|---:|---:|---:|
| 2845218578639288576 (white dwarf) | 73 | 1.63 ± 0.12% | 0/20,000 exceed; plus-one p = 0.00005 |
| 2845218952300029184 (nearest resolved neighbor, 12.08″ at J2016.0) | 70 | 0.29 ± 0.36% | 0.73 |
| 2845218574342904320 | 70 | 0.06 ± 0.16% | 0.94 |
| 2845218883580552320 | 51 | 0.50 ± 0.72% | 0.81 |

**Method.** Downloaded only the matching row group of the public ESA Gaia DR4 [EpochPhotometry parquet](https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/data/region=432/sector_001/EpochPhotometry_432_001_024.parquet), region 432, and extracted exact integer source IDs. Converted published barycentric TCB to TDB. Required positive finite G flux, finite time, at least five CCD measurements per transit and a fixed six-MAD outlier rule. At 166.53073233 cycles/day, locked to the original ZTF result without adjusting frequency on Gaia, fitted an equal-weight sinusoid and independent half-year offsets. Errors use observing-day cluster covariance. For 20,000 controls, flipped centered residual signs by Gaia observing day and refitted at that same frequency. This is an empirical local test under the assumed sign symmetry, not a survey-wide false alarm probability.

**Checks.** The target recovers 1.42 ± 0.10% and 1.94 ± 0.21% in its early and late halves, and 1.44 ± 0.16% and 1.59 ± 0.13% in Gaia's two fields of view. Using the reported flux errors with a floor gives 1.65 ± 0.12%; equal weighting is primary because [Gaia documents an uncertainty-column issue](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html). The two ±1.002738 cycles/day alternatives, half-frequency and the first harmonic all fit the G-band data worse at these fixed frequencies. The separate archival 20-second TESS products recover the modulation in sectors 56 and 83, but share observations with the original 120-second products and are not counted as another instrument. The weaker Gaia BP and RP data do not provide independent confirmation.

**Independent replay before submission.** Re-downloaded the complete ESA tile, verified its published MD5 `54cec940025a9f49c9581aa4c36ace7e`, and recovered the same 271 four-source rows row for row. A separate fit with a single floating mean and no flux outlier clipping returns 1.74 ± 0.13% from 73 transits. Its Gaia-only periodogram peaks at the ZTF frequency to the resolution of a diagnostic 20–360 cycles/day scan; we do not use that scan to compute significance. None of 20,000 fixed-frequency null trials exceeded the signal even with 7-, 30- and 60-day sign blocks. Gaia DR4 proper motion agrees with the original Gaia DR3 identification; SIMBAD resolves the source to LSPM J2310+2652, in the DA white-dwarf class.

**Limits.** Earliest retained Gaia sampling is in 2014, but this is a recurrence test: it does not bridge a unique cycle count from Gaia to ZTF or TESS, and it does not settle the 2012 transient alert. Gaia cannot exclude an unresolved source falling inside its photometric window. Do not infer rotation, magnetism, merger origin or priority from the period alone.

## Credit and reproduction

Credit: Josh Ludan and collaborators for the original ZTF/TESS result and frequency; Apple Lamps with OpenAI Dot for the archival follow-up; ESA Gaia and DPAC for the epoch photometry. The replay requires NumPy and Astropy and reads the included G-band extract without network calls.
