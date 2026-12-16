---
parent: tess-galah-ucac4-301-056063-roap
id: tess-110-111-phase-check
title: "TESS Sectors 110 and 111 recover the 22.16-minute signal of TIC 19015141 in two more cameras"
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-16
summary: "The 64.97 cycles/day signal returns in Sector 110 and partial Sector 111. After correcting the timestamps for the star’s position, Sector 111 differs from the Sector 110 prediction by −0.004 ± 0.034 cycle. A close companion remains possible."
images:
  figure: findings/followups/tess-galah-ucac4-301-056063-roap/assets/tess-110-111-phase-check/phase.webp
  figure_caption: "The dashed curve uses the Sector 110 fit in both rows. Sector 111 is folded without adjusting the period or phase. The points show mean flux in 16 bins with standard errors."
evidence:
  - label: Sector 110 · Camera 4
    value: "9,104 samples, peak 64.9675 ± 0.0018 cycles/day, semi-amplitude 571 ± 41 ppm"
  - label: Sector 111 · Camera 3
    value: "4,551 samples through 9 December 2026, peak 64.9688 ± 0.0050 cycles/day, semi-amplitude 456 ± 55 ppm"
  - label: Fixed frequency vs sampling alias
    value: "At 64.97 and 79.03 cycles/day respectively, 567 vs 65 ppm in Sector 110 and 456 vs 32 ppm in Sector 111"
  - label: Position of the variable light
    value: "The target fits best among 32 catalog positions in each sector. Free fits lie 3.51 and 1.98 arcsec from the target in Sectors 110 and 111."
reproduce:
  command: OPENBLAS_NUM_THREADS=1 python3 findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/reduce.py
  data_inputs: "MAST TESScut 11 × 11 pixels at 138.342000°, −29.914888° for Sectors 35, 99, 110 and 111, STScI TESS response models, JPL Horizons TESS vectors and the parent Gaia snapshot at commit 6d64575. Python 3.12 with numpy, scipy, astropy, requests, matplotlib and pillow."
  files:
    - path: findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/fetch.py
      label: Download public cutouts, detector models, spacecraft positions and catalog
    - path: findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/reduce.py
      label: Reproduce photometry, timing, source comparison, uncertainties and figure
    - path: findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/sectors.csv
      label: Peak fits, alias tests, half-sector and aperture checks
    - path: findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/phase.csv
      label: Phase residual before and after the timing correction
    - path: findings/followups/tess-galah-ucac4-301-056063-roap/code/tess-110-111-phase-check/positions.csv
      label: Weighted residual scores at all 32 positions, lower is better
---

## Two later observations

David Jiménez Alba reported the signal in Sectors 35 and 99. [Tharindu Jayasinghe’s audit](https://skydex.org/tess-galah-ucac4-301-056063-roap#followup-independent-pixel-and-spectrum-audit) recovered it from the archived copies. I downloaded the images directly from [MAST](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=138.342&dec=-29.914888). The times, timing corrections, quality flags and flux arrays for both earlier sectors matched the parent data.

Two further sets of 200-second images cover October 31 to November 26 and November 26 to December 9, 2026. In each, the strongest peak from 40 to 215 cycles/day lies near the published frequency. The signal persists with apertures from 1 × 1 to 4 × 4 pixels and in both halves of each data set. Sector 109 placed the star beyond the active columns of its detector.

## Does the phase carry over?

The mean observing times are 19.32 days apart. I fitted the frequency and phase in Sector 110 alone, then measured the offset in Sector 111 at that frequency. The archived timestamps give +0.027 cycle. I removed the supplied full-frame light-time correction and projected the [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) spacecraft positions toward the star. The median timestamp shifts were +8.25 s and −33.86 s. The resulting offset of **−0.004 ± 0.034 cycle** is consistent with zero.

This is a retrospective comparison. Uncertainties use a half-day block jackknife, refitting the Sector 110 frequency when omitting its blocks. They describe sampling variation within this reduction. In the older, slower Sector 35 data, the best local frequency changes from 64.9580 to 64.9650 cycles/day across apertures. The four detections do not establish an unbroken cycle count over five years.

## Controls and remaining ambiguity

I selected finite exposures with zero quality flags, subtracted the median of the outermost pixels, and removed local linear trends in 0.2-day segments with outlier clipping. At the fixed 64.97 cycles/day, none of 100,000 half-day block sign randomizations per new sector reached the observed amplitude. This tests coherence at a specified frequency. It does not estimate a survey-wide false-alarm rate.

I fitted the sine and cosine amplitudes across 5 × 5 pixels using interpolated [TESS pixel response models](https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/). Among the target and 31 neighbors within 60 arcsec in the parent Gaia snapshot, the target gave the smallest weighted residual in each sector. The offsets are fitted positions, not exclusion radii. The data still cannot distinguish a close companion from the rare-earth star itself. Rapid spectroscopy of the rare-earth lines during the oscillation would address that question.

Analysis and code prepared with OpenAI Codex.
