---
parent: tootie-dec2014-c33
id: decam-trail-remeasurement
title: Remeasuring Tootie's March 10 DECam trails
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-16
summary: "Remeasuring three March 10 trails reduces orbit-fit RMS from 0.34 to 0.23 arcsec on the same 11 observations. Two other exposures show candidate trails moving as predicted; neither extends the arc."
evidence:
  - label: Same 11 observations
    value: "0.342 to 0.228 arcsec angular RMS in the same orbit model"
  - label: Additional candidate images
    value: "Two held-out March 10 exposures; measured motion agrees with prediction to 0.32 arcsec"
  - label: Scope
    value: "Same telescope and night; no new observing night or novelty claim"
images:
  figure: findings/followups/tootie-dec2014-c33/assets/decam-trail-remeasurement/march10-trails.webp
  figure_caption: "Five calibrated DECam r-band cutouts centered on the measured trail locations. The first two are candidate measurements from separate exposures not used in the fit. The last three remeasure existing observations. Pixel values are interpolated to north-up/east-left and displayed with a local linear stretch; no trail filtering was used for the picture."
reproduce:
  command: "python3 findings/followups/tootie-dec2014-c33/code/decam-trail-remeasurement/replay.py"
  data_inputs: "Public NSF NOIRLab DECam calibrated CCD images, HDU 17 (S19), and the parent NSC DR2 astrometry and two-body fitter; requires NumPy, SciPy, Astropy, and Matplotlib."
  files:
    - {path: findings/followups/tootie-dec2014-c33/code/decam-trail-remeasurement/measurements.csv, label: "Five measured centers and exact public archive IDs"}
    - {path: findings/followups/tootie-dec2014-c33/code/decam-trail-remeasurement/replay.py, label: "Same-row fit comparison and calibrated pixel figure"}
    - {path: findings/followups/tootie-dec2014-c33/code/decam-trail-remeasurement/pixel-controls.py, label: "Fixed-center matched trail, point, and perpendicular filters; shifted sky controls"}
    - {path: findings/followups/tootie-dec2014-c33/code/decam-trail-remeasurement/pixel-results.txt, label: "Pixel test replay results"}
---

## Findings

**Three published March 10 observations hold up in the calibrated images.** The 04:39, 05:08, and 06:25 UTC exposures show elongated sources aligned with the expected motion. A fixed-center trail test returned robust local scores of 6.3, 7.3, and 7.1. The weaker 01:31 observation scored 3.7 with the same filter and was left out of both fits. With the same 11 observations and the parent's topocentric, light-time-corrected two-body model, replacing only the three long-exposure catalog positions with trail centroids reduced the angular RMS from **0.342″ to 0.228″**. This is an improvement in agreement within the existing data, not a test of a long-range prediction.

**Two additional candidate positions.** The images at 03:14 and 04:25 UTC were not in the original 12-position fit. The fitted centers are given in ICRS, with no claim of precision at the last listed digit.

| Mid-exposure UTC (2014-03-10) | Exposure | RA (°) | Dec (°) | Fixed-center trail score |
| --- | --- | ---: | ---: | ---: |
| 03:14:27.166 | tu2219086 | 153.20664823 | −2.00138758 | 6.7 |
| 04:25:10.682 | tu2218870 | 153.19820302 | −1.99556799 | 6.1 |

The centroids moved **37.1″ in 70.7 minutes**, agreeing with the nominal displacement vector to **0.32″**. Trail fits along the predicted motion outperformed fits with a perpendicular trail or a stationary point. At each candidate's fixed sky position, the other exposure showed no comparable peak. Centroids from two reductions of each exposure agree within 0.08″, but both reductions share photons and one is materially less significant. These are candidate positions, not independent nights; neither was used in the 11-row comparison.

**Controls.** The replay uses a Gaussian template with the image header FWHM, smeared over 500 seconds in the nominal direction, with local annular background subtraction. On a 2″ shift grid, 10 of 1,696 control paths scored at least 5 in two of the three remeasured exposures; 8 of 1,461 did so in both candidate exposures. These are descriptive local counts on overlapping cutouts at fixed shifts, not independent trials or global false-alarm probabilities. The controls, alternate reductions and cross-epoch checks are why the added rows remain candidates.

**Limits and credit.** No confirmed new night, official identification, or discovery priority is claimed. The March 1 signal lacked a second qualifying exposure and is not included. The March 17 DECam pointing and the February 22 Pan-STARRS warps did not have usable pixels at the nominal target position. [Peña et al. (2018)](https://doi.org/10.3847/1538-3881/aaaaed) searched the same 2014 HiTS data; the exact trajectory table could not be matched here. Credit to @yaosio for the original linkage, NSF NOIRLab for the calibrated images and catalog, HiTS and the original observing programs, and Apple Lamps with OpenAI Dot for the follow-up.
