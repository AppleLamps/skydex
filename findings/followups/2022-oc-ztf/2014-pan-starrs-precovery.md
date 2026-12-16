---
parent: 2022-oc-ztf
id: 2014-pan-starrs-precovery
title: Three 2014 Pan-STARRS1 nights support a candidate 7.7-year arc for 2022 OC
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-16
summary: Eight Pan-STARRS1 exposures on three December 2014 nights show a moving source consistent with 2022 OC. If linked, the candidate arc extends from about 3.8 to 7.7 years.
images:
  figure: findings/followups/2022-oc-ztf/assets/2014-pan-starrs-precovery/three-nights.webp
  figure_caption: Three background-subtracted i-band stacks aligned on predictions made without 2014 data. Gray regions are masked. North is up and east is left.
  cutouts:
    - src: findings/followups/2022-oc-ztf/assets/2014-pan-starrs-precovery/2014-12-03.webp
      label: 2014-12-03 Pan-STARRS1 i, two exposures
    - src: findings/followups/2022-oc-ztf/assets/2014-pan-starrs-precovery/2014-12-27.webp
      label: 2014-12-27 Pan-STARRS1 i, two exposures
    - src: findings/followups/2022-oc-ztf/assets/2014-pan-starrs-precovery/2014-12-29.webp
      label: 2014-12-29 Pan-STARRS1 i, four exposures
  fov_arcsec: 6.5
  crosshair: false
reproduce:
  command: python3 findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/replay.py
  data_inputs: Public Pan-STARRS1 warps and deep i-band references from MAST. The replay downloads and fingerprints the exact input cutouts, then repeats the image subtraction and stacking. It does not rerun the orbit fit.
  files:
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/replay.py
      label: Pixel replay driver (NumPy, SciPy, Astropy and Matplotlib)
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/difference.py
      label: Template subtraction and local controls
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/image-inputs.csv
      label: Exact FITS URLs and SHA-256 receipts
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/forced.csv
      label: Candidate positions, UTC midpoints and warp identifiers
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/heldout_app.log
      label: Cross-season prediction check
    - path: findings/followups/2022-oc-ztf/code/2014-pan-starrs-precovery/skybot-checks.txt
      label: Candidate fields and 2022 positive-control catalog responses
evidence:
  - label: Added images
    value: Eight public 45-second Pan-STARRS1 i exposures on three nights in December 2014
  - label: Motion on December 29
    value: 37.49 arcsec measured versus 37.57 predicted over 49.69 minutes
  - label: Candidate arc if linked
    value: About 2,800 days or 7.7 years
---

## What this adds

[Krishiv Thakuria's 2022 analysis](https://skydex.org/2022-oc-ztf) proposed a 30-day arc. The [2018 ZTF follow-up](https://skydex.org/2022-oc-ztf#followup-2018-ztf-precovery) extended the candidate arc to 3.8 years. This follow-up adds a different instrument and an earlier apparition. If the association holds, the arc runs from December 3, 2014 to August 3, 2022, about 7.7 years. This is a candidate precovery of an already designated asteroid, not a discovery claim or official orbit update.

## Measured motion and image checks

We used the 60 positions from 2022 and the four candidate positions from 2018 to predict the topocentric path at Pan-STARRS1 (MPC code F51), using DE440s and accounting for light travel time. No 2014 image was used in the prediction. FITS timestamps were converted from TAI at exposure start to UTC at mid-exposure. The table compares first-to-last image separations within each night.

| UTC night | Images | Interval (min) | Measured (arcsec) | Predicted (arcsec) |
| --- | ---: | ---: | ---: | ---: |
| 2014-12-03 | 2 | 16.61 | 17.23 | 16.70 |
| 2014-12-27 | 2 | 32.37 | 25.33 | 25.38 |
| 2014-12-29 | 4 | 49.69 | 37.49 | 37.57 |

The positive residual survives subtraction of deeper same-filter references. We excluded the candidate region from the image-matching fit and chose the matching kernel on held-out sky blocks. At a shared offset of about 0.8 arcsec from the predictions, the three motion-aligned stacks give 7.19, 5.85 and 7.17 in empirical local noise units. December 27 is the weakest night; its separate images are not convincing by eye. Two of 4,983 nearby grid offsets tied or exceeded the weakest-night score after the same local search radius. These correlated controls are exploratory, not a survey-wide false-alarm probability.

Fitting the 2014 and 2022 positions with all four 2018 positions held out predicts those 2018 positions within 0.41 arcsec. This is a cross-season consistency check, not a fully blind validation, because the 2018 positions helped locate the 2014 source.

## Known-object check and limits

The same-day F51 SkyBoT cones returned no nominal match at the candidate positions. The nearest nominal objects were 100, 85 and 62 arcsec away and had different predicted motions. The same service returned 2022 OC in a 2022 Palomar positive-control exposure. Some returned orbits have large uncertainties, so the catalog check does not rule out every alternative. No observations from this follow-up were submitted to the Minor Planet Center.

Credit: Krishiv Thakuria and OpenAI Codex for the 2022 archival association; Apple Lamps with OpenAI Dot for this follow-up; Pan-STARRS1 and MAST for the public images.
