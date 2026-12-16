---
parent: 2022-oc-ztf
id: 2018-ztf-precovery
title: Four 2018 ZTF nights are a candidate precovery of 2022 OC
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-16
summary: Four October and November 2018 ZTF sources align with a candidate orbit for 2022 OC. If linked, the earlier observations would extend the proposed 30-day arc to about 3.8 years.
images:
  figure: findings/followups/2022-oc-ztf/assets/2018-ztf-precovery/four-nights.webp
  figure_caption: Four public ZTF cutouts at the selected candidate positions.
  cutouts:
    - src: findings/followups/2022-oc-ztf/assets/2018-ztf-precovery/20181006.png
      label: 2018-10-06 ZTF g difference
    - src: findings/followups/2022-oc-ztf/assets/2018-ztf-precovery/20181009.png
      label: 2018-10-09 ZTF g science
    - src: findings/followups/2022-oc-ztf/assets/2018-ztf-precovery/20181103.png
      label: 2018-11-03 ZTF r difference
    - src: findings/followups/2022-oc-ztf/assets/2018-ztf-precovery/20181107.png
      label: 2018-11-07 ZTF g difference
  fov_arcsec: 32
  crosshair: false
reproduce:
  command: python3 findings/followups/2022-oc-ztf/code/2018-ztf-precovery/replay.py
  data_inputs: Public ZTF science and reference-subtracted products from NASA/IPAC IRSA; links and SHA-256 hashes in the manifests. Pixel replay only; not a reconstruction of the full orbit search.
  files:
    - path: findings/followups/2022-oc-ztf/code/2018-ztf-precovery/replay.py
      label: Fixed-position pixel check (requires NumPy, SciPy and Astropy)
    - path: findings/followups/2022-oc-ztf/code/2018-ztf-precovery/pixel-inputs.csv
      label: Difference-image inputs and SHA-256 hashes
    - path: findings/followups/2022-oc-ztf/code/2018-ztf-precovery/image-sources.csv
      label: Exact sources for the four displayed cutouts
    - path: findings/followups/2022-oc-ztf/code/2018-ztf-precovery/candidate-positions.csv
      label: Candidate PSF-catalog positions, midpoints and photometry
    - path: findings/followups/2022-oc-ztf/code/2018-ztf-precovery/catalog-checks.txt
      label: Known-object checks, control and failed requests
evidence:
  - label: Earlier images
    value: Four nights from 2018 October 6 through November 7, ZTF at Palomar (I41)
  - label: Possible arc
    value: About 1,397 days if linked to the July–August 2022 series
  - label: Status
    value: Candidate association; not an MPC submission or a confirmed extension
---

## What this adds

[Krishiv Thakuria’s 2022 analysis](https://skydex.org/2022-oc-ztf) added 26 candidate Palomar positions to 34 official positions from that apparition. This follow-up tests a separate observing season. We propagated a fit to those 60 positions back to 2018, allowing orbit uncertainty and accounting for Palomar's position and light travel time. Four nights aligned with one trial path within 2 arcsec. If the linkage is correct, the arc from October 2018 to August 2022 is about 3.8 years, rather than 30 days. This is the same already designated asteroid candidate linkage, not a new object claim.

## Evidence

| Nominal UTC midpoint | RA (deg) | Dec (deg) | Approx. ZTF magnitude |
| --- | ---: | ---: | ---: |
| 2018-10-06 08:43:41.734 | 10.7330935 | +61.3086940 | g 20.87 |
| 2018-10-09 06:42:19.084 | 10.1829891 | +60.8177145 | g 21.02 |
| 2018-11-03 06:17:33.212 | 8.0577999 | +52.9596486 | r 20.54 |
| 2018-11-07 05:50:11.542 | 8.2980301 | +51.2789863 | g 21.05 |

These are the selected ZTF PSF-catalog coordinates, not the rounded figure centers or submission-grade astrometry. Nominal midpoints use archive start time plus half the exposure. The images show positive sources at the indicated positions, with dark cores in the inverted display. For October 9 the figure uses the science image; the separate pixel check uses the archive difference image. The published input list distinguishes those products.

On November 7, a pair of frames 78.97 seconds apart gave a field-star-registered displacement of about 1.06 arcsec south, compared with about 1.42 arcsec south predicted. This supports motion relative to the local stars, with a nonzero residual. Six nearby shifted trial tracks had at most two matching nights at the 2-arcsec threshold; some achieved four at 4 arcsec. That exploratory control is local to the sampled images and does not establish a survey-wide false-association probability.

## Known-object check

On 2026-12-16 UTC, JPL SBDB still listed solution 1 with 34 positions over three days. The Palomar SkyBoT query, with the positional-error filter disabled, recovered 2022 OC in Krishiv’s 2022 positive-control exposure. For the usable 2018 cones, returned objects were nominally far from the detections (Oct 6: 3863″; Oct 9: 2950″; Nov 3: 1313″; Nov 7: 1610″). MPC MPChecker independently recovered 2022 OC in that same positive control. For the four 2018 fields, its 30-arcminute, V ≤ 24 quick-look searches returned zero, zero, two, and two objects, respectively; the nearest returned object was about 22 arcminutes away. This is not a complete interloper exclusion: at least one returned orbit was very poorly constrained, and JPL’s field-identification service did not return a usable comparison.

## Limits and next test

All four nights were used in candidate selection. The new pixels verify sources at the selected positions; they are not a blind confirmation of identity. This attachment replays fixed-position pixel checks, not the full orbit fit or search. The cleanest test is to freeze topocentric predictions and a search radius before inspecting another night. An alternative object consistent with the positions and motion would weaken or disprove the linkage. No observations have been submitted to the MPC.

Credit: Krishiv Thakuria and OpenAI Codex for the 2022 archival association; Apple Lamps with OpenAI Dot for this AI-assisted 2018 follow-up; Zwicky Transient Facility at Palomar and NASA/IPAC IRSA for the public observations, pipeline products and archive.
