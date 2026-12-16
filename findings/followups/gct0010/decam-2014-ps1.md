---
parent: gct0010
id: decam-2014-ps1
title: "Candidate earlier images of GCT0010 in DECam and Pan-STARRS, plus a wide companion search"
kind: follow-up
author: "AppleLamps (@AppleLamps)"
date: "2026-12-16"
summary: "A 2014 DECam source lies 0.17″ from the predicted position. A 19-image Pan-STARRS stack also favors the predicted track. Both are candidate precoveries. Two apparent companions recur on fixed sky."
images:
  figure: findings/followups/gct0010/assets/decam-2014-ps1/earlier.webp
  figure_caption: "DECam matched-filter maps at the 2014 prediction, Pan-STARRS moving stack and nightly scores, and recovery of injected companions."
  figures:
    - src: findings/followups/gct0010/assets/decam-2014-ps1/neighbors.webp
      label: "Fixed-sky comparisons and additional DECam recoveries"
evidence:
  - label: "2014 candidate"
    value: "DECam 347141 S10, 143 s z, 2014-08-12 09:31:13.884 UTC midpoint. Single-source fit near RA 26.98296°, Dec +21.97897°."
  - label: "Pan-STARRS"
    value: "Eight nights during 2010–2014. No higher score at 295 comparison offsets with ≥80% coverage, including 76 with full coverage."
  - label: "DECam companions at 2–5″"
    value: "Two peaks, both present in 2017 reference frames. Recovered 416/432 injections at Δm = 1 and 14/432 at Δm = 2."
reproduce:
  command: python findings/followups/gct0010/code/decam-2014-ps1/audit.py
  data_inputs: "NOIRLab DECam Community Pipeline images and masks via Legacy Surveys DR10, parent NSC DR2/Gaia DR2 rows, Gaia DR3 TAP and STScI Pan-STARRS1 3π warp FITS cutouts. Exact inputs, dependencies and selection in script."
  files:
    - path: findings/followups/gct0010/code/decam-2014-ps1/audit.py
      label: "Fetch images, propagate the orbit, measure sources, run controls and injection tests, and rebuild both figures"
---

## Earlier images

I propagated Gioele Cerati’s published orbit without refitting it, including observer location, light travel time and the four giant planets. After registering DECam images to proper-motion-corrected Gaia DR3 stars, all five remeasured positions agree with the parent NSC DR2 rows within 0.08″. Those are checks on the method.

In [DECam 347141 S10](https://www.legacysurvey.org/viewer/ccd/ls-dr10/decam-347141-S10.xhtml?rect=74,1982,61,61), the predicted pixel scores 5.85 using a stellar matched filter and 4.25 using a sky-subtracted aperture, in units of local scaled median absolute deviation. The core is unflagged. The offset grows from 0.17″ to 0.25″ when fitting the persistent source 2.2″ away. Among 280 isolated artificial sources of similar flux, 68% land within 0.22″ of truth. Blending adds uncertainty.

The field is crowded. Of 7,051 nearby comparison pixels, 129 score at least as high. After subtracting the mean registered score of three later z images (554293, 783576, 808540), none of 6,486 comparison pixels exceeds the target. These pixels are correlated.

## Independent camera

Of 43 selected Pan-STARRS r/i warps, six timed out and 18 failed finite-pixel cuts. I filtered the other 19 at two spatial scales, clipped normalized scores at ±4 and stacked along the prediction. The center ranks above all 295 usable offsets on a 2.5″ grid. The r band is stronger (0/358 controls as high, versus 6/119 in i).

On 2013-10-24 the prediction moves 8.8″. The first and last scores are 3.47 and 3.57, dropping to 0.76 and −0.41 with positions exchanged. This night contributes heavily. Without it, one of 103 fully covered offsets beats the track. These exploratory comparisons support candidate precoveries. No individual 2010 detection or revised orbit is claimed.

## Companions and size

After primary subtraction in four 2018 g/r frames, two peaks exceeded five local noise units at 2–5″ (roughly 90,000–225,000 km projected). Both recur on fixed sky in 2017. Sign reversal gives zero peaks. At 2.5, 3.5 and 4.5″, 36 angles per frame, recovery was 430, 416, 203 and 14 out of 432 at contrasts of 0, 1, 1.5 and 2 mag. Confused positions count as misses. Close or faint satellites remain possible.

![Same-sky controls for the two peaks and four more DECam images](findings/followups/gct0010/assets/decam-2014-ps1/neighbors.webp)

At the parent’s nominal H_V of 4.47 and assumed albedo 0.05–0.15, the equivalent diameter is 438–759 km. An unresolved equal-brightness pair with the same albedo would give 310–536 km per component. Thermal data or a multi-chord occultation could test size. A measured satellite orbit could give system mass. Density would also require a volume estimate.

## Scope and credit

The 2017–2018 recoveries may overlap unpublished parent positions. I excluded edge exposure 768839. On 2026-12-16 direct NSC and JPL queries timed out and SkyBoT returned no usable body. Independent identification remains open. No MPC submission.

Credit to Cerati, DECaLS (2014B-0404, PI Schlegel), Blanco/DECam, NOIRLab, Legacy Surveys, ESA/Gaia/DPAC and Pan-STARRS1/MAST. Codex performed this analysis and prepared the note at @AppleLamps’ request.
