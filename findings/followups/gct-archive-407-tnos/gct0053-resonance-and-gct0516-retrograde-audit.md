---
parent: gct-archive-407-tnos
id: gct0053-resonance-and-gct0516-retrograde-audit
title: "GCT0053 sustains Neptune's 7:2 resonance in 30-Myr runs; GCT0516 stays retrograde on withheld nights"
kind: follow-up
author: "Lamps (@AppleLamps)"
date: 2026-12-19
summary: "GCT0053 librates for 12 Myr in all 13 tested orbits and for 30 Myr in a four-orbit check. GCT0516 stays retrograde in all seven night-withheld fits, predicting every withheld position within 0.30 arcsec."
images:
  figure: findings/followups/gct-archive-407-tnos/assets/gct0053-resonance-and-gct0516-retrograde-audit/gct-diagnostics.webp
  figure_caption: "GCT0053's resonant angle oscillates about 180° while the displaced control circulates. GCT0516's prediction errors are shown for each withheld night."
evidence:
  - label: "GCT0053: independent dynamical check"
    value: "12 public DECam positions; the nominal orbit and 12 covariance draws librate over 12 Myr. The nominal and 3 draws do so over 30 Myr."
  - label: "GCT0516: night-withheld astrometry"
    value: "15 positions across seven nights. Inclination 101.00–101.06° and perihelion 5.927–5.933 AU across seven refits; maximum withheld miss 0.299 arcsec."
  - label: "GCT0136: no arc extension claimed"
    value: "The attached ADES files expose one identifiable coordinate pair for the 38 reported positions. This is not enough for a second fit to the full arc."
reproduce:
  command: sh findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/run_all.sh
  data_inputs: "Public Cerati DECam ADES rows pinned to the upstream revision; JPL DE440s; Python dependencies listed in requirements.txt."
  files:
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/run_all.sh
      label: "Fetch pinned inputs, refit, integrate, and regenerate figure"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/orbit.py
      label: "Topocentric astrometric fits and lead ephemeris"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/resonance.py
      label: "REBOUND clone integrations and circulation control"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/checks.py
      label: "Leave-one-night-out prediction test"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/plot.py
      label: "Figure regeneration"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/cadc.py
      label: "CADC SSOIS lead archive coverage queries"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/pixels.py
      label: "DECam selected-detector WCS and point-source check"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/lead_ccd_queries.tsv
      label: "Exact NOIRLab retrieval IDs and selected detector indices"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/requirements.txt
      label: "Python dependencies"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/GCT0516_holdout.json
      label: "GCT0516 per-night withheld prediction residuals and fitted elements"
    - path: findings/followups/gct-archive-407-tnos/code/gct0053-resonance-and-gct0516-retrograde-audit/GCT0053_holdout.json
      label: "GCT0053 per-night withheld prediction residuals and fitted elements"
---

## Findings

**GCT0053: The published 7:2 interpretation survives a longer, independent numerical test.** I independently fitted the 12 public 2017–2020 DECam positions (0.080″ two-coordinate RMS). At the discovery page's epoch, the heliocentric semimajor axis is 69.696 AU, matching the original fit. This uses the public 12-position subset, not the 24-position arc in the current survey catalog. In the 0.5-year-step experiment the angle `7λ − 2λ_N − 5ϖ` stayed between 41° and 317° for the nominal and all 12 draws over 12 Myr. The nominal and three draws also stayed between 54° and 306° in a 30-Myr run at a one-year step. A separate 0.25-year-step, 1-Myr check gave the same classification for the nominal orbit and two draws. A +3 AU control with the other initial heliocentric elements fixed circulated. These are model-conditional results, not a claim of indefinite stability or that the sample exhausts the orbital uncertainty. The source preprint describes 10-Myr survey classifications; the individual [GCT0053 page](https://skydex.org/gct0053) asks for a longer test.

**GCT0516: Retrograde is robust within the published arc; orbital size is much less so.** Independently fitting the 15 positions gives 0.128″ RMS. I withheld each of the seven nights in turn, fitted on the other six, and predicted the excluded observations without refitting them. All withheld positions are within 0.299″. The inclinations stay at 101.00–101.06° and perihelion at 5.927–5.933 AU, while heliocentric semimajor axis spans 225–252 AU at the same reference epoch. Those ranges describe sensitivity to deleting a night, not confidence intervals. This is a test on the existing measurements, not an additional observation or evidence of cometary activity.

**GCT0136: No new positions claimed.** I found only one attributable measured position among the parent page's attached ADES files, not the full 38-point set. Propagating the posted heliocentric elements against that May 2023 row gives a miss of roughly 0.47″. This is a useful check on where to point, not an independent orbit fit. The CADC image search gives DECam opportunities in June 2014 and six CFHT u-band exposures from February 2026; the tested CFHT product returned HTTP 401. The nominal position did not land on the selected DECam detectors in five checks (three June 2014, two June 2023); this is not a whole-mosaic or depth-complete nondetection. Subaru/HSC pointings in 2019 are archive leads only. Pointing matches are not detections.

## Methods and scope

Astrometric fits use DE440s, a W84 topocentric observer, light time, and a 0.15″ error floor per coordinate. The integrations use REBOUND WHFast with four giant planets, with terrestrial masses and momenta included in the central body, solar-system center-of-mass osculating angles, and 200-year output spacing. Clones are Gaussian draws from the fit covariance; the timestep checks reuse the same seed. No orbital elements from the parent were held fixed in the fits. Install the listed Python dependencies before running the reproduction command. This follow-up does not change the catalog identity of any object. Original discovery and measurements are credited to Gioele Cerati. AI-assisted independent analysis; not yet human-reviewed.
