---
parent: tic-375035131
id: lookelsewhere-fap-and-controls
title: "Independent audit: the 3.962-day dip survives a full look-elsewhere test and reappears blind in held-out sectors"
kind: follow-up
author: Apple Lamps (@AppleLamps)
date: 2026-12-18
summary: A separate pipeline recovers the dip. None of 253 shuffled light curves matches the blind Sectors 1-69 peak, and a blind search of held-out Sectors 87-98 also returns 3.962 d. The signal is real and periodic; a blended eclipsing binary stays open.
images:
  figure: findings/followups/tic-375035131/assets/lookelsewhere-fap-and-controls/audit.webp
  figure_caption: "(a) Folded SPOC 2-min flux in 1 h bins from this audit's unmasked filter, which removes about 28% of the depth. (b) Strongest blind-search peak in real and sector-shuffled data. (c) Same test on 22 neighbouring stars. (d) Dip depth against stellar-rotation amplitude in seven other reductions; dashed line marks equal dilution. Error bars in (d) ignore shared photon noise."
reproduce:
  command: python3 findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/audit.py
  data_inputs: "41 public SPOC 2-min light curves and seven HLSP reductions (TESS-SPOC, QLP, TARS, CDIPS, TGLC, eleanor-lite, T16) downloaded from MAST by the script. Options --reductions, --comparison and --nulls N rerun the longer tests."
  files:
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/audit.py
      label: Complete audit (NumPy, SciPy, Astropy, Requests, gcc)
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/bls.c
      label: Box-search kernel compiled by audit.py
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/PLAN.md
      label: Tests and pass rules written before any depth was measured
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/results.json
      label: Main numerical results
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/null_searches.csv
      label: Strongest peak in each shuffled blind search
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/reductions.csv
      label: Depth and rotation amplitude by reduction
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/comparison.csv
      label: Neighbouring-star controls
    - path: findings/followups/tic-375035131/code/lookelsewhere-fap-and-controls/events.csv
      label: Depth of each of 223 events
evidence:
  - label: Per-star false-alarm probability
    value: "0 of 253 shuffles reach the real peak (SDE 18.8; largest shuffle 10.2), so p < 0.4% over 0.5-40 d"
  - label: Held-out Sectors 87-98
    value: "991 ± 172 ppm at the discovery timing; 0 of 200,000 shuffles as deep. Blind top peak 3.9618 d"
  - label: Neighbour control
    value: "22 stars within 1.5 deg, largest 1.8 sigma; target 10.7 sigma"
  - label: Refined timing
    value: "P = 3.9620629 ± 0.0000079 d; T0 = 2459560.9451 ± 0.0017 BJD_TDB"
  - label: Still open
    value: "Unresolved eclipsing binary, including a 7.924 d orbit"
---

## What was tested

The parent compared fixed timings and stated that it did not infer a global false-alarm probability. This audit supplies a per-star one. It uses none of the parent's code: a least-squares model of stellar rotation plus a spline, and a new box search. No transit is masked. The null shifts each sector by an independent random time, which keeps that sector's correlated noise and destroys coherence between sectors. The parent's published reproduce command also ran cleanly, and both of its offline checks matched the archive byte for byte.

## Results

- **Look-elsewhere test.** A blind 0.5-40 d search of Sectors 1-69 returns 3.96198 d with SDE 18.8. The largest value in 253 shuffled searches is 10.2, and inverted flux reaches 6.7. The plan called for 300 shuffles; a machine restart stopped the run at 253. This is a per-star bound. It does not by itself cover the parent's 1,673-star sample.
- **Held-out sectors.** At the discovery timing the depth is 991 ± 172 ppm. A blind search of these nine sectors alone also puts 3.9618 d first, within 0.1 h of the predicted phase at their midpoint. That peak alone is modest (SDE 8.1, matched or beaten by 26 of 1,000 shuffles), and no shuffle that strong fell within 1% of the period.
- **Depth.** All 41 sectors give 853 ± 81 ppm. Planting the parent's 1,225 ppm model returns 881 ppm through the same filter, so the two pipelines agree.
- **Event level.** Of 223 events, 75% are dips, against 50 ± 4% at shifted phases. Dropping the ten deepest leaves 737 ppm, and no single sector moves the mean outside 831-884 ppm. Depth shows no dependence on stellar-rotation phase.
- **Other reductions.** TARS, CDIPS, TGLC, eleanor-lite and T16, which the parent did not use, all show a dip (2.7 to 8.2 sigma). They share photons with SPOC, so this tests processing only.
- **Known variables.** No entry in the Gaia DR3 eclipsing-binary table within 4 degrees lies within 0.2% of P, 2P or P/2. No TCE in four multi-sector SPOC tables, and no binary in the TESS catalogue for Sectors 1-26, matches both period and epoch.

## Caveats

- **Eleanor-lite is shallow:** 279 ± 107 ppm against 756 ppm from SPOC in the same 13 sectors. It also shows only 62% of the rotation amplitude, which points to blended light. After that scaling the gap is 1.9 sigma.
- **Odd and even events differ by 267 ± 141 ppm (1.9 sigma).** The parent found 32 ± 289 ppm with its main filter and 769 ± 363 ppm with a Gaussian process. This test does not exclude a 7.924 d binary.
- **The 1.261 d dip also appears** in the blind Sectors 1-69 search (SDE 12.0), above the largest shuffle. The shuffles were not designed to judge a second signal.
- VSX could not be queried: VizieR and AAVSO both failed. That is a missing check, not a non-match.

These tests show that the dip is periodic and specific to this target's aperture. They do not show that a planet causes it. High-resolution imaging and multi-band photometry remain the deciding observations.

Credit: Branislav Mateáš for the candidate and its open archive; Apple Lamps with Anthropic's Claude for this audit; NASA TESS, MAST and the HLSP teams for the light curves.
