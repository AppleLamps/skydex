---
parent: 2022-tw58
id: neptune-resonance-both-directions
title: "2022 TW58’s orbit holds up, but it is only intermittently in the 23:3 with Neptune"
kind: correction
author: "AppleLamps (@AppleLamps)"
date: 2026-12-16
summary: "An independent fit of 28 positions recovers a = 116.8003 au. With JPL DE440s starting states the 23:3 angle oscillates near the present epoch, then sweeps full turns in all 49 trial orbits within 1 Myr each way. A 51-orbit scan in a finds no lasting libration."
images:
  figure: findings/followups/2022-tw58/assets/neptune-resonance-both-directions/resonance.png
  figure_caption: "A shows the unwrapped 23:3 angle around the fit epoch. B repeats the earlier 25-orbit test with two planetary initializations. C shows the independent ensemble’s semimajor-axis variation."
evidence:
  - label: "Independent orbit fit"
    value: "28 positions, χ² = 44.78 for 50 degrees of freedom. Barycentric a = 116.8003 ± 0.0061 au and q = 39.82265 ± 0.00047 au (formal 1σ)."
  - label: "Original 10 Myr test"
    value: "25/25 passed the earlier bounded-angle test with built-in planetary states, 0/25 with DE440s."
  - label: "Independent 49-orbit test"
    value: "All 49 reached a full angular span by 98,500 yr backward and 720,000 yr forward. Maximum fractional range in a over 10 Myr was 0.77% backward and 1.06% forward."
  - label: "Semimajor-axis scan"
    value: "51 orbits displaced by −0.40 to +0.60 au, 5 Myr forward. All reached a full turn, the latest at 1,617,500 yr. The nominal orbit kept the angle inside 300° in 32% of 200,000-yr windows."
  - label: "Integrator check"
    value: "IAS15 and 0.25-year WHFast agree within 0.18° in the nominal Jacobi angle over the first 350,000 years forward."
reproduce:
  command: "bash findings/followups/2022-tw58/code/neptune-resonance-both-directions/run.sh"
  data_inputs: "Guillochon’s archival-precovery-sdss-ps1 astrometry, fit and dynamics scripts in this repository. JPL DE440s and NAIF DE440 gravitational parameters. See README.md for installation."
  files:
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/run.sh
      label: "Full reproduction command"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/README.md
      label: "Methods, controls and interpretation"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/requirements.txt
      label: "Python dependencies"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/inputs.txt
      label: "Checksums for prior inputs"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/fit.py
      label: "Independent DE440s orbit fit"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/fit.json
      label: "Fitted state, covariance and residuals"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/replay.py
      label: "Original dynamics script with one input change"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/integrate.py
      label: "Forward and backward ensemble integrations"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/controls.py
      label: "Planet substitutions and IAS15 comparison"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/analyze.py
      label: "Angle tests, scattering statistics and figure"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/summary.json
      label: "Per-orbit results and control summaries"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/scan.py
      label: "Semimajor-axis scan around the published orbit"
    - path: findings/followups/2022-tw58/code/neptune-resonance-both-directions/scan.json
      label: "Per-orbit scan results"
---

## What changes

The [archival follow-up](https://skydex.org/2022-tw58#followup-archival-precovery-sdss-ps1) raised the possibility that Neptune keeps 2022 TW58 in a 23:3 resonance. The angle does oscillate near the present epoch, but it later makes repeated full turns. **The evidence supports a non-scattering orbit with a temporary interval of oscillation. It does not establish sustained 23:3 libration.**

## What holds up

I refit the 22 MPC positions and James Guillochon’s six archival measurements with a separate DOP853 numerical solver using JPL DE440s. The fit reproduces the orbit reported by Joshua Wolk, Will DePue and Luke Farritor. This is a check of existing astrometry and makes no new measurement of diameter.

## Why the result changes

I reran the earlier 10 Myr script twice, changing only the source of the planetary positions and velocities at JD 2461043.5 TDB. With the built-in states, all 25 orbits reproduced the bounded-angle result. Over the final 5 Myr the occupied arcs were 167–235°. With JPL states, all 25 covered 353–358°, exceeding the same 340° cutoff.

The [Astropy built-in model](https://docs.astropy.org/en/stable/coordinates/solarsystem.html) and [JPL DE440s](https://ssd.jpl.nasa.gov/doc/de440_de441.html) give Neptune starting velocities 7.09 m/s apart. Substituting Neptune alone left all 25 angles bounded for the first million years, so the full discrepancy cannot be attributed to that one change on this timescale.

## Forward and backward test

I integrated the published best fit and 48 fresh covariance draws for 20 Myr each way, sampling every 500 years. The unwrapped angle φ = 23λ − 3λN − 20ϖ spanned 360° on the nominal trajectory after about 96,500 years backward and 281,500 years forward. These times measure the first full spans from the fit epoch. They do not date capture or escape.

In a further check, all 11 angles φ + 2kω (k = 0…10) spanned at least one turn within the first million years in every trial in each direction. The original heliocentric angle also spanned 360° within 1 Myr forward for the independent refit and its 24 draws. Other resonant arguments and temporary trapping remain possible.

## Scan around the orbit

*Added 2026-12-16, with a new title. The earlier title said the angle circulates. Panel A shows it oscillating from about 96,500 years before the fit epoch to 281,500 years after.*

The controls displaced by ±1 au only show fast circulation. To map the region between, I shifted the nominal orbit’s a from −0.40 to +0.60 au in 0.02 au steps, keeping e, i and the angles fixed, and ran all 51 orbits 5 Myr forward from DE440s states. Every one reached a full turn. The latest did so at 1,617,500 years, from a start of 117.10 au. Five lasted beyond 1 Myr.

The 36 orbits that started between 116.54 and 117.24 au all alternated between oscillation and circulation. The angle stayed inside 300° for 4% to 68% of sliding 200,000-year windows, and for 32% on the nominal orbit. The eight orbits started at 117.26 au or beyond had no such window. This slice at fixed phase found no stable island near the fit, so a small revision of a alone is unlikely to produce sustained libration.

A second copy of the nominal orbit, equal to roundoff, reached its first full turn at the same 281,500 years and then diverged, with 16% of windows against 32%. Late-time values for single orbits are sensitive at that level. The scan used plain 0.25-year WHFast in rebound 5.2.4 and reproduces the 281,500-year figure from the main runs.
