---
parent: rl00js0
id: independent-remeasurement-and-orbit
title: "Independent re-measurement of all 10 archival detections; our 4-opposition N-body orbit predicts the 2026 Rubin alerts blind within 0.17\""
kind: follow-up
author: "@AppleLamps with Claude (Anthropic)"
date: "2026-12-16"
summary: "All 10 archival 2016/2019/2023 detections re-measured from the pixels (median 0.034\" from the parent's ADES). Our N-body fit gives q = 59.0016 ± 0.0033 au, predicts both 2026 Rubin alerts blind within 0.17\", and reproduces the 2027-04-21 occultation track."
evidence:
  - label: "Detections re-measured"
    value: "10 of 10 archival positions: CFHT 2016 (4 frames, S/N 9.6-10.7), DECam 2019 (3 frames, S/N 4.0-6.1), CFHT 2023 trailed 40 s frames (3 frames, S/N 4.2-5.8, elliptical PSF fitted to stars and target), S/N against 300 random apertures on the same CCD"
  - label: "Agreement with the parent's ADES"
    value: "Median 0.034\", maximum 0.126\" over the 10 exposures (same obsTime to 0.01 s); 2016 and 2019 within 0.056\", 2023 within 0.126\""
  - label: "Static-sky tests"
    value: "2019-05-14 position empty in 3 other DECam epochs (forced S/N 0.3-1.3 where a static source would give 3.5-4.3); the DR10 i-only source there is RL00js0 itself. 2016 and 2023 positions: nearest DR10 source 4.9\" and 9.0\", DR10 coadds empty (forced S/N -1.6 to +0.8)"
  - label: "Independent orbit (21 obs, 4 oppositions, 9.1 yr; 2026 held out)"
    value: "Barycentric a = 99.5162 ± 0.0281 au, e = 0.40712 ± 0.00015, q = 59.0016 ± 0.0033 au, i = 39.7983 deg; chi2 = 47.0 for 36 dof, RMS 0.117\" (parent: a = 99.5250 ± 0.0273, q = 59.0009 ± 0.0034)"
  - label: "Blind test against the 2026 Rubin alerts (Fink)"
    value: "Alerts 170507921720868918 and 170525486288470420 retrieved verbatim from the Fink/LSST API; our fit without them predicts both within 0.147\" and 0.173\" (Mahalanobis 1.14 and 1.34, alert errors about 0.12\" included)"
  - label: "Leave-one-opposition-out"
    value: "Each of 2016, 2019, 2023 and 2025 is predicted within 0.23-0.45\" when left out (largest Mahalanobis 0.90, 1.69, 2.26, 3.33; the 3.33 is one 2025-07-12 ITF row); before adding 2023 the 2016+2019 fit missed 2025 by 46\""
  - label: "2027-04-21 occultation of Gaia DR3 4326202879457028352"
    value: "From all 23 positions: closest approach 08:48:57.5 UTC ± 343 s, 3.75 mas (173 km) from the star's centre, shadow velocity 19.14 km/s, 1-sigma cross-track 2,365 km (51.2 mas); parent: 08:49:40.2 UTC, 98 km, ±2,614 km, 19.14 km/s"
  - label: "Parent's 7 'archive_offline_unverified' frames"
    value: "5 miss the detectors (1 at 2 px from a CCD edge, 4 off the focal plane by 211-1139\", including the 2023-04-14 frame listed with expected S/N 9.5); 2 land on CCDs but are too shallow (forced S/N 2.0 and 2.0, expected about 2.3 in i)"
  - label: "Catalogue and ITF checks (Orbit Atlas, 2026-12-13 snapshots)"
    value: "MPC ITF path search 2012-2026 along the published orbit returns only RL00js0's own 6 X05 tracklets, still unlinked; no catalogued TNO within 60\" at the 2025-07-12 X05 position; q ranks 5th among well-constrained catalogued orbits"
images:
  figure: findings/followups/rl00js0/assets/independent-remeasurement-and-orbit/figure.webp
  figure_caption: "Top: our detections in 2016 CFHT (two of four frames), 2019 DECam, and the mean of the three 2023 CFHT frames centred on the blind prediction of the fit that leaves 2023 out; 16\" stamps, North up, East left. Bottom: the 2019-05-14 sky in three other DECam epochs and the 2023-06-22 sky in the Legacy Survey DR10 r coadd (all empty), and O-C residuals of our 21-observation fit with the held-out 2026 Rubin alerts as open circles."
reproduce:
  command: "mkdir work && cd work && bash ../findings/followups/rl00js0/code/independent-remeasurement-and-orbit/fetch_inputs.sh && bash ../findings/followups/rl00js0/code/independent-remeasurement-and-orbit/run_all.sh"
  files:
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/README.md
      label: "Requirements, steps and file guide"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/fetch_inputs.sh
      label: "Downloads only the needed CCD extensions from NOIRLab and CADC, DR10 cutouts, the Fink alerts and the parent's Zenodo ADES"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/run_all.sh
      label: "Runs every measurement, control, orbit fit, blind test, comparison, the occultation prediction and the figure"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/measure_mover.py
      label: "Local Gaia DR3 WCS correction, Gaussian or elliptical-PSF centroid, aperture S/N against random apertures, forced mode"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/fit_orbit.py
      label: "Barycentric N-body fit (REBOUND IAS15, DE440s giant planets, light time, topocentric) with held-out predictions"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/occultation.py
      label: "Geocentric closest approach to a Gaia DR3 star with Monte Carlo over the fit covariance and star error"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/measurements.csv
      label: "All detections, static-sky controls and forced measurements"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/compare_with_author.csv
      label: "Our positions minus the parent's ADES positions, per exposure"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/orbit_fits.json
      label: "Main fit, all-data fit and four leave-one-opposition-out fits with residuals and held-out predictions"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/occultation_2027-04-21.json
      label: "Occultation geometry and uncertainties from the all-data fit and the fit without 2026"
    - path: findings/followups/rl00js0/code/independent-remeasurement-and-orbit/unverified_frames.csv
      label: "The parent's 7 unverified post-2021 DECam frames and what each shows"
  data_inputs: "NOIRLab Astro Data Archive DECam InstCal single CCDs (DELVE 2019A-0305 and others), CADC CFHT MegaCam 16AD81 and 23AH32 single CCDs, Gaia DR3 (ESA TAP), Legacy Survey DR10 viewer, Fink/LSST API, JPL Horizons, the parent's Zenodo v1.3 ADES (10.5281/zenodo.25160949), MPC ITF snapshot of 2026-12-13"
---

## Findings

**Scope.** This audit re-measures all of the parent's archival detections (2016 CFHT, 2019 DECam, 2023 CFHT) from the archive pixels with a separate pipeline. It fits an orbit without using the parent's archival astrometry, tests that orbit blind against the 2026 Rubin alerts, recomputes the 2027-04-21 occultation, and checks the 7 frames the parent's coverage audit left as `archive_offline_unverified`. The 2025 Rubin positions are the 11 published MPC ITF rows, as in the parent. The 2026 positions are the Rubin alert catalogue values; their pixels were not re-measured.

**Detections.** Each frame was recalibrated with a local linear correction to its WCS from 16-49 Gaia DR3 stars propagated to the exposure epoch. The target was located as the brightest smoothed peak within 6-8" of a JPL Horizons prediction from the parent's heliocentric elements and fitted with a Gaussian centroid. The 2023 frames are 40 s exposures with stars elongated E-W (Gaussian sigma 0.71-0.78" by 0.28-0.30"). There, stars were fitted with a free elliptical Gaussian, and the target with the median star shape held fixed.

| Exposure | Mid-exposure UTC | Band | S/N | Our RA, Dec (deg) | Minus parent ADES |
|---|---|---|---:|---|---:|
| CFHT 1938240p | 2016-06-07 09:14:29.19 | w | 10.7 | 243.2392173, -8.4321095 | 0.044" |
| CFHT 1938241p | 2016-06-07 09:16:18.50 | w | 9.7 | 243.2391824, -8.4321263 | 0.017" |
| CFHT 1938242p | 2016-06-07 09:18:08.05 | w | 9.8 | 243.2391611, -8.4320984 | 0.056" |
| CFHT 1938250p | 2016-06-07 09:32:15.43 | w | 9.6 | 243.2390281, -8.4320933 | 0.024" |
| DECam 857769 S18 | 2019-05-14 04:10:38.88 | i | 6.1 | 245.3050639, -10.3658233 | 0.017" |
| DECam 863505 S7 | 2019-06-08 03:30:58.35 | g | 4.0 | 244.9546113, -10.3415963 | 0.012" |
| DECam 863510 N20 | 2019-06-08 03:40:58.99 | g | 4.3 | 244.9545751, -10.3415139 | 0.023" |
| CFHT 2880160p | 2023-06-22 06:27:52.63 | w | 5.8 | 247.0317108, -12.8207451 | 0.126" |
| CFHT 2880169p | 2023-06-22 06:30:43.43 | w | 4.6 | 247.0318264, -12.8207223 | 0.124" |
| CFHT 2880173p | 2023-06-22 06:32:09.27 | w | 4.2 | 247.0318181, -12.8207311 | 0.056" |

- Every measured position sits 1.6-2.3" from the Horizons prediction made with the published heliocentric elements, offset in the same direction (about -0.8" in RA, +2.0" in Dec) in 2016, 2019 and 2023 and at the 2025 ITF epochs. Our all-data orbit, converted to heliocentric elements at full precision, reproduces 1938240p in Horizons to 0.05". Rounding those elements to the published precision (0.001 deg in the angles) moves the prediction by 2.0". The offset therefore comes from the precision of the published heliocentric elements, and the parent's canonical barycentric solution is unaffected. Our full-precision heliocentric elements (JD 2460862.0 TDB, ecliptic J2000): a = 98.873059 au, e = 0.404093, i = 39.907132, node 78.258330, argument of perihelion 124.074701, M = 18.057670 deg.
- The 2023 detections are individually weak: 12-15 of the 300 random apertures on each CCD reach the target's flux, and centring the random apertures 2" away instead gives S/N 5.3, 3.6 and 3.7 with identical positions (within 0.4 mas). What makes them convincing as a set: in all three frames the brightest peak within 6" falls within 0.34" of the blind prediction from the fit without 2023 (see the leave-one-out section). Their Gaia-G-scale magnitudes (23.2-23.5) match 2016 (23.2-23.4). The mean of the three frames shows a trailed source at the prediction, and the sky there is empty in DR10.
- The S/N uses random apertures on the same CCD, which may fall on faint real sources. In the five off-epoch controls the forced S/N averages +1.1 with no trend with depth, so values below about 2 should be read as non-detections. The parent's trail-fit S/N for the 2023 frames is 6.4-7.9.

**Static sky.** Legacy Survey DR10 lists a PSF source 0.11" from our 2019-05-14 position, detected only in i (0.556 ± 0.077 nmgy, g and r consistent with zero). Its i coadd has only two exposures: 857769 itself and 987952 (2021-04-23). Single-exposure forced photometry at that position gives S/N 1.28 in 987952 (i), 0.28 in 1194310 (i, 2023) and 1.12 in 413735 (r, 2015). A static source at the 2019 brightness would give about 3.9, 3.5 and 4.3 to 5.6 respectively. Two shallower i frames (1033444, 1298620; 5-sigma limits 21.6 and 21.9) do not constrain it. At the 2016 position the nearest DR10 source is 4.9" away (the extended source east of the target in the 2016 stamps), and the g and i coadds give forced S/N +0.3 and -0.4. At the 2023 position the nearest DR10 source is 9.0" away and the g, r and i coadds give +0.8, -0.2 and -1.6. The Legacy Survey viewer answers a catalogue box that holds no sources with HTTP 500, so all three boxes here are 43" wide.

**Independent orbit.** We fitted our 10 archival positions plus the 11 verbatim 2025 MPC ITF X05 rows (21 observations, 2016-2025). The model is a barycentric N-body fit with REBOUND IAS15: the Sun with the inner planets' masses, and Jupiter to Neptune from DE440s, with light time and topocentric observers. The fit converges to the same minimum from starts at a = 99.2, 99.525 and 99.9 au. At JD 2460862.0 TDB (barycentric, ecliptic J2000): a = 99.5162 ± 0.0281 au, e = 0.40712 ± 0.00015, q = 59.0016 ± 0.0033 au, i = 39.79831 ± 0.00011 deg, node 78.2917 deg, argument of perihelion 124.5164 deg, M = 17.6939 deg; chi2 = 47.04 for 36 dof, RMS 0.117". This agrees with the parent's 23-observation, 5-opposition solution within 0.4 sigma in a and q. Adding the two 2026 alerts (23 observations) gives a = 99.5275 ± 0.0230 au, q = 59.0012 ± 0.0031 au, chi2 = 50.14 for 40 dof.

**Blind test against the 2026 Rubin alerts.** The Fink/LSST API returns both alerts at the parent's quoted positions, to their 7-decimal precision (i band, S/N 9.8 and 7.5, PSF flux 2168 and 2188 nJy, about 23.05 AB; midpointMjdTai converted to UTC with TAI-UTC = 37 s). Our 21-observation fit, which never saw them, predicts the 2026-06-08 alert to 0.147" (O-C +0.051", +0.138") and the 2026-06-12 alert to 0.173" (-0.146", +0.092"). The predicted 1-sigma is about 0.14" x 0.12", including the alerts' own errors, giving Mahalanobis distances of 1.14 and 1.34.

**Leave one opposition out** (2026 also held out in each):

| Left out | Fitted obs | Held-out median miss | Max miss | Max Mahalanobis | q (au) |
|---|---:|---:|---:|---:|---|
| 2016 (4) | 17 | 0.196" | 0.228" | 0.90 | 59.0067 ± 0.0078 |
| 2019 (3) | 18 | 0.189" | 0.257" | 1.69 | 59.0038 ± 0.0056 |
| 2023 (3) | 18 | 0.184" | 0.336" | 2.26 | 59.0008 ± 0.0036 |
| 2025 (11) | 10 | 0.158" | 0.449" | 3.33 | 58.9998 ± 0.0051 |

Before the 2023 frames were added, the archival-only 2016+2019 fit missed the 2025 Rubin positions by 46" (1-sigma about 30" x 34"). With 2023 in, the archival data alone (2016, 2019, 2023) predict all 11 Rubin ITF positions to 0.45" or better. The 0.449" maximum (Mahalanobis 3.33) is the 2025-07-12 ITF row, which also has the largest residual in every fit that includes it (0.39-0.42", mostly in Dec).

**2027-04-21 occultation of Gaia DR3 4326202879457028352 (G = 15.87).** Same N-body model, geocentric observer, light time, astrometric positions for both bodies. The star is propagated from 2016.0 with its Gaia proper motion (parallax 0.077 mas applied), giving position errors of 0.58 and 0.36 mas at the event. Monte Carlo uses 400 draws from the fit covariance plus the star error.

| Orbit | Closest approach (UTC) | Separation | 1-sigma time | 1-sigma cross-track |
|---|---|---|---:|---:|
| This audit, all 23 positions | 08:48:57.5 | 3.75 mas = 173 km | 343 s | 2,365 km (51.2 mas) |
| This audit, without 2026 (21) | 08:52:37.1 | 45.5 mas = 2,103 km | 452 s | 2,879 km (62.4 mas) |
| Parent | 08:49:40.2 | 2.13 mas = 98 km | | 2,614 km (56.6 mas) |

Geocentric distance 63.663 au (46.2 km per mas), shadow velocity 19.14 km/s in all three. The all-data prediction differs from the parent's by 43 s along track (0.13 sigma) and by 75 km in separation (0.03 sigma). The fit without 2026 lands 0.7 sigma away. The track is not yet pinned down: the cross-track uncertainty is about 0.4 Earth radii either way, so astrometry from the 2026-2027 season is what decides where the shadow falls.

**The parent's 7 unverified post-2021 DECam frames** (NOIRLab was reachable for this audit):

| Frame | Band | Result |
|---|---|---|
| 1020339, 1020347 (2021-07-27) | z | Off the focal plane, 1139" and 559" from the nearest CCD |
| 1020346 (2021-07-27) | z | On CCD S2 at x = 2043 of 2046, 2 px from the edge; not measurable |
| 1034620 (2021-09-18) | z | Off the focal plane, 373" from CCD S14 |
| 1194325 (2023-04-14 08:41) | i | Off the focal plane, 211" from CCD N29 (listed with expected S/N 9.5) |
| 1033449 (2021-09-16) | i | On CCD N4; forced S/N 2.0 at our prediction (sigma 0.11"), 5-sigma limit 22.36 vs the object at about 23.2, expected S/N about 2.3 |
| 1034619 (2021-09-18) | z | On CCD N17; forced S/N 2.0, 5-sigma limit 22.75; no detection |

None of them adds an opposition. The two on-CCD 2021 frames are consistent with the object being present below their depth.

**Catalogue checks (Orbit Atlas offline catalogue: JPL SBDB and MPC orbits, plus the MPC ITF modified 2026-12-13 03:27 UTC).** An ITF path search along the published orbit from 2012-01-01 to 2026-12-13 (30" radius, growing outside the arc) returns only RL00js0's own 6 X05 tracklets (11 observations, 1.8-2.2" from the two-body prediction); 60 other corridor tracklets fail the motion test. RL00js0 was still unlinked in that ITF snapshot. No catalogued TNO orbit (8,483 objects) falls within 60" of the 2025-07-12 X05 position. Among well-constrained catalogued orbits, q = 59.0 au ranks 5th, after 2012 VP113, Sedna, 2023 KQ14 and Leleakuhonua, as the parent states.

**Not checked here:** the Rubin 2025 and 2026 pixels (catalogue positions used), the long-term dynamical integrations and Neptune-resonance analysis, the size and colour estimates, and the star's binarity or diameter for the occultation.
