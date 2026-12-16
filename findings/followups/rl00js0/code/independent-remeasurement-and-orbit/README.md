# RL00js0: independent re-measurement and orbit (follow-up code)

Requirements: Python 3.10+ with `numpy scipy astropy astroquery photutils matplotlib pillow requests rebound jplephem`.
Network access to the NOIRLab Astro Data Archive, CADC, Gaia TAP (ESA), JPL Horizons, the Legacy Survey viewer,
the Fink/LSST API and Zenodo.

```bash
mkdir work && cd work
bash ../findings/followups/rl00js0/code/independent-remeasurement-and-orbit/fetch_inputs.sh   # about 115 MB of single-CCD FITS
bash ../findings/followups/rl00js0/code/independent-remeasurement-and-orbit/run_all.sh        # about 20 minutes
```

Set `PY=/path/to/python` if `python3` is not the interpreter with these packages.

## What each step does

| Script | Purpose |
|---|---|
| `fetch_decam_ccd.py`, `fetch_cfht_ccd.py` | Pick the CCD that contains a position from the archive headers and download only that extension |
| `fink_fetch.py`, `fink_positions.py` | Fetch the two 2026 Rubin alerts on RL00js0 from the Fink/LSST API (cone search) and convert them to fit rows (TAI to UTC) |
| `horizons_user_orbit.py` | JPL Horizons ephemeris for the parent's published heliocentric elements (search centre only) |
| `measure_mover.py` | Local Gaia DR3 (proper-motion propagated) linear correction to the image WCS, Gaussian centroid of the target, aperture S/N against 300 random apertures on the same CCD, `--forced` mode for controls, `--elliptical` mode for trailed frames (stars fitted with a free elliptical Gaussian, target fitted with the median star shape held fixed) |
| `blank_sky.py` | Legacy Survey DR10 catalogue and coadd forced photometry at a position (static-sky check); stops if the catalogue query returned an error page |
| `build_obs.py`, `fit_orbit.py`, `predict_fit.py` | Barycentric N-body fit (REBOUND IAS15; Sun with inner-planet masses, Jupiter, Saturn, Uranus, Neptune from DE440s; light time; topocentric) to our 10 archival positions plus the 11 verbatim 2025 MPC ITF rows; held-out (blind) predictions with propagated uncertainties |
| `ccd_distance.py` | Distance from a predicted position to the nearest live DECam CCD |
| `compare_ades.py` | Position-by-position comparison with the parent's published ADES (Zenodo v1.3) |
| `helio_rounding_test.py` | Converts the fitted state to heliocentric elements and shows, via Horizons, that rounding them to the published precision moves the 2016 prediction by about 1.8" |
| `occultation.py` | Geocentric closest approach to a Gaia DR3 star with the same N-body model; Monte Carlo over the fit covariance and the star's propagated position error |
| `collect_results.py`, `make_figure.py` | Tables and the diagnostic figure |

## Result files

- `measurements.csv`: every detection, static-sky control and forced measurement (S/N, depth, Gaia fit statistics).
- `compare_with_author.csv`: our positions minus the parent's ADES positions for the same exposures.
- `obs_v2.csv`: the 23 positions used in the fits (our 10, the 11 ITF rows, the 2 Fink alerts); `itf_rl00js0_mpc80.txt` holds the ITF rows verbatim.
- `orbit_fits.json`: `fit_v2` (21 obs, 2026 held out), `fit_v2_all` (23 obs) and the four leave-one-opposition-out fits, with residuals and held-out predictions.
- `occultation_2027-04-21.json`: closest approach to Gaia DR3 4326202879457028352 from `fit_v2_all` and `fit_v2`.
- `unverified_frames.csv`: the parent's 7 `archive_offline_unverified` frames and what each one shows.

Notes: the aperture S/N uses random apertures drawn around the search centre that may fall on faint real sources, so it moves by up to about 1 with the aperture set. In the five off-epoch controls the forced S/N averages +1.1 (no trend with depth); treat values below about 2 as non-detections. The Legacy Survey viewer answers a catalogue box with no sources with HTTP 500, so the boxes here are 43" wide.
