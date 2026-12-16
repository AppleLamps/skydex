#!/usr/bin/env bash
# Re-run the whole audit from the working directory used by fetch_inputs.sh.
# Predictions for the detection search come from JPL Horizons using the parent's published heliocentric elements
# (horizons_user_orbit.py); each search accepts the brightest peak within 6-8 arcsec of that prediction.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-python3} -I"
M="$HERE/measure_mover.py"
mkdir -p out
run() { echo "=== $1"; shift; $PY "$M" "$@" | grep -E "S/N|ZP|MEASURED|offset from|PSF" || true; }

# 1. detections
run "CFHT 1938240p" data/cfht/1938240p_ccd17.fits 1 243.239439701 -8.432697223 2016-06-07T09:14:29.192 out/cfht_1938240 --gaia-cache out/gaia_cfht2016.json --search 6
run "CFHT 1938241p" data/cfht/1938241p_ccd17.fits 1 243.239421888 -8.432696887 2016-06-07T09:16:18.502 out/cfht_1938241 --gaia-cache out/gaia_cfht2016.json --search 6
run "CFHT 1938242p" data/cfht/1938242p_ccd17.fits 1 243.239404036 -8.432696550 2016-06-07T09:18:08.054 out/cfht_1938242 --gaia-cache out/gaia_cfht2016.json --search 6
run "CFHT 1938250p" data/cfht/1938250p_ccd17.fits 1 243.239265952 -8.432693933 2016-06-07T09:32:15.429 out/cfht_1938250 --gaia-cache out/gaia_cfht2016.json --search 6
run "DECam 857769" data/decam/ooi_857769_S18.fits.fz 1 245.305284828 -10.366411899 2019-05-14T04:10:38.875 out/decam_857769 --mask data/decam/ood_857769_S18.fits.fz --gaia-cache out/gaia_857769.json --search 8
run "DECam 863505" data/decam/ooi_0608a.fits.fz 1 244.954854 -10.342108 2019-06-08T03:30:58.346 out/decam_863505 --gaia-cache out/gaia_0608a.json --search 6
run "DECam 863510" data/decam/ooi_0608b.fits.fz 1 244.954757 -10.342106 2019-06-08T03:40:58.997 out/decam_863510 --gaia-cache out/gaia_0608b.json --search 6
# 2023-06-22 CFHT 40 s frames: stars are trailed about 2.4" E-W, so stars and target use an elliptical PSF
run "CFHT 2880160p" data/cfht2023/2880160p_ccd18.fits 1 247.032013231 -12.821287835 2023-06-22T06:27:52.632 out/cfht2023_2880160p --gaia-cache out/gaia_cfht2023.json --search 6 --elliptical
run "CFHT 2880169p" data/cfht2023/2880169p_ccd18.fits 1 247.031987065 -12.821288558 2023-06-22T06:30:43.432 out/cfht2023_2880169p --gaia-cache out/gaia_cfht2023.json --search 6 --elliptical
run "CFHT 2880173p" data/cfht2023/2880173p_ccd18.fits 1 247.031973915 -12.821288921 2023-06-22T06:32:09.266 out/cfht2023_2880173p --gaia-cache out/gaia_cfht2023.json --search 6 --elliptical

# 2. static-sky controls: forced photometry at the measured 2019-05-14 position in other epochs
for spec in "987952 d6127abc1a9121eb5e390936addf7541 2021-04-23T05:01:51.810" "1194310 bec1279f51cf7265ab2b27cfdc4c8d38 2023-04-14T08:11:17.767" \
            "1033444 b021294a124daff6479b190f867856c8 2021-09-15T23:50:10.154" "1298620 4e9ce7506e6d9af975824ec4b407e947 2024-05-17T03:39:44.618" \
            "413735 105a0dc16d0344ab22bb6d71fc714a5a 2015-02-24T06:30:19.734"; do
  set -- $spec
  run "control $1" "data/decam/ctl_$2.fits.fz" 1 245.3050639 -10.3658233 "$3" "out/ctl_$1" --forced --gaia-cache out/gaia_857769.json
done
# Legacy Survey DR10 catalogue and coadds at the 2016, 2019 and 2023 positions
echo "=== DR10 2016"; $PY "$HERE/blank_sky.py" 243.2391 -8.4321 data/ls/cat_2016.json out/blank_2016.png data/ls/cut_2016_g.fits data/ls/cut_2016_i.fits
echo "=== DR10 2019"; $PY "$HERE/blank_sky.py" 245.3050639 -10.3658233 data/ls/cat_2019.json out/blank_2019.png data/ls/cut_2019_g.fits data/ls/cut_2019_r.fits data/ls/cut_2019_i.fits
echo "=== DR10 2023"; $PY "$HERE/blank_sky.py" 247.0318 -12.82073 data/ls/cat_2023.json out/blank_2023.png data/ls/cut_2023_g.fits data/ls/cut_2023_r.fits data/ls/cut_2023_i.fits

# 3. parent's unverified 2021 frames that land on a CCD: forced photometry at this audit's orbit prediction
run "forced 1033449" data/decam_new/6f158db0f9786d80771c7ca8619fa0d8.fits.fz 1 245.5085459 -11.8395575 2021-09-16T00:00:10.537 out/forced_1033449 --gaia-cache out/gaia_1033449.json --forced
run "forced 1034619" data/decam_new/2bda19d86fdde149389ec04009a17927.fits.fz 1 245.5275531 -11.8542344 2021-09-18T23:52:45.968 out/forced_1034619 --gaia-cache out/gaia_1034619.json --forced

# 4. independent orbit: our 10 archival positions + the 11 verbatim 2025 MPC ITF X05 rows,
#    plus the two 2026 Rubin alert positions from Fink (held out of every fit except fit_v2_all)
$PY "$HERE/build_obs.py" out/obs_v2_nofink.csv "$HERE/itf_rl00js0_mpc80.txt" \
    out/cfht_1938240.json:T14 out/cfht_1938241.json:T14 out/cfht_1938242.json:T14 out/cfht_1938250.json:T14 \
    out/decam_857769.json:W84 out/decam_863505.json:W84 out/decam_863510.json:W84 \
    out/cfht2023_2880160p.json:T14 out/cfht2023_2880169p.json:T14 out/cfht2023_2880173p.json:T14 > /dev/null
$PY "$HERE/fink_positions.py" data/fink/conesearch.json out/fink_2026.csv
{ cat out/obs_v2_nofink.csv; tail -n +2 out/fink_2026.csv; } > out/obs_v2.csv
F="$PY $HERE/fit_orbit.py out/obs_v2.csv"
$F out/fit_v2 --drop-year 2026 > out/fit_v2.log &
$F out/fit_v2_all > out/fit_v2_all.log &
for y in 2016 2019 2023 2025; do $F "out/fit_v2_drop$y" --drop-year "$y" 2026 > "out/fit_v2_drop$y.log" & done
wait
for f in fit_v2 fit_v2_all fit_v2_drop2016 fit_v2_drop2019 fit_v2_drop2023 fit_v2_drop2025; do
  echo "=== $f"; grep -E "dof=|^  (a|q) |held-out|fink" "out/$f.log" || true
done

# 5. comparison with the parent's ADES
$PY "$HERE/compare_ades.py" data/zenodo/ades/obs_full_5opp_23obs_ades2022.psv out/compare_with_author.csv \
    out/cfht_1938240.json out/cfht_1938241.json out/cfht_1938242.json out/cfht_1938250.json \
    out/decam_857769.json out/decam_863505.json out/decam_863510.json \
    out/cfht2023_2880160p.json out/cfht2023_2880169p.json out/cfht2023_2880173p.json

# 6. precision test of the published heliocentric elements (Horizons)
$PY "$HERE/helio_rounding_test.py" out/fit_v2_all_state.npy

# 7. 2027-04-21 occultation of Gaia DR3 4326202879457028352: all-data fit and the fit without 2026
$PY "$HERE/occultation.py" out/fit_v2_all 4326202879457028352 2027-04-21T08:49:40 out/occ_v2_all.json \
    --star-cache out/gaia_occ_star.json > out/occ_v2_all.log
$PY "$HERE/occultation.py" out/fit_v2 4326202879457028352 2027-04-21T08:49:40 out/occ_v2_no2026.json \
    --star-cache out/gaia_occ_star.json > out/occ_v2_no2026.log
grep -hE "nominal|Monte" out/occ_v2_all.log out/occ_v2_no2026.log

# 8. summary tables and the figure
$PY "$HERE/collect_results.py" out out
$PY "$HERE/make_figure.py" out data out/figure.webp
