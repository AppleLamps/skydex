#!/usr/bin/env bash
# Download every public input used by this audit into ./data (run from an empty working directory).
# Single CCD extensions only: NOIRLab Astro Data Archive (DECam InstCal) and CADC (CFHT MegaCam, via raven).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-python3} -I"
mkdir -p data/decam data/decam_new data/cfht data/cfht2023 data/ls data/fink data/zenodo out

# --- detections: DECam InstCal CCDs (md5 from the NOIRLab archive) and the S18 data-quality mask
$PY "$HERE/fetch_decam_ccd.py" 55a0a25cd629ce66e2d83d8332bc830d 245.30528 -10.36641 data/decam/ooi_857769_S18.fits.fz
curl -sSf -o data/decam/ood_857769_S18.fits.fz "https://astroarchive.noirlab.edu/api/retrieve/9fc9e562568b523b9727f80d9f1d7a1e/?hdus=0,17"
$PY "$HERE/fetch_decam_ccd.py" fbc543a3565b35ed081d8065ae4b6fd7 244.954855 -10.342108 data/decam/ooi_0608a.fits.fz
$PY "$HERE/fetch_decam_ccd.py" b7963592df932776e65cfc6d8361a249 244.954757 -10.342106 data/decam/ooi_0608b.fits.fz

# --- detections: CFHT MegaCam 2016-06-07 (run 16AD81), the CCD containing the prediction
for e in 1938240p 1938241p 1938242p 1938250p; do
  $PY "$HERE/fetch_cfht_ccd.py" "$e" 243.2394 -8.4327 data/cfht
done

# --- detections: CFHT MegaCam 2023-06-22 (run 23AH32), 40 s frames with trailed stars
for e in 2880160p 2880169p 2880173p; do
  $PY "$HERE/fetch_cfht_ccd.py" "$e" 247.03179 -12.82072 data/cfht2023
done

# --- Legacy Survey DR10 catalogue boxes and coadd cutouts at the 2016, 2019 and 2023 positions
LS="https://www.legacysurvey.org/viewer"
curl -sSf -o data/ls/cat_2016.json "$LS/ls-dr10/cat.json?ralo=243.2331&rahi=243.2451&declo=-8.4381&dechi=-8.4261"
curl -sSf -o data/ls/cat_2019.json "$LS/ls-dr10/cat.json?ralo=245.2990&rahi=245.3110&declo=-10.3718&dechi=-10.3598"
curl -sSf -o data/ls/cat_2023.json "$LS/ls-dr10/cat.json?ralo=247.0258&rahi=247.0378&declo=-12.8267&dechi=-12.8147"
for spec in "2016 243.2391 -8.4321" "2019 245.3050639 -10.3658233" "2023 247.0318 -12.82073"; do
  set -- $spec
  for b in g r i; do
    curl -sSf -o "data/ls/cut_$1_$b.fits" "$LS/fits-cutout?ra=$2&dec=$3&layer=ls-dr10&pixscale=0.262&size=120&bands=$b"
  done
done

# --- the two 2026 Rubin alerts on RL00js0, verbatim from the Fink/LSST broker API
$PY "$HERE/fink_fetch.py" data/fink/conesearch.json

# --- static-sky controls at the measured 2019-05-14 position (other epochs)
for m in d6127abc1a9121eb5e390936addf7541 bec1279f51cf7265ab2b27cfdc4c8d38 b021294a124daff6479b190f867856c8 \
         4e9ce7506e6d9af975824ec4b407e947 105a0dc16d0344ab22bb6d71fc714a5a; do
  $PY "$HERE/fetch_decam_ccd.py" "$m" 245.3050639 -10.3658233 "data/decam/ctl_$m.fits.fz"
done

# --- the parent finding's 7 "archive_offline_unverified" post-2021 DECam frames
#     (two land on a CCD and are downloaded; ccd_distance.py reports the other five)
$PY "$HERE/fetch_decam_ccd.py" 6f158db0f9786d80771c7ca8619fa0d8 245.5085459 -11.8395575 data/decam_new/6f158db0f9786d80771c7ca8619fa0d8.fits.fz
$PY "$HERE/fetch_decam_ccd.py" 2bda19d86fdde149389ec04009a17927 245.5275531 -11.8542344 data/decam_new/2bda19d86fdde149389ec04009a17927.fits.fz
$PY "$HERE/ccd_distance.py" 5bfbd8c2d8c58c09eda1bb1578062116 245.5393707 -11.6439526
$PY "$HERE/ccd_distance.py" b83264ee0aa1dd506e5d4ee1f4df8476 245.5393012 -11.6439772
$PY "$HERE/ccd_distance.py" aceee4671210f18dcaa6e5f70281586f 245.5392915 -11.6439807
$PY "$HERE/ccd_distance.py" 5ff8b7d7ecc58dea76451a61fa4b4c7d 245.5275621 -11.8542411
$PY "$HERE/ccd_distance.py" 974007966f39482e5e7b7aa153554e97 247.9234048 -12.8886726

# --- parent finding's published ADES (for the position-by-position comparison only)
curl -sSfL -o data/zenodo/repro.zip "https://zenodo.org/api/records/25160949/files/rl00js0_reproducibility_v1.3.zip/content"
$PY -c "import zipfile,sys; zipfile.ZipFile(sys.argv[1]).extract('ades/obs_full_5opp_23obs_ades2022.psv', sys.argv[2])" \
    data/zenodo/repro.zip data/zenodo
echo "inputs ready in ./data"
