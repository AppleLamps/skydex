#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha=44c7afc49d02b7a5e3d8e416710b645f4c9b0da5
url="https://raw.githubusercontent.com/macrogrants/skydex/$sha/findings/code/gct-archive-407-tnos"
for f in catalog.csv GCT0516_W84.psv mpc_all_20261210_wave2_part2_part1.psv mpc_all_20261210_extras_x1_W84_part1_catalog_objects.psv; do
  test -s "$f" || curl -fLsS "$url/$f" -o "$f"
done
test -s de440s.bsp || curl -fLsS 'https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp' -o de440s.bsp
python orbit.py lead GCT0053 GCT0516
python checks.py GCT0516 GCT0053
python resonance.py 12000000 0.5 12
python resonance.py 30000000 1.0 3
python resonance.py 1000000 0.25 2
python plot.py res_30000000_1.0.npz
