#!/bin/bash
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$here/outputs" "$here/matplotlib"
export MPLBACKEND=Agg
export MPLCONFIGDIR="$here/matplotlib"

sph_skymap_from_calc_snr.py \
  --calc-snr-dir "$here/input/calc_snr" \
  --instruments H1,L1 \
  --bank-number 1 --row-number 114 \
  --coinc-event-id 215565 \
  --center-time 1186645337.981779337 \
  --pre-trigger 0.12 --precalc-len 438 \
  --output-fits "$here/outputs/skymap.fits" \
  --output-fits-p "$here/outputs/skymap_p.fits" \
  --output-fits-n "$here/outputs/skymap_n.fits" \
  --output-coeff-p "$here/outputs/coeffp.fits" \
  --output-coeff-n "$here/outputs/coeffn.fits" \
  --output-png "$here/outputs/skymap.png" \
  --ra-deg 304.757878430223 --dec-deg 23.826269428810 \
  --contour 50 90 --timing
