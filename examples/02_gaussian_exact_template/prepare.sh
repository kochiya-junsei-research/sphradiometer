#!/bin/bash
set -euo pipefail

if [[ $# -ne 1 ]]; then echo "usage: $0 WORK_DIR" >&2; exit 2; fi
work=$(realpath -m "$1")
here=$(cd "$(dirname "$0")" && pwd)
prefix=${SPHRADIOMETER_PREFIX:-$HOME/local}
export PATH="$prefix/bin:$PATH"
export PYTHONPATH="$prefix/lib/python3/dist-packages${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
for exe in gstlal_fake_frames gstlal_svd_bank gstlal_inspiral \
  gstlal_inspiral_calc_snr sph_skymap_precompute.py \
  sph_skymap_from_calc_snr.py condor_submit_dag; do
  command -v "$exe" >/dev/null || { echo "missing executable: $exe" >&2; exit 1; }
done
mkdir -p "$work"
cp "$here/exact_template.ini" "$work/exact_template.ini"
sed -i "s|@EXAMPLE_DIR@|$here|g" "$work/exact_template.ini"
sed -i "s|/home/USERNAME/local|$prefix|g; s|YOUR_USER|${USER:?}|g" "$work/exact_template.ini"
echo "Prepared $work/exact_template.ini"
echo "Using shared local installation: $prefix"
echo "Run:"
echo "  $here/configure_exact_template.py $work/exact_template.ini"
echo "  cd $work && condor_submit_dag exact_template.dag"
