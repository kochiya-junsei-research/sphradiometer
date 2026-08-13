#!/bin/bash
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then echo "usage: $0 WORK_DIR [CONFIG.ini]" >&2; exit 2; fi
work=$(realpath -m "$1")
here=$(cd "$(dirname "$0")" && pwd)
config=$(realpath "${2:-$here/o2_population.ini.example}")
command -v gstlal_generate_inspiral_pipe_dag >/dev/null || {
  echo "missing gstlal_generate_inspiral_pipe_dag" >&2; exit 1;
}
mkdir -p "$work"
cp "$config" "$work/o2_population.ini"
if grep -q '/path/to\|YOUR_USER' "$work/o2_population.ini"; then
  echo "Prepared $work/o2_population.ini"
  echo "Replace /path/to and YOUR_USER values, then rerun this command with the edited config."
  exit 0
fi
echo "Large inputs and products remain under $work"
echo "If frame_cache_file is empty, authenticated datafind/OSDF access is required."
echo "Alternatively pre-download frames and set data_settings.frame_cache_file."
cd "$work"
env -u SINGULARITY_CONTAINER -u APPTAINER_CONTAINER \
  -u SINGULARITY_BINDPATH -u APPTAINER_BINDPATH \
  gstlal_generate_inspiral_pipe_dag \
    --config o2_population.ini --stage gstlal --copy
mapfile -t dags < <(find "$work" -maxdepth 1 -name '*.dag' -type f -print)
if [[ ${#dags[@]} -eq 0 ]]; then
  echo "GstLAL generation completed but produced no top-level DAG" >&2
  exit 1
fi
/usr/bin/python3 "$here/../normalize_dag_node_names.py" "${dags[@]}"
echo "Generated DAG(s): ${dags[*]}"
