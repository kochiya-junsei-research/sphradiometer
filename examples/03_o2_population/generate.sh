#!/bin/bash
set -euo pipefail

if [[ $# -ne 2 ]]; then
	echo "usage: $0 USERNAME PUBLIC_HTML_DIR" >&2
	echo 'example: ./generate.sh your.name "$HOME/public_html/o2_population"' >&2
	exit 2
fi

username=$1
public_html=$(realpath -m "$2")
here=$(cd "$(dirname "$0")" && pwd)
work="$here/work"
config="$work/o2_population.ini"

for executable in python3 curl lalapps_inspinj ligolw_no_ilwdchar \
	gstlal_reference_psd gstlal_median_of_psds gstlal_bank_splitter \
	gstlal_svd_bank sph_skymap_injection_pipe.py; do
	command -v "$executable" >/dev/null || {
		echo "missing required executable: $executable" >&2
		exit 1
	}
done

mkdir -p "$work" "$public_html"
cp "$here/o2_population.ini.example" "$config"

python3 "$here/prepare_inputs.py" \
	--username "$username" \
	--webdir "$public_html" \
	--example-dir "$here" \
	"$config"

cd "$work"
env -u SINGULARITY_CONTAINER -u APPTAINER_CONTAINER \
	-u SINGULARITY_BINDPATH -u APPTAINER_BINDPATH \
	sph_skymap_injection_pipe.py "$config"

/usr/bin/python3 "$here/normalize_dag_node_names.py" "$work/o2_population.dag"

echo
echo "Generated the controlled O2 injection/localization DAG:"
echo "  $work/o2_population.dag"
echo "The required public O2 frames and data-quality segments are already local."
echo "Submit with:"
echo "  cd $work"
echo "  condor_submit_dag o2_population.dag"
