#!/usr/bin/env python3
"""Generate a DAG that turns a GstLAL candidate manifest into skymaps."""

import argparse
import configparser
import csv
import importlib.util
import itertools
import json
import os
import re
import shutil
import sqlite3

from gstlal.htcondor_helper import baseDAG, base_htcondor_layer
from sph_skymap_common import condor_options_from_config, without_inherited_container


def log(message):
	print(f"[sph_skymap_injection_pipe] {message}", flush=True)


try:
	from gstlal import diagnostics
except ImportError:
	diagnostics = None

if diagnostics is None or any(not hasattr(diagnostics, name) for name in ("svd_bank_strings_from_cache", "query_noise_candidates_from_sqlite", "make_noise_candidate_manifest_rows")):
	source_diagnostics = "/src/gstlal/gstlal-ugly/python/diagnostics.py"
	if os.path.exists(source_diagnostics):
		spec = importlib.util.spec_from_file_location("gstlal_ugly_diagnostics", source_diagnostics)
		diagnostics = importlib.util.module_from_spec(spec)
		spec.loader.exec_module(diagnostics)


def abs_if_set(value):
	value = str(value or "").strip()
	return os.path.abspath(value) if value else ""


def split_channels(value):
	return [item.strip() for item in value.replace("\n", ",").split(",") if item.strip()]


def read_manifest(path):
	with open(path, newline="") as f:
		rows = list(csv.DictReader(f))
	if not rows:
		raise ValueError(f"manifest is empty: {path}")
	return rows


def executable(name):
	# Keep all workflow stages on the same installed/runtime-overlay version as
	# this generator.  A system /usr/bin copy may be older than a selected
	# overlay and must not take precedence merely because it appears in PATH.
	sibling = os.path.join(os.path.dirname(os.path.abspath(__file__)), name)
	return sibling if os.path.exists(sibling) else (shutil.which(name) or sibling)


def split_combo(combo):
	return [combo[i:i + 2] for i in range(0, len(combo), 2)]


def parse_instruments(value):
	return sorted([ifo.strip() for ifo in value.replace(",", " ").split() if ifo.strip()])


def parse_ifo_assignments(value):
	assignments = {}
	for item in split_channels(value):
		if "=" in item:
			ifo, path = item.split("=", 1)
		else:
			ifo, path = item.split(":", 1)
		assignments[ifo.strip()] = path.strip()
	return assignments


def select_channels(channels, instruments):
	assignments = parse_ifo_assignments(",".join(channels))
	missing = sorted(set(instruments) - set(assignments))
	if missing:
		raise ValueError(f"no channel configured for {', '.join(missing)}")
	return [f"{ifo}={assignments[ifo]}" for ifo in instruments]


def expand_svd_banks(value, instruments):
	"""Find the same selected SVD subbank for every paper detector."""
	assignments = parse_ifo_assignments(value)
	if not assignments:
		raise ValueError("no SVD banks were configured")
	prototype = next(iter(assignments.values()))
	prototype_ifo = next(iter(assignments))
	for ifo in instruments:
		if ifo in assignments:
			continue
		basename = os.path.basename(prototype)
		if not basename.startswith(f"{prototype_ifo}-"):
			raise ValueError(f"cannot infer the {ifo} SVD bank from {prototype}")
		candidate = os.path.join(
			os.path.dirname(prototype), f"{ifo}-{basename.split('-', 1)[1]}"
		)
		if not os.path.exists(candidate):
			raise FileNotFoundError(f"paper detector {ifo} SVD bank does not exist: {candidate}")
		assignments[ifo] = candidate
	return ",".join(f"{ifo}:{assignments[ifo]}" for ifo in instruments)


def detector_combinations(instruments, spec):
	spec = str(spec or "all").strip()
	if spec in ("all", "multi"):
		return [
			"".join(combo)
			for n in range(2, len(instruments) + 1)
			for combo in itertools.combinations(instruments, n)
		]
	combinations = [item.strip() for item in spec.replace(" ", ",").split(",") if item.strip()]
	if any(len(combo) < 4 for combo in combinations):
		raise ValueError("paper precomputation requires at least two detectors per combination")
	return combinations


def combo_from_ifos(ifos):
	return "".join(sorted(ifos))


def discover_channels(run_dir):
	configs = [
		os.path.join(run_dir, "finalized_O3a_chunk8.ini"),
		os.path.join(run_dir, "O3a_chunk8.ini"),
	]
	for path in configs:
		if not os.path.exists(path):
			continue
		channels = {}
		ifo = None
		for line in open(path):
			match = re.match(r"\s*\[\[\[(H1|L1|V1|K1)\]\]\]", line)
			if match:
				ifo = match.group(1)
				continue
			match = re.match(r"\s*channel_name\s*=\s*(.+?)\s*$", line)
			if match and ifo:
				channels[ifo] = match.group(1).strip().strip('"')
		if channels:
			return ",".join(f"{ifo}={channels[ifo]}" for ifo in sorted(channels))
	raise FileNotFoundError(f"could not discover detector channel names in {run_dir}")


def discover_first_existing(run_dir, names):
	for name in names:
		path = os.path.join(run_dir, name)
		if os.path.exists(path):
			return path
	return ""

def gstlal_database_mode(cp):
	mode = cp.get("gstlal", "database_type", fallback="").strip().lower()
	if not mode:
		if cp.has_option("gstlal", "noise_database") or cp.has_option("gstlal", "candidate_database"):
			mode = "noise"
		else:
			mode = "injection"
	if mode in ("background", "zerolag", "candidate", "candidates"):
		mode = "noise"
	if mode not in ("injection", "noise"):
		raise ValueError("[gstlal] database_type must be 'injection' or 'noise'")
	return mode


def gstlal_database_path(cp, mode):
	if mode == "noise":
		for option in ("noise_database", "candidate_database", "database", "injection_database"):
			if cp.has_option("gstlal", option):
				return abs_if_set(cp.get("gstlal", option))
	else:
		for option in ("injection_database", "database"):
			if cp.has_option("gstlal", option):
				return abs_if_set(cp.get("gstlal", option))
	raise ValueError(f"[gstlal] is missing a SQLite database option for {mode} mode")


def trigger_observables_from_sqlite(database, coinc_event_ids):
	coinc_event_ids = [int(value) for value in coinc_event_ids]
	if not coinc_event_ids:
		return {}
	placeholders = ",".join("?" for _ in coinc_event_ids)
	query = f"""
SELECT
	cem.coinc_event_id,
	si.ifo,
	si.snr,
	si.end_time + si.end_time_ns * 1e-9 AS end_time,
	si.coa_phase
FROM coinc_event_map cem
JOIN sngl_inspiral si ON
	cem.table_name = 'sngl_inspiral'
	AND cem.event_id = si.event_id
WHERE cem.coinc_event_id IN ({placeholders})
ORDER BY cem.coinc_event_id, si.ifo
"""
	result = {}
	with sqlite3.connect(database) as conn:
		for coinc_id, ifo, snr, end_time, phase in conn.execute(
			query, coinc_event_ids
		):
			values = result.setdefault(str(coinc_id), {
				"trigger_snr": {},
				"trigger_time": {},
				"trigger_phase": {},
			})
			values["trigger_snr"][ifo] = snr
			values["trigger_time"][ifo] = end_time
			values["trigger_phase"][ifo] = phase
	return result


def format_ifo_values(values):
	return ",".join(f"{ifo}={values[ifo]:.17g}" for ifo in sorted(values))


def build_auto_manifest(cp, dag_dir):
	if diagnostics is None:
		raise ImportError("gstlal.diagnostics is required for [gstlal] auto-discovery mode")

	run_dir = abs_if_set(cp.get("gstlal", "run_dir"))
	mode = gstlal_database_mode(cp)
	database = gstlal_database_path(cp, mode)
	bank_map_path = ""
	output_root = os.path.join(dag_dir, "outputs")
	os.makedirs(output_root, exist_ok=True)
	log(f"auto mode enabled ({mode})")
	log(f"gstlal run_dir = {run_dir}")
	log(f"{mode} database = {database}")
	log(f"workflow output root = {output_root}")

	manifest_cp = configparser.ConfigParser()
	manifest_cp.add_section("manifest")
	manifest_cp.set("manifest", "sqlite", database)
	manifest_cp.set("manifest", "association", cp.get("manifest", "association", fallback="exact"))
	manifest_cp.set("manifest", "order_by", cp.get("manifest", "order_by", fallback="far"))
	manifest_cp.set("manifest", "order", cp.get("manifest", "order", fallback="asc"))
	manifest_cp.set("manifest", "limit", cp.get("manifest", "limit", fallback=""))
	manifest_cp.set("manifest", "allow_missing_bank_rows", "false")
	for key in ("far_lt", "far_lte", "far_gt", "far_gte", "snr_lt", "snr_lte", "snr_gt", "snr_gte", "likelihood_lt", "likelihood_lte", "likelihood_gt", "likelihood_gte", "where", "instruments", "exclude_time_windows", "exclude_injection_associations", "zero_lag_only"):
		if cp.has_option("manifest", key):
			manifest_cp.set("manifest", key, cp.get("manifest", key))
	for key, fallback in (("gps_pad", "70"), ("snr_pad", "1"), ("pre_trigger", "0.12"), ("row_counts", "1")):
		manifest_cp.set("manifest", key, cp.get("manifest", key, fallback=fallback))
	if cp.has_section("calc_snr"):
		manifest_cp.set("manifest", "ht_gate_threshold", cp.get("calc_snr", "ht_gate_threshold", fallback=""))
	segments_xml = discover_first_existing(run_dir, ["segments.xml.gz", "segments.xml"])
	channel_string = discover_channels(run_dir)
	manifest_cp.set("manifest", "run_dir", run_dir)
	manifest_cp.set("manifest", "channel_name", channel_string)

	if mode == "noise":
		log(
			"querying non-injection SQLite "
			f"(order_by={manifest_cp.get('manifest', 'order_by')}, "
			f"order={manifest_cp.get('manifest', 'order')}, "
			f"limit={manifest_cp.get('manifest', 'limit') or 'none'})"
		)
		rows = diagnostics.query_noise_candidates_from_sqlite(manifest_cp)
		log(f"selected {len(rows)} noise/candidate rows from SQLite")
		log("resolving noise candidates to SVD bank rows and reference PSDs")
		manifest_rows = diagnostics.make_noise_candidate_manifest_rows(manifest_cp, rows)
		log(f"resolved {len(manifest_rows)} noise/candidate manifest rows")
		bank_map_path = ""
	else:
		manifest_cp.set("manifest", "injection_xml", discover_first_existing(run_dir, ["bbh_injections.xml", "injections.xml"]))

		log(
			"querying injection SQLite "
			f"(association={manifest_cp.get('manifest', 'association')}, "
			f"order_by={manifest_cp.get('manifest', 'order_by')}, "
			f"order={manifest_cp.get('manifest', 'order')}, "
			f"limit={manifest_cp.get('manifest', 'limit') or 'none'})"
		)
		rows = diagnostics.query_recovered_injections_from_sqlite(manifest_cp)
		log(f"selected {len(rows)} recovered injection rows from SQLite")
		min_ifo = int(cp.get("manifest", "min_ifo", fallback="2"))
		rows = [
			row for row in rows
			if len(split_combo(combo_from_ifos(
				item.strip() for item in str(row["instruments"]).split(",")
			))) >= min_ifo
		]
		log(f"resolving {len(rows)} recovered-trigger templates to exact SVD bank rows")
		manifest_rows = diagnostics.make_injection_manifest_rows(manifest_cp, rows)
		log(f"resolved {len(manifest_rows)} recovered-trigger manifest rows")

	observables = trigger_observables_from_sqlite(
		database, [row["coinc_event_id"] for row in manifest_rows]
	)
	for row in manifest_rows:
		values = observables[str(row["coinc_event_id"])]
		for key in ("trigger_snr", "trigger_time", "trigger_phase"):
			row[key] = format_ifo_values(values[key])
	manifest_path = os.path.join(output_root, "autogenerated_manifest.csv")
	with open(manifest_path, "w", newline="") as f:
		writer = csv.DictWriter(
			f,
			fieldnames=diagnostics.INJECTION_MANIFEST_COLUMNS + [
				"trigger_snr",
				"trigger_time",
				"trigger_phase",
			],
		)
		writer.writeheader()
		writer.writerows(manifest_rows)
	log(f"wrote autogenerated manifest: {manifest_path}")

	discovered = {
		"manifest": manifest_path,
		"frame_cache": abs_if_set(cp.get("gstlal", "frame_cache", fallback="")) or discover_first_existing(run_dir, ["frame.cache", "original_frame.cache"]),
		"segments_xml": segments_xml,
		"channel_name": channel_string,
		"reference_psd": manifest_rows[0]["reference_psd"] if manifest_rows else "",
		"injection_xml": discover_first_existing(run_dir, ["bbh_injections.xml", "injections.xml"]) if mode == "injection" else "",
		"injection_time_slide_file": discover_first_existing(run_dir, ["inj_tisi.xml", "injection_timeslides.xml", "injection_time_slides.xml"]) if mode == "injection" else "",
	}
	print("Auto-discovered GstLAL run products:")
	for key, value in sorted(discovered.items()):
		print(f"  {key}: {value}")
	if bank_map_path:
		print(f"  bank_row_map: {bank_map_path}")
	print(f"  manifest_rows: {len(manifest_rows)}")
	return read_manifest(manifest_path), discovered


def main():
	parser = argparse.ArgumentParser()
	parser.add_argument("config")
	args = parser.parse_args()

	cp = configparser.ConfigParser()
	read_files = cp.read(args.config)
	if not read_files:
		raise FileNotFoundError(f"could not read config file: {args.config}")

	dag_dir = os.path.dirname(os.path.abspath(args.config))
	output_root = os.path.join(dag_dir, "outputs")
	calc_snr_root = os.path.join(output_root, "calc_snr")
	skymap_root = os.path.join(output_root, "skymap")
	skymap_branch_root = os.path.join(output_root, "skymap_branch")
	coeff_root = os.path.join(output_root, "coeff")
	validation_root = os.path.join(output_root, "validation")
	summary_root = abs_if_set(cp.get("summary", "output_dir", fallback="")) or os.path.join(output_root, "summary")
	log(f"reading config: {os.path.abspath(args.config)}")
	log(f"DAG directory: {dag_dir}")

	os.makedirs(dag_dir, exist_ok=True)
	os.makedirs(os.path.join(dag_dir, "logs"), exist_ok=True)
	os.makedirs(output_root, exist_ok=True)
	os.makedirs(calc_snr_root, exist_ok=True)
	os.makedirs(skymap_root, exist_ok=True)
	os.makedirs(skymap_branch_root, exist_ok=True)
	os.makedirs(coeff_root, exist_ok=True)
	os.makedirs(validation_root, exist_ok=True)
	os.makedirs(summary_root, exist_ok=True)

	if cp.has_section("gstlal") and cp.has_option("gstlal", "run_dir") and any(cp.has_option("gstlal", option) for option in ("injection_database", "noise_database", "candidate_database", "database")):
		manifest, discovered = build_auto_manifest(cp, dag_dir)
	elif cp.has_section("injections") and cp.has_option("injections", "manifest"):
		log(f"reading explicit manifest: {cp.get('injections', 'manifest')}")
		manifest = read_manifest(cp.get("injections", "manifest"))
		discovered = {}
	else:
		sections = ", ".join(cp.sections()) or "none"
		raise ValueError(
			"config must either define [gstlal] run_dir and a database "
			"for auto mode, or [injections] manifest for explicit mode. "
			f"Parsed sections: {sections}. Config path: {os.path.abspath(args.config)}"
		)
	log(f"manifest rows to schedule: {len(manifest)}")
	summary_enabled = all(
		row.get("ra_deg", "").strip() and row.get("dec_deg", "").strip()
		for row in manifest
	)
	condor_opts = condor_options_from_config(
		cp,
		dag_dir,
		default_request_cpus="1",
		default_request_memory="4GB",
		default_request_disk="4GB",
	)
	preparation_enabled = cp.has_section("preparation") and cp.getboolean(
		"preparation", "enabled", fallback=False
	)
	preparation = {}
	if preparation_enabled:
		preparation_path = abs_if_set(cp.get("preparation", "manifest"))
		if not preparation_path:
			raise ValueError("[preparation] enabled=true requires manifest")
		with open(preparation_path, encoding="utf-8") as stream:
			preparation = json.load(stream)
		log(
			"DAG preparation enabled: "
			f"{len(preparation['reference_psds'])} reference PSD jobs, "
			f"one median PSD job, {len(preparation['banks'])} bank-split jobs, "
			f"and {len(preparation['svd_banks'])} SVD jobs"
		)
	precompute_enabled = cp.has_section("precompute") and cp.getboolean("precompute", "enabled", fallback=True)
	precompute_layer = None
	precompute_combinations = []
	precompute_opts_list = []
	precompute_io_list = []
	if precompute_enabled:
		precompute_instruments = parse_instruments(cp.get("precompute", "instruments"))
		precompute_combinations = detector_combinations(
			precompute_instruments,
			cp.get("precompute", "combinations", fallback="all"),
		)
		precalc_len = cp.get("precompute", "precalc_len", fallback="438")
		default_precalc_name = f"{''.join(precompute_instruments)}_paper_{precalc_len}_full"
		combined_precalc_dir = abs_if_set(cp.get(
			"precompute",
			"precalc_dir",
			fallback=os.path.join(output_root, "precalc", default_precalc_name),
		))
		configured_skymap_precalc_dir = abs_if_set(cp.get("skymap", "precalc_dir", fallback=""))
		if configured_skymap_precalc_dir and configured_skymap_precalc_dir != combined_precalc_dir:
			raise ValueError(
				"[precompute] precalc_dir and [skymap] precalc_dir must match "
				"when generating a combined DAG"
			)
		cp.set("skymap", "precalc_dir", combined_precalc_dir)
		os.makedirs(combined_precalc_dir, exist_ok=True)
	log("building HTCondor layers")

	precompute_executable = executable("sph_skymap_precompute.py")
	calc_wrapper_executable = executable("sph_gstlal_inspiral_calc_snr.py")
	install_prefix = abs_if_set(cp.get("condor", "install_prefix"))
	calc_snr_executable = os.path.join(install_prefix, "bin", "gstlal_inspiral_calc_snr")
	if not os.path.isfile(calc_snr_executable):
		calc_snr_executable = shutil.which("gstlal_inspiral_calc_snr") or calc_snr_executable
	map_executable = executable("sph_skymap_from_calc_snr.py")
	summary_executable = executable("sph_skymap_injection_summary.py")
	reference_psd_layer = None
	median_psd_layer = None
	bank_split_layer = None
	svd_layer = None
	with without_inherited_container():
		if preparation_enabled:
			reference_psd_layer = base_htcondor_layer(
				executable="gstlal_reference_psd",
				node_name="gstlal_reference_psd",
				output_path=os.path.join(dag_dir, "gstlal_reference_psd"),
				**condor_opts,
			)
			median_psd_layer = base_htcondor_layer(
				executable="gstlal_median_of_psds",
				node_name="gstlal_median_of_psds",
				output_path=os.path.join(dag_dir, "gstlal_median_of_psds"),
				**condor_opts,
			)
			bank_split_layer = base_htcondor_layer(
				executable="gstlal_bank_splitter",
				node_name="gstlal_bank_splitter",
				output_path=os.path.join(dag_dir, "gstlal_bank_splitter"),
				**condor_opts,
			)
			svd_layer = base_htcondor_layer(
				executable="gstlal_svd_bank",
				node_name="gstlal_svd_bank",
				output_path=os.path.join(dag_dir, "gstlal_svd_bank"),
				**condor_opts,
			)
		if precompute_enabled and precompute_combinations:
			precompute_condor_opts = dict(condor_opts)
			for option, default in (
				("request_cpus", "2"),
				("request_memory", "6GB"),
				("request_disk", "4GB"),
			):
				precompute_condor_opts[option] = cp.get("precompute", option, fallback=default)
			precompute_layer = base_htcondor_layer(
				# The RESCEU container transform resolves a direct host-side
				# Python executable to the image's /usr/bin copy.  Pass the
				# explicitly bound overlay script to the image's interpreter.
				executable="/usr/bin/python3",
				node_name="sph_skymap_precompute",
				output_path=os.path.join(dag_dir, "sph_skymap_precompute"),
				**precompute_condor_opts,
			)
		calc_layer = base_htcondor_layer(
			executable="/usr/bin/python3",
			node_name="gstlal_inspiral_calc_snr",
			output_path=os.path.join(dag_dir, "gstlal_inspiral_calc_snr"),
			**condor_opts,
		)
		map_layer = base_htcondor_layer(
			executable="/usr/bin/python3",
			node_name="sph_skymap_from_calc_snr",
			output_path=os.path.join(dag_dir, "sph_skymap_from_calc_snr"),
			**condor_opts,
		)
		summary_layer = (
			base_htcondor_layer(
				executable="/usr/bin/python3",
				node_name="sph_skymap_injection_summary",
				output_path=os.path.join(dag_dir, "sph_skymap_injection_summary"),
				**condor_opts,
			)
			if summary_enabled
			else None
		)

	channel_names = split_channels(cp.get("data", "channel_name", fallback=discovered.get("channel_name", "")))
	if not channel_names:
		raise ValueError("channel names were not configured or discovered")
	log(f"using {len(channel_names)} channels: {', '.join(channel_names)}")
	svd_banks = cp.get("data", "svd_bank", fallback="")
	paper_instruments = parse_instruments(cp.get("calc_snr", "instruments", fallback=""))
	if paper_instruments:
		log(f"paper SNR reconstruction will use all configured detectors: {', '.join(paper_instruments)}")
	precalc_dir = abs_if_set(cp.get("skymap", "precalc_dir", fallback=""))
	psd_xml = abs_if_set(cp.get("data", "reference_psd", fallback=discovered.get("reference_psd", "")))
	global_injection_xml = abs_if_set(cp.get("injections", "injection_xml", fallback=discovered.get("injection_xml", "")))
	frame_cache = abs_if_set(cp.get("data", "frame_cache", fallback=discovered.get("frame_cache", "")))
	segments_xml = abs_if_set(cp.get("data", "segments_xml", fallback=discovered.get("segments_xml", "")))
	time_slide_file = abs_if_set(cp.get("data", "time_slide_file", fallback=discovered.get("injection_time_slide_file", "")))
	veto_segments_file = abs_if_set(cp.get("data", "veto_segments_file", fallback=""))

	calc_opts_list = []
	calc_io_list = []
	map_opts_list = []
	map_io_list = []
	summary_map_inputs = []

	if preparation_enabled:
		reference_opts_list = []
		reference_io_list = []
		reference_outputs = []
		for item in preparation["reference_psds"]:
			output = abs_if_set(item["output"])
			reference_outputs.append(output)
			reference_opts_list.append({
				"--gps-start-time": item["start"],
				"--gps-end-time": item["end"],
				"--data-source": cp.get("data", "data_source", fallback="frames"),
				"--channel-name": f"{item['ifo']}={parse_ifo_assignments(','.join(channel_names))[item['ifo']]}",
				"--psd-fft-length": cp.get("data", "psd_fft_length", fallback="32"),
				"--frame-segments-name": cp.get("data", "segments_name", fallback="datasegments"),
				"--sample-rate": "4096",
				"--frame-cache": frame_cache,
				"--frame-segments-file": segments_xml,
				"--write-psd": output,
			})
			reference_io_list.append({
				"inputs": [frame_cache, segments_xml],
				"outputs": [output],
			})
		median_output = abs_if_set(preparation["median_psd"])
		median_psd_layer.batch_set_arguments(
			[{"": reference_outputs, "--output-name": median_output}],
			list_of_io=[{"inputs": reference_outputs, "outputs": [median_output]}],
		)
		split_opts_list = []
		split_io_list = []
		svd_opts_list = []
		svd_io_list = []
		for ifo in sorted(preparation["banks"]):
			bank = abs_if_set(preparation["banks"][ifo])
			split_bank = abs_if_set(preparation["split_banks"][ifo])
			split_cache = abs_if_set(preparation["split_caches"][ifo])
			svd_bank = abs_if_set(preparation["svd_banks"][ifo])
			split_opts_list.append({
				"": bank,
				"--output-path": os.path.dirname(split_bank),
				"--output-cache": split_cache,
				"--n": "1",
				"--overlap": "0",
				"--sort-by": "mchirp",
				"--instrument": ifo,
				"--approximant": "0:100:TaylorF2",
				"--f-low": "15",
				"--max-f-final": "2048",
			})
			split_io_list.append({
				"inputs": [bank],
				"outputs": [split_bank, split_cache],
			})
			svd_opts_list.append({
				"--identity-transform": "",
				"--flow": "15",
				"--sample-rate": "4096",
				"--clipleft": "0",
				"--clipright": "0",
				"--samples-min": "2048",
				"--samples-max-256": "2048",
				"--samples-max-64": "2048",
				"--samples-max": "4096",
				"--autocorrelation-length": "701",
				"--bank-id": "0_0",
				"--ortho-gate-fap": "0.5",
				"--reference-psd": median_output,
				"--template-bank": split_bank,
				"--write-svd-bank": svd_bank,
			})
			svd_io_list.append({
				"inputs": [median_output, split_bank],
				"outputs": [svd_bank],
			})
		reference_psd_layer.batch_set_arguments(
			reference_opts_list, list_of_io=reference_io_list
		)
		bank_split_layer.batch_set_arguments(split_opts_list, list_of_io=split_io_list)
		svd_layer.batch_set_arguments(svd_opts_list, list_of_io=svd_io_list)

	for row in manifest:
		sim_id = row.get("simulation_id") or row.get("id")
		if not sim_id:
			raise ValueError("manifest row is missing simulation_id")
		tag = f"sim{sim_id}"
		calc_dir = os.path.join(calc_snr_root, tag)
		# Use a per-event synthetic DAG product instead of the output directory
		# itself.  gstlal.htcondor_helper connects layers with substring matching,
		# so directory names such as sim191 and sim1915 otherwise form a false
		# dependency.
		calc_dag_product = os.path.join(calc_dir, ".dag_product")
		os.makedirs(calc_dir, exist_ok=True)
		fits = os.path.join(skymap_root, f"{tag}.fits")
		fits_p = os.path.join(skymap_branch_root, f"{tag}_p.fits")
		fits_n = os.path.join(skymap_branch_root, f"{tag}_n.fits")
		coeff_p = os.path.join(coeff_root, f"{tag}_coeffp.fits")
		coeff_n = os.path.join(coeff_root, f"{tag}_coeffn.fits")
		png = os.path.join(skymap_root, f"{tag}.png")
		validation_report = os.path.join(validation_root, f"{tag}.json")

		row_psd = abs_if_set(row.get("reference_psd", "")) or psd_xml
		row_svd_bank = row.get("svd_bank", "") or svd_banks
		row_channel_names = split_channels(row.get("channel_name", "")) or channel_names
		if not row_svd_bank:
			raise ValueError(f"manifest row for simulation {sim_id} has no svd_bank")
		if not row_channel_names:
			raise ValueError(f"manifest row for simulation {sim_id} has no channel_name")
		row_instruments = split_combo(row.get("instruments", "")) if row.get("instruments") else [
			item.split("=", 1)[0] for item in row_channel_names
		]
		if paper_instruments:
			row_instruments = paper_instruments
			row_channel_names = select_channels(channel_names, row_instruments)
			row_svd_bank = expand_svd_banks(row_svd_bank, row_instruments)
		if len(row_instruments) < 2:
			raise ValueError(f"simulation {sim_id} has fewer than two active detectors")
		calc_opts = {
			"": [calc_wrapper_executable, calc_snr_executable],
			"--verbose": "",
			"--data-source": cp.get("data", "data_source", fallback="frames"),
			"--gps-start-time": row["gps_start_time"],
			"--gps-end-time": row["gps_end_time"],
			"--start": row.get("snr_start", row["gps_start_time"]),
			"--end": row.get("snr_end", row["gps_end_time"]),
			"--frame-cache": frame_cache,
			"--frame-segments-file": segments_xml,
			"--frame-segments-name": cp.get("data", "segments_name", fallback="datasegments"),
			"--channel-name": row_channel_names,
			"--reference-psd": row_psd,
			"--psd-fft-length": cp.get("data", "psd_fft_length", fallback="32"),
			"--svd-bank": row_svd_bank,
			"--bank-number": row["bank_number"],
			"--row-number": row["row_number"],
			"--row-counts": row.get("row_counts", "1"),
			"--outdir": calc_dir,
			"--tmp-space": os.path.join(calc_dir, "tmp"),
			"--complex": "",
			"--fir-stride": cp.get("calc_snr", "fir_stride", fallback="1"),
			"--ht-gate-threshold": row.get("ht_gate_threshold", cp.get("calc_snr", "ht_gate_threshold", fallback="")),
		}
		row_injection_xml = abs_if_set(row.get("injection_xml", "")) or global_injection_xml
		if row_injection_xml:
			calc_opts["--injections"] = row_injection_xml
		if time_slide_file:
			calc_opts["--time-slide-file"] = time_slide_file
		if veto_segments_file:
			calc_opts["--veto-segments-file"] = veto_segments_file
			calc_opts["--veto-segments-name"] = cp.get("data", "veto_segments_name", fallback="vetoes")
		if not calc_opts.get("--ht-gate-threshold"):
			calc_opts.pop("--ht-gate-threshold", None)
		if not calc_opts.get("--frame-segments-file"):
			calc_opts.pop("--frame-segments-file", None)
			calc_opts.pop("--frame-segments-name", None)

		calc_inputs = [
			frame_cache,
			segments_xml,
			row_psd,
		]
		calc_inputs.extend(parse_ifo_assignments(row_svd_bank).values())
		if row_injection_xml:
			calc_inputs.append(row_injection_xml)
		if time_slide_file:
			calc_inputs.append(time_slide_file)
		if veto_segments_file:
			calc_inputs.append(veto_segments_file)

		calc_opts_list.append(calc_opts)
		calc_io_list.append({"inputs": calc_inputs, "outputs": [calc_dag_product]})

		map_opts = {
			"": map_executable,
			"--calc-snr-dir": calc_dir,
			"--output-fits": fits,
			"--output-fits-p": fits_p,
			"--output-fits-n": fits_n,
			"--output-coeff-p": coeff_p,
			"--output-coeff-n": coeff_n,
			"--output-png": png,
			"--bank-number": row["bank_number"],
			"--row-number": row["row_number"],
			"--coinc-event-id": row.get("coinc_event_id", sim_id),
			"--center-time": row["center_time"],
			"--pre-trigger": row.get("pre_trigger", cp.get("skymap", "pre_trigger", fallback="0.12")),
			"--precalc-len": cp.get("skymap", "precalc_len", fallback="438"),
			"--instruments": ",".join(sorted(row_instruments)),
			"--expected-snr": row.get("trigger_snr", ""),
			"--expected-time": row.get("trigger_time", ""),
			"--expected-phase": row.get("trigger_phase", ""),
			"--max-snr-relative-error": cp.get("validation", "max_snr_relative_error", fallback="0.1"),
			"--max-time-error-samples": cp.get("validation", "max_time_error_samples", fallback="1.0"),
			"--max-phase-error": cp.get("validation", "max_phase_error", fallback="0.2"),
			"--validation-report": validation_report,
			"--ra-deg": row.get("ra_deg", ""),
			"--dec-deg": row.get("dec_deg", ""),
			"--contour": cp.get("skymap", "contour", fallback="50 90"),
			"--timing": "",
		}
		if precalc_dir:
			map_opts["--precalc-dir"] = precalc_dir
		if row.get("start_idx"):
			map_opts["--start-idx"] = row["start_idx"]
		map_opts = {k: v for k, v in map_opts.items() if v != ""}
		map_opts["--timing"] = ""

		map_inputs = [calc_dag_product]
		if precalc_dir:
			map_inputs.append(
				os.path.join(
					precalc_dir,
					f".dag_ready_{''.join(sorted(row_instruments))}.token",
				)
				if precompute_enabled
				else precalc_dir
			)
		map_opts_list.append(map_opts)
		summary_map_inputs.append(fits)
		map_io_list.append({
			"inputs": map_inputs,
			"outputs": [
				fits,
				fits_p,
				fits_n,
				coeff_p,
				coeff_n,
				png,
				validation_report,
			],
		})
	log(f"prepared {len(calc_opts_list)} gstlal_inspiral_calc_snr jobs")
	log(f"prepared {len(map_opts_list)} sph_skymap_from_calc_snr jobs")

	log("writing DAG and submit files")
	if precompute_enabled and precompute_combinations:
		precalc_dir = cp.get("skymap", "precalc_dir")
		for combo in precompute_combinations:
			precompute_opts = {
				"": precompute_executable,
				"--output-dir": precalc_dir,
				"--instruments": ",".join(precompute_instruments),
				"--combination": combo,
				"--precalc-len": cp.get("precompute", "precalc_len", fallback="438"),
				"--delta-t": cp.get("precompute", "delta_t", fallback=str(1.0 / 2048.0)),
			}
			if cp.getboolean("precompute", "reuse_existing", fallback=True):
				precompute_opts["--reuse-existing"] = ""
			if cp.getboolean("precompute", "force", fallback=False):
				precompute_opts["--force"] = ""
			precompute_opts_list.append(precompute_opts)
			precompute_io_list.append({
				"inputs": [],
				"outputs": [os.path.join(precalc_dir, f".dag_ready_{combo}.token")],
			})
		precompute_layer.batch_set_arguments(precompute_opts_list, list_of_io=precompute_io_list)
	calc_layer.batch_set_arguments(calc_opts_list, list_of_io=calc_io_list)
	map_layer.batch_set_arguments(map_opts_list, list_of_io=map_io_list)
	if summary_layer is not None:
		summary_opts = {
			"": summary_executable,
			# Do not use a DAG macro named "manifest": HTCondor reserves
			# "manifest" as a boolean submit command.
			"--input-manifest": discovered.get(
				"manifest",
				abs_if_set(cp.get("injections", "manifest", fallback="")),
			),
			"--skymap-dir": skymap_root,
			"--output-dir": summary_root,
		}
		summary_layer.batch_set_arguments(
			[summary_opts],
			list_of_io=[{
				"inputs": summary_map_inputs,
				"outputs": [
					os.path.join(summary_root, "summary.csv"),
					os.path.join(summary_root, "containment_summary.txt"),
					os.path.join(summary_root, "fig3_pp_plot.png"),
					os.path.join(summary_root, "fig4_searched_area.png"),
					os.path.join(summary_root, "fig90_searched_over_area90.png"),
				],
			}],
		)

	dag = baseDAG(dag_dir=dag_dir, dag_filename=cp.get("workflow", "dag_filename", fallback="injection_skymaps.dag"))
	svd_dag_layer = None
	if preparation_enabled:
		reference_psd_dag_layer = dag.add_layer(
			layer=reference_psd_layer,
			category="gstlal_reference_psd",
			retries=cp.getint("workflow", "retries", fallback=1),
		)
		bank_split_dag_layer = dag.add_layer(
			layer=bank_split_layer,
			category="gstlal_bank_splitter",
			retries=cp.getint("workflow", "retries", fallback=1),
		)
		median_psd_dag_layer = dag.add_layer(
			layer=median_psd_layer,
			parents=[reference_psd_dag_layer],
			category="gstlal_median_of_psds",
			retries=cp.getint("workflow", "retries", fallback=1),
		)
		svd_dag_layer = dag.add_layer(
			layer=svd_layer,
			parents=[median_psd_dag_layer, bank_split_dag_layer],
			category="gstlal_svd_bank",
			retries=cp.getint("workflow", "retries", fallback=1),
		)
	precompute_dag_layer = None
	if precompute_enabled and precompute_combinations:
		precompute_dag_layer = dag.add_layer(
			layer=precompute_layer,
			category="sph_skymap_precompute",
			retries=cp.getint("precompute", "retries", fallback=cp.getint("workflow", "retries", fallback=1)),
		)
	calc_dag_layer = dag.add_layer(
		layer=calc_layer,
		parents=[svd_dag_layer] if svd_dag_layer is not None else None,
		category="gstlal_inspiral_calc_snr",
		retries=cp.getint("workflow", "retries", fallback=1),
	)
	map_parents = [calc_dag_layer]
	if precompute_dag_layer is not None:
		map_parents.append(precompute_dag_layer)
	map_dag_layer = dag.add_layer(
		layer=map_layer,
		parents=map_parents,
		category="sph_skymap_from_calc_snr",
		retries=cp.getint("workflow", "retries", fallback=1),
	)
	if summary_layer is not None:
		dag.add_layer(
			layer=summary_layer,
			parents=[map_dag_layer],
			category="sph_skymap_injection_summary",
			retries=cp.getint("workflow", "retries", fallback=1),
		)
	dag.write()

	print("Wrote DAG:", os.path.join(dag_dir, dag.dag_filename))
	if precompute_enabled:
		print("Precompute nodes:", len(precompute_combinations), ", ".join(precompute_combinations))
	print("Submit with:")
	print("  cd", dag_dir)
	print("  condor_submit_dag", dag.dag_filename)


if __name__ == "__main__":
	main()
