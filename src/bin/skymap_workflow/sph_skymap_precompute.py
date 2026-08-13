#!/usr/bin/env python3
"""Precompute the detector geometry kernel used by paper Eq. (25)."""

import argparse
import json
import os
import shutil

from sphradiometer.RapidLocalization import RapidLocalization, RapidLocalization_


def parse_instruments(value):
	return sorted(ifo.strip() for ifo in value.split(",") if ifo.strip())


def split_combination(value):
	if len(value) % 2:
		raise ValueError(f"invalid detector combination: {value}")
	return parse_instruments(",".join(value[i:i + 2] for i in range(0, len(value), 2)))


def main():
	parser = argparse.ArgumentParser(
		description="Precompute the flat-noise P T_I* T_J harmonic kernel of Eq. (25)."
	)
	parser.add_argument("--output-dir", required=True)
	parser.add_argument("--instruments", required=True, help="comma-separated, e.g. H1,L1,V1")
	parser.add_argument("--combination", help="one detector combination, e.g. H1L1V1")
	parser.add_argument("--precalc-len", type=int, default=438)
	parser.add_argument("--delta-t", type=float, default=1.0 / 2048.0)
	parser.add_argument("--force", action="store_true")
	parser.add_argument(
		"--reuse-existing",
		action="store_true",
		help="return successfully when an existing kernel has matching metadata",
	)
	args = parser.parse_args()

	instruments = parse_instruments(args.instruments)
	combo_instruments = split_combination(args.combination) if args.combination else instruments
	if len(combo_instruments) < 2:
		raise ValueError("the paper cross-correlation statistic requires at least two detectors")
	if set(combo_instruments) - set(instruments):
		raise ValueError(f"combination {args.combination} is not a subset of {instruments}")

	combo = "".join(combo_instruments) if args.combination else None
	combo_dir = os.path.join(args.output_dir, combo) if combo else args.output_dir
	metadata_dir = args.output_dir.rstrip(os.sep) + ".metadata"
	metadata_path = os.path.join(metadata_dir, (combo or "all") + ".json")
	metadata = {
		"method": "PhysRevD.103.043011.Eq25",
		"instruments": combo_instruments,
		"precalc_len": args.precalc_len,
		"delta_t": args.delta_t,
		"projection_l_max": 8,
		"projection": "flat",
		"frame": "earth_fixed",
	}
	ready_token = os.path.join(args.output_dir, f".dag_ready_{combo}.token") if combo else None
	os.makedirs(args.output_dir, exist_ok=True)
	if os.path.exists(combo_dir):
		if args.reuse_existing:
			try:
				with open(metadata_path) as f:
					existing_metadata = json.load(f)
			except (FileNotFoundError, json.JSONDecodeError):
				existing_metadata = None
			if (
				existing_metadata == metadata
				and os.path.isfile(os.path.join(combo_dir, "time_series_length.dat"))
			):
				if ready_token:
					with open(ready_token, "a"):
						pass
				print("reusing", combo_dir)
				return
		if not args.force:
			raise FileExistsError(
				f"{combo_dir} exists but is not a compatible completed kernel; "
				"use --force to replace"
			)
		shutil.rmtree(combo_dir)

	if combo:
		loc = RapidLocalization_(
			combo_instruments,
			args.precalc_len,
			args.delta_t,
		)
		loc.write(combo_dir)
	else:
		loc = RapidLocalization(
			instruments,
			args.precalc_len,
			args.delta_t,
		)
		loc.write(args.output_dir)

	os.makedirs(metadata_dir, exist_ok=True)
	with open(metadata_path, "w") as f:
		json.dump(metadata, f, indent=2, sort_keys=True)
	if ready_token:
		with open(ready_token, "a"):
			pass
	print("wrote", combo_dir)


if __name__ == "__main__":
	main()
