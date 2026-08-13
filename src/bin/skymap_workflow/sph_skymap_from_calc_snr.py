#!/usr/bin/env python3
"""Create an Eq. (25) harmonic sky map from GstLAL complex-SNR dumps."""

import argparse
import glob
import json
import os
import re
import subprocess
import time
from contextlib import contextmanager

import lal
import ligolw
import ligolw.utils
import numpy as np
from ligo.skymap import io as skymap_io
from sphradiometer.RapidLocalization import RapidLocalization, RapidLocalization_, rapidskyloc_io
from sphradiometer import healpix as sph_healpix
from sphradiometer import sphradiometer as sph


class StageTimer:
	def __init__(self, enabled=False):
		self.enabled = enabled
		self.records = []
		self.start = time.perf_counter()

	@contextmanager
	def stage(self, label):
		if not self.enabled:
			yield
			return
		t0 = time.perf_counter()
		try:
			yield
		finally:
			self.records.append((label, time.perf_counter() - t0))

	def report(self):
		if not self.enabled:
			return
		print("timing total %.6f s" % (time.perf_counter() - self.start))
		for label, elapsed in self.records:
			print("timing %-24s %.6f s" % (label, elapsed))


def filename_gps_start(path):
	match = re.search(r"-(\d+)-\d+\.xml(?:\.gz)?$", os.path.basename(path))
	if not match:
		raise ValueError(f"could not parse GPS start time from SNR filename: {path}")
	return float(match.group(1))


def read_calc_snr(calc_snr_dir, bank_number, row_number):
	files = {
		os.path.basename(path).split("-")[0]: path
		for path in glob.glob(os.path.join(calc_snr_dir, "*SNR*.xml.gz"))
	}
	if not files:
		raise FileNotFoundError(f"no *SNR*.xml.gz files found in {calc_snr_dir}")

	full = {}
	for ifo, path in sorted(files.items()):
		doc = ligolw.utils.load_filename(path)
		try:
			arrays = {array.Name: array.array for array in doc.getElementsByTagName(ligolw.Array.tagName)}
			snr_name = f"{ifo}_{bank_number}_{row_number}"
			if snr_name not in arrays:
				raise KeyError(f"{snr_name} not found in {path}")
			snr_arr = arrays[snr_name]
			times = np.asarray(snr_arr[0], dtype=float)
			if times.size and np.nanmax(np.abs(times)) < 1e6:
				times = times + filename_gps_start(path)
			full[ifo] = (
				times,
				np.asarray(snr_arr[1] + 1j * snr_arr[2], dtype=np.complex128),
			)
		finally:
			doc.unlink()
	return full


def build_common_window(full, precalc_len, center_time, pre_trigger, start_idx_override=None):
	ref_ifo = sorted(full)[0]
	if len(full[ref_ifo][0]) < 2:
		raise ValueError(f"SNR series for {ref_ifo} has fewer than two samples")
	dt = float(full[ref_ifo][0][1] - full[ref_ifo][0][0])
	padding_len = int(sph.precalculated_TimeSeries_length(0, dt))
	input_len = precalc_len - padding_len
	if input_len <= 0:
		raise ValueError(
			f"precalculation length {precalc_len} does not leave a positive "
			f"input window after {padding_len} delay-padding samples"
		)
	if int(sph.precalculated_TimeSeries_length(input_len, dt)) != precalc_len:
		raise ValueError(
			f"precalculation length {precalc_len} is inconsistent with "
			f"sample interval {dt}"
		)
	t0 = float(full[ref_ifo][0][0])
	start_idx = (
		int(round((center_time - pre_trigger - t0) / dt))
		if start_idx_override is None
		else start_idx_override
	)

	snr = {}
	for ifo, (times, values) in sorted(full.items()):
		if start_idx < 0 or start_idx + input_len > len(values):
			raise ValueError(
				f"common window [{start_idx}, {start_idx + input_len}) "
				f"outside {ifo} SNR array length {len(values)}"
			)
		if len(times) < 2 or not np.isclose(float(times[1] - times[0]), dt):
			raise ValueError(f"SNR sample spacing for {ifo} is inconsistent")
		data = np.asarray(values[start_idx:start_idx + input_len], dtype=np.complex128)
		series = lal.CreateCOMPLEX16TimeSeries(
			ifo,
			lal.LIGOTimeGPS(float(times[start_idx])),
			0.0,
			dt,
			lal.DimensionlessUnit,
			input_len,
		)
		series.data.data = data
		snr[ifo] = series
		peak_i = int(np.argmax(np.abs(data)))
		print(
			ifo,
			"peak_abs",
			float(abs(data[peak_i])),
			"peak_time",
			float(times[start_idx]) + peak_i * dt,
		)
	return snr, dt


def parse_ifo_values(value):
	if not value:
		return {}
	result = {}
	for item in value.split(","):
		ifo, number = item.split("=", 1)
		result[ifo.strip()] = float(number)
	return result


def snr_peaks(snr):
	peaks = {}
	for ifo, series in sorted(snr.items()):
		values = np.asarray(series.data.data)
		index = int(np.argmax(np.abs(values)))
		peaks[ifo] = {
			"snr": float(abs(values[index])),
			"time": float(series.epoch) + index * float(series.deltaT),
			"phase": float(np.angle(values[index])),
		}
	return peaks


def wrapped_phase(value):
	return float(np.angle(np.exp(1j * value)))


def validate_snr(
	snr,
	expected_snr,
	expected_time,
	expected_phase,
	max_snr_relative_error,
	max_time_error_samples,
	max_phase_error,
):
	peaks = snr_peaks(snr)
	instruments = sorted(snr)
	expected_sets = [
		set(values) for values in (expected_snr, expected_time, expected_phase) if values
	]
	expected_instruments = expected_sets[0] if expected_sets else set()
	if expected_sets and (
		any(values != expected_instruments for values in expected_sets)
		or not expected_instruments.issubset(instruments)
	):
		raise ValueError(
			f"expected trigger observables do not match SNR instruments {instruments}: "
			f"{expected_sets}"
		)

	checks = {}
	failures = []
	for ifo in instruments:
		check = dict(peaks[ifo])
		if ifo in expected_snr:
			check["expected_snr"] = expected_snr[ifo]
			check["snr_relative_error"] = (
				peaks[ifo]["snr"] / expected_snr[ifo] - 1.0
			)
			if abs(check["snr_relative_error"]) > max_snr_relative_error:
				failures.append(
					f"{ifo} SNR relative error {check['snr_relative_error']:+.6g} "
					f"exceeds {max_snr_relative_error:.6g}"
				)
		checks[ifo] = check

	# Coincidence observables exist only for detectors that contributed a
	# trigger.  The paper likelihood also uses operating subthreshold
	# detectors, so validate those observables on their common subset while
	# retaining every reconstructed SNR series in the localization.
	reference = sorted(expected_instruments)[0] if expected_instruments else instruments[0]
	dt = float(snr[reference].deltaT)
	for ifo in instruments:
		if ifo in expected_time:
			observed_delay = peaks[ifo]["time"] - peaks[reference]["time"]
			expected_delay = expected_time[ifo] - expected_time[reference]
			error_samples = (observed_delay - expected_delay) / dt
			checks[ifo].update({
				"expected_time": expected_time[ifo],
				"relative_time_error_samples": error_samples,
			})
			if abs(error_samples) > max_time_error_samples:
				failures.append(
					f"{ifo}-{reference} relative time error {error_samples:+.6g} samples "
					f"exceeds {max_time_error_samples:.6g}"
				)
		if ifo in expected_phase:
			observed_phase = wrapped_phase(
				peaks[ifo]["phase"] - peaks[reference]["phase"]
			)
			expected_phase_difference = wrapped_phase(
				expected_phase[ifo] - expected_phase[reference]
			)
			phase_error = wrapped_phase(
				observed_phase - expected_phase_difference
			)
			checks[ifo].update({
				"expected_phase": expected_phase[ifo],
				"relative_phase_error_rad": phase_error,
			})
			if abs(phase_error) > max_phase_error:
				failures.append(
					f"{ifo}-{reference} relative phase error {phase_error:+.6g} rad "
					f"exceeds {max_phase_error:.6g}"
				)

	report = {
		"status": "failed" if failures else "passed",
		"reference_instrument": reference,
		"sample_interval": dt,
		"thresholds": {
			"max_snr_relative_error": max_snr_relative_error,
			"max_time_error_samples": max_time_error_samples,
			"max_phase_error_rad": max_phase_error,
		},
		"instruments": checks,
		"failures": failures,
	}
	return report


def write_validation_report(report, path, strict=False):
	if path:
		os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
		with open(path, "w") as f:
			json.dump(report, f, indent=2, sort_keys=True)
		print("wrote", path)
	for ifo, values in sorted(report["instruments"].items()):
		print(
			ifo,
			"validation_snr_relative_error",
			values.get("snr_relative_error"),
			"relative_time_error_samples",
			values.get("relative_time_error_samples"),
			"relative_phase_error_rad",
			values.get("relative_phase_error_rad"),
		)
	if strict and report["failures"]:
		raise ValueError("SNR validation failed: " + "; ".join(report["failures"]))


def coeff_series_to_prob(series):
	_, _, log_prob = sph_healpix.healpy_alm_to_map(
		*sph_healpix.sh_series_to_healpy_alm(series.get())
	)
	prob = np.exp(log_prob - log_prob.max())
	prob /= np.sum(prob)
	return prob


def write_prob_fits(prob, path):
	os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
	skymap_io.write_sky_map(path, prob)
	print("wrote", path, "npix", len(prob), "sum", float(np.sum(prob)))


def write_skymap_png(fits_path, png_path, ra_deg=None, dec_deg=None, contour=None):
	cmd = [
		"ligo-skymap-plot",
		fits_path,
		"-o",
		png_path,
		"--annotate",
		"--contour",
	] + [str(value) for value in (contour or ["50", "90"])]
	if ra_deg is not None and dec_deg is not None:
		cmd += ["--radec", str(ra_deg), str(dec_deg)]
	subprocess.check_call(cmd)
	print("wrote", png_path)


def default_coeff_paths(output_fits):
	root, _ = os.path.splitext(output_fits)
	if root.endswith(".fits"):
		root = root[:-5]
	return root + "_coeffp.fits", root + "_coeffn.fits"


def main():
	parser = argparse.ArgumentParser(
		description="Evaluate the regulated cross-only harmonic posterior of Phys. Rev. D 103, 043011, Eq. (25)."
	)
	parser.add_argument("--calc-snr-dir", required=True)
	parser.add_argument("--output-fits", required=True)
	parser.add_argument("--output-fits-p")
	parser.add_argument("--output-fits-n")
	parser.add_argument("--output-coeff-p")
	parser.add_argument("--output-coeff-n")
	parser.add_argument("--no-output-coefficients", action="store_true")
	parser.add_argument("--output-png")
	parser.add_argument("--output-png-p")
	parser.add_argument("--output-png-n")
	parser.add_argument("--precalc-dir")
	parser.add_argument("--instruments", help="comma-separated detector list; at least two are required")
	parser.add_argument("--bank-number", required=True)
	parser.add_argument("--row-number", required=True)
	parser.add_argument("--coinc-event-id", type=int)
	parser.add_argument("--center-time", type=float, required=True)
	parser.add_argument("--pre-trigger", type=float, default=0.12)
	parser.add_argument("--start-idx", type=int)
	parser.add_argument("--precalc-len", type=int, default=438)
	parser.add_argument("--expected-snr")
	parser.add_argument("--expected-time")
	parser.add_argument("--expected-phase")
	parser.add_argument("--max-snr-relative-error", type=float, default=0.1)
	parser.add_argument("--max-time-error-samples", type=float, default=1.0)
	parser.add_argument("--max-phase-error", type=float, default=0.2)
	parser.add_argument("--validation-report")
	parser.add_argument(
		"--strict-validation",
		action="store_true",
		help="fail instead of only reporting when recovered-trigger diagnostics disagree",
	)
	parser.add_argument("--ra-deg", type=float)
	parser.add_argument("--dec-deg", type=float)
	parser.add_argument("--contour", nargs="+", default=["50", "90"])
	parser.add_argument("--timing", action="store_true")
	args = parser.parse_args()

	timer = StageTimer(args.timing)
	with timer.stage("read_calc_snr"):
		full = read_calc_snr(
			args.calc_snr_dir,
			args.bank_number,
			args.row_number,
		)

	if args.instruments:
		selected = sorted(ifo.strip() for ifo in args.instruments.split(",") if ifo.strip())
		missing = sorted(set(selected) - set(full))
		if missing:
			raise ValueError(f"requested instruments not present in SNR dump: {', '.join(missing)}")
		full = {ifo: full[ifo] for ifo in selected}
	if len(full) < 2:
		raise ValueError("the paper cross-correlation statistic requires at least two detectors")

	with timer.stage("build_common_window"):
		snr, dt = build_common_window(
			full,
			args.precalc_len,
			args.center_time,
			args.pre_trigger,
			args.start_idx,
		)
	instruments = sorted(snr)
	with timer.stage("validate_snr"):
		report = validate_snr(
			snr,
			parse_ifo_values(args.expected_snr),
			parse_ifo_values(args.expected_time),
			parse_ifo_values(args.expected_phase),
			args.max_snr_relative_error,
			args.max_time_error_samples,
			args.max_phase_error,
		)
		write_validation_report(report, args.validation_report, args.strict_validation)

	with timer.stage("load_or_build_precalc"):
		if args.precalc_dir:
			loc = RapidLocalization.read(args.precalc_dir, instruments=instruments)
		else:
			loc = RapidLocalization_(
				instruments,
				args.precalc_len,
				dt,
			)

	with timer.stage("harmonic_sphcoeff"):
		skyp, skyn = loc.sphcoeff(snr)
	sky = rapidskyloc_io(skyp, skyn, coinc_event_id=args.coinc_event_id)

	if not args.no_output_coefficients:
		default_p, default_n = default_coeff_paths(args.output_fits)
		args.output_coeff_p = args.output_coeff_p or default_p
		args.output_coeff_n = args.output_coeff_n or default_n
	for series, path in ((skyp, args.output_coeff_p), (skyn, args.output_coeff_n)):
		if path:
			os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
			if sph.sh_series_write_healpix_alm(series.get(), path):
				raise RuntimeError(f"failed to write {path}")
			print("wrote", path)

	os.makedirs(os.path.dirname(os.path.abspath(args.output_fits)), exist_ok=True)
	with open(args.output_fits, "wb") as f:
		f.write(sky.to_fits_buffer(fmt="bayestar"))
	print("wrote", args.output_fits, "npix", len(sky.prob), "sum", float(np.sum(sky.prob)))

	for series, fits_path, png_path in (
		(skyp, args.output_fits_p, args.output_png_p),
		(skyn, args.output_fits_n, args.output_png_n),
	):
		if fits_path or png_path:
			fits_path = fits_path or os.path.splitext(png_path)[0] + ".fits"
			write_prob_fits(coeff_series_to_prob(series), fits_path)
			if png_path:
				write_skymap_png(fits_path, png_path, args.ra_deg, args.dec_deg, args.contour)
	if args.output_png:
		write_skymap_png(args.output_fits, args.output_png, args.ra_deg, args.dec_deg, args.contour)
	timer.report()


if __name__ == "__main__":
	main()
