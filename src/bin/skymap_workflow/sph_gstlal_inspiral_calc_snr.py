#!/usr/bin/env python3
"""Run calc_snr with compatibility for broken python-ligolw formatters."""

import runpy
import sys
from pathlib import Path

from ligolw import types


def main():
	if len(sys.argv) < 2:
		raise SystemExit(f"usage: {sys.argv[0]} GSTLAL_INSPIRAL_CALC_SNR [ARG ...]")
	target = Path(sys.argv[1]).resolve()
	if not target.is_file():
		raise FileNotFoundError(f"gstlal_inspiral_calc_snr does not exist: {target}")
	# python-ligolw 2.3.0 accidentally uses printf-style percent signs inside
	# str.format() fields.  Leave fixed versions untouched, and patch only the
	# affected installations until upstream merge request !56 is released.
	try:
		types.FormatFunc["complex_16"](0j)
	except ValueError:
		types.FormatFunc.update({
			"complex_8": "{0.real:.8g}+i{0.imag:.8g}".format,
			"complex_16": "{0.real:.16g}+i{0.imag:.16g}".format,
		})
	sys.argv = [str(target), *sys.argv[2:]]
	runpy.run_path(str(target), run_name="__main__")


if __name__ == "__main__":
	main()
