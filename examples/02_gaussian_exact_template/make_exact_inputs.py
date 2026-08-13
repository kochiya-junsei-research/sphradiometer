#!/usr/bin/env python3
"""Create detector-specific one-row banks and a matching one-row injection."""

import argparse
import math
from pathlib import Path

import ligolw.lsctables
import ligolw.utils


def load_table(path, table_type):
    doc = ligolw.utils.load_filename(str(path))
    return doc, table_type.get_table(doc)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-bank", required=True)
    parser.add_argument("--source-injection", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--template-id", type=int)
    args = parser.parse_args()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    inj_doc, injections = load_table(args.source_injection, ligolw.lsctables.SimInspiralTable)
    if len(injections) != 1:
        raise ValueError("source injection file must contain exactly one injection")
    inj = injections[0]

    bank_doc, rows = load_table(args.source_bank, ligolw.lsctables.SnglInspiralTable)
    if args.template_id is None:
        chosen = min(rows, key=lambda row: abs(row.mass1 - inj.mass1) + abs(row.mass2 - inj.mass2))
    else:
        matches = [row for row in rows if int(row.template_id) == args.template_id]
        if len(matches) != 1:
            raise ValueError(f"template ID {args.template_id} occurs {len(matches)} times")
        chosen = matches[0]
    chosen_id = int(chosen.template_id)
    bank_doc.unlink()

    for ifo in ("H1", "L1", "V1"):
        doc, table = load_table(args.source_bank, ligolw.lsctables.SnglInspiralTable)
        selected = [row for row in table if int(row.template_id) == chosen_id]
        if len(selected) != 1:
            raise ValueError(f"template ID {chosen_id} is not unique")
        keep = selected[0]
        for row in list(table):
            if row is not keep:
                table.remove(row)
        keep.ifo = ifo
        ligolw.utils.write_filename(doc, str(out / f"{ifo}-one-template-bank.xml.gz"))
        doc.unlink()

    bank_doc, rows = load_table(args.source_bank, ligolw.lsctables.SnglInspiralTable)
    chosen = next(row for row in rows if int(row.template_id) == chosen_id)
    inj.mass1, inj.mass2 = chosen.mass1, chosen.mass2
    inj.spin1x = inj.spin1y = inj.spin2x = inj.spin2y = 0.0
    inj.spin1z, inj.spin2z = chosen.spin1z, chosen.spin2z
    total = inj.mass1 + inj.mass2
    inj.eta = inj.mass1 * inj.mass2 / total**2
    inj.mchirp = total * inj.eta ** (3.0 / 5.0)
    ligolw.utils.write_filename(inj_doc, str(out / "one-injection.xml"))
    inj_doc.unlink()
    bank_doc.unlink()
    print(f"template_id={chosen_id} mass1={inj.mass1:.9g} mass2={inj.mass2:.9g}")


if __name__ == "__main__":
    main()
