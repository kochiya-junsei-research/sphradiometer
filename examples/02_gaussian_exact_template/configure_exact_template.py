#!/usr/bin/env python3
"""Generate a transparent one-injection exact-template HTCondor DAG."""

import configparser
import math
import os
import shlex
import shutil
import sys
from pathlib import Path

import ligolw.lsctables
import ligolw.utils


def quote(value):
    return shlex.quote(str(value))


def without_container_paths(value):
    return ":".join(
        item for item in str(value or "").split(":")
        if item and ".singularity.d" not in item and ".apptainer.d" not in item
    )


def write_submit(path, executable, arguments, environment, cpus=1, memory="4GB", disk="4GB"):
    path.write_text(f"""universe = vanilla
notification = never
accounting_group = $(accounting_group)
accounting_group_user = $(accounting_group_user)
executable = {executable}
arguments = {arguments}
initialdir = $(work)
output = logs/$(macronodename).$(Cluster).$(Process).out
error = logs/$(macronodename).$(Cluster).$(Process).err
log = logs/workflow.$(Cluster).log
request_cpus = {cpus}
request_memory = {memory}
request_disk = {disk}
transfer_executable = False
environment = "{environment}"
queue
""", encoding="utf-8")


def one_row(path, table_type):
    doc = ligolw.utils.load_filename(str(path))
    try:
        rows = list(table_type.get_table(doc))
        if len(rows) != 1:
            raise ValueError(f"{path} contains {len(rows)} rows; exactly one is required")
        return rows[0]
    finally:
        doc.unlink()


def main():
    if len(sys.argv) != 2:
        raise SystemExit(f"usage: {sys.argv[0]} CONFIG.ini")
    config_path = Path(sys.argv[1]).resolve()
    cp = configparser.ConfigParser()
    cp.read(config_path)
    work = config_path.parent
    work.mkdir(parents=True, exist_ok=True)
    for name in ("logs", "frames", "svd", "calc_snr", "calc_snr/tmp", "precalc", "outputs", "matplotlib"):
        (work / name).mkdir(exist_ok=True)

    configured_prefix = cp["workflow"].get("install_prefix", "").strip()
    if not configured_prefix:
        raise ValueError("[workflow] install_prefix is required for local execution")
    prefix = Path(configured_prefix).expanduser().resolve()
    python_site = Path(cp["workflow"].get(
        "python_site_packages", str(prefix / "lib/python3/dist-packages")
    )).expanduser().resolve()
    configured_psd = cp["inputs"].get("reference_psd", "").strip()
    psd = Path(configured_psd) if configured_psd else work / "reference_psd.xml.gz"
    injection = Path(cp["inputs"]["injection_xml"])
    instruments = [x.strip() for x in cp["analysis"].get("instruments", "H1,L1,V1").split(",")]
    banks = {}
    common_bank = cp["inputs"].get("template_bank", "").strip()
    for ifo in instruments:
        banks[ifo] = Path(cp["inputs"].get(f"template_bank_{ifo}", common_bank))
    required = [injection, *banks.values()]
    if configured_psd:
        required.append(psd)
    else:
        required += [Path(cp["inputs"]["aligo_asd"]), Path(cp["inputs"]["virgo_asd"])]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise SystemExit("missing configured input(s):\n  " + "\n  ".join(missing))

    sim = one_row(injection, ligolw.lsctables.SimInspiralTable)
    intrinsic = (sim.mass1, sim.mass2, sim.spin1z, sim.spin2z)
    for ifo, path in banks.items():
        template = one_row(path, ligolw.lsctables.SnglInspiralTable)
        values = (template.mass1, template.mass2, template.spin1z, template.spin2z)
        if not all(math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-7) for a, b in zip(intrinsic, values)):
            raise ValueError(f"{ifo} bank intrinsic parameters do not match the injection")
        if template.ifo and template.ifo != ifo:
            raise ValueError(f"{path} has ifo={template.ifo}, expected {ifo}")

    start = int(cp["analysis"]["gps_start"])
    end = int(cp["analysis"]["gps_end"])
    center = float(cp["analysis"]["injection_time"])
    rate = int(cp["analysis"].get("sample_rate", "4096"))
    acct = cp["workflow"]["accounting_group"]
    user = cp["workflow"]["accounting_group_user"]
    common_vars = (
        f'work="{work}" accounting_group="{acct}" accounting_group_user="{user}"'
    )
    path = f"{prefix / 'bin'}:{os.environ.get('PATH', '/usr/bin:/bin')}"
    environment = " ".join((
        "GSTLAL_FIR_WHITEN=1",
        "GST_REGISTRY_UPDATE=no",
        "MPLBACKEND=Agg",
        f"MPLCONFIGDIR={work / 'matplotlib'}",
        f"PATH={path}",
        f"LD_LIBRARY_PATH={prefix / 'lib'}:{without_container_paths(os.environ.get('LD_LIBRARY_PATH', ''))}",
        f"PYTHONPATH={python_site}",
    ))

    def program(name):
        candidate = prefix / "bin" / name
        resolved = candidate if candidate.is_file() else shutil.which(name, path=path)
        if not resolved:
            raise FileNotFoundError(f"cannot find executable {name} in {prefix / 'bin'} or PATH")
        return str(resolved)

    dag = []
    psd_parent = None
    if not configured_psd:
        psd_nodes = []
        psd_files = []
        for ifo in instruments:
            node = f"gstlal_psd_xml_from_asd_txt_{ifo}_0000"
            psd_nodes.append(node)
            output = work / f"{ifo}-reference-psd.xml.gz"
            psd_files.append(output)
            asd = cp["inputs"]["virgo_asd" if ifo.startswith("V") else "aligo_asd"]
            args = f"--instrument {ifo} --output {quote(output)} --df 0.25 --type ASD {quote(asd)}"
            write_submit(work / f"{node}.sub", program("gstlal_psd_xml_from_asd_txt"), args, environment, 1, "1GB", "1GB")
            dag += [f"JOB {node} {node}.sub", f"VARS {node} {common_vars} macronodename=\"{node}\""]
        psd_parent = "ligolw_add_reference_psd_0000"
        args = " ".join(quote(path) for path in psd_files) + f" --output {quote(psd)}"
        write_submit(work / f"{psd_parent}.sub", program("ligolw_add"), args, environment, 1, "1GB", "1GB")
        dag += [f"JOB {psd_parent} {psd_parent}.sub",
                f"VARS {psd_parent} {common_vars} macronodename=\"{psd_parent}\"",
                f"PARENT {' '.join(psd_nodes)} CHILD {psd_parent}"]
    fake_nodes = []
    svd_nodes = []
    for ifo in instruments:
        (work / "frames" / ifo).mkdir(exist_ok=True)
        fake = f"gstlal_fake_frames_{ifo}_0000"
        svd = f"gstlal_svd_bank_{ifo}_0000"
        fake_nodes.append(fake)
        svd_nodes.append(svd)
        fake_args = (
            f"--data-source white --color-psd {quote(psd)} --sample-rate {rate} "
            f"--channel-name {ifo}=GAUSSIAN_STRAIN --output-channel-name GAUSSIAN_STRAIN "
            f"--frame-type {ifo}_GAUSSIAN --gps-start-time {start} --gps-end-time {end} "
            f"--injections {quote(injection)} --output-path {quote(work / 'frames' / ifo)} "
            "--frame-duration 16 --frames-per-file 64 --verbose"
        )
        svd_args = (
            f"--identity-transform --flow 15 --sample-rate {rate} --clipleft 0 --clipright 0 "
            "--samples-min 2048 --samples-max-256 2048 --samples-max-64 2048 "
            f"--samples-max 4096 --autocorrelation-length 701 --bank-id 0_0 "
            f"--ortho-gate-fap 0.5 --reference-psd {quote(psd)} "
            f"--template-bank {quote(banks[ifo])} "
            f"--write-svd-bank {quote(work / 'svd' / (ifo + '-0000_SVD.xml.gz'))}"
        )
        write_submit(work / f"{fake}.sub", program("gstlal_fake_frames"), fake_args, environment, 1, "4GB")
        write_submit(work / f"{svd}.sub", program("gstlal_svd_bank"), svd_args, environment, 1, "4GB")
        dag += [f"JOB {fake} {fake}.sub", f"VARS {fake} {common_vars} macronodename=\"{fake}\""]
        dag += [f"JOB {svd} {svd}.sub", f"VARS {svd} {common_vars} macronodename=\"{svd}\""]

    if psd_parent:
        dag += [f"PARENT {psd_parent} CHILD {' '.join(fake_nodes + svd_nodes)}"]

    cache = "lal_path2cache_0000"
    cache_cmd = f"-c \"find {quote(work / 'frames')} -name '*.gwf' -print | {quote(program('lal_path2cache'))} > {quote(work / 'frame.cache')}\""
    write_submit(work / f"{cache}.sub", program("bash"), cache_cmd, environment, 1, "1GB", "1GB")
    dag += [f"JOB {cache} {cache}.sub", f"VARS {cache} {common_vars} macronodename=\"{cache}\"",
            f"PARENT {' '.join(fake_nodes)} CHILD {cache}"]

    svd_opt = ",".join(f"{ifo}:{work / 'svd' / (ifo + '-0000_SVD.xml.gz')}" for ifo in instruments)
    channels = " ".join(f"--channel-name {ifo}=GAUSSIAN_STRAIN" for ifo in instruments)
    search = "gstlal_inspiral_inj_0000"
    search_args = (
        f"--data-source frames --gps-start-time {start} --gps-end-time {end} {channels} "
        f"--frame-cache {quote(work / 'frame.cache')} --reference-psd {quote(psd)} "
        f"--psd-fft-length 32 --svd-bank {quote(svd_opt)} --output {quote(work / 'recovery.xml.gz')} "
        f"--injections {quote(injection)} --coincidence-threshold 0.005 --singles-threshold inf "
        "--min-instruments 1 --control-peak-time 0 --ht-gate-threshold inf --fir-stride 1"
    )
    write_submit(work / f"{search}.sub", program("gstlal_inspiral"), search_args, environment, 4, "8GB", "8GB")
    dag += [f"JOB {search} {search}.sub", f"VARS {search} {common_vars} macronodename=\"{search}\"",
            f"PARENT {cache} {' '.join(svd_nodes)} CHILD {search}"]

    calc = "gstlal_inspiral_calc_snr_0000"
    calc_args = (
        f"--verbose --data-source frames --gps-start-time {start} --gps-end-time {end} "
        f"--start {center - 2:.9f} --end {center + 2:.9f} {channels} "
        f"--frame-cache {quote(work / 'frame.cache')} --reference-psd {quote(psd)} "
        f"--psd-fft-length 32 --svd-bank {quote(svd_opt)} --bank-number 0 --row-number 0 "
        f"--row-counts 1 --outdir {quote(work / 'calc_snr')} --tmp-space {quote(work / 'calc_snr' / 'tmp')} "
        f"--complex --fir-stride 1 --injections {quote(injection)}"
    )
    write_submit(work / f"{calc}.sub", program("gstlal_inspiral_calc_snr"), calc_args, environment, 2, "16GB", "8GB")
    dag += [f"JOB {calc} {calc}.sub", f"VARS {calc} {common_vars} macronodename=\"{calc}\"",
            f"PARENT {search} CHILD {calc}"]

    pre = "sph_skymap_precompute_0000"
    combo = "".join(instruments)
    pre_args = (f"--output-dir {quote(work / 'precalc')} --instruments {','.join(instruments)} "
                f"--combination {combo} --precalc-len {cp['skymap'].get('precalc_len', '438')} "
                "--delta-t 0.00048828125 --reuse-existing")
    write_submit(work / f"{pre}.sub", program("sph_skymap_precompute.py"), pre_args, environment, 2, "6GB", "4GB")
    dag += [f"JOB {pre} {pre}.sub", f"VARS {pre} {common_vars} macronodename=\"{pre}\""]

    sky = "sph_skymap_from_calc_snr_0000"
    sky_args = (
        f"--calc-snr-dir {quote(work / 'calc_snr')} --instruments {','.join(instruments)} "
        f"--bank-number 0 --row-number 0 --center-time {center:.9f} "
        f"--pre-trigger {cp['skymap'].get('pre_trigger', '0.12')} "
        f"--precalc-len {cp['skymap'].get('precalc_len', '438')} --precalc-dir {quote(work / 'precalc')} "
        f"--output-fits {quote(work / 'outputs' / 'skymap.fits')} "
        f"--output-png {quote(work / 'outputs' / 'skymap.png')} "
        f"--ra-deg {cp['skymap']['ra_deg']} --dec-deg {cp['skymap']['dec_deg']} --contour 50 90 --timing"
    )
    write_submit(work / f"{sky}.sub", program("sph_skymap_from_calc_snr.py"), sky_args, environment, 2, "8GB", "4GB")
    dag += [f"JOB {sky} {sky}.sub", f"VARS {sky} {common_vars} macronodename=\"{sky}\"",
            f"PARENT {calc} {pre} CHILD {sky}"]
    (work / "exact_template.dag").write_text("\n".join(dag) + "\n", encoding="utf-8")
    print(f"Wrote {work / 'exact_template.dag'}")


if __name__ == "__main__":
    main()
