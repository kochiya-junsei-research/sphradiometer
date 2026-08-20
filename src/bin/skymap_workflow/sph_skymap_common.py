#!/usr/bin/env python3
"""Shared HTCondor helpers for the harmonic skymap workflows."""

import contextlib
import os


def _without_container_paths(value):
	return ":".join(
		item for item in str(value or "").split(":")
		if item and ".singularity.d" not in item and ".apptainer.d" not in item
	)

def _quote_condor_env(value):
	return str(value).replace('"', '\\"')


def _and_requirements(*requirements):
	requirements = [item.strip() for item in requirements if item and item.strip()]
	return " && ".join(f"({item})" for item in requirements)


def _container_settings(condor_opts):
	mode = condor_opts.pop("container_mode", "auto").strip().lower()
	image = condor_opts.pop("container_image", "").strip()
	if mode in ("", "false", "off", "no"):
		mode = "none"
	if mode == "auto":
		mode = "native" if image else "none"
	if mode not in ("none", "native"):
		raise ValueError("[condor] container_mode must be one of: auto, none, native")
	if mode != "none" and not image:
		raise ValueError("[condor] container_image is required when container_mode is not none")
	return mode, image


def condor_options_from_config(cp, dag_dir, default_request_cpus="1", default_request_memory="4GB", default_request_disk="4GB"):
	"""Return htcondor_helper options using the ligo.skymap container config style."""

	condor_opts = dict(cp.items("condor")) if cp.has_section("condor") else {}
	container_mode, container_image = _container_settings(condor_opts)
	container_bind_paths = condor_opts.pop("container_bind_paths", "").strip()
	extra_environment = condor_opts.pop("extra_environment", "").strip()
	install_prefix = os.path.abspath(os.path.expanduser(condor_opts.pop("install_prefix", "").strip())) if condor_opts.get("install_prefix", "").strip() else ""
	python_site_packages = condor_opts.pop("python_site_packages", "").strip()
	if install_prefix and not python_site_packages:
		python_site_packages = os.path.join(install_prefix, "lib", "python3", "dist-packages")
	elif python_site_packages:
		python_site_packages = os.path.abspath(os.path.expanduser(python_site_packages))
	os.makedirs(os.path.join(dag_dir, "matplotlib"), exist_ok=True)

	env = [
		"GST_REGISTRY_UPDATE=no",
		"HDF5_USE_FILE_LOCKING=FALSE",
		"MPLBACKEND=Agg",
		f"MPLCONFIGDIR={os.path.join(dag_dir, 'matplotlib')}",
	]
	if install_prefix:
		env.extend((
			f"PATH={os.path.join(install_prefix, 'bin')}:/usr/local/bin:/usr/bin:/bin",
			f"LD_LIBRARY_PATH={os.path.join(install_prefix, 'lib')}",
			f"GST_PLUGIN_PATH={os.path.join(install_prefix, 'lib', 'gstreamer-1.0')}",
			f"GI_TYPELIB_PATH={os.path.join(install_prefix, 'lib', 'girepository-1.0')}",
			f"LAL_DATA_PATH={os.path.join(install_prefix, 'share', 'lalsimulation')}",
		))
	if python_site_packages:
		env.append(f"PYTHONPATH={python_site_packages}")
	if container_mode != "none" and container_bind_paths:
		env.append(f"SINGULARITY_BINDPATH={container_bind_paths}")
		env.append(f"APPTAINER_BINDPATH={container_bind_paths}")
	if extra_environment:
		env.append(extra_environment)

	condor_opts.setdefault("universe", "vanilla")
	condor_opts.setdefault("request_cpus", default_request_cpus)
	condor_opts.setdefault("request_memory", default_request_memory)
	condor_opts.setdefault("request_disk", default_request_disk)
	condor_opts.setdefault("transfer_executable", "False")
	condor_opts.setdefault("initialdir", dag_dir)
	condor_opts["environment"] = '"' + " ".join(_quote_condor_env(item) for item in env) + '"'

	if container_mode == "native":
		condor_opts["MY.SingularityImage"] = f'"{container_image}"'
		cluster_requirement = (
			'regexp("^hpc", Machine)'
			if condor_opts.get("cluster", "").strip().lower() == "resceubbc"
			else ""
		)
		condor_opts["requirements"] = _and_requirements(
			condor_opts.get("requirements", ""),
			"HasSingularity =?= true",
			"HasSIF =?= true",
			cluster_requirement,
		)

	return condor_opts


@contextlib.contextmanager
def without_inherited_container():
	"""Prevent local generator container state from leaking into Condor submit files."""

	names = (
		"SINGULARITY_CONTAINER",
		"APPTAINER_CONTAINER",
		"SINGULARITY_BINDPATH",
		"APPTAINER_BINDPATH",
	)
	saved = {name: os.environ.pop(name, None) for name in names}
	try:
		yield
	finally:
		for name, value in saved.items():
			if value is not None:
				os.environ[name] = value
