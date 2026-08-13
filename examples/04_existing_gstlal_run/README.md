# 04: localize candidates from an existing GstLAL run

```bash
cp ../../src/bin/skymap_workflow/example_injections.ini localize.ini
# Edit [gstlal] run_dir/database and set [condor] install_prefix.
sph_skymap_injection_pipe.py localize.ini
/usr/bin/python3 ../normalize_dag_node_names.py injection_skymaps.dag
condor_submit_dag injection_skymaps.dag
```

The generator discovers the coincidence, template ID, SVD bank/row, frames,
segments, PSD, and injection XML. It then creates
`gstlal_inspiral_calc_snr_*`, `sph_skymap_from_calc_snr_*`, and summary jobs.

For a `$HOME/local` installation use `container_mode = none`, leave
`container_image` and `container_bind_paths` blank, and set:

```ini
install_prefix = /home/USERNAME/local
python_site_packages = /home/USERNAME/local/lib/python3/dist-packages
```
