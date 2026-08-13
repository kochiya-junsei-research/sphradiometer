# 03: full O2 population injection test

Use `gstlal_generate_inspiral_pipe_dag` for injections, frame cache/OSDF
access, time slides, segments, vetoes, template-bank splitting, PSDs, SVD
banks, and recovery:

```bash
./prepare.sh /path/to/work
# Edit /path/to/work/o2_population.ini, then:
./prepare.sh /path/to/work /path/to/work/o2_population.ini
```

This configuration is local/native: `container_bind_paths` is empty. Run the
generator from the installed GstLAL environment. The wrapper removes inherited
Apptainer/Singularity variables so an enclosing interactive container cannot
silently leak into the generated Condor submit files.

If the config has no usable `frame_cache_file`, the wrapper explains that the
user must either obtain authenticated datafind/OSDF access or pre-download the
frames and configure a local cache. Large inputs and products remain in the
work directory.

There are two supported layouts:

- The standard GstLAL generator followed by Example 04 is the portable route,
  but it requires a second DAG generation after recovery because bank/row
  selections do not exist yet.
- A strictly single submitted DAG must preallocate one localization node per
  injection. A runtime preparation node selects detections and resolves their
  bank/row; surplus localization nodes exit successfully. The completed
  reference uses this layout, and `REFERENCE_RUN.md` identifies its runnable
  generator and DAG.

Selection uses the loudest coincidence within one second with at least two
detector SNRs above 8, then resolves the common recovered template to its SVD
bank and row.

See `REFERENCE_RUN.md` for the completed development run.
