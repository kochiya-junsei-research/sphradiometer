# Sphradiometer examples

These examples progress from an already computed complex-SNR series to a
population-scale GstLAL injection study. Generated products are written to a
user-selected work directory and are not stored in this repository.

1. `01_direct_sph_skymap`: run `sph_skymap_from_calc_snr.py` on small bundled
   complex-SNR XML inputs.
2. `02_gaussian_exact_template`: one injection in Gaussian noise. The SVD
   bank uses `gstlal_svd_bank --identity-transform`, so the injection and
   filtering template are the same bank row.
3. `03_o2_population`: controlled population injections added directly to
   public O2 strain, followed by complex-SNR reconstruction and localization;
   this is not a GstLAL search.
4. `04_existing_gstlal_run`: attach localization to a completed GstLAL run.

Frames, full banks, PSD collections, precomputed kernels, databases, and
generated maps are deliberately excluded. No example binds `/tmp`.

## Local installation and Condor

The examples default to a shared installation at `$HOME/local` and do not
require Apptainer. Before generating or submitting a DAG, use:

```bash
export PATH="$HOME/local/bin:$PATH"
export PYTHONPATH="$HOME/local/lib/python3/dist-packages${PYTHONPATH:+:$PYTHONPATH}"
export LD_LIBRARY_PATH="$HOME/local/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
```

For Condor, `$HOME/local` and the work directory must be mounted at the same
paths on every execute node. The submit files propagate those paths together
with `GST_PLUGIN_PATH`, `GI_TYPELIB_PATH`, and `LAL_DATA_PATH`, all derived
from the configured prefix. They contain no `MY.SingularityImage`, `SINGULARITY_BINDPATH`, or
`APPTAINER_BINDPATH` when `container_mode = none`.

DAG node names start with the executable name, for example
`gstlal_inspiral_inj_0000`, `gstlal_inspiral_calc_snr_0000`, and
`sph_skymap_from_calc_snr_0000`.

`normalize_dag_node_names.py` converts the standard GstLAL `executable:index`
notation to this zero-padded form without changing commands or dependencies.
