# Sphradiometer examples

These examples progress from an already computed complex-SNR series to a
population-scale GstLAL injection study. Generated products are written to a
user-selected work directory and are not stored in this repository.

1. `01_direct_sph_skymap`: run `sph_skymap_from_calc_snr.py` on small bundled
   complex-SNR XML inputs.
2. `02_gaussian_exact_template`: one injection in Gaussian noise. The SVD
   bank uses `gstlal_svd_bank --identity-transform`, so the injection and
   filtering template are the same bank row.
3. `03_o2_population`: full O2 injection/recovery/localization study, using
   `gstlal_generate_inspiral_pipe_dag` for the standard GstLAL machinery.
4. `04_existing_gstlal_run`: attach localization to a completed GstLAL run.

Frames, full banks, PSD collections, precomputed kernels, databases, and
generated maps are deliberately excluded. No example binds `/tmp`.

DAG node names start with the executable name, for example
`gstlal_inspiral_inj_0000`, `gstlal_inspiral_calc_snr_0000`, and
`sph_skymap_from_calc_snr_0000`.

`normalize_dag_node_names.py` converts the standard GstLAL `executable:index`
notation to this zero-padded form without changing commands or dependencies.
