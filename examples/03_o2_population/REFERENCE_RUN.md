# Completed reference run

The development reference run is outside Git:

```text
/data/alvin.li/Projects/sphradiometer_development/test_1/o2_paper_935
```

It searched public O2 H1/L1/V1 strain with eight BNS SVD subbanks, injected
2500 candidates, selected 881 detections, reconstructed their complex SNR
series, and produced harmonic and BAYESTAR maps. Its generator is
`generate_project.py`; results are under `localization/outputs/summary/`.

Do not copy it into Git: it contains frames, banks, kernels, databases, and
thousands of generated products.

This is a single DAG: downloads, injection generation, PSD measurement,
`gstlal_inspiral_inj_*`, injection matching, runtime manifest preparation,
precomputation, preallocated `gstlal_inspiral_calc_snr_*` and
`sph_skymap_from_calc_snr_*` nodes, BAYESTAR, and population summaries share
one dependency graph. The generated DAG is `o2_paper_935.dag`.
