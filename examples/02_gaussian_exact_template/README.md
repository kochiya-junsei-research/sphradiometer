# 02: one exact-template injection in Gaussian noise

The intended chain is:

```text
template + injection -> gstlal_svd_bank --identity-transform
                     -> gstlal_inspiral (Gaussian noise recovery)
                     -> select coincidence and row
                     -> gstlal_inspiral_calc_snr --complex
                     -> sph_skymap_from_calc_snr.py
```

`--identity-transform` performs GstLAL's required time slicing without
replacing the original waveform by an SVD approximation.

```bash
./prepare.sh /path/to/work
```

The default installation prefix is `$HOME/local`; override it with
`SPHRADIOMETER_PREFIX=/shared/path`. The generated submit files use executable
paths resolved from that prefix or `PATH`, propagate its Python/library paths,
and contain no container directives. Generated noise frames, PSD, SVD banks,
SNR series, precalcs, and maps stay in the work directory.

The small `inputs/` XML files are generated from one real bank row and are
tracked so the example is reproducible. `make_exact_inputs.py` documents how
to regenerate them from another source bank/injection pair.
