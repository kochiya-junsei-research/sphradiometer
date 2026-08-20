# Reference study

The large development study that motivated this example is deliberately not
stored in Git.  Its frames, measured PSDs, SVD products, complex-SNR series,
kernels, sky maps, and population plots are generated products.

Example 03 preserves the scientifically relevant construction: a controlled
population of known-template BNS signals is injected into public O2 detector
strain, complex SNR is reconstructed directly with
`gstlal_inspiral_calc_snr --injections`, and the harmonic localizer is assessed
over the population.  It does not search the data or select events from a
GstLAL trigger database.

Run `generate.sh` to acquire the public inputs and recreate the study in the
ignored `work/` directory.
