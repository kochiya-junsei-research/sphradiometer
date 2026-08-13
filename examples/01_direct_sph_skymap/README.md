# 01: direct harmonic sky map

This is the smallest runnable example. The input directory contains H1 and L1
complex matched-filter SNR time series for one recovered O2 injection. No
GstLAL search, frame, bank, or PSD is needed at runtime.

```bash
./run.sh
```

It writes the combined map, branch maps, coefficients, and PNG under
`outputs/`. The supplied series are bank 1, row 114, centered at GPS
1186645337.981779337. Their total tracked size is below 1 MB.
