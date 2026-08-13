# Paper harmonic skymap workflow

This directory implements the regulated, cross-correlation-only harmonic
localizer in Eq. (25) of:

T. Tsutsui, K. Cannon, and L. Tsukada, *Phys. Rev. D* **103**, 043011
(2021), <https://doi.org/10.1103/PhysRevD.103.043011>.

There is intentionally one localization model:

- complex matched-filter SNR time series are used without whitening;
- the projection matrix uses unweighted detector antenna responses (`P`,
  not `P-hat`);
- only detector cross terms are retained;
- the regulator and factor of eight are fixed by Eq. (25);
- the detected-CBC prior contains only `beta = +1` and `beta = -1`, with
  equal prior weights;
- `psi = 0`, as permitted for those two circular-polarization branches;
- the sky prior is the paper's coordinate density
  `p(delta, alpha) = cos(delta) / (4 pi)`;
- the precomputed kernel is Earth-fixed and is rotated once by GMST into
  celestial coordinates at runtime.

There are no runtime alternatives for PSD-weighted projection, SNR
whitening, autocorrelation-template phase correction, auto terms,
time-window priors, empirical multipole scaling, or alternate sky-frame
rotations.

## Combined precompute and event DAG

For a shared local installation with no Apptainer, configure:

```ini
[condor]
container_mode = none
container_image =
container_bind_paths =
install_prefix = /home/USERNAME/local
python_site_packages = /home/USERNAME/local/lib/python3/dist-packages
```

The prefix and work directory must be visible at the same paths on every
Condor execute node. The generator propagates `PATH`, `PYTHONPATH`, and
`LD_LIBRARY_PATH`; it emits no container attributes or bind variables.

Copy either `example_injections.ini` or
`example_noise_candidates.ini`.  Add a `[precompute]` section and run:

```bash
sph_skymap_injection_pipe.py injections.ini
cd /path/to/the/config/directory
condor_submit_dag injection_skymaps.dag
```

The precompute and `gstlal_inspiral_calc_snr` nodes run in parallel. Each
`sph_skymap_from_calc_snr.py` node waits for both stages, validates the
reconstructed SNR peaks against the recovered GstLAL trigger, and evaluates
Eq. (25) only after validation passes. One final summary node waits for all
maps. GstLAL still uses its reference PSD when constructing the matched-filter
SNR series; the localizer does not reuse that PSD in the Eq. (25) projection.

```ini
[precompute]
enabled = true
instruments = H1,L1,V1
combinations = all
precalc_len = 438
delta_t = 0.00048828125
force = false
reuse_existing = true
request_cpus = 2
request_memory = 6GB
request_disk = 4GB
```

The skymap section is deliberately small:

```ini
[skymap]
precalc_len = 438
pre_trigger = 0.12
contour = 50 90
```

The combined generator uses
`outputs/precalc/H1L1V1_paper_438_full` by default. The spherical-harmonic
bandwidth is derived directly from the SNR sample interval and detector
baselines; there is no lower, configurable effective sample rate. An explicitly configured
`[precompute] precalc_dir` and `[skymap] precalc_dir` must match.  If the
`[precompute]` section is omitted and no `precalc_dir` is supplied, each
event constructs the same paper-faithful kernel locally.

With `reuse_existing = true`, each precompute node remains in the same DAG
but exits quickly after validating a compatible completed kernel.

For auto-discovered GstLAL runs, the manifest resolves the exact template ID
and SVD split recorded on the recovered coincidence. The validation thresholds
are configurable:

```ini
[validation]
max_snr_relative_error = 0.1
max_time_error_samples = 1
max_phase_error = 0.2
```

## Direct command

```bash
sph_skymap_from_calc_snr.py \
  --calc-snr-dir /path/to/calc_snr \
  --precalc-dir /path/to/H1L1V1_paper_438 \
  --instruments H1,L1,V1 \
  --bank-number 0 \
  --row-number 0 \
  --center-time 1243540000 \
  --output-fits skymap.fits
```

The combined FITS map preserves the relative evidence of the two
`beta` branches: their unnormalized likelihood maps are added first and
the result is normalized once.
