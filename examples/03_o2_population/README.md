# 03: controlled population injections in public O2 data

This example measures the population behavior of the harmonic localizer in
real O2 detector noise.  It is the population-scale continuation of Example
02, not a GstLAL search.

Every simulated BNS is assigned a known one-row template bundled with this
example.  `gstlal_inspiral_calc_snr --injections` adds the simulated signal to the
public O2 strain while constructing its complex matched-filter SNR series.
The DAG then runs `sph_skymap_from_calc_snr.py` and the population summary.
It does not run `gstlal_inspiral`, rank triggers, build a search database, or
rediscover the injected signals.  Example 04 covers localization of candidates
from an existing GstLAL search.

## Generate the study

Install GstLAL, LALSuite, and sphradiometer in a shared local prefix, then run:

```bash
cd examples/03_o2_population
./generate.sh USERNAME /absolute/path/to/public_html/o2_population
```

For example:

```bash
./generate.sh your.name "$HOME/public_html/o2_population"
```

`USERNAME` is the HTCondor accounting-group user.  The script resolves the
active sphradiometer installation prefix and records its executable, Python,
and library paths in the generated configuration.

Generation deliberately performs the data preparation before writing the
DAG.  It:

1. downloads the official public O2 `DATA`, `CBC_CAT1`, and no-hardware-
   injection timelines for H1, L1, and V1;
2. constructs `segments.xml.gz` and selects 2500 times with at least two
   detectors continuously available across the analysis window;
3. downloads the required GWOSC frame files into `work/frames` and writes a
   local `file://` frame cache;
4. generates a fixed-intrinsic BNS population with randomized times,
   distances, orientations, and sky positions;
5. records eight widely separated 2048-second PSD windows per detector and
   the detector-specific one-row bank inputs;
6. writes an explicit manifest assigning every injection its known detector
   combination and bank row; and
7. generates `work/o2_population.dag`.  Its data-preparation layers calculate
   the individual reference PSDs, take their median, run each bank through
   `gstlal_bank_splitter`, and build the identity-SVD banks before the
   complex-SNR, harmonic-skymap, and population-summary layers run.

The individual PSD jobs are deliberately part of the DAG.  One final median
PSD file contains the H1, L1, and V1 spectra and is consumed by all three SVD
jobs and all complex-SNR jobs.  The splitter layer is required because
`gstlal_svd_bank` obtains the waveform approximant from the
`gstlal_bank_splitter` process metadata; a raw one-row template bank does not
contain that metadata.

Frame downloads are resumable: rerunning `generate.sh` skips complete `.gwf`
files and continues partial files.  This example uses direct public GWOSC HTTPS
downloads, not OSDF, and does not need a SciToken.

The frame set is large.  Ensure the filesystem containing `work/` has adequate
space before starting.  Nothing under `work/` is tracked by Git.

The three small template-bank files under `inputs/` are tracked deliberately.
Consequently, Example 03 works from a normal repository clone and also when
its directory is copied elsewhere; it does not look for files in Example 02
or in another project directory.  Its DAG-node normalizer is bundled for the
same reason.

The generated complex-SNR jobs run through the installed
`sph_gstlal_inspiral_calc_snr.py` compatibility launcher.  Debian's
`python3-ligolw` 2.3.0 has malformed `str.format()` fields for complex arrays,
which otherwise fail only after filtering finishes.  The launcher tests the
active formatter and patches it only when broken.  It can remain in place with
older containers and future corrected packages.  The upstream correction is
tracked in [python-ligo-lw merge request !56](https://git.ligo.org/kipp/python-ligo-lw/-/merge_requests/56).

## Submit

After generation finishes:

```bash
cd work
condor_submit_dag o2_population.dag
```

The population summary is written to the public HTML directory supplied to
`generate.sh`.  Individual complex-SNR series and maps remain below
`work/outputs/`.
