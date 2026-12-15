# Normative-transfer stages (n01, n02, n03)

The scripts behind `bin/nm_4_normative.sh`, in
`src/normative/`. Run the wrappers directly to process one
marker at a time under your own scheduler. The wrappers take the entry
point's flag names (`--matrices` is step 2's output folder, `--models`,
`--results`); the Python worker below takes `--matrices-dir` (that folder's
`matrices/`), `--models-dir`,
`--results-dir` and the explicit per-file paths.

```{describe} n01_transfer_models.sh --demographics PATH [--marker NAME ...] [--combat] [--combat-dir DIR] [--mode MODE] [--matrices DIR] [--models DIR] [--models-out DIR] [--results DIR] [--n-synthesized N|full] [--cv [K]] [--chunk N ...] [--min-hc N] [--min-level-hc N] [--hc-one-per-subject youngest|oldest] [--n-jobs N] [--force]

:Requires: step-2 matrices (`<marker>.parquet`, `probCSF.parquet`, `probWM.parquet`, all in `matrices/`), or with `--combat` step 3's `<marker>_combat.parquet` in `<combat-dir>/matrices/`; the model store to score against (not under `--mode fit`)
:Tools: the normative-modelling Python environment ({envvar}`NM_NM_VENV`)
:Writes: `<results>/z_mat/{zscore,csf_outside_range,wm_outside_range}_<marker>.parquet`, `zscoreCV_<marker>.parquet` and `zscoreOOF_<marker>.parquet` under `--cv`, `z_mat/ids_<marker>.txt`, `z_mat/scans_<marker>.tsv`, `models_metrics/metrics_<marker>.tsv` and `qc/normative/stats_<marker>.tsv` (not under `--mode apply`), and under `--mode extend` and `--mode fit` the fitted models as `<models-out>/Models_n<MARKER>.zarr` and `levels_<MARKER>.json`
:QC checks: none

Same options and defaults as the entry point, minus the volume options,
except that `--mode` is optional here and defaults to `extend`.
Loops over the markers serially, one Python process each, which runs every
voxel in one pool of workers. Skips a marker whose z-score matrix exists unless
`--force`. Never submits jobs.
```

```{describe} n03_qc_figures.sh [--marker NAME ...] [--results DIR] [--matrices DIR] [--n-jobs N]

:Requires: n01's `z_mat/zscoreOOF_<marker>.parquet` if it exists, else `zscore_<marker>.parquet`; `csf_outside_range_<marker>.parquet`, `wm_outside_range_<marker>.parquet`, `scans_<marker>.tsv`, `models_metrics/metrics_<marker>.tsv`; step 2's `matrices/probCSF.parquet` and `probWM.parquet` with their ids files
:Tools: `n03_qc_figures.py` in {envvar}`NM_NM_VENV`; the voxel-index table {envvar}`NM_MASK_2MM_VOXEL_INDEX` and its grid {envvar}`NM_MASK_2MM_DIL2`
:Writes: `<results>/qc/normative/metrics_<marker>.png`, `clamping_<marker>.png`, `calibration_<marker>.png`, `coverage_<marker>.png`, `flags_<marker>.tsv`
:QC checks: draws them; stops nothing

`--marker` defaults to every marker with a z-score matrix in `--results`;
`--results` to {envvar}`NM_NM_RESULTS_DIR`; `--matrices` to
{envvar}`NM_MATRICES_DIR`; `--n-jobs` to `NM_NTHREADS`, else
`SLURM_CPUS_PER_TASK`, else the CPU count, at most 16. Reads only files that
exist after n01, so it can be rerun on finished results. Results without
`z_mat/scans_<marker>.tsv` are refused with a message: rebuild them with
`nm_4_normative.sh --force`. `nm_4_normative.sh` runs it after n01
for each marker; a failure there is a warning, and the z-score volumes are
still written. Whole-brain FA for 916 scans: about 40 s and 2.2 GB with 8
workers.
```

```{describe} n02_zscore_volumes.sh [--marker NAME ...] [--results DIR] [--manifest PATH] [--space ukb|native|both] [--force] [--n-jobs N]

:Requires: n01's `z_mat/zscoreOOF_<marker>.parquet` if it exists, else `zscore_<marker>.parquet`, and `ids_<marker>.txt`; the manifest; for native space, each subject's a03 transforms and `anat/t1/t1_norm.nii.gz`
:Tools: `n02_zscore_volumes.py` in {envvar}`NM_NM_VENV`, `antsApplyTransforms`, `ResampleImage`; the voxel-index table {envvar}`NM_MASK_2MM_VOXEL_INDEX` and its grid {envvar}`NM_MASK_2MM_DIL2`
:Writes: `<subject dir>/maps_deviations/nm_zscore_<marker>_UKB.nii.gz`, `nm_zscore_<marker>_native.nii.gz`
:QC checks: none

`--marker` defaults to every marker with a z-score matrix in `--results`;
`--results` to {envvar}`NM_NM_RESULTS_DIR`; `--manifest` to
`<NM_RESULTS_DIR>/.matrices/manifest.tsv`; `--space` to `both`. The volumes
come from `zscoreOOF_<marker>.parquet` when n01 wrote one (`--cv`), else from
`zscore_<marker>.parquet`; the log names the matrix used. Two passes
per marker: the Python worker scatters each matrix row back into its voxels as a
UKB-space NIfTI volume, then, for native space, this script inverse-warps it
through a03's `T1_NLregUKBB_1InverseWarp.nii.gz` and inverted
`T1_NLregUKBB_0GenericAffine.mat` onto the subject's T1 grid at 2 mm (`ResampleImage` of `t1_norm.nii.gz`).
The native-space warps run `--n-jobs` scans at a time (default: `NM_NTHREADS`,
else `SLURM_CPUS_PER_TASK`, else the CPU count), one ANTs thread each. A scan
whose warp fails does not stop the others; the step exits non-zero once they
are done. Each volume is written under a temporary name and renamed when
complete. A subject
absent from the manifest is skipped with a warning; one with no usable
inverse transform is skipped for native space only. Volumes go to each
subject's own directory.
```

```{describe} n02_zscore_volumes.py --matrix PATH --ids PATH --voxel-index PATH --like PATH --marker NAME --outdir-map PATH [--n-jobs N]

:Requires: the matrix, its ids file, the voxel-index table the matrices were built with, and that table's grid
:Tools: `nibabel`, `pyarrow`, `numpy`, in the normative-modelling environment ({envvar}`NM_NM_VENV`)
:Writes: `nm_zscore_<marker>_UKB.nii.gz` (float32) into each subject's `maps_deviations/` (the outdir map gives the directories)
:QC checks: none

The Python worker. `--voxel-index` **must** be the table the matrices
were built with: column *j* of the matrix is the voxel at row *j* of that
table, and nothing else records which. `--like` supplies the output
grid and header ({envvar}`NM_MASK_2MM_DIL2`). Stops if the column count does
not equal the table's row count, the table does not fit the grid, or the row
count does not match the ids file. `--outdir-map` is
headerless `id`, `timepoint`, `outdir`, matched by key rather than by row
position. Z-scores are clipped to ±100 and missing values become 0 in the
volume. Reads the matrix one row group (1,000 scans) at a time and writes
`--n-jobs` volumes at the same time (default 1). Each volume is written
under a temporary name and renamed when complete.
```

## n01_transfer_models.py

The Python worker, run inside the normative-modelling environment once per
marker. Every path is explicit; the wrapper fills in the defaults.

```{program} n01_transfer_models.py
```

```{option} --marker NAME
Required.
```

```{option} --demographics PATH
Required. Contract depends on `--combat`; see
[File formats](../file_formats.md#demographics-table).
```

```{option} --combat
Read `<marker>_combat.parquet` from `<combat-dir>/matrices/`; assign every
row `Scanner = Other`, `Sequence = UKB`. Without it, read `<marker>.parquet`
and require `scanner` and `sequence` columns, used as given.
```

```{option} --combat-dir DIR
Step 3's output folder. Implies `--combat`. Default: `.combat/` beside
`--matrices` for a build named `.matrices`, else `<build>_combat/`. A folder
whose `source.txt` names another build is refused. The wrapper gives the worker `--input-matrix` and
`--input-ids` in this folder's `matrices/`.
```

```{option} --mode fit|extend|apply
Where the fitted model comes from. Default `extend` here and in
`n01_transfer_models.sh`; required by `nm_4_normative.sh`. `extend` refits on
the cohort's controls and saves the result to `--models-out-dir`. `fit` fits
new models on the controls alone (`n01_design.py`), reads no priors, and
saves them the same way. `apply` loads the models of `--models-dir` (the
priors, or a store an extend or fit run saved) and predicts. Where the store
knows none of the cohort's Scanner (or Sequence) levels, every row is
relabelled onto the store's most common level, by `be_counts` summed over
voxels; otherwise rows of unknown levels are left out. `apply` refuses `--cv`
and `--n-synthesized`, and ignores `--min-hc` (nothing is fit, so there is no
minimum to enforce).
```

```{option} --matrices-dir DIR, --models-dir DIR, --results-dir DIR
Required, except `--models-dir` under `--mode fit`. `--matrices-dir` holds
the marker matrix and `probCSF.parquet` and `probWM.parquet`; its parent
holds `qc/qc_summary.tsv` and `manifest_completeness.tsv`. `--models-dir` is
an nmzarr store (format 0.3, a folder whose name ends in `.zarr`), or a
folder with `Models_n<MARKER>.zarr` in it.
```

```{option} --mask PATH, --voxel-index PATH
`--mode fit` only: the grid of the new model store, as in `python -m nmzarr
convert`. Default {envvar}`NM_MASK_2MM_DIL2` and
{envvar}`NM_MASK_2MM_VOXEL_INDEX`. The index must have as many voxels as the
matrix has columns.
```

```{option} --models-out-dir DIR
`--mode extend` and `--mode fit` only: `Models_n<MARKER>.zarr` and `levels_<MARKER>.json` go
here. An existing `Models_n<MARKER>.zarr` is replaced. Default
`<results-dir>/extended_models`.
```

```{option} --input-matrix PATH, --input-ids PATH
Override the marker matrix and its ids file.
```

```{option} --n-synthesized N|full
Default `max(n_HC, --n-synth-min)`.
```

```{option} --n-synth-min N
Floor for the default above. Default 100.
```

```{option} --cv [K]
Also run a K-fold out-of-sample pass. K defaults to {envvar}`NM_NM_N_FOLDS`
(5) in the wrapper and to 5 in the Python script. See
{option}`nm_4_normative.sh --cv`.
```

```{option} --seed N
Default 123.
```

```{option} --min-hc N
Default 25.
```

```{option} --min-level-hc N
Default 5. See {option}`nm_4_normative.sh --min-level-hc`.
```

```{option} --hc-one-per-subject {youngest,oldest}
When a control `id` has several adaptation rows, keep the one with the lowest
(`youngest`) or highest (`oldest`) `age` to fit the extension. The other rows
of that `id` leave the adaptation sample and still get a z-score. `qc = 0`
rows are never candidates. Default: `youngest`. There is no value that keeps
every row.
```

```{option} --chunk N
Run only chunk N: matrix columns [N·chunk-size, (N+1)·chunk-size).
Repeatable. Default: every voxel.
```

```{option} --chunk-size N
Voxels per `--chunk`. Default 10000, the training run's archive numbering.
Not a unit of work: every selected voxel runs in one pool of workers.
```

```{option} --n-jobs N
Worker processes, one thread each. Default: CPU count minus 2.
```

```{option} --per-voxel
`--mode apply` only. Score every voxel through PCNtoolkit's model objects, as
`fit` and `extend` do, instead of the apply kernel (`n01_apply_kernel.py`).
For checking the kernel; the outputs are the same to rounding.
```

```{option} --voxels-per-task N
Voxels per parallel task, amortizing per-task overhead. Default 25. Not
used by the apply kernel, whose tasks are the model store's chunks of
4096 voxels.
```

```{option} --tmp-dir DIR
Where the run's scratch folder goes: the input matrices as memory-mapped
files, the model store's rows, and the outputs before they are written, about
7 MB per scan. Removed at the end. Default: {envvar}`NM_TMPDIR_ROOT`, else
`$TMPDIR`, else `/tmp`. Need not be a tmpfs.
```

```{option} --force
Rebuild even if the output exists.
```

### Behaviour

Per voxel: build the covariate table (marker value, age, and the log CSF
and log WM probabilities, each only where the voxel's UKB model uses it;
batch effects sex, scanner, sequence); obtain a fitted model; predict every
subject; compute metrics over the controls, and out-of-sample ones under
`--cv`. Each voxel's model is rebuilt from its row of the model store. The
extension and prediction run in numpy (`n01_blr.py`), which repeats the
PCNtoolkit fork's arithmetic step for step without its data layer: the same
numbers, about five times faster. The `--cv` folds run the same way.

The marker and tissue matrices are read at the same time, one process each,
into column-major memory-mapped files that every worker maps. Each parallel
task writes its outputs to a file of its own; at the end the output matrices
are written at the same time, one process each, and the per-scan z
statistics of the QC report come from the same pass.

How the model is obtained depends on `--mode`. Under `extend`, N points are
synthesized from the pretrained model (seeded with `--seed`, so a re-run
gives the same result), merged with the controls and refit;
the result is stored in `--models-out-dir` and then predicted with. Under
`fit`, a new model is fitted on the controls alone and stored the same way.
Under `apply` it is loaded and predicted with directly.

Under `apply`, the apply kernel (`n01_apply_kernel.py`) scores blocks of
4096 voxels from the model store's arrays, in numpy, with no model objects.
It does what the per-voxel path does, in the same order: the same rows, the
MAD trim and support clamp below, the same unknown-level rule, and the
PCNtoolkit fork's prediction. The z-scores equal the per-voxel path's to
rounding; the trims, clamps and overhangs are equal. Two cases go to the
per-voxel path instead:

- a model store whose design the kernel does not implement (another
  regression, warp, basis, scaler or batch effect): every voxel, with a
  message that names the difference;
- a single voxel the kernel cannot score (its stored weights do not match
  the design in its row, or its posterior precision matrix is singular):
  that voxel only, after the kernel tasks, with a count printed.

Under `fit`, `n01_design.py` gives the model: the design of the UKB SynthSeg
training run. Covariates are Age and `log(p + 1e-6)` of probCSF and probWM,
each with a cubic B-spline basis (4 knots, range expanded by 20% on each
side), summed when there is more than one. The variance is heteroskedastic
and linear in Age. Each sex, scanner and sequence level has a fixed effect.
The warp is SinhArcsinh; covariates and response are standardised; the
optimiser is L-BFGS-B, 1000 iterations, tolerance 1e-9. A tissue covariate
enters a voxel's model when the controls' probability at that voxel has a
mean and an SD (ddof 0) above 0.01, and its trimmed log is not constant.

Two covariate guards run in every mode, both referenced to the control
sample so that a control is fit and scored at the same value:

- Each tissue covariate, `log(p + 1e-6)` as in training, is trimmed to
  median ± 4·MAD, the bounds taken from the control sample and applied to
  every row.
- Each covariate is clipped into the support range: the model's own
  `covariate_ranges` unioned with the range the control sample spans, with
  control-sample rows exempt. Under `apply` there is no extension, so
  the support is the applied model's ranges alone. Under `fit` there is no
  prior, so the support is the control sample's range alone; under `--cv`,
  each held-out fold is clipped to its training folds' range of every
  covariate. PCNtoolkit expands its
  B-spline basis with `extrapolate=True`, and the tissue covariates have
  B-spline bases too, so without this a subject past the last knot gets a
  confident, meaningless z-score.

The metric columns are named `_insample`: the controls trained the model.
`apply` fits nothing, computes no metrics over the controls and writes none;
it prints a summary instead (scans scored, voxel tally, scans relabelled,
scans with age clamped).

Because `extend` and `fit` stamp the exact support range into each model before
saving it, re-running the same cohort under `--mode apply --per-voxel`
reproduces the fitting run's matrices bit for bit. With the apply kernel,
the outside-range matrices are the same and a z-score can differ in its last
bit.

## n03_qc_figures.py

The Python worker behind `n03_qc_figures.sh`. Every path is explicit.

```{program} n03_qc_figures.py
```

```{option} --results DIR, --matrices-dir DIR, --marker NAME
Required. `--results` is n01's `--results-dir`; `--matrices-dir` is step 2's
`matrices/` folder.
```

```{option} --voxel-index PATH, --template PATH
The voxel-index table and a NIfTI on its grid, for the slice positions.
Default {envvar}`NM_MASK_2MM_VOXEL_INDEX` and {envvar}`NM_MASK_2MM_DIL2`.
```

```{option} --n-jobs N
Worker processes, one thread each. Default: available CPUs, at most 16.
```

```{option} --out-dir DIR
Default `<results>/qc/normative`.
```

### Behaviour

Controls are the rows with `hc = 1` in `z_mat/scans_<marker>.tsv`, as n01
selected them. The control z is `zscoreOOF` when it exists (`--cv`), else
`zscore`, whose control rows are in-sample under `--mode extend`. The fit
metrics are the `<stat>_cv_median` columns when present (the median over
folds), then `_cv_mean`, else `_insample` or
`_hc`. Both choices are printed in each figure's subtitle.

Each task reads one range of 10,000 voxel columns from the z matrix, the two
`outside_range` matrices and the two tissue matrices, and returns per-voxel
results and per-scan running sums only. Tasks run in a process pool.

Per voxel, over the controls' z: number scored, SD (ddof 1), skewness and
excess kurtosis (bias-corrected, as `scipy.stats` with `bias=False`), Shapiro
W, the % of controls with |z| > 1.96 and > 2.58, and z MACE (mean over the
centiles 0.05, 0.25, 0.5, 0.75, 0.95 of |centile − share of controls with
Φ(z) ≤ centile|). The dominant tissue of a
voxel is the largest of the controls' mean probCSF, probWM and
1 − probCSF − probWM. A voxel × scan observation counts as clamped when its z
is finite and `csf_outside_range` or `wm_outside_range` is finite and not 0;
the denominator is the observations with a finite z.

The z SD, the two exceedance rows and z MACE are flagged against the 99 %
sampling interval of a calibrated voxel with the same number of controls:
chi-square for the SD, binomial for the rates, and for MACE the 99th
percentile of 4,000 simulated calibrated voxels (seeded) on a grid of
control counts, interpolated. The other thresholds are fixed; the
figures list them, and [File formats](../file_formats.md#normative-qc-figures)
lists them all.

## n03_qc_figures_selftest.py

36 checks: the per-voxel statistics against `scipy`, the sampling bands
(about 1 % of calibrated voxels flagged), the flags and their labels, the
tissue and age clamping rates, the control rows of
reordered tissue matrices, and a whole run on a 40³ grid that writes every
output. About 4 s:

```bash
apptainer exec --cleanenv container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python /opt/VoxNorm/src/normative/n03_qc_figures_selftest.py
```

## n01_transfer_models_selftest.py

162 checks over the pure helpers (chunk arithmetic, `--n-synthesized`
resolution, demographics validation, matrix alignment, voxel selection,
assembly of the task files into matrices and the per-scan z statistics,
`VoxelWriter` cleanup after an error, the MAD trim, support ranges,
covariate clamping and its control-sample exemption, mode resolution, the
extended-store path round-trip, the UKB batch remap, the batch-level rules,
`--cv`, the `fit` design, and the apply kernel against voxels scored one at
a time). Runs without a model store; the checks that need PCNtoolkit,
scikit-learn or SciPy are skipped when it is missing:

```bash
apptainer exec --cleanenv container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python /opt/VoxNorm/src/normative/n01_transfer_models_selftest.py
```
