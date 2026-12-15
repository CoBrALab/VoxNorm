# voxnorm normative

The `normative` subcommand of `VoxNorm.sif`. It runs `bin/nm_4_normative.sh`.

Score a cohort against the UK Biobank normative models and write the z-scores
out as per-subject volumes. The last step; optional. See the
[user guide](../../howto/normative-transfer.md).

`--mode` selects how: extend the pretrained models with the cohort's own
healthy controls, fit new models on those controls with no priors, or apply
saved models without fitting. A fitted result is saved, so it can be
reapplied later without refitting.

```text
voxnorm normative --demographics PATH --mode MODE [--marker NAME ...] [options]
```

```{program} nm_4_normative.sh
```

## Mandatory

```{option} --demographics PATH
Covariate table. Required columns depend on `--combat`: `id timepoint age sex
hc_adaptation qc batch` with it, `id timepoint age sex hc_adaptation qc scanner
sequence` without. The adaptation sample is the rows with `hc_adaptation == 1`
and `qc == 1`. See
[File formats](../file_formats.md#demographics-table).
```

```{option} --mode extend|fit|apply
Where the fitted model comes from. No default.

`extend`
: Synthesize points from the pretrained UKB model, merge them with this
  cohort's controls, refit, **save the result**, then predict everyone. The
  only mode that accepts `--n-synthesized`.

`fit`
: Fit a new model at every voxel on this cohort's controls alone, with the
  design of the UKB training, **save the result**, then predict everyone.
  Reads no priors; `--models` is not used. A tissue covariate enters a
  voxel's model where the controls' probability has a mean and an SD above
  0.01. Every covariate, Age included, is clamped to the controls' range.

`apply`
: Load the models of the store `--models` names (required) and predict
  against them. No fitting. The store is the UKB priors, or what an `extend`
  or `fit` run wrote. Reading back the same cohort the models were fit on
  reproduces that run exactly.

  For Scanner and for Sequence: when the store knows some of the cohort's
  levels, scans from the other levels are left out, and the log lists the
  levels. When it knows none, every scan is relabelled onto the store's most
  common level, which the closing summary names; for the UKB priors
  that is `Scanner = cheadle`, `Sequence = UKB`. Relabelling assumes the input
  was ComBat-harmonized to the store's cohort — see
  [the guide](../../howto/normative-transfer.md#scoring-against-the-ukb-models)
  for what it costs. Sex is never relabelled.
```

## Input selection

```{option} --marker NAME
Repeatable. Default: `FA MD ICVF ISOVF OD jacobians_abs jacobians_rel`.
```

```{option} --combat
Model `<marker>_combat.parquet`, in the `matrices/` folder of
`--combat-dir`, instead of `<marker>.parquet`. Every row is assigned
`Scanner = Other` and `Sequence = UKB`, a single new level for the extension
to absorb; the `batch` column must exist but its values are not used.
```

```{option} --combat-dir DIR
Step 3's output folder (its `--output-dir`). Implies `--combat`. Default:
step 3's default for `--matrices`: `.combat/` beside a build named
`.matrices`, else `<build>_combat/`. The step refuses a folder that step 3
wrote for another build.
```

```{option} --matrices DIR
Step 2's output folder (its `--output-dir`, default
`<results_root>/.matrices`). Its `matrices/` holds the marker matrix
(`<marker>.parquet`; see `--combat` for the harmonized one) and
`probCSF.parquet` and `probWM.parquet`, the SynthSeg tissue probabilities the
models use as covariates. Its `qc/qc_summary.tsv` and
`manifest_completeness.tsv` decide which scans are incomplete. A folder with
no `matrices/` in it is refused. Default: {envvar}`NM_MATRICES_DIR`.
```

```{option} --models DIR
The models to score against: an nmzarr store (a folder whose name ends in
`.zarr`, holding every marker), or a folder with `Models_n<MARKER>.zarr` in
it, as `--mode extend` and `--mode fit` write. Under `--mode extend` the
priors to extend, default {envvar}`NM_NM_PRIORS_DIR`. Under `--mode apply`
the store to score against, with no default. Not read under `--mode fit`. Checked for
existence before any work. A folder of
`Models_n<MARKER>_c<CHUNK>.zip` archives is refused with a pointer to
`python -m nmzarr convert`.
```

```{option} --models-out DIR
`--mode extend` and `--mode fit` only: where the fitted models are written, as one nmzarr store
per marker, `Models_n<MARKER>.zarr`. Default: `<--results>/extended_models`, or
{envvar}`NM_NM_EXTENDED_DIR` when that is set. Models are **always**
saved; there is no flag to turn it off.
```

```{option} --results DIR
Where the matrices and QC go. Default: {envvar}`NM_NM_RESULTS_DIR`.
```

```{option} --manifest PATH
Headerless `id`, `timepoint`, `dir` manifest naming each subject's directory,
where the per-subject volumes are written. Required for every `--space`.
Default: `<--matrices>/manifest.tsv`.
```

## Model fitting

These apply to `--mode extend` and `--mode fit`; passing them with
`--mode apply` is an error rather than silently ignored. `--n-synthesized` applies to
`--mode extend` only.

```{option} --n-synthesized N|full
Number of points synthesized from the pretrained model and merged with the
controls before refitting. An integer, or `full` for the entire UKB training
set. Default: `max(n_HC, `{envvar}`NM_NM_N_SYNTH_MIN``)`, that is at
least 100.
```

```{option} --min-hc N
Minimum control observations at a voxel before it is modelled at all.
Default: {envvar}`NM_NM_MIN_HC` (25).
```

```{option} --min-level-hc N
Minimum controls per `scanner` level and per `sequence` level. A smaller level
is left out with all its scans: they are not fit, scored or written. The check
repeats until no level is below the minimum, because removing a scanner can
take a sequence level below it. Applies under `--mode extend` and
`--mode fit` without `--combat` only. Default: {envvar}`NM_NM_MIN_LEVEL_HC` (5).

The extend or fit run records the levels it kept in
`--models-out/levels_<marker>.json`. Those levels are in the saved store too,
and under `--mode apply` scans from any other level are left out the same
way; the log lists the levels.
```

```{option} --hc-one-per-subject {youngest,oldest}
When a control `id` has several adaptation rows, keep the one with the lowest
(`youngest`) or highest (`oldest`) `age` to fit the extension. The other rows
of that `id` leave the adaptation sample and still get a z-score. `qc = 0`
rows are never candidates. Default: `youngest`. There is no value that keeps
every row.
```

```{option} --cv [K]
Also run a K-fold out-of-sample pass over the controls. K defaults to
{envvar}`NM_NM_N_FOLDS` (5); `--cv=K` also works. Adds
`zscoreCV_<marker>.parquet`, `zscoreOOF_<marker>.parquet` and `_cv_mean` /
`_cv_median` /
`_cv_sd` metric columns, and step 4c makes the volumes from `zscoreOOF`: the
controls' volumes show out-of-fold z. Each
voxel fits K + 1 models instead of one. `--mode extend` and `--mode fit`
only; K must be at least 2. Under `--mode fit`, each held-out fold is clamped
to its training folds' range of every covariate.

The folds are stratified on sex × scanner × sequence and are the same in
every run. A voxel whose controls cannot be split into K folds this way, or
whose held-out fold has a level its training folds lack, is still fitted and
scored; only its out-of-fold z and `_cv` columns are NaN. The QC table counts
these voxels.
```

## Chunks and resources

```{option} --chunk N
Restrict the run to chunk N: voxel columns N × 10,000 to (N + 1) × 10,000,
0-based. Repeatable. The other voxels are NaN in the outputs. Default: every
voxel.
```

```{option} --n-jobs N
Worker processes for the per-voxel fits, one thread each. Default: CPU count
minus 2. Also the number of scans warped to native space at the same time, one
ANTs thread each. Default there: `NM_NTHREADS`, else `SLURM_CPUS_PER_TASK`,
else the CPU count.
```

Every selected voxel runs in one pool of `--n-jobs` workers. Memory: about
0.25 GB per worker, about 5 GB in the main process, and about 7 MB per scan
in scratch files under {envvar}`NM_TMPDIR_ROOT`.

## Volumes

```{option} --space ukb|native|both
Which per-subject volumes to write. `native` is the subject's T1 grid at
2 mm isotropic, reached by inverting the a03 registration. Default:
`both`.
```

```{option} --no-volumes
Stop after the matrices; skip the volume stage entirely.
```

## Run control

```{option} --force
Rebuild markers that already have `z_mat/zscore_<marker>.parquet`, and rewrite
volumes that already exist. Under `--mode extend` it also deletes that
marker's existing archives in `--models-out` first, so a rerun over fewer
chunks cannot leave models from two different fits side by side.
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- Runs a preflight of stages `n01,n02`, then checks `--models` exists
  (except under `--mode fit`).
- Stage n01 (`src/normative/n01_transfer_models.sh`) runs the
  markers serially, one Python process each, chunks looped inside. After it,
  a blocking gate verifies `z_mat/zscore_<marker>.parquet` and
  `z_mat/ids_<marker>.txt` for every marker.
- Stage n03 (`src/normative/n03_qc_figures.sh`) then draws the QC figures
  of the marker. A failure here prints a warning and the end of its log; it
  does not stop the run.
- Stage n02 (`src/normative/n02_zscore_volumes.sh`) then writes
  volumes, unless `--no-volumes`.
- The control sample is made cross-sectional: one adaptation row per `id`,
  the youngest or the oldest (`--hc-one-per-subject`). This is always on.
- Each tissue covariate (`log(p + 1e-6)` of probCSF and probWM, where the
  voxel's model uses it) is trimmed to median ± 4·MAD, with the bounds taken
  from the control sample and applied to every row.
- Every covariate is then clipped into the range the fitted model supports —
  its own `covariate_ranges` unioned with the range the control sample spans.
  Control-sample rows are exempt. Without this, subjects outside the model's
  range are scored off an extrapolated B-spline basis.
- Voxels are skipped individually on error, never a whole run.
- `--min-hc` gates the fit, so it applies under `--mode extend` and `fit` only: a
  voxel with no cohort controls is still scorable by an already-fitted model.

## Worker flags

The entry point maps `--matrices`/`--models`/`--results` onto the
worker's `--matrices-dir` (`<--matrices>/matrices`)/`--models-dir`/`--results-dir`. The
worker (`n01_transfer_models.sh`) passes `--chunk-size`,
`--n-synth-min` and `--seed` from {envvar}`NM_NM_CHUNK_SIZE`,
{envvar}`NM_NM_N_SYNTH_MIN` and {envvar}`NM_NM_SEED`, and a bare `--cv` as
`--cv` {envvar}`NM_NM_N_FOLDS`. Under `--mode fit` it passes `--mask` and
`--voxel-index` from {envvar}`NM_MASK_2MM_DIL2` and
{envvar}`NM_MASK_2MM_VOXEL_INDEX` instead of `--models-dir`. See the [stage reference](../stages/normative.md).

## Exit status

- `0` success, including a run where every requested marker was already done
  and skipped.
- `1` a usage error (unrecognized flag, extra positional, missing
  `--demographics` or `--mode`), a missing model store, or any marker failure. Usage
  errors print the usage text.

`-h`/`--help` exits 0.

## Resumability

Per marker: a marker with `z_mat/zscore_<marker>.parquet` already present is
skipped; `--force` rebuilds. Per volume: n02 skips a subject whose volume
files already exist unless `--force`.

## Output

`--results/z_mat/{zscore,csf_outside_range,wm_outside_range}_<marker>.parquet`,
`z_mat/zscoreCV_<marker>.parquet` and `z_mat/zscoreOOF_<marker>.parquet` under `--cv`, `z_mat/ids_<marker>.txt`,
`z_mat/scans_<marker>.tsv`, `models_metrics/metrics_<marker>.tsv`,
`qc/normative/stats_<marker>.tsv`, the QC figures
`qc/normative/{metrics,clamping,calibration,coverage}_<marker>.png` and
`qc/normative/flags_<marker>.tsv`, and
`<subject dir>/maps_deviations/nm_zscore_<marker>_{UKB,native}.nii.gz`.

`--mode apply` fits nothing, so it writes only `z_mat/` and the volumes: no
`models_metrics/`, `qc/normative/` or QC figures, and its steps are 4a
(score) and 4b (volumes). Metrics and QC files for the marker left in
`--results` by an earlier `extend` or `fit` run are removed. The terminal
shows a summary per marker: scans scored, the voxel tally, scans relabelled
onto the store's levels and scans with age clamped.

Under `--mode extend` and `--mode fit`, also `--models-out/Models_n<MARKER>.zarr`: the fitted
models, an nmzarr store like the priors, so `--mode apply --models
<that dir>` reads them back with no conversion step. Beside them,
`levels_<marker>.json` lists the batch levels the models were fit with.

Progress and tool output go to one log per marker:
`--results/logs/n01_transfer_models_<marker>.log`,
`n03_qc_figures_<marker>.log` and `n02_zscore_volumes_<marker>.log`. The terminal shows only the step lines, plus
the end of the log on a failure.

## Example

Fit the extension, save it, and write volumes:

```bash
voxnorm normative --demographics .combat/demographics_combat.tsv --combat \
  --mode extend --matrices .matrices \
  --results nm_results/ --marker MD --n-jobs 32
```

Re-score the same cohort against what that run fitted, without refitting:

```bash
voxnorm normative --demographics .combat/demographics_combat.tsv --combat \
  --matrices .matrices \
  --results nm_results_reapplied/ \
  --mode apply --models nm_results/extended_models \
  --marker MD --n-jobs 32
```

Score against the untouched UKB priors instead. The path below is where the
container keeps them; on a native install, give the path to your copy of the
priors store:

```bash
voxnorm normative --demographics .combat/demographics_combat.tsv --combat \
  --matrices .matrices \
  --results nm_results_ukb/ \
  --mode apply --models /opt/nm_priors/models_v03.zarr --marker MD --n-jobs 32
```
