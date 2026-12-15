# voxnorm combat

The `combat` subcommand of `VoxNorm.sif`. It runs `bin/nm_3_combat.sh`.

Harmonize the microstructure matrices onto the UK Biobank scale with the
ComBat prior, writing harmonized copies. Optional; run after step 2. See the
[user guide](../../howto/harmonize-combat.md).

```text
voxnorm combat --demographics PATH [--mode fit|apply] [--marker NAME ...] [options]
```

```{program} nm_3_combat.sh
```

```{option} --demographics PATH
Mandatory. Tab-separated covariate table. Under `fit`, columns `id`,
`timepoint`, `age`, `sex`, `batch`, `hc_adaptation`, `qc`. Under `apply`,
`id`, `timepoint`, `age`, `sex`, `batch`; other columns are not used. See
[File formats](../file_formats.md#demographics-table).
```

```{option} --mode {fit,apply}
`fit` estimates the batch effects on the adaptation rows, saves one model
per marker to `<--output-dir>/models/`, and harmonizes every row. `apply` harmonizes
every row with the models in `--models` and estimates nothing. Default:
`fit`.
```

```{option} --marker NAME
Marker to harmonize. Repeatable. Default under `fit`: all seven, `FA MD
ICVF ISOVF OD jacobians_abs jacobians_rel`. Default under `apply`: every
marker with a model in `--models`.
```

```{option} --matrices DIR
Step 2's output folder (its `--output-dir`, default
`<results_root>/.matrices`). The step reads `matrices/<marker>.parquet`,
`matrices/ids_<marker>.txt`, `qc/qc_summary.tsv` and
`manifest_completeness.tsv` in it. It writes nothing there. A folder
with no `matrices/` in it is refused. Default: {envvar}`NM_MATRICES_DIR`.
```

```{option} --models DIR
`apply` only, and mandatory there. The `models/` folder of a `fit`'s
`--output-dir`. The step reads `<marker>.npz` from it, and never reads the
priors.
```

```{option} --output-dir DIR
The folder for all the output of the step; see [Output](#output). Default:
beside `--matrices`, `.combat/` for a build named `.matrices`
(`results/.combat` for `results/.matrices`), else `<build>_combat/`
(`results/matrices_v2_combat` for `results/matrices_v2`). The step refuses a
folder that is the matrix build or a parent of it, and a folder that holds
ComBat output of another build (its `source.txt` names the build). This
option replaces `--models-out`: a fit writes its models to
`<output-dir>/models/`.
```

The options from `--priors` to `--hc-one-per-subject` are `fit` only. Under
`apply` they are refused: the saved models hold the settings of the fit.

```{option} --priors DIR
Directory of `prior_<marker>_c<N>.json` files. Default:
{envvar}`NM_COMBAT_PRIORS_DIR`. Checked for existence before any work,
with setup instructions if absent.
```

```{option} --min-per-batch-hc N
Minimum adaptation rows (`hc_adaptation == 1`, `qc == 1`) per `batch` level.
A level with fewer is left out: its rows are not harmonized or written, and
the models have no estimate for it.
Fewer than two levels left is a fatal error.
Default: {envvar}`NM_COMBAT_MIN_PER_BATCH_HC` (5).
```

```{option} --eb-iter N
Maximum iterations of the empirical-Bayes shrinkage. Default:
{envvar}`NM_COMBAT_EB_ITER` (100).
```

```{option} --eb-tol X
Convergence tolerance of the shrinkage. Default:
{envvar}`NM_COMBAT_EB_TOL` (1e-4).
```

```{option} --hc-one-per-subject {oldest,youngest}
Among adaptation rows, keep one scan per `id`: the one with the highest
(`oldest`) or lowest (`youngest`) `age`. The other rows of that `id` get
`hc_adaptation = 0`. They are still harmonized. `qc = 0` rows are never
candidates. Default: off, every adaptation row is used.
```

```{option} --jobs N
Number of markers that run at the same time. Each marker needs about 3 GB
of memory. Default: 1.
```

```{option} --force
Rebuild markers whose output already exists (see Resumability).
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- Runs a preflight of stage `c01`. Under `fit` it then checks that
  `--priors` exists; under `apply`, that `--models` exists and holds a
  model for every requested marker.
- Delegates to `src/combat/c01_apply_combat.sh`, which runs one Python
  process per marker, at most `--jobs` at a time, and skips any marker whose
  output exists. After all markers, it writes the QC tables and images,
one row per marker.
- After the run, verifies that `<marker>_combat.parquet` and
  `ids_<marker>_combat.txt` exist for every requested marker, and under
  `fit` also `models/<marker>.npz` (a blocking output gate).
- Demographics validation is strict and fatal: every matrix `(id, timepoint)`
  has exactly one demographics row (extra demographics rows are ignored),
  numeric `age`, `sex` as 0/1 or F/M, non-empty `batch`, and `hc_adaptation`
  and `qc` in {0, 1} when present. Under `fit`, at least two batch levels in
  the adaptation sample with `--min-per-batch-hc` rows each.
- Incomplete scans (step 1 unfinished, or no map for the marker) are left
  out. Under `fit`, so are the rows of batch levels with fewer than
  `--min-per-batch-hc` adaptation rows. Under `apply`, so are the rows of
  batch levels the model was not fit on: `batch` must use the same labels as
  at fit time. None of these rows are in `<marker>_combat.parquet`. The log
  names them. Under `fit`, `qc/stats.tsv` counts them
  (`n_left_out_incomplete`, `n_left_out_small_batch`, `batches_left_out`);
  under `apply`, the summary does.
- Under `apply`, each row is corrected with only its own `age`, `sex` and
  `batch` and the model. Applying a model to the rows it was fit on gives
  the fit's output exactly.
- A scale mismatch between the matrix and the prior is a warning, never a
  stop.

## Worker flags

The entry point passes the options given to it unchanged to the wrapper
(`c01_apply_combat.sh`). The wrapper fills in the defaults and gives the
Python worker `--matrices-dir <--matrices>/matrices`, `--output-dir`, and
`--priors-dir` and `--models-out <--output-dir>/models` (`fit`) or
`--models` (`apply`). See the
[stage reference](../stages/combat.md).

## Exit status

- `0` success, including a run where every requested marker was already done
  and skipped.
- `1` a usage error (unrecognized flag, extra positional, missing
  `--demographics`, a `fit`-only option under `apply`, no `--models` under
  `apply`), a fatal demographics-validation failure, a missing priors or
  models directory, a missing model, or any marker failure. Unrecognized
  flags and a missing `--demographics` print the usage text.

`-h`/`--help` exits 0.

## Resumability

Per marker: a marker whose `<marker>_combat.parquet` exists (and, under
`fit`, its `models/<marker>.npz`) in `--output-dir` is skipped, so a re-run after an
interruption processes only the missing markers. `--force` rebuilds
everything.

## Output

Under `--output-dir` (by default `.combat/` or `<build>_combat/`, beside `--matrices`):

| File | Content |
| --- | --- |
| `models/<marker>.npz` | `fit` only: the model of each marker; see [File formats](../file_formats.md#combat-models) |
| `matrices/<marker>_combat.parquet`, `matrices/ids_<marker>_combat.txt` | the harmonized matrix and its rows |
| `demographics_combat.tsv` | your table with `batch` collapsed to `combat_ukb`; written once per run |
| `source.txt` | the matrix build this output came from; a run on another build is refused |
| `qc/stats.tsv` | one row per marker; see [File formats](../file_formats.md#combat-qc-statistics) |
| `qc/stats_by_batch.tsv` | one row per marker and batch |
| `qc/skipped_voxels.png` | the voxels ComBat did not correct, and why: one row per marker, one column for all batches and one per batch |
| `qc/{prepost_by_batch,age_prepost,batch_var_reduction}.png` | before and after correction, one row per marker |
| `qc/.markers/` | each marker's QC data, from which the tables and images are built |

The `qc/` files are written under `fit` only. The tables and images
include every marker in `qc/.markers/`, also markers harmonized in
earlier runs. The images are best-effort: a failure prints a warning and
the run continues.

`apply` estimates nothing and writes no QC. It removes the `.markers/` data
of the markers it harmonizes, then rebuilds the tables and images from the
markers left, or removes them when none are left. The terminal shows a
summary per marker: scans harmonized, scans per batch, scans left out,
voxels harmonized, voxels not harmonized, and voxels where a batch keeps
its uncorrected values.

The wrapper's output goes to `logs/c01_apply_combat.log`; each
marker's output goes to `logs/c01_apply_combat_<marker>.log`. Both are in
`--output-dir`.
The terminal shows only the step lines, plus the end of the log on a failure.

## Examples

Fit on a cohort and harmonize it:

```bash
voxnorm combat --demographics demographics.tsv \
  --matrices .matrices --marker FA --marker MD --jobs 2
```

Harmonize new scans from the same batches with those models:

```bash
voxnorm combat --mode apply --demographics new_demographics.tsv \
  --matrices new/.matrices --models .combat/models
```
