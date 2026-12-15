# ComBat stage (c01)

The scripts behind `bin/nm_3_combat.sh`, in `src/combat/`.
The wrapper takes the entry point's flags (`--matrices` is step 2's output
folder). The Python worker below takes `--matrices-dir` (that folder's
`matrices/`) for its inputs and `--output-dir` for its outputs.

```{describe} c01_apply_combat.sh --demographics PATH [--mode fit|apply] [--marker NAME ...] [--matrices DIR] [--models DIR] [--output-dir DIR] [--priors DIR] [--min-per-batch-hc N] [--eb-iter N] [--eb-tol X] [--hc-one-per-subject oldest|youngest] [--jobs N] [--force]

:Requires: step-2 matrices and ids files; under `fit` the ComBat priors, under `apply` the models
:Tools: the ComBat Python environment ({envvar}`NM_COMBAT_VENV`)
:Writes: under `--output-dir` (default beside `--matrices`: `.combat/` for a build named `.matrices`, else `<build>_combat/`): `source.txt` (the matrix build); `models/<marker>.npz` under `fit`; `matrices/<marker>_combat.parquet`, `matrices/ids_<marker>_combat.txt`; `qc/` under `fit` only (two tables and four images, one row per marker; each marker's QC data in `qc/.markers/`); `demographics_combat.tsv` (from the first marker started); and `logs/c01_apply_combat_<marker>.log`
:QC checks: none

Same options and defaults as the entry point. Refuses a `fit`-only option
under `apply`. Runs one Python process per
marker, at most `--jobs` at a time (default 1), each with its own log. It
skips a marker whose harmonized matrix (and, under `fit`, model) exists
unless `--force`. When all
markers end, it runs the worker with `--combine` to write the QC tables
and images. If a marker fails, the
wrapper prints the end of that marker's log, waits for the others, and
exits with an error. Never submits jobs.
```

## c01_apply_combat.py

The Python worker, run inside the ComBat environment once per marker.
The wrapper fills in the defaults below.

| Path | Value |
| --- | --- |
| input matrix and ids | `<matrices-dir>/<marker>.parquet`, `<matrices-dir>/ids_<marker>.txt` |
| output matrix and ids | `<output-dir>/matrices/<marker>_combat.parquet`, `<output-dir>/matrices/ids_<marker>_combat.txt` |
| QC folder | `<output-dir>/qc/` |
| model | `<models-out>/<marker>.npz` (`fit`, written; the wrapper gives `<output-dir>/models`), `<models>/<marker>.npz` (`apply`, read) |

```{program} c01_apply_combat.py
```

```{option} --mode {fit,apply}
Default `fit`: estimate, save the model, correct. `apply`: load the model,
correct.
```

```{option} --marker NAME
Required unless `--combine`. Marker name, used for file naming and to pick
`prior_<marker>_c*.json` or `<marker>.npz`.
```

```{option} --matrices-dir DIR
Required unless `--combine`. The folder holding `<marker>.parquet` (step
2's `matrices/`). Its parent must hold `qc/qc_summary.tsv` and
`manifest_completeness.tsv`.
```

```{option} --output-dir DIR
Required unless `--combine`. The step's output folder. The worker writes
the harmonized matrix and ids to its `matrices/`, and under `fit` its QC
data to `qc/.markers/`.
```

```{option} --priors-dir DIR
Required by `fit`. Directory of `prior_<marker>_c<N>.json` files, concatenated in
numeric chunk order into whole-brain arrays.
```

```{option} --models-out DIR
Required by `fit`. Where to write `<marker>.npz`; see
[File formats](../file_formats.md#combat-models).
```

```{option} --models DIR
Required by `apply`. Where to read `<marker>.npz`. A model saved for another
marker, or in another format version, is refused.
```

```{option} --demographics PATH
Required unless `--combine`. See [File formats](../file_formats.md#demographics-table).
```

```{option} --demographics-out PATH
If given, also write the batch-collapsed demographics table here.
```

```{option} --min-per-batch-hc N
`fit`. Default 5. A batch level with fewer adaptation rows is left out.
```

```{option} --eb-iter N
`fit`. Default 100.
```

```{option} --eb-tol X
`fit`. Default 1e-4.
```

```{option} --hc-one-per-subject {oldest,youngest}
`fit`. Keep one adaptation scan per `id`: the oldest or the youngest.
```

```{option} --combine QC_DIR
Do not harmonize. Read every marker's QC data in `QC_DIR/.markers/` and
write `QC_DIR/stats.tsv`, `QC_DIR/stats_by_batch.tsv` and the four images,
one row per marker. Per-marker QC files of earlier versions in `QC_DIR` are
removed. The wrapper runs this once after all markers.
```

```{option} --voxel-index PATH
With `--combine`. Default {envvar}`NM_MASK_2MM_VOXEL_INDEX`. Maps each
matrix column to a voxel, for `skipped_voxels.png`.
```

```{option} --template PATH
With `--combine`. Default {envvar}`NM_UKB_T1_2MM`. The background of
`skipped_voxels.png`.
```

### Behaviour

- Exact zeros in the input matrix are treated as missing (NaN) before
  harmonization, matching VoxNorm's missing-value convention.
- Voxels with no prior, or whose batch has too few controls at that voxel,
  are left unharmonized and counted in the QC table.
- The empirical-Bayes hyperparameters are pooled across every voxel in the
  run.
- `fit` writes the model before it corrects the matrix, to a temporary name
  that it renames when complete.
- `apply` leaves out the rows of a batch the model was not fit on, and
  corrects each other row from its own `age`, `sex` and `batch` only.
- Every validation failure exits with a message naming the offending rows
  or columns; there are no silent drops.
- The input matrix is read as 32-bit floats, and the statistics are
  computed in blocks of voxels, so a marker needs about 3 GB of memory.
- A marker run writes its statistics and image data to
  `<output-dir>/qc/.markers/`, not images. The images are best-effort: a failure
  prints a warning and the run continues.
- The scale check prints a warning and continues; see the
  [user guide](../../howto/harmonize-combat.md#scale-check).

## c01_apply_combat_selftest.py

Checks the vectorized implementation against an independent per-voxel port
of the reference algorithm on synthetic data, and exercises the plotting
path. It also runs `fit` and then `apply` end to end on a synthetic build,
and checks that `apply` reproduces the fit's output row for row. Needs only the ComBat environment, no priors:

```bash
apptainer exec --cleanenv container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python /opt/VoxNorm/src/combat/c01_apply_combat_selftest.py
```

Prints `ALL CHECKS PASSED` and exits 0 on success.
