# voxnorm build-matrices

The `build-matrices` subcommand of `VoxNorm.sif`. It runs `bin/nm_2_matrices.sh`.

Build the subject × voxel matrices for a cohort from processed subject trees.
See the [user guide](../../howto/build-matrices.md).

```text
voxnorm build-matrices [results_root] [--output-dir DIR] [--manifest PATH] [--cores N] [--force]
```

Runs the manifest builder (m01), the cohort QC report (m02), then the matrix
builder (m03): the completeness check, the tissue-probability matrices and
the marker matrices, in one whole-brain pass.
Matrices are written as parquet. Run with no arguments to print the usage text and
exit 1.

```{program} nm_2_matrices.sh
```

```{option} --output-dir DIR
Default: `<results_root>/.matrices`, beside the subject directories. The
leading dot keeps the manifest scan from reading it as a subject. Everything
is written under `DIR`: `manifest.tsv`,
`manifest_completeness.tsv`, `qc/`, and `matrices/`. With no `results_root`
and no `--output-dir`, `DIR` is the default {envvar}`NM_MATRICES_DIR`
that steps 3 and 4 read. Steps 3 and 4 take `DIR` itself as `--matrices`.
```

```{option} results_root
Positional. The tree step 1 wrote to, scanned as `results_root/<ID>/<TP>/`.
Default: {envvar}`NM_RESULTS_DIR`. With `--manifest`, used only to place
the default `--output-dir`.
```

```{option} --manifest PATH
Use an existing manifest instead of generating one. Headerless, tab-separated
`id`, `timepoint`, `dir`; see [File formats](../file_formats.md#manifest).
```

```{option} --cores N
Number of matrices built at the same time. Default: 1. There are 9 matrices,
so values above 9 change nothing. Each worker needs about 4 GB of memory.
```

```{option} --force
Rebuild matrices that already exist. Without it, any matrix file that is
present is skipped.
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- Whole-brain, single-pass builds only.
- Runs a preflight of stages `m01,m02,m03`.
- Writes the QC report before it builds any matrix, so the report exists
  even if the build stops.
- Stops before building anything if a tissue map is missing; the log lists
  the missing files.
- Must not run concurrently with a step-1 job still writing into the same
  results tree.

## Worker flags

The entry point forwards `--cores` and `--force` to m03 and sets the rest.
The [stage reference](../stages/matrices.md) documents each stage.

## Exit status

- `0` success.
- `1` a zero-argument invocation (prints the usage text), an unrecognized
  flag or extra positional, or any stage failure.

`-h`/`--help` exits 0.

## Resumability

The build skips any matrix file that already exists, so a re-run
after an interruption rebuilds only what did not finish; `--force` rebuilds
everything. Each matrix is written to `<name>.parquet.partial` and renamed
when complete, so an interrupted build leaves no file that the skip check
would accept.

## Output

```text
DIR/
├── manifest.tsv                      unless --manifest was given
├── manifest_completeness.tsv
├── qc/qc_checks.tsv, qc_summary.tsv, qc_heatmap.png   every session's QC checks
├── matrices/<name>.parquet, ids_<name>.txt   for probCSF probWM FA MD ICVF ISOVF OD jacobians_abs jacobians_rel
└── logs/<step>.log                   each step's tool output (m01_build_manifest, m02_collect_qc, m03_build_matrices)
```

The terminal shows only the step lines. On a failure it also shows the end
of that step's log.

## Example

```bash
voxnorm build-matrices results/                       # writes results/.matrices/
```
