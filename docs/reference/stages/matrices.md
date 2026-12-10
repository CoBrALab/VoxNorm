# Matrix-building stages (m01–m03)

The scripts `bin/nm_2_matrices.sh` runs, plus the input lister. All live in
`src/matrices/`. `m01_build_manifest.sh` sets up its own environment and
can run alone; `m02_collect_qc.py` and `m03_build_matrices.py` take every
path as an argument and run in the DWI Python environment that
`nm_2_matrices.sh` activates.

Every matrix is a parquet file: one row per manifest row, one column per
voxel of {envvar}`NM_MASK_2MM_DIL2`, columns named `C0` … `C304326`.
Column `j` is the voxel at row `j` of the voxel-index table
({envvar}`NM_MASK_2MM_VOXEL_INDEX`). The row identities are in a separate
`ids_<name>.txt`. The
[file formats reference](../file_formats.md#matrices-and-ids-files) gives the
full layout.

```{describe} list_inputs.sh --bids DIR [--out PATH] [--results DIR --joblist-dwi FILE --joblist-anat FILE [--intermediate-template DIR]]
list_inputs.sh --cohort DIR [--out PATH] [--t1-name NAME] [--dwi-name NAME]

:Requires: a BIDS dataset, or a flat cohort directory of `<ID>_<TIMEPOINT>/` subdirectories
:Tools: `python3` (`--bids` only)
:Writes: the output TSV (default `./inputs.tsv` with `--bids`, `<cohort>/inputs.tsv` with `--cohort`); the joblists, when asked
:QC checks: none

With `--bids`, finds each session's inputs with `src/lib/nm_bids.py`,
the same code steps 0 and 1 use. The implementation behind
[voxnorm list-inputs](../cli/nm_list_inputs.md), which `exec`s it
with all arguments passed through. A diagnostic over raw inputs, outside the
results-tree chain, so it has no stage number.
```

```{describe} m01_build_manifest.sh [results_root] > manifest.tsv

:Requires: a results tree laid out as `results_root/<ID>/<TP>/anat/maps_ukb_space/`
:Tools: none
:Writes: to stdout, headerless `id`, `timepoint`, `dir` rows, one per timepoint directory that contains `maps_UKB_probCSF.nii.gz`
:QC checks: none

`results_root` defaults to {envvar}`NM_RESULTS_DIR`. The `dir` column
is the timepoint root, not the maps subdirectory: step 4 needs the sibling
`anat/registration/` and `anat/t1/` too. Pass an absolute `results_root`,
since `dir` is stored verbatim. Hand-writing a manifest in the same format
is fully supported.
```

```{describe} python m02_collect_qc.py <manifest.tsv> --output-dir DIR

:Requires: a manifest
:Tools: the DWI Python environment ({envvar}`NM_DWI_VENV`: `matplotlib`)
:Writes: `DIR/qc/qc_checks.tsv`, `DIR/qc/qc_summary.tsv`, `DIR/qc/qc_heatmap.png`
:QC checks: none of its own; it gathers steps 0 and 1's

For each manifest row, reads `<dir>/qc/anat/checks.tsv` and, if present,
`<dir>/qc/dwi/checks.tsv`, and looks for `<dir>/logs/.state/done_a06`. The
[quality checks reference](../quality-checks.md#cohort-qc-report) describes
the three outputs.
```

```{describe} python m03_build_matrices.py <manifest.tsv> --output-dir DIR --voxel-index <voxel_index.parquet> --maps-subdir <subdir> --markers NAME... [--cores N] [--force]

:Requires: a manifest
:Tools: the DWI Python environment ({envvar}`NM_DWI_VENV`: `nibabel`, `pyarrow`); the voxel-index table {envvar}`NM_MASK_2MM_VOXEL_INDEX`
:Writes: `DIR/manifest_completeness.tsv`; `DIR/matrices/<name>.parquet` and `ids_<name>.txt` for `probCSF`, `probWM` and each `--markers` name
:QC checks: none

Builds the two SynthSeg tissue matrices (step 4's covariates) and one matrix
per marker. `nm_2_matrices.sh` passes `--markers` from
`NM_MARKER_NAMES` and `NM_DBM_MARKERS` (`bin/nm_config.sh`), and
`--maps-subdir anat/maps_ukb_space`. Each matrix reads one file per
manifest row:

| matrix | file | if missing |
|---|---|---|
| `probCSF`, `probWM` | `maps_UKB_probCSF.nii.gz`, `maps_UKB_probWM.nii.gz` | stops the build |
| `FA`, `MD` | `maps_UKB_dti_FA.nii.gz`, `maps_UKB_dti_MD.nii.gz` | row of zeros, warning |
| `ICVF`, `ISOVF`, `OD` | `maps_UKB_noddi_ICVF.nii.gz`, `…_ISOVF…`, `…_OD…` | row of zeros, warning |
| `jacobians_abs`, `jacobians_rel` | `maps_UKB_jacobians_abs.nii.gz`, `…_rel…` | row of zeros, warning |

In order, the script:

1. Checks that every file exists, before it reads any. It writes
   `manifest_completeness.tsv`: `id`, `timepoint`, then one 1/0 column per
   matrix, in the table's order.
2. Stops with exit status 1, and builds nothing, if a tissue map is
   missing, or if an ISOVF map is present without the FA map of the same
   row.
3. Builds each matrix that does not exist yet (all of them with
   `--force`). `--cores N` builds N matrices at the same time (default 1).
   Each worker needs about 4 GB.

ISOVF is set to 0 wherever the same row's FA map is exactly 0, so that
voxels outside the DWI field of view are exact zeros rather than
interpolated near-zeros.
```
