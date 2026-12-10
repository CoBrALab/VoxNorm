# How to build the cohort matrices

Step 2, `voxnorm build-matrices`, collects every processed
subject/timepoint into subject × voxel matrices, one per marker, ready for
harmonization and normative modelling.

```bash
voxnorm build-matrices results/ [--output-dir DIR] \
  [--manifest manifest.tsv] [--cores N] [--force]
```

Full option list:
[voxnorm build-matrices](../reference/cli/nm_2_matrices.md).

Three stages run in order:

| stage | script | what it does |
|---|---|---|
| m01 | `m01_build_manifest.sh` | scan `results_root/<ID>/<TP>/` into `manifest.tsv` |
| m02 | `m02_collect_qc.py` | gather every session's quality checks into `qc/`: tables and a heatmap ([review them](qc-review.md#review-a-cohort)) |
| m03 | `m03_build_matrices.py` | check every input file, write `manifest_completeness.tsv`, then build the tissue matrices and one matrix per marker, all in `matrices/` |

The positional `results_root` (here `results/`) is the tree step 1 wrote
to. In the container, always give it: the default,
{envvar}`NM_RESULTS_DIR`, is inside the image. Everything is written under
`--output-dir`, which defaults to `<results_root>/.matrices`, beside the
subject directories. `--cores N` builds N of the 9 matrices at the same time
(default 1). Each worker needs about 4 GB of memory, so on a SLURM
allocation pass the smaller of your CPU count and your memory in GB / 4.

## The manifest

`manifest.tsv` is a headerless, tab-separated file with three columns:
`id`, `timepoint`, `dir`, where `dir` is the subject/timepoint root (the
directory containing `anat/`). The generated one only includes
directories where `anat/maps_ukb_space/maps_UKB_probCSF.nii.gz` exists.

The format is deliberately trivial so you can hand-write one if your
processed output lives somewhere else; pass it with `--manifest` and the
manifest stage is skipped. Nothing downstream cares how it was produced. Use
absolute paths in the `dir` column: the value is stored verbatim, and a
relative path only resolves from the directory it was written in.

## One fixed voxel mask

Every subject's row is indexed against one shared mask,
`templates/tissue/Mask_2mm_dil2.nii.gz` (a dilated UK Biobank template mask),
not the subject's own `maps_UKB_mask.nii.gz`. The voxel-index table
(`templates/UKB/mask_2mm_voxel_index.parquet`) fixes which voxel each column
is. This is what makes column *i* the same physical voxel for every subject
and every marker, and step 4 uses the same table to scatter z-scores back
into volumes, so the matrices and the table must never drift apart. Why one shared mask rather than the
subject's own: [matrix conventions](../explanation/matrix-conventions.md).

## What the matrices contain

```text
<output-dir>/
├── manifest.tsv, manifest_completeness.tsv
├── qc/                                  cohort QC tables and heatmap
└── matrices/
    ├── {FA,MD,ICVF,ISOVF,OD,jacobians_abs,jacobians_rel}.parquet
    ├── probCSF.parquet, probWM.parquet  SynthSeg probabilities: step 4's covariates
    └── ids_<name>.txt                   one per matrix, two columns: id, timepoint
```

Matrices are parquet files, one row per manifest row and one column per
masked voxel. The `ids_*.txt` file next to each carries the row order. The
[file formats reference](../reference/file_formats.md#matrices-and-ids-files)
gives the column names, types and how to read them in Python and R. Longitudinal data is combined into a single file per marker; filter
the ids file yourself for whatever subset a task needs.

A subject missing a marker's `maps_UKB_*.nii.gz` (because the flag was never
given at step 1, or because step 0 found no usable shell) gets a row of
zeros and a warning, not a crash. **Zero means missing** throughout VoxNorm:
steps 3 and 4 map exact zeros to "no data" before modelling.

`manifest_completeness.tsv` makes those gaps visible before any matrix is
built: one 1/0 column per matrix. `MD`, `ICVF`, `ISOVF` and `OD` are only
produced when the matching step-1 flag was given, and `FA` is absent for
`--t1-only` subjects, so a 0 there is often expected. The tissue maps are
stricter: if any subject lacks `maps_UKB_probCSF.nii.gz` or
`maps_UKB_probWM.nii.gz`, the build stops before it reads a single map,
since every finished step-1 subject has both. The log lists the missing
files.

## Resuming a build

A build skips any matrix whose output already exists, so re-running after an
interruption only rebuilds what did not finish. A matrix is written to
`<name>.parquet.partial` and renamed only when it is complete, so an
interrupted build never leaves a file that looks finished. `--force`
rebuilds everything.

To build matrices for processed output that is not laid out as
`results_root/<ID>/<TP>/`, write a manifest by hand (see
[The manifest](#the-manifest)) and pass it with `--manifest`.
