# Naming

## The `nm` prefix

Names inside VoxNorm start with `nm` (normative modelling): the entry
points (`nm_*.sh`), the configuration variables (`NM_*`), the model store
format (`nmzarr`) and the priors image (`nm_priors.sqfs`). The repository
and the code image use the project name: `VoxNorm`, `VoxNorm.sif`.

## Keys

Every pipeline has one short name, its *key*. The key names the scripts
folder, the results folder, the QC folder and the log folder of that
pipeline. The first letter of the key starts every stage id.

## Pipelines

| step | key | stage ids | subcommand | entry point | scripts | per-session output |
|---|---|---|---|---|---|---|
| 0 | `dwi` | `d01`–`d05` | `dwi` | `bin/nm_0_dwi.sh` | `src/dwi/` | `dwi/`, `qc/dwi/`, `logs/dwi/` |
| 1 | `anat` | `a01`–`a06` | `anat` | `bin/nm_1_anat.sh` | `src/anat/` | `anat/`, `qc/anat/`, `logs/anat/` |
| 2 | `matrices` | `m01`–`m03` | `build-matrices` | `bin/nm_2_matrices.sh` | `src/matrices/` | none (whole cohort) |
| 3 | `combat` | `c01` | `combat` | `bin/nm_3_combat.sh` | `src/combat/` | none (whole cohort) |
| 4 | `normative` | `n01`, `n02` | `normative` | `bin/nm_4_normative.sh` | `src/normative/` | `maps_deviations/` |

Step 3 writes all its output, QC included, to its own folder beside step
2's output folder: `.combat/` for `.matrices`, `<build>_combat/` for a build
with another name. Its QC is in `qc/` of that folder. Step 4 writes its
QC to `nm_results/qc/normative/`.

The subcommand is the container's name for the entry point
(`voxnorm <subcommand>`). Helper entry points have no step number:
`nm_preflight.sh` (`preflight`), `nm_list_inputs.sh` (`list-inputs`) and
`nm_prep_intermediate_template.sh` (`prep-intermediate-template`).
`nm_config.sh` and `nm_dependencies.sh` are sourced, not run.

Shared shell and Python libraries are in `src/lib/`.

## Stage ids

A stage id is the key's first letter followed by two digits: `a04`, `d03`,
`m01`. The number gives the run order inside the pipeline.

The same id appears in these places:

| place | form | example |
|---|---|---|
| stage script | `<id>_<verb>_<object>.sh` | `src/anat/a03_register_multispectral.sh` |
| stage log | `logs/<key>/<id>_<verb>_<object>.log` | `logs/anat/a03_register_multispectral.log` |
| done-marker | `logs/.state/done_<id>` | `logs/.state/done_a04` |
| `stage` column of `checks.tsv` | `<id>` | `a04` |
| preflight token | `<id>` | `--stages a04` |

## Script names

| kind | form | example |
|---|---|---|
| stage script | `<id>_<verb>_<object>.sh` | `d05_fit_noddi.sh` |
| worker called by a stage script | the stage script's name, other extension | `d05_fit_noddi.py`, `n02_zscore_volumes.py` |
| self-test of a worker | `<worker>_selftest.py` | `c01_apply_combat_selftest.py` |
| helper used by several stages | `<key>_<what>`, no id | `dwi_render_qc.py` |
| helper outside the stage order | descriptive name, no id | `list_inputs.sh`, `reg_intermediate_template_to_ukb.sh` |

The stage id, the log name and the done-marker follow the script name:
`a01_preprocess_t1.sh` → `a01`, `logs/anat/a01_preprocess_t1.log`,
`logs/.state/done_a01`.

## Per-session logs

```text
<OUT>/<ID>/<TP>/logs/
├── inputs.tsv            every input file a run used (path, size, checksum)
├── bids_resolution.tsv   how --bids found each input (--bids runs only)
├── dwi/                  one log per d stage
├── anat/                 one log per a stage
└── .state/               done_<id> markers, qc_dwi.tsv and qc_anat.tsv
```

The files in `.state/` are for the pipeline, not for people.
`qc_<key>.tsv` is the QC worklog; the readable QC report is
`qc/<key>/report.txt`. The full per-session tree is in
[File formats](file_formats.md#per-subject-tree).

## Preflight tokens outside the stage ids

| token | needed by |
|---|---|
| `list_inputs` | `src/matrices/list_inputs.sh` |
| `prep_it` | `bin/nm_prep_intermediate_template.sh` |
| `all` | every stage |
