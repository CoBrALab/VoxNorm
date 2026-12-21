# BIDS input rules

The rules `--bids` mode follows to find a session's inputs in a
[BIDS](https://bids-specification.readthedocs.io/) dataset. Steps 0 and 1
and the input lister all use the same rules, in
`src/lib/nm_bids.py`. To run a dataset, see
[How to run from a BIDS dataset](../howto/bids.md).

`--bids` fills only the flags you did not pass. An explicit flag always
overrides the dataset. After the inputs are found, a run is the same as a
flag-mode run with those values.

## Dataset and labels

- The dataset root must contain `dataset_description.json`.
- `--id` is the subject label and `--timepoint` the session label. Both are
  letters and digits only. The `sub-` and `ses-` prefixes are optional.
- The session folder is `sub-<id>/ses-<timepoint>/`.
- A subject with no `ses-` folders has one session, with the label `1`. Its
  files are read from `sub-<id>/`, and `--timepoint` must be `1`. The output
  folder is `<out>/sub-<id>/ses-1/`.

## Diffusion series

VoxNorm reads `dwi/*_dwi.nii` and `dwi/*_dwi.nii.gz`. Filename entities
(`dir-`, `acq-`, `run-`) are not interpreted.

| `dwi/` contains | main series | reverse series | route |
|---|---|---|---|
| one series, and one `fmap/*_epi` fieldmap for it with the opposite phase-encoding direction | that series | the fieldmap | `topup` |
| one series, and no such fieldmap | that series | none | `synb0` (Synb0-DisCo) |
| two series with opposite phase-encoding directions | the one with more volumes | the other one | `topup` |
| anything else | none: the run stops | | |

- The volume count is the number of entries in the series' `.bval`.
- With an explicit `--dwi`, no series is selected from the dataset. The
  reverse series is then only what `--dwi-rev` gives.
- `--no-rev` ignores the reverse series. The route is then `synb0`.
- A fieldmap is for a series when its sidecar's `IntendedFor` names the
  series: as a path relative to the subject folder
  (`dwi/sub-01_dwi.nii.gz`, `ses-1/dwi/...`) or as a `bids::` URI relative
  to the dataset root. Fieldmaps with the same direction as the series are
  not used.
- A fieldmap reverse scan is b0-only. It has no `.bval` or `.bvec`, and step
  0 uses its first volume.
- When `dwi/` has two series, `fmap/` is not read. When `fmap/*_epi` files
  exist, the run prints a note.

## Sidecar metadata

Metadata follows the BIDS inheritance principle. A JSON file applies to an
image when it is in the image's folder or a parent folder up to the dataset
root, has the same suffix (`dwi`), and has entities that are a subset of the
image's entities. A deeper file overrides a shallower one. `.bval` and
`.bvec` follow the same rule; the deepest file applies.

| flag | sidecar field | when the field is absent |
|---|---|---|
| `--pe-dir`, `--pe-dir-rev` | `PhaseEncodingDirection` | the run stops |
| `--readout-time`, `--readout-time-rev` | `TotalReadoutTime` | {envvar}`NM_DWI_READOUT_TIME` (0.06325 s), with a warning |

`PhaseEncodingDirection` maps to `--pe-dir` with a fixed table: `j` → `PA`,
`j-` → `AP`, `i` → `LR`, `i-` → `RL`, `k` → `IS`, `k-` → `SI`. A
`PhaseEncodingAxis` without a polarity is not enough. `BidsGuess` is never
read.

## Anatomical images

| flag | file | required by |
|---|---|---|
| `--t1` | `anat/*_T1w.nii[.gz]` | step 1; step 0 on the `synb0` route |

More than one file for an image stops the run, unless that flag is passed
explicitly.

## Diffusion maps for step 1

Step 1 reads the maps step 0 wrote for the same session, under `--dwi-out`
(default: `--out`):

| flag | file under `<dwi-out>/sub-<id>/ses-<timepoint>/` | |
|---|---|---|
| `--fa` | `dwi/dti/dti_FA.nii.gz` | required |
| `--md` | `dwi/dti/dti_MD.nii.gz` | optional |
| `--icvf`, `--isovf`, `--od` | `dwi/noddi/noddi_{ICVF,ISOVF,OD}.nii.gz` | optional |

The maps are found again on every run.

## Conditions that stop a run

Each stops the run before any processing, with a message that names the
flag to pass. The input lister reports the same text in its `issue` column.

| condition | flag that overrides it |
|---|---|
| no `PhaseEncodingDirection`, or a `PhaseEncodingAxis` only | `--pe-dir`, `--pe-dir-rev` |
| two series with the same direction | `--dwi`, `--dwi-rev` |
| two opposite series with the same number of volumes | `--dwi`, `--dwi-rev` |
| more than two series | `--dwi`, `--dwi-rev` |
| more than one opposite fieldmap for the series | `--dwi`, `--dwi-rev` |
| a fieldmap for the series, and no `PhaseEncodingDirection` on the series or the fieldmap | `--dwi`, `--dwi-rev`, `--pe-dir`, `--pe-dir-rev` |
| a subject with no `ses-` folders, and `--timepoint` is not `1` | none |
| more than one `T1w` | `--t1` |
| `synb0` route without a `T1w` | `--t1` |
| step 1 without `dti_FA.nii.gz` under `--dwi-out` | `--fa` |

## What a `--bids` run writes

- The session's output folder is `<out>/sub-<id>/ses-<timepoint>/`.
- The resolved inputs are printed at the start of the run and appended to
  [`logs/bids_resolution.tsv`](file_formats.md#logsbids_resolutiontsv).
- `<out>/dataset_description.json` is written once and never overwritten. It
  marks `<out>` as a BIDS derivatives dataset. See
  [File formats](file_formats.md#outdataset_descriptionjson).
- Nothing is written to the BIDS dataset.
