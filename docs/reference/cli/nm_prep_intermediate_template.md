# voxnorm prep-intermediate-template

The `prep-intermediate-template` subcommand of `VoxNorm.sif`. It runs `bin/nm_prep_intermediate_template.sh`.

Build an intermediate template directory from a T1 template, once. The
script registers the T1 to the UK Biobank T1 template and brings the UKB FA
(and the UKB brain mask, if no mask is given) into the template's space.
Step 1 then takes the directory with `--intermediate-template`. Step 1 only
reads the directory and never builds it.

```text
voxnorm prep-intermediate-template --t1 <path> --out <dir> \
    [--name <label>] [--mask <path>] [--force]
```

```{program} nm_prep_intermediate_template.sh
```

```{option} --t1 <path>
The template's T1, `.nii` or `.nii.gz`. Required.
```

```{option} --out <dir>
The parent directory. The script writes `<dir>/tpl-<label>/` and creates
`<dir>` if it does not exist. Required.
```

```{option} --name <label>
The template label: letters and digits only. Default: the `--t1` file name
without its extension, with every other character removed
(`study_template.nii.gz` → `studytemplate`).
```

```{option} --mask <path>
The template's brain mask, on the same voxel grid as `--t1`, `.nii` or
`.nii.gz`. When given, it is the moving mask of the registration
and is stored as the template mask. Default: no moving mask, and the UKB
mask brought into template space is stored instead.
```

```{option} --force
Rebuild, even if the directory was already built.
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- Checks the `prep_it` stage dependencies, then that `--t1` (and `--mask`)
  exist and have a supported extension.
- Copies the inputs into the template directory, gzipping a `.nii`. The
  voxel data and header are not changed. Every output is NIfTI.
- Registers the T1 to {envvar}`NM_UKB_T1` with
  Greedy (affine + deformable, T1 only, local NCC radius 2x2x2), with
  {envvar}`NM_UKB_MASK` as the fixed mask. The cost is about one
  subject's stage a03.
- Resamples {envvar}`NM_UKB_FA` (linear) and, without `--mask`,
  {envvar}`NM_UKB_MASK` (nearest label) into template space through the
  inverse transform.
- Holds a `flock` on `tpl-<label>/.build.lock` for up to an hour, so two
  prep runs on one directory queue instead of racing.

## Re-runs

`template_description.json` is written last and marks a finished build. It
records the sha256 of `--t1` and `--mask`.

| state of `tpl-<label>/` | without `--force` | with `--force` |
|---|---|---|
| no `template_description.json` (new, or an unfinished build) | build | build |
| finished, same `--t1` and `--mask` | no-op, exit 0 | rebuild |
| finished, different `--t1` or `--mask` | error, exit 1 | rebuild |

A build clears everything in `tpl-<label>/` except `logs/` and the lock file.

## Exit status

- `0` the directory is finished, including the no-op.
- `1` a usage error (no arguments, an unrecognised flag, a missing `--t1` or
  `--out`, an invalid `--name`, an unsupported extension, an unreadable file),
  a failed preflight, a mask not on the T1 grid, a finished directory built
  from different inputs, or a failed registration. Usage errors print the
  usage text.

`-h`/`--help` exits 0.

## Output

`<out>/tpl-<label>/`. The names follow the
[TemplateFlow](https://www.templateflow.org/) layout and BIDS entities.

| file | content |
|---|---|
| `template_description.json` | label, source paths and sha256, mask source, UKB files used, build date, VoxNorm version |
| `tpl-<label>_T1w.nii.gz` | the `--t1` image |
| `tpl-<label>_FA.nii.gz` | UKB FA in template space |
| `tpl-<label>_desc-brain_mask.nii.gz` | `--mask`, or the UKB mask in template space |
| `tpl-<label>_from-<label>_to-UKB_0GenericAffine.mat` | affine, template → UKB |
| `tpl-<label>_from-<label>_to-UKB_1Warp.nii.gz` | nonlinear forward |
| `tpl-<label>_from-<label>_to-UKB_1InverseWarp.nii.gz` | nonlinear inverse |
| `qc/qc_template_build_report.txt` | affine determinant; mask Dice in UKB space |
| `qc/tpl-<label>_space-UKB_T1w.nii.gz` | the template T1 resampled into UKB space (linear), on the {envvar}`NM_UKB_T1` grid |
| `qc/tpl-<label>_space-UKB_desc-brain_mask.nii.gz` | the template mask resampled into UKB space (nearest label) |
| `logs/build.log` | the full tool output (kept across `--force` rebuilds) |

With `--mask`, the report's Dice compares the template mask in UKB space with
the UKB mask. Without `--mask`, the template mask is itself the UKB mask
brought into template space, so the Dice measures the round trip through the
forward and inverse transforms.

To see the overlap, overlay `qc/tpl-<label>_space-UKB_T1w.nii.gz` on
{envvar}`NM_UKB_T1` in a NIfTI viewer, for example
`fsleyes templates/UKB/UKB_template_T1.nii.gz qc/tpl-<label>_space-UKB_T1w.nii.gz`.

## Example

```bash
voxnorm prep-intermediate-template \
  --t1 templates/study/study_T1.nii.gz --out derivatives/templates --name study
voxnorm anat --bids bids/ --id 01 --timepoint 01 --out results/ \
  --intermediate-template derivatives/templates/tpl-study
```
