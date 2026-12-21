# Quality checks

The inventory of automatic quality checks, their status vocabulary and the
`checks.tsv` layout. What to do with a flagged run is in
[How to review a run's QC](../howto/qc-review.md); why quality checks never
block and how the thresholds were chosen is in
[Quality checks and thresholds](../explanation/quality-and-thresholds.md).
Threshold values are knobs and live in
[Configuration](configuration.md#quality-check-thresholds).

## Status vocabulary

| status | meaning |
|---|---|
| `PASS` | value inside the expected range, or file present |
| `WARN` | value outside the range, or a data-adequacy condition (a missing shell) |
| `FAIL` | an expected file is absent or empty |
| `SKIP` | the check does not apply (no FA in `--t1-only` mode, `eddy_quad` did not run) |
| `UNKNOWN` | the probe could not read a value |

`WARN` and `UNKNOWN` never stop a run. A `FAIL` on an expected output means
the blocking gate should already have caught it before the report was
written.

## The check inventory

| stage | check | expectation |
|---|---|---|
| a01 | `brain_volume_cc` | within [{envvar}`NM_QC_BRAIN_VOL_MIN_CC`, {envvar}`NM_QC_BRAIN_VOL_MAX_CC`], default 700–2200 cc; an empty mask reads 0 |
| a01 | `synthseg_qc_min` | the lowest of SynthSeg's own `--qc` scores ≥ {envvar}`NM_QC_SYNTHSEG_SCORE_MIN`; the message names the structure group |
| a01 | `mask_icv_ratio` | SynthStrip mask volume / SynthSeg total intracranial volume within [{envvar}`NM_QC_MASK_ICV_RATIO_MIN`, {envvar}`NM_QC_MASK_ICV_RATIO_MAX`]; two independent tools disagreeing |
| a02 | `stage` | `SKIP` in T1-only mode |
| a03 | `affine_det` | determinant of the T1 → UKB affine within [{envvar}`NM_QC_AFFINE_DET_MIN`, {envvar}`NM_QC_AFFINE_DET_MAX`]; in intermediate-template mode, of the T1 → intermediate-template affine |
| a04 | `jac_rel_sd` | SD of the relative Jacobian inside the template mask ≤ {envvar}`NM_QC_JAC_SD_MAX`; a diverged warp inflates it |
| a05 | `reg_dice_ukb_template` | Dice between `maps_UKB_mask.nii.gz` and {envvar}`NM_MASK_2MM` ≥ {envvar}`NM_QC_REG_DICE_MIN`; **the primary registration check** |
| a05 | `fa_mean_in_mask`, `md_mean_in_mask`, `icvf_mean_in_mask`, `isovf_mean_in_mask`, `od_mean_in_mask` | each marker's mean inside `maps_UKB_mask.nii.gz` within its band (`NM_QC_<MARKER>_MEAN_MIN`/`_MAX`); one row per marker present |
| d01 | `b0_present` | at least one b0 in the main or reverse series |
| d01 | `reverse_grid` | topup route: the reverse b0 reached the main series' grid voxel for voxel, or resampled through the affines (value: the affines' largest offset, mm). `WARN` when the reverse series' axes turn against the main series'; `SKIP` on the synb0 route or when no b0 was found; `UNKNOWN` if the record cannot be read |
| d02 | `synb0_registration_dice`, `field_qc_image` | `synb0` route (SKIP on the `topup` route): the port's registration check is at least {envvar}`NM_QC_SYNB0_DICE_MIN`; `qc/dwi/field.png` rendered |
| d03 | `eddy_mot_abs`, `eddy_mot_rel`, `eddy_outliers` | `eddy_quad`'s motion (mm) and outlier (%) statistics below their thresholds; `SKIP` if `eddy_quad` did not run |
| d04 | `dwi_shell_present` | at least one diffusion-weighted shell |
| d05 | `noddi_shell_coverage` | at least one shell near {envvar}`NM_DWI_NODDI_SHELLS` has `--min-shell-dirs` directions |

The Dice check is the main answer to "a failed nonlinear registration
produces valid-looking, silently wrong output". Both volumes are already on
the identical 2 mm grid, so it costs about a second.

Step 1 checks only values that can tell a good run from a bad one. Whether
a stage wrote its files is the output gate's job, so stages a02 and a06
have no value checks; a02 records a `SKIP` row only when it was skipped on
purpose (`--t1-only`). The markers are checked by their mean, not their
extremes: stage a05 resamples with a fourth-order B-spline, which overshoots
at tissue edges, so a good FA map reaches about −0.1 and 1.1.

## `qc/<pipeline>/checks.tsv`

Headered, one row per check, deduplicated on `(stage, check)` keeping the
last occurrence so a resumed run's re-check supersedes the original:

| column | content |
|---|---|
| `stage` | `a01`–`a06` or `d01`–`d05` |
| `check` | check name from the inventory above |
| `status` | `PASS`, `WARN`, `FAIL`, `SKIP`, `UNKNOWN` |
| `value` | the measured value, if any |
| `threshold` | the expectation, e.g. `[700, 2200]` or `exists` |
| `file` | the file probed |
| `message` | free text, tabs and newlines stripped |

## Cohort QC report

Step 2 (`bin/nm_2_matrices.sh`, stage m02) gathers every manifest row's
`qc/anat/checks.tsv` and `qc/dwi/checks.tsv` into `<output-dir>/qc/`. It
reads the records only; it does not re-run any check.

### `anat_run`

Whether step 1 finished for the session:

| value | meaning |
|---|---|
| `finished` | `logs/.state/done_a06` exists |
| `INCOMPLETE` | an anat `checks.tsv` exists, but step 1 stopped before stage a06 |
| `MISSING` | no anat `checks.tsv` |

The manifest lists a session as soon as stage a05 has written
`maps_UKB_probCSF.nii.gz`, so a run that stopped later in a05 is in the
manifest with some maps missing.

### Flags

A session's flags are its `WARN`, `FAIL` and `UNKNOWN` checks, plus one
flag if `anat_run` is not `finished`. `PASS`, `SKIP` and an absent check are
not flags. A check can be absent for a valid reason: a `--t1-only` session
has no DWI checks.

### `qc/qc_checks.tsv`

Headered, one row per check per session, in manifest order:

| column | content |
|---|---|
| `id`, `timepoint` | the manifest row |
| `pipeline` | `anat` or `dwi` |
| `stage`, `check`, `status`, `value`, `threshold`, `message` | as in `checks.tsv` |

### `qc/qc_summary.tsv`

Headered, one row per manifest row, in manifest order:

| column | content |
|---|---|
| `id`, `timepoint` | the manifest row |
| `n_flags` | the number of flags |
| `n_fail`, `n_warn`, `n_unknown` | the number of checks with that status |
| `anat_run` | `finished`, `INCOMPLETE` or `MISSING` |
| `<stage>.<check>` | one column per check found in any session, in stage order: that session's status, empty if absent |

### `qc/qc_heatmap.png`

The summary table as a grid: one row per session, one column per check.
The columns are grouped in facets: Run, T1 (a01), Registration (a02–a04 and
the a05 template Dice), DWI prep (d01–d05) and DWI markers (the a05 means).
Each column label is a short name with the check's threshold, e.g.
`template Dice ≥ 0.90`; where sessions recorded different thresholds, the
most common one. A check the figure does not know goes in an "Other" facet
under its `<stage>.<check>` name. Rows are sorted with the most severe first: sessions with a `FAIL` or an
unfinished run, then by number of flags. A cohort of up to 100 sessions
shows every session; a larger one shows only the flagged sessions, and the
title gives the count of the others. A "step 1 finished" column is shown
only when some session did not finish.

| cell | status |
|---|---|
| white | absent |
| grey | `SKIP` |
| light green | `PASS` |
| amber, `W` | `WARN` |
| orange, `?` | `UNKNOWN` |
| red, `F` | `FAIL` |
| red, `I` | step 1 unfinished |
| red, `M` | no anat QC record |
