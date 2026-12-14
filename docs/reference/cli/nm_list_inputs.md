# voxnorm list-inputs

The `list-inputs` subcommand of `VoxNorm.sif`. It runs `bin/nm_list_inputs.sh`.

Scan a BIDS dataset (or a flat cohort directory) of raw inputs and report,
per subject/session, what steps 0 and 1 would use and whether they can run.
In BIDS mode it also writes the joblists for both steps. Nothing downstream
reads its output, and it never writes to a VoxNorm output directory. It reads
`--results` only to leave finished sessions out of the joblists.

```text
# BIDS mode (default)
voxnorm list-inputs --bids DIR [--out inputs.tsv] \
    [--results DIR --joblist-dwi FILE --joblist-anat FILE \
     [--intermediate-template DIR] [--nthreads-anat N] [--force]]

# Flat-cohort mode (data not in BIDS)
voxnorm list-inputs --cohort DIR [--out inputs.tsv] \
    [--t1-name NAME] [--dwi-name NAME]
```

```{program} nm_list_inputs.sh
```

## BIDS mode

```{option} --bids DIR
A BIDS dataset. Every session is resolved by the same code step 0's and
step 1's `--bids` mode use, so a session listed as complete is one they
accept unchanged.
```

```{option} --out PATH
Where to write the table. Default: `./inputs.tsv` (never inside the dataset).
```

```{option} --results DIR
The `--out` written into the generated commands. Mandatory with either
joblist flag.
```

```{option} --joblist-dwi FILE, --joblist-anat FILE
Write one step-0 `--bids …` (resp. step-1 `--bids …`) command per session
that is `complete_dwi` (resp. `complete_anat`), with absolute paths.
Sessions with an `issue` are left out and listed in the summary.

Run in the container, each line is an `apptainer run --cleanenv` of the same
image (`APPTAINER_CONTAINER`), with the subcommand `dwi` or `anat`. The line
binds the dataset, the `--results` folder (or its nearest existing parent,
because Apptainer can bind only a folder that exists) and, for
`--joblist-anat`, the `--intermediate-template` folder. It does not bind the
priors image, which steps 0 and 1 do not use, or the targets of links in the
dataset: add those with `APPTAINER_BIND`. On a native install, each line
calls `bin/nm_0_dwi.sh` or `bin/nm_1_anat.sh`. Paths in a line are
shell-quoted.

In the container, the lister stops if `--bids`, `--results` or
`--intermediate-template` is not on a folder bound into the container, because
the line could then not name it on the host. It also stops if the folder to
bind is not a directory, or contains `,` or `:`, which `apptainer -B` cannot
bind. Each bind must keep the same path on the host and in the container
(`-B /data`, as `voxnorm` binds `-B "$PWD"`, not `-B /data:/mnt`): the lister
cannot detect a remapped bind, and the joblist would name the container path.
If the image runs under `singularity` (only `SINGULARITY_CONTAINER` is set),
the lines call `singularity run`. Sessions on the
`synb0` route are left out of `--joblist-dwi`, because step 0 cannot run that
route in the container; the summary lists them. Their `--joblist-anat` lines
stay.

A session whose step already ran to completion under `--results` is also left
out of that step's joblist. The two steps are checked separately. A step ran
to completion when its last stage wrote its done-marker:
`<results>/<id>/<timepoint>/logs/.state/done_d05` for step 0,
`…/logs/.state/done_a06` for step 1. No output file is checked, so a
single-shell DWI session without NODDI maps counts as finished.

A partly processed session stays in the joblist; its job resumes at the first
unfinished stage. The summary gives the number of sessions left out.
```

```{option} --force
List every ready session in the joblists, including sessions that already ran
to completion. The generated commands do not get `--force`, so those jobs exit
at once unless you add it.
```

```{option} --intermediate-template DIR
An intermediate registration template directory, built by
[voxnorm prep-intermediate-template](nm_prep_intermediate_template.md).
Only with `--joblist-anat`. Each `--joblist-anat` command gets the same
flag, with an absolute path. Before it writes anything, the lister checks
that `DIR` is a finished template. Step 1 runs the same check.
```

```{option} --nthreads-anat N
Only with `--joblist-anat`. Each `--joblist-anat` command gets
`--nthreads N`. `N` must be a positive integer; the lister checks it before
it writes anything. Without this flag the commands have no `--nthreads`, and
step 1 uses {envvar}`NM_NTHREADS` (in the container, `APPTAINERENV_NM_NTHREADS`),
else 1 (see
[voxnorm anat --nthreads](nm_1_anat.md)). The `--joblist-dwi` commands are
not changed.
```

Output table, one row per subject/session:

| column | meaning |
|---|---|
| `id`, `timepoint` | `sub-<label>`, `ses-<label>` |
| `t1`, `dwi`, `dwi_rev` | 1/0 found (a reverse series is a second `dwi/` series with the opposite direction, or an opposite `fmap/*_epi` fieldmap for the DWI series) |
| `pe_dir`, `pe_dir_rev` | the labels `PhaseEncodingDirection` maps to |
| `readout`, `readout_rev` | `TotalReadoutTime`; empty means step 0 uses its default |
| `dwi_has_b0` | 1 if the main series' `.bval` has a volume below {envvar}`NM_DWI_B0_THRESHOLD` |
| `dwi_route` | `topup`, `synb0`, or `-` |
| `complete_dwi` | 1 if step 0 can run with `--bids` alone |
| `complete_anat` | 1 if `complete_dwi` and a T1w |
| `issue` | why a session cannot run as-is, and the explicit flag that fixes it |

## Flat-cohort mode

```{option} --cohort DIR
Mandatory. A flat directory of `<ID>_<TIMEPOINT>/` subdirectories. `id` and
`timepoint` are split at the **last** underscore of each subdirectory name,
so timepoints must not contain an underscore (an ISO date, `ses-2`, `tp1` are
fine); an `id` with underscores is fine.
```

```{option} --out PATH
Where to write the table. Default: `<cohort>/inputs.tsv`. The table never
goes to stdout, which carries the human summary.
```

```{option} --t1-name NAME
Expected T1 filename inside each subdirectory. Default: `t1.nii.gz`.
```

```{option} --dwi-name NAME
Expected main DWI filename. Default: `dwi.nii.gz`. The `.bval`, `.bvec` and
`.json` companions share its stem; the reverse series is the same stem with
`_rev` before the extension (`dwi_rev.nii.gz`). This naming is the lister's
own convention: step 0's flag mode detects nothing, so pass each of these
files to it explicitly. Either `.nii.gz` or `.nii` is accepted for both.
```

```{option} -h, --help
Print usage and exit.
```

Output table: headered TSV, one row per subdirectory, fifteen columns:

| column | meaning |
|---|---|
| `id`, `timepoint`, `dir` | identifiers and the subdirectory path |
| `t1` | 1/0 present |
| `dwi`, `dwi_bval`, `dwi_bvec`, `dwi_json` | 1/0 present (`dwi_json` is informational) |
| `dwi_rev`, `dwi_rev_bval`, `dwi_rev_bvec` | 1/0 present |
| `dwi_has_b0` | 1 if the main series' `.bval` has a volume below {envvar}`NM_DWI_B0_THRESHOLD`, using the same rule as step 0 |
| `dwi_route` | `topup` (reverse series complete), `synb0` (no reverse series but a T1), or `-` |
| `complete_dwi` | 1 if step 0 can run: `dwi` + `.bval` + `.bvec` + a b0, plus whichever route's requirements |
| `complete_anat` | 1 if `complete_dwi` and `t1` (FA comes from step 0, so step 1 needs both) |

stdout carries a summary: totals, the route split, and up to 20 IDs missing
each required input.

## Worker flags

This script `exec`s `src/matrices/list_inputs.sh` with every
argument passed through; there are no worker-only flags.

## Exit status

- `0` the scan completed and the table was written (whatever it contains).
- `1` neither `--bids` nor `--cohort` (or both), a directory that does not
  exist or is not a BIDS dataset, a joblist flag without `--results` (or in
  flat-cohort mode), a failed `list_inputs` preflight, or an unrecognized flag.
- `1` `--intermediate-template` given without `--joblist-anat`, or naming
  a directory that is not a finished template. Nothing is written.
- `1` `--nthreads-anat` given without `--joblist-anat`, or with a value that
  is not a positive integer. Nothing is written.
- `1` in the container, with a joblist flag: `APPTAINER_CONTAINER` (and
  `SINGULARITY_CONTAINER`) is not set; `--bids`, `--results` or
  `--intermediate-template` is not on a bound folder; or the folder to bind
  is not a directory or contains `,` or `:`.

`-h`/`--help` exits 0.

## Resumability

Not applicable: a single cheap scan. Re-running overwrites the output table
and joblists. Without `--force`, the new joblists hold only the sessions that
have not finished since the last run.

## Examples

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-dwi joblist_dwi.txt --joblist-anat joblist_anat.txt
```

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-dwi joblist_dwi.txt --joblist-anat joblist_anat.txt \
  --intermediate-template templates/tpl-study
```

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-anat joblist_anat.txt --nthreads-anat 4
```

```bash
voxnorm list-inputs --cohort my_cohort/ --out inputs.tsv
awk -F'\t' 'NR > 1 && $16 == 1 { print $1, $2 }' inputs.tsv   # ready for steps 0 and 1
```
