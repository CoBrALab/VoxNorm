# How to run from a BIDS dataset

This guide shows you how to process a cohort that is stored as a
[BIDS](https://bids-specification.readthedocs.io/) dataset. VoxNorm reads the
dataset and does not write to it. The rules it uses to find each input are in
[BIDS input rules](../reference/bids.md).

For one session, steps 0 and 1 need only the dataset, the session and an
output folder:

```bash
voxnorm dwi  --bids bids/ --id 01 --timepoint 1 --out results/
voxnorm anat --bids bids/ --id 01 --timepoint 1 --out results/
```

Output goes to `results/sub-01/ses-1/`.

## 1. Check the dataset and write the joblists

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-dwi joblist_dwi.txt --joblist-anat joblist_anat.txt
```

The lister finds each session's inputs with the same rules as steps 0 and 1.
It writes one row per session to `inputs.tsv` and one command per ready
session to each joblist. Its summary lists the sessions that cannot run as
they are, with the reason. Columns and options:
[voxnorm list-inputs](../reference/cli/nm_list_inputs.md).

When the lister runs in the container, each joblist line is a complete
`apptainer run` command for one session. It names the same `VoxNorm.sif` and
binds the dataset and the `results/` folder, so it runs from the host shell or
from a scheduler task. On a native install, each line calls the `bin/` script
of the step instead.

If step 1 must register through an
[intermediate template](anat.md#optional-intermediary-registration-template),
build the template first, then add its directory:

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-dwi joblist_dwi.txt --joblist-anat joblist_anat.txt \
  --intermediate-template templates/tpl-study
```

Every command in `joblist_anat.txt` then carries the flag. If the
directory is not a finished template, the lister stops and prints the command
that builds it.

If your scheduler gives each step-1 job more than one core, add
`--nthreads-anat N`. Every command in `joblist_anat.txt` then carries
`--nthreads N`. Without the flag, each job runs on 1 thread, unless
`APPTAINERENV_NM_NTHREADS` is set in the job's environment (see
[Set a variable](../installation.md#set-a-variable)).

## 2. Run the joblists

Run `joblist_dwi.txt` first, with one line per scheduler task or with GNU
parallel. Then run `joblist_anat.txt`:

```bash
parallel -j 4 < joblist_dwi.txt
parallel -j 4 < joblist_anat.txt
```

Step 1 reads the FA, MD and NODDI maps that step 0 wrote to the same
`results/` folder.

A session with no reverse phase-encoded DWI (`dwi_route` is `synb0` in
`inputs.tsv`) cannot run step 0 in the container. The lister in the container
leaves these sessions out of `joblist_dwi.txt` and lists them in its summary.
Run step 0 for those sessions on a host install (see
[Native install](../installation.md#route-2-native-install)), then run their
step-1 lines as usual.

If some jobs fail or do not finish, run the step 1 lister command again. The
new joblists leave out each session whose step already finished in
`results/`. To list every ready session again, add `--force`.

## 3. Fix the sessions the lister flags

Each problem stops the run before any processing. Pass the flag that settles
it, or correct the dataset:

| problem | what to do |
|---|---|
| no `PhaseEncodingDirection` in the sidecars | add it to the sidecars, or pass `--pe-dir` (and `--pe-dir-rev`) |
| two DWI series with the same direction, or more than two series | pass `--dwi` (and `--dwi-rev`) |
| two opposite series with the same number of volumes | pass `--dwi` and `--dwi-rev` |
| more than one `T1w` | pass `--t1` |
| no reverse series and no `T1w` | add a `T1w`, or pass `--t1` |

For example, a session whose sidecars do not give the phase-encoding
direction:

```bash
voxnorm dwi --bids bids/ --id 02 --timepoint 1 --out results/ \
  --pe-dir PA --pe-dir-rev AP \
  --dwi bids/sub-02/ses-1/dwi/sub-02_ses-1_dir-PA_dwi.nii.gz \
  --dwi-rev bids/sub-02/ses-1/dwi/sub-02_ses-1_dir-AP_dwi.nii.gz
```

The other inputs still come from the dataset.

## If the dataset has no sessions

Some datasets have no `ses-` folders, for example `sub-01/dwi/` directly.
Pass `--timepoint 1` for each subject:

```bash
voxnorm dwi  --bids bids/ --id 01 --timepoint 1 --out results/
voxnorm anat --bids bids/ --id 01 --timepoint 1 --out results/
```

Output goes to `results/sub-01/ses-1/`. The lister writes `--timepoint ses-1`
in the joblists for these subjects.

## If step 0 wrote to another folder

Step 1 looks for step 0's maps under its own `--out`. If step 0 used a
different output folder, pass it with `--dwi-out`:

```bash
voxnorm anat --bids bids/ --id 01 --timepoint 1 \
  --out results_anat/ --dwi-out results/
```

## If you add NODDI maps after step 1 has run

Step 1 finds its inputs again on every run. If step 0 writes NODDI maps after
a step-1 run that did not use them, re-run step 1 with `--force`.

## If the dataset contains symbolic links

VoxNorm reads the inputs where they are and does not copy them. Keep the
link targets in place while you process or reprocess a session.

The container sees only the folders you bind. Add the folder the links point
to with Apptainer's `APPTAINER_BIND` variable. It applies to the `voxnorm`
function and to every joblist line:

```bash
export APPTAINER_BIND=/path/to/raw_data
```
