# Design principles

This page explains why nm_pipeline is shaped the way it is. Each rule below trades
something away on purpose; the trade-off is stated with the rule. The
step-by-step behaviour lives in the [user guide](../howto/dwi-reconstruction.md),
the option facts in the [reference](../reference/index.md).

## BIDS in, flags underneath, not a BIDS app

The default input is a BIDS dataset: `--bids DIR --id <sub> --timepoint
<ses>`, and nm_pipeline finds every input. Most research datasets are already in
BIDS. BIDS also keeps the metadata that matters, above all the
phase-encoding direction, in a standard place. A user should not have to
type it again on the command line.

Underneath, the interface is flags: `--t1`, `--fa`, `--dwi`, `--pe-dir` and
so on. `--bids` fills only the flags you did not pass, and one piece of code
does this for every entry point (`src/lib/nm_bids.py`, which the
input lister shares). After that, a run is the same as one with the flags
typed out. Flag mode serves the data BIDS does not fit: data that was never
converted, and above all DTI and NODDI maps from another
pipeline under their own names. This is also why step 0 is optional. Every
flag overrides the dataset, so a session with a missing or wrong sidecar
field runs without changes to the data.

nm_pipeline is not a full BIDS App. Its outputs keep nm_pipeline's own per-subject
layout, with `sub-*/ses-*` folder names and a derivatives
`dataset_description.json`. Steps 2 to 4 and their manifests read that
layout, and no other tool reads nm_pipeline's intermediates.

## One subject per call, no job submission

Steps 0 and 1 process exactly one subject and timepoint. Nothing in nm_pipeline
submits jobs. Cohorts, schedulers and quotas differ too much for a pipeline to
guess, so every per-subject step is one command with explicit inputs, and a
joblist is a text file you can generate, inspect, split and resubmit with
GNU parallel or your cluster's scheduler. The whole-cohort steps (2 to 4)
likewise never submit anything; each exposes a per-marker script you can
parallelise yourself, for the same reason.

## Each mode has one contract, and nothing is guessed

In BIDS mode the dataset's own rules decide: one DWI series, or two with
opposite directions; one T1w; metadata from the sidecars. Anything the rules
do not settle (two runs, two series with the same direction, a sidecar
without `PhaseEncodingDirection`) stops the run and names the flag that
settles it, rather than picking one.

In flag mode you pass every input. Subject and timepoint identifiers are
opaque strings you choose, and nm_pipeline never parses them. Images may be
`.nii` or `.nii.gz` anywhere on disk. nm_pipeline does not find a
`.bval`, `.bvec` or reverse series from the `--dwi` filename: a guess that
picks the wrong file silently costs more than one extra flag.

## Inputs are read, never copied

nm_pipeline reads every input where it is. The output folder holds only what the
pipeline makes. A raw DWI series is often over 100 MB, so a copy per session
would add hundreds of gigabytes to a large cohort and store nothing new. BIDS
derivatives work the same way: they refer to their source data and do not
duplicate it.

Each session's `logs/inputs.tsv` records the path, size and checksum of
every input a run used. This record does the one job a copy did. If a resume
gets a different file for the same input, the checksums differ, and the run
stops and asks for `--force`, so a session cannot mix stages that saw
different data.

The trade-off is that the inputs must stay in place. In step 0,
`dwi/dwi.bval`, `dwi.bvec` and (with no padding) `dwi_pad.nii.gz` are
links to the inputs, so a moved input breaks a later resume or refit of that
session.

## Resumable by markers, nothing deleted

Each internal stage writes its outputs straight into the final output tree and
drops a marker file (`logs/.state/done_<stage>`) only on success. Re-running
the same command skips completed stages, and the marker file names make a resume
auditable. Every intermediate file is kept. The cost
is disk space. The gain is that any run can be stopped, inspected and
continued, and that a resume can never mistake a half-finished stage for a
finished one.

## One name per pipeline

Each pipeline has one short name, such as `dwi` or `anat`. Every folder
the pipeline uses carries that name: its scripts, its results, its QC
reports and its logs. The first letter of the name starts every stage id, so
`a04` is a step-1 stage wherever it appears: in a script name, a log name, a
done-marker, a row of `checks.tsv` or a preflight token.

So a reader who knows a stage id can work out the path of its script, its
log and its QC rows.

The log folder holds two kinds of file. Stage logs are for people. Done-markers
and QC worklogs are for the pipeline. The markers and worklogs are in
`logs/.state/`, so a listing of `logs/<pipeline>/` shows only what you need
to read when a stage fails.

The facts of the scheme are in [Naming](../reference/naming.md).

## Failed outputs generate errors, while quality checks generate warnings

Two mechanisms watch every stage, and they must not be confused:

|  | output gate | quality check |
|---|---|---|
| asks | did the stage produce its files? | do the values look sane? |
| blocks? | **yes** | **never** |
| lives in | `nm_require_outputs` | `src/lib/lib_qc.sh` |

A stage that silently produced nothing is a bug, and marking it done would poison
every later resume, so that is fatal. A brain volume of 900 cc is a *quality*
concern (maybe the subject really is atrophic) so the quality check must
never do more than write a line in the report. How the quality check is
calibrated, and why `PASS` does not mean "this brain is normal", is covered in
[Quality checks and thresholds](quality-and-thresholds.md).

## One dependency manifest

Every external tool, Python package and template file is declared
once, in `bin/nm_dependencies.sh`. The preflight check, the container
build and each subject's provenance record all read that one table, so they
cannot disagree. Add a tool to a stage script, add a row there. The generated
`VERSIONS.md` is never hand-edited.
