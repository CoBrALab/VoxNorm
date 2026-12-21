# voxnorm anat

The `anat` subcommand of `VoxNorm.sif`. It runs `bin/nm_1_anat.sh`.

Preprocess one subject/timepoint's T1, FA and optional MD, ICVF, ISOVF and OD
into UK Biobank template space. See the
[user guide](../../howto/anat.md).

```text
# BIDS mode (default)
voxnorm anat --bids <DIR> --id <sub> --timepoint <ses> --out <DIR> \
    [--dwi-out <DIR>] [any flag-mode option, to override]

# Flag mode (data not in BIDS, or your own DTI/NODDI maps)
voxnorm anat --id <ID> --timepoint <TP> --out <DIR> \
    --t1 <path> --fa <path> \
    [--md <path>] [--icvf <path>] [--isovf <path>] [--od <path>] \
    [--intermediate-template <dir>] \
    [--nthreads <n>] [--force]

# Flag mode, T1 only (no diffusion data)
voxnorm anat --id <ID> --timepoint <TP> --out <DIR> \
    --t1 <path> --t1-only [--nthreads <n>] [--force]
```

Runs stages a01 to a06 in order, resumably. Run with no arguments to print the
usage text.

```{program} nm_1_anat.sh
```

## Always mandatory

```{option} --id <ID>
Subject identifier. In BIDS mode, the subject label with or without `sub-`;
in flag mode, an opaque string used only to name the output directory.
```

```{option} --timepoint <TP>
Timepoint identifier. In BIDS mode, the session label with or without
`ses-`; in flag mode, an opaque string.
```

```{option} --out <DIR>
Output root. The subject's tree is written to `<DIR>/<ID>/<TP>/`
(`<DIR>/sub-<label>/ses-<label>/` in BIDS mode). May be the same directory
step 0 wrote to.
```

## BIDS mode

```{option} --bids <DIR>
A BIDS dataset. `--t1` is read from the session's `anat/` (at most one
`*_T1w`; a FLAIR is ignored), and `--fa`, `--md`,
`--icvf`, `--isovf`, `--od` from step 0's output for the same session under
`--dwi-out`: FA is required, the rest are used when present. An explicit
flag always wins. What was resolved is printed and appended to
`logs/bids_resolution.tsv`. Rules: [BIDS input rules](../bids.md).
Because the inputs are re-resolved on every run, maps that step 0 adds after
a step-1 run change a resume's inputs; rerun with `--force` then.
```

```{option} --dwi-out <DIR>
Where step 0 wrote its output (its `--out`). Default: `--out`. Needed only
when the two steps use different output roots.
```

## Flag mode: mandatory

In BIDS mode these are filled from the dataset; passing one overrides it.

```{option} --t1 <path>
T1-weighted image, `.nii` or `.nii.gz`.
```

```{option} --fa <path>
Fractional anisotropy map in native diffusion space. Used both as the second
registration channel and as a marker. Not mandatory with `--t1-only`.
```

## Optional images

Each accepts `.nii` or `.nii.gz`. Inputs, `--t1` and `--fa` included, are
read where they are, never copied or converted into the output folder, and
recorded (path, size, SHA-256) in `logs/inputs.tsv`.

```{option} --md <path>
Mean diffusivity map, same grid as `--fa`.
```

```{option} --icvf <path>
NODDI intra-cellular volume fraction, same grid as `--fa`.
```

```{option} --isovf <path>
NODDI isotropic volume fraction, same grid as `--fa`.
```

```{option} --od <path>
NODDI orientation dispersion, same grid as `--fa`.
```

## Intermediate template

```{option} --intermediate-template <dir>
Register through a study-specific template instead of directly to UKB.
`<dir>` is a `tpl-<name>/` directory built by
[voxnorm prep-intermediate-template](nm_prep_intermediate_template.md).
This script only reads it. If it is not a finished template, the run stops
at once and prints the command that builds it. A subject registered before
through a different template, or without one, stops the run unless `--force`
is given.
```

## T1-only mode

```{option} --t1-only
Process a session that has no diffusion data. Stage a02 is skipped and
recorded as `SKIP` in QC. Stage a03 registers the T1 alone to the UKB T1
template; the output transform names do not change. Stage a05 writes the
mask, tissue-probability and QC maps, and no `maps_UKB_dti_*` or
`maps_UKB_noddi_*` maps. Flag mode only: the run stops if `--fa`, `--md`, `--icvf`, `--isovf`,
`--od`, `--bids` or `--intermediate-template` is also given. The script
writes `logs/.state/t1_only`. A resume in the other mode stops the run unless
`--force` is given.
```

## Run control

```{option} --nthreads <n>
Threads for every stage (ITK, OpenMP and SynthSeg). Default:
{envvar}`NM_NTHREADS` if set, else 1. The CPU count of the machine or of a
scheduler allocation is not used, so one session never takes over a small
machine. One session takes about 20 min at 1 thread, 10 min at 4 and 5 min
at 8. The outputs change slightly from run to run, by about as much at a
fixed thread count as between 1 and 4 threads (see
[Limitations](../../explanation/status-and-limitations.md)).
```

```{option} --force
Reprocess every stage from scratch, and accept an input file that differs
from the one an earlier run recorded in `logs/inputs.tsv`.
Also reruns the T1 preparation (`anat/t1/`)
that step 0 may have done.
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- Runs a preflight of stages `a01,a02,a03,a04,a05,a06` before any work
  (without `a02` in T1-only mode).
- Writes `qc/anat/provenance.{txt,tsv}` before the first stage, and
  `qc/anat/report.txt` + `checks.tsv` on exit, success or failure.
- Stages a05 and a06 branch on which optional flags *this* invocation was
  given; pass the same flags when resuming.
- Every intermediate is kept.

## Worker flags

The stage scripts `a01_preprocess_t1.sh` … `a06_render_qc.sh`
take positional arguments; their contracts are in the
[stage reference](../stages/anat.md). This entry point exposes every
option the stages use.

## Exit status

- `0` success, including the fast no-op when the subject is already fully
  processed and `--force` was not given.
- `1` any usage error (zero arguments, unrecognized flag, missing mandatory
  flag, missing input file), a fatal intermediate-template or T1-only
  mismatch, or any
  stage failure. Usage errors print the usage text; the failing command and
  line go to stderr.

`-h`/`--help` exits 0.

## Resumability

Each stage writes `logs/.state/done_aNN` only on success; an identical
re-run skips completed stages and resumes at the first incomplete one.
`--force` reprocesses everything from scratch. To redo one stage and
everything after it, delete that stage's marker by hand — editing a stage
script does not invalidate its marker.

## Output

`<DIR>/<ID>/<TP>/anat/maps_ukb_space/maps_UKB_*.nii.gz` plus everything
under `anat/`, `qc/anat/` and `logs/`. See
[Output layout](../file_formats.md#per-subject-tree).

## Example

```bash
voxnorm anat --id sub-01 --timepoint ses-1 --out results/ \
  --t1 data/sub-01/t1.nii.gz \
  --fa    results/sub-01/ses-1/dwi/dti/dti_FA.nii.gz \
  --md    results/sub-01/ses-1/dwi/dti/dti_MD.nii.gz \
  --icvf  results/sub-01/ses-1/dwi/noddi/noddi_ICVF.nii.gz \
  --isovf results/sub-01/ses-1/dwi/noddi/noddi_ISOVF.nii.gz \
  --od    results/sub-01/ses-1/dwi/noddi/noddi_OD.nii.gz
```
