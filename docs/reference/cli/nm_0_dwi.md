# voxnorm dwi

The `dwi` subcommand of `VoxNorm.sif`. It runs `bin/nm_0_dwi.sh`.

Reconstruct one subject/timepoint of raw diffusion data into the DTI and
NODDI maps step 1 consumes. See the [user guide](../../howto/dwi-reconstruction.md)
for the reasoning behind each choice.

```text
# BIDS mode (default)
voxnorm dwi --bids <DIR> --id <sub> --timepoint <ses> --out <DIR> \
    [--no-rev] [any flag-mode option, to override the dataset]

# Flag mode (data not in BIDS)
voxnorm dwi --id <ID> --timepoint <TP> --out <DIR> \
    --dwi <path> --bval <path> --bvec <path> --pe-dir <AP|PA|LR|RL|SI|IS> [--json <path>] \
    [--dwi-rev <path> --bval-rev <path> --bvec-rev <path> --pe-dir-rev <dir> [--json-rev <path>]] \
    [--readout-time <sec>] [--readout-time-rev <sec>] \
    [--t1 <path>] \
    [--dti-shell <b>] [--noddi-shells <b,b,b>] [--min-shell-dirs <n>] \
    [--b0-threshold <b>] [--nthreads <n>] [--force]
```

Runs stages `d01` to `d05` in order, resumably. The distortion-correction
route is `topup` when a reverse phase-encoded series is in use, otherwise
SynB0-DISCO.

```{program} nm_0_dwi.sh
```

## Always mandatory

```{option} --id <ID>
Subject identifier. In BIDS mode, the subject label with or without its
`sub-` prefix (`01` or `sub-01`). In flag mode, an opaque string
used only to name the output directory.
```

```{option} --timepoint <TP>
Timepoint identifier. In BIDS mode, the session label with or without its
`ses-` prefix. In flag mode, an opaque string.
```

```{option} --out <DIR>
Output root. The subject's tree is written to `<DIR>/<ID>/<TP>/`; in BIDS
mode that is `<DIR>/sub-<label>/ses-<label>/`.
```

## BIDS mode

```{option} --bids <DIR>
A BIDS dataset. Every input below that is not passed explicitly is read from
`<DIR>/sub-<id>/ses-<timepoint>/` following the rules in
[BIDS input rules](../bids.md):
the main and reverse DWI series, their `.bval`/`.bvec`/`.json`,
`--pe-dir`/`--pe-dir-rev` from `PhaseEncodingDirection` (required),
`--readout-time`/`--readout-time-rev` from `TotalReadoutTime` (default and a
warning when absent) and, on the SynB0 route, `--t1` from `anat/*_T1w`. An
explicit flag always wins. What was resolved is printed and appended to
`logs/bids_resolution.tsv`, and `<DIR>/dataset_description.json` is written
once to mark `--out` as a BIDS derivatives dataset.
```

```{option} --no-rev
Ignore the reverse series the dataset provides and take the SynB0 route.
In flag mode it is redundant (omit `--dwi-rev`) and an error together with
`--dwi-rev`.
```

## Flag mode: mandatory

In BIDS mode these are filled from the dataset and passing one overrides it.

```{option} --dwi <path>
The diffusion series, as `.nii` or `.nii.gz`.
```

```{option} --bval <path>, --bvec <path>
Gradient tables of the main series.
```

```{option} --pe-dir <AP|PA|LR|RL|SI|IS>
Phase-encoding direction of the main series, as an anatomical label read
`<from><to>` (`PA` is posterior-to-anterior). In flag mode it is never
inferred and never defaulted. A wrong value produces confidently wrong
output. The label → `acqparams` vector mapping is fixed, and is also how
BIDS mode translates `PhaseEncodingDirection`:

| label | vector | BIDS | | label | vector | BIDS |
|---|---|---|---|---|---|---|
| `PA` | `0 1 0` | `j` | | `AP` | `0 -1 0` | `j-` |
| `LR` | `1 0 0` | `i` | | `RL` | `-1 0 0` | `i-` |
| `IS` | `0 0 1` | `k` | | `SI` | `0 0 -1` | `k-` |
```

## Reverse series and routing

```{option} --dwi-rev <path>
The reverse phase-encoded series. Giving it selects the `topup` route and
makes `--pe-dir-rev` mandatory. Nothing is detected from filenames.
```

```{option} --bval-rev <path>, --bvec-rev <path>
Gradient tables of the reverse series. Give both, or neither: without them
the reverse series is b0-only (a spin-echo fieldmap), and its first volume
is the reverse b0.
```

```{option} --pe-dir-rev <AP|PA|LR|RL|SI|IS>
Phase-encoding direction of the reverse series. Never defaulted to the flip
of `--pe-dir`.
```

```{option} --json <path>, --json-rev <path>
Optional sidecars, read only to warn if their `PhaseEncodingDirection`
disagrees with `--pe-dir`/`--pe-dir-rev`.
```

```{option} --t1 <path>
A T1-weighted image, `.nii` or `.nii.gz`. Mandatory on the SynB0
route; ignored on the `topup` route.
```

## Acquisition parameters

```{option} --readout-time <sec>
Total EPI readout time of the main series, in seconds. Default:
{envvar}`NM_DWI_READOUT_TIME` (0.06325). A wrong value cancels out
between `topup` and `eddy`; only the ratio between the two series matters.
The run prints the value used and says when it defaulted.
```

```{option} --readout-time-rev <sec>
Readout time of the reverse series. Default: equal to `--readout-time`.
Override only for a genuinely asymmetric acquisition.
```

```{option} --b0-threshold <b>
b-values strictly below this count as b0. Default:
{envvar}`NM_DWI_B0_THRESHOLD` (50).
```

```{option} --dti-shell <b>
Nominal b-value of the shell to fit the tensor on; the detected shell nearest
this value is used, together with the b0s. Default:
{envvar}`NM_DWI_DTI_SHELL` (1000).
```

```{option} --min-shell-dirs <n>
A shell with fewer directions than this is never chosen for the NODDI fit.
Default: {envvar}`NM_DWI_MIN_SHELL_DIRS` (12).
```

```{option} --noddi-shells <b,b,...>
Comma-separated nominal b-values to use for NODDI, overriding the automatic
selection entirely. b0 is always included. Without it, NODDI uses b0 plus
the detected shell nearest each value of
{envvar}`NM_DWI_NODDI_SHELLS` (default `1000,2000`, as in UK Biobank).
```

## Run control

```{option} --nthreads <n>
Threads for `topup`, `eddy` and the fits. Default: {envvar}`NM_NTHREADS`
if set, else the CPU count allocated by the scheduler if any, else all CPUs.
```

```{option} --force
Reprocess every stage from scratch, and accept an input file that differs
from the one an earlier run recorded in `logs/inputs.tsv`.
```

```{option} -h, --help
Print usage and exit.
```

## Behaviour

- **Validation, in order:** `--id`/`--timepoint`/`--out`; in BIDS mode,
  resolving the dataset; the remaining mandatory flags; `--pe-dir` label,
  readout time > 0, every given file exists; then a preflight of stages
  `d01`–`d05` (and the SynB0 image and FreeSurfer license when that route is
  taken). Any failure exits 1 before work starts. After BIDS resolution a run
  is indistinguishable from a flag-mode run with the same values.
- **Inputs are never copied:** they are read where they are, and `dwi/dwi.bval`/`.bvec` (and
  `dwi_pad.nii.gz` when no padding is needed) are links to them. Every input
  used by the chosen route is recorded with its size and sha256 in
  `logs/inputs.tsv`; a later run passing a different file under the same
  role stops and asks for `--force`. Keep the inputs in place while a
  subject may still be resumed or refit.
- **Data-adequacy conditions warn, never fail:** no diffusion-weighted shell
  skips DTI; no shell near the NODDI targets with `--min-shell-dirs`
  directions skips NODDI. Each is a
  `WARN` row in `qc/dwi/checks.tsv`. (The no-b0 case is the clean stop
  under Exit status.)
- **Container:** the SynB0 route is refused inside the VoxNorm container. Run
  those sessions on a
  [native install](../../installation.md#route-2-native-install).

## Worker flags

The stages `d01`–`d05` are called with positional arguments, not flags; what
each one receives is in the [stage reference](../stages/dwi.md). This entry
point exposes every option the stages use.

## Exit status

- `0` success. This includes the clean data-adequacy stop after `d01` when
  neither series has a b0 (nothing is marked done, so a re-run after fixing
  the input starts fresh there).
- `1` any usage error (unrecognized or zero arguments, missing mandatory
  flag, a BIDS session that cannot be resolved, invalid `--pe-dir` label,
  readout time ≤ 0, missing input file) or any stage failure. Usage errors
  print the usage text; the failing command and line go to stderr.

`-h`/`--help` exits 0.

## Resumability

Stages marked done (`logs/.state/done_d0N`, written only on success) are
skipped; an identical re-run resumes at the first unfinished stage. `--force`
reprocesses everything. To refit the models on different shell settings
without re-running `eddy`, delete `logs/.state/done_d04` or
`logs/.state/done_d05` and re-run.

## Output

`<DIR>/<ID>/<TP>/dwi/dti/dti_{FA,MD}.nii.gz`,
`<DIR>/<ID>/<TP>/dwi/noddi/noddi_{ICVF,ISOVF,OD}.nii.gz`, every
intermediate under `dwi/{topup,eddy}/`, `qc/dwi/` and `logs/`. The
run ends by printing the `--fa`/`--md`/`--icvf`/`--isovf`/`--od` flags for
step 1, listing only the maps that were produced (in BIDS mode step 1 finds
them itself). See [Output layout](../file_formats.md#per-subject-tree).

## Examples

From a BIDS dataset; route, directions and readout time come from the data:

```bash
voxnorm dwi --bids bids/ --id 01 --timepoint 1 --out results/ --nthreads 16
```

The same session, forcing SynB0-DISCO although it has a reverse series. The
SynB0 route needs a native install, so this example and the next SynB0 one
call `bin/nm_0_dwi.sh`:

```bash
bin/nm_0_dwi.sh --bids bids/ --id 01 --timepoint 1 --out results_synb0/ --no-rev
```

A session whose sidecars lack `PhaseEncodingDirection`, supplying it:

```bash
voxnorm dwi --bids bids/ --id 02 --timepoint 1 --out results/ \
  --dwi bids/sub-02/ses-1/dwi/sub-02_ses-1_dir-PA_dwi.nii.gz --pe-dir PA \
  --dwi-rev bids/sub-02/ses-1/dwi/sub-02_ses-1_dir-AP_dwi.nii.gz --pe-dir-rev AP
```

Flag mode, with a reverse-encoded series:

```bash
voxnorm dwi --id s01 --timepoint v1 --out results/ \
  --dwi data/s01/dwi.nii.gz --bval data/s01/dwi.bval --bvec data/s01/dwi.bvec --pe-dir PA \
  --dwi-rev data/s01/dwi_rev.nii.gz --bval-rev data/s01/dwi_rev.bval \
  --bvec-rev data/s01/dwi_rev.bvec --pe-dir-rev AP --nthreads 16
```

Flag mode without one, through SynB0-DISCO (native install):

```bash
bin/nm_0_dwi.sh --id s02 --timepoint v1 --out results/ \
  --dwi data/s02/dwi.nii.gz --bval data/s02/dwi.bval --bvec data/s02/dwi.bvec \
  --pe-dir AP --t1 data/s02/t1.nii.gz
```

Refit NODDI on a different shell set without re-running `eddy`:

```bash
rm results/sub-01/ses-1/logs/.state/done_d05
voxnorm dwi --bids bids/ --id 01 --timepoint 1 --out results/ \
  --noddi-shells 1000,2000
```
