# How to reconstruct DWI into DTI and NODDI maps

Step 0, `voxnorm dwi`, turns one subject/timepoint of raw
diffusion data into the five maps step 1 consumes, reproducing the UK Biobank
diffusion processing the normative models were trained on: susceptibility
correction (`topup` or Synb0-DisCo), `eddy`, a tensor fit, and a NODDI fit.

Skip this step entirely if you already have FA, MD and (optionally) ICVF,
ISOVF and OD maps from your own pipeline. Step 1 accepts them directly.

```bash
voxnorm dwi --bids bids/ --id <sub> --timepoint <ses> --out results/ \
  [--no-rev] [--nthreads 16] [--force]
```

With a BIDS dataset, this is the whole command. VoxNorm reads the DWI
series, gradient tables, phase-encoding directions, readout times, the
reverse series and, if needed, the T1 from the dataset
([BIDS input rules](../reference/bids.md)). Output goes to
`results/sub-<sub>/ses-<ses>/`. A flag from flag mode, below, overrides the
dataset.

Full option list: [voxnorm dwi](../reference/cli/nm_0_dwi.md).

VoxNorm reads the inputs where they are and does not copy them. It records
each input's path, size and checksum in the session's `logs/inputs.tsv`. If
a later run gets a different file for the same input, it stops and asks for
`--force`.

## The distortion-correction route follows the data

| situation | route | extra requirement |
|---|---|---|
| a reverse phase-encoded series is in use | real FSL `topup` | its direction (from the sidecar, or `--pe-dir-rev`) |
| none | Synb0-DisCo (Neurodesk's port) | a T1 (`anat/*_T1w`, or `--t1`); on a native install, also Node.js and the port's folder (see [External assets](../installation.md#external-assets)) |

In BIDS mode, a reverse series is a second `dwi/` series with the opposite
phase-encoding direction, or a b0-only `fmap/*_epi` fieldmap whose
`IntendedFor` names the DWI series (see [BIDS input rules](../reference/bids.md)).
`--no-rev` ignores it and forces the `synb0` route. In flag
mode, the route is `topup` when you give `--dwi-rev`, and `synb0` otherwise. The run
announces which route it took. Both routes run in the VoxNorm container. Why `topup` is preferred:
[DWI distortion correction](../explanation/dwi-distortion-correction.md).

## Phase-encoding direction must be right

A wrong direction is not caught anywhere and produces silently wrong output.
BIDS mode takes it from each series' `PhaseEncodingDirection` and refuses a
series whose sidecar lacks it. Flag mode takes it only from `--pe-dir` and
`--pe-dir-rev`, never defaulted, and `--pe-dir-rev` is never assumed to be
the flip of `--pe-dir`.

The flags take **anatomical labels**, not BIDS axis codes. The rule is
`<from><to>`: the label names the direction the phase encoding travels, so
`PA` is posterior-to-anterior. The fixed label → `acqparams` vector → BIDS
code mapping is in the
[`--pe-dir` option of the step 0 reference](../reference/cli/nm_0_dwi.md).
Why a wrong direction never cancels, and when the sidecar is trusted:
[DWI distortion correction](../explanation/dwi-distortion-correction.md).

## Without BIDS (flag mode)

For data not organised as BIDS, pass every input explicitly; nothing is
detected from filenames:

```bash
voxnorm dwi --id <ID> --timepoint <TP> --out results/ \
  --dwi dwi.nii.gz --bval dwi.bval --bvec dwi.bvec --pe-dir PA [--json dwi.json] \
  [--dwi-rev dwi_rev.nii.gz --bval-rev dwi_rev.bval --bvec-rev dwi_rev.bvec --pe-dir-rev AP] \
  [--readout-time 0.06325] [--readout-time-rev 0.06325] \
  [--t1 t1.nii.gz] [--nthreads 16] [--force]
```

- `--id` and `--timepoint` are opaque strings; output goes to
  `results/<ID>/<TP>/`.
- `--dwi`, `--dwi-rev` and `--t1` take `.nii` or `.nii.gz`. No DICOM
  handling.
- `--json`/`--json-rev` are optional and read for exactly one purpose:
  warning you if their `PhaseEncodingDirection` disagrees with
  `--pe-dir`/`--pe-dir-rev`.
- `--dwi-rev` selects the `topup` route and makes `--bval-rev`, `--bvec-rev`
  and `--pe-dir-rev` mandatory. Without it, `--t1` is mandatory.

## Readout time has a safe default

The readout time comes from the sidecar's `TotalReadoutTime` in BIDS mode or
from `--readout-time` in flag mode. When neither gives one it defaults to
{envvar}`NM_DWI_READOUT_TIME` (0.06325 s), and a wrong value is harmless
here — only the ratio against
`--readout-time-rev` matters, and a reverse scan is the same protocol at
opposite polarity, so leaving both equal is safe. Override
`--readout-time-rev` only for a genuinely asymmetric acquisition. The run
always prints the readout time it used and says when it defaulted. Why the
error cancels: [DWI distortion
correction](../explanation/dwi-distortion-correction.md).

## Shells are detected, not assumed

b-values below `--b0-threshold` (default 50) count as b0. The rest are grouped
into shells within {envvar}`NM_DWI_SHELL_TOLERANCE` (100 s/mm²) of each
other and written to `dwi/shells.txt` as `<nominal_b> <n_directions>`.

- **DTI** is fit on b0 plus the single shell nearest `--dti-shell` (default
  1000), because the tensor model's Gaussian assumption breaks down at high b.
- **NODDI** is fit on b0 plus the shells UK Biobank used: for each b-value
  in {envvar}`NM_DWI_NODDI_SHELLS` (default `1000,2000`), the detected
  shell nearest to it. Other shells are not used, so the maps stay
  comparable to UKB's. A shell with fewer than `--min-shell-dirs` directions
  (default 12) is never chosen. `--noddi-shells` overrides the selection
  outright.

On a scheme with 13 × b0, 6 × b500, 48 × b1000 and 60 × b2000 this fits DTI
on b0 + b1000 and NODDI on b0/b1000/b2000. On a scheme with b250, b1000,
b2000, b3250 and b5000 shells, NODDI also uses only b0/b1000/b2000.

An acquisition that cannot support a fit is a data-adequacy problem, not a
pipeline bug, so the stage warns and moves on rather than aborting:

| condition | what happens |
|---|---|
| no b0 in either series | stage d01 stops the whole run cleanly (exit 0) without marking itself done, so a re-run after fixing the input tries it fresh |
| no diffusion-weighted shell at all | DTI is skipped; no `dti_FA`/`dti_MD`. Step 1 then cannot run for this subject, since `--fa` is mandatory |
| no shell near the NODDI targets has `--min-shell-dirs` directions | NODDI is skipped; `--icvf`/`--isovf`/`--od` stay optional in step 1 |

Each of these is a `WARN` row in `qc/dwi/checks.tsv`, never a hard
failure. The closing message only lists step-1 flags for maps that exist.

## Stages and resumability

| stage | script | what it does |
|---|---|---|
| `d01` | `d01_prepare_dwi.sh` | normalize inputs, pad to an even slice count, detect shells, extract b0s, write `acqparams.txt`/`index.txt` |
| `d02` | `d02_estimate_fieldmap.sh` | `topup`, or Synb0-DisCo on the T1 that step 1 also uses; tight brain mask for `eddy`; on the `synb0` route, `qc/dwi/field.png` |
| `d03` | `d03_run_eddy.sh` | `eddy_cpu`, looser brain mask for fitting, `eddy_quad` QC |
| `d04` | `d04_fit_dti.sh` | `dtifit` on b0 + one shell → `dti_FA`, `dti_MD` |
| `d05` | `d05_fit_noddi.sh` | AMICO NODDI on the multi-shell subset → `noddi_ICVF`, `noddi_ISOVF`, `noddi_OD` |

Re-running the identical command skips completed stages. This matters more
here than downstream: `eddy` alone runs for hours, so a job preempted during
`d03` resumes there instead of starting over. Every intermediate is kept,
including the eddy-corrected 4-D series, so you can refit DTI or NODDI with
different shell settings by deleting `logs/.state/done_d04` or
`logs/.state/done_d05` and re-running. Use `--force` to redo everything.

Two brain masks are produced on purpose: a tight one (`bet -f 0.6`) that
constrains `eddy`'s own optimization, and a looser one (`bet -f 0.2`) that
defines the extent `dtifit` and NODDI fit over. Do not collapse them.

## Known deltas from the UK Biobank pipeline

Four deliberate deltas remain (no gradient-nonlinearity correction, `eddy_cpu`
rather than `eddy_cuda`, the first b0 rather than a chosen one, and two extra
`eddy` flags). They are listed in full in
[Known deltas from the UK Biobank diffusion pipeline](../explanation/known-deltas-from-ukb.md).

## Output

The session's `dwi/` (`results/sub-<sub>/ses-<ses>/dwi/`, or
`results/<ID>/<TP>/dwi/` in flag mode) holds every output, with the fits under
`dti/` and `noddi/` and the correction stages under `topup/` and `eddy/`;
QC and logs land beside them in the per-subject tree described in
[File formats](../reference/file_formats.md#per-subject-tree). The run ends
by printing the `--fa`/`--md`/`--icvf`/`--isovf`/`--od` flags for step 1,
listing only the maps that exist; in BIDS mode step 1 finds them itself.

The QC report includes `eddy_quad`'s motion and outlier statistics, read from
`qc/dwi/eddy.json`, and `qc/dwi/dti.png` and `noddi.png` show the
fitted maps. See [How to review a run's QC](qc-review.md).
