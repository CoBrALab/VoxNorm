# How to preprocess one subject into template space

`bin/nm_1_anat.sh` takes one subject/timepoint's T1, FA and optional MD,
ICVF, ISOVF and OD maps, and produces every marker resampled into UK
Biobank template space at 2 mm, plus a SynthSeg tissue segmentation,
deformation-based morphometry maps and QC images.

```bash
bin/nm_1_anat.sh --bids bids/ --id <sub> --timepoint <ses> --out results/ \
  [--dwi-out results/] \
  [--intermediate-template templates/tpl-study] \
  [--nthreads 4] [--force]
```

From a BIDS dataset, the T1w comes from the session's `anat/`, and FA, MD,
ICVF, ISOVF and OD from step 0's output for the same session under
`--dwi-out` (default: `--out`). Output goes to
`results/sub-<sub>/ses-<ses>/`. Any flag below overrides what `--bids`
finds; the rules are in [BIDS input rules](../reference/bids.md).

Full option list:
[nm_1_anat.sh](../reference/cli/nm_1_anat.md).

## Without BIDS (flag mode)

For data not in BIDS, or DTI/NODDI maps from your own pipeline, pass the
images explicitly:

```bash
bin/nm_1_anat.sh --id <ID> --timepoint <TP> --out results/ \
  --t1 t1.nii.gz --fa dti_FA.nii.gz \
  [--md dti_MD.nii.gz] \
  [--icvf noddi_ICVF.nii.gz] [--isovf noddi_ISOVF.nii.gz] [--od noddi_OD.nii.gz] \
  [--force]
```

`--id` and `--timepoint` are opaque strings; nm_pipeline makes no assumption
about how your cohort codes subjects or visits.

## Without diffusion data (T1 only)

If a session has a T1 but no DWI, add `--t1-only` and leave out `--fa`:

```bash
bin/nm_1_anat.sh --id <ID> --timepoint <TP> --out results/ \
  --t1 t1.nii.gz --t1-only
```

You get the mask, tissue-probability and DBM maps in template space, but no
FA, MD or NODDI maps. The registration uses the T1 channel only. Do not mix
T1-only and T1 + FA subjects in one cohort analysis; see
[Limitations](../explanation/status-and-limitations.md).
T1-only mode works in flag mode only, and not with an intermediate template.

## Inputs, in either mode

Every image must be `.nii` or `.nii.gz`. Inputs are read where they are,
never copied into the output folder; each is recorded with its checksum in
`logs/inputs.tsv`, and a resume given a different file stops and asks for
`--force`. A T1 and FA are mandatory: the registration to the template uses
both channels. The one exception is `--t1-only`, above.

On the host, stage a01 runs SynthSeg from its apptainer image
({envvar}`NM_SYNTHSEG_SIMG`), so `apptainer` must be on `PATH`. The
container runs SynthSeg natively.

## The six stages

| stage | script | what it does |
|---|---|---|
| a01 | `a01_preprocess_t1.sh` | reorient, SynthStrip brain mask, N4 bias correction, denoising, SynthSeg, intensity normalization; affine to MNI for QC |
| a02 | `a02_preprocess_fa.sh` | rigid registration to the T1, denoising, brain extraction, linear resample to 1 mm (skipped with `--t1-only`) |
| a03 | `a03_register_multispectral.sh` | multispectral (T1 + FA) Greedy registration to the UK Biobank template |
| a04 | `a04_compute_dbm.sh` | log-Jacobian determinant maps of the warp, resampled and denoised |
| a05 | `a05_resample_to_ukb.sh` | every marker resampled to the template's 2 mm grid and denoised; tissue probabilities resampled |
| a06 | `a06_render_qc.sh` | QC slice images |

Per-stage inputs, outputs and tools are in the
[stage reference](../reference/stages/anat.md). By default each session runs
on 1 thread, so the step runs on any machine. A session then takes about
20 min. If you have spare cores, use them in one of two ways:

- run several sessions side by side, each on 1 thread;
- give one session more threads with `--nthreads`: about 10 min at 4 threads
  and 5 min at 8.

Two runs of the same session never give identical outputs, at any thread
count; the differences are small. Run the step on your scheduler and expect to resume, and when
it finishes, [review the QC](qc-review.md) before trusting the subject.

## What the stages do to your data

The T1 is bias-corrected, denoised and intensity-normalized, then registered
as a T1 + FA pair to the UK Biobank template (stage a03, Greedy affine
followed by a deformable step). SynthSeg segments the bias-corrected, denoised T1. Stage a04 turns the
warp into `jacobians_abs` and `jacobians_rel`; stage a05 resamples every
marker to the 2 mm grid and denoises it. The diffusion markers land on the
template grid from their original native-space inputs.

Several of these choices have non-obvious consequences: why the Jacobian
maps are never masked, why only a denoised copy of each marker exists, why
ISOVF uses a different mask, why the tissue probabilities are not denoised.
They are all deliberate; [Preprocessing in step
1](../explanation/preprocessing-choices.md) describes each one.

## Optional intermediary registration template

By default stage a03 registers each subject directly to the UK Biobank
template. If a study-specific template registers your subjects better (a
different population, scanner or contrast), route the registration through
it. Every output still ends in UKB space. You need only the template's T1.

**Once per template**, before you process any subject with it:

```bash
bin/nm_prep_intermediate_template.sh \
  --t1 study_T1.nii.gz --out templates/ --name study
```

This registers the T1 to the UKB T1 template, then brings the UKB FA and the
UKB brain mask into the template's space. It writes everything to
`templates/tpl-study/` as NIfTI. If you have a brain mask for the template,
add `--mask study_mask.nii.gz`. The mask must be on the T1's voxel grid.

Before you process a cohort, check the build. Every subject that uses the
template inherits a bad one.

1. Read `templates/tpl-study/qc/qc_template_build_report.txt`.
2. In a NIfTI viewer (for example `fsleyes`), overlay
   `templates/tpl-study/qc/tpl-study_space-UKB_T1w.nii.gz` on
   `templates/UKB/UKB_template_T1.nii.gz`. They should overlap closely.
3. Overlay `tpl-study_FA.nii.gz` on `tpl-study_T1w.nii.gz`.

**Then, for every subject**, give step 1 the directory:

```bash
bin/nm_1_anat.sh --bids bids/ --id <sub> --timepoint <ses> --out results/ \
  --intermediate-template templates/tpl-study
```

To put the flag in a joblist, give it to
[nm_list_inputs.sh](../reference/cli/nm_list_inputs.md) with
`--joblist-anat`.

Stage a03 registers the subject to the template and composes that with the
template's transform to UKB. It writes the result under the same filenames
as a direct registration, so stages a04 to a06 run unchanged. The UKB affine
file is then an identity placeholder, so the `affine_det` check reads the
subject → template affine instead.

If step 1 stops with "is not a finished intermediate template", run the prep
command first. If a subject was registered through a different template, or
without one, step 1 stops; add `--force` to process it again from the start.
Flags, outputs and re-run behaviour:
[nm_prep_intermediate_template.sh](../reference/cli/nm_prep_intermediate_template.md).

## Resuming, forcing and re-running

Each stage writes its outputs directly into `results/<ID>/<TP>/` and is
marked done (`logs/.state/done_aNN`) only on success. If a run is killed or
crashes, re-run the exact same command: completed stages are skipped and
processing resumes at the first incomplete one. A fully finished
subject/timepoint is a fast no-op.

Three caveats:

- **Pass the same arguments on re-run.** Stages whose marker exists are
  skipped unconditionally, but stage a05 resamples only the markers *this*
  invocation was given (`--md`, `--icvf`, `--isovf`, `--od`). Dropping one on
  a resume leaves that marker out.
- **`--force`** reprocesses everything from scratch, for example after
  changing an input file. To redo one stage and everything after it, delete
  that stage's marker by hand.
- **Editing a stage script does not invalidate its marker.** Clear the marker
  (and every later one) yourself.

There is no cleanup pass. Every intermediate under `anat/` stays on disk,
which is what makes resuming and inspecting any stage possible. See
[Output layout](../reference/file_formats.md#per-subject-tree).
