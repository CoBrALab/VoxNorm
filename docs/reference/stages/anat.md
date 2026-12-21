# Anatomical stages (a01–a06)

The stages `bin/nm_1_anat.sh` runs, in order. Each lives in `src/anat/`,
takes positional arguments, sets up its own environment and preflight, and
can be run standalone against a subject directory that earlier stages have
already populated. `<tp_root>` is `<OUT>/<ID>/<TP>/`. Every image is NIfTI
(`.nii` or `.nii.gz`); VoxNorm reads and writes no other format.

Normally you do not call these directly. The orchestrator passes the right
arguments, records the `logs/.state/done_aNN` resume marker and runs the QC
checks. Each stage's tool output goes to `logs/anat/<stage>.log`, for example
`logs/anat/a01_preprocess_t1.log`.

Stage tokens for the preflight are `a01`, `a02`, `a03`, `a04`, `a05`, `a06`.

```{describe} a01_preprocess_t1.sh <input_t1.nii[.gz]> <tp_root>

:Requires: nothing prior
:Tools: `fslreorient2std`, `synthstrip`, `N4BiasFieldCorrection`, `DenoiseImage`, `ImageMath`, `greedy` (via {envvar}`NM_GREEDY_SIMG` on the host), `ConvertTransformFile`, `antsApplyTransforms`; SynthSeg (`mri_synthseg` from {envvar}`NM_SYNTHSEG_SIMG` on the host, native in the container); templates {envvar}`NM_MNI_T1`, {envvar}`NM_MNI_MASK`
:Writes: `anat/t1/t1_reorient.nii.gz`, `t1_mask_nocsf.nii.gz` (SynthStrip `--no-csf` brain mask), `t1_n4.nii.gz`, `t1_n4_denoise.nii.gz` (the SynthSeg input), `t1_norm.nii.gz` (the preprocessed T1), `t1_norm_mni.nii.gz` and `t1_mask_mni.nii.gz` (MNI-space copies for QC), `t1_prepare.stamp`; `anat/segmentation/synthseg_labels.nii.gz`, `synthseg_prob{GM,WM,CSF}.nii.gz`, `synthseg_volumes.csv`, `synthseg_qc.csv`; `anat/registration/t1_to_mni_0GenericAffine.mat`
:QC checks: `brain_volume_cc`, `synthseg_qc_min`, `mask_icv_ratio`

In order:

1. Reorient to the standard (MNI-like) axis order. This permutes axes and
   does not resample.
2. Brain mask with SynthStrip `--no-csf`.
3. N4 bias-field correction inside the mask.
4. Denoise with `DenoiseImage -n Rician`.

   Steps 1 to 4 are `anat_prepare_t1.sh`, which step 0 also runs on the `synb0`
   route. When `anat/t1/t1_prepare.stamp` matches this T1 and the four steps'
   settings, a01 reuses their files instead of running them again, unless
   step 1 runs with `--force`.
5. SynthSeg on the N4-corrected, denoised T1, run as for the UKB priors:
   `--post --vol --qc`, no `--robust` or `--parc`. The posteriors are summed
   into GM, WM and CSF probabilities. CSF includes the ventricles. WM
   includes cerebellar WM and the brainstem.
6. Intensity normalization inside the mask:
   `ImageMath TruncateImageIntensity 0.005 0.995` (256 bins), then
   `ImageMath RescaleImage 0 100`. White matter lands near 88.
7. Affine to MNI ICBM152, for the QC images only.

`mask_icv_ratio` compares two independent tools: the SynthStrip mask volume
over SynthSeg's total intracranial volume.
```

```{describe} a02_preprocess_fa.sh <input_fa.nii[.gz]> <tp_root>

:Requires: a01 (reads `anat/t1/t1_norm.nii.gz`, `t1_mask_nocsf.nii.gz`). Not run in T1-only mode.
:Tools: `ResampleImage`, `greedy` (via {envvar}`NM_GREEDY_SIMG` on the host), `ConvertTransformFile`, `antsApplyTransforms`, `DenoiseImage`, `ImageMath`, `ThresholdImage`, the nm Python environment ({envvar}`NM_NM_VENV`)
:Writes: `anat/registration/FA_linregT1_0GenericAffine.mat` (rigid FA → T1; reused by stage a05 for MD/ICVF/ISOVF/OD, which share FA's native space); `anat/fa/FA_linregT1.nii.gz`, `FA_linregT1_nlm.nii.gz`, `FA_linregT1_nlm_extracted.nii.gz`, `FA_linregT1_nlm_extracted_1mm.nii.gz` (the registration input for stage a03)
:QC checks: none (`SKIP` row in T1-only mode)

The FA is registered rigidly to the 1 mm T1 with Greedy (6 DOF, NMI,
centre-of-mass start from the two brain masks, metric in the T1 brain mask),
and resampled onto the T1 at 2 mm isotropic (`BSpline[5]`). Why the FA and
not the b0: [Registration method](../../explanation/registration-method.md#diffusion-data-to-the-t1).
The FA is denoised in that 2 mm grid
(`DenoiseImage -n Gaussian`) and brain-extracted with the T1 mask. A linear
resample then brings it to the 1 mm T1 grid, and the 1 mm T1 mask is applied
again. Why a plain resample and not super-resolution:
[Registration method](../../explanation/registration-method.md#the-fa-channel).

This stage exists to compute the DWI → T1 transform and a good FA channel
for registration. The FA marker itself is resampled from the original input
in stage a05.
```

```{describe} a03_register_multispectral.sh <tp_root>

:Requires: a01, a02 (a01 only in T1-only mode)
:Tools: `greedy` (via {envvar}`NM_GREEDY_SIMG` on the host), `antsApplyTransforms`, `ConvertTransformFile`, the nm Python environment ({envvar}`NM_NM_VENV`); templates {envvar}`NM_UKB_T1`, {envvar}`NM_UKB_FA`, {envvar}`NM_UKB_MASK`
:Writes: `anat/registration/T1_NLregUKBB_0GenericAffine.mat`, `T1_NLregUKBB_1Warp.nii.gz`, `T1_NLregUKBB_1InverseWarp.nii.gz`; in intermediate-template mode also `T1_NLregIntermediate_0GenericAffine.mat`, `T1_NLregIntermediate_1Warp.nii.gz`, `T1_NLregIntermediate_1InverseWarp.nii.gz`, `intermediate_template.json`
:QC checks: `affine_det` (in intermediate-template mode, of the T1 → intermediate-template affine)

Multispectral (T1 + FA) registration to the UK Biobank template with
Greedy: a 12-DOF affine, then a deformable step, both with local NCC of
radius 4x4x4, T1 and FA weighted 1 each. The fixed mask is the template
brain mask, the moving mask `t1_mask_nocsf`. Greedy's affine is converted to
an ITK `.mat`, and `greedy -iw` writes the inverse warp, so the outputs have
the names and formats `antsRegistration` gave them. In T1-only mode the T1
is registered alone, with the same masks and output names. Why Greedy:
[Registration method](../../explanation/registration-method.md).

When the orchestrator exports `NM_INTERMEDIATE_ACTIVE=yes`
(`--intermediate-template`), the subject is registered to the intermediate
template instead. That warp is composed with the template's transform to
UKB into one displacement field, written as `T1_NLregUKBB_1Warp.nii.gz`,
with an identity `T1_NLregUKBB_0GenericAffine.mat`. Later stages read the
pair the same way in both modes. `intermediate_template.json` records the
template directory. `a03_compose_inverse.sh` then composes the inverse the
same way, into `T1_NLregUKBB_1InverseWarp.nii.gz`, so both modes write the
same files.
```

```{describe} a03_compose_inverse.sh [--force] <tp_root>

:Requires: a03 in intermediate-template mode
:Tools: `antsApplyTransforms`
:Writes: `anat/registration/T1_NLregUKBB_1InverseWarp.nii.gz`

Composes the UKB → subject inverse of a session registered through an
intermediate template into one displacement field: the inverse subject
affine, the subject's inverse warp, the inverse template affine and the
template's inverse warp, from `intermediate_template.json`. The field is
float32, on the subject's 1 mm T1 grid (`anat/t1/t1_norm.nii.gz`), about
140 MB. a03 calls it at the end of its intermediate-template branch. It
reads only files already on disk, so it can run alone on a finished a03
session; no registration is repeated. It does nothing if the file exists, unless `--force`. A direct-route session
without the file is an error: rerun a03.
```

```{describe} a04_compute_dbm.sh <tp_root>

:Requires: a03 (reads `T1_NLregUKBB_1Warp.nii.gz`, `T1_NLregUKBB_0GenericAffine.mat`)
:Tools: `CreateJacobianDeterminantImage`, `ANTSUseDeformationFieldToGetAffineTransform`, `antsApplyTransforms`, `DenoiseImage`, `ImageMath`, `bc`, the nm Python environment ({envvar}`NM_NM_VENV`); templates {envvar}`NM_UKB_T1_2MM`, {envvar}`NM_UKB_MASK_NO_CSF_VENT`, {envvar}`NM_MASK_2MM`
:Writes: `anat/registration/jacobians_abs.nii.gz`, `jacobians_rel.nii.gz` (1 mm UKB grid, not denoised); `anat/maps_ukb_space/maps_UKB_jacobians_abs.nii.gz`, `maps_UKB_jacobians_rel.nii.gz` (2 mm, denoised, not masked)
:QC checks: `jac_rel_sd`

Log-Jacobian determinant maps of the subject → UKB warp. All three terms
are natural logs:

| term | definition |
|---|---|
| `J` | `CreateJacobianDeterminantImage` of the warp, log and geometric |
| `lin` | ln det of `T1_NLregUKBB_0GenericAffine.mat` |
| `nlin` | ln det of the affine part of the warp, fitted inside {envvar}`NM_UKB_MASK_NO_CSF_VENT` |
| `jacobians_abs` | `J + lin`: the total volume change, head size included |
| `jacobians_rel` | `J − nlin`: the volume change with the warp's own global scaling removed |

Both maps are resampled to the 2 mm grid and denoised with `nm_denoise`
(scaled by the 99th percentile inside {envvar}`NM_MASK_2MM`, plus a fixed
offset of 3000 so that DenoiseImage also treats the negative, atrophied
regions). They are not mask-multiplied, because log-Jacobians are
legitimately negative where tissue shrinks.
```

```{describe} a05_resample_to_ukb.sh <tp_root> <fa_native> [--md <path>] [--icvf <path>] [--isovf <path>] [--od <path>]

:Requires: a01, a03, a04. `<fa_native>` is empty in T1-only mode. The diffusion maps are the **original native-space inputs**, not stage a02's output.
:Tools: `antsApplyTransforms`, `DenoiseImage`, `ImageMath`, `ThresholdImage`, `bc`, the nm Python environment; templates {envvar}`NM_UKB_T1`, {envvar}`NM_UKB_T1_2MM`, {envvar}`NM_MASK_2MM` (QC)
:Writes: in `anat/maps_ukb_space/`: `maps_UKB_mask.nii.gz` (T1 brain mask, 2 mm), `maps_UKB_probCSF.nii.gz`, `maps_UKB_probWM.nii.gz`, `maps_UKB_dti_FA.nii.gz`, and with the matching flag `maps_UKB_dti_MD.nii.gz`, `maps_UKB_noddi_ICVF.nii.gz`, `maps_UKB_noddi_ISOVF.nii.gz`, `maps_UKB_noddi_OD.nii.gz`; for stage a06 only, `maps_UKB_t1.nii.gz`, and on the 1 mm grid `maps_UKB_t1_1mm.nii.gz`, `maps_UKB_label_1mm.nii.gz` (SynthSeg labels), `maps_UKB_prob{CSF,WM,GM}_1mm.nii.gz`, `maps_UKB_jacobians_{abs,rel}_1mm.nii.gz` (stage a04's 1 mm maps)
:QC checks: `reg_dice_ukb_template`, `<marker>_mean_in_mask` (one per marker present)

Resamples every map onto the template's 2 mm grid.

- **Diffusion markers** are resampled and denoised with `nm_denoise` (scaled
  by their 99th percentile, `DenoiseImage -n Gaussian`), and only the
  denoised map is written. FA, MD, ICVF and OD are each multiplied by their
  own UKB-space mask: the marker's nonzero extent, brought into native T1
  space, intersected there with the SynthStrip brain mask
  (`t1_mask_nocsf.nii.gz`), then warped to UKB. ISOVF is multiplied by the
  SynthStrip mask alone (`maps_UKB_mask.nii.gz`), because ISOVF is nonzero
  in CSF, where the other markers are not.
- **Tissue probabilities** (SynthSeg CSF and WM) are the only maps that are
  not denoised, as in UKB training. They use `Gaussian[1.0,2.0]`
  interpolation and are not mask-multiplied. Steps 2–4 read the 2 mm maps:
  they are the normative models' tissue covariates.

`reg_dice_ukb_template` is the Dice overlap of `maps_UKB_mask.nii.gz` with
{envvar}`NM_MASK_2MM`. It is the check that catches a failed nonlinear
registration, which otherwise produces valid-looking maps.
```

```{describe} a06_render_qc.sh <tp_root> [qc_out_dir]

:Requires: a01, a05
:Tools: `antsApplyTransforms`; the DWI Python environment ({envvar}`NM_DWI_VENV`) running `a06_render_qc.py`; templates {envvar}`NM_MNI_T1`, {envvar}`NM_MNI_MASK`, {envvar}`NM_UKB_T1`, {envvar}`NM_UKB_MASK`, {envvar}`NM_UKB_SYNTHSEG_LABELS`, {envvar}`NM_UKB_FA`, {envvar}`NM_UKB_T1_2MM`, {envvar}`NM_MASK_2MM`
:Writes: `qc/anat/anat_native.png`, `ukb_anat.png`, and when `maps_UKB_dti_FA.nii.gz` exists `ukb_dwi.png`; into `qc_out_dir` instead when it is given
:QC checks: none

Three montages in the layout of the DWI QC images: one row per map, five
axial, two coronal and two sagittal slices placed from a template mask, so
every subject is cut at the same places.

| image | space, slices from | rows |
|---|---|---|
| `anat_native.png` | MNI-linear, {envvar}`NM_MNI_MASK` | T1; brain mask (red, 30 % opaque) on the T1; SynthSeg labels on the T1 |
| `ukb_anat.png` | UKB 1 mm, {envvar}`NM_UKB_MASK` | UKB T1 template and T1, both with the template's brain-surface and ventricle outline in red; SynthSeg labels on the T1; CSF probability |
| `ukb_dwi.png` | UKB 2 mm, {envvar}`NM_MASK_2MM` | UKB FA template and FA, both with the template's white-matter outline in red; MD, ICVF, ISOVF, OD (whichever exist). Every row is zero outside {envvar}`NM_MASK_2MM_DIL2`, the voxels steps 2–4 read, and ISOVF also where FA is 0, as step 2 does |

The T1 is scaled to its own 1st–99th percentile inside the mask. SynthSeg
labels are grouped into eight classes for display (ventricles, CSF, cortex,
cerebral WM, deep GM, cerebellar GM, cerebellar WM, brainstem), in spectral
colours. The red outlines come from {envvar}`NM_UKB_SYNTHSEG_LABELS`, the
SynthSeg labels of the UKB T1 template: the tissue/CSF boundary (every label
but background, CSF and ventricles counts as tissue), and the cerebral and
cerebellar white matter. The DWI markers use the fixed ranges of the DWI QC
images; probabilities 0–1 (magma); log-Jacobians −1 to 1.
```

```{describe} reg_intermediate_template_to_ukb.sh <t1.nii.gz> <mask.nii.gz|""> <out_prefix>

:Requires: the template T1; optionally its brain mask on the same grid
:Tools: the tools stage a03 uses
:Writes: `<out_prefix>0GenericAffine.mat`, `<out_prefix>1Warp.nii.gz`, `<out_prefix>1InverseWarp.nii.gz`
:QC checks: none

**Internal.** The registration worker behind
[voxnorm prep-intermediate-template](../cli/nm_prep_intermediate_template.md):
a Greedy affine + deformable registration of the template T1 to the UKB T1,
T1 only, local NCC of radius 2x2x2, with the UKB mask as the fixed mask and
the template mask (if given) as the moving mask. Not
meant to be run by hand; the template library calls it under a file lock.
```
