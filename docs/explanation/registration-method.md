# Registration method

Stage a03 registers each subject to the UK Biobank (UKB) template. The
normative models read the DBM and tissue maps in that space, so this
registration feeds every model input. Two smaller registrations come before
it: the diffusion data to the T1 (stage a02), and the T1 to MNI for QC images
(stage a01). All three use Greedy.

## Subject to the UKB template

Stage a03 uses Greedy with these settings:

- two channels: the normalized T1 and the FA (on the 1 mm T1 grid), weight 1
  each, against the UKB T1 and FA templates;
- a start that aligns the centres of mass of the brain masks;
- a 12-DOF affine (100x50x10 iterations), then a deformable step
  (100x70x40 iterations), both with local normalized cross-correlation (NCC),
  radius 4x4x4;
- Greedy's default smoothing (`-s 1.732vox 0.7071vox`);
- the UKB template brain mask as the fixed mask, and the subject's SynthStrip
  mask (`t1_mask_nocsf`) as the moving mask.

Local NCC compares the two images in a small window around each voxel, so it
tolerates contrast differences between scanners.

The result is written as ANTs-style files (`T1_NLregUKBB_0GenericAffine.mat`,
`T1_NLregUKBB_1Warp.nii.gz`, `T1_NLregUKBB_1InverseWarp.nii.gz`). Stages a04,
a05 and step 4's native-space output apply them with `antsApplyTransforms`.

### Through an intermediate template

With `--intermediate-template`, the subject is first registered to a
study-specific template with the same settings. A fixed Greedy registration
maps that template to UKB (NCC 2x2x2, T1 only). It is computed once per
template by
[voxnorm prep-intermediate-template](../reference/cli/nm_prep_intermediate_template.md).
The two steps are composed into one displacement field, so the data are
resampled once. The affine file is then an identity, and the whole mapping is
in the field.

### T1 only

With `--t1-only`, the subject has no FA. The T1 alone is registered to the UKB
T1, with the same settings and masks.

## Diffusion data to the T1

Stage a02 finds one rigid transform from the diffusion native space to the
T1. Every diffusion marker (FA, MD, ICVF, ISOVF, OD) goes to UKB space
through it.

- Greedy, rigid (6 DOF), normalized mutual information (NMI), FA to the 1 mm
  T1. NMI suits two images with different contrasts.
- The start aligns the centres of mass of the T1 brain mask and the FA brain
  mask (FA > 0). The metric is limited to the T1 brain mask.
- The FA is the moving image, not the b0. On the `synb0` route the b0 carries
  distortion that the synthetic fieldmap leaves near the brain edge; the FA
  depends more on the deep white matter.

### The FA channel

Stage a02 prepares the FA channel of stage a03:

1. resample the FA onto the T1 at 2 mm, close to the FA's native resolution
   (`BSpline[5]`);
2. denoise it there (`DenoiseImage -n Gaussian`);
3. mask it with the T1 brain mask;
4. resample it linearly to the 1 mm T1 grid, set negative values to 0, and
   mask it again with the 1 mm T1 mask, which gives a smooth brain edge.

## T1 to MNI (QC only)

Stage a01 registers the T1 to the MNI ICBM152 template with a Greedy affine
(12 DOF, NCC 4x4x4, both brain masks, centre-of-mass start). Only the QC
images use it.

## Repeatability

Greedy's rigid and affine steps sample points at random (`-jitter`, with no
seed), so two runs of step 1 give slightly different transforms. See
[Limitations](status-and-limitations.md).
