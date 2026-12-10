# Preprocessing in step 1

This page describes how step 1 prepares the T1 and the maps before they reach
the template. The commands are in the [preprocessing guide](../howto/anat.md).

## One tight brain mask, but SynthSeg sees the whole head

SynthStrip runs once on the reoriented T1 with `--no-csf`, which excludes CSF,
dura and vessels at the brain border. This mask is tighter than SynthStrip's
default mask. N4 fits its bias field inside it, the intensity normalization
takes its quantiles inside it, and the registration uses it. The border
setting is SynthStrip's default.

SynthSeg segments the bias-corrected, denoised T1 *without* the mask, as for
the UK Biobank training, so its CSF and ventricle classes are not cut off at
the mask border. Its posteriors are summed into three tissue probabilities:
CSF (ventricles included), grey matter, and white matter (cerebellar white
matter and brainstem included).

The two tools are independent. The `mask_icv_ratio` check uses this:
SynthStrip's mask volume over SynthSeg's intracranial volume is a stable
ratio, and a failure in either tool moves it.

## Intensity normalization

The T1 is normalized with two ANTs commands: `ImageMath
TruncateImageIntensity` (0.5 and 99.5 percentiles inside the mask), then
`RescaleImage 0 100`. No template is involved, and no later step reads
absolute T1 units. The truncation removes bright outliers, which would
otherwise crowd the intensity histogram of stage a02's registration of the
FA to the T1.

## Jacobian maps are denoised but never masked

Stage a04 turns the warp into two log-Jacobian maps:

- `jacobians_abs`: the log of the total volume change, subject to UKB,
  affine scaling included;
- `jacobians_rel`: the same with the warp's own global scaling removed.

All three log terms are natural logs, so the direct and
intermediate-template routes give the same maps.

Every diffusion marker is mask-multiplied after denoising. The Jacobians are
not: log-Jacobians are negative in regions of local shrinkage, and a "> 0"
foreground mask would zero out real brain voxels.

## Every marker is denoised, scaled to its own range

Stage a05 resamples every diffusion marker into the template's 2 mm grid and
denoises it with ANTs `DenoiseImage` (Gaussian noise model; these maps are
not magnitude images). Only the denoised result is written.

`DenoiseImage` has small absolute constants inside its adaptive filter, so a
map at a very small numeric scale is barely changed. MD (about 10⁻³ mm²/s) is
such a map. The shared helper `nm_denoise` (`src/lib/lib_common.sh`)
therefore divides each marker by its 99th percentile of absolute value inside
the brain and multiplies by 1000 before denoising, then undoes the scaling.

The Jacobians need one more step. `DenoiseImage` skips patches whose mean is
not positive, and log-Jacobians are mostly negative in older brains. A fixed
offset of 3000 after scaling makes the in-brain patches positive. The offset
is a constant, not set per subject, because the filter compares ratios of
patch means: the offset sets the filter's strength, which stops changing
above about 3000.

The tissue probabilities are **not** denoised. They are the normative models'
covariates, and the UK Biobank models were trained on probabilities that were
not denoised.

## Every diffusion marker inside the T1 brain mask

FA, MD, ICVF and OD are each zero outside two masks: their own native nonzero
extent (the DWI brain mask and field of view), and SynthStrip's brain mask
from the T1. The two are intersected in native T1 space, then warped to the
template. The DWI brain mask from `bet` can be loose; the T1 mask keeps
skull, dura and edge misregistration out of the matrices.

ISOVF uses the SynthStrip mask alone (`maps_UKB_mask.nii.gz`), not its own
extent, because ISOVF is nonzero in CSF, where the other markers are not.
Step 2 uses each subject's FA extent as a field-of-view proxy when it builds
the ISOVF matrix.

This masking has two effects. First, the UK Biobank training maps had no T1
mask. Zero means missing, so the mask drops voxels from the target cohort but
does not change the values of the voxels it keeps; edge voxels have fewer
subjects for ComBat and the transfer. Second, the mask is warped from each
subject's own brain. In an atrophied brain it ends inside the template's
cortical edge, so atrophied subjects lose more edge voxels than others:
missing data at the brain surface is related to atrophy.

The diffusion markers are resampled from their **original native-space
inputs**, not from stage a02's FA channel; stage a02 only computes the DWI →
T1 transform and the FA channel for registration.
