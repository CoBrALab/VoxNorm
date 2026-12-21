# Limitations

What a user needs to know before trusting results.

## The priors are not public yet

The UK Biobank ComBat priors and pretrained normative models are not
publicly available yet. Until they are, step 3 and step 4's `extend` mode
cannot run; step 4's `fit` mode fits models on your own controls instead.
See [Installation](../installation.md#external-assets).

## QC thresholds come from a small sample

The anatomical checks rest on 187 step-1 sessions, the DWI marker means on
only 11, and the eddy checks on two subjects. What each threshold detects,
and why no threshold says anything about normality, is in
[Quality checks and thresholds](quality-and-thresholds.md). Pool the
`checks.tsv` files of your cohort to recalibrate them.

## Step 1 results change slightly from run to run

Greedy's rigid and affine registrations sample points at random (`-jitter`,
with no seed), so the FA-to-T1 transform moves by about 0.02 mm between
runs, and every later stage inherits the change. With more than 1 thread, the
ANTs tools (from `DenoiseImage` in a01 on) add differences of their own. The
thread count changes the maps about as much as a rerun does. Voxelwise, two
runs of the same session correlate at about 0.99.

## T1-only registration

`--t1-only` registers on the T1 channel alone. The UKB-space maps and the
normative models were built from T1 + FA registration, so a T1-only
subject's warp, and therefore its DBM and tissue maps in template space, can
differ from a T1 + FA subject's. Steps 2 to 4 have not been checked against
T1-only outputs, which have no FA map.

## Native-space z-score volumes

Step 4 can warp the z-score volumes back to each subject's T1. Check this
output on your data before you trust it: warp a known template-space map back
and compare it with its native original.

## Inputs

- **BIDS fieldmaps are read only for the DWI reverse b0.** A `fmap/*_epi`
  with `IntendedFor` and the opposite phase encoding is used for `topup`.
  Other fieldmap types (phase-difference, magnitude) are not read.
- **No example dataset is bundled.** A first run uses your own data.
- **Without a reverse scan, some distortion remains.** The `synb0` route's
  field has about a quarter less amplitude than the `topup` field of the
  same session. Use a reverse scan where you have one. See
  [DWI distortion correction](dwi-distortion-correction.md).

## Container

- **Step 0 runs in the container, but its output has not
  been compared with a host install.** Steps 1 to 4 have been compared with
  a host install on one cluster. Steps 2 to 4 gave
  identical output. Step 1 agreed as closely as two host runs agree with
  each other.
