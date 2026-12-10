---
status: accepted
date: 2026-12-03
---

# A linear resample, not super-resolution, brings the FA to 1 mm

Stage a02 brings the denoised, masked 2 mm FA to the 1 mm T1 grid with a
linear resample (`antsApplyTransforms -n Linear`) and masks it again with the
1 mm T1 mask. The output, `anat/fa/FA_linregT1_nlm_extracted_1mm.nii.gz`, is
the FA channel of stage a03.

## Consequences

- No step reads absolute T1 units, so a01's 0–100 intensity scale needs to
  match no other tool's.

The method is described in
[Registration method](../explanation/registration-method.md#the-fa-channel).
