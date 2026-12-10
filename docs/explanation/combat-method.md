# The ComBat method used in step 3

This page describes what step 3 estimates. The
commands and the QC plots are in the
[harmonization guide](../howto/harmonize-combat.md); the prior file layout is in
[File formats](../reference/file_formats.md).

## A prior, not a refit

The estimator is ComBat-Predict (CB-Predict; Xin et al. 2026), which extends
empirical-Bayes ComBat (Johnson et al. 2007) to a new site: the site's batch
effects are estimated against an existing ComBat model, here the UK Biobank
prior, without refitting that model. The steps:

```text
stand_mean = grand_mean + covars @ beta_bio          UKB standardization target
R          = (Y - stand_mean) / sigma                standardized residual
gamma_hat, delta2_hat  = per-batch mean and variance of R on healthy-control rows
gamma*, delta*         = empirical-Bayes shrinkage of those toward pooled hyperparameters
Y_corrected = (R - gamma*) / delta* * sigma + stand_mean
```

Only the batch location and scale (γ, δ) are removed. `grand_mean`, `beta_bio`
(the age and sex effects) and `sigma` all come from the UKB prior and are
never re-fit. That is the point: refitting them on a small cohort would let
the cohort's own demographics redefine the UKB scale the normative models were
trained against.

γ and δ are estimated on the cohort's adaptation sample and then applied to
every row, so every subject is standardized onto the UKB scale while age and
sex effects are preserved. The adaptation sample is the rows with
`hc_adaptation == 1` and `qc == 1`: usually healthy controls whose scans
passed quality review. Estimating on controls only keeps disease-related
variance out of the batch correction.

The two columns answer different questions. `hc_adaptation` says whether a
person belongs in the reference sample. `qc` says whether the scan is usable
at all. A `qc = 0` row stays in the output, so the harmonized matrix keeps
the same rows as step 2's matrix, and the analysis drops it later. The
pipeline never sets `qc` itself: the QC report in `<output-dir>/qc/` lists
the flags, and the user decides.

Two kinds of scan never reach the output. An incomplete scan (step 1 did not
finish, or the marker's map is missing) has zeros where its values should
be, so nothing about it can be corrected or scored. A `batch` level with
fewer than `--min-per-batch-hc` adaptation rows has no usable γ/δ. Passing
its rows through uncorrected would put unharmonized values into a
harmonized matrix, so the step leaves them out instead. Steps 3 and 4 drop
both kinds, and you do not need to set `qc` for them. The hyperparameters are
pooled over every voxel in the run, across the whole-brain.

## Fitting once and applying later

After the fit, the correction of a scan depends on four things only: its
age, its sex, its batch, and the fitted model (γ\*, δ\* and the UKB prior).
It does not depend on the other scans. So step 3 can save the model and
correct new scans with it later, with `--mode apply`, and the result is the
same as if those scans had been in the fit. This is useful when a study
keeps scanning on the same scanners, or when a second cohort shares them.
The new scans need no controls of their own.

The model file holds a copy of the prior arrays (`grand_mean`, `beta_bio`,
`sigma`). Without that copy, a later run could pair the model with a
different prior and give wrong values with no warning. The copy also means
`apply` does not need the 298 MB of prior files.

A model can only correct the batches it was fit on. A new scanner or
protocol is a new batch with an unknown γ/δ, so its scans are left out.
To add a batch, fit again on the controls of all batches. A batch's γ/δ
uses only that batch's own controls, but the voxel gate does not. It
corrects a voxel only where at least two batches have enough controls. A
new batch can therefore change which voxels are corrected for the old
batches. A new fit is the simple way to keep one rule for the whole
cohort.

A model also assumes that a batch stays the same over time. A scanner
upgrade or a protocol change makes a new batch. If the new scans include
controls, give them `hc_adaptation = 1`. The QC then shows how well they
match the UKB scale after the correction, which is a check that the model
still fits.

## Why the control rule is opt-in here

`--hc-one-per-subject oldest|youngest` keeps one adaptation scan per
subject and sets `hc_adaptation = 0` on that subject's other rows. Those rows
are still harmonized; they just do not contribute to γ/δ. A `qc = 0` scan is
never the one kept, so a failed scan cannot push out a usable one.

This mirrors the same rule in step 4, where it is always on. The difference in
strength is deliberate: location/scale estimation tolerates repeated
observations from one subject far better than a from-scratch model refit
does, so the risk duplicates pose here is mild and the choice is left to the
user. Step 4 always keeps one row per subject (the youngest by default) — see
[the transfer method](normative-transfer-method.md).

Neither choice is neutral. `youngest` gives the controls least likely to be
in a preclinical stage. `oldest` keeps the scans whose later visits have not
yet confirmed healthy status. In a longitudinal cohort that changed scanners
or protocols between visits, the choice also moves controls between `batch`
levels, and can leave a batch with very few controls. Check the per-batch
counts that step 3 prints before you choose.

## References

- Johnson WE, Li C, Rabinovic A (2007). Adjusting batch effects in microarray
  expression data using empirical Bayes methods. *Biostatistics* 8(1):118–127.
  <https://doi.org/10.1093/biostatistics/kxj037>
- Xin Y, Gardner M, Tustison N, et al. (2026). ComBat-Predict enhances
  generalizability of neuroimaging models to new sites. *Human Brain Mapping*
  47(8):e70546. <https://doi.org/10.1002/hbm.70546>
