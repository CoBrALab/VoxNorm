# The transfer method in step 4

Step 4 extends pretrained UK Biobank normative models with your cohort's
controls instead of discarding them or refitting from scratch. This page
explains why, and why the covariate mapping is hard-coded the way it is. The
commands are in the [transfer guide](../howto/normative-transfer.md).

## Extension, not re-fitting

For every voxel, PCNtoolkit synthesizes *N* points from the pretrained UKB
Bayesian linear regression model, merges them with your adaptation rows (`hc_adaptation == 1`, `qc == 1`), and
refits the same model template on the union. The synthesized points carry the
UKB prior forward; a plain refit on your controls would throw the prior away,
and a plain predict would mis-score every subject whose scanner or cohort
sits slightly off UKB.

**N is the one knob that matters**, because it sets how much the prior counts
against your cohort. `--n-synthesized` defaults to `max(n_HC, 100)`, so the
prior and your controls carry roughly equal weight. Raise it to hold closer to
UKB, lower it to let a cohort-specific age or tissue relationship come through,
or pass `full` for the entire UKB training set.

The synthesis is random, and step 4 seeds it (`--seed`, default 123) at
every voxel, so a re-run on the same data gives the same z-scores.

Every subject, control or not, is then run through the extended model. Fit
metrics are computed in-sample and are optimistic by construction; `--cv K`
adds a K-fold out-of-sample pass (5 folds by default), which fits K + 1
extensions per voxel instead of one.

The same bias affects the controls' z-scores. The extension is fitted to
them, so their z-scores are too narrow: the per-scan SD of the controls' z
falls below 1. A comparison of patients with
controls on those maps would make the controls look more uniform than they
are. Under `--cv`, each control is also scored by the fold model that did
not see it, and the volumes are made from these out-of-fold z-scores
(`zscoreOOF`). Patients, and repeat scans of a control that were left out of
the extension, are scored by the full model in both cases, because no model
was fitted on them.

## Fitting from scratch

`--mode fit` is the plain refit that extension avoids: each voxel's model is
fitted on the controls alone, with no prior. It was added to fit UK Biobank
itself. Fitting the UKB models with the pipeline makes them the pipeline's
own output, built from the same matrices, masks and covariate handling as
every other run.

The prior does not always help a smaller cohort. A prior helps when the
cohort resembles UK Biobank and has too few controls to estimate the
relation alone. When the cohort differs, for example in age range,
scanners or acquisition, the synthesized UKB points pull its models toward
a relation that fits it less well. A cohort with a few hundred controls
can be better served by models fitted from scratch. Run `--cv` on both
modes and compare the out-of-fold fit to choose.

For that reason the design is not a choice of the run. It is the design of
the UKB SynthSeg training that made the priors, fixed in `n01_design.py`:
the same covariates, B-spline bases, variance model, warp, scaling and
optimiser settings. The pipeline's self-test checks that the templates it
builds are the ones stored with the priors. A fit run on UK Biobank
therefore makes the same kind of model as the priors, and an extension or
an apply run treats the two the same way.

Without a prior there is also no prior range. An extended model can score an
80-year-old from a cohort of 60-year-olds, because the synthesized UKB points
carry the older ages into the fit. A model fitted from scratch has seen only
the controls' ages and tissue values, so its support is their range, and
every subject outside it is clamped. The cross-validation folds follow the
same rule: a held-out control outside its training folds' range is clamped
to it. A B-spline past its last knot extrapolates with confidence and
without any meaning, so no z-score in this mode comes from one.

## Why the tissue covariates differ between voxels

The pretrained UKB models are the SynthSeg design: covariates age, log CSF
probability and log WM probability, batch effects sex, scanner and sequence.
Both tissue covariates have a B-spline basis, so the models can follow a
non-linear relation between tissue fraction and the marker.

Not every voxel kept both tissue covariates. Training included a tissue
probability at a voxel only if its mean and its SD across the UK Biobank
subjects were both above 0.01, and it was not constant after the MAD clip.
Where the probability is near zero everywhere (CSF deep in the white
matter) or nearly the same in everyone, it carries no information and its
basis cannot be fitted, so it was left out. A voxel's model therefore uses age plus both, one or
neither of the tissue covariates, and step 4 builds each voxel's covariate
table from the model's own list. On the FA models, all four combinations
occur. Under `--mode fit` the same rule runs on the cohort's own controls,
so the selection at a voxel can differ from the priors'.

The tissue probabilities are not denoised, in step 1 or in UK Biobank,
because they are covariates rather than outcomes: denoising them would
change the relation the models learned.

## Why the combat input hard-codes scanner and sequence

When step 4 runs on harmonized matrices, every row is given `Scanner = Other`
and `Sequence = UKB` rather than your original values.

`Sequence = UKB` is an existing level in every pretrained model, so no new
sequence effect is created, and your cohort's single residual offset is
carried by Scanner alone. Hard-coding the Scanner level — instead of passing
your original, uncollapsed table — means a user cannot silently reintroduce
per-scanner levels that ComBat already removed. The demographics table under
`--combat` therefore requires `batch` to exist but ignores its values.

## Why the control sample is cross-sectional, always

The synthesize-and-merge step has no notion of repeated observations from the
same subject, so a control with several adaptation timepoints would just
over-weight that subject at every voxel. Only one adaptation row per `id` is
kept: the youngest (lowest `age`) by default, or the oldest with
`--hc-one-per-subject oldest`. The rest leave the adaptation sample
and stay in the prediction set. The flag chooses which row, but the rule
cannot be turned off, unlike step 3's
equivalent rule — a per-voxel model refit does not tolerate duplicated
observations the way a location/scale estimate does (see
[the ComBat method](combat-method.md)). When the rule changes anything, a
warning prints and `n_hc_rows_input` / `n_hc_rows_used` record it in the QC
table.
