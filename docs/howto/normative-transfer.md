# How to score subjects against the normative models

`voxnorm normative` is the last step. It predicts a z-score for
every subject at every voxel: how far this brain sits from the normative
expectation for its age, sex and local CSF partial volume. The z-scores are
written as whole-brain matrices and as per-subject volumes.

You choose how with `--mode`, which is required. `--mode extend` **extends**
each pretrained UK Biobank model with your cohort's own healthy controls
first, and saves what it fits. `--mode fit` builds new models from your
controls alone, with no priors.

```bash
voxnorm normative --demographics demographics.tsv --mode MODE [--combat] \
  --matrices results/.matrices --results nm_results/ \
  [--marker NAME ...] [--n-synthesized N|full] [--cv [K]] \
  [--space ukb|native|both] ...
```

Full option list: [voxnorm normative](../reference/cli/nm_4_normative.md).
It needs the pretrained models, which are not bundled; see
[External assets](../installation.md#external-assets).

## Extension, not re-fitting

For every voxel, step 4 synthesizes *N* points from the pretrained UKB
model, merges them with your adaptation rows (`hc_adaptation == 1`, `qc == 1`), and refits on the union; every
subject then gets a z-score, a predicted value, a predictive SD and a
covariate-range flag. **N (`--n-synthesized`) is the one knob that matters**:
it defaults to `max(n_HC, 100)`, so prior and controls weigh roughly equally;
raise it to hold closer to UKB, lower it for a cohort-specific relationship,
or pass `full` for the entire UKB training set. Why the method is built this
way: [The transfer method in step 4](../explanation/normative-transfer-method.md).
Fit metrics are computed in-sample; `--cv K` adds a K-fold out-of-sample pass
(`--cv` alone: 5 folds), which fits K + 1 extensions per voxel instead of one.

## The three modes

`--mode` selects where the fitted model comes from, and is required. Everything else — the
covariate handling, the outputs, the QC table — is identical across all three.

| mode | fits anything? | model comes from | use it to |
|---|---|---|---|
| `extend` | yes | the UKB priors + your controls | do the normal thing, and keep the result |
| `fit` | yes | your controls alone | build normative models for a large cohort (UK Biobank itself), with no priors |
| `apply` | no | the store `--models` names: the UKB priors, or what an `extend` or `fit` run saved | re-score without refitting, score a *new* cohort against existing models, or score against UKB itself |

### Fitting from scratch

`--mode fit` reads no priors. At every voxel it fits a new model on your
controls with the design the UKB priors were trained with: Age plus the
log tissue probabilities, a cubic B-spline per covariate, a fixed offset per
sex, scanner and sequence level, and a SinhArcsinh warp. It keeps a tissue
covariate at a voxel only where the controls' probability has a mean and an
SD above 0.01, the rule of the UKB training. The selection therefore comes
from your controls, and can differ from the priors' at the same voxel.

```bash
voxnorm normative --demographics demographics.tsv --mode fit \
  --matrices results/.matrices --results nm_results_fit/ --cv 10
```

Use it to fit UK Biobank itself, or when your cohort's controls may be
better served without the UKB prior. Which mode is better depends on the
cohort and the marker, so compare them: run both with `--cv` and compare
the out-of-fold metrics and `z_sd_per_subject_hc_oof`.

A fitted model has no prior range, so its support is the controls' own range
of each covariate. Subjects outside it, Age included, are clamped and counted
(`n_subjects_age_clamped`). Under `--cv`, each held-out fold is clamped to its
training folds' range in the same way. Nothing is extrapolated.

`--n-synthesized` is refused; `--min-hc`, `--min-level-hc` and
`--hc-one-per-subject` work as under `extend`. The models are saved in the
same place and format as extended models, so `--mode apply` reads them
back.

### Fitted models are always saved

Every `extend` or `fit` run writes what it fitted to `--models-out` (default
`<--results>/extended_models`): one nmzarr store per marker,
`Models_n<MARKER>.zarr`, in the format of the priors, and
`levels_<MARKER>.json`, the batch levels the models were fit with. There is
no flag to turn this off: without the models a run cannot be re-scored,
inspected, or applied to anyone else, and refitting 300,000 voxels to recover
them costs far more than the disk does.

Budget roughly **0.9 GB per marker**, about 6 GB for a full seven-marker run.

Because the format matches, reapplying them needs no conversion step:

```bash
# fit and save
voxnorm normative --demographics results/.combat/demographics_combat.tsv --combat \
  --mode extend --matrices results/.matrices --results nm_results/ --marker MD

# re-score against exactly those models
voxnorm normative --demographics results/.combat/demographics_combat.tsv --combat \
  --mode apply --models nm_results/extended_models \
  --matrices results/.matrices --results nm_results_reapplied/ --marker MD
```

Run on the same cohort, that second command reproduces the first's matrices
**bit for bit**. It is worth knowing why: an extended model's covariate ranges
are registered from the merged cohort-plus-synthetic data, and the synthetic
draw only approximately reaches the prior's own limits, so those ranges wobble
with the random seed. `extend` therefore stamps the exact support range into
each model before saving it, and `apply` clamps against that.

### Applying saved models

`--mode apply` scores every scan against the store `--models` names, with no
fitting. `--models` is required: the priors store, or the `--models-out` of
an `extend` or `fit` run.

`apply` refuses `--cv` and `--n-synthesized` — both describe a fit that is
not happening — and ignores `--min-hc`, since a voxel with no cohort controls
is still perfectly scorable by an already-fitted model. That last point is
why an `apply` run typically scores *more* voxels than the `extend` run its
models came from.

`apply` fits nothing, so it writes only `z_mat/` and the per-subject volumes:
no `models_metrics/` and no `qc/normative/`. A rerun into a folder that holds
an earlier `extend` or `fit` run's metrics and QC files removes them, because
they describe other z-scores. The run ends with a summary for each marker:

- scans scored;
- voxels scored, voxels with no data in any scan, voxels with no UKB model;
- scan × voxel cells left unscored because the voxel's model does not know
  the scan's scanner level;
- scans relabelled onto the store's levels (see below);
- scans with age clamped, and by how many years at most. The per-scan values
  are in `z_mat/scans_<marker>.tsv`.

To check that a model suits a new cohort's controls (do they score N(0, 1)?),
run `extend` on that cohort and read its QC.

A model can score a scan only at a batch level it was fit with. For Scanner
and for Sequence, `apply` compares the cohort's levels with the store's:

- **The store knows some of them.** Scans from the unknown levels are left
  out, and the log lists the levels. This is the usual case when
  you re-score a cohort against its own `extend` or `fit` models.
- **The store knows none of them.** Every scan is relabelled onto the
  store's most common level, the one with the most training rows. This is
  the case for the UKB priors, or a store fitted on UK Biobank: no cohort
  scanner is a UKB scanner. The summary names the level, for example
  `Scanner=cheadle`. See
  [Scoring against the UKB models](#scoring-against-the-ukb-models).

**Scoring a different cohort.** `apply` does not require the cohort it is
given to be the one the models were fit on — that is the main reason to use
it. Things to know when the cohorts differ:

- Only scans from batch levels the models were fit with can be scored, as
  above. To score a new site against extended models, run `extend` on a
  cohort that includes its controls.
- The support range comes from the saved model, so the new cohort is clamped
  to what the *original* extension actually saw. Subjects outside it are
  clipped and counted, exactly as they should be.
- The ±4·MAD trim, by contrast, is recomputed from the new cohort's own
  controls (or all its rows, if it has none). That is deliberate: the trim removes within-cohort artifacts, so
  it should be relative to the cohort being scored, and the support clamp
  immediately downstream is what enforces consistency with the model.
- The new cohort's batch levels must be ones the saved model carries. In
  practice that means running it through ComBat the same way, so both land on
  `Scanner = Other`, `Sequence = UKB`.

### Scoring against the UKB models

`--mode apply --models <the priors store>` scores your cohort against the UKB
priors as trained, so a z-score means "far from UKB", not "far from this
cohort's own controls". The same holds for a store `--mode fit` made from UK
Biobank.

This assumes **your data has been ComBat-harmonized to UKB** (step 3).
Without that, any residual site offset is read as a deviation; the run warns
and records `combat_input=no` in the QC table rather than refusing, since you
may have harmonized some other way.

The UKB models know only `Scanner ∈ {cheadle, reading, newcastle}` and
`Sequence = UKB`, so every scan is relabelled onto the most common:
`Scanner = cheadle` (and `Sequence = UKB` without `--combat`; with it, the
sequence already is `UKB`). That choice also suits ComBat.

ComBat harmonizes to the **sample-size-weighted UKB grand mean**, not to any
one site. The models have no grand-mean level, only the three sites; cheadle
holds about 55% of the UK Biobank sample and is the site closest to the grand
mean. The run's closing summary names the level used.

## Inputs

Besides the marker matrix, the two tissue matrices from step 2 are
required, `probCSF.parquet` and `probWM.parquet`, read from the same
`matrices/` folder. They are
realigned to the marker matrix by `(id, timepoint)` rather than assumed to
be in the same order.

The SynthSeg CSF and WM probabilities are model covariates. Each voxel's UKB
model uses age plus whichever of the two its training kept, so a voxel may
use both, one or neither ([why](../explanation/normative-transfer-method.md#why-the-tissue-covariates-differ-between-voxels)).
Each is log-transformed (`log(p + 1e-6)`, as in training), then trimmed and
clamped as described under
[Covariate support](#covariate-support-nothing-is-extrapolated). How far
outside the supported range a subject started is kept as
`csf_outside_range` and `wm_outside_range` (signed, 0 when inside, NaN where
the voxel's model does not use that covariate), so you can tell an
extrapolated z-score from an interpolated one.

## Covariate support: nothing is extrapolated

PCNtoolkit expands its B-spline basis with `extrapolate=True`. Past the last
knot it does not refuse or widen its uncertainty — it returns a confident,
meaningless number. A cohort older than the UKB priors' ceiling (they span
ages 45–80) would otherwise be scored off a polynomial continuation of the
age curve.

Two guards run, in every mode. Both take their reference from the **control
sample**, so that a control is fit and scored at the same value:

1. **Robust trim.** Each log tissue probability is clipped to median ± 4·MAD,
   with the median and MAD computed on the control sample and the resulting
   bounds applied to every row.
2. **Support clamp.** Each covariate is then clipped into the range the fitted
   model actually supports: the model's own covariate range **unioned with the
   range the control sample spans**. Rows in the control sample are exempt.

The union is the point. A control older than 80 was part of the refit, so the
extended model *has* seen that age and clamping it back to 80 would throw away
a real observation. Conversely the prior's range survives even where your
cohort is narrower, because the synthesized UKB points carry it into the
refit. Under `apply` nothing is refit, so the support is the applied model's
own range alone — which for a saved `extend` model is exactly this union,
stamped in when the model was saved.

In practice this often clamps nothing under `--mode extend`: if your controls
span your cohort's full age range, there is no extrapolation to remove. It
bites hardest under `--mode apply` with the UKB priors, where the support is
the UKB range and nothing widens it.

Age clamping is reported per subject in `z_mat/scans_<marker>.tsv`
(`n_voxels_age_clamped` varies by scan, because the support is per-voxel) and
summarized in the QC table as `n_subjects_age_clamped`, `n_obs_age_clamped`
and `max_age_excess_years`. Tissue-probability clamping is reported per
voxel in the `csf_outside_range` and `wm_outside_range` matrices, and drawn
in `qc/normative/clamping_<marker>.png`.

## Which matrices, and what the demographics must contain

By default the raw matrices `<marker>.parquet` are modelled. Pass `--combat` to
model the harmonized `<marker>_combat.parquet` instead. Step 4 reads it from
`matrices/` of step 3's default output folder (`.combat/`, beside
`--matrices`); `--combat-dir` names another step-3 output folder. That choice changes the
demographics contract, because it changes what is left to model:

| | input matrix | required columns | how batch is handled |
|---|---|---|---|
| default | `<marker>.parquet` | `id timepoint age sex hc_adaptation qc scanner sequence` | `scanner` and `sequence` are used as given: nothing has removed site effects, so the extension has to model them. A level with fewer than 5 controls is left out with all its scans (`--min-level-hc`) |
| `--combat` | `<marker>_combat.parquet` | `id timepoint age sex hc_adaptation qc batch` | `batch` must be present and non-empty but its values are ignored; every row gets `Scanner = Other`, `Sequence = UKB` |

Why the hard-coding under `--combat`: [the transfer
method](../explanation/normative-transfer-method.md#why-the-combat-input-hard-codes-scanner-and-sequence).
The column-level contract (types, matching, fatal mismatches) is the same one
as step 3, in
[File formats](../reference/file_formats.md#demographics-table).

### The control sample is cross-sectional, always

One adaptation row per `id` fits the extension; the other rows of that `id`
still get a z-score. By default it is the **youngest** (lowest `age`) row. To
use the oldest row, add `--hc-one-per-subject oldest`. You cannot turn the
rule off. When it changes anything, n01 prints a warning, and the QC table
records `hc_one_per_subject`, `n_hc_rows_input` and `n_hc_rows_used`. Why:
[the transfer method](../explanation/normative-transfer-method.md#why-the-control-sample-is-cross-sectional-always).

## Output

```text
nm_results/
├── z_mat/
│   ├── zscore_<marker>.parquet            one row per subject, one column per masked voxel,
│   │                                      NaN where the voxel was not modelled
│   ├── csf_outside_range_<marker>.parquet
│   ├── wm_outside_range_<marker>.parquet
│   ├── zscoreCV_<marker>.parquet          --cv only: controls' out-of-fold z
│   ├── zscoreOOF_<marker>.parquet         --cv only: zscore, controls out-of-fold
│   ├── scans_<marker>.tsv             per scan: control flag, batch levels, age clamping
│   └── ids_<marker>.txt               (id, timepoint), same row order
├── extended_models/                      --mode extend and fit only
│   ├── Models_n<MARKER>.zarr             the fitted models (nmzarr store)
│   └── levels_<MARKER>.json              the batch levels they were fit with
├── models_metrics/metrics_<marker>.tsv   per-voxel fit metrics (not --mode apply)
└── qc/normative/                         not --mode apply
    ├── stats_<marker>.tsv                run-level QC
    ├── metrics_<marker>.png              QC metrics: tissue densities, % flagged, brain maps
    ├── clamping_<marker>.png             % of scans with a tissue covariate clamped
    ├── calibration_<marker>.png          controls' z against N(0, 1)
    ├── coverage_<marker>.png             where z is missing or extrapolated
    └── flags_<marker>.tsv                the % flagged behind the figure
```

Per-subject volumes do **not** go under `nm_results/`. Each subject's own
directory (the `dir` column of the manifest) receives
`maps_deviations/nm_zscore_<marker>_UKB.nii.gz` and
`maps_deviations/nm_zscore_<marker>_native.nii.gz`. The manifest is required
for every `--space`, since it is what says where each subject's directory is.

Only the z-score becomes a volume. `yhat`, `sd` and the two outside-range
matrices are diagnostics for it. "Native" is the subject's own T1 grid at **2 mm
isotropic**, the resolution the z-scores actually carry, reached by inverting
stage a03's registration (both the direct and the intermediate-template route
are handled). A subject with neither inverse available is warned about and
skipped for native space only.

## Reading the QC table

`--mode extend` and `--mode fit` write the QC table and figures; `--mode
apply` writes neither.

`z_mean_per_subject_hc` and `z_sd_per_subject_hc` are the first numbers to
look at. The extension is fit so that your own controls score approximately
N(0, 1). A mean away from 0 or an SD far from 1 means the covariate mapping,
the batch mapping or `--n-synthesized` is wrong, not that your cohort is
unusual. An SD somewhat below 1 is expected with a small control set, which
partly fits its own noise.

The voxel tally always sums to the total:
`n_voxels_modelled + n_voxels_skipped_few_hc_or_split + n_voxels_no_ukb_model + n_voxels_errored`.
Voxels are skipped individually, never a whole run. `n_voxels_no_ukb_model`
counts voxels the UKB training run itself never modelled, which is normal
near the brain edge. `n_voxels_ill_conditioned` counts numerically shaky
fits; some is normal, but a count approaching `n_voxels_modelled` means the
cohort is too small for stable per-voxel fits.

Fit metrics in `metrics_<marker>.tsv` are suffixed `_insample`: measured on
the model's own training rows, and therefore optimistic. `--cv` adds
`_cv_mean`/`_cv_median`/`_cv_sd` columns and the `zscoreCV` and `zscoreOOF` matrices; the
volumes are then made from `zscoreOOF`, so the controls' volumes show
out-of-fold z. The stats table
summarizes each metric as both a mean and a median across voxels; a handful
of degenerate fits pulls the mean toward implausible values while the median
stays readable, so the console prints medians only.

## Reading the QC figures

Stage n03 draws four figures per marker in `qc/normative/`. Each subtitle
states the number of controls and which metrics and z it shows. To redraw
them without refitting, run the stage script `n03_qc_figures.sh --marker
<marker> --results <results> --matrices <matrices>` (see
[Run a stage script](../installation.md#run-a-stage-script-or-selftest)).

**Run `--cv` before you judge the figures.** Without it, the fit metrics are
in-sample and the controls' z comes from the rows the extension was fitted
on. That z is too narrow: the z SD row and the |z| > 1.96 row then flag many
voxels for being *too good*, not too bad.

Start with `calibration_<marker>.png`:

1. The pooled histogram should follow the N(0, 1) curve, and the QQ line
   should follow the diagonal. Heavy tails in the QQ plot mean that more
   controls are extreme than the model predicts.
2. In the boxplots by scanner level, the medians should sit near 0 (mean z)
   and near 1 (SD of z). If one level is offset, the batch mapping is wrong
   for that level.
3. In the mean-z-versus-age plot, the controls should be flat around 0. A
   trend with age means the age effect does not fit this cohort.

Then read `metrics_<marker>.png` row by row. Each bar title states the
threshold, and `flags_<marker>.tsv` holds the same values.

- **EXPV, Rho, SMSE, MSLL:** a voxel past the threshold is predicted worse
  than by the mean, by a clear margin. Such voxels are common in CSF and at
  the brain edge. Look for clusters inside the tissue.
- **z MACE:** the controls' centiles are miscalibrated. It is flagged above
  what a calibrated voxel reaches by chance, so about 1 % of voxels are
  flagged when all is well.
- **z Shapiro W, skewness, kurtosis:** the controls' z is not normal at the
  voxel, so a |z| threshold there does not give the false-positive rate you
  expect.
- **z SD and the two |z| rows:** these are flagged against the 99 % range of a
  well-calibrated voxel with the same number of controls. With calibrated
  out-of-fold z, about 1 % of voxels fall outside it by chance.

`clamping_<marker>.png` shows the % of scans whose covariates were outside
the model's support at each voxel, on a fixed 0–10 % scale. The controls
set the support, so their tissue row is normally 0 %. For the other scans,
a cluster means their tissue composition there is outside what the model
was fitted on, for example atrophy that enlarges the ventricles. The age row
shows scans older or younger than every control in the voxel's fit. Treat
the z of those scans with care.

`coverage_<marker>.png` shows where no z exists (voxels not modelled,
usually at the edge of the mask), how many controls each voxel's fit used,
and where a scan's batch level is unknown to the voxel's model. Read a deviation map
against it before you interpret a result at the edge of the brain.

## Scale

One call runs one marker at a time, every voxel in one pool of `--n-jobs`
workers. For a cohort of 916 scans and 364 controls (245,808 FA voxels
modelled), on one 192-core node with 180 workers: about 3 minutes per marker,
of which about 2.5 minutes are the voxel fits. The fits scale with the number
of workers, so 16 workers take roughly half an hour per marker.

Memory: about 0.25 GB per worker, about 5 GB in the main process, and about
7 MB per scan in scratch files under {envvar}`NM_TMPDIR_ROOT` (`$TMPDIR`, else
`/tmp`; it need not be a tmpfs). That is about 17 GB for that cohort at 16
workers. On a node whose `/tmp` is held in RAM, as on diskless compute nodes,
the scratch files count as memory too.

To run the markers in parallel on a cluster, run one
`voxnorm normative --marker <M> ...` command per marker, one per scheduler
task. Each marker writes its own logs, so the jobs can share one `--results`
folder. `voxnorm normative` does not submit jobs itself.

`--chunk N` (repeatable) restricts a run to one block of 10,000 voxels: a
test, or a quick look. The other voxels are NaN in the outputs.
