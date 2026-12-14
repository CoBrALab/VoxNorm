# How to review a run's QC

VoxNorm writes quality-check records and a provenance record for every step 0
and step 1 run. This guide shows what to look at after a run, in what order,
and what to do about a bad row. The check inventory and status meanings are
in [Quality checks](../reference/quality-checks.md); why the system is
built this way is in [Quality checks and thresholds](../explanation/quality-and-thresholds.md).

:::{warning}
`PASS` means "this does not look like a failed registration". It does **not**
mean "this brain is normal". Every threshold was calibrated on a small
sample and catches catastrophes, not abnormality. Do not read these numbers as
clinical or statistical normality.
:::

## Where the records live

Each orchestrator writes into its own subdirectory, so steps 0 and 1 can
share one output root without colliding:

- step 0 → `results/<ID>/<TP>/qc/dwi/`
- step 1 → `results/<ID>/<TP>/qc/anat/`
- step 2 → `<output-dir>/qc/`: every session's records together (see
  [Review a cohort](#review-a-cohort))

Each holds `report.txt` (human-readable, with a WARNINGS block),
`checks.tsv` (one row per metric), `provenance.txt`/`.tsv`, and the QC
images.

## Review one subject

1. **Open `report.txt` first.** It is written on failure as well as success
   (an exit trap names the stage that was running), so a crashed run leaves
   one behind too. The WARNINGS block collects everything that was flagged.
2. **Open the QC images next to it.** Every image has one row per map and
   the same nine slices in every row, placed from a template mask, so every
   subject is cut at the same places. In `qc/anat/`:
   - `anat_native.png` (MNI-linear space): the red brain mask should sit
     snugly on the brain surface, with no cortex cut off and no skull left
     in. In the SynthSeg row, every tissue class should be present and
     spatially sensible, none empty or scattered as salt-and-pepper.
     `synthseg_qc_min` in `checks.tsv` is SynthSeg's own score for the
     weakest structure group.
   - `ukb_anat.png` (template space, 1 mm): the template's red outlines
     are drawn on the template row as the reference. On the T1 row they
     should follow the outer surface of the subject's brain and the edges of
     its ventricles in the same way, including the cerebellum and
     brainstem. A visibly offset outline
     means the run cannot be trusted, even if every numeric check passed.
   - `ukb_dwi.png` (template space, 2 mm, not written with `--t1-only`): each
     marker on its fixed scale, under the FA template, masked as steps 2–4
     read it. Black is no data: outside `Mask_2mm_dil2`, outside the
     subject's SynthStrip brain mask, outside the marker's own field of
     view, and, for ISOVF, wherever FA is 0. The FA
     row should match the template's tracts, and the template's red
     white-matter outline should follow the subject's white matter. A
     marker cut off where the others are not has lost voxels in the
     analysis.

   In `qc/dwi/`: `eddy.pdf` is the full `eddy_quad`
   report; look for motion spikes above ~1 mm and outlier fractions above a
   few percent. `dti.png` and `noddi.png` show each marker on a fixed scale:
   a row that is uniformly black or white, stripes, or a brain cut off at the
   mask edge means a failed correction or fit.
3. **Check the one number that decides trust: `reg_dice_ukb_template`** in
   stage a05's rows. This is the primary registration check — Dice between
   the subject's template-space mask and the template mask. Near or below
   the 0.90 threshold, everything downstream (tissue maps, Jacobians,
   markers) is suspect; re-run stage a03 or check the input for motion or coverage
   problems before continuing.
4. **Skim the rest of `checks.tsv`.** `FAIL` on an expected output should
   already have stopped the run; `WARN` rows are the ones to think about —
   a brain volume outside 700–2200 cc, a low FA mean, a diverged-warp
   Jacobian SD. Each WARN is worth a minute, not a veto.

If the run died mid-stage, the terminal shows the end of the failing stage's
log. The full tool output is in `logs/<pipeline>/<stage>.log`, for example
`logs/anat/a04_register_multispectral.log`. The markers in
`logs/.state/` show which stages finished: the next identical invocation
resumes after the last one.

## Review a cohort

Use the cohort report to decide which sessions to exclude from your
analysis. `voxnorm build-matrices` writes it to `<output-dir>/qc/` before it
builds any matrix. The matrices keep every session in the manifest, flagged
or not: you exclude sessions later, not by rebuilding.

1. **Open `qc_heatmap.png`.** The most severe sessions are at the top. A red
   `I` means step 1 never finished: some of that session's maps are
   missing, and its rows in those matrices are zeros. Steps 3 and 4 leave
   it out automatically; re-run step 1 if you want it back. A red `F` or
   `M` needs a decision from you.
2. **For each amber `W`, look at the value.** Filter `qc_checks.tsv` on the
   session's `id` and `timepoint` to see each check's value and threshold.
   Then review that session's images as in
   [Review one subject](#review-one-subject).
3. **Set `qc` in the demographics.** Set `qc` to 0 for each session that
   you exclude, and leave it at 1 for the others. ComBat and the normative
   transfer estimate their models only from rows with `hc_adaptation` = 1
   and `qc` = 1. A `qc` = 0 session is still harmonized and gets z-scores,
   but it does not change the models.
4. **Exclude the sessions in your analysis.** Join the demographics to the
   `ids_<marker>.txt` files on `id` and `timepoint`, and drop the rows with
   `qc` = 0 from the matrices or z-scores.

`qc_summary.tsv` has one row per session and can be sorted by `n_flags`.
The columns and statuses are in the
[quality checks reference](../reference/quality-checks.md#cohort-qc-report).

## Review a ComBat run

Open `qc/` in step 3's output folder, `.combat/` (for example
`results/.combat/qc/`). Every file there has one row
per marker. Start with `stats.tsv`:

- `scale_check` should be `ok`. A `warn` almost always means a ×1000 scale
  mismatch or the wrong prior.
- `ukb_resid_worst_abs_mean_post` should be near 0 and
  `ukb_resid_worst_sd_post` near 1. They are the worst batch's controls,
  in UKB sigma units, after correction. The `_pre` columns show how far the
  batches were before. `stats_by_batch.tsv` has the values for each batch.
- `n_voxels_skipped_sparse_batch` counts voxels left uncorrected because a
  batch has too few controls with data there.
- `batches_left_out` names batches with too few adaptation rows. Their scans
  are not in the harmonized matrix.

Then the images:

- `skipped_voxels.png` — the voxels ComBat did not correct, and why. The
  first column shows all batches; each other column shows the voxels where
  that batch has too few controls. Expect a thin rim at the brain edge. A
  large region in one batch column means that batch's maps do not cover it.
- `prepost_by_batch.png` — per-subject means by batch before and after.
  Good: the batch boxes of the controls line up after correction. Bad: one
  batch still clearly offset.
- `age_prepost.png` — the same means against age. The age gradient should
  look the same before and after; ComBat removes batch, not age.
- `batch_var_reduction.png` — per-voxel between-batch control variance,
  before against after. Most voxels should fall below the dashed line.

`between_batch_hc_var_reduction_pct` is measured on the same controls that
estimate the correction, so it is almost always positive. A low value is
the warning sign, not a high one.

## Review a transfer run

`nm_results/qc/normative/stats_<marker>.tsv`: `z_mean_per_subject_hc` and
`z_sd_per_subject_hc` are the first numbers to look at — controls should sit
near 0 and 1. How to read the rest of the table (voxel tallies, ill-conditioned
counts, in-sample metrics) is in the
[transfer guide](../howto/normative-transfer.md#reading-the-qc-table).

Then open the figures in the same folder: `calibration_<marker>.png` (are the
controls' z-scores N(0, 1), per scanner level and across age),
`metrics_<marker>.png` (one row per QC metric, with the % of voxels past
each threshold, per tissue), `clamping_<marker>.png` (scans whose tissue
covariate or age was outside the model's support) and `coverage_<marker>.png` (where z is missing or
extrapolated). How to read them:
[Reading the QC figures](../howto/normative-transfer.md#reading-the-qc-figures).

## Tune or disable

Thresholds are `NM_QC_*` variables, listed with their measured
reference values in
[Configuration](../reference/configuration.md#quality-check-thresholds).
`NM_QC=off` disables quality checks for a run; the blocking output gates
always run and cannot be disabled. To calibrate thresholds for your cohort,
pool the per-subject `checks.tsv` files — the pooled distribution of each
metric is what tells you where the thresholds should sit. Details:
[Quality checks and thresholds](../explanation/quality-and-thresholds.md).
