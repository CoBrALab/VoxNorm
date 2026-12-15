# How to harmonize with ComBat

Step 3, `voxnorm combat`, applies a ComBat prior fit on UK Biobank to
your cohort's matrices, producing harmonized copies whose scanner and
protocol effects have been brought onto the UK Biobank scale. This is an
optional step, run after [step 2](build-matrices.md), for cohorts whose site or
scanner batch effects need removing before comparison against a UKB-trained
normative model.

```bash
voxnorm combat --demographics demographics.tsv \
  --matrices results/.matrices [--priors DIR] [--marker NAME ...] [--force]
```

Full option list: [voxnorm combat](../reference/cli/nm_3_combat.md).
It needs the UK Biobank ComBat priors, which are not bundled; see
[External assets](../installation.md#external-assets).

## What is estimated and what is not

Only the batch location and scale (γ, δ) are removed, estimated on your
cohort's adaptation sample and applied to every row; the UKB scale itself
(`grand_mean`, the age/sex effects, `sigma`) is never re-fit. What that means
in practice, and why the control rule is opt-in:
[The ComBat method used in step 3](../explanation/combat-method.md).

## The demographics table

You must supply a tab-separated table with a header and one row per
`(id, timepoint)` in the matrices; the pipeline cannot generate it. The exact
column contract and every validation rule are in
[File formats](../reference/file_formats.md#demographics-table). Two things
this step adds on top:

- A `batch` level with fewer than `--min-per-batch-hc` (default 5) adaptation
  rows (`hc_adaptation == 1` and `qc == 1`) is left out, rows and all. To
  keep its scans, merge it into another `batch` level. At least two levels
  must remain.
- Incomplete scans are left out automatically; see
  [File formats](../reference/file_formats.md#demographics-table).
- To use one scan per control subject, add `--hc-one-per-subject oldest` or
  `--hc-one-per-subject youngest`. The other scans are still harmonized but
  do not contribute to γ/δ.

## Scale check

Before harmonizing, each matrix's column means are compared against the
prior's `grand_mean`. If the median ratio falls outside [0.1, 10], a warning
is printed and the run continues; the most likely cause is a ×1000 scale
mismatch from the denoising rescale, or the wrong matrix/prior pairing. The
result lands in `.combat/qc/stats.tsv` as `scale_check` (`ok`, `warn`,
`skipped_signed`, `skipped_no_data`) and `scale_ratio_median`. The check is
skipped for the log-Jacobian markers, whose means legitimately cross zero.

## Output

Step 3 writes everything to one folder, `--output-dir`. By default this
folder is beside `--matrices`. For `results/.matrices` it is
`results/.combat/`. For a build with another name, such as
`results/matrices_v2`, it is `results/matrices_v2_combat/`, so two builds in
one folder never share their ComBat output.

The folder records which build it came from, in `source.txt`. Step 3 and
step 4 `--combat` refuse a ComBat folder that another build wrote. Step 3
also refuses an `--output-dir` that is the matrix build or a parent of it.

```text
<results>/.combat/
├── models/<marker>.npz                the model of each marker (--mode fit only)
├── matrices/
│   ├── <marker>_combat.parquet        harmonized matrix, one row per scan kept
│   └── ids_<marker>_combat.txt        the ids of those rows
├── demographics_combat.tsv
├── logs/c01_apply_combat_<marker>.log the output of each marker
├── source.txt                         the matrix build this output came from
└── qc/                                --mode fit only
    ├── stats.tsv                      one row per marker
    ├── stats_by_batch.tsv             one row per marker and batch
    ├── skipped_voxels.png             voxels not corrected, and why
    ├── prepost_by_batch.png           per-subject means by batch, before and after, HC vs non-HC
    ├── age_prepost.png                the same means against age, coloured by batch
    ├── batch_var_reduction.png        per-voxel between-batch HC variance, before vs after
    └── .markers/                      each marker's QC data
```

`demographics_combat.tsv` is written once per run: your
input table with `batch` collapsed to a single level (`combat_ukb`), for use
as the demographics table of step 4 with `--combat`. Your original file is never modified.

Each image has one row per marker. After all markers, the step rebuilds the
tables and images from `.markers/`, so they also show markers harmonized in
earlier runs. The images are best-effort: a failure prints a warning and
the run continues.
To read them, see [Review a ComBat run](qc-review.md#review-a-combat-run).

The statistics in `stats.tsv` and `stats_by_batch.tsv` include subject and control
counts, voxel counts (harmonized, skipped for no prior, skipped for a sparse
batch), the per-batch empirical-Bayes hyperparameters, between-batch
healthy-control variance before and after with the percent reduction, the
age–marker correlation before and after, how many non-control subjects were
changed, global mean/SD before and after, and the match of each batch's
controls to the UKB scale before and after. See
[File formats](../reference/file_formats.md#combat-qc-statistics).

## Running markers in parallel

Each marker is one Python process that needs about 3 GB of memory and one
core. To run several at a time, add `--jobs N`:

```bash
voxnorm combat --demographics demographics.tsv --matrices .matrices --jobs 7
```

A marker whose `_combat.parquet` already exists is skipped; add `--force` to
rebuild it. The script never submits jobs itself.

## Harmonize new scans with saved models

Every fit saves the model of each marker in `.combat/models/`. To harmonize
scans that arrive later,
or another cohort scanned on the same scanners and protocols, apply those
models instead of fitting again:

1. Build the new scans' matrices with [step 2](build-matrices.md).
2. Write a demographics table for them. It needs `id`, `timepoint`, `age`,
   `sex` and `batch`. Use the same `batch` labels as in the fit. The new
   scans need no controls: `hc_adaptation` and `qc` are not used.
3. Run step 3 with `--mode apply`:

   ```bash
   voxnorm combat --mode apply --demographics new_demographics.tsv \
     --matrices new/.matrices --models results/.combat/models
   ```

The output is the harmonized matrices and `demographics_combat.tsv`, in
`new/.combat/`. Each scan is corrected exactly as it would have been
in the fit: applying the models to the scans they were fit on gives the
same matrix.

`--mode apply` estimates nothing, so it writes no `qc/`. It removes
the QC data of the markers it harmonizes, if an earlier fit left some in the
same folder, because that data describes the matrix just replaced. The
terminal shows a summary for each marker: scans harmonized, scans per batch,
scans left out, voxels harmonized and voxels not harmonized.

A scan whose `batch` is not in the models is left out, and the summary names
its batch. A new scanner or protocol needs its own estimate: fit again with
the controls of every batch, including the new one. Fit again also to check
that the models suit new controls: the fit's QC reports how well they match
the UKB scale.
