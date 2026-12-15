# Quickstart

This walks one subject through every step, then shows how to scale to a
cohort. It assumes the [installation](installation.md) is done: the
`voxnorm` command is defined and `voxnorm preflight --all` passes.

You start from a [BIDS](https://bids-specification.readthedocs.io/) dataset
in `bids/`, and run every command from the folder that holds `bids/`. Throughout, `<sub>` and `<ses>` are the labels of one session in
it: `01` and `1` for `sub-01/ses-1/`. If your data is not in BIDS, or you
already have DTI and NODDI maps, follow the
[DWI](howto/dwi-reconstruction.md#without-bids-flag-mode) and
[preprocessing](howto/anat.md) guides instead.

## 1. Check what you have

```bash
voxnorm list-inputs --bids bids/ --results results/ \
  --joblist-dwi joblist_dwi.txt --joblist-anat joblist_anat.txt
```

The summary shows how many sessions are ready for steps 0 and 1. The file
`inputs.tsv` has one row per session. In your session's row, `complete_dwi`
and `complete_anat` are `1`, and `dwi_route` shows how step 0 will correct
distortion: `topup` with a reverse phase-encoded series, `synb0` without one.
If the `issue` column is not empty, it names the flag that fixes the session.
You use the two joblists in [Scaling to a cohort](#scaling-to-a-cohort).

## 2. Reconstruct the diffusion data

```bash
voxnorm dwi --bids bids/ --id <sub> --timepoint <ses> --out results/
```

The run first prints the inputs it found in the dataset: the DWI series,
their gradient tables, phase-encoding directions and readout times. Then it
runs five stages. The longest is `eddy`, which takes hours. When the run
ends, `results/sub-<sub>/ses-<ses>/dwi/dti/` contains `dti_FA.nii.gz`
and `dti_MD.nii.gz`, and `dwi/noddi/` contains the three NODDI maps.

## 3. Preprocess into template space

```bash
voxnorm anat --bids bids/ --id <sub> --timepoint <ses> --out results/
```

The run takes the T1w from the session's `anat/` folder, and the FA, MD and
NODDI maps from step 0's output in `results/`.

Six stages run: T1 preprocessing (with SynthSeg tissue segmentation), FA
preprocessing, multispectral registration to the UK Biobank template,
deformation-based morphometry, resampling of every marker to template
space, and QC images. Output lands in
`results/sub-<sub>/ses-<ses>/anat/maps_ukb_space/maps_UKB_*.nii.gz`, with a
QC report in `results/sub-<sub>/ses-<ses>/qc/anat/report.txt`. Open the
report and the `.png` files next to it before trusting a subject.

If the run is interrupted, re-run the identical command; it resumes at the
first unfinished stage.

## 4. Build the matrices

Once every subject you want is processed:

```bash
voxnorm build-matrices results/
```

This scans `results/sub-<sub>/ses-<ses>/` into a manifest, then writes one subject ×
voxel matrix per marker and the SynthSeg tissue-probability matrices under
`results/.matrices/matrices/`, as parquet files. Every matrix is indexed against one fixed
brain mask, so column *i* is the same voxel for every subject and every
marker. `results/.matrices/manifest_completeness.tsv` lists, per subject, which
`maps_UKB_*.nii.gz` files were found.

## 5. Write a demographics table

Steps 3 and 4 need one thing the pipeline cannot produce: a tab-separated
table with one row per subject/timepoint in the matrices. `id` and
`timepoint` must match the output folder names, so with BIDS input they are
`sub-<label>` and `ses-<label>`.

```text
id      timepoint  age   sex  batch        hc_adaptation  qc  scanner      sequence
sub-01  ses-2      67.2  F    PrismaSiteA  1              1   PrismaSiteA  protocolX
sub-02  ses-2      71.0  M    PrismaSiteA  0              1   PrismaSiteA  protocolX
sub-03  ses-2      59.4  F    SkyraSiteB   1              0   SkyraSiteB   protocolY
```

`hc_adaptation` is 1 for the rows that ComBat and the normative models
estimate from, usually healthy controls. `qc` is 0 for scans you exclude;
you set it after the QC review. `batch` identifies scanner and protocol
together and is what ComBat removes. `scanner` and `sequence` are only needed
by step 4 when it runs on *non*-harmonized matrices. The exact contracts are
in [File formats](reference/file_formats.md#demographics-table).

## 6. Harmonize (optional)

```bash
voxnorm combat --demographics demographics.tsv --matrices results/.matrices
```

Uses ComBat-Predict to harmonize supplied images to UK Biobank priors.
Writes everything to `results/.combat/`: the harmonized
`matrices/<marker>_combat.parquet` for each marker, the model of each marker
in `models/`, QC tables and four QC images (one row per marker) in `qc/`,
the logs in `logs/`, and `demographics_combat.tsv` (your table with `batch`
collapsed to one level).

## 7. Score against the normative models (optional)

```bash
voxnorm normative --demographics results/.combat/demographics_combat.tsv \
  --mode extend --combat --matrices results/.matrices --results nm_results/
```

For each marker this extends the pretrained models with your healthy
controls, predicts a z-score for every subject at every voxel, writes the
z-score matrix under `nm_results/z_mat/`, and writes per-subject volumes to
`results/sub-<sub>/ses-<ses>/maps_deviations/nm_zscore_<marker>_{UKB,native}.nii.gz`.
Budget hours per marker. Check `nm_results/qc/normative/stats_<marker>.tsv`:
your controls should score close to mean 0, SD 1.

## Scaling to a cohort

Steps 0 and 1 process one session per call. In section 1, the lister wrote
one command per ready session to each joblist. Because the lister ran in the
container, each line is a complete `apptainer run` command. Run `joblist_dwi.txt` first, then
`joblist_anat.txt`, with one line per scheduler task or with GNU parallel:

```bash
parallel -j 4 < joblist_dwi.txt
parallel -j 4 < joblist_anat.txt
```

The joblists leave out the sessions the lister flagged.
[How to run from a BIDS dataset](howto/bids.md#3-fix-the-sessions-the-lister-flags)
shows how to fix them. Never let two tasks share the same
`--id`/`--timepoint`/`--out`: they would race on the subject's output
directory.

Step 3 runs several markers at a time with `--jobs N` (about 3 GB of memory
each). Step 4 runs markers one after another. To run them in parallel, run
`voxnorm normative --marker <M> ...` once per marker under your scheduler,
with the same `--results` folder; see
[How to score a cohort](howto/normative-transfer.md).
