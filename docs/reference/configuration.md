# Configuration

Every setting lives in `bin/nm_config.sh` (and the environment
layer it sources, `src/lib/lib_env.sh`). Nothing is hardcoded to a
machine or user. Per-run command-line flags take precedence over these
variables where both exist.

To set a variable for the container, export it with the prefix
`APPTAINERENV_` (for example `APPTAINERENV_NM_NTHREADS=8`): `--cleanenv`
removes every other variable of your shell, including `TMPDIR` and
`SLURM_*`. Apptainer passes a prefixed variable in without the prefix. See
[Set a variable](../installation.md#set-a-variable). On a native install,
export the variable itself.

Every `NM_*` variable is listed here, as an entry or under
[Internal variables](#internal-variables).

Every `NM_*` variable whose value differs from its default is recorded
in each subject's provenance record.

## Roots and directories

```{envvar} NM_ROOT
The repository root. Default: resolved from the location of the config file
itself, so a clone works from anywhere. In the container: `/opt/VoxNorm`. Distinct from the internal
`NM_ROOT_DIR`, which scripts use for bootstrapping (see
[Internal variables](#internal-variables)).
```

```{envvar} NM_TMPDIR_ROOT
Where per-stage temporary directories are created. Default: `$TMPDIR`, else
`/tmp`.
```

```{envvar} NM_CACHE_DIR
Directory for the small caches several Python packages write by default into
`$HOME` (matplotlib, numba, pytensor, XDG cache). Default:
`<NM_DATA_DIR>/scratch/cache`; in the container, `$TMPDIR/nm_cache`, else
`/tmp/nm_cache`. Matters on clusters whose home directories are read-only on
compute nodes.
```

```{envvar} NM_DATA_DIR
The one gitignored directory for every untracked input and output
(`cohorts/`, `results/`, `priors/`, `templates_intermediate/`, `logs/`,
`scratch/`). Default: `<NM_ROOT>/data`. In the container that is
`/opt/VoxNorm/data`, inside the read-only image, so every default path
under it is unusable there: give the paths on the command line.
```

```{envvar} NM_RESULTS_DIR
Default results tree scanned by the manifest builder. Default:
`<NM_DATA_DIR>/results`.
```

```{envvar} NM_MATRICES_DIR
Step 2's output folder, which steps 3 and 4 read when not given
`--matrices`. It holds `matrices/` (markers and the probCSF/probWM tissue
matrices), `qc/`, `manifest.tsv` and `manifest_completeness.tsv`. Default:
`<NM_RESULTS_DIR>/.matrices`, where `nm_2_matrices.sh` writes when run with
its default results root and output directory.
```

```{envvar} NM_NM_RESULTS_DIR
Default output directory of step 4. Default: `<NM_RESULTS_DIR>/nm_results`.
```

A few further directory variables (`NM_BIN_DIR`,
`NM_SRC_DIR`, `NM_LIB_DIR`, `NM_TEMPLATES_DIR`, `NM_LOGS_DIR`) are
derived from `NM_ROOT` and describe the repository's own layout; they
are not meant to be overridden.

The per-subject layout under `<OUT>/<ID>/<TP>/` (`dwi/`,
`anat/`, `maps_deviations/`, `qc/`, `logs/`) is deliberately **not**
overridable: manifests and matrices assume it.

## Environment

```{envvar} NM_ENV_MODE
How each entry point gets its tools. Default: `container` if an
Apptainer/Singularity variable or {envvar}`NM_IN_CONTAINER` is set, else
`manual`.

- `container`: the tools in the image.
- `manual`: the tools on your `PATH`.
- `modules`: runs `module load` on {envvar}`NM_MODULE_LIST_STR` first. Never
  auto-detected.
```

```{envvar} NM_MODULE_LIST_STR
Space-separated module names loaded in `modules` mode, for example
`"mysite/ants mysite/fsl"`. No default; `modules` mode stops with an error if
it is empty.
```

```{envvar} NM_IN_CONTAINER
Set to `1` to force container mode outside an Apptainer/Singularity
environment (the variable those runtimes export is detected on its own). An
input to environment-mode detection, not a switch for anything else.
```

```{envvar} NM_NTHREADS
Thread count exported to OpenMP, numexpr and ITK. If it is unset,
step 1 uses 1 thread, and the other steps use the CPU count allocated
by the scheduler if it exports one (`SLURM_CPUS_PER_TASK`), else the CPUs
the process may use. In the container, `--cleanenv` removes
`SLURM_CPUS_PER_TASK`, so the other steps use the CPUs the process may use.
`--nthreads` on steps 0 and 1 overrides it for that run.
```

```{envvar} NM_DWI_VENV
Python environment for NODDI (stage d05), the QC images (d04, d05, a06) and
the matrix builders (step 2). Default: `<NM_ROOT>/env/.venv`, the one
environment every step uses. In the container: `/opt/venvs/pipeline`.
```

```{envvar} NM_COMBAT_VENV
Python environment for ComBat (step 3). Default: `<NM_ROOT>/env/.venv`. In
the container: `/opt/venvs/pipeline`.
```

```{envvar} NM_NM_VENV
Python environment for normative transfer (step 4), with the PCNtoolkit
fork, and for step 1's image statistics and `nm_denoise`. Default:
`<NM_ROOT>/env/.venv`. In the container: `/opt/venvs/pipeline`.
```

```{envvar} NM_SYNTHSEG_SIMG
The SynthSeg apptainer image stage a01 runs on the host (`mri_synthseg`,
FreeSurfer 8.2.0). Default:
`<NM_ROOT>/external/synthseg_8.2.0_20261016.simg`. Not used in the
container, which installs the same script and models natively.
```

```{envvar} NM_GREEDY_SIMG
The apptainer image stages a01 to a03 and the intermediate-template build run
`greedy` from on the host (ITK-SNAP 4.4.0, Greedy 1.3.0-alpha). Default:
`<NM_ROOT>/external/itksnap_4.4.0_20260117.simg`. Not bundled. Not used in
the container, which holds the same `greedy` binary.
```

## Templates and bundled data

All default to files under `<NM_ROOT>/templates/`, which ships with the
repository. Every template is NIfTI.

```{envvar} NM_UKB_T1
UK Biobank T1 template, `templates/UKB/UKB_template_T1.nii.gz`. Stages a03, a05, a06, template prep.
```

```{envvar} NM_UKB_T1_2MM
The same at 2 mm, `UKB_template_T1_2mm.nii.gz`. Stage a04 and a05's resampling target.
```

```{envvar} NM_UKB_FA
UK Biobank FA template, `UKB_template_FA.nii.gz`. Stage a03, template prep, stage a06 (QC).
```

```{envvar} NM_UKB_MASK
UK Biobank template brain mask, `UKB_template_mask.nii.gz`. Stage a03, stage a04 (QC), stage a06.
```

```{envvar} NM_UKB_MASK_NO_CSF_VENT
The same excluding CSF and ventricles, `UKB_template_mask_no_csf_vent.nii.gz`.
Stage a04: the region the warp's affine part is fitted in.
```

```{envvar} NM_UKB_SYNTHSEG_LABELS
SynthSeg labels of the UK Biobank T1 template,
`templates/UKB/UKB_template_synthseg_labels.nii.gz`. Stage a06 draws the template's
brain-surface and ventricle outline on each subject's T1, and its
white-matter outline on each subject's FA.
```

```{envvar} NM_MNI_T1
MNI ICBM152 2009c symmetric T1, `templates/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c.nii.gz`. Stage a01: target of the QC affine; stage a06: QC reference.
```

```{envvar} NM_MNI_MASK
Its brain mask. Stage a06.
```

```{envvar} NM_MASK_2MM
UK Biobank mask on the 2 mm grid, `templates/tissue/Mask_2mm.nii.gz`. Stage a04's
percentile mask for denoising, stage a05's Dice target.
```

```{envvar} NM_MASK_2MM_DIL2
The same, dilated by two voxels, `Mask_2mm_dil2.nii.gz`. **The shared voxel
mask every matrix column is indexed against**, and the grid step 4 scatters
z-scores back onto.
```

```{envvar} NM_MASK_2MM_VOXEL_INDEX
The voxel-index table, `templates/UKB/mask_2mm_voxel_index.parquet`: matrix
column → voxel of {envvar}`NM_MASK_2MM_DIL2`. Steps 2 and 4 and nmzarr read
it. See [File formats](file_formats.md#the-voxel-index-table).
```

## External assets

```{envvar} NM_COMBAT_PRIORS_DIR
Directory of `prior_<marker>_c<N>.json` files. Default:
`<NM_DATA_DIR>/priors/synthseg_mincprep/combat_priors`; in the container,
`/opt/nm_priors/combat_priors` (from the priors image). Not bundled.
```

```{envvar} NM_NM_PRIORS_DIR
The SynthSeg-family UKB models: one nmzarr store (format 0.3, a folder whose
name ends in `.zarr`) for every marker, about 0.75 GB per marker.
`python -m nmzarr convert` makes it from the training run's
`Models_n<MARKER>_c<CHUNK>.zip` archives. Default:
`<NM_DATA_DIR>/priors/synthseg_mincprep/models_v03.zarr`; in the container,
`/opt/nm_priors/models_v03.zarr` (from the priors image). Not bundled.
```

```{envvar} NM_SYNB0_DIR
The folder of Neurodesk's Synb0-DisCo port: `sdc/` (the port) and `models/`
(its model files). Only the `synb0` route of step 0 needs it. Default:
`<NM_ROOT>/container/_synb0`, which `container/build.sh synb0` assembles; in
the container, `/opt/synb0`.
```

## DWI reconstruction (step 0)

```{envvar} NM_DWI_READOUT_TIME
Default total EPI readout time in seconds when `--readout-time` is not
given. Default `0.06325`. A wrong value cancels out between `topup` and
`eddy`.
```

```{envvar} NM_DWI_B0_THRESHOLD
b-values strictly below this count as b0. Default `50`.
```

```{envvar} NM_DWI_SHELL_TOLERANCE
b-values within this many s/mm² of each other are grouped into one shell.
Default `100`.
```

```{envvar} NM_DWI_MIN_SHELL_DIRS
A shell with fewer directions is never chosen for the NODDI fit. Default `12`.
```

```{envvar} NM_DWI_NODDI_SHELLS
Target b-values for the NODDI fit. For each one, the detected shell nearest
to it is used, together with the b0s; other shells are not used. Default
`1000,2000` (the UK Biobank shells).
```

```{envvar} NM_DWI_DTI_SHELL
Nominal b-value of the shell the tensor is fit on. Default `1000`.
```

```{envvar} NM_DWI_BET_F_TOPUP
`bet` fractional-intensity threshold for the tight mask that constrains
`eddy`. Default `0.6`.
```

```{envvar} NM_DWI_BET_F_EDDY
`bet` threshold for the looser mask that defines the extent DTI and NODDI
are fit over. Default `0.2`. The two masks are deliberately different.
```

## ComBat (step 3)

```{envvar} NM_COMBAT_MIN_PER_BATCH_HC
Minimum adaptation rows (`hc_adaptation == 1`, `qc == 1`) per batch level. Default `5`.
```

```{envvar} NM_COMBAT_EB_ITER
Maximum empirical-Bayes iterations. Default `100`.
```

```{envvar} NM_COMBAT_EB_TOL
Empirical-Bayes convergence tolerance. Default `1e-4`.
```

## Normative transfer (step 4)

```{envvar} NM_NM_CHUNK_SIZE
Voxels per `--chunk`. Default `10000`, the training run's archive numbering:
chunk *c* names the voxels `Models_n<MARKER>_c<c>.zip` held. Not a unit of
work: every selected voxel runs in one pool of workers.
```

```{envvar} NM_NM_EXTENDED_DIR
Where `--mode extend` and `--mode fit` write the models they fit: one nmzarr store per
marker, `Models_n<MARKER>.zarr` (the format of {envvar}`NM_NM_PRIORS_DIR`),
and `levels_<MARKER>.json`, so `--mode apply --models <this>` reads them
back directly. Models are always saved; there is no way to turn it
off.

Deliberately **unset** by default, in which case the models follow whatever
`--results` the run used (`<results>/extended_models`) and stay with the
results they came from. Set it to pin the stores somewhere else — beside
the priors, say — and `--models-out` follows.

Budget about 0.9 GB per marker, ~6 GB for a full seven-marker run.
```

```{envvar} NM_NM_MIN_HC
Minimum control observations at a voxel before it is modelled. Default `25`.
Gates the fit, so it applies under `--mode extend` and `--mode fit` only.
```

```{envvar} NM_NM_MIN_LEVEL_HC
Minimum controls per `scanner` level and per `sequence` level. A smaller level
is left out with all its scans. Applies under `--mode extend` and
`--mode fit` without `--combat` only. Default `5`, the same as {envvar}`NM_COMBAT_MIN_PER_BATCH_HC`.
```

```{envvar} NM_NM_N_FOLDS
Folds for a bare `--cv`; `--cv K` overrides it. Default `5`.
```

```{envvar} NM_NM_SEED
Random seed for the extension's synthesized points, set again at every
voxel and for every `--cv` fold. The `--cv` folds themselves do not depend
on it. Default `123`.
```

```{envvar} NM_NM_N_SYNTH_MIN
Floor for the default number of synthesized points, so a very small cohort
cannot overwhelm the prior. Default `100`.
```

## Quality checks

```{envvar} NM_QC
`on` or `off`. `off` skips every quality check; the blocking output gates
always run. Default `on`.
```

```{envvar} NM_PROVENANCE
`off`, `light` or `full`. Default `light`. What each depth records is in
[Quality checks and thresholds](../explanation/quality-and-thresholds.md#provenance).
```

### Quality-check thresholds

Every threshold was calibrated on a small sample; the measured minimum,
median and maximum are given for each, with the number of sessions.
Recalibrate them on your cohort. They detect catastrophes, not abnormality
([why](../explanation/quality-and-thresholds.md#thresholds-are-calibrated-on-a-small-sample)).

```{envvar} NM_QC_BRAIN_VOL_MIN_CC
Stage a01, brain volume lower bound in cc. Default `700` (measured 1023 / 1268 / 1603, n = 187).
```

```{envvar} NM_QC_BRAIN_VOL_MAX_CC
Stage a01, brain volume upper bound. Default `2200`.
```

```{envvar} NM_QC_SYNTHSEG_SCORE_MIN
Stage a01, lowest SynthSeg `--qc` score of any structure group, lower bound.
Default `0.50` (measured 0.583 / 0.66 / 0.764, n = 24; grey matter is the
lowest in every session). A cut at 0.65 would flag 5 of those 24 sessions,
which look right.
```

```{envvar} NM_QC_MASK_ICV_RATIO_MIN
Stage a01, SynthStrip no-CSF mask volume over SynthSeg's total intracranial
volume, lower bound. Default `0.70` (measured 0.807 / 0.85 / 0.880, n = 24).
Two independent tools disagreeing flags a failed mask or segmentation.
```

```{envvar} NM_QC_MASK_ICV_RATIO_MAX
Upper bound. Default `0.95`.
```

```{envvar} NM_QC_AFFINE_DET_MIN
Stage a03, determinant of the T1 → template affine (T1 → intermediate template in intermediate-template mode), lower bound. Default `0.4`
(measured 0.546 / 0.664 / 0.916, n = 187; below 1 because the UKB template is
larger than most heads).
```

```{envvar} NM_QC_AFFINE_DET_MAX
Stage a03, affine determinant upper bound. Default `1.5`.
```

```{envvar} NM_QC_JAC_SD_MAX
Stage a04, maximum SD of the relative Jacobian inside the template mask.
Default `0.75` (measured 0.314 / 0.358 / 0.442, n = 187).
```

```{envvar} NM_QC_REG_DICE_MIN
Stage a05, minimum Dice between the subject's template-space mask and the
template mask. Default `0.90` (measured 0.939 / 0.961 / 0.972, n = 118;
trips at roughly 8 mm of misregistration).
```

```{envvar} NM_QC_FA_MEAN_MIN
Stage a05, FA mean inside the mask, lower bound. Default `0.10` (measured
0.241 / 0.316 / 0.344, n = 11).
```

```{envvar} NM_QC_FA_MEAN_MAX
Upper bound. Default `0.45`.
```

```{envvar} NM_QC_ICVF_MEAN_MIN
Stage a05, ICVF mean inside the mask, lower bound. Default `0.25` (measured
0.453 / 0.535 / 0.590, n = 11).
```

```{envvar} NM_QC_ICVF_MEAN_MAX
Upper bound. Default `0.75`.
```

```{envvar} NM_QC_MD_MEAN_MIN
Stage a05, MD mean inside the mask, lower bound in mm²/s. Default `0.0005`
(measured 0.00091 / 0.00100 / 0.00106, n = 11).
```

```{envvar} NM_QC_MD_MEAN_MAX
Upper bound. Default `0.002`.
```

```{envvar} NM_QC_ISOVF_MEAN_MIN
Stage a05, ISOVF mean inside the mask, lower bound. Default `0.05` (measured
0.188 / 0.216 / 0.243, n = 11).
```

```{envvar} NM_QC_ISOVF_MEAN_MAX
Upper bound. Default `0.45`.
```

```{envvar} NM_QC_OD_MEAN_MIN
Stage a05, OD mean inside the mask, lower bound. Default `0.20` (measured
0.398 / 0.421 / 0.430, n = 11).
```

```{envvar} NM_QC_OD_MEAN_MAX
Upper bound. Default `0.65`.
```

```{envvar} NM_QC_SYNB0_DICE_MIN
Stage d02, `synb0` route: the lowest Dice overlap of the T1 brain mask,
carried to the network's 2.5 mm grid, with the template's brain. Below it the
T1-to-MNI affine may have failed, and the field with it. Default `0.85`, the
port's own threshold.
```

```{envvar} NM_QC_EDDY_MOT_ABS_MAX
Stage d03, maximum mean absolute motion in mm from `eddy_quad`. Default `2.0`
(measured 0.56 and 0.95 on two subjects).
```

```{envvar} NM_QC_EDDY_MOT_REL_MAX
Stage d03, maximum mean relative motion in mm. Default `1.0` (measured 0.33
and 0.40).
```

```{envvar} NM_QC_EDDY_OUTLIERS_MAX
Stage d03, maximum total outlier slices in percent. Default `5.0` (measured
0.58 and 0.73).
```

## Marker scope

Two arrays, not meant to be overridden: `NM_MARKER_NAMES`
(`FA MD ICVF ISOVF OD`) and `NM_DBM_MARKERS`
(`jacobians_abs jacobians_rel`). Steps 2 to 4 iterate over these.

## Internal variables

These exist, show up in logs and provenance, and are set by the pipeline
itself; they are not meant to be overridden.

- **Bootstrapping:** `NM_ROOT_DIR`, `NM_BIN_DIR`,
  `NM_SRC_DIR`, `NM_LIB_DIR`, `NM_LOGS_DIR`, `NM_DEPS` (the
  dependency manifest path).
- **Per-subject layout:** the `NM_SUBDIR_*` constants in
  `src/lib/lib_paths.sh` and their absolute forms `NM_D_*`
  (`NM_D_T1`, `NM_D_UKB`, `NM_D_LOGS`, …) — the fixed tree
  of [File formats](file_formats.md#per-subject-tree).
- **Environment setup:** `NM_ENV_READY` (set once `nm_setup_env`
  has run, which keeps setup idempotent), `NM_PYTHON` (the
  interpreter of a selected venv), `NM_IN_CONTAINER`.
- **QC bookkeeping:** `NM_QC_DIR` and `NM_QC_TAG` (which `qc/`
  subdirectory a run writes into and the suffix on its worklog; set by the
  orchestrators — step 0 sets `NM_QC_TAG=_dwi`),
  `NM_QC_FILE` (the current worklog), `NM_CURRENT_STAGE` (the
  stage a report names if the run dies).
- **Intermediate-template mode:** `NM_INTERMEDIATE_ACTIVE`,
  `NM_INTERMEDIATE_DIR`/`_NAME`, `NM_INTERMEDIATE_T1`/`_FA`/`_MASK`
  and `NM_INTERMEDIATE_TO_UKB_LIN`/`_NLIN` (files in the template
  directory), exported by the template loader for stage a03.
