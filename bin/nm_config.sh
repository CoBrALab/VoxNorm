#!/usr/bin/env bash
# nm_config.sh — central configuration for the VoxNorm pipeline.
#
# Source this from every bin/nm_*.sh / src/**/*.sh entry point.
# This file itself lives in bin/, one level below the repo root -- which
# bootstrap pattern you want depends on your script's depth:
#
#   NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"        # bin/*.sh (sibling of this file)
#   source "${NM_ROOT_DIR}/nm_config.sh"
#
#   NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"     # dev/, tests/ (one level below root)
#   source "${NM_ROOT_DIR}/bin/nm_config.sh"
#
#   NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"  # src/<group>/*.sh (two levels below root)
#   source "${NM_ROOT_DIR}/bin/nm_config.sh"
#   source "${NM_LIB_DIR}/lib_common.sh"
#
# NM_ROOT_DIR is deliberately NOT NM_ROOT: the latter is a
# user-overridable config value (below), and conflating them breaks the override.
#
# Everything here is overridable via environment variable — nothing is
# hardcoded to a specific user, machine, or absolute path outside this repo.

# ---------------------------------------------------------------------------
# Root paths
# ---------------------------------------------------------------------------

# Resolve VoxNorm's own root from this file's location, not a hardcoded path,
# so the whole tree can be relocated/cloned anywhere. This file lives in
# bin/, one level below the repo root, hence the "/..".
: "${NM_ROOT:=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
export NM_ROOT

# Scratch/temp root for intermediate files. Defaults to the system tmpdir —
# NEVER hardcode a user-specific path (for example /dev/shm/<user>) here.
: "${NM_TMPDIR_ROOT:=${TMPDIR:-/tmp}}"
export NM_TMPDIR_ROOT

export NM_BIN_DIR="${NM_ROOT}/bin"
export NM_SRC_DIR="${NM_ROOT}/src"
# Shared bash libraries (lib_*.sh) -- never stage/orchestrator entry points.
export NM_LIB_DIR="${NM_SRC_DIR}/lib"
export NM_TEMPLATES_DIR="${NM_ROOT}/templates"
# Every untracked input and output lives under one gitignored data/ directory
# (cohorts/, results/, priors/, templates_intermediate/, logs/, scratch/).
: "${NM_DATA_DIR:=${NM_ROOT}/data}"
export NM_DATA_DIR
export NM_RESULTS_DIR="${NM_DATA_DIR}/results"
# Default --matrices for steps 3 and 4: the folder bin/nm_2_matrices.sh
# writes when given no RESULTS_ROOT or --output-dir (matrices/, qc/,
# manifest_completeness.tsv inside). := so a caller's value survives a
# re-source of this file.
: "${NM_MATRICES_DIR:=${NM_RESULTS_DIR}/.matrices}"
export NM_MATRICES_DIR
export NM_LOGS_DIR="${NM_DATA_DIR}/logs/pipeline"

# ---------------------------------------------------------------------------
# Environment / tool provisioning
# ---------------------------------------------------------------------------
#
# All environment logic now lives in src/lib/lib_env.sh, which is sourced at
# the END of this file. This file stays purely declarative.
#
# Environment modes: `container` (detected inside the image), `manual` (the
# host default: tools on PATH) and `modules` (opt-in, loads a module list):
#
#   export NM_ENV_MODE=modules NM_MODULE_LIST_STR="mysite/ants mysite/fsl"
#
# Call nm_setup_env (not `module load`) from every entry point. It is
# idempotent via the exported NM_ENV_READY flag.

# ---------------------------------------------------------------------------
# Templates (vendored copies — see templates/ for provenance)
# ---------------------------------------------------------------------------

export NM_UKB_T1="${NM_TEMPLATES_DIR}/UKB/UKB_template_T1.nii.gz"
export NM_UKB_T1_2MM="${NM_TEMPLATES_DIR}/UKB/UKB_template_T1_2mm.nii.gz"
export NM_UKB_FA="${NM_TEMPLATES_DIR}/UKB/UKB_template_FA.nii.gz"
export NM_UKB_MASK="${NM_TEMPLATES_DIR}/UKB/UKB_template_mask.nii.gz"
export NM_UKB_MASK_NO_CSF_VENT="${NM_TEMPLATES_DIR}/UKB/UKB_template_mask_no_csf_vent.nii.gz"
# SynthSeg labels of the UKB T1 template.
# Stage a06 draws the template's brain-surface, ventricle and white-matter
# outlines over each subject from it.
export NM_UKB_SYNTHSEG_LABELS="${NM_TEMPLATES_DIR}/UKB/UKB_template_synthseg_labels.nii.gz"

export NM_MNI_T1="${NM_TEMPLATES_DIR}/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c.nii.gz"
export NM_MNI_MASK="${NM_TEMPLATES_DIR}/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c_mask.nii.gz"

export NM_MASK_2MM="${NM_TEMPLATES_DIR}/tissue/Mask_2mm.nii.gz"
export NM_MASK_2MM_DIL2="${NM_TEMPLATES_DIR}/tissue/Mask_2mm_dil2.nii.gz"
# Matrix column j -> (i, j, k) in NM_MASK_2MM_DIL2's NIfTI grid, in the
# voxel order of the pretrained models.
export NM_MASK_2MM_VOXEL_INDEX="${NM_TEMPLATES_DIR}/UKB/mask_2mm_voxel_index.parquet"

# ---------------------------------------------------------------------------
# SynthSeg (mri_synthseg from FreeSurfer 8.2.0)
#
# On the host, a01 runs it from this apptainer image. Inside the container
# the same script and models are installed natively (apptainer cannot nest),
# and nm_synthseg (src/lib/lib_common.sh) ignores this path.
# ---------------------------------------------------------------------------

: "${NM_SYNTHSEG_SIMG:=${NM_ROOT}/external/synthseg_8.2.0_20261016.simg}"
export NM_SYNTHSEG_SIMG

# ---------------------------------------------------------------------------
# Greedy (registration: a03 and the intermediate-template build)
#
# On the host, nm_greedy (src/lib/lib_common.sh) runs greedy from this
# apptainer image (ITK-SNAP 4.4.0, Greedy 1.3.0-alpha). Not vendored: a
# 370 MB image. Inside the container greedy must be on PATH.
# ---------------------------------------------------------------------------

: "${NM_GREEDY_SIMG:=${NM_ROOT}/external/itksnap_4.4.0_20260117.simg}"
export NM_GREEDY_SIMG

# ---------------------------------------------------------------------------
# DWI reconstruction (nm_0_dwi.sh)
# ---------------------------------------------------------------------------
#
# Needs FSL 6.0.7.7 (topup, eddy_cpu, eddy_quad, dtifit, bet, fsl*). d01 pads
# an odd slice count for topup with fslroi, so MRtrix is not needed.

# Python environment. One uv venv serves every step (AMICO here, ComBat and
# the normative models below); the three variables exist so a site can still
# point a step at another venv. Built with:
#   uv venv env/.venv --python 3.12 --managed-python && \
#   uv pip install --python env/.venv/bin/python --no-deps -r env/requirements_pipeline.txt
: "${NM_DWI_VENV:=${NM_ROOT}/env/.venv}"
export NM_DWI_VENV

# Synb0-DisCo — only needed for subjects with NO reverse-phase-encoding
# acquisition (nm_0_dwi.sh routes to real topup whenever a reverse scan is
# available, and only falls back to Synb0-DisCo otherwise).
#
# d02 runs Neurodesk's port of Synb0-DisCo (@neurodesk/sdc) under Node. This
# folder holds the port (sdc/) and its model files (models/), as
# container/build.sh assembles them. Inside the container it is /opt/synb0;
# on the host, point it at a copy of container/_synb0.
: "${NM_SYNB0_DIR:=${NM_ROOT}/container/_synb0}"
export NM_SYNB0_DIR

# Default EPI total readout time, in seconds, used when --readout-time is not
# given. Overridable per-run via --readout-time / --readout-time-rev.
#
# A default is safe here, and that is not a shortcut — it follows from what
# topup actually does with this number. Per FSL's own topup FAQ, the readout
# time exists only to rescale the estimated displacement field into Hz, and
# every topup-aware tool (topup, applytopup, eddy) scales back and forth
# identically, so an error in it CANCELS OUT and the correction stays correct:
#
#   "if you cannot find the 'true' total readout time and you plan use the
#    output only with eddy or applytopup we recommend setting it to some
#    arbitrary but reasonable value (we use 0.05)."
#
# MRtrix3's dwifslpreproc takes the same position, defaulting to 0.1 s and
# noting the precise scaling does not influence results "provided that the
# readout time is equivalent for all b=0 / DWI volumes".
#
# What genuinely matters is therefore the RATIO between the two acqparams
# rows, not their absolute scale — which is why --readout-time-rev exists and
# defaults to matching --readout-time rather than being independently guessed.
#
# The specific value below is this project's own cohort value
# (VendorReportedEchoSpacing 0.00055 x (ReconMatrixPE 116 - 1)), preferred over
# FSL's generic 0.05 only so the common case reports a physically real number.
#
# CAVEAT: this cancellation holds because VoxNorm feeds topup's field to eddy
# and nothing else. If you ever export topup_fieldcoef.nii.gz to other software
# as an Hz fieldmap, the true readout time becomes critical — pass it.
: "${NM_DWI_READOUT_TIME:=0.06325}"
export NM_DWI_READOUT_TIME

# Acquisition-scheme defaults, all overridable per-run via CLI flags.
: "${NM_DWI_B0_THRESHOLD:=50}"       # b < this counts as a b0
: "${NM_DWI_SHELL_TOLERANCE:=100}"   # b-values within this group into one shell
: "${NM_DWI_MIN_SHELL_DIRS:=12}"     # shells with fewer directions are dropped from NODDI
: "${NM_DWI_DTI_SHELL:=1000}"        # DTI fits b0 + the detected shell nearest this
: "${NM_DWI_NODDI_SHELLS:=1000,2000}" # NODDI fits b0 + the detected shell nearest each of these (UKB)
export NM_DWI_B0_THRESHOLD NM_DWI_SHELL_TOLERANCE \
       NM_DWI_MIN_SHELL_DIRS NM_DWI_DTI_SHELL NM_DWI_NODDI_SHELLS

# Two BET fractional-intensity thresholds, deliberately different, as in the
# UKB DWI pipeline:
#   TOPUP - tight mask constraining eddy's own optimization
#   EDDY  - looser mask defining the extent dtifit/NODDI actually fit over
: "${NM_DWI_BET_F_TOPUP:=0.6}"
: "${NM_DWI_BET_F_EDDY:=0.2}"
export NM_DWI_BET_F_TOPUP NM_DWI_BET_F_EDDY

# ---------------------------------------------------------------------------
# ComBat harmonization (nm_3_combat.sh, optional)
# ---------------------------------------------------------------------------
#
# Applies a UKB-fit ComBat prior (combat_priors/, an external asset -- see
# docs/installation.md, "External assets") to VoxNorm's own
# matrices/<marker>.parquet, producing *_combat.parquet. Python: the venv
# above.
: "${NM_COMBAT_VENV:=${NM_ROOT}/env/.venv}"
export NM_COMBAT_VENV

# Not vendored (298 MB of JSON, one prior per marker/voxel-chunk) -- an
# external asset, bind-mounted rather than copied into the container
# image. nm_preflight checks this path
# exists (kind=datafile), so a missing priors dir fails fast.
# Default: the UKB SynthSeg-family priors under data/priors/.
: "${NM_COMBAT_PRIORS_DIR:=${NM_DATA_DIR}/priors/synthseg_mincprep/combat_priors}"
export NM_COMBAT_PRIORS_DIR

# Tuning defaults for the empirical-Bayes (CB-Predict) estimator -- see
# src/combat/c01_apply_combat.py and docs/explanation/combat-method.md.
: "${NM_COMBAT_MIN_PER_BATCH_HC:=5}"
: "${NM_COMBAT_EB_ITER:=100}"
: "${NM_COMBAT_EB_TOL:=1e-4}"
export NM_COMBAT_MIN_PER_BATCH_HC NM_COMBAT_EB_ITER NM_COMBAT_EB_TOL

# ---------------------------------------------------------------------------
# Normative model transfer (nm_4_normative.sh, optional)
# ---------------------------------------------------------------------------
#
# Extends the pretrained UKB BLR normative models (an nmzarr store, an external
# asset like combat_priors/ above) with a cohort's own healthy controls, then
# predicts z-scores for every subject. Python: the venv above.
: "${NM_NM_VENV:=${NM_ROOT}/env/.venv}"
export NM_NM_VENV

# Not vendored -- an external asset, bind-mounted rather than copied into the
# container image, exactly like NM_COMBAT_PRIORS_DIR. One nmzarr store
# (format 0.3, a folder ending in .zarr) holds every marker's models, about
# 0.75 GB per marker; python -m nmzarr convert (src/nmzarr) makes it from the
# training run's Models_n<MARKER>_c<CHUNK>.zip archives, which step 4 no
# longer reads. See docs/nmzarr/.
# Default: the SynthSeg models (see NM_COMBAT_PRIORS_DIR above), fitted with
# probCSF + probWM covariates (n01_transfer_models.py's design).
: "${NM_NM_PRIORS_DIR:=${NM_DATA_DIR}/priors/synthseg_mincprep/models_v03.zarr}"
export NM_NM_PRIORS_DIR

: "${NM_NM_RESULTS_DIR:=${NM_RESULTS_DIR}/nm_results}"
export NM_NM_RESULTS_DIR

# Where --mode extend writes the models it fits. ALWAYS written -- there is no
# flag to turn it off: without them a run cannot be re-scored, inspected, or
# applied to another cohort, and refitting 300k voxels to recover them costs
# far more than the disk.
#
# One nmzarr store per marker, <dir>/Models_n<MARKER>.zarr (the same format
# as NM_NM_PRIORS_DIR), plus levels_<MARKER>.json, the batch levels the
# models were fit with. --mode apply reads the store: point --models at this
# directory.
#
# Budget: about 0.9 GB per marker, ~6 GB for a full 7-marker run.
#
# Deliberately NOT defaulted here. Unset, the models follow whatever --results
# the run actually used (<results>/extended_models), so a run into a scratch
# results dir keeps its models with it instead of scattering them into the
# configured one. Set it to pin the stores somewhere else -- beside the
# priors, say -- and --models-out follows.
export NM_NM_EXTENDED_DIR

# Voxels per --chunk: --chunk c runs matrix columns [c*10000, (c+1)*10000)
# only (a test or a quick look). Not a unit of work: a run of every voxel, or
# of several chunks, goes through one pool of workers. 10000 matches the
# training run's archive numbering, so chunk c names the same voxels as
# Models_n<MARKER>_c<c>.zip did.
: "${NM_NM_CHUNK_SIZE:=10000}"

# Minimum healthy-control observations at a voxel before it is modelled at
# all (reference: min_hc=25).
: "${NM_NM_MIN_HC:=25}"

# Minimum controls per scanner and per sequence level (--mode extend without
# --combat). A smaller level is left out with all its scans: its offset
# would be fit from too few controls. Same rule as NM_COMBAT_MIN_PER_BATCH_HC.
: "${NM_NM_MIN_LEVEL_HC:=5}"

# Folds for a bare --cv (--cv K overrides it), and the seed for the
# synthesized points of every extension.
: "${NM_NM_N_FOLDS:=5}"
: "${NM_NM_SEED:=123}"

# Floor for the number of synthesized UKB points used in the extend step.
# The default n_synthesized is the cohort's own HC count; this floor stops a very
# small cohort from letting a handful of HC subjects overwhelm the prior.
: "${NM_NM_N_SYNTH_MIN:=100}"
export NM_NM_CHUNK_SIZE NM_NM_MIN_HC NM_NM_MIN_LEVEL_HC NM_NM_N_FOLDS NM_NM_SEED NM_NM_N_SYNTH_MIN

# Scratch: n01 puts one folder per run under NM_TMPDIR_ROOT (above) for the
# input matrices as memory maps, the model store's rows and the workers'
# outputs before they are written -- about 7 MB per scan, removed at the end.

# ---------------------------------------------------------------------------
# Marker scope
# ---------------------------------------------------------------------------
#
# VoxNorm owns exactly these markers.
NM_MARKER_NAMES=(FA MD ICVF ISOVF OD)
export NM_MARKER_NAMES

NM_DBM_MARKERS=(jacobians_abs jacobians_rel)
export NM_DBM_MARKERS

# Every marker above is denoised at its own resample step: FA/MD/ICVF/ISOVF/OD
# in a05_resample_to_ukb.sh, jacobians_abs/rel in a04_compute_dbm.sh, both
# through lib_common.sh's nm_denoise.

# ---------------------------------------------------------------------------
# Load the dependency manifest and the environment layer
# ---------------------------------------------------------------------------
#
# Deliberately at the END: both files may read NM_* values declared above.
# Every script that sources nm_config.sh gets nm_setup_env, nm_activate_venv
# and nm_preflight.
#
# shellcheck source=/dev/null
source "${NM_BIN_DIR}/nm_dependencies.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_paths.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_env.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_preflight.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_provenance.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_qc.sh"
# shellcheck source=/dev/null
source "${NM_LIB_DIR}/lib_intermediate_template.sh"

# ---------------------------------------------------------------------------
# QC thresholds
# ---------------------------------------------------------------------------
#
# >>> EVERY VALUE BELOW WAS CALIBRATED ON A SMALL SAMPLE. <<<
#
# Step 1: 187 sessions for brain volume, affine determinant and Jacobian SD;
# 118 of them for the Dice; only the 11 with DWI for the marker means.
# Step 0's eddy thresholds: two subjects. Comments give min / median /
# max where measured. These are CATASTROPHE DETECTORS, not normative ranges.
# A PASS means "this does not look like a failed registration"; it does NOT
# mean "this brain is normal". Every report.txt footer says so, and it must
# keep saying so.
#
# Each threshold is deliberately loose relative to its measured value -- the
# job is to catch a run that went badly wrong, not to police biology.

: "${NM_QC:=on}"                          # on|off -- off skips all quality checks

# --- Stage a01: T1 -----------------------------------------------------------
: "${NM_QC_BRAIN_VOL_MIN_CC:=700}"        # 1023 / 1268 / 1603 cc (n=187)
: "${NM_QC_BRAIN_VOL_MAX_CC:=2200}"
# Lowest SynthSeg --qc score (n=24: grey matter is the lowest in every
# session, 0.583 / 0.66 / 0.764). A 0.65 cut would flag 5 of 24 sessions
# that look right.
: "${NM_QC_SYNTHSEG_SCORE_MIN:=0.50}"
# SynthStrip --no-csf mask volume / SynthSeg total intracranial volume: two
# independent tools disagreeing flags a failed mask or segmentation.
: "${NM_QC_MASK_ICV_RATIO_MIN:=0.70}"    # 0.807 / 0.85 / 0.880 (n=24)
: "${NM_QC_MASK_ICV_RATIO_MAX:=0.95}"

# --- Stage a03: multispectral registration ----------------------------------
: "${NM_QC_AFFINE_DET_MIN:=0.4}"          # 0.546 / 0.664 / 0.916 (n=187); <1 because
: "${NM_QC_AFFINE_DET_MAX:=1.5}"          # the UKB template is larger than most heads

# --- Stage a04: DBM ----------------------------------------------------------
# sd of the relative jacobian inside the mask. A strong, cheap proxy for
# nonlinear registration quality: a diverged warp inflates it sharply.
: "${NM_QC_JAC_SD_MAX:=0.75}"             # 0.314 / 0.358 / 0.442 (n=187)

# --- Stage a05: UKB-space resampling (the decisive stage) -------------------
: "${NM_QC_REG_DICE_MIN:=0.90}"           # 0.939 / 0.961 / 0.972 (n=118); trips at ~8 mm shift
: "${NM_QC_FA_MEAN_MIN:=0.10}"            # 0.241 / 0.316 / 0.344 (n=11)
: "${NM_QC_FA_MEAN_MAX:=0.45}"
: "${NM_QC_ICVF_MEAN_MIN:=0.25}"          # 0.453 / 0.535 / 0.590 (n=11)
: "${NM_QC_ICVF_MEAN_MAX:=0.75}"
# Do NOT test the extremes of any marker instead: BSpline resampling
# overshoots at tissue edges, so a good FA map reaches -0.17 and 1.47.
: "${NM_QC_MD_MEAN_MIN:=0.0005}"          # mm^2/s; 0.00091 / 0.00100 / 0.00106 (n=11)
: "${NM_QC_MD_MEAN_MAX:=0.002}"           # mm^2/s
: "${NM_QC_ISOVF_MEAN_MIN:=0.05}"         # 0.188 / 0.216 / 0.243 (n=11)
: "${NM_QC_ISOVF_MEAN_MAX:=0.45}"
: "${NM_QC_OD_MEAN_MIN:=0.20}"            # 0.398 / 0.421 / 0.430 (n=11)
: "${NM_QC_OD_MEAN_MAX:=0.65}"

# --- Stage d02: Synb0-DisCo (synb0 route) ----------------------------------
# The port's registration check: the Dice overlap of the T1 brain mask,
# carried to the network's 2.5 mm grid, with the template's brain. Below
# this the T1-to-MNI affine may have failed, and the field with it. 0.85 is
# the port's own threshold.
: "${NM_QC_SYNB0_DICE_MIN:=0.85}"

# --- Stage d03: eddy --------------------------------------------------------
# eddy_quad already computes these on every DWI run and nothing had ever read
# them. Measured across the two real DWI subjects: qc_mot_abs 0.56 and 0.95,
# qc_outliers_tot 0.578 and 0.727. Thresholds clear the WORSE subject ~2x.
: "${NM_QC_EDDY_MOT_ABS_MAX:=2.0}"        # mm; measured 0.56 / 0.95
: "${NM_QC_EDDY_MOT_REL_MAX:=1.0}"        # mm; measured 0.33 / 0.40
: "${NM_QC_EDDY_OUTLIERS_MAX:=5.0}"       # %;  measured 0.578 / 0.727

export NM_QC \
       NM_QC_BRAIN_VOL_MIN_CC NM_QC_BRAIN_VOL_MAX_CC \
       NM_QC_SYNTHSEG_SCORE_MIN NM_QC_MASK_ICV_RATIO_MIN NM_QC_MASK_ICV_RATIO_MAX \
       NM_QC_AFFINE_DET_MIN NM_QC_AFFINE_DET_MAX \
       NM_QC_JAC_SD_MAX \
       NM_QC_REG_DICE_MIN \
       NM_QC_FA_MEAN_MIN NM_QC_FA_MEAN_MAX \
       NM_QC_ICVF_MEAN_MIN NM_QC_ICVF_MEAN_MAX \
       NM_QC_MD_MEAN_MIN NM_QC_MD_MEAN_MAX \
       NM_QC_ISOVF_MEAN_MIN NM_QC_ISOVF_MEAN_MAX \
       NM_QC_OD_MEAN_MIN NM_QC_OD_MEAN_MAX \
       NM_QC_SYNB0_DICE_MIN \
       NM_QC_EDDY_MOT_ABS_MAX NM_QC_EDDY_MOT_REL_MAX NM_QC_EDDY_OUTLIERS_MAX
