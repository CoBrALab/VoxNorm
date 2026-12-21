#!/usr/bin/env bash
# nm_1_anat.sh — step 1, the anatomical pipeline: process one
# subject+timepoint end-to-end, raw MRI -> per-subject UKB-space maps.
#
# NIfTI only. Stages:
#   a01  T1: reorient, SynthStrip mask, N4, denoise, SynthSeg, normalize
#   a02  FA: rigid to T1, denoise, linear resample to 1 mm
#   a03  multispectral (T1 + FA) registration to the UKB template
#   a04  DBM: log-jacobian maps
#   a05  resampling (and denoising) of every map to UKB space
#   a06  QC images
#
# Runs entirely for ONE subject+timepoint per invocation. There is no batch/
# qbatch mode — parallelizing across a cohort (SLURM array, GNU parallel, a
# plain shell loop, whatever fits your infrastructure) is entirely up to
# you; see docs/howto/anat.md for an example.
#
# Threads: 1 by default (--nthreads N or NM_NTHREADS for more), so a session
# runs on a small machine and many can run side by side without fighting
# over the cores.
#
# CLI style follows master.sh's (mandatory ID/OUT/T1/FA, optional
# MD/ICVF/ISOVF/OD), generalized: --id/--timepoint are opaque
# user-supplied strings, not assumed to be UKB session numbers.
#
# Resumable: outputs are written directly into the final
# <OUT>/<ID>/<TIMEPOINT>/ directory as each stage completes (not staged in a
# tmpdir and moved at the end), and each stage is marked done with a
# "logs/.state/done_aNN" file only after it exits successfully. Re-running the
# exact same command after an error/interruption (SLURM preemption, a killed
# job, a crashed stage) skips every already-completed stage and resumes at
# the first incomplete one — it does not start over from stage 1. If the
# subject+timepoint already completed fully (maps_UKB_probCSF.nii.gz + stage
# a06's marker both present), the whole invocation is a fast no-op. Use --force to
# ignore all of this and reprocess from scratch (e.g. after changing an
# input file) — or delete a specific "logs/.state/done_aNN" marker by hand to
# force just that stage and everything after it to redo.
#
# IMPORTANT: resume assumes each re-run passes the SAME arguments as the
# original invocation. Stages whose own marker already exists are skipped
# unconditionally, but later stages (a05, a06) branch on whichever
# --md/--icvf/--isovf/--od flags THIS invocation was given — if you drop a
# flag partway through a subject's processing, those later stages will
# branch inconsistently with what earlier stages actually produced. Use
# --force for a clean reprocess if you need to change which inputs are
# supplied for a given subject+timepoint.
#
# Usage (BIDS mode, the default way to run it):
#   nm_1_anat.sh --bids <DIR> --id <sub label> --timepoint <ses label> \
#     --out <DIR> [--dwi-out <DIR>] [any flag-mode option below, to override]
#
#   --t1 comes from the session's anat/ (at most one T1w), and
#   --fa/--md/--icvf/--isovf/--od from nm_0_dwi.sh's
#   output in <DWI_OUT>/sub-<label>/ses-<label>/ (--dwi-out, default --out;
#   FA required, the rest used when present). BIDS mode re-resolves on every
#   run: if stage 0 adds NODDI maps after a step-1 run, a resume sees new
#   inputs -- the hazard described above -- so rerun with --force.
#
# Usage (flag mode, for data not in BIDS or precomputed maps):
#   nm_1_anat.sh --id <ID> --timepoint <TP> --out <DIR> \
#     --t1 <path> --fa <path> \
#     [--md <path>] [--icvf <path>] [--isovf <path>] [--od <path>] \
#     [--intermediate-template <dir>] \
#     [--force]
#   nm_1_anat.sh --id <ID> --timepoint <TP> --out <DIR> \
#     --t1 <path> --t1-only
#
# Each of --t1/--fa/--md/--icvf/--isovf/--od must be .nii or .nii.gz. Inputs
# are read where they are, never copied or converted into the output tree;
# each is recorded (path, size, sha256) in logs/inputs.tsv by
# src/lib/lib_common.sh's nm_record_input.
#
# --intermediate-template <dir> registers the subject to a user-supplied
# intermediate template instead of directly to UKB, then carries both hops
# through to UKB space -- see
# docs/reference/cli/nm_prep_intermediate_template.md. The template->UKB registration is expensive but
# subject-independent, so it is NOT built here: build <dir> ONCE per template
# with bin/nm_prep_intermediate_template.sh. This script only reads
# it and fails with a clear message if it is not finished. See
# src/lib/lib_intermediate_template.sh.
#
# Output: <OUT>/<ID>/<TIMEPOINT>/ -- see src/lib/lib_paths.sh for the full
# layout. In short:
#   anat/                      per-stage intermediates, kept in full (no
#                              cleanup pass -- everything is kept for
#                              inspection and resume)
#   anat/maps_ukb_space/       maps_UKB_*.nii.gz, the markers themselves
#   qc/anat/                   QC images, report.txt, checks.tsv,
#                              provenance.{txt,tsv}
#   logs/anat/                 per-stage stdout+stderr
#   logs/.state/               done_<stage> markers, the QC worklog
#
# The QC report is written even when the run FAILS (nm_finalize, an
# EXIT trap).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_bids.sh"
nm_install_failure_trap
_ORIG_ARGV=("$@")

print_help() {
  cat <<'EOF'
Preprocesses one subject/timepoint into UK Biobank template space.

Usage:
  nm_1_anat.sh --bids DIR --id SUB --timepoint SES --out DIR [options]
  nm_1_anat.sh --id ID --timepoint TP --out DIR --t1 F --fa F [options]

Inputs:
  --bids DIR             BIDS dataset: T1w from anat/, maps from step 0 (flags override it)
  --dwi-out DIR          where step 0 wrote, with --bids (default: --out)
  --id, --timepoint      subject and session
  --t1, --fa             required (.nii or .nii.gz)
  --md, --icvf, --isovf, --od
                         optional
  --intermediate-template DIR
                         optional registration template, built once by
                         nm_prep_intermediate_template.sh

Outputs:
  --out DIR              <DIR>/<ID>/<TP>/anat/maps_ukb_space/maps_UKB_*.nii.gz
                         plus qc/anat/ and logs/

Options:
  --nthreads N           threads for each stage (default: NM_NTHREADS, else 1,
                         so it runs on small machines)
  --force                reprocess from scratch; a rerun otherwise resumes
  --t1-only              no diffusion data: skip FA preprocessing (a02),
                         register on T1 alone (a03), write no DWI maps (a05).
                         Flag mode only; not with --fa/--md/--icvf/--isovf/--od,
                         --bids or --intermediate-template

Full reference: docs/reference/cli/nm_1_anat.md
EOF
}

_bids="" _dwi_out="" _id="" _timepoint="" _out="" _t1="" _fa="" _md="" _icvf="" _isovf="" _od="" _force="off"
_intermediate_template="" _t1_only="off" _nthreads=""

while (($#)); do
  case "$1" in
    --bids) _bids=$2; shift 2 ;;
    --dwi-out) _dwi_out=$2; shift 2 ;;
    --id) _id=$2; shift 2 ;;
    --timepoint) _timepoint=$2; shift 2 ;;
    --out) _out=$2; shift 2 ;;
    --t1) _t1=$2; shift 2 ;;
    --fa) _fa=$2; shift 2 ;;
    --md) _md=$2; shift 2 ;;
    --icvf) _icvf=$2; shift 2 ;;
    --isovf) _isovf=$2; shift 2 ;;
    --od) _od=$2; shift 2 ;;
    --intermediate-template) _intermediate_template=$2; shift 2 ;;
    --nthreads) _nthreads=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    --t1-only) _t1_only="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

# Threads: --nthreads, else NM_NTHREADS, else 1. Deliberately not the CPU
# count of the machine or the SLURM allocation: one session on all cores
# swamps a small machine, and sessions run side by side would oversubscribe
# it. Checked here, before any output exists.
nm_set_nthreads "${_nthreads:-${NM_NTHREADS:-1}}" || exit 1

if [[ $# -eq 0 && -z "${_id}" && -z "${_t1}" && -z "${_bids}" ]]; then
  print_help
  exit 1
fi

if [[ "${_t1_only}" == "on" ]]; then
  _conflicts=()
  [[ -n "${_bids}" ]] && _conflicts+=("--bids")
  [[ -n "${_intermediate_template}" ]] && _conflicts+=("--intermediate-template")
  for _v in fa md icvf isovf od; do
    _vn="_${_v}"
    [[ -n "${!_vn}" ]] && _conflicts+=("--${_v}")
  done
  if ((${#_conflicts[@]} > 0)); then
    echo "Error: --t1-only cannot be used with $(IFS=' '; echo "${_conflicts[*]}")" >&2
    exit 1
  fi
  export NM_T1_ONLY=yes
else
  export NM_T1_ONLY=no
fi

# BIDS mode: fill every input the user did not pass explicitly. Labels are
# normalized first because the stage-0 maps live under <out>/sub-X/ses-Y/.
if [[ -n "${_bids}" && -n "${_id}" && -n "${_timepoint}" && -n "${_out}" ]]; then
  if ! _bids=$(nm_bids_root "${_bids}") \
     || ! _id=$(nm_bids_label "${_id}" sub) \
     || ! _timepoint=$(nm_bids_label "${_timepoint}" ses) \
     || ! nm_bids_fill_anat "${_bids}" "${_id}" "${_timepoint}" t1 \
     || ! nm_bids_fill_dwi_maps "${_dwi_out:-${_out}}/${_id}/${_timepoint}"; then
    exit 1
  fi
fi

missing_args=()
[[ -z "${_id}" ]] && missing_args+=("--id")
[[ -z "${_timepoint}" ]] && missing_args+=("--timepoint")
[[ -z "${_out}" ]] && missing_args+=("--out")
[[ -z "${_t1}" ]] && missing_args+=("--t1")
[[ "${_t1_only}" != "on" && -z "${_fa}" ]] && missing_args+=("--fa")
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: $(IFS=' '; echo "${missing_args[*]}")" >&2
  print_help
  exit 1
fi

outdir="${_out}/${_id}/${_timepoint}"
nm_subject_paths "${outdir}" --create anat

# A finished subject is a no-op only if it was run in the same mode
# (--t1-only or not); otherwise fall through to the mode guard below.
_mode_matches=no
if [[ "${_t1_only}" == "on" ]]; then
  [[ -f "${NM_D_STATE}/t1_only" ]] && _mode_matches=yes
else
  [[ ! -f "${NM_D_STATE}/t1_only" ]] && _mode_matches=yes
fi
if [[ "${_force}" != "on" && "${_mode_matches}" == yes && -f "${NM_D_UKB}/maps_UKB_probCSF.nii.gz" && -f "${NM_D_STATE}/done_a06" ]]; then
  echo "${_id}/${_timepoint}: already fully processed ($(nm_rel "${outdir}")). Use --force to reprocess."
  exit 0
fi

# Writes the QC report even when the run crashed -- that was the explicit
# requirement, and a bare `trap rm` could not do it. NM_CURRENT_STAGE
# (set by nm_qc_stage_begin) tells the report which stage was running
# when a failure happened. No cleanup pass: every intermediate is kept, for
# inspection and so a later --force rerun or manual resume has everything it
# needs.
nm_finalize() {
  local rc=$?
  nm_qc_write_report "${outdir}" "${rc}" "${_id}" "${_timepoint}" || true
}
trap nm_finalize EXIT

nm_setup_env
# Fail fast if a required tool/template is missing, rather than dying mid-stage
# after real work has already started.
if [[ "${_t1_only}" == "on" ]]; then
  nm_preflight --stages a01,a03,a04,a05,a06 --quiet || exit 1
else
  nm_preflight --stages a01,a02,a03,a04,a05,a06 --quiet || exit 1
fi

if [[ -n "${_intermediate_template}" ]]; then
  export NM_INTERMEDIATE_ACTIVE=yes
  # Read-only: checks the template directory is finished and exports
  # NM_INTERMEDIATE_* for stage a03. Never builds anything. See
  # src/lib/lib_intermediate_template.sh.
  nm_load_intermediate_template "${_intermediate_template}" || exit 1
else
  export NM_INTERMEDIATE_ACTIVE=no
fi

# Same hazard the header warns about for --md/etc. on a resume: if outdir
# already has stage-a03 output from an EARLIER invocation that disagrees with
# THIS invocation's --intermediate-template flag (dropped, added, or changed
# since), later stages would silently read stale files. Fail loudly instead
# -- --force reprocesses cleanly.
if [[ "${_force}" != "on" ]]; then
  _stale_intermediate=""
  if [[ "${NM_INTERMEDIATE_ACTIVE}" == "no" && -f "${NM_D_REG}/T1_NLregIntermediate_0GenericAffine.mat" ]]; then
    _stale_intermediate="found T1_NLregIntermediate_* but no --intermediate-template was given this run"
  elif [[ "${NM_INTERMEDIATE_ACTIVE}" == "yes" && -f "${NM_D_REG}/T1_NLregUKBB_0GenericAffine.mat" && ! -f "${NM_D_REG}/T1_NLregIntermediate_0GenericAffine.mat" ]]; then
    _stale_intermediate="found T1_NLregUKBB_* from a direct (non-intermediate) registration, but --intermediate-template was given this run"
  elif [[ "${NM_INTERMEDIATE_ACTIVE}" == "yes" ]]; then
    _prev_template=$(nm_intermediate_template_read_pointer "${NM_D_REG}")
    if [[ -n "${_prev_template}" && "${_prev_template}" != "${NM_INTERMEDIATE_DIR}" ]]; then
      _stale_intermediate="it was registered through $(nm_rel "${_prev_template}"), but --intermediate-template is $(nm_rel "${NM_INTERMEDIATE_DIR}") this run"
    fi
  fi
  # Same hazard for T1-only vs T1+FA: a03's registration and a05's maps
  # differ between the two, so a resume must not mix them.
  _stale_mode=""
  if [[ "${_t1_only}" == "on" ]] && [[ -f "${NM_D_STATE}/done_a02" || -f "${NM_D_REG}/FA_linregT1_0GenericAffine.mat" ]]; then
    _stale_mode="it was processed with FA before, but --t1-only was given this run"
  elif [[ "${_t1_only}" != "on" && -f "${NM_D_STATE}/t1_only" ]]; then
    _stale_mode="it was processed with --t1-only before, but not this run"
  fi
  if [[ -n "${_stale_mode}" ]]; then
    echo "Error: $(nm_rel "${outdir}"): ${_stale_mode}." >&2
    echo "Re-run with --force to reprocess cleanly." >&2
    exit 1
  fi
  if [[ -n "${_stale_intermediate}" ]]; then
    echo "Error: $(nm_rel "${outdir}") looks like it was processed with a different --intermediate-template before: ${_stale_intermediate}." >&2
    echo "Re-run with --force to reprocess cleanly, or delete the stale registration files by hand." >&2
    exit 1
  fi
fi

# Record what produced this subject, BEFORE any stage runs -- so the record
# exists even if the run dies partway.
nm_write_provenance "${outdir}" "$0" "${_ORIG_ARGV[@]}"
if [[ "${_t1_only}" == "on" ]]; then
  mkdir -p "${NM_D_STATE}"
  : > "${NM_D_STATE}/t1_only"
else
  rm -f "${NM_D_STATE}/t1_only"
fi
if [[ -n "${_bids}" ]]; then
  nm_bids_print_resolution
  nm_bids_write_resolution "${outdir}" preprocess
  nm_bids_write_derivative_description "${_out}" "${_bids}"
fi

nm_qc_init "${outdir}"
# --- Check and record the inputs (read in place, never converted) ---
for var in _t1 _fa _md _icvf _isovf _od; do
  file="${!var}"
  name="${var#_}"
  [[ -z "${file}" ]] && continue
  case "${file}" in
    *.nii|*.nii.gz) ;;
    *)
      echo "Error: --${name} has invalid file '$(nm_rel "${file}")'. Must be .nii or .nii.gz" >&2
      exit 1
      ;;
  esac
  if [[ ! -f "${file}" ]]; then
    echo "Error: --${name} file not found: $(nm_rel "${file}")" >&2
    exit 1
  fi
  # Record the input (path, size, sha256); a resume given a different file
  # for the same role stops here unless --force.
  nm_record_input "${outdir}" "${name}" "${file}" "${_force}"
done

# --- Run the pipeline stages, skipping ones already marked done ---

# Usage: run_stage <stage> <title> <script> [args...]
run_stage() {
  local stage=$1 title=$2
  shift 2
  if nm_stage_pending "${outdir}" "${stage}" "${_force}"; then
    nm_qc_stage_begin "${outdir}" "${stage}"
    echo "Stage ${stage}. ${title}"
    nm_run_stage "${outdir}" "$@"
    nm_require_outputs "${stage}" $("nm_qc_expected_outputs_${stage}" "${outdir}")
    nm_mark_stage_done "${outdir}" "${stage}"
    nm_qc_stage_end "${outdir}" "${stage}" || true
  else
    echo "Stage ${stage}. Already done, skipping"
  fi
}

run_stage a01 "T1: SynthStrip, N4, denoise, SynthSeg, normalize" \
  "${NM_SRC_DIR}/anat/a01_preprocess_t1.sh" "${_t1}" "${outdir}" "${_force}"

if [[ "${_t1_only}" == "on" ]]; then
  echo "Stage a02. Skipping FA (--t1-only)"
  nm_qc_stage_skipped "${outdir}" a02 "T1-only mode"
else
  run_stage a02 "FA preprocessing" "${NM_SRC_DIR}/anat/a02_preprocess_fa.sh" "${_fa}" "${outdir}"
fi

run_stage a03 "Multispectral registration to the UKB template" \
  "${NM_SRC_DIR}/anat/a03_register_multispectral.sh" "${outdir}"

run_stage a04 "DBM" "${NM_SRC_DIR}/anat/a04_compute_dbm.sh" "${outdir}"

resample_opt_args=()
[[ -n "${_md}" ]] && resample_opt_args+=(--md "${_md}")
[[ -n "${_icvf}" ]] && resample_opt_args+=(--icvf "${_icvf}")
[[ -n "${_isovf}" ]] && resample_opt_args+=(--isovf "${_isovf}")
[[ -n "${_od}" ]] && resample_opt_args+=(--od "${_od}")
run_stage a05 "Resample (and denoise) maps to UKB space" \
  "${NM_SRC_DIR}/anat/a05_resample_to_ukb.sh" "${outdir}" "${_fa}" "${resample_opt_args[@]}"

run_stage a06 "QC images" "${NM_SRC_DIR}/anat/a06_render_qc.sh" "${outdir}"

# The QC report happens in nm_finalize (EXIT trap).
echo "Done: $(nm_rel "${outdir}")"
