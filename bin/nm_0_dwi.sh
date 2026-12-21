#!/usr/bin/env bash

# nm_0_dwi.sh — reconstruct one subject+timepoint of raw DWI into
# the DTI/NODDI maps nm_1_anat.sh consumes.

# Runs ONE subject+timepoint per invocation
# there is no batch mode, parallelizing across a cohort is your call.

# Usage (BIDS mode, the default way to run it):
#   nm_0_dwi.sh --bids <DIR> --id <sub label> --timepoint <ses label> \
#     --out <DIR> [any flag-mode option below, to override what BIDS gives]
#
#   The DWI series, bval/bvec, phase-encoding direction (PhaseEncodingDirection),
#   readout time (TotalReadoutTime), reverse scan and (synb0 route) T1w are
#   read from the dataset by src/lib/lib_bids.sh + nm_bids.py; output
#   goes to <OUT>/sub-<label>/ses-<label>/. --no-rev ignores the reverse scan.
#
# Usage (flag mode, for data not in BIDS): every input is explicit.
#   nm_0_dwi.sh --id <ID> --timepoint <TP> --out <DIR> \
#     --dwi <path> --bval <p> --bvec <p> --pe-dir <AP|PA|LR|RL|SI|IS> \
#     [--json <p>] [--readout-time <sec>] \
#     [--dwi-rev <path> --bval-rev <p> --bvec-rev <p> --pe-dir-rev <dir> \
#      [--json-rev <p>] [--readout-time-rev <sec>]] \
#     [--t1 <path>] \
#     [--dti-shell <b>] [--noddi-shells <b,b,b>] [--min-shell-dirs <n>] \
#     [--b0-threshold <b>] [--nthreads <n>] [--force]
#
#   Route: topup if --dwi-rev is given, synb0 (Synb0-DisCo; needs --t1) otherwise.
#   A --dwi-rev without --bval-rev/--bvec-rev is a b0-only reverse scan (a
#   spin-echo fieldmap, e.g. BIDS fmap/*_epi): its first volume is used.

# --dwi/--dwi-rev/--t1 accept .nii or .nii.gz.
# Inputs are read where they are, never copied into the output tree; each
# one used by the chosen route is recorded (path, size, sha256) in
# logs/inputs.tsv by src/lib/lib_common.sh's nm_record_input.
#
# Resumable: re-running the same command skips completed stages.
#
# Output: <OUT>/<ID>/<TIMEPOINT>/ -- see src/lib/lib_paths.sh for the
# full layout. In short: 
#   dwi/{topup,eddy,dti,noddi}/: dwi/dti/dti_{FA,MD}.nii.gz
#     and dwi/noddi/noddi_{ICVF,ISOVF,OD}.nii.gz (the markers themselves,
#     feed straight into nm_1_anat.sh's --fa/--md/--icvf/--isovf/--od)
#   qc/dwi/{report.txt,checks.tsv,provenance.{txt,tsv},eddy.{pdf,json},
#     dti.png,noddi.png} (kept in its own
#     subdirectory so a subsequent nm_1_anat.sh run sharing the same
#     TP root writes to qc/anat/ instead, never colliding)

# logs/dwi/ (per-stage stdout+stderr) and logs/.state/ (done_d* markers, the QC worklog).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
source "${NM_LIB_DIR}/lib_bids.sh"
nm_install_failure_trap
_ORIG_ARGV=("$@")

print_help() {
  cat <<'EOF'
Reconstructs one subject/timepoint of raw DWI into DTI and NODDI maps.

Usage:
  nm_0_dwi.sh --bids DIR --id SUB --timepoint SES --out DIR [options]
  nm_0_dwi.sh --id ID --timepoint TP --out DIR \
      --dwi F --bval F --bvec F --pe-dir DIR \
      [--dwi-rev F --bval-rev F --bvec-rev F --pe-dir-rev DIR | --t1 F] [options]

Inputs:
  --bids DIR                 BIDS dataset; supplies everything below (flags override it)
  --id, --timepoint          subject and session (BIDS labels, sub-/ses- optional)
  --dwi, --bval, --bvec      main DWI series (.nii or .nii.gz)
  --pe-dir                   phase-encoding direction: AP PA LR RL SI IS
  --dwi-rev, --bval-rev, --bvec-rev, --pe-dir-rev
                             reverse series -> topup route; omit --bval-rev and
                             --bvec-rev for a b0-only reverse scan (fieldmap)
  --t1                       T1 for the synb0 route (no reverse series)

Outputs:
  --out DIR                  <DIR>/<ID>/<TP>/dwi/dti/dti_{FA,MD}.nii.gz
                             <DIR>/<ID>/<TP>/dwi/noddi/noddi_{ICVF,ISOVF,OD}.nii.gz
                             plus qc/dwi/ and logs/

Options: --no-rev --json --json-rev --readout-time --readout-time-rev --dti-shell
         --noddi-shells --min-shell-dirs --b0-threshold --nthreads --force

Full reference: docs/reference/cli/nm_0_dwi.md
EOF
}

_bids="" _id="" _timepoint="" _out="" _dwi="" _dwi_rev="" _t1=""
_pe_dir="" _pe_dir_rev="" _readout_time="" _readout_time_rev=""
_bval="" _bvec="" _json="" _bval_rev="" _bvec_rev="" _json_rev=""
_dti_shell="" _noddi_shells="" _min_shell_dirs="" _b0_threshold=""
_nthreads="" _no_rev="off" _force="off"

while (($#)); do
  case "$1" in
    --bids) _bids=$2; shift 2 ;;
    --id) _id=$2; shift 2 ;;
    --timepoint) _timepoint=$2; shift 2 ;;
    --out) _out=$2; shift 2 ;;
    --dwi) _dwi=$2; shift 2 ;;
    --dwi-rev) _dwi_rev=$2; shift 2 ;;
    --t1) _t1=$2; shift 2 ;;
    --pe-dir) _pe_dir=$2; shift 2 ;;
    --pe-dir-rev) _pe_dir_rev=$2; shift 2 ;;
    --readout-time) _readout_time=$2; shift 2 ;;
    --readout-time-rev) _readout_time_rev=$2; shift 2 ;;
    --bval) _bval=$2; shift 2 ;;
    --bvec) _bvec=$2; shift 2 ;;
    --json) _json=$2; shift 2 ;;
    --bval-rev) _bval_rev=$2; shift 2 ;;
    --bvec-rev) _bvec_rev=$2; shift 2 ;;
    --json-rev) _json_rev=$2; shift 2 ;;
    --dti-shell) _dti_shell=$2; shift 2 ;;
    --noddi-shells) _noddi_shells=$2; shift 2 ;;
    --min-shell-dirs) _min_shell_dirs=$2; shift 2 ;;
    --b0-threshold) _b0_threshold=$2; shift 2 ;;
    --nthreads) _nthreads=$2; shift 2 ;;
    --no-rev) _no_rev="on"; shift ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

if [[ $# -eq 0 && -z "${_id}" && -z "${_dwi}" && -z "${_bids}" ]]; then
  print_help
  exit 1
fi

missing_args=()
[[ -z "${_id}" ]] && missing_args+=("--id")
[[ -z "${_timepoint}" ]] && missing_args+=("--timepoint")
[[ -z "${_out}" ]] && missing_args+=("--out")
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: $(IFS=' '; echo "${missing_args[*]}")" >&2
  print_help
  exit 1
fi

# --- BIDS mode: fill every input the user did not pass explicitly ----------
#
# After this block the run is indistinguishable from a flag-mode run with
# the same values, so every check below applies to both modes.
if [[ -n "${_bids}" ]]; then
  if ! _bids=$(nm_bids_root "${_bids}") \
     || ! _id=$(nm_bids_label "${_id}" sub) \
     || ! _timepoint=$(nm_bids_label "${_timepoint}" ses) \
     || ! nm_bids_fill_dwi "${_bids}" "${_id}" "${_timepoint}" "${_no_rev}"; then
    exit 1
  fi
  # Synb0-DisCo needs a T1w; the topup route never reads one.
  if [[ -z "${_dwi_rev}" ]] && ! nm_bids_fill_anat "${_bids}" "${_id}" "${_timepoint}" t1; then
    exit 1
  fi
fi

[[ -z "${_dwi}" ]] && missing_args+=("--dwi")
[[ -z "${_bval}" ]] && missing_args+=("--bval")
[[ -z "${_bvec}" ]] && missing_args+=("--bvec")
[[ -z "${_pe_dir}" ]] && missing_args+=("--pe-dir")
# A reverse series without --bval-rev/--bvec-rev is b0-only (e.g. a BIDS
# fmap/*_epi fieldmap); one of the two without the other is a mistake.
rev_b0_only="off"
if [[ -n "${_dwi_rev}" ]]; then
  if [[ -z "${_bval_rev}" && -z "${_bvec_rev}" ]]; then
    rev_b0_only="on"
  else
    [[ -z "${_bval_rev}" ]] && missing_args+=("--bval-rev")
    [[ -z "${_bvec_rev}" ]] && missing_args+=("--bvec-rev")
  fi
fi
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: $(IFS=' '; echo "${missing_args[*]}")" >&2
  print_help
  exit 1
fi

# Readout time defaults to 0.06325s (not critical) 
# --pe-dir had no default and has to be specified
readout_time_defaulted="off"
if [[ -z "${_readout_time}" ]]; then
  _readout_time="${NM_DWI_READOUT_TIME}"
  readout_time_defaulted="on"
fi

# Config-backed defaults, overridable per run.
: "${_dti_shell:=${NM_DWI_DTI_SHELL}}"
: "${_min_shell_dirs:=${NM_DWI_MIN_SHELL_DIRS}}"
: "${_b0_threshold:=${NM_DWI_B0_THRESHOLD}}"
: "${_nthreads:=$(nm_nthreads)}"

# --b0-threshold is a CLI override of the config value the stage scripts read.
export NM_DWI_B0_THRESHOLD="${_b0_threshold}"

nm_setup_env
# --nthreads for every stage and the tools it starts (OpenMP, ITK).
nm_set_nthreads "${_nthreads}" || exit 1
# Fail fast if a required tool/template is missing.
nm_preflight --stages d01,d02,d03,d04,d05 --quiet || exit 1
# --- Validate arguments ----------------------------------------------------

# `if !` rather than a bare call: it keeps the ERR trap from also firing and
# appending a stack line after the helper's own clear message.
if ! nm_dwi_pe_to_vector "${_pe_dir}" > /dev/null; then
  exit 1
fi

if ! awk -v t="${_readout_time}" 'BEGIN { exit !(t + 0 > 0) }'; then
  echo "Error: --readout-time must be a positive number of seconds, got '${_readout_time}'" >&2
  echo "  (typical EPI values are around 0.05-0.10 s; a BIDS sidecar reports it" >&2
  echo "   as TotalReadoutTime, or compute EffectiveEchoSpacing * (ReconMatrixPE - 1))" >&2
  exit 1
fi

# Every input is explicit by now (given, or filled from --bids); nothing is
# guessed from filenames. The JSON sidecars are optional and used for
# nothing but the advisory --pe-dir check further down.
for pair in "--dwi:${_dwi}" "--bval:${_bval}" "--bvec:${_bvec}" "--json:${_json}"; do
  flag="${pair%%:*}"
  path="${pair#*:}"
  if [[ -n "${path}" && ! -f "${path}" ]]; then
    echo "Error: ${flag} file not found: $(nm_rel "${path}")" >&2
    exit 1
  fi
done

# --- Decide the route ------------------------------------------------------

if [[ "${_no_rev}" == "on" ]]; then
  if [[ -n "${_dwi_rev}" ]]; then
    echo "Error: --no-rev and --dwi-rev are mutually exclusive" >&2
    exit 1
  fi
  echo "Reverse phase-encoding scan ignored (--no-rev) -> route: synb0"
  route="synb0"
elif [[ -n "${_dwi_rev}" ]]; then
  echo "Reverse phase-encoding scan: $(nm_rel "${_dwi_rev}")  -> route: topup"
  route="topup"
else
  echo "No reverse phase-encoding scan (no --dwi-rev, or none in the BIDS session) -> route: synb0"
  route="synb0"
fi

# --- Route-specific requirements -------------------------------------------

if [[ "${route}" == "topup" ]]; then
  # --pe-dir-rev stays mandatory.
  if [[ -z "${_pe_dir_rev}" ]]; then
    opposite=$(nm_dwi_pe_opposite "${_pe_dir}" 2>/dev/null || true)
    echo "Error: a reverse phase-encoding scan is in use ($(nm_rel "${_dwi_rev}"))," >&2
    echo "       so --pe-dir-rev is required but missing." >&2
    if [[ -n "${opposite}" ]]; then
      echo "  If it is the anatomical opposite of --pe-dir ${_pe_dir}, that is:" >&2
      echo "    --pe-dir-rev ${opposite}" >&2
    fi
    echo "  To use Synb0-DisCo instead, omit --dwi-rev (flag mode) or pass --no-rev (--bids mode)." >&2
    exit 1
  fi

  # --readout-time-rev defaults to matching the main scan.
  if [[ -z "${_readout_time_rev}" ]]; then
    _readout_time_rev="${_readout_time}"
  fi

  if ! nm_dwi_pe_to_vector "${_pe_dir_rev}" > /dev/null; then
    exit 1
  fi

  if ! awk -v t="${_readout_time_rev}" 'BEGIN { exit !(t + 0 > 0) }'; then
    echo "Error: --readout-time-rev must be a positive number of seconds, got '${_readout_time_rev}'" >&2
    exit 1
  fi

  for pair in "--dwi-rev:${_dwi_rev}" "--bval-rev:${_bval_rev}" "--bvec-rev:${_bvec_rev}" "--json-rev:${_json_rev}"; do
    flag="${pair%%:*}"
    path="${pair#*:}"
    if [[ -n "${path}" && ! -f "${path}" ]]; then
      echo "Error: ${flag} file not found: $(nm_rel "${path}")" >&2
      exit 1
    fi
  done
else
  # synb0-route checks, done up front rather than an hour into the run.
  if [[ -z "${_t1}" ]]; then
    echo "Error: no reverse phase-encoding scan is available, so distortion correction" >&2
    echo "       falls back to Synb0-DisCo, which needs an anatomical image: pass --t1" >&2
    echo "       (in --bids mode, the session has no anat/*_T1w image)." >&2
    exit 1
  fi
  if [[ ! -f "${_t1}" ]]; then
    echo "Error: --t1 file not found: $(nm_rel "${_t1}")" >&2
    exit 1
  fi
  # Checked HERE, before any work: preflight lists node and NM_SYNB0_DIR as
  # optional, since only this route needs them.
  if ! command -v node >/dev/null 2>&1; then
    echo "Error: the synb0 route runs Neurodesk's port of Synb0-DisCo under Node.js," >&2
    echo "  and no 'node' is on PATH. Install Node.js 24 (see docs/installation.md)," >&2
    echo "  or run this subject in the VoxNorm container, which includes it." >&2
    exit 1
  fi
  # The T1 preparation step 1 shares (anat_prepare_t1.sh): preflight lists
  # its tools under a01 only, so the topup route does not need them.
  for tool in fslreorient2std ImageMath synthstrip N4BiasFieldCorrection DenoiseImage; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
      echo "Error: the synb0 route prepares the T1 as step 1 does, and '${tool}'" >&2
      echo "  is not on PATH. Run bin/nm_preflight.sh --stages a01 for the details, or" >&2
      echo "  run this subject in the VoxNorm container, which includes it." >&2
      exit 1
    fi
  done
  for f in sdc/src/synb0/pipeline.js models/fold1.onnx; do
    if [[ ! -f "${NM_SYNB0_DIR}/${f}" ]]; then
      echo "Error: the Synb0-DisCo port is not in NM_SYNB0_DIR ($(nm_rel "${NM_SYNB0_DIR}")):" >&2
      echo "  ${f} is missing. container/build.sh synb0 assembles the folder" >&2
      echo "  (see docs/installation.md); the VoxNorm container includes it." >&2
      exit 1
    fi
  done
fi

# --- Advisory JSON cross-check ---------------------------------------------
#
# Warnings if specified parameters are different than the ones in the JSON
nm_dwi_check_pe_json "${_json}" "${_pe_dir}" "main scan"
if [[ "${route}" == "topup" ]]; then
  nm_dwi_check_pe_json "${_json_rev}" "${_pe_dir_rev}" "reverse scan"
fi

# --- Run -------------------------------------------------------------------

outdir="${_out}/${_id}/${_timepoint}"
nm_subject_paths "${outdir}" --create dwi

# Checked BEFORE provenance/QC-init/input records are touched
if [[ "${_force}" != "on" && -f "${NM_D_NODDI}/noddi_ICVF.nii.gz" && -f "${NM_D_STATE}/done_d05" ]]; then
  echo "${_id}/${_timepoint}: already fully processed ($(nm_rel "${outdir}")). Use --force to reprocess."
  exit 0
fi

export NM_QC_TAG=dwi
export NM_QC_DIR="${NM_SUBDIR_QC_DWI}"

# Record what produced this subject before any stage runs
nm_write_provenance "${outdir}" "$0" "${_ORIG_ARGV[@]}"
if [[ -n "${_bids}" ]]; then
  nm_bids_print_resolution
  nm_bids_write_resolution "${outdir}" dwi
  nm_bids_write_derivative_description "${_out}" "${_bids}"
fi
nm_qc_init "${outdir}"

# Write the QC report on EXIT, so it exists after a crash as well as a
# success.
nm_dwi_finalize() {
  local rc=$?
  nm_qc_write_report "${outdir}" "${rc}" "${_id}" "${_timepoint}" || true
}
trap nm_dwi_finalize EXIT

# Inputs are read where they are, never copied into the output tree.
# Recording each one (path, size, sha256) is what stops a resume that was
# given a different file under the same role.
nm_record_input "${outdir}" dwi "${_dwi}" "${_force}"
nm_record_input "${outdir}" dwi_bval "${_bval}" "${_force}"
nm_record_input "${outdir}" dwi_bvec "${_bvec}" "${_force}"
if [[ -n "${_json}" ]]; then
  nm_record_input "${outdir}" dwi_json "${_json}" "${_force}"
fi
if [[ "${route}" == "topup" ]]; then
  nm_record_input "${outdir}" dwi_rev "${_dwi_rev}" "${_force}"
  if [[ "${rev_b0_only}" == "off" ]]; then
    nm_record_input "${outdir}" dwi_rev_bval "${_bval_rev}" "${_force}"
    nm_record_input "${outdir}" dwi_rev_bvec "${_bvec_rev}" "${_force}"
  fi
  if [[ -n "${_json_rev}" ]]; then
    nm_record_input "${outdir}" dwi_rev_json "${_json_rev}" "${_force}"
  fi
else
  nm_record_input "${outdir}" synb0_t1 "${_t1}" "${_force}"
fi

echo "Route: ${route}   Threads: ${_nthreads}   Output: $(nm_rel "${outdir}")"
if [[ "${route}" == "topup" && "${rev_b0_only}" == "on" ]]; then
  echo "Reverse scan: b0-only (no --bval-rev/--bvec-rev); its first volume is the reverse b0"
fi

if [[ "${readout_time_defaulted}" == "on" ]]; then
  echo "Readout time: ${_readout_time} s (default; --readout-time not given)"
  echo "  Safe for this pipeline: the field is only ever consumed by eddy, and the"
  echo "  two rescale identically, so a scaling error cancels. Pass --readout-time if"
  echo "  you export the field (topup_fieldcoef.nii.gz or field_hz.nii.gz) to other software."
else
  echo "Readout time: ${_readout_time} s"
fi

if nm_stage_pending "${outdir}" d01 "${_force}"; then
  nm_qc_stage_begin "${outdir}" d01
  echo "Step d1. Prepare DWI (normalize, pad, acqparams, index, b0s)"
  if [[ "${route}" == "topup" ]]; then
    nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d01_prepare_dwi.sh" "${outdir}" \
      "${_dwi}" "${_bval}" "${_bvec}" "${_pe_dir}" "${_readout_time}" "${route}" \
      "${_dwi_rev}" "${_bval_rev}" "${_bvec_rev}" "${_pe_dir_rev}" "${_readout_time_rev}"
  else
    nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d01_prepare_dwi.sh" "${outdir}" \
      "${_dwi}" "${_bval}" "${_bvec}" "${_pe_dir}" "${_readout_time}" "${route}"
  fi
  nm_qc_stage_end "${outdir}" d01 || true

  # d01 warns and exits 0 (instead of crashing) when neither series has a b0
  if [[ ! -f "${NM_D_TOPUP}/acqparams.txt" ]]; then
    echo "WARNING: d01 could not prepare this subject+timepoint (see the WARN QC row" >&2
    echo "  above) -- stopping here. No dwi/{topup,eddy,dti,noddi} output beyond" >&2
    echo "  what d01 itself wrote." >&2
    exit 0
  fi
  nm_mark_stage_done "${outdir}" d01
else
  echo "Step d1. Already done, skipping"
fi

if nm_stage_pending "${outdir}" d02 "${_force}"; then
  nm_qc_stage_begin "${outdir}" d02
  echo "Step d2. Estimate susceptibility field (${route})"
  nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d02_estimate_fieldmap.sh" "${outdir}" "${route}" "${_nthreads}" "${_t1}" "${_force}"
  nm_mark_stage_done "${outdir}" d02
  nm_qc_stage_end "${outdir}" d02 || true
else
  echo "Step d2. Already done, skipping"
fi

if nm_stage_pending "${outdir}" d03 "${_force}"; then
  nm_qc_stage_begin "${outdir}" d03
  echo "Step d3. Eddy correction"
  nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d03_run_eddy.sh" "${outdir}" "${_nthreads}"
  nm_mark_stage_done "${outdir}" d03
  nm_qc_stage_end "${outdir}" d03 || true
else
  echo "Step d3. Already done, skipping"
fi

if nm_stage_pending "${outdir}" d04 "${_force}"; then
  nm_qc_stage_begin "${outdir}" d04
  echo "Step d4. Fit DTI"
  nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d04_fit_dti.sh" "${outdir}" "${_dti_shell}"
  nm_mark_stage_done "${outdir}" d04
  nm_qc_stage_end "${outdir}" d04 || true
else
  echo "Step d4. Already done, skipping"
fi

if nm_stage_pending "${outdir}" d05 "${_force}"; then
  nm_qc_stage_begin "${outdir}" d05
  echo "Step d5. Fit NODDI"
  nm_run_stage "${outdir}" "${NM_SRC_DIR}/dwi/d05_fit_noddi.sh" "${outdir}" "${_min_shell_dirs}" "${_nthreads}" "${_noddi_shells}"
  nm_mark_stage_done "${outdir}" d05
  nm_qc_stage_end "${outdir}" d05 || true
else
  echo "Step d5. Already done, skipping"
fi

# The QC report is written by nm_dwi_finalize (EXIT trap)
echo "Done: $(nm_rel "${outdir}")"
echo
echo "Feed these into nm_1_anat.sh:"
# d04/d05 warn and skip (rather than abort) when the acquisition can't
# support a tensor/NODDI fit
if [[ -f "${NM_D_DTI}/dti_FA.nii.gz" ]]; then
  echo "  --fa    $(nm_rel "${NM_D_DTI}/dti_FA.nii.gz")"
  echo "  --md    $(nm_rel "${NM_D_DTI}/dti_MD.nii.gz")"
else
  echo "  (no --fa/--md: d04 found no usable shell for this subject -- see the WARN"        "QC row above. nm_1_anat.sh cannot run without --fa.)"
fi
if [[ -f "${NM_D_NODDI}/noddi_ICVF.nii.gz" ]]; then
  echo "  --icvf  $(nm_rel "${NM_D_NODDI}/noddi_ICVF.nii.gz")"
  echo "  --isovf $(nm_rel "${NM_D_NODDI}/noddi_ISOVF.nii.gz")"
  echo "  --od    $(nm_rel "${NM_D_NODDI}/noddi_OD.nii.gz")"
else
  echo "  (no --icvf/--isovf/--od: d05 found no usable shell for this subject -- see"        "the WARN QC row above. --icvf/--isovf/--od are optional.)"
fi
