#!/usr/bin/env bash
# lib_common.sh — shared bash helpers sourced by VoxNorm's stage scripts.
#
# Not meant to be executed directly. Source it after `set -uo pipefail` /
# `set -eE -o functrace` are already active in the calling script:
#
#   source "${NM_LIB_DIR}/lib_common.sh"

# Prints a readable diagnostic (source file, function, line, exit status,
# failing command) when a trapped script aborts. Install with:
#
#   trap 'nm_failure_handler "${BASH_LINENO[*]}" "$LINENO" "${FUNCNAME[*]:-script}" "$?" "$BASH_COMMAND"' ERR
#
# (ported verbatim from master.sh, just renamed to avoid
# clashing with anything a caller may already define)
nm_failure_handler() {
  local lineno=$2
  local fn=$3
  local exitstatus=$4
  local msg=$5
  local lineno_fns=${1% 0}
  if [[ "$lineno_fns" != "0" ]]; then
    lineno="${lineno} ${lineno_fns}"
  fi
  echo "${BASH_SOURCE[1]}:${fn}[${lineno}] Failed with status ${exitstatus}: $msg" >&2
}

# Convenience installer — call this instead of retyping the trap line in
# every stage script.
nm_install_failure_trap() {
  trap 'nm_failure_handler "${BASH_LINENO[*]}" "$LINENO" "${FUNCNAME[*]:-script}" "$?" "$BASH_COMMAND"' ERR
}

# --- Stage-level resumability helpers, used by nm_1_anat.sh ---
#
# A stage is considered done once a "done_<marker>" file exists in logs/.state/
# (src/lib/lib_paths.sh's NM_SUBDIR_STATE). <marker> is the stage id
# (a01..a06, d01..d05).
# Stage scripts overwrite their outputs,
# so a stage that gets killed mid-way and is re-run simply overwrites
# whatever partial files it left behind — the marker is only ever touched
# after the stage's command(s) exit 0, so a killed stage is correctly
# re-run in full next time, never skipped.
#
# Usage in an orchestrator script (nm_1_anat.sh):
#   if nm_stage_pending "${outdir}" a02 "${_force}"; then
#     ...run stage a02...
#     nm_mark_stage_done "${outdir}" a02
#   else
#     echo "Step 2: already done, skipping"
#   fi

nm_stage_pending() {
  local outdir=$1 marker=$2 force=${3:-off}
  [[ "${force}" == "on" ]] && return 0
  [[ ! -f "${outdir}/${NM_SUBDIR_STATE}/done_${marker}" ]]
}

nm_mark_stage_done() {
  local outdir=$1 marker=$2
  mkdir -p "${outdir}/${NM_SUBDIR_STATE}"
  touch "${outdir}/${NM_SUBDIR_STATE}/done_${marker}"
}

# --- Shared inline-denoise helper ---
#
# Denoises one UKB-space marker with ANTs DenoiseImage (Gaussian noise model:
# MD, fractions and log jacobians are not Rician magnitudes). Every marker
# denoises inline at its own resample step (a05_resample_to_ukb.sh for
# FA/MD/ICVF/ISOVF/OD, a04_compute_dbm.sh for the jacobians); this helper is
# shared so the logic stays identical.
#
# Scale: the marker is divided by its 99th percentile of |value| inside
# <mask> and multiplied by 1000, denoised, then scaled back. ANTs' adaptive
# NLM has small absolute constants, so at MD's native scale (~1e-3 mm^2/s)
# it changes almost nothing; the other markers are scale-insensitive.
#
# Offset (jacobians): DenoiseImage skips patches whose mean is not positive,
# so log jacobians (mostly negative in older brains) were barely denoised.
# A fixed offset after scaling makes in-brain patches positive. It is a
# constant, not per-subject: ANTs compares patch-mean ratios, so the offset
# sets the filter strength (flat from 3000 up). Values below -offset (out of
# brain only) stay skipped.
#
# Usage: nm_denoise <input.nii.gz> <output.nii.gz> <mask.nii.gz> <tmpdir> [offset]
nm_denoise() {
  local input=$1 output=$2 mask=$3 tmpdir=$4 offset=${5:-0}
  local p99 f
  p99=$("${NM_NM_VENV}/bin/python" -I -c '
import sys
import nibabel as nib
import numpy as np
x = np.asarray(nib.load(sys.argv[1]).dataobj, dtype=np.float64)
k = np.asarray(nib.load(sys.argv[2]).dataobj) > 0.5
v = float(np.percentile(np.abs(x[k]), 99)) if k.any() else 0.0
if not v > 0:
    sys.exit(f"nm_denoise: 99th percentile of |{sys.argv[1]}| in mask is {v}")
print(repr(v))
' "${input}" "${mask}")
  f=$(echo "1000 / ${p99}" | bc -l)
  ImageMath 3 "${tmpdir}/_denoise_s.nii.gz" m "${input}" "${f}"
  if [[ "${offset}" != 0 ]]; then
    ImageMath 3 "${tmpdir}/_denoise_s.nii.gz" + "${tmpdir}/_denoise_s.nii.gz" "${offset}"
  fi
  DenoiseImage -d 3 -n Gaussian -i "${tmpdir}/_denoise_s.nii.gz" -o "${tmpdir}/_denoise_s_dn.nii.gz"
  if [[ "${offset}" != 0 ]]; then
    ImageMath 3 "${tmpdir}/_denoise_s_dn.nii.gz" - "${tmpdir}/_denoise_s_dn.nii.gz" "${offset}"
  fi
  ImageMath 3 "${output}" / "${tmpdir}/_denoise_s_dn.nii.gz" "${f}"
  rm -f "${tmpdir}/_denoise_s.nii.gz" "${tmpdir}/_denoise_s_dn.nii.gz"
}

# --- Inputs handed to FSL -------------------------------------------------

# FSL finds an image by its name without extension, and refuses one whose
# folder holds another file of the same stem that it takes for an image:
# `fslreorient2std t1.nii.gz` fails with "Could not find image" when t1.mnc
# sits next to it. So
# never give an FSL tool the user's own path: link the input into the
# stage's private tmpdir under a neutral name, and pass the link.
#
# Usage: img=$(nm_fsl_input <input.nii[.gz]> <tmpdir> <name>)
#   prints <tmpdir>/<name>.nii[.gz], a link to the input's real path.
nm_fsl_input() {
  local input=$1 tmpdir=$2 name=$3 ext link
  case "${input}" in
    *.nii.gz) ext=.nii.gz ;;
    *.nii)    ext=.nii ;;
    *) echo "Error: '${input}' must be .nii or .nii.gz" >&2; return 1 ;;
  esac
  link="${tmpdir}/${name}${ext}"
  ln -sfn -- "$(realpath -- "${input}")" "${link}" || return 1
  printf '%s\n' "${link}"
}

# --- SynthSeg -------------------------------------------------------------

# Runs a command in SynthSeg's environment: `mri_synthseg`, or `python3` for
# work on its outputs that must use the same numpy (a01's posterior sums).
#
# On the host that is the apptainer image NM_SYNTHSEG_SIMG, with <bind_dir>
# bound in. Inside the VoxNorm container apptainer cannot nest, so the
# image's own mri_synthseg script, models and package pins are installed
# natively (container/nm_base.def): mri_synthseg is on PATH and python3 is
# NM_SYNTHSEG_PYTHON. Same script, same models, same numpy/TensorFlow.
#
# Usage: nm_synthseg_exec <bind_dir> mri_synthseg|python3 [args...]
nm_synthseg_exec() {
  local bind=$1; shift
  if [[ "$(nm_detect_env_mode)" == "container" ]]; then
    if [[ "$1" == "python3" ]]; then
      shift
      "${NM_SYNTHSEG_PYTHON:?NM_SYNTHSEG_PYTHON not set in the container}" "$@"
    else
      "$@"
    fi
  else
    apptainer exec --bind "${bind}" "${NM_SYNTHSEG_SIMG}" "$@"
  fi
}

# --- Greedy -----------------------------------------------------------------

# Runs `greedy -d 3` with ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS threads.
#
# On the host that is the apptainer image NM_GREEDY_SIMG (ITK-SNAP 4.4.0,
# Greedy 1.3.0-alpha). The directory of every argument that is a path is bound
# in, by its real path. Inside the VoxNorm container apptainer cannot nest,
# so greedy must be on PATH.
#
# Usage: nm_greedy [greedy args...]
nm_greedy() {
  local threads="${ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS:-1}"
  if [[ "$(nm_detect_env_mode)" == "container" ]]; then
    greedy -d 3 -threads "${threads}" "$@"
    return
  fi
  local a d binds=() seen=" "
  for a in "$@"; do
    a=${a%%,*}                      # "aff.mat,-1" names aff.mat
    [[ "${a}" == /* ]] || continue
    d=$(dirname -- "${a}")
    [[ -d "${d}" ]] || continue
    for d in "${d}" "$(realpath -- "${d}")"; do
      [[ "${seen}" == *" ${d} "* ]] && continue
      seen+="${d} "; binds+=(--bind "${d}")
    done
  done
  apptainer exec "${binds[@]}" "${NM_GREEDY_SIMG}" greedy -d 3 -threads "${threads}" "$@"
}

# Registers a moving image to a fixed image with Greedy: centre-of-mass start,
# 12-DOF affine, then a deformable step, both with local NCC. Writes ANTs-style
# files, so every later stage applies them with antsApplyTransforms as before.
# A moving image smaller than the fixed one along an axis is zero-padded first
# (Greedy aborts otherwise); padding keeps world coordinates, so the transforms
# apply to the unpadded image unchanged:
#
#   <prefix>0GenericAffine.mat     affine, ITK binary (converted from Greedy's RAS matrix)
#   <prefix>1Warp.nii.gz           deformable step, ITK displacement field
#   <prefix>1InverseWarp.nii.gz    its inverse (greedy -iw)
#
# Forward chain: -t <prefix>1Warp.nii.gz -t <prefix>0GenericAffine.mat, as
# for antsRegistration. Channels are "<weight> <fixed> <moving>" triplets.
# The settings are those chosen in docs/adr/0001-greedy-registration.md.
#
# Usage: nm_greedy_register <prefix> <ncc_radius> <fixed_mask> <moving_mask|"">
#                           <weight> <fixed> <moving> [<weight> <fixed> <moving> ...]
nm_greedy_register() {
  local prefix=$1 radius=$2 fixed_mask=$3 moving_mask=$4
  shift 4
  local channels=() masks=(-gm "${fixed_mask}") init moving n=0
  local work; work=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
  # Greedy aborts if a moving image is smaller than the fixed image along any
  # axis (seen with -mm), so pad those first. See pad_to in nm_greedy.py.
  while (($#)); do
    moving=$("${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" pad_to \
      "${fixed_mask}" "$3" "${work}/moving_${n}.nii.gz")
    channels+=(-w "$1" -i "$2" "${moving}")
    n=$((n + 1))
    shift 3
  done
  if [[ -n "${moving_mask}" ]]; then
    moving=$("${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" pad_to \
      "${fixed_mask}" "${moving_mask}" "${work}/moving_mask.nii.gz")
    masks+=(-mm "${moving}")
    "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" com_init \
      "${fixed_mask}" "${moving_mask}" "${work}/init.mat"
    init=(-ia "${work}/init.mat")
  else
    init=(-ia-image-centers)
  fi
  nm_greedy -a -dof 12 -m NCC "${radius}" -n 100x50x10 "${init[@]}" "${masks[@]}" \
    "${channels[@]}" -o "${work}/affine.mat"
  nm_greedy -m NCC "${radius}" -n 100x70x40 "${masks[@]}" "${channels[@]}" \
    -it "${work}/affine.mat" -o "${prefix}1Warp.nii.gz" -wp 0
  nm_greedy -iw "${prefix}1Warp.nii.gz" "${prefix}1InverseWarp.nii.gz" -wp 0
  "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" ras2itk \
    "${work}/affine.mat" "${work}/affine.txt"
  ConvertTransformFile 3 "${work}/affine.txt" "${prefix}0GenericAffine.mat" --convertToAffineType
  rm -rf "${work}"
}

# Registers a moving image to a fixed image with a Greedy linear transform
# only: centre-of-mass start from the two masks, then rigid (dof 6) or affine
# (dof 12). Writes <prefix>0GenericAffine.mat, an ITK binary affine applied
# with antsApplyTransforms -t, like nm_greedy_register's.
# metric is Greedy's: "NMI" (different contrasts) or "NCC 4x4x4" (same
# contrast). The moving mask only sets the start; the fixed mask limits the
# metric.
#
# Usage: nm_greedy_linear <prefix> <6|12> <metric> <fixed_mask> <moving_mask>
#                         <fixed> <moving>
nm_greedy_linear() {
  local prefix=$1 dof=$2 metric=$3 fixed_mask=$4 moving_mask=$5 fixed=$6 moving=$7
  local work; work=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
  local -a m
  IFS=' ' read -r -a m <<< "${metric}"
  "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" com_init \
    "${fixed_mask}" "${moving_mask}" "${work}/init.mat"
  nm_greedy -a -dof "${dof}" -m "${m[@]}" -n 100x50x10 -ia "${work}/init.mat" \
    -gm "${fixed_mask}" -i "${fixed}" "${moving}" -o "${work}/affine.mat"
  "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_greedy.py" ras2itk \
    "${work}/affine.mat" "${work}/affine.txt"
  ConvertTransformFile 3 "${work}/affine.txt" "${prefix}0GenericAffine.mat" --convertToAffineType
  rm -rf "${work}"
}

# --- Stage output gate ----------------------------------------------------

# Verifies that the outputs an earlier stage should have left behind actually
# exist, before this stage starts working on them.
#
# This exists because of a real failure: a killed run left d01's done-marker in
# an output directory whose files had been deleted underneath it, so the next
# run skipped d01 as "already done" and d02 then died 78 lines in with a bare
# "cp: cannot stat .../b0_main.nii.gz". A completion marker is a promise about
# work, not evidence of its outputs — the README already flags stale markers as
# a hazard, so stages check rather than assume.
#
# Usage: nm_require_outputs <stage> <file> [<file> ...]
nm_require_outputs() {
  local stage=$1
  shift
  local missing=() f
  for f in "$@"; do
    [[ -e "${f}" ]] || missing+=("$(nm_rel "${f}")")
  done
  if ((${#missing[@]} > 0)); then
    echo "Error: ${stage} -- expected files are missing:" >&2
    printf '  %s\n' "${missing[@]}" >&2
    echo "" >&2
    echo "Either the stage just ran and did NOT produce these (a bug -- the stage" >&2
    echo "exited 0 without writing its outputs), or a stale logs/.state/done_* marker" >&2
    echo "claims an earlier stage is complete when its files are gone (interrupted" >&2
    echo "run, deleted files, a job killed between finishing work and writing it)." >&2
    echo "" >&2
    echo "This is deliberately fatal. Marking a stage done when it produced nothing" >&2
    echo "poisons every later resume, which is exactly the failure this guard exists" >&2
    echo "to stop. It is NOT a quality check -- see lib_qc.sh for those, which never" >&2
    echo "block." >&2
    echo "" >&2
    echo "Fix: re-run with --force, or delete the stale marker(s) in the output dir." >&2
    return 1
  fi
}

# Steps 3 and 4 take step 2's output folder (--matrices), not its matrices/
# subfolder: matrices/, qc/ and manifest_completeness.tsv are all found from
# it. Refuses a folder that is not one, and says what to pass when it is the
# matrices/ subfolder itself.
#
# Usage: nm_require_matrix_build <dir>
nm_require_matrix_build() {
  local dir=$1
  [[ -d "${dir}/matrices" ]] && return 0
  echo "Error: $(nm_rel "${dir}") is not a step-2 output folder (no matrices/ in it)." >&2
  if [[ "$(basename "${dir}")" == "matrices" && -d "${dir}/../qc" ]]; then
    echo "  Pass its parent instead: --matrices $(nm_rel "$(dirname "${dir}")")" >&2
  else
    echo "  Pass the folder bin/nm_2_matrices.sh wrote (default <results_root>/.matrices)." >&2
  fi
  return 1
}

# --- ComBat output folder (step 3) -------------------------------------------
#
# nm_combat_default_dir <matrices>: the default ComBat output folder of a
# matrix build, beside it. The default build name, .matrices, gives .combat;
# any other name X gives X_combat, so two builds in one folder never share
# their ComBat output.
nm_combat_default_dir() {
  local m=${1%/} parent base
  parent=$(dirname -- "${m}") base=$(basename -- "${m}")
  if [[ "${base}" == ".matrices" ]]; then
    printf '%s/.combat\n' "${parent}"
  else
    printf '%s/%s_combat\n' "${parent}" "${base}"
  fi
}

# nm_combat_check_dirs <combat dir> <matrices>: refuse a ComBat output folder
# that is the matrix build itself or one of its parent folders (the ComBat QC
# cleanup would then delete files step 2 wrote), and one that a run on
# another build wrote (its source.txt names that build).
nm_combat_check_dirs() {
  local out m src
  out=$(realpath -m -- "$1") m=$(realpath -m -- "$2")
  if [[ "${m}" == "${out}" || "${m}" == "${out}/"* ]]; then
    echo "Error: the ComBat output folder $(nm_rel "$1") is the matrix build $(nm_rel "$2") or a parent of it." >&2
    echo "  Use the default ($(nm_rel "$(nm_combat_default_dir "$2")")) or another --output-dir." >&2
    return 1
  fi
  [[ -f "$1/source.txt" ]] || return 0
  src=$(<"$1/source.txt")
  [[ "${src}" == "${m}" ]] && return 0
  echo "Error: $(nm_rel "$1") holds ComBat output for another matrix build:" >&2
  echo "  $(nm_rel "${src}"), not $(nm_rel "$2")." >&2
  echo "  Pass the matching --matrices, or another ComBat output folder." >&2
  return 1
}

# nm_combat_record_source <combat dir> <matrices>: note which build the
# folder's output comes from, for nm_combat_check_dirs.
nm_combat_record_source() {
  mkdir -p "$1"
  realpath -m -- "$2" >"$1/source.txt"
}

# --- Console vs. log -------------------------------------------------------
#
# The terminal (or SLURM's --output/--error files) shows only the pipeline's
# own messages; everything the wrapped tools print goes to a log file (see
# nm_run_logged below). To make that work, the first VoxNorm script in a
# process tree dups its stdout/stderr onto two "console" fds and exports
# their numbers. Child scripts inherit both the fds and the variables, so a
# stage script whose stdout has been pointed at a log can still reach the
# terminal through them. A stage script run on its own (a smoke test, by
# hand) finds no inherited fds and opens its own onto its stdout/stderr, so
# it behaves exactly as it always did.
if [[ -z "${NM_CONSOLE_OUT:-}" ]] || ! { true >&"${NM_CONSOLE_OUT}"; } 2>/dev/null; then
  exec {NM_CONSOLE_OUT}>&1 {NM_CONSOLE_ERR}>&2
  export NM_CONSOLE_OUT NM_CONSOLE_ERR
fi

# Usage: nm_msg <line> [<line> ...]   (one argument per output line)
#        nm_warn <line> [<line> ...]
#
# Prints a pipeline message to the console (msg: out, warn: err). Inside a
# logged stage (NM_STAGE_LOG set, stdout/stderr are the log) the lines
# are also written to the log, so it stays a complete, in-order record.
nm_msg() {
  printf '%s\n' "$@" >&"${NM_CONSOLE_OUT}"
  [[ -z "${NM_STAGE_LOG:-}" ]] || printf '%s\n' "$@"
}

nm_warn() {
  printf '%s\n' "$@" >&"${NM_CONSOLE_ERR}"
  [[ -z "${NM_STAGE_LOG:-}" ]] || printf '%s\n' "$@" >&2
}

# --- Logged command runner -------------------------------------------------
#
# Usage: nm_run_logged <logfile> [--stdout <file>] <cmd> [args...]
#
# Runs <cmd> (a script, binary or shell function) with its stdout+stderr
# appended to <logfile> and NOT shown on the terminal; only nm_msg /
# nm_warn lines inside it reach the console. With --stdout, the
# command's stdout goes to <file> instead (truncated) and only stderr is
# logged -- for commands whose stdout is data, like m01_build_manifest.sh.
#
# On failure, the last NM_LOG_TAIL_LINES (default 30) lines this run
# wrote to the log and its path are printed to the console, so the error is visible without
# opening the file. Returns the command's exit status.
#
# A failing command trips the ERR trap once inside (into the log); `return`
# at the end re-raises its status, which is what lets errexit and
# nm_install_failure_trap fire exactly once more, at the call site,
# same as an unwrapped invocation.
#
# Each invocation of the calling script starts a log afresh: the first
# nm_run_logged call on a given log truncates it, and later calls on the
# same log in that invocation append below it. A step that is skipped (already done,
# no --force) never calls this, so its log from the run that did the work is
# left as it was.
_nm_logs_started="${_nm_logs_started:-}"
nm_run_logged() {
  local log=$1
  shift
  local stdout_file=""
  if [[ "${1:-}" == "--stdout" ]]; then
    stdout_file=$2
    shift 2
  fi
  local rc=0 first_line=1
  mkdir -p "$(dirname "${log}")"
  case ":${_nm_logs_started}:" in
    *":${log}:"*) [[ -f "${log}" ]] && first_line=$(($(wc -l < "${log}") + 1)) ;;
    *) : > "${log}"; _nm_logs_started+=":${log}" ;;
  esac
  {
    printf '\n===== %s start   host=%s   job=%s\n' "$(date -Is)" "$(hostname)" "${SLURM_JOB_ID:-none}"
    printf '===== cwd: %s\n' "${PWD}"
    printf '===== argv: %s\n' "$*"
  } >> "${log}"
  # Run in a subshell with errexit back on and the caller's ERR trap
  # re-installed inside it, while the caller's own errexit and ERR trap are
  # paused. (A plain `cmd || rc=$?` would silently disable errexit inside a
  # shell function's whole body.)
  local err_trap errexit=off
  err_trap=$(trap -p ERR)
  [[ $- == *e* ]] && errexit=on
  trap - ERR
  set +e
  if [[ -n "${stdout_file}" ]]; then
    (eval "${err_trap}"; set -e; export NM_STAGE_LOG="${log}"; "$@") > "${stdout_file}" 2>> "${log}"
  else
    (eval "${err_trap}"; set -e; export NM_STAGE_LOG="${log}"; "$@") >> "${log}" 2>&1
  fi
  rc=$?
  [[ "${errexit}" == on ]] && set -e
  eval "${err_trap}"
  printf '===== %s end   exit=%s\n' "$(date -Is)" "${rc}" >> "${log}"
  if ((rc != 0)); then
    {
      echo "Error: $(basename "$1") failed (exit ${rc}). Last ${NM_LOG_TAIL_LINES:-30} lines of $(nm_rel "${log}"):"
      tail -n "+${first_line}" "${log}" | tail -n "${NM_LOG_TAIL_LINES:-30}" | sed 's/^/  | /'
      echo "Full output: $(nm_rel "${log}")"
    } >&"${NM_CONSOLE_ERR}"
  fi
  return "${rc}"
}

# --- Per-stage log capture -------------------------------------------------
#
# Usage: nm_run_stage <tp_root> <script> [args...]
#
# nm_run_logged with the log at <tp_root>/logs/<pipeline>/<stage>.log.
# <pipeline> is the script's folder under src/ (dwi, anat), and
# <stage> its basename without .sh, so a01_preprocess_t1.sh logs to
# logs/anat/a01_preprocess_t1.log.
nm_run_stage() {
  local root=$1
  shift
  local pipeline stage
  pipeline=$(basename "$(dirname "$1")")
  stage=$(basename "$1" .sh)
  nm_run_logged "${root}/${NM_SUBDIR_LOGS}/${pipeline}/${stage}.log" "$@"
}

# --- Input record -----------------------------------------------------------
#
# Usage: nm_record_input <tp_root> <role> <src> [force:on|off]
#
# Inputs are read where they are; nothing is copied into the output tree.
# This appends a row to logs/inputs.tsv (headered: date, role, path, size,
# sha256) recording which file was used for <role> (dwi, t1, fa, ...). If an
# earlier run recorded a different checksum for the same role, it is a hard
# error unless force is "on" -- this is what turns the documented "resumed
# with a changed input" hazard (see nm_1_anat.sh's header) into a
# loud failure instead of a subtly inconsistent subject. Recording an
# unchanged input again is a no-op.
nm_record_input() {
  local root=$1 role=$2 src=$3 force=${4:-off}
  local log="${root}/${NM_SUBDIR_LOGS}/inputs.tsv"
  local real size sum prev

  if [[ ! -f "${src}" ]]; then
    echo "Error: nm_record_input: input not found: $(nm_rel "${src}")" >&2
    return 1
  fi
  real=$(realpath -- "${src}")
  size=$(stat -L -c%s -- "${src}")
  sum=$(sha256sum -- "${src}" | cut -d' ' -f1)
  mkdir -p "$(dirname "${log}")"
  [[ -f "${log}" ]] || printf 'date\trole\tpath\tsize\tsha256\n' > "${log}"

  prev=$(awk -F'\t' -v r="${role}" 'NR > 1 && $2 == r { s = $5 } END { print s }' "${log}")
  if [[ "${prev}" == "${sum}" ]]; then
    return 0
  fi
  if [[ -n "${prev}" && "${force}" != "on" ]]; then
    echo "Error: the ${role} input $(nm_rel "${real}") differs from the one an earlier run of" >&2
    echo "  this subject used (see $(nm_rel "${log}"))." >&2
    echo "  Re-run with --force to reprocess with the new input, or restore the original." >&2
    return 1
  fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$(date -Is)" "${role}" "${real}" "${size}" "${sum}" >> "${log}"
}
