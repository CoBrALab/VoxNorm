#!/usr/bin/env bash
# c01_apply_combat.sh — thin wrapper around c01_apply_combat.py that loops
# over a list of markers and fills in VoxNorm's default paths. Called by
# bin/nm_3_combat.sh, or run directly (e.g. one marker per cluster job).
#
# Usage: c01_apply_combat.sh --demographics PATH [--mode fit|apply] [--marker NAME ...] [options]
#
#   --demographics PATH   required. See docs/reference/file_formats.md
#                         ("Demographics table") for the column contract.
#   --mode fit|apply      default fit. fit estimates the batch effects, saves
#                         them to <output-dir>/models and corrects every scan;
#                         apply corrects every scan with the models in
#                         --models, and estimates nothing.
#   --marker NAME         repeatable; default under fit: every marker in
#                         NM_MARKER_NAMES + NM_DBM_MARKERS
#                         (FA MD ICVF ISOVF OD jacobians_abs jacobians_rel);
#                         under apply: every marker with a model in --models.
#   --matrices DIR         step 2's output folder; default NM_MATRICES_DIR
#   --models DIR           apply only, required: the models/ folder of a fit
#   --output-dir DIR       default: beside --matrices, .combat/ for a build
#                          named .matrices, else <build>_combat/
#   --priors DIR           fit only; default NM_COMBAT_PRIORS_DIR
#   --min-per-batch-hc N   fit only; default NM_COMBAT_MIN_PER_BATCH_HC
#   --eb-iter N             fit only; default NM_COMBAT_EB_ITER
#   --eb-tol X              fit only; default NM_COMBAT_EB_TOL
#   --hc-one-per-subject oldest|youngest
#                         fit only; keep one adaptation scan per subject
#   --jobs N                markers run at the same time; default 1
#   --force                 rebuild even if the output already exists
#
# A marker whose harmonized matrix (and, under fit, its model) already
# exists is skipped, so a re-run after an interruption rebuilds only the
# markers that did not finish.
# Each marker is one Python process with its own log,
# <output-dir>/logs/c01_apply_combat_<marker>.log; at most --jobs run at once.
#
# Output, under --output-dir: models/<marker>.npz (fit only);
# matrices/<marker>_combat.parquet and matrices/ids_<marker>_combat.txt;
# qc/ (fit only: stats.tsv, stats_by_batch.tsv and four PNGs, one row per
# marker; each marker's QC data in qc/.markers/); logs/;
# demographics_combat.tsv (written by the first marker started).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Applies ComBat harmonization to the microstructure matrices, one marker at a
time. Called by bin/nm_3_combat.sh; same inputs and outputs.

Usage: c01_apply_combat.sh --demographics F [--mode fit|apply] [--marker NAME ...] [options]

Mode (default fit):
  --mode fit         estimate the batch effects on the controls, save the
                     models, harmonize every scan
  --mode apply       harmonize every scan with saved models (--models)

Inputs:
  --demographics F   id, timepoint, age, sex, batch, and under fit hc_adaptation, qc
  --matrices DIR     step 2's output folder (default: NM_MATRICES_DIR)
  --models DIR       apply: the models a fit saved
  --priors DIR       fit: default NM_COMBAT_PRIORS_DIR
  --marker NAME      repeatable (default: all seven markers under fit, every
                     marker in --models under apply)

Outputs:
  --output-dir DIR   default: beside --matrices, .combat/ (or <build>_combat/
                     for a build not named .matrices); holds models/ (fit),
                     matrices/<marker>_combat.parquet, matrices/ids_<marker>_combat.txt,
                     qc/ (fit), logs/, demographics_combat.tsv

Options: --force --jobs N   markers run at the same time (default 1; about 8 GB each)
  fit only: --min-per-batch-hc N --eb-iter N --eb-tol X
            --hc-one-per-subject oldest|youngest
EOF
}

for _arg in "$@"; do
  if [[ "${_arg}" == "-h" || "${_arg}" == "--help" ]]; then
    print_help
    exit 0
  fi
done

nm_setup_env
nm_preflight --stages c01 --quiet || exit 1
nm_activate_venv combat

_demographics="" _matrices="${NM_MATRICES_DIR}" _priors="${NM_COMBAT_PRIORS_DIR}"
_min_per_batch_hc="${NM_COMBAT_MIN_PER_BATCH_HC}" _eb_iter="${NM_COMBAT_EB_ITER}"
_eb_tol="${NM_COMBAT_EB_TOL}" _hc_one_per_subject="" _force="off"
_mode="fit" _models="" _output=""
_jobs=1
_markers=()
_fit_only=()   # fit-only options given, refused under --mode apply

while (($#)); do
  case "$1" in
    --demographics) _demographics=$2; shift 2 ;;
    --mode) _mode=$2; shift 2 ;;
    --marker) _markers+=("$2"); shift 2 ;;
    --matrices) _matrices=$2; shift 2 ;;
    --models) _models=$2; shift 2 ;;
    --output-dir) _output=$2; shift 2 ;;
    --models-out)
      echo "Error: --models-out was removed; a fit writes its models to <output-dir>/models." >&2
      echo "  Use --output-dir DIR to choose where all ComBat output goes." >&2
      exit 1 ;;
    --priors) _priors=$2; _fit_only+=("$1"); shift 2 ;;
    --min-per-batch-hc) _min_per_batch_hc=$2; _fit_only+=("$1"); shift 2 ;;
    --eb-iter) _eb_iter=$2; _fit_only+=("$1"); shift 2 ;;
    --eb-tol) _eb_tol=$2; _fit_only+=("$1"); shift 2 ;;
    --hc-one-per-subject) _hc_one_per_subject=$2; _fit_only+=("$1"); shift 2 ;;
    --jobs) _jobs=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; exit 1 ;;
  esac
done

if [[ -z "${_demographics}" ]]; then
  echo "Error: --demographics is required" >&2
  exit 1
fi
if [[ ! -f "${_demographics}" ]]; then
  echo "Error: --demographics file not found: $(nm_rel "${_demographics}")" >&2
  exit 1
fi
case "${_mode}" in
  fit)
    if [[ -n "${_models}" ]]; then
      echo "Error: --models is read under --mode apply only; under fit the models are written to <output-dir>/models" >&2
      exit 1
    fi
    if [[ ! -d "${_priors}" ]]; then
      echo "Error: ComBat priors directory not found: $(nm_rel "${_priors}")" >&2
      echo "  combat_priors/ is not vendored -- see docs/installation.md, 'External assets'." >&2
      exit 1
    fi
    ;;
  apply)
    if ((${#_fit_only[@]} > 0)); then
      echo "Error: $(IFS=" "; echo "${_fit_only[*]}"): fit-only option(s), not used under --mode apply" >&2
      echo "  (the settings come from the saved models)." >&2
      exit 1
    fi
    if [[ -z "${_models}" ]]; then
      echo "Error: --mode apply needs --models DIR (the models a --mode fit run saved)" >&2
      exit 1
    fi
    if [[ ! -d "${_models}" ]]; then
      echo "Error: --models directory not found: $(nm_rel "${_models}")" >&2
      exit 1
    fi
    ;;
  *)
    echo "Error: --mode must be fit or apply, got '${_mode}'" >&2
    exit 1
    ;;
esac

if [[ ! "${_jobs}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: --jobs must be a positive integer, got '${_jobs}'" >&2
  exit 1
fi

if ((${#_markers[@]} == 0)); then
  for m in "${NM_MARKER_NAMES[@]}" "${NM_DBM_MARKERS[@]}"; do
    if [[ "${_mode}" == "fit" || -f "${_models}/${m}.npz" ]]; then
      _markers+=("${m}")
    fi
  done
  if ((${#_markers[@]} == 0)); then
    echo "Error: no model (<marker>.npz) in --models $(nm_rel "${_models}")" >&2
    exit 1
  fi
fi
if [[ "${_mode}" == "apply" ]]; then
  for m in "${_markers[@]}"; do
    if [[ ! -f "${_models}/${m}.npz" ]]; then
      echo "Error: no model for ${m}: $(nm_rel "${_models}/${m}.npz") not found" >&2
      exit 1
    fi
  done
fi

nm_require_matrix_build "${_matrices}" || exit 1
matrix_dir="${_matrices}/matrices"
[[ -z "${_output}" ]] && _output=$(nm_combat_default_dir "${_matrices}")
nm_combat_check_dirs "${_output}" "${_matrices}" || exit 1
nm_combat_record_source "${_output}" "${_matrices}"
_models_out="${_output}/models"

if [[ "${_mode}" == "fit" ]]; then
  extra_args=(--mode fit --priors-dir "${_priors}" --models-out "${_models_out}"
    --min-per-batch-hc "${_min_per_batch_hc}" --eb-iter "${_eb_iter}" --eb-tol "${_eb_tol}")
  [[ -n "${_hc_one_per_subject}" ]] && extra_args+=(--hc-one-per-subject "${_hc_one_per_subject}")
else
  extra_args=(--mode apply --models "${_models}")
fi

demographics_out="${_output}/demographics_combat.tsv"
demographics_written="off"
log_dir="${_output}/${NM_SUBDIR_LOGS}"
mkdir -p "${log_dir}"

# Each marker runs as its own Python process with its own log, at most
# --jobs at a time. The first marker started writes demographics_combat.tsv.
declare -A running=()   # pid -> marker
failed=()

finish_one() {
  local pid marker
  if wait -n -p pid; then
    echo "  ${running[${pid}]}: done"
  else
    marker=${running[${pid}]}
    failed+=("${marker}")
    echo "  ${marker}: FAILED -- last lines of $(nm_rel "${log_dir}/c01_apply_combat_${marker}.log"):" >&2
    tail -n 20 "${log_dir}/c01_apply_combat_${marker}.log" | sed 's/^/    /' >&2
  fi
  unset "running[${pid}]"
}

for marker in "${_markers[@]}"; do
  if [[ "${_force}" != "on" && -f "${_output}/matrices/${marker}_combat.parquet" ]] &&
     [[ "${_mode}" == "apply" || -f "${_models_out}/${marker}.npz" ]]; then
    echo "$(nm_rel "${_output}")/matrices/${marker}_combat.parquet already exists, skipping (use --force to rebuild)"
    continue
  fi
  while ((${#running[@]} >= _jobs)); do finish_one; done

  marker_args=("${extra_args[@]}")
  if [[ "${demographics_written}" == "off" ]]; then
    marker_args+=(--demographics-out "${demographics_out}")
    demographics_written="on"
  fi

  "${NM_PYTHON}" "${NM_SRC_DIR}/combat/c01_apply_combat.py" \
    --marker "${marker}" \
    --matrices-dir "${matrix_dir}" \
    --output-dir "${_output}" \
    --demographics "${_demographics}" \
    "${marker_args[@]}" \
    >"${log_dir}/c01_apply_combat_${marker}.log" 2>&1 &
  running[$!]=${marker}
  echo "  ${marker}: started (log: $(nm_rel "${log_dir}/c01_apply_combat_${marker}.log"))"
done
while ((${#running[@]} > 0)); do finish_one; done

# One table and one image per check, one row per marker, from the QC data
# every fit run (this one or an earlier one) left in qc/.markers/.
# --mode apply leaves none and removes its markers' data, so the report is
# rebuilt from what is left, or removed when nothing is.
qc_dir="${_output}/qc"
if compgen -G "${qc_dir}/.markers/stats_*.tsv" >/dev/null; then
  "${NM_PYTHON}" "${NM_SRC_DIR}/combat/c01_apply_combat.py" --combine "${qc_dir}"
elif [[ -d "${qc_dir}" ]]; then
  rm -f "${qc_dir}"/stats.tsv "${qc_dir}"/stats_by_batch.tsv "${qc_dir}"/*.png
  rmdir "${qc_dir}/.markers" "${qc_dir}" 2>/dev/null || true
fi

if ((${#failed[@]} > 0)); then
  echo "Error: ComBat failed for: $(IFS=" "; echo "${failed[*]}")" >&2
  exit 1
fi
