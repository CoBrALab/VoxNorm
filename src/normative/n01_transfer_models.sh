#!/usr/bin/env bash
# n01_transfer_models.sh — thin wrapper around n01_transfer_models.py that loops
# over a list of markers and fills in VoxNorm's default paths. Called by
# bin/nm_4_normative.sh, or run directly for standalone/manual use
# (e.g. one marker at a time on a cluster — hand a joblist of these commands
# to qbatch yourself; this script never submits jobs, same as every other
# VoxNorm entry point).
#
# Usage: n01_transfer_models.sh --demographics PATH [--marker NAME ...] [options]
#
#   --demographics PATH   required. Column contract depends on --combat —
#                         see docs/reference/file_formats.md.
#   --marker NAME         repeatable; default: every marker in
#                         NM_MARKER_NAMES + NM_DBM_MARKERS
#                         (FA MD ICVF ISOVF OD jacobians_abs jacobians_rel).
#   --combat              read <marker>_combat.parquet from
#                         <combat-dir>/matrices instead of <marker>.parquet,
#                         and take Scanner from the 'batch' column with
#                         Sequence=UKB.
#   --combat-dir DIR      step 3's output folder; implies --combat.
#                         Default: beside --matrices, .combat/ for a build
#                         named .matrices, else <build>_combat/.
#   --mode MODE           extend (default) | fit | apply.
#                         extend fits this cohort's controls onto the UKB
#                         prior, SAVES the fitted models, then predicts.
#                         fit fits new models on the controls alone, with
#                         the UKB training's design and no priors, SAVES
#                         them, then predicts. apply loads the models of
#                         --models (the priors, or an extend or fit run's)
#                         and only predicts; when the store knows none of
#                         the cohort's scanners (or sequences), every scan
#                         is relabelled onto the store's most common one.
#   --matrices DIR         step 2's output folder; default NM_MATRICES_DIR
#   --models DIR           default NM_NM_PRIORS_DIR under --mode extend;
#                          required under --mode apply; not read under fit.
#   --models-out DIR       --mode extend and fit: where the fitted models are
#                          written. Default <--results>/extended_models, or
#                          NM_NM_EXTENDED_DIR when that is set.
#   --results DIR          default NM_NM_RESULTS_DIR
#   --n-synthesized N      integer or 'full'; default max(n_HC, 100).
#                          --mode extend only.
#   --cv [K]               also run a K-fold out-of-sample pass; K defaults to
#                          NM_NM_N_FOLDS (5). Fits K+1 models per voxel.
#                          --mode extend and fit only.
#   --chunk N              repeatable: only these blocks of 10,000 voxels;
#                          default every voxel
#   --hc-one-per-subject youngest|oldest
#                           which adaptation scan per id fits the
#                           extension; default youngest
#   --min-hc N             default NM_NM_MIN_HC
#   --min-level-hc N       default NM_NM_MIN_LEVEL_HC
#   --n-jobs N             default (nproc - 2), inside the Python
#   --force                rebuild markers that already have output
#
# Each marker is skipped individually if its z_mat/zscore_<marker>.parquet already
# exists — so re-running after an interruption only redoes the markers that
# didn't finish. Pass --force to rebuild anyway. Markers run serially, one
# Python process each, which runs every voxel in one pool of --n-jobs workers.
#
# Output, under --results: z_mat/{zscore,csf_outside_range,wm_outside_range}_<marker>.parquet
# (+ zscoreCV_ and zscoreOOF_<marker>.parquet under --cv), z_mat/ids_<marker>.txt,
# z_mat/scans_<marker>.tsv, models_metrics/metrics_<marker>.tsv,
# qc/normative/stats_<marker>.tsv (not under --mode apply, which fits
# nothing). Under --mode extend and fit, also
# --models-out/Models_n<MARKER>.zarr — the fitted models, an nmzarr store like
# the priors — and --models-out/levels_<MARKER>.json, so --mode apply
# --models <that dir> reads them back with no conversion step.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Fits or applies the normative models and writes z-score matrices, one marker
at a time. Called by bin/nm_4_normative.sh; same inputs.

Usage: n01_transfer_models.sh --demographics F [--marker NAME ...] [options]

Inputs:
  --demographics F   id, timepoint, age, sex, hc_adaptation, qc, plus batch (--combat)
                     or scanner and sequence (without)
  --matrices DIR     step 2's output folder (default: NM_MATRICES_DIR)
  --combat-dir DIR   step 3's output folder, implies --combat (default: .combat/ beside
                     --matrices, or <build>_combat/ for a build not named .matrices)
  --models DIR       extend: default NM_NM_PRIORS_DIR; apply: required; fit: not read
  --marker NAME      repeatable (default: all seven markers)

Outputs:
  --results DIR      z_mat/, models_metrics/, qc/normative/ (default: NM_NM_RESULTS_DIR)
  --models-out DIR   fitted models, --mode extend and fit (default: <results>/extended_models)

Options: --mode extend|fit|apply --combat --n-synthesized N --cv [K]
         --chunk N --min-hc N --min-level-hc N --hc-one-per-subject youngest|oldest
         --n-jobs N --force
EOF
}

for _arg in "$@"; do
  if [[ "${_arg}" == "-h" || "${_arg}" == "--help" ]]; then
    print_help
    exit 0
  fi
done

nm_setup_env
nm_preflight --stages n01 --quiet || exit 1
nm_activate_venv nm

_demographics="" _matrices="${NM_MATRICES_DIR}"
# Empty sentinel: the right default depends on --mode, which may be parsed
# after --models. Resolved once the loop is done.
_models="" _results="${NM_NM_RESULTS_DIR}"
_mode="extend" _models_out="${NM_NM_EXTENDED_DIR:-}"
_min_hc="${NM_NM_MIN_HC}" _min_level_hc="${NM_NM_MIN_LEVEL_HC}" _n_synth="" _combat="off" _combat_dir="" _cv=""
_force="off" _hc_one_per_subject="" _n_jobs=""
_markers=() _chunks=()

while (($#)); do
  case "$1" in
    --demographics) _demographics=$2; shift 2 ;;
    --marker) _markers+=("$2"); shift 2 ;;
    --combat) _combat="on"; shift ;;
    --combat-dir) _combat="on"; _combat_dir=$2; shift 2 ;;
    --mode) _mode=$2; shift 2 ;;
    --matrices) _matrices=$2; shift 2 ;;
    --models) _models=$2; shift 2 ;;
    --models-out) _models_out=$2; shift 2 ;;
    --results) _results=$2; shift 2 ;;
    --n-synthesized) _n_synth=$2; shift 2 ;;
    --cv) if [[ "${2:-}" =~ ^[0-9]+$ ]]; then _cv=$2; shift 2; else _cv="${NM_NM_N_FOLDS}"; shift; fi ;;
    --cv=*) _cv=${1#--cv=}; shift ;;
    --chunk) _chunks+=("$2"); shift 2 ;;
    --min-hc) _min_hc=$2; shift 2 ;;
    --min-level-hc) _min_level_hc=$2; shift 2 ;;
    --hc-one-per-subject) _hc_one_per_subject=$2; shift 2 ;;
    --n-jobs) _n_jobs=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; exit 1 ;;
  esac
done

case "${_mode}" in
  extend|fit|apply) ;;
  *) echo "Error: --mode must be extend, fit or apply; got '${_mode}'" >&2
     exit 1 ;;
esac

# extend reads the pretrained priors by default; apply reads the store
# --models names (no default); fit reads none.
# Unset NM_NM_EXTENDED_DIR means "keep the models with the results they
# came from", so it tracks --results rather than the configured results dir.
if [[ -z "${_models_out}" ]]; then
  _models_out="${_results}/extended_models"
fi

if [[ -z "${_models}" && "${_mode}" == "extend" ]]; then
  _models="${NM_NM_PRIORS_DIR}"
fi

if [[ "${_mode}" == "apply" && -z "${_models}" ]]; then
  echo "Error: --mode apply needs --models: the store to score against" >&2
  exit 1
fi
if [[ -z "${_demographics}" ]]; then
  echo "Error: --demographics is required" >&2
  exit 1
fi
if [[ ! -f "${_demographics}" ]]; then
  echo "Error: --demographics file not found: $(nm_rel "${_demographics}")" >&2
  exit 1
fi
if [[ "${_mode}" != "fit" && ! -d "${_models}" ]]; then
  if [[ "${_mode}" == "apply" ]]; then
    echo "Error: model store not found: $(nm_rel "${_models}")" >&2
    echo "  --models is the priors store (a .zarr folder) or a folder with" >&2
    echo "  Models_n<MARKER>.zarr in it, as an extend or fit run writes." >&2
  else
    echo "Error: pretrained model store not found: ${_models}" >&2
    echo "  The priors are not vendored: one nmzarr store (.zarr) for every marker." >&2
    echo "  Point --models / NM_NM_PRIORS_DIR at yours; python -m nmzarr convert" >&2
    echo "  makes one from the training run's Models_n<MARKER>_c<CHUNK>.zip archives." >&2
    echo "  See docs/installation.md, 'External assets'." >&2
  fi
  exit 1
fi

if ((${#_markers[@]} == 0)); then
  _markers=("${NM_MARKER_NAMES[@]}" "${NM_DBM_MARKERS[@]}")
fi

mkdir -p "${_results}"

extra_args=(--mode "${_mode}")
case "${_mode}" in
  extend) extra_args+=(--models-out-dir "${_models_out}" --models-dir "${_models}") ;;
  fit) extra_args+=(--models-out-dir "${_models_out}" --mask "${NM_MASK_2MM_DIL2}"
                    --voxel-index "${NM_MASK_2MM_VOXEL_INDEX}") ;;
  *) extra_args+=(--models-dir "${_models}") ;;
esac
[[ "${_combat}" == "on" ]] && extra_args+=(--combat)
[[ -n "${_cv}" ]] && extra_args+=(--cv "${_cv}")
[[ "${_force}" == "on" ]] && extra_args+=(--force)
[[ -n "${_hc_one_per_subject}" ]] && extra_args+=(--hc-one-per-subject "${_hc_one_per_subject}")
[[ -n "${_n_synth}" ]] && extra_args+=(--n-synthesized "${_n_synth}")
[[ -n "${_n_jobs}" ]] && extra_args+=(--n-jobs "${_n_jobs}")
for c in "${_chunks[@]}"; do extra_args+=(--chunk "${c}"); done

nm_require_matrix_build "${_matrices}" || exit 1
[[ -z "${_combat_dir}" ]] && _combat_dir=$(nm_combat_default_dir "${_matrices}")
if [[ "${_combat}" == "on" ]]; then
  nm_combat_check_dirs "${_combat_dir}" "${_matrices}" || exit 1
fi

for marker in "${_markers[@]}"; do
  echo "=== ${marker} ==="
  input_args=()
  if [[ "${_combat}" == "on" ]]; then
    input_args=(--input-matrix "${_combat_dir}/matrices/${marker}_combat.parquet"
      --input-ids "${_combat_dir}/matrices/ids_${marker}_combat.txt")
  fi
  # n01 runs in parallel with processes (--n-jobs), each on one thread.
  # OpenBLAS and OpenMP still start a pool of OMP_NUM_THREADS (NM_NTHREADS)
  # idle threads in every worker when they load, so n_jobs x NM_NTHREADS
  # threads in all, which can exceed a per-user thread limit (login nodes,
  # job cgroups). One thread each from the start.
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
  "${NM_PYTHON}" "${NM_SRC_DIR}/normative/n01_transfer_models.py" \
    --marker "${marker}" \
    --demographics "${_demographics}" \
    --matrices-dir "${_matrices}/matrices" \
    --results-dir "${_results}" \
    --min-hc "${_min_hc}" \
    --min-level-hc "${_min_level_hc}" \
    --chunk-size "${NM_NM_CHUNK_SIZE}" \
    --seed "${NM_NM_SEED}" \
    --n-synth-min "${NM_NM_N_SYNTH_MIN}" \
    "${input_args[@]}" "${extra_args[@]}"
done
