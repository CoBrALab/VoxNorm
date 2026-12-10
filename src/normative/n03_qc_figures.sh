#!/usr/bin/env bash
# n03_qc_figures.sh — thin wrapper around n03_qc_figures.py: the QC figures of
# one or more markers' normative runs. Called by bin/nm_4_normative.sh after
# n01, or run directly on finished results (it reads only n01's outputs and
# step 2's tissue matrices, so it can be rerun at any time).
#
# Usage: n03_qc_figures.sh [--marker NAME ...] [--results DIR] [--matrices DIR]
#                          [--n-jobs N]
#
#   --marker NAME    repeatable; default: every marker with a z-score matrix
#                    in --results
#   --results DIR    n01's results folder (default NM_NM_RESULTS_DIR)
#   --matrices DIR   step 2's output folder (default NM_MATRICES_DIR); reads
#                    matrices/probCSF.parquet and probWM.parquet
#   --n-jobs N       worker processes (default nm_nthreads, at most 16)
#
# Output, under --results/qc/normative/: metrics_<marker>.png,
# clamping_<marker>.png, calibration_<marker>.png, coverage_<marker>.png,
# flags_<marker>.tsv.
# Needs z_mat/scans_<marker>.tsv, written by n01: results from an older n01
# have to be rebuilt (nm_4_normative.sh --force) first.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Draws the QC figures of the normative runs: per marker, one metrics figure,
one clamping figure, one control calibration figure and one coverage map. Called by
bin/nm_4_normative.sh.

Usage: n03_qc_figures.sh [--marker NAME ...] [--results DIR] [--matrices DIR] [--n-jobs N]

Outputs: <results>/qc/normative/{metrics,clamping,calibration,coverage}_<marker>.png
         and flags_<marker>.tsv
EOF
}

_results="${NM_NM_RESULTS_DIR}" _matrices="${NM_MATRICES_DIR}" _n_jobs=""
_markers=()
while (($#)); do
  case "$1" in
    --marker) _markers+=("$2"); shift 2 ;;
    --results) _results=$2; shift 2 ;;
    --matrices) _matrices=$2; shift 2 ;;
    --n-jobs) _n_jobs=$2; shift 2 ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

nm_setup_env
nm_activate_venv nm

if ((${#_markers[@]} == 0)); then
  for f in "${_results}"/z_mat/zscore_*.parquet; do
    [[ -e "${f}" ]] || continue
    m=$(basename "${f}" .parquet)
    _markers+=("${m#zscore_}")
  done
fi
if ((${#_markers[@]} == 0)); then
  echo "Error: no z_mat/zscore_<marker>.parquet under $(nm_rel "${_results}")" >&2
  exit 1
fi

_n_jobs="${_n_jobs:-$(nm_nthreads)}"
((_n_jobs > 16)) && _n_jobs=16

for marker in "${_markers[@]}"; do
  echo "=== ${marker} ==="
  "${NM_PYTHON}" "${NM_SRC_DIR}/normative/n03_qc_figures.py" \
    --marker "${marker}" \
    --results "${_results}" \
    --matrices-dir "${_matrices}/matrices" \
    --voxel-index "${NM_MASK_2MM_VOXEL_INDEX}" \
    --template "${NM_MASK_2MM_DIL2}" \
    --n-jobs "${_n_jobs}"
done
