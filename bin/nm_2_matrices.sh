#!/usr/bin/env bash
# nm_2_matrices.sh — step 2: build the subjects x voxels matrices.
#
#   src/matrices/m01_build_manifest.sh > manifest.tsv   (skipped with --manifest)
#   src/matrices/m02_collect_qc.py manifest.tsv         (every session's QC
#                                                         checks: qc/ tables, heatmap)
#   src/matrices/m03_build_matrices.py manifest.tsv     (completeness report,
#                                                         then every matrix)
#
# MANUAL-ONLY: run by hand after the step-1 jobs have finished (don't run it
# while a job is still writing maps); no SLURM/qbatch involvement.
# Matrices are parquet files (src/lib/nm_matrix.py describes the layout).
#
# Usage: nm_2_matrices.sh [results_root] [--output-dir DIR]
#          [--manifest PATH] [--cores N] [--force]
#
#   results_root       passed to m01_build_manifest.sh; defaults to
#                      NM_RESULTS_DIR. With --manifest, used only for the
#                      default --output-dir.
#   --output-dir DIR   default <results_root>/.matrices, next to the subject
#                      directories. Everything this script writes goes under
#                      DIR: manifest.tsv, manifest_completeness.tsv, qc/,
#                      matrices/, logs/.
#   --manifest PATH    use an existing manifest instead of generating one,
#                      e.g. a hand-written one for processed output that
#                      doesn't live under results/<id>/<timepoint>/.
#   --cores N          matrices built at the same time (default 1; there
#                      are 2 + the number of markers).
#   --force            rebuild matrices that already exist (otherwise
#                      skipped, so a re-run after an interruption only
#                      builds what is missing).
#
# Run with no arguments to print this usage and exit.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Builds subject x voxel matrices from every processed subject.

Usage: nm_2_matrices.sh [RESULTS_ROOT] [--output-dir DIR] [--manifest F]
                             [--cores N] [--force]

Inputs:
  RESULTS_ROOT       step-1 output tree <id>/<tp>/ (default: NM_RESULTS_DIR)
  --manifest F       use this manifest instead of scanning RESULTS_ROOT

Outputs:
  --output-dir DIR   manifest.tsv, manifest_completeness.tsv, qc/ (cohort QC
                     tables and heatmap), matrices/ (.parquet)
                     (default: RESULTS_ROOT/.matrices)

Options:
  --cores N          matrices built at the same time (default 1)
  --force            rebuild matrices that already exist

Full reference: docs/reference/cli/nm_2_matrices.md
EOF
}

if (($# == 0)); then
  print_help
  exit 1
fi

_results_root="" _manifest="" _force="off" _output_dir="" _cores=1

while (($#)); do
  case "$1" in
    --output-dir) _output_dir=$2; shift 2 ;;
    --manifest) _manifest=$2; shift 2 ;;
    --cores) _cores=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    --*) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
    *)
      if [[ -n "${_results_root}" ]]; then
        echo "FATAL ERROR: unexpected extra argument '$1'" >&2
        print_help
        exit 1
      fi
      _results_root=$1
      shift ;;
  esac
done

results_root="${_results_root:-${NM_RESULTS_DIR}}"
# Default: a hidden .matrices/ beside the subject directories. Hidden so
# m01's <id>/<tp>/ scan (a plain */ glob) never treats it as a subject.
_output_dir="${_output_dir:-${results_root%/}/.matrices}"

nm_setup_env
nm_preflight --stages m01,m02,m03 --quiet || exit 1
nm_activate_venv dwi

output_dir="${_output_dir}"
mkdir -p "${output_dir}"

# Tool output goes to one log per step here; the terminal only gets the
# step lines below (see nm_run_logged, lib_common.sh).
logdir="${output_dir}/${NM_SUBDIR_LOGS}"
echo "Logs: $(nm_rel "${logdir}")"

if [[ -n "${_manifest}" ]]; then
  manifest="${_manifest}"
  if [[ ! -f "${manifest}" ]]; then
    echo "nm_2_matrices.sh: no such manifest '$(nm_rel "${manifest}")'" >&2
    exit 1
  fi
  echo "Step 2. Using existing manifest: $(nm_rel "${manifest}")"
else
  manifest="${output_dir}/manifest.tsv"
  echo "Step 2. Build manifest ($(nm_rel "${results_root}") -> $(nm_rel "${manifest}"))"
  nm_run_logged "${logdir}/m01_build_manifest.log" --stdout "${manifest}" \
    "${NM_SRC_DIR}/matrices/m01_build_manifest.sh" "${results_root}"
fi

# Before the build, so the QC report exists even if the build fails. The
# matrices keep every session; flagged ones are excluded later, at analysis
# time (docs/howto/qc-review.md).
echo "Collect QC checks -> $(nm_rel "${output_dir}")/qc/"
nm_run_logged "${logdir}/m02_collect_qc.log" \
  "${NM_PYTHON}" "${NM_SRC_DIR}/matrices/m02_collect_qc.py" "${manifest}" \
  --output-dir "${output_dir}"
qc_line=$(grep -E ' sessions, .* checks: ' "${logdir}/m02_collect_qc.log" | tail -1 | sed 's/ -> .*//')
echo "  ${qc_line}"

build_args=(--cores "${_cores}")
[[ "${_force}" == "on" ]] && build_args+=(--force)

echo "Build matrices (probCSF probWM $(IFS=" "; echo "${NM_MARKER_NAMES[*]} ${NM_DBM_MARKERS[*]}"))"
nm_run_logged "${logdir}/m03_build_matrices.log" \
  "${NM_PYTHON}" "${NM_SRC_DIR}/matrices/m03_build_matrices.py" "${manifest}" \
  --output-dir "${output_dir}" \
  --voxel-index "${NM_MASK_2MM_VOXEL_INDEX}" \
  --maps-subdir "${NM_SUBDIR_UKB}" \
  --markers "${NM_MARKER_NAMES[@]}" "${NM_DBM_MARKERS[@]}" \
  "${build_args[@]}"

echo "Done: $(nm_rel "${output_dir}")/{manifest_completeness.tsv,qc/,matrices/}"
