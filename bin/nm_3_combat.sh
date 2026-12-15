#!/usr/bin/env bash
# nm_3_combat.sh — harmonize VoxNorm's own microstructure matrices
# (step 2's matrices/) onto the UKB scale with the ComBat-EB prior
# (combat_priors/), producing new, harmonized matrices. --mode fit estimates
# the batch effects on the cohort's controls and saves them as models;
# --mode apply harmonizes other scans (from the same batches) with saved
# models later, with no controls needed. Optional step, run by hand AFTER
# nm_2_matrices.sh has finished -- same "manual-only" shape as
# that script (see its own header), not job-arrayed or chained here.
#
# Applies empirical-Bayes ComBat with a prior ("CB-Predict", Johnson et al.
# 2007 / Xin et al. 2026), vectorized across voxels -- see docs/explanation/combat-method.md and
# src/combat/c01_apply_combat.py's own header for the method and src/combat/c01_apply_combat_selftest.py for
# the equivalence check against a direct per-voxel port of the reference.
#
# You need a demographics/covariate TSV for your cohort that this pipeline
# does not and cannot generate on its own (age, sex, scanner/sequence batch,
# healthy-control flag) -- see docs/reference/file_formats.md ("Demographics
# table") for the column contract.
#
# Usage: nm_3_combat.sh --demographics PATH [--mode fit|apply] [--marker NAME ...] [options]
#
#   --demographics PATH    required. Covariate/batch table (see above).
#   --mode fit|apply        default fit (see above)
#   --marker NAME           repeatable; default: all 7 markers (FA MD ICVF
#                           ISOVF OD jacobians_abs jacobians_rel) under fit,
#                           every marker in --models under apply.
#   --matrices DIR          step 2's output folder; default NM_MATRICES_DIR
#   --models DIR            apply only, required: the models a fit saved
#                           (<output-dir>/models of that fit)
#   --output-dir DIR        default: beside --matrices, .combat/ for a build
#                           named .matrices, else <build>_combat/
#   --priors DIR             fit only; default NM_COMBAT_PRIORS_DIR
#   --min-per-batch-hc N     fit only; default NM_COMBAT_MIN_PER_BATCH_HC
#   --eb-iter N               fit only; default NM_COMBAT_EB_ITER
#   --eb-tol X                 fit only; default NM_COMBAT_EB_TOL
#   --hc-one-per-subject oldest|youngest
#                              fit only; keep one adaptation scan per subject
#   --jobs N                   markers run at the same time (default 1;
#                              about 8 GB of memory each)
#   --force                    rebuild markers that already have output
#
# This script never submits jobs, same as nm_2_matrices.sh. Run it inside
# one allocation and use --jobs to run markers in parallel.
#
# Output, under --output-dir (default .combat/, beside --matrices; see
# nm_combat_default_dir in lib_common.sh):
# models/<marker>.npz under fit, one model per marker;
# matrices/<marker>_combat.parquet and matching ids_<marker>_combat.txt;
# qc/ under fit (stats.tsv, stats_by_batch.tsv and four QC PNGs, one row per
# marker; the images are best-effort, a plotting failure warns and never
# fails the run); demographics_combat.tsv (your table with 'batch' collapsed
# to one level); logs/, one log per marker
# (c01_apply_combat_<marker>.log). See docs/reference/cli/nm_3_combat.md.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'HELPEOF'
Harmonizes the microstructure matrices onto the UK Biobank scale (ComBat).

Usage: nm_3_combat.sh --demographics F [--mode fit|apply] [--marker NAME ...] [options]

Mode (default fit):
  --mode fit         estimate the batch effects on this cohort's controls,
                     save the models, harmonize every scan
  --mode apply       harmonize every scan with models a fit saved; needs no
                     controls, but every batch must be one the models know

Inputs:
  --demographics F   id, timepoint, age, sex, batch, and under fit hc_adaptation, qc
  --matrices DIR     step 2's output folder, e.g. <results>/.matrices
                     (default: NM_MATRICES_DIR)
  --models DIR       apply: the models a fit saved (<output-dir>/models of that fit)
  --priors DIR       fit: ComBat priors (default: NM_COMBAT_PRIORS_DIR)
  --marker NAME      repeatable (default: all seven markers under fit,
                     every marker in --models under apply)

Outputs:
  --output-dir DIR   default: beside --matrices, .combat/ for a build named
                     .matrices, else <build>_combat/
                     models/<marker>.npz (fit), matrices/<marker>_combat.parquet,
                     matrices/ids_<marker>_combat.txt, qc/ (fit), logs/,
                     demographics_combat.tsv

Options: --force --jobs N   markers run at the same time (default 1; about 8 GB each)
  fit only: --min-per-batch-hc N --eb-iter N --eb-tol X
            --hc-one-per-subject oldest|youngest

Full reference: docs/reference/cli/nm_3_combat.md
HELPEOF
}

# Only the options given are passed on, so c01_apply_combat.sh can refuse
# fit-only ones under --mode apply; it fills in the defaults.
_demographics="" _matrices="${NM_MATRICES_DIR}" _mode="fit" _models="" _output=""
_markers=()
c1_args=()

while (($#)); do
  case "$1" in
    --demographics) _demographics=$2; shift 2 ;;
    --marker) _markers+=("$2"); c1_args+=("$1" "$2"); shift 2 ;;
    --matrices) _matrices=$2; shift 2 ;;
    --mode) _mode=$2; c1_args+=("$1" "$2"); shift 2 ;;
    --models) _models=$2; c1_args+=("$1" "$2"); shift 2 ;;
    --output-dir) _output=$2; shift 2 ;;
    --models-out)
      echo "Error: --models-out was removed; a fit writes its models to <output-dir>/models." >&2
      echo "  Use --output-dir DIR to choose where all ComBat output goes." >&2
      exit 1 ;;
    --priors|--min-per-batch-hc|--eb-iter|--eb-tol|--hc-one-per-subject|--jobs)
      c1_args+=("$1" "$2"); shift 2 ;;
    --force) c1_args+=("$1"); shift ;;
    -h|--help) print_help; exit 0 ;;
    --*) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
    *) echo "FATAL ERROR: unexpected extra argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

missing_args=()
[[ -z "${_demographics}" ]] && missing_args+=("--demographics")
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: ${missing_args[*]}" >&2
  print_help
  exit 1
fi

nm_setup_env
nm_preflight --stages c01 --quiet || exit 1
nm_require_matrix_build "${_matrices}" || exit 1
[[ -z "${_output}" ]] && _output=$(nm_combat_default_dir "${_matrices}")
nm_combat_check_dirs "${_output}" "${_matrices}" || exit 1

# The ComBat priors (fit) and the models (apply) are external assets, not
# vendored; c01_apply_combat.sh checks the one its mode reads, and that the
# mode's options fit together.
c1_args=(--demographics "${_demographics}" --matrices "${_matrices}"
  --output-dir "${_output}" "${c1_args[@]}")

# Tool output goes to the log only (see nm_run_logged, lib_common.sh).
log="${_output}/${NM_SUBDIR_LOGS}/c01_apply_combat.log"
echo "Step 3. ComBat harmonization, --mode ${_mode} ($(nm_rel "${_matrices}") -> $(nm_rel "${_output}"))"
echo "  log: $(nm_rel "${log}")"
nm_run_logged "${log}" "${NM_SRC_DIR}/combat/c01_apply_combat.sh" "${c1_args[@]}"

markers_run=("${_markers[@]}")
if ((${#markers_run[@]} == 0)); then
  for m in "${NM_MARKER_NAMES[@]}" "${NM_DBM_MARKERS[@]}"; do
    [[ "${_mode}" == "fit" || -f "${_models}/${m}.npz" ]] && markers_run+=("${m}")
  done
fi
_models_out="${_output}/models"

expected_outputs=()
for m in "${markers_run[@]}"; do
  expected_outputs+=("${_output}/matrices/${m}_combat.parquet" "${_output}/matrices/ids_${m}_combat.txt")
  [[ "${_mode}" == "fit" ]] && expected_outputs+=("${_models_out}/${m}.npz")
done
nm_require_outputs "c01" "${expected_outputs[@]}"

if [[ "${_mode}" == "apply" ]]; then
  # Each marker's summary: scans and voxels harmonized, what was left out.
  for m in "${markers_run[@]}"; do
    awk -v m="[${m}]" 'index($0, m " Summary") == 1 {print "  " m; on = 1; next}
                       on && /^  / {print "  " $0; next} {on = 0}' \
      "${_output}/${NM_SUBDIR_LOGS}/c01_apply_combat_${m}.log"
  done
  echo "Done: $(nm_rel "${_output}")/matrices/*_combat.parquet, demographics_combat.tsv"
else
  echo "Done: $(nm_rel "${_output}")/matrices/*_combat.parquet, qc/, demographics_combat.tsv"
fi
if [[ "${_mode}" == "fit" ]]; then
  echo "Models: $(nm_rel "${_models_out}")/<marker>.npz (apply them later with --mode apply --models $(nm_rel "${_models_out}"))"
fi
