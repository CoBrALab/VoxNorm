#!/usr/bin/env bash
# nm_4_normative.sh — extend the pretrained UKB normative models
# (NM_NM_PRIORS_DIR) with this cohort's own healthy controls, predict z-scores for
# every subject, and write those z-scores back out as per-subject volumes.
#
# The last step of the pipeline. Optional, run by hand AFTER
# nm_2_matrices.sh has finished (and, if you want harmonized
# input, after nm_3_combat.sh) -- same "manual-only" shape as both of
# those, not job-arrayed or chained here.
#
# See src/normative/n01_transfer_models.py's header for what happens at each
# voxel, and docs/explanation/normative-transfer-method.md for the method.
#
# You need a demographics/covariate TSV for your cohort that this pipeline
# does not and cannot generate on its own. Its column contract depends on
# --combat -- see docs/reference/file_formats.md ("Demographics table").
#
# Usage: nm_4_normative.sh --demographics PATH --mode MODE [--marker NAME ...] [options]
#
#   --demographics PATH    required. Covariate table (see above).
#   --mode MODE             required. extend | fit | apply.
#                           fit builds new models on the controls alone,
#                           with no priors; apply scores against the store
#                           --models names, with no fitting.
#   --marker NAME           repeatable; default: all 7 markers (FA MD ICVF
#                           ISOVF OD jacobians_abs jacobians_rel).
#   --combat                model the ComBat-harmonized matrices
#                           (<combat-dir>/matrices/<marker>_combat.parquet)
#                           instead of the raw denoised ones, taking Scanner
#                           from the 'batch' column with Sequence=UKB.
#   --combat-dir DIR        step 3's output folder; implies --combat.
#                           Default: beside --matrices, .combat/ for a build
#                           named .matrices, else <build>_combat/.
#   --matrices DIR          step 2's output folder; default NM_MATRICES_DIR
#                           (marker and probCSF/probWM matrices in matrices/)
#   --models DIR            extend: default NM_NM_PRIORS_DIR; apply: required;
#                           fit: not read
#   --results DIR           default NM_NM_RESULTS_DIR
#   --manifest PATH         default <--matrices>/manifest.tsv (native space)
#   --n-synthesized N       integer or 'full'; default max(n_HC, 100)
#   --cv [K]                also run a K-fold out-of-sample pass; K defaults
#                           to NM_NM_N_FOLDS (5). Fits K+1 models per voxel.
#   --chunk N               repeatable: only these blocks of 10,000 voxels;
#                           default every voxel
#   --hc-one-per-subject youngest|oldest
#                           which adaptation scan per id fits the
#                           extension; default youngest
#   --min-hc N              default NM_NM_MIN_HC
#   --min-level-hc N        default NM_NM_MIN_LEVEL_HC; without --combat, a
#                           scanner or sequence level with fewer controls is
#                           left out with all its scans
#   --n-jobs N              n01's voxel workers, default (nproc - 2); also
#                           n02's parallel native-space warps, default
#                           nm_nthreads
#   --space ukb|native|both default both
#   --no-volumes            stop after the matrices; skip stage n02 entirely
#   --force                 rebuild markers that already have output
#
# One call runs one marker at a time, every voxel in one pool of --n-jobs
# workers. For cluster-scale parallelism, run this script
# once per marker (--marker M) and hand a joblist of those commands to qbatch;
# each marker logs to its own n01_transfer_models_<marker>.log and
# n02_zscore_volumes_<marker>.log, so parallel calls on one --results do not
# collide. This script itself never submits jobs, same as nm_2_matrices.sh
# and nm_3_combat.sh.
#
# Output, under NM_NM_RESULTS_DIR:
#   z_mat/{zscore,csf_outside_range,wm_outside_range}_<marker>.parquet  whole-brain, one
#       row per subject, one column per masked voxel (+ zscoreCV_ and zscoreOOF_ under --cv)
#   z_mat/ids_<marker>.txt                  (id, timepoint), matching row order
#   z_mat/scans_<marker>.tsv                one row per scan: control flag (hc),
#       scanner/sequence level, age clamping
#   models_metrics/metrics_<marker>.tsv     per-voxel fit metrics
#   qc/normative/stats_<marker>.tsv        run-level QC, one row per statistic
#   qc/normative/{metrics,calibration,coverage}_<marker>.png, flags_<marker>.tsv
#       QC figures (stage n03, src/normative/n03_qc_figures.py)
#   --mode apply fits nothing and writes only z_mat/ and the volumes: no
#   models_metrics/ or qc/normative/.
#
# Per-subject volumes go into each subject's OWN directory, not under
# NM_NM_RESULTS_DIR: <manifest_dir>/maps_deviations/
# nm_zscore_<marker>_{UKB,native}.nii.gz (src/lib/lib_paths.sh's
# NM_SUBDIR_DEV) -- see src/normative/n02_zscore_volumes.sh.

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${NM_ROOT_DIR}/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'HELPEOF'
Scores the cohort against the UK Biobank normative models (z-scores).

Usage: nm_4_normative.sh --demographics F --mode MODE [--marker NAME ...] [options]

Mode (required), where the models come from:
  --mode extend           extend the UKB priors with this cohort's controls,
                          save the models, score every scan
  --mode fit              fit new models on this cohort's controls (no priors),
                          save the models, score every scan
  --mode apply            score every scan against the models in --models (the
                          UKB priors, or an extend or fit run's)

Inputs:
  --demographics F   id, timepoint, age, sex, hc_adaptation, qc, plus batch (--combat)
                     or scanner and sequence (without)
  --matrices DIR     step 2's output folder, e.g. <results>/.matrices; reads
                     matrices/<marker>.parquet and probCSF/probWM.parquet
                     (default: NM_MATRICES_DIR)
  --combat-dir DIR   step 3's output folder, implies --combat; reads
                     matrices/<marker>_combat.parquet (default: .combat/ or
                     <build>_combat/, beside --matrices)
  --manifest F       default: <--matrices>/manifest.tsv
  --models DIR       the model store: extend starts from it (default:
                     NM_NM_PRIORS_DIR); apply scores against it (required);
                     fit does not read it
  --marker NAME      repeatable (default: all seven markers)

Outputs:
  --results DIR      z_mat/, models_metrics/, qc/normative/ (default: NM_NM_RESULTS_DIR)
                     qc/normative/ holds the QC figures: metrics_, clamping_,
                     calibration_ and coverage_<marker>.png, flags_<marker>.tsv
                     --mode apply writes z_mat/ only: it fits nothing
  --models-out DIR   fitted models, --mode extend and fit (default: <results>/extended_models)
  per subject        <subject dir>/maps_deviations/nm_zscore_<marker>_{UKB,native}.nii.gz

Options: --combat --combat-dir DIR --space ukb|native|both
         --no-volumes --n-synthesized N --cv [K] --chunk N
         --min-hc N --min-level-hc N --hc-one-per-subject youngest|oldest --n-jobs N --force

Full reference: docs/reference/cli/nm_4_normative.md
HELPEOF
}

_demographics="" _matrices="${NM_MATRICES_DIR}"
# Empty sentinel: the right --models default depends on --mode, which may be
# parsed after it. Resolved once the loop is done.
_models=""
_mode="" _models_out="${NM_NM_EXTENDED_DIR:-}"
_results="${NM_NM_RESULTS_DIR}" _manifest=""
_min_hc="${NM_NM_MIN_HC}" _min_level_hc="${NM_NM_MIN_LEVEL_HC}" _n_synth="" _n_jobs="" _space="both"
_combat="off" _combat_dir="" _cv="" _volumes="on" _force="off" _hc_one_per_subject=""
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
    --manifest) _manifest=$2; shift 2 ;;
    --n-synthesized) _n_synth=$2; shift 2 ;;
    --cv) if [[ "${2:-}" =~ ^[0-9]+$ ]]; then _cv=$2; shift 2; else _cv="${NM_NM_N_FOLDS}"; shift; fi ;;
    --cv=*) _cv=${1#--cv=}; shift ;;
    --chunk) _chunks+=("$2"); shift 2 ;;
    --min-hc) _min_hc=$2; shift 2 ;;
    --min-level-hc) _min_level_hc=$2; shift 2 ;;
    --hc-one-per-subject) _hc_one_per_subject=$2; shift 2 ;;
    --n-jobs) _n_jobs=$2; shift 2 ;;
    --space) _space=$2; shift 2 ;;
    --no-volumes) _volumes="off"; shift ;;
    --force) _force="on"; shift ;;
    -h|--help) print_help; exit 0 ;;
    --*) echo "FATAL ERROR: unrecognized argument '$1'" >&2; print_help; exit 1 ;;
    *) echo "FATAL ERROR: unexpected extra argument '$1'" >&2; print_help; exit 1 ;;
  esac
done

# Empty: reported with the other missing arguments below.
case "${_mode}" in
  ""|extend|fit|apply) ;;
  *) echo "FATAL ERROR: --mode must be extend, fit or apply; got '${_mode}'" >&2
     print_help
     exit 1 ;;
esac

# Unset NM_NM_EXTENDED_DIR means "keep the models with the results they
# came from", so it tracks --results rather than the configured results dir.
if [[ -z "${_models_out}" ]]; then
  _models_out="${_results}/extended_models"
fi

if [[ -z "${_models}" && "${_mode}" == "extend" ]]; then
  _models="${NM_NM_PRIORS_DIR}"
fi

missing_args=()
[[ -z "${_demographics}" ]] && missing_args+=("--demographics")
[[ -z "${_mode}" ]] && missing_args+=("--mode")
[[ "${_mode}" == "apply" && -z "${_models}" ]] && missing_args+=("--models (under --mode apply)")
if ((${#missing_args[@]} > 0)); then
  echo "Error: missing required arguments: ${missing_args[*]}" >&2
  print_help
  exit 1
fi

nm_setup_env
nm_preflight --stages n01 --quiet || exit 1
nm_require_matrix_build "${_matrices}" || exit 1
_manifest="${_manifest:-${_matrices}/manifest.tsv}"

# NM_NM_PRIORS_DIR is deliberately "optional" in the dependency manifest
# (not "required"), the same reason NM_COMBAT_PRIORS_DIR and
# NM_SYNB0_SIF are: it is an external asset, not vendored, so a
# container's build-time `preflight --all` must still pass before it can be
# bind-mounted. Check it explicitly here instead.
if [[ "${_mode}" != "fit" && ! -d "${_models}" ]]; then
  if [[ "${_mode}" == "apply" ]]; then
    echo "Error: model store not found: $(nm_rel "${_models}")" >&2
    echo "  --models is the priors store (a .zarr folder) or a folder with" >&2
    echo "  Models_n<MARKER>.zarr in it, as an extend or fit run writes (its" >&2
    echo "  --models-out, default <results>/extended_models)." >&2
  else
    echo "Error: pretrained normative model store not found: $(nm_rel "${_models}")" >&2
    echo "  The priors are not vendored: one nmzarr store (a .zarr folder) for every" >&2
    echo "  marker. Copy or bind-mount yours, or point --models / NM_NM_PRIORS_DIR" >&2
    echo "  at it; python -m nmzarr convert makes one from the training run's" >&2
    echo "  Models_n<MARKER>_c<CHUNK>.zip archives. See docs/installation.md, 'External assets'." >&2
  fi
  exit 1
fi

n1_args=(--demographics "${_demographics}" --matrices "${_matrices}"
  --models "${_models}" --results "${_results}"
  --mode "${_mode}" --min-hc "${_min_hc}" --min-level-hc "${_min_level_hc}")
[[ "${_mode}" == "extend" || "${_mode}" == "fit" ]] && n1_args+=(--models-out "${_models_out}")
[[ -z "${_combat_dir}" ]] && _combat_dir=$(nm_combat_default_dir "${_matrices}")
[[ "${_combat}" == "on" ]] && n1_args+=(--combat-dir "${_combat_dir}")
[[ -n "${_cv}" ]] && n1_args+=(--cv "${_cv}")
[[ "${_force}" == "on" ]] && n1_args+=(--force)
[[ -n "${_hc_one_per_subject}" ]] && n1_args+=(--hc-one-per-subject "${_hc_one_per_subject}")
[[ -n "${_n_synth}" ]] && n1_args+=(--n-synthesized "${_n_synth}")
[[ -n "${_n_jobs}" ]] && n1_args+=(--n-jobs "${_n_jobs}")
for c in "${_chunks[@]}"; do n1_args+=(--chunk "${c}"); done

n3_args=(--results "${_results}" --matrices "${_matrices}")
[[ -n "${_n_jobs}" ]] && n3_args+=(--n-jobs "${_n_jobs}")

n2_args=(--results "${_results}" --manifest "${_manifest}" --space "${_space}")
[[ "${_force}" == "on" ]] && n2_args+=(--force)
[[ -n "${_n_jobs}" ]] && n2_args+=(--n-jobs "${_n_jobs}")

if ((${#_markers[@]} == 0)); then
  markers_run=("${NM_MARKER_NAMES[@]}" "${NM_DBM_MARKERS[@]}")
else
  markers_run=("${_markers[@]}")
fi

if [[ "${_combat}" == "on" ]]; then
  input_dir="${_combat_dir}/matrices" input_kind="_combat"
else
  input_dir="${_matrices}/matrices" input_kind=""
fi
# Tool output goes to the logs only (see nm_run_logged, lib_common.sh). One
# log per marker, so parallel one-marker calls on the same --results (one job
# per marker) never write to the same file.
logdir="${_results}/${NM_SUBDIR_LOGS}"
# --mode apply fits nothing: no QC figures (n03), and its steps are 4a, 4b.
if [[ "${_mode}" == "apply" ]]; then step_vol="4b"; else step_vol="4c"; fi
for m in "${markers_run[@]}"; do
  n1_log="${logdir}/n01_transfer_models_${m}.log"
  if [[ "${_mode}" == "apply" ]]; then
    echo "Step 4a. Scoring against $(nm_rel "${_models}"), ${m} ($(nm_rel "${input_dir}/${m}${input_kind}.parquet") -> $(nm_rel "${_results}"))"
  else
    echo "Step 4a. Normative model transfer, ${m} ($(nm_rel "${input_dir}/${m}${input_kind}.parquet") -> $(nm_rel "${_results}"))"
  fi
  echo "  log: $(nm_rel "${n1_log}")"
  nm_run_logged "${n1_log}" \
    "${NM_SRC_DIR}/normative/n01_transfer_models.sh" "${n1_args[@]}" --marker "${m}"
  nm_require_outputs "n01" "${_results}/z_mat/zscore_${m}.parquet" "${_results}/z_mat/ids_${m}.txt"

  if [[ "${_mode}" == "apply" ]]; then
    # n01's warnings (e.g. scans relabelled without --combat) and its
    # summary block: what was scored, relabelled and age-clamped.
    awk -v m="[${m}]" 'index($0, "WARNING: " m) == 1 {print "  " $0; next}
                       index($0, m " Summary") == 1 {on = 1; next}
                       on && /^  / {print; next} {on = 0}' "${n1_log}"
  else
    echo "Step 4b. QC figures, ${m} ($(nm_rel "${_results}/qc/normative"))"
    echo "  log: $(nm_rel "${logdir}/n03_qc_figures_${m}.log")"
    # A figure that cannot be drawn does not stop the z-score volumes. The usual
    # cause is results from an n01 older than z_mat/scans_<marker>.tsv.
    if ! nm_run_logged "${logdir}/n03_qc_figures_${m}.log" \
      "${NM_SRC_DIR}/normative/n03_qc_figures.sh" "${n3_args[@]}" --marker "${m}"; then
      echo "  Warning: no QC figures for ${m}; see the log above. Results from an older" >&2
      echo "  n01 lack z_mat/scans_${m}.tsv: rerun with --force to rebuild them." >&2
    fi
  fi

  if [[ "${_volumes}" == "on" ]]; then
    echo "Step ${step_vol}. Z-score volumes, ${m} ($(nm_rel "${_results}/z_mat") -> each subject's own maps_deviations/)"
    echo "  log: $(nm_rel "${logdir}/n02_zscore_volumes_${m}.log")"
    nm_run_logged "${logdir}/n02_zscore_volumes_${m}.log" \
      "${NM_SRC_DIR}/normative/n02_zscore_volumes.sh" "${n2_args[@]}" --marker "${m}"
  fi
done
[[ "${_volumes}" == "on" ]] || echo "Skipped step ${step_vol} (--no-volumes): z-score matrices only."

if [[ "${_mode}" == "apply" ]]; then
  echo "Done: z-score matrices under $(nm_rel "${_results}/z_mat") (zscore_<marker>.parquet;"
  echo "scans_<marker>.tsv lists each scan's age clamping)."
else
  echo "Done: z-score matrices under $(nm_rel "${_results}/z_mat"), per-voxel metrics under"
  echo "$(nm_rel "${_results}/models_metrics"), QC table and figures under $(nm_rel "${_results}/qc/normative")"
  echo "(stats_, flags_<marker>.tsv; metrics_, clamping_, calibration_, coverage_<marker>.png)."
  echo "Fitted models under $(nm_rel "${_models_out}") -- rerun with --mode apply"
  echo "--models $(nm_rel "${_models_out}") to score another cohort, or this one again."
fi
if [[ "${_volumes}" == "on" ]]; then
  echo "Per-subject volumes under each subject's own maps_deviations/ (per $(nm_rel "${_manifest}"))."
fi
