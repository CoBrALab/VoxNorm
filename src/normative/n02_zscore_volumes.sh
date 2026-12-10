#!/usr/bin/env bash
# n02_zscore_volumes.sh — turn n01's whole-brain z-score matrices into
# per-subject NIfTI volumes, in UKB 2mm space and in the subject's own T1
# native space at 2mm isotropic.
#
# Called by bin/nm_4_normative.sh after src/normative/n01_transfer_models.sh,
# or run directly. Two passes per marker:
#
#   1. src/normative/n02_zscore_volumes.py scatters each matrix row back into the
#      voxels of the voxel-index table (NM_MASK_2MM_VOXEL_INDEX), writing
#      UKB-space .nii.gz on the Mask_2mm_dil2 grid. Always written: it is also
#      the input of pass 2.
#   2. this script inverse-warps it into the subject's T1 native space (see
#      "NATIVE SPACE" below).
#
# Which z: zscoreOOF_<marker>.parquet when it exists (n01 --cv), else
# zscore_<marker>.parquet. Under --cv the controls the extension was fitted
# on get their out-of-fold z, so their volumes are not in-sample; n01 removes
# a zscoreOOF matrix left by an earlier --cv run when it runs without --cv.
#
# Only the z-score is turned into volumes, per user decision. yhat, sd and the
# csf/wm_outside_range columns stay in the whole-brain matrices — they are diagnostics for
# the z-score, not maps anyone opens on their own.
#
# ---------------------------------------------------------------------------
# NATIVE SPACE
# ---------------------------------------------------------------------------
#
# "Native" here is the subject's own T1 grid resampled to 2mm isotropic, NOT
# the DWI grid. The z-scores were modelled at 2mm in UKB space, so resampling
# them onto a 1mm T1 grid would invent resolution; and putting FA/MD/etc. on
# their DWI grid while jacobians went to T1 would leave the markers in
# different spaces. One grid per subject, matched to the data's real
# resolution, keeps every marker comparable.
#
# The transform is a03's forward pair, reversed and inverted:
# "-t [T1_NLregUKBB_0GenericAffine.mat,1] -t T1_NLregUKBB_1InverseWarp.nii.gz".
# Both a03 branches write those two files. Through an intermediate template,
# a03_compose_inverse.sh composes the inverse into one field (and the affine
# is the identity); sessions a03 finished before that script existed need it
# run once.
#
# A subject without the inverse is warned about and skipped for native space only;
# its UKB-space volume is still written.
#
# Usage: n02_zscore_volumes.sh [--marker NAME ...] [options]
#
#   --marker NAME      repeatable; default: every marker with a z-score
#                      matrix in --results
#   --results DIR      default NM_NM_RESULTS_DIR
#   --manifest PATH    default <NM_RESULTS_DIR>/.matrices/manifest.tsv; supplies each
#                      (id, timepoint)'s subject (TP-root) dir -- required
#                      for EVERY --space now, not just native: that dir is
#                      where the per-subject maps_deviations/ output goes
#   --space ukb|native|both   default both
#   --force            rewrite volumes that already exist
#   --n-jobs N         UKB-space volumes written, and scans warped to native
#                      space (one ANTs thread each), at the same time;
#                      default nm_nthreads (NM_NTHREADS, else
#                      SLURM_CPUS_PER_TASK, else nproc)
#
# Output: <subject_dir>/maps_deviations/nm_zscore_<marker>_UKB.nii.gz
#         <subject_dir>/maps_deviations/nm_zscore_<marker>_native.nii.gz
# (<subject_dir> is the manifest's own `dir` column, i.e. the TP root --
# src/lib/lib_paths.sh's NM_SUBDIR_DEV names the subdirectory.)

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

print_help() {
  cat <<'EOF'
Turns the z-score matrices into per-subject volumes. Called by
bin/nm_4_normative.sh.

Usage: n02_zscore_volumes.sh [--marker NAME ...] [options]

Inputs:
  --results DIR      n01's output, z_mat/ (default: NM_NM_RESULTS_DIR)
  --manifest F       subject directories (default: <NM_RESULTS_DIR>/.matrices/manifest.tsv)
  --marker NAME      repeatable (default: every marker with a z-score matrix)

Outputs:
  <subject dir>/maps_deviations/nm_zscore_<marker>_{UKB,native}.nii.gz

Options: --space ukb|native|both --force --n-jobs N
EOF
}

for _arg in "$@"; do
  if [[ "${_arg}" == "-h" || "${_arg}" == "--help" ]]; then
    print_help
    exit 0
  fi
done

nm_setup_env
nm_preflight --stages n02 --quiet || exit 1
nm_activate_venv nm

if (($# == 0)); then
  sed -n '2,60p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
  exit 1
fi

_results="${NM_NM_RESULTS_DIR}" _manifest="${NM_RESULTS_DIR}/.matrices/manifest.tsv"
_space="both" _force="off" _n_jobs=""
_markers=()

while (($#)); do
  case "$1" in
    --marker) _markers+=("$2"); shift 2 ;;
    --results) _results=$2; shift 2 ;;
    --manifest) _manifest=$2; shift 2 ;;
    --output) echo "Error: --output was removed -- volumes now go to each subject's own maps_deviations/ (per the manifest), not one shared tree." >&2; exit 1 ;;
    --space) _space=$2; shift 2 ;;
    --force) _force="on"; shift ;;
    --n-jobs) _n_jobs=$2; shift 2 ;;
    -h|--help) print_help; exit 0 ;;
    *) echo "FATAL ERROR: unrecognized argument '$1'" >&2; exit 1 ;;
  esac
done

case "${_space}" in
  ukb|native|both) ;;
  *) echo "Error: --space must be ukb, native or both (got '${_space}')" >&2; exit 1 ;;
esac

_n_jobs="${_n_jobs:-$(nm_nthreads)}"
if [[ ! "${_n_jobs}" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: --n-jobs must be a positive integer (got '${_n_jobs}')" >&2
  exit 1
fi

z_dir="${_results}/z_mat"

if [[ ! -d "${z_dir}" ]]; then
  echo "Error: no z-score matrices found at $(nm_rel "${z_dir}")" >&2
  echo "  Run src/normative/n01_transfer_models.sh (or bin/nm_4_normative.sh) first." >&2
  exit 1
fi

if ((${#_markers[@]} == 0)); then
  while IFS= read -r f; do
    base=$(basename "${f}")
    base=${base#zscore_}
    _markers+=("${base%.parquet}")
  done < <(find "${z_dir}" -maxdepth 1 -name 'zscore_*.parquet' | sort)
fi
if ((${#_markers[@]} == 0)); then
  echo "Error: no zscore_*.parquet in $(nm_rel "${z_dir}")" >&2
  exit 1
fi

need_native="off"
[[ "${_space}" == "native" || "${_space}" == "both" ]] && need_native="on"

# The manifest is required for EVERY --space now (not just native): each
# row's dir is where this subject's maps_deviations/ output goes, not just
# where native-space needs its registration transforms.
if [[ ! -f "${_manifest}" ]]; then
  echo "Error: manifest not found: $(nm_rel "${_manifest}")" >&2
  echo "  Needed to locate each subject's own directory, where" >&2
  echo "  maps_deviations/ output goes. Generate it with" >&2
  echo "  src/matrices/m01_build_manifest.sh." >&2
  exit 1
fi
declare -A subject_dir_of=()
while IFS=$'\t' read -r m_id m_tp m_dir; do
  [[ -z "${m_id:-}" ]] && continue
  subject_dir_of["${m_id}/${m_tp}"]="${m_dir}"
done < "${_manifest}"

# The UKB -> subject-T1 transform for one subject dir, one antsApplyTransforms
# argument per line; empty output = the inverse is missing. a03 writes the
# same two files on both of its branches (via an intermediate template,
# a03_compose_inverse.sh composes the inverse into one field). ANTs applies
# -t right to left: the inverse warp, then the inverted affine.
native_transform_args() {
  local reg="${1}/${NM_SUBDIR_REG}"
  [[ -f "${reg}/T1_NLregUKBB_1InverseWarp.nii.gz" && -f "${reg}/T1_NLregUKBB_0GenericAffine.mat" ]] || return 0
  printf '%s\n' "-t" "[${reg}/T1_NLregUKBB_0GenericAffine.mat,1]" \
                "-t" "${reg}/T1_NLregUKBB_1InverseWarp.nii.gz"
}

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT
export N02_TMPDIR="${tmpdir}"

# Warps one scan's UKB-space volume into its T1 native space at 2mm. Run by
# xargs, --n-jobs at a time; takes one line of the task file:
# t1_norm <TAB> UKB volume <TAB> native volume <TAB> transform args, ';'-joined.
# One ITK thread per call: for an image this small, more threads only add
# start-up cost (measured: 0.92 s at 1 thread, 1.49 s at 192).
native_one() {
  set -uo pipefail
  local t1 ukb out xfm ref tmp_out
  IFS=$'\t' read -r t1 ukb out xfm <<< "$1"
  local -a xfm_args
  IFS=';' read -ra xfm_args <<< "${xfm}"
  export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1
  # The 2mm isotropic T1-native reference grid: subject FOV and orientation,
  # the resolution the z-scores actually carry (as a02 makes its FA reference).
  ref=$(mktemp -p "${N02_TMPDIR}" --suffix=.nii.gz)
  # Written under a temporary name and renamed when complete, so a killed run
  # never leaves a partial volume that a rerun would take as done.
  tmp_out="${out%.nii.gz}.part.nii.gz"
  if ResampleImage 3 "${t1}" "${ref}" 2x2x2 0 0 >/dev/null \
     && antsApplyTransforms -d 3 -n Linear -r "${ref}" "${xfm_args[@]}" \
          -i "${ukb}" -o "${tmp_out}" --float >/dev/null \
     && mv -f "${tmp_out}" "${out}"; then
    rm -f "${ref}"
  else
    rm -f "${ref}" "${tmp_out}"
    echo "Error: native-space warp failed: ${out}" >&2
    return 1
  fi
}
export -f native_one

# One outdir map for every marker: (id, tp, maps_deviations dir), built
# from the manifest once rather than re-derived per marker. n02_zscore_volumes.py
# takes this instead of a single flat output dir, since each subject's
# volumes now go to ITS OWN maps_deviations/ (src/lib/lib_paths.sh's
# NM_SUBDIR_DEV), not one shared tree.
outdir_map="${tmpdir}/outdir_map.tsv"
: > "${outdir_map}"
for key in "${!subject_dir_of[@]}"; do
  printf '%s\t%s\t%s\n' "${key%/*}" "${key#*/}" "${subject_dir_of[${key}]}/${NM_SUBDIR_DEV}" >> "${outdir_map}"
done

n_native_ok=0 n_native_skipped=0

for marker in "${_markers[@]}"; do
  zscore_mat="${z_dir}/zscore_${marker}.parquet"
  ids_txt="${z_dir}/ids_${marker}.txt"
  if [[ ! -f "${zscore_mat}" || ! -f "${ids_txt}" ]]; then
    echo "Warning: skipping ${marker} -- missing $(nm_rel "${zscore_mat}") or $(nm_rel "${ids_txt}")" >&2
    continue
  fi
  if [[ -f "${z_dir}/zscoreOOF_${marker}.parquet" ]]; then
    zscore_mat="${z_dir}/zscoreOOF_${marker}.parquet"
    z_note="zscoreOOF: the controls' z is out-of-fold (n01 --cv)"
  else
    z_note="zscore: the controls' z is in-sample (n01 without --cv)"
  fi

  echo "=== ${marker}: UKB-space volumes, from ${z_note} ==="
  "${NM_PYTHON}" "${NM_SRC_DIR}/normative/n02_zscore_volumes.py" \
    --matrix "${zscore_mat}" --ids "${ids_txt}" \
    --voxel-index "${NM_MASK_2MM_VOXEL_INDEX}" \
    --like "${NM_MASK_2MM_DIL2}" \
    --marker "${marker}" --outdir-map "${outdir_map}" \
    --n-jobs "${_n_jobs}"

  [[ "${need_native}" == "on" ]] || continue
  echo "=== ${marker}: native space ==="
  tasks="${tmpdir}/native_tasks_${marker}.tsv"
  : > "${tasks}"
  while IFS=$'\t' read -r id tp; do
    [[ -z "${id:-}" ]] && continue
    sdir="${subject_dir_of[${id}/${tp}]:-}"
    if [[ -z "${sdir}" ]]; then
      echo "Warning: ${id}/${tp} not in $(nm_rel "${_manifest}") -- skipping entirely" >&2
      continue
    fi
    subj_out="${sdir}/${NM_SUBDIR_DEV}"
    ukb_nii="${subj_out}/nm_zscore_${marker}_UKB.nii.gz"
    [[ -f "${ukb_nii}" ]] || continue

    native_nii="${subj_out}/nm_zscore_${marker}_native.nii.gz"
    if [[ "${_force}" != "on" && -f "${native_nii}" ]]; then
      continue
    fi

    if [[ ! -d "${sdir}" ]]; then
      echo "Warning: ${id}/${tp}'s dir is gone ($(nm_rel "${sdir}")) -- no native space" >&2
      n_native_skipped=$((n_native_skipped + 1))
      continue
    fi

    t1_native="${sdir}/${NM_SUBDIR_T1}/t1_norm.nii.gz"
    if [[ ! -f "${t1_native}" ]]; then
      echo "Warning: ${id}/${tp} has no ${NM_SUBDIR_T1}/t1_norm.nii.gz -- no native space" >&2
      n_native_skipped=$((n_native_skipped + 1))
      continue
    fi

    # NOTE: mapfile's exit status is its own, not the function's (the
    # function runs in a process substitution), so test the array instead.
    xfm_args=()
    mapfile -t xfm_args < <(native_transform_args "${sdir}")
    if ((${#xfm_args[@]} == 0)); then
      echo "Warning: ${id}/${tp} has no T1_NLregUKBB_1InverseWarp.nii.gz -- no native space." >&2
      echo "         Sessions registered through an intermediate template before this file" >&2
      echo "         existed: run src/anat/a03_compose_inverse.sh $(nm_rel "${sdir}")" >&2
      n_native_skipped=$((n_native_skipped + 1))
      continue
    fi

    xfm_joined=$(IFS=';'; printf '%s' "${xfm_args[*]}")
    printf '%s\t%s\t%s\t%s\n' "${t1_native}" "${ukb_nii}" "${native_nii}" "${xfm_joined}" >> "${tasks}"
  done < "${ids_txt}"

  # The warps, --n-jobs at a time. A failed scan does not stop the others;
  # the step fails once they are all done.
  n_tasks=$(wc -l < "${tasks}")
  if ((n_tasks > 0)); then
    echo "Warping ${n_tasks} scan(s), ${_n_jobs} at a time"
    rc=0
    xargs -d '\n' -n 1 -P "${_n_jobs}" bash -c 'native_one "$1"' _ < "${tasks}" || rc=$?
    if ((rc != 0)); then
      echo "Error: native-space warps failed for ${marker} (xargs exit ${rc}); see the errors above" >&2
      exit 1
    fi
    n_native_ok=$((n_native_ok + n_tasks))
  fi
done

if [[ "${need_native}" == "on" ]]; then
  echo "Native space: ${n_native_ok} written, ${n_native_skipped} skipped"
fi
echo "Done: volumes under each subject's own ${NM_SUBDIR_DEV}/ (per the manifest)"
