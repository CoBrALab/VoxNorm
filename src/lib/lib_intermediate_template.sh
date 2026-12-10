#!/usr/bin/env bash
# lib_intermediate_template.sh — build and load an intermediate template
# directory: a user's T1 template, registered once to the UKB template.
#
# Not meant to be executed. Sourced at the end of nm_config.sh (after
# lib_qc.sh, which the build report reuses).
#
# Background: an intermediate template lets a subject be registered to a
# study-specific target (e.g. a cohort average) instead of directly to
# UKB. The template->UKB hop is registered ONCE and reused by every subject:
# it is a full Greedy affine + deformable registration, and its result does
# not depend on the subject.
#
# The user supplies only a T1 template (and, optionally, a brain mask). The
# build registers that T1 to the UKB T1 and then brings the UKB FA (and the
# UKB mask, if no mask was given) into template space, so stage a03 can run
# its usual T1+FA registration against the template.
#
# Template directory (all NIfTI; inputs must be .nii or .nii.gz; see
# docs/reference/cli/nm_prep_intermediate_template.md):
#
#   <out>/tpl-<name>/
#     template_description.json                  written LAST: the done marker
#     tpl-<name>_T1w.nii.gz
#     tpl-<name>_FA.nii.gz                       UKB FA in template space
#     tpl-<name>_desc-brain_mask.nii.gz          user mask, or the UKB mask in template space
#     tpl-<name>_from-<name>_to-UKB_0GenericAffine.mat
#     tpl-<name>_from-<name>_to-UKB_1Warp.nii.gz
#     tpl-<name>_from-<name>_to-UKB_1InverseWarp.nii.gz
#     qc/qc_template_build_report.txt
#     qc/tpl-<name>_space-UKB_T1w.nii.gz         template T1 in UKB space, to view over the UKB T1
#     qc/tpl-<name>_space-UKB_desc-brain_mask.nii.gz
#     logs/build.log
#
# Two entry points, two callers:
#
#   nm_build_intermediate_template()  <- bin/nm_prep_intermediate_template.sh
#   nm_load_intermediate_template()   <- bin/nm_1_anat.sh
#
# Step 1 never builds a template. An earlier version built it lazily inside
# step 1. The first subject job then paid for a long registration and blocked
# the others.

# Prints the default template label for a T1 path: the basename without its
# extension, with only letters and digits kept (a valid BIDS label).
nm_intermediate_template_label() {
  local base
  base=$(basename -- "$1")
  base=${base%.nii.gz}; base=${base%.nii}
  base=$(printf '%s' "${base}" | tr -cd 'A-Za-z0-9')
  printf '%s\n' "${base:-template}"
}

# Prints the path of one file in a template directory.
# Usage: nm_intermediate_template_file <tpl_dir> <name> t1|fa|mask|xfm_prefix|lin|nlin|inv_nlin|json
nm_intermediate_template_file() {
  local dir=$1 name=$2 role=$3
  local prefix="${dir}/tpl-${name}_from-${name}_to-UKB_"
  case "${role}" in
    t1)         printf '%s/tpl-%s_T1w.nii.gz\n' "${dir}" "${name}" ;;
    fa)         printf '%s/tpl-%s_FA.nii.gz\n' "${dir}" "${name}" ;;
    mask)       printf '%s/tpl-%s_desc-brain_mask.nii.gz\n' "${dir}" "${name}" ;;
    xfm_prefix) printf '%s\n' "${prefix}" ;;
    lin)        printf '%s0GenericAffine.mat\n' "${prefix}" ;;
    nlin)       printf '%s1Warp.nii.gz\n' "${prefix}" ;;
    inv_nlin)   printf '%s1InverseWarp.nii.gz\n' "${prefix}" ;;
    json)       printf '%s/template_description.json\n' "${dir}" ;;
    *) echo "Error: unknown intermediate-template file role '${role}'" >&2; return 1 ;;
  esac
}

# Prints one top-level string field of a JSON file (empty if absent or null).
nm_intermediate_template_json_get() {
  python3 -I -c '
import json, sys
v = json.load(open(sys.argv[1])).get(sys.argv[2])
print("" if v is None else v)
' "$1" "$2"
}

nm_intermediate_template__sha256() {
  sha256sum -- "$1" | awk '{print $1}'
}

# Copies one input (.nii or .nii.gz) to <dst> (.nii.gz).
nm_intermediate_template__copy_nifti() {
  case "$1" in
    *.nii.gz) cp -f -- "$1" "$2" ;;
    *.nii)    gzip -c -- "$1" > "$2" ;;
    *) echo "Error: '$1' must be .nii or .nii.gz" >&2; return 1 ;;
  esac
}

# The mask must be on the T1's voxel grid: stage a03 uses both as one target.
nm_intermediate_template__check_geometry() {
  "${NM_NM_VENV}/bin/python" -I -c '
import sys
import nibabel as nib
import numpy as np
t, m = nib.load(sys.argv[1]), nib.load(sys.argv[2])
if t.shape[:3] != m.shape[:3] or not np.allclose(t.affine, m.affine, atol=1e-4):
    sys.exit("Error: --mask is not on the same voxel grid as --t1\n"
             f"  T1   shape {t.shape[:3]}, affine\n{t.affine}\n"
             f"  mask shape {m.shape[:3]}, affine\n{m.affine}")
' "$1" "$2"
}

# Writes template_description.json. Arguments are key=value pairs; an empty
# value is written as null.
nm_intermediate_template__write_json() {
  local out=$1
  shift
  python3 -I -c '
import json, sys
d = {}
for kv in sys.argv[2:]:
    k, _, v = kv.partition("=")
    d[k] = v if v != "" else None
d["GeneratedBy"] = [{"Name": "nm_pipeline", "Version": d.pop("ProcNmVersion"), "CodeCommit": d.pop("ProcNmCommit")}]
with open(sys.argv[1], "w") as f:
    json.dump(d, f, indent=2)
    f.write("\n")
' "${out}" "$@"
}

# One-time QC report, plus the template T1 and mask resampled into UKB space
# for a visual check against the UKB template. A bad build is inherited by
# every subject that uses the template, so it is worth one look before
# processing a cohort.
#
# With a user mask, the Dice is template mask -> UKB vs the UKB mask. Without
# one, the template mask is the UKB mask brought into template space, so the
# Dice measures the forward/inverse round trip.
nm_intermediate_template__build_qc_report() {
  local tpl_dir=$1 name=$2 mask_source=$3
  local report="${tpl_dir}/qc/qc_template_build_report.txt"
  local lin nlin det dice="unknown" dice_label
  local t1_ukb="${tpl_dir}/qc/tpl-${name}_space-UKB_T1w.nii.gz"
  local mask_ukb="${tpl_dir}/qc/tpl-${name}_space-UKB_desc-brain_mask.nii.gz"
  lin=$(nm_intermediate_template_file "${tpl_dir}" "${name}" lin)
  nlin=$(nm_intermediate_template_file "${tpl_dir}" "${name}" nlin)
  mkdir -p "${tpl_dir}/qc"

  antsApplyTransforms -d 3 -n Linear -r "${NM_UKB_T1}" \
    -t "${nlin}" -t "${lin}" \
    -i "$(nm_intermediate_template_file "${tpl_dir}" "${name}" t1)" \
    -o "${t1_ukb}" >/dev/null 2>&1 || rm -f "${t1_ukb}"

  det=$(nm_qc_affine_det "${lin}" 2>/dev/null) || true
  [[ -z "${det}" ]] && det="unknown"

  if antsApplyTransforms -d 3 -n GenericLabel -u uchar -r "${NM_UKB_MASK}" \
       -t "${nlin}" -t "${lin}" \
       -i "$(nm_intermediate_template_file "${tpl_dir}" "${name}" mask)" \
       -o "${mask_ukb}" >/dev/null 2>&1; then
    dice=$(nm_qc_dice "${mask_ukb}" "${NM_UKB_MASK}" 2>/dev/null) || true
    [[ -z "${dice}" ]] && dice="unknown"
  else
    rm -f "${mask_ukb}"
  fi
  if [[ "${mask_source}" == "user" ]]; then
    dice_label="template mask in UKB space vs UKB mask"
  else
    dice_label="UKB mask round trip (to template space and back)"
  fi

  {
    echo "intermediate template -> UKB build report"
    echo "========================================="
    echo "built       : $(date -Is)"
    echo "template    : ${tpl_dir}"
    echo "affine det  : ${det}  (compare NM_QC_AFFINE_DET_MIN/_MAX)"
    echo "mask dice   : ${dice}  (${dice_label}; compare NM_QC_REG_DICE_MIN)"
    echo ""
    echo "One-time, non-blocking check. The thresholds are in bin/nm_config.sh."
    echo "A bad number here affects EVERY subject registered through this template."
    echo "Look at the overlap too:"
    echo "  register ${t1_ukb} ${NM_UKB_T1}"
    echo "  (and qc/tpl-${name}_space-UKB_desc-brain_mask.nii.gz over the UKB T1)"
    echo "and at tpl-${name}_FA.nii.gz and the mask over tpl-${name}_T1w.nii.gz."
  } > "${report}"
}

# BUILD entry point -- called only by bin/nm_prep_intermediate_template.sh.
# flock-guarded so two prep runs on the same directory do not race.
#
# Usage: nm_build_intermediate_template <t1> <tpl_dir> <name> <mask|""> [force:on|off]
nm_build_intermediate_template() {
  local t1=$1 tpl_dir=$2 name=$3 mask=$4 force=${5:-off}
  local json t1_sha mask_sha="" mask_source="ukb"
  json=$(nm_intermediate_template_file "${tpl_dir}" "${name}" json)
  mkdir -p "${tpl_dir}"

  exec 9>"${tpl_dir}/.build.lock"
  if ! flock -w 3600 9; then
    echo "Error: timed out waiting for the build lock ($(nm_rel "${tpl_dir}/.build.lock"))" >&2
    return 1
  fi

  t1_sha=$(nm_intermediate_template__sha256 "${t1}")
  if [[ -n "${mask}" ]]; then
    mask_sha=$(nm_intermediate_template__sha256 "${mask}")
    mask_source="user"
  fi

  if [[ -f "${json}" && "${force}" != "on" ]]; then
    if [[ "$(nm_intermediate_template_json_get "${json}" SourceT1wSha256)" == "${t1_sha}" \
          && "$(nm_intermediate_template_json_get "${json}" SourceMaskSha256)" == "${mask_sha}" \
          && "$(nm_intermediate_template_json_get "${json}" RegistrationMethod)" == "greedy" ]]; then
      nm_msg "Already built from the same inputs: $(nm_rel "${tpl_dir}") (use --force to rebuild)"
      flock -u 9; exec 9>&-
      return 0
    fi
    {
      echo "Error: $(nm_rel "${tpl_dir}") was built from a different --t1 or --mask, or not with Greedy."
      echo "  Use --force to replace it, or choose another --name or --out."
    } >&2
    flock -u 9; exec 9>&-
    return 1
  fi

  # Clear a forced rebuild or an unfinished earlier build. logs/ is kept: the
  # prep script is writing this run's log into it.
  find "${tpl_dir}" -mindepth 1 ! -name '.build.lock' \
    ! -path "${tpl_dir}/${NM_SUBDIR_LOGS}" ! -path "${tpl_dir}/${NM_SUBDIR_LOGS}/*" -delete

  nm_msg "Building intermediate template ${name} -> UKB registration (one-time, into $(nm_rel "${tpl_dir}"))"

  local f_t1 f_fa f_mask lin inv_nlin
  f_t1=$(nm_intermediate_template_file "${tpl_dir}" "${name}" t1)
  f_fa=$(nm_intermediate_template_file "${tpl_dir}" "${name}" fa)
  f_mask=$(nm_intermediate_template_file "${tpl_dir}" "${name}" mask)
  lin=$(nm_intermediate_template_file "${tpl_dir}" "${name}" lin)
  inv_nlin=$(nm_intermediate_template_file "${tpl_dir}" "${name}" inv_nlin)

  nm_intermediate_template__copy_nifti "${t1}" "${f_t1}"
  local moving_mask=""
  if [[ -n "${mask}" ]]; then
    nm_intermediate_template__copy_nifti "${mask}" "${f_mask}"
    nm_intermediate_template__check_geometry "${f_t1}" "${f_mask}"
    moving_mask="${f_mask}"
  fi

  "${NM_SRC_DIR}/anat/reg_intermediate_template_to_ukb.sh" \
    "${f_t1}" "${moving_mask}" "$(nm_intermediate_template_file "${tpl_dir}" "${name}" xfm_prefix)"

  # Bring the UKB FA (and mask) into template space with the inverse.
  antsApplyTransforms -d 3 -n Linear -r "${f_t1}" \
    -t "[${lin},1]" -t "${inv_nlin}" \
    -i "${NM_UKB_FA}" -o "${f_fa}"
  if [[ -z "${mask}" ]]; then
    antsApplyTransforms -d 3 -n GenericLabel -u uchar -r "${f_t1}" \
      -t "[${lin},1]" -t "${inv_nlin}" \
      -i "${NM_UKB_MASK}" -o "${f_mask}"
  fi

  nm_intermediate_template__build_qc_report "${tpl_dir}" "${name}" "${mask_source}" || true

  nm_require_outputs "intermediate-template build" \
    "${f_t1}" "${f_fa}" "${f_mask}" "${lin}" \
    "$(nm_intermediate_template_file "${tpl_dir}" "${name}" nlin)" "${inv_nlin}"

  local mask_desc="UKB_template_mask brought into template space" mask_path=""
  if [[ -n "${mask}" ]]; then
    mask_desc="user-supplied (--mask)"
    mask_path=$(realpath -- "${mask}")
  fi
  nm_intermediate_template__write_json "${json}" \
    "Name=${name}" \
    "Description=Intermediate registration template for nm_pipeline, registered to the UK Biobank T1 template" \
    "SourceT1w=$(realpath -- "${t1}")" \
    "SourceT1wSha256=${t1_sha}" \
    "SourceMask=${mask_path}" \
    "SourceMaskSha256=${mask_sha}" \
    "Mask=${mask_desc}" \
    "FA=UKB_template_FA brought into template space" \
    "RegistrationTarget=$(basename -- "${NM_UKB_T1}")" \
    "Registration=greedy, T1w only, NCC 2x2x2, fixed mask $(basename -- "${NM_UKB_MASK}")" \
    "RegistrationMethod=greedy" \
    "BuildDate=$(date -Is)" \
    "ProcNmVersion=$(nm_version)" \
    "ProcNmCommit=$(nm_git_commit)"

  flock -u 9
  exec 9>&-
}

# Prints the absolute template directory and checks that it is complete.
# Usage: dir=$(nm_intermediate_template_resolve <dir>)
nm_intermediate_template_resolve() {
  local dir=$1 json name role
  if [[ ! -d "${dir}" ]]; then
    echo "Error: --intermediate-template '$(nm_rel "${dir}")' is not a directory" >&2
    return 1
  fi
  dir=$(cd "${dir}" && pwd -P)
  json=$(nm_intermediate_template_file "${dir}" "" json)
  if [[ ! -f "${json}" ]]; then
    {
      echo "Error: $(nm_rel "${dir}") is not a finished intermediate template (no template_description.json)."
      echo "Build it once, before processing any subject with it:"
      echo "  bin/nm_prep_intermediate_template.sh --t1 <template T1> --out <parent dir>"
    } >&2
    return 1
  fi
  name=$(nm_intermediate_template_json_get "${json}" Name) || return 1
  if [[ "$(nm_intermediate_template_json_get "${json}" RegistrationMethod)" != "greedy" ]]; then
    {
      echo "Error: $(nm_rel "${dir}") was not built with Greedy. Subjects are registered with"
      echo "Greedy, and the template -> UKB step and the template FA must be too. Rebuild it:"
      echo "  bin/nm_prep_intermediate_template.sh --t1 <template T1> --out <parent dir> --force"
    } >&2
    return 1
  fi
  for role in t1 fa mask lin nlin inv_nlin; do
    nm_require_outputs "intermediate template ${dir}" \
      "$(nm_intermediate_template_file "${dir}" "${name}" "${role}")" || return 1
  done
  printf '%s\n' "${dir}"
}

# LOAD entry point -- called by nm_1_anat.sh, once per
# invocation, before stage a03. Read-only.
#
# Usage: nm_load_intermediate_template <dir>
# Exports, for a03_register_multispectral.sh:
#   NM_INTERMEDIATE_DIR, NM_INTERMEDIATE_NAME,
#   NM_INTERMEDIATE_T1/_FA/_MASK,
#   NM_INTERMEDIATE_TO_UKB_LIN/_NLIN   (template -> UKB transform)
nm_load_intermediate_template() {
  local dir name
  dir=$(nm_intermediate_template_resolve "$1") || return 1
  name=$(nm_intermediate_template_json_get "${dir}/template_description.json" Name)

  NM_INTERMEDIATE_DIR="${dir}"
  NM_INTERMEDIATE_NAME="${name}"
  NM_INTERMEDIATE_T1=$(nm_intermediate_template_file "${dir}" "${name}" t1)
  NM_INTERMEDIATE_FA=$(nm_intermediate_template_file "${dir}" "${name}" fa)
  NM_INTERMEDIATE_MASK=$(nm_intermediate_template_file "${dir}" "${name}" mask)
  NM_INTERMEDIATE_TO_UKB_LIN=$(nm_intermediate_template_file "${dir}" "${name}" lin)
  NM_INTERMEDIATE_TO_UKB_NLIN=$(nm_intermediate_template_file "${dir}" "${name}" nlin)
  export NM_INTERMEDIATE_DIR NM_INTERMEDIATE_NAME \
         NM_INTERMEDIATE_T1 NM_INTERMEDIATE_FA NM_INTERMEDIATE_MASK \
         NM_INTERMEDIATE_TO_UKB_LIN NM_INTERMEDIATE_TO_UKB_NLIN
}

# A subject registered through a template records which one, in
# <reg>/intermediate_template.json, so later steps (n02) and resumes can find
# it without the flag. Written by stage a03.
nm_intermediate_template_write_pointer() {
  local reg=$1
  python3 -I -c '
import json, sys
json.dump({"TemplateDir": sys.argv[2], "Name": sys.argv[3], "SourceT1wSha256": sys.argv[4]},
          open(sys.argv[1], "w"), indent=2)
' "${reg}/intermediate_template.json" "${NM_INTERMEDIATE_DIR}" "${NM_INTERMEDIATE_NAME}" \
    "$(nm_intermediate_template_json_get "${NM_INTERMEDIATE_DIR}/template_description.json" SourceT1wSha256)"
}

# Prints the template directory a subject was registered through, or nothing.
nm_intermediate_template_read_pointer() {
  local f="$1/intermediate_template.json"
  [[ -f "${f}" ]] || return 0
  nm_intermediate_template_json_get "${f}" TemplateDir
}
