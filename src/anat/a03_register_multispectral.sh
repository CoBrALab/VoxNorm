#!/usr/bin/env bash
# a03_register_multispectral.sh — multispectral (T1w + FA) registration to the
# UKB template with Greedy. NIfTI only.
#
# Usage: a03_register_multispectral.sh <tp_root>
#
# Requires a01_preprocess_t1.sh and a02_preprocess_fa.sh on the same
# <tp_root> (reads anat/t1/{t1_norm,t1_mask_nocsf}.nii.gz,
# anat/fa/FA_linregT1_nlm_extracted_1mm.nii.gz).
#
# Method ("arm B", docs/adr/0001-greedy-registration.md): T1 and FA channels,
# weight 1 each; centre-of-mass start; 12-DOF affine and deformable step, both
# with local NCC radius 4x4x4; 100x50x10 and 100x70x40 iterations; Greedy's
# default smoothing. Fixed mask: the template brain mask; moving mask:
# t1_mask_nocsf. nm_greedy_register (src/lib/lib_common.sh) runs it and writes
# ANTs-style files, so a04, a05 and n02 apply them with antsApplyTransforms.
# See docs/explanation/registration-method.md.
#
# --- T1-only mode (NM_T1_ONLY=yes) ---
#
# No diffusion data: a02 did not run and there is no FA. The direct branch
# registers the T1 alone to the UKB T1, with the same masks and output names,
# so later stages need no changes. Cannot be combined with an intermediate
# template.
#
# --- Intermediate template (NM_INTERMEDIATE_ACTIVE=yes) ---
#
# The orchestrator exports NM_INTERMEDIATE_T1/_FA/_MASK and
# NM_INTERMEDIATE_TO_UKB_LIN/_NLIN (src/lib/lib_intermediate_template.sh).
#   1. Register subject T1+FA to the intermediate template:
#      T1_NLregIntermediate_{0GenericAffine.mat,1Warp,1InverseWarp}.
#   2. Compose subject->intermediate with intermediate->UKB into ONE
#      displacement field, written under the names the direct branch uses
#      (T1_NLregUKBB_1Warp.nii.gz), with an identity T1_NLregUKBB_0GenericAffine.mat:
#      the whole mapping is in the field, and every later "-t warp -t affine"
#      call works unchanged.
#   3. Compose the inverse the same way, into T1_NLregUKBB_1InverseWarp.nii.gz
#      on the subject's 1 mm T1 grid (a03_compose_inverse.sh), so both
#      branches write the same files.
#
# Outputs (anat/registration/):
#   T1_NLregUKBB_0GenericAffine.mat     affine to UKB (identity via an intermediate template)
#   T1_NLregUKBB_1Warp.nii.gz           nonlinear forward warp
#   T1_NLregUKBB_1InverseWarp.nii.gz    nonlinear inverse warp (composed, via an intermediate template)
#   (intermediate only) T1_NLregIntermediate_*, intermediate_template.json

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

outdir=$1
nm_subject_paths "${outdir}" --create anat

t1="${NM_D_T1}/t1_norm.nii.gz"
fa="${NM_D_FA}/FA_linregT1_nlm_extracted_1mm.nii.gz"
mask="${NM_D_T1}/t1_mask_nocsf.nii.gz"
reg="${NM_D_REG}"

nm_setup_env

if [[ "${NM_T1_ONLY:-no}" == "yes" && "${NM_INTERMEDIATE_ACTIVE:-no}" == "yes" ]]; then
  echo "a03_register_multispectral.sh: T1-only mode cannot use an intermediate template" >&2
  exit 1
fi

# NCC radius for the subject step (affine and deformable).
radius=4x4x4

if [[ "${NM_INTERMEDIATE_ACTIVE:-no}" == "yes" ]]; then
  # 1. Subject T1+FA -> intermediate template
  nm_greedy_register "${reg}/T1_NLregIntermediate_" "${radius}" \
    "${NM_INTERMEDIATE_MASK}" "${mask}" \
    1 "${NM_INTERMEDIATE_T1}" "${t1}" \
    1 "${NM_INTERMEDIATE_FA}" "${fa}"

  # 2. Compose. antsApplyTransforms applies -t right to left: subject affine,
  # subject warp, template affine, template warp. --float: float32, like
  # every warp Greedy writes; antsApplyTransforms would write float64 (twice
  # the size) by default, with no information the float32 parts do not hold.
  antsApplyTransforms -d 3 -r "${NM_UKB_T1}" \
    -t "${NM_INTERMEDIATE_TO_UKB_NLIN}" \
    -t "${NM_INTERMEDIATE_TO_UKB_LIN}" \
    -t "${reg}/T1_NLregIntermediate_1Warp.nii.gz" \
    -t "${reg}/T1_NLregIntermediate_0GenericAffine.mat" \
    -o "[${reg}/T1_NLregUKBB_1Warp.nii.gz,1]" --float

  # Identity affine placeholder (binary .mat, like the direct branch's).
  printf '#Insight Transform File V1.0\n#Transform 0\nTransform: AffineTransform_double_3_3\nParameters: 1 0 0 0 1 0 0 0 1 0 0 0\nFixedParameters: 0 0 0\n' \
    > "${reg}/.identity.txt"
  ConvertTransformFile 3 "${reg}/.identity.txt" "${reg}/T1_NLregUKBB_0GenericAffine.mat" --convertToAffineType
  rm -f "${reg}/.identity.txt" "${reg}/T1_NLregUKBB_1InverseWarp.nii.gz"

  nm_intermediate_template_write_pointer "${reg}"

  # 3. The inverse, read through the pointer just written. --force: a new
  # registration makes any older inverse stale.
  "${NM_SRC_DIR}/anat/a03_compose_inverse.sh" --force "${outdir}"

else
  # Direct: T1w (and FA, unless T1-only) -> UKB template
  fa_channel=()
  [[ "${NM_T1_ONLY:-no}" != "yes" ]] && fa_channel=(1 "${NM_UKB_FA}" "${fa}")
  nm_greedy_register "${reg}/T1_NLregUKBB_" "${radius}" \
    "${NM_UKB_MASK}" "${mask}" \
    1 "${NM_UKB_T1}" "${t1}" \
    "${fa_channel[@]}"
fi
