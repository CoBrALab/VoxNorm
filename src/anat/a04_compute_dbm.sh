#!/usr/bin/env bash
# a04_compute_dbm.sh — deformation-based morphometry: log-jacobian maps of the
# subject -> UKB warp. All three terms are natural logs:
#
#   J      = CreateJacobianDeterminantImage(warp, log=1, geometric=1)
#   lin    = ln(det(T1_NLregUKBB_0GenericAffine.mat))
#   nlin   = ln(det(affine part of the warp, inside UKB_template_mask_no_csf_vent))
#   jacobians_abs = J + lin    log of the total volume change, subject -> UKB
#   jacobians_rel = J - nlin   log volume change with the warp's own global
#                              scaling removed
#
# One log base for all three terms makes the direct and intermediate-template
# paths agree: the intermediate path carries the affine inside the warp, so
# its scaling lands in J.
#
# Then both maps go to the UKB 2 mm grid and are denoised inline with the
# shared helper (nm_denoise, lib_common.sh): p99 scaling plus the fixed +3000
# offset that lets DenoiseImage reach the negative (atrophied) regions. No
# mask multiply; p99 is taken inside the UKB 2 mm template mask.
#
# Usage: a04_compute_dbm.sh <tp_root>
#
# Outputs:
#   anat/registration/jacobians_{abs,rel}.nii.gz      1 mm UKB grid, not denoised
#   anat/maps_ukb_space/maps_UKB_jacobians_{abs,rel}.nii.gz   2 mm, denoised

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

outdir=$1
nm_subject_paths "${outdir}" --create anat

warp="${NM_D_REG}/T1_NLregUKBB_1Warp.nii.gz"
affine="${NM_D_REG}/T1_NLregUKBB_0GenericAffine.mat"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env

# Natural log of the determinant of the 3x3 part of an ITK affine (.mat/.txt).
affine_log_det() {
  "${NM_NM_VENV}/bin/python" -I "${NM_LIB_DIR}/nm_imgstat.py" logdet "$1"
}

# Jacobian determinants of the nonlinear warp (natural log, geometric)
CreateJacobianDeterminantImage 3 "${warp}" "${tmpdir}/jacobians.nii.gz" 1 1

lin_log=$(affine_log_det "${affine}")

# Affine part of the nonlinear warp, inside the UKB brain (no CSF/ventricles)
ANTSUseDeformationFieldToGetAffineTransform "${warp}" 0.25 affine \
  "${tmpdir}/affine_nlin.mat" "${NM_UKB_MASK_NO_CSF_VENT}"
nlin_log=$(affine_log_det "${tmpdir}/affine_nlin.mat")
echo "a04: ln det affine = ${lin_log}; ln det of the warp's affine part = ${nlin_log}"

ImageMath 3 "${NM_D_REG}/jacobians_rel.nii.gz" - "${tmpdir}/jacobians.nii.gz" "${nlin_log}"
ImageMath 3 "${NM_D_REG}/jacobians_abs.nii.gz" + "${tmpdir}/jacobians.nii.gz" "${lin_log}"

# 2 mm UKB grid (trilinear), then denoise
for j in rel abs; do
  antsApplyTransforms -d 3 -n Linear -t identity -r "${NM_UKB_T1_2MM}" \
    -i "${NM_D_REG}/jacobians_${j}.nii.gz" -o "${tmpdir}/jacobians_${j}_2mm.nii.gz"
  nm_denoise "${tmpdir}/jacobians_${j}_2mm.nii.gz" "${NM_D_UKB}/maps_UKB_jacobians_${j}.nii.gz" \
    "${NM_MASK_2MM}" "${tmpdir}" 3000
done
