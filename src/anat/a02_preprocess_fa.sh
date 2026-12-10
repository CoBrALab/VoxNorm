#!/usr/bin/env bash
# a02_preprocess_fa.sh — FA preprocessing ahead of multispectral registration
# to the UKB template:
#
#   1. T1 at 2 mm isotropic                              ResampleImage
#   2. rigid FA -> T1, Greedy NMI (nm_greedy_linear)     greedy, antsApplyTransforms
#      FA rather than the b0: the b0 fails on SynB0-route sessions; see
#      docs/adr/0002-dwi-to-t1-greedy-fa.md
#   3. denoise the FA in its T1-aligned 2 mm grid        DenoiseImage -n Gaussian
#      (FA is not a Rician magnitude; its result does not depend on scale,
#      so no rescaling)
#   4. brain extraction of the FA, with the T1 mask
#   5. FA to the 1 mm T1 grid, linear, masked            antsApplyTransforms, ImageMath
#      (see docs/adr/0003-fa-resample-not-superresolution.md)
#
# Usage: a02_preprocess_fa.sh <input_fa.nii[.gz]> <tp_root>
#
# Requires a01_preprocess_t1.sh on the same <tp_root> (reads
# anat/t1/{t1_norm,t1_mask_nocsf}.nii.gz).
#
# Outputs:
#   anat/registration/FA_linregT1_0GenericAffine.mat  rigid FA -> T1, reused by
#     a05 for MD/ICVF/ISOVF/OD (same DWI-native space as FA)
#   anat/fa/FA_linregT1.nii.gz, FA_linregT1_nlm.nii.gz, FA_linregT1_nlm_extracted.nii.gz
#   anat/fa/FA_linregT1_nlm_extracted_1mm.nii.gz   the preprocessed FA,
#     read by a03_register_multispectral.sh

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

fa=$1
outdir=$2
nm_subject_paths "${outdir}" --create anat

t1="${NM_D_T1}/t1_norm.nii.gz"
mask="${NM_D_T1}/t1_mask_nocsf.nii.gz"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env

# 1. T1 at 2 mm isotropic, same extent (spacing mode, linear interpolation).
ResampleImage 3 "${t1}" "${tmpdir}/t1_2mm.nii.gz" 2x2x2 0 0

# 2. Rigid FA -> T1 with Greedy, NMI (FA and T1 contrasts differ), on the
# 1 mm T1. The start aligns the centres of mass of the two brain masks: from
# the image centres, the whole-head T1 against the brain-only FA can start
# 40-55 mm off. The FA map is already brain-masked by step 0, so FA > 0 is its
# brain. The FA is then resampled onto the 2 mm T1 grid (BSpline[5]).
ThresholdImage 3 "${fa}" "${tmpdir}/fa_mask.nii.gz" 1e-12 1e12 1 0

nm_greedy_linear "${tmpdir}/FA_linregT1_" 6 NMI "${mask}" "${tmpdir}/fa_mask.nii.gz" "${t1}" "${fa}"
antsApplyTransforms -d 3 -n BSpline[5] -r "${tmpdir}/t1_2mm.nii.gz" -i "${fa}" \
  -t "${tmpdir}/FA_linregT1_0GenericAffine.mat" -o "${tmpdir}/FA_linregT1.nii.gz"

# 3. Denoise
DenoiseImage -d 3 -n Gaussian -i "${tmpdir}/FA_linregT1.nii.gz" -o "${tmpdir}/FA_linregT1_nlm.nii.gz"

# 4. Brain extraction: the T1 mask on the FA's 2 mm grid.
antsApplyTransforms -d 3 -n GenericLabel -t identity -r "${tmpdir}/FA_linregT1_nlm.nii.gz" \
  -i "${mask}" -o "${tmpdir}/mask_DWI.nii.gz"
ImageMath 3 "${tmpdir}/FA_linregT1_nlm_extracted.nii.gz" m \
  "${tmpdir}/FA_linregT1_nlm.nii.gz" "${tmpdir}/mask_DWI.nii.gz"

# 5. To the 1 mm T1 grid: linear resample, then the 1 mm T1 mask (a smooth
# brain edge, not the 2 mm mask's steps). Negative values, from step 2's
# BSpline, are set to 0.
antsApplyTransforms -d 3 -n Linear -t identity -r "${t1}" \
  -i "${tmpdir}/FA_linregT1_nlm_extracted.nii.gz" -o "${tmpdir}/FA_1mm.nii.gz"
ThresholdImage 3 "${tmpdir}/FA_1mm.nii.gz" "${tmpdir}/FA_1mm_pos.nii.gz" 0 Inf 1 0
ImageMath 3 "${tmpdir}/FA_1mm.nii.gz" m "${tmpdir}/FA_1mm.nii.gz" "${tmpdir}/FA_1mm_pos.nii.gz"
ImageMath 3 "${tmpdir}/FA_linregT1_nlm_extracted_1mm.nii.gz" m "${tmpdir}/FA_1mm.nii.gz" "${mask}"

cp "${tmpdir}/FA_linregT1_0GenericAffine.mat" "${NM_D_REG}/"
for f in FA_linregT1 FA_linregT1_nlm FA_linregT1_nlm_extracted FA_linregT1_nlm_extracted_1mm; do
  cp "${tmpdir}/${f}.nii.gz" "${NM_D_FA}/"
done
