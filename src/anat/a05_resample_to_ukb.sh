#!/usr/bin/env bash
# a05_resample_to_ukb.sh — bring every map into UKB template space.
#
# Every DWI marker (FA/MD/ICVF/ISOVF/OD) is resampled AND denoised here, with
# the shared helper nm_denoise (lib_common.sh: p99 scaling, DenoiseImage
# -n Gaussian); only the denoised map is kept. Steps 2-4 read only these.
# Masking: FA/MD/ICVF/OD are multiplied by their own nonzero extent
# intersected with the SynthStrip brain mask (t1_mask_nocsf), the
# intersection taken in native T1 space and then warped to UKB; ISOVF by the
# SynthStrip mask alone (maps_UKB_mask; ISOVF is nonzero in CSF, where the
# other markers are not). The UKB training maps had no T1 mask; masking the
# target only drops edge voxels (zero = missing), it does not change the
# values of the voxels kept.
#
# Tissue maps (the only maps NOT denoised, matching UKB training): SynthSeg probCSF and probWM at
# 2 mm (steps 2-4: matrices and n01 covariates) and 1 mm, Gaussian[1.0,2.0]
# interpolation, no mask multiply.
#
# Usage: a05_resample_to_ukb.sh <tp_root> <fa_native> [--md F] [--icvf F] [--isovf F] [--od F]
#   (<fa_native> empty in T1-only mode)
#
# Outputs (anat/maps_ukb_space/):
#   maps_UKB_mask.nii.gz                          T1 brain mask (no CSF), 2 mm
#   maps_UKB_dti_{FA,MD}.nii.gz, maps_UKB_noddi_{ICVF,ISOVF,OD}.nii.gz   2 mm, denoised
#   maps_UKB_prob{CSF,WM}.nii.gz, maps_UKB_prob{CSF,WM}_1mm.nii.gz
#   QC only (a06): maps_UKB_t1.nii.gz, maps_UKB_t1_1mm.nii.gz,
#     maps_UKB_probGM_1mm.nii.gz, maps_UKB_label_1mm.nii.gz (SynthSeg labels),
#     maps_UKB_jacobians_{abs,rel}_1mm.nii.gz (a04's 1 mm maps, not denoised)

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

outdir=$1
fa_native=$2
shift 2
nm_subject_paths "${outdir}" --create anat

md_native=""
icvf_native=""
isovf_native=""
od_native=""

while (($#)); do
  case "$1" in
    --md) md_native=$2; shift 2 ;;
    --icvf) icvf_native=$2; shift 2 ;;
    --isovf) isovf_native=$2; shift 2 ;;
    --od) od_native=$2; shift 2 ;;
    *) echo "a05_resample_to_ukb.sh: unrecognized argument '$1'" >&2; exit 1 ;;
  esac
done

t1_to_ukb_lin="${NM_D_REG}/T1_NLregUKBB_0GenericAffine.mat"
t1_to_ukb_nlin="${NM_D_REG}/T1_NLregUKBB_1Warp.nii.gz"
dwi_to_t1_lin="${NM_D_REG}/FA_linregT1_0GenericAffine.mat"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env

t1_mask="${NM_D_T1}/t1_mask_nocsf.nii.gz"
t1_chain=(-t "${t1_to_ukb_nlin}" -t "${t1_to_ukb_lin}")
dwi_chain=(-t "${t1_to_ukb_nlin}" -t "${t1_to_ukb_lin}" -t "${dwi_to_t1_lin}")

# Resamples one T1-space intensity map, multiplied by its own warped nonzero
# extent, onto the 2 mm grid unless a reference grid is given.
resample_anatomical() {
  local input=$1 output=$2 ref=${3:-${NM_UKB_T1_2MM}}
  ThresholdImage 3 "${input}" "${tmpdir}/mask.nii.gz" 1e-12 1e12 1 0
  antsApplyTransforms -d 3 -n BSpline[4] -r "${ref}" "${t1_chain[@]}" \
    -i "${input}" -o "${tmpdir}/vol_UKB.nii.gz"
  antsApplyTransforms -d 3 -n GenericLabel -r "${ref}" "${t1_chain[@]}" \
    -i "${tmpdir}/mask.nii.gz" -o "${tmpdir}/mask_UKB.nii.gz"
  ImageMath 3 "${output}" m "${tmpdir}/vol_UKB.nii.gz" "${tmpdir}/mask_UKB.nii.gz"
}

# Two UKB-space masks of one DWI-native marker: <own_mask_ukb>, its nonzero
# extent warped through the DWI -> T1 -> UKB chain, and <brain_mask_ukb>, the
# same extent taken to native T1 space, intersected there with the
# SynthStrip brain mask, then warped to UKB.
derive_marker_masks_ukb() {
  local input=$1 own_mask_ukb=$2 brain_mask_ukb=$3
  ThresholdImage 3 "${input}" "${tmpdir}/own_mask.nii.gz" 1e-12 1e12 1 0
  antsApplyTransforms -d 3 -n GenericLabel -r "${NM_UKB_T1_2MM}" "${dwi_chain[@]}" \
    -i "${tmpdir}/own_mask.nii.gz" -o "${own_mask_ukb}"
  antsApplyTransforms -d 3 -n GenericLabel -r "${t1_mask}" -t "${dwi_to_t1_lin}" \
    -i "${tmpdir}/own_mask.nii.gz" -o "${tmpdir}/own_mask_t1.nii.gz"
  ImageMath 3 "${tmpdir}/own_mask_t1.nii.gz" m "${tmpdir}/own_mask_t1.nii.gz" "${t1_mask}"
  antsApplyTransforms -d 3 -n GenericLabel -r "${NM_UKB_T1_2MM}" "${t1_chain[@]}" \
    -i "${tmpdir}/own_mask_t1.nii.gz" -o "${brain_mask_ukb}"
}

# Resamples one DWI-native marker to UKB 2 mm, denoises it (p99 taken inside
# <denoise_mask_ukb>), then multiplies by <mask_ukb>. Keeping the p99 on the
# marker's own extent means the brain mask only drops voxels; it does not
# rescale the ones it keeps.
resample_and_denoise_dwi_marker() {
  local input=$1 denoise_mask_ukb=$2 mask_ukb=$3 output=$4
  antsApplyTransforms -d 3 -n BSpline[4] -r "${NM_UKB_T1_2MM}" "${dwi_chain[@]}" \
    -i "${input}" -o "${tmpdir}/marker_UKB.nii.gz"
  nm_denoise "${tmpdir}/marker_UKB.nii.gz" "${tmpdir}/marker_UKB_dn.nii.gz" "${denoise_mask_ukb}" "${tmpdir}"
  ImageMath 3 "${output}" m "${tmpdir}/marker_UKB_dn.nii.gz" "${mask_ukb}"
}

# Tissue probability, full chain, no mask multiply.
resample_prob() {
  local input=$1 output=$2 ref=$3
  antsApplyTransforms -d 3 -n "Gaussian[1.0,2.0]" -r "${ref}" "${t1_chain[@]}" \
    -i "${input}" -o "${output}"
}

# T1 brain mask
antsApplyTransforms -d 3 -n GenericLabel -r "${NM_UKB_T1_2MM}" "${t1_chain[@]}" \
  -i "${t1_mask}" -o "${NM_D_UKB}/maps_UKB_mask.nii.gz"

# Tissue maps: 2 mm (analysis) and 1 mm
for c in CSF WM; do
  resample_prob "${NM_D_SEG}/synthseg_prob${c}.nii.gz" "${NM_D_UKB}/maps_UKB_prob${c}.nii.gz" "${NM_UKB_T1_2MM}"
  resample_prob "${NM_D_SEG}/synthseg_prob${c}.nii.gz" "${NM_D_UKB}/maps_UKB_prob${c}_1mm.nii.gz" "${NM_UKB_T1}"
done

# QC-only maps (a06)
resample_anatomical "${NM_D_T1}/t1_norm.nii.gz" "${NM_D_UKB}/maps_UKB_t1.nii.gz"
resample_anatomical "${NM_D_T1}/t1_norm.nii.gz" "${NM_D_UKB}/maps_UKB_t1_1mm.nii.gz" "${NM_UKB_T1}"
resample_prob "${NM_D_SEG}/synthseg_probGM.nii.gz" "${NM_D_UKB}/maps_UKB_probGM_1mm.nii.gz" "${NM_UKB_T1}"
antsApplyTransforms -d 3 -n GenericLabel -r "${NM_UKB_T1}" "${t1_chain[@]}" \
  -i "${NM_D_SEG}/synthseg_labels.nii.gz" -o "${NM_D_UKB}/maps_UKB_label_1mm.nii.gz"
for j in abs rel; do
  cp "${NM_D_REG}/jacobians_${j}.nii.gz" "${NM_D_UKB}/maps_UKB_jacobians_${j}_1mm.nii.gz"
done

# DWI markers
if [[ "${NM_T1_ONLY:-no}" == "yes" ]]; then
  echo "a05: T1-only mode, no DWI maps to resample"
else
  if [[ -z "${fa_native}" ]]; then
    echo "a05_resample_to_ukb.sh: FA is required unless NM_T1_ONLY=yes" >&2
    exit 1
  fi
  derive_marker_masks_ukb "${fa_native}" "${tmpdir}/fa_mask_UKB.nii.gz" "${tmpdir}/fa_brain_UKB.nii.gz"
  resample_and_denoise_dwi_marker "${fa_native}" "${tmpdir}/fa_mask_UKB.nii.gz" \
    "${tmpdir}/fa_brain_UKB.nii.gz" "${NM_D_UKB}/maps_UKB_dti_FA.nii.gz"
fi
if [[ -n "${icvf_native}" ]]; then
  derive_marker_masks_ukb "${icvf_native}" "${tmpdir}/icvf_mask_UKB.nii.gz" "${tmpdir}/icvf_brain_UKB.nii.gz"
  resample_and_denoise_dwi_marker "${icvf_native}" "${tmpdir}/icvf_mask_UKB.nii.gz" \
    "${tmpdir}/icvf_brain_UKB.nii.gz" "${NM_D_UKB}/maps_UKB_noddi_ICVF.nii.gz"
fi
if [[ -n "${od_native}" ]]; then
  derive_marker_masks_ukb "${od_native}" "${tmpdir}/od_mask_UKB.nii.gz" "${tmpdir}/od_brain_UKB.nii.gz"
  resample_and_denoise_dwi_marker "${od_native}" "${tmpdir}/od_mask_UKB.nii.gz" \
    "${tmpdir}/od_brain_UKB.nii.gz" "${NM_D_UKB}/maps_UKB_noddi_OD.nii.gz"
fi
if [[ -n "${md_native}" ]]; then
  derive_marker_masks_ukb "${md_native}" "${tmpdir}/md_mask_UKB.nii.gz" "${tmpdir}/md_brain_UKB.nii.gz"
  resample_and_denoise_dwi_marker "${md_native}" "${tmpdir}/md_mask_UKB.nii.gz" \
    "${tmpdir}/md_brain_UKB.nii.gz" "${NM_D_UKB}/maps_UKB_dti_MD.nii.gz"
fi
# ISOVF: the SynthStrip mask alone, no mask of its own
if [[ -n "${isovf_native}" ]]; then
  resample_and_denoise_dwi_marker "${isovf_native}" "${NM_D_UKB}/maps_UKB_mask.nii.gz" \
    "${NM_D_UKB}/maps_UKB_mask.nii.gz" "${NM_D_UKB}/maps_UKB_noddi_ISOVF.nii.gz"
fi
