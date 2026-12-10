#!/usr/bin/env bash
# d04_fit_dti.sh — tensor fit on the b0 + single-shell subset of the corrected
# data, producing nm_pipeline's FA and MD markers.
#
# The tensor is fit on ONE shell plus the b0s, not the full multi-shell data
#
# Usage: d04_fit_dti.sh <tp_root> <dti_shell>
#
# <dti_shell> is a nominal b-value; the detected shell closest to it is used.
# Requires d01-d03 to have run against the same <tp_root>.
#
# Outputs (written into dwi/dti/, per src/lib/lib_paths.sh):
#   dti_FA.nii.gz, dti_MD.nii.gz    - nm_pipeline markers, feed nm_1_anat.sh
#   dti_L1/L2/L3/MO/S0.nii.gz, dti_V1/V2/V3.nii.gz
#                                   - dtifit's other outputs, kept for QC/debug
#   qc/dwi/dti.png             - FA and MD montage, one row each
#                                     (lib_dwi.sh's nm_dwi_qc_montage)

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

outdir=$1
dti_shell=$2
nm_subject_paths "${outdir}" --create dwi
dwidir="${NM_D_DWI}"
eddydir="${NM_D_EDDY}"
dtidir="${NM_D_DTI}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
nm_require_outputs d04 \
  "${eddydir}/dwi.nii.gz" \
  "${eddydir}/dwi.eddy_rotated_bvecs" \
  "${dwidir}/dwi.bval" \
  "${dwidir}/shells.txt" \
  "${eddydir}/b0_brain_mask.nii.gz"

# --- Pick the shell to fit -------------------------------------------------
#
# shells.txt is "<nominal_b> <n_directions>" per line, written by d01.
target_shell=$(awk -v want="${dti_shell}" -v thr="${NM_DWI_B0_THRESHOLD}" '
  $1 + 0 >= thr {
    d = $1 - want; if (d < 0) d = -d
    if (best == "" || d < best) { best = d; sel = $1 }
  }
  END { print sel }
' "${dwidir}/shells.txt")

if [[ -z "${target_shell}" ]]; then
  mapfile -t shell_lines < <(sed 's/^/    /' "${dwidir}/shells.txt")
  nm_warn "WARNING: no non-zero shell found in $(nm_rel "${dwidir}/shells.txt") -- cannot fit a tensor." \
    "  detected shells (b, n directions):" "${shell_lines[@]}" \
    "No FA/MD produced -- nm_1_anat.sh cannot run for this subject without --fa." \
    "  (recorded as a WARN QC row by nm_qc_checks_d04, lib_qc.sh)"
  exit 0
fi

if [[ "${target_shell}" != "${dti_shell}" ]]; then
  nm_msg "Note: requested DTI shell b=${dti_shell}; nearest acquired shell is b=${target_shell}"
fi
nm_msg "Fitting DTI on b=0 + b=${target_shell}"

# --- Subset the corrected data ---------------------------------------------
#
# Gradient directions come from eddy's ROTATED bvecs: eddy realigns every
# volume, so the original directions no longer describe the corrected data.
b0_shell=$(awk -v thr="${NM_DWI_B0_THRESHOLD}" '$1 + 0 < thr { print $1; exit }' "${dwidir}/shells.txt")
vols=$(nm_dwi_vol_indices "${dwidir}/dwi.bval" "${b0_shell},${target_shell}" "${NM_DWI_SHELL_TOLERANCE}")

fslselectvols -i "${eddydir}/dwi.nii.gz" -o "${tmpdir}/for_dti.nii.gz" --vols="${vols}"
nm_dwi_subset_gradients \
  "${dwidir}/dwi.bval" \
  "${eddydir}/dwi.eddy_rotated_bvecs" \
  "${vols}" \
  "${tmpdir}/for_dti"

# --- Fit -------------------------------------------------------------------

dtifit \
  -k "${tmpdir}/for_dti.nii.gz" \
  -m "${eddydir}/b0_brain_mask.nii.gz" \
  -r "${tmpdir}/for_dti.bvec" \
  -b "${tmpdir}/for_dti.bval" \
  -o "${tmpdir}/dti" \
  --verbose

cp -f "${tmpdir}"/dti_*.nii.gz "${dtidir}/"

# --- QC montage --------------------------------------------------------------

nm_dwi_qc_montage "${outdir}" dti \
  FA="${dtidir}/dti_FA.nii.gz" \
  MD="${dtidir}/dti_MD.nii.gz"
