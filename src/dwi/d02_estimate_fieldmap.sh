#!/usr/bin/env bash
# d02_estimate_fieldmap.sh — susceptibility field estimation, by whichever of
# the two routes the subject's data supports.
#
# Real topup is strictly preferred — it measures the field instead of inferring
# it — so nm_0_dwi.sh only falls back to Synb0-DisCo when no reverse
# acquisition exists.
#
# Usage: d02_estimate_fieldmap.sh <tp_root> <route> <nthreads> [<t1>] [on|off]
#
# <t1> is required when and only when route == synb0, and may be .nii or
# .nii.gz. on (step 0's --force) reruns the T1 preparation even if it could
# be reused. Requires d01_prepare_dwi.sh to have run against the same <tp_root>.
#
# Outputs (written into dwi/topup/, per src/lib/lib_paths.sh):
#   topup route:
#     topup_fieldcoef.nii.gz, topup_movpar.txt   topup's field (eddy --topup)
#     b0_all_topup.nii.gz                        the b0 pair, corrected
#   synb0 route (Neurodesk's port of Synb0-DisCo, d02_estimate_fieldmap.mjs):
#     field_hz.nii.gz        the field in Hz on the b0's grid (eddy --field)
#     synb0_b0.nii.gz        the synthetic undistorted b0
#     b0_all_topup.nii.gz    b0_main, corrected with the field
#     synb0.json             registration check and provenance
#     t1_mask_mindgrab.nii.gz  the port's T1 brain mask (MindGrab)
#     qc/dwi/field.png       b0 before and after, synthetic b0, field
#     and, in anat/t1/, the T1 preparation it shares with a01 (anat_prepare_t1.sh)
#   both:
#     b0_all_topup_avg.nii.gz
#     b0_all_topup_avg_brain.nii.gz, b0_all_topup_avg_brain_mask.nii.gz

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

outdir=$1
route=$2
nthreads=$3
t1=${4:-}
force=${5:-off}
nm_subject_paths "${outdir}" --create dwi
topupdir="${NM_D_TOPUP}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
export OMP_NUM_THREADS="${nthreads}"

nm_require_outputs d02 "${topupdir}/acqparams.txt" "${topupdir}/b0_main.nii.gz"
if [[ "${route}" == "topup" ]]; then
  nm_require_outputs d02 "${topupdir}/b0_pair.nii.gz"
fi

case "${route}" in
  topup)
    nm_msg "Estimating field with FSL topup (reverse-encoded b0 pair)"
    topup \
      --imain="${topupdir}/b0_pair.nii.gz" \
      --datain="${topupdir}/acqparams.txt" \
      --config=b02b0.cnf \
      --out="${topupdir}/topup" \
      --iout="${topupdir}/b0_all_topup" \
      --nthr="${nthreads}" \
      --verbose
    rm -f "${topupdir}/field_hz.nii.gz" "${topupdir}/synb0_b0.nii.gz" "${topupdir}/synb0.json" \
      "${topupdir}/t1_mask_mindgrab.nii.gz" "${NM_D_QC_DWI}/field.png"
    ;;

  synb0)
    nm_msg "Estimating field with Synb0-DisCo (Neurodesk port; no reverse-encoded acquisition)"

    if [[ -z "${t1}" ]]; then
      echo "Error: the synb0 route requires a T1 (pass --t1)" >&2
      exit 1
    fi

    # The T1 the port gets: N4-corrected and denoised, as a01 prepares it
    # (the two share anat_prepare_t1.sh, so a01 reuses these files). The port
    # makes its own brain mask (MindGrab) and skips its own N4.
    bash "${NM_SRC_DIR}/anat/anat_prepare_t1.sh" "${t1}" "${outdir}" "${force}"

    # Row 1 of acqparams.txt is the main series: its phase-encoding vector
    # and readout time, as eddy will read them.
    IFS=" " read -r pe_x pe_y pe_z readout < <(head -n 1 "${topupdir}/acqparams.txt")
    node "${NM_SRC_DIR}/dwi/d02_estimate_fieldmap.mjs" \
      "${topupdir}/b0_main.nii.gz" "${NM_D_T1}/t1_n4_denoise.nii.gz" \
      "${pe_x} ${pe_y} ${pe_z}" "${readout}" "${nthreads}" "${tmpdir}/synb0"

    cp -f "${tmpdir}/synb0/field_hz.nii.gz" "${tmpdir}/synb0/synb0_b0.nii.gz" \
      "${tmpdir}/synb0/synb0.json" "${tmpdir}/synb0/t1_mask_mindgrab.nii.gz" "${topupdir}/"
    cp -f "${tmpdir}/synb0/b0_corrected.nii.gz" "${topupdir}/b0_all_topup.nii.gz"
    # A field from an earlier topup run must not reach eddy (d03 takes
    # whichever field d02 left).
    rm -f "${topupdir}/topup_fieldcoef.nii.gz" "${topupdir}/topup_movpar.txt"
    ;;

  *)
    echo "Error: unknown route '${route}' (expected 'topup' or 'synb0')" >&2
    exit 1
    ;;
esac

# --- Shared: brain mask for eddy -------------------------------------------

fslmaths "${topupdir}/b0_all_topup.nii.gz" -Tmean "${topupdir}/b0_all_topup_avg.nii.gz"

echo "FSL BET: brain mask constraining eddy (-f ${NM_DWI_BET_F_TOPUP})"
bet "${topupdir}/b0_all_topup_avg.nii.gz" "${topupdir}/b0_all_topup_avg_brain.nii.gz" \
  -m -f "${NM_DWI_BET_F_TOPUP}"

# --- synb0 route: QC image (last: it activates the DWI venv) ---------------
if [[ "${route}" == "synb0" ]]; then
  nm_dwi_qc_montage "${outdir}" field --mask="${topupdir}/b0_all_topup_avg_brain_mask.nii.gz" \
    B0="${topupdir}/b0_main.nii.gz" \
    B0_CORRECTED="${topupdir}/b0_all_topup.nii.gz" \
    SYNB0="${topupdir}/synb0_b0.nii.gz" \
    FIELD="${topupdir}/field_hz.nii.gz"
fi
