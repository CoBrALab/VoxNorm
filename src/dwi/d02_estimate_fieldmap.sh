#!/usr/bin/env bash
# d02_estimate_fieldmap.sh — susceptibility field estimation, by whichever of
# the two routes the subject's data supports.
#
# Real topup is strictly preferred — it measures the field instead of inferring
# it — so nm_0_dwi.sh only falls back to SynB0 when no reverse
# acquisition exists.
#
# Usage: d02_estimate_fieldmap.sh <tp_root> <route> <nthreads> [<t1>]
#
# <t1> is required when and only when route == synb0, and may be .nii or
# .nii.gz. Requires d01_prepare_dwi.sh to have run against the same <tp_root>.
#
# Outputs (written into dwi/topup/, per src/lib/lib_paths.sh):
#   topup_fieldcoef.nii.gz, topup_movpar.txt
#   b0_all_topup.nii.gz, b0_all_topup_avg.nii.gz
#   b0_all_topup_avg_brain.nii.gz, b0_all_topup_avg_brain_mask.nii.gz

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
    ;;

  synb0)
    nm_msg "Estimating field with SynB0-DISCO (no reverse-encoded acquisition)"

    if [[ -z "${t1}" ]]; then
      echo "Error: the synb0 route requires a T1 (pass --t1)" >&2
      exit 1
    fi

    mkdir -p "${tmpdir}/INPUTS" "${tmpdir}/OUTPUTS"

    cp -f "${topupdir}/b0_main.nii.gz" "${tmpdir}/INPUTS/b0.nii.gz"
    cp -f "${topupdir}/acqparams.txt" "${tmpdir}/INPUTS/acqparams.txt"
    nm_dwi_to_nifti "${t1}" "${tmpdir}/INPUTS/T1.nii.gz" t1

    # The container writes topup's outputs into /OUTPUTS itself, using the
    # same "topup" prefix the topup route above produces.
    apptainer run -e \
      -B "${tmpdir}/INPUTS/:/INPUTS/" \
      -B "${tmpdir}/OUTPUTS/:/OUTPUTS/" \
      -B "${NM_FS_LICENSE}:/extra/freesurfer/license.txt" \
      "${NM_SYNB0_SIF}"

    for f in topup_fieldcoef.nii.gz topup_movpar.txt b0_all_topup.nii.gz; do
      if [[ ! -f "${tmpdir}/OUTPUTS/${f}" ]]; then
        echo "Error: SynB0-DISCO did not produce $(nm_rel "${f}") — check the container log above" >&2
        exit 1
      fi
      cp -f "${tmpdir}/OUTPUTS/${f}" "${topupdir}/${f}"
    done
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
