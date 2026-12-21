#!/usr/bin/env bash
# d03_run_eddy.sh — eddy-current, motion and susceptibility correction, plus
# the brain mask the model fits will use and an automated QC report.
#
# Usage: d03_run_eddy.sh <tp_root> <nthreads>
#
# Requires d01_prepare_dwi.sh and d02_estimate_fieldmap.sh to have run against
# the same <tp_root>.
#
# Outputs, per src/lib/lib_paths.sh:
#   dwi/eddy/dwi.nii.gz            - corrected 4-D series
#   dwi/eddy/dwi.eddy_rotated_bvecs - gradient directions rotated to
#                                        match the motion correction; d04/d05
#                                        must use THESE, not the input bvecs
#   dwi/eddy/dwi.eddy_*            - eddy's own parameter/outlier reports
#   dwi/eddy/b0_brain.nii.gz, b0_brain_mask.nii.gz
#     - the looser (BET -f 0.2) mask defining the extent dtifit and NODDI fit
#       over. Intentionally a different mask from d02's -f 0.6 eddy mask; see
#       NM_DWI_BET_F_* in nm_config.sh. Do not collapse the two.
#   qc/dwi/eddy.{pdf,json}         - eddy_quad report (metrics; the pdf
#                                        embeds eddy_quad's own PNGs, which
#                                        are discarded loose)

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

outdir=$1
nthreads=$2
nm_subject_paths "${outdir}" --create dwi
dwidir="${NM_D_DWI}"
topupdir="${NM_D_TOPUP}"
eddydir="${NM_D_EDDY}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
export OMP_NUM_THREADS="${nthreads}"

# eddy_quad is Python and pulls in numexpr, which caps itself at 64 threads by
# default and hard-errors ("nthreads cannot be larger than environment variable
# NUMEXPR_MAX_THREADS") rather than clamping when it detects more cores than
# that. Observed on a 192-core node. Raising the ceiling to the run's own
# thread count keeps the QC report clean instead of emitting an error that
# looks like a pipeline failure.
export NUMEXPR_MAX_THREADS="${nthreads}"

nm_require_outputs d03 \
  "${dwidir}/dwi_pad.nii.gz" \
  "${dwidir}/dwi.bval" \
  "${dwidir}/dwi.bvec" \
  "${topupdir}/acqparams.txt" \
  "${topupdir}/index.txt" \
  "${topupdir}/b0_all_topup_avg_brain_mask.nii.gz"

# The susceptibility field, from whichever route d02 took (it leaves one):
#   topup: topup's spline coefficients            --topup
#   synb0: the field in Hz on the b0's grid       --field, identity --field_mat
# Both are topup's model with acqparams.txt's readout time, so eddy treats
# them alike.
if [[ -f "${topupdir}/topup_fieldcoef.nii.gz" ]]; then
  field_args=(--topup="${topupdir}/topup")
elif [[ -f "${topupdir}/field_hz.nii.gz" ]]; then
  printf '1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n' > "${tmpdir}/identity.mat"
  field_args=(--field="${topupdir}/field_hz" --field_mat="${tmpdir}/identity.mat")
else
  echo "Error: d03 found no field from d02 (topup_fieldcoef.nii.gz or field_hz.nii.gz in $(nm_rel "${topupdir}"))" >&2
  exit 1
fi

nm_msg "Running eddy (this is the long one)"
eddy_cpu \
  --imain="${dwidir}/dwi_pad.nii.gz" \
  --mask="${topupdir}/b0_all_topup_avg_brain_mask.nii.gz" \
  --acqp="${topupdir}/acqparams.txt" \
  --index="${topupdir}/index.txt" \
  --bvecs="${dwidir}/dwi.bvec" \
  --bvals="${dwidir}/dwi.bval" \
  "${field_args[@]}" \
  --out="${eddydir}/dwi" \
  --flm=quadratic \
  --resamp=jac \
  --slm=linear \
  --niter=5 \
  --fwhm=2 \
  --ff=5 \
  --sep_offs_move \
  --nvoxhp=1000 \
  --very_verbose \
  --repol \
  --rms \
  --data_is_shelled

# --- Fitting mask ----------------------------------------------------------
#
# Derived from the CORRECTED data (first b0 of eddy's output), unlike d02's
# mask which necessarily predates correction.
b0_idx=$(nm_dwi_first_b0 "${dwidir}/dwi.bval" "${NM_DWI_B0_THRESHOLD}")
fslroi "${eddydir}/dwi.nii.gz" "${tmpdir}/b0.nii.gz" "${b0_idx}" 1

echo "FSL BET: brain mask for model fitting (-f ${NM_DWI_BET_F_EDDY})"
bet "${tmpdir}/b0.nii.gz" "${eddydir}/b0_brain.nii.gz" -m -f "${NM_DWI_BET_F_EDDY}"

# --- QC --------------------------------------------------------------------
tmp_eddyqc="${tmpdir}/eddy_quad"
echo "eddy_quad QC report"
if eddy_quad "${eddydir}/dwi" \
  -idx "${topupdir}/index.txt" \
  -par "${topupdir}/acqparams.txt" \
  -m "${eddydir}/b0_brain_mask.nii.gz" \
  -b "${dwidir}/dwi.bval" \
  -o "${tmp_eddyqc}"; then
  [[ -f "${tmp_eddyqc}/qc.pdf" ]] && mv -f "${tmp_eddyqc}/qc.pdf" "${NM_D_QC_DWI}/eddy.pdf"
  [[ -f "${tmp_eddyqc}/qc.json" ]] && mv -f "${tmp_eddyqc}/qc.json" "${NM_D_QC_DWI}/eddy.json"
else
  nm_warn "WARNING: eddy_quad failed; continuing without a QC report (details in the log)"
fi
