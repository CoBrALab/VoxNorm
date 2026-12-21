#!/usr/bin/env bash
# d05_fit_noddi.sh — NODDI fit, producing VoxNorm's ICVF/ISOVF/OD markers.
#
# It fits the b0s plus the shells UK Biobank's NODDI used: for each b-value
# in NM_DWI_NODDI_SHELLS (default 1000,2000), the detected shell nearest
# to it. Other shells are left out, so a richer scheme (e.g. HYDI with
# b=3250/5000) gives maps comparable to UKB's. Under-sampled shells are never
# chosen: acquisition schemes often carry a handful of volumes at some
# intermediate b-value as motion references (e.g. six at b=500); too few directions to constrain a compartment model, and AMICO will
# fit them anyway.
#
# Usage: d05_fit_noddi.sh <tp_root> <min_shell_dirs> <nthreads> [<noddi_shells_csv>]
#
# <nthreads> sets the threads of AMICO's voxel fit; the maps are the same at
# any count. <noddi_shells_csv> overrides the automatic selection entirely.
# Requires d01-d03 to have run against the same <tp_root>.
#
# Outputs (written into dwi/noddi/, per src/lib/lib_paths.sh --
# AMICO's own raw output directory, one copy, no second root-level copy):
#   noddi_ICVF.nii.gz   - intra-cellular volume fraction (AMICO's fit_NDI)
#   noddi_ISOVF.nii.gz  - isotropic volume fraction     (AMICO's fit_FWF)
#   noddi_OD.nii.gz     - orientation dispersion        (AMICO's fit_ODI)
#   qc/dwi/noddi.png - ICVF, ISOVF and OD montage, one row each
#                         (lib_dwi.sh's nm_dwi_qc_montage)

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
source "${NM_LIB_DIR}/lib_dwi.sh"
nm_install_failure_trap

outdir=$1
min_shell_dirs=$2
nthreads=$3
noddi_shells=${4:-}
nm_subject_paths "${outdir}" --create dwi
dwidir="${NM_D_DWI}"
eddydir="${NM_D_EDDY}"
noddidir="${NM_D_NODDI}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
# Validates <nthreads> and sets OMP_NUM_THREADS from it, so the BLAS pools
# outside AMICO's fit match the requested count on a standalone run too.
nm_set_nthreads "${nthreads}" || exit 1
nm_require_outputs d05 \
  "${eddydir}/dwi.nii.gz" \
  "${eddydir}/dwi.eddy_rotated_bvecs" \
  "${dwidir}/dwi.bval" \
  "${dwidir}/shells.txt" \
  "${eddydir}/b0_brain_mask.nii.gz"

# --- Choose shells ---------------------------------------------------------

if [[ -n "${noddi_shells}" ]]; then
  nm_msg "Fitting NODDI on explicitly requested shells: ${noddi_shells}"
else
  noddi_shells=$(nm_dwi_select_noddi_shells "${dwidir}/shells.txt" "${NM_DWI_NODDI_SHELLS}" \
    "${min_shell_dirs}" "${NM_DWI_B0_THRESHOLD}" 2> "${tmpdir}/shell_notes.txt")
  mapfile -t shell_notes < "${tmpdir}/shell_notes.txt"
  ((${#shell_notes[@]} == 0)) || nm_msg "${shell_notes[@]}"
  nm_msg "Fitting NODDI on detected shells nearest b=${NM_DWI_NODDI_SHELLS}: ${noddi_shells}"
fi

n_shells=$(awk -F, '{ print NF }' <<< "${noddi_shells}")
if ((n_shells < 2)); then
  mapfile -t shell_lines < <(sed 's/^/    /' "${dwidir}/shells.txt")
  nm_warn "WARNING: NODDI needs at least one diffusion-weighted shell alongside the b0s;" \
    "  none near b=${NM_DWI_NODDI_SHELLS} has enough directions -- skipping NODDI for this subject." \
    "  selected shells: ${noddi_shells}" \
    "  detected shells (b, n directions):" "${shell_lines[@]}" \
    "  Lower --min-shell-dirs or set --noddi-shells explicitly if this is unwanted." \
    "  (recorded as a WARN QC row by nm_qc_checks_d05, lib_qc.sh)"
  exit 0
fi

# --- Subset the corrected data ---------------------------------------------
#
# Same helpers d04 uses, and the same rotated bvecs — eddy realigned every
# volume, so the input directions no longer describe the corrected data.
subject="noddi_fit"
mkdir -p "${tmpdir}/${subject}"

vols=$(nm_dwi_vol_indices "${dwidir}/dwi.bval" "${noddi_shells}" "${NM_DWI_SHELL_TOLERANCE}")

fslselectvols -i "${eddydir}/dwi.nii.gz" -o "${tmpdir}/${subject}/dwi.nii.gz" --vols="${vols}"
nm_dwi_subset_gradients \
  "${dwidir}/dwi.bval" \
  "${eddydir}/dwi.eddy_rotated_bvecs" \
  "${vols}" \
  "${tmpdir}/${subject}/for_noddi"
cp -f "${eddydir}/b0_brain_mask.nii.gz" "${tmpdir}/${subject}/mask.nii.gz"

# --- Fit -------------------------------------------------------------------

nm_activate_venv dwi

# AMICO keeps its rotation matrices in DIPY_HOME (default ~/.dipy), which is
# empty in a container or a fresh account. d05_fit_noddi.py writes them here.
export DIPY_HOME="${tmpdir}/dipy_home"
mkdir -p "${DIPY_HOME}"

"${NM_PYTHON}" "${NM_SRC_DIR}/dwi/d05_fit_noddi.py" \
  "${tmpdir}" \
  "${subject}" \
  "${tmpdir}/noddi_out" \
  "${tmpdir}/${subject}/for_noddi.bval" \
  "${tmpdir}/${subject}/for_noddi.bvec" \
  "${noddi_shells}" \
  "${nthreads}"

rm -rf "${noddidir}"
mkdir -p "${noddidir}"
cp -f "${tmpdir}/noddi_out"/* "${noddidir}/"

# --- QC montage --------------------------------------------------------------

nm_dwi_qc_montage "${outdir}" noddi \
  ICVF="${noddidir}/noddi_ICVF.nii.gz" \
  ISOVF="${noddidir}/noddi_ISOVF.nii.gz" \
  OD="${noddidir}/noddi_OD.nii.gz"
