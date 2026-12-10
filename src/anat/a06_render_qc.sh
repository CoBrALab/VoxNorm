#!/usr/bin/env bash
# a06_render_qc.sh — the anatomical QC images, one row per image, in the same
# layout as the DWI QC images (src/lib/qc_montage.py, via a06_render_qc.py).
#
# Usage: a06_render_qc.sh <tp_root> [qc_out_dir]
#
# Requires a01 (T1, SynthSeg) and a05 (UKB-space maps, including the 1 mm
# ones) to have run against <tp_root>. qc_out_dir defaults to
# <tp_root>/qc/anat/; point it elsewhere to try the images out without
# touching the subject's QC folder.
#
# Outputs (in qc_out_dir):
#   anat_native.png  MNI-linear space (a01's QC affine to MNI ICBM152), slices
#                    placed from the MNI brain mask:
#                    T1 / brain mask / SynthSeg labels
#   ukb_anat.png     1 mm UKB space, slices placed from the UKB brain mask:
#                    template and T1, both with the template's
#                    brain-surface and ventricle outline / SynthSeg labels /
#                    CSF probability
#   ukb_dwi.png      2 mm UKB space, slices placed from Mask_2mm:
#                    FA template and FA, both with the template's
#                    white-matter outline / MD, ICVF, ISOVF, OD (whichever
#                    exist). Masked as steps 2-4 read them: zero outside
#                    Mask_2mm_dil2, and ISOVF also zero where FA is 0. Not
#                    written without an FA map (--t1-only).
# The template outlines come from SynthSeg labels of the UKB T1 template
# (NM_UKB_SYNTHSEG_LABELS).

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

outdir=$1
nm_subject_paths "${outdir}" --create anat
qcdir=${2:-${NM_D_QC_ANAT}}
mkdir -p "${qcdir}"

t1_to_mni="${NM_D_REG}/t1_to_mni_0GenericAffine.mat"
ukb="${NM_D_UKB}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env

# <tp_root> is <OUT>/<ID>/<TIMEPOINT> (lib_paths.sh).
subject="$(basename "$(dirname "${outdir%/}")") / $(basename "${outdir%/}")"

# SynthSeg labels into MNI-linear space (a01 already wrote the T1 and the
# brain mask there).
antsApplyTransforms -d 3 -n GenericLabel -i "${NM_D_SEG}/synthseg_labels.nii.gz" -r "${NM_MNI_T1}" \
  -o "${tmpdir}/synthseg_mni.nii.gz" -t "${t1_to_mni}"

nm_activate_venv dwi
render() { "${NM_PYTHON}" "${NM_SRC_DIR}/anat/a06_render_qc.py" "$@"; }

# --- anat_native.png
t1_mni="${NM_D_T1}/t1_norm_mni.nii.gz"
render --out "${qcdir}/anat_native.png" --mask "${NM_MNI_MASK}" \
  --title "${subject} -- anat, MNI-linear space" \
  --row image T1 "${t1_mni}" \
  --row mask "Brain mask" "${t1_mni}" "${NM_D_T1}/t1_mask_mni.nii.gz" \
  --row label SynthSeg "${t1_mni}" "${tmpdir}/synthseg_mni.nii.gz"

# --- ukb_anat.png: 1 mm UKB space. The template's brain surface and
# ventricles go over the template itself, as the reference, and over the
# subject's T1: the registration check.
render --out "${qcdir}/ukb_anat.png" --mask "${NM_UKB_MASK}" \
  --title "${subject} -- anat, UKB space, 1 mm" \
  --row contour Template "${NM_UKB_T1}" "${NM_UKB_SYNTHSEG_LABELS}" \
  --row contour T1 "${ukb}/maps_UKB_t1_1mm.nii.gz" "${NM_UKB_SYNTHSEG_LABELS}" \
  --row label SynthSeg "${ukb}/maps_UKB_t1_1mm.nii.gz" "${ukb}/maps_UKB_label_1mm.nii.gz" \
  --row prob "CSF prob" "${ukb}/maps_UKB_probCSF_1mm.nii.gz"

# --- ukb_dwi.png: 2 mm UKB space, the DWI markers as steps 2-4 read them:
# only the voxels of Mask_2mm_dil2 (--analysis-mask), and ISOVF zeroed where
# FA is 0, as m03_build_matrices.py does.
if [[ -f "${ukb}/maps_UKB_dti_FA.nii.gz" ]]; then
  # The FA template and the template labels are 1 mm only; put them on the
  # markers' 2 mm grid. The template's white-matter outline goes on the
  # template and the subject's FA: the white-matter alignment check.
  antsApplyTransforms -d 3 -i "${NM_UKB_FA}" -r "${NM_UKB_T1_2MM}" -t identity \
    -o "${tmpdir}/fa_template_2mm.nii.gz"
  antsApplyTransforms -d 3 -n GenericLabel -i "${NM_UKB_SYNTHSEG_LABELS}" -r "${NM_UKB_T1_2MM}" \
    -t identity -o "${tmpdir}/labels_2mm.nii.gz"
  rows=(--row marker_wm "FA template" "${tmpdir}/fa_template_2mm.nii.gz" "${tmpdir}/labels_2mm.nii.gz"
        --row marker_wm FA "${ukb}/maps_UKB_dti_FA.nii.gz" "${tmpdir}/labels_2mm.nii.gz")
  for pair in MD:dti_MD ICVF:noddi_ICVF ISOVF:noddi_ISOVF OD:noddi_OD; do
    f="${ukb}/maps_UKB_${pair#*:}.nii.gz"
    [[ -f "${f}" ]] || continue
    if [[ "${pair%%:*}" == ISOVF ]]; then
      rows+=(--row marker_fov ISOVF "${f}" "${ukb}/maps_UKB_dti_FA.nii.gz")
    else
      rows+=(--row marker "${pair%%:*}" "${f}")
    fi
  done
  render --out "${qcdir}/ukb_dwi.png" --mask "${NM_MASK_2MM}" --analysis-mask "${NM_MASK_2MM_DIL2}" \
    --title "${subject} -- DWI, UKB space, 2 mm" "${rows[@]}"
fi
