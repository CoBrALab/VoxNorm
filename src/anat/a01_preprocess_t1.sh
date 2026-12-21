#!/usr/bin/env bash
# a01_preprocess_t1.sh — T1 preprocessing
#
#   1. reorient to the standard (MNI-like) axis order   fslreorient2std
#   2. brain mask, no CSF                                SynthStrip --no-csf
#   3. bias field correction inside the mask             N4BiasFieldCorrection
#   4. denoise                                           DenoiseImage -n Rician
#      (steps 1-4 are anat_prepare_t1.sh, shared with d02's synb0 route)
#   5. segmentation on the N4 + denoised T1              SynthSeg --post --qc --vol
#      posteriors summed into GM/WM/CSF probabilities, with the class lists
#      of the UKB training (CSF incl. ventricles; WM incl. cerebellar WM and
#      brainstem)
#   6. intensity normalization, in the mask:
#        ImageMath TruncateImageIntensity 0.005 0.995 (256 bins), then
#        ImageMath RescaleImage 0 100
#   7. affine to MNI ICBM152, QC images only            greedy (nm_greedy_linear)
#
# Usage: a01_preprocess_t1.sh <input_t1.nii[.gz]> <tp_root> [on|off]
#   on (--force): rerun steps 1-4 even if anat_prepare_t1.sh would reuse them
#
# Outputs, in <tp_root>/anat/t1/ unless noted:
#   t1_reorient.nii.gz       input in standard axis order (float)
#   t1_mask_nocsf.nii.gz     SynthStrip --no-csf mask
#   t1_n4.nii.gz             N4-corrected
#   t1_n4_denoise.nii.gz     N4 + denoised (SynthSeg input)
#   t1_prepare.stamp         input and settings of steps 1-4 (anat_prepare_t1.sh)
#   t1_norm.nii.gz           the preprocessed T1: N4 + denoised + normalized
#   t1_norm_mni.nii.gz       t1_norm in MNI space (QC only)
#   t1_mask_mni.nii.gz       mask in MNI space (QC only)
#   ../segmentation/synthseg_labels.nii.gz   SynthSeg labels on the T1 grid
#   ../segmentation/synthseg_prob{GM,WM,CSF}.nii.gz
#   ../segmentation/synthseg_volumes.csv, synthseg_qc.csv
#   ../registration/t1_to_mni_0GenericAffine.mat

set -uo pipefail
set -eE -o functrace
IFS=$'\n\t'

NM_ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${NM_ROOT_DIR}/bin/nm_config.sh"
source "${NM_LIB_DIR}/lib_common.sh"
nm_install_failure_trap

t1=$1
outdir=$2
force=${3:-off}
nm_subject_paths "${outdir}" --create anat

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

nm_setup_env
nthreads=$(nm_nthreads)
export FSLOUTPUTTYPE=NIFTI_GZ

# 1-4. Reorient, SynthStrip --no-csf mask, N4, Rician denoise: shared with
# d02's synb0 route, which may have run them already for this T1. Copies,
# not links: on the host SynthSeg sees only the tmpdir.
bash "${NM_SRC_DIR}/anat/anat_prepare_t1.sh" "${t1}" "${outdir}" "${force}"
for f in t1_reorient t1_mask_nocsf t1_n4 t1_n4_denoise; do
  cp "${NM_D_T1}/${f}.nii.gz" "${tmpdir}/"
done

# 5. SynthSeg, run as for the UKB training (no --robust, no --parc; .nii.gz outputs: uncompressed .nii crashes with a bus error).
nm_synthseg_exec "${tmpdir}" mri_synthseg \
  --i "${tmpdir}/t1_n4_denoise.nii.gz" \
  --o "${tmpdir}/synthseg_native.nii.gz" \
  --post "${tmpdir}/synthseg_post.nii.gz" \
  --vol "${tmpdir}/synthseg_volumes.csv" \
  --qc "${tmpdir}/synthseg_qc.csv" \
  --threads "${nthreads}"

# Sum posteriors into GM/WM/CSF. Channels follow SynthSeg's sorted label
# list (no --parc).
nm_synthseg_exec "${tmpdir}" python3 - \
  "${tmpdir}/synthseg_post.nii.gz" "${tmpdir}/synthseg_native_prob" <<'EOF'
import sys
import nibabel as nib
import numpy as np

post = nib.load(sys.argv[1])
data = post.get_fdata(dtype=np.float32)
labels = [0, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 24, 26, 28,
          41, 42, 43, 44, 46, 47, 49, 50, 51, 52, 53, 54, 58, 60]
assert data.shape[-1] == len(labels), f"{data.shape[-1]} posterior channels, expected {len(labels)}"
classes = {
    "GM":  [3, 42, 8, 47, 10, 49, 11, 50, 12, 51, 13, 52, 17, 53, 18, 54, 26, 58, 28, 60],
    "WM":  [2, 41, 7, 46, 16],  # incl. cerebellar WM and brainstem
    "CSF": [4, 43, 5, 44, 14, 15, 24],
}
for name, labs in classes.items():
    idx = [labels.index(l) for l in labs]
    out = nib.Nifti1Image(data[..., idx].sum(axis=-1), post.affine)
    nib.save(out, f"{sys.argv[2]}{name}.nii.gz")
EOF

# SynthSeg works at 1 mm in its own grid; bring everything onto the T1 grid
# (an exact copy when the T1 already is 1 mm).
antsApplyTransforms -d 3 -n GenericLabel -r "${tmpdir}/t1_reorient.nii.gz" -t identity \
  -i "${tmpdir}/synthseg_native.nii.gz" -o "${tmpdir}/synthseg_labels.nii.gz"
for c in GM WM CSF; do
  antsApplyTransforms -d 3 -n Linear -r "${tmpdir}/t1_reorient.nii.gz" -t identity \
    -i "${tmpdir}/synthseg_native_prob${c}.nii.gz" -o "${tmpdir}/synthseg_prob${c}.nii.gz"
done

# 6. Intensity normalization (quantiles from the brain mask).
ImageMath 3 "${tmpdir}/t1_norm.nii.gz" TruncateImageIntensity "${tmpdir}/t1_n4_denoise.nii.gz" \
  0.005 0.995 256 "${tmpdir}/t1_mask_nocsf.nii.gz"
ImageMath 3 "${tmpdir}/t1_norm.nii.gz" RescaleImage "${tmpdir}/t1_norm.nii.gz" 0 100

# 7. Affine to MNI, QC only. Greedy, local NCC 4x4x4 as in a03, started from
# the centres of mass of the two brain masks.
nm_greedy_linear "${tmpdir}/t1_to_mni_" 12 "NCC 4x4x4" "${NM_MNI_MASK}" \
  "${tmpdir}/t1_mask_nocsf.nii.gz" "${NM_MNI_T1}" "${tmpdir}/t1_norm.nii.gz"
antsApplyTransforms -d 3 -i "${tmpdir}/t1_norm.nii.gz" -r "${NM_MNI_T1}" \
  -o "${tmpdir}/t1_norm_mni.nii.gz" -t "${tmpdir}/t1_to_mni_0GenericAffine.mat"
antsApplyTransforms -d 3 -n GenericLabel -i "${tmpdir}/t1_mask_nocsf.nii.gz" -r "${NM_MNI_T1}" \
  -o "${tmpdir}/t1_mask_mni.nii.gz" -t "${tmpdir}/t1_to_mni_0GenericAffine.mat"

for f in t1_norm t1_norm_mni t1_mask_mni; do
  cp "${tmpdir}/${f}.nii.gz" "${NM_D_T1}/"
done
for f in synthseg_labels.nii.gz synthseg_probGM.nii.gz synthseg_probWM.nii.gz \
         synthseg_probCSF.nii.gz synthseg_volumes.csv synthseg_qc.csv; do
  cp "${tmpdir}/${f}" "${NM_D_SEG}/"
done
cp "${tmpdir}/t1_to_mni_0GenericAffine.mat" "${NM_D_REG}/"
