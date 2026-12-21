#!/usr/bin/env bash
# anat_prepare_t1.sh — the first four steps of the T1 preprocessing, shared by
# a01 (step 1) and d02's synb0 route (step 0):
#
#   1. reorient to the standard (MNI-like) axis order   fslreorient2std
#   2. brain mask, no CSF                                SynthStrip --no-csf
#   3. bias field correction inside the mask             N4BiasFieldCorrection
#   4. denoise                                           DenoiseImage -n Rician
#
# Usage: anat_prepare_t1.sh <input_t1.nii[.gz]> <tp_root> [on|off]
#   on (the caller's --force): run the four steps even if the stamp matches
#
# Outputs, in <tp_root>/anat/t1/:
#   t1_reorient.nii.gz       input in standard axis order (float)
#   t1_mask_nocsf.nii.gz     SynthStrip --no-csf mask
#   t1_n4.nii.gz             N4-corrected
#   t1_n4_denoise.nii.gz     N4 + denoised
#   t1_prepare.stamp         the input's SHA-256 and these steps' settings
#
# Whichever step runs first writes the files; the other reuses them when the
# stamp matches its input and the settings below. Any other input, or a
# change to the settings, runs the four steps again, as does the caller's
# --force.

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
# Only anat/t1/: step 0 runs this too, and leaves the rest of anat/ to step 1.
nm_subject_paths "${outdir}"
mkdir -p "${NM_D_T1}"

nm_setup_env
nthreads=$(nm_nthreads)
export FSLOUTPUTTYPE=NIFTI_GZ

# The settings line changes whenever a step below changes.
settings="t1_prepare v1: fslreorient2std; synthstrip --no-csf; N4 -s 4 -b [200] -c [50x50x50x50,1e-7]; DenoiseImage -n Rician"
stamp="${NM_D_T1}/t1_prepare.stamp"
want=$(printf '%s\n%s\n' "$(sha256sum -- "${t1}" | cut -d' ' -f1)" "${settings}")

outputs=(t1_reorient t1_mask_nocsf t1_n4 t1_n4_denoise)
if [[ "${force}" != on && -f "${stamp}" && "$(cat "${stamp}")" == "${want}" ]]; then
  reuse=yes
  for f in "${outputs[@]}"; do
    [[ -f "${NM_D_T1}/${f}.nii.gz" ]] || reuse=no
  done
  if [[ "${reuse}" == yes ]]; then
    echo "T1 preparation: reusing $(nm_rel "${NM_D_T1}") (same input and settings)"
    exit 0
  fi
fi
rm -f "${stamp}"

tmpdir=$(mktemp -d -p "${NM_TMPDIR_ROOT}")
trap 'rm -rf "${tmpdir}"' EXIT

# 1. Reorient (axis permutation/flip only, no resampling), as float. FSL
# reads a link in the tmpdir, not the input itself (see nm_fsl_input).
fslreorient2std "$(nm_fsl_input "${t1}" "${tmpdir}" t1_input)" "${tmpdir}/t1_reorient_in.nii.gz"
ImageMath 3 "${tmpdir}/t1_reorient.nii.gz" m "${tmpdir}/t1_reorient_in.nii.gz" 1

# 2. Brain mask. --no-csf at the default 1 mm border: the combination
# that held up in a parameter test (negative borders with --no-csf
# punched holes in cortex).
synthstrip -i "${tmpdir}/t1_reorient.nii.gz" -m "${tmpdir}/t1_mask_nocsf.nii.gz" \
  --no-csf -t "${nthreads}"

# 3. N4 inside the mask; the field is applied to the whole image.
N4BiasFieldCorrection -d 3 -i "${tmpdir}/t1_reorient.nii.gz" -x "${tmpdir}/t1_mask_nocsf.nii.gz" \
  -s 4 -b "[200]" -c "[50x50x50x50,1e-7]" -o "${tmpdir}/t1_n4.nii.gz"

# 4. Denoise. T1 magnitude images are Rician.
DenoiseImage -d 3 -n Rician -i "${tmpdir}/t1_n4.nii.gz" -o "${tmpdir}/t1_n4_denoise.nii.gz"

for f in "${outputs[@]}"; do
  cp "${tmpdir}/${f}.nii.gz" "${NM_D_T1}/"
done
# The stamp last: an interrupted run is never reused.
printf '%s\n' "${want}" > "${stamp}"
