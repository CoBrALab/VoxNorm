#!/usr/bin/env python
"""d05_fit_noddi.py — NODDI fit via AMICO, producing VoxNorm's ICVF/ISOVF/OD markers.

Expects <study_path>/<subject>/ to already contain the shell-subsetted
dwi.nii.gz and its mask.nii.gz, matching the bval/bvec passed in.

AMICO reads its rotation matrices from DIPY_HOME. If DIPY_HOME is unset or
empty, it is set to <study_path>/dipy_home. AMICO writes the rotation-matrix
file in place, so parallel runs that share one DIPY_HOME can race: give each
run its own, or create the file before the runs start.

<nthreads> (default 1) sets the threads of AMICO's voxel fit. AMICO's BLAS
threads stay at 1: the fit already runs one voxel per thread, and BLAS
threads on top of it would oversubscribe the cores. The maps do not depend
on the thread count.

Usage: d05_fit_noddi.py <study_path> <subject> <output_path> <bval> <bvec> <shells_csv> [<nthreads>]
"""

import os
import shutil
import sys

# Kernel directions on the half sphere: AMICO's default for generate_kernels.
NDIRS = 500
LMAX = 12

# AMICO output name -> VoxNorm marker name. AMICO renamed these between
# versions (fit_ICVF/fit_OD/fit_ISOVF became fit_NDI/fit_ODI/fit_FWF), so
# accept either spelling rather than pinning a version.
MARKER_CANDIDATES = {
    "noddi_ICVF": ("fit_NDI", "fit_ICVF"),
    "noddi_OD": ("fit_ODI", "fit_OD"),
    "noddi_ISOVF": ("fit_FWF", "fit_ISOVF"),
}


def collect_results(output_path):
    """Rename AMICO's outputs to VoxNorm's marker stubs."""
    available = os.listdir(output_path)

    for marker, candidates in MARKER_CANDIDATES.items():
        found = None
        for candidate in candidates:
            for name in available:
                stem = name.split(".")[0]
                if stem.lower() == candidate.lower():
                    found = name
                    break
            if found:
                break

        if not found:
            raise SystemExit(
                f"Error: could not find an AMICO output for {marker} "
                f"(looked for any of {candidates}). AMICO wrote: {sorted(available)}"
            )

        dest = os.path.join(output_path, marker + ".nii.gz")
        shutil.copyfile(os.path.join(output_path, found), dest)
        print(f"{found} -> {os.path.basename(dest)}")


def main():
    if len(sys.argv) not in (7, 8):
        raise SystemExit(__doc__.strip().splitlines()[-1])

    study_path = sys.argv[1]
    subject = sys.argv[2]
    output_path = sys.argv[3]
    bval = sys.argv[4]
    bvec = sys.argv[5]
    shells = [float(b) for b in sys.argv[6].split(",")]
    nthreads = 1
    if len(sys.argv) == 8:
        try:
            nthreads = int(sys.argv[7])
        except ValueError:
            nthreads = 0
        if nthreads < 1:
            raise SystemExit(f"Error: <nthreads> must be a positive integer, got '{sys.argv[7]}'")

    # DIPY reads DIPY_HOME when it is imported, so set it before importing amico.
    if not os.environ.get("DIPY_HOME"):
        os.environ["DIPY_HOME"] = os.path.join(study_path, "dipy_home")
    os.makedirs(os.environ["DIPY_HOME"], exist_ok=True)
    import amico
    import amico.lut

    os.makedirs(output_path, exist_ok=True)
    scheme = os.path.join(study_path, subject, "amico.scheme")

    print(f"Shells passed to AMICO: {shells}")
    amico.util.fsl2scheme(bval, bvec, schemeFilename=scheme, bStep=shells)

    ae = amico.Evaluation(study_path=study_path, subject=subject, output_path=output_path)
    ae.load_data(
        dwi_filename="dwi.nii.gz",
        scheme_filename="amico.scheme",
        mask_filename="mask.nii.gz",
        b0_thr=10,
    )

    ae.set_model("NODDI")
    ae.set_config("nthreads", nthreads)
    ae.set_config("BLAS_nthreads", 1)

    # generate_kernels reads AMICO's rotation matrices from DIPY_HOME.
    # Compute the one file this run needs.
    amico.lut.precompute_rotation_matrices(LMAX, NDIRS)
    ae.generate_kernels(lmax=LMAX, ndirs=NDIRS)
    ae.load_kernels()
    ae.fit()
    ae.save_results()

    collect_results(output_path)


if __name__ == "__main__":
    main()
