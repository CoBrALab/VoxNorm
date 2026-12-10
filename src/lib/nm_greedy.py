"""Helpers for Greedy registration (nm_greedy_register, src/lib/lib_common.sh).

  com_init <fixed_mask> <moving_mask> <out.mat>
      Writes a Greedy -ia matrix (RAS, fixed -> moving) that is a pure
      translation aligning the centres of mass of the two masks (> 0.5).
  ras2itk <greedy.mat> <out.txt>
      Converts a Greedy affine (4x4 RAS matrix, fixed -> moving) to an ITK
      AffineTransform text file (LPS, fixed -> moving), the form ANTs reads.
      ConvertTransformFile then writes the binary .mat that later stages use.
  pad_to <reference> <in> <out>
      Greedy 1.3.0-alpha aborts ("Requested region is (at least partially)
      outside the largest possible region") when a moving mask (-mm) is
      smaller than the fixed image along any voxel axis. If <in> is smaller
      than <reference> along an axis, zero-pads it there, half on each side,
      keeping every voxel's world position, and writes <out>. Prints the path
      to use: <out> if it padded, <in> unchanged otherwise.

Usage: python -I nm_greedy.py <subcommand> <args...>
"""

import sys

import numpy as np

# RAS <-> LPS: flip x and y.
_FLIP = np.diag([-1.0, -1.0, 1.0, 1.0])


def _com(path):
    import nibabel as nib
    img = nib.load(path)
    ijk = np.argwhere(np.asarray(img.dataobj) > 0.5)
    if ijk.size == 0:
        raise ValueError(f"empty mask: {path}")
    return img.affine[:3, :3] @ ijk.mean(0) + img.affine[:3, 3]


def com_init(fixed_mask, moving_mask, out):
    m = np.eye(4)
    m[:3, 3] = _com(moving_mask) - _com(fixed_mask)
    np.savetxt(out, m, fmt="%.8f")


def ras2itk(greedy_mat, out):
    m = np.loadtxt(greedy_mat)
    if m.shape != (4, 4):
        raise ValueError(f"{greedy_mat} is not a 4x4 matrix")
    lps = _FLIP @ m @ _FLIP
    params = list(lps[:3, :3].ravel()) + list(lps[:3, 3])
    with open(out, "w") as f:
        f.write("#Insight Transform File V1.0\n#Transform 0\n")
        f.write("Transform: AffineTransform_double_3_3\n")
        f.write("Parameters: " + " ".join(f"{p:.10g}" for p in params) + "\n")
        f.write("FixedParameters: 0 0 0\n")


def pad_to(reference, path_in, path_out):
    import nibabel as nib
    ref_shape = nib.load(reference).shape[:3]
    img = nib.load(path_in)
    short = [max(r - s, 0) for r, s in zip(ref_shape, img.shape[:3])]
    if not any(short):
        print(path_in)
        return
    before = [s // 2 for s in short]
    widths = [(b, s - b) for b, s in zip(before, short)]
    widths += [(0, 0)] * (img.ndim - 3)
    data = np.pad(np.asanyarray(img.dataobj), widths)
    affine = img.affine.copy()
    affine[:3, 3] -= affine[:3, :3] @ np.array(before, dtype=float)
    out = nib.Nifti1Image(data, affine, img.header.copy())
    out.set_qform(affine, int(img.header["qform_code"]) or 1)
    out.set_sform(affine, int(img.header["sform_code"]) or 1)
    nib.save(out, path_out)
    print(path_out)


def main(argv):
    cmd, args = argv[0], argv[1:]
    if cmd == "com_init":
        com_init(*args)
    elif cmd == "ras2itk":
        ras2itk(*args)
    elif cmd == "pad_to":
        pad_to(*args)
    else:
        raise ValueError(f"unknown subcommand '{cmd}'")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Exception as e:  # one line on stderr, like nm_imgstat.py
        sys.exit(f"nm_greedy.py {' '.join(sys.argv[1:])}: {e}")
