"""Image statistics for the shell stages and QC. One subcommand per
primitive; prints one number (griddiff: three, space-separated).

  count <img>                         voxels with value > 0.5
  volume_cc <img>                     that count x voxel volume, in cc
  dice <a> <b>                        Dice of (a > 0.5) and (b > 0.5), same grid
  stat <img> <mean|stddev|min|max|sum|median|pNN> [mask]
                                      over all voxels, or where mask > 0.5
  det <affine.mat|.txt>               determinant of the 3x3 part of an ITK
                                      affine (fixed -> moving, as ANTs writes it)
  logdet <affine>                     natural log of that (the base of
                                      CreateJacobianDeterminantImage's log maps)
  griddiff <a> <b>                    how far apart two images' voxel grids are:
                                      the largest difference in the affines'
                                      translations (mm), in their axes' direction
                                      cosines, and in their voxel sizes (mm).
                                      Fails if their dimensions differ

Exits 1 with a message on stderr if a number cannot be produced.
Usage: python -I nm_imgstat.py <subcommand> <args...>
"""

import sys

import numpy as np


def _img(path):
    import nibabel as nib
    img = nib.load(path)
    return img, np.asarray(img.dataobj, dtype=np.float64)


def _voxel_cc(img):
    return abs(np.linalg.det(img.affine[:3, :3])) / 1000.0


def _affine(path):
    if path.endswith(".txt") or path.endswith(".tfm"):
        for line in open(path):
            if line.startswith("Parameters:"):
                p = np.array(line.split()[1:], dtype=np.float64)
                return p[:9].reshape(3, 3)
        raise ValueError(f"no Parameters line in {path}")
    from scipy.io import loadmat
    m = loadmat(path)
    key = next(k for k in m if not k.startswith("__") and k != "fixed")
    return np.asarray(m[key], dtype=np.float64).ravel()[:9].reshape(3, 3)


def main(argv):
    cmd, args = argv[0], argv[1:]
    if cmd == "count":
        _, x = _img(args[0])
        return int((x > 0.5).sum())
    if cmd == "volume_cc":
        img, x = _img(args[0])
        return f"{(x > 0.5).sum() * _voxel_cc(img):.1f}"
    if cmd == "dice":
        _, a = _img(args[0])
        _, b = _img(args[1])
        if a.shape != b.shape:
            raise ValueError(f"grids differ: {a.shape} vs {b.shape}")
        a, b = a > 0.5, b > 0.5
        n = a.sum() + b.sum()
        if n == 0:
            raise ValueError("both masks empty")
        return f"{2 * (a & b).sum() / n:.4f}"
    if cmd == "stat":
        _, x = _img(args[0])
        what = args[1].lstrip("-")
        if len(args) > 2 and args[2]:
            _, m = _img(args[2])
            x = x[m > 0.5]
        x = x.ravel()
        if x.size == 0:
            raise ValueError("no voxels")
        if what.startswith("p") and what[1:].replace(".", "").isdigit():
            return repr(float(np.percentile(x, float(what[1:]))))
        f = {"mean": np.mean, "stddev": np.std, "min": np.min, "max": np.max,
             "sum": np.sum, "median": np.median}[what]
        return repr(float(f(x)))
    if cmd in ("det", "logdet"):
        d = float(np.linalg.det(_affine(args[0])))
        if cmd == "det":
            return repr(d)
        if not d > 0:
            raise ValueError(f"determinant {d} is not positive")
        return repr(float(np.log(d)))
    if cmd == "griddiff":
        import nibabel as nib
        a, b = nib.load(args[0]), nib.load(args[1])
        if a.shape[:3] != b.shape[:3]:
            raise ValueError(f"dimensions differ: {a.shape[:3]} vs {b.shape[:3]}")
        sa, sb = (np.linalg.norm(x.affine[:3, :3], axis=0) for x in (a, b))
        offset = np.abs(a.affine[:3, 3] - b.affine[:3, 3]).max()
        direction = np.abs(a.affine[:3, :3] / sa - b.affine[:3, :3] / sb).max()
        # Full precision: the caller compares these with tolerances.
        return " ".join(repr(float(x)) for x in (offset, direction, np.abs(sa - sb).max()))
    raise ValueError(f"unknown subcommand {cmd}")


if __name__ == "__main__":
    try:
        print(main(sys.argv[1:]))
    except Exception as e:  # one line on stderr, exit 1: shell callers test $?
        sys.exit(f"nm_imgstat.py {' '.join(sys.argv[1:])}: {e}")
