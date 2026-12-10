"""The voxel space of a store: the mask, its affine, and flat index -> grid index.

Flat voxel j is matrix column j of nm_pipeline's matrices and model_<j> of the
training archives. Its grid index comes from the voxel-index table
(templates/UKB/mask_2mm_voxel_index.parquet):
row j of the table is the (i, j, k) of that voxel in the NIfTI mask. The
order is the training's (mask > 0.5 in the training image's storage order),
which does not match a walk of the NIfTI array, so it is read, never
recomputed.
"""

import hashlib

import nibabel as nib
import numpy as np
import pyarrow.parquet as pq

VOXEL_ORDER = ("row j of the voxel-index table: (i, j, k) in the NIfTI mask "
               "(MINC-era column order: mask > 0.5, MINC file order, C order)")


def _sha256(path):
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def load_mask(mask_path, index_path):
    """Return (mask uint8 [grid], affine float64 [4, 4], ijk int32 [n_vox, 3],
    mask sha256, index sha256).

    Fails unless the table covers exactly the voxels with mask > 0.5, each
    once, in column order 0..n_vox-1.
    """
    img = nib.load(mask_path)
    inside = np.asarray(img.dataobj) > 0.5
    table = pq.read_table(index_path)
    n = table.num_rows
    if not np.array_equal(table.column("column").to_numpy(), np.arange(n)):
        raise SystemExit(f"Error: {index_path}: 'column' is not 0..{n - 1} in order")
    ijk = np.stack([table.column(c).to_numpy() for c in ("i", "j", "k")], axis=1)
    ijk = ijk.astype(np.int32)
    if ((ijk < 0) | (ijk >= inside.shape)).any():
        raise SystemExit(f"Error: {index_path} does not fit the grid of {mask_path} "
                         f"{inside.shape}")
    if not inside[tuple(ijk.T)].all() or inside.sum() != n \
            or len(np.unique(ijk, axis=0)) != n:
        raise SystemExit(f"Error: {index_path} does not list exactly the voxels with "
                         f"mask > 0.5 in {mask_path} ({inside.sum()} voxels, {n} rows)")
    return (inside.astype(np.uint8), np.asarray(img.affine, dtype=np.float64), ijk,
            _sha256(mask_path), _sha256(index_path))
