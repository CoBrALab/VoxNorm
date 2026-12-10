"""n02_zscore_volumes.py -- turn one marker's whole-brain z-score matrix back
into per-subject NIfTI volumes in UKB 2 mm space.

The inverse of m03_build_matrices.py: that script sampled each subject's
maps_UKB_*.nii.gz at the voxels of the voxel-index table to make a matrix
row, and this one scatters a matrix row back into those same voxels. The
index MUST therefore be the table the matrices were built with
(NM_MASK_2MM_VOXEL_INDEX): column C<j> of the matrix is the voxel at row j
of that table, and nothing else in the matrix records which.

Called by src/normative/n02_zscore_volumes.sh, once per marker.

Usage:
  n02_zscore_volumes.py --matrix Z.parquet --ids ids.txt --voxel-index INDEX.parquet
                        --like LIKE.nii.gz --marker NAME --outdir-map MAP.tsv
                        [--n-jobs N]

--matrix: one row per scan, one float32 column per voxel of the index
  (C0..C{n-1}), NaN where the voxel was not modelled (n01's zscore or
  zscoreOOF matrix).
--ids: headerless, tab-separated (id, timepoint), the matrix's row order.
--voxel-index: columns column, i, j, k: 0-based voxel indices in the grid of
  --like (templates/UKB/mask_2mm_voxel_index.parquet).
--like: the output grid and header (NM_MASK_2MM_DIL2, the grid the index
  was built on).
--outdir-map: headerless, tab-separated (id, timepoint, outdir), one row per
  scan in the manifest. Matched to --ids by (id, timepoint), not by row
  position: a scan in --ids but not in the map is skipped with a warning
  and counted.

Output: <outdir>/nm_zscore_<marker>_UKB.nii.gz (float32), one per matched
scan, always rewritten. Each is written under a temporary name and renamed
when complete.

The matrix is read one row group (1,000 scans) at a time, and the volumes
are compressed and written in --n-jobs processes.
"""

import argparse
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import multiprocessing

import numpy as np
import pyarrow.parquet as pq

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HERE, "..", "lib"))
from nm_matrix import READ_STEP  # noqa: E402

# A z of +/-1e6 at one degenerate voxel makes every viewer autoscale to
# uselessness, and nothing downstream tells 100 from 1000 sigma anyway.
Z_CLIP = 100.0

# Set in each writer process by _init_writer.
_GRID = {}


def read_index(index_path, shape):
    """The flat (C-order) position in `shape` of each matrix column."""
    tbl = pq.read_table(index_path, columns=["column", "i", "j", "k"])
    col = tbl.column("column").to_numpy()
    if not np.array_equal(col, np.arange(len(col))):
        raise SystemExit(f"Error: {index_path}: 'column' is not 0..{len(col) - 1} in order")
    ijk = [tbl.column(c).to_numpy().astype(np.int64) for c in ("i", "j", "k")]
    if any((a < 0).any() or (a >= n).any() for a, n in zip(ijk, shape)):
        raise SystemExit(f"Error: {index_path} does not fit the grid of the --like image "
                         f"({'x'.join(map(str, shape))})")
    return np.ravel_multi_index(ijk, shape)


def read_pairs(path, n_fields):
    """Headerless tab-separated rows, as tuples of strings."""
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line:
                rows.append(tuple(line.split("\t")[:n_fields]))
    return rows


def row_groups(path):
    """Yield the matrix one row group at a time, as row-major float32 blocks.

    Each block is filled READ_STEP columns at a time, so the Arrow table of a
    whole row group is never held next to the block.
    """
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names
    for g in range(pf.metadata.num_row_groups):
        block = np.empty((pf.metadata.row_group(g).num_rows, len(names)), dtype=np.float32)
        for c0 in range(0, len(names), READ_STEP):
            tbl = pf.read_row_group(g, columns=names[c0:c0 + READ_STEP])
            for j, col in enumerate(tbl.columns):
                block[:, c0 + j] = col.to_numpy()
            del tbl
        yield block


def _init_writer(like_path, flat):
    import nibabel as nib

    like = nib.load(like_path)
    _GRID["affine"] = like.affine
    _GRID["header"] = like.header.copy()
    _GRID["shape"] = like.shape[:3]
    _GRID["flat"] = flat


def write_volume(values, out_path):
    """Scatter one matrix row into the grid and write it as float32 NIfTI."""
    import nibabel as nib

    vals = np.clip(values, -Z_CLIP, Z_CLIP)
    # NaN means "not modelled here". It becomes 0, the same as the
    # out-of-mask background, so the volume opens cleanly in any viewer;
    # qc/normative/stats_<marker>.tsv reports how many voxels that is.
    vals[np.isnan(vals)] = 0
    vol = np.zeros(int(np.prod(_GRID["shape"])), dtype=np.float32)
    vol[_GRID["flat"]] = vals
    img = nib.Nifti1Image(vol.reshape(_GRID["shape"]), _GRID["affine"], header=_GRID["header"])
    img.set_data_dtype(np.float32)
    # The display window, as RNifti (the earlier R writer) set it, and 1 in
    # the unused dimensions.
    img.header["cal_min"], img.header["cal_max"] = vol.min(), vol.max()
    img.header["dim"][4:] = 1
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    tmp = out_path[:-len(".nii.gz")] + ".part.nii.gz"
    nib.save(img, tmp)
    os.replace(tmp, out_path)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--matrix", required=True)
    p.add_argument("--ids", required=True)
    p.add_argument("--voxel-index", required=True)
    p.add_argument("--like", required=True)
    p.add_argument("--marker", required=True)
    p.add_argument("--outdir-map", required=True)
    p.add_argument("--n-jobs", type=int, default=1)
    args = p.parse_args(argv)
    marker = args.marker

    import nibabel as nib

    shape = nib.load(args.like).shape[:3]
    flat = read_index(args.voxel_index, shape)
    ids = read_pairs(args.ids, 2)
    meta = pq.ParquetFile(args.matrix).metadata
    if meta.num_rows != len(ids):
        raise SystemExit(f"Error: the z-score matrix has {meta.num_rows} rows but the ids "
                         f"file has {len(ids)}")
    if meta.num_columns != len(flat):
        raise SystemExit(f"Error: the z-score matrix has {meta.num_columns} columns but "
                         f"{args.voxel_index} has {len(flat)} voxels. The matrix must have "
                         "been built with this same voxel index.")
    outdir_of = {(r[0], r[1]): r[2] for r in read_pairs(args.outdir_map, 3)}

    print(f"[{marker}] {len(ids)} subjects x {len(flat)} voxels", flush=True)
    t0 = time.perf_counter()
    n_jobs = max(1, args.n_jobs)
    n_skipped = n_written = 0
    next_report = 0.1
    pending = set()
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(n_jobs, mp_context=ctx, initializer=_init_writer,
                             initargs=(args.like, flat)) as pool:
        row = 0
        for block in row_groups(args.matrix):
            for r in range(block.shape[0]):
                key = ids[row]
                row += 1
                outdir = outdir_of.get(key)
                if outdir is None:
                    print(f"[{marker}] WARNING: {key[0]}/{key[1]} not in outdir map -- "
                          "skipping", flush=True)
                    n_skipped += 1
                    continue
                # At most two volumes per process in flight: each is ~1 MB
                # pickled, and the next row group is read meanwhile.
                while len(pending) >= 2 * n_jobs:
                    done, pending = wait(pending, return_when=FIRST_COMPLETED)
                    for f in done:
                        f.result()
                        n_written += 1
                out_path = os.path.join(outdir, f"nm_zscore_{marker}_UKB.nii.gz")
                pending.add(pool.submit(write_volume, block[r], out_path))
                if row / len(ids) >= next_report:
                    print(f"[{marker}]   {row}/{len(ids)}", flush=True)
                    next_report += 0.1
            del block
        for f in pending:
            f.result()
            n_written += 1
    print(f"[{marker}] done: {n_written} volumes in {time.perf_counter() - t0:.1f}s "
          f"({n_skipped} skipped, not in outdir map)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
