"""n01_matrix_io.py -- step 4's wide voxel matrices, in and out of files.

Used by n01_transfer_models.py, which runs read_to_file and write_from_tasks
in a small process pool (one matrix per process): the marker matrix and the
two tissue matrices are read at the same time, and the output matrices are
written at the same time. Each is a Python loop over ~300k columns, so
threads would not help.

  * read_to_file puts a matrix into a column-major .npy file, which n01
    memory-maps: a range of voxels is then one contiguous block of the
    file, and the voxel workers map the same pages instead of copies.
  * save_task writes one joblib task's outputs to a file of its own.
    Many processes writing into one shared memory-mapped file is slow on a
    file system that is not tmpfs (a compute node's /tmp, say); one plain
    write per task is not.
  * write_from_tasks puts the task files together into one output matrix,
    and can return each row's z statistics for the QC report on the way.

The module imports only numpy, pyarrow and nm_matrix: a spawned process
starts in about a second.
"""

import os
import sys

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

_HERE = os.path.dirname(os.path.abspath(__file__))
if os.path.join(_HERE, "..", "lib") not in sys.path:
    sys.path.insert(0, os.path.join(_HERE, "..", "lib"))
import nm_matrix  # noqa: E402


def new_mapped(path, shape, dtype):
    """A new column-major .npy file at `path`, memory-mapped for writing."""
    return np.lib.format.open_memmap(path, mode="w+", dtype=dtype, shape=shape,
                                     fortran_order=True)


def read_to_file(path, out_path, dtype=None, rows=None, col_range=None):
    """nm_matrix.read_voxel_parquet, into a column-major .npy at out_path.

    Returns out_path. The caller maps the file (np.load(mmap_mode="r")).
    """
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names if col_range is None else [f"C{j}" for j in col_range]
    if dtype is None:
        is_int = pf.schema_arrow.field(0).type.equals(pa.int32())
        dtype = np.int32 if is_int else np.float64
    n_rows = pf.metadata.num_rows if rows is None else len(rows)
    arr = new_mapped(out_path, (n_rows, len(names)), dtype)
    step = nm_matrix.READ_STEP
    for c0 in range(0, len(names), step):
        tbl = pf.read(columns=names[c0:c0 + step])
        for j, col in enumerate(tbl.columns):
            vals = col.to_numpy()
            arr[:, c0 + j] = vals if rows is None else vals[rows]
    arr.flush()
    del arr
    return out_path


STAT_COLS = 20_000


def save_task(stage_dir, first_voxel, staged):
    """Write one task's outputs (metric x voxel x scan) to its own .npy file.

    Written under a temporary name and renamed, so a file that exists is
    whole. Returns the path.
    """
    path = os.path.join(stage_dir, f"task_{first_voxel:07d}.npy")
    with open(path + ".part", "wb") as f:
        np.save(f, staged)
    os.replace(path + ".part", path)
    return path


def block_row_stats(block):
    """Per-row mean, SD (ddof 0) and count of the non-NaN values, in float64.

    The quantities n01's QC takes with np.nanmean, np.nanstd and a count over
    each row of the z matrix; two passes (the mean, then the squared
    deviations from it) over column pieces of a column-major block.
    """
    n = block.shape[0]
    total = np.zeros(n)
    count = np.zeros(n, dtype=np.int64)
    pieces = range(0, block.shape[1], STAT_COLS)
    for c0 in pieces:
        x = np.asarray(block[:, c0:c0 + STAT_COLS], dtype=np.float64)
        ok = ~np.isnan(x)
        total += np.where(ok, x, 0.0).sum(axis=1)
        count += ok.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = total / count
    sq = np.zeros(n)
    for c0 in pieces:
        d = np.asarray(block[:, c0:c0 + STAT_COLS], dtype=np.float64) - mean[:, None]
        sq += np.where(np.isnan(d), 0.0, d * d).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.sqrt(sq / count)
    return np.column_stack((mean, sd, count))


def write_from_tasks(task_files, k, n_subj, n_vox, out_path, batch_subjects, stats=False):
    """n01.concat_chunks from the task files: [(path, first_voxel, end_voxel)].

    Metric k of every task file goes into a scans x voxels matrix, written
    in the same row groups as n01 writes, so the parquet file is the same.
    Voxels in no task file are NaN. The block is column-major from the
    start, so VoxelWriter does not copy it. With stats, also returns
    block_row_stats for every row: (out_path, stats).
    """
    per_row = []
    with nm_matrix.VoxelWriter(out_path, n_vox, np.float32) as writer:
        for start in range(0, n_subj, batch_subjects):
            end = min(start + batch_subjects, n_subj)
            block = np.full((end - start, n_vox), np.nan, dtype=np.float32, order="F")
            for path, lo, hi in task_files:
                block[:, lo:hi] = np.load(path, mmap_mode="r")[k, :, start:end].T
            if stats:
                per_row.append(block_row_stats(block))
            writer.write(block)
            del block
    if stats:
        return out_path, (np.vstack(per_row) if per_row else np.empty((0, 3)))
    return out_path
