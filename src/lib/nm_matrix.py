"""nm_matrix.py — read and write VoxNorm's subject x voxel matrices.

Every subject x voxel matrix in VoxNorm is a parquet file: one row per
(id, timepoint), one column per voxel of the shared 2 mm mask, columns named
C0..C{n-1}. Row identity lives in a separate two-column ids_<name>.txt, never
in the parquet itself. Markers and model outputs are FLOAT32. The layout is
the one the UKB training matrices use.

Write settings: zstd, no per-column statistics or dictionaries (with ~300k
columns they only bloat the footer), BYTE_STREAM_SPLIT encoding (compresses
float columns best), one row group per batch of subjects.

Row groups are expensive at this width: the footer holds metadata for every
column of every row group, about 40 MB per row group at 304,327 voxels.
Writers should use few, large row groups (hundreds to thousands of rows).
"""

import csv
import os

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

# Columns per pyarrow read call in read_voxel_parquet: bounds the memory a
# read holds on top of the output array.
READ_STEP = 20_000

REBUILD_HINT = {
    "matrices": "rebuild it with bin/nm_2_matrices.sh",
    "combat": "rebuild it with bin/nm_3_combat.sh",
    "normative": "rebuild it with bin/nm_4_normative.sh",
}


def voxel_names(n_vox):
    return [f"C{j}" for j in range(n_vox)]


def require_parquet(path, stage="matrices"):
    """Fail with a clear message if `path` (a .parquet) is missing.

    A matrix from before the parquet switch sits next to it as .tsv; say so
    rather than a bare "no such file".
    """
    if os.path.exists(path):
        return
    msg = f"no such matrix: {path}"
    tsv = os.path.splitext(path)[0] + ".tsv"
    if os.path.exists(tsv):
        msg += (f"\n  {os.path.basename(tsv)} is present, but VoxNorm now reads "
                f"parquet only -- {REBUILD_HINT[stage]}.")
    raise FileNotFoundError(msg)


def read_voxel_parquet(path, col_range=None, dtype=None, rows=None):
    """Read a subjects x voxels parquet into a numpy array.

    col_range: range of voxel indices to read (None = every column).
    dtype: output dtype; default int32 for an INT32 file, float64 otherwise.
    rows: row indices to keep, in the order wanted (None = every row). The
          other rows are never held in the output array.

    Fills the array column by column, which is much faster than
    Table.to_pandas() with ~300k columns.
    """
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names if col_range is None else [f"C{j}" for j in col_range]
    if dtype is None:
        is_int = pf.schema_arrow.field(0).type.equals(pa.int32())
        dtype = np.int32 if is_int else np.float64
    n_rows = pf.metadata.num_rows if rows is None else len(rows)
    arr = np.empty((n_rows, len(names)), dtype=dtype, order="F")
    for c0 in range(0, len(names), READ_STEP):
        fill_columns(arr, c0, pf.read(columns=names[c0:c0 + READ_STEP]), rows)
    return arr


def fill_columns(arr, c0, tbl, rows=None):
    """arr[:, c0 + j] = column j of tbl (rows: only these rows, in this order).

    A table read from one row group holds one chunk per column: those are
    joined and converted in one call, faster than a to_numpy() per column
    at ~300k columns. Otherwise column by column.
    """
    cols = tbl.columns
    if cols and all(c.num_chunks == 1 for c in cols):
        flat = pa.concat_arrays([c.chunk(0) for c in cols]).to_numpy(zero_copy_only=False)
        block = flat.reshape(len(cols), tbl.num_rows).T
        arr[:, c0:c0 + len(cols)] = block if rows is None else block[rows]
        return
    for j, col in enumerate(cols):
        vals = col.to_numpy()
        arr[:, c0 + j] = vals if rows is None else vals[rows]


def incomplete_scans(matrices_dir, measures):
    """Scans to leave out of steps 3 and 4: {(id, timepoint): reason}.

    A scan is incomplete when step 1 did not finish for it (anat_run in
    <output-dir>/qc/qc_summary.tsv is not "finished") or when one of
    `measures` has no map for it (a 0 in <output-dir>/manifest_completeness.tsv).
    Step 2 writes both files next to matrices_dir (<output-dir>/matrices). Its
    matrices keep these scans, with zeros where a map is missing.
    """
    root = os.path.dirname(os.path.abspath(matrices_dir))
    summary = os.path.join(root, "qc", "qc_summary.tsv")
    complete = os.path.join(root, "manifest_completeness.tsv")
    for path in (summary, complete):
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"{path} not found. Steps 3 and 4 read it to leave out incomplete "
                f"scans; it is written by bin/nm_2_matrices.sh next to matrices/."
            )

    out = {}
    with open(summary, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["anat_run"] != "finished":
                out[(r["id"], r["timepoint"])] = f"step 1 {r['anat_run']}"
    with open(complete, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        absent = [m for m in measures if m not in reader.fieldnames]
        if absent:
            raise ValueError(f"{complete} has no column for {absent}")
        for r in reader:
            missing = [m for m in measures if r[m] != "1"]
            if missing:
                key = (r["id"], r["timepoint"])
                out.setdefault(key, "no " + "/".join(missing) + " map")
    return out


def iter_row_blocks(path, dtype=np.float64):
    """Yield the matrix one row group at a time, as (n_rows, n_vox) arrays.

    Lets a caller stream a matrix too big to hold at once (VoxelWriter
    writes one row group per block of subjects).
    """
    pf = pq.ParquetFile(path)
    n_vox = len(pf.schema_arrow.names)
    for g in range(pf.metadata.num_row_groups):
        tbl = pf.read_row_group(g)
        arr = np.empty((tbl.num_rows, n_vox), dtype=dtype, order="F")
        fill_columns(arr, 0, tbl)
        yield arr


# Bytes VoxelWriter buffers before each write to the file.
WRITE_BUFFER = 64 << 20


class VoxelWriter:
    """Stream a subjects x voxels matrix to parquet, one row group per block.

        with VoxelWriter(path, n_vox, np.float32) as w:
            for block in blocks:          # (n_rows, n_vox) arrays
                w.write(block)

    Writes to <path>.partial and renames it to <path> only when the `with`
    block ends without an error, so an interrupted run never leaves a
    truncated matrix that a wrapper's skip-if-exists check would accept.
    """

    def __init__(self, path, n_vox, dtype=np.float32):
        dtype = np.dtype(dtype)
        if dtype == np.int32:
            self.pa_type = pa.int32()
        elif dtype == np.float32:
            self.pa_type = pa.float32()
        else:
            raise ValueError(f"VoxelWriter stores int32 or float32, got {dtype}")
        self.dtype = dtype
        self.n_vox = n_vox
        self.schema = pa.schema([(n, self.pa_type) for n in voxel_names(n_vox)])
        self.path = path
        self._tmp = path + ".partial"
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        # Buffered: the writer emits a few small writes per column (300k
        # columns), which on a network file system cost far more than the
        # encoding.
        self._sink = pa.output_stream(self._tmp, buffer_size=WRITE_BUFFER)
        try:
            self._writer = pq.ParquetWriter(
                self._sink, self.schema, compression="zstd",
                write_statistics=False, use_dictionary=False,
                column_encoding="BYTE_STREAM_SPLIT")
        except BaseException:
            self._sink.close()
            os.remove(self._tmp)
            raise

    def write(self, block):
        if block.ndim != 2 or block.shape[1] != self.n_vox:
            raise ValueError(f"expected (n, {self.n_vox}) block, got {block.shape}")
        # Fortran order so each voxel column is contiguous for arrow
        block = np.asfortranarray(block, dtype=self.dtype)
        table = pa.Table.from_arrays(
            [pa.array(block[:, j], type=self.pa_type) for j in range(self.n_vox)],
            schema=self.schema)
        self._writer.write_table(table, row_group_size=block.shape[0])

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        # The buffered sink reports a failed write (a full disk) only when it
        # is flushed: if either close raises, the sink is still closed and
        # the partial file removed. When the block already raised, an error
        # from the closes is dropped, so the block's own error propagates.
        failed = exc_type is not None
        try:
            try:
                self._writer.close()
            finally:
                self._sink.close()
        except Exception:
            if not failed:
                failed = True
                raise
        finally:
            if failed:
                if os.path.exists(self._tmp):
                    os.remove(self._tmp)
            else:
                os.replace(self._tmp, self.path)


# Rows per row group when write_voxel_matrix writes a whole in-memory matrix
WRITE_BATCH = 2000


def write_voxel_matrix(path, mat, dtype=np.float32):
    """Write a whole in-memory subjects x voxels matrix."""
    with VoxelWriter(path, mat.shape[1], dtype) as w:
        for start in range(0, max(mat.shape[0], 1), WRITE_BATCH):
            w.write(mat[start:start + WRITE_BATCH])
