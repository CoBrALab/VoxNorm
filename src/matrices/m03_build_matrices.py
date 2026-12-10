#!/usr/bin/env python
"""m03_build_matrices.py — build every subjects x voxels matrix from a manifest.

Usage:
  python m03_build_matrices.py <manifest.tsv> --output-dir DIR \\
      --voxel-index <voxel_index.parquet> --maps-subdir <subdir> \\
      --markers FA MD ICVF ISOVF OD jacobians_abs jacobians_rel \\
      [--cores N] [--force]

Called by bin/nm_2_matrices.sh. manifest.tsv: headerless, tab-separated
(id, timepoint, subject_dir), as m01_build_manifest.sh writes it.
subject_dir/<maps_subdir>/maps_UKB_<stub>.nii.gz is step 1's map in UKB 2 mm
space. --maps-subdir is required rather than hardcoded, so the layout string
(src/lib/lib_paths.sh's NM_SUBDIR_UKB) lives in one place.

Builds the two SynthSeg tissue matrices (probCSF, probWM: the n01
covariates, not denoised) and one matrix per --markers name (every marker
map is already denoised by a04/a05). MEASURES below is the only list of
measure -> file stub.

Steps:
  1. Check that every file exists, before reading any. Writes
     DIR/manifest_completeness.tsv: one row per manifest row, one column per
     measure, 1/0 for present/missing.
  2. Fail now if a tissue map is missing: every finished step-1 session has
     both. A missing marker map becomes a row of zeros, with a WARNING:
     zero means missing throughout nm_pipeline (c01_apply_combat.py and
     n01_transfer_models.py treat exact zeros as no data).
  3. Build the matrices, one worker process per matrix (--cores at a time).
     A matrix that already exists is skipped unless --force.

Field-of-view mask (ISOVF only): a05_resample_to_ukb.sh resamples ISOVF
against the SynthStrip brain mask rather than its own extent, so outside the
DWI field of view it leaves small near-zero values instead of exact zeros;
these would survive the zero-means-missing rule and bias ComBat low. Each
session's maps_UKB_dti_FA.nii.gz marks the field of view: where it is exactly
0, ISOVF is set to 0.

Output per matrix, tissue and markers alike: DIR/matrices/<name>.parquet
(src/lib/nm_matrix.py: one row per manifest row, one FLOAT32 column per voxel
of the voxel-index table, C0..C{n-1}) and DIR/matrices/ids_<name>.txt
(headerless id, timepoint, same row order).

Voxel order: column j is the voxel at row j of the voxel-index table
(templates/UKB/mask_2mm_voxel_index.parquet: column -> i, j, k in the NIfTI
grid). Its order is the column order of the pretrained models, so column j
is the same voxel in every matrix, model and nmzarr store.

Speed: reading one map takes about 10 ms; writing one row group takes
several seconds whatever its row count, because arrow pays a fixed cost per
column (304,327 of them). Parallel workers therefore each build a whole
matrix, so the writes run in parallel too. Memory: about 4 GB per worker
(peak RSS measured for one 2000-row batch: 3.7 GB).
"""

import argparse
import os
import sys
import time
from collections import namedtuple
from multiprocessing import Pool

import nibabel as nib
import numpy as np
import pyarrow.parquet as pq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from nm_matrix import VoxelWriter  # noqa: E402

# Every matrix goes to <output-dir>/matrices/
SUBDIR = "matrices"

# Rows per parquet row group. Each row group adds ~40 MB of footer metadata
# at 304,327 columns, so few large ones; a 2000-row batch peaks at ~3.7 GB.
BATCH = 2000

# name: matrix name (file <name>.parquet, ids_<name>.txt)
# stub: maps_UKB_<stub>.nii.gz
# required: a missing file fails the build (else: row of zeros + WARNING)
# fov_stub: zero the voxels where maps_UKB_<fov_stub>.nii.gz is exactly 0
Measure = namedtuple("Measure", "name stub required fov_stub")

TISSUE = [
    Measure("probCSF", "probCSF", True, None),
    Measure("probWM", "probWM", True, None),
]
MARKERS = {m.name: m for m in [
    Measure("FA", "dti_FA", False, None),
    Measure("MD", "dti_MD", False, None),
    Measure("ICVF", "noddi_ICVF", False, None),
    Measure("ISOVF", "noddi_ISOVF", False, "dti_FA"),
    Measure("OD", "noddi_OD", False, None),
    Measure("jacobians_abs", "jacobians_abs", False, None),
    Measure("jacobians_rel", "jacobians_rel", False, None),
]}


def read_manifest(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                sys.exit(f"{path}: expected 3 tab-separated fields (id, timepoint, dir), got: {line!r}")
            rows.append(fields)
    return rows


def voxel_index(index_path):
    """Flat (Fortran-order) voxel indices and the grid shape, from the voxel-index table."""
    t = pq.read_table(index_path)
    if t.column("column").to_numpy().tolist() != list(range(t.num_rows)):
        sys.exit(f"{index_path}: 'column' is not 0..{t.num_rows - 1} in order")
    shape = tuple(int(x) for x in t.schema.metadata[b"nifti_shape"].decode().split(","))
    ijk = tuple(t.column(c).to_numpy() for c in ("i", "j", "k"))
    # nibabel arrays are Fortran-ordered, so a Fortran-order flat index
    # reads them without a copy.
    return np.ravel_multi_index(ijk, shape, order="F"), shape


def read_masked(path, flat, shape):
    """The voxel-index voxels of one map, in the map's own dtype."""
    vol = np.asanyarray(nib.load(path).dataobj)
    if vol.shape[:3] != shape or vol.size != np.prod(shape):
        raise ValueError(f"{path}: shape {vol.shape} is not the voxel-index grid {shape}")
    return vol.reshape(-1, order="F")[flat]


def map_path(subject_dir, maps_subdir, stub):
    return os.path.join(subject_dir, maps_subdir, f"maps_UKB_{stub}.nii.gz")


def check_files(rows, measures, maps_subdir):
    """{stub: bool array over rows}, for every stub a measure reads."""
    stubs = {m.stub for m in measures} | {m.fov_stub for m in measures if m.fov_stub}
    return {s: np.array([os.path.exists(map_path(d, maps_subdir, s)) for _, _, d in rows])
            for s in sorted(stubs)}


def write_completeness(path, rows, measures, present):
    with open(path, "w") as f:
        f.write("\t".join(["id", "timepoint"] + [m.name for m in measures]) + "\n")
        for r, (id_, tp, _) in enumerate(rows):
            f.write("\t".join([id_, tp] + [str(int(present[m.stub][r])) for m in measures]) + "\n")


def failures(rows, measures, present, maps_subdir):
    """Missing files that must stop the build: required maps, and the
    field-of-view map of a marker that is present."""
    out = []
    for m in measures:
        for r, (_, _, d) in enumerate(rows):
            if m.required and not present[m.stub][r]:
                out.append(map_path(d, maps_subdir, m.stub))
            elif m.fov_stub and present[m.stub][r] and not present[m.fov_stub][r]:
                out.append(f"{map_path(d, maps_subdir, m.fov_stub)} (field of view for {m.name})")
    return out


def build_one(job):
    """Write one matrix and its ids file. Runs in a worker process."""
    m, rows, present, flat, shape, maps_subdir, out_dir = job
    out_matrix = os.path.join(out_dir, SUBDIR, f"{m.name}.parquet")
    out_ids = os.path.join(out_dir, SUBDIR, f"ids_{m.name}.txt")
    os.makedirs(os.path.dirname(out_ids), exist_ok=True)
    with open(out_ids, "w") as f:
        for id_, tp, _ in rows:
            f.write(f"{id_}\t{tp}\n")

    n_vox = len(flat)
    t0 = time.time()
    print(f"{m.name}: {len(rows)} rows, {n_vox} voxels -> {out_matrix}")
    with VoxelWriter(out_matrix, n_vox, np.float32) as writer:
        for start in range(0, len(rows), BATCH):
            stop = min(start + BATCH, len(rows))
            # Fortran order: the writer hands arrow one voxel column at a time
            block = np.zeros((stop - start, n_vox), dtype=np.float32, order="F")
            for r in range(start, stop):
                id_, tp, d = rows[r]
                if not present[m.stub][r]:
                    print(f"WARNING: {m.name}: missing {map_path(d, maps_subdir, m.stub)} "
                          f"(id={id_}, timepoint={tp}) -- filling this row with 0",
                          file=sys.stderr)
                    continue
                vals = read_masked(map_path(d, maps_subdir, m.stub), flat, shape)
                if m.fov_stub:
                    vals[read_masked(map_path(d, maps_subdir, m.fov_stub), flat, shape) == 0] = 0
                block[r - start] = vals
            writer.write(block)
            print(f"  {m.name}: {stop}/{len(rows)} rows ({time.time() - t0:.0f}s)")
    return m.name


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("manifest")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--voxel-index", required=True)
    p.add_argument("--maps-subdir", required=True)
    p.add_argument("--markers", nargs="+", required=True, help=f"from {', '.join(MARKERS)}")
    p.add_argument("--cores", type=int, default=1, help="matrices built at once (default 1)")
    p.add_argument("--force", action="store_true", help="rebuild matrices that already exist")
    args = p.parse_args()
    # Line-buffered, so stdout and stderr (WARNING, FATAL) keep their order in the log
    sys.stdout.reconfigure(line_buffering=True)

    unknown = [n for n in args.markers if n not in MARKERS]
    if unknown:
        sys.exit(f"unknown marker(s): {', '.join(unknown)}; known: {', '.join(MARKERS)}")
    measures = TISSUE + [MARKERS[n] for n in args.markers]

    rows = read_manifest(args.manifest)
    if not rows:
        sys.exit(f"{args.manifest}: no rows")
    os.makedirs(args.output_dir, exist_ok=True)

    # 1-2. Every file's existence first: a missing tissue map fails here,
    # not hours into the build.
    present = check_files(rows, measures, args.maps_subdir)
    completeness = os.path.join(args.output_dir, "manifest_completeness.tsv")
    write_completeness(completeness, rows, measures, present)
    print(f"Completeness: {completeness}")
    for m in measures:
        n_missing = int((~present[m.stub]).sum())
        if n_missing:
            what = "FATAL" if m.required else "filled with 0"
            print(f"  {m.name}: {n_missing}/{len(rows)} rows missing ({what})")
    bad = failures(rows, measures, present, args.maps_subdir)
    if bad:
        print(f"FATAL ERROR: {len(bad)} required map(s) missing, nothing built:", file=sys.stderr)
        for path in bad[:20]:
            print(f"  {path}", file=sys.stderr)
        if len(bad) > 20:
            print(f"  ... and {len(bad) - 20} more (see {completeness})", file=sys.stderr)
        sys.exit(1)

    # 3. Build
    todo = []
    for m in measures:
        out = os.path.join(args.output_dir, SUBDIR, f"{m.name}.parquet")
        if os.path.exists(out) and not args.force:
            print(f"{SUBDIR}/{m.name}.parquet already exists, skipping (use --force to rebuild)")
        else:
            todo.append(m)
    if not todo:
        return

    flat, shape = voxel_index(args.voxel_index)
    jobs = [(m, rows, present, flat, shape, args.maps_subdir, args.output_dir) for m in todo]
    cores = max(1, min(args.cores, len(jobs)))
    print(f"Building {len(jobs)} matrices, {cores} at a time")
    if cores == 1:
        for job in jobs:
            build_one(job)
    else:
        with Pool(cores) as pool:
            for _ in pool.imap_unordered(build_one, jobs):
                pass


if __name__ == "__main__":
    main()
