#!/usr/bin/env python
"""n01_transfer_models_selftest.py -- checks for n01_transfer_models.py's pure
helpers: the ones that decide what gets modelled, which rows line up with
which subject, and how the workers' task files become whole-brain matrices.

Deliberately does NOT touch pcntoolkit or any pretrained model. Those need
the venv, the model store and seconds per voxel; none of that belongs in a
test you can run in a second. n01_transfer_models.py imports pcntoolkit and
zarr lazily so this file can import it either way (numpy, pandas and pyarrow
are needed).

What is left is exactly the part that fails silently rather than loudly: a
demographics table that lines up with the matrix by luck, an off-by-one in
the chunk arithmetic (which would score every voxel against its neighbour's
model), or an assembly that drops a column. A wrong answer here looks
completely plausible downstream.

Usage:
  env/.venv/bin/python src/normative/n01_transfer_models_selftest.py
  python3 src/normative/n01_transfer_models_selftest.py     # also fine: no pcntoolkit
"""

import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import n01_transfer_models as n1  # noqa: E402


FAILURES = []


def check(name, condition, detail=""):
    if condition:
        print(f"  ok    {name}")
    else:
        print(f"  FAIL  {name}  {detail}")
        FAILURES.append(name)


def expect_exit(name, fn, needle=None):
    """The helper must refuse, and say why."""
    try:
        fn()
    except SystemExit as e:
        msg = str(e)
        if needle and needle not in msg:
            check(name, False, f"message missing {needle!r}: {msg[:160]}")
        else:
            check(name, True)
        return
    check(name, False, "no SystemExit raised")


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    return path


# ---------------------------------------------------------------------------


def test_chunk_arithmetic():
    print("\nchunk arithmetic")
    # VoxNorm's real geometry: 304,327 voxels at chunk size 10,000.
    n_vox, size = 304327, 10000
    chunks = n1.required_chunks(n_vox, size)
    check("31 chunks for 304327 voxels", chunks == list(range(31)), str(chunks[:3]))
    check("chunk 0 starts at 0", n1.chunk_bounds(0, size, n_vox) == (0, 10000))
    check("chunk 15 is contiguous", n1.chunk_bounds(15, size, n_vox) == (150000, 160000))
    # The tail chunk is short; truncating it is what keeps voxel_id == column.
    check("chunk 30 is the short tail", n1.chunk_bounds(30, size, n_vox) == (300000, 304327))
    covered = sum(hi - lo for lo, hi in
                  (n1.chunk_bounds(c, size, n_vox) for c in chunks))
    check("chunks tile the matrix exactly", covered == n_vox, f"covered={covered}")
    expect_exit("chunk past the end is refused",
                lambda: n1.chunk_bounds(31, size, n_vox), "past the end")


def test_n_synthesized():
    print("\nn_synthesized resolution")
    check("default is the HC count", n1.resolve_n_synthesized(None, 348, 100) == 348)
    check("default is floored for a small cohort",
          n1.resolve_n_synthesized(None, 12, 100) == 100)
    check("'full' means PCNtoolkit's own default",
          n1.resolve_n_synthesized("full", 348, 100) is None)
    check("explicit integer wins", n1.resolve_n_synthesized("1000", 348, 100) == 1000)
    check("explicit integer below the floor is honoured",
          n1.resolve_n_synthesized("5", 348, 100) == 5)
    expect_exit("nonsense is refused",
                lambda: n1.resolve_n_synthesized("many", 348, 100), "integer or 'full'")
    expect_exit("zero is refused",
                lambda: n1.resolve_n_synthesized("0", 348, 100), ">= 1")


DEMO_HEADER = "id\ttimepoint\tage\tsex\thc_adaptation\tqc\tscanner\tsequence\n"
DEMO_ROWS = (
    "s1\tt1\t70\tMale\t1\t1\tPrisma\tProtA\n"
    "s1\tt2\t72\tM\t1\t1\tPrisma\tProtA\n"
    "s2\tt1\t65\tFemale\t0\t1\tPrisma_fit\tProtB\n"
)
IDS = "s1\tt1\ns1\tt2\ns2\tt1\n"


def test_demographics():
    print("\ndemographics contract")
    with tempfile.TemporaryDirectory() as d:
        ids = n1.load_ids(write(os.path.join(d, "ids.txt"), IDS))
        demo_path = write(os.path.join(d, "demo.tsv"), DEMO_HEADER + DEMO_ROWS)

        demo = n1.load_and_validate_demographics(demo_path, ids, combat=False)
        check("row count preserved", len(demo) == 3)
        check("sex words parsed to 0/1", list(demo["Sex"]) == [1, 1, 0], str(list(demo["Sex"])))
        check("scanner taken from the file without --combat",
              list(demo["Scanner"]) == ["Prisma", "Prisma", "Prisma_fit"])
        check("sequence taken from the file without --combat",
              list(demo["Sequence"]) == ["ProtA", "ProtA", "ProtB"])
        # The whole reason uid exists: 'id' alone repeats across timepoints.
        check("uid is unique per (id, timepoint)",
              list(demo["uid"]) == ["s1|t1", "s1|t2", "s2|t1"])
        check("uid is actually unique", demo["uid"].is_unique)

        # DEMO_ROWS gives s1 two hc == 1 rows (t1 age=70, t2 age=72): the
        # cross-sectional control sample rule must keep the YOUNGEST (t1)
        # as HC and demote t2 -- s1/t2 stays in the table (still gets a
        # z-score) but no longer counts as a control.
        check("cross-sectional HC keeps the youngest scan per ID",
              list(demo["hc"]) == [1, 0, 0], str(list(demo["hc"])))
        check("cross-sectional HC demotion is reflected in .attrs",
              demo.attrs.get("n_hc_rows_input") == 2 and demo.attrs.get("n_hc_rows_used") == 1,
              str(demo.attrs))

        demo_old = n1.load_and_validate_demographics(demo_path, ids, combat=False,
                                                     hc_one_per_subject="oldest")
        check("--hc-one-per-subject oldest keeps the oldest scan per ID",
              list(demo_old["hc"]) == [0, 1, 0], str(list(demo_old["hc"])))
        check("hc_one_per_subject is reflected in .attrs",
              demo.attrs.get("hc_one_per_subject") == "youngest"
              and demo_old.attrs.get("hc_one_per_subject") == "oldest", str(demo_old.attrs))
        expect_exit("--hc-one-per-subject rejects an unknown value",
                    lambda: n1.load_and_validate_demographics(
                        demo_path, ids, combat=False, hc_one_per_subject="all"),
                    "hc-one-per-subject")

        # Shuffled input must come back in the MATRIX's order, not the file's.
        shuffled = DEMO_HEADER + "".join(reversed(DEMO_ROWS.splitlines(True)))
        demo2 = n1.load_and_validate_demographics(
            write(os.path.join(d, "shuf.tsv"), shuffled), ids, combat=False)
        check("reordered to matrix row order",
              list(zip(demo2["id"], demo2["timepoint"]))
              == [("s1", "t1"), ("s1", "t2"), ("s2", "t1")])

        # --combat mode: batch collapses into Scanner, Sequence is pinned.
        combat_demo = write(os.path.join(d, "combat.tsv"),
                            "id\ttimepoint\tage\tsex\thc_adaptation\tqc\tbatch\n"
                            "s1\tt1\t70\t1\t1\t1\tcombat_ukb\n"
                            "s1\tt2\t72\t1\t1\t1\tcombat_ukb\n"
                            "s2\tt1\t65\t0\t0\t1\tcombat_ukb\n")
        demo3 = n1.load_and_validate_demographics(combat_demo, ids, combat=True)
        # --combat hardcodes Scanner to COMBAT_SCANNER_LEVEL ("Other")
        # regardless of what 'batch' actually contains -- ComBat has
        # already removed those offsets from the matrix itself, so this is
        # deliberately NOT list(demo3["Scanner"]) == ["combat_ukb"] * 3 (the
        # raw 'batch' value); see COMBAT_SCANNER_LEVEL's own comment.
        check("--combat maps batch -> Scanner",
              list(demo3["Scanner"]) == [n1.COMBAT_SCANNER_LEVEL] * 3,
              str(list(demo3["Scanner"])))
        check("--combat pins Sequence to an existing UKB level",
              list(demo3["Sequence"]) == ["UKB"] * 3)
        # Same longitudinal-s1 fixture as above (combat_demo's s1 rows are
        # also both hc == 1): the demotion rule doesn't depend on --combat.
        check("cross-sectional HC keeps the youngest scan per ID (--combat)",
              list(demo3["hc"]) == [1, 0, 0], str(list(demo3["hc"])))

        expect_exit("--combat rejects a table with no batch column",
                    lambda: n1.load_and_validate_demographics(demo_path, ids, combat=True),
                    "batch")
        expect_exit("no --combat rejects a table with no scanner/sequence",
                    lambda: n1.load_and_validate_demographics(combat_demo, ids, combat=False),
                    "scanner")

        expect_exit("duplicate (id, timepoint) refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "dup.tsv"), DEMO_HEADER + DEMO_ROWS
                              + "s2\tt1\t65\tF\t0\t1\tPrisma_fit\tProtB\n"),
                        ids, combat=False),
                    "duplicate")
        expect_exit("a subject missing from demographics refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "short.tsv"), DEMO_HEADER
                              + "s1\tt1\t70\tM\t1\t1\tPrisma\tProtA\n"),
                        ids, combat=False),
                    "no matching row")
        demo_long = n1.load_and_validate_demographics(
            write(os.path.join(d, "long.tsv"), DEMO_HEADER + DEMO_ROWS
                  + "s3\tt1\t80\tM\t1\t1\tPrisma\tProtA\n"),
            ids, combat=False)
        check("a scan not in the matrix is dropped from demographics",
              list(demo_long["id"]) == ["s1", "s1", "s2"], str(list(demo_long["id"])))
        expect_exit("non-numeric age refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "age.tsv"), DEMO_HEADER
                              + DEMO_ROWS.replace("\t70\t", "\tseventy\t")),
                        ids, combat=False),
                    "age")
        expect_exit("hc_adaptation other than 0/1 refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "hc.tsv"),
                              DEMO_HEADER + DEMO_ROWS.replace("\t1\t1\tPrisma\tProtA\n",
                                                              "\tyes\t1\tPrisma\tProtA\n", 1)),
                        ids, combat=False),
                    "hc_adaptation")
        expect_exit("qc other than 0/1 refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "qc.tsv"),
                              DEMO_HEADER + DEMO_ROWS.replace("\t1\t1\tPrisma\tProtA\n",
                                                              "\t1\tpass\tPrisma\tProtA\n", 1)),
                        ids, combat=False),
                    "'qc'")
        expect_exit("a cohort with no controls refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "nohc.tsv"),
                              DEMO_HEADER + DEMO_ROWS.replace("\t1\t1\tPrisma", "\t0\t1\tPrisma")),
                        ids, combat=False),
                    "hc_adaptation == 1")
        expect_exit("the old 'hc' column refused with a rename hint",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "oldhc.tsv"),
                              DEMO_HEADER.replace("hc_adaptation\tqc", "hc\tqc") + DEMO_ROWS),
                        ids, combat=False),
                    "now called 'hc_adaptation'")
        expect_exit("a table with no qc column refused",
                    lambda: n1.load_and_validate_demographics(
                        write(os.path.join(d, "noqc.tsv"),
                              "id\ttimepoint\tage\tsex\thc_adaptation\tscanner\tsequence\n"
                              "s1\tt1\t70\tM\t1\tPrisma\tProtA\n"
                              "s1\tt2\t72\tM\t1\tPrisma\tProtA\n"
                              "s2\tt1\t65\tF\t0\tPrisma_fit\tProtB\n"),
                        ids, combat=False),
                    "qc")

        # qc == 0 leaves the adaptation sample before the one-scan-per-ID
        # rule: s1's youngest scan fails QC, so its older scan is used.
        demo4 = n1.load_and_validate_demographics(
            write(os.path.join(d, "qc0.tsv"),
                  DEMO_HEADER + DEMO_ROWS.replace("\t70\tMale\t1\t1\t", "\t70\tMale\t1\t0\t")),
            ids, combat=False)
        check("qc == 0 is scored but not in the adaptation sample",
              len(demo4) == 3 and list(demo4["hc"]) == [0, 1, 0], str(list(demo4["hc"])))


def test_alignment():
    print("\nrow alignment across matrices")
    with tempfile.TemporaryDirectory() as d:
        target = n1.load_ids(write(os.path.join(d, "t.txt"), IDS))
        # prob_csf built in a different order -- must be permuted, not trusted.
        other = n1.load_ids(write(os.path.join(d, "o.txt"), "s2\tt1\ns1\tt1\ns1\tt2\n"))
        mat = np.array([[20.0], [10.0], [11.0]])
        out = n1.align_to_ids(mat, other, target, "prob_csf")
        check("rows permuted into the marker matrix's order",
              list(out[:, 0]) == [10.0, 11.0, 20.0], str(list(out[:, 0])))

        expect_exit("a row absent from prob_csf refused",
                    lambda: n1.align_to_ids(
                        np.array([[1.0], [2.0]]),
                        n1.load_ids(write(os.path.join(d, "p.txt"), "s1\tt1\ns1\tt2\n")),
                        target, "prob_csf"),
                    "absent from the prob_csf")


def test_voxel_selection():
    print("\nvoxel selection (--chunk)")
    chunks, ranges = n1.select_voxels(304327, 10000, None)
    check("default: every chunk", chunks == list(range(31)), str(chunks[-3:]))
    check("default: the whole brain is one range", ranges == [(0, 304327)], str(ranges))
    chunks, ranges = n1.select_voxels(304327, 10000, [30, 0, 1, 0])
    check("--chunk sorted and deduplicated", chunks == [0, 1, 30], str(chunks))
    check("adjacent chunks merge, others stay apart",
          ranges == [(0, 20000), (300000, 304327)], str(ranges))
    expect_exit("--chunk out of range refused",
                lambda: n1.select_voxels(304327, 10000, [99]), "out of range")


def test_assembly():
    import n01_matrix_io as mio
    import nm_matrix

    print("\nwhole-brain assembly (task files -> parquet)")
    n_subj, n_vox, metrics = 4, 25, ["zscore", "csf_outside_range"]
    rng = np.random.default_rng(0)
    truth = {m: rng.normal(size=(n_subj, n_vox)).astype(np.float32) for m in metrics}
    truth["zscore"][2, :] = np.nan          # a scan no voxel scored
    with tempfile.TemporaryDirectory() as d:
        tasks = []
        # Tasks of 4 voxels over [0, 12) and [16, 25): voxels 12..15 are in no
        # task (no model there), and come back NaN.
        for lo, hi in ((0, 12), (16, 25)):
            for v0 in range(lo, hi, 4):
                v1 = min(v0 + 4, hi)
                staged = np.stack([truth[m][:, v0:v1].T for m in metrics])
                tasks.append((mio.save_task(d, v0, staged), v0, v1))
        check("a task file is whole (no .part left)",
              not any(f.endswith(".part") for f in os.listdir(d)))
        out = os.path.join(d, "zscore.parquet")
        # 3 subjects per row group, so 4 subjects span two groups
        path, stats = mio.write_from_tasks(tasks, 0, n_subj, n_vox, out, 3, stats=True)
        back = nm_matrix.read_voxel_parquet(path)
        want = truth["zscore"].copy()
        want[:, 12:16] = np.nan
        check("shape round-trips", back.shape == (n_subj, n_vox), str(back.shape))
        check("values round-trip", np.array_equal(back, want, equal_nan=True))
        check("voxels in no task are NA, not zero", np.all(np.isnan(back[:, 12:16])))
        streamed = np.vstack(list(nm_matrix.iter_row_blocks(out)))
        check("row groups stream back in order",
              np.array_equal(streamed, want, equal_nan=True))
        check("no .partial file left behind", not os.path.exists(out + ".partial"))
        with np.errstate(all="ignore"), __import__("warnings").catch_warnings():
            __import__("warnings").simplefilter("ignore")
            ref = np.column_stack((np.nanmean(want.astype(np.float64), axis=1),
                                   np.nanstd(want.astype(np.float64), axis=1),
                                   np.sum(~np.isnan(want), axis=1)))
        check("per-scan z statistics match nanmean/nanstd",
              np.allclose(stats, ref, equal_nan=True, rtol=1e-12, atol=0),
              f"{stats} vs {ref}")
        path = mio.write_from_tasks(tasks, 1, n_subj, n_vox,
                                    os.path.join(d, "csf.parquet"), 3)
        back = nm_matrix.read_voxel_parquet(path)
        want = truth["csf_outside_range"].copy()
        want[:, 12:16] = np.nan
        check("each metric from its own slot of the task files",
              np.array_equal(back, want, equal_nan=True))

        # A matrix read into a column-major memory map, rows picked in order.
        src = os.path.join(d, "in.parquet")
        nm_matrix.write_voxel_matrix(src, truth["csf_outside_range"])
        rows = np.array([3, 0, 2])
        mm = np.load(mio.read_to_file(src, os.path.join(d, "in.npy"), np.float32, rows),
                     mmap_mode="r")
        check("read_to_file keeps the rows asked for, in that order",
              np.array_equal(mm, truth["csf_outside_range"][rows]))
        check("read_to_file is column-major", mm.flags.f_contiguous)

        # A later task file over the same voxels wins: run_voxels lists the
        # per-voxel files after the apply kernel's, whose columns are NaN there.
        holes = truth["zscore"].copy()
        holes[:, 5:7] = np.nan
        kern = [(mio.save_task(d, 0, np.stack([holes[:, :12].T] * 2)), 0, 12)]
        fb_dir = os.path.join(d, "late")
        os.makedirs(fb_dir)
        late = [(mio.save_task(fb_dir, 5, np.stack([truth["zscore"][:, 5:7].T] * 2)), 5, 7)]
        back = nm_matrix.read_voxel_parquet(
            mio.write_from_tasks(kern + late, 0, n_subj, 12,
                                 os.path.join(d, "late.parquet"), 3))
        check("a later task file fills the voxels an earlier one left NaN",
              np.array_equal(back, truth["zscore"][:, :12], equal_nan=True))

        # fill_columns: one concatenation for one chunk per column, else
        # column by column; the same values either way.
        import pyarrow as pa

        x = truth["csf_outside_range"].astype(np.float64)
        one = pa.table({f"V{j}": x[:, j] for j in range(n_vox)})
        many = pa.table({f"V{j}": pa.chunked_array([x[:2, j], x[2:, j]])
                         for j in range(n_vox)})
        got = [np.zeros((n, n_vox + 2)) for n in (n_subj, n_subj, len(rows))]
        nm_matrix.fill_columns(got[0], 2, one)
        nm_matrix.fill_columns(got[1], 2, many)
        nm_matrix.fill_columns(got[2], 2, one, rows=rows)
        check("fill_columns: single and multi-chunk tables give the same values",
              np.array_equal(got[0][:, 2:], x) and np.array_equal(got[1][:, 2:], x))
        check("fill_columns: rows picked in order",
              np.array_equal(got[2][:, 2:], x[rows]))

        # VoxelWriter leaves no .partial file when the block or a close
        # fails, and the block's own error is the one raised.
        def raise_in_writer(fail_close, fail_block):
            out = os.path.join(d, "err.parquet")
            try:
                with nm_matrix.VoxelWriter(out, n_vox) as w:
                    w.write(truth["zscore"])
                    if fail_close:
                        w._writer.close()
                        w._writer = type("W", (), {"close": lambda self: (_ for _ in ()).throw(
                            OSError("disk full"))})()
                    if fail_block:
                        raise ValueError("block")
            except (ValueError, OSError) as e:
                return type(e).__name__, os.path.exists(out + ".partial"), os.path.exists(out)
            return None, os.path.exists(out + ".partial"), os.path.exists(out)

        check("VoxelWriter: an error in the block removes the .partial file",
              raise_in_writer(False, True) == ("ValueError", False, False))
        check("VoxelWriter: a failed close raises and removes the .partial file",
              raise_in_writer(True, False) == ("OSError", False, False))
        check("VoxelWriter: a failed close does not hide the block's error",
              raise_in_writer(True, True) == ("ValueError", False, False))


def test_mad_bounds():
    print("\nrobust trim (mad_bounds)")

    v = pd.Series([1.0, 2.0, 3.0, 4.0, 5.0])
    med, mad = 3.0, 1.0
    lo, hi = n1.mad_bounds(v)
    check("reproduces median +- 4*MAD",
          np.isclose(lo, med - 4 * mad) and np.isclose(hi, med + 4 * mad),
          f"{lo}, {hi}")

    lo, hi = n1.mad_bounds(pd.Series([7.0] * 20))
    check("constant column degenerates to a point clip, does not raise",
          np.isclose(lo, 7.0) and np.isclose(hi, 7.0), f"{lo}, {hi}")

    lo, hi = n1.mad_bounds(pd.Series([], dtype="float64"))
    check("empty frame clamps nothing", lo == float("-inf") and hi == float("inf"),
          f"{lo}, {hi}")

    lo, hi = n1.mad_bounds(pd.Series([1.0, np.nan, 3.0, np.nan, 5.0]))
    check("NaNs ignored, not propagated", np.isfinite(lo) and np.isfinite(hi),
          f"{lo}, {hi}")

    # The whole reason this was extracted: bounds from one frame, applied to
    # another. A control sample tighter than the cohort must produce tighter
    # bounds than the cohort would on its own.
    controls = pd.Series([10.0, 11.0, 12.0, 13.0])
    everyone = pd.Series([10.0, 11.0, 12.0, 13.0, 90.0, 95.0])
    check("bounds follow the frame they are computed on",
          n1.mad_bounds(controls)[1] < n1.mad_bounds(everyone)[1])


def test_support_ranges():
    print("\ncovariate support (support_ranges)")

    model_ranges = {"Age": {"min": 45.0, "max": 80.0},
                    "prob_csf": {"min": -2.5, "max": -1.2}}
    cov = ["Age", "prob_csf"]

    train = pd.DataFrame({"Age": [40.0, 95.0], "prob_csf": [-3.0, -1.0]})
    r = n1.support_ranges(model_ranges, train, cov)
    check("union widens below", r["Age"]["min"] == 40.0, str(r["Age"]))
    check("union widens above", r["Age"]["max"] == 95.0, str(r["Age"]))
    check("union applies to prob_csf too",
          r["prob_csf"]["min"] == -3.0 and r["prob_csf"]["max"] == -1.0,
          str(r["prob_csf"]))

    # A control sample inside the prior's range must not SHRINK it: the
    # synthesized UKB points carry the prior's own span into the refit.
    narrow = pd.DataFrame({"Age": [60.0, 65.0], "prob_csf": [-2.0, -1.9]})
    r = n1.support_ranges(model_ranges, narrow, cov)
    check("union never narrows the prior's range",
          r["Age"]["min"] == 45.0 and r["Age"]["max"] == 80.0, str(r["Age"]))

    r = n1.support_ranges(model_ranges, None, cov)
    check("train_frame=None gives the model's ranges verbatim",
          r["Age"] == {"min": 45.0, "max": 80.0}, str(r["Age"]))

    r = n1.support_ranges({"Age": {"min": 45.0, "max": 80.0}}, None, cov)
    check("covariate with no model range yields no entry (so no clamp)",
          "prob_csf" not in r and "Age" in r, str(sorted(r)))

    check("no ranges at all is not an error", n1.support_ranges(None, None, cov) == {})

    r = n1.support_ranges(None, train, cov)
    check("no model ranges (--mode fit): the controls' range alone",
          r["Age"] == {"min": 40.0, "max": 95.0}
          and r["prob_csf"] == {"min": -3.0, "max": -1.0}, str(r))


def test_clamp_to_ranges():
    print("\ncovariate clamping (clamp_to_ranges)")

    ranges = {"Age": {"min": 45.0, "max": 80.0}}
    frame = pd.DataFrame({"uid": ["a|1", "b|1", "c|1", "d|1"],
                          "Age": [40.0, 60.0, 95.0, 80.0]})

    out, excess = n1.clamp_to_ranges(frame, ranges, ["Age"])
    check("in-range values untouched",
          out["Age"].tolist()[1] == 60.0 and out["Age"].tolist()[3] == 80.0,
          str(out["Age"].tolist()))
    check("below-range clipped up", out["Age"].tolist()[0] == 45.0)
    check("above-range clipped down", out["Age"].tolist()[2] == 80.0)
    check("excess is signed: negative below", excess["Age"][0] == -5.0,
          str(excess["Age"]))
    check("excess is signed: positive above", excess["Age"][2] == 15.0)
    check("excess is zero inside the range",
          excess["Age"][1] == 0.0 and excess["Age"][3] == 0.0)

    # The one that matters: the control sample defined half the range and the
    # model was fit on it unclamped, so clamping it here would score a subject
    # at a value it was never fit at.
    out, excess = n1.clamp_to_ranges(frame, ranges, ["Age"],
                                     exempt_uids={"a|1", "c|1"})
    check("exempt rows keep their out-of-range value",
          out["Age"].tolist()[0] == 40.0 and out["Age"].tolist()[2] == 95.0,
          str(out["Age"].tolist()))
    check("exempt rows record zero excess",
          excess["Age"][0] == 0.0 and excess["Age"][2] == 0.0,
          str(excess["Age"]))

    out, excess = n1.clamp_to_ranges(frame, {}, ["Age"])
    check("no range means no clamp and zero excess",
          out["Age"].tolist() == frame["Age"].tolist()
          and not np.any(excess["Age"]))

    multi = pd.DataFrame({"uid": ["a|1", "b|1"],
                          "Age": [90.0, 60.0], "prob_csf": [-9.0, -2.0]})
    out, excess = n1.clamp_to_ranges(
        multi, {"Age": {"min": 45.0, "max": 80.0},
                "prob_csf": {"min": -2.5, "max": -1.2}}, ["Age", "prob_csf"])
    check("every covariate clamped independently",
          out["Age"].tolist() == [80.0, 60.0]
          and out["prob_csf"].tolist() == [-2.5, -2.0],
          f"{out['Age'].tolist()} {out['prob_csf'].tolist()}")

    check("input frame not mutated in place", frame["Age"].tolist()[2] == 95.0)


def test_modes_and_model_paths():
    print("\nmodes and the extended-model store")

    check("default mode is extend", n1.EXTEND_MODE == "extend")
    check("apply is the one non-fitting mode",
          set(n1.MODES) - set(n1.FITTING_MODES) == {n1.APPLY_MODE})
    check("fit and extend are the fitting modes",
          set(n1.FITTING_MODES) == {"fit", "extend"})
    check("fit reads no model store",
          n1.default_models_dir("fit", "/priors", "/ext") is None)

    check("extend reads the priors",
          n1.default_models_dir("extend", "/priors", "/ext") == "/priors")
    check("apply has no default store: it must be named",
          n1.default_models_dir("apply", "/priors", "/ext") is None)
    expect_exit("unknown mode refused",
                lambda: n1.default_models_dir("apply-ukb", "/priors", "/ext"),
                needle="unknown mode")

    # The round-trip that matters: where extend WRITES must be exactly where
    # apply READS, or apply silently finds nothing.
    out = n1.model_store_path("/res/extended_models", "jacobians_abs")
    check("extend writes Models_n<MARKER>.zarr into --models-out-dir",
          out == "/res/extended_models/Models_njacobians_abs.zarr", out)
    check("a .zarr --models-dir is the store itself (the priors)",
          n1.model_store_path("/priors/models.zarr/", "FA") == "/priors/models.zarr/")
    with tempfile.TemporaryDirectory() as d:
        write(os.path.join(d, "Models_nFA_c0.zip"), "")
        expect_exit("old archives get a pointer to the converter",
                    lambda: n1.open_model_store(d, "FA", 10), "nmzarr convert")


def test_relabel_unknown_batch():
    print("\nrelabelling onto the store's levels (--mode apply)")

    demo = pd.DataFrame({
        "id": ["a", "b"], "timepoint": ["1", "1"], "uid": ["a|1", "b|1"],
        "Age": [70.0, 72.0], "Sex": [0, 1],
        "Scanner": ["Prisma", "Other"], "Sequence": ["ProtA", "ProtB"],
        "hc": [1, 0],
    })
    demo.attrs["n_hc_rows_input"] = 7
    ukb = {"Sex": ["0", "1"], "Scanner": ["cheadle", "newcastle", "reading"],
           "Sequence": ["UKB"]}
    counts = {"Sex": {"0": 5, "1": 4},
              "Scanner": {"cheadle": 9, "newcastle": 4, "reading": 3},
              "Sequence": {"UKB": 16}}
    out = n1.relabel_unknown_batch(demo, ukb, counts)
    check("no scanner known: every row takes the most common scanner",
          set(out["Scanner"]) == {"cheadle"}, str(set(out["Scanner"])))
    check("no sequence known: every row takes the most common sequence",
          set(out["Sequence"]) == {"UKB"})
    check("the relabelling is recorded",
          out.attrs["relabelled"] == {"Scanner": "cheadle", "Sequence": "UKB"},
          str(out.attrs.get("relabelled")))
    check("Sex is never relabelled", out["Sex"].tolist() == [0, 1])
    check("attrs survive the relabelling (build_qc reads them)",
          out.attrs.get("n_hc_rows_input") == 7)
    check("source frame untouched", demo["Scanner"].tolist() == ["Prisma", "Other"])

    counts["Scanner"] = {"cheadle": 2, "newcastle": 8, "reading": 3}
    out = n1.relabel_unknown_batch(demo, ukb, counts)
    check("the most common level is the store's, not a fixed one",
          set(out["Scanner"]) == {"newcastle"}, str(set(out["Scanner"])))

    ext = {"Sex": ["0", "1"], "Scanner": ["Prisma", "cheadle"], "Sequence": ["ProtA", "UKB"]}
    out = n1.relabel_unknown_batch(demo, ext, counts)
    check("a store that knows some of the cohort's levels: nothing relabelled",
          out["Scanner"].tolist() == ["Prisma", "Other"]
          and out["Sequence"].tolist() == ["ProtA", "ProtB"]
          and out.attrs["relabelled"] == {}, str(out.attrs.get("relabelled")))
    keep, unknown = n1.unknown_level_rows(out, ext)
    check("... and the rows of the unknown levels are left out instead",
          keep.tolist() == [True, False]
          and unknown == {"Scanner=Other": 0, "Sequence=ProtB": 0}, str(unknown))


def test_small_batch_levels():
    print("\nbatch levels with too few controls")
    # Controls per level -- Scanner: A 9, B 1, C 6; Sequence: S1 6, S2 10.
    # Only scanner B is below 5; its patients leave with it.
    rows = (
        [("A", "S1", 1)] * 5
        + [("A", "S1", 0)] * 3
        + [("B", "S1", 1)]
        + [("B", "S1", 0)] * 2
        + [("A", "S2", 1)] * 4
        + [("C", "S2", 1)] * 6
    )
    demo = pd.DataFrame(rows, columns=["Scanner", "Sequence", "hc"])
    keep, small = n1.small_batch_levels(demo, 5)
    check("level below the minimum is reported with its control count",
          small == {"Scanner=B": 1}, str(small))
    check("level below the minimum leaves with all its rows, patients included",
          keep.tolist() == [s != "B" for s in demo["Scanner"]], str(keep.tolist()))

    # Cascade: dropping scanner B takes its 2 controls out of S2, which
    # then falls below the minimum on the second pass.
    rows = ([("A", "S1", 1)] * 5 + [("A", "S2", 1)] * 4 + [("B", "S2", 1)] * 2
            + [("B", "S1", 1)] * 2)
    demo = pd.DataFrame(rows, columns=["Scanner", "Sequence", "hc"])
    keep, small = n1.small_batch_levels(demo, 5)
    check("dropping a scanner can push a sequence below the minimum",
          set(small) == {"Scanner=B", "Sequence=S2"} and int(keep.sum()) == 5, str(small))

    demo = pd.DataFrame([("A", "S1", 1)] * 5, columns=["Scanner", "Sequence", "hc"])
    keep, small = n1.small_batch_levels(demo, 5)
    check("exactly the minimum is kept", keep.all() and small == {}, str(small))


def test_unknown_levels():
    """Levels a model does not know: dropped per cohort, skipped per row."""
    rows = [(0, "A", "S1", 1), (1, "A", "S1", 0), (0, "B", "S1", 1), (1, "C", "S2", 0)]
    demo = pd.DataFrame(rows, columns=["Sex", "Scanner", "Sequence", "hc"])

    with tempfile.TemporaryDirectory() as d:
        n1.write_extended_levels(d, "FA", demo.iloc[:2])
        import json
        with open(n1.extended_levels_path(d, "FA")) as f:
            known = json.load(f)
    check("levels file lists the cohort's levels as strings",
          known == {"Sex": ["0", "1"], "Scanner": ["A"], "Sequence": ["S1"]}, str(known))
    keep, unknown = n1.unknown_level_rows(demo, known)
    check("rows from unknown levels are left out",
          keep.tolist() == [True, True, False, False], str(keep))
    check("unknown levels report their control counts",
          unknown == {"Scanner=B": 1, "Scanner=C": 0, "Sequence=S2": 0}, str(unknown))

    class Model:
        unique_batch_effects = {"Sex": ["0", "1"], "Scanner": ["A", "C"], "Sequence": ["S1"]}
    mask = n1.known_level_mask(demo, Model())
    check("per-row mask keeps only fully known rows",
          mask.tolist() == [True, True, False, False], str(mask))
    Model.unique_batch_effects = {"Sex": ["0", "1"], "Scanner": ["A", "B", "C"],
                                  "Sequence": ["S1", "S2"]}
    check("a model that knows every level keeps every row",
          n1.known_level_mask(demo, Model()).all())


def test_cv():
    print("--cv")
    parse = n1.build_argparser().parse_args
    base = ["--marker", "FA", "--demographics", "d.tsv", "--matrices-dir", "m",
            "--models-dir", "p.zarr", "--results-dir", "r"]
    check("--cv off by default", parse(base).cv == 0)
    check("bare --cv means 5 folds", parse(base + ["--cv"]).cv == 5)
    check("--cv 10 means 10 folds", parse(base + ["--cv", "10"]).cv == 10)

    try:
        import sklearn  # noqa: F401
    except ImportError:
        print("  skip  fold split (no scikit-learn here)")
        return
    rng = np.random.default_rng(0)
    be = np.column_stack([rng.choice(["0", "1"], 60), rng.choice(["Prisma", "Skyra"], 60),
                          np.full(60, "ProtA")])
    folds = n1.cv_folds(be, 4)
    tests = np.sort(np.concatenate([t for _, t in folds]))
    check("4 folds", len(folds) == 4)
    check("held-out rows cover every row once", np.array_equal(tests, np.arange(60)))
    check("training rows are the other folds'",
          all(np.array_equal(np.sort(np.concatenate([f, t])), np.arange(60)) for f, t in folds))
    check("folds are the same on a second call",
          all(np.array_equal(a[1], b[1]) for a, b in zip(folds, n1.cv_folds(be, 4))))
    check("a stratum smaller than the folds everywhere gives None",
          n1.cv_folds(be[:3], 4) is None)
    try:
        from pcntoolkit import NormData
    except Exception:  # noqa: BLE001
        print("  skip  fold split against the fork (no pcntoolkit here)")
        return
    n1._quiet_pcn()
    frame = pd.DataFrame({"uid": [f"s{i}" for i in range(60)], "Age": rng.uniform(60, 90, 60),
                          "micro": rng.normal(size=60)})
    for j, d in enumerate(n1.BATCH_EFFECTS):
        frame[d] = be[:, j]
    data = NormData.from_dataframe(name="t", subject_ids="uid", dataframe=frame,
                                   covariates=["Age"], batch_effects=list(n1.BATCH_EFFECTS),
                                   response_vars=["micro"])
    fork = list(data.kfold_split(4))
    check("the same folds as the fork's NormData.kfold_split",
          all(np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
              for a, b in zip(folds, fork)))


def test_fit_design():
    print("\n--mode fit: the design (n01_design)")
    import n01_design as design

    rng = np.random.default_rng(1)
    p_tissue = rng.uniform(0.1, 0.9, 200)
    log_p = np.log(p_tissue + 1e-6)
    keep = design.tissue_covariates({"probCSF": p_tissue, "probWM": p_tissue},
                                    {"probCSF": log_p, "probWM": log_p})
    check("varied tissue is kept, CSF before WM", keep == ["probCSF", "probWM"], str(keep))
    low = np.full(200, 0.005)
    keep = design.tissue_covariates({"probCSF": low, "probWM": p_tissue},
                                    {"probCSF": np.log(low + 1e-6), "probWM": log_p})
    check("mean p at or below 0.01 drops it", keep == ["probWM"], str(keep))
    flat = np.full(200, 0.5) + rng.normal(0, 0.001, 200)
    keep = design.tissue_covariates({"probCSF": flat, "probWM": p_tissue},
                                    {"probCSF": np.log(flat), "probWM": log_p})
    check("SD of p at or below 0.01 drops it", keep == ["probWM"], str(keep))
    keep = design.tissue_covariates({"probCSF": p_tissue, "probWM": p_tissue},
                                    {"probCSF": np.full(200, -1.0), "probWM": log_p})
    check("a constant clipped log drops it", keep == ["probWM"], str(keep))
    with_nan = p_tissue.copy()
    with_nan[:150] = np.nan
    keep = design.tissue_covariates({"probCSF": with_nan, "probWM": p_tissue},
                                    {"probCSF": log_p, "probWM": log_p})
    check("NaN p are skipped, not counted", keep == ["probCSF", "probWM"], str(keep))

    try:
        from nmzarr import read_pcn14
    except Exception:  # noqa: BLE001
        print("  skip  family basis (no nmzarr here)")
    else:
        part = {"basis_function": "BsplineBasisFunction", "degree": 3}
        comp = {"basis_function": "CompositeBasis", "part": part}
        check("a family with several covariates records the composite basis",
              read_pcn14.family_basis_mean(part, 3) == comp)
        check("... whichever voxel's basis it was given",
              read_pcn14.family_basis_mean(comp, 3) == comp)
        check("a one-covariate family records the plain basis",
              read_pcn14.family_basis_mean(comp, 1) == part)

    try:
        import pcntoolkit  # noqa: F401
    except Exception:  # noqa: BLE001
        print("  skip  templates (no pcntoolkit here)")
        return
    for covs in (["Age"], ["Age", "probCSF"], ["Age", "probCSF", "probWM"]):
        t = design.build_template(covs).to_dict()
        mean = t["basis_function_mean"]
        n_parts = len(mean.get("parts", [mean]))
        check(f"template for {'+'.join(covs)}: one B-spline per covariate",
              n_parts == len(covs) and t["warp_name"] == "warpsinharcsinh"
              and t["fixed_effect"] and t["heteroskedastic"], str(mean)[:200])

    # The fit itself, on made-up controls: a model that scores everyone, and
    # covariate ranges that are the controls' own (no extrapolation).
    n = 120
    demo = pd.DataFrame({
        "id": [f"s{i}" for i in range(n)], "timepoint": "1",
        "uid": [f"s{i}|1" for i in range(n)],
        "Age": rng.uniform(55, 85, n), "Sex": rng.choice([0, 1], n),
        "Scanner": rng.choice(["Prisma", "Skyra"], n), "Sequence": "ProtA",
        "hc": np.r_[np.ones(100, int), np.zeros(20, int)],
    })
    demo.loc[100:, "Age"] = np.linspace(40, 95, 20)
    csf = rng.uniform(0.05, 0.6, n)
    wm = np.full(n, 0.001)
    micro = 0.5 - 0.003 * demo["Age"].to_numpy() + rng.normal(0, 0.02, n)
    n1._quiet_pcn()
    import contextlib
    import warnings
    with warnings.catch_warnings(), contextlib.redirect_stdout(open(os.devnull, "w")):
        warnings.simplefilter("ignore")
        kept = []
        row, out, age_excess = n1.run_transfer_voxel(
            demo, micro, csf, wm, None, 0, None, 25, 123, mode="fit",
            on_fitted=kept.append, do_cv=True, n_folds=4)
    check("fit picks Age and probCSF, not the near-zero probWM",
          row["has_probCSF"] and not row["has_probWM"], str(row))
    check("every scan is scored", np.isfinite(out["zscore"]).all())
    hc_age = demo.loc[:99, "Age"]
    rng_age = kept[0].covariate_ranges["Age"]
    check("the model's Age range is the controls'",
          rng_age == {"min": hc_age.min(), "max": hc_age.max()}, str(rng_age))
    check("patients outside it are clamped, controls not",
          (age_excess[100:] != 0).sum() > 0 and (age_excess[:100] == 0).all())
    check("controls' z in-sample is about N(0, 1)",
          abs(np.mean(out["zscore"][:100])) < 0.2 and 0.8 < np.std(out["zscore"][:100]) < 1.2)
    check("--cv gives every control an out-of-fold z",
          row["cv_status"] == "ok" and np.isfinite(out[n1.OOF_METRIC][:100]).all())

    with contextlib.redirect_stdout(open(os.devnull, "w")):
        probe = n1.probe_model(demo)
    import n01_store
    rec, _ = n01_store.record_from_model(probe)
    fitted, _ = n01_store.record_from_model(kept[0])
    check("the probe model is at least as large as a voxel's",
          rec["m"].shape[0] >= fitted["m"].shape[0], f"{rec['m'].shape} {fitted['m'].shape}")


def _kernel_case(rng):
    """A small store block and cohort for the apply kernel: 5 voxels, 7 scans.

    Voxel 0 uses every covariate, 1 Age only, 2 Age and probWM; 3 has no
    model; 4 was not fitted at the Scanner=B level. Scan 2 has no marker
    value (0), scan 5 is at Scanner=B, scan 6 is older than every range.
    """
    import n01_apply_kernel as K

    covs = ["Age", "probCSF", "probWM"]
    level_columns = ["Scanner=A", "Scanner=B", "Sequence=S", "Sex=0", "Sex=1"]
    dims = ["Sex", "Scanner", "Sequence"]
    V, D, n_knots = 5, 24, 10
    used = np.array([[1, 1, 1], [1, 0, 0], [1, 0, 1], [1, 1, 1], [1, 1, 1]], bool)
    be_map = np.array([[1, 0, 0, 0, 1], [0, 1, 0, 1, 0], [1, 0, 0, 0, 1],
                       [-1, -1, -1, -1, -1], [0, -1, 0, 1, 0]], np.int16)
    widths = {"Sex": [2, 2, 2, 0, 2], "Scanner": [2, 2, 2, 0, 1], "Sequence": [1] * 5}
    n_used = used.sum(axis=1)
    n_w = 6 * n_used + 1 + sum(np.array(w) for w in widths.values())
    rows = {
        "has_model": np.array([1, 1, 1, 0, 1], bool),
        "cov_used": used,
        "n_weights": n_w.astype(np.int16),
        "n_var_weights": (n_used + 1).astype(np.int16),
        "m": rng.normal(size=(V, D)) * 0.3,
        "hyp": np.full((V, 7), np.nan),
        "mean_knots": np.full((V, 3, n_knots), np.nan),
        "inscaler": np.zeros((V, 3, 4)),
        "outscaler": np.zeros((V, 4)),
        "be_map": be_map,
        "cov_ranges": np.zeros((V, 3, 2)),
        "A_triu": np.zeros((V, D * (D + 1) // 2)),
    }
    iu = np.triu_indices(D)
    for v in range(V):
        d = int(n_w[v])
        Q = rng.normal(size=(d, d))
        A = np.eye(D)
        A[:d, :d] = Q @ Q.T + d * np.eye(d)
        rows["A_triu"][v] = A[iu]
        nv = int(n_used[v]) + 1
        rows["hyp"][v, :nv + 2] = np.r_[rng.normal(size=nv) * 0.2, 0.1, -0.05]
        rows["outscaler"][v] = [0.4, 0.1, 0, 1]
        for j, (mid, sd) in enumerate([(70, 8), (-4, 1), (-1, 0.5)]):
            rows["inscaler"][v, j] = [mid, sd, 0, 1]
            lo, hi = -2.5 + 0.1 * v, 2.4
            rows["mean_knots"][v, j] = np.r_[[lo] * 3, np.linspace(lo, hi, 4), [hi] * 3]
            rows["cov_ranges"][v, j] = [mid - 2 * sd, mid + 2 * sd]
    n = 7
    demo = pd.DataFrame({
        "id": [f"s{i}" for i in range(n)], "timepoint": "t", "uid": range(n),
        "Age": [60.0, 75, 68, 81, 55, 70, 99],
        "Sex": [0, 1, 0, 1, 1, 0, 1], "Scanner": ["A", "A", "A", "A", "A", "B", "A"],
        "Sequence": "S", "hc": [1, 1, 0, 1, 0, 1, 0]})
    y = rng.uniform(0.3, 0.6, size=(n, V)).astype(np.float32)
    y[2] = 0
    csf = rng.uniform(0.005, 0.05, size=(n, V)).astype(np.float32)
    wm = rng.uniform(0.2, 0.9, size=(n, V)).astype(np.float32)
    attrs = {"be_level_columns": level_columns, "batch_effect_dims": dims,
             "covariates": covs}
    ctx = K.cohort_context(demo, attrs, ["Sex", "Scanner", "Sequence"])
    return K, rows, demo, y, csf, wm, ctx, dims, level_columns


def _kernel_reference(rows, demo, y, csf, wm, dims, level_columns, v):
    """One voxel scored the long way: n01's own trim and clamp helpers, a
    dense design matrix and an explicit inverse. Returns (z, csf_out,
    wm_out, age_excess) over the scans, NaN where not scored."""
    from scipy.interpolate import BSpline

    covs = ["Age", "probCSF", "probWM"]
    n = len(demo)
    out = [np.full(n, np.nan) for _ in range(3)] + [np.zeros(n)]
    if not rows["has_model"][v]:
        return out
    use = [c for c, u in zip(covs, rows["cov_used"][v]) if u]
    vals = pd.DataFrame({"Age": demo["Age"].astype(float),
                         "probCSF": np.log(csf[:, v].astype(np.float64) + 1e-6),
                         "probWM": np.log(wm[:, v].astype(np.float64) + 1e-6),
                         "y": np.where(y[:, v] == 0, np.nan, y[:, v].astype(np.float64)),
                         "hc": demo["hc"]})
    ok = vals.notna().all(axis=1).to_numpy()
    ref = vals[ok & (vals["hc"] == 1).to_numpy()]
    ref = ref if len(ref) else vals[ok]
    for c in ("probCSF", "probWM"):
        if c in use:
            lo, hi = n1.mad_bounds(ref[c])
            vals[c] = vals[c].clip(lo, hi)
    ranges = {c: {"min": rows["cov_ranges"][v, covs.index(c), 0],
                  "max": rows["cov_ranges"][v, covs.index(c), 1]} for c in use}
    vals, excess = n1.clamp_to_ranges(vals, ranges, use)
    D = rows["m"].shape[1]
    A = np.zeros((D, D))
    A[np.triu_indices(D)] = rows["A_triu"][v]
    A = A + np.triu(A, 1).T
    d = int(rows["n_weights"][v])
    Ainv = np.linalg.inv(A[:d, :d])
    hyp = rows["hyp"][v]
    nu = len(use)
    for r in range(n):
        levels = {"Sex": str(demo["Sex"][r]), "Scanner": demo["Scanner"][r],
                  "Sequence": demo["Sequence"][r]}
        codes = {e: rows["be_map"][v, level_columns.index(f"{e}={levels[e]}")] for e in dims}
        if not ok[r] or min(codes.values()) < 0:
            continue
        phi, xs = [], []
        for c in use:
            j = covs.index(c)
            x = (vals[c][r] - rows["inscaler"][v, j, 0]) / rows["inscaler"][v, j, 1]
            xs.append(x)
            phi += list(BSpline.design_matrix([x], rows["mean_knots"][v, j], 3,
                                              extrapolate=True).toarray()[0])
        phi.append(1.0)
        for e in dims:
            width = sum(rows["be_map"][v, k] >= 0 for k, c in enumerate(level_columns)
                        if c.startswith(e + "="))
            onehot = np.zeros(width)
            onehot[codes[e]] = 1
            phi += list(onehot)
        phi = np.array(phi)
        b = np.exp(hyp[nu + 2])
        beta = np.exp(np.dot(xs, hyp[:nu]) + hyp[nu]) / b ** 2
        s2 = 1 / beta + phi @ Ainv @ phi
        ys = (vals["y"][r] - rows["outscaler"][v, 0]) / rows["outscaler"][v, 1]
        warped = np.sinh(b * np.arcsinh(ys) + hyp[nu + 1] * b)
        out[0][r] = (warped - phi @ rows["m"][v, :d]) / np.sqrt(s2)
        if "probCSF" in use:
            out[1][r] = excess["probCSF"][r]
        if "probWM" in use:
            out[2][r] = excess["probWM"][r]
        out[3][r] = excess["Age"][r]
    return out


def test_apply_kernel():
    """--mode apply's vectorised kernel against the same voxels scored one
    at a time, the long way (needs scipy; no pcntoolkit, no store)."""
    try:
        from scipy.interpolate import BSpline
    except ImportError:
        print("  skip  apply kernel (no scipy)")
        return
    rng = np.random.default_rng(7)
    K, rows, demo, y, csf, wm, ctx, dims, level_columns = _kernel_case(rng)
    res = K.score_block(rows, y, csf, wm, ctx)
    check("kernel: statuses (scored, no model)", list(res["status"]) == [0, 0, 0, 2, 0],
          str(res["status"]))
    check("kernel: rows at an unknown level counted", list(res["n_unknown"]) == [0, 0, 0, 0, 1],
          str(res["n_unknown"]))
    worst = 0.0
    same_nan = same_excess = True
    for v in range(5):
        z, c_out, w_out, age = _kernel_reference(rows, demo, y, csf, wm, dims,
                                                 level_columns, v)
        same_nan &= np.array_equal(np.isnan(z), np.isnan(res["z"][v]))
        both = ~np.isnan(z)
        if both.any():
            worst = max(worst, float(np.max(np.abs(z[both] - res["z"][v][both]))))
        same_excess &= (np.array_equal(c_out, res["csf_out"][v], equal_nan=True)
                        and np.array_equal(w_out, res["wm_out"][v], equal_nan=True)
                        and np.array_equal(age, res["age_excess"][v]))
    check("kernel: same scans scored as the voxel-by-voxel reference", same_nan)
    check("kernel: z equals the reference", worst < 1e-10, f"max |dz| {worst:.3g}")
    check("kernel: trims, clamps and overhangs equal the reference", same_excess)
    check("kernel: the old scan is clamped", res["age_excess"][0, 6] > 0)

    # A voxel the kernel cannot score (a singular A, or weights that do not
    # match its design) goes to the per-voxel path: status 3, no outputs at
    # all, and the other voxels unchanged.
    def unscored(r, v):
        return (np.isnan(r["z"][v]).all() and np.isnan(r["csf_out"][v]).all()
                and np.isnan(r["wm_out"][v]).all() and not r["age_excess"][v].any())

    def same_as_res(r, voxels):
        return all(np.array_equal(r[k][voxels], res[k][voxels], equal_nan=True)
                   for k in ("z", "csf_out", "wm_out", "age_excess"))

    sing = {**rows, "A_triu": rows["A_triu"].copy()}
    sing["A_triu"][1] = 0.0
    r = K.score_block(sing, y, csf, wm, ctx)
    check("kernel: a singular A is left to the per-voxel path",
          list(r["status"]) == [0, 3, 0, 2, 0], str(r["status"]))
    check("kernel: a singular voxel has no outputs, the others are unchanged",
          unscored(r, 1) and same_as_res(r, [0, 2, 3, 4]))
    mism = {**rows, "n_weights": rows["n_weights"].copy()}
    mism["n_weights"][2] += 1
    r = K.score_block(mism, y, csf, wm, ctx)
    check("kernel: weights that do not match the design are left to the per-voxel path",
          list(r["status"]) == [0, 0, 3, 2, 0] and unscored(r, 2)
          and same_as_res(r, [0, 1, 3, 4]), str(r["status"]))
    one = {k: v[2:3] for k, v in mism.items()}
    r = K.score_block(one, y[:, 2:3], csf[:, 2:3], wm[:, 2:3], ctx)
    check("kernel: a block with no voxel to score has no outputs",
          list(r["status"]) == [3] and unscored(r, 0))

    # Rows the kernel cannot index safely go to the per-voxel path too, each
    # broken so that only the check named fails.
    D = rows["m"].shape[1]
    n_w = rows["n_weights"].astype(int)
    d0 = int(n_w.max()) - 1                          # a store narrower than voxel 0
    iu_small = np.triu_indices(d0)
    A_small = np.zeros((5, len(iu_small[0])))
    for v in range(5):
        A = np.zeros((D, D))
        A[np.triu_indices(D)] = rows["A_triu"][v]
        A_small[v] = A[:d0, :d0][iu_small]
    narrow = {"m": rows["m"][:, :d0], "A_triu": A_small}
    few_knots = rows["mean_knots"].copy()
    few_knots[0, :, 6:] = np.nan                     # 6 knots: 2 B-splines each
    for label, broken, v in (
            ("more weights than the store holds", narrow, 0),
            ("too few hyperparameters", {"hyp": rows["hyp"][:, :5]}, 0),
            ("too few knots", {"mean_knots": few_knots,
                               "n_weights": np.where(np.arange(5) == 0, n_w - 12, n_w)}, 0)):
        r = K.score_block({**rows, **broken}, y, csf, wm, ctx)
        check(f"kernel: {label} is left to the per-voxel path",
              r["status"][v] == 3 and unscored(r, v), str(r["status"]))

    # A voxel whose model knows no scan's level is skipped (status 1).
    blind = {**rows, "be_map": rows["be_map"].copy()}
    blind["be_map"][4, level_columns.index("Scanner=A")] = -1
    r = K.score_block(blind, y, csf, wm, ctx)
    check("kernel: a voxel that knows no scan's level is skipped",
          r["status"][4] == 1 and unscored(r, 4) and r["n_unknown"][4] == 6,
          f"{r['status']} {r['n_unknown']}")
    attrs = {"be_level_columns": [], "batch_effect_dims": dims,
             "covariates": ["Age", "probCSF", "probWM"]}
    ctx0 = K.cohort_context(demo, attrs, ["Sex", "Scanner", "Sequence"])
    r = K.score_block({**rows, "be_map": rows["be_map"][:, :0]}, y, csf, wm, ctx0)
    check("kernel: a store with no level columns scores nothing, without an error",
          list(r["status"]) == [1, 1, 1, 2, 1], str(r["status"]))

    # A cohort with no controls: the MAD trim takes every row instead.
    demo0 = demo.assign(hc=0)
    ctx_nohc = K.cohort_context(demo0, {**attrs, "be_level_columns": level_columns},
                                ["Sex", "Scanner", "Sequence"])
    r = K.score_block(rows, y, csf, wm, ctx_nohc)
    worst, same = 0.0, True
    for v in range(5):
        z, c_out, w_out, age = _kernel_reference(rows, demo0, y, csf, wm, dims,
                                                 level_columns, v)
        same &= (np.array_equal(np.isnan(z), np.isnan(r["z"][v]))
                 and np.array_equal(c_out, r["csf_out"][v], equal_nan=True)
                 and np.array_equal(w_out, r["wm_out"][v], equal_nan=True))
        both = ~np.isnan(z)
        if both.any():
            worst = max(worst, float(np.max(np.abs(z[both] - r["z"][v][both]))))
    check("kernel: with no controls, the trim over every row equals the reference",
          same and worst < 1e-10, f"max |dz| {worst:.3g}")

    # B-spline values: scipy's, to the bit, at the ends and outside them.
    knots = np.r_[[-1.0] * 4, -0.2, 0.5, [2.0] * 4]
    x = np.array([[-3.0, -1.0, -0.2, 0.1, 0.5, 2.0, 5.0]])
    vals, first = K.bspline_rows(x, knots[None, :], np.array([10]))
    M = BSpline.design_matrix(x[0], knots, 3, extrapolate=True).toarray()
    check("kernel: B-spline equals scipy's design matrix",
          all(np.array_equal(M[r, first[0, r]:first[0, r] + 4], vals[0, r])
              for r in range(x.shape[1])))

    # A design the kernel does not implement is refused, not mis-scored.
    good = {"regression": {"type": "BLR", "warp_name": "warpsinharcsinh",
                           "warp_reparam": True, "heteroskedastic": True,
                           "fixed_effect": True, "n_gamma": 2},
            "regression_state": {"transfered": False},
            "basis_mean": {"basis_function": "CompositeBasis",
                           "part": {"basis_name": "bspline", "degree": 3}},
            "basis_var": {"basis_name": "linear", "basis_column": 0},
            "inscaler": "standardize", "outscaler": "standardize", "y_transform": None,
            "covariates": ["Age", "probCSF"], "batch_effect_dims": ["Sex"],
            "be_level_columns": ["Sex=0", "Sex=1"]}
    check("kernel: the store's design is accepted", K.design_problems(good) == [],
          str(K.design_problems(good)))
    bad = {**good, "regression_state": {"transfered": True}}
    check("kernel: a transferred model is refused", K.design_problems(bad) != [])
    bad = {**good, "regression": {**good["regression"], "warp_name": None}}
    check("kernel: another warp is refused", K.design_problems(bad) != [])


def main():
    print("n01_transfer_models.py -- pure helper selftest")
    test_chunk_arithmetic()
    test_n_synthesized()
    test_demographics()
    test_alignment()
    test_voxel_selection()
    test_assembly()
    test_mad_bounds()
    test_support_ranges()
    test_clamp_to_ranges()
    test_modes_and_model_paths()
    test_relabel_unknown_batch()
    test_small_batch_levels()
    test_unknown_levels()
    test_cv()
    test_fit_design()
    test_apply_kernel()

    print()
    if FAILURES:
        print(f"FAILED: {len(FAILURES)} check(s): {', '.join(FAILURES)}")
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
