#!/usr/bin/env python
"""c01_apply_combat_selftest.py — checks c01_apply_combat.py's vectorized
ComBat-EB implementation against a direct, unoptimized per-voxel port of the
same algorithm (apply_combat_with_prior_eb), on synthetic data.

This is a correctness check on the MATH, not an end-to-end pipeline test.
Run directly:

    env/.venv/bin/python src/combat/c01_apply_combat_selftest.py

Exits 0 and prints "ALL CHECKS PASSED" on success, non-zero otherwise.
"""

import contextlib
import io
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c01_apply_combat as combat  # noqa: E402


# ---------------------------------------------------------------------------
# A direct, unoptimized per-voxel port of apply_combat_with_prior_eb.
# Deliberately NOT reusing anything from c01_apply_combat.py's vectorized
# code below this line -- the whole point is an independent implementation
# to diff against. The only departure from the original reference is that
# EB hyperparameters are pooled across ALL voxels passed in (one call), to
# match c01_apply_combat.py's whole-brain-pooling choice instead of the
# reference's per-10k-chunk pooling (docs/explanation/combat-method.md).
# ---------------------------------------------------------------------------


def reference_apply_combat_eb(Y, covars, batch_full, hc_mask, prior_valid, grand_mean,
                               beta_bio, sigma, unique_batches, min_per_batch_hc, n_iter,
                               conv_tol):
    n_subj, n_vox = Y.shape
    Yc = Y.copy()

    gamma_hat = {b: np.full(n_vox, np.nan) for b in unique_batches}
    delta2_hat = {b: np.full(n_vox, np.nan) for b in unique_batches}
    n_hat = {b: np.zeros(n_vox, dtype=int) for b in unique_batches}
    valid_voxels = []
    n_skip_prior = 0
    n_skip_sparse = 0

    for j in range(n_vox):
        if not prior_valid[j]:
            n_skip_prior += 1
            continue

        col = Yc[:, j]
        valid = ~np.isnan(col)
        train = valid & hc_mask
        if train.sum() < min_per_batch_hc * 2:
            n_skip_sparse += 1
            continue

        batch_train = batch_full[train]
        ub, counts = np.unique(batch_train, return_counts=True)
        if len(ub) < 2 or (counts < min_per_batch_hc).any():
            n_skip_sparse += 1
            continue

        gm = grand_mean[j]
        bb = beta_bio[:, j]
        sig = sigma[j]

        stand_mean_train = gm + covars[train] @ bb
        std_resid_train = (col[train] - stand_mean_train) / sig

        for b in ub:
            m = batch_train == b
            gamma_hat[b][j] = float(std_resid_train[m].mean())
            v = float(std_resid_train[m].var(ddof=1))
            delta2_hat[b][j] = max(v, 1e-6)
            n_hat[b][j] = int(m.sum())

        valid_voxels.append(j)

    # Cross-voxel EB hyperparameters, pooled over every voxel in valid_voxels
    # (all voxels this call processed -- "whole brain" for this test).
    eb_params = {}
    for b in unique_batches:
        ok = ~np.isnan(gamma_hat[b])
        g = gamma_hat[b][ok]
        d = delta2_hat[b][ok]
        if len(g) < 2:
            continue
        gamma_bar = float(g.mean())
        tau2 = float(max(g.var(ddof=1), 1e-10))
        m1, m2 = float(d.mean()), float(d.var(ddof=1))
        if m2 > 1e-10 and m1 > 0:
            lam = m1 ** 2 / m2 + 2
            theta = m1 ** 3 / m2 + m1
        else:
            lam, theta = 2.0, 1.0
        eb_params[b] = (gamma_bar, tau2, lam, theta)

    gamma_star_out = {b: np.full(n_vox, np.nan) for b in unique_batches}
    delta_star_out = {b: np.full(n_vox, np.nan) for b in unique_batches}

    for j in valid_voxels:
        col = Yc[:, j]
        valid = ~np.isnan(col)

        gm = grand_mean[j]
        bb = beta_bio[:, j]
        sig = sigma[j]

        batch_train = batch_full[valid & hc_mask]
        ub = np.unique(batch_train)

        gammas_eb, deltas_eb = {}, {}
        for b in ub:
            if b not in eb_params or np.isnan(gamma_hat[b][j]):
                gammas_eb[b] = 0.0
                deltas_eb[b] = 1.0
                continue

            gamma_bar, tau2, lam, theta = eb_params[b]
            g_mom = gamma_hat[b][j]
            d2_mom = delta2_hat[b][j]
            n_b = n_hat[b][j]

            g_star = g_mom
            d2_star = d2_mom
            for _ in range(n_iter):
                g_new = (d2_star * gamma_bar + n_b * tau2 * g_mom) / (d2_star + n_b * tau2)
                ss = (n_b - 1) * d2_mom + n_b * (g_mom - g_new) ** 2
                d2_new = (theta + 0.5 * ss) / (n_b / 2.0 + lam - 1.0)
                if abs(g_new - g_star) < conv_tol and abs(d2_new - d2_star) < conv_tol:
                    g_star, d2_star = g_new, d2_new
                    break
                g_star, d2_star = g_new, d2_new

            gammas_eb[b] = g_star
            deltas_eb[b] = max(float(np.sqrt(max(d2_star, 0.0))), 1e-6)
            gamma_star_out[b][j] = g_star
            delta_star_out[b][j] = deltas_eb[b]

        stand_mean_valid = gm + covars[valid] @ bb
        r_valid = (col[valid] - stand_mean_valid) / sig
        batch_valid = batch_full[valid]
        g_arr = np.array([gammas_eb.get(b, 0.0) for b in batch_valid])
        d_arr = np.array([deltas_eb.get(b, 1.0) for b in batch_valid])
        Yc[valid, j] = (r_valid - g_arr) / d_arr * sig + stand_mean_valid

    return dict(
        Y_corrected=Yc,
        gamma_hat=gamma_hat,
        delta2_hat=delta2_hat,
        n_hat=n_hat,
        valid_voxels=set(valid_voxels),
        eb_params=eb_params,
        gamma_star=gamma_star_out,
        delta_star=delta_star_out,
        n_skip_prior=n_skip_prior,
        n_skip_sparse=n_skip_sparse,
    )


# ---------------------------------------------------------------------------
# Synthetic data
# ---------------------------------------------------------------------------


def make_synthetic(seed=0, n_subj=50, n_vox=200, chunk_size=100):
    rng = np.random.default_rng(seed)

    batches = np.array(["A", "B", "C"])
    batch_full = rng.choice(batches, size=n_subj)
    # Force at least min_per_batch_hc*2 HC rows overall and every batch
    # represented among HC, so the gate isn't trivially failing everywhere.
    hc_mask = rng.random(n_subj) < 0.7
    for b in batches:
        idx = np.where(batch_full == b)[0]
        if idx.size:
            hc_mask[idx[: max(2, idx.size // 2)]] = True

    age = rng.normal(60, 10, size=n_subj)
    sex = rng.integers(0, 2, size=n_subj).astype(np.float64)
    covars = np.column_stack([age, sex])

    grand_mean = rng.normal(0.3, 0.05, size=n_vox)
    beta_bio = np.column_stack(
        [rng.normal(0, 0.002, size=n_vox), rng.normal(0, 0.01, size=n_vox)]
    ).T  # (2, n_vox)
    sigma = rng.uniform(0.02, 0.05, size=n_vox)

    # A handful of voxels the "prior" doesn't cover at all.
    prior_valid = np.ones(n_vox, dtype=bool)
    prior_valid[:5] = False

    # Batch effects to recover: true gamma/delta per batch.
    true_gamma = {b: rng.normal(0, 0.5, size=n_vox) for b in batches}
    true_delta = {b: rng.uniform(0.7, 1.4, size=n_vox) for b in batches}

    stand_mean = grand_mean[None, :] + covars @ beta_bio
    noise = rng.normal(0, 1.0, size=(n_subj, n_vox))
    Y = np.empty((n_subj, n_vox))
    for i in range(n_subj):
        b = batch_full[i]
        Y[i] = stand_mean[i] + (true_delta[b] * noise[i] + true_gamma[b]) * sigma

    # A few voxels deliberately sparse in one batch, to exercise the
    # skipped-sparse-batch gate.
    sparse_cols = [10, 11, 12]
    for j in sparse_cols:
        keep = np.where((batch_full == "C") & hc_mask)[0]
        if keep.size > 1:
            Y[keep[1:], j] = np.nan  # leave just 1 HC "C" subject at this voxel

    # A sprinkling of missing data (zeros, VoxNorm's out-of-brain convention).
    zero_frac = 0.03
    zero_mask = rng.random((n_subj, n_vox)) < zero_frac
    Y[zero_mask] = 0.0

    boundaries = [(s, min(s + chunk_size, n_vox)) for s in range(0, n_vox, chunk_size)]

    return dict(
        Y=Y, covars=covars, batch_full=batch_full, hc_mask=hc_mask, prior_valid=prior_valid,
        grand_mean=grand_mean, beta_bio=beta_bio, sigma=sigma, unique_batches=batches,
        boundaries=boundaries,
    )


# ---------------------------------------------------------------------------
# Comparison harness
# ---------------------------------------------------------------------------


def run_case(label, min_per_batch_hc, n_iter, conv_tol, seed=0):
    print(f"--- {label} (min_per_batch_hc={min_per_batch_hc}, n_iter={n_iter}, "
          f"conv_tol={conv_tol}) ---")
    d = make_synthetic(seed=seed)
    Y0 = d["Y"].copy()
    zero_mask = Y0 == 0

    Yv = Y0.copy()
    Yv[zero_mask] = np.nan
    Yr_input = Yv.copy()

    ref = reference_apply_combat_eb(
        Yr_input, d["covars"], d["batch_full"], d["hc_mask"], d["prior_valid"],
        d["grand_mean"], d["beta_bio"], d["sigma"], d["unique_batches"], min_per_batch_hc,
        n_iter, conv_tol,
    )

    unique_batches, B = combat.build_batch_dummy(d["batch_full"])
    assert list(unique_batches) == list(d["unique_batches"]), "batch ordering mismatch"

    gamma_hat, delta2_hat, n_hat, valid_voxels, n_skip_prior, n_skip_sparse = combat.pass1_moments(
        Yv, d["covars"], d["beta_bio"], d["grand_mean"], d["sigma"], d["hc_mask"],
        unique_batches, B, d["prior_valid"], min_per_batch_hc, d["boundaries"],
    )

    ok = True

    ref_valid = ref["valid_voxels"]
    vec_valid = set(np.where(valid_voxels)[0].tolist())
    if ref_valid != vec_valid:
        ok = False
        print(f"  FAIL valid_voxels mismatch: ref-only={sorted(ref_valid - vec_valid)[:10]} "
              f"vec-only={sorted(vec_valid - ref_valid)[:10]}")
    else:
        print(f"  OK valid_voxels match ({len(vec_valid)} voxels)")

    if n_skip_prior != ref["n_skip_prior"] or n_skip_sparse != ref["n_skip_sparse"]:
        ok = False
        print(f"  FAIL skip counts: vec=({n_skip_prior},{n_skip_sparse}) "
              f"ref=({ref['n_skip_prior']},{ref['n_skip_sparse']})")
    else:
        print(f"  OK skip counts match (no_prior={n_skip_prior}, sparse={n_skip_sparse})")

    for bi, b in enumerate(unique_batches):
        rg, rd, rn = ref["gamma_hat"][b], ref["delta2_hat"][b], ref["n_hat"][b]
        vg, vd, vn = gamma_hat[bi], delta2_hat[bi], n_hat[bi]
        defined = ~np.isnan(rg)
        if not np.allclose(np.isnan(rg), np.isnan(vg)):
            ok = False
            print(f"  FAIL batch {b}: gamma_hat nan-pattern mismatch")
            continue
        if not np.allclose(rg[defined], vg[defined], rtol=1e-10, atol=1e-12):
            ok = False
            print(f"  FAIL batch {b}: gamma_hat values differ")
        if not np.allclose(rd[defined], vd[defined], rtol=1e-10, atol=1e-12):
            ok = False
            print(f"  FAIL batch {b}: delta2_hat values differ")
        if not np.array_equal(rn[defined], vn[defined]):
            ok = False
            print(f"  FAIL batch {b}: n_hat values differ")
    if ok:
        print("  OK gamma_hat/delta2_hat/n_hat match")

    eb_params = combat.cross_voxel_eb_params(gamma_hat, delta2_hat)
    for bi, b in enumerate(unique_batches):
        in_ref = b in ref["eb_params"]
        in_vec = bi in eb_params
        if in_ref != in_vec:
            ok = False
            print(f"  FAIL batch {b}: eb_params presence mismatch (ref={in_ref}, vec={in_vec})")
            continue
        if in_ref:
            rp = np.array(ref["eb_params"][b])
            vp = np.array(eb_params[bi])
            if not np.allclose(rp, vp, rtol=1e-10, atol=1e-12):
                ok = False
                print(f"  FAIL batch {b}: eb_params differ: ref={rp} vec={vp}")
    if ok:
        print("  OK eb_params match")

    gamma_star, delta_star = combat.eb_shrinkage(gamma_hat, delta2_hat, n_hat, eb_params, n_iter, conv_tol)
    for bi, b in enumerate(unique_batches):
        rg = ref["gamma_star"][b]
        rd = ref["delta_star"][b]
        vg = gamma_star[bi]
        vd = delta_star[bi]
        defined = ~np.isnan(rg)
        if not np.allclose(np.isnan(rg), np.isnan(vg)):
            ok = False
            print(f"  FAIL batch {b}: gamma_star nan-pattern mismatch")
            continue
        if defined.any() and not np.allclose(rg[defined], vg[defined], rtol=1e-8, atol=1e-10):
            ok = False
            print(f"  FAIL batch {b}: gamma_star values differ "
                  f"(max abs diff={np.max(np.abs(rg[defined]-vg[defined])):.3e})")
        if defined.any() and not np.allclose(rd[defined], vd[defined], rtol=1e-8, atol=1e-10):
            ok = False
            print(f"  FAIL batch {b}: delta_star values differ "
                  f"(max abs diff={np.max(np.abs(rd[defined]-vd[defined])):.3e})")
    if ok:
        print("  OK gamma_star/delta_star match (EB fixed-point + break semantics)")

    Yc = Yv.copy()
    combat.apply_correction(
        Yc, d["covars"], d["beta_bio"], d["grand_mean"], d["sigma"], d["hc_mask"], B,
        gamma_star, delta_star, valid_voxels, d["boundaries"],
    )
    Yc[zero_mask] = 0.0

    Yref_out = ref["Y_corrected"]
    Yref_out[zero_mask] = 0.0

    both_nan = np.isnan(Yc) & np.isnan(Yref_out)
    cmp_mask = ~both_nan
    if not np.allclose(np.isnan(Yc), np.isnan(Yref_out)):
        ok = False
        print("  FAIL corrected-output nan pattern differs")
    elif not np.allclose(Yc[cmp_mask], Yref_out[cmp_mask], rtol=1e-8, atol=1e-10):
        maxdiff = np.max(np.abs(Yc[cmp_mask] - Yref_out[cmp_mask]))
        ok = False
        print(f"  FAIL corrected matrix differs (max abs diff={maxdiff:.3e})")
    else:
        print("  OK corrected output matches end-to-end")

    return ok


def run_plot_case():
    """The combined QC: two markers saved with save_marker_qc, then
    write_combined_qc writes two tables and four non-empty PNGs, one row per
    marker, and removes per-marker files of earlier versions."""
    print("--- combined QC tables and images ---")
    d = make_synthetic(seed=3, n_subj=40, n_vox=60)
    rng = np.random.default_rng(3)
    age = d["covars"][:, 0]
    ub = list(d["unique_batches"])
    shape = (5, 4, 6)
    flat = np.arange(60)
    grid = (flat, shape, rng.random(shape).astype(np.float32))
    counts = rng.integers(0, 8, size=(len(ub), 60))
    prior_valid = rng.random(60) > 0.1
    valid = prior_valid & (counts >= 5).all(axis=0)

    ok = True
    with tempfile.TemporaryDirectory() as qc_dir:
        open(os.path.join(qc_dir, "gamma_FA.nii.gz"), "w").close()
        open(os.path.join(qc_dir, "stats_FA.tsv"), "w").close()
        for marker in ("MD", "FA"):
            Y_pre = d["Y"].copy()
            Y_post = Y_pre + rng.normal(0, 0.01, size=Y_pre.shape)
            rows = [("marker", "", marker), ("n_subjects", "", 40), ("scale_check", "", "ok")]
            for b in ub:
                rows += [("ukb_resid_mean_pre", b, 0.2), ("ukb_resid_sd_pre", b, 0.8),
                         ("ukb_resid_mean_post", b, 0.0), ("ukb_resid_sd_post", b, 0.95)]
            stats = pd.DataFrame(rows, columns=["stat", "batch", "value"])
            all_cls, batch_cls = combat.skipped_voxel_classes(counts, prior_valid, valid, 5)
            combat.save_marker_qc(qc_dir, marker, stats, Y_pre, Y_post, d["hc_mask"],
                                  d["batch_full"], age, ub, all_cls, batch_cls, 5)
        written = combat.write_combined_qc(qc_dir, grid=grid)
        names = sorted(os.path.basename(p) for p in written)
        expected = sorted(["stats.tsv", "stats_by_batch.tsv", "prepost_by_batch.png",
                           "age_prepost.png", "batch_var_reduction.png", "skipped_voxels.png"])
        if names != expected:
            ok = False
            print(f"  FAIL wrote {names}, expected {expected}")
        for p in written:
            if os.path.getsize(p) == 0:
                ok = False
                print(f"  FAIL {os.path.basename(p)} is empty")
        stats = pd.read_csv(os.path.join(qc_dir, "stats.tsv"), sep="\t")
        if list(stats["marker"]) != ["FA", "MD"]:
            ok = False
            print(f"  FAIL stats.tsv markers {list(stats['marker'])}, expected FA, MD in order")
        if stats["ukb_resid_worst_sd_post"].tolist() != [0.95, 0.95]:
            ok = False
            print("  FAIL stats.tsv worst-batch SD")
        by_batch = pd.read_csv(os.path.join(qc_dir, "stats_by_batch.tsv"), sep="\t")
        if len(by_batch) != 2 * len(ub):
            ok = False
            print(f"  FAIL stats_by_batch.tsv has {len(by_batch)} rows, expected {2 * len(ub)}")
        left = {"gamma_FA.nii.gz", "stats_FA.tsv"} & set(os.listdir(qc_dir))
        if left:
            ok = False
            print(f"  FAIL old per-marker files not removed: {sorted(left)}")
        if ok:
            print("  OK two tables and four non-empty PNGs, markers in order, old files removed")
    return ok


def run_demographics_case():
    """The demographics contract: hc_adaptation and qc both required, qc == 0
    rows out of the adaptation sample (but kept), --hc-one-per-subject
    oldest|youngest, and a batch with too few adaptation rows left out."""
    import pandas as pd

    print("--- demographics: hc_adaptation, qc, --hc-one-per-subject")
    ok = True

    def check(label, cond, detail=""):
        nonlocal ok
        print(f"  {'OK' if cond else 'FAIL'} {label}" + (f" ({detail})" if not cond and detail else ""))
        ok &= bool(cond)

    def refused(label, fn, needle):
        try:
            fn()
        except SystemExit as e:
            check(label, needle in str(e), str(e))
            return
        check(label, False, "no error")

    # Batches A and B: 2 controls each, with s1 scanned twice (age 70, 72).
    header = "id\ttimepoint\tage\tsex\tbatch\thc_adaptation\tqc\n"
    rows = [
        ("s1", "t1", 70, "M", "A", 1, 1),
        ("s1", "t2", 72, "M", "A", 1, 1),
        ("s2", "t1", 65, "F", "A", 1, 1),
        ("s3", "t1", 60, "F", "B", 1, 1),
        ("s4", "t1", 61, "M", "B", 1, 1),
        ("s5", "t1", 75, "M", "B", 0, 1),
    ]
    ids = pd.DataFrame([(r[0], r[1]) for r in rows], columns=["id", "timepoint"])

    with tempfile.TemporaryDirectory() as d:
        def load(rs, one=None, hdr=header, minimum=2):
            path = os.path.join(d, "demo.tsv")
            with open(path, "w") as f:
                f.write(hdr + "".join("\t".join(map(str, r)) + "\n" for r in rs))
            return combat.load_and_validate_demographics(path, ids, minimum, one)

        demo = load(rows)
        check("all six rows kept", len(demo) == 6)
        demo = load(rows + [("s9", "t1", 66, "F", "A", 1, 1)])
        check("a scan not in the matrix is dropped",
              len(demo) == 6 and "s9" not in set(demo["id"]))
        check("adaptation = hc_adaptation & qc",
              list(combat.adaptation_mask(demo)) == [True] * 5 + [False])

        old = load(rows, "oldest", minimum=1)
        check("oldest keeps s1's age-72 scan",
              list(old["hc_adaptation"][:2]) == [0, 1], str(list(old["hc_adaptation"])))
        young = load(rows, "youngest", minimum=1)
        check("youngest keeps s1's age-70 scan",
              list(young["hc_adaptation"][:2]) == [1, 0], str(list(young["hc_adaptation"])))

        qc0 = [r if r[:2] != ("s1", "t1") else r[:6] + (0,) for r in rows]
        demo = load(qc0, "youngest", minimum=1)
        check("a qc == 0 scan never displaces a usable one",
              list(combat.adaptation_mask(demo)[:2]) == [False, True],
              str(list(combat.adaptation_mask(demo))))

        refused("qc == 0 rows do not count toward --min-per-batch-hc",
                lambda: load([r if r[0] != "s3" else r[:6] + (0,) for r in rows]),
                "need >= 2 'batch' levels")
        refused("missing qc column refused",
                lambda: load([r[:6] for r in rows], hdr=header.replace("\tqc", "")), "'qc'")
        refused("old 'hc' column refused with a rename hint",
                lambda: load(rows, hdr=header.replace("hc_adaptation", "hc")),
                "now called 'hc_adaptation'")
        refused("qc other than 0/1 refused",
                lambda: load([r[:6] + ("pass",) for r in rows]), "'qc' must be 0 or 1")

        # Batch C: one row, no adaptation rows
        orphan = rows + [("s6", "t1", 80, "F", "C", 0, 1)]
        ids = pd.DataFrame([(r[0], r[1]) for r in orphan], columns=["id", "timepoint"])
        demo = load(orphan)
        check("a batch with too few adaptation rows is left out, rows and all",
              len(demo) == 6 and "C" not in set(demo["batch"])
              and demo.attrs["excluded_batches"] == {"C": 0}, str(demo.attrs))
    return ok


def run_incomplete_case():
    """incomplete_scans (step 1 unfinished, or no map for the measure) and
    read_voxel_parquet(rows=...), the two pieces that leave scans out."""
    from nm_matrix import incomplete_scans, read_voxel_parquet, write_voxel_matrix

    print("--- incomplete scans and row selection")
    ok = True
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "qc"))
        os.makedirs(os.path.join(d, "matrices"))
        with open(os.path.join(d, "qc", "qc_summary.tsv"), "w") as f:
            f.write("id\ttimepoint\tanat_run\n"
                    "s1\tt1\tfinished\ns2\tt1\tINCOMPLETE\ns3\tt1\tfinished\n")
        with open(os.path.join(d, "manifest_completeness.tsv"), "w") as f:
            f.write("id\ttimepoint\tFA\tISOVF\n"
                    "s1\tt1\t1\t1\ns2\tt1\t1\t1\ns3\tt1\t1\t0\n")
        mdir = os.path.join(d, "matrices")
        fa = incomplete_scans(mdir, ["FA"])
        isovf = incomplete_scans(mdir, ["ISOVF"])
        for label, cond in (
            ("unfinished step 1 is incomplete for every marker",
             set(fa) == {("s2", "t1")}),
            ("a missing map is incomplete for that marker only",
             set(isovf) == {("s2", "t1"), ("s3", "t1")}),
        ):
            print(f"  {'OK' if cond else 'FAIL'} {label}")
            ok &= cond
        try:
            incomplete_scans(mdir, ["OD"])
            cond = False
        except ValueError:
            cond = True
        print(f"  {'OK' if cond else 'FAIL'} an unknown measure is refused")
        ok &= cond

        mat = np.arange(12, dtype=np.float32).reshape(4, 3)
        path = os.path.join(d, "m.parquet")
        write_voxel_matrix(path, mat, np.float32)
        got = read_voxel_parquet(path, dtype=np.float32, rows=np.array([3, 0]))
        cond = np.array_equal(got, mat[[3, 0]])
        print(f"  {'OK' if cond else 'FAIL'} read_voxel_parquet(rows=) keeps those rows, in order")
        ok &= cond
    return ok


def _write_build(root, d, ids, keep_rows, marker="FA"):
    """A minimal step 2 build under root: matrices/<marker>.parquet and its
    ids file, qc/qc_summary.tsv and manifest_completeness.tsv, every scan
    complete. keep_rows selects (and orders) the rows of d['Y']."""
    from nm_matrix import write_voxel_matrix

    mdir = os.path.join(root, "matrices")
    os.makedirs(mdir, exist_ok=True)
    os.makedirs(os.path.join(root, "qc"), exist_ok=True)
    write_voxel_matrix(os.path.join(mdir, f"{marker}.parquet"), d["Y"][keep_rows], np.float32)
    rows = [ids[i] for i in keep_rows]
    with open(os.path.join(mdir, f"ids_{marker}.txt"), "w") as f:
        f.write("".join(f"{i}\t{t}\n" for i, t in rows))
    with open(os.path.join(root, "qc", "qc_summary.tsv"), "w") as f:
        f.write("id\ttimepoint\tanat_run\n" + "".join(f"{i}\t{t}\tfinished\n" for i, t in rows))
    with open(os.path.join(root, "manifest_completeness.tsv"), "w") as f:
        f.write(f"id\ttimepoint\t{marker}\n" + "".join(f"{i}\t{t}\t1\n" for i, t in rows))
    return mdir


def _write_demographics(path, d, ids, rows, adaptation=True, batch_of=None):
    cols = ["id", "timepoint", "age", "sex", "batch"] + (["hc_adaptation", "qc"] if adaptation else [])
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for i in rows:
            b = batch_of(i) if batch_of else d["batch_full"][i]
            vals = [ids[i][0], ids[i][1], f"{d['covars'][i, 0]:.6f}",
                    "M" if d["covars"][i, 1] == 1 else "F", b]
            if adaptation:
                vals += [str(int(d["hc_mask"][i])), "1"]
            f.write("\t".join(vals) + "\n")


def run_fit_apply_case():
    """--mode fit saves a model; --mode apply with it reproduces the fit's
    output exactly, row for row, on all the scans, on a subset, and without
    the hc_adaptation/qc columns; a batch the model does not know is left
    out; a model for another marker is refused."""
    import json

    from nm_matrix import read_voxel_parquet

    print("--- fit saves a model; apply reproduces the fit")
    ok = True

    def check(label, cond, detail=""):
        nonlocal ok
        print(f"  {'OK' if cond else 'FAIL'} {label}" + (f" ({detail})" if not cond and detail else ""))
        ok &= bool(cond)

    d = make_synthetic(seed=11, n_subj=50, n_vox=200, chunk_size=100)
    n = d["Y"].shape[0]
    ids = [(f"s{i:02d}", "t1") for i in range(n)]

    with tempfile.TemporaryDirectory() as tmp:
        priors = os.path.join(tmp, "priors")
        os.makedirs(priors)
        for c, (s, e) in enumerate(d["boundaries"]):
            with open(os.path.join(priors, f"prior_FA_c{c}.json"), "w") as f:
                json.dump({"grand_mean": d["grand_mean"][s:e].tolist(),
                           "beta_bio": d["beta_bio"][:, s:e].tolist(),
                           "sigma": d["sigma"][s:e].tolist(),
                           "valid": d["prior_valid"][s:e].tolist(),
                           "bio_covariate_names": ["age", "sex"]}, f)

        fit_root = os.path.join(tmp, "fit")
        fit_dir = _write_build(fit_root, d, ids, list(range(n)))
        demo_fit = os.path.join(tmp, "demo_fit.tsv")
        _write_demographics(demo_fit, d, ids, range(n))
        fit_out = os.path.join(tmp, "fit_combat")
        models = os.path.join(fit_out, "models")
        combat.main(["--mode", "fit", "--marker", "FA", "--matrices-dir", fit_dir,
                     "--output-dir", fit_out,
                     "--priors-dir", priors, "--demographics", demo_fit,
                     "--models-out", models, "--min-per-batch-hc", "5"])
        fitted = read_voxel_parquet(os.path.join(fit_out, "matrices", "FA_combat.parquet"),
                                    dtype=np.float32)
        check("fit wrote its QC data under the output folder",
              os.path.isfile(os.path.join(fit_out, "qc", ".markers", "stats_FA.tsv")))
        check("fit wrote the model", os.path.isfile(os.path.join(models, "FA.npz")))

        model = combat.load_model(os.path.join(models, "FA.npz"), "FA")
        prior = combat.load_prior(priors, "FA")
        same = all(np.array_equal(model["prior"][k], prior[k])
                   for k in ("grand_mean", "beta_bio", "sigma", "valid"))
        check("the model holds the prior arrays and chunks",
              same and model["prior"]["boundaries"] == prior["boundaries"])
        check("the model records the batches and settings",
              model["batches"] == ["A", "B", "C"]
              and model["meta"]["min_per_batch_hc"] == 5, str(model["meta"]))

        # 1. The same scans
        same_root = os.path.join(tmp, "same")
        same_dir = _write_build(same_root, d, ids, list(range(n)))
        same_out = os.path.join(tmp, "same_combat")
        combat.main(["--mode", "apply", "--marker", "FA", "--matrices-dir", same_dir,
                     "--output-dir", same_out,
                     "--demographics", demo_fit, "--models", models])
        got = read_voxel_parquet(os.path.join(same_out, "matrices", "FA_combat.parquet"),
                                 dtype=np.float32)
        check("apply on the fit's scans gives the fit's output exactly",
              np.array_equal(got, fitted),
              f"max abs diff {np.nanmax(np.abs(got - fitted)):.3e}")

        # 2. A subset, reordered, plus a scan from a batch the model never saw
        keep = [40, 3, 17, 29, 8]
        new = n  # one more scan, batch "D"
        d2 = dict(d, Y=np.vstack([d["Y"], d["Y"][:1]]),
                  covars=np.vstack([d["covars"], d["covars"][:1]]),
                  batch_full=np.append(d["batch_full"], "D"),
                  hc_mask=np.append(d["hc_mask"], False))
        ids2 = ids + [("s_new", "t1")]
        sub_root = os.path.join(tmp, "subset")
        sub_dir = _write_build(sub_root, d2, ids2, keep + [new])
        demo_sub = os.path.join(tmp, "demo_sub.tsv")
        _write_demographics(demo_sub, d2, ids2, keep + [new], adaptation=False)
        out = io.StringIO()
        sub_out = os.path.join(tmp, "subset_combat")
        with contextlib.redirect_stdout(out):
            combat.main(["--mode", "apply", "--marker", "FA", "--matrices-dir", sub_dir,
                         "--output-dir", sub_out,
                         "--demographics", demo_sub, "--models", models])
        got = read_voxel_parquet(os.path.join(sub_out, "matrices", "FA_combat.parquet"),
                                 dtype=np.float32)
        got_ids = pd.read_csv(os.path.join(sub_out, "matrices", "ids_FA_combat.txt"),
                              sep="\t", header=None)
        check("a batch the model does not know is left out",
              list(got_ids[0]) == [ids[i][0] for i in keep], str(list(got_ids[0])))
        check("each scan is corrected as in the fit (no hc_adaptation/qc columns needed)",
              np.array_equal(got, fitted[keep]))
        check("apply writes no QC data",
              not os.path.exists(os.path.join(sub_out, "qc")))
        check("the summary reports the batch left out",
              "1 from batches the models do not know (D)" in out.getvalue(), out.getvalue())

        # 3. A model saved for another marker
        os.rename(os.path.join(models, "FA.npz"), os.path.join(models, "MD.npz"))
        try:
            combat.load_model(os.path.join(models, "MD.npz"), "MD")
            check("a model for another marker is refused", False, "no error")
        except SystemExit as e:
            check("a model for another marker is refused", "not MD" in str(e), str(e))
    return ok


def main():
    all_ok = True
    all_ok &= run_case("default settings", min_per_batch_hc=5, n_iter=100, conv_tol=1e-4)
    all_ok &= run_case("tight iteration budget (tests break-on-convergence freezing)",
                        min_per_batch_hc=5, n_iter=3, conv_tol=1e-2)
    all_ok &= run_case("generous iteration budget", min_per_batch_hc=5, n_iter=200, conv_tol=1e-6)
    all_ok &= run_case("stricter min-per-batch-hc gate", min_per_batch_hc=8, n_iter=100, conv_tol=1e-4)
    all_ok &= run_case("different seed", min_per_batch_hc=5, n_iter=100, conv_tol=1e-4, seed=7)
    all_ok &= run_plot_case()
    all_ok &= run_demographics_case()
    all_ok &= run_incomplete_case()
    all_ok &= run_fit_apply_case()

    print()
    if all_ok:
        print("ALL CHECKS PASSED")
        return 0
    else:
        print("SOME CHECKS FAILED -- see above")
        return 1


if __name__ == "__main__":
    sys.exit(main())
