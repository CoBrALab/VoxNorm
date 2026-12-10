#!/usr/bin/env python
"""n03_qc_figures_selftest.py -- checks for n03_qc_figures.py.

The figures are only as right as the numbers behind them, and a wrong number
there looks plausible: a skewness without the bias correction, a band that
does not contain the calibrated value, a clamping % with the wrong
denominator, or a control flag applied to the wrong rows. This test checks
those numbers against scipy and against counts built by hand, then runs the
whole script on a tiny synthetic run (a 40^3 grid, a dozen scans) and checks
that every output is written.

Usage:
  env/.venv/bin/python src/normative/n03_qc_figures_selftest.py
"""

import os
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
import n03_qc_figures as n3  # noqa: E402
from nm_matrix import write_voxel_matrix  # noqa: E402

FAILURES = []


def check(name, condition, detail=""):
    if condition:
        print(f"  ok    {name}")
    else:
        print(f"  FAIL  {name}  {detail}")
        FAILURES.append(name)


# ---------------------------------------------------------------------------

def test_moments():
    from scipy import stats

    print("z_moments against scipy")
    rng = np.random.default_rng(1)
    x = rng.gamma(2.0, size=(60, 5))
    x[3, 1] = np.nan  # one control not scored at voxel 1
    x[:, 4] = np.nan  # voxel 4 not scored at all
    m = n3.z_moments(x)
    col = x[~np.isnan(x[:, 1]), 1]
    check("n counts scored controls", m["n"][1] == 59 and m["n"][0] == 60 and m["n"][4] == 0)
    check("SD is the sample SD (ddof 1)", np.isclose(m["z_sd"][1], col.std(ddof=1)))
    check("skewness = scipy bias=False",
          np.isclose(m["z_skewness"][1], stats.skew(col, bias=False)))
    check("kurtosis = scipy excess, bias=False",
          np.isclose(m["z_kurtosis"][1], stats.kurtosis(col, bias=False)))
    check("Shapiro W = scipy", np.isclose(m["z_ShapiroW"][1], stats.shapiro(col)[0]))
    check("% past 1.96", np.isclose(m["z_gt196"][1], 100 * np.mean(np.abs(col) > n3.Z95)))
    check("unscored voxel is NaN everywhere",
          all(np.isnan(m[k][4]) for k in ("z_sd", "z_skewness", "z_ShapiroW", "z_gt196",
                                          "z_MACE")))
    u = stats.norm.cdf(col)
    mace = np.mean([abs(c - np.mean(u <= c)) for c in n3.CENTILES])
    check("z MACE = mean |centile - share below it|", np.isclose(m["z_MACE"][1], mace))


def test_bands():
    print("sampling bands")
    b = n3.bands(np.array([30.0, 364.0, 5000.0]))
    lo, hi = b["z_sd"]
    check("SD band contains 1", np.all(lo < 1) and np.all(hi > 1))
    check("SD band narrows with n", (hi - lo)[0] > (hi - lo)[1] > (hi - lo)[2])
    lo, hi = b["z_gt196"]
    check("1.96 band contains 5 %", np.all(lo <= 5) and np.all(hi >= 5))
    lo, hi = b["z_gt258"]
    check("2.58 band contains 1 %", np.all(lo <= 1) and np.all(hi >= 1))
    # Calibrated data should be flagged about 1 % of the time.
    rng = np.random.default_rng(2)
    z = rng.standard_normal((200, 4000))
    m = n3.z_moments(z)
    b = n3.bands(m["n"])
    flagged = (m["z_sd"] < b["z_sd"][0]) | (m["z_sd"] > b["z_sd"][1])
    check("calibrated N(0,1): ~1 % of voxels outside the SD band",
          0.002 < flagged.mean() < 0.025, f"{100 * flagged.mean():.2f} %")
    flagged = m["z_MACE"] > b["z_MACE"][1]
    check("calibrated N(0,1): ~1 % of voxels above the MACE null quantile",
          0.002 < flagged.mean() < 0.025, f"{100 * flagged.mean():.2f} %")
    q = n3.mace_null_quantile(np.array([364.0]), 0.99)[0]
    check("MACE null p99 at n = 364 is ~0.035", 0.03 < q < 0.04, f"{q:.4f}")


def test_flags_and_labels():
    print("flags and labels")
    vals = np.array([-0.5, 0.2, np.nan, 2.0])
    m = {"flag": ("lt", 0.0), "name": "EXPV", "key": "EXPV"}
    check("lt", list(n3.flag_values(m, vals, None) & np.isfinite(vals)) == [True, False, False, False])
    m = {"flag": ("abs_gt", 1.0), "name": "z skewness", "key": "z_skewness"}
    check("abs_gt", list(n3.flag_values(m, vals, None) & np.isfinite(vals)) == [False, False, False, True])
    check("abs_gt label", n3.flag_label(m, None, 0) == "% voxels |z skewness| > 1")
    m = {"flag": ("lt", 0.9), "name": "z Shapiro W", "key": "z_ShapiroW"}
    check("lt label", n3.flag_label(m, None, 0) == "% voxels z Shapiro W < 0.9")
    cols = ["vox", "EXPV_cv_mean", "EXPV_cv_median", "EXPV_cv_sd"]
    check("CV metrics: the median over folds", n3.fit_suffix(pd.DataFrame(columns=cols))[0] == "_cv_median")
    check("CV metrics: the mean for older runs",
          n3.fit_suffix(pd.DataFrame(columns=["vox", "EXPV_cv_mean"]))[0] == "_cv_mean")
    m = {"flag": ("band", None), "name": "z SD", "key": "z_sd"}
    lab = n3.flag_label(m, (0.905, 1.1), 364)
    check("band label states the band and n", "[0.905, 1.1]" in lab and "n = 364" in lab, lab)


# ---------------------------------------------------------------------------
# A whole run on a tiny grid
# ---------------------------------------------------------------------------

def make_run(root):
    """A 40^3 grid, 2 mm voxels centred on 0 mm, 600 voxels, 12 scans (5
    controls). Returns the paths and what the clamping % must come out as."""
    import nibabel as nib
    import pyarrow as pa
    import pyarrow.parquet as pq

    shape = (40, 40, 40)
    affine = np.diag([2.0, 2.0, 2.0, 1.0])
    affine[:3, 3] = -40.0
    rng = np.random.default_rng(3)
    # A block of voxels around the centre, so every slice has some.
    ijk = np.array([(i, j, k) for i in range(14, 26) for j in range(14, 24) for k in range(15, 20)])
    n_vox = len(ijk)
    tpl = np.zeros(shape, np.float32)
    tpl[tuple(ijk.T)] = 1
    tpl_path = os.path.join(root, "tpl.nii.gz")
    nib.save(nib.Nifti1Image(tpl, affine), tpl_path)
    idx = pa.table({"column": np.arange(n_vox), "i": ijk[:, 0], "j": ijk[:, 1], "k": ijk[:, 2]})
    idx = idx.replace_schema_metadata({b"nifti_shape": b"40,40,40"})
    idx_path = os.path.join(root, "index.parquet")
    pq.write_table(idx, idx_path)

    n_scans, hc = 12, np.array([1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 0])
    ids = pd.DataFrame({"id": [f"sub-{i:02d}" for i in range(n_scans)],
                        "timepoint": ["ses-1"] * n_scans})
    z_dir = os.path.join(root, "res", "z_mat")
    os.makedirs(z_dir)
    os.makedirs(os.path.join(root, "res", "models_metrics"))
    mat_dir = os.path.join(root, "mat")
    os.makedirs(mat_dir)

    z = rng.standard_normal((n_scans, n_vox))
    z[1, :50] = np.nan  # non-control 1 not scored at the first 50 voxels
    csf = np.zeros((n_scans, n_vox))
    wm = np.zeros((n_scans, n_vox))
    csf[3, :100] = 0.2   # non-control 3 clamped at voxels 0-99
    wm[5, 50:150] = -0.1  # non-control 5 clamped at voxels 50-149
    wm[1, :50] = 0.3     # clamped, but not scored there: must not count
    csf[:, 590:] = np.nan  # no CSF covariate at the last 10 voxels
    for name, m in (("zscore", z), ("csf_outside_range", csf), ("wm_outside_range", wm)):
        write_voxel_matrix(os.path.join(z_dir, f"{name}_FA.parquet"), m)
    ids.to_csv(os.path.join(z_dir, "ids_FA.txt"), sep="\t", header=False, index=False)
    scans = ids.assign(hc=hc, Scanner=np.where(np.arange(n_scans) < 6, "A", "B"),
                       Sequence="S", Age=np.linspace(60, 80, n_scans),
                       n_voxels_age_clamped=0, max_age_excess_years=0.0)
    scans.to_csv(os.path.join(z_dir, "scans_FA.tsv"), sep="\t", index=False)

    # Tissue: CSF-dominant in the first 200 voxels, WM in the last 200.
    # The tissue matrices hold an extra scan and their rows in another order.
    pcsf = np.full((n_scans + 1, n_vox), 0.1)
    pwm = np.full((n_scans + 1, n_vox), 0.2)
    pcsf[:, :200] = 0.7
    pwm[:, 400:] = 0.7
    order = np.r_[n_scans, np.arange(n_scans)[::-1]]
    t_ids = pd.concat([ids, pd.DataFrame({"id": ["sub-extra"], "timepoint": ["ses-1"]})],
                      ignore_index=True).iloc[order]
    for stub, m in (("probCSF", pcsf), ("probWM", pwm)):
        write_voxel_matrix(os.path.join(mat_dir, f"{stub}.parquet"), m[order])
        t_ids.to_csv(os.path.join(mat_dir, f"ids_{stub}.txt"), sep="\t", header=False, index=False)

    metrics = pd.DataFrame({"vox": np.arange(0, n_vox, 2)})  # every other voxel modelled
    metrics["EXPV_insample"] = np.where(metrics["vox"] < 100, -0.3, 0.3)
    for col in ("Rho", "SMSE", "MSLL", "MACE"):
        metrics[f"{col}_insample"] = 0.5
    metrics["n_predicted"], metrics["n_hc_extend"] = 12, 5
    metrics["n_unknown_level"] = 0
    # Age: 3 of 12 scans clamped at the WM voxels (400 on), none elsewhere.
    metrics["n_age_clamped"] = np.where(metrics["vox"] >= 400, 3, 0)
    metrics.to_csv(os.path.join(root, "res", "models_metrics", "metrics_FA.tsv"), sep="\t",
                   index=False)

    # Expected clamping, non-controls: scored observations and clamped ones.
    nc = hc == 0
    ok = np.isfinite(z)
    clamped = ok & ((csf != 0) & np.isfinite(csf) | (wm != 0) & np.isfinite(wm))
    expect = 100 * clamped[nc].sum() / ok[nc].sum()
    return dict(res=os.path.join(root, "res"), mat=mat_dir, idx=idx_path, tpl=tpl_path,
                n_vox=n_vox, expect_clamp_nc=expect)


def test_whole_run():
    print("whole run on a tiny grid")
    with tempfile.TemporaryDirectory() as root:
        run = make_run(root)
        rc = n3.main(["--results", run["res"], "--matrices-dir", run["mat"], "--marker", "FA",
                      "--voxel-index", run["idx"], "--template", run["tpl"], "--n-jobs", "2"])
        qc = os.path.join(run["res"], "qc", "normative")
        check("exit 0", rc == 0)
        for f in ("metrics_FA.png", "clamping_FA.png", "calibration_FA.png", "coverage_FA.png",
                  "flags_FA.tsv"):
            p = os.path.join(qc, f)
            check(f"wrote {f}", os.path.exists(p) and os.path.getsize(p) > 0)
        flags = pd.read_csv(os.path.join(qc, "flags_FA.tsv"), sep="\t")

        def get(metric, tissue):
            r = flags[(flags["metric"] == metric) & (flags["tissue"] == tissue)]
            return float(r["pct"].iloc[0]), int(r["n_voxels"].iloc[0])

        pct, n = get("clamp_noncontrols", "all")
        check("non-control clamping % (scored observations only)",
              np.isclose(pct, run["expect_clamp_nc"], atol=1e-3),
              f"{pct} vs {run['expect_clamp_nc']}")
        pct, _ = get("clamp_controls", "all")
        check("controls never clamped here", pct == 0)
        pct, n = get("clamp_age", "WM")
        check("age clamping % from n01's counts", np.isclose(pct, 25.0) and n == 100,
              f"{pct} of {n}")
        pct, _ = get("clamp_age", "CSF")
        check("no age clamping where n01 counted none", pct == 0)
        # EXPV < -0.1 at the modelled voxels below 100: 50 of them, all CSF
        # (voxels 0-199 are CSF-dominant; 100 of them are modelled).
        pct, n = get("EXPV", "CSF")
        check("EXPV flags by tissue", n == 100 and np.isclose(pct, 50.0), f"{pct} of {n}")
        pct, n = get("EXPV", "WM")
        check("tissue from the controls' rows of the reordered tissue matrices",
              n == 100 and pct == 0, f"{pct} of {n}")
        pct, n = get("z_sd", "all")
        check("z rows use the 5 controls at every voxel", n == run["n_vox"])

        # Results from before scans_<marker>.tsv: a clear refusal.
        os.remove(os.path.join(run["res"], "z_mat", "scans_FA.tsv"))
        try:
            n3.main(["--results", run["res"], "--matrices-dir", run["mat"], "--marker", "FA",
                     "--voxel-index", run["idx"], "--template", run["tpl"], "--n-jobs", "1"])
            check("missing scans table refused", False, "no SystemExit")
        except SystemExit as e:
            check("missing scans table refused", "scans_FA.tsv" in str(e) and "--force" in str(e))


def main():
    print("n03_qc_figures.py -- selftest")
    test_moments()
    test_bands()
    test_flags_and_labels()
    test_whole_run()
    print()
    if FAILURES:
        print(f"FAILED: {len(FAILURES)} check(s): {', '.join(FAILURES)}")
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
