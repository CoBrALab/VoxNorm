#!/usr/bin/env python3
"""n03_qc_figures.py — QC figures for one marker's normative run.

Reads what n01 wrote and draws four figures and one table under
<results>/qc/normative/:

  metrics_<marker>.png      one row per QC metric. Each row: the metric's
                            distribution over voxels by dominant tissue
                            (ridges), the % of voxels past the metric's
                            threshold by tissue (bars; the title states the
                            threshold), and the metric on 5 brain slices.
  clamping_<marker>.png     the same layout for the % of scans whose
                            covariates were outside the model's support and
                            clamped: tissue (probCSF or probWM) for controls
                            and for the other scans, then age for all scans.
                            Scale fixed at 0-10 % of scans.
  calibration_<marker>.png  are the controls' z-scores N(0, 1)? Pooled
                            histogram and QQ plot, each scan's mean z vs age,
                            and each control scan's mean and SD of z by
                            scanner level.
  coverage_<marker>.png     where z is missing or extrapolated: voxels not
                            modelled, controls in the fit, unknown batch
                            levels (and failed CV splits).
  flags_<marker>.tsv        the numbers behind the bars.

Which z: zscoreOOF_<marker>.parquet when it exists (n01 --cv: the controls'
out-of-fold z), else zscore_<marker>.parquet, whose control rows are
in-sample under --mode extend (they fitted the extension, so their z is too
narrow; the figures say so). Which fit metrics: <stat>_cv_median under --cv
(the median over folds; _cv_mean for older runs),
else <stat>_insample (extend) or <stat>_hc (--mode apply).

Controls are the scans with hc == 1 in z_mat/scans_<marker>.tsv: n01's own
selection (hc_adaptation == 1 and qc == 1, one scan per control id).

Thresholds and the reason for each are in the METRICS table below.
The z SD, |z| exceedance and z MACE rows use a band, not a fixed cut: the 99 %
sampling interval of a perfectly calibrated voxel with that voxel's number
of controls (chi-square for the SD, binomial for the rates, simulation
for MACE). With a few
hundred controls a fixed band such as SD in [0.95, 1.05] flags a large
share of voxels that are fine.

Usage:
  n03_qc_figures.py --results DIR --matrices-dir DIR --marker M
                    [--voxel-index PARQUET] [--template NIFTI] [--n-jobs N]
                    [--out-dir DIR]
"""
import argparse
import os
import sys
import time
import warnings

# One BLAS/OpenMP thread per process: the work is spread over a process pool
# (--n-jobs), and numpy's own threads would only compete with it.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import nm_qcplot as qp  # noqa: E402  (sets the Agg backend)
import matplotlib.pyplot as plt  # noqa: E402

TISSUES = qp.TISSUES
GROUPS = ("controls", "non-controls")
CLAMP_LABEL = "% voxel x scan observations with probCSF or probWM clamped"
COV_BAND = 0.99  # sampling interval for the z SD and exceedance bands
Z95, Z99 = 1.959964, 2.575829

# ---------------------------------------------------------------------------
# Thresholds and plot settings, one row per metric.
#   kind     fit: a column of metrics_<marker>.tsv; z: computed here from the
#            controls' z; clamp: % of scans with a tissue covariate clamped
#   flag     ("lt", x) / ("gt", x) / ("abs_gt", x); ("band", None): outside
#            the per-voxel sampling interval of a calibrated voxel (see the
#            module docstring); ("band_hi", None): above its upper end only
#   xlim     ridge x range; brain: (cmap, vmin, vmax, midpoint or None)
# The rule behind every threshold: flag a voxel only when its value is past
# what a sound model gives by chance, or past a trivial model by a clear
# margin. Fixed cut-offs (EXPV < 0, SMSE > 1, MSLL > 0) flag many voxels
# where age explains little and the metric scatters around its no-signal
# value, and fold-wise MACE is high even for a calibrated voxel on a small
# held-out fold. MACE is therefore taken over all controls' pooled z and
# compared with its null distribution.
# ---------------------------------------------------------------------------
METRICS = [
    dict(key="EXPV", kind="fit", name="EXPV", flag=("lt", -0.1), xlim=(-0.3, 1.0),
         brain=("viridis", 0.0, 0.5, None)),
    dict(key="Rho", kind="fit", name="Rho", flag=("lt", 0.0), xlim=(-0.1, 1.0),
         brain=("viridis", 0.0, 0.75, None)),
    dict(key="SMSE", kind="fit", name="SMSE", flag=("gt", 1.1), xlim=(0.1, 1.3),
         brain=("viridis_r", 0.3, 1.0, None)),
    dict(key="MSLL", kind="fit", name="MSLL", flag=("gt", 0.05), xlim=(-0.8, 0.2),
         brain=("viridis_r", -0.6, 0.0, None)),
    dict(key="z_MACE", kind="z", name="z MACE (all controls)", flag=("band_hi", None),
         xlim=(0.0, 0.1), brain=("viridis_r", 0.0, 0.06, None)),
    dict(key="z_ShapiroW", kind="z", name="z Shapiro W", flag=("lt", 0.9), xlim=(0.8, 1.01),
         brain=("viridis", 0.9, 1.0, None)),
    dict(key="z_skewness", kind="z", name="z skewness", flag=("abs_gt", 1.0), xlim=(-1.5, 1.5),
         brain=("RdBu_r", -1.0, 1.0, 0.0)),
    dict(key="z_kurtosis", kind="z", name="z excess kurtosis", flag=("abs_gt", 1.0),
         xlim=(-1.5, 1.5), brain=("RdBu_r", -1.0, 1.0, 0.0)),
    dict(key="z_sd", kind="z", name="z SD", flag=("band", None), xlim=(0.6, 1.4),
         brain=("RdBu_r", 0.8, 1.2, 1.0)),
    dict(key="z_gt196", kind="z", name="|z| > 1.96 (% of controls)", flag=("band", None),
         xlim=(0.0, 15.0), brain=("RdBu_r", 0.0, 10.0, 5.0), bw=0.25),
    dict(key="z_gt258", kind="z", name="|z| > 2.58 (% of controls)", flag=("band", None),
         xlim=(0.0, 6.0), brain=("RdBu_r", 0.0, 4.0, 1.0), bw=0.35),
    dict(key="clamp_controls", kind="clamp", group="controls",
         name="Tissue covariate clamped,\ncontrols (% of scans)"),
    dict(key="clamp_noncontrols", kind="clamp", group="non-controls",
         name="Tissue covariate clamped,\nnon-controls (% of scans)"),
    dict(key="clamp_age", kind="clamp", group=None,
         name="Age clamped, all scans\n(% of scans scored)"),
]
CLAMP_MAX = 10.0  # % of scans: the clamping rows' x range and colour scale


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    p = argparse.ArgumentParser(description="QC figures for one marker's normative run.")
    p.add_argument("--results", required=True, help="n01's --results folder")
    p.add_argument("--matrices-dir", required=True,
                   help="step 2's matrices/ folder (probCSF, probWM)")
    p.add_argument("--marker", required=True)
    p.add_argument("--voxel-index", default=os.environ.get("NM_MASK_2MM_VOXEL_INDEX"),
                   help="matrix column -> voxel table (default NM_MASK_2MM_VOXEL_INDEX)")
    p.add_argument("--template", default=None,
                   help="NIfTI on the voxel-index grid, for the slice positions "
                        "(default NM_MASK_2MM_DIL2)")
    p.add_argument("--out-dir", default=None, help="default <results>/qc/normative")
    p.add_argument("--n-jobs", type=int, default=0,
                   help="worker processes (default: available CPUs, at most 16)")
    return p.parse_args(argv)


def read_ids(path):
    return pd.read_csv(path, sep="\t", header=None, names=["id", "timepoint"], dtype=str)


def load_scans(z_dir, marker, n_rows):
    path = os.path.join(z_dir, f"scans_{marker}.tsv")
    if not os.path.exists(path):
        raise SystemExit(
            f"Error: {path} not found. It is written by n01 and says "
            f"which scans are controls. Rerun n01 for {marker} (nm_4_normative.sh "
            f"--marker {marker} --force) to make it.")
    scans = pd.read_csv(path, sep="\t", dtype={"id": str, "timepoint": str})
    if len(scans) != n_rows:
        raise SystemExit(f"Error: {path} has {len(scans)} rows; the z matrix has {n_rows}. "
                         "They come from different runs: rerun n01 for this marker.")
    return scans


def fit_suffix(metrics_df):
    cols = set(metrics_df.columns)
    if any(c.endswith("_cv_median") for c in cols):
        return "_cv_median", "CV median over folds"
    if any(c.endswith("_cv_mean") for c in cols):
        # Older n01 runs wrote the mean and SD over folds only.
        return "_cv_mean", "CV mean over folds"
    if any(c.endswith("_insample") for c in cols):
        return "_insample", "in-sample"
    return "_hc", "controls, out-of-sample"


def tissue_rows(matrices_dir, scans):
    """Rows of probCSF / probWM to average for the dominant tissue: the
    controls, or every scan when there are none."""
    use = scans["hc"] == 1 if (scans["hc"] == 1).any() else np.ones(len(scans), bool)
    keys = set(zip(scans.loc[use, "id"], scans.loc[use, "timepoint"]))
    out = {}
    for stub in ("probCSF", "probWM"):
        ids = read_ids(os.path.join(matrices_dir, f"ids_{stub}.txt"))
        out[stub] = np.flatnonzero([(i, t) in keys for i, t in zip(ids["id"], ids["timepoint"])])
    return out


# ---------------------------------------------------------------------------
# One pass over the matrices, in column chunks
# ---------------------------------------------------------------------------
# Every matrix is n_scans x ~300k voxels, often in one row group. Reading it
# whole costs ~1 GB per matrix plus the arrow copy, and a Python loop over
# 300k columns per matrix. So each task reads one range of columns from all
# five matrices at once and returns per-voxel results and per-scan running
# sums only; tasks run in a process pool.

CHUNK_COLS = 10_000
SAMPLE_EVERY = 25  # every 25th voxel's control z goes into the pooled histogram

_Z_KEYS = ("n", "z_sd", "z_skewness", "z_kurtosis", "z_ShapiroW", "z_gt196", "z_gt258",
           "z_MACE")
# n01_blr's centiles. MACE of z: mean over them of |centile - share of
# controls with Phi(z) <= centile|, as n01_blr.evaluate computes it from the
# predicted centiles, but over all controls in one group.
CENTILES = np.array([0.05, 0.25, 0.5, 0.75, 0.95])


def _read_cols(path, c0, c1, rows=None):
    import pyarrow.parquet as pq

    pf = pq.ParquetFile(path)
    tbl = pf.read(columns=pf.schema_arrow.names[c0:c1])
    arr = np.empty((tbl.num_rows if rows is None else len(rows), c1 - c0), dtype=np.float64)
    for j, col in enumerate(tbl.columns):
        v = col.to_numpy()
        arr[:, j] = v if rows is None else v[rows]
    return arr


def z_moments(x):
    """Per-column statistics of x (rows = controls, NaN = not scored): n,
    SD, skewness, excess kurtosis (both bias-corrected, as
    n01_blr.evaluate), Shapiro W, the % of values past |z| 1.96 and 2.58, and
    MACE (see CENTILES)."""
    from scipy import stats

    x = np.where(np.isfinite(x), x, np.nan)
    ok = np.isfinite(x)
    n = ok.sum(axis=0).astype(np.float64)
    out = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.nansum(x, axis=0) / n
        d = np.where(ok, x - mean, 0.0)
        m2 = (d ** 2).sum(axis=0) / n
        m3 = (d ** 3).sum(axis=0) / n
        m4 = (d ** 4).sum(axis=0) / n
        g1 = m3 / m2 ** 1.5
        g2 = m4 / m2 ** 2 - 3.0
        out["n"] = n
        out["z_sd"] = np.where(n > 1, np.sqrt(m2 * n / (n - 1)), np.nan)
        out["z_skewness"] = np.where(n > 2, np.sqrt(n * (n - 1)) / (n - 2) * g1, np.nan)
        out["z_kurtosis"] = np.where(n > 3, ((n + 1) * g2 + 6) * (n - 1) / ((n - 2) * (n - 3)),
                                     np.nan)
        ax = np.where(ok, np.abs(x), 0.0)
        out["z_gt196"] = np.where(n > 0, 100.0 * (ax > Z95).sum(axis=0) / n, np.nan)
        out["z_gt258"] = np.where(n > 0, 100.0 * (ax > Z99).sum(axis=0) / n, np.nan)
        u = stats.norm.cdf(np.where(ok, x, np.inf))  # unscored rows count as above
        emp = np.stack([(u <= c).sum(axis=0) / n for c in CENTILES])
        out["z_MACE"] = np.where(n > 0, np.abs(CENTILES[:, None] - emp).mean(axis=0), np.nan)
    w = np.full(x.shape[1], np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for j in range(x.shape[1]):
            col = x[ok[:, j], j]
            if col.size >= 3 and np.ptp(col) > 0:
                w[j] = stats.shapiro(col)[0]
    out["z_ShapiroW"] = w
    return out


def chunk_stats(task):
    """Everything n03 needs from columns c0:c1 of the matrices."""
    c0, c1, paths, hc, tissue_rows_ = task
    z = _read_cols(paths["z"], c0, c1)
    csf = _read_cols(paths["csf"], c0, c1)
    wm = _read_cols(paths["wm"], c0, c1)
    if not (z.shape == csf.shape == wm.shape) or z.shape[0] != len(hc):
        raise ValueError("the z and outside_range matrices do not match scans_<marker>.tsv")
    ok = np.isfinite(z)
    cl = ok & (((csf != 0) & np.isfinite(csf)) | ((wm != 0) & np.isfinite(wm)))
    res = {"c0": c0, "c1": c1}
    for g, sel in (("controls", hc), ("non-controls", ~hc)):
        res[f"clamp_{g}"] = cl[sel].sum(axis=0)
        res[f"scored_{g}"] = ok[sel].sum(axis=0)
    zz = np.where(ok, z, 0.0)
    res["row_sum"] = zz.sum(axis=1)
    res["row_sumsq"] = (zz ** 2).sum(axis=1)
    res["row_n"] = ok.sum(axis=1)
    z_hc = z[hc]
    res.update(z_moments(z_hc))
    res["sample"] = z_hc[:, ::SAMPLE_EVERY][np.isfinite(z_hc[:, ::SAMPLE_EVERY])].astype(np.float32)
    means = []
    for stub in ("probCSF", "probWM"):
        p = _read_cols(paths[stub], c0, c1, rows=tissue_rows_[stub])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            means.append(np.nanmean(p, axis=0))
    csf_m, wm_m = means
    stack = np.vstack([csf_m, 1.0 - csf_m - wm_m, wm_m])
    res["tissue"] = np.nanargmax(np.nan_to_num(stack, nan=-1.0), axis=0)
    return res


def gather(paths, hc, tissue_rows_, n_vox, n_jobs):
    """Run chunk_stats over every column range and put the pieces together."""
    from concurrent.futures import ProcessPoolExecutor

    tasks = [(c0, min(c0 + CHUNK_COLS, n_vox), paths, hc, tissue_rows_)
             for c0 in range(0, n_vox, CHUNK_COLS)]
    out = {k: np.full(n_vox, np.nan) for k in _Z_KEYS}
    for g in GROUPS:
        out[f"clamp_{g}"] = np.zeros(n_vox)
        out[f"scored_{g}"] = np.zeros(n_vox)
    tissue_idx = np.zeros(n_vox, dtype=int)
    row_sum = np.zeros(len(hc))
    row_sumsq = np.zeros(len(hc))
    row_n = np.zeros(len(hc))
    samples = []
    if n_jobs > 1:
        ex = ProcessPoolExecutor(max_workers=n_jobs)
        results = ex.map(chunk_stats, tasks)
    else:
        ex = None
        results = map(chunk_stats, tasks)
    try:
        for r in results:
            a, b = r["c0"], r["c1"]
            for k in _Z_KEYS:
                out[k][a:b] = r[k]
            for g in GROUPS:
                out[f"clamp_{g}"][a:b] = r[f"clamp_{g}"]
                out[f"scored_{g}"][a:b] = r[f"scored_{g}"]
            tissue_idx[a:b] = r["tissue"]
            row_sum += r["row_sum"]
            row_sumsq += r["row_sumsq"]
            row_n += r["row_n"]
            samples.append(r["sample"])
    finally:
        if ex is not None:
            ex.shutdown()
    with np.errstate(invalid="ignore", divide="ignore"):
        row_mean = row_sum / row_n
        row_sd = np.sqrt(np.maximum(row_sumsq / row_n - row_mean ** 2, 0.0))
    out["tissue"] = np.array(TISSUES, dtype=object)[tissue_idx]
    out["row_mean"], out["row_sd"] = row_mean, row_sd
    out["sample"] = np.concatenate(samples) if samples else np.empty(0, np.float32)
    return out


def bands(n):
    """Per-voxel 99 % sampling intervals for a calibrated voxel with n
    controls: z SD (chi-square) and % past 1.96 / 2.58 (binomial)."""
    from scipy import stats

    q = ((1 - COV_BAND) / 2, 1 - (1 - COV_BAND) / 2)
    n = np.asarray(n, dtype=np.float64)
    out = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        df = n - 1
        out["z_sd"] = (np.sqrt(stats.chi2.ppf(q[0], df) / df), np.sqrt(stats.chi2.ppf(q[1], df) / df))
        for key, z in (("z_gt196", Z95), ("z_gt258", Z99)):
            p = 2 * stats.norm.sf(z)
            out[key] = (100 * stats.binom.ppf(q[0], n, p) / n, 100 * stats.binom.ppf(q[1], n, p) / n)
        out["z_MACE"] = (np.zeros_like(n), mace_null_quantile(n, COV_BAND))
    return out


def mace_null_quantile(n, q, sims=4000, seed=0):
    """The q quantile of z MACE for a calibrated voxel with n controls, by
    simulation on a grid of n (log-spaced, 5 to 5,000) and interpolation."""
    n = np.asarray(n, dtype=np.float64)
    grid = np.unique(np.round(np.geomspace(5, 5000, 48)).astype(int))
    rng = np.random.default_rng(seed)
    qs = []
    for m in grid:
        u = rng.random((sims, m))
        emp = np.stack([(u <= c).mean(axis=1) for c in CENTILES], axis=1)
        qs.append(np.quantile(np.abs(CENTILES - emp).mean(axis=1), q))
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.interp(np.log(np.clip(n, grid[0], grid[-1])), np.log(grid), qs)
    return np.where(n >= 3, out, np.nan)


# ---------------------------------------------------------------------------
# Flags
# ---------------------------------------------------------------------------

def flag_values(m, vals, band):
    kind, x = m["flag"]
    with np.errstate(invalid="ignore"):
        if kind == "lt":
            return vals < x
        if kind == "gt":
            return vals > x
        if kind == "abs_gt":
            return np.abs(vals) > x
        lo, hi = band
        if kind == "band_hi":
            return vals > hi
        return (vals < lo) | (vals > hi)


def _g(v):
    return f"{v:.3g}"


def flag_label(m, band_at_median, n_median):
    kind, x = m["flag"]
    short = m["name"].split(" (")[0]
    if kind == "lt":
        return f"% voxels {short} < {_g(x)}"
    if kind == "gt":
        return f"% voxels {short} > {_g(x)}"
    if kind == "abs_gt":
        return f"% voxels |{short}| > {_g(x)}"
    lo, hi = band_at_median
    if kind == "band_hi":
        return (f"% voxels {short.split(' (')[0]} > {hi:.3f}\n"
                f"(99 % null quantile at median n = {int(n_median)})")
    unit = "%" if m["key"] not in ("z_sd",) else ""
    what = "SD" if m["key"] == "z_sd" else short
    return (f"% voxels {what} outside [{_g(lo)}, {_g(hi)}]{unit}\n"
            f"(99 % band at median n = {int(n_median)})")


def pct_by_tissue(flags, valid, tissue):
    out = {}
    for t in TISSUES:
        sel = valid & (tissue == t)
        out[t] = 100.0 * flags[sel].sum() / sel.sum() if sel.any() else np.nan
    return out


def build_rows(metrics_df, zs, n_vox, suffix, fit_desc):
    """The figure rows (metrics and clamping, told apart by their kind) and
    the flags table, from the per-voxel fit metrics and gather()'s results."""
    tissue = zs["tissue"]
    clamp = {g: zs[f"clamp_{g}"] for g in GROUPS}
    scored = {g: zs[f"scored_{g}"] for g in GROUPS}
    bnd = bands(zs["n"])
    n_med = float(np.nanmedian(zs["n"])) if np.isfinite(zs["n"]).any() else 0.0
    bnd_med = bands(np.array([n_med])) if n_med > 1 else None

    vox = metrics_df["vox"].to_numpy().astype(int) if len(metrics_df) else np.array([], int)
    rows, flags_rows = [], []
    with np.errstate(invalid="ignore", divide="ignore"):
        pct_clamp = {g: 100.0 * clamp[g] / scored[g] for g in GROUPS}
    # Age clamping: per voxel from n01's metrics, as a % of the scans scored.
    n_age = np.zeros(n_vox)
    n_pred = np.zeros(n_vox)
    if len(metrics_df) and {"n_age_clamped", "n_predicted"} <= set(metrics_df.columns):
        n_age[vox] = metrics_df["n_age_clamped"].fillna(0).to_numpy(np.float64)
        n_pred[vox] = metrics_df["n_predicted"].fillna(0).to_numpy(np.float64)
    clamp["age"], scored["age"] = n_age, n_pred
    with np.errstate(invalid="ignore", divide="ignore"):
        pct_clamp["age"] = np.where(n_pred > 0, 100.0 * n_age / n_pred, np.nan)
    for m in METRICS:
        if m["kind"] == "clamp":
            g = m["group"] or "age"
            what = "age" if g == "age" else "probCSF or probWM"
            vals = pct_clamp[g]
            bars = {}
            for t in TISSUES:
                sel = tissue == t
                tot = scored[g][sel].sum()
                bars[t] = 100.0 * clamp[g][sel].sum() / tot if tot else np.nan
                flags_rows.append(dict(metric=m["key"], label=CLAMP_LABEL.replace("probCSF or probWM", what), tissue=t, pct=bars[t],
                                       n_voxels=int((sel & (scored[g] > 0)).sum())))
            tot = scored[g].sum()
            flags_rows.append(dict(metric=m["key"], label=CLAMP_LABEL.replace("probCSF or probWM", what), tissue="all",
                                   pct=100.0 * clamp[g].sum() / tot if tot else np.nan,
                                   n_voxels=int((scored[g] > 0).sum())))
            rows.append(dict(name=m["name"], values=vals, xlim=(0, CLAMP_MAX), lines=(), bw=0.25,
                             empty_text="no scan clamped",
                             label=f"% voxel × scan observations\nwith {what} clamped",
                             bars=bars, brain=("magma_r", 0, CLAMP_MAX, None), cbar="% scans",
                             kind="clamp"))
            continue
        if m["kind"] == "fit":
            col = f"{m['key']}{suffix}"
            vals = np.full(n_vox, np.nan)
            if col in metrics_df.columns:
                vals[vox] = metrics_df[col].to_numpy(dtype=np.float64)
            band = None
        else:
            vals = zs[m["key"]]
            band = bnd.get(m["key"])
        valid = np.isfinite(vals)
        flags = flag_values(m, vals, band) & valid
        if m["flag"][0] in ("band", "band_hi"):
            label = flag_label(m, (bnd_med[m["key"]][0][0], bnd_med[m["key"]][1][0]), n_med) \
                if bnd_med else f"% voxels {m['name']} outside band (no controls)"
            lines = ([bnd_med[m["key"]][0][0], bnd_med[m["key"]][1][0]] if bnd_med else [])
            if m["flag"][0] == "band_hi":
                lines = lines[1:]
        else:
            label = flag_label(m, None, n_med)
            x = m["flag"][1]
            lines = [-x, x] if m["flag"][0] == "abs_gt" else [x]
        bars = pct_by_tissue(flags, valid, tissue)
        for t in TISSUES:
            flags_rows.append(dict(metric=m["key"], label=label.replace("\n", " "), tissue=t,
                                   pct=bars[t], n_voxels=int((valid & (tissue == t)).sum())))
        flags_rows.append(dict(metric=m["key"], label=label.replace("\n", " "), tissue="all",
                               pct=100.0 * flags.sum() / valid.sum() if valid.any() else np.nan,
                               n_voxels=int(valid.sum())))
        name = m["name"] if m["kind"] == "z" else f"{m['name']} ({fit_desc})"
        rows.append(dict(name=name, values=vals, xlim=m["xlim"], lines=lines, label=label,
                         bw=m.get("bw"),
                         bars=bars, brain=m["brain"], cbar=m["name"].split(" (")[0],
                         kind=m["kind"]))
    return rows, pd.DataFrame(flags_rows)


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def _titles(fig, title, subtitle, fig_h, x):
    """Bold title and a grey subtitle line above the first row."""
    fig.text(x, 1 - 0.22 / fig_h, title, ha="left", va="top", fontsize=17, fontweight="bold",
             color=qp.TEXT)
    fig.text(x, 1 - 0.58 / fig_h, subtitle, ha="left", va="top", fontsize=12, color=qp.TEXT_2)


# Row layout of the metric and clamping figures, in inches. The brain strip
# takes the whole row height; its width follows from the strip's own shape,
# so the slices fill their panel.
ROW_PITCH = 2.45     # one row, top to top
HEAD = 1.0           # title and subtitle
PLOT_TOP = 0.55      # room for a two-line panel title
PLOT_H = 1.4         # ridge and bar panels
BRAIN_H = 2.25
LEFT, RIDGE_W, GAP1, BAR_W, GAP2 = 0.9, 2.9, 0.75, 2.6, 0.35
CBAR_W, CBAR_PAD, RIGHT = 0.13, 0.08, 1.0
ROWS_FONT = 13.0     # base font size of these figures (the style's is 11)


def strip_aspect(grid):
    flat, shape, affine, mask_vol = grid
    strip = qp.slice_strip(mask_vol, affine, crop_from=mask_vol)
    return strip.shape[1] / strip.shape[0]


def figure_rows(path, title, subtitle, rows, tissue, grid):
    """One row per entry of rows: ridge densities by tissue, % flagged by
    tissue, brain slices. rows: dicts with name, values (n_vox), xlim, lines,
    label, bars (tissue -> %), brain (cmap, vmin, vmax, mid), and optional
    bw, empty_text, cbar."""
    flat, shape, affine, mask_vol = grid
    qp.apply_style(base=ROWS_FONT)
    n = len(rows)
    brain_w = BRAIN_H * strip_aspect(grid)
    fig_w = LEFT + RIDGE_W + GAP1 + BAR_W + GAP2 + brain_w + CBAR_PAD + CBAR_W + RIGHT
    fig_h = HEAD + n * ROW_PITCH + 0.1

    def axes(x, top, w, h):
        return fig.add_axes([x / fig_w, 1 - (top + h) / fig_h, w / fig_w, h / fig_h])

    fig = plt.figure(figsize=(fig_w, fig_h))
    x_bar = LEFT + RIDGE_W + GAP1
    x_brain = x_bar + BAR_W + GAP2
    for r, row in enumerate(rows):
        top = HEAD + r * ROW_PITCH
        vals = row["values"]
        ax_r = axes(LEFT, top + PLOT_TOP, RIDGE_W, PLOT_H)
        by_t = {t: vals[(tissue == t) & np.isfinite(vals)] for t in TISSUES}
        qp.ridge(ax_r, by_t, qp.TISSUE_COLORS, row["xlim"], lines=row["lines"], order=TISSUES,
                 bw=row.get("bw"), empty_text=row.get("empty_text", "no values"))
        ax_r.set_title(row["name"], fontsize=14, fontweight="bold", loc="left")

        ax_b = axes(x_bar, top + PLOT_TOP, BAR_W, PLOT_H)
        qp.pct_bars(ax_b, row["bars"], qp.TISSUE_COLORS, row["label"], order=TISSUES)

        brain_top = top + (PLOT_TOP + PLOT_H + 0.3 - BRAIN_H) / 2
        ax_m = axes(x_brain, brain_top, brain_w, BRAIN_H)
        cax = axes(x_brain + brain_w + CBAR_PAD, brain_top + 0.2, CBAR_W, BRAIN_H - 0.4)
        strip = qp.slice_strip(qp.to_volume(vals, flat, shape), affine, crop_from=mask_vol)
        cmap, vmin, vmax, mid = row["brain"]
        qp.brain_panel(ax_m, strip, cmap, vmin, vmax, mid, row.get("cbar", ""), cax=cax)
    _titles(fig, title, subtitle, fig_h, 0.012)
    fig.savefig(path, dpi=100)
    plt.close(fig)


def figure_calibration(path, marker, z_sample, scans, row_mean, row_sd, subtitle, seed=0):
    from scipy import stats

    qp.apply_style()
    hc = scans["hc"].to_numpy() == 1
    fig_h = 10.0
    fig = plt.figure(figsize=(17, fig_h))
    gs = fig.add_gridspec(2, 6, hspace=0.5, wspace=0.9, left=0.05, right=0.98,
                          top=1 - 1.3 / fig_h, bottom=0.1)
    _titles(fig, f"{marker}: are the controls' z-scores N(0, 1)?", subtitle, fig_h, 0.015)

    v = z_sample[np.isfinite(z_sample)]
    rng = np.random.default_rng(seed)
    if v.size > 2_000_000:
        v = rng.choice(v, 2_000_000, replace=False)

    ax = fig.add_subplot(gs[0, 0:2])
    if v.size:
        ax.hist(np.clip(v, -5, 5), bins=np.linspace(-5, 5, 101), density=True,
                color=qp.GROUP_COLORS["controls"], alpha=0.6, zorder=3, label="controls' z")
        xx = np.linspace(-5, 5, 400)
        ax.plot(xx, stats.norm.pdf(xx), color=qp.TEXT, linewidth=1.5, zorder=4, label="N(0, 1)")
        pct = 100 * np.mean(np.abs(v) > Z95)
        ax.set_title(f"Pooled z (every {SAMPLE_EVERY}th voxel): mean {v.mean():.2f}, SD {v.std():.2f},\n"
                     f"|z| > 1.96 in {pct:.1f} % (expected 5 %)", fontsize=10.5)
        ax.legend(fontsize=9)
    ax.set_xlabel("z")
    ax.set_ylabel("density")

    ax = fig.add_subplot(gs[0, 2:4])
    if v.size:
        p = np.linspace(0.0005, 0.9995, 1000)
        ax.plot(stats.norm.ppf(p), np.quantile(v, p), color=qp.GROUP_COLORS["controls"],
                linewidth=2, zorder=3)
        lim = [-3.5, 3.5]
        ax.plot(lim, lim, color=qp.TEXT, linewidth=1, linestyle="--", zorder=2)
        ax.set_xlim(lim)
        ax.set_ylim(-5, 5)
    ax.set_title("QQ plot against N(0, 1)", fontsize=10.5)
    ax.set_xlabel("N(0, 1) quantile")
    ax.set_ylabel("controls' z quantile")

    ax = fig.add_subplot(gs[0, 4:6])
    for g, sel in (("non-controls", ~hc), ("controls", hc)):
        ax.scatter(scans.loc[sel, "Age"], row_mean[sel], s=12, alpha=0.6,
                   color=qp.GROUP_COLORS[g], label=f"{g} (n = {int(sel.sum())})",
                   edgecolors="white", linewidths=0.3, zorder=3)
    ax.axhline(0, color=qp.TEXT, linewidth=1)
    ax.set_xlabel("age")
    ax.set_ylabel("scan's mean z over voxels")
    ax.set_title("Mean z per scan vs age", fontsize=10.5)
    ax.legend(fontsize=9, markerscale=1.5)

    levels = sorted(scans.loc[hc, "Scanner"].astype(str).unique())
    for c, (vals, name, ref) in enumerate(((row_mean, "mean z", 0.0), (row_sd, "SD of z", 1.0))):
        ax = fig.add_subplot(gs[1, 3 * c:3 * c + 3])
        data = [vals[hc & (scans["Scanner"].astype(str) == lv).to_numpy()] for lv in levels]
        data = [d[np.isfinite(d)] for d in data]
        if levels:
            ax.boxplot(data, widths=0.55, showfliers=False,
                       medianprops=dict(color=qp.TEXT, linewidth=1.5),
                       boxprops=dict(color=qp.TEXT_2), whiskerprops=dict(color=qp.TEXT_2),
                       capprops=dict(color=qp.TEXT_2))
            for i, d in enumerate(data):
                xj = i + 1 + rng.uniform(-0.18, 0.18, d.size)
                ax.scatter(xj, d, s=9, alpha=0.5, color=qp.GROUP_COLORS["controls"], zorder=3,
                           edgecolors="none")
            ax.set_xticks(range(1, len(levels) + 1))
            ax.set_xticklabels([f"{lv}\n(n = {d.size})" for lv, d in zip(levels, data)],
                               rotation=30 if len(levels) > 4 else 0,
                               ha="right" if len(levels) > 4 else "center", fontsize=8.5)
        ax.axhline(ref, color=qp.TEXT, linewidth=1, linestyle="--")
        ax.set_ylabel(f"control scan's {name}")
        ax.set_title(f"Controls: {name} per scan, by scanner level (expected {ref:g})",
                     fontsize=10.5)
        ax.grid(axis="x", visible=False)
    fig.savefig(path, dpi=100)
    plt.close(fig)


def figure_coverage(path, marker, metrics_df, n_vox, grid):
    flat, shape, affine, mask_vol = grid
    qp.apply_style()
    vox = metrics_df["vox"].to_numpy().astype(int) if len(metrics_df) else np.array([], int)

    def full(col):
        out = np.full(n_vox, np.nan)
        if col in metrics_df.columns:
            out[vox] = metrics_df[col].to_numpy(dtype=np.float64)
        return out

    def top(v, floor=1.0):
        return max(floor, float(np.nanmax(v))) if np.isfinite(v).any() else floor

    modelled = np.zeros(n_vox)
    modelled[vox] = 1.0
    n_pred, n_unknown = full("n_predicted"), full("n_unknown_level")
    with np.errstate(invalid="ignore", divide="ignore"):
        unknown = 100 * n_unknown / (n_pred + n_unknown)
    yes_no = {0.0: ("#b2182b", "not modelled"), 1.0: ("#d9d9d9", "modelled")}
    panels = [
        (f"Voxels modelled: {int(modelled.sum())} of {n_vox} ({100 * modelled.mean():.1f} %)",
         modelled, None, yes_no),
        ("Controls in the fit (n_hc_extend)", full("n_hc_extend"),
         ("viridis", 0, top(full("n_hc_extend")), None), None),
        ("Scans of a batch level the voxel's model does not know (% of rows)", unknown,
         ("magma_r", 0, top(unknown), None), None),
    ]
    if "cv_status" in metrics_df.columns:
        bad = np.full(n_vox, np.nan)
        bad[vox] = (metrics_df["cv_status"].fillna("ok").astype(str) != "ok").to_numpy(float)
        panels.append((f"Cross-validation could not run: {int(np.nansum(bad))} voxels", bad, None,
                       {0.0: ("#d9d9d9", "CV ran"), 1.0: ("#b2182b", "CV did not run")}))
    n = len(panels)
    title_h, pitch = 0.35, BRAIN_H + 0.5
    brain_w = BRAIN_H * strip_aspect(grid)
    fig_w = 0.2 + brain_w + CBAR_PAD + CBAR_W + 1.6  # legend room on the right
    fig_h = HEAD + n * pitch

    def axes(x, top, w, h):
        return fig.add_axes([x / fig_w, 1 - (top + h) / fig_h, w / fig_w, h / fig_h])

    fig = plt.figure(figsize=(fig_w, fig_h))
    for r, (name, vals, scale, cats) in enumerate(panels):
        top = HEAD + r * pitch + title_h
        ax = axes(0.2, top, brain_w, BRAIN_H)
        strip = qp.slice_strip(qp.to_volume(vals, flat, shape), affine, crop_from=mask_vol)
        if cats:
            qp.brain_panel(ax, strip, None, 0, 1, categories=cats)
        else:
            cmap, vmin, vmax, mid = scale
            cax = axes(0.2 + brain_w + CBAR_PAD, top + 0.2, CBAR_W, BRAIN_H - 0.4)
            qp.brain_panel(ax, strip, cmap, vmin, vmax, mid, cax=cax)
        ax.set_title(name, fontsize=12, loc="left")
    _titles(fig, f"{marker}: where z-scores are missing or extrapolated",
            "Brain voxels of the 2 mm mask; blank = outside it", fig_h, 0.012)
    fig.savefig(path, dpi=100)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main(argv=None):
    args = parse_args(argv)
    t0 = time.perf_counter()
    marker = args.marker
    z_dir = os.path.join(args.results, "z_mat")
    out_dir = args.out_dir or os.path.join(args.results, "qc", "normative")
    os.makedirs(out_dir, exist_ok=True)
    template = args.template or os.environ.get("NM_MASK_2MM_DIL2")
    if not args.voxel_index or not template:
        raise SystemExit("Error: --voxel-index and --template are required "
                         "(or NM_MASK_2MM_VOXEL_INDEX and NM_MASK_2MM_DIL2).")

    oof = os.path.join(z_dir, f"zscoreOOF_{marker}.parquet")
    z_name = "zscoreOOF" if os.path.exists(oof) else "zscore"
    import pyarrow.parquet as pq
    meta = pq.ParquetFile(os.path.join(z_dir, f"{z_name}_{marker}.parquet")).metadata
    n_rows, n_vox = meta.num_rows, meta.num_columns
    scans = load_scans(z_dir, marker, n_rows)
    hc = scans["hc"].to_numpy() == 1
    metrics_df = pd.read_csv(os.path.join(args.results, "models_metrics", f"metrics_{marker}.tsv"),
                             sep="\t")
    suffix, fit_desc = fit_suffix(metrics_df)
    if z_name == "zscoreOOF":
        z_desc = "controls' z out-of-fold"
    elif suffix == "_insample":
        z_desc = "controls' z in-sample (no --cv): too narrow"
    else:
        z_desc = "controls' z out-of-sample"
    subtitle = (f"{int(hc.sum())} controls, {int((~hc).sum())} non-controls; "
                f"fit metrics {fit_desc}; {z_desc}")
    print(f"[{marker}] {n_rows} scans x {n_vox} voxels; {subtitle}", flush=True)

    flat, shape, _t1 = qp.voxel_grid(args.voxel_index, template)
    affine = qp.template_affine(template)
    mask_vol = qp.to_volume(np.ones(n_vox), flat, shape)
    grid = (flat, shape, affine, mask_vol)

    paths = {"z": os.path.join(z_dir, f"{z_name}_{marker}.parquet"),
             "csf": os.path.join(z_dir, f"csf_outside_range_{marker}.parquet"),
             "wm": os.path.join(z_dir, f"wm_outside_range_{marker}.parquet"),
             "probCSF": os.path.join(args.matrices_dir, "probCSF.parquet"),
             "probWM": os.path.join(args.matrices_dir, "probWM.parquet")}
    n_jobs = args.n_jobs or max(1, min(len(os.sched_getaffinity(0)), 16))
    zs = gather(paths, hc, tissue_rows(args.matrices_dir, scans), n_vox, n_jobs)
    tissue = zs["tissue"]
    print(f"[{marker}] Read the matrices and computed the statistics with {n_jobs} "
          f"worker(s) ({time.perf_counter() - t0:.0f}s)", flush=True)
    rows, flags_df = build_rows(metrics_df, zs, n_vox, suffix, fit_desc)
    p_metrics = os.path.join(out_dir, f"metrics_{marker}.png")
    figure_rows(p_metrics, f"{marker}: normative model QC", subtitle,
                [r for r in rows if r["kind"] != "clamp"], tissue, grid)
    p_clamp = os.path.join(out_dir, f"clamping_{marker}.png")
    figure_rows(p_clamp, f"{marker}: covariates outside the model's support",
                f"{int(hc.sum())} controls, {int((~hc).sum())} non-controls; % of scans whose "
                "covariate was clamped at the voxel. Controls set the support, so their "
                "tissue rate is normally 0 % and they are never age-clamped.",
                [r for r in rows if r["kind"] == "clamp"], tissue, grid)
    p_cal = os.path.join(out_dir, f"calibration_{marker}.png")
    figure_calibration(p_cal, marker, zs["sample"], scans, zs["row_mean"], zs["row_sd"],
                       subtitle)
    p_cov = os.path.join(out_dir, f"coverage_{marker}.png")
    figure_coverage(p_cov, marker, metrics_df, n_vox, grid)
    p_flags = os.path.join(out_dir, f"flags_{marker}.tsv")
    flags_df.insert(0, "marker", marker)
    flags_df.to_csv(p_flags, sep="\t", index=False, na_rep="NA", float_format="%.4g")
    print(f"[{marker}] Wrote {p_metrics}, {p_clamp}, {p_cal}, {p_cov}, {p_flags} "
          f"({time.perf_counter() - t0:.0f}s)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
