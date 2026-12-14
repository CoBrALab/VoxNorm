"""n01_apply_kernel.py -- step 4's --mode apply, vectorised over voxels.

Used by n01_transfer_models.py under --mode apply. The per-voxel path
(prepare_voxel_frames, n01_store.docs, n01_blr.predict) builds pandas frames
and PCNtoolkit objects for every voxel, whatever the number of scans.
Applying a stored model needs none of that: this module scores a block of
voxels at once from the store's arrays, in numpy only.

For each voxel and scan it does what the per-voxel path does, in the same
order:

  1. Rows. The marker value (0 = missing), log(probCSF + 1e-6) and
     log(probWM + 1e-6) must be finite, as must the scan's demographics.
  2. Robust trim. Each tissue covariate the voxel's model uses is clipped to
     median +- 4 MAD, taken over the voxel's control rows (all its rows when
     it has no controls).
  3. Support range. Every covariate the model uses is clamped into the
     model's covariate range; the signed overhang is the *_outside_range
     output (Age's goes to the per-scan age-clamping tally).
  4. Levels. A row whose Sex, Scanner or Sequence level the voxel's model was
     not fitted with is not scored.
  5. z. The fork's BLR prediction (PCNtoolkit fork gdevenyi/PCNToolkit@4219457,
     BLR.forward) for the design every stored model has, which
     design_problems() checks:

       x    = (clamped covariate - in_m) / in_s, for each covariate in use
       Phi  = [B(x_1) ... B(x_p), 1, onehot(Sex), onehot(Scanner), onehot(Sequence)]
       Phiv = [x_1 ... x_p, 1]
       b    = exp(g1), a = -g0 * b, beta = exp(Phiv . w) / b^2
       mu   = Phi . m,  s2 = 1 / beta + Phi A^-1 Phi'
       z    = (sinh(b * asinh((y - out_m) / out_s) - a) - mu) / sqrt(s2)

     with hyp = [w, g0, g1, log alpha], B the cubic B-spline of the
     covariate's own knots (scipy's de Boor recursion, extrapolating), and
     A^-1 Phi' from a linear solve, as the fork does.

The z-scores equal the per-voxel path's to rounding (the solves and dot
products sum in another order); the trims, clamps and overhangs are the same
operations on the same numbers. A store whose design this module does not
implement (design_problems) is scored on the per-voxel path. So is a single
voxel the kernel cannot score: one whose weights do not match the design its
row describes (n_weights, n_var_weights, be_map), or whose A cannot be
solved. score_block marks such a voxel with status 3 and writes nothing for
it, and n01 scores it voxel by voxel after the kernel tasks.

The module imports numpy and nmzarr.layout (numpy only), so a worker process
starts quickly.
"""

import os
import pickle
import sys
import time
import warnings

import numpy as np

_SRC = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)
from nmzarr.layout import CHUNK_VOXELS  # noqa: E402

DEGREE = 3
LOG_OFFSET = 1e-6
N_MAD = 4
TISSUE = ("probCSF", "probWM")
# The batch effects cohort_context can give levels for (n01's BATCH_EFFECTS).
BATCH_EFFECTS = ("Sex", "Scanner", "Sequence")

# The model design this kernel implements, as a marker group's attributes
# record it (n01_store.Family). Absent keys mean PCNtoolkit's default, which
# is the value needed.
_REGRESSION = {"type": "BLR", "warp_name": "warpsinharcsinh", "warp_reparam": True,
               "heteroskedastic": True, "fixed_effect": True,
               "fixed_effect_slope": False, "fixed_effect_var": False,
               "fixed_effect_var_slope": False, "ard": False, "n_gamma": 2}
_ABSENT_MEANS = {"fixed_effect_slope": False, "fixed_effect_var": False,
                 "fixed_effect_var_slope": False, "ard": False,
                 "include_linear": False, "y_transform": None, "transfered": False,
                 "basis_column": 0}


# The store arrays score_block reads (nmzarr 0.3); the rest are never read.
STORE_ARRAYS = ("has_model", "cov_used", "n_weights", "n_var_weights", "m", "A_triu",
                "hyp", "mean_knots", "inscaler", "outscaler", "be_map", "cov_ranges")
# One task reads and scores this many voxels: the store's inner chunk, so no
# chunk is decompressed twice.
STORE_BLOCK = CHUNK_VOXELS
# Bytes of design matrix (voxels x scans x weights, float64) scored at once.
WORK_BYTES = 64e6


def _mismatches(actual, expected, prefix):
    out = []
    for key, wanted in expected.items():
        have = actual.get(key, _ABSENT_MEANS.get(key)) if actual else _ABSENT_MEANS.get(key)
        if have != wanted:
            out.append(f"{prefix}{key} is {have!r}, expected {wanted!r}")
    return out


def design_problems(attrs):
    """Why a marker group's models are not the design above ([] if they are)."""
    mean = attrs.get("basis_mean") or {}
    part = mean.get("part") if mean.get("basis_function") == "CompositeBasis" else mean
    regression = dict(attrs.get("regression") or {})
    if isinstance(regression.get("warp_name"), str):
        # The fork matches the warp's name in any case (BLR.get_warp).
        regression["warp_name"] = regression["warp_name"].lower()
    problems = (
        _mismatches(regression, _REGRESSION, "regression.")
        + _mismatches(attrs.get("regression_state"), {"transfered": False}, "regression_state.")
        + _mismatches(part, {"basis_name": "bspline", "degree": DEGREE,
                             "include_linear": False}, "basis_mean.")
        + _mismatches(attrs.get("basis_var"), {"basis_name": "linear", "basis_column": 0},
                      "basis_var.")
        + _mismatches(attrs, {"inscaler": "standardize", "outscaler": "standardize",
                              "y_transform": None}, "")
    )
    covs = list(attrs.get("covariates") or [])
    if not covs or covs[0] != "Age" or any(c not in ("Age",) + TISSUE for c in covs):
        problems.append(f"covariates are {covs}, expected Age first, then probCSF/probWM")
    # Without a CompositeBasis, a voxel with more than one covariate would
    # expand only the first: that design is not implemented here.
    if mean.get("basis_function") != "CompositeBasis" and len(covs) > 1:
        problems.append("basis_mean is not a CompositeBasis but there are several covariates")
    dims = list(attrs.get("batch_effect_dims") or [])
    other = [d for d in dims if d not in BATCH_EFFECTS]
    if other:
        problems.append(f"batch effects {other} are not among {list(BATCH_EFFECTS)}")
    for col in attrs.get("be_level_columns") or []:
        effect = col.split("=", 1)[0]
        if "=" not in col or effect not in dims:
            problems.append(f"level column {col} names no batch effect")
    return problems


# ---------------------------------------------------------------------------
# Cohort context: what every task needs about the scans, without pandas
# ---------------------------------------------------------------------------


def cohort_context(demo, attrs, batch_effects):
    """The scans' arrays the kernel reads, from n01's validated cohort table.

    row_ok: the scan's own columns are present (prepare_voxel_frames drops a
    row with a missing id, timepoint, Age, level or hc); level_col: per batch
    effect in the store's design order, the store's level column of each
    scan's level (-1 when the store has none).
    """
    cols = ["id", "timepoint", "uid", "Age", "Sex", "Scanner", "Sequence", "hc"]
    frame = demo[cols].replace([np.inf, -np.inf], np.nan)
    row_ok = frame.notna().all(axis=1).to_numpy()
    level_columns = list(attrs["be_level_columns"])
    index = {c: k for k, c in enumerate(level_columns)}
    dims = list(attrs["batch_effect_dims"])
    be = demo[batch_effects].to_numpy().astype(str)
    level_col = np.full((len(demo), len(dims)), -1, dtype=np.int64)
    for e, d in enumerate(dims):
        j = batch_effects.index(d)
        level_col[:, e] = [index.get(f"{d}={v}", -1) for v in be[:, j]]
    # Each effect's level columns, for the one-hot block widths.
    effect_cols = [[k for k, c in enumerate(level_columns) if c.split("=", 1)[0] == d]
                   for d in dims]
    return {
        "age": np.asarray(demo["Age"].to_numpy(), dtype=np.float64),
        "hc": (demo["hc"] == 1).to_numpy(),
        "row_ok": row_ok,
        "level_col": level_col,
        "effect_cols": effect_cols,
        "covariates": list(attrs["covariates"]),
    }


_CONTEXT = {}


def _context(path):
    if path not in _CONTEXT:
        _CONTEXT.clear()
        with open(path, "rb") as f:
            _CONTEXT[path] = pickle.load(f)
    return _CONTEXT[path]


# ---------------------------------------------------------------------------
# Pieces
# ---------------------------------------------------------------------------


def bspline_rows(x, knots, n_knots):
    """The DEGREE + 1 nonzero cubic B-spline values at x, and the first one's index.

    x: (V, n); knots: (V, K) NaN-padded, n_knots: (V,) knots per row. The
    interval and the recursion are scipy's (BSpline.design_matrix with
    extrapolate=True: find_interval, then _deBoor_D with nu = 0), done for
    every element at once. Returns (values (V, n, DEGREE+1), first (V, n)).
    """
    k = DEGREE
    n_basis = n_knots - k - 1                                    # (V,)
    # Largest l in [k, n_basis - 1] with t[l] <= x (k when x < t[k]).
    ell = np.full(x.shape, k, dtype=np.int64)
    for j in range(k + 1, knots.shape[1]):
        inside = (j <= n_basis - 1)[:, None]
        ell += (inside & (knots[:, j][:, None] <= x)).astype(np.int64)
    t = lambda idx: np.take_along_axis(knots, idx, axis=1)        # noqa: E731
    h = np.zeros(x.shape + (k + 1,))
    h[..., 0] = 1.0
    for j in range(1, k + 1):
        hh = h[..., :j].copy()
        h[..., 0] = 0.0
        for n in range(1, j + 1):
            xb = t(ell + n)
            xa = t(ell + n - j)
            same = xb == xa
            with np.errstate(divide="ignore", invalid="ignore"):
                w = hh[..., n - 1] / (xb - xa)
            h[..., n - 1] = np.where(same, h[..., n - 1], h[..., n - 1] + w * (xb - x))
            h[..., n] = np.where(same, 0.0, w * (x - xa))
    return h, ell - k


def _nanmedian_rows(values, mask):
    """Per row, the median of values[mask] (NaN where the row has none)."""
    v = np.where(mask, values, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN rows
        return np.nanmedian(v, axis=1)


def mad_clip(values, ref):
    """prepare_voxel_frames' robust trim, per voxel: values (V, n) clipped to
    median +- N_MAD * MAD of values[ref]. Voxels with no ref row keep their
    values (n01's bounds are then +-inf)."""
    med = _nanmedian_rows(values, ref)
    mad = _nanmedian_rows(np.abs(values - med[:, None]), ref)
    lo, hi = med - N_MAD * mad, med + N_MAD * mad
    has = ref.any(axis=1)
    lo = np.where(has, lo, -np.inf)[:, None]
    hi = np.where(has, hi, np.inf)[:, None]
    return np.where(values < lo, lo, np.where(values > hi, hi, values))


def _solve(A, B):
    """np.linalg.solve(A, B) over a stack, and which matrices were singular.

    One singular A makes the stacked solve raise for the whole stack; the
    stack is then solved one matrix at a time, and a singular one gives NaN
    and failed True.
    """
    failed = np.zeros(A.shape[0], dtype=bool)
    try:
        return np.linalg.solve(A, B), failed
    except np.linalg.LinAlgError:
        pass
    sol = np.full(B.shape, np.nan)
    for k in range(A.shape[0]):
        try:
            sol[k] = np.linalg.solve(A[k], B[k])
        except np.linalg.LinAlgError:
            failed[k] = True
    return sol, failed


# ---------------------------------------------------------------------------
# The block scorer
# ---------------------------------------------------------------------------


def score_block(rows, y32, csf32, wm32, ctx):
    """Score voxels against their stored models.

    rows: the store's arrays for these V voxels (n01_store.read_rows);
    y32, csf32, wm32: (n, V) marker and tissue matrix columns; ctx:
    cohort_context(). Returns a dict:
      status      (V,) 0 scored, 1 skipped (no row to score), 2 no model,
                  3 not scored here: the weights do not match the design,
                  or A cannot be solved (for the per-voxel path)
      z, csf_out, wm_out   (V, n) float64, NaN where not scored
      age_excess  (V, n), 0 where not scored
    A voxel with status other than 0 has every output NaN (age_excess 0).
      n_unknown   (V,) rows left out because the model lacks their level
    """
    n, V = y32.shape
    covs = ctx["covariates"]
    n_cov = len(covs)
    has = np.asarray(rows["has_model"], dtype=bool)
    used = np.asarray(rows["cov_used"], dtype=bool)                  # (V, n_cov)

    y = np.asarray(y32, dtype=np.float64).T.copy()                   # (V, n)
    y[y == 0] = np.nan
    with np.errstate(divide="ignore", invalid="ignore"):
        lcsf = np.log(np.asarray(csf32, dtype=np.float64).T + LOG_OFFSET)
        lwm = np.log(np.asarray(wm32, dtype=np.float64).T + LOG_OFFSET)
    valid = (ctx["row_ok"][None, :] & np.isfinite(y) & np.isfinite(lcsf)
             & np.isfinite(lwm) & has[:, None])
    raw = {"Age": np.broadcast_to(ctx["age"][None, :], (V, n)).copy(),
           "probCSF": lcsf, "probWM": lwm}

    # Robust trim on the tissue covariates in use, from the control rows.
    hc = valid & ctx["hc"][None, :]
    ref = np.where(hc.any(axis=1)[:, None], hc, valid)
    for c in TISSUE:
        if c in covs:
            j = covs.index(c)
            raw[c] = np.where(used[:, j:j + 1], mad_clip(raw[c], ref), raw[c])

    # Support range: clamp every covariate in use; record the overhang.
    cov_ranges = np.asarray(rows["cov_ranges"], dtype=np.float64)    # (V, n_cov, 2)
    clamped, excess = {}, {}
    for j, c in enumerate(covs):
        lo = cov_ranges[:, j, 0][:, None]
        hi = cov_ranges[:, j, 1][:, None]
        ok = (used[:, j] & (cov_ranges[:, j, 0] <= cov_ranges[:, j, 1]))[:, None]
        v = raw[c]
        over = np.where(v < lo, v - lo, np.where(v > hi, v - hi, 0.0))
        excess[c] = np.where(ok, over, 0.0)
        clamped[c] = np.where(ok, np.clip(v, lo, hi), v)

    # Levels: the column of each row's level in each effect's one-hot block.
    be_map = np.asarray(rows["be_map"], dtype=np.int64)              # (V, n_be)
    known = np.ones((V, n), dtype=bool)
    codes = []
    widths = []
    for e, cols in enumerate(ctx["effect_cols"]):
        sub = be_map[:, cols]                                         # (V, n_lev_e)
        width = (sub >= 0).sum(axis=1)
        # The codes must number the voxel's levels 0..width-1, once each.
        srt = np.sort(np.where(sub >= 0, sub, np.iinfo(np.int64).max), axis=1)
        expect = np.arange(sub.shape[1])[None, :]
        good = np.where(expect < width[:, None], srt == expect, True).all(axis=1)
        lc = ctx["level_col"][:, e]                                   # (n,)
        code = np.full((V, n), -1, dtype=np.int64)
        if be_map.shape[1]:
            code = np.where(lc[None, :] >= 0, be_map[:, np.maximum(lc, 0)], -1)
        known &= code >= 0
        codes.append(code)
        widths.append(np.where(good, width, -1))
    n_unknown = (valid & ~known).sum(axis=1)
    scored = valid & known

    status = np.where(has, np.where(scored.any(axis=1), 0, 1), 2)
    z = np.full((V, n), np.nan)
    out = {c: np.full((V, n), np.nan) for c in TISSUE}
    age_excess = np.zeros((V, n))

    # Covariate slots: scaled values and their knots, in store order.
    insc = np.asarray(rows["inscaler"], dtype=np.float64)            # (V, n_cov, 4)
    knots_all = np.asarray(rows["mean_knots"], dtype=np.float64)     # (V, n_cov, K)
    n_knots = (~np.isnan(knots_all)).sum(axis=2)                      # (V, n_cov)
    n_basis = n_knots - DEGREE - 1
    n_used = used.sum(axis=1)
    width_mean = (np.where(used, n_basis, 0)).sum(axis=1) + 1 + sum(np.maximum(w, 0) for w in widths)
    hyp = np.asarray(rows["hyp"], dtype=np.float64)
    outsc = np.asarray(rows["outscaler"], dtype=np.float64)
    m_all = np.asarray(rows["m"], dtype=np.float64)
    a_triu = np.asarray(rows["A_triu"], dtype=np.float64)
    D = m_all.shape[1]
    iu = np.triu_indices(D)
    weights = np.asarray(rows["n_weights"], dtype=np.int64)
    # A row this module cannot index safely also goes to the per-voxel path:
    # more weights than the store holds, fewer hyperparameters than the
    # variance and warp need, or a basis whose knots cannot hold a cubic
    # piece on each side of an interval (bspline_rows reads t[l + DEGREE]).
    bad = (has & ((width_mean != weights)
                  | (n_used + 1 != np.asarray(rows["n_var_weights"], dtype=np.int64))
                  | np.any([w < 0 for w in widths], axis=0)
                  | (weights <= 0) | (weights > D)
                  | (n_used + 3 > hyp.shape[1])
                  | (used & (n_knots < 2 * DEGREE + 1)).any(axis=1)))
    status = np.where(bad & (status == 0), 3, status)
    todo = np.flatnonzero(status == 0)

    # One pass per (number of weights): the solves are then plain d x d.
    for d in np.unique(weights[todo]):
        g = todo[weights[todo] == d]
        G = g.size
        ok = scored[g]
        Phi = np.zeros((G, n, d))
        phiv = []
        col = np.zeros(G, dtype=np.int64)
        rr = np.arange(n)
        for j, c in enumerate(covs):
            u = used[g, j]
            if not u.any():
                phiv.append(None)
                continue
            h = np.flatnonzero(u)
            with np.errstate(all="ignore"):  # a zero scale: inf, as per voxel
                xs = (clamped[c][g[h]] - insc[g[h], j, 0][:, None]) / insc[g[h], j, 1][:, None]
            xs = np.where(ok[h], xs, 0.0)  # rows not scored: any finite value
            vals, first = bspline_rows(xs, knots_all[g[h], j], n_knots[g[h], j])
            pos = col[h][:, None, None] + first[..., None] + np.arange(DEGREE + 1)
            Phi[h[:, None, None], rr[None, :, None], pos] = vals
            col[h] += n_basis[g[h], j]
            xv = np.zeros((G, n))
            xv[h] = xs
            phiv.append(xv)
        # The intercept, then each effect's one-hot block (columns no other
        # term writes; a row not scored may take any value).
        Phi[np.arange(G), :, col] = 1.0
        col = col + 1
        for e in range(len(codes)):
            code = np.where(ok, codes[e][g], 0)
            Phi[np.arange(G)[:, None], rr[None, :], col[:, None] + code] = ok.astype(float)
            col = col + widths[e][g]

        # Variance: Phiv . w over the covariates in use, then the intercept.
        nu = n_used[g]
        lin = np.zeros((G, n))
        slot = np.zeros(G, dtype=np.int64)
        for j in range(n_cov):
            if phiv[j] is None:
                continue
            u = used[g, j]
            w_j = np.take_along_axis(hyp[g], slot[:, None], axis=1)
            lin = lin + np.where(u[:, None], phiv[j] * w_j, 0.0)
            slot = slot + u
        lin = lin + np.take_along_axis(hyp[g], nu[:, None], axis=1)
        g0 = np.take_along_axis(hyp[g], (nu + 1)[:, None], axis=1)
        g1 = np.take_along_axis(hyp[g], (nu + 2)[:, None], axis=1)

        A = np.zeros((G, D, D))
        A[:, iu[0], iu[1]] = a_triu[g]
        A[:, iu[1], iu[0]] = a_triu[g]
        A = A[:, :d, :d]
        sol, failed = _solve(A, np.swapaxes(Phi, 1, 2))            # (G, d, n)
        status[g[failed]] = 3
        # A degenerate scaler or hyperparameter gives inf or NaN here, as on
        # the per-voxel path, which does not print numpy's warnings either.
        with np.errstate(all="ignore"):
            b = np.exp(g1)
            a = -g0 * b
            beta = np.exp(lin) / b ** 2
            quad = np.einsum("gnd,gdn->gn", Phi, sol)
            mu = np.einsum("gnd,gd->gn", Phi, m_all[g, :d])
            s2 = 1 / beta + quad
            ys = (y[g] - outsc[g, 0][:, None]) / outsc[g, 1][:, None]
            zz = (np.sinh(b * np.arcsinh(ys) - a) - mu) / np.sqrt(s2)
        z[g] = np.where(ok & ~failed[:, None], zz, np.nan)

    # The outputs that do not need the weights, for the voxels scored here
    # only: a status-3 voxel gets all of its outputs from the per-voxel path.
    done = scored & (status == 0)[:, None]
    for c in TISSUE:
        if c in covs:
            j = covs.index(c)
            out[c] = np.where(done & used[:, j:j + 1], excess[c], np.nan)
    age_excess = np.where(done, excess["Age"], 0.0)

    return {"status": status, "z": z, "csf_out": out["probCSF"], "wm_out": out["probWM"],
            "age_excess": age_excess, "n_unknown": n_unknown}


# ---------------------------------------------------------------------------
# The joblib task
# ---------------------------------------------------------------------------

# Status 3 is not a final status: run_voxels scores these voxels again on the
# per-voxel path, which gives them "ok", "skipped" or "error".
STATUS_NAMES = ("ok", "skipped", "no_model", "per_voxel")


def store_blocks(lo, hi):
    """[lo, hi) split at the store's inner-chunk boundaries."""
    edges = list(range((lo // STORE_BLOCK + 1) * STORE_BLOCK, hi, STORE_BLOCK))
    return list(zip([lo] + edges, edges + [hi]))


_GROUPS = {}


def _marker_group(path, marker):
    """The store's marker group, opened once per worker process."""
    if (path, marker) not in _GROUPS:
        import zarr

        _GROUPS[(path, marker)] = zarr.open_group(path, mode="r")[marker]
    return _GROUPS[(path, marker)]


def score_task(i0, i1, lo, store, ctx_path, task_dir, metrics, micro_c, csf_c, wm_c):
    """Score voxels lo+i0 .. lo+i1-1 and write their outputs to a task file.

    store is (path, marker): the rows are read here, straight from the
    store. The same contract as n01's _worker_batch under --mode apply:
    returns (results, age_count, age_max, None, None, task file, seconds),
    where results holds (i, row, status, False) per voxel and row carries
    the voxel's n_unknown_level for the summary. i is the voxel's index in
    the store (not relative to lo), so that run_voxels can send a
    "per_voxel" voxel to the per-voxel path.
    """
    import n01_matrix_io

    t0 = time.perf_counter()
    ctx = _context(ctx_path)
    group = _marker_group(*store)
    rows = {name: group[name][lo + i0:lo + i1] for name in STORE_ARRAYS}
    n = micro_c.shape[0]
    step = int(max(64, WORK_BYTES // (8 * 32 * max(n, 1))))
    parts = []
    for j0 in range(0, i1 - i0, step):
        j1 = min(j0 + step, i1 - i0)
        sl = slice(i0 + j0, i0 + j1)
        parts.append(score_block({k: v[j0:j1] for k, v in rows.items()},
                                 micro_c[:, sl], csf_c[:, sl], wm_c[:, sl], ctx))
    res = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    by_metric = {"zscore": res["z"], "csf_outside_range": res["csf_out"],
                 "wm_outside_range": res["wm_out"]}
    staged = np.full((len(metrics), i1 - i0, n), np.nan, dtype=np.float32)
    for k, m in enumerate(metrics):
        if m in by_metric:
            staged[k] = by_metric[m]
    out = []
    for j, s in enumerate(res["status"]):
        v = lo + i0 + j
        row = {"vox": v, "n_unknown_level": int(res["n_unknown"][j])} if s == 0 else None
        out.append((v, row, STATUS_NAMES[s], False))
    age = res["age_excess"]
    age_count = (age != 0).sum(axis=0).astype(np.int64)
    age_max = np.abs(age).max(axis=0) if age.size else np.zeros(n)
    task_file = None
    if not np.isnan(staged).all():
        task_file = (n01_matrix_io.save_task(task_dir, lo + i0, staged), lo + i0, lo + i1)
    return out, age_count, age_max, None, None, task_file, time.perf_counter() - t0
