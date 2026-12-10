"""n01_blr.py -- step 4's per-voxel extend and predict, in numpy.

Used by n01_transfer_models.py (run_transfer_voxel). The functions give
the same numbers as the PCNtoolkit fork (gdevenyi/PCNToolkit@4219457), to the
last bit, in about a fifth of the time: they keep the fork's BLR itself
(design matrix, L-BFGS-B fit, predictive mean and variance, the SinhArcsinh
warp), its scalers and its evaluator's formulas, and replace the xarray layer
around them (NormData, NormativeModel.synthesize/fit/predict), which takes
about 85% of a voxel's time in the fork.

Exact equality depends on doing every floating-point step the fork does,
in the same order. Three places where that is not obvious:

  * Random draws. synthesize() draws batch effects (np.random.choice, one
    call per batch-effect dimension), then covariates (np.random.uniform,
    one value per row and covariate, covariate-major), then Z
    (np.random.randn). Drawing a covariate for all rows in one call with
    array bounds gives the same numbers as one call per row.
  * Scaling round trips. NormativeModel.predict() calls compute_zscores,
    compute_centiles, compute_yhat, compute_baseline_logp and compute_logp
    in turn. Each one scales X, Y and the centiles forward and back again,
    and (x - m) / s * s + m is not always x. Each step uses the values the
    previous round trips left, so this module repeats the round trips.
  * Batch-effect order. The merged data registers its levels with
    pandas value_counts(sort=False) and groupby(sort=False), in order of
    first appearance; that order sets the columns of the design matrix.

"""

import contextlib
import copy

import numpy as np
import xarray as xr
from pcntoolkit import NormativeModel
from pcntoolkit.math_functions.scaler import Scaler
from pcntoolkit.util.data_utils import iter_batch_combinations
from scipy import stats
from sklearn.metrics import (explained_variance_score,
                             mean_absolute_percentage_error, r2_score)
from threadpoolctl import threadpool_limits

RESPONSE_VAR = "micro"
# NormativeModel.compute_centiles' default centiles.
CENTILES = np.array([0.05, 0.25, 0.5, 0.75, 0.95])


# ---------------------------------------------------------------------------
# Small helpers that copy one fork step each
# ---------------------------------------------------------------------------


def _da(a):
    """A bare DataArray: the BLR methods only read .values from their inputs."""
    return xr.DataArray(a)


def frame_arrays(frame, cov_list, be_cols):
    """X, Y (n x 1) and batch effects as NormData.from_dataframe stores them."""
    X = frame[cov_list].to_numpy()
    Y = frame[[RESPONSE_VAR]].to_numpy()
    be = frame[be_cols].to_numpy().astype(str)
    return X, Y, be


def _scale_columns(scalers, names, A, inverse=False):
    """NormData.scale_forward/scale_backward on one 2-D variable."""
    out = np.zeros(A.shape)
    for i, name in enumerate(names):
        f = scalers[name].inverse_transform if inverse else scalers[name].transform
        out[:, i] = f(A[:, i])
    return out


def _round_trip(scalers, names, A):
    return _scale_columns(scalers, names, _scale_columns(scalers, names, A), inverse=True)


def _map_batch_effects(maps, dims, be_str, be_cols):
    """NormativeModel.map_batch_effects: level strings -> integer codes.

    be_cols names the columns of be_str; the result has one column per
    entry of dims, in that order.
    """
    out = np.zeros((be_str.shape[0], len(dims)), dtype=int)
    for i, d in enumerate(dims):
        vals = be_str[:, be_cols.index(d)]
        uniq, inv = np.unique(vals, return_inverse=True)
        mapped = np.array([maps[d][u] for u in uniq])
        out[:, i] = mapped[list(inv)]
    return out


def levels_in_order(col):
    """Distinct values in order of first appearance, with their counts.

    What pandas value_counts(sort=False) and groupby(sort=False) give for an
    object column.
    """
    uniq, first, inv, cnt = np.unique(col, return_index=True, return_inverse=True,
                                      return_counts=True)
    order = np.argsort(first, kind="stable")
    return [str(u) for u in uniq[order]], cnt[order], inv, order


def register_batch_effects(X, be_str, covs, dims):
    """NormData.register_batch_effects on fresh data, in numpy.

    Returns (unique_batch_effects, batch_effect_counts,
    batch_effect_covariate_ranges, covariate_ranges) as NormativeModel's
    register_data_info stores them. Minima and maxima are exact, so they
    equal the fork's pandas groupby results.
    """
    unique, counts, be_ranges, ranges = {}, {}, {}, {}
    for j, dim in enumerate(dims):
        levels, cnt, inv, order = levels_in_order(be_str[:, j])
        unique[dim] = levels
        counts[dim] = {lv: int(c) for lv, c in zip(levels, cnt)}
        be_ranges[dim] = {}
        for k, lv in zip(order, levels):
            sub = X[inv == k]
            lo, hi = sub.min(axis=0), sub.max(axis=0)
            be_ranges[dim][lv] = {c: {"min": float(lo[i]), "max": float(hi[i])}
                                  for i, c in enumerate(covs)}
    lo, hi = X.min(axis=0), X.max(axis=0)
    for i, c in enumerate(covs):
        ranges[c] = {"min": float(lo[i]), "max": float(hi[i])}
    return unique, counts, be_ranges, ranges


# ---------------------------------------------------------------------------
# synthesize + extend
# ---------------------------------------------------------------------------


def synthesize(prior, n_samples):
    """NormativeModel.synthesize(n_samples, covariate_range_per_batch_effect=True).

    Returns (X, Y, be_str, be_dims) in original units, as the merge sees them.
    """
    dims = prior.batch_effect_dims
    max_levels = max(len(v) for v in prior.unique_batch_effects.values())
    if n_samples < max_levels:
        raise ValueError(f"n_samples {n_samples} < {max_levels} batch-effect levels")

    be_str = np.zeros((n_samples, len(dims))).astype(str)
    for j, d in enumerate(dims):
        counts = prior.batch_effect_counts[d]
        countsum = np.sum(list(counts.values()))
        be_str[:, j] = np.random.choice(list(counts.keys()), size=n_samples,
                                        p=[c / countsum for c in list(counts.values())])

    covs = list(prior.covariates)
    X = np.zeros((n_samples, len(covs)))
    for i, c in enumerate(covs):
        lo = np.full(n_samples, -np.inf)
        hi = np.full(n_samples, np.inf)
        for j, d in enumerate(dims):
            rng = prior.batch_effect_covariate_ranges[d]
            levels = be_str[:, j].tolist()
            lo = np.maximum(lo, [rng[v][c]["min"] for v in levels])
            hi = np.minimum(hi, [rng[v][c]["max"] for v in levels])
        X[:, i] = np.random.uniform(lo, hi)
    Z = np.random.randn(n_samples, 1)

    # preprocess -> backward in scaled space -> postprocess
    Xs = _scale_columns(prior.inscalers, covs, X)
    be_int = _map_batch_effects(prior.batch_effects_maps, dims, be_str, dims)
    blr = prior[RESPONSE_VAR]
    Ys = blr.backward(_da(Xs), _da(be_int), _da(Z[:, 0])).values
    X_out = _scale_columns(prior.inscalers, covs, Xs, inverse=True)
    Y_out = prior.outscalers[RESPONSE_VAR].inverse_transform(Ys)[:, None]
    return X_out, Y_out, be_str, dims


def extend(prior, template, X_hc, Y_hc, be_hc, be_cols, cov_list, n_synth,
           save_dir="unused"):
    """NormativeModel.extend() in numpy: synthesize, merge, fit a fresh model.

    The fitted parameters are those of the fork's extend(). Three settings
    of the new model differ: saving, results, plots and evaluation are off
    (n01 stores the model itself, after stamping in the support range);
    predict_train is off (n01 predicts what it needs afterwards); n_jobs is
    1 (n01 already runs voxels in parallel).

    template is a fresh copy of the prior's regression template
    (n01.copy_template); be_cols names the columns of be_hc. Nothing is
    written to save_dir; it is only recorded in the model (a None would make
    PCNtoolkit pick, and maybe create, ~/.pcntoolkit/saves).
    """
    X_syn, Y_syn, be_syn, syn_dims = synthesize(prior, n_synth)

    # NormData.merge: cohort rows first; covariates and batch-effect dims in
    # the cohort's order (the synthesized columns are picked by name).
    covs = [c for c in cov_list if c in prior.covariates]
    dims = [d for d in be_cols if d in syn_dims]
    syn_cov_idx = [list(prior.covariates).index(c) for c in covs]
    X = np.zeros((X_hc.shape[0] + X_syn.shape[0], len(covs)))
    for i, c in enumerate(covs):
        X[:, i] = np.concatenate([X_hc[:, cov_list.index(c)], X_syn[:, syn_cov_idx[i]]])
    Y = np.concatenate([Y_hc[:, 0], Y_syn[:, 0]])[:, None]
    be = np.zeros((X.shape[0], len(dims))).astype(str)
    for j, d in enumerate(dims):
        be[:, j] = np.concatenate([be_hc[:, be_cols.index(d)],
                                   be_syn[:, syn_dims.index(d)]])
    be = be.astype(str)
    return fit(template, X, Y, be, dims, covs, prior.inscaler, prior.outscaler,
               prior.y_transform, save_dir=save_dir)


def fit(template, X, Y, be, dims, covs, inscaler, outscaler, y_transform,
        save_dir="unused"):
    """Fit a fresh NormativeModel around template on X, Y and batch effects be.

    be has one column per name in dims; X one column per covariate in covs.
    extend() calls this on the cohort's controls merged with the synthesized
    rows; --mode fit calls it on the controls alone. Nothing is written to
    save_dir (see extend).
    """
    model = NormativeModel(
        template,
        savemodel=False, evaluate_model=False, saveresults=False, saveplots=False,
        inscaler=inscaler, outscaler=outscaler,
        y_transform=y_transform, save_dir=save_dir, n_jobs=1,
        predict_train=False,
    )
    # register_data_info
    model.covariates = list(covs)
    model.response_vars = [RESPONSE_VAR]
    unique, counts, be_ranges, ranges = register_batch_effects(X, be, covs, dims)
    model.unique_batch_effects = {k: list(v) for k, v in copy.deepcopy(unique).items()}
    model.batch_effects_maps = {d: {k: i for i, k in enumerate(model.unique_batch_effects[d])}
                                for d in model.unique_batch_effects}
    model.batch_effect_counts = copy.deepcopy(counts)
    model.batch_effect_covariate_ranges = copy.deepcopy(be_ranges)
    model.covariate_ranges = copy.deepcopy(ranges)

    # preprocess: fit the scalers on the merge, scale
    for i, c in enumerate(covs):
        model.inscalers[c] = Scaler.from_string(model.inscaler)
        model.inscalers[c].fit(X[:, i])
    model.outscalers[RESPONSE_VAR] = Scaler.from_string(model.outscaler)
    model.outscalers[RESPONSE_VAR].fit(Y[:, 0])
    Xs = _scale_columns(model.inscalers, covs, X)
    Ys = _scale_columns(model.outscalers, [RESPONSE_VAR], Y)

    blr = model[RESPONSE_VAR]
    be_int = _map_batch_effects(model.batch_effects_maps, model.batch_effect_dims, be, dims)
    # BLR.fit = threadpool_limits(1) around _fit. The limit is set once per
    # batch of voxels instead (single_thread()), which saves its library scan.
    fit_blr = blr._fit if _SINGLE_THREAD else blr.fit
    fit_blr(_da(Xs), _da(be_int), copy.deepcopy(model.batch_effects_maps), _da(Ys[:, 0]))
    model.is_fitted = True
    return model


# ---------------------------------------------------------------------------
# predict + evaluate
# ---------------------------------------------------------------------------


def predict(model, X, Y, be_str, be_cols, evaluate=False):
    """NormativeModel.predict() for one response variable, in numpy.

    Returns a dict with Z, Yhat and Y (Y after predict's five scaling round
    trips, which is what n01 reads back), plus logp, baseline_logp and the
    centiles when evaluate is True. Without evaluate, the centile and logp
    arithmetic is skipped but its round trips are not.
    """
    covs = list(model.covariates)
    insc, outsc = model.inscalers, {RESPONSE_VAR: model.outscalers[RESPONSE_VAR]}
    rv = [RESPONSE_VAR]
    blr = model[RESPONSE_VAR]
    be_int = _da(_map_batch_effects(model.batch_effects_maps, model.batch_effect_dims,
                                    be_str, be_cols))
    out = {}

    # compute_zscores
    Xs, Ys = _scale_columns(insc, covs, X), _scale_columns(outsc, rv, Y)
    out["Z"] = blr.forward(_da(Xs), be_int, _da(Ys[:, 0])).values
    X = _scale_columns(insc, covs, Xs, inverse=True)
    Y = _scale_columns(outsc, rv, Ys, inverse=True)

    # compute_centiles
    Xs, Ys = _scale_columns(insc, covs, X), _scale_columns(outsc, rv, Y)
    C = None
    if evaluate:
        ppf = stats.norm.ppf(CENTILES)
        C = np.zeros((len(CENTILES), X.shape[0], 1))
        for k, p in enumerate(ppf):
            Zp = _da(np.full(X.shape[0], p))
            C[k, :, 0] = blr.backward(_da(Xs), be_int, Zp).values
        C = np.stack([_scale_columns(outsc, rv, C[k], inverse=True) for k in range(len(CENTILES))])
    X = _scale_columns(insc, covs, Xs, inverse=True)
    Y = _scale_columns(outsc, rv, Ys, inverse=True)

    def centile_round_trip(C):
        return None if C is None else np.stack([_round_trip(outsc, rv, C[k]) for k in range(C.shape[0])])

    # compute_yhat
    Xs, Ys = _scale_columns(insc, covs, X), _scale_columns(outsc, rv, Y)
    yhat_s = blr.compute_yhat(None, RESPONSE_VAR, _da(Xs), be_int)
    out["Yhat"] = outsc[RESPONSE_VAR].inverse_transform(yhat_s)
    X = _scale_columns(insc, covs, Xs, inverse=True)
    Y = _scale_columns(outsc, rv, Ys, inverse=True)
    C = centile_round_trip(C)

    # compute_baseline_logp
    Xs, Ys = _scale_columns(insc, covs, X), _scale_columns(outsc, rv, Y)
    if evaluate:
        out["baseline_logp"] = NormativeModel.elemwise_logp_baseline_model(Ys[:, 0])
    X = _scale_columns(insc, covs, Xs, inverse=True)
    Y = _scale_columns(outsc, rv, Ys, inverse=True)
    C = centile_round_trip(C)

    # compute_logp
    Xs, Ys = _scale_columns(insc, covs, X), _scale_columns(outsc, rv, Y)
    if evaluate:
        out["logp"] = blr.elemwise_logp(_da(Xs), be_int, _da(Ys[:, 0])).values
    X = _scale_columns(insc, covs, Xs, inverse=True)
    Y = _scale_columns(outsc, rv, Ys, inverse=True)
    C = centile_round_trip(C)

    out["Y"] = Y[:, 0]
    if evaluate:
        out["centiles"] = C[:, :, 0]
    return out


def evaluate(pred, be_str, be_cols):
    """Evaluator.evaluate() for one response variable, as a plain dict.

    Keys are the evaluator's statistic names, sorted as its statistics group
    sorts them, so the result matches n01's _statistics_dict().
    """
    y, yhat, z = pred["Y"], pred["Yhat"], pred["Z"]
    s = {}
    s["ShapiroW"] = float(stats.shapiro(z)[0])
    s["R2"] = float(r2_score(y, yhat))
    rho, p_rho = stats.spearmanr(y, yhat)
    s["Rho"], s["Rho_p"] = float(rho), float(p_rho)
    s["RMSE"] = float(np.sqrt(np.mean((y - yhat) ** 2)))
    mse, var = np.mean((y - yhat) ** 2), np.var(y)
    s["SMSE"] = float(mse / var if var != 0 else 0)
    s["MSLL"] = float(-np.mean(pred["logp"]) - -np.mean(pred["baseline_logp"]))
    s["MLL"] = float(-np.mean(pred["logp"]))

    # MACE, per batch-effect combination of the evaluated data's own levels
    unique = {d: levels_in_order(be_str[:, j])[0] for j, d in enumerate(be_cols)}
    cent = pred["centiles"]
    batch_mace = []
    for _, mask in iter_batch_combinations(be_str, unique, list(be_cols)):
        emp = (cent[:, mask] >= y[mask]).mean(axis=1)
        batch_mace.append(float(np.abs(CENTILES - emp).mean()))
    s["MACE"] = float(np.mean(batch_mace))

    s["MAPE"] = float(mean_absolute_percentage_error(y, yhat))
    s["EXPV"] = float(explained_variance_score(y, yhat))
    for name, fn, need in (("Skewness", stats.skew, 3), ("Kurtosis", stats.kurtosis, 4)):
        zz = z.ravel().astype(np.float64).copy()
        zz[np.isinf(zz)] = np.nan
        s[name] = (float("nan") if int(np.sum(~np.isnan(zz))) < need
                   else float(fn(zz, bias=False, nan_policy="omit")))
    # The evaluator writes into a float array, then n01 reads float() back.
    return {k: float(np.float64(s[k])) for k in sorted(s)}


_SINGLE_THREAD = False


@contextlib.contextmanager
def single_thread():
    """One BLAS/OpenMP thread for a batch of voxels.

    BLR.fit sets the same limit around every fit; extend() calls BLR._fit
    inside this instead, which saves the limit's library scan per fit.
    """
    global _SINGLE_THREAD
    with threadpool_limits(limits=1):
        _SINGLE_THREAD = True
        try:
            yield
        finally:
            _SINGLE_THREAD = False
