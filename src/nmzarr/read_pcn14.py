"""Read PCNtoolkit 1.4 BLR voxel models straight out of their zip archives.

A training archive Models_n<MARKER>_c<CHUNK>.zip holds, per voxel,

    model_<id>/model/normative_model.json          scalers, covariates,
                                                    batch effects, ranges
    model_<id>/model/micro/regression_model.json   the fitted BLR

and model_<id> is already the flat (global) voxel index: training names
each voxel i + chunk_offset, so
Models_n<MARKER>_c30.zip holds model_300000 onwards. The input is
trusted: nothing here checks that a voxel agrees with its neighbours.
"""

import json
import re
import zipfile

import numpy as np

from .layout import SCALER_FIELDS

ZIP_RE = re.compile(r"^Models_n(?P<marker>.+)_c(?P<chunk>\d+)\.zip$")
_ENTRY_RE = re.compile(r"^model_(?P<id>\d+)/model/(?P<kind>normative_model|micro/regression_model)\.json$")


def iter_zip(path):
    """Yield (flat_voxel, normative_doc, regression_doc) for every model.

    regression_doc is the whole regression_model.json: {"model": ..., "outscaler": ...}.
    """
    with zipfile.ZipFile(path) as zf:
        entries = {}
        for name in zf.namelist():
            hit = _ENTRY_RE.match(name)
            if hit:
                entries.setdefault(int(hit["id"]), {})[hit["kind"]] = name
        for voxel in sorted(entries):
            pair = entries[voxel]
            if len(pair) != 2:
                continue
            norm = json.loads(zf.read(pair["normative_model"]))
            reg_doc = json.loads(zf.read(pair["micro/regression_model"]))
            yield voxel, norm, reg_doc


def mean_parts(basis):
    """The mean basis as a list of one-covariate parts.

    A CompositeBasis (the SynthSeg family: one B-spline per covariate) lists
    its parts; a plain basis (the age+sex family) is its own single part.
    Each part's basis_column indexes the voxel's own covariate list.
    """
    return basis["parts"] if basis.get("basis_function") == "CompositeBasis" else [basis]


def voxel_record(norm, reg_doc):
    """One voxel's fitted state, as unpadded numpy arrays.

    Everything per covariate is keyed by covariate name, and everything per
    batch-effect level by "name=level", so the caller can place them on the
    family-wide axes: voxels of one family need not share a covariate set.
    """
    reg = reg_doc["model"]
    covs = list(norm["covariates"])
    bv = reg["basis_function_var"]
    out = reg_doc["outscaler"]
    rec = {
        "covariates": covs,
        "m": np.asarray(reg["m"], dtype=np.float64),
        "A": np.asarray(reg["A"], dtype=np.float64),
        "hyp": np.asarray(reg["hyp"], dtype=np.float64),
        "gamma": np.asarray(reg["gamma"] or [], dtype=np.float64),
        "mean_knots": {}, "mean_minmax": {},
        "var_minmax": np.array([bv["min"], bv["max"]], dtype=np.float64),
        "inscaler": {c: [norm["inscalers"][c][f] for f in SCALER_FIELDS] for c in covs},
        "cov_ranges": {c: [norm["covariate_ranges"][c]["min"],
                           norm["covariate_ranges"][c]["max"]] for c in covs},
        "n_weights": int(reg["D"]),
        "n_var_weights": int(reg["var_D"]),
        "N": reg["N"],
        "nlZ": reg["nlZ"],
        "outscaler": np.array([out[f] for f in SCALER_FIELDS], dtype=np.float64),
    }
    for part in mean_parts(reg["basis_function_mean"]):
        c = covs[part["basis_column"]]
        rec["mean_knots"][c] = np.asarray(part.get("knots") or [], dtype=np.float64)
        rec["mean_minmax"][c] = [part["min"], part["max"]]

    be_map = {}
    for be, levels in reg["be_maps"].items():
        for level, col in levels.items():
            be_map[f"{be}={level}"] = col
    rec["be_map"] = be_map
    rec["be_counts"] = {f"{be}={level}": count
                        for be, levels in batch_effect_counts(norm).items()
                        for level, count in levels.items()}

    be_ranges = {}
    for be, levels in norm.get("batch_effect_covariate_ranges", {}).items():
        for level, per_cov in levels.items():
            be_ranges[f"{be}={level}"] = {c: [r["min"], r["max"]] for c, r in per_cov.items()}
    rec["be_cov_ranges"] = be_ranges
    return rec


def batch_effect_counts(norm):
    """{name: {level: count}} as NormativeModel.load() rebuilds it.

    normative_model.json stores the counts inverted: {name: {"<i>_<count>": level}}.
    """
    return {be: {level: int(key.split("_")[1]) for key, level in inv.items()}
            for be, inv in norm["inverse_batch_effect_counts"].items()}


def batch_effect_dims(norm, reg_doc):
    """This voxel's batch-effect names, in its own order.

    The order sets the design-matrix columns, and the level order within a
    name sets the column of each level, so a store keeps both. The store
    records a level's position as be_map, which is only enough if
    unique_batch_effects, the counts, normative_model.json's
    batch_effects_maps and the regression model's be_maps all list a name's
    levels in one order. Raises ValueError otherwise.
    """
    unique = norm["unique_batch_effects"]
    dims = list(unique)
    counts = batch_effect_counts(norm)
    be_maps = reg_doc["model"]["be_maps"]
    norm_maps = norm["batch_effects_maps"]
    if list(counts) != dims or list(be_maps) != dims or list(norm_maps) != dims:
        raise ValueError(f"batch-effect names differ between fields: {dims}")
    for be in dims:
        levels = [str(lv) for lv in unique[be]]
        by_col = sorted(be_maps[be], key=be_maps[be].get)
        norm_by_col = [lv for _, lv in sorted(
            (int(key.split("_")[1]), lv) for key, lv in norm_maps[be].items())]
        if (list(counts[be]) != levels or by_col != levels or norm_by_col != levels
                or sorted(be_maps[be].values()) != list(range(len(levels)))):
            raise ValueError(f"levels of {be} are listed in different orders: {levels}")
    return dims


_SCALER_STATE = set(SCALER_FIELDS)


def scaler_settings(scaler):
    """A saved scaler without its fitted values, e.g. scaler_type."""
    return {k: v for k, v in scaler.items() if k not in _SCALER_STATE}


# normative_model.json settings that are the same at every voxel of a run.
NORMATIVE_FLAGS = ["name", "savemodel", "saveresults", "saveplots", "evaluate_model",
                   "predict_train", "ptk_version"]


def be_levels(norm):
    """This voxel's batch-effect levels as ["name=level", ...]."""
    return [f"{be}={lv}" for be, lvs in norm["unique_batch_effects"].items() for lv in lvs]


_FITTED_BASIS_KEYS = {"min", "max", "knots", "is_fitted", "basis_column"}


def strip_basis(basis):
    """A basis part's settings without its fitted values or its column."""
    return {k: v for k, v in basis.items() if k not in _FITTED_BASIS_KEYS}


def mean_basis_config(reg_doc):
    """The mean basis settings, which every part of every voxel must share.

    For a CompositeBasis: {"basis_function": "CompositeBasis", "part": <settings>}.
    """
    basis = reg_doc["model"]["basis_function_mean"]
    part = strip_basis(mean_parts(basis)[0])
    if basis.get("basis_function") == "CompositeBasis":
        return {"basis_function": "CompositeBasis", "part": part}
    return part


def family_basis_mean(basis_mean, n_covariates):
    """The family's mean basis config, whatever voxel it was read from.

    Training gives a voxel a CompositeBasis (one B-spline per covariate) when
    it has more than one covariate, and a plain B-spline when it has Age
    only. The family config is read from one voxel, so it must not depend on
    which: with more than one covariate in the family, it is the composite
    form, and each voxel's own basis is rebuilt from it by its covariate count.
    """
    part = basis_mean["part"] if basis_mean.get("basis_function") == "CompositeBasis" \
        else basis_mean
    if n_covariates > 1:
        return {"basis_function": "CompositeBasis", "part": part}
    return part


def family_config(norm, reg_doc):
    """Config shared by every voxel, taken from the first one.

    convert_marker checks the mean basis settings and the batch-effect order
    at every voxel; the covariates are collected over all voxels.
    """
    reg = reg_doc["model"]
    regression_keys = [
        "type", "ptk_version", "fixed_effect", "fixed_effect_slope",
        "fixed_effect_slope_indices", "heteroskedastic", "fixed_effect_var",
        "fixed_effect_var_slope", "fixed_effect_var_slope_indices", "warp_name",
        "warp_params", "n_gamma", "warp_reparam", "models_variance", "ard",
        "var_D", "n_hyp",
    ]
    first_cov = norm["covariates"][0]
    return {
        "inscaler": norm["inscaler"],
        "outscaler": norm["outscaler"],
        "inscaler_settings": scaler_settings(norm["inscalers"][first_cov]),
        "outscaler_settings": scaler_settings(reg_doc["outscaler"]),
        "normative": {k: norm.get(k) for k in NORMATIVE_FLAGS},
        "response_var": reg["name"],
        "regression_state": {k: reg.get(k) for k in ("is_from_dict", "transfered")},
        "batch_effect_dims": batch_effect_dims(norm, reg_doc),
        "y_transform": norm.get("y_transform"),
        "regression": {k: reg.get(k) for k in regression_keys},
        "basis_mean": mean_basis_config(reg_doc),
        "basis_var": {**strip_basis(reg["basis_function_var"]),
                      "basis_column": reg["basis_function_var"].get("basis_column")},
        "template_regression_model": norm.get("template_regression_model"),
    }
