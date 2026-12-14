"""n01_store.py -- step 4's models, read from and written to nmzarr stores.

Used by n01_transfer_models.py. The UKB priors come as one nmzarr store
(format 0.3, src/nmzarr; python -m nmzarr convert makes it from the
training run's archives), and --mode extend writes the extended models as
another, <models-out-dir>/Models_n<MARKER>.zarr:

  * docs() rebuilds one voxel's normative_model.json and
    regression_model.json content from a block of store rows, and
    model_from_docs() turns them into a NormativeModel the way
    NormativeModel.load() does. The fork's own from_dict() methods build
    the BLR, the basis functions and the scalers.
  * record_from_model() takes a fitted NormativeModel apart into the record
    the converter stores (src/nmzarr/read_pcn14.voxel_record), and
    ExtendedStore writes those records into a new store, whole shards at a
    time.

The store keeps only the upper triangle of each voxel's posterior precision
A, so a rebuilt A is exactly symmetric. The fork's own A is symmetric to a
few ULP, so predictions and refits from a store can differ from the
archive's in the last digits; in about 2% of voxels the extension's
optimizer then ends at a different optimum. Everything else is stored
exactly. See docs/nmzarr/explanation/design.md.
"""

import copy
import datetime
import os
import shutil
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import zarr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
if os.path.join(REPO, "src") not in sys.path:
    sys.path.insert(0, os.path.join(REPO, "src"))

from nmzarr import convert, layout, read_pcn14  # noqa: E402

# pcntoolkit (about 5 s to import) is imported where a model is rebuilt, so
# that reading a store, as --mode apply's kernel does, does not load it.

def open_marker(path, marker):
    """(root group, marker group) of a format 0.3 store, read only."""
    if not os.path.isdir(path):
        raise SystemExit(f"Error: model store not found: {path}")
    root = zarr.open_group(path, mode="r")
    version = root.attrs.get("nmzarr_format_version")
    if version != layout.FORMAT_VERSION:
        raise SystemExit(f"Error: {path} is nmzarr format {version}; this reader needs "
                         f"{layout.FORMAT_VERSION}. Reconvert the archives with "
                         f"python -m nmzarr convert.")
    if marker not in root:
        raise SystemExit(f"Error: {path} has no group for marker {marker} "
                         f"(markers: {root.attrs.get('markers')})")
    return root, root[marker]


def read_rows(group, lo, hi):
    """Rows lo..hi-1 of every marker array, as numpy arrays."""
    names = layout.marker_arrays(dict(group.attrs)["dims"])
    return {name: group[name][lo:hi] for name in names}


def read_rows_to_files(group, lo, hi, out_dir):
    """read_rows into .npy files in out_dir, memory-mapped read-only.

    Read one shard at a time, so the rows are never all in memory; the
    workers map the same files.
    """
    os.makedirs(out_dir, exist_ok=True)
    out = {}
    for name in layout.marker_arrays(dict(group.attrs)["dims"]):
        arr = group[name]
        path = os.path.join(out_dir, f"{name}.npy")
        dst = np.lib.format.open_memmap(path, mode="w+", dtype=arr.dtype,
                                        shape=(hi - lo,) + arr.shape[1:])
        for s0 in range(lo, hi, layout.SHARD_VOXELS):
            s1 = min(s0 + layout.SHARD_VOXELS, hi)
            dst[s0 - lo:s1 - lo] = arr[s0:s1]
        dst.flush()
        del dst
        out[name] = np.load(path, mmap_mode="r")
    return out


# ---------------------------------------------------------------------------
# Store rows -> PCNtoolkit
# ---------------------------------------------------------------------------


class Family:
    """A marker group's attributes, with lookups docs() needs per voxel."""

    def __init__(self, attrs):
        self.attrs = attrs
        self.covariates = list(attrs["covariates"])
        self.dims = list(attrs["batch_effect_dims"])
        D = attrs["dims"]["D"]
        self.D = D
        self.iu = np.triu_indices(D)
        # Level columns of each batch-effect name, in the store's column order.
        self.level_cols = {be: [] for be in self.dims}
        for col, lv in enumerate(attrs["be_level_columns"]):
            be, level = lv.split("=", 1)
            self.level_cols[be].append((col, level))
        self.composite = attrs["basis_mean"].get("basis_function") == "CompositeBasis"


def _scaler(settings, values):
    return {**settings, **{f: float(v) for f, v in zip(layout.SCALER_FIELDS, values)}}


def _mean_basis(fam, n_cov_used, fitted=None):
    """The mean basis dict: fitted is None for the template, else
    [(knots, (min, max)), ...] per covariate in use."""
    cfg = fam.attrs["basis_mean"]
    settings = cfg["part"] if fam.composite else cfg
    parts = []
    for p in range(n_cov_used):
        part = {"basis_column": p, **settings}
        if fitted is None:
            part.update(is_fitted=False, min=None, max=None, knots=None)
        else:
            knots, (lo, hi) = fitted[p]
            part.update(is_fitted=True, min=float(lo), max=float(hi), knots=knots)
        parts.append(part)
    # Training built a CompositeBasis only for voxels with more than one
    # covariate; an Age-only voxel has a plain B-spline.
    if fam.composite and n_cov_used > 1:
        return {"basis_function": "CompositeBasis", "parts": parts}
    return parts[0]


def _template(fam, n_cov_used):
    """This voxel's template_regression_model: the family's, with one mean
    basis part per covariate the voxel uses."""
    t = copy.deepcopy(fam.attrs["template_regression_model"])
    t["basis_function_mean"] = _mean_basis(fam, n_cov_used)
    return t


def docs(fam, rows, i):
    """(normative_model.json, regression_model.json) content of row i.

    The same dicts NormativeModel.save() writes, apart from save_dir (None)
    and A (rebuilt symmetric from its upper triangle).
    """
    used = rows["cov_used"][i]
    covs = [c for c, u in zip(fam.covariates, used) if u]
    ci = [fam.covariates.index(c) for c in covs]
    d = int(rows["n_weights"][i])

    A = np.empty((fam.D, fam.D))
    A[fam.iu] = rows["A_triu"][i]
    A.T[fam.iu] = rows["A_triu"][i]
    hyp = rows["hyp"][i]
    gamma = rows["gamma"][i]

    unique, counts_inv, maps_inv, be_maps, be_ranges = {}, {}, {}, {}, {}
    for be in fam.dims:
        present = sorted((int(rows["be_map"][i, col]), col, level)
                         for col, level in fam.level_cols[be] if rows["be_map"][i, col] >= 0)
        unique[be] = [level for _, _, level in present]
        be_maps[be] = {level: k for k, _, level in present}
        counts_inv[be] = {f"{k}_{int(rows['be_counts'][i, col])}": level
                          for k, col, level in present}
        maps_inv[be] = {f"{k}_{k}": level for k, _, level in present}
        be_ranges[be] = {
            level: {c: {"min": float(rows["be_cov_ranges"][i, col, j, 0]),
                        "max": float(rows["be_cov_ranges"][i, col, j, 1])}
                    for c, j in zip(covs, ci)}
            for _, col, level in present}

    attrs = fam.attrs
    knots = rows["mean_knots"][i]
    mean = _mean_basis(fam, len(covs), [
        (knots[j][~np.isnan(knots[j])].tolist(), rows["mean_minmax"][i, j]) for j in ci])
    var = {**attrs["basis_var"], "is_fitted": True,
           "min": float(rows["var_minmax"][i, 0]), "max": float(rows["var_minmax"][i, 1])}

    template = _template(fam, len(covs))
    rv = attrs["response_var"]
    reg = copy.deepcopy(template)
    reg.update(attrs["regression_state"])
    reg.update({
        "name": rv, "_name": rv, "is_fitted": True,
        "gamma": gamma[~np.isnan(gamma)].tolist(),
        "basis_function_mean": mean,
        "basis_function_var": var,
        "hyp": hyp[~np.isnan(hyp)].tolist(),
        "be_maps": be_maps,
        "D": d,
        "var_D": int(rows["n_var_weights"][i]),
        "n_hyp": int(np.count_nonzero(~np.isnan(hyp))),
        "N": int(rows["N"][i]),
        "A": A[:d, :d].tolist(),
        "m": rows["m"][i, :d].tolist(),
        "nlZ": float(rows["nlZ"][i]),
    })
    norm = {
        **attrs["normative"],
        "save_dir": None,
        "template_regression_model": template,
        "inscalers": {c: _scaler(attrs["inscaler_settings"], rows["inscaler"][i, j])
                      for c, j in zip(covs, ci)},
        "is_fitted": True,
        "inscaler": attrs["inscaler"],
        "outscaler": attrs["outscaler"],
        "y_transform": attrs["y_transform"],
        "covariates": covs,
        "unique_batch_effects": unique,
        "inverse_batch_effect_counts": counts_inv,
        "batch_effects_maps": maps_inv,
        "batch_effect_covariate_ranges": be_ranges,
        "covariate_ranges": {c: {"min": float(rows["cov_ranges"][i, j, 0]),
                                 "max": float(rows["cov_ranges"][i, j, 1])}
                             for c, j in zip(covs, ci)},
    }
    reg_doc = {"model": reg,
               "outscaler": _scaler(attrs["outscaler_settings"], rows["outscaler"][i])}
    return norm, reg_doc


def model_from_docs(norm, reg_doc, save_dir="unused"):
    """NormativeModel.load() from the two dicts instead of two files."""
    from pcntoolkit import NormativeModel
    from pcntoolkit.math_functions.scaler import Scaler
    from pcntoolkit.regression_model.blr import BLR

    version = norm.get("ptk_version", "0.0.0")
    reg = reg_doc["model"]
    rv = reg["name"]
    if reg["type"] != "BLR":
        raise ValueError(f"regression model type {reg['type']}; only BLR is supported")
    reg_version = reg.get("ptk_version", "0.0.0")
    model = NormativeModel(
        template_regression_model=BLR.from_dict(norm["template_regression_model"], None),
        savemodel=norm["savemodel"], evaluate_model=norm["evaluate_model"],
        saveresults=norm["saveresults"], saveplots=norm["saveplots"], save_dir=save_dir,
        inscaler=norm["inscaler"], outscaler=norm["outscaler"],
        y_transform=norm.get("y_transform"), name=norm["name"],
        predict_train=norm.get("predict_train", True),
    )
    model.regression_models = {rv: BLR.from_dict(reg, None)}
    model.outscalers = {rv: Scaler.from_dict(reg_doc["outscaler"], version=reg_version)}
    model.response_vars = [rv]
    model.inscalers = {k: Scaler.from_dict(v, version=version)
                       for k, v in norm["inscalers"].items()}
    model.batch_effects_maps = {be: {v: int(k.split("_")[1]) for k, v in mp.items()}
                                for be, mp in norm["batch_effects_maps"].items()}
    model.batch_effect_counts = read_pcn14.batch_effect_counts(norm)
    model.batch_effect_covariate_ranges = norm["batch_effect_covariate_ranges"]
    model.unique_batch_effects = norm["unique_batch_effects"]
    model.covariates = norm["covariates"]
    model.covariate_ranges = norm["covariate_ranges"]
    model.is_fitted = norm["is_fitted"]
    return model


# ---------------------------------------------------------------------------
# PCNtoolkit -> store
# ---------------------------------------------------------------------------


def model_docs(model):
    """The two dicts NormativeModel.save() would write, without writing them."""
    rv = model.response_vars[0]
    return model.to_dict(), {"model": model[rv].to_dict(),
                             "outscaler": model.outscalers[rv].to_dict()}


def record_from_model(model):
    """(record, batch-effect dims) of a fitted model, as the converter stores it."""
    norm, reg_doc = model_docs(model)
    return (read_pcn14.voxel_record(norm, reg_doc),
            read_pcn14.batch_effect_dims(norm, reg_doc))


def family_config(model):
    """The family-wide settings (marker group attributes) of a fitted model."""
    norm, reg_doc = model_docs(model)
    config = read_pcn14.family_config(norm, reg_doc)
    config["source_ptk_version"] = reg_doc["model"].get("ptk_version")
    return config


def pad_records(records, layout):
    """Records -> one padded block of store rows (convert.fill_voxel each).

    Returns (block, batch-effect dims); every record must list its batch
    effects in the same order.
    """
    block = convert.empty_buffers(len(records), layout["dims"])
    dims = None
    for k, (rec, be_dims) in enumerate(records):
        if dims is None:
            dims = be_dims
        elif be_dims != dims:
            raise ValueError(f"batch effects {be_dims}, not in the order {dims}")
        convert.fill_voxel(block, k, rec, layout["cov_ix"], layout["levels"])
    return block, dims


def _git_commit():
    try:
        return subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], check=True,
                              capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def prior_base(prior_root, prior_group):
    """What an extended store takes from its prior store (ExtendedStore's base)."""
    pattrs = dict(prior_group.attrs)
    proot = dict(prior_root.attrs)
    return {
        "mask": prior_root["mask"][...], "affine": prior_root["affine"][...],
        "ijk": prior_root["ijk"][...], "n_vox": int(proot["n_vox"]),
        "covariates": list(pattrs["covariates"]), "dims": dict(pattrs["dims"]),
        "levels": set(pattrs["be_level_columns"]),
        "root_attrs": {k: proot.get(k) for k in (
            "voxel_order", "mask_source", "mask_sha256", "voxel_index_source",
            "voxel_index_sha256", "source_ptk_version")},
    }


def design_base(mask_path, index_path, covariates, probe_model, levels):
    """ExtendedStore's base for --mode fit, which has no prior store.

    The grid comes from the mask and the voxel-index table, as in
    python -m nmzarr convert. The array sizes come from probe_model: a model
    of the design fitted with every covariate and every batch level, which
    has the most weights, hyperparameters and knots any voxel can have.
    """
    from nmzarr import spatial

    mask, affine, ijk, mask_sha, index_sha = spatial.load_mask(mask_path, index_path)
    rec, _ = record_from_model(probe_model)
    dims = {
        "D": rec["m"].shape[0], "n_hyp": rec["hyp"].shape[0],
        "n_gamma": rec["gamma"].shape[0],
        "n_knots": max(k.shape[0] for k in rec["mean_knots"].values()),
        "n_cov": len(covariates), "n_be_levels": len(levels),
    }
    norm, reg_doc = model_docs(probe_model)
    return {
        "mask": mask, "affine": affine, "ijk": ijk, "n_vox": int(ijk.shape[0]),
        "covariates": list(covariates), "dims": dims, "levels": set(levels),
        "root_attrs": {
            "voxel_order": spatial.VOXEL_ORDER,
            "mask_source": os.path.basename(mask_path), "mask_sha256": mask_sha,
            "voxel_index_source": os.path.basename(index_path),
            "voxel_index_sha256": index_sha,
            "source_ptk_version": reg_doc["model"].get("ptk_version"),
        },
    }


class ExtendedStore:
    """A new store for one marker's fitted models, written shard by shard.

    base (prior_base or design_base) gives the grid, the covariates, the
    array sizes and the batch levels already known. Under --mode extend the
    family is the prior's with the cohort's levels added: the level columns
    are the prior's plus every level in the cohort, and D grows by one
    weight per new level (one fixed-effect column each). Under --mode fit the
    base already has every cohort level.

    put_block() buffers rows in memory. chunk_done() writes every shard
    that no remaining range of voxels touches, in a background thread; each
    write covers whole shards, so nothing is read back. finish() writes the rest and the
    attributes, then renames <path>.partial to <path>. abort() removes the
    partial store.
    """

    def __init__(self, path, marker, base, cohort_levels, chunk_ranges, provenance=None,
                 family="extended"):
        self.path, self.marker = path, marker
        self.partial = path + ".partial"
        self.base_root_attrs = base["root_attrs"]
        self.family = family
        self.provenance = provenance or {}
        new = sorted(set(cohort_levels) - base["levels"])
        self.level_list = convert.level_columns(base["levels"] | set(cohort_levels))
        self.levels = {lv: i for i, lv in enumerate(self.level_list)}
        self.covariates = list(base["covariates"])
        self.cov_ix = {c: i for i, c in enumerate(self.covariates)}
        self.dims = dict(base["dims"])
        self.dims["D"] += len(new)
        self.dims["n_be_levels"] = len(self.level_list)
        self.n_vox = base["n_vox"]
        self.shard = layout.SHARD_VOXELS

        for p in (self.partial, self.path):
            if os.path.exists(p):
                print(f"[{marker}] removing the existing {p}", flush=True)
                shutil.rmtree(p)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.root = zarr.open_group(self.partial, mode="w-", zarr_format=3)
        self.root.create_array("mask", data=base["mask"], chunks=base["mask"].shape,
                               dimension_names=("dim_0", "dim_1", "dim_2"))
        self.root.create_array("affine", data=base["affine"], chunks=(4, 4))
        convert._create(self.root, "ijk", self.n_vox, (3,), np.int32, -1)[...] = base["ijk"]
        self.group = self.root.create_group(marker)
        self.arrays = convert.create_marker_arrays(self.group, self.n_vox, self.dims)

        self.remaining = list(chunk_ranges)   # [(lo, hi)] not yet done
        self.buffers = {}                     # shard index -> buffers
        self.n_models = 0
        self.config = None
        self.dims_order = None
        self._pool = ThreadPoolExecutor(max_workers=1, thread_name_prefix="zarr-write")
        self._futures = []
        self._lock = threading.Lock()

    def layout(self):
        """What a worker needs to pad records into this store's rows."""
        return {"dims": self.dims, "cov_ix": self.cov_ix, "levels": self.levels}

    def put_block(self, voxels, block, be_dims, config=None):
        """Rows already padded by a worker (pad_records): block[name][k] is
        voxel voxels[k]'s row of array name."""
        if config is not None and self.config is None:
            self.config = config
            self.dims_order = config["batch_effect_dims"]
        if self.dims_order is not None and be_dims is not None and be_dims != self.dims_order:
            raise ValueError(f"voxels {voxels[0]}..{voxels[-1]}: batch effects {be_dims}, "
                             f"not in the order {self.dims_order}")
        voxels = np.asarray(voxels)
        for s in np.unique(voxels // self.shard):
            sel = voxels // self.shard == s
            if s not in self.buffers:
                n = min(self.shard, self.n_vox - s * self.shard)
                self.buffers[s] = convert.empty_buffers(n, self.dims)
            local = voxels[sel] - s * self.shard
            for name, arr in self.buffers[s].items():
                arr[local] = block[name][sel]
        self.n_models += len(voxels)

    def _write(self, s, buf):
        lo = s * self.shard
        hi = lo + buf["has_model"].shape[0]
        for name, arr in self.arrays.items():
            arr[lo:hi] = buf[name]

    def chunk_done(self, lo, hi):
        self.remaining = [r for r in self.remaining if r != (lo, hi)]
        for s in sorted(self.buffers):
            s_lo, s_hi = s * self.shard, (s + 1) * self.shard
            if not any(r_lo < s_hi and r_hi > s_lo for r_lo, r_hi in self.remaining):
                self._futures.append(self._pool.submit(self._write, s, self.buffers.pop(s)))

    def finish(self):
        for s in sorted(self.buffers):
            self._futures.append(self._pool.submit(self._write, s, self.buffers.pop(s)))
        for f in self._futures:
            f.result()
        if self.config is None:
            raise SystemExit(f"Error: [{self.marker}] no model was fitted; "
                             f"nothing to write to {self.path}")
        config = dict(self.config)
        config["covariates"] = self.covariates
        # From the first model the workers returned, which may use Age only.
        config["basis_mean"] = read_pcn14.family_basis_mean(config["basis_mean"],
                                                            len(self.covariates))
        self.group.attrs.update(convert.marker_attrs(
            config, self.dims, self.level_list, self.n_models, []))
        battrs = self.base_root_attrs
        self.root.attrs.update({
            **{k: battrs.get(k) for k in ("voxel_order", "mask_source", "mask_sha256",
                                          "voxel_index_source", "voxel_index_sha256")},
            "nmzarr_format_version": layout.FORMAT_VERSION,
            "family": self.family,
            "markers": [self.marker],
            "n_vox": self.n_vox,
            ("extended_from" if self.family == "extended" else "fitted_on"): self.provenance,
            "converter_git_commit": _git_commit(),
            "created": datetime.datetime.now(datetime.timezone.utc).isoformat(
                timespec="seconds"),
            "chunk_voxels": layout.CHUNK_VOXELS,
            "shard_voxels": layout.SHARD_VOXELS,
            "source_ptk_version": battrs.get("source_ptk_version"),
        })
        zarr.consolidate_metadata(self.partial)
        os.replace(self.partial, self.path)
        return self.n_models

    def abort(self):
        for f in self._futures:
            f.cancel()
        self._pool.shutdown(wait=True)
        shutil.rmtree(self.partial, ignore_errors=True)
