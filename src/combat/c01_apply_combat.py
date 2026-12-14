#!/usr/bin/env python
"""c01_apply_combat.py — apply a UKB ComBat prior to one VoxNorm microstructure
matrix, using the empirical-Bayes ("CB-Predict", Johnson et al. 2007 / Xin et
al. 2026) estimator.

Vectorized across voxels instead of a per-voxel Python loop;
docs/explanation/combat-method.md describes the method.
src/combat/c01_apply_combat_selftest.py checks the vectorized code
here against a direct, unoptimized port of the reference loop on synthetic
data.

Two modes. --mode fit estimates the batch effects below on the cohort's
adaptation rows, saves them with a copy of the prior to
<models-out>/<marker>.npz, and corrects every scan. --mode apply reads that
file and corrects every scan of another matrix with it, with no estimation:
each scan's correction depends only on its own age, sex and batch, so new
scans from a batch the model was fit on can be harmonized later.

Called by src/combat/c01_apply_combat.sh, once per marker. Not meant to be run
directly by a user -- see bin/nm_3_combat.sh.

Model (identical to the reference):
  stand_mean = grand_mean + covars @ beta_bio        (UKB standardization target)
  R          = (Y - stand_mean) / sigma              (standardized residual)
  gamma_hat, delta2_hat = per-batch mean/var of R on HC rows only (method of
                           moments, "Pass 1")
  gamma_bar, tau2, lambda, theta = cross-voxel EB hyperparameters, pooled
                           over every voxel this run touches (the reference
                           pooled per 10,000-voxel chunk; whole-brain
                           pooling here is deliberate)
  gamma*, delta* = iterative EB shrinkage of (gamma_hat, delta2_hat) toward
                           (gamma_bar, tau2/lambda/theta), "Pass 2"
  Y_corrected = (R - gamma*) / delta* * sigma + stand_mean, for every subject

Only gamma*/delta* (batch location/scale) are removed; grand_mean, beta_bio,
sigma come from the UKB prior and are never re-fit here, so age/sex effects
and the UKB reference scale both survive the correction.
"""

import argparse
import glob
import json
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd

# Agg: this runs on a cluster with no display, and must be selected before
# pyplot is imported anywhere (including by a later `import matplotlib.pyplot`
# in this same process) or matplotlib defaults to probing for one.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from nm_qcplot import to_volume, voxel_grid  # noqa: E402
from nm_matrix import (incomplete_scans, read_voxel_parquet, require_parquet,  # noqa: E402
                       write_voxel_matrix)

# ---------------------------------------------------------------------------
# Prior loading
# ---------------------------------------------------------------------------

_CHUNK_RE = re.compile(r"_c(\d+)\.json$")


def load_prior(priors_dir, marker):
    """Load and concatenate prior_<marker>_c0.json .. c<N>.json in numeric
    chunk order (same as the reference's merge_combat_priors), returning the
    whole-brain arrays plus the chunk boundaries (useful as block boundaries
    for the pass-1/pass-2 loops below, so blocking follows the same
    partition the priors were fit under)."""
    pattern = os.path.join(priors_dir, f"prior_{marker}_c*.json")
    paths = glob.glob(pattern)
    if not paths:
        raise SystemExit(f"Error: no prior files found matching {pattern}")

    def chunk_num(p):
        m = _CHUNK_RE.search(os.path.basename(p))
        if not m:
            raise SystemExit(
                f"Error: prior filename does not match prior_<MARKER>_c<N>.json: {p}"
            )
        return int(m.group(1))

    paths.sort(key=chunk_num)

    grand_mean_parts, beta_bio_parts, sigma_parts, valid_parts = [], [], [], []
    bio_names = None
    boundaries = []
    offset = 0
    for p in paths:
        with open(p) as f:
            d = json.load(f)
        gm = np.asarray(d["grand_mean"], dtype=np.float64)
        bb = np.asarray(d["beta_bio"], dtype=np.float64)  # (n_bio, chunk_v)
        sg = np.asarray(d["sigma"], dtype=np.float64)
        vl = np.asarray(d["valid"], dtype=bool)
        n = gm.shape[0]

        this_bio_names = list(d["bio_covariate_names"])
        if bio_names is None:
            bio_names = this_bio_names
        elif this_bio_names != bio_names:
            raise SystemExit(
                f"Error: {p} has bio_covariate_names {this_bio_names}, "
                f"expected {bio_names} (from an earlier chunk of this same marker)"
            )

        grand_mean_parts.append(gm)
        beta_bio_parts.append(bb)
        sigma_parts.append(sg)
        valid_parts.append(vl)
        boundaries.append((offset, offset + n))
        offset += n

    return dict(
        grand_mean=np.concatenate(grand_mean_parts),
        beta_bio=np.concatenate(beta_bio_parts, axis=1),
        sigma=np.concatenate(sigma_parts),
        valid=np.concatenate(valid_parts),
        bio_names=bio_names,
        boundaries=boundaries,
        n_voxels=offset,
        n_chunks=len(paths),
    )


# ---------------------------------------------------------------------------
# IDs / demographics loading + validation
# ---------------------------------------------------------------------------


def load_ids(ids_path):
    if not os.path.exists(ids_path):
        raise SystemExit(f"Error: ids file not found: {ids_path}")
    ids = pd.read_csv(ids_path, sep="\t", header=None, names=["id", "timepoint"], dtype=str)
    ids["id"] = ids["id"].astype(str).str.strip()
    ids["timepoint"] = ids["timepoint"].astype(str).str.strip()
    return ids


def _parse_sex_series(s):
    def one(v):
        low = str(v).strip().lower()
        if low in ("0", "1"):
            return int(low)
        if low in ("female", "f"):
            return 0
        if low in ("male", "m"):
            return 1
        raise ValueError(v)

    out, bad = [], []
    for v in s:
        try:
            out.append(one(v))
        except ValueError:
            bad.append(v)
    if bad:
        raise SystemExit(
            "Error: unrecognized 'sex' value(s) in demographics: "
            f"{sorted(set(map(str, bad)))[:10]} (expected 0/1 or Female/Male/F/M)"
        )
    return np.array(out, dtype=np.float64)


def adaptation_mask(demo):
    """Rows that estimate gamma/delta: hc_adaptation == 1 and qc == 1."""
    return (demo["hc_adaptation"] == 1) & (demo["qc"] == 1)


def _keep_one_hc_per_subject(demo, which):
    """--hc-one-per-subject oldest|youngest: among adaptation rows, keep one
    scan per subject, the one at the highest (oldest) or lowest (youngest)
    age, and demote the rest to hc_adaptation = 0. qc == 0 rows are not
    candidates, so a failed scan never displaces a usable one. Demoted rows
    are NOT removed -- they are still harmonized normally, just excluded
    from gamma/delta estimation."""
    demo = demo.copy()
    hc_rows = demo[adaptation_mask(demo)]
    keep_idx = (
        hc_rows.sort_values("age", ascending=(which == "youngest"))
        .drop_duplicates(subset="id", keep="first")
        .index
    )
    demote_idx = demo.index[demo["hc_adaptation"] == 1].difference(keep_idx)
    demo.loc[demote_idx, "hc_adaptation"] = 0
    return demo


def _parse_01(demo, col):
    raw = demo[col].astype(str).str.strip()
    bad = ~raw.isin(["0", "1"])
    if bad.any():
        raise SystemExit(
            f"Error: '{col}' must be 0 or 1; found other values for {int(bad.sum())} "
            f"row(s), e.g. {sorted(set(demo.loc[bad, col]))[:10]}"
        )
    return raw.astype(int)


FIT_COLUMNS = ["id", "timepoint", "age", "sex", "batch", "hc_adaptation", "qc"]
APPLY_COLUMNS = ["id", "timepoint", "age", "sex", "batch"]


def load_and_validate_demographics(demo_path, ids_df, min_per_batch_hc, hc_one_per_subject):
    """--mode fit: load, validate, and reorder the user-supplied demographics
    TSV to match the matrix's own row order, then drop the batch levels with
    too few adaptation rows. All failures here are fatal; the contract is in
    docs/reference/file_formats.md ("Demographics table")."""
    demo = _read_demographics(demo_path, ids_df, FIT_COLUMNS)
    if hc_one_per_subject:
        demo = _keep_one_hc_per_subject(demo, hc_one_per_subject)

    # A batch level with fewer than min_per_batch_hc adaptation rows (none at
    # all included) cannot be estimated: all its rows leave the run, and the
    # harmonized matrix and later steps never see them.
    hc_counts = demo.loc[adaptation_mask(demo), "batch"].value_counts()
    counts = {b: int(hc_counts.get(b, 0)) for b in sorted(demo["batch"].unique())}
    small = {b: n for b, n in counts.items() if n < min_per_batch_hc}
    if small:
        dropped = demo["batch"].isin(small)
        print(
            f"Note: batch level(s) with fewer than {min_per_batch_hc} adaptation rows "
            f"(hc_adaptation == 1, qc == 1; --min-per-batch-hc) are left out: "
            f"{small}; {int(dropped.sum())} row(s) are not harmonized or written."
        )
        demo = demo[~dropped].reset_index(drop=True)
    demo.attrs["excluded_batches"] = small

    kept = {b: n for b, n in counts.items() if b not in small}
    if len(kept) < 2:
        raise SystemExit(
            f"Error: need >= 2 'batch' levels with >= {min_per_batch_hc} adaptation "
            f"rows (hc_adaptation == 1, qc == 1); adaptation rows per level: {counts}"
        )

    return demo


def load_demographics_for_apply(demo_path, ids_df, model_batches):
    """--mode apply: the same checks as fit, but hc_adaptation and qc are
    optional (nothing is estimated; when both are there, the QC reports the
    match to UKB on the adaptation rows). Rows whose batch the model was not
    fit on cannot be corrected: they leave the run, like fit's small batches."""
    demo = _read_demographics(demo_path, ids_df, APPLY_COLUMNS)
    known = set(model_batches)
    unknown = demo.loc[~demo["batch"].isin(known), "batch"].value_counts()
    if len(unknown):
        print(
            f"Note: batch level(s) the model was not fit on are left out: "
            f"{ {str(b): int(n) for b, n in unknown.items()} }; "
            f"{int(unknown.sum())} row(s) are not harmonized or written. "
            f"Model batches: {sorted(known)}."
        )
        demo = demo[demo["batch"].isin(known)].reset_index(drop=True)
    demo.attrs["excluded_batches"] = {str(b): int(n) for b, n in unknown.items()}
    if len(demo) == 0:
        raise SystemExit(
            f"Error: no row of --demographics {demo_path} is in a batch the model was "
            f"fit on ({sorted(known)}). 'batch' must use the same labels as at fit time."
        )
    return demo


def has_adaptation_columns(demo):
    return "hc_adaptation" in demo.columns and "qc" in demo.columns


def _read_demographics(demo_path, ids_df, required):
    """Read the demographics TSV, check the columns in `required` (plus
    hc_adaptation and qc whenever both are there), and return it in the
    matrix's own row order."""
    if not os.path.exists(demo_path):
        raise SystemExit(f"Error: --demographics file not found: {demo_path}")

    demo = pd.read_csv(demo_path, sep="\t", dtype=str)
    missing_cols = [c for c in required if c not in demo.columns]
    if missing_cols:
        hint = (" The 'hc' column is now called 'hc_adaptation'."
                if "hc" in missing_cols or "hc" in demo.columns else "")
        raise SystemExit(
            f"Error: --demographics {demo_path} is missing required column(s) "
            f"{missing_cols}. Required columns: {required}.{hint}"
        )

    demo = demo.copy()
    demo["id"] = demo["id"].astype(str).str.strip()
    demo["timepoint"] = demo["timepoint"].astype(str).str.strip()

    dup = demo.duplicated(subset=["id", "timepoint"], keep=False)
    if dup.any():
        keys = sorted(set(zip(demo.loc[dup, "id"], demo.loc[dup, "timepoint"])))
        raise SystemExit(
            f"Error: --demographics {demo_path} has duplicate (id, timepoint) rows: "
            f"{keys[:20]}" + (" ... (more)" if len(keys) > 20 else "")
        )

    demo_keys = set(zip(demo["id"], demo["timepoint"]))
    matrix_keys = list(zip(ids_df["id"], ids_df["timepoint"]))
    matrix_key_set = set(matrix_keys)

    missing_from_demo = sorted(k for k in matrix_key_set if k not in demo_keys)
    if missing_from_demo:
        raise SystemExit(
            f"Error: {len(missing_from_demo)} (id, timepoint) row(s) in the matrix's ids "
            f"file have no matching row in --demographics {demo_path}: "
            f"{missing_from_demo[:20]}" + (" ... (more)" if len(missing_from_demo) > 20 else "")
        )

    # Rows for scans that are not in the matrix (not processed yet, or left
    # out of this build) are dropped: one demographics file serves every
    # build of the cohort.
    extra_in_demo = sorted(k for k in demo_keys if k not in matrix_key_set)
    if extra_in_demo:
        print(
            f"Note: {len(extra_in_demo)} (id, timepoint) row(s) in --demographics "
            f"{demo_path} are not in the matrix, or were left out above, and are ignored: "
            f"{extra_in_demo[:5]}" + (" ... (more)" if len(extra_in_demo) > 5 else "")
        )

    # Reorder to the matrix's own row order (and drop the rows above) --
    # never assume the file is already sorted.
    demo = demo.set_index(["id", "timepoint"]).loc[matrix_keys].reset_index()

    age = pd.to_numeric(demo["age"], errors="coerce")
    bad_age = demo.loc[age.isna(), ["id", "timepoint", "age"]]
    if len(bad_age) > 0:
        raise SystemExit(
            f"Error: non-numeric or missing 'age' for {len(bad_age)} row(s), e.g.:\n"
            f"{bad_age.head(10).to_string(index=False)}"
        )
    demo["age"] = age.astype(np.float64)

    demo["sex"] = _parse_sex_series(demo["sex"])

    if has_adaptation_columns(demo):
        demo["hc_adaptation"] = _parse_01(demo, "hc_adaptation")
        demo["qc"] = _parse_01(demo, "qc")

    batch = demo["batch"].astype(str).str.strip()
    bad_batch = batch.eq("") | batch.isna()
    if bad_batch.any():
        raise SystemExit(f"Error: 'batch' is empty for {int(bad_batch.sum())} row(s)")
    demo["batch"] = batch

    return demo


def collapse_batch(demo, label="combat_ukb"):
    """The post-harmonization covariate table: same as the input, with
    'batch' collapsed to one level, so a downstream model estimates one
    residual offset instead of per-scanner ones."""
    out = demo.copy()
    out["batch"] = label
    return out


# ---------------------------------------------------------------------------
# Model store: what --mode fit saves and --mode apply reads
# ---------------------------------------------------------------------------
#
# One file per marker, <models>/<marker>.npz. It holds everything the
# correction needs, so --mode apply never reads the priors: the batch
# estimates (gamma*, delta*) and the voxels they cover, plus a copy of the
# UKB prior arrays they were estimated against. The rest is for the QC and
# the record of how the model was fit. Kept in float64, as computed, so
# applying a model to the scans it was fit on gives the fit's output exactly.

MODEL_FORMAT = 1


def model_path(models_dir, marker):
    return os.path.join(models_dir, f"{marker}.npz")


def _pipeline_version():
    root = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")
    try:
        import subprocess
        out = subprocess.run(["git", "-C", root, "describe", "--tags", "--always", "--dirty"],
                             capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or "unknown"
    except Exception:  # noqa: BLE001 -- a record, never a reason to fail
        return "unknown"


def save_model(path, marker, prior, unique_batches, gamma_star, delta_star, valid_voxels,
               eb_params, n_hc_by_batch, all_cls, batch_cls, info):
    """Write the model for one marker, atomically (a half-written file is
    never left under the final name). eb_params is the dict from
    cross_voxel_eb_params; info is a dict of settings and provenance."""
    n_batch = len(unique_batches)
    eb = np.full((n_batch, 4), np.nan)
    for b, vals in eb_params.items():
        eb[b] = vals
    meta = dict(info, format=MODEL_FORMAT, marker=marker,
                batches=[str(b) for b in unique_batches],
                bio_names=list(prior["bio_names"]), n_voxels=int(prior["n_voxels"]),
                n_hc_by_batch={str(b): int(n) for b, n in zip(unique_batches, n_hc_by_batch)},
                nm_pipeline_version=_pipeline_version(),
                created=pd.Timestamp.now().isoformat(timespec="seconds"))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path[:-len(".npz")] + ".tmp.npz"
    np.savez_compressed(
        tmp, meta=np.array(json.dumps(meta)),
        batches=np.asarray(unique_batches, dtype=str),
        gamma_star=np.asarray(gamma_star, dtype=np.float64),
        delta_star=np.asarray(delta_star, dtype=np.float64),
        valid_voxels=np.asarray(valid_voxels, dtype=bool),
        eb_params=eb,
        grand_mean=prior["grand_mean"], beta_bio=prior["beta_bio"],
        sigma=prior["sigma"], prior_valid=prior["valid"],
        boundary_starts=np.array([s for s, _ in prior["boundaries"]], dtype=np.int64),
        all_cls=all_cls, batch_cls=batch_cls)
    os.replace(tmp, path)
    return meta


def load_model(path, marker):
    """The model saved by save_model, as a dict: 'prior' has the same keys
    as load_prior's result, so the correction code takes either."""
    if not os.path.isfile(path):
        raise SystemExit(f"Error: no ComBat model for {marker}: {path} not found. "
                         "Fit one with --mode fit, or check --models.")
    with np.load(path, allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    meta = json.loads(str(d["meta"]))
    if meta.get("format") != MODEL_FORMAT:
        raise SystemExit(f"Error: {path} is model format {meta.get('format')}; this "
                         f"version of step 3 reads format {MODEL_FORMAT}. Fit it again.")
    if meta.get("marker") != marker:
        raise SystemExit(f"Error: {path} is the model for {meta.get('marker')}, not {marker}.")
    n_vox = d["grand_mean"].shape[0]
    starts = [int(s) for s in d["boundary_starts"]]
    prior = dict(grand_mean=d["grand_mean"], beta_bio=d["beta_bio"], sigma=d["sigma"],
                 valid=d["prior_valid"].astype(bool), bio_names=meta["bio_names"],
                 boundaries=list(zip(starts, starts[1:] + [n_vox])),
                 n_voxels=n_vox, n_chunks=len(starts))
    eb_params = {b: tuple(float(v) for v in row)
                 for b, row in enumerate(d["eb_params"]) if not np.isnan(row).any()}
    return dict(meta=meta, prior=prior, batches=[str(b) for b in d["batches"]],
                gamma_star=d["gamma_star"], delta_star=d["delta_star"],
                valid_voxels=d["valid_voxels"].astype(bool), eb_params=eb_params,
                all_cls=d["all_cls"], batch_cls=d["batch_cls"])


def subset_model_batches(model, batches):
    """The model's per-batch arrays restricted to `batches` (a subset of
    model['batches']), in that order: the rows of gamma*/delta* then line up
    with build_batch_dummy's columns for this cohort."""
    idx = [model["batches"].index(b) for b in batches]
    eb = {new: model["eb_params"][old] for new, old in enumerate(idx) if old in model["eb_params"]}
    return (model["gamma_star"][idx], model["delta_star"][idx], eb, model["batch_cls"][idx])


# ---------------------------------------------------------------------------
# Core numerics (pure functions, exercised directly by the selftest)
# ---------------------------------------------------------------------------


def build_batch_dummy(batch_array):
    """One-hot batch design matrix. Returns (unique_batches, B) with
    B.shape == (n_subj, n_batch); B[i, k] == 1 iff subject i is in batch k."""
    unique_batches = np.array(sorted(set(batch_array)))
    B = (batch_array[:, None] == unique_batches[None, :]).astype(np.float64)
    return unique_batches, B


def compute_covars(demo, bio_names):
    """(n_subj, n_bio) covariate matrix, columns in the PRIOR's own order
    (bio_names) -- never the demographics file's column order, since that is
    what keeps beta_bio aligned to the right covariate."""
    colmap = {"age": "age", "sex": "sex"}
    cols = []
    for name in bio_names:
        key = colmap.get(name.lower())
        if key is None or key not in demo.columns:
            raise SystemExit(
                f"Error: prior expects covariate '{name}', which this script only knows "
                f"how to supply as demographics column 'age' or 'sex'. Got bio_names="
                f"{bio_names}."
            )
        cols.append(demo[key].to_numpy(dtype=np.float64))
    return np.column_stack(cols)


def pass1_moments(Y, covars, beta_bio, grand_mean, sigma, hc_mask, unique_batches, B,
                   prior_valid, min_per_batch_hc, boundaries):
    """Vectorized Pass 1: per-batch method-of-moments (gamma_hat, delta2_hat,
    n_hat) on standardized HC residuals, plus the per-voxel gate that decides
    whether a voxel enters valid_voxels at all. Blocked over `boundaries`
    (the prior's own chunk ranges) so no full-(n_subj, n_voxels) temporary
    other than Y itself is ever materialized. Y may be float32: each block
    is upcast to float64 by the arithmetic.

    Gate (identical to apply_combat_with_prior_eb, per voxel j):
      1. prior_valid[j]                                    else "no UKB prior"
      2. (hc_mask & ~isnan(Y[:,j])).sum() >= 2*min_per_batch_hc
      3. among batches PRESENT at voxel j: >= 2 present, and every present
         batch has >= min_per_batch_hc HC rows
    A voxel that fails any of these gets gamma_hat/delta2_hat/n_hat == nan/0
    for every batch and is excluded from valid_voxels -- Pass 2 then leaves
    it untouched, exactly like the reference.
    """
    n_subj, n_vox = Y.shape
    n_batch = len(unique_batches)

    gamma_hat = np.full((n_batch, n_vox), np.nan)
    delta2_hat = np.full((n_batch, n_vox), np.nan)
    n_hat = np.zeros((n_batch, n_vox), dtype=np.int64)
    valid_voxels = np.zeros(n_vox, dtype=bool)

    hc_col = hc_mask[:, None]

    for (start, end) in boundaries:
        Yb = Y[:, start:end]
        gm_b = grand_mean[start:end]
        bb_b = beta_bio[:, start:end]
        sig_b = sigma[start:end]
        prior_valid_b = prior_valid[start:end]

        stand_mean_b = gm_b[None, :] + covars @ bb_b
        with np.errstate(invalid="ignore", divide="ignore"):
            R_b = (Yb - stand_mean_b) / sig_b[None, :]

        col_valid_b = ~np.isnan(Yb)
        train_b = hc_col & col_valid_b  # (n_subj, chunk_v)
        train_f = train_b.astype(np.float64)

        n_bv = B.T @ train_f  # (n_batch, chunk_v) -- HC-and-non-nan count per batch/voxel
        present = n_bv > 0

        masked_R = np.where(train_b, R_b, 0.0)
        sum_R = B.T @ masked_R
        sumsq_R = B.T @ (masked_R ** 2)

        with np.errstate(invalid="ignore", divide="ignore"):
            mean_b = np.where(n_bv > 0, sum_R / np.where(n_bv > 0, n_bv, 1.0), np.nan)
            var_b = np.where(
                n_bv > 1,
                (sumsq_R / np.where(n_bv > 0, n_bv, 1.0) - mean_b ** 2)
                * n_bv / np.where(n_bv > 1, n_bv - 1, 1.0),
                np.nan,
            )
        var_b = np.maximum(var_b, 1e-6)

        train_count_total = train_b.sum(axis=0)
        n_present = present.sum(axis=0)
        batches_meet_min = np.all(np.where(present, n_bv >= min_per_batch_hc, True), axis=0)

        gate_pass_b = (
            prior_valid_b
            & (train_count_total >= 2 * min_per_batch_hc)
            & (n_present >= 2)
            & batches_meet_min
        )

        fill = gate_pass_b[None, :] & present
        gamma_hat[:, start:end] = np.where(fill, mean_b, np.nan)
        delta2_hat[:, start:end] = np.where(fill, var_b, np.nan)
        n_hat[:, start:end] = np.where(fill, n_bv, 0).astype(np.int64)
        valid_voxels[start:end] = gate_pass_b

    n_skip_prior = int((~prior_valid).sum())
    n_skip_sparse = int((prior_valid & ~valid_voxels).sum())
    return gamma_hat, delta2_hat, n_hat, valid_voxels, n_skip_prior, n_skip_sparse


def cross_voxel_eb_params(gamma_hat, delta2_hat):
    """Whole-brain-pooled EB hyperparameters per batch (gamma_bar, tau2,
    lambda, theta) -- Normal MoM for gamma, Inverse-Gamma MoM for delta^2.
    Deliberately pooled over every voxel this run touches, not per
    10,000-voxel chunk as the reference did. Returns a dict keyed by batch
    row index into gamma_hat/delta2_hat; a batch with < 2 usable voxels is
    simply absent (its voxels fall back to gamma*=0, delta*=1 downstream)."""
    n_batch = gamma_hat.shape[0]
    params = {}
    for b in range(n_batch):
        ok = ~np.isnan(gamma_hat[b])
        g = gamma_hat[b, ok]
        d = delta2_hat[b, ok]
        if g.size < 2:
            continue
        gamma_bar = float(g.mean())
        tau2 = float(max(g.var(ddof=1), 1e-10))
        m1 = float(d.mean())
        m2 = float(d.var(ddof=1))
        if m2 > 1e-10 and m1 > 0:
            lam = m1 ** 2 / m2 + 2
            theta = m1 ** 3 / m2 + m1
        else:
            lam, theta = 2.0, 1.0
        params[b] = (gamma_bar, tau2, lam, theta)
    return params


def eb_shrinkage(gamma_hat, delta2_hat, n_hat, eb_params, n_iter, conv_tol):
    """Vectorized Pass-2 fixed point per batch, over the whole-brain arrays
    (these are (n_batch, V) and tiny -- no chunking needed). Reproduces the
    reference's per-voxel `break`-on-convergence semantics exactly via a
    frozen/active mask: once a voxel's (gamma*, delta*^2) changes by less
    than conv_tol between consecutive iterations, it stops updating, just
    like the reference stops its Python loop for that voxel.

    gamma*  = (delta*^2 * gamma_bar + n * tau2 * gamma_hat) / (delta*^2 + n * tau2)
    SS      = (n-1) * delta2_hat + n * (gamma_hat - gamma*)^2
    delta*^2 = (theta + 0.5*SS) / (n/2 + lambda - 1)

    Returns (gamma_star, delta_star), each (n_batch, V), nan wherever the
    batch has no HC fit at that voxel (Pass 2's correction step maps that to
    the reference's fallback gamma*=0, delta*=1).
    """
    n_batch, n_vox = gamma_hat.shape
    gamma_star = np.full((n_batch, n_vox), np.nan)
    delta_star = np.full((n_batch, n_vox), np.nan)

    for b in range(n_batch):
        if b not in eb_params:
            continue  # stays nan -> fallback (0, 1) downstream
        gamma_bar, tau2, lam, theta = eb_params[b]

        g_mom = gamma_hat[b]
        d2_mom = delta2_hat[b]
        n_arr = n_hat[b].astype(np.float64)

        active = ~np.isnan(g_mom)
        if not active.any():
            continue

        idx = np.where(active)[0]
        g_star = g_mom[idx].copy()
        d2_star = d2_mom[idx].copy()
        g_mom_a = g_mom[idx]
        d2_mom_a = d2_mom[idx]
        n_a = n_arr[idx]
        live = np.ones(idx.shape[0], dtype=bool)

        for _ in range(n_iter):
            if not live.any():
                break
            li = np.where(live)[0]
            g_new = (d2_star[li] * gamma_bar + n_a[li] * tau2 * g_mom_a[li]) / (
                d2_star[li] + n_a[li] * tau2
            )
            ss = (n_a[li] - 1) * d2_mom_a[li] + n_a[li] * (g_mom_a[li] - g_new) ** 2
            d2_new = (theta + 0.5 * ss) / (n_a[li] / 2.0 + lam - 1.0)

            converged = (np.abs(g_new - g_star[li]) < conv_tol) & (
                np.abs(d2_new - d2_star[li]) < conv_tol
            )
            g_star[li] = g_new
            d2_star[li] = d2_new
            live[li[converged]] = False

        gamma_star[b, idx] = g_star
        delta_star[b, idx] = np.maximum(np.sqrt(np.maximum(d2_star, 0.0)), 1e-6)

    return gamma_star, delta_star


def apply_correction(Y, covars, beta_bio, grand_mean, sigma, hc_mask, B, gamma_star,
                      delta_star, valid_voxels, boundaries):
    """Pass-2 correction + write-in-place, blocked over `boundaries`. Also
    accumulates the QC counters that need a full pass over the matrix (which
    non-HC subjects were actually modified, and by how much) without keeping
    a second full copy of Y around."""
    n_subj = Y.shape[0]
    non_hc_mask = ~hc_mask
    non_hc_modified = np.zeros(n_subj, dtype=bool)
    abs_diff_sum = 0.0
    abs_diff_count = 0

    gamma_use = np.where(np.isnan(gamma_star), 0.0, gamma_star)
    delta_use = np.where(np.isnan(delta_star), 1.0, delta_star)

    # Match to UKB: the adaptation rows' standardized residuals against the
    # UKB prior, per batch, before and after correction (target: mean 0,
    # SD 1). Summed per block over the voxels actually corrected.
    n_batch = B.shape[1]
    resid = {k: [np.zeros(n_batch), np.zeros(n_batch)] for k in ("pre", "post")}
    resid_n = np.zeros(n_batch)

    for (start, end) in boundaries:
        Yb = Y[:, start:end]
        vv_b = valid_voxels[start:end]
        if not vv_b.any():
            continue

        gm_b = grand_mean[start:end]
        bb_b = beta_bio[:, start:end]
        sig_b = sigma[start:end]

        stand_mean_b = gm_b[None, :] + covars @ bb_b
        with np.errstate(invalid="ignore", divide="ignore"):
            R_b = (Yb - stand_mean_b) / sig_b[None, :]

        g_arr = B @ gamma_use[:, start:end]  # (n_subj, chunk_v)
        d_arr = B @ delta_use[:, start:end]

        with np.errstate(invalid="ignore", divide="ignore"):
            corrected = (R_b - g_arr) / d_arr * sig_b[None, :] + stand_mean_b

        apply_mask = (~np.isnan(Yb)) & vv_b[None, :]
        if not apply_mask.any():
            continue

        hc_applied = apply_mask & hc_mask[:, None]
        with np.errstate(invalid="ignore", divide="ignore"):
            R_post = (R_b - g_arr) / d_arr
        for key, arr in (("pre", R_b), ("post", R_post)):
            v = np.where(hc_applied, arr, 0.0)
            resid[key][0] += B.T @ v.sum(axis=1)
            resid[key][1] += B.T @ (v * v).sum(axis=1)
        resid_n += B.T @ hc_applied.sum(axis=1)

        diff = np.abs(corrected - Yb)
        nonhc_applied = apply_mask & non_hc_mask[:, None]
        if nonhc_applied.any():
            vals = diff[nonhc_applied]
            abs_diff_sum += float(vals.sum())
            abs_diff_count += int(vals.size)
            changed = np.any(nonhc_applied & (diff > 1e-12), axis=1)
            non_hc_modified |= changed

        Yb[apply_mask] = corrected[apply_mask]

    ukb_match = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        for key, (s1, s2) in resid.items():
            mean = np.where(resid_n > 0, s1 / np.maximum(resid_n, 1), np.nan)
            sd = np.sqrt(np.maximum(s2 / np.maximum(resid_n, 1) - mean ** 2, 0.0))
            ukb_match[key] = (mean, np.where(resid_n > 0, sd, np.nan))

    return dict(
        ukb_match=ukb_match,
        non_hc_modified=non_hc_modified,
        n_non_hc_total=int(non_hc_mask.sum()),
        mean_abs_delta_non_hc=(abs_diff_sum / abs_diff_count) if abs_diff_count else float("nan"),
    )


# ---------------------------------------------------------------------------
# Scale sanity check
# ---------------------------------------------------------------------------

# Markers whose values legitimately cross zero (log-Jacobian DBM maps: 0 =
# no volume change vs. the template, negative = local shrinkage, positive =
# expansion). check_scale()'s ratio-of-means diagnostic assumes a
# consistently-signed marker -- true for FA/MD/ICVF/ISOVF/OD, where a real
# x1000-type unit bug is the realistic failure mode. For a marker centered
# near zero, a genuine population-level mean SHIFT (not a scale bug -- e.g.
# an atrophic clinical cohort registered against a healthier reference
# template) can flip the ratio's sign and produce a wildly uninformative
# value with no unit mismatch involved. Always exempt these from the check.
SIGNED_MARKERS = frozenset({"jacobians_abs", "jacobians_rel"})


def check_scale(col_mean, grand_mean, prior_valid, marker):
    """UKB priors were fit on ses2_<marker>_anlm.tsv. If VoxNorm's own
    <marker>.parquet is not on that same scale (e.g. the x1000 rescale in
    nm_denoise_times1000, src/lib/lib_common.sh, applied an extra or
    missing time), grand_mean/sigma are meaningless and the harmonized
    output is silently wrong. A quality check, not a contract check (see lib_qc.sh's design
    note in the shell layer): it prints a WARNING and the run proceeds
    regardless, since a cohort that is genuinely on a different scale from
    UKB (rather than buggy) is a real, if unusual, case a human should be
    able to judge from the number rather than have refused outright.
    Exempts SIGNED_MARKERS (see comment above).

    Returns (status, ratio) for the QC table: status is "ok", "warn"
    (outside [0.1, 10]), "skipped_signed", or "skipped_no_data"; ratio is
    the median column-mean/grand_mean ratio, or None when not computed.
    """
    if marker in SIGNED_MARKERS:
        print(f"Scale check: {marker} is a signed/zero-crossing marker (log-Jacobian) -- "
              f"the ratio-of-means check isn't a meaningful diagnostic here (a real "
              f"population-level mean shift near zero can flip its sign without any "
              f"unit/scale bug). Skipping.", file=sys.stderr)
        return "skipped_signed", None
    col_mean = col_mean[prior_valid]
    gm = grand_mean[prior_valid]
    ok = np.abs(gm) > 1e-8
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = col_mean[ok] / gm[ok]
    ratio = ratio[np.isfinite(ratio)]
    if ratio.size == 0:
        print(f"Warning: could not compute a scale sanity ratio for {marker} "
              f"(no comparable voxels) -- skipping the check", file=sys.stderr)
        return "skipped_no_data", None
    med = float(np.median(ratio))
    msg = f"Scale check: {marker} median(column-mean / prior grand_mean) = {med:.4g}"
    if 0.1 <= med <= 10.0:
        print(msg + " (ok)")
        return "ok", med
    print(
        f"WARNING: {msg} -- OUTSIDE [0.1, 10]. {marker}'s matrix values look like they "
        f"are on a different scale than the UKB prior (expected roughly 1). This usually "
        f"means a x1000 scale mismatch (see nm_denoise_times1000 in "
        f"src/lib/lib_common.sh) or the wrong matrix/prior pairing -- harmonizing anyway, "
        f"but check this before trusting the output.",
        file=sys.stderr,
    )
    return "warn", med


# ---------------------------------------------------------------------------
# QC report
# ---------------------------------------------------------------------------


def block_summary(Y, boundaries):
    """Global mean and SD of the non-NaN values, and each column's mean, in
    one pass over `boundaries` blocks: no full-size temporary."""
    col_mean = np.full(Y.shape[1], np.nan)
    total = total_sq = 0.0
    count = 0
    for (start, end) in boundaries:
        Yb = Y[:, start:end].astype(np.float64)
        ok = ~np.isnan(Yb)
        v = np.where(ok, Yb, 0.0)
        n = ok.sum(axis=0)
        col_sum = v.sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            col_mean[start:end] = np.where(n > 0, col_sum / np.maximum(n, 1), np.nan)
        total += float(col_sum.sum())
        total_sq += float((v * v).sum())
        count += int(n.sum())
    if count == 0:
        return float("nan"), float("nan"), col_mean
    mean = total / count
    return mean, float(np.sqrt(max(total_sq / count - mean ** 2, 0.0))), col_mean


def hc_counts_per_batch(Y, hc_mask, B, boundaries):
    """(n_batch, n_vox): adaptation rows with a value, per batch and voxel.
    The counts pass1_moments gates on, kept for the skipped-voxel image."""
    Bh = B[hc_mask].T.astype(np.float32)
    rows = np.where(hc_mask)[0]
    counts = np.zeros((B.shape[1], Y.shape[1]), dtype=np.int32)
    for (start, end) in boundaries:
        ok = ~np.isnan(Y[rows, start:end])
        counts[:, start:end] = np.rint(Bh @ ok.astype(np.float32)).astype(np.int32)
    return counts


MARKER_ORDER = ["FA", "MD", "ICVF", "ISOVF", "OD", "jacobians_abs", "jacobians_rel"]
PARTS_DIR = ".markers"


def _marker_key(marker):
    return (MARKER_ORDER.index(marker) if marker in MARKER_ORDER else len(MARKER_ORDER), marker)


def skipped_voxel_classes(counts, prior_valid, valid_voxels, min_per_batch_hc):
    """Why each voxel was or was not corrected.

    all:   0 corrected, 1 no UKB prior, 2 too few adaptation rows overall
           (< 2 x min, or < 2 batches with data), 3 skipped because some
           batch has 1 to min-1 adaptation rows with data
    batch: (n_batch, n_vox) 0 nothing to note, 1 this batch has 1 to min-1
           adaptation rows here (the voxel is skipped for every batch),
           2 the voxel is corrected but this batch has no adaptation row
           with data, so its scans keep their values there
    """
    present = counts > 0
    overall_ok = (counts.sum(axis=0) >= 2 * min_per_batch_hc) & (present.sum(axis=0) >= 2)
    all_cls = np.where(valid_voxels, 0, np.where(~prior_valid, 1, np.where(~overall_ok, 2, 3)))
    sparse = present & (counts < min_per_batch_hc) & (prior_valid & overall_ok)[None, :]
    absent = ~present & valid_voxels[None, :]
    batch_cls = np.where(sparse, 1, np.where(absent, 2, 0))
    return all_cls.astype(np.int8), batch_cls.astype(np.int8)


def compute_between_batch_hc_var(Y_pre_sample, Y_post_sample, hc_mask, batch_full, unique_batches):
    """Per-voxel between-batch variance of HC batch-means, pre and post
    correction, over the sampled voxel columns. A voxel is skipped
    (contributes to neither list) when any batch level has fewer than 2 HC
    subjects with a non-NaN value there.

    Shared by compute_qc (the mean, for the stats table) and the
    batch_var_reduction image (the per-voxel values), so the two always
    describe the same numbers.
    """
    bb_var_pre, bb_var_post = [], []
    for k in range(Y_pre_sample.shape[1]):
        pre_col = Y_pre_sample[:, k]
        post_col = Y_post_sample[:, k]
        bmeans_pre, bmeans_post = [], []
        ok = True
        for b in unique_batches:
            m = hc_mask & (batch_full == b) & ~np.isnan(pre_col)
            if m.sum() < 2:
                ok = False
                break
            bmeans_pre.append(float(np.nanmean(pre_col[m])))
            bmeans_post.append(float(np.nanmean(post_col[m])))
        if ok:
            bb_var_pre.append(float(np.var(bmeans_pre)))
            bb_var_post.append(float(np.var(bmeans_post)))
    return bb_var_pre, bb_var_post


def compute_qc(marker, Y_pre_sample, Y_post_sample, sample_vox, hc_mask, batch_full, age,
               unique_batches, eb_params, n_hc, n_subj, n_vox, n_harmonized, n_skip_prior,
               n_skip_sparse, global_mean_pre, global_sd_pre, global_mean_post,
               global_sd_post, correction_stats, scale_check_status, scale_check_ratio):
    """Turns the reference's verbose block (combat.py:567-631) into rows for
    a QC TSV, computed on a sampled subset of harmonized voxels (seed 42, up
    to 500 -- same sampling as the reference)."""
    rows = [
        ("marker", "", marker),
        ("n_subjects", "", n_subj),
        ("n_hc", "", n_hc),
        ("n_voxels_total", "", n_vox),
        ("n_voxels_harmonized", "", n_harmonized),
        ("n_voxels_skipped_no_prior", "", n_skip_prior),
        ("n_voxels_skipped_sparse_batch", "", n_skip_sparse),
        ("batch_levels", "", ";".join(unique_batches)),
        ("scale_check", "", scale_check_status),
        ("scale_ratio_median", "", scale_check_ratio if scale_check_ratio is not None else ""),
    ]

    for bi, name in enumerate(unique_batches):
        if bi in eb_params:
            gamma_bar, tau2, lam, theta = eb_params[bi]
            rows += [
                ("eb_gamma_bar", name, gamma_bar),
                ("eb_tau2", name, tau2),
                ("eb_lambda", name, lam),
                ("eb_theta", name, theta),
            ]

    bb_var_pre, bb_var_post = compute_between_batch_hc_var(
        Y_pre_sample, Y_post_sample, hc_mask, batch_full, unique_batches
    )

    age_r_pre, age_r_post = [], []
    for k in range(len(sample_vox)):
        pre_col = Y_pre_sample[:, k]
        post_col = Y_post_sample[:, k]

        valid_all = ~np.isnan(pre_col)
        if valid_all.sum() > 10:
            r_pre = np.corrcoef(age[valid_all], pre_col[valid_all])[0, 1]
            r_post = np.corrcoef(age[valid_all], post_col[valid_all])[0, 1]
            if np.isfinite(r_pre) and np.isfinite(r_post):
                age_r_pre.append(float(r_pre))
                age_r_post.append(float(r_post))

    rows.append(("qc_sample_n_voxels", "", len(sample_vox)))
    if bb_var_pre:
        reduction = 1.0 - float(np.mean(bb_var_post)) / float(np.mean(bb_var_pre))
        rows += [
            ("between_batch_hc_var_pre", "", float(np.mean(bb_var_pre))),
            ("between_batch_hc_var_post", "", float(np.mean(bb_var_post))),
            ("between_batch_hc_var_reduction_pct", "", reduction * 100.0),
        ]
    if age_r_pre:
        rows += [
            ("age_micro_r_pre_mean", "", float(np.mean(age_r_pre))),
            ("age_micro_r_pre_sd", "", float(np.std(age_r_pre))),
            ("age_micro_r_post_mean", "", float(np.mean(age_r_post))),
            ("age_micro_r_post_sd", "", float(np.std(age_r_post))),
        ]

    rows += [
        ("non_hc_subjects_corrected", "",
         f"{int(correction_stats['non_hc_modified'].sum())}/{correction_stats['n_non_hc_total']}"),
        ("mean_abs_delta_non_hc", "", correction_stats["mean_abs_delta_non_hc"]),
        ("global_mean_pre", "", global_mean_pre),
        ("global_sd_pre", "", global_sd_pre),
        ("global_mean_post", "", global_mean_post),
        ("global_sd_post", "", global_sd_post),
    ]
    return pd.DataFrame(rows, columns=["stat", "batch", "value"])


# ---------------------------------------------------------------------------
# Combined QC: one table and one image per check, one row per marker
# ---------------------------------------------------------------------------
#
# Each marker's run saves its QC data in <output-dir>/qc/.markers/ (the stats
# rows, plus the subject means, per-voxel variances and skipped-voxel
# classes the images need). `--combine` then reads every marker there and
# writes the tables and images. A marker that was skipped because its
# output exists still has its data there, so the images always show every
# marker. The images are best-effort: a failure is a WARNING, never a
# reason to lose the harmonized matrices.


def _subject_means(Y_pre_sample, Y_post_sample):
    """Per-subject mean over the sampled voxel columns, pre and post."""
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        return np.nanmean(Y_pre_sample, axis=1), np.nanmean(Y_post_sample, axis=1)


def save_marker_qc(qc_dir, marker, stats_df, Y_pre_sample, Y_post_sample, hc_mask, batch_full,
                   age, unique_batches, all_cls, batch_cls, min_per_batch_hc):
    """Write <qc_dir>/.markers/stats_<marker>.tsv and <marker>.npz."""
    parts = os.path.join(qc_dir, PARTS_DIR)
    os.makedirs(parts, exist_ok=True)
    mean_pre, mean_post = _subject_means(Y_pre_sample, Y_post_sample)
    bb_pre, bb_post = compute_between_batch_hc_var(Y_pre_sample, Y_post_sample, hc_mask,
                                                   batch_full, unique_batches)
    npz = os.path.join(parts, f"{marker}.npz")
    np.savez_compressed(
        npz, subj_mean_pre=mean_pre, subj_mean_post=mean_post, hc_mask=hc_mask,
        batch=np.asarray(batch_full, dtype=str), age=age,
        unique_batches=np.asarray(unique_batches, dtype=str),
        bb_var_pre=np.asarray(bb_pre, dtype=np.float64),
        bb_var_post=np.asarray(bb_post, dtype=np.float64),
        all_cls=all_cls, batch_cls=batch_cls, min_per_batch_hc=min_per_batch_hc)
    tsv = os.path.join(parts, f"stats_{marker}.tsv")
    stats_df.to_csv(tsv, sep="\t", index=False)
    return tsv, npz


def load_marker_qc(qc_dir):
    """{marker: data} for every marker with both files in .markers/, in
    MARKER_ORDER."""
    parts = os.path.join(qc_dir, PARTS_DIR)
    out = {}
    names = [os.path.basename(p)[:-4] for p in glob.glob(os.path.join(parts, "*.npz"))]
    for m in sorted(names, key=_marker_key):
        tsv = os.path.join(parts, f"stats_{m}.tsv")
        if not os.path.isfile(tsv):
            continue
        with np.load(os.path.join(parts, f"{m}.npz"), allow_pickle=False) as z:
            d = {k: z[k] for k in z.files}
        d["hc_mask"] = d["hc_mask"].astype(bool)
        d["unique_batches"] = [str(b) for b in d["unique_batches"]]
        d["stats"] = pd.read_csv(tsv, sep="\t", dtype=str, keep_default_na=False)
        out[m] = d
    return out


STATS_FRONT = [
    "marker", "mode", "models", "n_rows_input", "n_subjects", "n_left_out_incomplete",
    "n_left_out_small_batch", "n_left_out_batch_not_in_model", "batches_left_out", "n_hc", "batch_levels", "n_voxels_total", "n_voxels_harmonized",
    "n_voxels_skipped_no_prior", "n_voxels_skipped_sparse_batch", "scale_check",
    "scale_ratio_median",
]


def write_stats_tables(qc_dir, parts):
    """stats.tsv (one row per marker) and stats_by_batch.tsv (one row per
    marker and batch). stats.tsv also reduces the match to UKB to its worst
    batch: the largest |mean| and the SD farthest from 1."""
    rows, batch_rows = [], []
    for m, d in parts.items():
        st = d["stats"]
        one = st[st["batch"] == ""].drop_duplicates("stat").set_index("stat")["value"]
        row = {"marker": m}
        row.update({k: v for k, v in one.items() if k != "marker"})
        for key in ("pre", "post"):
            mean = pd.to_numeric(st.loc[st["stat"] == f"ukb_resid_mean_{key}", "value"], errors="coerce")
            sd = pd.to_numeric(st.loc[st["stat"] == f"ukb_resid_sd_{key}", "value"], errors="coerce")
            row[f"ukb_resid_worst_abs_mean_{key}"] = mean.abs().max() if mean.notna().any() else ""
            row[f"ukb_resid_worst_sd_{key}"] = (sd.loc[(sd - 1).abs().idxmax()]
                                                if sd.notna().any() else "")
        rows.append(row)
        per = st[st["batch"] != ""]
        for b in dict.fromkeys(per["batch"]):
            r = {"marker": m, "batch": b}
            r.update(per[per["batch"] == b].drop_duplicates("stat").set_index("stat")["value"].to_dict())
            batch_rows.append(r)
    stats = pd.DataFrame(rows)
    front = [c for c in STATS_FRONT if c in stats.columns]
    stats = stats[front + [c for c in stats.columns if c not in front]]
    paths = [os.path.join(qc_dir, "stats.tsv"), os.path.join(qc_dir, "stats_by_batch.tsv")]
    stats.to_csv(paths[0], sep="\t", index=False)
    pd.DataFrame(batch_rows).to_csv(paths[1], sep="\t", index=False)
    return paths


def _all_batches(parts):
    return list(dict.fromkeys(b for d in parts.values() for b in d["unique_batches"]))


def _row_label(ax, text):
    ax.text(-0.35, 0.5, text, transform=ax.transAxes, ha="right", va="center",
            fontsize=11, fontweight="bold")


def _plot_prepost_by_batch(path, parts):
    """One row per marker; columns HC pre, HC post, non-HC pre, non-HC post.
    Boxplots of per-subject means, one box per batch."""
    panels = [("HC", True, "pre"), ("HC", True, "post"),
              ("non-HC", False, "pre"), ("non-HC", False, "post")]
    fig, axes = plt.subplots(len(parts), 4, figsize=(16, 3.0 * len(parts)), squeeze=False)
    for r, (m, d) in enumerate(parts.items()):
        ub, batch, hc = d["unique_batches"], d["batch"], d["hc_mask"]
        for c, (group, is_hc, phase) in enumerate(panels):
            ax = axes[r, c]
            vals = d[f"subj_mean_{phase}"]
            gm = hc if is_hc else ~hc
            ax.boxplot([vals[gm & (batch == b) & ~np.isnan(vals)] for b in ub],
                       tick_labels=ub, showfliers=False)
            ax.tick_params(axis="x", rotation=30, labelsize=7)
            if r == 0:
                ax.set_title(f"{group}, {phase} ComBat")
        lo = min(ax.get_ylim()[0] for ax in axes[r])
        hi = max(ax.get_ylim()[1] for ax in axes[r])
        for ax in axes[r]:
            ax.set_ylim(lo, hi)
        axes[r, 0].set_ylabel("subject mean")
        _row_label(axes[r, 0], m)
    fig.suptitle("Subject mean by batch, before and after ComBat (500 sampled voxels)")
    fig.tight_layout(rect=(0.04, 0, 1, 0.98))
    fig.savefig(path, dpi=100)
    plt.close(fig)


def _plot_age_prepost(path, parts):
    """One row per marker; columns pre, post. Subject mean against age,
    coloured by batch: the batch offset goes, the age gradient stays."""
    colours = {b: plt.cm.tab10(i % 10) for i, b in enumerate(_all_batches(parts))}
    fig, axes = plt.subplots(len(parts), 2, figsize=(11, 3.0 * len(parts)), squeeze=False)
    for r, (m, d) in enumerate(parts.items()):
        for c, phase in enumerate(("pre", "post")):
            ax = axes[r, c]
            vals = d[f"subj_mean_{phase}"]
            for b in d["unique_batches"]:
                k = (d["batch"] == b) & ~np.isnan(vals)
                ax.scatter(d["age"][k], vals[k], s=6, alpha=0.6, color=colours[b])
            if r == 0:
                ax.set_title(f"{phase} ComBat")
            if r == len(parts) - 1:
                ax.set_xlabel("age")
        lo = min(ax.get_ylim()[0] for ax in axes[r])
        hi = max(ax.get_ylim()[1] for ax in axes[r])
        for ax in axes[r]:
            ax.set_ylim(lo, hi)
        axes[r, 0].set_ylabel("subject mean")
        _row_label(axes[r, 0], m)
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=c, label=b)
               for b, c in colours.items()]
    fig.legend(handles=handles, title="batch", loc="upper right", fontsize=8)
    fig.suptitle("Subject mean against age, before and after ComBat (500 sampled voxels)")
    fig.tight_layout(rect=(0.06, 0, 0.86, 0.98))
    fig.savefig(path, dpi=100)
    plt.close(fig)


def _plot_batch_var_reduction(path, parts):
    """One row per marker: per-voxel between-batch control variance before
    against after, and the distribution of the per-voxel reduction."""
    fig, axes = plt.subplots(len(parts), 2, figsize=(11, 3.0 * len(parts)), squeeze=False)
    for r, (m, d) in enumerate(parts.items()):
        pre, post = d["bb_var_pre"], d["bb_var_post"]
        ax = axes[r, 0]
        pos = (pre > 0) & (post > 0)
        ax.scatter(pre[pos], post[pos], s=6, alpha=0.4)
        if pos.any():
            lo = min(pre[pos].min(), post[pos].min())
            hi = max(pre[pos].max(), post[pos].max())
            ax.plot([lo, hi], [lo, hi], color="black", linewidth=1, linestyle="--")
            ax.set_xscale("log")
            ax.set_yscale("log")
        ax.set_xlabel("before")
        ax.set_ylabel("after")
        ax = axes[r, 1]
        with np.errstate(invalid="ignore", divide="ignore"):
            pct = 100.0 * (1.0 - post / pre)
        pct = pct[np.isfinite(pct)]
        ax.hist(np.clip(pct, -100, 100), bins=40, range=(-100, 100))
        ax.axvline(0, color="black", linewidth=1, linestyle="--")
        ax.set_xlabel("reduction, % (below -100 shown at -100)")
        if r == 0:
            axes[r, 0].set_title("between-batch control variance per voxel (log)")
            axes[r, 1].set_title("per-voxel reduction")
        _row_label(axes[r, 0], f"{m}\n({len(pre)} voxels)")
    fig.suptitle("Between-batch control variance, before and after ComBat")
    fig.tight_layout(rect=(0.06, 0, 1, 0.98))
    fig.savefig(path, dpi=100)
    plt.close(fig)


SKIP_ALL = [("#2ca02c", "corrected"), ("#7f7f7f", "no UKB prior"),
            ("#ff7f0e", "too few controls overall"), ("#d62728", "skipped: a sparse batch")]
SKIP_BATCH = [(None, None), ("#d62728", "this batch has too few controls: voxel skipped"),
              ("#1f77b4", "this batch has no controls: left uncorrected")]


def _plot_skipped_voxels(path, parts, flat, shape, t1):
    """One row per marker; columns all batches, then each batch. Each panel
    shows 4 axial slices."""
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    k_used = np.unravel_index(flat, shape, order="F")[2]
    ks = np.percentile(k_used, [15, 40, 65, 90]).round().astype(int)

    def mosaic(vol):
        s = [np.rot90(vol[:, :, k]) for k in ks]
        return np.vstack([np.hstack(s[:2]), np.hstack(s[2:])])

    bg = mosaic(t1)
    lo, hi = np.percentile(t1[t1 > 0], [1, 99]) if (t1 > 0).any() else (0, 1)
    batches = _all_batches(parts)
    cmap_all = ListedColormap([c for c, _ in SKIP_ALL])
    cmap_b = ListedColormap(["#ffffff"] + [c for c, _ in SKIP_BATCH[1:]])
    fig, axes = plt.subplots(len(parts), 1 + len(batches),
                             figsize=(2.4 * (1 + len(batches)) + 0.8, 2.6 * len(parts) + 1.0),
                             squeeze=False)
    for r, (m, d) in enumerate(parts.items()):
        panels = [("all batches", d["all_cls"], cmap_all, len(SKIP_ALL), False)]
        for b in batches:
            if b in d["unique_batches"]:
                cls = d["batch_cls"][d["unique_batches"].index(b)]
                panels.append((b, cls, cmap_b, len(SKIP_BATCH), True))
            else:
                panels.append((b, None, None, 0, True))
        for c, (name, cls, cmap, n, hide0) in enumerate(panels):
            ax = axes[r, c]
            ax.set_axis_off()
            head = f"{name}\n" if r == 0 else ""
            if cls is None:
                ax.set_title(head, fontsize=8)
                ax.text(0.5, 0.5, "left out", transform=ax.transAxes, ha="center", va="center")
                continue
            ax.imshow(bg, cmap="gray", vmin=lo, vmax=hi)
            ov = mosaic(to_volume(cls.astype(np.float32), flat, shape))
            ax.imshow(np.ma.masked_where(np.isnan(ov) | (hide0 & (ov == 0)), ov), cmap=cmap,
                      vmin=-0.5, vmax=n - 0.5, alpha=0.75, interpolation="nearest")
            if hide0:
                note = f"skipped {int((cls == 1).sum())}, uncorrected {int((cls == 2).sum())}"
            else:
                note = f"corrected {int((cls == 0).sum())} of {cls.size}"
            ax.set_title(head + note, fontsize=8)
        _row_label(axes[r, 0], m)
    handles = [Patch(facecolor=c, alpha=0.75, label=f"all batches: {t}") for c, t in SKIP_ALL]
    handles += [Patch(facecolor=c, alpha=0.75, label=t) for c, t in SKIP_BATCH if c]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.suptitle("Voxels ComBat did not correct, and why (4 axial slices per panel)")
    fig.tight_layout(rect=(0.06, 0.07, 1, 0.97))
    fig.savefig(path, dpi=90)
    plt.close(fig)


LEGACY_QC = ["summary.tsv", "stats_*.tsv", "prepost_by_batch_*.png", "age_prepost_*.png",
             "batch_var_reduction_*.png", "skipped_voxels_*.png", "gamma_*.nii.gz",
             "delta_*.nii.gz"]


def write_combined_qc(qc_dir, voxel_index=None, template=None, grid=None):
    """Write the combined tables and images from qc_dir/.markers/. grid is
    (flat, shape, t1); by default it is read from voxel_index and template.
    Returns the paths written."""
    parts = load_marker_qc(qc_dir)
    if not parts:
        raise SystemExit(f"Error: no marker QC data in {os.path.join(qc_dir, PARTS_DIR)}")
    # Per-marker files from earlier versions of this step
    for pattern in LEGACY_QC:
        for p in glob.glob(os.path.join(qc_dir, pattern)):
            if os.path.basename(p) != "stats_by_batch.tsv":
                os.remove(p)
    written = write_stats_tables(qc_dir, parts)
    images = [("prepost_by_batch", lambda p: _plot_prepost_by_batch(p, parts)),
              ("age_prepost", lambda p: _plot_age_prepost(p, parts)),
              ("batch_var_reduction", lambda p: _plot_batch_var_reduction(p, parts))]
    try:
        if grid is None:
            grid = voxel_grid(voxel_index, template)
        images.append(("skipped_voxels", lambda p: _plot_skipped_voxels(p, parts, *grid)))
    except Exception as e:  # noqa: BLE001 -- QC images must never fail the run
        print(f"WARNING: could not read the voxel grid for skipped_voxels.png: {e}", file=sys.stderr)
    for name, fn in images:
        path = os.path.join(qc_dir, f"{name}.png")
        try:
            fn(path)
            written.append(path)
        except Exception as e:  # noqa: BLE001
            print(f"WARNING: could not write {path}: {e}", file=sys.stderr)
    return written


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_argparser():
    p = argparse.ArgumentParser(
        description="Apply a UKB ComBat-EB prior to one VoxNorm microstructure matrix."
    )
    p.add_argument("--mode", choices=["fit", "apply"], default="fit",
                   help="fit: estimate the batch effects on the adaptation rows, save "
                        "the model to --models-out and correct every scan; apply: "
                        "correct every scan with the model in --models")
    p.add_argument("--marker")
    p.add_argument("--matrices-dir",
                   help="step 2's matrices/ folder; its parent holds qc/ and "
                        "manifest_completeness.tsv")
    p.add_argument("--output-dir",
                   help="the ComBat output folder: gets matrices/<marker>_combat.parquet, "
                        "matrices/ids_<marker>_combat.txt and, under --mode fit, qc/")
    p.add_argument("--priors-dir", help="--mode fit: the UKB ComBat priors")
    p.add_argument("--models-out", help="--mode fit: write <marker>.npz here")
    p.add_argument("--models", help="--mode apply: read <marker>.npz from here")
    p.add_argument("--demographics")
    p.add_argument("--demographics-out", default=None,
                   help="if given, also write the batch-collapsed demographics table here")
    p.add_argument("--min-per-batch-hc", type=int, default=5)
    p.add_argument("--eb-iter", type=int, default=100)
    p.add_argument("--eb-tol", type=float, default=1e-4)
    p.add_argument("--hc-one-per-subject", choices=["oldest", "youngest"], default=None)
    p.add_argument("--combine", metavar="QC_DIR", default=None,
                   help="do not harmonize: write the QC tables and images of every marker "
                        "in QC_DIR/.markers/ to QC_DIR")
    p.add_argument("--voxel-index", default=os.environ.get("NM_MASK_2MM_VOXEL_INDEX"),
                   help="with --combine: matrix column -> voxel table "
                        "(default: $NM_MASK_2MM_VOXEL_INDEX)")
    p.add_argument("--template", default=os.environ.get("NM_UKB_T1_2MM"),
                   help="with --combine: background of skipped_voxels.png "
                        "(default: $NM_UKB_T1_2MM)")
    return p


def main(argv=None):
    # Expected and harmless in small cohorts: a voxel that is out-of-brain
    # (NaN) for every sampled HC subject triggers numpy's "empty slice" /
    # "degrees of freedom <= 0" warnings; the resulting nan is correct.
    warnings.filterwarnings("ignore", message=".*empty slice.*")
    warnings.filterwarnings("ignore", message=".*Degrees of freedom.*")

    args = build_argparser().parse_args(argv)
    if args.combine:
        for path in write_combined_qc(args.combine, args.voxel_index, args.template):
            print(f"Wrote {path}")
        return
    needed = ["marker", "matrices_dir", "output_dir", "demographics"]
    needed += ["priors_dir", "models_out"] if args.mode == "fit" else ["models"]
    missing = [f"--{a.replace('_', '-')}" for a in needed if not getattr(args, a)]
    if missing:
        raise SystemExit(f"Error: missing required arguments for --mode {args.mode}: "
                         f"{' '.join(missing)}")

    marker = args.marker
    fit = args.mode == "fit"
    input_matrix = os.path.join(args.matrices_dir, f"{marker}.parquet")
    input_ids = os.path.join(args.matrices_dir, f"ids_{marker}.txt")
    output_matrix = os.path.join(args.output_dir, "matrices", f"{marker}_combat.parquet")
    output_ids = os.path.join(args.output_dir, "matrices", f"ids_{marker}_combat.txt")
    qc_dir = os.path.join(args.output_dir, "qc")
    os.makedirs(os.path.dirname(output_matrix), exist_ok=True)

    try:
        require_parquet(input_matrix, "matrices")
    except FileNotFoundError as e:
        raise SystemExit(f"Error: {e}")

    if fit:
        print(f"[{marker}] Loading prior from {args.priors_dir}")
        prior = load_prior(args.priors_dir, marker)
        model = None
    else:
        path = model_path(args.models, marker)
        print(f"[{marker}] Loading model {path}")
        model = load_model(path, marker)
        prior = model["prior"]
        print(f"[{marker}] Model fit {model['meta'].get('created', '?')} on batches "
              f"{model['batches']}")
    print(f"[{marker}] Prior: {prior['n_voxels']} voxels across {prior['n_chunks']} chunks, "
          f"covariates {prior['bio_names']}")

    ids_all = load_ids(input_ids)

    # Incomplete scans (step 1 unfinished, or no map for this marker) are
    # left out of everything: estimation, correction and the output.
    try:
        incomplete = incomplete_scans(args.matrices_dir, [marker])
    except (FileNotFoundError, ValueError) as e:
        raise SystemExit(f"Error: {e}\n  Build the matrices with bin/nm_2_matrices.sh.")
    keys = list(zip(ids_all["id"], ids_all["timepoint"]))
    left_out = [(k, incomplete[k]) for k in keys if k in incomplete]
    if left_out:
        print(f"[{marker}] Left out {len(left_out)} incomplete scan(s): "
              + "; ".join(f"{i} {t} ({why})" for (i, t), why in left_out[:10])
              + (" ..." if len(left_out) > 10 else ""))
    ids_df = ids_all[[k not in incomplete for k in keys]].reset_index(drop=True)

    print(f"[{marker}] Loading + validating demographics from {args.demographics}")
    if fit:
        demo = load_and_validate_demographics(
            args.demographics, ids_df, args.min_per_batch_hc, args.hc_one_per_subject
        )
    else:
        demo = load_demographics_for_apply(args.demographics, ids_df, model["batches"])
    # Rows that survive: complete scans in batch levels that can be corrected
    row_of = {k: i for i, k in enumerate(keys)}
    rows = np.array([row_of[k] for k in zip(demo["id"], demo["timepoint"])], dtype=np.int64)
    ids_df = demo[["id", "timepoint"]].copy()

    if args.demographics_out:
        write_demographics_out(demo, args.demographics_out)

    # float32 in memory, as on disk: every computation upcasts one block of
    # voxels at a time to float64 (pass1_moments, apply_correction).
    print(f"[{marker}] Loading matrix {input_matrix}")
    Y = read_voxel_parquet(input_matrix, dtype=np.float32, rows=rows)
    n_subj, n_vox = Y.shape
    print(f"[{marker}] Matrix shape: {n_subj} of {len(ids_all)} rows x {n_vox} voxels")

    if n_vox != prior["n_voxels"]:
        source = "the prior" if fit else "the model"
        raise SystemExit(
            f"Error: matrix has {n_vox} columns but {source} covers {prior['n_voxels']} "
            f"voxels -- wrong {'prior' if fit else 'model'}/matrix pairing"
            + (", or a chunk file is missing." if fit else ".")
        )

    # 0 means no data (outside the scan's mask); NaN through the run, 0 again on write
    Y[Y == 0] = np.nan

    global_mean_pre, global_sd_pre, col_mean = block_summary(Y, prior["boundaries"])
    scale_check_status, scale_check_ratio = check_scale(col_mean, prior["grand_mean"],
                                                        prior["valid"], marker)
    del col_mean

    if has_adaptation_columns(demo):
        hc_mask = adaptation_mask(demo).to_numpy()
    else:
        hc_mask = np.zeros(n_subj, dtype=bool)
    batch_full = demo["batch"].to_numpy()
    age = demo["age"].to_numpy(dtype=np.float64)
    covars = compute_covars(demo, prior["bio_names"])
    unique_batches, B = build_batch_dummy(batch_full)
    n_qc0 = int((demo["qc"] == 0).sum()) if "qc" in demo.columns else 0
    print(f"[{marker}] Batch levels: {[str(b) for b in unique_batches]}; adaptation rows "
          f"(hc_adaptation == 1, qc == 1): {int(hc_mask.sum())}/{n_subj}; "
          f"qc == 0 rows: {n_qc0}"
          + (" (harmonized, not used for estimation)" if fit else ""))

    if fit:
        gamma_star, delta_star, valid_voxels, eb_params, all_cls, batch_cls = estimate(
            marker, Y, covars, hc_mask, unique_batches, B, prior, args)
        out = model_path(args.models_out, marker)
        save_model(out, marker, prior, unique_batches, gamma_star, delta_star, valid_voxels,
                   eb_params, B[hc_mask].sum(axis=0), all_cls, batch_cls,
                   dict(min_per_batch_hc=args.min_per_batch_hc, eb_iter=args.eb_iter,
                        eb_tol=args.eb_tol, hc_one_per_subject=args.hc_one_per_subject,
                        priors_dir=os.path.abspath(args.priors_dir),
                        demographics=os.path.abspath(args.demographics),
                        n_scans=int(n_subj), n_adaptation=int(hc_mask.sum())))
        print(f"[{marker}] Saved model {out}")
        models_used = os.path.abspath(args.models_out)
        min_per_batch_hc = args.min_per_batch_hc
    else:
        valid_voxels = model["valid_voxels"]
        all_cls = model["all_cls"]
        gamma_star, delta_star, eb_params, batch_cls = subset_model_batches(
            model, [str(b) for b in unique_batches])
        models_used = os.path.abspath(args.models)
        min_per_batch_hc = int(model["meta"]["min_per_batch_hc"])
    n_harmonized = int(valid_voxels.sum())
    n_skip_prior = int((~prior["valid"]).sum())
    n_skip_sparse = int((prior["valid"] & ~valid_voxels).sum())

    # QC sample before the correction changes Y in place: a few hundred
    # columns, not a copy of the matrix.
    rng = np.random.default_rng(42)
    harmonized_idx = np.where(valid_voxels)[0]
    qc_n = min(500, harmonized_idx.size)
    sample_vox = rng.choice(harmonized_idx, size=qc_n, replace=False) if qc_n > 0 else np.array([], dtype=int)
    Y_pre_sample = Y[:, sample_vox].astype(np.float64)

    print(f"[{marker}] Applying correction")
    correction_stats = apply_correction(
        Y, covars, prior["beta_bio"], prior["grand_mean"], prior["sigma"], hc_mask, B,
        gamma_star, delta_star, valid_voxels, prior["boundaries"],
    )
    global_mean_post, global_sd_post, _ = block_summary(Y, prior["boundaries"])
    Y_post_sample = Y[:, sample_vox].astype(np.float64)

    Y[np.isnan(Y)] = 0.0
    print(f"[{marker}] Writing {output_matrix}")
    write_voxel_matrix(output_matrix, Y, np.float32)
    del Y
    ids_df.to_csv(output_ids, sep="\t", header=False, index=False)

    if not fit:
        # apply estimates nothing: no QC report. This marker's QC data from an
        # earlier fit in this folder describes a matrix just replaced.
        for f in (os.path.join(qc_dir, PARTS_DIR, f"stats_{marker}.tsv"),
                  os.path.join(qc_dir, PARTS_DIR, f"{marker}.npz")):
            if os.path.exists(f):
                os.remove(f)
                print(f"[{marker}] Removed {f} from an earlier fit")
        n_uncorrected = (batch_cls == 2).sum(axis=1)
        counts = pd.Series(batch_full).value_counts()
        lines = [
            f"scans harmonized           {n_subj}",
            "batches                    "
            + ", ".join(f"{b} ({int(counts.get(b, 0))})" for b in unique_batches),
            f"scans left out             {len(left_out)} incomplete, "
            f"{len(ids_all) - len(left_out) - n_subj} from batches the models do not know"
            + (f" ({', '.join(demo.attrs.get('excluded_batches', {}))})"
               if demo.attrs.get("excluded_batches") else ""),
            f"voxels harmonized          {n_harmonized} of {n_vox}",
            f"voxels not harmonized      {n_skip_prior} (no UKB prior), {n_skip_sparse} "
            "(too few adaptation scans in the fit)",
            "voxels a batch keeps raw   "
            + ", ".join(f"{b} {int(n)}" for b, n in zip(unique_batches, n_uncorrected))
            + " (no adaptation values for the batch there)",
        ]
        print(f"[{marker}] Summary\n" + "\n".join(f"  {ln}" for ln in lines))
        print(f"[{marker}] Done: {output_matrix}, {output_ids}")
        return

    qc_df = compute_qc(
        marker, Y_pre_sample, Y_post_sample, sample_vox, hc_mask, batch_full, age,
        unique_batches, eb_params, int(hc_mask.sum()), n_subj, n_vox, n_harmonized,
        n_skip_prior, n_skip_sparse, global_mean_pre, global_sd_pre, global_mean_post,
        global_sd_post, correction_stats, scale_check_status, scale_check_ratio,
    )
    n_left_batch = len(ids_all) - len(left_out) - n_subj
    extra = [
        {"stat": "mode", "batch": "", "value": args.mode},
        {"stat": "models", "batch": "", "value": models_used},
        {"stat": "n_rows_input", "batch": "", "value": len(ids_all)},
        {"stat": "n_left_out_incomplete", "batch": "", "value": len(left_out)},
        {"stat": "n_left_out_small_batch" if fit else "n_left_out_batch_not_in_model",
         "batch": "", "value": n_left_batch},
        {"stat": "batches_left_out", "batch": "",
         "value": ";".join(demo.attrs.get("excluded_batches", {}))},
    ]
    n_uncorrected = (batch_cls == 2).sum(axis=1)
    for bi, name in enumerate(unique_batches):
        for key in ("pre", "post"):
            mean, sd = correction_stats["ukb_match"][key]
            extra.append({"stat": f"ukb_resid_mean_{key}", "batch": str(name), "value": float(mean[bi])})
            extra.append({"stat": f"ukb_resid_sd_{key}", "batch": str(name), "value": float(sd[bi])})
        extra.append({"stat": "n_voxels_batch_uncorrected", "batch": str(name),
                      "value": int(n_uncorrected[bi])})
    qc_df = pd.concat([qc_df, pd.DataFrame(extra)], ignore_index=True)
    print(qc_df.to_string(index=False))
    qc_tsv, _ = save_marker_qc(qc_dir, marker, qc_df, Y_pre_sample, Y_post_sample, hc_mask,
                               batch_full, age, unique_batches, all_cls, batch_cls,
                               min_per_batch_hc)
    print(f"[{marker}] QC data for the combined report: {os.path.dirname(qc_tsv)}")
    print(f"[{marker}] Done: {output_matrix}, {output_ids}")


def estimate(marker, Y, covars, hc_mask, unique_batches, B, prior, args):
    """--mode fit: gamma*, delta* per batch and voxel from the adaptation
    rows (Pass 1, the cross-voxel EB hyperparameters, Pass 2), plus the
    skipped-voxel classes for the QC. Y is not changed."""
    print(f"[{marker}] Pass 1: per-batch method-of-moments on HC residuals")
    gamma_hat, delta2_hat, n_hat, valid_voxels, n_skip_prior, n_skip_sparse = pass1_moments(
        Y, covars, prior["beta_bio"], prior["grand_mean"], prior["sigma"], hc_mask,
        unique_batches, B, prior["valid"], args.min_per_batch_hc, prior["boundaries"],
    )
    print(f"[{marker}] Voxels: {Y.shape[1]} total, {int(valid_voxels.sum())} harmonized, "
          f"{n_skip_prior} skipped (no UKB prior), {n_skip_sparse} skipped (sparse batch)")
    counts = hc_counts_per_batch(Y, hc_mask, B, prior["boundaries"])
    all_cls, batch_cls = skipped_voxel_classes(counts, prior["valid"], valid_voxels,
                                               args.min_per_batch_hc)
    del counts

    print(f"[{marker}] Cross-voxel EB hyperparameters (whole-brain pooled)")
    eb_params = cross_voxel_eb_params(gamma_hat, delta2_hat)
    for bi, name in enumerate(unique_batches):
        if bi in eb_params:
            gb, t2, lam, th = eb_params[bi]
            print(f"    {name}: gamma_bar={gb:.4f} tau2={t2:.3e} lambda={lam:.2f} theta={th:.3e}")
        else:
            print(f"    {name}: no usable voxels -- falls back to gamma*=0, delta*=1 everywhere")

    print(f"[{marker}] Pass 2: EB shrinkage (n_iter={args.eb_iter}, tol={args.eb_tol})")
    gamma_star, delta_star = eb_shrinkage(
        gamma_hat, delta2_hat, n_hat, eb_params, args.eb_iter, args.eb_tol
    )
    return gamma_star, delta_star, valid_voxels, eb_params, all_cls, batch_cls


def write_demographics_out(demo, path):
    collapsed = collapse_batch(demo)
    # sex was parsed to 0.0/1.0 floats (Female = 0, Male = 1); write F/M
    collapsed["sex"] = collapsed["sex"].map({0.0: "F", 1.0: "M"})
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    collapsed.to_csv(path, sep="\t", index=False)
    print(f"Wrote batch-collapsed demographics: {path}")


if __name__ == "__main__":
    main()
