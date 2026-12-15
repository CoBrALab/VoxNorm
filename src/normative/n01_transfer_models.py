#!/usr/bin/env python
"""n01_transfer_models.py -- score a cohort against the UKB normative models,
either by extending them with the cohort's own healthy controls first or by
applying an already-fitted model as-is.

One marker, every voxel. Called by src/normative/n01_transfer_models.sh,
which is called by bin/nm_4_normative.sh. Not meant to be run
directly by a user.

The models use the SynthSeg design of the UKB training (nonlinear,
clipped tissue probabilities): covariates Age plus
log(probCSF) and log(probWM) -- each only where the UKB model was fitted with
it (under --mode fit, where n01_design.tissue_covariates keeps it) -- and
batch effects Sex, Scanner, Sequence. Fitted and read with the lab's
PCNtoolkit fork (gdevenyi/PCNToolkit@4219457, env/requirements_pipeline.txt).

Three modes (--mode), differing only in where the fitted model comes from:

  fit             fit a new model on this cohort's controls alone, with the
                  design of the UKB training (n01_design), SAVE it, predict
                  everyone. No priors are read.
  extend          (default) synthesize N points from the pretrained UKB model,
                  merge them with this cohort's HC rows, refit the same BLR
                  template on the union, SAVE the result, predict everyone.
                  The synthesized points carry the UKB prior forward; N
                  (--n-synthesized) is what trades prior against cohort.
  apply           load the models of a store (--models-dir: the UKB priors,
                  or what an extend or fit run saved) and predict. No
                  fitting, so no --cv and no --n-synthesized. Where the
                  store knows none of the cohort's scanners (or sequences),
                  every row is relabelled onto the store's most common one
                  (see relabel_unknown_batch).

What happens at each voxel:

  1. Build the per-voxel table: micro value, log(probCSF) and log(probWM)
     (SynthSeg), plus Age/Sex/Scanner/Sequence from the demographics file.
  2. Get a fitted model: fit it (fit, extend) or load it (apply).
  3. predict: run every subject (HC and not) through it -> Z,
     csf_outside_range, wm_outside_range.
  4. evaluate (fit, extend): fit metrics over the cohort's controls. Those
     rows trained the model, so the columns are named _insample. Pass
     --cv [K] for the K-fold out-of-sample versions plus zscoreCV. apply
     fitted nothing: it writes no fit metrics and no QC report, and prints
     a short summary instead.

Two covariate rules -- modelling decisions, not accidents:

  * probCSF and probWM are log-transformed (log(p + 1e-6), as in training),
    then each trimmed to median +- 4*MAD -- bounds taken from the control
    sample and applied to everyone, so a control is fit and scored at the
    same value. (Training clipped the same way over the UKB sample.)
  * Every covariate is then clipped into the range the fitted model actually
    supports: the model's own covariate_ranges unioned with the range the
    control sample spans (under --mode fit, the control sample's range alone). Control-sample rows are exempt -- their values
    defined half that range and the model was fit on them unclamped. How far
    outside a row started is kept as csf_outside_range / wm_outside_range
    (signed, 0 when inside, NaN where the voxel's model has no such
    covariate) and in z_mat/scans_<marker>.tsv for Age, so a downstream
    analysis can tell an extrapolated voxel from an interpolated one.
    Without this, PCNtoolkit expands its B-spline basis with extrapolate=True
    and returns a confident, meaningless number past the last knot -- and
    with nonlinear_prob the tissue covariates have B-spline bases too.

Models: the priors are one nmzarr store (format 0.3, every marker; made from
the training run's archives with python -m nmzarr convert); --mode extend
and --mode fit write the fitted models as <models-out-dir>/Models_n<MARKER>.zarr,
which --mode apply reads. Under fit and extend, n01_store rebuilds each
voxel's PCNtoolkit model from its store row, and the extension and
prediction go through n01_blr, which repeats the fork's arithmetic without
its xarray layer (the same numbers, about five times faster), --cv folds
included. --mode apply builds no model objects: n01_apply_kernel scores
blocks of voxels straight from the store's arrays (the same outputs, far
faster). A store whose design the kernel does not implement, or --per-voxel,
takes the voxel-by-voxel path, and so do the single voxels the kernel
cannot score.

Running: every voxel runs in one pool of --n-jobs workers. The marker,
probCSF and probWM matrices are read at the same time (one process each,
n01_matrix_io) into column-major memory-mapped files in a scratch folder
(--tmp-dir), so the workers map the same pages instead of copies. Each task
writes its outputs to a file of its own; at the end the output matrices are
written at the same time, one process each. Nothing uses /dev/shm.

Memory: about 7 MB per scan in scratch files (the input matrices as float32,
~3.7 GB per 1000 scans at 304,327 voxels, plus the outputs before they are
written), about 5 GB in the main process for a whole-brain run, and about
0.25 GB per worker.
"""

import argparse
import contextlib
import functools
import json
import multiprocessing
import os
import pickle
import shutil
import sys
import tempfile
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
from nm_matrix import incomplete_scans, iter_row_blocks, require_parquet  # noqa: E402

import n01_matrix_io  # noqa: E402  (beside this file; numpy and pyarrow only)

import n01_apply_kernel  # noqa: E402  (beside this file; numpy only)


def require_pcntoolkit():
    """Import pcntoolkit, or stop with how to build the venv.

    Imported only where a model is fitted or rebuilt (it is slow to
    import), not at the top: the pure helpers stay importable without the
    venv (src/normative/n01_transfer_models_selftest.py relies on that), and
    --mode apply's kernel needs it only for the voxels it cannot score.
    """
    try:
        import pcntoolkit  # noqa: F401
    except Exception as e:  # noqa: BLE001
        raise SystemExit(
            f"Error: pcntoolkit is not importable ({e}).\n"
            "Build the venv:\n"
            "  uv venv env/.venv --python 3.12 --managed-python\n"
            "  uv pip install --python env/.venv/bin/python --no-deps -r env/requirements_pipeline.txt"
        )


# The batch-effect dimensions every pretrained UKB model was trained with
# (SynthSeg design: no tissue label).
BATCH_EFFECTS = ["Sex", "Scanner", "Sequence"]

# SynthSeg tissue covariates, as named in the models, and the output metric
# that records how far each started outside the model's support range.
TISSUE_COVARIATES = ("probCSF", "probWM")
OUTSIDE_RANGE_METRIC = {"probCSF": "csf_outside_range", "probWM": "wm_outside_range"}

# Set as Sequence for every subject when --combat is used. This is an existing
# level in the pretrained models (all UKB scans were Sequence="UKB"), so the
# extension adds no new Sequence level and estimates no separate offset for
# it -- the cohort's single residual offset is carried by Scanner instead.
COMBAT_SEQUENCE_LEVEL = "UKB"

# Set as Scanner for every subject when --combat is used, REGARDLESS of what
# 'batch' actually contains. ComBat has already removed the scanner/protocol
# offsets from the matrix itself; the whole point of collapsing to one level
# here is that the extension estimates exactly one new residual offset for
# the cohort, not one per original scanner/protocol. Hardcoding this (instead
# of trusting demo["batch"] to already be collapsed -- e.g. by
# c01_apply_combat.py's collapse_batch(), written to demographics_combat.tsv)
# means passing the original, uncollapsed --demographics table under --combat
# can't silently reintroduce per-scanner batch levels the data no longer has.
COMBAT_SCANNER_LEVEL = "Other"

# What the step does with the pretrained models. See --mode's help and
# docs/howto/normative-transfer.md.
#   fit             fit new models on this cohort's controls alone, with no
#                   prior; save them, predict everyone.
#   extend          fit this cohort's controls onto the UKB prior, save the
#                   result, predict everyone. The default.
#   apply           load the models of any store (the priors, or what a fit
#                   or extend run saved) and predict; no fitting.
MODES = ("fit", "extend", "apply")

# Which adaptation scan per ID the cross-sectional control sample keeps
# (--hc-one-per-subject). First entry is the default. Same flag and values as
# step 3's ComBat, except there is no "off": see load_and_validate_demographics.
HC_ONE_PER_SUBJECT = ("youngest", "oldest")
EXTEND_MODE = "extend"
FIT_MODE = "fit"
# The modes that fit a model on the cohort's controls and save it.
FITTING_MODES = (FIT_MODE, EXTEND_MODE)
APPLY_MODE = "apply"

# The batch effects --mode apply may relabel onto a store's most common level
# (relabel_unknown_batch). Sex is never relabelled.
RELABEL_EFFECTS = ("Scanner", "Sequence")

# Covariates whose support range is the union of the pretrained model's own
# range and the range the control sample spans -- i.e. every covariate. See
# support_ranges.
UNION_COVARIATES = ("Age",) + TISSUE_COVARIATES

# Written per voxel, in this order, and concatenated into the whole-brain
# matrices at the end. Under --cv, two more: zscoreCV (each control's
# out-of-fold z, NaN for everyone else) and zscoreOOF (zscore with the
# controls' in-sample z replaced by their out-of-fold z; what n02 turns into
# volumes when it exists). The predicted mean
# (yhat) and the predictive SD are not written: no step reads them, and each
# whole-brain matrix costs as much to write as the z-scores.
OUTPUT_METRICS = ["zscore", "csf_outside_range", "wm_outside_range"]
CV_METRIC = "zscoreCV"
OOF_METRIC = "zscoreOOF"
# Per-scan z mean / SD / count for the QC report, taken while these are written.
STATS_METRICS = ("zscore", OOF_METRIC)

# Model stores (nmzarr): the priors are one store for every marker; --mode
# extend and --mode fit write Models_n<MARKER>.zarr into --models-out-dir.
STORE_SUFFIX = ".zarr"


# ---------------------------------------------------------------------------
# IDs / demographics loading + validation
#
# The (id, timepoint) contract, the duplicate check, the exact key-set match
# and the reorder-to-matrix-order step are all lifted from
# src/combat/c01_apply_combat.py. Kept as a copy rather than a shared module
# because NM_COMBAT_VENV and NM_NM_VENV may point at different venvs, so
# neither script imports the other's code.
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

    try:
        return s.map(one).astype(int)
    except ValueError as e:
        raise SystemExit(
            f"Error: 'sex' must be 0/1, Male/Female or M/F; got {e.args[0]!r}"
        )


def load_and_validate_demographics(demo_path, ids_df, combat, marker=None,
                                   require_hc=True, hc_one_per_subject="youngest",
                                   list_ignored=True):
    """Load, validate, and reorder the demographics TSV to the matrix's own
    row order.

    Required columns are always id, timepoint, age, sex, hc_adaptation, qc.
    The returned frame's 'hc' column is the adaptation sample: hc_adaptation
    == 1 and qc == 1 (qc == 0 rows are scored but never fit). The batch
    columns depend on the mode, and that split is the whole point:

      --combat     'batch' is required (and must be non-empty), but its
                   values are otherwise ignored: Scanner is hardcoded to
                   COMBAT_SCANNER_LEVEL ("Other") and Sequence to
                   COMBAT_SEQUENCE_LEVEL ("UKB") for every row, regardless of
                   how many distinct scanners/protocols 'batch' lists. ComBat
                   has already removed those offsets from the matrix itself,
                   so this is exactly one new level for the extension to
                   absorb -- not one per original scanner.

      no --combat  'scanner' and 'sequence' are required and used as given.
                   Nothing has removed the site effects, so the extension has
                   to model them, and only the user knows how their cohort's
                   scanners and sequences actually partition.

    Every failure here is fatal -- a silently mismatched covariate table
    produces plausible-looking z-scores that are wrong.

    The control sample used to fit the extension is cross-sectional -- see
    the "Cross-sectional control sample" block below; hc_one_per_subject
    ("youngest" or "oldest") picks which scan per ID it keeps. `marker` is used only
    to label that block's WARNING when a cohort turns out to be
    longitudinal; pass None (the default, used by the selftest) to omit it.
    The returned DataFrame carries n_hc_rows_input/n_hc_rows_used in its
    .attrs for the caller's QC table.
    """
    if not os.path.exists(demo_path):
        raise SystemExit(f"Error: --demographics file not found: {demo_path}")

    demo = pd.read_csv(demo_path, sep="\t", dtype=str)
    required = ["id", "timepoint", "age", "sex", "hc_adaptation", "qc"]
    required += ["batch"] if combat else ["scanner", "sequence"]
    missing_cols = [c for c in required if c not in demo.columns]
    if missing_cols and ("hc" in missing_cols or "hc" in demo.columns):
        raise SystemExit(
            f"Error: --demographics {demo_path} is missing required column(s) "
            f"{missing_cols}. Required: {required}. The 'hc' column is now called "
            f"'hc_adaptation'."
        )
    if missing_cols:
        mode = "--combat" if combat else "no --combat"
        alt = (
            "Without --combat, scanner/sequence are taken from your table as-is."
            if combat
            else "With --combat, a single collapsed 'batch' column is used instead."
        )
        raise SystemExit(
            f"Error: --demographics {demo_path} is missing required column(s) "
            f"{missing_cols} for {mode}. Required: {required}. {alt}"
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
    if extra_in_demo and list_ignored:
        print(
            f"Note: {len(extra_in_demo)} (id, timepoint) row(s) in --demographics "
            f"{demo_path} are not in the matrix, or were left out above, and are ignored: "
            f"{extra_in_demo[:5]}" + (" ... (more)" if len(extra_in_demo) > 5 else "")
        )
    elif extra_in_demo:
        # --mode apply often scores a few scans with the whole cohort's file.
        print(f"[{marker}] Using {len(matrix_keys)} of {len(demo_keys)} row(s) in "
              f"--demographics: the scans in the matrix.")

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

    for col in ("hc_adaptation", "qc"):
        raw = demo[col].astype(str).str.strip()
        bad = ~raw.isin(["0", "1"])
        if bad.any():
            raise SystemExit(
                f"Error: '{col}' must be 0 or 1; found other values for {int(bad.sum())} "
                f"row(s), e.g. {sorted(set(demo.loc[bad, col]))[:10]}"
            )
        demo[col] = raw.astype(int)
    # The adaptation sample: qc == 0 rows still get z-scores, but are never fit
    demo["hc"] = ((demo["hc_adaptation"] == 1) & (demo["qc"] == 1)).astype(int)

    # --- Cross-sectional control sample -------------------------------
    #
    # The extension (n01_blr.extend) is meant to be fit on a
    # cross-sectional HC sample -- PCNtoolkit's synthesize+merge step has no
    # notion of repeated observations from the same subject, so several
    # scans from one control just over-weight that subject relative to
    # everyone else's single scan. VoxNorm cohorts are longitudinal, so an
    # ID can easily have more than one hc == 1 row; keep only one -- the
    # youngest (lowest age, default) or the oldest, per --hc-one-per-subject
    # -- as HC and demote the rest to hc = 0. Demoted rows are NOT
    # removed -- they stay in the prediction set and still get a z-score,
    # they just no longer count toward fitting the extension. Always on: the
    # flag picks which scan, there is no "keep all". Unlike ComBat's
    # --hc-one-per-subject (src/combat/c01_apply_combat.py's
    # _keep_one_hc_per_subject, opt-in -- gamma/delta estimation there
    # tolerates repeats better than a from-scratch BLR refit does here),
    # there is no reasonable case for extending on a longitudinal HC sample.
    if hc_one_per_subject not in HC_ONE_PER_SUBJECT:
        raise SystemExit(
            f"Error: --hc-one-per-subject must be one of {', '.join(HC_ONE_PER_SUBJECT)}; "
            f"got {hc_one_per_subject!r}"
        )
    n_hc_rows_input = int((demo["hc"] == 1).sum())
    hc_rows = demo[demo["hc"] == 1]
    keep_idx = (
        hc_rows.sort_values("age", ascending=(hc_one_per_subject == "youngest"))
        .drop_duplicates(subset="id", keep="first")
        .index
    )
    demote_idx = hc_rows.index.difference(keep_idx)
    if len(demote_idx) > 0:
        n_ids_affected = demo.loc[demote_idx, "id"].nunique()
        tag = f"[{marker}] " if marker else ""
        print(
            f"WARNING: {tag}{n_ids_affected} control ID(s) have multiple adaptation "
            f"timepoints; using the {hc_one_per_subject} scan per ID for the extension "
            f"(dropped {len(demote_idx)} row(s) from the control sample).",
            file=sys.stderr,
        )
    demo.loc[demote_idx, "hc"] = 0
    n_hc_rows_used = int((demo["hc"] == 1).sum())

    if combat:
        batch = demo["batch"].astype(str).str.strip()
        if (batch.eq("") | batch.isna()).any():
            raise SystemExit("Error: 'batch' is empty for at least one row")
        # Collapsed here, not just trusted from the input file (see
        # COMBAT_SCANNER_LEVEL's comment) -- 'batch' is validated above but
        # its actual values play no further part.
        demo["Scanner"] = COMBAT_SCANNER_LEVEL
        demo["Sequence"] = COMBAT_SEQUENCE_LEVEL
    else:
        for col in ("scanner", "sequence"):
            vals = demo[col].astype(str).str.strip()
            if (vals.eq("") | vals.isna()).any():
                raise SystemExit(f"Error: '{col}' is empty for at least one row")
            demo[col.capitalize()] = vals

    if require_hc and int((demo["hc"] == 1).sum()) == 0:
        # Only fatal where something is actually fit on the controls.
        # --mode apply scores against an already-fitted model, so a cohort with
        # no controls at all is a legitimate thing to run -- it just gets no
        # z_*_per_subject_hc QC rows.
        raise SystemExit(
            "Error: no rows with hc_adaptation == 1 and qc == 1. The extension is "
            "fit on the adaptation sample; without any there is nothing to transfer onto. "
            "(--mode apply does not need controls.)"
        )

    # PCNtoolkit keys observations by subject id. VoxNorm cohorts are
    # longitudinal, so 'id' alone repeats across timepoints and would collide
    # -- z-scores would be silently mapped back onto the wrong session. Key on
    # the (id, timepoint) pair instead. (The reference sidestepped this by
    # only ever passing one scan per subject into the HC set.)
    demo["uid"] = demo["id"] + "|" + demo["timepoint"]

    demo = demo.rename(columns={"age": "Age", "sex": "Sex"})
    result = demo[["id", "timepoint", "uid", "Age", "Sex", "Scanner", "Sequence", "hc"]]
    # Set on the object actually returned (a slice may or may not carry
    # .attrs through, depending on the pandas version) -- the caller reads
    # these for the n_hc_rows_input/n_hc_rows_used QC rows.
    result.attrs["n_hc_rows_input"] = n_hc_rows_input
    result.attrs["n_hc_rows_used"] = n_hc_rows_used
    result.attrs["hc_one_per_subject"] = hc_one_per_subject
    return result


def small_batch_levels(demo, min_level_hc):
    """Scanner/Sequence levels with fewer than min_level_hc controls.

    The extension fits one offset per level from that level's controls; with
    a handful of them the offset is noise, and every z-score on that level
    inherits it. Such a level leaves the run with all its rows, the same rule
    as ComBat's --min-per-batch-hc. Repeated until stable: dropping a scanner
    takes its controls out of the sequence counts too, and can push a
    sequence level below the minimum.

    Returns (keep, small): a boolean mask over demo's rows, and
    {"Scanner=<level>": n_controls, ...} for every level left out.
    """
    keep = np.ones(len(demo), dtype=bool)
    small = {}
    while True:
        found = {}
        for col in ("Scanner", "Sequence"):
            kept = demo[keep]
            n_hc = kept.loc[kept["hc"] == 1, col].value_counts()
            for level in sorted(set(kept[col])):
                n = int(n_hc.get(level, 0))
                if n < min_level_hc:
                    found[(col, level)] = n
        if not found:
            return keep, small
        for (col, level), n in found.items():
            small[f"{col}={level}"] = n
            keep &= (demo[col] != level).to_numpy()


def batch_level_strings(frame):
    """frame's batch-effect columns as the level strings PCNtoolkit stores."""
    return frame[BATCH_EFFECTS].to_numpy().astype(str)


def extended_levels_path(models_dir, marker):
    """The levels file that --mode extend writes beside its extended models."""
    return os.path.join(models_dir, f"levels_{marker}.json")


def cohort_levels(demo):
    """{batch effect: sorted level strings} over demo's rows."""
    be = batch_level_strings(demo)
    return {d: sorted(set(be[:, j])) for j, d in enumerate(BATCH_EFFECTS)}


def write_extended_levels(models_dir, marker, demo):
    """Record the cohort levels this extension is fit with.

    A record for the user: --mode apply reads the known levels from the
    store itself (store_levels).
    """
    os.makedirs(models_dir, exist_ok=True)
    path = extended_levels_path(models_dir, marker)
    with open(path, "w") as f:
        json.dump(cohort_levels(demo), f, indent=1)
    return path


def unknown_level_rows(demo, known):
    """Rows of demo with a batch-effect level not in known.

    known is {batch effect: [level strings]} (store_levels). Returns
    (keep, unknown): a boolean mask of the rows to keep, and
    {"Scanner=<level>": n_controls, ...} for every unknown level, counted the
    way small_batch_levels counts.
    """
    be = batch_level_strings(demo)
    hc = (demo["hc"] == 1).to_numpy() if "hc" in demo else np.zeros(len(demo), bool)
    keep = np.ones(len(demo), dtype=bool)
    unknown = {}
    for j, d in enumerate(BATCH_EFFECTS):
        if d not in known:
            continue
        bad = ~np.isin(be[:, j], list(known[d]))
        for level in sorted(set(be[bad, j])):
            unknown[f"{d}={level}"] = int((hc & (be[:, j] == level)).sum())
        keep &= ~bad
    return keep, unknown


def known_level_mask(frame, model):
    """True for the rows of frame whose every batch-effect level model knows.

    The test NormativeModel.check_compatibility applies to a whole dataset,
    applied row by row: a voxel's model knows only the levels it was fit
    with, so one row from another level must not stop the voxel scoring
    everyone else.
    """
    return known_levels(batch_level_strings(frame), model)


def known_levels(be, model):
    """known_level_mask on level strings: be is rows x BATCH_EFFECTS."""
    ok = np.ones(len(be), dtype=bool)
    for j, d in enumerate(BATCH_EFFECTS):
        levels = getattr(model, "unique_batch_effects", {}).get(d)
        if levels is not None:
            ok &= np.isin(be[:, j], [str(v) for v in levels])
    return ok


def store_levels(models_dir, marker):
    """The batch levels a store's models know, and how common each is.

    Returns ({effect: [levels]}, {effect: {level: count}}): the marker
    group's batch_effects, and each level's training rows (be_counts) summed
    over the voxels with a model.
    """
    import n01_store

    _root, group = n01_store.open_marker(model_store_path(models_dir, marker), marker)
    known = {d: [str(v) for v in levels] for d, levels in group.attrs["batch_effects"].items()}
    has = group["has_model"][...]
    totals = group["be_counts"][...][has].sum(axis=0)
    counts = {d: {} for d in known}
    for col, n in zip(group.attrs["be_level_columns"], totals):
        d, level = col.split("=", 1)
        counts[d][level] = int(n)
    return known, counts


def relabel_unknown_batch(demo, known, counts):
    """Relabel Scanner or Sequence onto the store's most common level when the
    store knows none of the cohort's levels of it.

    --mode apply only. A voxel's model can score a row only at a batch level
    it was fit with. When a cohort shares no scanner with the store -- the
    UKB priors, or a model fitted on UK Biobank, scoring a ComBat-harmonized
    cohort -- nothing could be scored, so every row takes the level the
    store's training saw most often. For the UKB priors that is cheadle:
    ComBat harmonizes to the sample-size-weighted UKB grand mean, and
    cheadle carries most of its weight and sits closest to it (0.04-0.07 Y-SD,
    measured over 800 priors; newcastle and reading are further). The
    remaining offset is the price of relabelling, and it is recorded in the
    QC table (relabelled_to).

    When the store knows some of the cohort's levels, nothing is relabelled:
    unknown_level_rows leaves out the rows of the unknown ones instead.
    Returns a copy of demo with attrs["relabelled"] = {effect: level}.
    """
    out = demo.copy()
    out.attrs.update(demo.attrs)  # build_qc reads n_hc_rows_* off these
    relabelled = {}
    for d in RELABEL_EFFECTS:
        cohort = set(out[d].astype(str))
        if cohort & set(known.get(d, [])):
            continue
        level_counts = counts.get(d) or {}
        if not level_counts:
            continue
        top = max(sorted(level_counts), key=lambda lv: level_counts[lv])
        out[d] = top
        relabelled[d] = top
    out.attrs["relabelled"] = relabelled
    return out


def align_to_ids(matrix, matrix_ids, target_ids, what):
    """Reorder `matrix`'s rows from `matrix_ids` order into `target_ids` order.

    The tissue matrices (probCSF, probWM) are separate files from the marker
    matrix and carry their own ids files. They usually match the marker matrix row for
    row, but nothing enforces that, so resolve positionally by key instead of
    trusting the order.
    """
    return matrix[ids_row_index(matrix_ids, target_ids, what)]


def ids_row_index(matrix_ids, target_ids, what):
    """The rows of a matrix with matrix_ids, in target_ids order (align_to_ids).

    main() passes it to the reader, so a tissue matrix is read straight into
    the marker matrix's row order.
    """
    src = {k: i for i, k in enumerate(zip(matrix_ids["id"], matrix_ids["timepoint"]))}
    want = list(zip(target_ids["id"], target_ids["timepoint"]))
    missing = [k for k in want if k not in src]
    if missing:
        raise SystemExit(
            f"Error: {len(missing)} (id, timepoint) row(s) from the marker matrix are "
            f"absent from the {what} matrix: {missing[:20]}"
            + (" ... (more)" if len(missing) > 20 else "")
            + f"\n  Rebuild {what} over the same manifest as the marker matrix."
        )
    return np.array([src[k] for k in want], dtype=np.int64)


# ---------------------------------------------------------------------------
# Chunks and model stores
#
# A chunk is a block of --chunk-size voxel columns: --chunk N runs part of
# the brain (a test, a quick look). Whatever is selected runs in one pool of
# workers; the chunks are not run one after another.
# ---------------------------------------------------------------------------


def chunk_bounds(chunk, chunk_size, n_vox):
    """Column half-open range [lo, hi) covered by a chunk index.

    Not a free parameter: chunk_size is the partition the models in
    nm_priors/ were trained under, and a voxel's model directory is named
    model_<column index>. See NM_NM_CHUNK_SIZE in nm_config.sh.
    """
    lo = chunk * chunk_size
    if lo >= n_vox:
        raise SystemExit(
            f"Error: chunk {chunk} starts at column {lo}, past the end of a "
            f"{n_vox}-column matrix."
        )
    return lo, min(lo + chunk_size, n_vox)


def required_chunks(n_vox, chunk_size):
    return list(range((n_vox + chunk_size - 1) // chunk_size))


def select_voxels(n_vox, chunk_size, requested):
    """(chunks, ranges): the chunks to run and their voxels as merged ranges.

    requested is --chunk's list (None: every chunk). ranges is a sorted list
    of (lo, hi) with adjacent chunks merged, so the whole brain is one range.
    """
    needed = required_chunks(n_vox, chunk_size)
    if requested:
        unknown = [c for c in requested if c not in needed]
        if unknown:
            raise SystemExit(
                f"Error: --chunk {unknown} out of range; a {n_vox}-column matrix at "
                f"chunk size {chunk_size} has chunks 0..{needed[-1]}."
            )
        needed = sorted(set(requested))
    ranges = []
    for c in needed:
        lo, hi = chunk_bounds(c, chunk_size, n_vox)
        if ranges and ranges[-1][1] == lo:
            ranges[-1] = (ranges[-1][0], hi)
        else:
            ranges.append((lo, hi))
    return needed, ranges


def model_store_path(models_dir, marker):
    """The model store of one marker.

    models_dir itself if it is a store (name ending in .zarr: the priors, one
    store for every marker), else models_dir/Models_n<MARKER>.zarr, where
    --mode extend and fit write, so --mode apply --models-dir <that run's
    --models-out-dir> reads it back.
    """
    if models_dir.rstrip("/").endswith(STORE_SUFFIX):
        return models_dir
    return os.path.join(models_dir, f"Models_n{marker}{STORE_SUFFIX}")


def open_model_store(models_dir, marker, n_vox):
    """(path, root group, marker group) of the store --models-dir names."""
    import n01_store

    path = model_store_path(models_dir, marker)
    if not os.path.isdir(path):
        zips = (os.path.isdir(models_dir)
                and any(e.startswith(f"Models_n{marker}_c") and e.endswith(".zip")
                        for e in os.listdir(models_dir)))
        raise SystemExit(
            f"Error: model store not found: {path}"
            + ("\n  That folder holds Models_n<MARKER>_c<CHUNK>.zip archives, which step 4 "
               "does not read. For the priors, convert them once with python -m "
               "nmzarr convert (src/nmzarr); for extended models, rerun --mode extend."
               if zips else ""))
    root, group = n01_store.open_marker(path, marker)
    if int(root.attrs["n_vox"]) != n_vox:
        raise SystemExit(f"Error: {path} has {root.attrs['n_vox']} voxels; the matrix has "
                         f"{n_vox} columns. They must use the same voxel index.")
    return path, root, group


def cohort_level_columns(demo):
    """Every "name=level" of demo's rows: the extended store's new levels."""
    return {f"{d}={v}" for d, levels in cohort_levels(demo).items() for v in levels}


def probe_model(demo, n_rows=60, seed=0):
    """A --mode fit model with every covariate and every batch level of demo.

    Fitted on random numbers: only its array sizes are used, to size the new
    store (n01_store.design_base). No voxel's model can be larger than this.
    """
    import n01_blr as blr
    import n01_design as design

    levels = cohort_levels(demo)
    n = max(n_rows, *(len(v) for v in levels.values()))
    be = np.column_stack([np.resize(np.asarray(levels[d]), n) for d in BATCH_EFFECTS])
    rng = np.random.default_rng(seed)
    covs = ["Age", *TISSUE_COVARIATES]
    X = rng.normal(size=(n, len(covs)))
    Y = rng.normal(size=(n, 1))
    with warnings.catch_warnings(), open(os.devnull, "w") as fnull, \
            contextlib.redirect_stdout(fnull):
        warnings.simplefilter("ignore")
        return blr.fit(design.build_template(covs), X, Y, be, list(BATCH_EFFECTS), covs,
                       design.INSCALER, design.OUTSCALER, design.Y_TRANSFORM)


def default_models_dir(mode, priors_dir, extended_dir):
    """Which model store a mode reads from by default.

    extend: the priors. fit reads none, and apply has no default: the store
    must be named (None for both). Mirrors the bash wrappers.
    """
    if mode not in MODES:
        raise SystemExit(
            f"Error: unknown mode {mode!r}; expected one of {', '.join(MODES)}"
        )
    return priors_dir if mode == EXTEND_MODE else None


def resolve_n_synthesized(raw, n_hc, floor):
    """How many UKB points to synthesize into the extension.

    None/'' -> the cohort's own HC count, floored. 'full' -> None, which
    makes PCNtoolkit fall back to the full UKB training-set size, so the
    prior dominates. An integer is taken as given.

    The floor exists because the default scales with the cohort: for a very
    small HC set, matching it exactly would let a handful of subjects
    outweigh the prior entirely.
    """
    if raw is None or str(raw).strip() == "":
        return max(int(n_hc), int(floor))
    text = str(raw).strip().lower()
    if text == "full":
        return None
    try:
        value = int(text)
    except ValueError:
        raise SystemExit(
            f"Error: --n-synthesized must be an integer or 'full', got {raw!r}"
        )
    if value < 1:
        raise SystemExit(f"Error: --n-synthesized must be >= 1, got {value}")
    return value


# ---------------------------------------------------------------------------
# Whole-brain assembly
# ---------------------------------------------------------------------------


# Subjects per write batch (= parquet row group) of the output matrices --
# bounds a writer's memory to roughly BATCH_SUBJECTS x n_vox (1.2 GB of
# float32 at 304,327 voxels) instead of n_subj x n_vox. Large because each
# row group adds ~40 MB of parquet footer at this width (see
# src/lib/nm_matrix.py).
CONCAT_BATCH_SUBJECTS = 1000


def _io_threads(n):
    """pyarrow sizes its thread pool from OMP_NUM_THREADS, which
    n01_transfer_models.sh sets to 1 for the voxel workers. Reading and
    writing the matrices gets NM_NTHREADS back."""
    import pyarrow
    pyarrow.set_cpu_count(n)


def matrix_io_pool():
    """Three processes for reading and writing the wide matrices (n01_matrix_io).

    Spawned, not forked: the parent may hold threads (the zarr reader).
    """
    n = int(os.environ.get("NM_NTHREADS") or os.cpu_count() or 1)
    return ProcessPoolExecutor(max_workers=3,
                               mp_context=multiprocessing.get_context("spawn"),
                               initializer=_io_threads, initargs=(n,))


def read_matrices(pool, jobs, scratch):
    """Read matrices at the same time, one process each, into memory maps.

    jobs is {name: (parquet path, rows or None)}. Each matrix goes into a
    column-major .npy file in scratch (n01_matrix_io.read_to_file); returns
    {name: read-only memory map}.
    """
    futures = {name: pool.submit(n01_matrix_io.read_to_file, path,
                                 os.path.join(scratch, f"input_{name}.npy"),
                                 np.float32, rows)
               for name, (path, rows) in jobs.items()}
    return {name: np.load(f.result(), mmap_mode="r") for name, f in futures.items()}


def write_outputs(pool, task_files, metrics, marker, n_subj, n_vox, z_dir):
    """Write the output matrices at the same time, one process each.

    task_files are the workers' (path, first voxel, end voxel). Voxels that
    are in none of them are NaN. Returns ({metric: path}, {metric: row
    stats}): each scan's mean, SD and count for the STATS_METRICS written,
    for the QC report.
    """
    os.makedirs(z_dir, exist_ok=True)
    futures = {m: pool.submit(n01_matrix_io.write_from_tasks, task_files, k, n_subj,
                              n_vox, os.path.join(z_dir, f"{m}_{marker}.parquet"),
                              CONCAT_BATCH_SUBJECTS, stats=(m in STATS_METRICS))
               for k, m in enumerate(metrics)}
    paths, row_stats = {}, {}
    for m, f in futures.items():
        res = f.result()
        if m in STATS_METRICS:
            res, row_stats[m] = res
        paths[m] = res
    return paths, row_stats


def copy_template(model):
    """A fresh copy of the prior's regression template, for the extension."""
    import copy

    return copy.deepcopy(model.template_regression_model)


# ---------------------------------------------------------------------------
# Covariate support and clamping
#
# Two separate things happen to a covariate, and they answer different
# questions. Both derive their reference from the CONTROL SAMPLE -- the rows
# the extension is actually fit on -- so that a control subject is scored at
# the same covariate value it was fit at.
#
#   mad_bounds      "is this value an artifact?" A robust within-cohort
#                   outlier trim, applied to everyone including controls.
#   support_ranges  "can the model speak about this value?" The range the
#                   fitted model has seen; everyone OUTSIDE the control
#                   sample is clipped into it, so nothing is scored off an
#                   extrapolated B-spline basis. PCNtoolkit expands its
#                   basis with extrapolate=True and will happily return a
#                   confident, meaningless number past the last knot.
# ---------------------------------------------------------------------------


def mad_bounds(values, n_mad=4):
    """Median +- n_mad * MAD: the robust trim applied to log(probCSF/probWM).

    Split out of prepare_voxel_frames so the bounds can be computed on the
    control sample and applied to everyone, so a control subject is fit and
    scored at the same probability.

    A constant column gives mad == 0 and therefore a point clip. Degenerate,
    but that is what a constant column means; it must not raise. An empty
    frame gives no bounds at all rather than NaN ones.
    """
    v = pd.Series(values, dtype="float64").dropna()
    if v.empty:
        return float("-inf"), float("inf")
    med = float(v.median())
    mad = float(np.median(np.abs(v - med)))
    return med - n_mad * mad, med + n_mad * mad


def support_ranges(model_ranges, train_frame, cov_list):
    """Per-covariate {min, max} the model can be trusted over, at this voxel.

    The model's own covariate_ranges UNIONED with the range the control
    sample spans. The union is the point: a control older than the UKB
    prior's 80-year ceiling was part of the refit, so the extended model HAS
    seen that age and clamping to 80 would throw away a real observation.
    Conversely the prior's range survives even where the cohort is narrower,
    because the synthesized UKB points carry it into the refit.

    train_frame=None -- --mode apply, where nothing is refit -- collapses
    this to the model's own ranges. model_ranges=None -- --mode fit, where
    there is no prior -- collapses it to the control sample's range.

    A covariate the model carries no range for yields no entry and so no
    clamp; clamp_to_ranges records zero excess for it.
    """
    out = {}
    for cov in cov_list:
        if model_ranges is None:
            lo, hi = float("inf"), float("-inf")
        else:
            lims = model_ranges.get(cov)
            if lims is None:
                continue
            lo, hi = float(lims["min"]), float(lims["max"])
        if train_frame is not None and len(train_frame) and cov in train_frame:
            col = pd.to_numeric(train_frame[cov], errors="coerce")
            if col.notna().any():
                lo = min(lo, float(col.min()))
                hi = max(hi, float(col.max()))
        if lo <= hi:
            out[cov] = {"min": lo, "max": hi}
    return out


def clamp_to_ranges(frame, ranges, cov_list, exempt_uids=None):
    """Clip each covariate into its support range; report the overhang.

    Returns (frame, excess), where excess[cov] is the SIGNED distance the row
    started outside the range (0 when inside, and 0 for a covariate with no
    range). That is what the csf_outside_range / wm_outside_range output
    columns carry, so a downstream analysis can tell an extrapolated voxel
    from an interpolated one.

    Rows whose uid is in exempt_uids are left exactly as they are and record
    zero excess. Those are the control-sample rows: their own values defined
    half of the range via support_ranges, and the model was fit on them
    unclamped, so clamping them here would score a subject at a covariate
    value it was never fit at. Note the exemption set is the control sample
    AFTER the cross-sectional dedup, not every hc == 1 row -- a control's
    later timepoints were not fit on and are clamped like anyone else.
    """
    frame = frame.copy()
    excess = {}
    exempt = None
    if exempt_uids is not None and len(exempt_uids):
        exempt = frame["uid"].isin(exempt_uids).to_numpy()
    for cov in cov_list:
        lims = ranges.get(cov)
        if lims is None:
            excess[cov] = np.zeros(len(frame), dtype="float64")
            continue
        lo, hi = float(lims["min"]), float(lims["max"])
        vals = frame[cov].to_numpy(dtype="float64")
        over = np.where(vals < lo, vals - lo,
                        np.where(vals > hi, vals - hi, 0.0))
        clipped = np.clip(vals, lo, hi)
        if exempt is not None:
            over = np.where(exempt, 0.0, over)
            clipped = np.where(exempt, vals, clipped)
        frame[cov] = clipped
        excess[cov] = over
    return frame, excess


# What prepare_voxel_frames returns when a voxel cannot be modelled at all.
_NO_FRAMES = (None, None, None, None, None, None)


def prepare_voxel_frames(demo, micro_col, csf_col, wm_col, model, min_hc,
                         mode=EXTEND_MODE):
    """Build the per-voxel tables for the extension and for prediction.

    Returns (vox_all, vox_hc, cov_list, ranges, excess, mad_source), or
    _NO_FRAMES when this voxel cannot be modelled -- too few usable healthy
    controls to fit on (fit and extend), or nothing left after the NaN
    filtering (any mode).

    The SynthSeg design of the UKB training: micro 0 ->
    NaN; covariates Age, log(probCSF + 1e-6), log(probWM + 1e-6); no label and
    no row exclusion by tissue. cov_list is the model's OWN covariate list
    (Age, plus whichever probabilities training kept at this voxel), in its
    order -- not recomputed from this cohort, because the fitted basis
    functions are fixed by it. Under --mode fit there is no model (model is
    None): n01_design.tissue_covariates picks the tissue covariates from the
    controls, by the rule of the UKB training.

    Both covariate references are derived from the control sample, and the
    order below is what makes that work: build the frames untrimmed, take the
    MAD bounds and the support range from the controls, then apply them. See
    the "Covariate support and clamping" section above.
    """
    if mode == FIT_MODE:
        # Both are candidates until the rule below has seen the controls.
        tissue = list(TISSUE_COVARIATES)
    else:
        cov_list = [str(c) for c in model.covariates]
        unknown = [c for c in cov_list if c not in ("Age",) + TISSUE_COVARIATES]
        if unknown:
            raise ValueError(f"model covariates {cov_list}: unknown {unknown}")
        tissue = [c for c in cov_list if c in TISSUE_COVARIATES]

    micro = pd.Series(micro_col, dtype="float64")
    micro[micro == 0] = np.nan

    vox = demo[["id", "timepoint", "uid", "Age", "Sex", "Scanner", "Sequence", "hc"]].reset_index(drop=True)
    vox["probCSF"] = np.log(np.asarray(csf_col, dtype="float64") + 1e-6)
    vox["probWM"] = np.log(np.asarray(wm_col, dtype="float64") + 1e-6)
    vox["micro"] = micro.to_numpy()
    vox = vox.replace([np.inf, -np.inf], np.nan).dropna()
    if vox.empty:
        return _NO_FRAMES

    vox_hc = vox[vox["hc"] == 1]
    # The gate is on the EXTENSION, so it only applies where there is one. A
    # voxel with no cohort controls is still perfectly scorable by an already
    # fitted model, which is the whole point of --mode apply.
    if mode in FITTING_MODES and vox_hc.shape[0] <= min_hc:
        return _NO_FRAMES

    # Robust trim per tissue covariate, computed once on the control sample
    # and applied to both frames so a control is fit and scored at the same
    # value. The fallback is reachable only in --mode apply, where a
    # cohort may legitimately have no controls at all; it is reported as
    # mad_source in the QC table.
    mad_source = "control_sample" if not vox_hc.empty else "all_rows"
    ref = vox_hc if not vox_hc.empty else vox
    vox = vox.copy()
    vox_hc = vox_hc.copy()
    for c in tissue:
        lo_mad, hi_mad = mad_bounds(ref[c])
        vox[c] = vox[c].clip(lo_mad, hi_mad)
        if not vox_hc.empty:
            vox_hc[c] = vox_hc[c].clip(lo_mad, hi_mad)

    if mode == FIT_MODE:
        import n01_design

        # The probabilities themselves over every control (the UKB rule
        # looked at the raw p of all its training subjects at the voxel),
        # and the clipped logs over the controls the model is fitted on.
        hc_rows = (demo["hc"] == 1).to_numpy()
        raw = {"probCSF": np.asarray(csf_col, dtype="float64")[hc_rows],
               "probWM": np.asarray(wm_col, dtype="float64")[hc_rows]}
        cov_list = ["Age"] + n01_design.tissue_covariates(
            raw, {c: vox_hc[c].to_numpy() for c in TISSUE_COVARIATES})

    # Support range: post-trim, so it describes the values the model is
    # actually fit on. Under apply nothing is refit here, so the applied
    # model's own ranges are the whole story -- for a store a fit or extend
    # run saved, those ranges ARE this union, stamped in when it was saved.
    train_frame = vox_hc if mode in FITTING_MODES and not vox_hc.empty else None
    ranges = support_ranges(None if mode == FIT_MODE
                            else getattr(model, "covariate_ranges", None),
                            train_frame, cov_list)
    exempt = set(vox_hc["uid"]) if train_frame is not None else None
    vox, excess = clamp_to_ranges(vox, ranges, cov_list, exempt_uids=exempt)

    for c, metric in OUTSIDE_RANGE_METRIC.items():
        vox[metric] = excess[c] if c in cov_list else np.nan

    return vox, vox_hc, cov_list, ranges, excess, mad_source


def cv_folds(be_hc, n_folds):
    """NormData.kfold_split on level strings: [(fit rows, test rows)], or None.

    Stratified on the batch levels joined into one string per row, with the
    fork's fixed shuffle seed. None when sklearn cannot stratify (a class
    with fewer rows than folds, typically without --combat).
    """
    from sklearn.model_selection import StratifiedKFold

    strata = functools.reduce(np.char.add, [be_hc[:, j] for j in range(be_hc.shape[1])])
    try:
        return list(StratifiedKFold(n_splits=n_folds, shuffle=True, random_state=42)
                    .split(np.zeros(len(strata)), strata))
    except ValueError:
        return None


def _fit_model(blr, mode, model, X, Y, be, be_cols, cov_list, n_synth_samples):
    """One fit on the rows given: --mode fit from scratch, extend onto the prior."""
    if mode == FIT_MODE:
        import n01_design as design

        return blr.fit(design.build_template(cov_list), X, Y, be, be_cols, cov_list,
                       design.INSCALER, design.OUTSCALER, design.Y_TRANSFORM)
    return blr.extend(model, copy_template(model), X, Y, be, be_cols, cov_list,
                      n_synth_samples)


def _cross_validate(blr, model, X_hc, Y_hc, be_hc, be_cols, cov_list, n_folds,
                    n_synth_samples, mode=EXTEND_MODE):
    """The --cv pass at one voxel: (z of each control, per-fold metrics, status).

    status is "ok", "no_split" (sklearn cannot stratify the controls into
    n_folds folds: every Sex x Scanner x Sequence stratum has fewer rows
    than folds), "unknown_level" (a held-out fold has a level its
    training folds lack, which the model cannot score) or "fit_failed" (a
    fold's fit raised; e.g. a covariate constant in the fold's rows, which
    the standardizing scaler turns into NaN). On failure z is all NaN and
    there are no metrics.
    """
    z_cv = np.full(len(be_hc), np.nan)
    folds = cv_folds(be_hc, n_folds)
    if folds is None:
        return z_cv, [], "no_split"
    cv_stats = []
    # The held-out fold must not ask the model to extrapolate on a covariate
    # the fold's model never spanned. Under extend, the prior carries the
    # Age range; under fit, nothing does, so Age is clipped too.
    clip = [j for j, c in enumerate(cov_list)
            if c in TISSUE_COVARIATES or mode == FIT_MODE]
    for fit_idx, test_idx in folds:
        try:
            fold_model = _fit_model(blr, mode, model, X_hc[fit_idx], Y_hc[fit_idx],
                                    be_hc[fit_idx], be_cols, cov_list, n_synth_samples)
        except Exception:  # noqa: BLE001 - a failed fold must not lose the voxel
            return np.full(len(be_hc), np.nan), [], "fit_failed"
        be_test = be_hc[test_idx]
        if not known_levels(be_test, fold_model).all():
            return np.full(len(be_hc), np.nan), [], "unknown_level"
        X_test = X_hc[test_idx].copy()
        for j in clip:
            fit_c = X_hc[fit_idx, j]
            X_test[:, j] = np.clip(X_test[:, j], fit_c.min(), fit_c.max())
        pred = blr.predict(fold_model, X_test, Y_hc[test_idx], be_test, be_cols,
                           evaluate=True)
        cv_stats.append(blr.evaluate(pred, be_test, be_cols))
        z_cv[test_idx] = pred["Z"]
    return z_cv, cv_stats, "ok"


def run_transfer_voxel(demo, micro_col, csf_col, wm_col, model, voxel_id,
                       n_synth_samples, min_hc, seed, mode=EXTEND_MODE,
                       on_fitted=None, do_cv=False, n_folds=5):
    """Fit (or reuse) a model at one voxel and predict every subject through it.

    Returns (metrics_row, outputs, age_excess). outputs maps metric name to
    an array of length len(demo), NaN for the subjects this voxel could not
    score. age_excess is how far each subject's Age started outside the
    support range (0 inside, and 0 for rows not scored). Returns
    (None, None, None) when the voxel is skipped.

    mode picks where the model comes from:
      fit             fit a new model on this cohort's controls (`model` is
                      None), hand it to on_fitted, predict with it.
      extend          refit on this cohort's controls, hand the fitted
                      model to on_fitted (the worker stores it), predict
                      with it.
      apply           `model` comes from a store as it is: the UKB priors,
                      or what a previous fit or extend run saved.

    The extension, prediction and fit metrics go through n01_blr, which
    repeats the PCNtoolkit fork's arithmetic step for step without its
    xarray layer: the same numbers, about five times faster. do_cv adds an
    n_folds-fold pass over the controls (zscoreCV and *_cv_* metrics).
    """
    import copy
    import random

    import n01_blr as blr

    vox, vox_hc, cov_list, ranges, excess, mad_source = prepare_voxel_frames(
        demo, micro_col, csf_col, wm_col, model, min_hc, mode
    )
    if vox is None:
        return None, None, None

    has_hc = not vox_hc.empty
    n_age_clamped = int(np.count_nonzero(excess.get("Age", np.zeros(len(vox)))))
    row = {
        "vox": voxel_id,
        "has_probCSF": "probCSF" in cov_list,
        "has_probWM": "probWM" in cov_list,
        "n_predicted": int(vox.shape[0]),
        "n_hc_extend": int(vox_hc.shape[0]),
        "n_age_clamped": n_age_clamped,
        "mad_source": mad_source,
    }

    # Both RNGs: the synthesis draws from numpy's global RNG. Seeded per
    # voxel, so the result does not depend on which worker runs it.
    random.seed(seed)
    np.random.seed(seed)
    be_cols = list(BATCH_EFFECTS)
    X_all, Y_all, be_all = blr.frame_arrays(vox, cov_list, be_cols)
    if has_hc:
        X_hc, Y_hc, be_hc = blr.frame_arrays(vox_hc, cov_list, be_cols)

    # --- Optional k-fold CV over the controls: out-of-sample z and metrics.
    # Each fold fits (or extends the prior) on the other folds' controls and
    # predicts the held-out ones. The pass only adds zscoreCV and the *_cv_* columns:
    # when it cannot run at this voxel, they stay NaN, the voxel is still
    # fitted and scored, and cv_status says why.
    z_cv = None
    if do_cv:
        if mode not in FITTING_MODES:
            raise ValueError(f"cross-validation needs a fit; mode is {mode!r}")
        z_cv, cv_stats, row["cv_status"] = _cross_validate(
            blr, model, X_hc, Y_hc, be_hc, be_cols, cov_list, n_folds, n_synth_samples,
            mode)
        if cv_stats:
            frame = pd.DataFrame(cv_stats)
            for col in frame.columns:
                row[f"{col}_cv_mean"] = float(frame[col].mean())
                row[f"{col}_cv_median"] = float(frame[col].median())
                row[f"{col}_cv_sd"] = float(frame[col].std())
        # The folds drew from the RNG; the full fit starts from the seed.
        random.seed(seed)
        np.random.seed(seed)

    if mode in FITTING_MODES:
        fitted = _fit_model(blr, mode, model, X_hc, Y_hc, be_hc, be_cols, cov_list,
                            n_synth_samples)
        # Stamp the support range in before storing. An extended model
        # registers its ranges from the merged cohort + synthesized rows, and
        # the synthesis only approximately reaches the prior's limits. (A
        # fitted model's own ranges already are the controls'.)
        # `ranges` is the exact union prepare_voxel_frames clamped against,
        # so --mode apply reproduces this run.
        fitted.covariate_ranges = copy.deepcopy(ranges)
        if on_fitted is not None:
            on_fitted(fitted)
    else:
        fitted = model

    # Score only the rows whose batch levels this voxel's model knows. The
    # extension knows the levels of the controls it was fit on here, so a
    # scanner whose controls are all NaN at this voxel is unknown to it; the
    # other rows are still scored. The left-out rows stay NaN and are counted.
    known = known_level_mask(vox, fitted)
    row["n_unknown_level"] = int((~known).sum())
    if not known.all():
        vox = vox[known]
        X_all, Y_all, be_all = X_all[known], Y_all[known], be_all[known]
        excess = {c: np.asarray(v)[known] for c, v in excess.items()}
        row["n_predicted"] = int(vox.shape[0])
        row["n_age_clamped"] = int(np.count_nonzero(excess.get("Age", np.zeros(len(vox)))))
        if vox.empty:
            return None, None, None
    pred = blr.predict(fitted, X_all, Y_all, be_all, be_cols)

    # Fit metrics over the controls, under fit and extend only: --mode apply
    # writes no metrics, and with one or two controls the evaluation raises
    # (a normality test needs three), which would lose the voxel's z.
    known_hc = (known_level_mask(vox_hc, fitted)
                if has_hc and mode in FITTING_MODES else None)
    if known_hc is not None and known_hc.any():
        if not known_hc.all():
            X_hc, Y_hc, be_hc = X_hc[known_hc], Y_hc[known_hc], be_hc[known_hc]
        pred_hc = blr.predict(fitted, X_hc, Y_hc, be_hc, be_cols, evaluate=True)
        row.update({f"{k}_insample": v
                    for k, v in blr.evaluate(pred_hc, be_hc, be_cols).items()})

    z, yhat, micro = pred["Z"], pred["Yhat"], pred["Y"]
    with np.errstate(divide="ignore", invalid="ignore"):
        sd = np.abs((micro - yhat) / z)

    pos = {uid: i for i, uid in enumerate(demo["uid"].to_numpy())}
    idx = np.array([pos[u] for u in vox["uid"].to_numpy()])
    n = len(demo)

    def _scatter(values):
        full = np.full(n, np.nan, dtype=np.float64)
        full[idx] = values
        return full

    outputs = {
        "zscore": _scatter(z),
        "yhat": _scatter(yhat),
        "sd": _scatter(sd),
        "csf_outside_range": _scatter(vox["csf_outside_range"].to_numpy()),
        "wm_outside_range": _scatter(vox["wm_outside_range"].to_numpy()),
    }
    if do_cv:
        hc_idx = [pos[u] for u in vox_hc["uid"].to_numpy()]
        full = np.full(n, np.nan, dtype=np.float64)
        full[hc_idx] = z_cv
        outputs[CV_METRIC] = full
        # The controls this voxel was fitted on get their out-of-fold z; the
        # other scans (patients, demoted repeat scans) were never fitted on,
        # so their zscore already is out-of-sample.
        oof = outputs["zscore"].copy()
        oof[hc_idx] = z_cv
        outputs[OOF_METRIC] = oof
    age_excess = np.zeros(n, dtype=np.float64)
    age_excess[idx] = excess.get("Age", np.zeros(len(vox)))
    return row, outputs, age_excess


# ---------------------------------------------------------------------------
# Voxel driver
# ---------------------------------------------------------------------------

# Warnings a per-voxel BLR fit raises as a matter of course: a design matrix
# that is near-singular at one voxel, and the optimizer's own "retrying"
# notice. They are normal at this scale and there is nothing per-voxel to do
# about them, but they are not nothing either -- a run where most voxels are
# ill-conditioned is telling you something. So they are counted rather than
# muted, and surfaced as n_voxels_ill_conditioned in the QC table.
_ILL_CONDITIONED_PATTERNS = ("ill-conditioned", "not positive definite",
                             "Posterior estimation failed")


def _quiet_pcn():
    """Turn off PCNtoolkit's per-fit chatter in this process. Idempotent."""
    try:
        import pcntoolkit.util.output

        pcntoolkit.util.output.Output.set_show_messages(False)
    except Exception:  # noqa: BLE001 - a logging switch is never worth failing over
        pass


def _is_ill_conditioned(warning_list):
    for w in warning_list:
        text = str(w.message)
        if any(pat in text for pat in _ILL_CONDITIONED_PATTERNS):
            return True
    return False


# The run's context (cohort table, store attributes, extended-store layout),
# loaded once per worker process. main() writes it to one pickle file in the
# scratch folder, so the cohort table is not pickled again into every task.
_CONTEXT = {}


def _context(path):
    if path not in _CONTEXT:
        _CONTEXT.clear()
        with open(path, "rb") as f:
            _CONTEXT[path] = pickle.load(f)
    return _CONTEXT[path]


def _worker_batch(indices, lo, rows, ctx_path, task_dir, metrics, micro_c, csf_c,
                  wm_c, n_synth, min_hc, do_cv, n_folds, seed, mode, want_records):
    """Run a group of voxels in one task.

    Voxels are batched rather than dispatched one per task because every task
    pickles its arguments. The big arrays are memory-mapped files (rows, the
    matrix columns), which joblib passes by reference.

    Each voxel's model is rebuilt from its store row (n01_store); under
    --mode fit there is no store (rows is None) and no model. The task
    writes its outputs (metric x voxel x scan) to a file of its own in
    task_dir and pads the fitted models into extended-store rows, so only
    small things go back to the parent. Returns (results, age_count,
    age_max, family config, padded models, task file, seconds).
    """
    import n01_blr
    import n01_store

    t0 = time.perf_counter()
    # PCNtoolkit logs several lines per fit, from THIS process -- a
    # redirect_stdout in the parent cannot reach a loky worker. Silence it at
    # both levels: the library's own switch, and a hard redirect below for
    # anything that bypasses it. Errors still go to stderr.
    _quiet_pcn()
    ctx = _context(ctx_path)
    demo = ctx["demo"]
    fam = n01_store.Family(ctx["fam_attrs"]) if rows is not None else None
    n_subj = len(demo)
    staged = np.full((len(metrics), len(indices), n_subj), np.nan, dtype=np.float32)
    # Age clamping reduced here rather than returned per voxel: two
    # length-n_subj arrays for the whole batch instead of one per voxel.
    age_count = np.zeros(n_subj, dtype=np.int64)
    age_max = np.zeros(n_subj, dtype=np.float64)
    out, records, rec_vox = [], [], []
    config = None
    with n01_blr.single_thread():
        for j, i in enumerate(indices):
            voxel_id = lo + i
            if rows is not None and not rows["has_model"][i]:
                # A voxel the UKB training run itself never modelled (too few
                # valid observations there). Expected, not an error.
                out.append((i, None, "no_model", False))
                continue
            kept = []
            on_fitted = kept.append if want_records else None
            try:
                with warnings.catch_warnings(record=True) as caught, \
                        open(os.devnull, "w") as fnull, \
                        contextlib.redirect_stdout(fnull):
                    warnings.simplefilter("always")
                    model = (n01_store.model_from_docs(*n01_store.docs(fam, rows, i))
                             if rows is not None else None)
                    row, outputs, age_excess = run_transfer_voxel(
                        demo, micro_c[:, i], csf_c[:, i], wm_c[:, i], model,
                        voxel_id, n_synth, min_hc, seed, mode=mode,
                        on_fitted=on_fitted, do_cv=do_cv, n_folds=n_folds)
                    # A fitted model is kept even when the voxel is then
                    # skipped: it is saved before it predicts.
                    if kept:
                        records.append(n01_store.record_from_model(kept[0]))
                        rec_vox.append(voxel_id)
                        if config is None:
                            config = n01_store.family_config(kept[0])
                if outputs is not None:
                    for k, m in enumerate(metrics):
                        if m in outputs:
                            staged[k, j] = outputs[m]
                if age_excess is not None:
                    hit = age_excess != 0
                    age_count[hit] += 1
                    age_max = np.maximum(age_max, np.abs(age_excess))
                status = "ok" if row is not None else "skipped"
                out.append((i, row, status, _is_ill_conditioned(caught)))
            except Exception as e:  # noqa: BLE001 - one voxel must not kill the run
                print(f"  voxel {voxel_id}: {type(e).__name__}: {e}", file=sys.stderr)
                traceback.print_exc(file=sys.stderr)
                out.append((i, None, "error", False))
    task_file = None
    if not np.isnan(staged).all():
        task_file = (n01_matrix_io.save_task(task_dir, lo + indices[0], staged),
                     lo + indices[0], lo + indices[-1] + 1)
    block = None
    if records:
        padded, be_dims = n01_store.pad_records(records, ctx["layout"])
        block = (rec_vox, padded, be_dims)
    return out, age_count, age_max, config, block, task_file, time.perf_counter() - t0


def _columns(matrix, lo, hi):
    """matrix[:, lo:hi], without a copy when matrix is a column-major memory map.

    The view is then one contiguous block of the file, and joblib sends the
    workers a reference to it instead of the values.
    """
    view = matrix[:, lo:hi]
    if isinstance(matrix, np.memmap) and view.flags.f_contiguous:
        return view
    return np.ascontiguousarray(view)


def run_voxels(marker, ranges, group, demo, micro, prob_csf, prob_wm, scratch,
               ctx_path, metrics, n_synth, min_hc, do_cv, n_folds, seed, n_jobs,
               voxels_per_task, mode=EXTEND_MODE, writer=None, kernel=None):
    """Run every voxel in ranges ([(lo, hi)]) in one pool of n_jobs workers.

    The store rows of each range are first copied into memory-mapped files
    in scratch (group is None under --mode fit: no store, no rows). The workers write their outputs to task files in
    scratch/tasks, and the fitted models go to writer (an
    n01_store.ExtendedStore) as their tasks finish. The worker processes
    stop at the end, so their memory is free before the outputs are written.

    kernel: (store path, marker) to score with n01_apply_kernel (--mode
    apply). Its tasks are whole inner chunks of the store, which each worker
    reads itself; nothing is copied to scratch. The voxels the kernel cannot
    score (status "per_voxel") are then scored with _worker_batch in the same
    pool (_per_voxel_tasks); their task files come last in the list, so
    they replace the kernel's NaN columns for those voxels.

    Returns (metrics rows, tally, age_count, age_max, n_models, task files).
    """
    from joblib import Parallel, delayed, parallel_config
    from joblib.externals.loky import get_reusable_executor

    import n01_store

    task_dir = os.path.join(scratch, "tasks")
    os.makedirs(task_dir, exist_ok=True)
    want_records = writer is not None
    n_subj = len(demo)
    n_vox_run = sum(hi - lo for lo, hi in ranges)
    t0 = time.perf_counter()
    tasks = []
    for lo, hi in ranges:
        cols = [_columns(m, lo, hi) for m in (micro, prob_csf, prob_wm)]
        if kernel:
            for v0, v1 in n01_apply_kernel.store_blocks(lo, hi):
                tasks.append(((v0 - lo, v1 - lo), lo, kernel, cols))
            continue
        rows = (n01_store.read_rows_to_files(group, lo, hi,
                                             os.path.join(scratch, f"rows_{lo}"))
                if group is not None else None)
        for i0 in range(0, hi - lo, voxels_per_task):
            tasks.append((list(range(i0, min(i0 + voxels_per_task, hi - lo))), lo, rows,
                          cols))
    print(f"[{marker}] {n_vox_run} voxels in {len(tasks)} tasks, n_jobs={n_jobs} "
          f"(models read in {time.perf_counter() - t0:.1f}s)", flush=True)

    out_rows, task_files = [], []
    tally = {"ok": 0, "skipped": 0, "no_model": 0, "error": 0, "ill_conditioned": 0}
    age_count = np.zeros(n_subj, dtype=np.int64)
    age_max = np.zeros(n_subj, dtype=np.float64)
    n_models = 0
    busy = 0.0
    done = 0
    next_report = 0.1
    per_voxel = []
    t_loop = time.perf_counter()

    def worker_call(g, lo, rows, cols, ctx, out_dir):
        return delayed(_worker_batch)(g, lo, rows, ctx, out_dir, metrics, *cols,
                                      n_synth, min_hc, do_cv, n_folds, seed, mode,
                                      want_records)

    def collect(results, files, report=True):
        nonlocal busy, age_count, age_max, n_models, done, next_report
        for batch, b_age_count, b_age_max, config, block, task_file, seconds in results:
            busy += seconds
            age_count += b_age_count
            age_max = np.maximum(age_max, b_age_max)
            for i, row, status, ill in batch:
                if status == "per_voxel":
                    per_voxel.append(i)
                    continue
                tally[status] += 1
                # ill_conditioned is a subset of "ok", not a fifth bucket.
                if ill:
                    tally["ill_conditioned"] += 1
                if row is not None:
                    out_rows.append(row)
            if task_file is not None:
                files.append(task_file)
            if block is not None:
                writer.put_block(*block, config)
                n_models += len(block[0])
            if not report:
                continue
            done += len(batch)
            if done >= next_report * n_vox_run:
                print(f"[{marker}]   {done}/{n_vox_run} voxels "
                      f"({100 * done / n_vox_run:.0f}%), "
                      f"{time.perf_counter() - t_loop:.0f}s", flush=True)
                next_report += 0.1

    # One thread per worker (BLAS, OpenMP, numexpr). Otherwise loky gives each
    # worker cpu_count / n_jobs threads, which oversubscribes the node, and
    # numexpr refuses more than NUMEXPR_MAX_THREADS (lib_env.sh) on import.
    with parallel_config(backend="loky", inner_max_num_threads=1):
        collect(Parallel(n_jobs=n_jobs, temp_folder=scratch,
                         return_as="generator_unordered")(
            (delayed(n01_apply_kernel.score_task)(*g, lo, rows, ctx_path, task_dir,
                                                  metrics, *cols)
             if kernel else worker_call(g, lo, rows, cols, ctx_path, task_dir))
            for g, lo, rows, cols in tasks), task_files)
        late_files = []
        if per_voxel:
            fb_tasks = _per_voxel_tasks(marker, sorted(per_voxel), group, demo,
                                        (micro, prob_csf, prob_wm), scratch,
                                        voxels_per_task)
            if fb_tasks is None:
                tally["error"] += len(per_voxel)
            else:
                fb_ctx, fb_dir, fb_tasks = fb_tasks
                collect(Parallel(n_jobs=n_jobs, temp_folder=scratch,
                                 return_as="generator_unordered")(
                    worker_call(g, lo, rows, cols, fb_ctx, fb_dir)
                    for g, lo, rows, cols in fb_tasks), late_files, report=False)
    loop = time.perf_counter() - t_loop
    # The idle workers would otherwise keep their memory while the outputs
    # are written.
    get_reusable_executor().shutdown(wait=True)
    if writer is not None:
        for lo, hi in ranges:
            writer.chunk_done(lo, hi)
    # A voxel is skipped when no scan has data there (all rows NaN or 0), or,
    # when fitting, when it has too few controls with data.
    skip_why = "no data in any scan" if mode == APPLY_MODE else "too few controls"
    done_word = "scored" if mode == APPLY_MODE else "modelled"
    print(f"[{marker}] {tally['ok']} {done_word}, "
          f"{tally['skipped']} skipped ({skip_why}), "
          f"{tally['no_model']} no UKB model, {tally['error']} errored -- "
          f"{loop:.1f}s, workers busy {100 * busy / (n_jobs * max(loop, 1e-9)):.0f}%", flush=True)
    # write_from_tasks applies the files in order: the per-voxel files go
    # last, over the kernel's NaN columns for the same voxels.
    task_files.sort(key=lambda t: t[1])
    late_files.sort(key=lambda t: t[1])
    return out_rows, tally, age_count, age_max, n_models, task_files + late_files


def _per_voxel_tasks(marker, voxels, group, demo, matrices, scratch, voxels_per_task):
    """_worker_batch tasks for the voxels the apply kernel could not score.

    voxels: their indices in the store, sorted. Each store inner chunk that
    holds some of them has its rows copied to scratch; each task is a run
    of consecutive voxels, so its task file covers those voxels only.
    Returns (context path, task dir, [(indices, lo, rows, cols)]), or None
    when pcntoolkit is not importable (the voxels then count as errors).
    """
    import n01_store

    print(f"[{marker}] {len(voxels)} voxel(s) the apply kernel cannot score (weights "
          "that do not match the design, or a singular A); scoring them voxel by "
          "voxel", flush=True)
    try:
        require_pcntoolkit()
    except SystemExit as e:
        print(f"[{marker}] WARNING: {e}\n[{marker}] Those {len(voxels)} voxel(s) "
              "count as errored.", file=sys.stderr, flush=True)
        return None
    ctx_path = os.path.join(scratch, "context_per_voxel.pkl")
    with open(ctx_path, "wb") as f:
        pickle.dump({"demo": demo, "fam_attrs": dict(group.attrs), "layout": None}, f,
                    protocol=pickle.HIGHEST_PROTOCOL)
    task_dir = os.path.join(scratch, "tasks_per_voxel")
    os.makedirs(task_dir, exist_ok=True)
    step = n01_apply_kernel.STORE_BLOCK
    tasks = []
    for b0 in sorted({v // step * step for v in voxels}):
        lo, hi = b0, min(b0 + step, group["has_model"].shape[0])
        rel = [v - lo for v in voxels if lo <= v < hi]
        rows = n01_store.read_rows_to_files(group, lo, hi,
                                            os.path.join(scratch, f"rows_pv_{lo}"))
        cols = [_columns(m, lo, hi) for m in matrices]
        run = [rel[0]]
        for i in rel[1:] + [None]:
            if i is not None and i == run[-1] + 1 and len(run) < voxels_per_task:
                run.append(i)
                continue
            tasks.append((run, lo, rows, cols))
            if i is not None:
                run = [i]
    return ctx_path, task_dir, tasks


def print_apply_summary(marker, demo, tally, age_count, age_max, rows):
    """--mode apply's closing summary: what was scored and what to check.
    No QC report: nothing was fitted, and the controls' z-scores (the fit
    and extend QC) are not the point of scoring new scans."""
    relabelled = demo.attrs.get("relabelled") or {}
    n_age = int(np.count_nonzero(age_count))
    lines = [
        f"scans scored               {len(demo)}",
        f"voxels scored              {tally['ok']}",
        f"voxels with no data        {tally['skipped']}",
        f"voxels with no UKB model   {tally['no_model']}",
        f"voxels errored             {tally['error']}",
        # A scan stays NaN at a voxel whose model does not know its level.
        "scan x voxel not scored    "
        + f"{sum(int(r.get('n_unknown_level') or 0) for r in rows)} "
          "(the voxel's model does not know the scan's scanner level)",
        "scans relabelled           "
        + (f"{len(demo)} ({', '.join(f'{d}={v}' for d, v in relabelled.items())})"
           if relabelled else "0"),
        "scans with age clamped     "
        + (f"{n_age} (outside the model's age range by up to "
           f"{float(np.nanmax(age_max)):.1f} years; see z_mat/scans_{marker}.tsv)"
           if n_age else "0"),
    ]
    print(f"[{marker}] Summary\n" + "\n".join(f"  {ln}" for ln in lines), flush=True)


# ---------------------------------------------------------------------------
# QC
# ---------------------------------------------------------------------------


def build_qc(marker, args, demo, n_subj, n_vox, chunks_run,
             n_synth, tally, metrics_df, zscore_path, mode=EXTEND_MODE,
             models_out_dir=None, n_models_saved=0, age_count=None,
             age_max=None, row_stats=None):
    """Run-level QC: one row per statistic, same shape as ComBat's qc_*.tsv.

    The z-score distribution over HC subjects is the number to look at
    first. The extension is fit so that this cohort's controls score ~N(0,1);
    a shifted mean or an SD far from 1 means the covariate mapping, the batch
    mapping or --n-synthesized is wrong, not that the cohort is unusual.
    """
    rows = []

    def add(stat, value):
        rows.append({"marker": marker, "statistic": stat, "value": value})

    add("n_subjects", n_subj)
    add("n_hc", int((demo["hc"] == 1).sum()))
    # The control sample fed to the extension is cross-sectional (see
    # load_and_validate_demographics's "Cross-sectional control sample"
    # block) -- these differ from n_hc above only when some control ID had
    # more than one hc == 1 timepoint and got deduplicated to one scan
    # (hc_one_per_subject: youngest or oldest).
    add("hc_one_per_subject", demo.attrs.get("hc_one_per_subject", ""))
    add("n_hc_rows_input", demo.attrs.get("n_hc_rows_input", ""))
    add("n_hc_rows_used", demo.attrs.get("n_hc_rows_used", ""))
    # Batch levels left out with all their scans -- in fit and extend mode those with
    # too few controls (--min-level-hc), under apply those the store does
    # not know: level -> its control count.
    excluded = demo.attrs.get("excluded_levels") or {}
    add("excluded_levels", ",".join(f"{k}({n})" for k, n in excluded.items()) or "-")
    add("n_voxels_total", n_vox)
    add("n_voxels_modelled", tally["ok"])
    add("n_voxels_skipped_few_hc_or_split", tally["skipped"])
    add("n_voxels_no_ukb_model", tally["no_model"])
    add("n_voxels_errored", tally["error"])
    # Not a failure: a near-singular design at one voxel, which the optimizer
    # retries. Worth watching -- if this approaches n_voxels_modelled, the
    # cohort is too small or too collinear for stable per-voxel fits.
    add("n_voxels_ill_conditioned", tally["ill_conditioned"])
    add("n_chunks_run", len(chunks_run))
    add("mode", mode)
    add("n_synthesized", "-" if mode == FIT_MODE
        else "full" if n_synth is None else n_synth)
    add("combat_input", "yes" if args.combat else "no")
    add("cv", f"{args.cv} folds" if args.cv else "no")
    if args.cv:
        # Voxels fitted and scored, but without the out-of-sample pass.
        status = (metrics_df["cv_status"] if "cv_status" in metrics_df.columns
                  else pd.Series(dtype=str))
        add("n_voxels_cv_no_split", int((status == "no_split").sum()))
        add("n_voxels_cv_unknown_level", int((status == "unknown_level").sum()))
        add("n_voxels_cv_fit_failed", int((status == "fit_failed").sum()))
    if mode in FITTING_MODES:
        # "extended" in the names for both modes: n03 and older tables read them.
        add("n_extended_models_saved", n_models_saved)
        add("extended_models_dir", models_out_dir or "-")
    if mode == APPLY_MODE:
        # The levels every row was relabelled onto, if any; see
        # relabel_unknown_batch.
        relabelled = demo.attrs.get("relabelled") or {}
        add("relabelled_to", ",".join(f"{d}={v}" for d, v in relabelled.items()) or "-")

    # Covariate support. Age is clamped at predict time to the union of the
    # model's own range and the control sample's -- rows in the control sample
    # are exempt, so a non-zero count here is entirely subjects the fitted
    # model had no basis to score. Per-subject detail in
    # z_mat/scans_<marker>.tsv.
    add("age_min_cohort", float(demo["Age"].min()))
    add("age_max_cohort", float(demo["Age"].max()))
    if age_count is not None:
        add("n_subjects_age_clamped", int((age_count > 0).sum()))
        add("n_obs_age_clamped", int(age_count.sum()))
        denom = float(tally["ok"]) * n_subj
        add("pct_obs_age_clamped",
            round(100.0 * age_count.sum() / denom, 4) if denom else "NA")
    if age_max is not None and len(age_max):
        add("max_age_excess_years", float(np.max(age_max)))
    if "mad_source" in metrics_df.columns and len(metrics_df):
        # "all_rows" only happens where a voxel had no controls at all, which
        # the extend mode's min_hc gate makes impossible -- so anything other
        # than control_sample here in extend mode is a bug.
        add("mad_source", ",".join(sorted(set(metrics_df["mad_source"].dropna()))))
    if "n_unknown_level" in metrics_df.columns and len(metrics_df):
        # Rows left NaN at a voxel because its model does not know their
        # batch level (see known_level_mask): in extend mode, a scanner whose
        # controls are all missing at that voxel.
        n_unknown = metrics_df["n_unknown_level"].fillna(0)
        add("n_voxels_with_unknown_level_rows", int((n_unknown > 0).sum()))
        add("n_obs_unknown_level", int(n_unknown.sum()))
    if "n_age_clamped" in metrics_df.columns and len(metrics_df):
        add("n_voxels_with_age_clamping",
            int((metrics_df["n_age_clamped"].fillna(0) > 0).sum()))
    add("scanner_levels", ",".join(sorted(set(demo["Scanner"]))))
    add("sequence_levels", ",".join(sorted(set(demo["Sequence"]))))

    hc_mask = (demo["hc"] == 1).to_numpy()
    z_hc_mean = z_hc_sd = z_all_mean = z_all_sd = np.nan
    row_stats = row_stats or {}
    z_row_stats = row_stats.get("zscore")
    if z_row_stats is not None or os.path.exists(zscore_path):
        if z_row_stats is not None:
            # Each scan's mean, SD and count, from the process that wrote the
            # matrix (n01_matrix_io.block_row_stats).
            arr = z_row_stats
        else:
            # Streamed one row group at a time: this file is n_subj x 304,327.
            sums = []
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")  # all-NaN rows -> nan, as intended
                for block in iter_row_blocks(zscore_path):
                    sums.append(np.column_stack((np.nanmean(block, axis=1),
                                                 np.nanstd(block, axis=1),
                                                 np.sum(~np.isnan(block), axis=1))))
            arr = np.vstack(sums) if sums else np.empty((0, 3))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            z_all_mean = float(np.nanmean(arr[:, 0]))
            z_all_sd = float(np.nanmean(arr[:, 1]))
            if hc_mask.any():
                z_hc_mean = float(np.nanmean(arr[hc_mask, 0]))
                z_hc_sd = float(np.nanmean(arr[hc_mask, 1]))
        add("z_mean_per_subject_all", z_all_mean)
        add("z_sd_per_subject_all", z_all_sd)
        add("z_mean_per_subject_hc", z_hc_mean)
        add("z_sd_per_subject_hc", z_hc_sd)
    # Under --cv: the same for the controls' out-of-fold z (zscoreOOF), which
    # is what their volumes show. In-sample z is too narrow; these are not.
    if row_stats.get(OOF_METRIC) is not None and hc_mask.any():
        oof = row_stats[OOF_METRIC]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            add("z_mean_per_subject_hc_oof", float(np.nanmean(oof[hc_mask, 0])))
            add("z_sd_per_subject_hc_oof", float(np.nanmean(oof[hc_mask, 1])))

    # _insample under --mode extend (these rows trained the extension),
    # _hc under --mode apply (nothing was fit on them, so the same numbers
    # are honestly out-of-sample). Different quantities, different names.
    stat_suffix = "_insample" if mode in FITTING_MODES else "_hc"
    for stat in ("EXPV", "Rho", "R2", "MSLL", "SMSE", "RMSE",
                 "ShapiroW", "Skewness", "Kurtosis"):
        col = f"{stat}{stat_suffix}"
        if col in metrics_df.columns:
            vals = metrics_df[col].dropna()
            if len(vals):
                add(f"{stat}{stat_suffix}_mean", float(vals.mean()))
                add(f"{stat}{stat_suffix}_median", float(vals.median()))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def build_argparser():
    p = argparse.ArgumentParser(
        description="Fit normative models on a cohort's healthy controls (from "
                    "scratch, or by extending the UKB priors) and predict "
                    "z-scores for everyone."
    )
    p.add_argument("--marker", required=True)
    p.add_argument("--demographics", required=True)
    p.add_argument("--mode", choices=MODES, default=EXTEND_MODE,
                   help="fit: fit new models on this cohort's controls alone, "
                        "with the UKB training's design and no priors; save "
                        "them, predict everyone. extend: fit this cohort's "
                        "controls onto the UKB prior, save the fitted models, "
                        "predict everyone (default). apply: predict with "
                        "the models of --models-dir (the priors, or a fit or "
                        "extend run's), no fitting; a scanner or sequence "
                        "the store does not know is relabelled onto its most "
                        "common one when the store knows none of the "
                        "cohort's.")
    p.add_argument("--models-out-dir", default=None,
                   help="where --mode extend and --mode fit write the fitted models "
                        "(Models_n<MARKER>.zarr, an nmzarr store). Default "
                        "<results-dir>/extended_models.")
    p.add_argument("--combat", action="store_true",
                   help="model the ComBat-harmonized matrix (--input-matrix and "
                        "--input-ids: step 3's matrices/<marker>_combat.parquet and "
                        "ids_<marker>_combat.txt) and take Scanner from the 'batch' "
                        "column with Sequence=UKB; otherwise read <marker>.parquet "
                        "from --matrices-dir and require 'scanner'/'sequence' columns")
    p.add_argument("--matrices-dir", required=True,
                   help="step 2's matrices/: <marker>.parquet and the SynthSeg tissue "
                        "matrices probCSF/probWM.parquet, each with its ids_*.txt")
    p.add_argument("--models-dir", default=None,
                   help="the model store: a .zarr folder (the priors, every "
                        "marker), or a folder with Models_n<MARKER>.zarr in it "
                        "(an extend or fit run's --models-out-dir). Required "
                        "except under --mode fit, which reads no models.")
    p.add_argument("--mask", default=os.environ.get("NM_MASK_2MM_DIL2"),
                   help="--mode fit: the mask the voxel index was built on, for "
                        "the new store's grid (default NM_MASK_2MM_DIL2)")
    p.add_argument("--voxel-index", default=os.environ.get("NM_MASK_2MM_VOXEL_INDEX"),
                   help="--mode fit: the voxel-index table of the matrices "
                        "(default NM_MASK_2MM_VOXEL_INDEX)")
    p.add_argument("--results-dir", required=True)
    p.add_argument("--input-matrix", default=None,
                   help="the marker matrix to model, in place of "
                        "<matrices-dir>/<marker>.parquet; with --combat, step 3's "
                        "matrices/<marker>_combat.parquet")
    p.add_argument("--input-ids", default=None,
                   help="the ids file that goes with --input-matrix")
    p.add_argument("--n-synthesized", default=None,
                   help="integer, or 'full' for PCNtoolkit's default (the whole "
                        "UKB training set). Default: max(n_HC, --n-synth-min).")
    p.add_argument("--n-synth-min", type=int, default=100)
    p.add_argument("--cv", nargs="?", type=int, const=5, default=0, metavar="K",
                   help="also run a K-fold out-of-sample pass over the controls "
                        "(zscoreCV + *_cv_mean/*_cv_median/*_cv_sd metrics); K defaults to 5. "
                        "Fits K+1 models per voxel.")
    p.add_argument("--seed", type=int, default=123)
    p.add_argument("--min-hc", type=int, default=25)
    p.add_argument("--min-level-hc", type=int, default=5,
                   help="--mode fit or extend without --combat: a scanner or sequence "
                        "level with fewer controls than this is left out, with "
                        "all its scans (default 5)")
    p.add_argument("--hc-one-per-subject", choices=HC_ONE_PER_SUBJECT,
                   default=HC_ONE_PER_SUBJECT[0],
                   help="which adaptation scan per id fits the model when a "
                        "control has several (default: youngest)")
    p.add_argument("--chunk", type=int, action="append", default=None,
                   help="repeatable: run only these blocks of --chunk-size voxels; "
                        "default: every voxel")
    p.add_argument("--chunk-size", type=int, default=10000,
                   help="voxels per --chunk (default 10000)")
    p.add_argument("--n-jobs", type=int, default=None)
    p.add_argument("--per-voxel", action="store_true",
                   help="--mode apply: score voxel by voxel through PCNtoolkit's "
                        "objects instead of the vectorised kernel (for checking)")
    p.add_argument("--voxels-per-task", type=int, default=25,
                   help="voxels per joblib task; amortizes per-task pickling")
    p.add_argument("--tmp-dir", default=None,
                   help="where the run's scratch folder goes (about 8 MB per scan: "
                        "input copies, outputs before they are written). Default: "
                        "NM_TMPDIR_ROOT, else TMPDIR, else /tmp")
    p.add_argument("--force", action="store_true")
    return p


def main(argv=None):
    warnings.filterwarnings("ignore", message=".*empty slice.*")
    warnings.filterwarnings("ignore", message=".*Degrees of freedom.*")

    args = build_argparser().parse_args(argv)

    marker = args.marker
    mode = args.mode
    suffix = "_combat" if args.combat else ""
    input_matrix = args.input_matrix or os.path.join(args.matrices_dir, f"{marker}{suffix}.parquet")
    input_ids = args.input_ids or os.path.join(args.matrices_dir, f"ids_{marker}{suffix}.txt")

    models_out_dir = args.models_out_dir or os.path.join(args.results_dir,
                                                         "extended_models")
    # Flags that only mean anything where something is fit. Refused rather
    # than ignored: a run that silently drops --cv has produced a different
    # analysis from the one that was asked for.
    if args.cv and args.cv < 2:
        raise SystemExit(f"Error: --cv needs at least 2 folds; got {args.cv}.")
    if mode == APPLY_MODE:
        if args.cv:
            raise SystemExit(
                f"Error: --cv cross-validates the extension, and --mode {mode} "
                "does not fit one. Drop --cv, or use --mode extend."
            )
        models_out_dir = None
    if mode != EXTEND_MODE and args.n_synthesized is not None:
        raise SystemExit(
            f"Error: --n-synthesized sets how many UKB points the extension "
            f"merges in, and --mode {mode} does not extend. Drop it, or use "
            "--mode extend."
        )
    if mode == FIT_MODE:
        if not (args.mask and args.voxel_index):
            raise SystemExit("Error: --mode fit needs --mask and --voxel-index (default "
                             "NM_MASK_2MM_DIL2 and NM_MASK_2MM_VOXEL_INDEX) for the "
                             "new store's grid.")
    elif not args.models_dir:
        raise SystemExit(f"Error: --mode {mode} needs --models-dir.")
    if mode in FITTING_MODES:
        require_pcntoolkit()

    z_dir = os.path.join(args.results_dir, "z_mat")
    zscore_path = os.path.join(z_dir, f"zscore_{marker}.parquet")
    if os.path.exists(zscore_path) and not args.force:
        print(f"[{marker}] {zscore_path} already exists, skipping (use --force to rebuild)")
        return 0

    if not os.path.exists(input_matrix):
        hint = ""
        if args.combat:
            hint = (f"\n  Looked for the ComBat output in {os.path.dirname(input_matrix) or '.'}. "
                    "Pass step 3's output folder with --combat-dir, or run "
                    "bin/nm_3_combat.sh on this build first.")
            legacy = os.path.join(args.matrices_dir, f"{marker}_combat.parquet")
            if os.path.exists(legacy):
                hint += (f"\n  {legacy} is there, from an older layout that kept the "
                         "ComBat output in the matrix build: move each <marker>_combat.parquet "
                         "and ids_<marker>_combat.txt into the ComBat output folder's "
                         "matrices/, or rerun step 3.")
            elif os.path.exists(os.path.join(args.matrices_dir, f"{marker}.parquet")):
                hint += f"\n  The un-harmonized {marker}.parquet is present: drop --combat to model it."
        try:
            require_parquet(input_matrix, "combat" if args.combat else "matrices")
        except FileNotFoundError as e:
            raise SystemExit(f"Error: {e}{hint}")

    metrics = list(OUTPUT_METRICS) + ([CV_METRIC, OOF_METRIC] if args.cv else [])
    n_jobs = args.n_jobs or max(1, (os.cpu_count() or 2) - 2)
    tmp_root = (args.tmp_dir or os.environ.get("NM_TMPDIR_ROOT")
                or tempfile.gettempdir())

    print(f"[{marker}] Loading ids {input_ids}")
    ids_all = load_ids(input_ids)

    # Incomplete scans (step 1 unfinished, or no map for this marker or a
    # tissue covariate) are left out: not fit, not scored, not written.
    try:
        incomplete = incomplete_scans(args.matrices_dir, [marker, *TISSUE_COVARIATES])
    except (FileNotFoundError, ValueError) as e:
        raise SystemExit(f"Error: {e}\n  Build the matrices with bin/nm_2_matrices.sh.")
    keys = list(zip(ids_all["id"], ids_all["timepoint"]))
    left_out = [(k, incomplete[k]) for k in keys if k in incomplete]
    if left_out:
        print(f"[{marker}] Left out {len(left_out)} incomplete scan(s): "
              + "; ".join(f"{i} {t} ({why})" for (i, t), why in left_out[:10])
              + (" ..." if len(left_out) > 10 else ""))
    keep_rows = np.array([i for i, k in enumerate(keys) if k not in incomplete], dtype=np.int64)
    ids_df = ids_all.iloc[keep_rows].reset_index(drop=True)

    print(f"[{marker}] Loading + validating demographics {args.demographics}")
    demo = load_and_validate_demographics(args.demographics, ids_df, args.combat,
                                          marker=marker,
                                          require_hc=(mode in FITTING_MODES),
                                          hc_one_per_subject=args.hc_one_per_subject,
                                          list_ignored=(mode in FITTING_MODES))
    if mode == APPLY_MODE:
        # Before anything reads Scanner/Sequence. See relabel_unknown_batch.
        store_known, store_counts = store_levels(args.models_dir, marker)
        demo = relabel_unknown_batch(demo, store_known, store_counts)
        relabelled = demo.attrs["relabelled"]
        if relabelled:
            print(f"[{marker}] The store knows none of the cohort's "
                  f"{' or '.join(relabelled)} levels; every scan is relabelled "
                  + ", ".join(f"{d}={v}" for d, v in relabelled.items())
                  + " (the store's most common).", flush=True)
            if not args.combat:
                print(f"WARNING: [{marker}] the scans were relabelled onto the store's "
                      f"levels without --combat. Any offset between this cohort's "
                      f"site and that level will be read as a deviation; harmonize "
                      f"to the store's cohort first (step 3).", file=sys.stderr)

    # Batch levels too small to fit an offset: not fit, not scored, not
    # written, like the incomplete scans above. Only fit and extend fit
    # offsets, and under --combat there is one level by construction.
    small_levels = {}
    level_keep = None
    if mode in FITTING_MODES and not args.combat:
        level_keep, small_levels = small_batch_levels(demo, args.min_level_hc)
        if small_levels:
            print(f"[{marker}] Left out batch level(s) with fewer than "
                  f"{args.min_level_hc} controls (--min-level-hc): {small_levels}; "
                  f"{int((~level_keep).sum())} scan(s) are not fit, scored or written.")
    elif mode == APPLY_MODE:
        # The store's models know only the levels they were fit with. Scans
        # from any other level (left out by --min-level-hc, or new, where
        # some of the cohort's levels are known) cannot be scored, so they
        # leave the run the same way.
        level_keep, small_levels = unknown_level_rows(demo, store_known)
        if small_levels:
            print(f"[{marker}] Left out batch level(s) the store does not know: "
                  f"{small_levels}; {int((~level_keep).sum())} scan(s) are not "
                  "scored or written.")
    if small_levels:
        keep_rows = keep_rows[level_keep]
        ids_df = ids_df[level_keep].reset_index(drop=True)
        attrs = dict(demo.attrs)
        demo = demo[level_keep].reset_index(drop=True)
        demo.attrs.update(attrs)
        if mode in FITTING_MODES and int((demo["hc"] == 1).sum()) == 0:
            raise SystemExit(
                f"Error: every scanner/sequence level has fewer than "
                f"{args.min_level_hc} controls (--min-level-hc); nothing is left to fit."
            )
        if demo.empty:
            raise SystemExit(f"Error: no scan has a batch level the models know; "
                             f"left out: {small_levels}")
    demo.attrs["excluded_levels"] = small_levels
    if mode in FITTING_MODES and models_out_dir:
        write_extended_levels(models_out_dir, marker, demo)

    # The tissue matrices: present, and their rows in the marker matrix's
    # order (separate files with their own ids files; they usually match row
    # for row, but nothing enforces that).
    jobs = {"marker": (input_matrix, keep_rows)}
    for stub in TISSUE_COVARIATES:
        path = os.path.join(args.matrices_dir, f"{stub}.parquet")
        try:
            require_parquet(path, "matrices")
        except FileNotFoundError as e:
            raise SystemExit(
                f"Error: {stub} {e}\n"
                "  Built by bin/nm_2_matrices.sh (stage m03, matrices/) and "
                "required here: SynthSeg probCSF and probWM are model covariates."
            )
        idx = ids_row_index(load_ids(os.path.join(args.matrices_dir, f"ids_{stub}.txt")),
                            ids_df, stub)
        jobs[stub] = (path, idx)

    # Scratch: the input matrices as memory maps, the store rows, the
    # workers' task files. One folder, removed at the end.
    os.makedirs(tmp_root, exist_ok=True)
    scratch = tempfile.mkdtemp(prefix=f"nm_n01_{marker}_", dir=tmp_root)
    pool = matrix_io_pool()
    writer = None
    t0 = time.perf_counter()
    try:
        print(f"[{marker}] Loading {input_matrix} and the tissue matrices", flush=True)
        mats = read_matrices(pool, jobs, scratch)
        micro, prob_csf, prob_wm = mats["marker"], mats["probCSF"], mats["probWM"]
        n_subj, n_vox = micro.shape
        print(f"[{marker}] Matrix: {n_subj} subjects x {n_vox} voxels "
              f"({time.perf_counter() - t0:.1f}s)", flush=True)
        if n_subj != len(demo):
            raise SystemExit(
                f"Error: matrix has {n_subj} rows but demographics has {len(demo)} after "
                "validation -- should be impossible given the key checks; aborting."
            )
        for stub, arr in (("probCSF", prob_csf), ("probWM", prob_wm)):
            if arr.shape[1] != n_vox:
                raise SystemExit(
                    f"Error: {stub} matrix has {arr.shape[1]} columns but the marker "
                    f"matrix has {n_vox} -- they must be built over the same voxel index."
                )

        if mode == FIT_MODE:
            store = prior_root = group = None
        else:
            store, prior_root, group = open_model_store(args.models_dir, marker, n_vox)
        # --mode apply scores with the vectorised kernel when the store holds
        # the design it implements; otherwise voxel by voxel, through
        # PCNtoolkit's objects (the same z, much more slowly).
        kernel = False
        if mode == APPLY_MODE:
            problems = n01_apply_kernel.design_problems(dict(group.attrs))
            kernel = not problems and not args.per_voxel
            if not kernel:
                require_pcntoolkit()
                if problems:
                    print(f"[{marker}] The store's model design is not the one the apply "
                          f"kernel implements ({'; '.join(problems)}); scoring voxel by "
                          "voxel.", flush=True)
        chunks_run, ranges = select_voxels(n_vox, args.chunk_size, args.chunk)

        n_hc = int((demo["hc"] == 1).sum())
        n_synth = (resolve_n_synthesized(args.n_synthesized, n_hc, args.n_synth_min)
                   if mode == EXTEND_MODE else None)
        synth_text = ("-" if mode != EXTEND_MODE
                      else "full" if n_synth is None else n_synth)
        if mode == APPLY_MODE:
            print(f"[{marker}] Scoring {n_subj} scan(s) against {store}; "
                  f"{len(chunks_run)} chunk(s), n_jobs={n_jobs}", flush=True)
        else:
            print(f"[{marker}] HC rows: {n_hc}/{n_subj}; "
                  f"n_synthesized={synth_text}; "
                  f"Scanner levels: {sorted(set(demo['Scanner']))}; "
                  f"Sequence levels: {sorted(set(demo['Sequence']))}")
            print(f"[{marker}] Models: {store or 'fitted from scratch (n01_design)'}; "
                  f"{len(chunks_run)} chunk(s), n_jobs={n_jobs}, "
                  f"cv={f'{args.cv} folds' if args.cv else 'off'}", flush=True)

        if mode == EXTEND_MODE and models_out_dir:
            import n01_store

            writer = n01_store.ExtendedStore(
                model_store_path(models_out_dir, marker), marker,
                n01_store.prior_base(prior_root, group),
                cohort_level_columns(demo), ranges,
                provenance={"prior_store": os.path.abspath(store),
                            "prior_family": prior_root.attrs.get("family"),
                            "n_scans": int(n_subj), "n_controls": n_hc,
                            "n_synthesized": n_synth, "min_hc": args.min_hc,
                            "seed": args.seed})
        elif mode == FIT_MODE and models_out_dir:
            import n01_store

            levels = cohort_level_columns(demo)
            base = n01_store.design_base(args.mask, args.voxel_index,
                                         ["Age", *TISSUE_COVARIATES],
                                         probe_model(demo), levels)
            if base["n_vox"] != n_vox:
                raise SystemExit(f"Error: {args.voxel_index} has {base['n_vox']} voxels; "
                                 f"the matrix has {n_vox} columns. They must be the same "
                                 "voxel index.")
            writer = n01_store.ExtendedStore(
                model_store_path(models_out_dir, marker), marker, base, levels, ranges,
                provenance={"design": "n01_design (the UKB SynthSeg training design)",
                            "n_scans": int(n_subj), "n_controls": n_hc,
                            "min_hc": args.min_hc, "seed": args.seed},
                family="fitted")
        ctx_path = os.path.join(scratch, "context.pkl")
        with open(ctx_path, "wb") as f:
            if kernel:
                context = n01_apply_kernel.cohort_context(demo, dict(group.attrs),
                                                          BATCH_EFFECTS)
            else:
                context = {"demo": demo,
                           "fam_attrs": dict(group.attrs) if group is not None else None,
                           "layout": writer.layout() if writer is not None else None}
            pickle.dump(context, f, protocol=pickle.HIGHEST_PROTOCOL)

        all_rows, total, age_count, age_max, n_models_saved, task_files = run_voxels(
            marker, ranges, group, demo, micro, prob_csf, prob_wm, scratch, ctx_path,
            metrics, n_synth, args.min_hc, bool(args.cv), args.cv, args.seed, n_jobs,
            args.voxels_per_task, mode, writer, kernel=(store, marker) if kernel else None,
        )

        t_write = time.perf_counter()
        if not args.cv:
            # A --cv matrix left by an earlier run does not belong to these
            # z-scores; n02 would make the volumes from it.
            for m in (CV_METRIC, OOF_METRIC):
                stale = os.path.join(z_dir, f"{m}_{marker}.parquet")
                if os.path.exists(stale):
                    os.remove(stale)
                    print(f"[{marker}] Removed {stale} from an earlier --cv run", flush=True)
        _paths, row_stats = write_outputs(pool, task_files, metrics, marker, n_subj,
                                          n_vox, z_dir)
        print(f"[{marker}] Wrote {', '.join(f'{m}_{marker}.parquet' for m in metrics)} "
              f"to {z_dir} ({time.perf_counter() - t_write:.1f}s)", flush=True)
        if writer is not None:
            n_models_saved = writer.finish()
            print(f"[{marker}] {n_models_saved} model(s) -> {writer.path}",
                  flush=True)
            writer = None
    finally:
        if writer is not None:
            writer.abort()
        pool.shutdown(wait=True, cancel_futures=True)
        shutil.rmtree(scratch, ignore_errors=True)

    ids_df.to_csv(os.path.join(z_dir, f"ids_{marker}.txt"), sep="\t",
                  header=False, index=False)

    # One row per scan, in the z-matrices' row order: which scans fitted the
    # extension (hc, after n01's own selection: qc, one scan per control id,
    # batch levels kept), their batch levels, and Age clamping. Age clamping
    # is here rather than in the z-matrices because Age does not vary by
    # voxel: a 304,327-column matrix would repeat one number per row (~1 GB
    # per marker). n_voxels_age_clamped varies because the support range is
    # per voxel -- the union with whatever controls that voxel actually had.
    # n03_qc_figures.py reads hc and Scanner from here.
    scans = pd.DataFrame({
        "id": demo["id"].to_numpy(),
        "timepoint": demo["timepoint"].to_numpy(),
        "hc": demo["hc"].astype(int).to_numpy(),
        "Scanner": demo["Scanner"].to_numpy(),
        "Sequence": demo["Sequence"].to_numpy(),
        "Age": demo["Age"].to_numpy(),
        "n_voxels_age_clamped": age_count,
        "max_age_excess_years": age_max,
    })
    scans.to_csv(os.path.join(z_dir, f"scans_{marker}.tsv"), sep="\t", index=False,
                 na_rep="NA")
    legacy = os.path.join(z_dir, f"age_clamp_{marker}.tsv")
    if os.path.exists(legacy):
        # Its columns are now part of scans_<marker>.tsv.
        os.remove(legacy)

    metrics_dir = os.path.join(args.results_dir, "models_metrics")
    metrics_path = os.path.join(metrics_dir, f"metrics_{marker}.tsv")
    qc_dir = os.path.join(args.results_dir, "qc", "normative")
    qc_path = os.path.join(qc_dir, f"stats_{marker}.tsv")
    if mode == APPLY_MODE:
        # Nothing was fitted: no fit metrics and no QC report. Those from an
        # earlier fit or extend run in this folder describe other z-scores.
        stale = [metrics_path, qc_path] + [
            os.path.join(qc_dir, f"{k}_{marker}.{e}")
            for k, e in (("flags", "tsv"), ("metrics", "png"), ("clamping", "png"),
                         ("calibration", "png"), ("coverage", "png"))]
        for f in stale:
            if os.path.exists(f):
                os.remove(f)
                print(f"[{marker}] Removed {f} from an earlier fit or extend run")
        for d in (metrics_dir, qc_dir, os.path.dirname(qc_dir)):
            if os.path.isdir(d) and not os.listdir(d):
                os.rmdir(d)
        print_apply_summary(marker, demo, total, age_count, age_max, all_rows)
        print(f"[{marker}] Done in {time.perf_counter() - t0:.1f}s: {zscore_path}")
        return 0

    metrics_df = pd.DataFrame(all_rows).sort_values("vox") if all_rows else pd.DataFrame()
    os.makedirs(metrics_dir, exist_ok=True)
    metrics_df.to_csv(metrics_path, sep="\t", index=False, na_rep="NA")

    qc = build_qc(marker, args, demo, n_subj, n_vox, chunks_run,
                  n_synth, total, metrics_df, zscore_path,
                  mode=mode, models_out_dir=models_out_dir,
                  n_models_saved=n_models_saved, age_count=age_count,
                  age_max=age_max, row_stats=row_stats)
    os.makedirs(qc_dir, exist_ok=True)
    qc.to_csv(qc_path, sep="\t", index=False, na_rep="NA")

    print(f"[{marker}] QC report: {qc_path}")
    # Console output is a trimmed view of the same rows written to
    # qc_path, not a separate computation: medians only for the per-metric
    # rows (means are pulled toward zero by a handful of degenerate voxel
    # fits and read as far worse than the typical voxel -- see the README's
    # "Usage: normative model transfer" section), and no
    # n_voxels_ill_conditioned (it's a per-chunk count already visible in
    # run_chunk's progress lines above, not a run-level summary number).
    # Both are still written to qc_path in full.
    console_qc = qc[
        (qc["statistic"] != "n_voxels_ill_conditioned")
        & (~qc["statistic"].str.endswith("_insample_mean"))
        & (~qc["statistic"].str.endswith("_hc_mean"))
    ]
    print(console_qc.to_string(index=False))
    print(f"[{marker}] Done in {time.perf_counter() - t0:.1f}s: "
          f"{zscore_path}, {metrics_path}, {qc_path}")
    if n_models_saved:
        print(f"[{marker}] {n_models_saved} model(s) under "
              f"{models_out_dir} -- rerun with --mode apply "
              f"--models-dir {models_out_dir} to score against them.")
    return 0


if __name__ == "__main__":
    # Run main() from this file imported as a module, not from __main__:
    # joblib's workers then import _worker_batch by name and keep its
    # per-process cache (_CONTEXT) from task to task. Functions defined in
    # __main__ would be pickled, cache and all, into every task.
    import n01_transfer_models

    sys.exit(n01_transfer_models.main())
