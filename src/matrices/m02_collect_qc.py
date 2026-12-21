#!/usr/bin/env python
"""m02_collect_qc.py — gather every session's step-0/step-1 quality checks
into cohort tables and a session x check heatmap.

Usage:
  python m02_collect_qc.py <manifest.tsv> --output-dir DIR

Called by bin/nm_2_matrices.sh right after the manifest, before any matrix
is built, so the report exists even if a build fails. The matrices keep
every session; the report is for excluding sessions later, at analysis time
(docs/howto/qc-review.md). manifest.tsv: headerless, tab-separated (id,
timepoint, subject_dir).

Reads, per manifest row, subject_dir/qc/anat/checks.tsv (step 1, expected for
every row) and subject_dir/qc/dwi/checks.tsv (step 0, if the session ran it
under the same output root). docs/reference/quality-checks.md lists the
checks and the status vocabulary.

Writes DIR/qc/:
  qc_checks.tsv   long: one row per (session, check): id, timepoint,
                  pipeline, stage, check, status, value, threshold, message
  qc_summary.tsv  wide: one row per manifest row, in manifest order: id,
                  timepoint, n_flags, n_fail, n_warn, n_unknown, anat_run,
                  then one status column per check (<stage>.<check>); empty
                  where the session has no such row
  qc_heatmap.png  the wide table as a heatmap, most severe sessions first
                  (FAILs and unfinished runs, then the number of flags),
                  checks in facets (FACETS, CHECKS below), each labelled
                  with a short name and its threshold. Cohorts of more than SHOW_ALL_MAX sessions show only
                  the flagged ones.

anat_run says whether step 1 finished: "finished" (logs/.state/done_a06
exists), INCOMPLETE (a QC record, but step 1 stopped before a06; the
manifest still lists the session once a05 has written probCSF) or MISSING
(no anat QC record at all).

A flag is a WARN, FAIL or UNKNOWN check, or an anat_run that is not
"finished". PASS, SKIP and an absent check are not flags: an absent check is
expected, e.g. no DWI checks for a --t1-only session, and an absent check
of an unfinished run is covered by its anat_run flag.
"""

import argparse
import csv
import os
import re
import sys
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

PIPELINES = ("anat", "dwi")
FLAG_STATUSES = ("FAIL", "WARN", "UNKNOWN")

# Cohorts up to this size show every session in the heatmap; larger ones
# show only the flagged sessions (the TSVs always hold every session).
SHOW_ALL_MAX = 100

# Heatmap cells: (status, fill, glyph, legend label). Status colours are
# the reserved status steps of the dataviz palette; PASS is a light tint of
# "good" so that the flags stand out of a mostly passing cohort. A glyph
# marks every flag, so state is never carried by colour alone.
CELLS = [
    ("", "#ffffff", "", "not recorded"),
    ("SKIP", "#c2c2c2", "", "SKIP"),
    ("PASS", "#c2e8c8", "", "PASS"),
    ("WARN", "#fbb315", "W", "WARN"),
    ("UNKNOWN", "#f18a59", "?", "UNKNOWN"),
    ("FAIL", "#dc3c3d", "F", "FAIL"),
    ("INCOMPLETE", "#dc3c3d", "I", "step 1 unfinished"),
    ("MISSING", "#dc3c3d", "M", "no anat QC record"),
]
RUN_FLAGS = ("INCOMPLETE", "MISSING")
CELL_INDEX = {c[0]: i for i, c in enumerate(CELLS)}
INK = "#0b0b0b"

# Heatmap facets, left to right, and each check's facet and short label.
# In a label, {range} / {max} / {min} take the check's recorded threshold
# "[lo, hi]" as "lo-hi" / "<= hi" / ">= lo". A check missing here goes to
# "Other" under its <stage>.<check> name and raw threshold.
FACETS = ["Run", "T1", "Registration", "DWI prep", "DWI markers", "Other"]
CHECKS = {
    "anat_run": ("Run", "step 1 finished"),
    "a01.brain_volume_cc": ("T1", "brain vol. {range} cc"),
    "a01.synthseg_qc_min": ("T1", "SynthSeg QC {min}"),
    "a01.mask_icv_ratio": ("T1", "mask/ICV {range}"),
    "a02.stage": ("Registration", "FA prep. (a02)"),
    "a03.affine_det": ("Registration", "affine det. {range}"),
    "a04.jac_rel_sd": ("Registration", "Jacobian SD {max}"),
    "a05.reg_dice_ukb_template": ("Registration", "template Dice {min}"),
    "d01.b0_present": ("DWI prep", "b0 present"),
    "d01.reverse_grid": ("DWI prep", "reverse b0 grid"),
    "d03.eddy_qc": ("DWI prep", "eddy QC ran"),
    "d03.eddy_mot_abs": ("DWI prep", "abs. motion {max} mm"),
    "d03.eddy_mot_rel": ("DWI prep", "rel. motion {max} mm"),
    "d03.eddy_outliers": ("DWI prep", "outliers {max} %"),
    "d04.dwi_shell_present": ("DWI prep", "DW shell present"),
    "d05.noddi_shell_coverage": ("DWI prep", "NODDI shells"),
    "a05.fa_mean_in_mask": ("DWI markers", "FA mean {range}"),
    "a05.md_mean_in_mask": ("DWI markers", "MD mean {range} mm²/s"),
    "a05.icvf_mean_in_mask": ("DWI markers", "ICVF mean {range}"),
    "a05.isovf_mean_in_mask": ("DWI markers", "ISOVF mean {range}"),
    "a05.od_mean_in_mask": ("DWI markers", "OD mean {range}"),
}


def read_manifest(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) != 3:
                sys.exit(f"{path}: expected 3 tab-separated fields (id, timepoint, dir), got: {line!r}")
            rows.append(fields)
    return rows


def read_checks(path):
    """checks.tsv rows as dicts, or None if the file is absent."""
    if not os.path.exists(path):
        return None
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def collect(rows):
    """Long records, per-session (id, timepoint, status dict, anat_run), the
    ordered list of check columns and each column's threshold strings."""
    long_rows, sessions, columns, thresholds = [], [], [], {}
    for id_, tp, d in rows:
        status = {}
        if os.path.exists(os.path.join(d, "logs", ".state", "done_a06")):
            anat_run = "finished"
        elif os.path.exists(os.path.join(d, "qc", "anat", "checks.tsv")):
            anat_run = "INCOMPLETE"
        else:
            anat_run = "MISSING"
        for pipeline in PIPELINES:
            checks = read_checks(os.path.join(d, "qc", pipeline, "checks.tsv"))
            if checks is None:
                continue
            for c in checks:
                col = f"{c['stage']}.{c['check']}"
                if col not in columns:
                    columns.append(col)
                status[col] = c["status"]
                thresholds.setdefault(col, Counter())[c.get("threshold", "")] += 1
                long_rows.append([id_, tp, pipeline, c["stage"], c["check"], c["status"],
                                  c.get("value", ""), c.get("threshold", ""), c.get("message", "")])
        sessions.append((id_, tp, status, anat_run))
    # Stage order (a01..a06, then d01..d05), first-seen order within a stage
    columns.sort(key=lambda col: (col[0] != "a", col.split(".")[0]))
    return long_rows, sessions, columns, thresholds


def counts(status, anat_run):
    n = {s: sum(v == s for v in status.values()) for s in FLAG_STATUSES}
    n_flags = sum(n.values()) + (anat_run in RUN_FLAGS)
    return n_flags, n


def write_long(path, long_rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "timepoint", "pipeline", "stage", "check", "status",
                    "value", "threshold", "message"])
        w.writerows(long_rows)


def write_wide(path, sessions, columns):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id", "timepoint", "n_flags", "n_fail", "n_warn", "n_unknown",
                    "anat_run"] + columns)
        for id_, tp, status, anat_run in sessions:
            n_flags, n = counts(status, anat_run)
            w.writerow([id_, tp, n_flags, n["FAIL"], n["WARN"], n["UNKNOWN"], anat_run]
                       + [status.get(c, "") for c in columns])


def label_for(col, thresholds):
    """(facet, short label) of a check column, with its most common recorded
    threshold."""
    thr = thresholds.get(col, Counter()).most_common(1)
    thr = thr[0][0] if thr else ""
    if col not in CHECKS:
        return "Other", f"{col} {thr}".strip()
    facet, label = CHECKS[col]
    m = re.fullmatch(r"\[\s*([^,\s]+)\s*,\s*([^\]\s]+)\s*\]", thr)
    lo, hi = m.groups() if m else ("?", "?")
    return facet, label.format(range=f"{lo}–{hi}", max=f"≤ {hi}", min=f"≥ {lo}")


def plot(path, sessions, columns, thresholds):
    def severity(s):
        n_flags, n = counts(s[2], s[3])
        return (-(n["FAIL"] + (s[3] in RUN_FLAGS)), -n_flags, s[0], s[1])

    # Most severe first: FAILs and unfinished runs, then the number of flags
    ranked = sorted(sessions, key=severity)
    flagged = [s for s in ranked if counts(s[2], s[3])[0] > 0]
    n_all = len(sessions)
    shown = ranked if n_all <= SHOW_ALL_MAX else flagged
    if n_all <= SHOW_ALL_MAX:
        title = f"Quality checks: {len(flagged)} of {n_all} sessions flagged"
    else:
        title = (f"Quality checks: the {len(flagged)} flagged sessions of {n_all} "
                 f"(the other {n_all - len(flagged)} have no flag)")
    if not shown:
        fig, ax = plt.subplots(figsize=(6, 1.5))
        ax.axis("off")
        ax.text(0.5, 0.5, f"All {n_all} sessions passed every check", ha="center",
                va="center", color=INK, fontsize=11)
        fig.savefig(path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        return

    # The step-1 run column only when some session did not finish
    show_run = any(s[3] in RUN_FLAGS for s in sessions)
    cols = (["anat_run"] if show_run else []) + columns
    by_facet = {f: [] for f in FACETS}
    for c in cols:
        facet, label = label_for(c, thresholds)
        by_facet[facet].append((c, label))
    facets = [(f, by_facet[f]) for f in FACETS if by_facet[f]]

    def cell(s, c):
        if c == "anat_run":
            return CELL_INDEX[s[3] if s[3] in RUN_FLAGS else "PASS"]
        return CELL_INDEX[s[2].get(c, "")]

    size = 0.24  # inches per cell
    n_cols = sum(len(f[1]) for f in facets)
    fig_w = 2.4 + size * n_cols + 0.25 * len(facets)
    fig_h = 2.8 + size * len(shown)
    fig, axes = plt.subplots(1, len(facets), figsize=(fig_w, fig_h), sharey=True, squeeze=False,
                             gridspec_kw={"width_ratios": [len(f[1]) for f in facets],
                                          "wspace": 0.25 / size / max(1, n_cols / len(facets))})
    cmap = ListedColormap([c[1] for c in CELLS])
    for ax, (facet, checks) in zip(axes[0], facets):
        grid = [[cell(s, c) for c, _ in checks] for s in shown]
        ax.pcolormesh(grid, cmap=cmap, vmin=-0.5, vmax=len(CELLS) - 0.5,
                      edgecolors="#ffffff", linewidth=1.0)
        for r, row in enumerate(grid):
            for c, k in enumerate(row):
                glyph = CELLS[k][2]
                if glyph:
                    ink = INK if CELLS[k][0] in ("WARN", "UNKNOWN") else "#ffffff"
                    ax.text(c + 0.5, r + 0.5, glyph, ha="center", va="center",
                            fontsize=6.5, color=ink, fontweight="bold")
        ax.set_aspect("equal")
        ax.set_xticks([i + 0.5 for i in range(len(checks))])
        # Ticks on top: anchor each label's start at its column
        ax.set_xticklabels([label for _, label in checks], rotation=60, ha="left",
                           rotation_mode="anchor", fontsize=7, color=INK)
        ax.xaxis.tick_top()
        ax.tick_params(length=0)
        for side in ax.spines.values():
            side.set_visible(False)
        ax.set_xlabel(facet, fontsize=8, color=INK, fontweight="bold", labelpad=4)
    first = axes[0][0]
    first.set_yticks([i + 0.5 for i in range(len(shown))])
    first.set_yticklabels([f"{s[0]} {s[1]}" for s in shown], fontsize=7, color=INK)
    first.invert_yaxis()
    # Title above the highest column label, legend under the facet names:
    # the equal aspect shrinks the axes, so place both from measured extents.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    to_fig = fig.transFigure.inverted()
    boxes = [ax.get_tightbbox(renderer).transformed(to_fig) for ax in axes[0]]
    top, bottom = max(b.y1 for b in boxes), min(b.y0 for b in boxes)
    left = first.get_tightbbox(renderer).transformed(to_fig).x0
    gap = 0.12 / fig_h  # inches -> figure fraction
    fig.text(left, top + gap, title, fontsize=10, color=INK, ha="left", va="bottom")
    legend = [Patch(facecolor=c[1], edgecolor="#c2c2c2", label=f"{c[3]} ({c[2]})" if c[2] else c[3])
              for c in CELLS]
    fig.legend(handles=legend, loc="upper left", bbox_to_anchor=(left, bottom - gap), ncol=4,
               fontsize=7, frameon=False, borderaxespad=0)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("manifest")
    p.add_argument("--output-dir", required=True)
    args = p.parse_args()

    rows = read_manifest(args.manifest)
    if not rows:
        sys.exit(f"{args.manifest}: no rows")
    qc_dir = os.path.join(args.output_dir, "qc")
    os.makedirs(qc_dir, exist_ok=True)

    long_rows, sessions, columns, thresholds = collect(rows)
    write_long(os.path.join(qc_dir, "qc_checks.tsv"), long_rows)
    write_wide(os.path.join(qc_dir, "qc_summary.tsv"), sessions, columns)
    plot(os.path.join(qc_dir, "qc_heatmap.png"), sessions, columns, thresholds)

    n_run = {r: sum(s[3] == r for s in sessions) for r in RUN_FLAGS}
    n_flagged = sum(counts(s[2], s[3])[0] > 0 for s in sessions)
    print(f"{len(sessions)} sessions, {len(columns)} checks: {n_flagged} flagged; "
          f"step 1 unfinished: {n_run['INCOMPLETE']}, no anat QC record: {n_run['MISSING']} "
          f"-> {qc_dir}")


if __name__ == "__main__":
    main()
