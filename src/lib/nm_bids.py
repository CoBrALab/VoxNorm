#!/usr/bin/env python3
"""nm_bids.py — the one place nm_pipeline's BIDS input rules live.

Called by src/lib/lib_bids.sh (stages 0 and 1) and by
src/matrices/list_inputs.sh (the input lister), so the
pipeline and the lister can never disagree about what a session contains.
Plain Python 3 stdlib; run it as `python3 -I`.

Subcommands. Every one prints tab-separated `key<TAB>value` lines on stdout
(a key may repeat, e.g. `note`), or a message on stderr and exit status 2:

  dwi <bids> <sub> <ses>      choose the main and (optional) reverse DWI series
                              keys: dwi, dwi_rev (empty if none), route
                              (topup|synb0), note
  sidecar <bids> <image>      metadata for one image, with BIDS inheritance
                              keys: bval, bvec, json, pe, readout
  anat <bids> <sub> <ses>     keys: t1 (empty if absent or ambiguous),
                              t1_error (only when ambiguous)
  list <bids>                 one TSV row per sub/ses (header first) -- see
                              LIST_FIELDS; problems go in the `issue` column
                              instead of failing

Rules (docs/howto/bids.md is the user-facing statement of these):
  - sub/ses labels may be given with or without their `sub-`/`ses-` prefix.
    A subject with no ses-* folders has one implicit session, labelled
    NO_SESSION_LABEL; its files are read from sub-X/ itself.
  - DWI series are dwi/*_dwi.nii[.gz]. Two with opposite
    PhaseEncodingDirection -> topup, the one with more volumes (bval entries)
    is the main series; fmap/ is then not read. One series -> topup with the
    fmap/*_epi whose IntendedFor names it and whose PhaseEncodingDirection is
    opposite (a b0-only reverse scan, no bval/bvec), or synb0 when there is
    none. Anything else is an error: nm_pipeline never guesses between runs.
  - Sidecar metadata follows the BIDS inheritance principle: JSON files from
    the dataset root down to the image's own folder whose entities are a
    subset of the image's, deeper overriding shallower. bval/bvec take the
    deepest applicable file.
  - pe is the raw BIDS code (i, i-, j, j-, k, k-) or empty; lib_dwi.sh owns
    the mapping to AP/PA/... readout is TotalReadoutTime or empty.
  - At most one T1w per session.
"""

import json
import os
import re
import sys

PE_CODES = {"i", "i-", "j", "j-", "k", "k-"}
IMAGE_EXTS = (".nii.gz", ".nii")
LABEL_RE = re.compile(r"[A-Za-z0-9]+")
NO_SESSION_LABEL = "1"
LIST_FIELDS = ["sub", "ses", "dwi", "dwi_rev", "route", "bval", "pe", "pe_rev",
               "readout", "readout_rev", "t1", "issue"]


class BidsError(Exception):
    pass


# ---------------------------------------------------------------------------
# Names, labels, inheritance
# ---------------------------------------------------------------------------


def rel(path):
    """<path> for a message a person reads, relative to the current directory
    ("../other_bids/..." beside it). Same rule as lib_paths.sh's nm_rel:
    absolute when the two share only /, the logical ($PWD) and physical
    current directory both tried (shortest wins), and only the parent
    directory resolved, never the file."""
    full = os.path.normpath(os.path.join(os.getcwd(), path))
    cands = (full, os.path.join(os.path.realpath(os.path.dirname(full)), os.path.basename(full)))
    best = None
    for here in (os.environ.get("PWD", ""), os.getcwd()):
        if not here:
            continue
        for c in cands:
            if os.path.commonpath([c, here]) == os.sep:
                continue
            r = os.path.relpath(c, here)
            if best is None or len(r) < len(best):
                best = r
    return best or path

def split_ext(name):
    for ext in (".nii.gz", ".nii", ".json", ".bval", ".bvec", ".tsv"):
        if name.endswith(ext):
            return name[: -len(ext)], ext
    return os.path.splitext(name)


def parse_name(name):
    """sub-01_ses-a_dir-PA_dwi.nii.gz -> ({sub: 01, ses: a, dir: PA}, 'dwi', '.nii.gz')."""
    stem, ext = split_ext(name)
    parts = stem.split("_")
    entities = {}
    for p in parts[:-1]:
        if "-" in p:
            k, v = p.split("-", 1)
            entities[k] = v
    return entities, parts[-1], ext


def label(value, prefix):
    v = value[len(prefix) + 1:] if value.startswith(prefix + "-") else value
    if not LABEL_RE.fullmatch(v):
        raise BidsError(f"invalid {prefix} label '{value}': BIDS labels are alphanumeric")
    return v


def session_names(sub_dir):
    return sorted(n for n in os.listdir(sub_dir)
                  if n.startswith("ses-") and os.path.isdir(os.path.join(sub_dir, n)))


def session_dir(bids, sub, ses):
    sub, ses = label(sub, "sub"), label(ses, "ses")
    sub_dir = os.path.join(bids, f"sub-{sub}")
    if not os.path.isdir(sub_dir):
        raise BidsError(f"no subject folder {rel(sub_dir)}")
    if not session_names(sub_dir):
        # One implicit session, with one fixed label, so a joblist run and a
        # hand-typed run always write to the same output folder.
        if ses != NO_SESSION_LABEL:
            raise BidsError(f"{rel(sub_dir)} has no ses-* folders; pass --timepoint {NO_SESSION_LABEL}")
        return sub_dir
    d = os.path.join(sub_dir, f"ses-{ses}")
    if not os.path.isdir(d):
        raise BidsError(f"no session folder {rel(d)}")
    return d


def applicable(bids, image, ext):
    """Files with extension `ext` that apply to `image` under the BIDS
    inheritance principle, shallowest first. More than one candidate at the
    same level is ambiguous and an error, unless exactly one of them has the
    image's own entities: that one is the image's sidecar and applies."""
    bids = os.path.abspath(bids)
    image = os.path.abspath(image)
    entities, suffix, _ = parse_name(os.path.basename(image))
    rel_dir = os.path.relpath(os.path.dirname(image), bids)
    if rel_dir == ".." or rel_dir.startswith(".." + os.sep):
        # An explicit file outside the dataset: only its own folder applies.
        levels = [os.path.dirname(image)]
    else:
        levels = [bids]
        if rel_dir != ".":
            for part in rel_dir.split(os.sep):
                levels.append(os.path.join(levels[-1], part))
    found = []
    for level in levels:
        if not os.path.isdir(level):
            continue
        hits = []
        for name in sorted(os.listdir(level)):
            if not name.endswith(ext):
                continue
            e, s, x = parse_name(name)
            if x == ext and s == suffix and all(entities.get(k) == v for k, v in e.items()):
                hits.append(os.path.join(level, name))
        if len(hits) > 1:
            # The image's own sidecar (same entities, e.g. acq-bold_dir-PA_epi.json
            # next to acq-bold_dir-PA_epi.nii.gz) is not ambiguous with a less
            # specific file at the same level that belongs to another image
            # (dir-PA_epi.json): the exact match applies.
            exact = [h for h in hits if parse_name(os.path.basename(h))[0] == entities]
            if len(exact) == 1:
                hits = exact
        if len(hits) > 1:
            raise BidsError(f"ambiguous {ext} inheritance for {rel(image)}: {', '.join(rel(h) for h in hits)}")
        found += hits
    return found


def sidecar(bids, image):
    meta = {}
    for path in applicable(bids, image, ".json"):
        try:
            with open(path) as f:
                meta.update(json.load(f))
        except (OSError, ValueError) as e:
            raise BidsError(f"cannot read sidecar {rel(path)}: {e}")
    own_json = split_ext(os.path.abspath(image))[0] + ".json"
    bval = applicable(bids, image, ".bval")
    bvec = applicable(bids, image, ".bvec")
    pe = meta.get("PhaseEncodingDirection", "")
    readout = meta.get("TotalReadoutTime", "")
    try:
        readout = str(readout) if float(readout) > 0 else ""
    except (TypeError, ValueError):
        readout = ""
    return dict(bval=bval[-1] if bval else "", bvec=bvec[-1] if bvec else "",
                json=own_json if os.path.isfile(own_json) else "",
                pe=pe if pe in PE_CODES else "", pe_raw=pe,
                pe_axis=meta.get("PhaseEncodingAxis", ""), readout=readout,
                intended_for=meta.get("IntendedFor", []))


def n_volumes(bval_path):
    with open(bval_path) as f:
        return len(f.read().split())


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------


def images(folder, suffix):
    if not os.path.isdir(folder):
        return []
    return [os.path.join(folder, n) for n in sorted(os.listdir(folder))
            if n.endswith(IMAGE_EXTS) and parse_name(n)[1] == suffix]


def describe_pe(meta):
    if meta["pe"]:
        return meta["pe"]
    if meta["pe_raw"]:
        return f"invalid PhaseEncodingDirection '{meta['pe_raw']}'"
    if meta["pe_axis"]:
        return f"no PhaseEncodingDirection (PhaseEncodingAxis '{meta['pe_axis']}' has no polarity)"
    return "no PhaseEncodingDirection"


def intends(bids, fmap_meta, image):
    """True if the fieldmap's IntendedFor names <image>, as a path relative
    to the subject folder or as a bids:: URI relative to the dataset root."""
    targets = fmap_meta["intended_for"]
    if isinstance(targets, str):
        targets = [targets]
    image = os.path.abspath(image)
    from_root = os.path.relpath(image, os.path.abspath(bids))
    from_sub = os.path.relpath(image, os.path.join(os.path.abspath(bids), from_root.split(os.sep)[0]))
    for t in targets:
        if not isinstance(t, str):
            continue
        if t.startswith("bids::"):
            if os.path.normpath(t[len("bids::"):]) == from_root:
                return True
        elif os.path.normpath(t) == from_sub:
            return True
    return False


def fmap_reverse(bids, d, main, override):
    """The fmap/*_epi that serves as <main>'s reverse b0: IntendedFor names
    <main> and its phase encoding is opposite. Returns its path, or "" when
    there is none. Same-direction fieldmaps are skipped."""
    fmaps = [f for f in images(os.path.join(d, "fmap"), "epi") if intends(bids, sidecar(bids, f), main)]
    if not fmaps:
        return ""
    pe = sidecar(bids, main)
    if not pe["pe"]:
        raise BidsError(f"cannot pair {os.path.basename(main)} with its fmap/ EPI fieldmap: "
                        f"the DWI series has {describe_pe(pe)}; {override}, with --pe-dir/--pe-dir-rev")
    opposite = []
    for f in fmaps:
        m = sidecar(bids, f)
        if not m["pe"]:
            raise BidsError(f"fmap/{os.path.basename(f)} is IntendedFor {os.path.basename(main)} but has "
                            f"{describe_pe(m)}; {override}, with --pe-dir/--pe-dir-rev")
        if m["pe"].rstrip("-") == pe["pe"].rstrip("-") and m["pe"] != pe["pe"]:
            opposite.append(f)
    if len(opposite) > 1:
        raise BidsError(f"{len(opposite)} fmap/ EPI fieldmaps with the opposite phase encoding are "
                        f"IntendedFor {os.path.basename(main)} "
                        f"({', '.join(os.path.basename(f) for f in opposite)}); {override}")
    return os.path.abspath(opposite[0]) if opposite else ""


def select_dwi(bids, sub, ses):
    d = session_dir(bids, sub, ses)
    cands = images(os.path.join(d, "dwi"), "dwi")
    notes = []
    names = ", ".join(os.path.basename(c) for c in cands)
    override = "pass --dwi (and --dwi-rev) explicitly to choose"
    if not cands:
        raise BidsError(f"no dwi/*_dwi.nii[.gz] in {rel(d)}")
    if len(cands) == 1:
        main = os.path.abspath(cands[0])
        rev = fmap_reverse(bids, d, main, override)
        if rev:
            notes.append(f"reverse b0 from fmap/{os.path.basename(rev)} (IntendedFor the DWI series)")
            return dict(dwi=main, dwi_rev=rev, route="topup", notes=notes)
        return dict(dwi=main, dwi_rev="", route="synb0", notes=notes)
    if images(os.path.join(d, "fmap"), "epi"):
        notes.append("fmap/ EPI files are ignored; nm_pipeline takes the reverse scan from the dwi/ pair")
    if len(cands) > 2:
        raise BidsError(f"{len(cands)} DWI series in {rel(d)} ({names}); {override}")

    metas = [sidecar(bids, c) for c in cands]
    for c, m in zip(cands, metas):
        if not m["pe"]:
            raise BidsError(f"cannot pair the two DWI series: {os.path.basename(c)} has "
                            f"{describe_pe(m)}; {override}, with --pe-dir/--pe-dir-rev")
        if not m["bval"]:
            raise BidsError(f"no .bval for {os.path.basename(c)}")
    a, b = metas[0]["pe"], metas[1]["pe"]
    if a.rstrip("-") != b.rstrip("-") or a == b:
        raise BidsError(f"the two DWI series ({names}) are not opposite phase encodings "
                        f"({a} vs {b}); {override}")
    vols = [n_volumes(m["bval"]) for m in metas]
    if vols[0] == vols[1]:
        raise BidsError(f"the two DWI series ({names}) both have {vols[0]} volumes, so the main "
                        f"series is ambiguous; {override}")
    main, rev = (0, 1) if vols[0] > vols[1] else (1, 0)
    return dict(dwi=os.path.abspath(cands[main]), dwi_rev=os.path.abspath(cands[rev]),
                route="topup", notes=notes)


def select_anat(bids, sub, ses):
    """Returns ({t1}, {t1: error text}). An ambiguous T1w is reported, not
    raised, so a caller that was given --t1 explicitly can still go on."""
    d = session_dir(bids, sub, ses)
    out, errors = {}, {}
    for key, suffix in (("t1", "T1w"),):
        hits = images(os.path.join(d, "anat"), suffix)
        out[key] = os.path.abspath(hits[0]) if len(hits) == 1 else ""
        if len(hits) > 1:
            errors[key] = (f"{len(hits)} {suffix} images in {rel(d)}/anat "
                           f"({', '.join(os.path.basename(h) for h in hits)}); "
                           f"pass --{key} explicitly to choose")
    return out, errors


def list_rows(bids):
    rows = []
    for sub_name in sorted(os.listdir(bids)):
        sub_dir = os.path.join(bids, sub_name)
        if not (sub_name.startswith("sub-") and os.path.isdir(sub_dir)):
            continue
        ses_names = session_names(sub_dir) or [f"ses-{NO_SESSION_LABEL}"]
        for ses_name in ses_names:
            row = dict(sub=sub_name, ses=ses_name)
            issues = []
            try:
                sel = select_dwi(bids, sub_name, ses_name)
                row.update(dwi=sel["dwi"], dwi_rev=sel["dwi_rev"], route=sel["route"])
                m = sidecar(bids, sel["dwi"])
                row.update(bval=m["bval"], pe=m["pe"], readout=m["readout"])
                if not m["pe"]:
                    issues.append(f"main DWI: {describe_pe(m)}")
                if not m["bval"] or not m["bvec"]:
                    issues.append("main DWI: missing .bval/.bvec")
                if sel["dwi_rev"]:
                    r = sidecar(bids, sel["dwi_rev"])
                    row.update(pe_rev=r["pe"], readout_rev=r["readout"])
                    # A fmap/*_epi reverse scan is b0-only and has no gradient table.
                    epi = parse_name(os.path.basename(sel["dwi_rev"]))[1] == "epi"
                    if not epi and (not r["bval"] or not r["bvec"]):
                        issues.append("reverse DWI: missing .bval/.bvec")
            except BidsError as e:
                issues.append(str(e))
            try:
                anat, errors = select_anat(bids, sub_name, ses_name)
                row.update(anat)
                issues += errors.values()
            except BidsError as e:
                issues.append(str(e))
            row["issue"] = " | ".join(issues)
            rows.append(row)
    return rows


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def emit(pairs):
    for k, v in pairs:
        sys.stdout.write(f"{k}\t{v}\n")


def main(argv):
    if len(argv) < 2:
        sys.stderr.write(__doc__)
        return 2
    cmd, args = argv[0], argv[1:]
    try:
        if cmd == "dwi" and len(args) == 3:
            s = select_dwi(*args)
            emit([("dwi", s["dwi"]), ("dwi_rev", s["dwi_rev"]), ("route", s["route"])]
                 + [("note", n) for n in s["notes"]])
        elif cmd == "sidecar" and len(args) == 2:
            m = sidecar(*args)
            emit([(k, m[k]) for k in ("bval", "bvec", "json", "pe", "readout")]
                 + [("pe_detail", describe_pe(m))])
        elif cmd == "anat" and len(args) == 3:
            anat, errors = select_anat(*args)
            emit(list(anat.items()) + [(f"{k}_error", v) for k, v in errors.items()])
        elif cmd == "list" and len(args) == 1:
            if not os.path.isfile(os.path.join(args[0], "dataset_description.json")):
                raise BidsError(f"{rel(args[0])} has no dataset_description.json; is it a BIDS dataset?")
            sys.stdout.write("\t".join(LIST_FIELDS) + "\n")
            for r in list_rows(args[0]):
                sys.stdout.write("\t".join(str(r.get(k, "")).replace("\t", " ") for k in LIST_FIELDS) + "\n")
        else:
            sys.stderr.write(f"nm_bids.py: bad arguments: {' '.join(argv)}\n")
            return 2
    except BidsError as e:
        sys.stderr.write(f"Error (BIDS): {e}\n")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
