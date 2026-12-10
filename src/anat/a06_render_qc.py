#!/usr/bin/env python
"""a06_render_qc.py — one anatomical QC montage: one row per image.

Same layout as the DWI QC images (src/lib/qc_montage.py): 5 axial,
2 coronal and 2 sagittal slices, placed from --mask, which is a TEMPLATE
mask, so every subject is cut at the same places. Every image must be on
--mask's grid.

Usage:
  a06_render_qc.py --out <png> --mask <mask.nii.gz> [--title <text>] \\
      [--analysis-mask <mask.nii.gz>] --row KIND LABEL PATH [PATH2] [--row ...]

--analysis-mask: zero every marker row outside this mask, so the image
shows only the voxels steps 2-4 read (Mask_2mm_dil2, the voxel-index
table's mask). Must be on --mask's grid.

Row kinds:
  image     PATH in grey, scaled to its own 1st-99th percentile inside --mask
  mask      PATH as `image`, PATH2 (a binary mask) over it in red, 30 % opaque
  label     PATH as `image`, PATH2 (SynthSeg labels) over it, opaque, grouped
            into the 8 classes of CLASSES below, in spectral colours
  contour   PATH as `image`, with a red outline of the tissue/CSF boundary
            in PATH2, a template SynthSeg label map: every label but
            background, CSF and the ventricles counts as tissue, so both the
            brain's outer surface and the ventricles are outlined
  marker    PATH on the fixed DWI display range of LABEL's first word (FA,
            MD, ICVF, ISOVF, OD; qc_montage.DISPLAY), e.g. "FA template"
  marker_wm PATH as `marker`, with a red outline of the white matter in
            PATH2, a template SynthSeg label map: cerebral and cerebellar WM
  marker_fov PATH as `marker`, zeroed where PATH2 (a marker with its own
            native mask, e.g. FA) is exactly 0 -- the correction step 2
            (m03_build_matrices.py) always applies to ISOVF
  prob      PATH on a fixed 0-1 range, dark to light (magma)
  jacobian  PATH (a log-Jacobian) on a fixed diverging -1..1 range, black
            outside --mask
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import matplotlib.colors as mcolors  # noqa: E402
from scipy.ndimage import gaussian_filter  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from qc_montage import DISPLAY, Montage, Slicer, aspect, load_ras  # noqa: E402

N_PATHS = {"image": 1, "mask": 2, "label": 2, "contour": 2, "marker": 1, "marker_wm": 2,
           "marker_fov": 2, "prob": 1, "jacobian": 1}
OUTLINED = ("contour", "marker_wm")
MARKERS = ("marker", "marker_wm", "marker_fov")
# SynthSeg labels (FreeSurfer numbering, no --parc) grouped for display;
# the order sets each class's colour (cortex yellow, white matter orange).
CLASSES = [
    ("Ventricles", (4, 43, 5, 44, 14, 15)),
    ("CSF", (24,)),
    ("Cerebellum GM", (8, 47)),
    ("Cerebellum WM", (7, 46)),
    ("Brainstem", (16,)),
    ("Deep GM", (10, 11, 12, 13, 17, 18, 26, 28, 49, 50, 51, 52, 53, 54, 58, 60)),
    ("Cortex", (3, 42)),
    ("Cerebral WM", (2, 41)),
]
NOT_TISSUE = (0, 24, 4, 43, 5, 44, 14, 15)
WM_LABELS = (2, 41, 7, 46)

MASK_COLOUR = "red"
MASK_ALPHA = 0.3
CONTOUR_COLOUR = "red"
CONTOUR_WIDTH = 0.6
# Smoothing of the binary brain mask before its 0.5 contour, in voxels, so
# the outline does not follow the voxel staircase.
CONTOUR_SMOOTH = 1.0
JACOBIAN_RANGE = 1.0
# Class k at k/10 of nipy_spectral.
N_LABELS = len(CLASSES)
LABEL_RANGE = 10
LABEL_CMAP = plt.get_cmap("nipy_spectral")


def label_colours():
    return [LABEL_CMAP(k / LABEL_RANGE) for k in range(1, N_LABELS + 1)]


def classes(labels):
    """SynthSeg labels -> display class 1..N_LABELS (0 = none)."""
    out = np.zeros(labels.shape, dtype=np.int16)
    lab = np.rint(labels)
    for k, (_, members) in enumerate(CLASSES, start=1):
        out[np.isin(lab, members)] = k
    return out


def tissue(labels):
    """Smoothed tissue mask of a SynthSeg label map (no background, CSF or
    ventricles)."""
    return gaussian_filter((~np.isin(np.rint(labels), NOT_TISSUE)).astype(np.float32), CONTOUR_SMOOTH)


def white_matter(labels):
    """Smoothed white-matter mask of a SynthSeg label map: WM_LABELS."""
    return gaussian_filter(np.isin(np.rint(labels), WM_LABELS).astype(np.float32), CONTOUR_SMOOTH)


def grey_range(vol, mask):
    return np.percentile(vol[mask], [1, 99])


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", required=True)
    p.add_argument("--mask", required=True)
    p.add_argument("--title", default="")
    p.add_argument("--analysis-mask", default=None)
    p.add_argument("--row", nargs="+", action="append", required=True,
                   metavar=("KIND", "LABEL PATH [PATH2]"))
    args = p.parse_args()

    rows = []
    for spec in args.row:
        kind = spec[0]
        if kind not in N_PATHS:
            sys.exit(f"Error: unknown row kind '{kind}', want one of {sorted(N_PATHS)}")
        if len(spec) != 2 + N_PATHS[kind]:
            sys.exit(f"Error: --row {kind} takes LABEL and {N_PATHS[kind]} path(s), got {spec[1:]}")
        if kind in MARKERS and spec[1].split()[0] not in DISPLAY:
            sys.exit(f"Error: --row marker LABEL must be one of {sorted(DISPLAY)}, got '{spec[1]}'")
        rows.append((kind, spec[1], spec[2:]))

    mask, zooms = load_ras(args.mask)
    mask = mask > 0.5
    if not mask.any():
        sys.exit(f"Error: mask is empty: {args.mask}")
    slicer = Slicer(mask)

    def load(path):
        vol, _ = load_ras(path)
        if vol.shape != mask.shape:
            sys.exit(f"Error: {path} has shape {vol.shape}, mask has {mask.shape}")
        return np.nan_to_num(vol)

    analysis = load(args.analysis_mask) > 0.5 if args.analysis_mask else None

    m = Montage(len(rows), args.title)
    for r, (kind, label, paths) in enumerate(rows):
        vol = load(paths[0])
        over = load(paths[1]) if len(paths) > 1 else None
        if kind in MARKERS:
            vmin, vmax, scale, cb_label = DISPLAY[label.split()[0]]
            vol = vol * scale
            if analysis is not None:
                vol[~analysis] = 0
            if kind == "marker_fov":
                vol[over == 0] = 0
                over = None
            cmap = "gray"
        elif kind == "prob":
            vmin, vmax, cmap, cb_label = 0.0, 1.0, "magma", "probability"
        elif kind == "jacobian":
            vmin, vmax, cb_label = -JACOBIAN_RANGE, JACOBIAN_RANGE, "log Jacobian"
            cmap = plt.get_cmap("RdBu_r").copy()
            cmap.set_bad("black")
            vol = np.ma.masked_where(~mask, vol)
        else:
            (vmin, vmax), cmap, cb_label = grey_range(vol, mask), "gray", "p1–p99"

        level = None
        m_over = None
        if kind in OUTLINED:
            level = 0.5
            m_over = white_matter(over) if kind == "marker_wm" else tissue(over)
        elif kind == "label":
            c_over = classes(over)
            m_over = np.ma.masked_where(c_over < 1, c_over)
        elif kind == "mask":
            m_over = np.ma.masked_where(over < 0.5, over)
        over_panels = slicer.panels(m_over if m_over is not None else over) if over is not None else None

        im = None
        for c, (plane, orient) in enumerate(slicer.panels(vol)):
            ax = m.axes[r, c]
            asp = aspect(orient, zooms)
            im = ax.imshow(plane, cmap=cmap, vmin=vmin, vmax=vmax, origin="lower",
                           aspect=asp, interpolation="nearest")
            o_plane = next(over_panels)[0] if over_panels is not None else None
            if kind == "mask":
                ax.imshow(o_plane, cmap=mcolors.ListedColormap([MASK_COLOUR]), vmin=0, vmax=1,
                          alpha=MASK_ALPHA, origin="lower", aspect=asp, interpolation="nearest")
            elif kind == "label":
                ax.imshow(o_plane, cmap=LABEL_CMAP, vmin=0, vmax=LABEL_RANGE, origin="lower",
                          aspect=asp, interpolation="nearest")
            elif kind in OUTLINED:
                ax.contour(o_plane, levels=[level], colors=CONTOUR_COLOUR, linewidths=CONTOUR_WIDTH)
            ax.set_axis_off()
            if r == 0:
                ax.set_title(orient, color="white", fontsize=8)
        m.row_label(r, label, fontsize=9)

        if kind == "label":
            cols = label_colours()
            sm = plt.cm.ScalarMappable(cmap=mcolors.ListedColormap(cols),
                                       norm=mcolors.Normalize(0.5, N_LABELS + 0.5))
            ks = list(range(1, N_LABELS + 1))
            m.colorbar(r, sm, "", ticks=ks, ticklabels=[name for name, _ in CLASSES])
        elif kind == "mask":
            m.no_colorbar(r)
        else:
            m.colorbar(r, im, cb_label)

    # Margins in inches, so a tall figure gets the same title gap as a short one.
    height = m.fig.get_figheight()
    m.save(args.out, left=0.09, right=0.90,
           top=1 - (0.75 if args.title else 0.3) / height, title_y=1 - 0.12 / height)


if __name__ == "__main__":
    main()
