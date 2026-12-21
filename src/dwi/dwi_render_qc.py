#!/usr/bin/env python
"""dwi_render_qc.py — QC montage of DWI marker maps: one row per marker.

Each row shows axial, coronal and sagittal slices through one map, drawn on a
FIXED display range per marker (not auto-scaled), so the same tissue looks the
same across subjects and a failed fit stands out against a known scale.

Slices are spread across the brain mask's bounding box. Images are reoriented
to RAS and drawn in neurological convention (subject's left on image left).
The layout and the display ranges are src/lib/qc_montage.py's, shared
with the anatomical QC images.

Usage:
  dwi_render_qc.py --out <png> --mask <mask.nii.gz> [--title <text>] \\
                 <MARKER>=<map.nii.gz> [<MARKER>=<map.nii.gz> ...]

MARKER is one of the keys of qc_montage.DISPLAY (FA, MD, ICVF, ISOVF, OD),
or one of the susceptibility-field rows d02 draws on the synb0 route:

  B0, B0_CORRECTED, SYNB0  b0 images, on one grey range shared by all three
                           (0 to the 99th percentile of the first, in the mask)
  FIELD                    the field in Hz, on a symmetric range (the 99th
                           percentile of |field| in the mask), blue to red
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import numpy as np  # noqa: E402
from qc_montage import DISPLAY, Montage, Slicer, aspect, load_ras  # noqa: E402


# The field rows: (row label, colour-bar label, colour map). Their ranges
# come from the images.
FIELD_ROWS = {
    "B0": ("b0", "b0", "gray"),
    "B0_CORRECTED": ("b0 corr.", "b0, corrected", "gray"),
    "SYNB0": ("synth. b0", "synthetic b0", "gray"),
    "FIELD": ("field", "field (Hz)", "RdBu_r"),
}


def b0_range(rows, mask):
    """The grey range shared by the b0 rows: 0 to the 99th percentile of the
    first b0 row in the mask. None when there is no b0 row."""
    for marker, path in rows:
        if marker in FIELD_ROWS and marker != "FIELD":
            vol, _ = load_ras(path)
            return 0.0, float(np.percentile(np.nan_to_num(vol)[mask], 99)) or 1.0
    return None


def row_spec(marker, vol, mask, b0_lim):
    """(image, vmin, vmax, cmap, colour-bar label, row label) for one row."""
    if marker not in FIELD_ROWS:
        vmin, vmax, scale, label = DISPLAY[marker]
        return np.nan_to_num(vol * scale), vmin, vmax, "gray", label, marker
    name, label, cmap = FIELD_ROWS[marker]
    vol = np.nan_to_num(vol)
    if marker == "FIELD":
        top = float(np.percentile(np.abs(vol[mask]), 99)) or 1.0
        return vol, -top, top, cmap, label, name
    return vol, b0_lim[0], b0_lim[1], cmap, label, name


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--out", required=True)
    p.add_argument("--mask", required=True)
    p.add_argument("--title", default="")
    p.add_argument("maps", nargs="+", metavar="MARKER=PATH")
    args = p.parse_args()

    rows = []
    for item in args.maps:
        marker, _, path = item.partition("=")
        if (marker not in DISPLAY and marker not in FIELD_ROWS) or not path:
            sys.exit(f"Error: expected MARKER=PATH with MARKER in {sorted(DISPLAY) + sorted(FIELD_ROWS)}, got '{item}'")
        rows.append((marker, path))

    mask, zooms = load_ras(args.mask)
    mask = mask > 0
    if not mask.any():
        sys.exit(f"Error: mask is empty: {args.mask}")
    slicer = Slicer(mask)

    m = Montage(len(rows), args.title)
    b0_lim = b0_range(rows, mask)
    for r, (marker, path) in enumerate(rows):
        vol, _ = load_ras(path)
        if vol.shape != mask.shape:
            sys.exit(f"Error: {path} has shape {vol.shape}, mask has {mask.shape}")
        vol, vmin, vmax, cmap, label, name = row_spec(marker, vol, mask, b0_lim)

        im = None
        for c, (plane, orient) in enumerate(slicer.panels(vol)):
            ax = m.axes[r, c]
            im = ax.imshow(plane, cmap=cmap, vmin=vmin, vmax=vmax, origin="lower",
                           aspect=aspect(orient, zooms), interpolation="nearest")
            ax.set_axis_off()
            if r == 0:
                ax.set_title(orient, color="white", fontsize=8)
        m.row_label(r, name)
        m.colorbar(r, im, label)

    m.save(args.out)


if __name__ == "__main__":
    main()
