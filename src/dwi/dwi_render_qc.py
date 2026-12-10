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

MARKER is one of the keys of qc_montage.DISPLAY (FA, MD, ICVF, ISOVF, OD).
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import numpy as np  # noqa: E402
from qc_montage import DISPLAY, Montage, Slicer, aspect, load_ras  # noqa: E402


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
        if marker not in DISPLAY or not path:
            sys.exit(f"Error: expected MARKER=PATH with MARKER in {sorted(DISPLAY)}, got '{item}'")
        rows.append((marker, path))

    mask, zooms = load_ras(args.mask)
    mask = mask > 0
    if not mask.any():
        sys.exit(f"Error: mask is empty: {args.mask}")
    slicer = Slicer(mask)

    m = Montage(len(rows), args.title)
    for r, (marker, path) in enumerate(rows):
        vmin, vmax, scale, label = DISPLAY[marker]
        vol, _ = load_ras(path)
        if vol.shape != mask.shape:
            sys.exit(f"Error: {path} has shape {vol.shape}, mask has {mask.shape}")
        vol = np.nan_to_num(vol * scale)

        im = None
        for c, (plane, orient) in enumerate(slicer.panels(vol)):
            ax = m.axes[r, c]
            im = ax.imshow(plane, cmap="gray", vmin=vmin, vmax=vmax, origin="lower",
                           aspect=aspect(orient, zooms), interpolation="nearest")
            ax.set_axis_off()
            if r == 0:
                ax.set_title(orient, color="white", fontsize=8)
        m.row_label(r, marker)
        m.colorbar(r, im, label)

    m.save(args.out)


if __name__ == "__main__":
    main()
