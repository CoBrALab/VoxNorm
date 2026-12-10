"""qc_montage.py — the slice-montage layout shared by nm_pipeline's QC images.

One row per image, one column per slice: 5 axial, 2 coronal and 2 sagittal
slices, plus a colour-bar column on the right. The slices are spread across
a mask's bounding box, so every row of one figure is cut at the same places.
Images are reoriented to RAS and drawn in neurological convention (subject's
left on image left).

Used by src/dwi/dwi_render_qc.py (qc/dwi/{dti,noddi}.png) and
src/anat/a06_render_qc.py (qc/anat/*.png). Imported, never run.
"""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402

# DWI marker -> (vmin, vmax, scale, colourbar label). A FIXED display range per
# marker (not auto-scaled), so the same tissue looks the same across subjects
# and a failed fit stands out against a known scale. `scale` multiplies the
# data before display, so MD reads in the 10^-3 mm^2/s units it is usually
# quoted in.
DISPLAY = {
    "FA": (0.0, 1.0, 1.0, "FA"),
    "MD": (0.0, 3.0, 1e3, "MD (10⁻³ mm²/s)"),
    "ICVF": (0.0, 1.0, 1.0, "ICVF"),
    "ISOVF": (0.0, 1.0, 1.0, "ISOVF"),
    "OD": (0.0, 1.0, 1.0, "OD"),
}

# Slices per orientation, and where they fall within the mask's extent along
# that axis (0 = first masked slice, 1 = last).
N_AXIAL, N_CORONAL, N_SAGITTAL = 5, 2, 2
AXIAL_SPAN = (0.25, 0.80)
CORONAL_SPAN = (0.35, 0.65)
SAGITTAL_SPAN = (0.35, 0.65)
N_COLS = N_AXIAL + N_CORONAL + N_SAGITTAL


def load_ras(path):
    img = nib.as_closest_canonical(nib.load(path))
    return np.asarray(img.dataobj, dtype=np.float32), img.header.get_zooms()[:3]


def slice_positions(mask, axis, n, span):
    other = tuple(a for a in range(3) if a != axis)
    idx = np.flatnonzero(mask.any(axis=other))
    lo, hi = idx[0], idx[-1]
    return [int(round(lo + f * (hi - lo))) for f in np.linspace(span[0], span[1], n)]


def crop_box(mask, pad=2):
    """Per-axis (start, stop) of the mask's bounding box, padded."""
    box = []
    for axis in range(3):
        other = tuple(a for a in range(3) if a != axis)
        idx = np.flatnonzero(mask.any(axis=other))
        box.append((max(idx[0] - pad, 0), min(idx[-1] + pad + 1, mask.shape[axis])))
    return box


class Slicer:
    """Cuts any volume on the mask's grid into the montage's panels."""

    def __init__(self, mask):
        self.box = crop_box(mask)
        m = self.crop(mask)
        self.specs = (
            [(2, k, "axial") for k in slice_positions(m, 2, N_AXIAL, AXIAL_SPAN)]
            + [(1, k, "coronal") for k in slice_positions(m, 1, N_CORONAL, CORONAL_SPAN)]
            + [(0, k, "sagittal") for k in slice_positions(m, 0, N_SAGITTAL, SAGITTAL_SPAN)]
        )

    def crop(self, vol):
        (x0, x1), (y0, y1), (z0, z1) = self.box
        return vol[x0:x1, y0:y1, z0:z1]

    def panels(self, vol):
        """Yield (2-D array, orientation) for every panel of one row.

        Transposed so rows are the vertical axis; origin="lower" in imshow
        puts superior/anterior at the top, and RAS x increasing to the right
        is neurological convention.
        """
        v = self.crop(vol)
        for axis, k, orient in self.specs:
            if axis == 2:
                yield v[:, :, k].T, orient
            elif axis == 1:
                yield v[:, k, :].T, orient
            else:
                yield v[k, :, :].T, orient


def panels(vol, mask):
    """Yield (2-D array, orientation) for every panel of one row."""
    yield from Slicer(mask).panels(vol)


def aspect(orient, zooms):
    """Voxel aspect from the zooms, so non-isotropic data is not squashed."""
    if orient == "axial":
        return zooms[1] / zooms[0]
    if orient == "coronal":
        return zooms[2] / zooms[0]
    return zooms[2] / zooms[1]


class Montage:
    """A black figure of n_rows x (N_COLS slices + 1 colour-bar column)."""

    def __init__(self, n_rows, title="", row_height=1.75):
        self.title = title
        self.fig, self.axes = plt.subplots(
            n_rows, N_COLS + 1,
            figsize=(1.6 * N_COLS + 0.9, row_height * n_rows + (0.45 if title else 0.1)),
            gridspec_kw={"width_ratios": [1] * N_COLS + [0.12]},
            squeeze=False,
        )
        self.fig.patch.set_facecolor("black")

    def row_label(self, r, text, fontsize=11):
        self.axes[r, 0].text(-0.08, 0.5, text, transform=self.axes[r, 0].transAxes,
                             color="white", fontsize=fontsize, fontweight="bold",
                             ha="right", va="center")

    def colorbar(self, r, mappable, label, ticks=None, ticklabels=None):
        cb = self.fig.colorbar(mappable, cax=self.axes[r, -1], ticks=ticks)
        cb.set_label(label, color="white", fontsize=8)
        cb.ax.tick_params(colors="white", labelsize=7)
        cb.outline.set_edgecolor("white")
        if ticklabels is not None:
            cb.ax.set_yticklabels(ticklabels)
        return cb

    def no_colorbar(self, r):
        self.axes[r, -1].set_axis_off()

    def save(self, out, left=0.07, right=0.94, top=None, title_y=None):
        # L/R marker on the first axial panel, since orientation is easy to doubt.
        ax0 = self.axes[0, 0]
        for x, txt in ((0.03, "L"), (0.97, "R")):
            ax0.text(x, 0.03, txt, transform=ax0.transAxes, color="yellow",
                     fontsize=8, ha="center", va="bottom")
        if self.title:
            kw = {} if title_y is None else {"y": title_y, "va": "top"}
            self.fig.suptitle(self.title, color="white", fontsize=10, **kw)
        if top is None:
            top = 0.88 if self.title else 0.95
        self.fig.subplots_adjust(left=left, right=right, top=top,
                                 bottom=0.02, wspace=0.04, hspace=0.08)
        self.fig.savefig(out, dpi=150, facecolor=self.fig.get_facecolor())
        plt.close(self.fig)
