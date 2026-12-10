---
status: accepted
date: 2026-12-03
---

# Greedy registers the FA, not the b0, to the T1

Stage a02 registers the diffusion data to the T1 with a Greedy rigid
transform (6 DOF, normalized mutual information), driven by the FA map. The
start aligns the centres of mass of the two brain masks. Stage a01's affine
to MNI, used only for QC images, also uses Greedy (12 DOF, NCC 4x4x4, masks
on both sides).

## Consequences

- Stages a01 and a02 need Greedy, so they run only on the host until the
  container has Greedy.
- The b0 and boundary-based registration stay out while the SynB0 route is
  in use: the synthetic fieldmap leaves distortion near the brain edge, which
  the b0 depends on more than the FA does.

The method is described in
[Registration method](../explanation/registration-method.md#diffusion-data-to-the-t1).
