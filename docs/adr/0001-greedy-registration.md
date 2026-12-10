---
status: accepted
date: 2026-12-03
---

# Greedy registers subjects to the UKB template

Subject-to-template registration uses Greedy: T1 and FA channels, weight 1
each, local NCC radius 4x4x4 for the 12-DOF affine (100x50x10 iterations) and
the deformable step (100x70x40 iterations), and Greedy's default smoothing.
An intermediate-template route registers the template to UKB once, also with
Greedy (NCC 2x2x2, T1 only), and composes the two steps into one warp.

## Consequences

- The UKB reference data must be processed with the same registration.
- An intermediate template must be built with Greedy; the pipeline refuses
  any other.
- The container image does not include Greedy yet.

The method is described in
[Registration method](../explanation/registration-method.md).
