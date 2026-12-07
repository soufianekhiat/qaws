# Regions on surfaces and shells

Curves and regions on a parametric surface (`qaws_surface_region.h`) and across the faces of a shell
(`qaws_shell_region.h`): geodesics, offsets, Booleans, distances, medial axes, sampling and meshing in the surface's
metric. Signatures: [api/surface_region.md](api/surface_region.md), [api/shell_region.md](api/shell_region.md).

> Names are given without their precision suffix. Each one exists as `name_f32` and `name_f64`; see
> [precision.md](precision.md).

## On one surface

- Curves are kept as their (u, v) images, traced on the surface, not projected. A patch maps (u, v) one to one
  onto the surface, so a 2D clip of the images gives the true topology.
- Tolerance is relative to the parameter domain's diagonal (default 1e-10, 1e-5 in f32 builds); the arithmetic is
  double in both builds.
- Closed directions are followed in the covering plane; Booleans cut loops into period cells first. Loops that wrap
  more than once, or round both directions of a torus, return `QAWS_STATUS_UNSUPPORTED_OPERATION`.
- Two kinds of result. Numerical ones (distances, shortest paths, medial axis, mitered skeleton) hold to the
  tolerance. Certified ones (geodesic enclosure and crossing, geodesic certification, geodesic polygon area,
  exact clipping) are proven with outward-rounded intervals or return `QAWS_STATUS_CERTIFICATION_FAILED`.
- qaws has no exact 2D Boolean of its own: exact topology takes a caller-supplied `qaws_region_boolean_fn`.

## Across a shell

- An atlas joins faces whose sides coincide in space within a tolerance (default 1e-7 of the shell's size, 1e-4 in
  float). Faces must be oriented alike; T-junctions are split.
- Geodesics continue over edges as the straightest curve and stop at shell vertices with
  `QAWS_STATUS_OUT_OF_RANGE`. A shell region is one surface region per face.
- An exact Boolean set on the atlas (`qaws_shell_atlas_set_exact_boolean`) is used only to redo a face Boolean
  whose float result fails its area bounds; without one the float result stands.
