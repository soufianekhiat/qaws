# 2D Paths, Regions and Clipping

This page explains the 2D region model: paths made of curves, regions read with a fill rule, the measures and point
location defined on them, and the clip types used by Boolean operations on regions. API pages:
[path](api/path.md), [clip](api/clip.md), [boolean_2d](api/boolean_2d.md).

> Names are given without their precision suffix. Each one exists as `name_f32` and `name_f64`; see
> [precision.md](precision.md).

## Paths

A `qaws_path_2d` is a list of 2D curves of any kind joined end to end: each curve ends where the next one starts. In a
closed path, the last curve also ends where the first one starts. The path borrows its curve pointers, and the curves
stay owned by the caller.

These constructors cover the common cases:

- `qaws_curve_create_polyline_2d` makes a degree-1 B-spline with parameter i at point i. A polygon is a closed path of
  one such curve.
- `qaws_curve_create_ellipse_2d` makes an exact rational quadratic NURBS, counter-clockwise.
- `qaws_curve_transform_2d` applies an affine map, keeping the curve's kind wherever that stays exact (see
  [operations.md](operations.md)).

## Regions and fill rules

A region is a list of closed paths read with a fill rule, as in Clipper2. A point is inside the region when the
winding number of all the paths around it passes the rule:

| Rule | Inside when the winding number is |
|---|---|
| `QAWS_FILL_EVEN_ODD` | odd |
| `QAWS_FILL_NON_ZERO` | non-zero |
| `QAWS_FILL_POSITIVE` | positive |
| `QAWS_FILL_NEGATIVE` | negative |

`qaws_fill_rule_inside(rule, winding)` applies a rule to a winding number. Orientation follows the usual convention
with x to the right and y up: a counter-clockwise path has positive area and winds +1 around the points it encloses.

## Measures and location

All of these work on the true curves, not on a polygon approximation.

- **Signed area.** `qaws_path_compute_area_2d` integrates x dy around a closed path, with Gauss-Legendre quadrature per
  span. The result is exact for polynomial spans and adaptive for the others. `qaws_region_compute_area_2d` sums the
  areas of a region's paths. `qaws_path_is_positive_2d` reports whether the area is non-negative.
- **Length.** `qaws_path_compute_length_2d` uses adaptive Gauss-Legendre quadrature of the speed.
- **Bounds.** `qaws_path_compute_bounds_2d` returns tight bounds: the end points, plus every point where the derivative
  of a coordinate vanishes.
- **Winding number.** `qaws_path_compute_winding_2d` returns the winding number of a closed path around a point, or
  `INVALID_ARGUMENT` when the point lies on the path.
- **Point location.** `qaws_region_locate_point_2d` returns `ON` when the point is within `tolerance` of a boundary;
  `qaws_region_create_2d` + `qaws_region_locate_points_2d` give the same answers for many points, the region prepared once.
  The default tolerance is 1e-10 of the region's extent (1e-5 in float builds). Otherwise it returns `INSIDE` or
  `OUTSIDE`, by the fill rule applied to the total winding number.

## Polyline utilities

Clipper2's path utilities, on flat arrays of 2D points. Each function writes at most `count` points, and the output
may be the input array.

- `qaws_polyline_strip_duplicates_2d` removes consecutive repeated points.
- `qaws_polyline_trim_collinear_2d` removes collinear points and spikes, using an exact orientation test.
- `qaws_polyline_simplify_2d` is Clipper2's SimplifyPath. It removes the point nearest the line through its neighbours
  while that distance is at most epsilon.
- `qaws_polyline_rdp_2d` is Ramer-Douglas-Peucker simplification.

## Clipping and Boolean operations

`qaws_clip.h` defines the model of Boolean operations on regions of curves (the desc, the result and its accessors),
and `qaws_boolean_2d.h` defines the `qaws_boolean_op` enum (union, intersection, difference) and Booleans on paths.
Two engines run the clips:

| Engine | Header | Input | Robustness |
|---|---|---|---|
| float | `qaws_clip_engine.h` | paths of any curve kind | vertices and hits within a tolerance merge; a line passing near a vertex is cut there |
| int64 | `qaws_clip_int.h` | integer polygons, `\|x\|, \|y\| <= 2^61 - 1` | exact topology (crossings in wide integers); output rounded to the nearest integer, the exact vertices also given as doubles |

Rectangle clipping and Minkowski sums (`qaws_rectclip.h`) exist on both engines. The batch calls
(`qaws_clip_engine.h`, `qaws_clip_int.h`) run many independent clips in parallel through an executor, each job
serially; results come in order, all or nothing. Signatures: [api/clip_engine.md](api/clip_engine.md),
[api/clip_int.md](api/clip_int.md), [api/rectclip.md](api/rectclip.md).

### Inputs

A `qaws_clip_desc` holds:

- the **subjects** and **clips**: regions of closed paths, read with one fill rule;
- **open subjects**: open paths that are clipped by the closed regions;
- the **clip type**: what the result keeps.

| Clip type | A face is in the result when it is |
|---|---|
| `QAWS_CLIP_INTERSECTION` | in subject and in clip |
| `QAWS_CLIP_UNION` | in subject or in clip |
| `QAWS_CLIP_DIFFERENCE` | in subject and not in clip |
| `QAWS_CLIP_XOR` | in exactly one |

- **Tolerance.** Points closer than this become one vertex. The default is 6.4e-9 of the extent (1e-4 in float
  builds).
- **z callback.** `z_fn` is Clipper2's Z callback. It gives a z value to every output vertex where two inputs meet.
- **Executor.** `executor` lets the intersection pass run in parallel.

### The model

The header describes how the operation works:

1. All input curves go through one batched intersection, which finds crossings, touches and shared stretches.
2. Curves are cut into edges at every vertex. Edges that run along each other are merged into one edge, which carries
   the winding steps of all of them.
3. The edges form a planar graph. Each face gets its subject and clip winding numbers by walking across edges from the
   unbounded face.
4. The fill rule and the clip type decide which faces are inside the result.

The boundary between inside and outside faces, walked with the inside on the left, gives the result:

- Outer paths run counter-clockwise and holes clockwise. `QAWS_CLIP_REVERSE_SOLUTION` swaps these directions.
- Two parts that touch at a point come out as two paths.
- Nesting comes from the faces, not from point-in-polygon tests.

### The result

`qaws_clip_result` holds the result:

- **Closed paths.** Each has a parent (Clipper2's PolyTree, `QAWS_CLIP_NONE_INDEX` at the top level) and a depth.
  Holes are at odd depths.
- **Open paths.** These are the pieces of the open subjects.
- **Vertices.** Each `qaws_clip_vertex` records the input curves and parameters it lies on, and its z value.

Every output curve is a new curve that lies exactly on an input, as a `qaws_curve_extract` piece. Without
`QAWS_CLIP_PRESERVE_COLLINEAR`, runs of collinear line pieces are fused. The path views, curves and vertices belong to
the result and stay valid until `qaws_clip_result_destroy`.

## Outlines

`qaws_outline.h` makes closed paths of loose curves (pieces in any order and direction, small gaps bridged) and lays
shapes out in a row or along a guide curve (carried whole, morphed, or as rigid as possible), united into one region. It also finds a
shape's centerline: smooth curves down the middle of its strokes, each with its radius. Signatures:
[api/outline.md](api/outline.md).

## Offsets

`qaws_offset.h` offsets paths: lines and arcs exactly, other curves by G1 cubics fitted within the tolerance.
Backward runs become the evolute, and one positive-fill union cleans the result. In double a distance check
rebuilds paths that shrank wrongly; in float shrinking paths are always rebuilt in integers. Signatures:
[api/offset.md](api/offset.md).

## Skeletons

`qaws_skeleton.h` computes mitered skeletons and medial axes by a kinetic wavefront in space-time:

- Edges are lines or circular arcs; a line's wavefront is a plane, an arc's a cone.
- An event is three supports meeting: a linear system plus at most one quadratic (a quartic for cones of different
  speeds). Coincident events are taken at once as one generalised event.
- The splice angle runs from pi (the medial axis) to 2 pi (mitered, the default).
- Free-form curves are first made G1 biarc splines; the skeleton is exact for that spline.
- A run that fails its checks returns `QAWS_STATUS_NUMERICAL_FAILURE`.

Signatures: [api/skeleton.md](api/skeleton.md).

## Triangulation

`qaws_triangulate.h` makes planar meshes (`qaws_mesh_2d`) of regions: constrained Delaunay, boundary vertices on the
true curves, refinement, remeshing and constraint curves. Coordinates are snapped to a lattice of 2^-48 of the extent
so orientation and in-circle tests are exact. Signatures: [api/triangulate.md](api/triangulate.md).

## Sampling a region

`qaws_region_sample.h` maps points into a region with an area-keeping map built from the boundary alone (no mesh);
the points are the same with or without an executor. Signatures: [api/region_sample.md](api/region_sample.md).

## Mean value coordinates

`qaws_mean_value.h` gives generalized barycentric coordinates over a region bounded by curves of any kind (concave,
with holes), the curves' control points the handles: interpolating boundary data and deforming points by moving the
handles. Signatures: [api/mean_value.md](api/mean_value.md).

## Stacks

`qaws_stack.h` handles 2.5D shapes as stacks of planar contours at increasing heights, interpolated between them:
sections at any height and Booleans of two stacks level by level. Signatures: [api/stack.md](api/stack.md).

## Regions on surfaces

The same operations on curves traced on a surface or across the faces of a shell: see
[regions_on_surfaces.md](regions_on_surfaces.md).

## Seams and shatter of regions

To cut one region by another and classify the pieces, see [shatter.md](shatter.md).
`qaws_region_seams_2d` and `qaws_region_shatter_create_2d` work on the same paths and fill rules.

## Threading

The path and region functions only read their curves, so they are safe to call from several threads on shared curves.
