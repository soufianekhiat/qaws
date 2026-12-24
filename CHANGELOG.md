# Changelog

All notable changes to Qaws are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions follow
[Semantic Versioning](https://semver.org/).

## [2.0.0] - Unreleased

The first release since 1.0.0. The public API grows
from 135 functions in 33 headers to 702 functions in 85 headers. Every 1.0.0
function, type and macro is still there; 112 functions take their arguments in
a new order, and the binary interface changes. Release notes:
[RELEASE_NOTE_2_0_0.md](RELEASE_NOTE_2_0_0.md).

### Breaking changes

- **One parameter order for every function.** Outputs come first, then
  reports, in-out buffers, the object handle, input buffers (each stride beside
  its buffer), sizes, descriptors, scalars, and last the context, allocator or
  executor. Constructors put the new object first:
  `qaws_curve_create_bezier(&curve, &desc)`. 112 of the 135 functions of 1.0.0
  change order; their parameter types are unchanged, so a compiler that checks
  types finds most stale calls, but two arguments of the same type swap
  silently: review every call. The full old and new orders are in the table
  below. `tools/qaws_api_tool.c` checks the convention (CTest
  `qaws_api_convention`); CONTRIBUTING.md states it.
- **Both precisions in one library.** Every function and type that carries a
  scalar exists as `name_f32` and `name_f64`, so the exported symbol names
  change. `QAWS_SCALAR_IS_FLOAT` no longer selects how the library is built; it
  selects what a caller's unsuffixed names, `qaws_scalar` and the scalar macros
  mean (default 1, f32, as before). Source that uses the unsuffixed names
  compiles unchanged; prebuilt binaries must be rebuilt. `qaws_both.h`
  declares both precisions in one translation unit. The allocator is
  precision-free and exists once, so one allocator serves both precisions.
- **Binary layout.** Enums only gained values at their ends (existing values
  keep their numbers): `qaws_curve_kind` (`VIEW`), `qaws_surface_kind` (14
  kinds, `COONS` to `VIEW`), `qaws_status` (`EXACT_UNSUPPORTED`,
  `EXACT_RANGE_EXCEEDED`, `EXACT_INCOMPATIBLE_SPACE`, `CERTIFICATION_FAILED`,
  `NOT_CONVERGED`, `INVALID_TOPOLOGY`, `CANCELLED`). Three structs grow:
  `qaws_allocator` (sized and aligned allocation and `resize` callbacks after
  the 1.0.0 members; zero them to keep 1.0.0 behaviour),
  `qaws_bspline_fit_desc` (`parameterization` at the end; zero is the 1.0.0
  behaviour) and `qaws_curve_inline` (aligned for `double` and pointers).
  Zero-initialized descriptors keep their 1.0.0 meaning.
- **Allocator alignment.** Blocks a custom allocator returns must be aligned
  to `QAWS_MEMORY_ALIGNMENT` (16 bytes); a misaligned block is given back and
  the call fails with `QAWS_STATUS_ALLOCATION_FAILURE`. 1.0.0 had no such
  requirement (an 8-byte aligned `malloc` on a 32-bit host no longer
  qualifies).
- `QAWS_VERSION` is 20000 (`QAWS_VERSION_STRING` "2.0.0"); the CMake
  replication's package version and SOVERSION follow.

### Added

#### Curves

- Interpolating splines solved from points alone (`qaws_interpolating.h`):
  uniform C2 cubics, Hobby's spline, kappa curves, curvature-matching G2 cubics
  and the S9 spline, open or closed, as a composite of Bezier segments.
- Interpolating splines of a chosen degree, 1 to 16
  (`qaws_curve_create_interpolating_degree`): 2D or 3D points, given or
  chord, centripetal or uniform parameters, natural, clamped or mixed end
  derivatives, open or closed (even degrees closed with joins halfway between
  the points). The solve takes the even derivatives at the joins as unknowns
  and refines a banded system scaled by powers of two: with natural ends
  within a few units of rounding of the exact spline at every degree, the
  same at any scale of the parameters.
- Interpolating surfaces through grids of points
  (`qaws_surface_create_interpolating_grid`): the tensor product of those
  splines, degrees 1 to 16 along each direction, either direction closed, as
  a B-spline surface over [0, 1] x [0, 1].
- Borrowed and prepared curves (`qaws_view.h`): curves evaluated from host
  memory without a copy. A view describes arrays the host owns, a prepared
  object adds what evaluation needs (knots in the computing precision, the span
  table), a borrowed curve wraps it as an ordinary `qaws_curve`
  (`QAWS_CURVE_KIND_VIEW`). Prepared objects can live in caller memory
  (`qaws_curve_prepare_into`, `qaws_curve_prepared_size`).
- Operations: `qaws_curve_extract`, `qaws_curve_fillet_2d`,
  `qaws_curve_chamfer_2d`, `qaws_curve_offset_3d`, `qaws_curve_offset_cubic_2d`
  (the parallel curve as cubic Beziers within a tolerance; cusps become arcs),
  `qaws_curve_match_arc_length`, `qaws_curve_merge_chain`.
- Inspection: `qaws_curve_compute_parameter_at_arc_length`, Hausdorff distance
  (2D, 3D), rotation-minimizing frames, certified closest points, guaranteed
  enclosures of C and its first three derivatives over a parameter interval
  (`qaws_curve_enclose`),
  `qaws_curve_get_control_points`, a surface's NURBS form
  (`qaws_surface_get_nurbs_form`: NURBS, B-spline, Bezier, bilinear and
  biquadratic patches, Coons and Gordon surfaces of polynomial curves, and
  families that give their own), a curve's NURBS
  form (`qaws_curve_get_nurbs_form`: every polynomial or rational family, arcs
  and composites as one knot vector) and `qaws_curve_approximate_nurbs` (a
  cubic B-spline within a tolerance for the others: clothoids, offsets),
  `qaws_surface_approximate_nurbs` (the same for surfaces: a bicubic B-spline
  within a tolerance).
- Adaptive tessellation to tolerances: `qaws_curve_tessellate_2d/3d`.
- Allocator-taking constructors for every family (`_ex` forms in
  `qaws_alloc.h`).

#### Surfaces

- 13 new families, each in its own header: Coons, extrusion, revolution, pipe,
  bilinear, biquadratic, loft, Gordon, offset, trimmed (`qaws_surface_trim.h`,
  with `qaws_surface_trim_contains`, and read back by `qaws_surface_get_trim_base`
  and `qaws_surface_get_trim_loop`), T-spline, subdivision (Catmull-Clark and
  Loop, `qaws_surface_subdiv_get_mesh`), plus borrowed surfaces
  (`qaws_view.h`). `QAWS_SURFACE_KIND_FILLET` is listed in `qaws_surface_kind`, though no qaws
  constructor makes one.
- Inspection: area, bounds, Gaussian and mean curvature, tessellation,
  guaranteed enclosures of S, S_u, S_v and the second derivatives over a
  parameter box (`qaws_surface_enclose`), revolved, extruded, ruled and bilinear
  surfaces included, and arcs and composites among the curves.
- Surface / surface intersection curves by marching with Newton refinement
  (`qaws_surface_intersect.h`).
- Export to Wavefront OBJ (`qaws_surface_export_obj`).

#### Intersections, geodesics, batches

- Curve / plane and curve / surface intersections; geodesics on surfaces by shooting, edge flips and the heat
  method, and geodesic distance fields (`qaws_inspect_intersect.h`).
- Batches over many curves or surfaces through one flattening and one grid:
  closest points (`qaws_curve_batch.h`, `qaws_surface_batch.h`), intersections
  and level crossings of curves (`qaws_curve_batch_intersect.h`), curve /
  surface and surface / surface intersections and ray casts
  (`qaws_surface_batch_intersect.h`). Prepared sets (`qaws_curve_set_*`,
  `qaws_surface_set_*`) keep the flattening between queries.
- Parallel execution through the caller's executor (`qaws_batch_executor.h`;
  qaws has no threads of its own, and results do not depend on the executor).
- Progress and cancellation for long calls (`qaws_progress.h`): a callback
  reporting work done and polled for cancel on the calling thread
  (`QAWS_STATUS_CANCELLED`), through a desc's `progress` member or an `_ex`
  form.

#### 2D regions

- Paths and regions of curves (`qaws_path.h`): ellipse and polyline curves, 2D
  transforms, area, bounds, length, winding, orientation, point location,
  fill rules, and Clipper2's path utilities on point arrays (simplify,
  Ramer-Douglas-Peucker, duplicate and collinear stripping).
- Prepared regions: `qaws_region_create_2d`, `qaws_region_locate_points_2d`
  (many points, an executor and a progress), `qaws_region_destroy_2d`; each
  answer the one `qaws_region_locate_point_2d` gives.
- Clipping (`qaws_clip.h`, `qaws_clip_engine.h`): intersection, union,
  difference and xor of regions bounded by curves of any kind, in the style of
  Clipper2's `ClipperD`, with nested results (depth, parent, holes) and the
  vertices on their source curves; batches of clips. `qaws_boolean_2d` for two
  regions each bounded by one closed curve.
- Exact integer clipping (`qaws_clip_int.h`): Clipper2's `Clipper64` on int64
  polygons, every predicate exact.
- Rectangle clips and Minkowski sums and differences, on curves and on int64
  polygons (`qaws_rectclip.h`).
- Offsets of closed regions and open paths (`qaws_offset.h`): Clipper2's
  `ClipperOffset` and `InflatePaths` on curves, and a port of its integer
  offset for int64 paths.
- Seams and shatter of 2D regions (`qaws_region_seams_2d`,
  `qaws_region_shatter_*` in `qaws_shatter.h`), in the sense of Houdini's
  Boolean "Seam" and "Shatter".
- Area sampling (`qaws_region_sample.h`): points uniform in area, or in
  proportion to a density, over concave regions with holes, from the boundary
  alone.
- Skeletons (`qaws_skeleton.h`): straight, weighted and curved skeletons of
  regions bounded by lines and circular arcs by a kinetic wavefront, their
  faces, roof heights and the offsets they give.
- Triangulation and planar meshes (`qaws_triangulate.h`): constrained Delaunay
  triangulation of regions of curves with Ruppert refinement, constraint
  curves, isotropic remeshing and quadrangulation, boundary and constraint
  vertices kept on their curves; `qaws_mesh_2d` from arrays of triangles and
  quads. Local edits (`qaws_mesh_2d_split_edge`, `split_face`, `flip_edge`,
  `collapse_edge`) keep the triangles counter-clockwise and the boundary and
  constraint edges with their curve parameters; an edit that would fold a
  triangle or break a feature is refused and leaves the mesh unchanged.
  Per-vertex attributes (`qaws_mesh_2d_add_attribute`, `get`, `set`, `remove`,
  `get_attribute_count`) with linear, normalized, nearest and angle rules are
  interpolated by the edits and carried through remeshing and quadrangulation.
- Mean value coordinates (`qaws_mean_value.h`): generalized barycentric
  coordinates over regions bounded by curves (concave, with holes), to
  interpolate boundary data inside or deform a region with its boundary.
- Stacks (`qaws_stack.h`): planar regions at increasing heights, sections at
  any height and Booleans of two stacks level by level.

#### Regions on surfaces

- Curves and regions traced on a parametric surface (`qaws_surface_region.h`):
  geodesics, geodesic arcs, rays, circles and offsets, Booleans
  (`qaws_surface_clip`, `qaws_surface_clip_exact`), areas, sampling, meshing,
  distance queries, medial axes and certified geodesic enclosures.
- The same across the shared edges of a shell (`qaws_shell_region.h`): an atlas
  from patches, trimmed faces or a B-rep, shortest paths, geodesic circles and
  rays crossing faces; an exact Boolean can be installed
  (`qaws_shell_atlas_set_exact_boolean`).
- Seams and shatter of curved surfaces (`qaws_surface_seams_*`,
  `qaws_surface_shatter_*` in `qaws_shatter.h`).

#### Exact kernel (`QAWS_ENABLE_EXACT`, on by default)

- Certified predicates on doubles (`qaws_exact_orient2d`,
  `qaws_exact_orient3d`, `qaws_exact_compare_ratio`), certified winding
  numbers and closest points, exact rational curves and surfaces prepared from
  the float objects (`qaws_exact.h`).
- The layers under them, public for hosts that build their own certified
  algorithms: big integers (`qaws_exact_int.h`), polynomials
  (`qaws_exact_poly.h`), Bernstein root isolation (`qaws_exact_roots.h`),
  resultants and polynomial systems (`qaws_exact_solve.h`), exact curve and
  surface helpers (`qaws_exact_curve.h`, `qaws_exact_surface.h`).

#### Differentiation

- Forward (tangent) and reverse (adjoint) derivatives of curve and surface
  evaluation, of geometric quantities (`qaws_diff_geometry.h`), of implicit
  operations such as closest points, extrema, inflections and intersections
  (`qaws_diff_ops.h`), of the geometry-building operations as linear maps
  (`qaws_diff_map.h`: conversions, degree changes, fitting, split, join,
  offset) and of inverse-CDF sampling, with Hessian-vector products
  (`qaws_diff_sampling.h`). See `docs/differentiation.md`.

#### B-reps, motions, transforms

- B-rep shells (`qaws_brep.h`): faces bounded by oriented edges between
  vertices, surface area, volume, Euler characteristic.
- Operations on them (`qaws_brep_ops.h`): sewing, Booleans, cutting by a
  sheet, merging faces, trimming faces by their edges, rounding edges by a
  rolling ball.
- Motions over t in [0, 1] (`qaws_motion.h`): rigid from two poses, along a 3D
  curve (with rotation-minimizing frames), per vertex, or per vertex read from
  host memory at each evaluation.
- Placements without shear (`qaws_transform.h`): scale per axis, then
  rotation, then translation; points forward and inverse.

#### Memory

- `qaws_allocator.h`: sized and aligned allocation and resize callbacks
  (`qaws_allocator_extended`), a process default, per-thread allocators and a
  per-thread scratch allocator, arenas (`qaws_arena_init`,
  `qaws_arena_reset`). Freed blocks from 4 KB to 1 MB are kept for reuse, 16 MB
  in all by default (`qaws_set_kept_memory_limit`,
  `qaws_release_kept_memory`).
- Scalar helpers for the current precision: `qaws_min`, `qaws_max`,
  `qaws_clamp`, `qaws_lerp` (`qaws_precision.h`).

#### Build

- Sharpmake is the build of record: projects `Qaws` (static library),
  `QawsTests` and `QawsAmalgam` (the generated `qaws.h` + `qaws.c` pair), in
  configurations `{Debug,Release}_{f32,f64}[_simd]`. Every configuration
  compiles each source twice through generated wrappers, once per precision,
  so the library holds both; the scalar of a configuration only sets what the
  tests' unsuffixed names mean. The exact kernel is always compiled. SIMD
  configurations add AVX2 batch evaluation (`src/qaws/batch/`).
- CMake replicates the Sharpmake build for hosts that use it, with matching
  options: `QAWS_ENABLE_EXACT` (default on), `QAWS_ENABLE_SIMD`,
  `QAWS_UNITY_BUILD` (one translation unit per precision),
  `QAWS_AMALGAMATION` and `QAWS_TEST_AMALGAMATION`. See `docs/building.md`.
- `tools/qaws_api_tool.c` generates `qaws_names.h` and checks the parameter
  convention (CTest `qaws_api_names`, `qaws_api_convention`).

### Changed

- Batched evaluation of B-spline and NURBS curves and surfaces of degree 1 to 5
  (`qaws_curve_evaluate_batch_2d/3d`, `qaws_surface_evaluate_batch`) computes
  the basis functions of a SIMD register's worth of parameters at once, reusing
  spans across sorted parameters: curves 1.8 to 2.6 times faster, surfaces 1.2
  to 2.1, each result equal bit for bit to the one-point evaluation.

### Fixed

- `qaws_curve_fit_bspline` solves in double about the first point, an
  interpolation (as many control points as points) through its square
  collocation system rather than the normal equations, refined twice, with a
  pivot test relative to the matrix: degree 9 through 200 points near 1e5
  missed them by 2.6e-7 and now by the coordinates' rounding, and degree 13
  through 200 points, refused as singular, now builds.

- `qaws_curve_compute_bounds_2d/3d` on Bezier, rational Bezier, B-spline and
  NURBS curves returns the true box (each span's ends and the roots of each
  coordinate's derivative); 64 samples per span could miss an extreme between
  them. 12 times faster on a 64-point cubic.
- `qaws_surface_seams_create` and `qaws_surface_shatter_create` on a surface closed
  in a direction (a periodic tube): a seam crossing the parameter's wrap was
  filled in back round the whole domain, so a sheet cut by a tube came out in
  eight pieces instead of the disc and the rest. The points between two seam
  points now go the short way across the wrap.

### Removed

- Nothing from 1.0.0.

### Parameter order: 1.0.0 to 2.0.0

<details>
<summary>The 112 functions whose arguments moved (names as declared)</summary>

| Function | 1.0.0 order | 2.0.0 order |
|---|---|---|
| `qaws_arc_prepare_2d` | center, radius_x, radius_y, start_angle, end_angle, out_axis_u, out_axis_v, out_theta_start, out_theta_range | out_axis_u, out_axis_v, out_theta_start, out_theta_range, center, radius_x, radius_y, start_angle, end_angle |
| `qaws_arc_prepare_3d` | center, normal, radius_x, radius_y, start_angle, end_angle, out_axis_u, out_axis_v, out_theta_start, out_theta_range | out_axis_u, out_axis_v, out_theta_start, out_theta_range, center, normal, radius_x, radius_y, start_angle, end_angle |
| `qaws_bezier_get_control_points` | curve, out_control_points, point_capacity, out_point_count | out_control_points, out_point_count, curve, point_capacity |
| `qaws_bezier_prepare_deriv_2d` | control_points, degree, out_d1_cp, out_d2_cp, out_d3_cp | out_d1_cp, out_d2_cp, out_d3_cp, control_points, degree |
| `qaws_bezier_prepare_deriv_3d` | control_points, degree, out_d1_cp, out_d2_cp, out_d3_cp | out_d1_cp, out_d2_cp, out_d3_cp, control_points, degree |
| `qaws_bspline_get_knots` | curve, out_knots, knot_capacity, out_knot_count | out_knots, out_knot_count, curve, knot_capacity |
| `qaws_catmull_rom_prepare_2d` | points, point_count, param, closed, out_a, out_b, out_c, out_d, out_span_count | out_a, out_b, out_c, out_d, out_span_count, points, point_count, param, closed |
| `qaws_catmull_rom_prepare_3d` | points, point_count, param, closed, out_a, out_b, out_c, out_d, out_span_count | out_a, out_b, out_c, out_d, out_span_count, points, point_count, param, closed |
| `qaws_curve_compute_arc_length` | curve, parameter_min, parameter_max, out_length | out_length, curve, parameter_min, parameter_max |
| `qaws_curve_compute_bounds_2d` | curve, out_min, out_max | out_min, out_max, curve |
| `qaws_curve_compute_bounds_3d` | curve, out_min, out_max | out_min, out_max, curve |
| `qaws_curve_compute_curvature_2d` | curve, parameter, out_curvature | out_curvature, curve, parameter |
| `qaws_curve_compute_curvature_3d` | curve, parameter, out_curvature | out_curvature, curve, parameter |
| `qaws_curve_compute_curvature_comb_2d` | curve, sample_count, out_samples, sample_capacity | out_samples, curve, sample_count, sample_capacity |
| `qaws_curve_compute_curvature_comb_3d` | curve, sample_count, out_samples, sample_capacity | out_samples, curve, sample_count, sample_capacity |
| `qaws_curve_compute_frenet_frame_3d` | curve, parameter, out_tangent, out_normal, out_binormal | out_tangent, out_normal, out_binormal, curve, parameter |
| `qaws_curve_compute_normal_2d` | curve, parameter, out_normal | out_normal, curve, parameter |
| `qaws_curve_compute_speed` | curve, parameter, out_speed | out_speed, curve, parameter |
| `qaws_curve_compute_tangent_2d` | curve, parameter, out_tangent | out_tangent, curve, parameter |
| `qaws_curve_compute_tangent_3d` | curve, parameter, out_tangent | out_tangent, curve, parameter |
| `qaws_curve_compute_torsion_3d` | curve, parameter, out_torsion | out_torsion, curve, parameter |
| `qaws_curve_compute_winding_number_2d` | curve, point, out_winding_number | out_winding_number, curve, point |
| `qaws_curve_convert_bezier_to_bspline` | curve, out_bspline | out_bspline, curve |
| `qaws_curve_convert_bspline_to_nurbs` | curve, out_nurbs | out_nurbs, curve |
| `qaws_curve_convert_catmull_rom_to_bezier` | curve, span_index, out_bezier | out_bezier, curve, span_index |
| `qaws_curve_convert_hermite_to_bezier` | curve, span_index, out_bezier | out_bezier, curve, span_index |
| `qaws_curve_create_arc` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_bezier` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_bezier_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_bspline` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_bspline_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_catmull_rom` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_catmull_rom_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_clothoid` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_composite` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_hermite` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_hermite_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_nurbs` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_nurbs_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_polynomial` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_rational_bezier` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_subdivision` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_trajectory` | desc, out_curve | out_curve, desc |
| `qaws_curve_create_trajectory_ex` | desc, allocator, out_curve | out_curve, desc, allocator |
| `qaws_curve_create_yuksel` | desc, out_curve | out_curve, desc |
| `qaws_curve_elevate_degree` | curve, out_elevated | out_elevated, curve |
| `qaws_curve_evaluate_2d` | curve, parameter, eval_flags, out_result | out_result, curve, parameter, eval_flags |
| `qaws_curve_evaluate_3d` | curve, parameter, eval_flags, out_result | out_result, curve, parameter, eval_flags |
| `qaws_curve_evaluate_batch_2d` | curve, parameters, count, eval_flags, out_results | out_results, curve, parameters, count, eval_flags |
| `qaws_curve_evaluate_batch_3d` | curve, parameters, count, eval_flags, out_results | out_results, curve, parameters, count, eval_flags |
| `qaws_curve_evaluate_span_2d` | curve, span_index, local_parameter, eval_flags, out_result | out_result, curve, span_index, local_parameter, eval_flags |
| `qaws_curve_evaluate_span_3d` | curve, span_index, local_parameter, eval_flags, out_result | out_result, curve, span_index, local_parameter, eval_flags |
| `qaws_curve_export_svg_path` | curve, out_path_data, capacity, out_length, sample_count | out_path_data, out_length, curve, capacity, sample_count |
| `qaws_curve_find_closest_parameter_2d` | curve, point, out_parameter | out_parameter, curve, point |
| `qaws_curve_find_closest_parameter_3d` | curve, point, out_parameter | out_parameter, curve, point |
| `qaws_curve_find_extrema` | curve, axis, out_parameters, parameter_capacity, out_count | out_parameters, out_count, curve, parameter_capacity, axis |
| `qaws_curve_find_inflection_points` | curve, out_parameters, parameter_capacity, out_count | out_parameters, out_count, curve, parameter_capacity |
| `qaws_curve_find_intersections_2d` | curve_a, curve_b, out_intersections, intersection_capacity, out_count | out_intersections, out_count, curve_a, curve_b, intersection_capacity |
| `qaws_curve_find_intersections_3d` | curve_a, curve_b, out_intersections, intersection_capacity, out_count | out_intersections, out_count, curve_a, curve_b, intersection_capacity |
| `qaws_curve_find_self_intersections_2d` | curve, out_intersections, intersection_capacity, out_count | out_intersections, out_count, curve, intersection_capacity |
| `qaws_curve_find_self_intersections_3d` | curve, out_intersections, intersection_capacity, out_count | out_intersections, out_count, curve, intersection_capacity |
| `qaws_curve_fit_bspline` | desc, out_curve | out_curve, desc |
| `qaws_curve_get_sample_count` | curve, desc, out_sample_count | out_sample_count, curve, desc |
| `qaws_curve_get_span_continuity` | curve, boundary_index, out_continuity | out_continuity, curve, boundary_index |
| `qaws_curve_init_bezier_inline` | desc, out | out, desc |
| `qaws_curve_init_polynomial_inline` | desc, out | out, desc |
| `qaws_curve_join` | curve_a, curve_b, out_joined | out_joined, curve_a, curve_b |
| `qaws_curve_offset_2d` | curve, distance, trim, out_curves, curve_capacity, out_count | out_curves, out_count, curve, curve_capacity, distance, trim |
| `qaws_curve_reduce_degree` | curve, out_reduced | out_reduced, curve |
| `qaws_curve_reparameterize_arc_length` | curve, table_resolution, out_curve | out_curve, curve, table_resolution |
| `qaws_curve_reverse` | curve, out_reversed | out_reversed, curve |
| `qaws_curve_sample_2d` | curve, desc, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, position_capacity, desc |
| `qaws_curve_sample_3d` | curve, desc, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, position_capacity, desc |
| `qaws_curve_sample_curvature_weighted_2d` | curve, sample_count, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, sample_count, position_capacity |
| `qaws_curve_sample_curvature_weighted_3d` | curve, sample_count, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, sample_count, position_capacity |
| `qaws_curve_sample_eval_2d` | curve, desc, out_samples, sample_capacity, out_sample_count | out_samples, out_sample_count, curve, sample_capacity, desc |
| `qaws_curve_sample_eval_3d` | curve, desc, out_samples, sample_capacity, out_sample_count | out_samples, out_sample_count, curve, sample_capacity, desc |
| `qaws_curve_sample_feature_preserving_2d` | curve, base_sample_count, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, base_sample_count, position_capacity |
| `qaws_curve_sample_feature_preserving_3d` | curve, base_sample_count, out_positions, position_capacity, out_position_count | out_positions, out_position_count, curve, base_sample_count, position_capacity |
| `qaws_curve_split` | curve, parameter, out_left, out_right | out_left, out_right, curve, parameter |
| `qaws_hermite_prepare_2d` | points, tangents, point_count, out_a, out_b, out_c, out_d | out_a, out_b, out_c, out_d, points, tangents, point_count |
| `qaws_hermite_prepare_3d` | points, tangents, point_count, out_a, out_b, out_c, out_d | out_a, out_b, out_c, out_d, points, tangents, point_count |
| `qaws_nurbs_get_weights` | curve, out_weights, weight_capacity, out_weight_count | out_weights, out_weight_count, curve, weight_capacity |
| `qaws_polyline_export_2d` | curve, sample_count, sampling, out_points, out_count | out_points, out_count, curve, sample_count, sampling |
| `qaws_polyline_export_3d` | curve, sample_count, sampling, out_points, out_count | out_points, out_count, curve, sample_count, sampling |
| `qaws_polyline_import_catmull_rom` | dimension, points, point_count, parameterization, closed, out_curve | out_curve, points, dimension, point_count, parameterization, closed |
| `qaws_polyline_import_trajectory` | dimension, points, point_count, closed, out_curve | out_curve, points, dimension, point_count, closed |
| `qaws_rational_bezier_prepare_2d` | control_points, weights, degree, out_weighted_cp | out_weighted_cp, control_points, weights, degree |
| `qaws_rational_bezier_prepare_3d` | control_points, weights, degree, out_weighted_cp | out_weighted_cp, control_points, weights, degree |
| `qaws_surface_create_bezier` | desc, out_surface | out_surface, desc |
| `qaws_surface_create_bezier_ex` | desc, allocator, out_surface | out_surface, desc, allocator |
| `qaws_surface_create_bspline` | desc, out_surface | out_surface, desc |
| `qaws_surface_create_bspline_ex` | desc, allocator, out_surface | out_surface, desc, allocator |
| `qaws_surface_create_nurbs` | desc, out_surface | out_surface, desc |
| `qaws_surface_create_nurbs_ex` | desc, allocator, out_surface | out_surface, desc, allocator |
| `qaws_surface_create_ruled` | desc, out_surface | out_surface, desc |
| `qaws_surface_create_swept` | desc, out_surface | out_surface, desc |
| `qaws_surface_evaluate` | surface, u, v, eval_flags, out_result | out_result, surface, u, v, eval_flags |
| `qaws_surface_evaluate_batch` | surface, u_params, v_params, count, eval_flags, out_results | out_results, surface, u_params, v_params, count, eval_flags |
| `qaws_surface_get_normal` | surface, u, v, out_normal | out_normal, surface, u, v |
| `qaws_surface_sample` | surface, u_count, v_count, out_positions, position_capacity, out_position_count | out_positions, out_position_count, surface, u_count, v_count, position_capacity |
| `qaws_trajectory_prepare_2d` | positions, times, key_count, degree, closed, out_a, out_b, out_c, out_d, out_span_count | out_a, out_b, out_c, out_d, out_span_count, positions, times, key_count, degree, closed |
| `qaws_trajectory_prepare_3d` | positions, times, key_count, degree, closed, out_a, out_b, out_c, out_d, out_span_count | out_a, out_b, out_c, out_d, out_span_count, positions, times, key_count, degree, closed |
| `qaws_traversal_advance_2d` | traversal, delta_time, eval_flags, out_result | out_result, traversal, delta_time, eval_flags |
| `qaws_traversal_advance_3d` | traversal, delta_time, eval_flags, out_result | out_result, traversal, delta_time, eval_flags |
| `qaws_traversal_create` | curve, desc, out_traversal | out_traversal, curve, desc |
| `qaws_traversal_create_multi` | curves, curve_count, desc, out_traversal | out_traversal, curves, curve_count, desc |
| `qaws_traversal_evaluate_2d` | traversal, input_value, eval_flags, out_result | out_result, traversal, input_value, eval_flags |
| `qaws_traversal_evaluate_3d` | traversal, input_value, eval_flags, out_result | out_result, traversal, input_value, eval_flags |
| `qaws_traversal_map_distance_to_parameter` | traversal, distance_value, out_parameter | out_parameter, traversal, distance_value |
| `qaws_traversal_map_parameter_to_distance` | traversal, parameter, out_distance | out_distance, traversal, parameter |
| `qaws_traversal_map_time_to_parameter` | traversal, time_value, out_parameter | out_parameter, traversal, time_value |

</details>

### New functions by header

<details>
<summary>563 functions new since 1.0.0 (each also as <code>_f32</code> and <code>_f64</code>)</summary>

- `qaws_alloc.h` (21): `qaws_curve_create_arc_ex`, `qaws_curve_create_clothoid_ex`, `qaws_curve_create_composite_ex`, `qaws_curve_create_polynomial_ex`, `qaws_curve_create_rational_bezier_ex`, `qaws_curve_create_subdivision_ex`, `qaws_curve_create_yuksel_ex`, `qaws_surface_create_bilinear_ex`, `qaws_surface_create_biquadratic_ex`, `qaws_surface_create_coons_ex`, `qaws_surface_create_extrusion_ex`, `qaws_surface_create_gordon_ex`, `qaws_surface_create_loft_ex`, `qaws_surface_create_offset_ex`, `qaws_surface_create_pipe_ex`, `qaws_surface_create_revolution_ex`, `qaws_surface_create_ruled_ex`, `qaws_surface_create_subdiv_ex`, `qaws_surface_create_swept_ex`, `qaws_surface_create_trimmed_ex`, `qaws_surface_create_tspline_ex`
- `qaws_allocator.h` (10): `qaws_allocator_extended`, `qaws_arena_init`, `qaws_arena_reset`, `qaws_exchange_thread_allocator`, `qaws_exchange_thread_scratch_allocator`, `qaws_get_thread_allocator`, `qaws_release_kept_memory`, `qaws_set_default_allocator`, `qaws_set_kept_memory_limit`, `qaws_set_thread_allocator`
- `qaws_boolean_2d.h` (1): `qaws_boolean_2d`
- `qaws_brep.h` (21): `qaws_brep_add_edge`, `qaws_brep_add_face`, `qaws_brep_add_vertex`, `qaws_brep_compute_surface_area`, `qaws_brep_compute_volume`, `qaws_brep_create`, `qaws_brep_destroy`, `qaws_brep_euler_characteristic`, `qaws_brep_get_edge_count`, `qaws_brep_get_edge_faces`, `qaws_brep_get_edge_vertices`, `qaws_brep_get_face_count`, `qaws_brep_get_face_edges`, `qaws_brep_get_face_halfedge`, `qaws_brep_get_face_surface`, `qaws_brep_get_halfedge`, `qaws_brep_get_vertex_count`, `qaws_brep_get_vertex_edges`, `qaws_brep_get_vertex_faces`, `qaws_brep_get_vertex_position`, `qaws_brep_validate`
- `qaws_clip.h` (9): `qaws_clip_result_destroy`, `qaws_clip_result_get_depth`, `qaws_clip_result_get_open_path`, `qaws_clip_result_get_open_path_count`, `qaws_clip_result_get_parent`, `qaws_clip_result_get_path`, `qaws_clip_result_get_path_count`, `qaws_clip_result_get_vertices`, `qaws_clip_result_is_hole`
- `qaws_clip_engine.h` (4): `qaws_clip_boolean`, `qaws_clip_execute`, `qaws_clip_execute_batch`, `qaws_clip_execute_ex`
- `qaws_clip_int.h` (12): `qaws_clip_int_execute`, `qaws_clip_int_execute_batch`, `qaws_clip_int_result_destroy`, `qaws_clip_int_result_get_depth`, `qaws_clip_int_result_get_open_path`, `qaws_clip_int_result_get_open_path_count`, `qaws_clip_int_result_get_parent`, `qaws_clip_int_result_get_path`, `qaws_clip_int_result_get_path_count`, `qaws_clip_int_result_get_path_exact`, `qaws_clip_int_result_is_hole`, `qaws_path_int_area2`
- `qaws_curve_batch.h` (6): `qaws_curve_batch_find_closest`, `qaws_curve_set_create`, `qaws_curve_set_destroy`, `qaws_curve_set_find_closest`, `qaws_curve_set_find_closest_ex`, `qaws_curve_set_get_segment_count`
- `qaws_curve_batch_intersect.h` (7): `qaws_curve_batch_find_intersections_2d`, `qaws_curve_batch_find_intersections_3d`, `qaws_curve_batch_find_level_crossings`, `qaws_curve_set_find_intersections_2d`, `qaws_curve_set_find_intersections_2d_ex`, `qaws_curve_set_find_intersections_3d`, `qaws_curve_set_find_intersections_3d_ex`
- `qaws_diff.h` (44): `qaws_curve_build_support_index`, `qaws_curve_clone_with_fields`, `qaws_curve_describe_fields`, `qaws_curve_diff_children`, `qaws_curve_eval_adjoint_2d`, `qaws_curve_eval_adjoint_3d`, `qaws_curve_eval_batch_adjoint_2d`, `qaws_curve_eval_batch_adjoint_3d`, `qaws_curve_eval_batch_tangent2_2d`, `qaws_curve_eval_batch_tangent2_3d`, `qaws_curve_eval_batch_tangent_2d`, `qaws_curve_eval_batch_tangent_3d`, `qaws_curve_eval_tangent_2d`, `qaws_curve_eval_tangent_3d`, `qaws_curve_get_coordinate_kind`, `qaws_curve_get_diff_capabilities`, `qaws_curve_get_diff_class`, `qaws_curve_local_support`, `qaws_curve_read_field`, `qaws_diff_context_init`, `qaws_diff_field_from_name`, `qaws_diff_field_name`, `qaws_diff_report_reset`, `qaws_diff_views_clear`, `qaws_diff_views_find`, `qaws_field_view_make`, `qaws_param_key_compare`, `qaws_param_key_make`, `qaws_param_key_parse`, `qaws_param_key_prepend_child`, `qaws_param_key_to_string`, `qaws_surface_build_support_index`, `qaws_surface_describe_fields`, `qaws_surface_diff_children`, `qaws_surface_eval_adjoint`, `qaws_surface_eval_batch_adjoint`, `qaws_surface_eval_batch_tangent`, `qaws_surface_eval_batch_tangent2`, `qaws_surface_eval_jet`, `qaws_surface_eval_tangent`, `qaws_surface_get_diff_capabilities`, `qaws_surface_get_diff_class`, `qaws_surface_local_support`, `qaws_surface_read_field`
- `qaws_diff_geometry.h` (6): `qaws_curve_geometry_adjoint_2d`, `qaws_curve_geometry_adjoint_3d`, `qaws_curve_geometry_eval_2d`, `qaws_curve_geometry_eval_3d`, `qaws_surface_geometry_adjoint`, `qaws_surface_geometry_eval`
- `qaws_convert.h` (2): `qaws_curve_approximate_nurbs`, `qaws_surface_approximate_nurbs`
- `qaws_diff_map.h` (16): `qaws_curve_convert_bezier_to_bspline_diff`, `qaws_curve_convert_bspline_to_nurbs_diff`, `qaws_curve_convert_hermite_to_bezier_diff`, `qaws_curve_elevate_degree_diff`, `qaws_curve_fit_bspline_diff`, `qaws_curve_join_diff`, `qaws_curve_offset_3d_diff`, `qaws_curve_reduce_degree_diff`, `qaws_curve_split_diff`, `qaws_diff_map_adjoint`, `qaws_diff_map_destroy`, `qaws_diff_map_get_entries`, `qaws_diff_map_get_kind`, `qaws_diff_map_input_count`, `qaws_diff_map_output_count`, `qaws_diff_map_tangent`
- `qaws_diff_ops.h` (14): `qaws_curve_closest_point_adjoint`, `qaws_curve_closest_point_tangent`, `qaws_curve_extremum_adjoint`, `qaws_curve_extremum_tangent`, `qaws_curve_inflection_adjoint`, `qaws_curve_inflection_tangent`, `qaws_curve_pair_point_adjoint`, `qaws_curve_pair_point_tangent`, `qaws_curve_plane_point_adjoint`, `qaws_curve_plane_point_tangent`, `qaws_surface_closest_point_adjoint`, `qaws_surface_closest_point_tangent`, `qaws_surface_curve_point_adjoint`, `qaws_surface_curve_point_tangent`
- `qaws_diff_sampling.h` (7): `qaws_curve_cdf_sample_adjoint`, `qaws_curve_cdf_sample_hvp`, `qaws_curve_cdf_sample_tangent`, `qaws_surface_cdf_sample_adjoint`, `qaws_surface_cdf_sample_hvp`, `qaws_surface_cdf_sample_tangent`, `qaws_traversal_cdf_targets`
- `qaws_exact.h` (17): `qaws_exact_compare_ratio`, `qaws_exact_curve_batch_closest`, `qaws_exact_curve_destroy`, `qaws_exact_curve_evaluate`, `qaws_exact_curve_prepare`, `qaws_exact_curve_span_bezier`, `qaws_exact_curve_span_count`, `qaws_exact_desc_default`, `qaws_exact_orient2d`, `qaws_exact_orient3d`, `qaws_exact_surface_batch_closest`, `qaws_exact_surface_destroy`, `qaws_exact_surface_evaluate`, `qaws_exact_surface_patch_bezier`, `qaws_exact_surface_patch_count`, `qaws_exact_surface_prepare`, `qaws_exact_winding_2d`
- `qaws_exact_curve.h` (9): `qaws_exact_blossom`, `qaws_exact_clear_denominators`, `qaws_exact_curve_eval_rational`, `qaws_exact_homogeneous_derivative`, `qaws_exact_param_shift_for`, `qaws_exact_quantize`, `qaws_exact_span_box`, `qaws_exact_span_param_to_double`, `qaws_exact_winding_2d_hom`
- `qaws_exact_int.h` (23): `qaws_exact_int_add`, `qaws_exact_int_bits`, `qaws_exact_int_cmp`, `qaws_exact_int_cmp_abs`, `qaws_exact_int_ctz`, `qaws_exact_int_divexact_u32`, `qaws_exact_int_divmod`, `qaws_exact_int_from_i64`, `qaws_exact_int_from_text`, `qaws_exact_int_gcd`, `qaws_exact_int_is_zero`, `qaws_exact_int_mul`, `qaws_exact_int_mul_i64`, `qaws_exact_int_neg`, `qaws_exact_int_shl`, `qaws_exact_int_shr`, `qaws_exact_int_sign`, `qaws_exact_int_sub`, `qaws_exact_int_to_double`, `qaws_exact_int_to_text`, `qaws_exact_int_zero`, `qaws_exact_ratio_to_double`, `qaws_exact_split_double`
- `qaws_exact_poly.h` (16): `qaws_exact_binom64`, `qaws_exact_poly_acc`, `qaws_exact_poly_const`, `qaws_exact_poly_derivative`, `qaws_exact_poly_det`, `qaws_exact_poly_div_exact`, `qaws_exact_poly_from_bernstein`, `qaws_exact_poly_gcd`, `qaws_exact_poly_is_zero`, `qaws_exact_poly_mul`, `qaws_exact_poly_pad`, `qaws_exact_poly_scale`, `qaws_exact_poly_squarefree`, `qaws_exact_poly_to_bernstein`, `qaws_exact_poly_trim`, `qaws_exact_poly_zero`
- `qaws_exact_roots.h` (4): `qaws_exact_bernstein_isolate`, `qaws_exact_bernstein_refine`, `qaws_exact_bernstein_restrict`, `qaws_exact_bernstein_restrict_pair`
- `qaws_exact_solve.h` (9): `qaws_exact_bezout`, `qaws_exact_bezout_poly`, `qaws_exact_det_cofactors`, `qaws_exact_ratio_enclose`, `qaws_exact_solve3`, `qaws_exact_solve3_to`, `qaws_exact_solve_system`, `qaws_exact_solve_system_multiple`, `qaws_exact_substitute`
- `qaws_exact_surface.h` (3): `qaws_exact_patch_box`, `qaws_exact_surface_eval_rational`, `qaws_exact_surface_normal_rational`
- `qaws_export.h` (1): `qaws_surface_export_obj`
- `qaws_inspect.h` (20): `qaws_curve_compute_hausdorff_distance_3d`, `qaws_curve_compute_parameter_at_arc_length`, `qaws_curve_compute_rotation_minimizing_frames_3d`, `qaws_curve_enclose`, `qaws_curve_find_closest_point_certified_2d`, `qaws_curve_find_closest_point_certified_3d`, `qaws_curve_get_control_points`, `qaws_curve_get_nurbs_form`, `qaws_surface_compute_area`, `qaws_surface_compute_bounds`, `qaws_surface_compute_gaussian_curvature`, `qaws_surface_compute_mean_curvature`, `qaws_surface_compute_principal_curvatures`, `qaws_surface_enclose`, `qaws_surface_find_closest_point`, `qaws_surface_find_closest_point_certified`, `qaws_surface_get_nurbs_form`, `qaws_surface_project_curve`, `qaws_surface_tessellate`, `qaws_surface_tessellate_adaptive`
- `qaws_inspect_intersect.h` (6): `qaws_curve_find_plane_intersections`, `qaws_surface_compute_geodesic`, `qaws_surface_compute_geodesic_distance`, `qaws_surface_compute_geodesic_flip`, `qaws_surface_compute_geodesic_heat`, `qaws_surface_find_curve_intersections`
- `qaws_interpolating.h` (3): `qaws_curve_create_interpolating_degree`, `qaws_curve_create_interpolating_spline`, `qaws_surface_create_interpolating_grid`
- `qaws_mean_value.h` (8): `qaws_mean_value_coordinates`, `qaws_mean_value_create`, `qaws_mean_value_deform`, `qaws_mean_value_deform_ex`, `qaws_mean_value_destroy`, `qaws_mean_value_get_handle`, `qaws_mean_value_get_handle_count`, `qaws_mean_value_interpolate`
- `qaws_motion.h` (10): `qaws_motion_create_curve`, `qaws_motion_create_curve_frames`, `qaws_motion_create_poses`, `qaws_motion_create_vertices`, `qaws_motion_create_vertices_borrowed`, `qaws_motion_destroy`, `qaws_motion_evaluate`, `qaws_motion_get_vertex_count`, `qaws_motion_is_per_vertex`, `qaws_motion_transform_points`
- `qaws_offset.h` (6): `qaws_offset_execute`, `qaws_offset_execute_batch`, `qaws_offset_int_execute`, `qaws_offset_int_execute_batch`, `qaws_offset_int_paths`, `qaws_offset_paths`
- `qaws_operations.h` (7): `qaws_curve_chamfer_2d`, `qaws_curve_extract`, `qaws_curve_fillet_2d`, `qaws_curve_match_arc_length`, `qaws_curve_merge_chain`, `qaws_curve_offset_3d`, `qaws_curve_offset_cubic_2d`
- `qaws_path.h` (18): `qaws_curve_create_ellipse_2d`, `qaws_curve_create_polyline_2d`, `qaws_curve_transform_2d`, `qaws_fill_rule_inside`, `qaws_path_compute_area_2d`, `qaws_path_compute_bounds_2d`, `qaws_path_compute_length_2d`, `qaws_path_compute_winding_2d`, `qaws_path_is_positive_2d`, `qaws_polyline_rdp_2d`, `qaws_polyline_simplify_2d`, `qaws_polyline_strip_duplicates_2d`, `qaws_polyline_trim_collinear_2d`, `qaws_region_compute_area_2d`, `qaws_region_create_2d`, `qaws_region_destroy_2d`, `qaws_region_locate_point_2d`, `qaws_region_locate_points_2d`
- `qaws_precision.h` (4): `qaws_clamp`, `qaws_lerp`, `qaws_max`, `qaws_min`
- `qaws_rectclip.h` (8): `qaws_minkowski_diff_2d`, `qaws_minkowski_diff_int`, `qaws_minkowski_sum_2d`, `qaws_minkowski_sum_int`, `qaws_rect_clip_2d`, `qaws_rect_clip_int`, `qaws_rect_clip_lines_2d`, `qaws_rect_clip_lines_int`
- `qaws_region_sample.h` (10): `qaws_region_sampler_area_left`, `qaws_region_sampler_contains`, `qaws_region_sampler_create`, `qaws_region_sampler_destroy`, `qaws_region_sampler_generate`, `qaws_region_sampler_get_area`, `qaws_region_sampler_get_mass`, `qaws_region_sampler_map`, `qaws_region_sampler_map_many`, `qaws_region_sampler_mass_left`
- `qaws_sampling.h` (2): `qaws_curve_tessellate_2d`, `qaws_curve_tessellate_3d`
- `qaws_shatter.h` (13): `qaws_region_seams_2d`, `qaws_region_shatter_create_2d`, `qaws_region_shatter_destroy`, `qaws_region_shatter_get`, `qaws_region_shatter_get_count`, `qaws_surface_seams_create`, `qaws_surface_seams_destroy`, `qaws_surface_seams_get`, `qaws_surface_seams_get_count`, `qaws_surface_shatter_create`, `qaws_surface_shatter_destroy`, `qaws_surface_shatter_get`, `qaws_surface_shatter_get_count`
- `qaws_shell_region.h` (35): `qaws_shell_atlas_create`, `qaws_shell_atlas_create_from_brep`, `qaws_shell_atlas_create_trimmed`, `qaws_shell_atlas_destroy`, `qaws_shell_atlas_get_edge_count`, `qaws_shell_atlas_get_face`, `qaws_shell_atlas_get_face_count`, `qaws_shell_atlas_set_exact_boolean`, `qaws_shell_curve_create_geodesic_circle`, `qaws_shell_curve_create_geodesic_ray`, `qaws_shell_curve_create_shortest_path`, `qaws_shell_curve_destroy`, `qaws_shell_curve_get_length`, `qaws_shell_curve_get_run`, `qaws_shell_curve_get_run_count`, `qaws_shell_curve_is_closed`, `qaws_shell_exp`, `qaws_shell_mesh_destroy`, `qaws_shell_mesh_get_triangle`, `qaws_shell_mesh_get_triangle_count`, `qaws_shell_mesh_get_triangle_face`, `qaws_shell_mesh_get_vertex`, `qaws_shell_mesh_get_vertex_count`, `qaws_shell_region_clip`, `qaws_shell_region_contains`, `qaws_shell_region_create`, `qaws_shell_region_create_geodesic_disk`, `qaws_shell_region_create_whole`, `qaws_shell_region_destroy`, `qaws_shell_region_get_area`, `qaws_shell_region_get_face`, `qaws_shell_region_get_perimeter`, `qaws_shell_region_offset`, `qaws_shell_region_sample`, `qaws_shell_region_triangulate`
- `qaws_skeleton.h` (12): `qaws_skeleton_create`, `qaws_skeleton_destroy`, `qaws_skeleton_evaluate_arc`, `qaws_skeleton_get_arc`, `qaws_skeleton_get_arc_count`, `qaws_skeleton_get_arc_curve`, `qaws_skeleton_get_face`, `qaws_skeleton_get_face_count`, `qaws_skeleton_get_max_time`, `qaws_skeleton_get_node`, `qaws_skeleton_get_node_count`, `qaws_skeleton_offset`
- `qaws_stack.h` (6): `qaws_stack_boolean_2d`, `qaws_stack_result_destroy`, `qaws_stack_result_get_level`, `qaws_stack_result_get_level_count`, `qaws_stack_result_get_z`, `qaws_stack_section_2d`
- `qaws_surface_batch.h` (6): `qaws_surface_batch_find_closest`, `qaws_surface_set_create`, `qaws_surface_set_destroy`, `qaws_surface_set_find_closest`, `qaws_surface_set_find_closest_ex`, `qaws_surface_set_get_patch_count`
- `qaws_surface_batch_intersect.h` (9): `qaws_curve_set_find_surface_intersections`, `qaws_curve_set_find_surface_intersections_ex`, `qaws_curve_surface_batch_find_intersections`, `qaws_surface_batch_find_intersections`, `qaws_surface_batch_raycast`, `qaws_surface_set_find_intersections`, `qaws_surface_set_find_intersections_ex`, `qaws_surface_set_raycast`, `qaws_surface_set_raycast_ex`
- `qaws_surface_bilinear.h` (1): `qaws_surface_create_bilinear`
- `qaws_surface_biquadratic.h` (1): `qaws_surface_create_biquadratic`
- `qaws_surface_coons.h` (1): `qaws_surface_create_coons`
- `qaws_surface_extrusion.h` (1): `qaws_surface_create_extrusion`
- `qaws_surface_gordon.h` (1): `qaws_surface_create_gordon`
- `qaws_surface_intersect.h` (1): `qaws_surface_intersect`
- `qaws_surface_loft.h` (1): `qaws_surface_create_loft`
- `qaws_surface_offset.h` (1): `qaws_surface_create_offset`
- `qaws_surface_pipe.h` (1): `qaws_surface_create_pipe`
- `qaws_surface_region.h` (50): `qaws_geodesic_enclosure_cross`, `qaws_geodesic_enclosure_destroy`, `qaws_geodesic_enclosure_get_end`, `qaws_geodesic_enclosure_get_step`, `qaws_geodesic_enclosure_get_step_count`, `qaws_surface_clip`, `qaws_surface_clip_exact`, `qaws_surface_curve_closest_point`, `qaws_surface_curve_closest_points`, `qaws_surface_curve_create_geodesic`, `qaws_surface_curve_create_geodesic_arc`, `qaws_surface_curve_create_geodesic_ray`, `qaws_surface_curve_create_offset`, `qaws_surface_curve_create_shortest_path`, `qaws_surface_curve_create_uv`, `qaws_surface_curve_destroy`, `qaws_surface_curve_evaluate`, `qaws_surface_curve_get_kind`, `qaws_surface_curve_get_length`, `qaws_surface_curve_get_surface`, `qaws_surface_curve_get_uv`, `qaws_surface_curve_intersect`, `qaws_surface_distance`, `qaws_surface_exp`, `qaws_surface_geodesic_enclose`, `qaws_surface_geodesic_polygon_area`, `qaws_surface_geodesics_certify`, `qaws_surface_get_metric`, `qaws_surface_medial_axis_destroy`, `qaws_surface_medial_axis_get_junction`, `qaws_surface_medial_axis_get_junction_count`, `qaws_surface_medial_axis_get_max_inscribed`, `qaws_surface_medial_axis_get_segment`, `qaws_surface_medial_axis_get_segment_count`, `qaws_surface_offset`, `qaws_surface_region_contains`, `qaws_surface_region_create_trimmed`, `qaws_surface_region_destroy`, `qaws_surface_region_distance`, `qaws_surface_region_get_area`, `qaws_surface_region_get_path`, `qaws_surface_region_get_path_count`, `qaws_surface_region_get_perimeter`, `qaws_surface_region_get_surface`, `qaws_surface_region_integrate`, `qaws_surface_region_is_hole`, `qaws_surface_region_medial_axis`, `qaws_surface_region_mitered_skeleton`, `qaws_surface_region_sample`, `qaws_surface_region_triangulate`
- `qaws_surface_revolution.h` (1): `qaws_surface_create_revolution`
- `qaws_surface_subdiv.h` (2): `qaws_surface_create_subdiv`, `qaws_surface_subdiv_get_mesh`
- `qaws_surface_trim.h` (5): `qaws_surface_create_trimmed`, `qaws_surface_get_trim_base`, `qaws_surface_get_trim_loop`, `qaws_surface_get_trim_loop_count`, `qaws_surface_trim_contains`
- `qaws_surface_tspline.h` (1): `qaws_surface_create_tspline`
- `qaws_transform.h` (2): `qaws_transform_points`, `qaws_transform_points_inverse`
- `qaws_triangulate.h` (27): `qaws_mesh_2d_add_attribute`, `qaws_mesh_2d_collapse_edge`, `qaws_mesh_2d_create`, `qaws_mesh_2d_destroy`, `qaws_mesh_2d_flip_edge`, `qaws_mesh_2d_get_attribute`, `qaws_mesh_2d_get_attribute_count`, `qaws_mesh_2d_get_boundary_curve`, `qaws_mesh_2d_get_boundary_curve_count`, `qaws_mesh_2d_get_boundary_edge`, `qaws_mesh_2d_get_boundary_edge_count`, `qaws_mesh_2d_get_constraint_edge`, `qaws_mesh_2d_get_constraint_edge_count`, `qaws_mesh_2d_get_quad`, `qaws_mesh_2d_get_quad_count`, `qaws_mesh_2d_get_triangle`, `qaws_mesh_2d_get_triangle_count`, `qaws_mesh_2d_get_vertex`, `qaws_mesh_2d_get_vertex_count`, `qaws_mesh_2d_get_vertex_source`, `qaws_mesh_2d_quadrangulate`, `qaws_mesh_2d_remesh`, `qaws_mesh_2d_remove_attribute`, `qaws_mesh_2d_set_attribute`, `qaws_mesh_2d_split_edge`, `qaws_mesh_2d_split_face`, `qaws_triangulate_region_2d`
- `qaws_view.h` (26): `qaws_array_view_check_extent`, `qaws_array_view_validate`, `qaws_curve_create_borrowed`, `qaws_curve_create_from_view`, `qaws_curve_prepare`, `qaws_curve_prepare_into`, `qaws_curve_prepared_dependencies`, `qaws_curve_prepared_destroy`, `qaws_curve_prepared_evaluate_2d`, `qaws_curve_prepared_evaluate_3d`, `qaws_curve_prepared_evaluate_range`, `qaws_curve_prepared_get_range`, `qaws_curve_prepared_size`, `qaws_curve_view_validate`, `qaws_surface_create_borrowed`, `qaws_surface_create_from_view`, `qaws_surface_prepare`, `qaws_surface_prepare_into`, `qaws_surface_prepared_dependencies`, `qaws_surface_prepared_destroy`, `qaws_surface_prepared_evaluate`, `qaws_surface_prepared_evaluate_range`, `qaws_surface_prepared_get_u_range`, `qaws_surface_prepared_get_v_range`, `qaws_surface_prepared_size`, `qaws_surface_view_validate`

</details>

## [1.0.0] - 2026-03-12

First public release.

### Curve families (13)

- Bezier (linear through arbitrary degree, 2D/3D)
- Hermite (cubic, 2D/3D)
- Catmull-Rom (uniform, chordal, centripetal parameterization, open/closed, 2D/3D)
- B-Spline (arbitrary degree, uniform/custom knots, open/closed, 2D/3D)
- NURBS (arbitrary degree, weighted, open/closed, 2D/3D)
- Trajectory (time-keyed cubic, optional velocity/acceleration, open/closed, 2D/3D)
- Yuksel C2 (Bezier, Circular, Elliptical, Hybrid modes, open/closed, 2D/3D)
- Rational Bezier (weighted De Casteljau, 2D/3D)
- Arc (circular/elliptical, multi-segment, 2D/3D)
- Polynomial (monomial form, Horner evaluation, 2D/3D)
- Clothoid (Euler spiral, linear curvature, 2D)
- Subdivision (Chaikin, Lane-Riesenfeld 3/4, open/closed, 2D/3D)
- Composite (heterogeneous multi-segment, 2D/3D)

### Surface types (5)

- Bezier patch (tensor product)
- B-Spline surface
- NURBS surface
- Swept surface (profile along path)
- Ruled surface (linear blend of two curves)

### Evaluation

- Position, D1, D2, D3 derivatives
- Per-span evaluation
- Batch evaluation (SIMD-accelerated: AVX2, SSE2, NEON)
- Surface evaluation with partial derivatives and normals

### Sampling

- Uniform parameter sampling
- Adaptive (error-tolerance based)
- Curvature-weighted
- Feature-preserving
- Streaming (callback-based)

### Traversal

- Parameter, arc-length, and timed modes
- Motion profiles: constant speed, constant acceleration, trapezoidal, S-curve, custom
- 10 easing functions (quad, cubic, sine -- in/out/in-out)
- Wrap modes: clamp, loop, ping-pong
- Multi-curve traversal

### Inspection

- Arc length, bounding box, closest point
- Tangent, normal, curvature, torsion, speed
- Frenet frame (3D)
- Inflection points, extrema
- Winding number (2D)
- Curvature comb (2D/3D)
- Curve-curve intersection, self-intersection

### Operations

- Split at parameter
- Join two curves
- Offset / parallel curve (2D, with self-intersection cleanup)
- Reverse
- Arc-length reparameterization

### Conversion

- Hermite -> Bezier, Catmull-Rom -> Bezier
- Bezier -> B-Spline, B-Spline -> NURBS
- Degree elevation, degree reduction (Bezier)

### Import / export

- SVG path data export (exact for Bezier/Hermite/Catmull-Rom, approximate for others)
- Polyline export (uniform / curvature-weighted, 2D/3D)
- Polyline import as Catmull-Rom or Trajectory
- B-spline fitting (least-squares)

### Multi-backend

- C (full runtime, SIMD batch eval, float/double)
- HLSL (22 core eval functions, SM 5.0+)
- GLSL (22 core eval functions, Vulkan/OpenGL)
- Halide (22 core eval functions, symbolic IR)
- Automatic backend detection via compiler macros
- Prepare functions for CPU-to-GPU coefficient upload

### Infrastructure

- Zero dependencies (C11 standard library only)
- Immutable, thread-safe curves and surfaces
- Custom allocator support (`_ex` variants)
- Stack-allocated inline curves (no malloc, degree <= 7)
- CMake install rules, pkg-config, CMake config export
- Sharpmake build system support
- MIT license
