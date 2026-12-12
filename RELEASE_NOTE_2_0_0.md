# Qaws 2.0.0 Release Notes

**Release date:** unreleased

**Qaws** (Arabic for *arc*, *bow*, *curve*) is a dependency-free C11 library for
curves and surfaces in 2D and 3D: creation, evaluation, sampling, traversal,
inspection, and now the geometry built on them, from 2D regions and their
Booleans to regions on curved surfaces, certified predicates and derivatives.

2.0.0 is the first release since 1.0.0. Everything
1.0.0 offered is still there. The API grows from 135 functions to 699, and it
breaks source and binary compatibility in two ways, both mechanical:
arguments follow one order everywhere, and the library holds both precisions.
The full list is in [CHANGELOG.md](CHANGELOG.md).

---

## Highlights

- **2D regions of curves, end to end.** Booleans of regions bounded by any
  curve kind (Clipper2-style, on curves and on exact int64 polygons), offsets,
  rectangle clips and Minkowski sums, seams and shatter, area sampling,
  straight and curved skeletons, constrained Delaunay triangulation with
  editable planar meshes, mean value coordinates and stacks of sections.
- **Regions on curved surfaces.** Geodesics, geodesic circles and offsets,
  Booleans, areas, sampling, meshing and medial axes traced by the surface's
  own geometry, on one surface or across the faces of a shell.
- **13 new surface families**: Coons, extrusion, revolution, pipe, bilinear,
  biquadratic, loft, Gordon, offset, trimmed, T-spline, subdivision, and
  borrowed surfaces read from host memory.
- **An exact kernel.** Certified orientation predicates, winding numbers and
  closest points; exact rational curves and surfaces; big integers,
  polynomials, root isolation and polynomial systems for hosts building their
  own certified algorithms.
- **Derivatives of everything.** Tangent and adjoint derivatives of
  evaluation, geometric quantities, implicit operations (closest points,
  intersections, extrema) and the geometry-building operations.
- **Batches that scale.** Closest points, intersections, level crossings and
  ray casts over many curves or surfaces through one flattening and one grid,
  run on the caller's thread pool, with progress and cancellation.
- **Both precisions in one library**: `name_f32` and `name_f64` side by side.

---

## Upgrading from 1.0.0

1. **Rebuild.** Exported symbols carry a precision suffix now, so binaries
   built against 1.0.0 do not link against 2.0.0. Source that uses the
   unsuffixed names compiles as before; `QAWS_SCALAR_IS_FLOAT` (default 1)
   chooses what they mean.
2. **Reorder arguments.** 112 functions follow the new order: outputs first,
   then reports, in-out buffers, the object, inputs (each stride beside its
   buffer), sizes, descriptors, scalars, and the context, allocator or executor
   last. The types did not change, so the compiler flags most stale calls, but
   two arguments of the same type swap silently. Go through the table in the
   changelog; for example:

   ```c
   /* 1.0.0 */
   qaws_bezier_get_control_points(curve, out_points, capacity, &count);
   /* 2.0.0 */
   qaws_bezier_get_control_points(out_points, &count, curve, capacity);
   ```

3. **Custom allocators** must return blocks aligned to 16 bytes
   (`QAWS_MEMORY_ALIGNMENT`); a misaligned block now fails the call. The
   1.0.0 descriptor (`alloc`, `dealloc`, `user_data`) still works when its new
   members are zero; set `alloc` to `qaws_allocator_extended` to use the sized
   and aligned callbacks.
4. **Enums and structs.** New enum values were appended, so stored values keep
   their meaning. `qaws_allocator`, `qaws_bspline_fit_desc` and
   `qaws_curve_inline` grew; zero-initialized descriptors behave as in 1.0.0.

---

## What's new

### Curves

| Area | Added |
|---|---|
| Families | Interpolating splines from points alone (uniform C2, Hobby, kappa, curvature-matching G2, S9); borrowed curves over host arrays |
| Operations | Extract, 2D fillet and chamfer, 3D offset, cubic Bezier offset within a tolerance, arc-length matching, chain merging |
| Inspection | Parameter at arc length, Hausdorff distance, rotation-minimizing frames, certified closest points, guaranteed enclosures of C, C', C'' |
| Sampling | Adaptive tessellation to tolerances |

### Surfaces

| Area | Added |
|---|---|
| Families | Coons, extrusion, revolution, pipe, bilinear, biquadratic, loft, Gordon, offset, trimmed, T-spline, Catmull-Clark and Loop subdivision, borrowed |
| Inspection | Area, bounds, Gaussian and mean curvature, tessellation, guaranteed enclosures over a parameter box |
| Intersections | Surface / surface curves by marching; curve / surface; geodesics (shooting, edge flips, heat method) and distance fields |
| Export | Wavefront OBJ |

### 2D regions

| Header | What it does |
|---|---|
| `qaws_path.h` | Paths and regions of curves: measures, point location, fill rules, polyline utilities, prepared regions for many points |
| `qaws_clip.h`, `qaws_clip_engine.h` | Intersection, union, difference, xor of regions of curves, nested results, batches |
| `qaws_clip_int.h` | The same on int64 polygons with exact predicates |
| `qaws_rectclip.h` | Rectangle clips, Minkowski sums and differences |
| `qaws_offset.h` | Offsets of regions and open paths, on curves and int64 paths |
| `qaws_shatter.h` | Seams and shatter of 2D regions and of curved surfaces |
| `qaws_region_sample.h` | Points uniform in area or by density, from the boundary alone |
| `qaws_skeleton.h` | Straight, weighted and curved skeletons, roofs and offsets |
| `qaws_triangulate.h` | Constrained Delaunay with Ruppert refinement, remeshing, quads; planar meshes with local edits and per-vertex attributes |
| `qaws_mean_value.h` | Mean value coordinates: interpolation and cage deformation by the boundary curves |
| `qaws_stack.h` | Planar regions at heights: sections and level-by-level Booleans |

### Regions on surfaces

| Header | What it does |
|---|---|
| `qaws_surface_region.h` | Geodesic curves, circles and offsets, Booleans, areas, sampling, meshing, distance queries, medial axes on one surface |
| `qaws_shell_region.h` | The same across a shell's shared edges (patches, trimmed faces, B-reps) |

### Exact kernel, derivatives, batches

| Area | Headers |
|---|---|
| Certified predicates, winding numbers, closest points, exact curves and surfaces | `qaws_exact.h` |
| Big integers, polynomials, root isolation, systems | `qaws_exact_int.h`, `qaws_exact_poly.h`, `qaws_exact_roots.h`, `qaws_exact_solve.h`, `qaws_exact_curve.h`, `qaws_exact_surface.h` |
| Tangent and adjoint derivatives | `qaws_diff.h`, `qaws_diff_geometry.h`, `qaws_diff_ops.h`, `qaws_diff_map.h`, `qaws_diff_sampling.h` |
| Batches and prepared sets | `qaws_curve_batch.h`, `qaws_curve_batch_intersect.h`, `qaws_surface_batch.h`, `qaws_surface_batch_intersect.h` |
| Executor, progress and cancel | `qaws_batch_executor.h`, `qaws_progress.h` |

### Also new

- B-rep shells (`qaws_brep.h`), motions over time (`qaws_motion.h`), shear-free
  placements (`qaws_transform.h`).
- Allocators: sized and aligned callbacks, per-thread and scratch allocators,
  arenas, and reuse of freed blocks up to a limit (`qaws_allocator.h`).
- Faster batched B-spline and NURBS evaluation (1.2 to 2.6 times, bit-identical
  to the one-point results) and true curve bounds where 1.0.0 sampled.

---

## Building

Sharpmake is the build of record: `buildsystem\bootstrap.bat` once, then
`buildsystem\generate_projects.bat` writes `Qaws_vs2022_win64.sln` with the
`Qaws`, `QawsTests` and `QawsAmalgam` projects in configurations
`{Debug,Release}_{f32,f64}[_simd]`. Each source compiles once per precision
through generated wrappers, so every configuration's library holds both.

CMake replicates the Sharpmake build for hosts that use it, with matching
options: `QAWS_ENABLE_EXACT`, `QAWS_ENABLE_SIMD`, `QAWS_UNITY_BUILD`,
`QAWS_AMALGAMATION`, `QAWS_TEST_AMALGAMATION`. See
[docs/building.md](docs/building.md).

## Known limits

- Planar mesh edits scan the whole mesh, so thousands of edits on a large mesh
  are slow; their orientation checks use doubles, not the triangulator's exact
  predicates, so a nearly flat triangle can be judged either way.
- The exact kernel is C only; the shader and Halide backends cover evaluation.

## Documentation

- [docs/index.md](docs/index.md): the guides.
- [docs/api/index.md](docs/api/index.md): one page per header.
- [docs/precision.md](docs/precision.md): the two precisions.
- [docs/regions_2d.md](docs/regions_2d.md) and
  [docs/regions_on_surfaces.md](docs/regions_on_surfaces.md).
