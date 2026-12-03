# Qaws: Implementation Task List

Ordered by priority, dependency, and effort. Each task references `future.md` and `missing.md` where applicable.

Legend: `[S]` small (< 1 day), `[M]` medium (1-3 days), `[L]` large (1+ week)

---

## Low-hanging fruit ✅

Small, self-contained tasks that build directly on existing infrastructure.

1. `[S]` ~~**Frenet frame computation** *(future 3.5)*~~ ✅
   Derive T, N, B from existing D1/D2. 2D variant returns tangent + normal.
   Files: `qaws_inspect.h`, `qaws_inspect.c`

2. `[S]` ~~**Curve reversing** *(future 2.3)*~~ ✅
   Reverse control point order and knot vector. One function per family.
   Files: `qaws_curve.h`, `qaws_curve.c`, per-family creation functions

3. `[S]` ~~**Adaptive sampling for eval results** *(future 5.3)*~~ ✅
   Extend the existing adaptive subdivision to `sample_eval_2d` / `sample_eval_3d`.
   Files: `qaws_sampling.c`

4. `[S]` ~~**Easing functions** *(future 4.1)*~~ ✅
   Add easing enum to `qaws_traversal_desc`, apply as time remapping before arc-length lookup.
   Files: `qaws_types.h`, `qaws_traversal.c`

5. `[S]` ~~**Ping-pong and looping wrap modes** *(future 4.5)*~~ ✅
   Add `qaws_wrap_mode` to `qaws_traversal_desc`, apply modular arithmetic in traversal evaluate.
   Files: `qaws_types.h`, `qaws_traversal.c`

6. `[S]` ~~**Traversal state / iterator** *(future 4.6)*~~ ✅
   Add `qaws_traversal_advance` that takes delta-time and updates an internal cursor.
   Files: `qaws_traversal.h`, `qaws_traversal.c`, `qaws_internal_types.h`

7. `[S]` ~~**Thread safety documentation** *(future 7.3)*~~ ✅
   Audit and document const-correctness, immutability guarantees, and concurrent access rules.
   Files: all public headers

---

## Core operations ✅

Fundamental curve manipulation that many downstream features depend on.

8. `[M]` ~~**Curve splitting** *(future 2.1)*~~ ✅
   De Casteljau for Bezier, knot insertion for B-Spline/NURBS, span-boundary split for piecewise.
   Files: new `qaws_operations.h` / `qaws_operations.c`

9. `[M]` ~~**Family conversion: Hermite/Catmull-Rom/Bezier** *(future 2.6, missing.md)*~~ ✅
   Hermite-to-Bezier (coefficient mapping), Catmull-Rom-to-Bezier (per-span matrix).
   Files: new `qaws_convert.h` / `qaws_convert.c`

10. `[M]` ~~**Family conversion: Bezier-to-BSpline, BSpline-to-NURBS** *(future 2.6)*~~ ✅
    Knot insertion for Bezier-to-BSpline. Trivial weight assignment for BSpline-to-NURBS.
    Files: `qaws_convert.h` / `qaws_convert.c`

11. `[S]` ~~**Degree elevation** *(future 2.5)*~~ ✅
    Exact Bezier degree elevation (n to n+1). Standard formula.
    Files: `qaws_convert.h` / `qaws_convert.c`

12. `[M]` ~~**Curve joining** *(future 2.2)*~~ ✅
    Concatenate two same-family curves. Falls back to composite for mixed families.
    Files: `qaws_operations.h` / `qaws_operations.c`

13. `[M]` ~~**Precomputed polynomial coefficients** *(future 7.2)*~~ ✅
    Store per-span `a*t^3 + b*t^2 + c*t + d` for Hermite and Trajectory at creation time.
    Files: `qaws_hermite.c`, `qaws_trajectory.c`, `qaws_internal_types.h`

---

## Analysis and queries ✅

Geometric queries that extend the inspection layer.

14. `[M]` ~~**Inflection point detection** *(future 3.1)*~~ ✅
    Root-finding on curvature numerator (D1 x D2). Bisection with refinement.
    Files: `qaws_inspect.h`, `qaws_inspect.c`

15. `[M]` ~~**Extrema detection** *(future 3.2)*~~ ✅
    Root-finding on per-axis derivative component. Enables analytic bounding boxes.
    Files: `qaws_inspect.h`, `qaws_inspect.c`

16. `[S]` ~~**Curvature comb data** *(future 3.6)*~~ ✅
    Sample positions + curvatures along the curve in a single pass.
    Files: `qaws_inspect.h`, `qaws_inspect.c`

17. `[S]` ~~**Winding number** *(future 3.7)*~~ ✅
    Numerical integration of angle change for closed 2D curves.
    Files: `qaws_inspect.h`, `qaws_inspect.c`

18. `[M]` ~~**Yuksel Circular/Elliptical in 3D** *(missing.md)*~~ ✅
    Project triplets onto osculating plane, fit in 2D, map back to 3D.
    Files: `qaws_yuksel.c`

---

## Serialization and export

Persistence and interoperability with external tools.

19. `[M]` ~~**SVG path export** *(future 6.3)*~~ ✅
    Convert 2D curves to SVG path data. Bezier maps directly; others via piecewise cubic approximation.
    Files: new `qaws_export.h` / `qaws_export.c`
    Depends on: task 9 (family conversion to Bezier)

20. `[M]` **Binary serialization** *(future 6.1)*
    Version-tagged, endian-independent binary format. Serialize/deserialize all families.
    Files: new `qaws_serialize.h` / `qaws_serialize.c`
    Depends on: nothing

21. `[M]` **JSON export / import** *(future 6.2)*
    Human-readable serialization. Minimal JSON writer (no dependency).
    Files: `qaws_serialize.h` / `qaws_serialize.c`
    Depends on: task 20 (shares format design)

22. `[S]` ~~**Polyline import** *(future 6.4)*~~ ✅
    Create Catmull-Rom or Trajectory from raw point array. Thin wrapper over existing creation.
    Files: `qaws_export.h` / `qaws_export.c`
    Depends on: nothing

---

## Traversal and sampling enhancements ✅

Advanced motion and sampling capabilities.

23. `[M]` ~~**Multi-curve traversal** *(future 4.4)*~~ ✅
    Stitch arc-length tables across a curve chain. Single time/distance domain.
    Files: `qaws_traversal.h`, `qaws_traversal.c`

24. `[M]` ~~**Jerk-limited S-curve profiles** *(future 4.2)*~~ ✅
    7-segment trapezoidal velocity with jerk bounds.
    Files: `qaws_traversal.c`

25. `[S]` ~~**Custom speed function** *(future 4.3)*~~ ✅
    User callback for speed-as-function-of-distance.
    Files: `qaws_traversal.h`, `qaws_traversal.c`

26. `[S]` ~~**Curvature-weighted sampling** *(future 5.1)*~~ ✅
    Distribute samples proportionally to curvature magnitude.
    Files: `qaws_sampling.c`

27. `[S]` ~~**Feature-preserving sampling** *(future 5.2)*~~ ✅
    Insert inflection points and extrema into sample set.
    Files: `qaws_sampling.c`

28. `[S]` ~~**Streaming / callback-based sampling** *(future 5.4)*~~ ✅
    User callback per sample point instead of buffer fill.
    Files: `qaws_sampling.h`, `qaws_sampling.c`

---

## Performance ✅

Optimization work that benefits all users.

29. `[L]` ~~**Batch evaluation API** *(future 7.1)*~~ ✅
    Evaluate multiple parameters in one call. Scalar loop first, SIMD second.
    Files: `qaws_eval.h`, `qaws_eval.c`
    Depends on: nothing

30. `[M]` ~~**Custom allocator support** *(future 7.4)*~~ ✅
    `qaws_allocator` struct threaded through all creation functions via `_ex` variants.
    Files: all creation functions, `qaws_types.h`, new `qaws_alloc.h`
    Depends on: nothing

31. `[S]` ~~**Stack-allocated small curves** *(future 7.5)*~~ ✅
    Fixed-size inline struct for single-span curves. No heap allocation.
    Files: `qaws_types.h`, new `qaws_inline.h` / `qaws_inline.c`
    Depends on: nothing

---

## Intersection and boolean operations ✅

Complex geometric queries. Require solid analysis primitives.

32. `[L]` ~~**Self-intersection detection** *(future 3.3)*~~ ✅
    Dense sampling + Newton-Raphson refinement. 2D (2×2 Jacobian) and 3D (least-squares normal equations).
    Files: `qaws_inspect.h`, `qaws_inspect.c`

33. `[L]` ~~**Curve-curve intersection** *(future 3.4)*~~ ✅
    Dense sampling of both curves + Newton-Raphson refinement. 2D and 3D variants.
    Files: `qaws_inspect.h`, `qaws_inspect.c`

34. `[L]` ~~**Curve offsetting** *(future 2.7)*~~ ✅
    Dense sampling + normal displacement + polyline self-intersection removal + Catmull-Rom fit. 2D only.
    Handles cusps (where offset distance ≥ radius of curvature) by detecting and trimming self-intersecting loops.
    May produce multiple output curves when cusps split the offset.
    Files: `qaws_operations.h` / `qaws_operations.c`

---

## New curve families ✅

Additive features that expand the library's reach.

35. `[M]` ~~**Rational Bezier** *(future 1.1)*~~ ✅
    Weighted Bezier without knot vector. Exact conics.
    Files: new `qaws_rational_bezier.h` / `qaws_rational_bezier.c`
    Depends on: nothing

36. `[M]` ~~**Composite / multi-segment curves** *(future 1.5)*~~ ✅
    Heterogeneous curve chain as a single `qaws_curve`.
    Files: new `qaws_composite.h` / `qaws_composite.c`
    Depends on: nothing

37. `[M]` ~~**Piecewise circular arcs** *(future 1.4)*~~ ✅
    Exact arc-length, G1 joints. Useful for CNC and robotics.
    Files: new `qaws_arc.h` / `qaws_arc.c`
    Depends on: nothing

38. `[S]` ~~**Polynomial curves (monomial basis)** *(future 1.6)*~~ ✅
    Direct coefficient evaluation. Single-span, trivial derivatives.
    Files: new `qaws_polynomial.h` / `qaws_polynomial.c`
    Depends on: nothing

39. `[L]` ~~**Clothoid / Euler spiral** *(future 1.3)*~~ ✅
    Fresnel integral evaluation. Specialized for road/rail design.
    Files: new `qaws_clothoid.h` / `qaws_clothoid.c`
    Depends on: nothing

40. `[L]` ~~**Subdivision curves** *(future 1.2)*~~ ✅
    Chaikin / Lane-Riesenfeld limit curves.
    Files: new `qaws_subdivision.h` / `qaws_subdivision.c`
    Depends on: nothing

---

## Curve fitting ✅

Constructing curves from data. Requires conversion and analysis infrastructure.

41. `[L]` ~~**Least-squares B-Spline fitting** *(future 6.5)*~~ ✅
    Fit B-Spline to point cloud. Knot placement + least-squares solve.
    Files: `qaws_export.h` / `qaws_export.c`
    Depends on: nothing (but benefits from task 10)

42. `[M]` ~~**Arc-length reparameterization** *(future 2.4)*~~ ✅
    Bake arc-length table into a new curve object.
    Files: `qaws_operations.h` / `qaws_operations.c`
    Depends on: nothing

43. `[M]` ~~**Degree reduction** *(future 2.5)*~~ ✅
    Least-squares Bezier degree reduction (n to n-1).
    Files: `qaws_convert.h` / `qaws_convert.c`
    Depends on: task 11

---

## Platform, tooling, and major extensions

Long-term investment items.

44. `[M]` **Benchmark suite** *(future 9.3)*
    Evaluation throughput, arc-length accuracy, adaptive convergence.
    Files: new `benchmarks/` directory
    Depends on: nothing

45. `[M]` **Fuzzing harness** *(future 9.4)*
    Fuzz all creation + evaluation paths with libFuzzer or AFL.
    Files: new `fuzz/` directory
    Depends on: nothing

46. `[L]` **C++ wrapper** *(future 9.1)*
    RAII, method syntax, templates for 2D/3D. Header-only.
    Files: new `include/qaws.hpp`
    Depends on: stable C API

47. `[L]` **Python bindings** *(future 9.1)*
    ctypes or pybind11. NumPy integration for batch operations.
    Files: new `bindings/python/`
    Depends on: stable C API

48. `[L]` **WebAssembly build** *(future 9.1)*
    Emscripten compilation + JS wrapper.
    Files: new `wasm/` directory, CMake toolchain file
    Depends on: stable C API

49. `[L]` ~~**Tensor-product surfaces**~~ ✅ *(future 8.1)*
    Bezier patches, B-Spline surfaces, NURBS surfaces.
    Files: `qaws_surface.h`, `qaws_surface_types.h`, `qaws_surface_bezier.h/.c`, `qaws_surface_bspline.h/.c`, `qaws_surface_nurbs.h/.c`, `internal/qaws_internal_surface.h/.c`
    Depends on: stable curve API as foundation

50. `[L]` ~~**Swept and ruled surfaces**~~ ✅ *(future 8.2, 8.3)*
    Sweep cross-section along path; linear interpolation between boundary curves.
    Files: `qaws_surface_swept.h/.c`, `qaws_surface_ruled.h/.c`
    Depends on: task 49, task 1 (Frenet frames for sweep)
