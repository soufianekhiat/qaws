# Qaws: Roadmap v3

Features for future development, ordered by priority within each section.

Legend: `[S]` small (< 1 day), `[M]` medium (1-3 days), `[L]` large (1+ week)

---

## File formats & serialization

1. `[S]` **STL surface export**
   Binary and ASCII STL from tessellated surfaces. Direct path from `qaws_surface_tessellate` output.
   `qaws_export.h` / `qaws_export.c`

2. `[S]` **DXF polyline export**
   Export 2D/3D curves as DXF LWPOLYLINE and 3DPOLYLINE entities.
   Minimal DXF writer, no external dependencies.
   `qaws_export.h` / `qaws_export.c`

3. `[M]` **glTF 2.0 surface export**
   Export tessellated surfaces as glTF 2.0 binary (.glb) with materials.
   Vertex positions, normals, indices in interleaved buffer. Direct web viewer integration.
   `qaws_export_gltf.h` / `qaws_export_gltf.c`

4. `[M]` **STEP AP214 import (B-spline/NURBS subset)**
   Parse B-spline curve and NURBS surface entities from STEP files.
   Limited to geometry entities (no assembly topology).
   `qaws_import_step.h` / `qaws_import_step.c`

5. `[M]` **Binary serialization**
   Compact, version-tagged, endian-independent binary format for all curve and surface types.
   Round-trip: serialize to buffer, deserialize back to identical object.
   `qaws_serialize.h` / `qaws_serialize.c`

6. `[M]` **JSON export / import**
   Human-readable serialization for debugging and tool integration.
   Minimal JSON writer/reader, no external dependency.
   `qaws_serialize.h` / `qaws_serialize.c`

---

## Mesh processing

Builds on the existing `qaws_internal_mesh` edge-adjacency structure and `qaws_surface_tessellate` infrastructure.

7. `[M]` **Mesh simplification (QEM)**
   Quadric error metric edge collapse. Reduce triangle count while preserving shape.
   Input: tessellation vertex/index buffers. Output: simplified vertex/index buffers.
   `qaws_mesh.h` / `qaws_mesh.c`

8. `[M]` **Isotropic remeshing**
   Edge split/collapse/flip with tangential relaxation to produce uniform triangle sizes.
   Target edge length as input parameter.
   `qaws_mesh.h` / `qaws_mesh.c`

9. `[S]` **Laplacian mesh smoothing**
   Uniform and cotangent-weight Laplacian smoothing with configurable iterations and damping.
   Uses existing cotangent weight infrastructure from heat method.
   `qaws_mesh.h` / `qaws_mesh.c`

10. `[S]` **Mesh quality metrics**
    Per-triangle aspect ratio, minimum angle, edge length statistics.
    Useful for validating tessellation output before export.
    `qaws_mesh.h` / `qaws_mesh.c`

11. `[M]` **Mesh-to-surface fitting**
    Fit a B-spline surface to a triangle mesh via least-squares.
    Reverse engineering: reconstruct parametric surface from scan data.
    `qaws_mesh.h` / `qaws_mesh.c`

---

## Curve enhancements

12. `[M]` **Minimum distance between two curves**
    Find the closest approach between two 2D/3D curves.
    Returns parameter pair (t1, t2) and distance. Dense sampling + Newton refinement.
    `qaws_inspect.h` / `qaws_inspect.c`

13. `[M]` **Minimum distance between curve and surface**
    Find the closest point on a surface to any point on a curve.
    Returns (t, u, v) and distance. Alternating projection.
    `qaws_inspect.h` / `qaws_inspect.c`

14. `[S]` **Curve approximation with tolerance**
    Reduce control point count of a B-spline while keeping deviation below a threshold.
    Iterative knot removal with error check.
    `qaws_operations.h` / `qaws_operations.c`

15. `[M]` **Curve fairing**
    Minimize bending energy (integral of curvature squared) by adjusting control points.
    Smooths noisy fitted curves while preserving endpoints.
    `qaws_operations.h` / `qaws_operations.c`

16. `[M]` **Curve blending / morphing**
    Interpolate between two compatible curves at a blend parameter t in [0,1].
    Control point interpolation with optional arc-length matching.
    `qaws_operations.h` / `qaws_operations.c`

17. `[S]` **Curve convex hull (2D)**
    Compute the convex hull of a 2D curve's control polygon or sampled points.
    Returns ordered point array. Andrew's monotone chain.
    `qaws_inspect.h` / `qaws_inspect.c`

---

## Surface enhancements

18. `[M]` **Surface fitting from point cloud**
    Fit a B-spline surface to scattered 3D points via least-squares.
    Automatic parameterization from point positions.
    Extends existing `qaws_internal_fit` infrastructure to 2D parameter domains.
    `qaws_surface_fit.h` / `qaws_surface_fit.c`

19. `[L]` **N-sided patch filling**
    Fill an arbitrary closed boundary loop (3-6 sides) with a smooth surface.
    Generalized Coons for non-four-sided holes. Gregory patch or transfinite interpolation.
    `qaws_surface_nside.h` / `qaws_surface_nside.c`

20. `[M]` **Surface fairing**
    Laplacian flow or curvature flow smoothing of surface control points.
    Reduce noise and oscillation in fitted or manually edited surfaces.
    `qaws_operations.h` / `qaws_operations.c`

21. `[S]` **Closed shell volume computation**
    Volume of a closed B-rep shell via the divergence theorem.
    Sums signed tetrahedra volumes from tessellated faces.
    `qaws_brep.h` / `qaws_brep.c`

22. `[M]` **Signed distance field from surface**
    Compute distance from arbitrary 3D points to the nearest surface point.
    Sign from surface normal orientation. Grid or point-query interface.
    `qaws_inspect.h` / `qaws_inspect.c`

23. `[M]` **T-spline local knot insertion**
    Insert a control point at a T-junction while maintaining partition of unity.
    Proper T-spline refinement with neighbor knot vector updates.
    `qaws_surface_tspline.h` / `qaws_surface_tspline.c`

24. `[S]` **Subdivision surface crease support**
    Semi-sharp and infinitely sharp creases for Catmull-Clark and Loop subdivision.
    Per-edge sharpness values that decay by 1 per subdivision level.
    `qaws_surface_subdiv.h` / `qaws_surface_subdiv.c`

---

## Analysis & discrete geometry

25. `[M]` **Principal curvature lines on surfaces**
    Integrate ODE along principal curvature directions from a seed point.
    Returns 3D curves following lines of maximum/minimum curvature.
    `qaws_inspect.h` / `qaws_inspect.c`

26. `[M]` **Isocurves on surfaces**
    Extract curves at constant u, v, or scalar field value.
    Marching along parameter lines or contouring a field on tessellated mesh.
    `qaws_inspect.h` / `qaws_inspect.c`

27. `[M]` **2D Delaunay triangulation**
    Bowyer-Watson incremental insertion. Input: 2D point array.
    Output: triangle index buffer. Foundation for Voronoi and meshing.
    `qaws_delaunay.h` / `qaws_delaunay.c`

28. `[M]` **2D Voronoi diagram**
    Dual of Delaunay triangulation. Returns cell boundaries as polylines.
    Clipped to a bounding rectangle.
    `qaws_delaunay.h` / `qaws_delaunay.c`

29. `[S]` **2D convex hull**
    Andrew's monotone chain algorithm. Input: 2D point array.
    Output: ordered hull vertices. O(n log n).
    `qaws_inspect.h` / `qaws_inspect.c`

30. `[S]` **Shape moments**
    Area, centroid, second moments of area for closed 2D curves.
    Volume, center of mass, inertia tensor for closed 3D shells.
    `qaws_inspect.h` / `qaws_inspect.c`

---

## Surface parameterization

31. `[M]` **Conformal parameterization (LSCM)**
    Least-squares conformal map for triangle meshes.
    Minimal angle distortion. Uses existing sparse CG solver.
    `qaws_mesh.h` / `qaws_mesh.c`

32. `[M]` **Tutte embedding**
    Convex boundary parameterization via graph Laplacian.
    Guarantees bijective mapping for disk-topology meshes.
    `qaws_mesh.h` / `qaws_mesh.c`

33. `[M]` **Surface curvature on meshes**
    Discrete Gaussian and mean curvature via angle defect and cotangent formula.
    Per-vertex curvature values on tessellated surfaces.
    `qaws_mesh.h` / `qaws_mesh.c`

---

## Performance & infrastructure

34. `[S]` **Evaluation caching / memoization**
    LRU cache for recent evaluation results at the same parameter.
    Configurable cache size. Opt-in per surface/curve.
    `internal/qaws_internal_cache.h` / `internal/qaws_internal_cache.c`

35. `[M]` **SIMD batch evaluation**
    SSE2/AVX2 on x86, NEON on ARM for parallel parameter evaluation.
    4-wide or 8-wide De Casteljau and basis function evaluation.
    `internal/qaws_internal_simd.h` / `internal/qaws_internal_simd.c`

36. `[M]` **Benchmark suite**
    Evaluation throughput, tessellation speed, arc-length accuracy, geodesic convergence.
    Regression tracking across commits. Machine-readable output.
    `benchmarks/`

37. `[M]` **Fuzzing harness**
    Fuzz all creation + evaluation paths with libFuzzer or AFL.
    Structured fuzzing for knot vectors, control points, and surface descriptors.
    `fuzz/`

38. `[S]` **pkg-config and CMake find_package**
    Export version info, component-level linking (curves-only vs full).
    `QawsConfig.cmake` find script for downstream projects.
    `cmake/`

---

## Bindings & platforms

39. `[L]` **C++ header-only wrapper**
    RAII, method syntax, templates for 2D/3D. Zero overhead over C API.
    `qaws::Curve<2>`, `qaws::Surface`, `qaws::Traversal` with move semantics.
    `include/qaws.hpp`

40. `[L]` **Python bindings**
    ctypes or pybind11. NumPy arrays for batch evaluation and point clouds.
    Jupyter notebook visualization integration.
    `bindings/python/`

41. `[L]` **Rust bindings**
    Safe wrapper with Rust-idiomatic types. Cargo package with build script.
    `bindings/rust/`

42. `[L]` **WebAssembly build**
    Emscripten compilation + TypeScript wrapper.
    Browser-based curve/surface editors and 3D viewers.
    `wasm/`
