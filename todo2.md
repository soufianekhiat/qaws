# Qaws: Future Roadmap

Features for future development, ordered by priority.

Legend: `[S]` small (< 1 day), `[M]` medium (1-3 days), `[L]` large (1+ week)

Items marked ~~strikethrough~~ are already done.

---

## ~~Priority 1 -- Core gaps (unblock users)~~

1. ~~`[M]` **OBJ surface export**~~
   ~~Export surface meshes to Wavefront OBJ format programmatically.~~
   ~~`qaws_export.h` / `qaws_export.c`~~

2. ~~`[S]` **Surface curvature analysis**~~
   ~~Gaussian, mean, and principal curvatures at any (u,v).~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

3. ~~`[S]` **Surface bounding box**~~
   ~~Axis-aligned bounding box from dense surface sampling.~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

4. ~~`[S]` **Surface area computation**~~
   ~~Numerical integration of `|du x dv|` via composite Simpson's rule.~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

5. ~~`[S]` **Hausdorff distance between curves**~~
   ~~Maximum deviation between two curves (2D and 3D).~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

---

## ~~Priority 2 -- High-value features~~

6. ~~`[M]` **Surface tessellation / adaptive meshing**~~
   ~~Generate triangle meshes with adaptive density based on curvature.~~
   ~~Outputs vertex/index buffers suitable for GPU rendering.~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

7. ~~`[M]` **Closest point on surface**~~
   ~~Find the (u,v) parameter closest to a given 3D point.~~
   ~~Newton iteration on the distance function gradient.~~
   ~~`qaws_inspect.h` / `qaws_inspect.c`~~

8. ~~`[M]` **Curve-plane intersection**~~
    ~~Find parameter values where a 3D curve crosses a plane.~~
    ~~Root-finding on the signed distance function.~~
    ~~`qaws_inspect.h` / `qaws_inspect.c`~~

9. ~~`[M]` **Surface-curve intersection**~~
    ~~Find points where a 3D curve pierces a surface.~~
    ~~Newton iteration on the system `S(u,v) - C(t) = 0`.~~
    ~~`qaws_inspect.h` / `qaws_inspect.c`~~

10. ~~`[S]` **Coons patch**~~
    ~~Bilinearly blended surface from four boundary curves.~~
    ~~S(u,v) = ruled_u + ruled_v - bilinear_corners.~~
    ~~`qaws_surface_coons.h` / `qaws_surface_coons.c`~~

11. ~~`[S]` **Extrusion surface**~~
    ~~Translate a 2D profile curve along a direction vector.~~
    ~~Special case of swept surface with straight path and no frame rotation.~~
    ~~`qaws_surface_extrusion.h` / `qaws_surface_extrusion.c`~~

12. ~~`[M]` **Revolution surface**~~
    ~~Surface of revolution from a 2D profile curve rotated around an axis.~~
    ~~Exact NURBS representation for rational profiles; sampled for general curves.~~
    ~~`qaws_surface_revolution.h` / `qaws_surface_revolution.c`~~

---

## ~~Priority 3 -- Expand surface modeling~~

13. ~~`[M]` **Surface-surface intersection**~~
    ~~Compute intersection curves between two surfaces. Marching method with Newton refinement.~~
    ~~Outputs a set of 3D curves representing intersection seams.~~
    ~~`qaws_surface_intersect.h` / `qaws_surface_intersect.c`~~

14. ~~`[M]` **Surface trimming**~~
    ~~Trim a surface by one or more boundary curves in parameter space.~~
    ~~Store trim loops as 2D curves in (u,v) domain; skip trimmed regions during meshing.~~
    ~~`qaws_surface_trim.h` / `qaws_surface_trim.c`~~

15. ~~`[M]` **Surface offsetting**~~
    ~~Create a new surface offset by a constant distance along the surface normal.~~
    ~~Exact for planar surfaces; sampling + refit for general cases.~~
    ~~`qaws_surface_offset.h` / `qaws_surface_offset.c`~~

16. ~~`[M]` **Lofted surface**~~
    ~~Surface interpolating a sequence of cross-section curves at specified parameters.~~
    ~~Skinning via B-spline fitting through cross-sections.~~
    ~~`qaws_surface_loft.h` / `qaws_surface_loft.c`~~

17. ~~`[M]` **Gordon surface**~~
    ~~Surface interpolating a network of u-curves and v-curves.~~
    ~~Generalization of Coons patch to arbitrary grid density.~~
    ~~`qaws_surface_gordon.h` / `qaws_surface_gordon.c`~~

18. ~~`[M]` **Pipe / tube surface**~~
    ~~Promote the existing OBJ tube mesh generator to a proper surface type.~~
    ~~Circular or elliptical cross-section with configurable radius along path.~~
    ~~`qaws_surface_pipe.h` / `qaws_surface_pipe.c`~~

19. ~~`[M]` **Bilinear and biquadratic patches**~~
    ~~Low-degree surface primitives for fast evaluation.~~
    ~~Useful for terrain, simple deformations, and collision geometry.~~
    ~~`qaws_surface_bilinear.h` / `qaws_surface_bilinear.c` / `qaws_surface_biquadratic.h` / `qaws_surface_biquadratic.c`~~

---

## ~~Priority 4 -- Curve operations & analysis~~

20. ~~`[M]` **Curve projection onto surface**~~
    ~~Project a 3D curve onto a surface, producing a curve in (u,v) parameter space.~~
    ~~Iterative closest-point approach with Newton refinement.~~

21. ~~`[M]` **3D curve offsetting**~~
    ~~Offset a 3D curve by a distance in a specified direction (e.g., surface normal).~~
    ~~Extension of existing 2D offset to 3D with a direction field.~~

22. ~~`[M]` **Approximate curve merging**~~
    ~~Merge a chain of short curve segments into fewer, higher-quality curves.~~
    ~~Least-squares fit with continuity constraints at endpoints.~~

23. ~~`[S]` **Curve length matching**~~
    ~~Given two curves, reparameterize one so both have the same arc length.~~
    ~~Useful for synchronized multi-path animation.~~

24. ~~`[M]` **Geodesic curves on surfaces**~~
    ~~Compute shortest path between two points on a surface.~~
    ~~Shooting method with Runge-Kutta integration of geodesic ODE.~~

25. ~~`[M]` **Fillet and chamfer on 2D curves**~~
    ~~Insert smooth arcs or chamfer segments at sharp corners of composite curves.~~
    ~~Automatic tangent matching at blend boundaries.~~

26. ~~`[M]` **Boolean operations on planar regions**~~
    ~~Union, intersection, difference of 2D closed curve regions.~~
    ~~Uses curve-curve intersection + winding number classification.~~

---

## Priority 5 -- File formats

27. `[S]` **STL surface export**
    Triangle mesh export for 3D printing workflows.
    Binary and ASCII STL formats.

28. `[S]` **DXF polyline export**
    Export 2D/3D curves as DXF polylines for CAD tool import.
    Minimal DXF writer for LWPOLYLINE and 3DPOLYLINE entities.

29. `[M]` **glTF surface export**
    Export tessellated surfaces as glTF 2.0 assets with materials.
    Direct integration with web-based 3D viewers.

30. `[M]` **STEP / IGES import (subset)**
    Parse NURBS curve and surface entities from STEP AP214 or IGES files.
    Limited to B-spline/NURBS geometry entities (no topology).

---

## Priority 6 -- Performance & infrastructure

31. `[S]` **Evaluation caching / memoization**
    Cache recent evaluation results for repeated queries at the same parameter.
    LRU cache with configurable size.

32. `[M]` **GPU compute surface evaluation**
    Compute shader for parallel surface evaluation on GPU.
    Output position/normal buffers for direct rendering.

33. `[M]` **Benchmark suite**
    Evaluation throughput, arc-length accuracy, adaptive convergence.
    Regression tracking across commits.

34. `[M]` **Fuzzing harness**
    Fuzz all creation + evaluation paths with libFuzzer or AFL.
    Ensures robustness against malformed inputs.

35. `[S]` **pkg-config and CMake find_package improvements**
    Export version info, component-level linking (curves-only vs full).
    Find script for downstream CMake projects.

---

## Priority 7 -- Bindings & platforms

36. `[L]` **C++ header-only wrapper**
    RAII, method syntax, templates for 2D/3D. Wraps C API with zero overhead.
    `qaws::Curve<2>`, `qaws::Surface`, `qaws::Traversal` with move semantics.

37. `[L]` **Python bindings**
    ctypes or pybind11. NumPy integration for batch operations.
    Enables Jupyter notebook visualization workflows.

38. `[L]` **Rust bindings**
    Safe wrapper around the C API with Rust-idiomatic types.
    Cargo package with build script for linking.

39. `[L]` **WebAssembly build**
    Emscripten compilation + JS/TS wrapper.
    Enable browser-based curve editors and visualizers.

---

## ~~Priority 8 -- Advanced (long-term)~~

40. ~~`[L]` **T-spline surfaces**~~
    ~~Locally refinable surfaces without global tensor-product constraint.~~
    ~~Enables adaptive detail where needed without full grid refinement.~~

41. ~~`[L]` **Subdivision surfaces (Catmull-Clark, Loop)**~~
    ~~Limit surfaces from iterative mesh refinement.~~
    ~~Arbitrary topology support (non-rectangular patches).~~

42. ~~`[L]` **Boundary representation (B-rep) shell**~~
    ~~Collection of trimmed surfaces forming a closed solid.~~
    ~~Face adjacency, edge topology, vertex connectivity.~~

43. ~~`[M]` **Surface filleting**~~
    ~~Rolling-ball fillet between two surfaces.~~
    ~~Generate a smooth blend surface connecting two adjacent faces.~~

---

## Already done

- ~~**SVG path export**~~ -- `qaws_export.h` / `qaws_export.c`
- ~~**Polyline import/export**~~ -- `qaws_import.h/.c`, `qaws_export.h/.c`
- ~~**Batch evaluation API**~~ -- `qaws_eval.h` / `qaws_eval.c` (scalar loop; SIMD future work)
- ~~**Custom allocator support**~~ -- `qaws_alloc.h`, `_ex` variants
- ~~**Stack-allocated small curves**~~ -- `qaws_inline.h` / `qaws_inline.c`
- ~~**OBJ surface export**~~ -- `qaws_export.h` / `qaws_export.c`
- ~~**Surface curvature analysis**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Surface bounding box**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Surface area computation**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Hausdorff distance between curves**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Surface tessellation / adaptive meshing**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Closest point on surface**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Curve-plane intersection**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Surface-curve intersection**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Coons patch**~~ -- `qaws_surface_coons.h` / `qaws_surface_coons.c`
- ~~**Extrusion surface**~~ -- `qaws_surface_extrusion.h` / `qaws_surface_extrusion.c`
- ~~**Revolution surface**~~ -- `qaws_surface_revolution.h` / `qaws_surface_revolution.c`
- ~~**Surface-surface intersection**~~ -- `qaws_surface_intersect.h` / `qaws_surface_intersect.c`
- ~~**Surface trimming**~~ -- `qaws_surface_trim.h` / `qaws_surface_trim.c`
- ~~**Surface offsetting**~~ -- `qaws_surface_offset.h` / `qaws_surface_offset.c`
- ~~**Lofted surface**~~ -- `qaws_surface_loft.h` / `qaws_surface_loft.c`
- ~~**Gordon surface**~~ -- `qaws_surface_gordon.h` / `qaws_surface_gordon.c`
- ~~**Pipe / tube surface**~~ -- `qaws_surface_pipe.h` / `qaws_surface_pipe.c`
- ~~**Bilinear and biquadratic patches**~~ -- `qaws_surface_bilinear.h/.c`, `qaws_surface_biquadratic.h/.c`
- ~~**Curve projection onto surface**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**3D curve offsetting**~~ -- `qaws_operations.h` / `qaws_operations.c`
- ~~**Approximate curve merging**~~ -- `qaws_operations.h` / `qaws_operations.c`
- ~~**Curve length matching**~~ -- `qaws_operations.h` / `qaws_operations.c`
- ~~**Geodesic curves on surfaces**~~ -- `qaws_inspect.h` / `qaws_inspect.c`
- ~~**Fillet and chamfer on 2D curves**~~ -- `qaws_operations.h` / `qaws_operations.c`
- ~~**Boolean operations on planar regions**~~ -- `qaws_boolean_2d.h` / `qaws_boolean_2d.c`
- ~~**Edge-flip geodesic (Sharp & Crane SGP 2020)**~~ -- `qaws_inspect.h` / `qaws_inspect.c` + `internal/qaws_internal_mesh.h/.c`
- ~~**Heat method geodesic distance (Crane et al. 2017)**~~ -- `qaws_inspect.h` / `qaws_inspect.c` + `internal/qaws_internal_sparse.h/.c`
- ~~**T-spline surfaces**~~ -- `qaws_surface_tspline.h` / `qaws_surface_tspline.c`
- ~~**Subdivision surfaces (Catmull-Clark, Loop)**~~ -- `qaws_surface_subdiv.h` / `qaws_surface_subdiv.c`
- ~~**Boundary representation (B-rep) shell**~~ -- `qaws_brep.h` / `qaws_brep.c`
- ~~**Surface filleting**~~ -- `qaws_surface_fillet.h` / `qaws_surface_fillet.c`
