Qaws 1.0.0 -- First Public Release

Release date: 2026-03-12

Qaws (Arabic for arc, bow, curve) is a dependency-free C11 library for creating, evaluating, sampling, traversing, and inspecting parametric curves and surfaces in 2D and 3D. One source, four backends: C, HLSL, GLSL, Halide.

This is the first public release.


HIGHLIGHTS

- 13 curve families covering the most common parametric representations, from simple Bezier and Hermite to NURBS, clothoids, and subdivision schemes.
- 5 surface types including tensor-product patches, swept, and ruled surfaces.
- Multi-backend architecture -- the same core evaluation headers compile as C, HLSL, GLSL, and Halide, enabling CPU and GPU evaluation from a single source.
- Zero dependencies -- C11 standard library only.
- SIMD batch evaluation on AVX2, SSE2, and NEON.
- float and double support via a single compile-time switch.


CURVE FAMILIES (13)

- Bezier -- Degree 1..N, 2D/3D
- Hermite -- Cubic, C1, 2D/3D
- Catmull-Rom -- Uniform/chordal/centripetal, open/closed, 2D/3D
- B-Spline -- Arbitrary degree, uniform/custom knots, open/closed, 2D/3D
- NURBS -- Arbitrary degree, weighted, open/closed, 2D/3D
- Trajectory -- Time-keyed cubic, optional velocity/acceleration, open/closed, 2D/3D
- Yuksel C2 -- Bezier/Circular/Elliptical/Hybrid modes, open/closed, 2D/3D
- Rational Bezier -- Weighted De Casteljau, 2D/3D
- Arc -- Circular/elliptical, multi-segment, 2D/3D
- Polynomial -- Monomial form, Horner evaluation, 2D/3D
- Clothoid -- Euler spiral, linear curvature, 2D
- Subdivision -- Chaikin, Lane-Riesenfeld 3/4, open/closed, 2D/3D
- Composite -- Heterogeneous multi-segment, 2D/3D


SURFACE TYPES (5)

- Bezier patch -- Tensor-product Bezier
- B-Spline -- Tensor-product B-Spline
- NURBS -- Tensor-product NURBS
- Swept -- Profile curve along a path curve
- Ruled -- Linear blend between two boundary curves


EVALUATION

- Position and derivatives up to D3
- Per-span evaluation for composite and spline curves
- SIMD-accelerated batch evaluation (AVX2, SSE2, NEON)
- Surface evaluation with partial derivatives and normals


SAMPLING

- Uniform parameter sampling
- Adaptive error-tolerance-based refinement
- Curvature-weighted: higher density in high-curvature regions
- Feature-preserving: captures inflections and extrema
- Streaming: callback-based for memory-constrained use


TRAVERSAL

- Parameter, arc-length, and timed traversal modes
- Motion profiles: constant speed, constant acceleration, trapezoidal, S-curve, custom
- 10 easing functions (quad, cubic, sine -- in/out/in-out)
- Wrap modes: clamp, loop, ping-pong
- Multi-curve traversal across joined curves


INSPECTION

- Arc length, bounding box, closest point
- Tangent, normal, curvature, torsion, speed
- Frenet frame (3D)
- Inflection points, extrema
- Winding number (2D)
- Curvature comb visualization
- Curve-curve intersection and self-intersection


OPERATIONS

- Split at parameter
- Join two curves
- Offset / parallel curve (2D, with self-intersection cleanup)
- Reverse
- Arc-length reparameterization


CONVERSION

- Hermite to Bezier, Catmull-Rom to Bezier
- Bezier to B-Spline, B-Spline to NURBS
- Degree elevation and degree reduction (Bezier)


IMPORT / EXPORT

- SVG path data export (exact for Bezier/Hermite/Catmull-Rom, approximate for others)
- Polyline export (uniform / curvature-weighted, 2D/3D)
- Polyline import as Catmull-Rom or Trajectory
- B-spline fitting (least-squares)


MULTI-BACKEND

The core evaluation math lives in header-only files. These compile on all four backends from the same source:

- C -- Full runtime, prepare functions, SIMD batch eval (float or double)
- HLSL -- 22 core eval functions (SM 5.0+, float)
- GLSL -- 22 core eval functions (Vulkan/OpenGL, float)
- Halide -- 22 core eval functions (symbolic IR)

Backend detection is automatic via compiler macros or forced through bootstrap headers (qaws_hlsl.h, qaws_glsl.h, qaws_halide.h).

Prepare functions pack curve coefficients into GPU-ready arrays for CPU-to-GPU upload.


DESIGN PRINCIPLES

- Zero dependencies -- C11 standard library only
- Immutable after creation -- curves and surfaces are thread-safe for concurrent reads
- Opaque handles -- all internal state is hidden
- Status codes everywhere -- every fallible function returns qaws_status
- Custom allocators -- _ex variants accept qaws_allocator for arena/pool/tracking
- Stack-allocated curves -- qaws_curve_inline for hot paths (no malloc, degree <= 7)


PLATFORM SUPPORT

- Linux (f32 and f64) -- Tested
- macOS (f32 and f64) -- Tested
- Windows (f32 and f64) -- Tested

CI runs on every push and pull request to main.


LICENSE

MIT.
