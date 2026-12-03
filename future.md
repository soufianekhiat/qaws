# Qaws: Future Feature Proposals

Proposed features organized by category. Each entry describes what it is, why it matters, and how it fits the existing architecture.

---

## 1. New curve families

### 1.1 Rational Bezier

Weighted Bezier curves (separate from full NURBS). Useful for exact conics (circles, ellipses, parabolas) with minimal control points.

- New `qaws_rational_bezier_desc` with per-point weights
- Lighter than NURBS (no knot vector needed)
- Shares evaluation path with NURBS internally but simpler public API

### 1.2 Subdivision curves (Chaikin, Lane-Riesenfeld)

Limit curves from iterative refinement of a control polygon. Natural for design tools and mesh-based workflows.

- Evaluate by refining to a target depth then sampling
- Degrees of freedom map cleanly to control points
- Could share the vtable interface with a fixed span count after convergence

### 1.3 Clothoid / Euler spiral segments

Curves with linearly varying curvature, used in road design, railway layout, and smooth path planning.

- Parameterized by start curvature, end curvature, and arc length
- Evaluation via Fresnel integrals (series expansion or lookup)
- Natural companion to the traversal system for smooth acceleration transitions

### 1.4 Piecewise circular arcs

Sequences of tangent-continuous circular arcs. Common in CNC toolpaths, robotics, and 2D design.

- Defined by center, radius, start/end angle per segment
- Exact arc-length (no numerical integration needed)
- G1 continuity at joints

### 1.5 Composite / multi-segment curves

A curve built from heterogeneous segments (e.g., a line followed by a Bezier followed by an arc). Useful for path editors and CAD outlines.

- `qaws_composite_desc` taking an array of `qaws_curve*` segments
- Internally stitches parameter domains end-to-end
- Continuity reported per joint from actual derivative comparison

### 1.6 Polynomial curves (monomial basis)

Direct polynomial evaluation from coefficient arrays. Useful for physics simulations and analytical curves.

- `qaws_polynomial_desc` with coefficient array and degree
- Single-span, trivial derivative computation
- Lightweight alternative to Bezier for known analytical shapes

---

## 2. Curve operations

### 2.1 Splitting

Split a curve at a parameter value into two independent curves.

```c
qaws_status qaws_curve_split(
    qaws_curve const* curve,
    qaws_scalar parameter,
    qaws_curve** out_left,
    qaws_curve** out_right);
```

- Bezier: De Casteljau subdivision
- B-Spline / NURBS: knot insertion at split point
- Piecewise families: split at span boundary or subdivide the active span

### 2.2 Joining

Concatenate two curves into a single curve.

```c
qaws_status qaws_curve_join(
    qaws_curve const* first,
    qaws_curve const* second,
    qaws_curve** out_joined);
```

- Requires compatible dimension and family (or produces a composite)
- Reports resulting continuity at the join

### 2.3 Reversing

Reverse the parameterization direction of a curve.

```c
qaws_status qaws_curve_reverse(
    qaws_curve const* curve,
    qaws_curve** out_reversed);
```

- Reverses control point order and knot vector
- Useful for consistent winding direction in path operations

### 2.4 Reparameterization to arc length

Create a new curve object whose parameter domain maps linearly to arc length.

```c
qaws_status qaws_curve_reparameterize_arc_length(
    qaws_curve const* curve,
    unsigned int table_resolution,
    qaws_curve** out_curve);
```

- Bakes an arc-length table into the curve for O(1) distance-to-parameter lookup
- Simplifies downstream code that wants uniform-speed evaluation without a traversal object

### 2.5 Degree elevation / reduction

Change the polynomial degree without altering the curve shape (elevation) or with minimal error (reduction).

- **Elevation**: Bezier degree n to n+1, exact
- **Reduction**: Bezier degree n to n-1, least-squares approximation
- Useful for compatibility between systems that require specific degrees

### 2.6 Family conversion

Convert between curve representations.

| From | To | Method |
|---|---|---|
| Hermite | Bezier | Direct coefficient mapping |
| Catmull-Rom | Bezier | Per-span matrix conversion |
| Bezier | B-Spline | Knot insertion |
| B-Spline | NURBS | Set all weights to 1.0 |
| Any | Bezier chain | Piecewise approximation |

### 2.7 Offsetting

Create a parallel curve at a fixed distance from the original (2D only).

```c
qaws_status qaws_curve_offset_2d(
    qaws_curve const* curve,
    qaws_scalar distance,
    unsigned int sample_count,
    qaws_curve** out_offset);
```

- Approximate via sampling + normal displacement + re-fitting
- Exact offset curves are generally not polynomial, so approximation is expected

---

## 3. Analysis and queries

### 3.1 Inflection point detection

Find parameters where curvature changes sign (2D) or where torsion is zero (3D).

```c
qaws_status qaws_curve_find_inflections_2d(
    qaws_curve const* curve,
    qaws_scalar* out_parameters,
    unsigned int capacity,
    unsigned int* out_count);
```

- Root-finding on the curvature numerator (cross product of D1 and D2)
- Useful for segmenting curves for monotone processing

### 3.2 Extrema detection

Find parameter values where the curve reaches local min/max in a given axis.

```c
qaws_status qaws_curve_find_extrema(
    qaws_curve const* curve,
    unsigned int axis,  /* 0=x, 1=y, 2=z */
    qaws_scalar* out_parameters,
    unsigned int capacity,
    unsigned int* out_count);
```

- Root-finding on the derivative component
- Useful for tight bounding boxes (analytic bounds instead of sampling)

### 3.3 Self-intersection detection

Find parameter pairs where the curve crosses itself.

```c
qaws_status qaws_curve_find_self_intersections_2d(
    qaws_curve const* curve,
    qaws_scalar* out_params_a,
    qaws_scalar* out_params_b,
    unsigned int capacity,
    unsigned int* out_count);
```

- Bezier clipping or subdivision-based approach
- Important for path validation and boolean operations

### 3.4 Curve-curve intersection

Find intersection points between two curves.

```c
qaws_status qaws_curve_intersect_2d(
    qaws_curve const* a,
    qaws_curve const* b,
    qaws_scalar* out_params_a,
    qaws_scalar* out_params_b,
    unsigned int capacity,
    unsigned int* out_count);
```

- Bezier clipping, subdivision, or implicitization
- Essential for CAD, path planning, and collision detection

### 3.5 Frenet frame computation

Return the full Frenet-Serret frame (tangent, normal, binormal) at a parameter.

```c
qaws_status qaws_curve_compute_frenet_frame_3d(
    qaws_curve const* curve,
    qaws_scalar parameter,
    qaws_vec3* out_tangent,
    qaws_vec3* out_normal,
    qaws_vec3* out_binormal);
```

- Derived from D1 and D2 (tangent = normalize(D1), normal from curvature vector, binormal = T x N)
- Critical for camera paths, tube generation, and ribbon rendering
- 2D variant returns tangent and normal only

### 3.6 Curvature comb / curvature plot data

Sample curvature along the curve for visualization (curvature combs in CAD tools).

```c
qaws_status qaws_curve_sample_curvature_2d(
    qaws_curve const* curve,
    unsigned int sample_count,
    qaws_vec2* out_positions,
    qaws_scalar* out_curvatures);
```

### 3.7 Winding number

Compute the winding number of a closed 2D curve around a point. Useful for point-in-region tests.

---

## 4. Traversal enhancements

### 4.1 Easing functions

Add easing-based motion profiles (ease-in, ease-out, ease-in-out) using standard curves.

```c
typedef enum qaws_easing
{
    QAWS_EASING_LINEAR = 0,
    QAWS_EASING_QUAD_IN,
    QAWS_EASING_QUAD_OUT,
    QAWS_EASING_QUAD_IN_OUT,
    QAWS_EASING_CUBIC_IN,
    QAWS_EASING_CUBIC_OUT,
    QAWS_EASING_CUBIC_IN_OUT,
    QAWS_EASING_SINE_IN,
    QAWS_EASING_SINE_OUT,
    QAWS_EASING_SINE_IN_OUT
} qaws_easing;
```

- Maps normalized time [0,1] to normalized distance [0,1] before arc-length lookup
- Natural extension of the existing motion profile system

### 4.2 Jerk-limited (S-curve) motion profiles

Smooth acceleration profiles with bounded jerk for robotics and CNC.

- 7-segment trapezoidal velocity with jerk limits
- Parameters: max velocity, max acceleration, max jerk
- Produces smoother motion than trapezoidal speed profiles

### 4.3 Custom speed function

Allow the user to provide an arbitrary speed-as-a-function-of-distance callback.

```c
typedef qaws_scalar (*qaws_speed_fn)(
    qaws_scalar distance,
    void* user_data);

qaws_status qaws_traversal_create_custom(
    qaws_curve const* curve,
    qaws_speed_fn speed_fn,
    void* user_data,
    qaws_traversal** out_traversal);
```

### 4.4 Multi-curve traversal

Traverse a sequence of curves as a single continuous path.

```c
qaws_status qaws_traversal_create_chain(
    qaws_curve const* const* curves,
    unsigned int curve_count,
    qaws_traversal_desc const* desc,
    qaws_traversal** out_traversal);
```

- Stitches arc-length tables across multiple curves
- Single time/distance domain spanning the entire chain

### 4.5 Ping-pong and looping modes

Traversal modes that repeat or bounce when reaching the end.

```c
typedef enum qaws_wrap_mode
{
    QAWS_WRAP_CLAMP = 0,
    QAWS_WRAP_LOOP,
    QAWS_WRAP_PING_PONG
} qaws_wrap_mode;
```

### 4.6 Traversal state / iterator

A stateful iterator for frame-by-frame traversal with delta-time updates.

```c
qaws_status qaws_traversal_advance(
    qaws_traversal* traversal,
    qaws_scalar delta_time,
    qaws_eval_result_2d* out_result);
```

- Avoids recomputing distance-to-parameter from scratch each frame
- Maintains current position for incremental updates

---

## 5. Sampling enhancements

### 5.1 Curvature-weighted sampling

Distribute samples proportionally to curvature magnitude (more points in tight bends, fewer in straight sections).

- Combine arc-length table with curvature sampling
- Add `QAWS_SAMPLING_MODE_CURVATURE` to the traversal mode enum

### 5.2 Feature-preserving sampling

Detect and include inflection points, extrema, and curvature peaks in the sample set regardless of density.

### 5.3 Adaptive sampling for eval results

Extend adaptive sampling to `sample_eval_2d` / `sample_eval_3d` (currently adaptive only works with position-only sampling).

### 5.4 Streaming / callback-based sampling

Instead of filling a buffer, call a user callback for each sample point. Useful for very large curves or real-time rendering.

```c
typedef void (*qaws_sample_callback_2d)(
    qaws_vec2 position,
    qaws_scalar parameter,
    void* user_data);

qaws_status qaws_curve_sample_stream_2d(
    qaws_curve const* curve,
    qaws_sampling_desc const* desc,
    qaws_sample_callback_2d callback,
    void* user_data);
```

---

## 6. Serialization and interoperability

### 6.1 Binary serialization

Save and load curves to a compact binary format.

```c
qaws_status qaws_curve_serialize(
    qaws_curve const* curve,
    void* buffer,
    unsigned int buffer_size,
    unsigned int* out_bytes_written);

qaws_status qaws_curve_deserialize(
    void const* buffer,
    unsigned int buffer_size,
    qaws_curve** out_curve);
```

- Version-tagged format for forward compatibility
- Platform-independent byte order

### 6.2 JSON export / import

Human-readable serialization for tools, editors, and debugging.

### 6.3 SVG path export

Convert 2D curves to SVG path data strings (`M`, `C`, `Q` commands).

```c
qaws_status qaws_curve_to_svg_path_2d(
    qaws_curve const* curve,
    char* out_buffer,
    unsigned int buffer_size,
    unsigned int* out_length);
```

- Bezier curves map directly to SVG commands
- Other families approximated as piecewise cubic Bezier

### 6.4 Polyline import

Create a trajectory or Catmull-Rom curve from an array of points (polyline fitting).

### 6.5 Least-squares curve fitting

Fit a curve of a given family to a point cloud.

```c
qaws_status qaws_curve_fit_bspline(
    qaws_vec2 const* points,
    unsigned int point_count,
    unsigned int degree,
    unsigned int control_point_count,
    qaws_curve** out_curve);
```

- B-Spline / Bezier least-squares fitting
- Useful for digitized input, gesture recognition, data smoothing

---

## 7. Performance

### 7.1 SIMD evaluation

Vectorized evaluation of multiple parameters in a single call.

```c
qaws_status qaws_curve_evaluate_batch_2d(
    qaws_curve const* curve,
    qaws_scalar const* parameters,
    unsigned int count,
    unsigned int eval_flags,
    qaws_eval_result_2d* out_results);
```

- SSE/AVX on x86, NEON on ARM
- Evaluate 4 or 8 parameters simultaneously
- Most beneficial for Bezier (De Casteljau) and B-Spline (basis function) evaluation

### 7.2 Precomputed polynomial coefficients

For cubic curves (Hermite, Catmull-Rom, Trajectory), store per-span coefficients `a*t^3 + b*t^2 + c*t + d` at creation time instead of recomputing from basis functions on each evaluation.

- Already done for Catmull-Rom (`segment_coeffs`), extend to other families
- Trades memory for evaluation speed

### 7.3 Thread safety guarantees

Document and enforce thread safety:

- Curve objects are immutable after creation -- safe for concurrent reads
- Traversal objects with mutable state need documentation on concurrent access
- Consider `const`-correct API to make guarantees visible

### 7.4 Arena / pool allocator support

Allow users to provide a custom allocator for curve and traversal objects.

```c
typedef struct qaws_allocator
{
    void* (*alloc)(unsigned int size, void* user_data);
    void  (*free)(void* ptr, void* user_data);
    void* user_data;
} qaws_allocator;

qaws_status qaws_curve_create_bezier_ex(
    qaws_bezier_desc const* desc,
    qaws_allocator const* allocator,
    qaws_curve** out_curve);
```

- Critical for game engines and embedded systems
- Avoid malloc/free in hot paths

### 7.5 Stack-allocated small curves

For small curves (single-span Bezier, line segments), allow stack allocation without heap.

```c
qaws_status qaws_curve_create_bezier_inline(
    qaws_bezier_desc const* desc,
    qaws_curve_inline* out_curve);  /* fixed-size struct, no heap */
```

---

## 8. Surfaces (major extension)

### 8.1 Tensor-product surfaces

Natural extension from curves to surfaces using the same basis functions.

- Bezier patches
- B-Spline surfaces
- NURBS surfaces
- Evaluation at (u, v) returning position, partial derivatives, normal

### 8.2 Swept surfaces

Generate a surface by sweeping a 2D cross-section curve along a 3D path curve (using Frenet frames).

### 8.3 Ruled surfaces

Surface defined by linear interpolation between two boundary curves.

---

## 9. Platform and tooling

### 9.1 Language bindings

- **C++ wrapper**: RAII, method syntax, templates for 2D/3D
- **Python bindings**: via ctypes or pybind11, for prototyping and visualization
- **Rust bindings**: safe wrapper around the C API
- **WebAssembly**: compile with Emscripten for browser-based tools

### 9.2 Debug visualization server

Built-in HTTP server (opt-in) that serves SVG visualizations of curves during debugging.

### 9.3 Benchmark suite

Standardized benchmarks for:

- Evaluation throughput (evals/second per family)
- Arc-length computation accuracy vs. speed
- Adaptive sampling convergence
- Traversal overhead vs. raw evaluation

### 9.4 Fuzzing harness

Fuzz testing infrastructure for all creation and evaluation paths to ensure robustness against malformed inputs.

---

## Priority recommendations

| Priority | Feature | Rationale |
|---|---|---|
| High | Curve splitting (2.1) | Fundamental operation for editors and path tools |
| High | Frenet frame (3.5) | Trivial to implement from existing D1/D2, high utility |
| High | Family conversion (2.6) | Enables interoperability between curve types |
| High | SVG path export (6.3) | Natural companion to existing SVG test infrastructure |
| High | Batch evaluation (7.1) | Significant performance win for rendering |
| Medium | Custom allocator (7.4) | Required for game engine integration |
| Medium | Easing functions (4.1) | Small addition to traversal, large usability win |
| Medium | Inflection detection (3.1) | Enables monotone subdivision and better adaptive sampling |
| Medium | Curve-curve intersection (3.4) | Essential for CAD and path boolean operations |
| Medium | Binary serialization (6.1) | Persistence and tool integration |
| Low | Clothoid segments (1.3) | Specialized, road/railway use cases |
| Low | Surfaces (8.x) | Major scope expansion, separate project consideration |
| Low | Debug visualization (9.2) | Developer convenience, not end-user facing |
