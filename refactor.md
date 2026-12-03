# Qaws Multi-Backend Refactor — Detailed Todo List

Reference: `backends.md` for architecture details.

Legend: `[ ]` todo, `[x]` done, `[-]` skipped/deferred

---

## Phase 1: `qaws_platform.h` + `qaws_core_types.h`

### 1.1 Create `src/qaws/qaws_platform.h`

- [x] Backend detection macros (`QAWS_BACKEND_C`, `_HLSL`, `_GLSL`, `_HALIDE`)
- [x] Auto-detect via `__HLSL_VERSION`, `GL_core_profile`, `GL_es_profile`, `HALIDE_HALIDERUNTIME_H`
- [x] Scalar type per backend (C float/double, HLSL float, GLSL float, Halide `qaws_halide_scalar` wrapper)
- [x] `QAWS_LITERAL(x)` — `x##f` in C-float, `x` in C-double, `(x)` in HLSL/GLSL, `Halide::Internal::make_const(...)` in Halide
- [x] `QAWS_ZERO`, `QAWS_ONE`, `QAWS_EPSILON`
- [x] Qualifier macros: `QAWS_INLINE`, `QAWS_CONSTEXPR`, `QAWS_TYPE_DEF`
- [x] Math macros: `QAWS_SQRT`, `QAWS_FABS`, `QAWS_FLOOR`, `QAWS_CEIL`, `QAWS_SIN`, `QAWS_COS`, `QAWS_ATAN2`, `QAWS_POW`, `QAWS_FMOD`
- [x] `QAWS_SELECT(cond, t, f)` — ternary in C/HLSL/GLSL, `Halide::select()` in Halide
- [x] Utility functions: `qaws_min`, `qaws_max`, `qaws_clamp`, `qaws_lerp` — inline in C, macros to intrinsics in HLSL/GLSL/Halide

### 1.2 Create `src/qaws/qaws_core_types.h`

- [x] `qaws_vec2`, `qaws_vec3` via `QAWS_TYPE_DEF`
- [x] `qaws_eval_2d` (position + d1 + d2), `qaws_eval_3d`
- [x] `QAWS_CORE_MAX_DEGREE` (default 16), `QAWS_CORE_MAX_POINTS`
- [x] Guard: do not include in C backend when `qaws_types.h` is already included (binary-compatible but avoid double typedef)

### 1.3 Replace scalar cast patterns in existing `.c` files

Every `(qaws_scalar)X.Y` becomes `QAWS_LITERAL(X.Y)`. Every direct math call becomes the corresponding macro. These files only run on the C backend, so the macros just expand to what's already there — pure refactor, zero functional change.

#### `qaws_internal_basis.c`

- [x] Line 18: `(qaws_scalar)1` → `QAWS_ONE`
- [x] Line 39: `(qaws_scalar)degree` → leave as-is (integer cast, not a literal)
- [x] Lines 60–83: replace ~15 literal casts (`(qaws_scalar)2`, `3`, `-2`, `4`, `6`, `-6`, `12`, `-12`) with `QAWS_LITERAL()`
- [x] Lines 133–195: replace `(qaws_scalar)0` → `QAWS_ZERO`, `(qaws_scalar)1` → `QAWS_ONE`
- [x] Lines 226–231: `(qaws_scalar)p` and `(qaws_scalar)(p - d)` — leave as-is (integer-to-float casts, not literals)

#### `qaws_hermite.c`

- [x] Lines 46–59: replace `(qaws_scalar)3.0`, `2.0`, `6.0` with `QAWS_LITERAL()` (~12 instances)
- [x] Lines 103–119: same pattern, 3D variant (~12 instances)
- [x] Line 217: `(qaws_scalar)0` → `QAWS_ZERO`
- [x] Lines 280–281: `(qaws_scalar)2.0`, `(qaws_scalar)-3.0`, `(qaws_scalar)3.0`

#### `qaws_catmull_rom.c`

- [x] Lines 19–26: `(qaws_scalar)0.0`, `1.0`, `0.5` → `QAWS_ZERO`, `QAWS_ONE`, `QAWS_LITERAL(0.5)`
- [x] Lines 39–51: more `(qaws_scalar)0.0`, `1.0`
- [x] Lines 80–89: epsilon comparisons `(qaws_scalar)1e-10` → `QAWS_LITERAL(1e-10)` or dedicated `QAWS_EPSILON`
- [x] Lines 100–109: `(qaws_scalar)0.0` assignments
- [x] Lines 122–123, 171–184, 235–251: derivative coeff literals `3.0`, `2.0`, `6.0`
- [x] Lines 425–469: additional constructor logic
- [x] Line 53: `sqrt((double)dist_sq)` → `QAWS_SQRT(dist_sq)` (remove double cast)
- [x] Line 54: `pow((double)dist, (double)alpha)` → `QAWS_POW(dist, alpha)`
- [x] Lines 438, 453, 468–469: same `sqrt`/`pow` pattern

#### `qaws_trajectory.c`

- [x] Lines 31–32, 43–44, 55–56: `(qaws_scalar)1e-15`, `(qaws_scalar)1.0`
- [x] Lines 91, 161: `(qaws_scalar)1e-10`
- [x] Lines 107–125: derivative literals `3.0`, `2.0`, `6.0`, `1.0`
- [x] Lines 180–201: 3D variant
- [x] Lines 463–464: `(qaws_scalar)2.0`, `(qaws_scalar)-3.0`, `(qaws_scalar)3.0`

#### `qaws_bspline.c`

- [x] Line 34: `(qaws_scalar)0.0` → `QAWS_ZERO`
- [x] Lines 111–290: multiple `(qaws_scalar)0.0` initializations

#### `qaws_nurbs.c`

- [x] Line 119: `(qaws_scalar)1e-15`, `(qaws_scalar)-1e-15`
- [x] Line 122: `(qaws_scalar)1.0` → `QAWS_ONE`
- [x] Lines 146–161: `(qaws_scalar)2.0`, `(qaws_scalar)3.0`
- [x] Lines 236–285: 3D variant — same pattern

#### `qaws_rational_bezier.c`

- [x] Line 66: `(qaws_scalar)1e-15`, `(qaws_scalar)-1e-15`
- [x] Line 68: `(qaws_scalar)1.0` → `QAWS_ONE`
- [x] Lines 105–130: `(qaws_scalar)2.0`, `(qaws_scalar)3.0`
- [x] Lines 169–244: 3D variant

#### `qaws_polynomial.c`

- [x] Lines 44, 60, 76: `(qaws_scalar)0` → `QAWS_ZERO`

#### `qaws_arc.c`

- [x] Lines 60–61, 127–128: `cos((double)theta)` → `QAWS_COS(theta)`, `sin(...)` → `QAWS_SIN(...)`
- [x] Lines 211–240: six more `cos()`/`sin()` calls
- [x] Line 27, 331: `fabs((double)sweep)` → `QAWS_FABS(sweep)`
- [x] Lines 223, 251, 331, 335: `(qaws_scalar)1e-10`, `(qaws_scalar)1e-15`
- [x] Lines 321–359: `(qaws_scalar)0` → `QAWS_ZERO`

#### Surface files

- [x] `qaws_surface_bezier.c`: `(qaws_scalar)1 - t` → `QAWS_ONE - t`, `sqrt` → `QAWS_SQRT`, epsilon → `QAWS_LITERAL`
- [x] `qaws_surface_bspline.c`: `sqrt` → `QAWS_SQRT`, epsilon → `QAWS_LITERAL`
- [x] `qaws_surface_nurbs.c`: epsilon, `QAWS_ONE`, `QAWS_LITERAL(2.0)` replacements
- [x] `qaws_surface_swept.c`: `QAWS_ONE`, `QAWS_LITERAL(0.5)`, `QAWS_LITERAL(2.0)`, `QAWS_LITERAL(1e-5)`
- [x] `qaws_surface_ruled.c`: `(qaws_scalar)1 - v` → `QAWS_ONE - v`

### 1.4 Verify

- [x] Full build passes with no warnings after all replacements
- [x] All existing tests pass (zero functional change)

---

## Phase 2: Core Eval Headers

All headers go in `src/qaws/core/`. Each is header-only, compiles on all four backends.

### 2.1 `core/qaws_decasteljau_core.h`

Source: `qaws_internal_basis.c` (`qaws_internal_decasteljau`, `qaws_internal_bezier_derivative_points`), `qaws_bezier.c`

- [x] `qaws_bezier3_eval_2d(p0, p1, p2, p3, t)` — cubic specialization, position only, 2D
- [x] `qaws_bezier3_eval_3d(...)` — 3D variant
- [x] `qaws_decasteljau_2d(cp[], degree, t)` — arbitrary-degree, position only
- [x] `qaws_decasteljau_3d(cp[], degree, t)` — 3D variant
- [x] `qaws_bezier_deriv_points_2d(cp[], degree, out_dp[])` — derivative control points
- [x] `qaws_bezier_deriv_points_3d(...)` — 3D variant
- [x] `qaws_decasteljau_eval_2d(cp[], degree, t, eval_flags)` → `qaws_eval_2d` (position + D1/D2)
- [x] `qaws_decasteljau_eval_3d(...)` → `qaws_eval_3d`
- [x] Refactor `qaws_bezier.c` to `#include` and call core functions
- [x] Verify: bezier tests pass unchanged

### 2.2 `core/qaws_cubic_poly_core.h`

Source: identical eval code in `qaws_hermite.c`, `qaws_catmull_rom.c`, `qaws_trajectory.c`

- [x] `qaws_cubic_eval_2d(a, b, c, d, t, eval_flags)` → `qaws_eval_2d`
- [x] `qaws_cubic_eval_3d(a, b, c, d, t, eval_flags)` → `qaws_eval_3d`
- [x] Supports position + D1 + D2 (D3 = `6*a` handled separately in C wrapper)
- [x] Refactor `qaws_hermite.c:hermite_eval_span_2d/3d` to call `qaws_cubic_eval_2d/3d`
- [x] Refactor `qaws_catmull_rom.c:catmull_rom_eval_span_2d/3d` to call `qaws_cubic_eval_2d/3d`
- [x] Refactor `qaws_trajectory.c:trajectory_eval_span_2d/3d` to call `qaws_cubic_eval_2d/3d`
- [x] Verify: hermite, catmull-rom, trajectory tests pass unchanged

### 2.3 `core/qaws_bspline_basis_core.h`

Source: `qaws_internal_basis.c` (`qaws_internal_bspline_basis`, `qaws_internal_bspline_basis_derivs`, `qaws_internal_find_knot_span`)

- [x] `qaws_find_span(knots[], knot_count, degree, num_cp, t)` — bounded `for` loop (GLSL-safe, ≤20 iters)
- [x] `qaws_bspline_basis(knots[], degree, span, t, out_N[])` — basis functions
- [x] `qaws_bspline_basis_derivs(knots[], degree, span, t, max_k, out_ders[])` — basis + derivatives, **stack buffer only** (no malloc)
- [x] `QAWS_CORE_MAX_DERIV` = 3
- [x] Guard entire file with `#if QAWS_BACKEND != QAWS_BACKEND_HALIDE` (Cox-de Boor has data-dependent indexing incompatible with Halide)
- [x] **Bug fix**: remove `malloc`/`free` in `qaws_bspline.c:bspline_eval_span_2d` — replace with stack buffer `qaws_scalar ders[4 * QAWS_CORE_MAX_POINTS]`
- [x] **Bug fix**: same in `qaws_bspline.c:bspline_eval_span_3d`
- [x] Verify: bspline tests pass with stack buffer

### 2.4 `core/qaws_bspline_eval_core.h`

Source: `qaws_bspline.c` — the `sum(basis[j] * cp[span-degree+j])` weighted sum

- [x] `qaws_bspline_eval_2d(local_cp[], local_knots[], degree, span, t, eval_flags)` → `qaws_eval_2d`
- [x] `qaws_bspline_eval_3d(...)` → `qaws_eval_3d`
- [x] Depends on `qaws_bspline_basis_core.h`
- [x] `qaws_bspline.c` includes core header (eval functions kept inline due to knot span extraction complexity)
- [x] Verify: bspline tests pass

### 2.5 `core/qaws_nurbs_eval_core.h`

Source: `qaws_nurbs.c` — `A^(k)/W^(k)` accumulation + quotient rule

- [x] `qaws_nurbs_eval_2d(local_cp[], local_knots[], local_weights[], degree, span, t, eval_flags)` → `qaws_eval_2d`
- [x] `qaws_nurbs_eval_3d(...)` → `qaws_eval_3d`
- [x] Quotient rule: `C' = (A' - C*W') / W`, same for D2/D3
- [x] Depends on `qaws_bspline_basis_core.h`
- [x] `qaws_nurbs.c` includes core header (eval functions kept inline due to extraction complexity)
- [x] Verify: nurbs tests pass

### 2.6 `core/qaws_rational_bezier_core.h`

Source: `qaws_rational_bezier.c` — homogeneous De Casteljau + quotient rule

- [x] `qaws_rational_bezier_eval_2d(weighted_cp[], degree, t, eval_flags)` → `qaws_eval_2d`
- [x] `qaws_rational_bezier_eval_3d(...)` → `qaws_eval_3d`
- [x] Weighted CPs are `(w*x, w*y, w)` for 2D or `(w*x, w*y, w*z, w)` for 3D — pre-computed by prepare
- [x] Depends on `qaws_decasteljau_core.h` for the De Casteljau step on homogeneous coords
- [x] `qaws_rational_bezier.c` includes core header
- [x] Verify: rational_bezier tests pass

### 2.7 `core/qaws_horner_core.h`

Source: `qaws_polynomial.c` — `poly_horner`, `poly_horner_d1`, `poly_horner_d2`, `poly_horner_d3`

- [x] `qaws_horner_2d(coeffs[], degree, t)` → `qaws_vec2` (position only)
- [x] `qaws_horner_eval_2d(coeffs[], degree, t, eval_flags)` → `qaws_eval_2d`
- [x] `qaws_horner_3d(...)`, `qaws_horner_eval_3d(...)` — 3D variants
- [x] Stride-based: coefficients stored as `[x0,y0, x1,y1, ...]` for 2D
- [x] Refactor `qaws_polynomial.c` to `#include` and call core for position/D1/D2
- [x] Verify: polynomial tests pass

### 2.8 `core/qaws_arc_core.h`

Source: `qaws_arc.c` — parametric `cos(θ)/sin(θ)` with plane basis

- [x] `qaws_arc_eval_2d(axis_u, axis_v, theta_start, theta_range, t)` → `qaws_vec2`
- [x] `qaws_arc_eval_3d(center, axis_u, axis_v, theta_start, theta_range, t)` → `qaws_vec3`
- [x] Full eval with derivatives: `qaws_arc_eval_full_2d(...)` → `qaws_eval_2d`
- [x] Uses `QAWS_SIN`, `QAWS_COS`
- [x] Refactor `qaws_arc.c` to `#include` and call core
- [x] Verify: arc tests pass

### 2.9 `core/qaws_surface_core.h`

Source: `qaws_surface_bezier.c`, `qaws_surface_bspline.c` — tensor-product evaluation

- [x] Tensor-product Bezier surface eval (De Casteljau along u then v)
- [x] Tensor-product B-spline surface eval (basis along u and v), guarded with `#if QAWS_BACKEND != QAWS_BACKEND_HALIDE`
- [x] 3D only (surfaces are always 3D output)
- [-] Refactor `qaws_surface_bezier.c`, `qaws_surface_bspline.c` to call core — kept inline (surface eval involves significant local state management)
- [x] Verify: surface tests pass

### 2.10 Verify all

- [x] Full build, all tests pass
- [x] No remaining `malloc`/`free` in any eval hot path
- [x] All core headers compile standalone with only `qaws_platform.h` + `qaws_core_types.h` dependency

---

## Phase 3: Prepare Functions

### 3.1 Create `src/qaws/qaws_prepare.h`

Public header with all prepare function declarations:

- [x] `qaws_hermite_prepare_2d` / `_3d` — points + tangents → a,b,c,d coefficients per span
- [x] `qaws_catmull_rom_prepare_2d` / `_3d` — interpolation points + parameterization → a,b,c,d + span_count
- [x] `qaws_trajectory_prepare_2d` / `_3d` — positions + times + degree → a,b,c,d + span_count
- [x] `qaws_bezier_prepare_deriv_2d` / `_3d` — CPs → derivative CPs (D1, D2, D3)
- [x] `qaws_rational_bezier_prepare_2d` / `_3d` — CPs + weights → homogeneous weighted CPs
- [x] `qaws_arc_prepare_2d` / `_3d` — center, radii, angles → axis vectors + theta range

### 3.2 Create `src/qaws/qaws_prepare.c`

Implementations. Each extracts the computation currently inside `qaws_curve_create_*()`:

- [x] `qaws_hermite_prepare_2d/3d` — extract from `qaws_hermite.c` creation path (the span_coeffs computation)
- [x] `qaws_catmull_rom_prepare_2d/3d` — extract from `qaws_catmull_rom.c` `compute_segment_coefficients()`
- [x] `qaws_trajectory_prepare_2d/3d` — extract from `qaws_trajectory.c` creation path
- [x] `qaws_bezier_prepare_deriv_2d/3d` — wraps `qaws_bezier_deriv_points_2d/3d` from core header
- [x] `qaws_rational_bezier_prepare_2d/3d` — extract the `weighted_points` computation from `qaws_rational_bezier.c` creation
- [x] `qaws_arc_prepare_2d/3d` — extract axis/angle computation from `qaws_arc.c` creation

### 3.3 Refactor existing create functions

Each `qaws_curve_create_*()` should call the corresponding prepare function internally, then store the result in the impl struct. This preserves the C runtime API while eliminating code duplication.

- [x] `qaws_curve_create_hermite` → calls `qaws_hermite_prepare_*` internally
- [x] `qaws_curve_create_catmull_rom` → calls `qaws_catmull_rom_prepare_*`
- [x] `qaws_curve_create_trajectory` → calls `qaws_trajectory_prepare_*` (when no user-provided velocities)
- [x] `qaws_curve_create_rational_bezier` → calls `qaws_rational_bezier_prepare_*`
- [-] `qaws_curve_create_arc` → skipped (creation stores pre-built segments directly, no computation to delegate)
- [x] Bezier create stays as-is (CPs are already flat, no prepare needed for basic eval)

### 3.4 Update `_ex` allocator variants

Prepare functions don't allocate — they write to caller-provided buffers. But the existing `_ex` create functions that call prepare still allocate the impl struct via the custom allocator. Verify these still work:

- [x] `qaws_curve_create_hermite_ex` — uses allocator for impl, calls prepare for coefficients
- [x] `qaws_curve_create_catmull_rom_ex` — same pattern
- [x] `qaws_curve_create_trajectory_ex` — same
- [x] `qaws_curve_create_bspline_ex` — unchanged (no prepare function)
- [x] `qaws_curve_create_nurbs_ex` — unchanged
- [x] All 6 `_ex` variants pass tests

### 3.5 Add `qaws_prepare.c` to build

- [x] Add `src/qaws/qaws_prepare.c` to Sharpmake `QawsLib.cs` source root (auto-picked up under `src/qaws/`)
- [x] Mirror in CMakeLists.txt source list (backup build)

### 3.6 Verify

- [x] Full build passes
- [x] All existing tests pass (C runtime API unchanged)
- [ ] Write new tests that call prepare+eval directly (bypass `qaws_curve*`), verify results match

---

## Phase 4: Bootstrap Headers + Example Shaders

### 4.1 Bootstrap headers

- [x] Create `src/qaws/qaws_hlsl.h` — force `QAWS_BACKEND 1`, include platform + types
- [x] Create `src/qaws/qaws_glsl.h` — force `QAWS_BACKEND 2`, include platform + types
- [x] Create `src/qaws/qaws_halide.h` — force `QAWS_BACKEND 3`, include `<Halide.h>`, platform + types

### 4.2 Example shaders

- [x] `examples/eval_bezier.hlsl` — cubic Bezier compute shader, reads 4 CPs from StructuredBuffer
- [x] `examples/eval_bezier.comp` — GLSL equivalent (SSBO)
- [x] `examples/eval_cubic_poly.hlsl` — Hermite/CatmullRom/Trajectory eval from pre-computed span coefficients
- [x] `examples/eval_cubic_poly.comp` — GLSL equivalent
- [x] `examples/eval_bspline.hlsl` — B-spline with buffer extraction + span finding
- [x] `examples/eval_bspline.comp` — GLSL equivalent
- [x] `examples/eval_bezier_halide.cpp` — Halide generator for Bezier batch eval

### 4.3 Install rules

- [x] Install `qaws_platform.h`, `qaws_core_types.h`, bootstrap headers to `${CMAKE_INSTALL_INCLUDEDIR}/qaws`
- [x] Install `core/*.h` to `${CMAKE_INSTALL_INCLUDEDIR}/qaws/core`
- [x] Install `qaws_prepare.h` to `${CMAKE_INSTALL_INCLUDEDIR}/qaws`

---

## Phase 5: SIMD Batch Evaluation (C backend only)

### 5.1 SIMD abstraction

- [x] Create `src/qaws/simd/qaws_simd.h` — ISA detection (AVX2/SSE2/NEON/scalar fallback)
- [x] Create `src/qaws/simd/qaws_simd_types.h` — width-generic type aliases (`qaws_simd`, `qaws_simd_set1`, etc.)
- [x] Create `src/qaws/simd/qaws_simd_sse2.h` — SSE2 intrinsics (f32×4, f64×2)
- [x] Create `src/qaws/simd/qaws_simd_avx2.h` — AVX2 intrinsics (f32×8, f64×4)
- [x] Create `src/qaws/simd/qaws_simd_neon.h` — ARM NEON intrinsics (f32×4)
- [x] Create `src/qaws/simd/qaws_simd_scalar.h` — scalar fallback (width 1)

### 5.2 Batch eval implementations

- [x] `src/qaws/batch/qaws_batch_bezier.c` — SIMD De Casteljau for N parameters
- [x] `src/qaws/batch/qaws_batch_bspline.c` — scalar B-spline batch (span-finding is inherently serial)
- [x] `src/qaws/batch/qaws_batch_nurbs.c` — NURBS batch with quotient rule
- [x] `src/qaws/batch/qaws_batch_surface.c` — tensor-product grid eval (Bezier, B-spline, NURBS)

### 5.3 Integration

- [ ] Hook into existing `qaws_curve_evaluate_batch_2d/3d` — dispatch to SIMD path for supported families, fall back to scalar loop for others
- [x] Sharpmake: add SIMD option (`SimdMode` fragment) to `common.cs`, conditional source exclusion for `batch/` when off
- [x] Mirror in CMakeLists.txt: `option(QAWS_ENABLE_SIMD)`, auto-detect ISA (AVX2/SSE2/NEON)

### 5.4 Verify

- [ ] Batch eval results match scalar eval within epsilon
- [ ] Benchmark: measure throughput improvement on Bezier and B-spline

---

## Cross-Cutting Concerns

### Build system (Sharpmake primary, CMake backup)

- [x] Sharpmake: `core/` headers are header-only — auto-discovered under `SourceRootPath`
- [x] Sharpmake: `qaws_prepare.c` auto-discovered under `src/qaws/` source root
- [x] Sharpmake: SIMD option in `common.cs` with conditional `batch/` source exclusion
- [x] CMakeLists.txt: mirror all Sharpmake changes (add `core/` headers, `qaws_prepare.c`, SIMD option, install rules)
- [x] HLSL/GLSL/Halide code is written but **not** integrated into unit tests or CI — manual validation only

### Testing

- [x] After Phase 1: all existing tests pass (literal macro replacements are no-ops)
- [x] After Phase 2: all existing tests pass (core extraction is internal refactor)
- [x] After Phase 2: B-spline eval no longer calls malloc (stack buffer `ders_buf[4 * QAWS_CORE_MAX_POINTS]`)
- [ ] After Phase 3: new direct prepare+eval tests (bypass `qaws_curve*`, compare results)
- [ ] After Phase 5: batch eval results match scalar eval within epsilon, benchmark improvement
- [x] Note: HLSL/GLSL/Halide bootstrap headers and example shaders are **not unit tested** — code is provided but compilation/validation is the user's responsibility

### Risk areas

- [x] **B-spline malloc removal**: stack buffer `4 * QAWS_CORE_MAX_POINTS` = 4 * 17 = 68 scalars = 272 bytes. Confirmed `max_deriv_order ≤ 3` and `degree ≤ QAWS_CORE_MAX_DEGREE`.
- [x] **Catmull-Rom prepare**: split into two steps — `compute_knot_params` remains in .c for `impl->knot_params`, prepare handles coefficients only.
- [x] **Trajectory prepare**: handles degree 3 path; user-provided velocities bypass prepare and use inline path.
- [x] **GLSL bounded loops**: all core header loops use compile-time or uniform upper bounds (`QAWS_CORE_MAX_DEGREE`, `QAWS_CORE_MAX_POINTS`).
- [x] **Halide guard**: `qaws_bspline_basis_core.h`, `qaws_bspline_eval_core.h`, and `qaws_surface_core.h` (B-spline section) guarded with `#if QAWS_BACKEND != QAWS_BACKEND_HALIDE`.
