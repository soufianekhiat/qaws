# Qaws: Gap Analysis & Implementation Status

Gap analysis between `qaws_design.md` / `qaws_spec.md` and the implementation.

---

## Implemented (previously missing)

### 1. Derived geometric helpers (spec section 3.8)

The spec requires public helper functions for tangent, curvature, torsion, and speed. These are now implemented in `qaws_inspect.h` / `qaws_inspect.c`:

| Function | Description |
|---|---|
| `qaws_curve_compute_tangent_2d` | Unit tangent vector (normalized D1) |
| `qaws_curve_compute_tangent_3d` | Unit tangent vector (normalized D1) |
| `qaws_curve_compute_curvature_2d` | Signed curvature: `(d1.x*d2.y - d1.y*d2.x) / |d1|^3` |
| `qaws_curve_compute_curvature_3d` | Unsigned curvature: `|d1 x d2| / |d1|^3` |
| `qaws_curve_compute_torsion_3d` | Torsion: `(d1 x d2) . d3 / |d1 x d2|^2` |
| `qaws_curve_compute_speed` | Parametric speed: `|d1|` (works for 2D and 3D) |

All derived from the existing D1/D2/D3 evaluation infrastructure. Tests in `test_geometric_helpers`.

### 2. Adaptive sampling (spec section 3.6)

The `qaws_sampling_desc` struct had `use_adaptive_sampling` and `error_tolerance` fields, but the sampling functions ignored them. Now implemented in `qaws_sampling.c`:

- Recursive midpoint subdivision (chord-to-curve distance check)
- Max recursion depth of 10 levels
- Works for both 2D and 3D position sampling (`sample_2d` / `sample_3d`)
- Uses `sample_count` as the initial number of uniform segments
- Dynamic buffer with realloc for variable output size
- Returns `QAWS_STATUS_BUFFER_TOO_SMALL` if output capacity is insufficient

Tests in `test_adaptive_sampling`.

### 3. Yuksel C2 interpolating splines (spec section 3.3)

Cem Yuksel's C2 interpolating splines implemented as `QAWS_CURVE_KIND_YUKSEL`:

- All 4 modes: Bezier, Circular, Elliptical, Hybrid
- 2D support for all modes; 3D support for Bezier mode
- cos^2/sin^2 blending for C2 continuity at join points
- Open and closed curve support
- Full D1/D2 derivative evaluation via product rule through blending

Files: `qaws_yuksel.h`, `qaws_yuksel.c`, internal types in `qaws_internal_types.h`.

---

## Not feasible to implement

### Generalized Hermite (arbitrary degree)

The spec mentions supporting degrees beyond cubic for Hermite curves. This is **not feasible** without a fundamental redesign:

- `qaws_hermite.c` uses cubic Hermite basis functions (4 basis functions for 4 constraints: 2 positions + 2 tangents)
- Degree 5+ Hermite requires entirely new basis functions and additional data per segment (e.g., curvature constraints for quintic)
- The `qaws_hermite_desc` struct only accepts position + tangent pairs -- there is no way to specify higher-order constraints
- The internal span mapper and basis evaluator are hardcoded for cubic

**Recommendation:** Keep Hermite as cubic-only. If quintic interpolation is needed in the future, it would be a new curve family.

### Generalized Trajectory (arbitrary degree)

Same issue as Hermite -- `qaws_trajectory.c` is fundamentally cubic:

- Uses cubic Hermite basis with automatically computed tangents
- `degree != 3` check at line 343 rejects non-cubic
- Supporting higher degrees would require different basis functions and a new tangent computation scheme

**Recommendation:** Keep Trajectory as cubic-only.

---

## Optional / future work

### Conversion utilities

The design doc mentions potential conversion between curve families (e.g., Bezier to B-Spline, Catmull-Rom to Bezier). These are useful but not required by the spec:

- **Bezier to B-Spline**: Insert knots to create B-Spline representation
- **Catmull-Rom to Bezier**: Each span can be expressed as a cubic Bezier
- **Hermite to Bezier**: Direct conversion via tangent-to-control-point mapping
- **Degree elevation**: Raise Bezier degree without changing shape

These would be additive features with no impact on existing functionality.

### Circular / Elliptical Yuksel in 3D

The Circular and Elliptical Yuksel modes currently only work in 2D because they rely on circumscribed circle fitting (perpendicular bisector intersection) and ellipse fitting, which are inherently 2D geometric constructions. Extending to 3D would require:

- Projecting 3 consecutive points onto their local osculating plane
- Performing the 2D fitting in that plane
- Mapping arc evaluation back to 3D

This is feasible but adds complexity. The Bezier mode works in 3D and is the most general fallback.
