# API Reference: qaws_convert.h

Conversions between curve families and Bezier degree changes. Each function creates a new curve, owned by the
caller (destroy it with `qaws_curve_destroy`, see [curve.md](curve.md)), allocated with the source curve's
allocator; the output is set to NULL on failure. All are thread-safe: they only read the input curve.

Names are shown unsuffixed; each exists as `_f32` and `_f64` (see [precision.md](precision.md)).

Common statuses: `QAWS_STATUS_INVALID_ARGUMENT` for a null pointer, `QAWS_STATUS_UNSUPPORTED_OPERATION` when the
source is not of the required kind, `QAWS_STATUS_ALLOCATION_FAILURE`.

Related: [bezier.md](bezier.md), [bspline.md](bspline.md), [nurbs.md](nurbs.md), [hermite.md](hermite.md),
[catmull_rom.md](catmull_rom.md), [operations.md](operations.md) (`qaws_curve_extract` converts pieces of any
family).

---

## Family conversions

```c
qaws_status qaws_curve_convert_hermite_to_bezier(
    qaws_curve** out_bezier,
    qaws_curve const* curve,
    unsigned int span_index);

qaws_status qaws_curve_convert_catmull_rom_to_bezier(
    qaws_curve** out_bezier,
    qaws_curve const* curve,
    unsigned int span_index);

qaws_status qaws_curve_convert_bezier_to_bspline(
    qaws_curve** out_bspline,
    qaws_curve const* curve);

qaws_status qaws_curve_convert_bspline_to_nurbs(
    qaws_curve** out_nurbs,
    qaws_curve const* curve);
```

| Function | Source | Result |
|---|---|---|
| `convert_hermite_to_bezier` | Hermite | one span as a cubic Bezier: `P0`, `P0 + M0/3`, `P1 - M1/3`, `P1` |
| `convert_catmull_rom_to_bezier` | Catmull-Rom | one span (its cubic over [0, 1]) as a cubic Bezier |
| `convert_bezier_to_bspline` | Bezier | B-spline of the same degree and control points, clamped knots `[0 x (degree+1), 1 x (degree+1)]` |
| `convert_bspline_to_nurbs` | B-spline | NURBS with the same control points and knots, all weights 1 |

- The per-span conversions take a 0-based `span_index`; `QAWS_STATUS_OUT_OF_RANGE` when it is not below the span
  count. The Bezier's parameter runs over [0, 1] for that span.
- All four conversions are exact.

---

## Any curve as a NURBS

```c
qaws_status qaws_curve_approximate_nurbs(
    qaws_curve** out_curve,
    qaws_curve const* curve,
    qaws_scalar tolerance);
```

- A curve with an exact NURBS form (`qaws_curve_get_nurbs_form`, `qaws_inspect.h`): that NURBS, exactly; the
  tolerance is unused.
- Any other curve (clothoid, Yuksel, offset, ...): a cubic B-spline within `tolerance` (world units) of it, on the same
  parameter range, its span boundaries kept as knots. Each span is split until the fit is within a quarter of the
  tolerance at three probes per piece; the quarter is margin for the points between probes. A clothoid of length 4
  fitted to 1e-6 stays within 3e-7 of it at 1000 samples.
- `QAWS_STATUS_INVALID_ARGUMENT` for a null pointer or a tolerance not above 0.

---

## Any surface as a NURBS

```c
qaws_status qaws_surface_approximate_nurbs(
    qaws_surface** out_surface,
    qaws_surface const* surface,
    qaws_scalar tolerance);
```

- A surface with an exact NURBS form (`qaws_surface_get_nurbs_form`, `qaws_inspect.h`): that NURBS, exactly; the
  tolerance is unused.
- Any other surface (Coons or Gordon of a rational curve, swept, offset, ...): a bicubic B-spline on the same
  parameter ranges, interpolating it at the Greville points of uniform spans. The spans double in both directions
  until the fit is within a quarter of the tolerance at nine probes per cell. A Coons patch with a rational quadratic
  edge fitted to 1e-3 takes 8 x 8 spans and stays within 5e-5 of it on a 17 x 17 grid.
- `QAWS_STATUS_NUMERICAL_FAILURE` when 512 spans a direction are not enough (a crease or a jump inside),
  `QAWS_STATUS_INVALID_ARGUMENT` for a null pointer or a tolerance not above 0.

---

## Degree elevation and reduction

```c
qaws_status qaws_curve_elevate_degree(
    qaws_curve** out_elevated,
    qaws_curve const* curve);

qaws_status qaws_curve_reduce_degree(
    qaws_curve** out_reduced,
    qaws_curve const* curve);
```

Both accept Bezier curves only (`QAWS_STATUS_UNSUPPORTED_OPERATION` for other kinds).

- `elevate_degree`: degree n to n + 1, exact (`Q[i] = i/(n+1) P[i-1] + (1 - i/(n+1)) P[i]`).
- `reduce_degree`: degree n to n - 1, an approximation: the least-squares fit (L2 over [0, 1]) that keeps both end
  points. `QAWS_STATUS_INVALID_DEGREE` below degree 2; `QAWS_STATUS_NUMERICAL_FAILURE` if the normal equations are
  singular.
