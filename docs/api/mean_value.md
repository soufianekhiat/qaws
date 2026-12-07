# qaws_mean_value.h: mean value coordinates over regions of curves

Mean value coordinates over regions bounded by curves of any kind
(concave, with holes): generalized barycentric coordinates whose cage is
the boundary itself, its control points the handles. Use them to
interpolate data given on a boundary into the inside, or to deform the
inside of a region by moving its boundary curves' control points.

Declared for both precisions (see core.md).

## What they are

The transfinite mean value interpolant (Ju, Schaefer and Warren 2005;
Dyken and Floater 2009) of a function f given on the boundary is

```
g(x) = integral f(c) k ds / integral k ds,     k = (c - x) . n / |c - x|^3,
```

over every boundary loop, n the outward normal. It is the average of f
over the directions round x, each boundary point seen weighted by
1 / distance; along a ray crossing the boundary several times the
crossings alternate in sign, so concave regions and holes need nothing
more. g interpolates f on the boundary and reproduces linear functions.

Each boundary curve is a sum of its control points times its basis
functions (Bernstein, B-spline, rational for weighted kinds), so the
handles' coordinates are the integrals of their basis functions:

```
lambda_i(x) = integral B_i k ds / integral k ds,
```

summing to 1, with sum lambda_i P_i = x. On a polygon they are Floater's
mean value coordinates. Moving the handles moves the boundary curves, and
x to sum lambda_i(x) P_i' carries the inside along: a cage deformation
whose cage is the region's own curves.

## Types

```c
typedef struct qaws_mean_value qaws_mean_value;

typedef struct qaws_mean_value_desc
{
	qaws_path_2d const* paths;
	unsigned int path_count;
	qaws_scalar tolerance;
	qaws_batch_executor const* executor;
	qaws_progress progress;
} qaws_mean_value_desc;

typedef void (*qaws_mean_value_boundary_fn)(void* user, unsigned int path, unsigned int curve,
	qaws_scalar parameter, qaws_vec2 point, qaws_scalar* out_values);
```

| Field | Meaning | Zero |
|---|---|---|
| `paths`, `path_count` | closed loops, simple and not crossing one another; nested loops alternate between outside and hole, whatever their orientation | (required) |
| `tolerance` | relative accuracy of the integrals | 1e-10 (1e-5 in float builds) |
| `executor` | optional: the many-point calls (`deform`) in parallel | serial |
| `progress` | `create`'s stages `"pieces"` (the boundary's spans; `total` about its control points) and `"loops"` (their nesting), cancel polled through them: `QAWS_STATUS_CANCELLED`, no coordinates (`qaws_progress.h`) | none |

`qaws_mean_value_boundary_fn` writes `dim` values of f at the boundary
point `point` of curve `curve` of path `path`, at `parameter` on that
curve.

## Functions

### qaws_mean_value_create, qaws_mean_value_destroy

```c
qaws_status qaws_mean_value_create(qaws_mean_value** out_coords, qaws_mean_value_desc const* desc);
void qaws_mean_value_destroy(qaws_mean_value* coords);
```

Builds the coordinates from the loops (the curves are converted to
pieces at creation). The object is owned by the caller and freed with
`qaws_mean_value_destroy` (NULL accepted).

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`desc` or `out_coords`, NULL `paths`, `path_count` 0, or loops that give no
pieces; `QAWS_STATUS_ALLOCATION_FAILURE`.

### Handles

```c
unsigned int qaws_mean_value_get_handle_count(qaws_mean_value const* coords);
qaws_status qaws_mean_value_get_handle(qaws_vec2* out_point, qaws_mean_value const* coords, unsigned int index);
```

The handles are the boundary curves' control points, in loop and curve
order; a point shared by consecutive curves (or a loop's two ends) is
taken once.

| Curve | Handles |
|---|---|
| Lines, polylines | the vertices |
| Beziers, B-splines, NURBS | the control points |
| Arcs | the control points of rational quadratic pieces of at most 90 degrees |
| Other kinds | those of a cubic B-spline fitted to them (exact for cubic Hermite and Catmull-Rom) |

The count is 0 for NULL. `get_handle` returns
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL argument or an index out of
range.

### qaws_mean_value_coordinates

```c
qaws_status qaws_mean_value_coordinates(qaws_scalar* out_weights, qaws_mean_value const* coords, qaws_vec2 point);
```

The coordinates of a point: `handle_count` weights into `out_weights`.
Inside the region they are smooth; on the boundary they are its basis
functions there. Outside, where the denominator can vanish,
`QAWS_STATUS_NUMERICAL_FAILURE` when it does. Thread-safe.
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL argument;
`QAWS_STATUS_ALLOCATION_FAILURE`.

### qaws_mean_value_deform

```c
qaws_status qaws_mean_value_deform(qaws_vec2* out_points, qaws_mean_value const* coords,
	qaws_vec2 const* moved_handles, qaws_vec2 const* points, unsigned int count);
qaws_status qaws_mean_value_deform_ex(qaws_vec2* out_points, qaws_mean_value const* coords,
	qaws_vec2 const* moved_handles, qaws_vec2 const* points, unsigned int count, qaws_progress const* progress);
```

The cage deformation: each of `count` points x mapped to
sum lambda_i(x) P_i', with `handle_count` moved handles (the handles
themselves give the points back). Runs on the desc's executor when given.
`_ex` takes a `progress` (may be NULL, [progress.md](progress.md)): one stage `"deform"` (total: the points), cancel
polled between chunks of 64 points (`QAWS_STATUS_CANCELLED`; the points of the chunks done are written, the others
not).
A point whose coordinates fail keeps its input position and the call
returns `QAWS_STATUS_NUMERICAL_FAILURE`. `QAWS_STATUS_INVALID_ARGUMENT` for
NULL `coords` or `moved_handles`, or NULL arrays with a non-zero count.

### qaws_mean_value_interpolate

```c
qaws_status qaws_mean_value_interpolate(qaws_scalar* out_values, qaws_mean_value const* coords,
	unsigned int dim, qaws_vec2 point, qaws_mean_value_boundary_fn fn, void* user);
```

The transfinite interpolant of a function given on the boundary: `dim`
values `f(path, curve, parameter, point)` per boundary point, interpolated
at `point` into `out_values`. On the boundary it is f there. `fn` is called
from the calling thread only. `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`coords`, `fn` or `out_values`, or `dim` 0 or above 16;
`QAWS_STATUS_ALLOCATION_FAILURE`.

## Example

```c
qaws_mean_value_desc d = { paths, path_count };      /* closed loops; holes by nesting */
d.executor = &executor;                               /* optional: deform in parallel */
qaws_mean_value* m;
qaws_mean_value_create(&m, &d);

unsigned int n = qaws_mean_value_get_handle_count(m);
qaws_mean_value_get_handle(&p, m, i);                 /* the handles at rest */
qaws_mean_value_coordinates(weights, m, x);           /* n weights: sum 1, sum w_i P_i = x */
qaws_mean_value_deform(out, m, moved, points, count); /* x to sum w_i(x) P_i' */
qaws_mean_value_interpolate(out, m, dim, x, f, user); /* the interpolant of data on the boundary */
qaws_mean_value_destroy(m);
```

## How it is computed

1. **Pieces.** Every curve becomes rational Bezier pieces whose homogeneous
   control points are combinations of the handles, so d + 1 integrals per
   piece of degree d give every handle's coordinate on it.
2. **Lines** (degree 1, equal weights) have the integrals in closed form,
   from the signed angle the segment subtends at x.
3. **Curved pieces** are integrated by adaptive Gauss-Kronrod (7-15). The
   kernel peaks at the piece's point nearest x, with a width of the
   distance; the intervals start there and double outwards.
4. **Loops** are oriented by nesting depth (the winding of the others round
   each loop), whatever their given orientation.
5. **On the boundary** (within 1e-13 of the extent, 1e-7 in float builds)
   the coordinates are the basis functions there, and the interpolant is f
   there.

## Accuracy and cost

- Test 100, in f64: against Mathematica, the coordinates of a region of
  four cubic Beziers and the interpolants over a NURBS ellipse and a disc
  with a square hole agree to 1e-15; on polygons, against Floater's closed
  form, 3e-16; the reproduction sum lambda_i P_i = x to 1e-15 of the size.
- One point takes about 2 us on a polygon of 100 vertices, 19 us on 1,000,
  and 34 us on a region of four cubic Beziers: linear in the boundary's
  pieces.

## Tests

Test 100 (`tests/100_mean_value.c`), f64 and f32, with ground truth from
`tests/reference/100_mean_value.wls`: Mathematica values; polygons against
Floater's closed form; every kind (Beziers, a NURBS ellipse with a round
hole, a lens of rational Beziers, a closed cubic B-spline, an arc with a
Hermite cubic) summing to 1 and reproducing the point; boundary values;
either orientation of either loop changing nothing; deformation under
unmoved, translated and affine handles, and an executor giving the serial
points.
