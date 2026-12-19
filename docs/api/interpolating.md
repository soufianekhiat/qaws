# qaws_interpolating.h: interpolating splines

Smooth 2D splines solved from points alone. The tangents (and, for the curvature-matching methods, the shapes) come
from a global solve over all the points, so moving one point moves the whole curve a little. Each name exists as
`name_f32` and `name_f64` ([precision.md](precision.md)).

The result is a composite of Bezier segments ([composite.md](composite.md)), parameter domain [0, segment_count].
Consecutive duplicate points are dropped first (and, for a closed curve, trailing points equal to the first).

## qaws_interpolating_method

| Value | Segments | Continuity | Where point i lies |
|---|---|---|---|
| `QAWS_INTERPOLATING_CUBIC_C2` (0) | cubic, equal parameter intervals; an open curve has zero second derivative at its ends | C2 at every point | parameter i |
| `QAWS_INTERPOLATING_HOBBY` | cubic, with Hobby's tangent angles and velocities: close to circular arcs where the points allow | G1 at every point | parameter i |
| `QAWS_INTERPOLATING_KAPPA` | quadratic, one per interior point, each with its curvature maximum at its point | G2 where segments join (G1 where the curve inflects at a join: there only the size of the curvature matches) | inside a segment, not at an integer parameter; segments join between points |
| `QAWS_INTERPOLATING_CUBIC_G2` | cubic, tangent directions and lengths solved so the curvature matches at every point | G2 | parameter i |
| `QAWS_INTERPOLATING_S9` | segments whose curvature is a function of arc length, set by their end angles, the angles solved so the curvature matches at every point; output as cubics, several per point | G2 to the accuracy of the cubic approximation; rounder than a single cubic allows, low curvature variation | at a join between cubics, not at the integer parameter matching its index |

An S9 solve uses about 145 KB of stack.

## qaws_interpolating_spline_desc

```c
typedef struct qaws_interpolating_spline_desc {
    qaws_vec2 const* points;
    unsigned int point_count;
    qaws_interpolating_method method;
    int closed;                        /* non-zero: the last point joins the first */
} qaws_interpolating_spline_desc;
```

| Member | Meaning |
|---|---|
| `points` | the points to pass through, finite |
| `point_count` | at least 1; after duplicates are dropped, at least 2 distinct points open and 3 closed |
| `method` | see above |
| `closed` | non-zero: the last point joins the first |

## qaws_curve_create_interpolating_spline

```c
qaws_status qaws_curve_create_interpolating_spline(
    qaws_curve** out_curve,
    qaws_interpolating_spline_desc const* desc);
```

Solves the spline and creates the composite curve. An open curve of two distinct points is the straight segment for
every method. The points are read during the call only. Destroy the result with `qaws_curve_destroy`
([curve.md](curve.md)); it owns its segments.

| Status | When |
|---|---|
| `QAWS_STATUS_OK` | created |
| `QAWS_STATUS_INVALID_ARGUMENT` | `out_curve`, `desc` or `points` NULL; `point_count` 0; a non-finite coordinate; an unknown method |
| `QAWS_STATUS_DEGENERATE_CURVE` | too few distinct points remain (under 2 open, under 3 closed) |
| `QAWS_STATUS_NUMERICAL_FAILURE` | the solve gave no finite result |
| `QAWS_STATUS_ALLOCATION_FAILURE` | allocation failed |

`*out_curve` is set to NULL once the pointers are checked. There is no allocator-taking form: memory comes from the
thread or default allocator ([alloc.md](alloc.md)).

## qaws_curve_create_interpolating_degree

```c
typedef struct qaws_spline_end_condition {
    unsigned int order;                 /* derivative order, 1 to degree - 1 */
    qaws_vec3 value;                    /* that derivative along the composite's parameter (z unused in 2D) */
} qaws_spline_end_condition;

typedef struct qaws_interpolating_degree_desc {
    qaws_dimension dimension;
    void const* points;                 /* point_count qaws_vec2 or qaws_vec3 */
    unsigned int point_count;
    unsigned int degree;
    qaws_scalar const* parameters;      /* optional */
    qaws_parameterization parameterization;
    qaws_spline_end_condition const* start_conditions;
    unsigned int start_condition_count;
    qaws_spline_end_condition const* end_conditions;
    unsigned int end_condition_count;
    int closed;                         /* non-zero: the last point joins the first */
} qaws_interpolating_degree_desc;

qaws_status qaws_curve_create_interpolating_degree(
    qaws_curve** out_curve,
    qaws_interpolating_degree_desc const* desc);
```

A spline of degree 1 to 16 (`QAWS_CORE_MAX_DEGREE`) through 2D or 3D points: polynomial pieces, C(degree - 1) where
they join, one per pair of consecutive points (closed: also from the last back to the first). The result is a
composite of degree-`degree` Bezier segments, one per piece; point i is at composite parameter i.

| Member | Meaning |
|---|---|
| `dimension` | `QAWS_DIMENSION_2D` or `_3D`: `points` holds `qaws_vec2` or `qaws_vec3` |
| `points`, `point_count` | the points, finite |
| `degree` | 1 to 16 |
| `parameters` | optional, increasing: `point_count` values, closed `point_count + 1` (the last closes the loop). They set the pieces' relative lengths |
| `parameterization` | without `parameters`: `DEFAULT` and `CHORDAL` chord lengths, `UNIFORM` equal steps, `CENTRIPETAL` square roots of the chord lengths. Consecutive duplicate points are then dropped (closed: also trailing points equal to the first) |
| `start_conditions`, `end_conditions` | an open curve's end derivatives: `degree - 1` in all, orders 1 to `degree - 1`, distinct at each end. None (both counts 0): natural ends |
| `closed` | non-zero: periodic, C(degree - 1) across the first point too; takes no end conditions |

A condition's value is the derivative along the composite's parameter. A segment's parameter runs over [0, 1] across
its piece, so a derivative along the parameters is the composite's over the piece's length to the derivative's order.
A clamped cubic is order 1 at both ends; a clamped quintic orders 1 and 2 at both ends; one end clamped, the other
natural, gives each end its own orders (values 0 for the natural ones).

Natural ends: the derivatives of orders `degree / 2 + 1` to `degree - 1` vanish at both ends. An even degree's count
is then one short, so the `degree`-th derivative is also continuous at the second point. A natural open curve of two
points is the straight segment.

A closed curve of even degree has its joins halfway between consecutive points in parameter, each point inside its own
piece: periodic even-degree interpolation at the joins may have no solution (a quadratic through an even number of
equally spaced points), with the joins between the points one always exists. Point i is then inside composite segment
i, at the share of the half gaps before it.

The solve takes the even derivatives at the joins as unknowns (for an even degree, each piece's degree-th derivative
too), so the points and the even derivatives' continuity hold by construction. The odd derivatives' continuity and
the end conditions form a banded system, scaled by powers of two, factored by banded LU with partial pivoting and
refined twice with its residual summed in twice the working precision. Against the exact rational spline, natural
ends stay within a few units of rounding at every degree and at any scale of the parameters (B-spline collocation on
the same problems loses up to all its digits at degree 13 and above on time-stamp parameters); clamped ends of high
degree hold to about 1e-10 of the points' size. High degrees on few points may have no solution.

| Status | When |
|---|---|
| `QAWS_STATUS_OK` | created |
| `QAWS_STATUS_INVALID_ARGUMENT` | a NULL pointer; `point_count` 0; a non-finite coordinate, parameter or value; parameters not increasing; conditions on a closed curve, not `degree - 1` of them, an order out of range or repeated at one end |
| `QAWS_STATUS_INVALID_DIMENSION` | not 2D or 3D |
| `QAWS_STATUS_INVALID_DEGREE` | `degree` 0 or above 16 |
| `QAWS_STATUS_DEGENERATE_CURVE` | fewer than 2 distinct points remain (closed: 3) |
| `QAWS_STATUS_NUMERICAL_FAILURE` | the system is singular or its solution not finite |
| `QAWS_STATUS_ALLOCATION_FAILURE` | allocation failed |

## qaws_surface_create_interpolating_grid

```c
typedef struct qaws_interpolating_grid_desc {
    qaws_vec3 const* points;            /* u_count * v_count, row major, v fastest */
    unsigned int u_count;
    unsigned int v_count;
    unsigned int u_degree;
    unsigned int v_degree;
    qaws_scalar const* u_parameters;    /* optional */
    qaws_scalar const* v_parameters;    /* optional */
    qaws_parameterization parameterization;
    int u_closed;                       /* non-zero: the last row joins the first */
    int v_closed;                       /* non-zero: the last column joins the first */
} qaws_interpolating_grid_desc;

qaws_status qaws_surface_create_interpolating_grid(
    struct qaws_surface** out_surface,
    qaws_interpolating_grid_desc const* desc);
```

The tensor product of `qaws_curve_create_interpolating_degree`'s splines through a grid of 3D points: every row of
points lies on a spline of degree `v_degree`, every column on one of degree `u_degree`, natural ends (periodic across a
closed direction, an even degree's joins then halfway between the points). Point (i, j) is `points[i * v_count + j]`.

The parameters along a direction are `u_parameters` / `v_parameters` (increasing; `count` values, closed `count + 1`)
or, without them, `parameterization`'s lengths along each line of the grid, each line's scaled to a sum of 1 and
averaged over the lines; lines of zero length (a pole) are left out.

The result is a B-spline surface ([surface_families.md](surface_families.md)) over [0, 1] x [0, 1], the parameters
scaled onto it: point (i, j) is at (u_i, v_j), its corner of the patches exact. Its knots repeat `degree` times at each
join, so it holds the polynomial patches exactly; the surface is C(degree - 1) across the joins all the same. The
solve runs along v for each row, then along u through each column of the rows' control points: the interpolation is
linear, so that is the tensor-product interpolant.

| Status | When |
|---|---|
| `QAWS_STATUS_OK` | created |
| `QAWS_STATUS_INVALID_ARGUMENT` | a NULL pointer, a non-finite coordinate or parameter, parameters not increasing |
| `QAWS_STATUS_INVALID_DEGREE` | a degree 0 or above 16 |
| `QAWS_STATUS_DEGENERATE_CURVE` | fewer than 2 rows or columns (3 across a closed direction), or a zero gap in a direction's averaged lengths |
| `QAWS_STATUS_NUMERICAL_FAILURE` | a solve is singular |
| `QAWS_STATUS_ALLOCATION_FAILURE` | allocation failed |
