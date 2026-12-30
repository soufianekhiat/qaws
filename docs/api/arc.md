# qaws_arc.h: circular arcs

A curve made of one or more circular arc segments, parameterized by arc length. Each name exists as `name_f32` and
`name_f64` ([precision.md](precision.md)).

## qaws_arc_segment

```c
typedef struct qaws_arc_segment {
    qaws_scalar center[3];
    qaws_scalar radius;
    qaws_scalar angle_start;    /* radians */
    qaws_scalar angle_end;      /* radians */
    qaws_scalar axis_u[3];      /* 3D only: unit vector, cos direction */
    qaws_scalar axis_v[3];      /* 3D only: unit vector, sin direction */
} qaws_arc_segment;
```

| Member | Meaning |
|---|---|
| `center` | the arc's center; in 2D only x and y are used |
| `radius` | must be > 0 |
| `angle_start`, `angle_end` | radians; in 2D counter-clockwise from +x. The sweep is `angle_end - angle_start` (negative: clockwise) and must not be zero |
| `axis_u`, `axis_v` | 3D only (ignored in 2D): the plane basis; the point at angle a is `center + radius * (cos(a) * axis_u + sin(a) * axis_v)` |

## qaws_arc_desc

```c
typedef struct qaws_arc_desc {
    qaws_dimension dimension;
    qaws_arc_segment const* segments;
    unsigned int segment_count;    /* >= 1 */
} qaws_arc_desc;
```

## qaws_curve_create_arc

```c
qaws_status qaws_curve_create_arc(
    qaws_curve** out_curve,
    qaws_arc_desc const* desc);
```

Creates the curve. Each segment is one span, in array order; the parameter is the cumulative arc length, range
[0, total length]. The segments are used as given: they are not moved to meet, so give end-to-end segments for a
connected curve. The degree reported is 2. Segments are copied. Destroy the result with `qaws_curve_destroy`
([curve.md](curve.md)).

| Status | When |
|---|---|
| `QAWS_STATUS_OK` | created |
| `QAWS_STATUS_INVALID_ARGUMENT` | `desc`, `out_curve` or `segments` NULL; `segment_count` 0; a radius <= 0 |
| `QAWS_STATUS_INVALID_DIMENSION` | dimension not 2D or 3D |
| `QAWS_STATUS_DEGENERATE_CURVE` | a segment with (near) zero sweep or length |
| `QAWS_STATUS_ALLOCATION_FAILURE` | allocation failed |

`*out_curve` is set to NULL first. The allocator-taking form `qaws_curve_create_arc_ex` is declared in `qaws_alloc.h`
([alloc.md](alloc.md)).

## Ellipses

```c
typedef struct qaws_ellipse_desc
{
	qaws_vec3 center;
	qaws_vec3 axis_u;
	qaws_vec3 axis_v;
	qaws_scalar angle_start;    /* radians */
	qaws_scalar angle_end;      /* radians */
} qaws_ellipse_desc;

qaws_status qaws_curve_create_ellipse(
	qaws_curve** out_curve,
	qaws_ellipse_desc const* desc);

qaws_status qaws_curve_get_ellipse(qaws_ellipse_desc* out_desc, qaws_curve const* curve);
```

An ellipse in space, or a part of one: `center + cos(a) axis_u + sin(a) axis_v`,
the angle a running evenly from `angle_start` to `angle_end` over the parameter
range [0, |angle_end - angle_start|]; both 0: the whole ellipse. `axis_u` and
`axis_v` are the half axes with their lengths when square to one another; any
two half diameters not along one line will do (along one: `INVALID_ARGUMENT`).

The curve is of kind `QAWS_CURVE_KIND_ARC`, an arc of radius 1 with axes of
other lengths, so what works on arcs in space works on it: the exact NURBS
form, parts and reversal, `qaws_curve_enclose`. An arc's parameter is its
length, an ellipse's its angle.

`qaws_curve_get_ellipse` reads one back, a single circular arc in space too;
`UNSUPPORTED_OPERATION` for any other curve. For an ellipse in the plane, take
a NURBS curve.
