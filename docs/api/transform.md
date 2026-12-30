# API Reference: qaws_transform.h

A placement of an object built in its own frame: `world = translation + R (scale * x)`. The scale per axis of the
object's frame comes first, then the rotation, then the translation. The three parts are kept apart, never as a matrix,
so no shear can arise: a box of the object's frame scaled per axis is still a box once the rotation is undone. A
query on a placed object therefore maps into its frame without rebuilding anything built there (a tree, moments).

```c
typedef struct qaws_transform
{
	qaws_scalar rotation[4];      /* a quaternion (w, x, y, z), normalized where used; all zero: none */
	qaws_scalar scale[3];         /* per axis of the object's frame; a component 0 counts as 1; negative mirrors */
	qaws_scalar translation[3];   /* added last */
} qaws_transform;
```

- A zeroed `qaws_transform` is the identity.
- A negative scale component mirrors: the object's mirror image, its inside kept inside (a placed solid stays a solid,
  whatever the parity of its negative components).
- In 2D (x, y) the rotation must turn about z (its x and y components 0); the third components of `scale` and
  `translation` are ignored.

## qaws_transform_points, qaws_transform_points_inverse

```c
qaws_status qaws_transform_points(qaws_scalar* out_points, qaws_transform const* transform, qaws_scalar const* points,
	unsigned int count);
qaws_status qaws_transform_points_inverse(qaws_scalar* out_points, qaws_transform const* transform, qaws_scalar const* points,
	unsigned int count);
```

`count` points, 3 coordinates each, from the object's frame to the world (`_inverse`: back). `out_points` may be
`points`. `QAWS_STATUS_INVALID_ARGUMENT` for a NULL transform, NULL points or output with a count, or a value that is
not finite.

## Curves and surfaces placed (qaws_transform_geometry.h)

```c
qaws_status qaws_curve_transform_3d(qaws_curve** out_curve, qaws_curve const* curve, qaws_transform const* transform);
qaws_status qaws_surface_transform(qaws_surface** out_surface, qaws_scalar* out_uv, qaws_surface const* surface,
	qaws_transform const* transform);
qaws_surface const* qaws_surface_get_transform_base(qaws_surface const* surface);
```

A curve in space keeps its kind and its parameter: Bezier, rational Bezier, B-spline, NURBS, Hermite, polynomial, and
composites of them. An arc stays an arc under equal scales and becomes part of an ellipse under others. The other kinds
become their `qaws_curve_extract` form first.

| Surface | Becomes |
|---|---|
| Bezier, B-spline, NURBS, bilinear | the same kind, by its control points |
| plane | a plane; a bilinear one where the scales shear its axes |
| cylinder, cone | the same kind where the scales across the axis are equal |
| sphere, torus | the same kind where all scales are |
| any other | `QAWS_SURFACE_KIND_TRANSFORMED` |

A transformed surface evaluates the surface it was made from (`qaws_surface_get_transform_base`), which it borrows, and
places the result: no fit, the same (u, v). `qaws_surface_enclose` and the derivatives go through it. One placed again
looks at the first surface, so placing many times does not pile up. The others own all they need.

`out_uv` (may be NULL) is the map from the old (u, v) to the new, six numbers as `qaws_curve_transform_2d` takes them, for
trim curves: a plane's and a cylinder's lengths grow with the scale, and a mirrored cylinder, cone, sphere or torus has
v the other way, its normal still outward.

`QAWS_STATUS_UNSUPPORTED_OPERATION` for a trimmed surface: place its base and its curves.
