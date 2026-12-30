#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_TRANSFORM_GEOMETRY_H_F32
#define QAWS_TRANSFORM_GEOMETRY_H_F32
#define QAWS_TRANSFORM_GEOMETRY_H_BODY
#endif
#else
#ifndef QAWS_TRANSFORM_GEOMETRY_H_F64
#define QAWS_TRANSFORM_GEOMETRY_H_F64
#define QAWS_TRANSFORM_GEOMETRY_H_BODY
#endif
#endif
#ifdef QAWS_TRANSFORM_GEOMETRY_H_BODY
#undef QAWS_TRANSFORM_GEOMETRY_H_BODY
#define QAWS_TRANSFORM_GEOMETRY_H

#include "qaws_curve.h"
#include "qaws_surface_types.h"
#include "qaws_transform.h"

/* A curve in space placed by a qaws_transform (its rotation, its scales, mirrors too). Bezier, rational Bezier, B-spline,
   NURBS, Hermite and polynomial curves and composites of them keep their kind and their parameter. Arcs keep their kind
   too: circular ones under equal scales, else as parts of ellipses (qaws_curve_create_ellipse); their parameter runs as
   the new kind's does. The other kinds become their qaws_curve_extract form first. INVALID_DIMENSION for a curve in the plane
   (qaws_curve_transform_2d), INVALID_ARGUMENT for a value not finite. */
qaws_status qaws_curve_transform_3d(qaws_curve** out_curve, qaws_curve const* curve, qaws_transform const* transform);

/* A surface placed by a qaws_transform.

     Bezier, B-spline, NURBS, bilinear                the same kind, by their control points
     plane                                            a plane; a bilinear one where the scales shear its axes
     cylinder, cone                                   the same kind where the scales across the axis are equal
     sphere, torus                                    the same kind where all scales are
     any other                                        QAWS_SURFACE_KIND_TRANSFORMED: the surface evaluated and then placed. It
                                                      borrows the surface, and gives its derivatives, its proved ranges and its
                                                      derivatives by the surface's own numbers through it

   A surface of the first four rows owns all it needs. out_uv (may be NULL) takes a point's old (u, v) to its new one, as
   qaws_curve_transform_2d's m: a plane's and a cylinder's lengths grow with the scale, and a mirrored cylinder, cone, sphere or
   torus has v the other way (its normal stays outward). Every other surface keeps its (u, v). The normal S_u x S_v is the old one
   carried along, turned over when the mirror and out_uv do not both turn.
   UNSUPPORTED_OPERATION for a trimmed surface (place its base and its curves), INVALID_ARGUMENT for a value not finite. */
qaws_status qaws_surface_transform(qaws_surface** out_surface, qaws_scalar* out_uv, qaws_surface const* surface,
	qaws_transform const* transform);

/* the surface a transformed one places, NULL for the other kinds */
qaws_surface const* qaws_surface_get_transform_base(qaws_surface const* surface);

#endif /* QAWS_TRANSFORM_GEOMETRY_H */
