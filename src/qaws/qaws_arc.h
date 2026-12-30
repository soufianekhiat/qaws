#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_ARC_H_F32
#define QAWS_ARC_H_F32
#define QAWS_ARC_H_BODY
#endif
#else
#ifndef QAWS_ARC_H_F64
#define QAWS_ARC_H_F64
#define QAWS_ARC_H_BODY
#endif
#endif
#ifdef QAWS_ARC_H_BODY
#undef QAWS_ARC_H_BODY
#define QAWS_ARC_H

#include "qaws_types.h"
#include "qaws_status.h"

/* A single arc segment defined by center, radius, start angle, end angle.
 * For 2D: angles are in radians, CCW from +x axis.
 * For 3D: arcs lie in a plane defined by axis_u and axis_v vectors.
 * Radius must be > 0 (degenerate zero-radius segments are not supported). */
typedef struct qaws_arc_segment
{
	qaws_scalar center[3];
	qaws_scalar radius;
	qaws_scalar angle_start;    /* radians */
	qaws_scalar angle_end;      /* radians */
	/* 3D only: plane basis vectors (ignored for 2D) */
	qaws_scalar axis_u[3];     /* cos direction: a unit vector (an ellipse's: qaws_curve_create_ellipse) */
	qaws_scalar axis_v[3];     /* sin direction: likewise */
} qaws_arc_segment;

typedef struct qaws_arc_desc
{
	qaws_dimension dimension;
	qaws_arc_segment const* segments;
	unsigned int segment_count;    /* >= 1 */
} qaws_arc_desc;

qaws_status qaws_curve_create_arc(
	qaws_curve** out_curve,
	qaws_arc_desc const* desc);

/* An ellipse in space, or a part of one: center + cos(a) axis_u + sin(a) axis_v, the angle a running from angle_start to
 * angle_end evenly over the parameter range [0, |angle_end - angle_start|]. axis_u and axis_v are the half axes with their
 * lengths, when square to one another; any two half diameters not along one line will do. Both angles 0: the whole
 * ellipse. The curve is of kind QAWS_CURVE_KIND_ARC, an arc of radius 1 with axes of other lengths, and everything arcs
 * have in space it has: exact NURBS form, exact parts, qaws_curve_enclose. (An arc's parameter is its length, an
 * ellipse's its angle.) */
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

/* What an ellipse is made of; a circular arc in space too (its axes of one length). QAWS_STATUS_UNSUPPORTED_OPERATION for
 * the other curves, arcs in the plane and chains of several arcs among them. */
qaws_status qaws_curve_get_ellipse(
	qaws_ellipse_desc* out_desc,
	qaws_curve const* curve);

#endif /* QAWS_ARC_H */
