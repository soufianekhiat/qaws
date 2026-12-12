#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_CONVERT_H_F32
#define QAWS_CONVERT_H_F32
#define QAWS_CONVERT_H_BODY
#endif
#else
#ifndef QAWS_CONVERT_H_F64
#define QAWS_CONVERT_H_F64
#define QAWS_CONVERT_H_BODY
#endif
#endif
#ifdef QAWS_CONVERT_H_BODY
#undef QAWS_CONVERT_H_BODY
#define QAWS_CONVERT_H

#include "qaws_types.h"
#include "qaws_status.h"

/* Thread-safe: operates on immutable input curves. */

/* Family conversions */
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

/* A NURBS curve for any curve: its exact NURBS form (qaws_curve_get_nurbs_form,
   qaws_inspect.h) when it has one, tolerance then unused; otherwise a cubic
   B-spline within tolerance (world units, > 0) of it, on the same parameter
   range with its span boundaries kept as knots. Each span is split until the
   fit is within a quarter of the tolerance at three probes per piece (the
   quarter is margin for between the probes). INVALID_ARGUMENT for a NULL
   pointer or a tolerance not > 0. */
qaws_status qaws_curve_approximate_nurbs(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar tolerance);

/* A NURBS surface for any surface: its exact NURBS form (qaws_surface_get_nurbs_form,
   qaws_inspect.h) when it has one, tolerance then unused; otherwise a bicubic
   B-spline on the same parameter ranges interpolating it at the Greville
   points of uniform spans, the spans doubled in both directions until the fit
   is within a quarter of the tolerance (world units, > 0) at nine probes per
   cell (the quarter is margin for between the probes). NUMERICAL_FAILURE
   when 512 spans a direction are not enough (a surface with a crease or a
   jump inside), INVALID_ARGUMENT for a NULL pointer or a tolerance not > 0. */
qaws_status qaws_surface_approximate_nurbs(
	qaws_surface** out_surface,
	qaws_surface const* surface,
	qaws_scalar tolerance);

/* Degree elevation */
qaws_status qaws_curve_elevate_degree(
	qaws_curve** out_elevated,
	qaws_curve const* curve);

/* Degree reduction (Bezier only, n -> n-1) */
qaws_status qaws_curve_reduce_degree(
	qaws_curve** out_reduced,
	qaws_curve const* curve);

#endif /* QAWS_CONVERT_H */
