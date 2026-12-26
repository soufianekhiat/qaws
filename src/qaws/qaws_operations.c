#include "qaws_alloc.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_operations.h"
#include "qaws_bezier.h"
#include "qaws_hermite.h"
#include "qaws_catmull_rom.h"
#include "qaws_bspline.h"
#include "qaws_nurbs.h"
#include "qaws_trajectory.h"
#include "qaws_yuksel.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_curve.h"
#include "qaws_composite.h"
#include "qaws_arc.h"
#include "qaws_surface.h"
#include "qaws_export.h"
#include "qaws_surface_bspline.h"
#include "qaws_platform.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_basis.h"
#include "internal/qaws_internal_curve.h"
#include "internal/qaws_internal_arc_length.h"
#include "internal/qaws_internal_fit.h"
#include "internal/qaws_internal_kinds.h"
#include "internal/qaws_internal_span.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>


/* ========================================================================== */
/*  Forward declarations of per-family split/join helpers                      */
/* ========================================================================== */

static qaws_status split_bezier(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status split_hermite(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status split_bspline(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status split_nurbs(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status split_catmull_rom(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status split_trajectory(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right);

static qaws_status join_hermite(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined);

static qaws_status join_bspline(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined);

static qaws_status join_nurbs(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined);

static qaws_status join_trajectory(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined);

static qaws_status join_catmull_rom(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined);

/* Split through qaws_curve_extract: two exact pieces, possibly of a simpler kind. */
static qaws_status split_by_extract(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_status status = qaws_curve_extract(out_left,
		curve, curve->parameter_range.min_value, t);
	if (status != QAWS_STATUS_OK)
		return status;
	status = qaws_curve_extract(out_right, curve,
		t, curve->parameter_range.max_value);
	if (status != QAWS_STATUS_OK) {
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
	}
	return status;
}

/* ========================================================================== */
/*  Public API: qaws_curve_split                                              */
/* ========================================================================== */

qaws_status qaws_curve_split(
	qaws_curve **out_left,
	qaws_curve **out_right,
	qaws_curve const *curve,
	qaws_scalar parameter)
{
	if (!curve || !out_left || !out_right)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_left = NULL;
	*out_right = NULL;

	/* Validate parameter is within range */
	if (parameter < curve->parameter_range.min_value ||
	    parameter > curve->parameter_range.max_value)
		return QAWS_STATUS_OUT_OF_RANGE;

	/* If parameter is at the boundary, splitting is degenerate */
	if (parameter <= curve->parameter_range.min_value ||
	    parameter >= curve->parameter_range.max_value)
		return QAWS_STATUS_INVALID_ARGUMENT;

	switch (curve->kind)
	{
	case QAWS_CURVE_KIND_BEZIER:
		return split_bezier(curve, parameter, out_left, out_right);

	case QAWS_CURVE_KIND_HERMITE:
		/* a Hermite span cannot be cut inside and stay a uniform Hermite */
		if (parameter != (qaws_scalar)floor((double)parameter))
			return split_by_extract(curve, parameter, out_left, out_right);
		return split_hermite(curve, parameter, out_left, out_right);

	case QAWS_CURVE_KIND_BSPLINE:
		return split_bspline(curve, parameter, out_left, out_right);

	case QAWS_CURVE_KIND_NURBS:
		return split_nurbs(curve, parameter, out_left, out_right);

	case QAWS_CURVE_KIND_CATMULL_ROM:
	{
		qaws_status status = split_catmull_rom(curve, parameter, out_left, out_right);
		if (status == QAWS_STATUS_UNSUPPORTED_OPERATION)
			return split_by_extract(curve, parameter, out_left, out_right);
		return status;
	}

	case QAWS_CURVE_KIND_TRAJECTORY:
		return split_trajectory(curve, parameter, out_left, out_right);

	case QAWS_CURVE_KIND_YUKSEL:
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
	case QAWS_CURVE_KIND_COMPOSITE:
	case QAWS_CURVE_KIND_ARC:
	case QAWS_CURVE_KIND_POLYNOMIAL:
	case QAWS_CURVE_KIND_CLOTHOID:
	case QAWS_CURVE_KIND_SUBDIVISION:
	case QAWS_CURVE_KIND_REPARAMETERIZED:
	case QAWS_CURVE_KIND_VIEW:
		return split_by_extract(curve, parameter, out_left, out_right);

	default:
		return QAWS_STATUS_INVALID_ARGUMENT;
	}
}

/* ========================================================================== */
/*  Public API: qaws_curve_join                                               */
/* ========================================================================== */

qaws_status qaws_curve_join(
	qaws_curve **out_joined,
	qaws_curve const *curve_a,
	qaws_curve const *curve_b)
{
	if (!curve_a || !curve_b || !out_joined)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_joined = NULL;

	/* Both curves must have the same kind and dimension */
	if (curve_a->kind != curve_b->kind)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (curve_a->dimension != curve_b->dimension)
		return QAWS_STATUS_INVALID_ARGUMENT;

	switch (curve_a->kind)
	{
	case QAWS_CURVE_KIND_BEZIER:
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	case QAWS_CURVE_KIND_HERMITE:
		return join_hermite(curve_a, curve_b, out_joined);

	case QAWS_CURVE_KIND_BSPLINE:
		return join_bspline(curve_a, curve_b, out_joined);

	case QAWS_CURVE_KIND_NURBS:
		return join_nurbs(curve_a, curve_b, out_joined);

	case QAWS_CURVE_KIND_CATMULL_ROM:
		return join_catmull_rom(curve_a, curve_b, out_joined);

	case QAWS_CURVE_KIND_TRAJECTORY:
		return join_trajectory(curve_a, curve_b, out_joined);

	case QAWS_CURVE_KIND_YUKSEL:
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
	case QAWS_CURVE_KIND_COMPOSITE:
	case QAWS_CURVE_KIND_ARC:
	case QAWS_CURVE_KIND_POLYNOMIAL:
	case QAWS_CURVE_KIND_CLOTHOID:
	case QAWS_CURVE_KIND_SUBDIVISION:
	case QAWS_CURVE_KIND_REPARAMETERIZED:
	case QAWS_CURVE_KIND_VIEW:
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	default:
		return QAWS_STATUS_INVALID_ARGUMENT;
	}
}

/* ========================================================================== */
/*  Bezier split -- De Casteljau                                              */
/* ========================================================================== */

static qaws_status split_bezier(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_bezier_impl const *impl = (qaws_bezier_impl const *)curve->impl;
	unsigned int degree = curve->degree;
	unsigned int order = degree + 1;
	unsigned int dim_count = (unsigned int)curve->dimension;
	qaws_scalar *tri = NULL;
	qaws_scalar *left_cp = NULL;
	qaws_scalar *right_cp = NULL;
	qaws_scalar one_minus_t;
	unsigned int r, i, d;
	size_t tri_size;
	size_t cp_size;
	qaws_bezier_desc left_desc;
	qaws_bezier_desc right_desc;
	qaws_status status;

	/*
	 * Build the De Casteljau triangle as a flat 2D array:
	 *   tri[r * order * dim_count + i * dim_count + d]
	 * where r is the level (0..degree), i is the index within that level.
	 */
	tri_size = qaws_internal_mul4((size_t)order, (size_t)order, (size_t)dim_count, sizeof(qaws_scalar));
	tri = (qaws_scalar *)qaws_internal_malloc(tri_size);
	if (!tri)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/* Level 0: copy the original control points */
	memcpy(tri, impl->control_points,
	       (size_t)order * (size_t)dim_count * sizeof(qaws_scalar));

	/* Build levels 1..degree */
	one_minus_t = (qaws_scalar)1.0 - t;
	for (r = 1; r <= degree; r++)
	{
		unsigned int prev_row = (r - 1) * order * dim_count;
		unsigned int curr_row = r * order * dim_count;
		for (i = 0; i <= degree - r; i++)
		{
			for (d = 0; d < dim_count; d++)
			{
				tri[curr_row + i * dim_count + d] =
					one_minus_t * tri[prev_row + i * dim_count + d] +
					t * tri[prev_row + (i + 1) * dim_count + d];
			}
		}
	}

	/* Extract left control points: tri[j][0] for j = 0..degree */
	cp_size = qaws_internal_mul3((size_t)order, (size_t)dim_count, sizeof(qaws_scalar));
	left_cp = (qaws_scalar *)qaws_internal_malloc(cp_size);
	if (!left_cp)
	{
		qaws_internal_free(tri);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (r = 0; r <= degree; r++)
	{
		for (d = 0; d < dim_count; d++)
			left_cp[r * dim_count + d] = tri[r * order * dim_count + d];
	}

	/* Extract right control points: tri[degree-j][j] for j = 0..degree */
	right_cp = (qaws_scalar *)qaws_internal_malloc(cp_size);
	if (!right_cp)
	{
		qaws_internal_free(left_cp);
		qaws_internal_free(tri);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (r = 0; r <= degree; r++)
	{
		unsigned int level = degree - r;
		unsigned int idx = r;
		for (d = 0; d < dim_count; d++)
			right_cp[r * dim_count + d] = tri[level * order * dim_count + idx * dim_count + d];
	}

	qaws_internal_free(tri);

	/* Create the left sub-curve */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.degree = degree;
	left_desc.control_points = left_cp;
	left_desc.control_point_count = order;

	status = qaws_curve_create_bezier_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_cp);
		qaws_internal_free(right_cp);
		return status;
	}

	/* Create the right sub-curve */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.degree = degree;
	right_desc.control_points = right_cp;
	right_desc.control_point_count = order;

	status = qaws_curve_create_bezier_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_cp);
		qaws_internal_free(right_cp);
		return status;
	}

	qaws_internal_free(left_cp);
	qaws_internal_free(right_cp);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Hermite split                                                             */
/* ========================================================================== */

static qaws_status split_hermite(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_hermite_impl const *impl = (qaws_hermite_impl const *)curve->impl;
	unsigned int dim_count = (unsigned int)curve->dimension;
	unsigned int total_points = impl->point_count;
	unsigned int span_index;
	qaws_scalar local_t;
	qaws_scalar split_pos[3];
	qaws_scalar split_tan[3];
	unsigned int left_count;
	unsigned int right_count;
	qaws_scalar *left_pts = NULL;
	qaws_scalar *left_tan = NULL;
	qaws_scalar *right_pts = NULL;
	qaws_scalar *right_tan = NULL;
	size_t left_size;
	size_t right_size;
	qaws_hermite_desc left_desc;
	qaws_hermite_desc right_desc;
	qaws_status status;
	unsigned int i, d;

	/* Determine which span the parameter falls into */
	span_index = (unsigned int)floor((double)t);
	if (span_index >= total_points - 1)
		span_index = total_points - 2;

	local_t = t - (qaws_scalar)span_index;

	/* Check if splitting at an exact boundary */
	if (local_t < (qaws_scalar)1e-10)
	{
		/* Splitting at an integer boundary -- partition the arrays */
		if (span_index < 1)
			return QAWS_STATUS_INVALID_ARGUMENT;

		left_count = span_index + 1;
		right_count = total_points - span_index;
	}
	else
	{
		/* Splitting within a span -- evaluate position and D1 at the point */
		left_count = span_index + 2;
		right_count = total_points - span_index - 1 + 1;
	}

	/* Evaluate position and tangent at the split parameter */
	memset(split_pos, 0, sizeof(split_pos));
	memset(split_tan, 0, sizeof(split_tan));

	if (dim_count == 2)
	{
		qaws_eval_result_2d result;
		status = qaws_curve_evaluate_2d(&result, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (status != QAWS_STATUS_OK)
			return status;
		split_pos[0] = result.position.x;
		split_pos[1] = result.position.y;
		split_tan[0] = result.d1.x;
		split_tan[1] = result.d1.y;
	}
	else
	{
		qaws_eval_result_3d result;
		status = qaws_curve_evaluate_3d(&result, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (status != QAWS_STATUS_OK)
			return status;
		split_pos[0] = result.position.x;
		split_pos[1] = result.position.y;
		split_pos[2] = result.position.z;
		split_tan[0] = result.d1.x;
		split_tan[1] = result.d1.y;
		split_tan[2] = result.d1.z;
	}

	/* Allocate left curve data */
	left_size = qaws_internal_mul3((size_t)left_count, (size_t)dim_count, sizeof(qaws_scalar));
	left_pts = (qaws_scalar *)qaws_internal_malloc(left_size);
	left_tan = (qaws_scalar *)qaws_internal_malloc(left_size);
	if (!left_pts || !left_tan)
	{
		qaws_internal_free(left_pts);
		qaws_internal_free(left_tan);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Allocate right curve data */
	right_size = qaws_internal_mul3((size_t)right_count, (size_t)dim_count, sizeof(qaws_scalar));
	right_pts = (qaws_scalar *)qaws_internal_malloc(right_size);
	right_tan = (qaws_scalar *)qaws_internal_malloc(right_size);
	if (!right_pts || !right_tan)
	{
		qaws_internal_free(left_pts);
		qaws_internal_free(left_tan);
		qaws_internal_free(right_pts);
		qaws_internal_free(right_tan);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	if (local_t < (qaws_scalar)1e-10)
	{
		/* Boundary split: partition at span_index */
		memcpy(left_pts, impl->points,
		       (size_t)left_count * (size_t)dim_count * sizeof(qaws_scalar));
		memcpy(left_tan, impl->tangents,
		       (size_t)left_count * (size_t)dim_count * sizeof(qaws_scalar));

		memcpy(right_pts, &impl->points[span_index * dim_count],
		       (size_t)right_count * (size_t)dim_count * sizeof(qaws_scalar));
		memcpy(right_tan, &impl->tangents[span_index * dim_count],
		       (size_t)right_count * (size_t)dim_count * sizeof(qaws_scalar));
	}
	else
	{
		/* Within-span split */
		/* Left: points[0..span_index] + split_point */
		for (i = 0; i <= span_index; i++)
		{
			for (d = 0; d < dim_count; d++)
			{
				left_pts[i * dim_count + d] = impl->points[i * dim_count + d];
				left_tan[i * dim_count + d] = impl->tangents[i * dim_count + d];
			}
		}
		for (d = 0; d < dim_count; d++)
		{
			left_pts[(span_index + 1) * dim_count + d] = split_pos[d];
			left_tan[(span_index + 1) * dim_count + d] = split_tan[d];
		}

		/* Right: split_point + points[span_index+1..total-1] */
		for (d = 0; d < dim_count; d++)
		{
			right_pts[d] = split_pos[d];
			right_tan[d] = split_tan[d];
		}
		for (i = span_index + 1; i < total_points; i++)
		{
			unsigned int ri = i - span_index;
			for (d = 0; d < dim_count; d++)
			{
				right_pts[ri * dim_count + d] = impl->points[i * dim_count + d];
				right_tan[ri * dim_count + d] = impl->tangents[i * dim_count + d];
			}
		}
	}

	/* Create left Hermite curve */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.degree = 3;
	left_desc.points = left_pts;
	left_desc.derivatives = left_tan;
	left_desc.point_count = left_count;
	left_desc.derivative_count = left_count;

	status = qaws_curve_create_hermite_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_pts);
		qaws_internal_free(left_tan);
		qaws_internal_free(right_pts);
		qaws_internal_free(right_tan);
		return status;
	}

	/* Create right Hermite curve */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.degree = 3;
	right_desc.points = right_pts;
	right_desc.derivatives = right_tan;
	right_desc.point_count = right_count;
	right_desc.derivative_count = right_count;

	status = qaws_curve_create_hermite_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_pts);
		qaws_internal_free(left_tan);
		qaws_internal_free(right_pts);
		qaws_internal_free(right_tan);
		return status;
	}

	qaws_internal_free(left_pts);
	qaws_internal_free(left_tan);
	qaws_internal_free(right_pts);
	qaws_internal_free(right_tan);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  B-Spline split -- Boehm knot insertion                                    */
/* ========================================================================== */

/*
 * Perform a single Boehm knot insertion of value t into the B-Spline.
 * Produces new_knots (knot_count+1) and new_cps (cp_count+1).
 * Caller must free the returned arrays.
 */
static qaws_status boehm_insert_knot(
	qaws_scalar const *knots, unsigned int knot_count,
	qaws_scalar const *cps, unsigned int cp_count,
	unsigned int degree, unsigned int dim_count,
	qaws_scalar t,
	qaws_scalar **out_new_knots, unsigned int *out_new_knot_count,
	qaws_scalar **out_new_cps, unsigned int *out_new_cp_count)
{
	unsigned int s;
	unsigned int new_knot_count;
	unsigned int new_cp_count;
	qaws_scalar *new_knots = NULL;
	qaws_scalar *new_cps = NULL;
	unsigned int i, d;
	size_t knot_size;
	size_t cp_size;

	/* Find knot span s: knots[s] <= t < knots[s+1] */
	s = qaws_internal_find_knot_span(knots, knot_count, degree, cp_count, t);

	new_knot_count = knot_count + 1;
	new_cp_count = cp_count + 1;

	knot_size = qaws_internal_mul2((size_t)new_knot_count, sizeof(qaws_scalar));
	new_knots = (qaws_scalar *)qaws_internal_malloc(knot_size);
	if (!new_knots)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	cp_size = qaws_internal_mul3((size_t)new_cp_count, (size_t)dim_count, sizeof(qaws_scalar));
	new_cps = (qaws_scalar *)qaws_internal_malloc(cp_size);
	if (!new_cps)
	{
		qaws_internal_free(new_knots);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Insert knot into knot vector */
	for (i = 0; i <= s; i++)
		new_knots[i] = knots[i];
	new_knots[s + 1] = t;
	for (i = s + 1; i < knot_count; i++)
		new_knots[i + 1] = knots[i];

	/*
	 * New control points:
	 *   Q[i] = P[i]                                  for i <= s - degree
	 *   Q[i] = alpha_i * P[i] + (1-alpha_i) * P[i-1] for s-degree+1 <= i <= s
	 *   Q[i] = P[i-1]                                for i >= s+1
	 *
	 * where alpha_i = (t - knots[i]) / (knots[i+degree] - knots[i])
	 */
	for (i = 0; i < new_cp_count; i++)
	{
		if (i <= s - degree)
		{
			for (d = 0; d < dim_count; d++)
				new_cps[i * dim_count + d] = cps[i * dim_count + d];
		}
		else if (i >= s + 1)
		{
			for (d = 0; d < dim_count; d++)
				new_cps[i * dim_count + d] = cps[(i - 1) * dim_count + d];
		}
		else
		{
			/* s - degree + 1 <= i <= s */
			qaws_scalar denom = knots[i + degree] - knots[i];
			qaws_scalar alpha;

			if (denom < (qaws_scalar)1e-15 && denom > (qaws_scalar)-1e-15)
				alpha = (qaws_scalar)0.0;
			else
				alpha = (t - knots[i]) / denom;

			for (d = 0; d < dim_count; d++)
			{
				new_cps[i * dim_count + d] =
					alpha * cps[i * dim_count + d] +
					((qaws_scalar)1.0 - alpha) * cps[(i - 1) * dim_count + d];
			}
		}
	}

	*out_new_knots = new_knots;
	*out_new_knot_count = new_knot_count;
	*out_new_cps = new_cps;
	*out_new_cp_count = new_cp_count;
	return QAWS_STATUS_OK;
}

/*
 * Count the multiplicity of knot value t in the knot vector.
 */
static unsigned int count_knot_multiplicity(
	qaws_scalar const *knots, unsigned int knot_count, qaws_scalar t)
{
	unsigned int count = 0;
	unsigned int i;
	qaws_scalar tol = (qaws_scalar)1e-10;

	for (i = 0; i < knot_count; i++)
	{
		qaws_scalar diff = knots[i] - t;
		if (diff < (qaws_scalar)0.0)
			diff = -diff;
		if (diff <= tol)
			count++;
	}
	return count;
}

/*
 * Find the index in the knot vector where knot value t appears with
 * the required multiplicity (the last consecutive occurrence).
 * Returns the index of the first occurrence of t.
 */
static unsigned int find_knot_split_index(
	qaws_scalar const *knots, unsigned int knot_count, qaws_scalar t)
{
	unsigned int i;
	qaws_scalar tol = (qaws_scalar)1e-10;

	for (i = 0; i < knot_count; i++)
	{
		qaws_scalar diff = knots[i] - t;
		if (diff < (qaws_scalar)0.0)
			diff = -diff;
		if (diff <= tol)
			return i;
	}
	return 0;
}

static qaws_status split_bspline(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_bspline_impl const *impl = (qaws_bspline_impl const *)curve->impl;
	unsigned int degree = curve->degree;
	unsigned int dim_count = (unsigned int)curve->dimension;
	unsigned int target_mult = degree + 1;
	unsigned int current_mult;
	unsigned int insertions_needed;
	qaws_scalar *work_knots = NULL;
	qaws_scalar *work_cps = NULL;
	unsigned int work_knot_count;
	unsigned int work_cp_count;
	unsigned int split_knot_idx;
	unsigned int left_cp_count;
	unsigned int right_cp_count;
	unsigned int left_knot_count;
	unsigned int right_knot_count;
	qaws_bspline_desc left_desc;
	qaws_bspline_desc right_desc;
	qaws_scalar *left_knots = NULL;
	qaws_scalar *left_cps = NULL;
	qaws_scalar *right_knots = NULL;
	qaws_scalar *right_cps = NULL;
	qaws_status status;
	unsigned int ins;
	unsigned int i, d;

	/* Start with a copy of the current knots and control points */
	work_knot_count = impl->knot_count;
	work_cp_count = impl->control_point_count;

	work_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)work_knot_count, sizeof(qaws_scalar)));
	if (!work_knots)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memcpy(work_knots, impl->knots, (size_t)work_knot_count * sizeof(qaws_scalar));

	work_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)work_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!work_cps)
	{
		qaws_internal_free(work_knots);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	memcpy(work_cps, impl->control_points,
	       (size_t)work_cp_count * (size_t)dim_count * sizeof(qaws_scalar));

	/* Insert knot t until multiplicity reaches degree+1 */
	current_mult = count_knot_multiplicity(work_knots, work_knot_count, t);
	insertions_needed = (target_mult > current_mult) ? (target_mult - current_mult) : 0;

	for (ins = 0; ins < insertions_needed; ins++)
	{
		qaws_scalar *new_knots = NULL;
		qaws_scalar *new_cps = NULL;
		unsigned int new_knot_count;
		unsigned int new_cp_count;

		status = boehm_insert_knot(
			work_knots, work_knot_count,
			work_cps, work_cp_count,
			degree, dim_count, t,
			&new_knots, &new_knot_count,
			&new_cps, &new_cp_count);

		if (status != QAWS_STATUS_OK)
		{
			qaws_internal_free(work_knots);
			qaws_internal_free(work_cps);
			return status;
		}

		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		work_knots = new_knots;
		work_cps = new_cps;
		work_knot_count = new_knot_count;
		work_cp_count = new_cp_count;
	}

	/*
	 * After insertion, t has multiplicity degree+1 in the knot vector.
	 * Find where the split occurs.
	 */
	split_knot_idx = find_knot_split_index(work_knots, work_knot_count, t);

	/*
	 * After knot insertion to multiplicity degree+1, t appears at indices
	 * [split_knot_idx .. split_knot_idx + degree].
	 *
	 * Left curve:
	 *   Knots: work_knots[0 .. split_knot_idx + degree]
	 *   CPs:   work_cps[0 .. split_knot_idx - 1]
	 *
	 * Right curve:
	 *   Knots: work_knots[split_knot_idx .. work_knot_count - 1]
	 *   CPs:   work_cps[split_knot_idx .. work_cp_count - 1]
	 */
	left_cp_count = split_knot_idx;
	left_knot_count = split_knot_idx + degree + 1;

	right_cp_count = work_cp_count - split_knot_idx;
	right_knot_count = work_knot_count - split_knot_idx;

	/* Validate counts */
	if (left_cp_count < degree + 1 || right_cp_count < degree + 1)
	{
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		return QAWS_STATUS_INVALID_ARGUMENT;
	}

	/* Allocate left arrays */
	left_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)left_knot_count, sizeof(qaws_scalar)));
	left_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)left_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!left_knots || !left_cps)
	{
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Allocate right arrays */
	right_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)right_knot_count, sizeof(qaws_scalar)));
	right_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)right_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!right_knots || !right_cps)
	{
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy left control points */
	for (i = 0; i < left_cp_count; i++)
	{
		for (d = 0; d < dim_count; d++)
			left_cps[i * dim_count + d] = work_cps[i * dim_count + d];
	}

	/* Copy left knots */
	for (i = 0; i < left_knot_count; i++)
		left_knots[i] = work_knots[i];

	/* Copy right control points */
	for (i = 0; i < right_cp_count; i++)
	{
		for (d = 0; d < dim_count; d++)
			right_cps[i * dim_count + d] = work_cps[(split_knot_idx + i) * dim_count + d];
	}

	/* Copy right knots */
	for (i = 0; i < right_knot_count; i++)
		right_knots[i] = work_knots[split_knot_idx + i];

	qaws_internal_free(work_knots);
	qaws_internal_free(work_cps);

	/* Create left B-Spline */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.degree = degree;
	left_desc.control_points = left_cps;
	left_desc.control_point_count = left_cp_count;
	left_desc.knots = left_knots;
	left_desc.knot_count = left_knot_count;
	left_desc.is_uniform = 0;
	left_desc.is_closed = 0;

	status = qaws_curve_create_bspline_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		return status;
	}

	/* Create right B-Spline */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.degree = degree;
	right_desc.control_points = right_cps;
	right_desc.control_point_count = right_cp_count;
	right_desc.knots = right_knots;
	right_desc.knot_count = right_knot_count;
	right_desc.is_uniform = 0;
	right_desc.is_closed = 0;

	status = qaws_curve_create_bspline_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		return status;
	}

	qaws_internal_free(left_knots);
	qaws_internal_free(left_cps);
	qaws_internal_free(right_knots);
	qaws_internal_free(right_cps);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  NURBS split -- same as B-Spline but also split weights                    */
/* ========================================================================== */

/*
 * Perform a single Boehm knot insertion for NURBS (B-Spline CPs + weights).
 * Weights are treated as an extra 1D "control point" channel.
 */
static qaws_status boehm_insert_knot_nurbs(
	qaws_scalar const *knots, unsigned int knot_count,
	qaws_scalar const *cps, qaws_scalar const *weights, unsigned int cp_count,
	unsigned int degree, unsigned int dim_count,
	qaws_scalar t,
	qaws_scalar **out_new_knots, unsigned int *out_new_knot_count,
	qaws_scalar **out_new_cps, qaws_scalar **out_new_weights,
	unsigned int *out_new_cp_count)
{
	unsigned int s;
	unsigned int new_knot_count;
	unsigned int new_cp_count;
	qaws_scalar *new_knots = NULL;
	qaws_scalar *new_cps = NULL;
	qaws_scalar *new_weights = NULL;
	unsigned int i, d;

	s = qaws_internal_find_knot_span(knots, knot_count, degree, cp_count, t);

	new_knot_count = knot_count + 1;
	new_cp_count = cp_count + 1;

	new_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)new_knot_count, sizeof(qaws_scalar)));
	new_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)new_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	new_weights = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)new_cp_count, sizeof(qaws_scalar)));
	if (!new_knots || !new_cps || !new_weights)
	{
		qaws_internal_free(new_knots);
		qaws_internal_free(new_cps);
		qaws_internal_free(new_weights);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Insert knot into knot vector */
	for (i = 0; i <= s; i++)
		new_knots[i] = knots[i];
	new_knots[s + 1] = t;
	for (i = s + 1; i < knot_count; i++)
		new_knots[i + 1] = knots[i];

	/* Compute new control points and weights */
	for (i = 0; i < new_cp_count; i++)
	{
		if (i <= s - degree)
		{
			for (d = 0; d < dim_count; d++)
				new_cps[i * dim_count + d] = cps[i * dim_count + d];
			new_weights[i] = weights[i];
		}
		else if (i >= s + 1)
		{
			for (d = 0; d < dim_count; d++)
				new_cps[i * dim_count + d] = cps[(i - 1) * dim_count + d];
			new_weights[i] = weights[i - 1];
		}
		else
		{
			qaws_scalar denom = knots[i + degree] - knots[i];
			qaws_scalar alpha;

			if (denom < (qaws_scalar)1e-15 && denom > (qaws_scalar)-1e-15)
				alpha = (qaws_scalar)0.0;
			else
				alpha = (t - knots[i]) / denom;

			/* Blend in homogeneous space (w P, w), then project back:
			   blending Euclidean points would change a rational curve. */
			{
				qaws_scalar wa = alpha * weights[i];
				qaws_scalar wb = ((qaws_scalar)1.0 - alpha) * weights[i - 1];
				new_weights[i] = wa + wb;
				for (d = 0; d < dim_count; d++)
				{
					new_cps[i * dim_count + d] =
						(wa * cps[i * dim_count + d] +
						 wb * cps[(i - 1) * dim_count + d]) / new_weights[i];
				}
			}
		}
	}

	*out_new_knots = new_knots;
	*out_new_knot_count = new_knot_count;
	*out_new_cps = new_cps;
	*out_new_weights = new_weights;
	*out_new_cp_count = new_cp_count;
	return QAWS_STATUS_OK;
}

static qaws_status split_nurbs(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_nurbs_impl const *impl = (qaws_nurbs_impl const *)curve->impl;
	unsigned int degree = curve->degree;
	unsigned int dim_count = (unsigned int)curve->dimension;
	unsigned int target_mult = degree + 1;
	unsigned int current_mult;
	unsigned int insertions_needed;
	qaws_scalar *work_knots = NULL;
	qaws_scalar *work_cps = NULL;
	qaws_scalar *work_weights = NULL;
	unsigned int work_knot_count;
	unsigned int work_cp_count;
	unsigned int split_knot_idx;
	unsigned int left_cp_count;
	unsigned int right_cp_count;
	unsigned int left_knot_count;
	unsigned int right_knot_count;
	qaws_nurbs_desc left_desc;
	qaws_nurbs_desc right_desc;
	qaws_scalar *left_knots = NULL;
	qaws_scalar *left_cps = NULL;
	qaws_scalar *left_weights = NULL;
	qaws_scalar *right_knots = NULL;
	qaws_scalar *right_cps = NULL;
	qaws_scalar *right_weights = NULL;
	qaws_status status;
	unsigned int ins;
	unsigned int i, d;

	/* Copy working data */
	work_knot_count = impl->knot_count;
	work_cp_count = impl->control_point_count;

	work_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)work_knot_count, sizeof(qaws_scalar)));
	work_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)work_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	work_weights = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)work_cp_count, sizeof(qaws_scalar)));
	if (!work_knots || !work_cps || !work_weights)
	{
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		qaws_internal_free(work_weights);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	memcpy(work_knots, impl->knots, (size_t)work_knot_count * sizeof(qaws_scalar));
	memcpy(work_cps, impl->control_points,
	       (size_t)work_cp_count * (size_t)dim_count * sizeof(qaws_scalar));
	memcpy(work_weights, impl->weights, (size_t)work_cp_count * sizeof(qaws_scalar));

	/* Insert knot t until multiplicity reaches degree+1 */
	current_mult = count_knot_multiplicity(work_knots, work_knot_count, t);
	insertions_needed = (target_mult > current_mult) ? (target_mult - current_mult) : 0;

	for (ins = 0; ins < insertions_needed; ins++)
	{
		qaws_scalar *new_knots = NULL;
		qaws_scalar *new_cps = NULL;
		qaws_scalar *new_weights = NULL;
		unsigned int new_knot_count;
		unsigned int new_cp_count;

		status = boehm_insert_knot_nurbs(
			work_knots, work_knot_count,
			work_cps, work_weights, work_cp_count,
			degree, dim_count, t,
			&new_knots, &new_knot_count,
			&new_cps, &new_weights, &new_cp_count);

		if (status != QAWS_STATUS_OK)
		{
			qaws_internal_free(work_knots);
			qaws_internal_free(work_cps);
			qaws_internal_free(work_weights);
			return status;
		}

		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		qaws_internal_free(work_weights);
		work_knots = new_knots;
		work_cps = new_cps;
		work_weights = new_weights;
		work_knot_count = new_knot_count;
		work_cp_count = new_cp_count;
	}

	/* Find the split point in the knot vector */
	split_knot_idx = find_knot_split_index(work_knots, work_knot_count, t);

	left_cp_count = split_knot_idx;
	left_knot_count = split_knot_idx + degree + 1;
	right_cp_count = work_cp_count - split_knot_idx;
	right_knot_count = work_knot_count - split_knot_idx;

	if (left_cp_count < degree + 1 || right_cp_count < degree + 1)
	{
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		qaws_internal_free(work_weights);
		return QAWS_STATUS_INVALID_ARGUMENT;
	}

	/* Allocate output arrays */
	left_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)left_knot_count, sizeof(qaws_scalar)));
	left_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)left_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	left_weights = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)left_cp_count, sizeof(qaws_scalar)));
	right_knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)right_knot_count, sizeof(qaws_scalar)));
	right_cps = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)right_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	right_weights = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)right_cp_count, sizeof(qaws_scalar)));

	if (!left_knots || !left_cps || !left_weights ||
	    !right_knots || !right_cps || !right_weights)
	{
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(left_weights);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		qaws_internal_free(right_weights);
		qaws_internal_free(work_knots);
		qaws_internal_free(work_cps);
		qaws_internal_free(work_weights);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Populate left arrays */
	for (i = 0; i < left_cp_count; i++)
	{
		for (d = 0; d < dim_count; d++)
			left_cps[i * dim_count + d] = work_cps[i * dim_count + d];
		left_weights[i] = work_weights[i];
	}
	for (i = 0; i < left_knot_count; i++)
		left_knots[i] = work_knots[i];

	/* Populate right arrays */
	for (i = 0; i < right_cp_count; i++)
	{
		for (d = 0; d < dim_count; d++)
			right_cps[i * dim_count + d] = work_cps[(split_knot_idx + i) * dim_count + d];
		right_weights[i] = work_weights[split_knot_idx + i];
	}
	for (i = 0; i < right_knot_count; i++)
		right_knots[i] = work_knots[split_knot_idx + i];

	qaws_internal_free(work_knots);
	qaws_internal_free(work_cps);
	qaws_internal_free(work_weights);

	/* Create left NURBS */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.degree = degree;
	left_desc.control_points = left_cps;
	left_desc.control_point_count = left_cp_count;
	left_desc.knots = left_knots;
	left_desc.knot_count = left_knot_count;
	left_desc.weights = left_weights;
	left_desc.weight_count = left_cp_count;
	left_desc.is_closed = 0;

	status = qaws_curve_create_nurbs_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(left_weights);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		qaws_internal_free(right_weights);
		return status;
	}

	/* Create right NURBS */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.degree = degree;
	right_desc.control_points = right_cps;
	right_desc.control_point_count = right_cp_count;
	right_desc.knots = right_knots;
	right_desc.knot_count = right_knot_count;
	right_desc.weights = right_weights;
	right_desc.weight_count = right_cp_count;
	right_desc.is_closed = 0;

	status = qaws_curve_create_nurbs_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_knots);
		qaws_internal_free(left_cps);
		qaws_internal_free(left_weights);
		qaws_internal_free(right_knots);
		qaws_internal_free(right_cps);
		qaws_internal_free(right_weights);
		return status;
	}

	qaws_internal_free(left_knots);
	qaws_internal_free(left_cps);
	qaws_internal_free(left_weights);
	qaws_internal_free(right_knots);
	qaws_internal_free(right_cps);
	qaws_internal_free(right_weights);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Catmull-Rom split -- boundary only, mid-span unsupported                  */
/* ========================================================================== */

static qaws_status split_catmull_rom(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_catmull_rom_impl const *impl =
		(qaws_catmull_rom_impl const *)curve->impl;
	unsigned int dim_count = (unsigned int)curve->dimension;
	unsigned int total_cp = impl->control_point_count;
	unsigned int span_count = curve->span_count;
	unsigned int split_span;
	qaws_scalar local_t;
	unsigned int left_cp_count;
	unsigned int right_cp_count;
	qaws_scalar *left_cp = NULL;
	qaws_scalar *right_cp = NULL;
	qaws_catmull_rom_desc left_desc;
	qaws_catmull_rom_desc right_desc;
	qaws_status status;

	/*
	 * Catmull-Rom spans are indexed from 0 to span_count-1.
	 * Each span uses 4 control points: [span-1, span, span+1, span+2]
	 * relative to the control point array (offset by 1 for the ghost point).
	 *
	 * For a clean split at a span boundary, partition the control points.
	 * For a mid-span split, we would need to convert to Bezier first,
	 * so we return UNSUPPORTED_OPERATION for that case.
	 */

	/* Find the span and local parameter */
	split_span = 0;
	local_t = (qaws_scalar)0.0;
	{
		unsigned int i;
		for (i = 0; i < span_count; i++)
		{
			if (t >= curve->span_boundaries[i] && t <= curve->span_boundaries[i + 1])
			{
				split_span = i;
				if (curve->span_boundaries[i + 1] - curve->span_boundaries[i] > (qaws_scalar)1e-15)
				{
					local_t = (t - curve->span_boundaries[i]) /
					          (curve->span_boundaries[i + 1] - curve->span_boundaries[i]);
				}
				break;
			}
		}
	}

	/* Only support splitting at span boundaries */
	if (local_t > (qaws_scalar)1e-10 && local_t < (qaws_scalar)(1.0 - 1e-10))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	/* Determine the boundary control point index */
	{
		unsigned int boundary_cp_idx;

		if (local_t < (qaws_scalar)1e-10)
			boundary_cp_idx = split_span + 1; /* CP index at span start (offset by 1 for ghost) */
		else
			boundary_cp_idx = split_span + 2; /* CP index at span end */

		/*
		 * Left curve gets control points [0 .. boundary_cp_idx + 1]
		 * (needs one extra ghost point on the right side)
		 * Right curve gets control points [boundary_cp_idx - 1 .. total_cp - 1]
		 * (needs one extra ghost point on the left side)
		 */
		left_cp_count = boundary_cp_idx + 2;
		if (left_cp_count > total_cp)
			left_cp_count = total_cp;

		if (boundary_cp_idx < 1)
			return QAWS_STATUS_INVALID_ARGUMENT;

		right_cp_count = total_cp - boundary_cp_idx + 1;
		if (right_cp_count > total_cp)
			right_cp_count = total_cp;

		/* Need at least 4 control points for a valid Catmull-Rom curve */
		if (left_cp_count < 4 || right_cp_count < 4)
			return QAWS_STATUS_INVALID_ARGUMENT;

		left_cp = (qaws_scalar *)qaws_internal_malloc(
			qaws_internal_mul3((size_t)left_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
		right_cp = (qaws_scalar *)qaws_internal_malloc(
			qaws_internal_mul3((size_t)right_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
		if (!left_cp || !right_cp)
		{
			qaws_internal_free(left_cp);
			qaws_internal_free(right_cp);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}

		memcpy(left_cp, impl->control_points,
		       (size_t)left_cp_count * (size_t)dim_count * sizeof(qaws_scalar));
		memcpy(right_cp, &impl->control_points[(boundary_cp_idx - 1) * dim_count],
		       (size_t)right_cp_count * (size_t)dim_count * sizeof(qaws_scalar));
	}

	/* Create left Catmull-Rom */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.control_points = left_cp;
	left_desc.control_point_count = left_cp_count;
	left_desc.parameterization = impl->parameterization;
	left_desc.closed = 0;

	status = qaws_curve_create_catmull_rom_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_cp);
		qaws_internal_free(right_cp);
		return status;
	}

	/* Create right Catmull-Rom */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.control_points = right_cp;
	right_desc.control_point_count = right_cp_count;
	right_desc.parameterization = impl->parameterization;
	right_desc.closed = 0;

	status = qaws_curve_create_catmull_rom_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_cp);
		qaws_internal_free(right_cp);
		return status;
	}

	qaws_internal_free(left_cp);
	qaws_internal_free(right_cp);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Trajectory split                                                          */
/* ========================================================================== */

static qaws_status split_trajectory(
	qaws_curve const *curve, qaws_scalar t,
	qaws_curve **out_left, qaws_curve **out_right)
{
	qaws_trajectory_impl const *impl =
		(qaws_trajectory_impl const *)curve->impl;
	unsigned int dim_count = (unsigned int)curve->dimension;
	unsigned int key_count = impl->key_count;
	unsigned int span_index;
	qaws_scalar split_pos[3];
	qaws_scalar split_vel[3];
	unsigned int left_count;
	unsigned int right_count;
	qaws_scalar *left_pos = NULL;
	qaws_scalar *left_times = NULL;
	qaws_scalar *left_vel = NULL;
	qaws_scalar *right_pos = NULL;
	qaws_scalar *right_times = NULL;
	qaws_scalar *right_vel = NULL;
	qaws_trajectory_desc left_desc;
	qaws_trajectory_desc right_desc;
	qaws_status status;
	unsigned int i, d;
	int at_boundary;

	/* Find the span */
	span_index = 0;
	for (i = 0; i < key_count - 1; i++)
	{
		if (t >= impl->key_times[i] && t <= impl->key_times[i + 1])
		{
			span_index = i;
			break;
		}
	}

	/* Determine if splitting at a key boundary */
	at_boundary = 0;
	{
		qaws_scalar diff = t - impl->key_times[span_index];
		if (diff < (qaws_scalar)0.0)
			diff = -diff;
		if (diff < (qaws_scalar)1e-10)
			at_boundary = 1;
	}

	if (at_boundary)
	{
		if (span_index < 1)
			return QAWS_STATUS_INVALID_ARGUMENT;

		left_count = span_index + 1;
		right_count = key_count - span_index;
	}
	else
	{
		left_count = span_index + 2;
		right_count = key_count - span_index;
	}

	/* Evaluate position and velocity at the split time */
	memset(split_pos, 0, sizeof(split_pos));
	memset(split_vel, 0, sizeof(split_vel));

	if (dim_count == 2)
	{
		qaws_eval_result_2d result;
		status = qaws_curve_evaluate_2d(&result, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (status != QAWS_STATUS_OK)
			return status;
		split_pos[0] = result.position.x;
		split_pos[1] = result.position.y;
		split_vel[0] = result.d1.x;
		split_vel[1] = result.d1.y;
	}
	else
	{
		qaws_eval_result_3d result;
		status = qaws_curve_evaluate_3d(&result, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (status != QAWS_STATUS_OK)
			return status;
		split_pos[0] = result.position.x;
		split_pos[1] = result.position.y;
		split_pos[2] = result.position.z;
		split_vel[0] = result.d1.x;
		split_vel[1] = result.d1.y;
		split_vel[2] = result.d1.z;
	}

	/* Allocate left arrays */
	left_pos = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)left_count, (size_t)dim_count, sizeof(qaws_scalar)));
	left_times = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)left_count, sizeof(qaws_scalar)));
	left_vel = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)left_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!left_pos || !left_times || !left_vel)
	{
		qaws_internal_free(left_pos);
		qaws_internal_free(left_times);
		qaws_internal_free(left_vel);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Allocate right arrays */
	right_pos = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)right_count, (size_t)dim_count, sizeof(qaws_scalar)));
	right_times = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)right_count, sizeof(qaws_scalar)));
	right_vel = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((size_t)right_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!right_pos || !right_times || !right_vel)
	{
		qaws_internal_free(left_pos);
		qaws_internal_free(left_times);
		qaws_internal_free(left_vel);
		qaws_internal_free(right_pos);
		qaws_internal_free(right_times);
		qaws_internal_free(right_vel);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	if (at_boundary)
	{
		/* Boundary split: partition at span_index */
		for (i = 0; i < left_count; i++)
		{
			left_times[i] = impl->key_times[i];
			for (d = 0; d < dim_count; d++)
			{
				left_pos[i * dim_count + d] = impl->key_positions[i * dim_count + d];
				left_vel[i * dim_count + d] = impl->key_velocities[i * dim_count + d];
			}
		}

		for (i = 0; i < right_count; i++)
		{
			right_times[i] = impl->key_times[span_index + i];
			for (d = 0; d < dim_count; d++)
			{
				right_pos[i * dim_count + d] = impl->key_positions[(span_index + i) * dim_count + d];
				right_vel[i * dim_count + d] = impl->key_velocities[(span_index + i) * dim_count + d];
			}
		}
	}
	else
	{
		/* Within-span split */
		/* Left: keys[0..span_index] + split point */
		for (i = 0; i <= span_index; i++)
		{
			left_times[i] = impl->key_times[i];
			for (d = 0; d < dim_count; d++)
			{
				left_pos[i * dim_count + d] = impl->key_positions[i * dim_count + d];
				left_vel[i * dim_count + d] = impl->key_velocities[i * dim_count + d];
			}
		}
		left_times[span_index + 1] = t;
		for (d = 0; d < dim_count; d++)
		{
			left_pos[(span_index + 1) * dim_count + d] = split_pos[d];
			left_vel[(span_index + 1) * dim_count + d] = split_vel[d];
		}

		/* Right: split point + keys[span_index+1..n-1] */
		right_times[0] = t;
		for (d = 0; d < dim_count; d++)
		{
			right_pos[d] = split_pos[d];
			right_vel[d] = split_vel[d];
		}
		for (i = span_index + 1; i < key_count; i++)
		{
			unsigned int ri = i - span_index;
			right_times[ri] = impl->key_times[i];
			for (d = 0; d < dim_count; d++)
			{
				right_pos[ri * dim_count + d] = impl->key_positions[i * dim_count + d];
				right_vel[ri * dim_count + d] = impl->key_velocities[i * dim_count + d];
			}
		}
	}

	/* Create left trajectory */
	memset(&left_desc, 0, sizeof(left_desc));
	left_desc.dimension = curve->dimension;
	left_desc.degree = 3;
	left_desc.key_positions = left_pos;
	left_desc.key_count = left_count;
	left_desc.key_times = left_times;
	left_desc.key_time_count = left_count;
	left_desc.key_velocities = left_vel;
	left_desc.key_velocity_count = left_count;
	left_desc.key_accelerations = NULL;
	left_desc.key_acceleration_count = 0;
	left_desc.closed = 0;

	status = qaws_curve_create_trajectory_ex(out_left, &left_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_internal_free(left_pos);
		qaws_internal_free(left_times);
		qaws_internal_free(left_vel);
		qaws_internal_free(right_pos);
		qaws_internal_free(right_times);
		qaws_internal_free(right_vel);
		return status;
	}

	/* Create right trajectory */
	memset(&right_desc, 0, sizeof(right_desc));
	right_desc.dimension = curve->dimension;
	right_desc.degree = 3;
	right_desc.key_positions = right_pos;
	right_desc.key_count = right_count;
	right_desc.key_times = right_times;
	right_desc.key_time_count = right_count;
	right_desc.key_velocities = right_vel;
	right_desc.key_velocity_count = right_count;
	right_desc.key_accelerations = NULL;
	right_desc.key_acceleration_count = 0;
	right_desc.closed = 0;

	status = qaws_curve_create_trajectory_ex(out_right, &right_desc, curve->allocator);
	if (status != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(*out_left);
		*out_left = NULL;
		qaws_internal_free(left_pos);
		qaws_internal_free(left_times);
		qaws_internal_free(left_vel);
		qaws_internal_free(right_pos);
		qaws_internal_free(right_times);
		qaws_internal_free(right_vel);
		return status;
	}

	qaws_internal_free(left_pos);
	qaws_internal_free(left_times);
	qaws_internal_free(left_vel);
	qaws_internal_free(right_pos);
	qaws_internal_free(right_times);
	qaws_internal_free(right_vel);
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Hermite join                                                              */
/* ========================================================================== */

static qaws_status join_hermite(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined)
{
	qaws_hermite_impl const *impl_a = (qaws_hermite_impl const *)a->impl;
	qaws_hermite_impl const *impl_b = (qaws_hermite_impl const *)b->impl;
	unsigned int dim_count = (unsigned int)a->dimension;
	unsigned int count_a = impl_a->point_count;
	unsigned int count_b = impl_b->point_count;
	unsigned int joined_count;
	qaws_scalar *joined_pts = NULL;
	qaws_scalar *joined_tan = NULL;
	size_t joined_size;
	qaws_hermite_desc desc;
	qaws_status status;
	unsigned int i, d;

	/*
	 * Join by merging the shared endpoint:
	 * Use A's last point as the shared point.
	 * joined_count = count_a + count_b - 1
	 */
	joined_count = count_a + count_b - 1;

	joined_size = qaws_internal_mul3((size_t)joined_count, (size_t)dim_count, sizeof(qaws_scalar));
	joined_pts = (qaws_scalar *)qaws_internal_malloc(joined_size);
	joined_tan = (qaws_scalar *)qaws_internal_malloc(joined_size);
	if (!joined_pts || !joined_tan)
	{
		qaws_internal_free(joined_pts);
		qaws_internal_free(joined_tan);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy A's points and tangents */
	memcpy(joined_pts, impl_a->points,
	       (size_t)count_a * (size_t)dim_count * sizeof(qaws_scalar));
	memcpy(joined_tan, impl_a->tangents,
	       (size_t)count_a * (size_t)dim_count * sizeof(qaws_scalar));

	/* Copy B's points and tangents (skip B's first point -- it's the shared one) */
	for (i = 1; i < count_b; i++)
	{
		unsigned int dst = count_a + i - 1;
		for (d = 0; d < dim_count; d++)
		{
			joined_pts[dst * dim_count + d] = impl_b->points[i * dim_count + d];
			joined_tan[dst * dim_count + d] = impl_b->tangents[i * dim_count + d];
		}
	}

	/* Create the joined Hermite curve */
	memset(&desc, 0, sizeof(desc));
	desc.dimension = a->dimension;
	desc.degree = 3;
	desc.points = joined_pts;
	desc.derivatives = joined_tan;
	desc.point_count = joined_count;
	desc.derivative_count = joined_count;

	status = qaws_curve_create_hermite_ex(out_joined, &desc, a->allocator);

	qaws_internal_free(joined_pts);
	qaws_internal_free(joined_tan);
	return status;
}

/* ========================================================================== */
/*  B-Spline join                                                             */
/* ========================================================================== */

static qaws_status join_bspline(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined)
{
	qaws_bspline_impl const *impl_a = (qaws_bspline_impl const *)a->impl;
	qaws_bspline_impl const *impl_b = (qaws_bspline_impl const *)b->impl;
	unsigned int degree = a->degree;
	unsigned int dim_count = (unsigned int)a->dimension;
	qaws_scalar junction;
	qaws_scalar b_shift;
	unsigned int joined_cp_count;
	unsigned int joined_knot_count;
	qaws_scalar *joined_cps = NULL;
	qaws_scalar *joined_knots = NULL;
	unsigned int skip_b_knots;
	qaws_bspline_desc desc;
	qaws_status status;
	unsigned int i, d;

	/* Both curves must have the same degree */
	if (b->degree != degree)
		return QAWS_STATUS_INVALID_ARGUMENT;

	/*
	 * Join strategy:
	 *   junction = A's max parameter
	 *   Shift B's knots so B's min parameter aligns to junction
	 *   Concatenate knots (skip B's first degree+1 clamped knots)
	 *   Concatenate CPs (skip B's first CP which is the shared point)
	 */
	junction = a->parameter_range.max_value;
	b_shift = junction - b->parameter_range.min_value;

	/* CPs: A's CPs + B's CPs minus one shared point */
	joined_cp_count = impl_a->control_point_count + impl_b->control_point_count - 1;

	/*
	 * Knots: A's knots (minus last) + B's knots shifted (skip first degree+1).
	 * Dropping one knot from A's clamped end reduces the junction multiplicity
	 * from degree+1 to degree, giving C0 continuity at the shared point.
	 * Result: knot_count = cp_count + degree + 1.
	 */
	skip_b_knots = degree + 1;
	if (skip_b_knots > impl_b->knot_count)
		return QAWS_STATUS_INVALID_ARGUMENT;

	joined_knot_count = (impl_a->knot_count - 1) + (impl_b->knot_count - skip_b_knots);

	joined_cps = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul3((size_t)joined_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	joined_knots = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul2((size_t)joined_knot_count, sizeof(qaws_scalar)));
	if (!joined_cps || !joined_knots)
	{
		qaws_internal_free(joined_cps);
		qaws_internal_free(joined_knots);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy A's control points */
	memcpy(joined_cps, impl_a->control_points,
	       (size_t)impl_a->control_point_count * (size_t)dim_count * sizeof(qaws_scalar));

	/* Copy B's control points (skip first, which is the shared point) */
	for (i = 1; i < impl_b->control_point_count; i++)
	{
		unsigned int dst = impl_a->control_point_count + i - 1;
		for (d = 0; d < dim_count; d++)
			joined_cps[dst * dim_count + d] = impl_b->control_points[i * dim_count + d];
	}

	/* Copy A's knots (all except the last) */
	memcpy(joined_knots, impl_a->knots,
	       (size_t)(impl_a->knot_count - 1) * sizeof(qaws_scalar));

	/* Copy B's knots (shifted), skipping first degree+1 */
	for (i = skip_b_knots; i < impl_b->knot_count; i++)
	{
		unsigned int dst = (impl_a->knot_count - 1) + i - skip_b_knots;
		joined_knots[dst] = impl_b->knots[i] + b_shift;
	}

	/* Create the joined B-Spline */
	memset(&desc, 0, sizeof(desc));
	desc.dimension = a->dimension;
	desc.degree = degree;
	desc.control_points = joined_cps;
	desc.control_point_count = joined_cp_count;
	desc.knots = joined_knots;
	desc.knot_count = joined_knot_count;
	desc.is_uniform = 0;
	desc.is_closed = 0;

	status = qaws_curve_create_bspline_ex(out_joined, &desc, a->allocator);

	qaws_internal_free(joined_cps);
	qaws_internal_free(joined_knots);
	return status;
}

/* ========================================================================== */
/*  NURBS join                                                                */
/* ========================================================================== */

static qaws_status join_nurbs(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined)
{
	qaws_nurbs_impl const *impl_a = (qaws_nurbs_impl const *)a->impl;
	qaws_nurbs_impl const *impl_b = (qaws_nurbs_impl const *)b->impl;
	unsigned int degree = a->degree;
	unsigned int dim_count = (unsigned int)a->dimension;
	qaws_scalar junction;
	qaws_scalar b_shift;
	unsigned int joined_cp_count;
	unsigned int joined_knot_count;
	unsigned int skip_b_knots;
	qaws_scalar *joined_cps = NULL;
	qaws_scalar *joined_knots = NULL;
	qaws_scalar *joined_weights = NULL;
	qaws_nurbs_desc desc;
	qaws_status status;
	unsigned int i, d;

	if (b->degree != degree)
		return QAWS_STATUS_INVALID_ARGUMENT;

	junction = a->parameter_range.max_value;
	b_shift = junction - b->parameter_range.min_value;

	joined_cp_count = impl_a->control_point_count + impl_b->control_point_count - 1;

	skip_b_knots = degree + 1;
	if (skip_b_knots > impl_b->knot_count)
		return QAWS_STATUS_INVALID_ARGUMENT;

	joined_knot_count = (impl_a->knot_count - 1) + (impl_b->knot_count - skip_b_knots);

	joined_cps = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul3((size_t)joined_cp_count, (size_t)dim_count, sizeof(qaws_scalar)));
	joined_knots = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul2((size_t)joined_knot_count, sizeof(qaws_scalar)));
	joined_weights = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul2((size_t)joined_cp_count, sizeof(qaws_scalar)));
	if (!joined_cps || !joined_knots || !joined_weights)
	{
		qaws_internal_free(joined_cps);
		qaws_internal_free(joined_knots);
		qaws_internal_free(joined_weights);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy A's control points and weights */
	memcpy(joined_cps, impl_a->control_points,
	       (size_t)impl_a->control_point_count * (size_t)dim_count * sizeof(qaws_scalar));
	memcpy(joined_weights, impl_a->weights,
	       (size_t)impl_a->control_point_count * sizeof(qaws_scalar));

	/* Copy B's control points and weights (skip shared first point) */
	for (i = 1; i < impl_b->control_point_count; i++)
	{
		unsigned int dst = impl_a->control_point_count + i - 1;
		for (d = 0; d < dim_count; d++)
			joined_cps[dst * dim_count + d] = impl_b->control_points[i * dim_count + d];
		joined_weights[dst] = impl_b->weights[i];
	}

	/* Copy A's knots (all except the last) */
	memcpy(joined_knots, impl_a->knots,
	       (size_t)(impl_a->knot_count - 1) * sizeof(qaws_scalar));

	/* Copy B's shifted knots (skip first degree+1) */
	for (i = skip_b_knots; i < impl_b->knot_count; i++)
	{
		unsigned int dst = (impl_a->knot_count - 1) + i - skip_b_knots;
		joined_knots[dst] = impl_b->knots[i] + b_shift;
	}

	/* Create the joined NURBS curve */
	memset(&desc, 0, sizeof(desc));
	desc.dimension = a->dimension;
	desc.degree = degree;
	desc.control_points = joined_cps;
	desc.control_point_count = joined_cp_count;
	desc.knots = joined_knots;
	desc.knot_count = joined_knot_count;
	desc.weights = joined_weights;
	desc.weight_count = joined_cp_count;
	desc.is_closed = 0;

	status = qaws_curve_create_nurbs_ex(out_joined, &desc, a->allocator);

	qaws_internal_free(joined_cps);
	qaws_internal_free(joined_knots);
	qaws_internal_free(joined_weights);
	return status;
}

/* ========================================================================== */
/*  Catmull-Rom join                                                          */
/* ========================================================================== */

static qaws_status join_catmull_rom(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined)
{
	qaws_catmull_rom_impl const *impl_a =
		(qaws_catmull_rom_impl const *)a->impl;
	qaws_catmull_rom_impl const *impl_b =
		(qaws_catmull_rom_impl const *)b->impl;
	unsigned int dim_count = (unsigned int)a->dimension;
	unsigned int count_a = impl_a->control_point_count;
	unsigned int count_b = impl_b->control_point_count;
	unsigned int joined_count;
	qaws_scalar *joined_cp = NULL;
	qaws_catmull_rom_desc desc;
	qaws_status status;
	unsigned int i, d;

	/*
	 * Concatenate control points, merging the shared boundary point.
	 * A's last point should coincide with B's first point.
	 * We use A's last point as the shared point.
	 */
	joined_count = count_a + count_b - 1;

	if (joined_count < 4)
		return QAWS_STATUS_INVALID_ARGUMENT;

	joined_cp = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul3((size_t)joined_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!joined_cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/* Copy A's control points */
	memcpy(joined_cp, impl_a->control_points,
	       (size_t)count_a * (size_t)dim_count * sizeof(qaws_scalar));

	/* Copy B's control points (skip the first shared point) */
	for (i = 1; i < count_b; i++)
	{
		unsigned int dst = count_a + i - 1;
		for (d = 0; d < dim_count; d++)
			joined_cp[dst * dim_count + d] = impl_b->control_points[i * dim_count + d];
	}

	memset(&desc, 0, sizeof(desc));
	desc.dimension = a->dimension;
	desc.control_points = joined_cp;
	desc.control_point_count = joined_count;
	desc.parameterization = impl_a->parameterization;
	desc.closed = 0;

	status = qaws_curve_create_catmull_rom_ex(out_joined, &desc, a->allocator);

	qaws_internal_free(joined_cp);
	return status;
}

/* ========================================================================== */
/*  Trajectory join                                                           */
/* ========================================================================== */

static qaws_status join_trajectory(
	qaws_curve const *a, qaws_curve const *b,
	qaws_curve **out_joined)
{
	qaws_trajectory_impl const *impl_a =
		(qaws_trajectory_impl const *)a->impl;
	qaws_trajectory_impl const *impl_b =
		(qaws_trajectory_impl const *)b->impl;
	unsigned int dim_count = (unsigned int)a->dimension;
	unsigned int count_a = impl_a->key_count;
	unsigned int count_b = impl_b->key_count;
	unsigned int joined_count;
	qaws_scalar time_shift;
	qaws_scalar *joined_pos = NULL;
	qaws_scalar *joined_times = NULL;
	qaws_scalar *joined_vel = NULL;
	qaws_trajectory_desc desc;
	qaws_status status;
	unsigned int i, d;

	/*
	 * Join by merging the shared key point.
	 * B's times are shifted so that B's start time equals A's end time.
	 */
	joined_count = count_a + count_b - 1;

	time_shift = impl_a->key_times[count_a - 1] - impl_b->key_times[0];

	joined_pos = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul3((size_t)joined_count, (size_t)dim_count, sizeof(qaws_scalar)));
	joined_times = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul2((size_t)joined_count, sizeof(qaws_scalar)));
	joined_vel = (qaws_scalar *)qaws_internal_malloc(
		qaws_internal_mul3((size_t)joined_count, (size_t)dim_count, sizeof(qaws_scalar)));
	if (!joined_pos || !joined_times || !joined_vel)
	{
		qaws_internal_free(joined_pos);
		qaws_internal_free(joined_times);
		qaws_internal_free(joined_vel);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy A's data */
	memcpy(joined_pos, impl_a->key_positions,
	       (size_t)count_a * (size_t)dim_count * sizeof(qaws_scalar));
	memcpy(joined_times, impl_a->key_times,
	       (size_t)count_a * sizeof(qaws_scalar));
	memcpy(joined_vel, impl_a->key_velocities,
	       (size_t)count_a * (size_t)dim_count * sizeof(qaws_scalar));

	/* Copy B's data (skip the first shared key, shift times) */
	for (i = 1; i < count_b; i++)
	{
		unsigned int dst = count_a + i - 1;
		joined_times[dst] = impl_b->key_times[i] + time_shift;
		for (d = 0; d < dim_count; d++)
		{
			joined_pos[dst * dim_count + d] = impl_b->key_positions[i * dim_count + d];
			joined_vel[dst * dim_count + d] = impl_b->key_velocities[i * dim_count + d];
		}
	}

	/* Create the joined trajectory */
	memset(&desc, 0, sizeof(desc));
	desc.dimension = a->dimension;
	desc.degree = 3;
	desc.key_positions = joined_pos;
	desc.key_count = joined_count;
	desc.key_times = joined_times;
	desc.key_time_count = joined_count;
	desc.key_velocities = joined_vel;
	desc.key_velocity_count = joined_count;
	desc.key_accelerations = NULL;
	desc.key_acceleration_count = 0;
	desc.closed = 0;

	status = qaws_curve_create_trajectory_ex(out_joined, &desc, a->allocator);

	qaws_internal_free(joined_pos);
	qaws_internal_free(joined_times);
	qaws_internal_free(joined_vel);
	return status;
}

/* ========================================================================== */
/*  Curve offset (parallel curve)                                              */
/* ========================================================================== */

/*
 * Algorithm — "sweep" mental model:
 *
 * The offset of curve C(t) at signed distance d is O(t) = C(t) + d*N(t).
 * The forward factor f(t) = 1 - kappa(t)*d tells us when the offset moves
 * forward (f>0) or backward (f<0, cusp region).
 *
 * At cusps the raw offset polyline forms a backward loop that self-intersects.
 * We detect these self-intersections and trim the loop. The intersection point
 * lies on both forward branches so it IS at distance |d| from the curve.
 *
 * Optional trim step: for each output point, verify its distance to the
 * nearest curve point equals |d| (within tolerance). Points too close to
 * the curve are inside the swept region and get removed.
 */

#define OFFSET_SAMPLE_COUNT   512
#define OFFSET_MIN_PIECE_PTS  4
#define OFFSET_OUTPUT_PTS     48
#define OFFSET_TRIM_TOLERANCE ((qaws_scalar)0.10) /* 10% relative */

/* Segment-segment intersection for polyline self-crossing detection. */
static int offset_seg_isect(
	qaws_vec2 a0, qaws_vec2 a1, qaws_vec2 b0, qaws_vec2 b1,
	qaws_scalar *out_t, qaws_scalar *out_u)
{
	qaws_scalar dax = a1.x - a0.x, day = a1.y - a0.y;
	qaws_scalar dbx = b1.x - b0.x, dby = b1.y - b0.y;
	qaws_scalar denom = dax * dby - day * dbx;
	qaws_scalar abx, aby, t_val, u_val;

	if (denom > -(qaws_scalar)1e-12 && denom < (qaws_scalar)1e-12)
		return 0;

	abx = b0.x - a0.x;
	aby = b0.y - a0.y;
	t_val = (abx * dby - aby * dbx) / denom;
	u_val = (abx * day - aby * dax) / denom;

	if (t_val < (qaws_scalar)0 || t_val > (qaws_scalar)1) return 0;
	if (u_val < (qaws_scalar)0 || u_val > (qaws_scalar)1) return 0;

	*out_t = t_val;
	*out_u = u_val;
	return 1;
}

/* Truncate an offset curve to a normalised sub-range [frac0,frac1]
 * (0 = start, 1 = end) of the curve's actual parameter span.
 * Evaluates the old curve at n_trunc points within the mapped range,
 * builds a new open Catmull-Rom, and replaces out_curves[idx].       */
static void offset_trunc_curve(
	qaws_curve **out_curves, unsigned int idx,
	qaws_scalar frac0, qaws_scalar frac1)
{
	unsigned int n_trunc = 48, kk;
	qaws_scalar *flat;
	qaws_eval_result_2d er;
	qaws_catmull_rom_desc desc;
	qaws_curve *nc = NULL;
	qaws_status st;
	qaws_range rng = qaws_curve_get_parameter_range(out_curves[idx]);
	qaws_scalar rmin = rng.min_value, rlen = rng.max_value - rng.min_value;
	qaws_scalar t0 = rmin + frac0 * rlen;
	qaws_scalar t1 = rmin + frac1 * rlen;

	flat = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((n_trunc + 2), 2, sizeof(qaws_scalar)));
	if (!flat) return;

	for (kk = 0; kk < n_trunc; ++kk)
	{
		qaws_scalar tt = t0 + (t1 - t0) * (qaws_scalar)kk / (qaws_scalar)(n_trunc - 1);
		qaws_curve_evaluate_2d(&er, out_curves[idx], tt, QAWS_EVAL_FLAG_POSITION);
		flat[(kk + 1) * 2]     = er.position.x;
		flat[(kk + 1) * 2 + 1] = er.position.y;
	}
	/* Phantom endpoint duplication */
	flat[0] = flat[2];  flat[1] = flat[3];
	flat[(n_trunc + 1) * 2]     = flat[n_trunc * 2];
	flat[(n_trunc + 1) * 2 + 1] = flat[n_trunc * 2 + 1];

	memset(&desc, 0, sizeof(desc));
	desc.dimension = QAWS_DIMENSION_2D;
	desc.control_points = flat;
	desc.control_point_count = n_trunc + 2;
	desc.parameterization = QAWS_PARAMETERIZATION_CENTRIPETAL;
	desc.closed = 0;

	st = qaws_curve_create_catmull_rom(&nc, &desc);
	qaws_internal_free(flat);

	if (st == QAWS_STATUS_OK && nc)
	{
		qaws_curve_destroy(out_curves[idx]);
		out_curves[idx] = nc;
	}
}

qaws_status qaws_curve_offset_2d(
	qaws_curve **out_curves,
	unsigned int *out_count,
	qaws_curve const *curve,
	unsigned int curve_capacity,
	qaws_scalar distance,
	int trim)
{
	unsigned int i, j;
	qaws_scalar range_min, range_max, t;
	qaws_eval_result_2d result;
	qaws_status status;

	unsigned int n_pts = OFFSET_SAMPLE_COUNT;
	qaws_vec2 *offset_pts = NULL;
	qaws_scalar *fwd = NULL;          /* forward factor per sample */

	/* Self-intersection bookkeeping */
	typedef struct { unsigned int a; qaws_scalar fa;
	                 unsigned int b; qaws_scalar fb; } xing_t;
	xing_t *xings = NULL;
	unsigned int n_xings = 0, xing_cap = 64;
	int *removed = NULL;

	unsigned int curve_count = 0;

	/* ---- Validate ---- */
	if (!curve || !out_curves || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (curve->dimension != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;
	*out_count = 0;
	if (distance == (qaws_scalar)0)
		return QAWS_STATUS_INVALID_ARGUMENT;

	/* ---- Step 1: Sample offset + forward factor ---- */
	offset_pts = (qaws_vec2 *)qaws_internal_malloc(qaws_internal_mul2(n_pts, sizeof(qaws_vec2)));
	fwd        = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2(n_pts, sizeof(qaws_scalar)));
	if (!offset_pts || !fwd) { qaws_internal_free(offset_pts); qaws_internal_free(fwd); return QAWS_STATUS_ALLOCATION_FAILURE; }

	range_min = curve->parameter_range.min_value;
	range_max = curve->parameter_range.max_value;

	for (i = 0; i < n_pts; ++i)
	{
		qaws_scalar spd, cross, kappa, nx, ny;
		t = range_min + (qaws_scalar)i * (range_max - range_min)
			/ (qaws_scalar)(n_pts - 1);

		status = qaws_curve_evaluate_2d(&result, curve,
			t,
			QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
		if (status != QAWS_STATUS_OK) { qaws_internal_free(offset_pts); qaws_internal_free(fwd); return status; }

		spd = (qaws_scalar)sqrt((double)(
			result.d1.x * result.d1.x + result.d1.y * result.d1.y));

		if (spd < (qaws_scalar)1e-12)
		{
			fwd[i] = (qaws_scalar)1;
			if (i > 0) offset_pts[i] = offset_pts[i - 1];
			else { offset_pts[i] = result.position; offset_pts[i].x += distance; }
			continue;
		}

		cross = result.d1.x * result.d2.y - result.d1.y * result.d2.x;
		kappa = cross / (spd * spd * spd);
		fwd[i] = (qaws_scalar)1 - kappa * distance;

		nx = -result.d1.y / spd;
		ny =  result.d1.x / spd;
		offset_pts[i].x = result.position.x + distance * nx;
		offset_pts[i].y = result.position.y + distance * ny;
	}

	/* ---- Step 2: Find self-intersections in offset polyline ---- */
	xings = (xing_t *)qaws_internal_malloc(qaws_internal_mul2(xing_cap, sizeof(xing_t)));
	removed = (int *)qaws_internal_zalloc(n_pts, sizeof(int));
	if (!xings || !removed)
	{
		qaws_internal_free(offset_pts); qaws_internal_free(fwd); qaws_internal_free(xings); qaws_internal_free(removed);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	{
		/* min_gap: large enough to skip trivial adjacent noise,
		   small enough to catch cusp loops. */
		unsigned int min_gap = 8;
		for (i = 0; i + 1 < n_pts; ++i)
		{
			for (j = i + min_gap; j + 1 < n_pts; ++j)
			{
				qaws_scalar ft, fu;
				if (offset_seg_isect(offset_pts[i], offset_pts[i + 1],
					offset_pts[j], offset_pts[j + 1], &ft, &fu))
				{
					/* Only consider crossings that enclose backward samples
					   (cusp loops). Check if any sample in [i+1..j] has f<0. */
					int has_backward = 0;
					unsigned int k;
					for (k = i + 1; k <= j; ++k)
						if (fwd[k] < (qaws_scalar)0) { has_backward = 1; break; }
					if (!has_backward) continue;

					if (n_xings >= xing_cap)
					{
						xing_t *tmp;
						unsigned int nc = qaws_internal_grow(xing_cap, (size_t)n_xings + 1, 64);
						tmp = nc ? (xing_t *)qaws_internal_realloc(xings, qaws_internal_mul2(nc, sizeof(xing_t))) : NULL;
						if (!tmp) break;
						xings = tmp;
						xing_cap = nc;
					}
					xings[n_xings].a = i;
					xings[n_xings].fa = ft;
					xings[n_xings].b = j;
					xings[n_xings].fb = fu;
					n_xings++;
				}
			}
		}
	}

	/* ---- Step 3: Trim cusp loops ---- */
	for (i = 0; i < n_xings; ++i)
	{
		unsigned int a = xings[i].a, b = xings[i].b;
		qaws_scalar fa = xings[i].fa;
		qaws_vec2 cp;
		cp.x = offset_pts[a].x + fa * (offset_pts[a + 1].x - offset_pts[a].x);
		cp.y = offset_pts[a].y + fa * (offset_pts[a + 1].y - offset_pts[a].y);

		/* Mark loop interior for removal */
		for (j = a + 1; j <= b; ++j)
			removed[j] = 1;

		/* Bridge: place crossing point just after the trim */
		if (a + 1 < n_pts) { offset_pts[a + 1] = cp; removed[a + 1] = 0; }
	}

	qaws_internal_free(xings);
	qaws_internal_free(fwd);

	/* ---- Step 4: Distance-based trim (trim >= 1) ---- */
	if (trim >= 1)
	{
		qaws_scalar abs_d = distance < 0 ? -distance : distance;
		qaws_scalar lo = abs_d * ((qaws_scalar)1 - OFFSET_TRIM_TOLERANCE);

		for (i = 0; i < n_pts; ++i)
		{
			qaws_scalar closest_t, dx, dy, dist;
			if (removed[i]) continue;
			if (i == 0 || i == n_pts - 1) continue;

			status = qaws_curve_find_closest_parameter_2d(&closest_t, curve, offset_pts[i]);
			if (status != QAWS_STATUS_OK) continue;
			qaws_curve_evaluate_2d(&result, curve, closest_t, QAWS_EVAL_FLAG_POSITION);
			dx = offset_pts[i].x - result.position.x;
			dy = offset_pts[i].y - result.position.y;
			dist = (qaws_scalar)sqrt((double)(dx * dx + dy * dy));
			if (dist < lo)
				removed[i] = 1;
		}
	}

	/* ---- Step 5: Collect surviving points, split at gaps, fit curves ---- */
	/* For trim==2, each run is checked for self-intersection.
	 * If found, the run is split into two closed loops at the
	 * crossing point.  This is a true post-process of trim==1
	 * so trim==2 never produces more geometry than trim==1. */
	{
		unsigned int *surv_idx;
		unsigned int surv_len = 0;

		surv_idx = (unsigned int *)qaws_internal_malloc(qaws_internal_mul2(n_pts, sizeof(unsigned int)));
		if (!surv_idx) { qaws_internal_free(offset_pts); qaws_internal_free(removed); return QAWS_STATUS_ALLOCATION_FAILURE; }

		for (i = 0; i < n_pts; ++i)
			if (!removed[i])
				surv_idx[surv_len++] = i;

		/* Identify run boundaries.  is_real_seg[k]=1 if surv_idx[k] and
		 * surv_idx[k+1] are within the same contiguous run (gap <= 3). */
		{
			int *is_real_seg = (int *)qaws_internal_zalloc(surv_len, sizeof(int));

			if (is_real_seg && surv_len > 1)
			{
				for (i = 0; i + 1 < surv_len; ++i)
					is_real_seg[i] = (surv_idx[i + 1] - surv_idx[i] <= 3) ? 1 : 0;
			}

			/* --- trim==2: remove intra-run self-intersection loops --- */
			if (trim == 2 && is_real_seg && surv_len >= 16)
			{
				int *surv_rm = (int *)qaws_internal_zalloc(surv_len, sizeof(int));
				if (surv_rm)
				{
					unsigned int run_s = 0;
					while (run_s < surv_len)
					{
						unsigned int run_e = run_s + 1, rl;
						while (run_e < surv_len && is_real_seg[run_e - 1])
							run_e++;
						rl = run_e - run_s;
						if (rl >= 16)
						{
							unsigned int ci = 0, cj = 0;
							qaws_scalar c_ft = 0;
							int found = 0;
							for (ci = run_s; ci + 1 < run_e && !found; ++ci)
								for (cj = ci + 8; cj + 1 < run_e; ++cj)
								{
									qaws_scalar ft, fu;
									if (offset_seg_isect(
										offset_pts[surv_idx[ci]], offset_pts[surv_idx[ci + 1]],
										offset_pts[surv_idx[cj]], offset_pts[surv_idx[cj + 1]],
										&ft, &fu))
									{ c_ft = ft; found = 1; break; }
								}
							if (found)
							{
								qaws_vec2 xp;
								unsigned int loop_n = cj - ci - 1;
								unsigned int tail1_n = ci - run_s;
								unsigned int tail2_n = run_e - 1 - cj;
								unsigned int m;
								xp.x = offset_pts[surv_idx[ci]].x + c_ft * (offset_pts[surv_idx[ci + 1]].x - offset_pts[surv_idx[ci]].x);
								xp.y = offset_pts[surv_idx[ci]].y + c_ft * (offset_pts[surv_idx[ci + 1]].y - offset_pts[surv_idx[ci]].y);
								if (loop_n >= tail1_n && loop_n >= tail2_n)
								{
									/* Loop is largest — bridge at crossing, keep ci..cj+1 */
									offset_pts[surv_idx[ci]] = xp;
									if (cj + 1 < run_e) offset_pts[surv_idx[cj + 1]] = xp;
									for (m = run_s; m < ci; ++m) surv_rm[m] = 1;
									for (m = cj + 2; m < run_e; ++m) surv_rm[m] = 1;
								}
								else if (tail1_n >= loop_n && tail1_n >= tail2_n)
								{
									/* First tail largest — keep run_s..ci+1, bridge ci+1=xp */
									if (ci + 1 < run_e) offset_pts[surv_idx[ci + 1]] = xp;
									for (m = ci + 2; m < run_e; ++m) surv_rm[m] = 1;
								}
								else
								{
									/* Second tail largest — keep cj..run_e-1, bridge cj=xp */
									offset_pts[surv_idx[cj]] = xp;
									for (m = run_s; m < cj; ++m) surv_rm[m] = 1;
								}
							}
						}
						run_s = run_e;
					}
					/* Compact surv_idx, removing marked entries */
					{
						unsigned int new_len = 0;
						for (i = 0; i < surv_len; ++i)
							if (!surv_rm[i])
								surv_idx[new_len++] = surv_idx[i];
						surv_len = new_len;
					}
					/* Rebuild is_real_seg for modified polyline */
					qaws_internal_free(is_real_seg);
					is_real_seg = (int *)qaws_internal_zalloc(surv_len, sizeof(int));
					if (is_real_seg && surv_len > 1)
						for (i = 0; i + 1 < surv_len; ++i)
							is_real_seg[i] = (surv_idx[i + 1] - surv_idx[i] <= 3) ? 1 : 0;
					qaws_internal_free(surv_rm);
				}
			}

			/* --- trim==2: inter-run crossing cleanup --- */
			if (trim == 2 && is_real_seg && surv_len >= 8)
			{
				int *surv_rm2 = (int *)qaws_internal_zalloc(surv_len, sizeof(int));
				if (surv_rm2)
				{
					unsigned int run_bd[128]; /* [start,end) pairs, max 64 runs */
					unsigned int n_runs = 0, ra, rb;

					/* Build run list */
					{
						unsigned int rs2 = 0;
						while (rs2 < surv_len && n_runs < 64)
						{
							unsigned int re2 = rs2 + 1;
							while (re2 < surv_len && is_real_seg[re2 - 1])
								re2++;
							if (re2 - rs2 >= OFFSET_MIN_PIECE_PTS)
							{
								run_bd[n_runs * 2] = rs2;
								run_bd[n_runs * 2 + 1] = re2;
								n_runs++;
							}
							rs2 = re2;
						}
					}

					/* Check each pair of runs for crossings */
					for (ra = 0; ra + 1 < n_runs; ++ra)
					{
						for (rb = ra + 1; rb < n_runs; ++rb)
						{
							int xfound = 0;
							unsigned int xai = 0, xbj = 0, ai2, bj2, m;
							qaws_scalar xft = 0;

							for (ai2 = run_bd[ra * 2]; ai2 + 1 < run_bd[ra * 2 + 1] && !xfound; ++ai2)
								for (bj2 = run_bd[rb * 2]; bj2 + 1 < run_bd[rb * 2 + 1]; ++bj2)
								{
									qaws_scalar ft, fu;
									if (offset_seg_isect(
										offset_pts[surv_idx[ai2]], offset_pts[surv_idx[ai2 + 1]],
										offset_pts[surv_idx[bj2]], offset_pts[surv_idx[bj2 + 1]],
										&ft, &fu))
									{
										xft = ft; xai = ai2; xbj = bj2;
										xfound = 1; break;
									}
								}

							if (xfound)
							{
								qaws_vec2 xp;
								unsigned int a_bef = xai - run_bd[ra * 2];
								unsigned int a_aft = run_bd[ra * 2 + 1] - 1 - xai;
								unsigned int b_bef = xbj - run_bd[rb * 2];
								unsigned int b_aft = run_bd[rb * 2 + 1] - 1 - xbj;

								xp.x = offset_pts[surv_idx[xai]].x + xft * (offset_pts[surv_idx[xai + 1]].x - offset_pts[surv_idx[xai]].x);
								xp.y = offset_pts[surv_idx[xai]].y + xft * (offset_pts[surv_idx[xai + 1]].y - offset_pts[surv_idx[xai]].y);

								/* Keep the combination that preserves the most
								 * geometry.  Only two combos avoid re-crossing:
								 *   A_before + B_after   or   A_after + B_before */
								if (a_bef + b_aft >= a_aft + b_bef)
								{
									/* Keep A before crossing, B after crossing */
									offset_pts[surv_idx[xai + 1]] = xp;
									for (m = xai + 2; m < run_bd[ra * 2 + 1]; ++m)
										surv_rm2[m] = 1;
									offset_pts[surv_idx[xbj]] = xp;
									for (m = run_bd[rb * 2]; m < xbj; ++m)
										surv_rm2[m] = 1;
								}
								else
								{
									/* Keep A after crossing, B before crossing */
									for (m = run_bd[ra * 2]; m < xai; ++m)
										surv_rm2[m] = 1;
									offset_pts[surv_idx[xai]] = xp;
									offset_pts[surv_idx[xbj + 1]] = xp;
									for (m = xbj + 2; m < run_bd[rb * 2 + 1]; ++m)
										surv_rm2[m] = 1;
								}
							}
						}
					}

					/* Compact */
					{
						unsigned int new_len = 0;
						for (i = 0; i < surv_len; ++i)
							if (!surv_rm2[i])
								surv_idx[new_len++] = surv_idx[i];
						surv_len = new_len;
					}

					qaws_internal_free(surv_rm2);
				}
			}

			qaws_internal_free(is_real_seg);

			/* --- Normal run-fitting --- */
			{
				unsigned int run_start = 0;

				while (run_start < surv_len)
				{
					unsigned int run_end = run_start + 1;
					qaws_scalar *flat_pts;
					unsigned int run_len, n_out, step_val;
					qaws_catmull_rom_desc cr_desc;
					qaws_curve *out_crv = NULL;

					while (run_end < surv_len &&
					       surv_idx[run_end] - surv_idx[run_end - 1] <= 3)
						run_end++;

					run_len = run_end - run_start;
					if (run_len < OFFSET_MIN_PIECE_PTS)
					{
						run_start = run_end;
						continue;
					}

					n_out = run_len < OFFSET_OUTPUT_PTS ? run_len : OFFSET_OUTPUT_PTS;
					if (n_out < 2) n_out = 2;

					flat_pts = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul3((n_out + 2), 2, sizeof(qaws_scalar)));
					if (!flat_pts) { qaws_internal_free(surv_idx); qaws_internal_free(offset_pts); qaws_internal_free(removed);
						return QAWS_STATUS_ALLOCATION_FAILURE; }

					flat_pts[0] = offset_pts[surv_idx[run_start]].x;
					flat_pts[1] = offset_pts[surv_idx[run_start]].y;

					step_val = run_len - 1;
					for (i = 0; i < n_out; ++i)
					{
						unsigned int src = (unsigned int)(
							(qaws_scalar)i * (qaws_scalar)step_val / (qaws_scalar)(n_out - 1)
							+ (qaws_scalar)0.5);
						if (src >= run_len) src = run_len - 1;
						flat_pts[(i + 1) * 2 + 0] = offset_pts[surv_idx[run_start + src]].x;
						flat_pts[(i + 1) * 2 + 1] = offset_pts[surv_idx[run_start + src]].y;
					}
					flat_pts[2] = offset_pts[surv_idx[run_start]].x;
					flat_pts[3] = offset_pts[surv_idx[run_start]].y;
					flat_pts[n_out * 2 + 0] = offset_pts[surv_idx[run_end - 1]].x;
					flat_pts[n_out * 2 + 1] = offset_pts[surv_idx[run_end - 1]].y;

					flat_pts[(n_out + 1) * 2 + 0] = offset_pts[surv_idx[run_end - 1]].x;
					flat_pts[(n_out + 1) * 2 + 1] = offset_pts[surv_idx[run_end - 1]].y;

					memset(&cr_desc, 0, sizeof(cr_desc));
					cr_desc.dimension = QAWS_DIMENSION_2D;
					cr_desc.control_points = flat_pts;
					cr_desc.control_point_count = n_out + 2;
					cr_desc.parameterization = QAWS_PARAMETERIZATION_CENTRIPETAL;
					cr_desc.closed = 0;

					status = qaws_curve_create_catmull_rom_ex(&out_crv, &cr_desc, curve->allocator);
					qaws_internal_free(flat_pts);

					if (status == QAWS_STATUS_OK && out_crv)
					{
						if (curve_count < curve_capacity)
							out_curves[curve_count] = out_crv;
						else
							qaws_curve_destroy(out_crv);
						curve_count++;
					}

					run_start = run_end;
				}
			}
		}

		qaws_internal_free(surv_idx);
		qaws_internal_free(offset_pts);
		qaws_internal_free(removed);
	}

	/* ---- trim==2 post-process: fix inter-curve crossings in fitted output ---- */
	if (trim == 2 && curve_count > 1)
	{
		unsigned int ca, cb;
		unsigned int eval_n = 128;
		int any_fix = 1;
		int iter_limit = 10;

		while (any_fix && iter_limit-- > 0)
		{
			any_fix = 0;
			for (ca = 0; ca + 1 < curve_count && ca < curve_capacity && !any_fix; ++ca)
			{
				for (cb = ca + 1; cb < curve_count && cb < curve_capacity; ++cb)
				{
					qaws_vec2 *pts_a, *pts_b;
					int xfound = 0;
					unsigned int xai = 0, xbj = 0;
					qaws_scalar xft = 0, xfu = 0;

					pts_a = (qaws_vec2 *)qaws_internal_malloc(qaws_internal_mul2(eval_n, sizeof(qaws_vec2)));
					pts_b = (qaws_vec2 *)qaws_internal_malloc(qaws_internal_mul2(eval_n, sizeof(qaws_vec2)));
					if (!pts_a || !pts_b) { qaws_internal_free(pts_a); qaws_internal_free(pts_b); continue; }

					{
						qaws_range ra2 = qaws_curve_get_parameter_range(out_curves[ca]);
						qaws_range rb2 = qaws_curve_get_parameter_range(out_curves[cb]);
						for (i = 0; i < eval_n; ++i)
						{
							qaws_scalar fa = (qaws_scalar)i / (qaws_scalar)(eval_n - 1);
							qaws_scalar fb = fa;
							qaws_curve_evaluate_2d(&result,
								out_curves[ca],
								ra2.min_value + fa * (ra2.max_value - ra2.min_value), QAWS_EVAL_FLAG_POSITION);
							pts_a[i] = result.position;
							qaws_curve_evaluate_2d(&result,
								out_curves[cb],
								rb2.min_value + fb * (rb2.max_value - rb2.min_value), QAWS_EVAL_FLAG_POSITION);
							pts_b[i] = result.position;
						}
					}

					for (i = 0; i + 1 < eval_n && !xfound; ++i)
						for (j = 0; j + 1 < eval_n; ++j)
						{
							qaws_scalar ft, fu;
							qaws_scalar ta_cand, tb_cand;
							if (offset_seg_isect(pts_a[i], pts_a[i + 1],
								pts_b[j], pts_b[j + 1], &ft, &fu))
							{
								/* Compute normalised parameters */
								ta_cand = ((qaws_scalar)i + ft) / (qaws_scalar)(eval_n - 1);
								tb_cand = ((qaws_scalar)j + fu) / (qaws_scalar)(eval_n - 1);
								/* Skip shared-endpoint crossings at curve extremes */
								if (ta_cand < (qaws_scalar)0.02 && tb_cand > (qaws_scalar)0.98)
									continue;
								if (ta_cand > (qaws_scalar)0.98 && tb_cand < (qaws_scalar)0.02)
									continue;
								xft = ft; xfu = fu;
								xai = i; xbj = j;
								xfound = 1; break;
							}
						}

					if (xfound)
					{
						unsigned int a_bef = xai, a_aft = eval_n - 2 - xai;
						unsigned int b_bef = xbj, b_aft = eval_n - 2 - xbj;
						qaws_scalar ta = ((qaws_scalar)xai + xft) / (qaws_scalar)(eval_n - 1);
						qaws_scalar tb = ((qaws_scalar)xbj + xfu) / (qaws_scalar)(eval_n - 1);

						if (a_bef + b_aft >= a_aft + b_bef)
						{
							offset_trunc_curve(out_curves, ca, (qaws_scalar)0, ta);
							offset_trunc_curve(out_curves, cb, tb, (qaws_scalar)1);
						}
						else
						{
							offset_trunc_curve(out_curves, ca, ta, (qaws_scalar)1);
							offset_trunc_curve(out_curves, cb, (qaws_scalar)0, tb);
						}
						any_fix = 1;
					}

					qaws_internal_free(pts_a);
					qaws_internal_free(pts_b);
					if (any_fix) break;
				}
			}
		}
	}

	*out_count = curve_count < curve_capacity ? curve_count : curve_capacity;
	return curve_count > 0 ? QAWS_STATUS_OK : QAWS_STATUS_INTERNAL_ERROR;
}

/* ========================================================================== */
/*  Arc-length reparameterization                                              */
/* ========================================================================== */

typedef struct qaws_arc_reparam_impl
{
	qaws_curve const* source;
	qaws_scalar* table_params;
	qaws_scalar* table_distances;
	unsigned int table_size;
	qaws_scalar total_arc_length;
} qaws_arc_reparam_impl;

/* ------------------------------------------------------------------ */
/*  Evaluation helpers                                                  */
/* ------------------------------------------------------------------ */

/* the source orders the chain rule below needs for the requested ones */
static unsigned int arc_source_flags(unsigned int eval_flags)
{
	unsigned int f = eval_flags | QAWS_EVAL_FLAG_POSITION;
	if (eval_flags & (QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2 | QAWS_EVAL_FLAG_D3))
		f |= QAWS_EVAL_FLAG_D1;
	if (eval_flags & (QAWS_EVAL_FLAG_D2 | QAWS_EVAL_FLAG_D3))
		f |= QAWS_EVAL_FLAG_D2;
	return f;
}

/* Position and derivatives with respect to the wrapper's parameter p = s / k, s the source's arc length (k = 1 for the arc-length
   curve), from the source's derivatives with respect to its own parameter t by the chain rule, v = |C'|:
     dC/ds = C'/v,  d2C/ds2 = (C'' v^2 - C' (C'.C''))/v^4,
     d3C/ds3 = C'''/v^3 - 3 (C'.C'') C''/v^5 - (|C''|^2 + C'.C''') C'/v^5 + 4 (C'.C'')^2 C'/v^7,
   order r times k^r. */
static void arc_rescale(qaws_eval_result_3d const* src, qaws_scalar k, unsigned int eval_flags, qaws_eval_result_3d* out)
{
	qaws_scalar const* a = &src->d1.x;
	qaws_scalar const* b = &src->d2.x;
	qaws_scalar const* c = &src->d3.x;
	qaws_scalar* o1 = &out->d1.x;
	qaws_scalar* o2 = &out->d2.x;
	qaws_scalar* o3 = &out->d3.x;
	qaws_scalar ab = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
	qaws_scalar ac = a[0] * c[0] + a[1] * c[1] + a[2] * c[2];
	qaws_scalar bb = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
	qaws_scalar v = (qaws_scalar)sqrt((double)(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])), v2, v3, v5, v7;
	int i;
	if (v < (qaws_scalar)1e-15)
		v = (qaws_scalar)1e-15;
	v2 = v * v;
	v3 = v2 * v;
	v5 = v3 * v2;
	v7 = v5 * v2;
	memset(out, 0, sizeof(*out));
	if (eval_flags & QAWS_EVAL_FLAG_POSITION)
	{
		out->position = src->position;
		out->valid_flags |= QAWS_EVAL_FLAG_POSITION;
	}
	for (i = 0; i < 3; i++)
	{
		if (eval_flags & QAWS_EVAL_FLAG_D1)
			o1[i] = a[i] * (k / v);
		if (eval_flags & QAWS_EVAL_FLAG_D2)
			o2[i] = (b[i] * v2 - a[i] * ab) / (v2 * v2) * (k * k);
		if (eval_flags & QAWS_EVAL_FLAG_D3)
			o3[i] = (c[i] / v3 - (qaws_scalar)3 * ab * b[i] / v5 - (bb + ac) * a[i] / v5 + (qaws_scalar)4 * ab * ab * a[i] / v7) * (k * k * k);
	}
	out->valid_flags |= eval_flags & (QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2 | QAWS_EVAL_FLAG_D3);
}

static qaws_vec3 arc_v3(qaws_vec2 p)
{
	qaws_vec3 r;
	r.x = p.x;
	r.y = p.y;
	r.z = (qaws_scalar)0;
	return r;
}

static qaws_vec2 arc_v2(qaws_vec3 p)
{
	qaws_vec2 r;
	r.x = p.x;
	r.y = p.y;
	return r;
}

static void arc_rescale_2d(qaws_eval_result_2d const* src, qaws_scalar k, unsigned int eval_flags, qaws_eval_result_2d* out)
{
	qaws_eval_result_3d s3, o3;
	memset(&s3, 0, sizeof(s3));
	s3.position = arc_v3(src->position);
	s3.d1 = arc_v3(src->d1);
	s3.d2 = arc_v3(src->d2);
	s3.d3 = arc_v3(src->d3);
	arc_rescale(&s3, k, eval_flags, &o3);
	memset(out, 0, sizeof(*out));
	out->position = arc_v2(o3.position);
	out->d1 = arc_v2(o3.d1);
	out->d2 = arc_v2(o3.d2);
	out->d3 = arc_v2(o3.d3);
	out->valid_flags = o3.valid_flags;
}

/* Derivatives with respect to the global parameter (the arc length), as every curve returns them */
static qaws_status reparam_eval_span_2d(
	qaws_curve const* curve, unsigned int span_index, qaws_scalar local_t,
	unsigned int eval_flags, qaws_eval_result_2d* out_result)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	qaws_scalar src_t;
	qaws_eval_result_2d src;
	qaws_status status;

	(void)span_index;
	src_t = qaws_internal_distance_to_parameter(
		impl->table_params, impl->table_distances,
		impl->table_size, local_t * impl->total_arc_length);
	status = qaws_curve_evaluate_2d(&src, impl->source, src_t, arc_source_flags(eval_flags));
	if (status != QAWS_STATUS_OK)
		return status;
	arc_rescale_2d(&src, (qaws_scalar)1, eval_flags, out_result);
	return QAWS_STATUS_OK;
}

static qaws_status reparam_eval_span_3d(
	qaws_curve const* curve, unsigned int span_index, qaws_scalar local_t,
	unsigned int eval_flags, qaws_eval_result_3d* out_result)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	qaws_scalar src_t;
	qaws_eval_result_3d src;
	qaws_status status;

	(void)span_index;
	src_t = qaws_internal_distance_to_parameter(
		impl->table_params, impl->table_distances,
		impl->table_size, local_t * impl->total_arc_length);
	status = qaws_curve_evaluate_3d(&src, impl->source, src_t, arc_source_flags(eval_flags));
	if (status != QAWS_STATUS_OK)
		return status;
	arc_rescale(&src, (qaws_scalar)1, eval_flags, out_result);
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------ */
/*  Destroy                                                            */
/* ------------------------------------------------------------------ */

static void reparam_destroy_impl(void* impl_ptr, qaws_allocator const* allocator)
{
	qaws_arc_reparam_impl* impl = (qaws_arc_reparam_impl*)impl_ptr;
	if (!impl) return;
	qaws_internal_dealloc(impl->table_params, allocator);
	qaws_internal_dealloc(impl->table_distances, allocator);
	qaws_internal_dealloc(impl, allocator);
}

/* ------------------------------------------------------------------ */
/*  Property queries                                                   */
/* ------------------------------------------------------------------ */

static int reparam_is_closed(qaws_curve const* curve)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	if (impl->source->vtable && impl->source->vtable->is_closed)
		return impl->source->vtable->is_closed(impl->source);
	return 0;
}

static int reparam_is_periodic(qaws_curve const* curve)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	if (impl->source->vtable && impl->source->vtable->is_periodic)
		return impl->source->vtable->is_periodic(impl->source);
	return 0;
}

static int reparam_is_rational(qaws_curve const* curve)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	if (impl->source->vtable && impl->source->vtable->is_rational)
		return impl->source->vtable->is_rational(impl->source);
	return 0;
}

static qaws_continuity reparam_get_continuity(qaws_curve const* curve)
{
	qaws_arc_reparam_impl const* impl =
		(qaws_arc_reparam_impl const*)curve->impl;
	if (impl->source->vtable && impl->source->vtable->get_continuity)
		return impl->source->vtable->get_continuity(impl->source);
	return QAWS_CONTINUITY_NONE;
}

/* ------------------------------------------------------------------ */
/*  Vtable                                                             */
/* ------------------------------------------------------------------ */

static qaws_curve_vtable const reparam_vtable = {
	reparam_eval_span_2d,
	reparam_eval_span_3d,
	reparam_destroy_impl,
	reparam_is_closed,
	reparam_is_periodic,
	reparam_is_rational,
	reparam_get_continuity,
	NULL /* diff */
};

/* ------------------------------------------------------------------ */
/*  Public API                                                         */
/* ------------------------------------------------------------------ */

qaws_status qaws_curve_reparameterize_arc_length(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	unsigned int table_resolution)
{
	qaws_allocator const* allocator = curve ? curve->allocator : NULL;   /* (the result lives in the source curve's allocator) */
	qaws_arc_reparam_impl* impl = NULL;
	qaws_curve* result = NULL;
	qaws_range range;
	qaws_status status;
	unsigned int tbl_size;

	if (!curve || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_curve = NULL;

	tbl_size = table_resolution > 0 ? table_resolution : 256;

	/* Allocate impl */
	impl = (qaws_arc_reparam_impl*)qaws_internal_alloc(sizeof(qaws_arc_reparam_impl), allocator);
	if (!impl)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	memset(impl, 0, sizeof(*impl));
	impl->source = curve;
	impl->table_size = tbl_size;

	impl->table_params = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);
	if (!impl->table_params) {
		qaws_internal_dealloc(impl, allocator);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	impl->table_distances = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);
	if (!impl->table_distances) {
		qaws_internal_dealloc(impl->table_params, allocator);
		qaws_internal_dealloc(impl, allocator);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Build arc-length table from the source curve */
	status = qaws_internal_build_arc_length_table(
		impl->table_params, impl->table_distances, curve, tbl_size);
	if (status != QAWS_STATUS_OK) {
		qaws_internal_dealloc(impl->table_distances, allocator);
		qaws_internal_dealloc(impl->table_params, allocator);
		qaws_internal_dealloc(impl, allocator);
		return status;
	}

	impl->total_arc_length = impl->table_distances[tbl_size - 1];

	/* Degenerate curve check */
	if (impl->total_arc_length <= (qaws_scalar)0) {
		qaws_internal_dealloc(impl->table_distances, allocator);
		qaws_internal_dealloc(impl->table_params, allocator);
		qaws_internal_dealloc(impl, allocator);
		return QAWS_STATUS_DEGENERATE_CURVE;
	}

	/* Allocate the wrapper curve: single span [0, total_arc_length] */
	range.min_value = (qaws_scalar)0;
	range.max_value = impl->total_arc_length;

	result = qaws_internal_curve_alloc_ex(
		QAWS_CURVE_KIND_REPARAMETERIZED,
		curve->dimension,
		curve->degree,
		1,    /* span_count */
		range,
		&reparam_vtable, allocator);
	if (!result) {
		qaws_internal_dealloc(impl->table_distances, allocator);
		qaws_internal_dealloc(impl->table_params, allocator);
		qaws_internal_dealloc(impl, allocator);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	result->span_boundaries[0] = (qaws_scalar)0;
	result->span_boundaries[1] = impl->total_arc_length;
	result->impl = impl;

	*out_curve = result;
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Curve length matching (#23)                                               */
/* ========================================================================== */

/* A length-match wrapper reuses the reparameterization machinery:
   it builds arc-length tables for both curves, then maps from
   curve_a's arc-length domain to curve_b's parameter domain. */

typedef struct qaws_length_match_impl
{
	qaws_curve const* source_b;
	qaws_scalar* table_params_a;
	qaws_scalar* table_distances_a;
	unsigned int table_size_a;
	qaws_scalar total_arc_length_a;
	qaws_scalar* table_params_b;
	qaws_scalar* table_distances_b;
	unsigned int table_size_b;
	qaws_scalar total_arc_length_b;
} qaws_length_match_impl;

/* B at the same fraction of its length as s of A's; derivatives with respect to s: B's arc-length derivatives times (L_B / L_A)^r */
static qaws_scalar lm_source_parameter(qaws_curve const* curve, qaws_scalar local_t, qaws_scalar* out_k)
{
	qaws_length_match_impl const* impl =
		(qaws_length_match_impl const*)curve->impl;
	qaws_scalar s, frac;

	/* s is in [0, total_arc_length_a] */
	s = curve->parameter_range.min_value +
		local_t * (curve->parameter_range.max_value - curve->parameter_range.min_value);
	frac = (impl->total_arc_length_a > QAWS_ZERO) ?
		(s / impl->total_arc_length_a) : QAWS_ZERO;
	*out_k = (impl->total_arc_length_a > QAWS_ZERO) ?
		impl->total_arc_length_b / impl->total_arc_length_a : QAWS_ZERO;
	return qaws_internal_distance_to_parameter(
		impl->table_params_b, impl->table_distances_b,
		impl->table_size_b, frac * impl->total_arc_length_b);
}

static qaws_status lm_eval_span_2d(
	qaws_curve const* curve, unsigned int span_index, qaws_scalar local_t,
	unsigned int eval_flags, qaws_eval_result_2d* out_result)
{
	qaws_length_match_impl const* impl =
		(qaws_length_match_impl const*)curve->impl;
	qaws_eval_result_2d src;
	qaws_scalar k, src_t;
	qaws_status status;

	(void)span_index;
	src_t = lm_source_parameter(curve, local_t, &k);
	status = qaws_curve_evaluate_2d(&src, impl->source_b, src_t, arc_source_flags(eval_flags));
	if (status != QAWS_STATUS_OK)
		return status;
	arc_rescale_2d(&src, k, eval_flags, out_result);
	return QAWS_STATUS_OK;
}

static qaws_status lm_eval_span_3d(
	qaws_curve const* curve, unsigned int span_index, qaws_scalar local_t,
	unsigned int eval_flags, qaws_eval_result_3d* out_result)
{
	qaws_length_match_impl const* impl =
		(qaws_length_match_impl const*)curve->impl;
	qaws_eval_result_3d src;
	qaws_scalar k, src_t;
	qaws_status status;

	(void)span_index;
	src_t = lm_source_parameter(curve, local_t, &k);
	status = qaws_curve_evaluate_3d(&src, impl->source_b, src_t, arc_source_flags(eval_flags));
	if (status != QAWS_STATUS_OK)
		return status;
	arc_rescale(&src, k, eval_flags, out_result);
	return QAWS_STATUS_OK;
}

static void lm_destroy_impl(void* impl_ptr, qaws_allocator const* allocator)
{
	qaws_length_match_impl* impl = (qaws_length_match_impl*)impl_ptr;
	if (!impl) return;
	qaws_internal_dealloc(impl->table_params_a, allocator);
	qaws_internal_dealloc(impl->table_distances_a, allocator);
	qaws_internal_dealloc(impl->table_params_b, allocator);
	qaws_internal_dealloc(impl->table_distances_b, allocator);
	qaws_internal_dealloc(impl, allocator);
}

static int lm_is_closed(qaws_curve const* curve)
{
	qaws_length_match_impl const* impl =
		(qaws_length_match_impl const*)curve->impl;
	if (impl->source_b->vtable && impl->source_b->vtable->is_closed)
		return impl->source_b->vtable->is_closed(impl->source_b);
	return 0;
}

static int lm_not(qaws_curve const* curve) { (void)curve; return 0; }
static qaws_continuity lm_cont(qaws_curve const* curve) { (void)curve; return QAWS_CONTINUITY_C2; }

static qaws_curve_vtable const lm_vtable = {
	lm_eval_span_2d,
	lm_eval_span_3d,
	lm_destroy_impl,
	lm_is_closed,
	lm_not, /* is_periodic */
	lm_not, /* is_rational */
	lm_cont,
	NULL /* diff */
};

int qaws_internal_reparam_source(
	qaws_curve const** out_source,
	qaws_scalar* out_source_t,
	qaws_curve const* curve,
	qaws_scalar t)
{
	qaws_scalar local_t;
	if (curve->vtable == &reparam_vtable)
	{
		qaws_arc_reparam_impl const* impl = (qaws_arc_reparam_impl const*)curve->impl;
		qaws_internal_find_span(&local_t, curve, t);
		*out_source = impl->source;
		*out_source_t = qaws_internal_distance_to_parameter(
			impl->table_params, impl->table_distances, impl->table_size,
			local_t * impl->total_arc_length);
		return 1;
	}
	if (curve->vtable == &lm_vtable)
	{
		qaws_length_match_impl const* impl = (qaws_length_match_impl const*)curve->impl;
		qaws_scalar s, frac;
		qaws_internal_find_span(&local_t, curve, t);
		s = curve->parameter_range.min_value +
			local_t * (curve->parameter_range.max_value - curve->parameter_range.min_value);
		frac = (impl->total_arc_length_a > QAWS_ZERO) ? (s / impl->total_arc_length_a) : QAWS_ZERO;
		*out_source = impl->source_b;
		*out_source_t = qaws_internal_distance_to_parameter(
			impl->table_params_b, impl->table_distances_b, impl->table_size_b,
			frac * impl->total_arc_length_b);
		return 1;
	}
	return 0;
}

qaws_status qaws_curve_match_arc_length(
	qaws_curve** out_curve,
	qaws_curve const* curve_a,
	qaws_curve const* curve_b,
	unsigned int table_resolution)
{
	qaws_allocator const* allocator = curve_b ? curve_b->allocator : NULL;   /* (the result lives in the source curve's allocator) */
	qaws_length_match_impl* impl = NULL;
	qaws_curve* result = NULL;
	qaws_range range;
	qaws_status status;
	unsigned int tbl_size;

	if (!curve_a || !curve_b || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_curve = NULL;
	tbl_size = table_resolution > 0 ? table_resolution : 256;

	impl = (qaws_length_match_impl*)qaws_internal_alloc(sizeof(qaws_length_match_impl), allocator);
	if (!impl) return QAWS_STATUS_ALLOCATION_FAILURE;
	memset(impl, 0, sizeof(*impl));

	impl->source_b = curve_b;
	impl->table_size_a = tbl_size;
	impl->table_size_b = tbl_size;

	/* Allocate tables */
	impl->table_params_a = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);
	impl->table_distances_a = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);
	impl->table_params_b = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);
	impl->table_distances_b = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)tbl_size), allocator);

	if (!impl->table_params_a || !impl->table_distances_a ||
		!impl->table_params_b || !impl->table_distances_b)
	{
		qaws_internal_dealloc(impl->table_params_a, allocator); qaws_internal_dealloc(impl->table_distances_a, allocator);
		qaws_internal_dealloc(impl->table_params_b, allocator); qaws_internal_dealloc(impl->table_distances_b, allocator);
		qaws_internal_dealloc(impl, allocator);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Build arc-length tables */
	status = qaws_internal_build_arc_length_table(
		impl->table_params_a, impl->table_distances_a, curve_a, tbl_size);
	if (status != QAWS_STATUS_OK) { lm_destroy_impl(impl, allocator); return status; }

	status = qaws_internal_build_arc_length_table(
		impl->table_params_b, impl->table_distances_b, curve_b, tbl_size);
	if (status != QAWS_STATUS_OK) { lm_destroy_impl(impl, allocator); return status; }

	impl->total_arc_length_a = impl->table_distances_a[tbl_size - 1];
	impl->total_arc_length_b = impl->table_distances_b[tbl_size - 1];

	if (impl->total_arc_length_a <= QAWS_ZERO || impl->total_arc_length_b <= QAWS_ZERO)
	{
		lm_destroy_impl(impl, allocator);
		return QAWS_STATUS_DEGENERATE_CURVE;
	}

	/* Create wrapper curve with parameter domain [0, arc_length_a] */
	range.min_value = QAWS_ZERO;
	range.max_value = impl->total_arc_length_a;

	result = qaws_internal_curve_alloc_ex(
		QAWS_CURVE_KIND_REPARAMETERIZED,
		curve_b->dimension,
		curve_b->degree,
		1, range, &lm_vtable, allocator);
	if (!result) { lm_destroy_impl(impl, allocator); return QAWS_STATUS_ALLOCATION_FAILURE; }

	result->span_boundaries[0] = QAWS_ZERO;
	result->span_boundaries[1] = impl->total_arc_length_a;
	result->impl = impl;

	*out_curve = result;
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  3D curve offsetting (#21)                                                 */
/* ========================================================================== */

qaws_status qaws_curve_offset_3d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_surface const* surface,
	qaws_vec3 const* direction,
	unsigned int sample_count,
	qaws_scalar distance,
	int direction_mode)
{
	unsigned int n_samples;
	qaws_scalar* params = NULL;
	qaws_scalar* coords = NULL;
	qaws_range range;
	unsigned int i;
	unsigned int dim = 3;
	unsigned int n_cp;
	qaws_status status;

	if (!curve || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_3D)
		return QAWS_STATUS_INVALID_DIMENSION;
	if (direction_mode == 0 && !direction)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (direction_mode == 2 && !surface)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_curve = NULL;
	n_samples = sample_count > 0 ? sample_count : 256;
	range = qaws_curve_get_parameter_range(curve);

	params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n_samples));
	coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)n_samples, dim));
	if (!params || !coords) { qaws_internal_free(params); qaws_internal_free(coords); return QAWS_STATUS_ALLOCATION_FAILURE; }

	for (i = 0; i < n_samples; i++)
	{
		qaws_scalar t = range.min_value + (range.max_value - range.min_value) *
			(qaws_scalar)i / (qaws_scalar)(n_samples - 1);
		qaws_eval_result_3d er;
		qaws_vec3 offset_dir;
		qaws_scalar dir_len;

		memset(&er, 0, sizeof(er));
		status = qaws_curve_evaluate_3d(&er, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
		if (status != QAWS_STATUS_OK) { qaws_internal_free(params); qaws_internal_free(coords); return status; }

		params[i] = t;

		if (direction_mode == 0)
		{
			/* Constant direction */
			offset_dir = *direction;
		}
		else if (direction_mode == 1)
		{
			/* Frenet normal */
			qaws_vec3 T_vec, N_vec, B_vec;
			status = qaws_curve_compute_frenet_frame_3d(&T_vec, &N_vec, &B_vec, curve, t);
			if (status != QAWS_STATUS_OK)
			{
				/* Fallback: use a perpendicular to the tangent */
				qaws_scalar tx = er.d1.x, ty = er.d1.y, tz = er.d1.z;
				if (QAWS_FABS(tx) < QAWS_FABS(tz))
				{ offset_dir.x = QAWS_ZERO; offset_dir.y = -tz; offset_dir.z = ty; }
				else
				{ offset_dir.x = -ty; offset_dir.y = tx; offset_dir.z = QAWS_ZERO; }
			}
			else
			{
				offset_dir = N_vec;
			}
		}
		else /* direction_mode == 2 */
		{
			/* Surface normal at closest point */
			qaws_scalar su, sv;
			qaws_vec3 closest;
			qaws_surface_eval_result sr;

			status = qaws_surface_find_closest_point(&su, &sv, &closest, surface, er.position);
			if (status != QAWS_STATUS_OK) { qaws_internal_free(params); qaws_internal_free(coords); return status; }

			memset(&sr, 0, sizeof(sr));
			qaws_surface_evaluate(&sr, surface, su, sv, QAWS_SURFACE_EVAL_NORMAL);
			offset_dir = sr.normal;
		}

		/* Normalize direction */
		dir_len = QAWS_SQRT(offset_dir.x * offset_dir.x +
			offset_dir.y * offset_dir.y + offset_dir.z * offset_dir.z);
		if (dir_len > QAWS_LITERAL(1e-12))
		{
			offset_dir.x /= dir_len;
			offset_dir.y /= dir_len;
			offset_dir.z /= dir_len;
		}

		coords[i * dim + 0] = er.position.x + distance * offset_dir.x;
		coords[i * dim + 1] = er.position.y + distance * offset_dir.y;
		coords[i * dim + 2] = er.position.z + distance * offset_dir.z;
	}

	/* Fit a B-spline through the offset samples */
	n_cp = n_samples / 4;
	if (n_cp < 8) n_cp = 8;
	if (n_cp > n_samples) n_cp = n_samples;

	status = qaws_internal_fit_bspline_ex(out_curve, 
		params, coords,
		QAWS_DIMENSION_3D, n_samples,
		n_cp, 3,
		curve->allocator);

	qaws_internal_free(params);
	qaws_internal_free(coords);
	return status;
}

/* ========================================================================== */
/*  Approximate curve merging (#22)                                           */
/* ========================================================================== */

qaws_status qaws_curve_merge_chain(
	qaws_curve** out_curves,
	unsigned int* out_count,
	qaws_curve const* const* curves,
	unsigned int curve_count,
	unsigned int curve_capacity,
	unsigned int target_degree,
	qaws_scalar tolerance)
{
	unsigned int degree;
	qaws_dimension dim;
	unsigned int total_samples = 0;
	unsigned int samples_per_curve;
	qaws_scalar* params = NULL;
	qaws_scalar* coords = NULL;
	unsigned int dim_count;
	unsigned int ci, si, idx;
	qaws_scalar param_offset;
	unsigned int n_cp;
	qaws_status status;
	qaws_curve* merged = NULL;
	qaws_scalar max_err;

	if (!curves || curve_count == 0 || !out_curves || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (curve_capacity == 0)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_count = 0;
	degree = target_degree > 0 ? target_degree : 3;
	dim = qaws_curve_get_dimension(curves[0]);
	dim_count = (unsigned int)dim;

	/* Sample all curves densely */
	samples_per_curve = 64;
	total_samples = samples_per_curve * curve_count;

	params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)total_samples));
	coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)total_samples, dim_count));
	if (!params || !coords) { qaws_internal_free(params); qaws_internal_free(coords); return QAWS_STATUS_ALLOCATION_FAILURE; }

	idx = 0;
	param_offset = QAWS_ZERO;
	for (ci = 0; ci < curve_count; ci++)
	{
		qaws_range range = qaws_curve_get_parameter_range(curves[ci]);
		qaws_scalar range_len = range.max_value - range.min_value;

		for (si = 0; si < samples_per_curve; si++)
		{
			qaws_scalar frac = (qaws_scalar)si / (qaws_scalar)(samples_per_curve - 1);
			qaws_scalar t = range.min_value + frac * range_len;

			params[idx] = param_offset + frac * range_len;

			if (dim == QAWS_DIMENSION_3D)
			{
				qaws_eval_result_3d er;
				memset(&er, 0, sizeof(er));
				qaws_curve_evaluate_3d(&er, curves[ci], t, QAWS_EVAL_FLAG_POSITION);
				coords[idx * dim_count + 0] = er.position.x;
				coords[idx * dim_count + 1] = er.position.y;
				coords[idx * dim_count + 2] = er.position.z;
			}
			else
			{
				qaws_eval_result_2d er;
				memset(&er, 0, sizeof(er));
				qaws_curve_evaluate_2d(&er, curves[ci], t, QAWS_EVAL_FLAG_POSITION);
				coords[idx * dim_count + 0] = er.position.x;
				coords[idx * dim_count + 1] = er.position.y;
			}
			idx++;
		}
		param_offset += range_len;
	}

	/* Fit a single B-spline through all samples */
	n_cp = total_samples / 4;
	if (n_cp < degree + 1) n_cp = degree + 1;
	if (n_cp > total_samples) n_cp = total_samples;

	status = qaws_internal_fit_bspline_ex(&merged, params, coords, dim, total_samples,
		n_cp, degree, curves[0]->allocator);

	if (status != QAWS_STATUS_OK) { qaws_internal_free(params); qaws_internal_free(coords); return status; }

	/* Check maximum deviation */
	max_err = QAWS_ZERO;
	for (idx = 0; idx < total_samples; idx++)
	{
		qaws_scalar err;
		if (dim == QAWS_DIMENSION_3D)
		{
			qaws_eval_result_3d er;
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_3d(&er, merged, params[idx], QAWS_EVAL_FLAG_POSITION);
			err = QAWS_SQRT(
				(er.position.x - coords[idx * dim_count + 0]) * (er.position.x - coords[idx * dim_count + 0]) +
				(er.position.y - coords[idx * dim_count + 1]) * (er.position.y - coords[idx * dim_count + 1]) +
				(er.position.z - coords[idx * dim_count + 2]) * (er.position.z - coords[idx * dim_count + 2]));
		}
		else
		{
			qaws_eval_result_2d er;
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_2d(&er, merged, params[idx], QAWS_EVAL_FLAG_POSITION);
			err = QAWS_SQRT(
				(er.position.x - coords[idx * dim_count + 0]) * (er.position.x - coords[idx * dim_count + 0]) +
				(er.position.y - coords[idx * dim_count + 1]) * (er.position.y - coords[idx * dim_count + 1]));
		}
		if (err > max_err) max_err = err;
	}

	/* If tolerance exceeded and we have room, try with more control points */
	if (tolerance > QAWS_ZERO && max_err > tolerance && n_cp < total_samples)
	{
		qaws_curve_destroy(merged);
		merged = NULL;
		n_cp = total_samples / 2;
		if (n_cp < degree + 1) n_cp = degree + 1;
		status = qaws_internal_fit_bspline_ex(&merged, params, coords, dim, total_samples,
			n_cp, degree, curves[0]->allocator);
		if (status != QAWS_STATUS_OK)
		{
			qaws_internal_free(params); qaws_internal_free(coords);
			return status;
		}
	}

	qaws_internal_free(params);
	qaws_internal_free(coords);

	out_curves[0] = merged;
	*out_count = 1;
	return QAWS_STATUS_OK;
}

/* ========================================================================== */
/*  Fillet and chamfer on 2D curves (#25)                                     */
/* ========================================================================== */

/* Helper: compute the angle between two 2D vectors */
static qaws_scalar vec2_angle(qaws_vec2 a, qaws_vec2 b)
{
	qaws_scalar dot = a.x * b.x + a.y * b.y;
	qaws_scalar cross = a.x * b.y - a.y * b.x;
	return QAWS_ATAN2(cross, dot);
}

qaws_status qaws_curve_fillet_2d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar radius)
{
	qaws_curve_kind kind;
	unsigned int seg_count, total_segs;
	unsigned int seg_i, ji;
	qaws_curve** new_segments = NULL;
	unsigned int new_count = 0;
	qaws_composite_desc cdesc;
	qaws_status status = QAWS_STATUS_OK;

	/* Per-junction precomputed data */
	qaws_scalar* j_setback = NULL;
	qaws_scalar* j_angle = NULL;
	qaws_vec2* j_corner = NULL;
	qaws_vec2* j_tan_out = NULL;
	qaws_vec2* j_tan_in = NULL;
	qaws_scalar* j_d_out = NULL;
	qaws_scalar* j_d_in = NULL;
	int* j_active = NULL;
	unsigned int n_junctions;

	if (!curve || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (radius <= QAWS_ZERO)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;

	*out_curve = NULL;
	kind = qaws_curve_get_kind(curve);

	/* For non-composite curves, just clone */
	if (kind != QAWS_CURVE_KIND_COMPOSITE)
	{
		qaws_range range = qaws_curve_get_parameter_range(curve);
		unsigned int n_samp = 64;
		qaws_scalar* params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n_samp));
		qaws_scalar* coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)n_samp, 2));
		unsigned int i;

		if (!params || !coords) { qaws_internal_free(params); qaws_internal_free(coords); return QAWS_STATUS_ALLOCATION_FAILURE; }

		for (i = 0; i < n_samp; i++)
		{
			qaws_eval_result_2d er;
			qaws_scalar t = range.min_value + (range.max_value - range.min_value) *
				(qaws_scalar)i / (qaws_scalar)(n_samp - 1);
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_2d(&er, curve, t, QAWS_EVAL_FLAG_POSITION);
			params[i] = t;
			coords[i * 2] = er.position.x;
			coords[i * 2 + 1] = er.position.y;
		}
		status = qaws_internal_fit_bspline_ex(out_curve, params, coords, QAWS_DIMENSION_2D, n_samp, 16, 3, curve->allocator);
		qaws_internal_free(params); qaws_internal_free(coords);
		return status;
	}

	/* Composite curve: two-pass approach */
	seg_count = qaws_curve_get_span_count(curve);
	n_junctions = (seg_count > 1) ? seg_count - 1 : 0;

	/* ---- Pass 1: precompute junction geometry ---- */
	if (n_junctions > 0)
	{
		j_setback = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_angle   = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_corner  = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_tan_out = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_tan_in  = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_d_out   = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_d_in    = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_active  = (int*)qaws_internal_zalloc((size_t)n_junctions, sizeof(int));
		if (!j_setback || !j_angle || !j_corner || !j_tan_out || !j_tan_in
			|| !j_d_out || !j_d_in || !j_active)
		{
			qaws_internal_free(j_setback); qaws_internal_free(j_angle); qaws_internal_free(j_corner);
			qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}

		for (ji = 0; ji < n_junctions; ji++)
		{
			qaws_eval_result_2d er_end, er_start, er_corner;
			qaws_scalar t_junc = (qaws_scalar)(ji + 1);
			qaws_scalar half_angle;

			memset(&er_end, 0, sizeof(er_end));
			memset(&er_start, 0, sizeof(er_start));
			memset(&er_corner, 0, sizeof(er_corner));
			qaws_curve_evaluate_2d(&er_end, curve, t_junc - QAWS_LITERAL(1e-6), QAWS_EVAL_FLAG_D1);
			qaws_curve_evaluate_2d(&er_start, curve, t_junc + QAWS_LITERAL(1e-6), QAWS_EVAL_FLAG_D1);
			qaws_curve_evaluate_2d(&er_corner, curve, t_junc, QAWS_EVAL_FLAG_POSITION);

			j_tan_out[ji] = er_end.d1;
			j_tan_in[ji] = er_start.d1;
			j_corner[ji] = er_corner.position;
			j_angle[ji] = vec2_angle(er_end.d1, er_start.d1);

			j_d_out[ji] = QAWS_SQRT(j_tan_out[ji].x * j_tan_out[ji].x + j_tan_out[ji].y * j_tan_out[ji].y);
			j_d_in[ji] = QAWS_SQRT(j_tan_in[ji].x * j_tan_in[ji].x + j_tan_in[ji].y * j_tan_in[ji].y);

			if (QAWS_FABS(j_angle[ji]) > QAWS_LITERAL(0.087)
				&& j_d_out[ji] > QAWS_LITERAL(1e-12)
				&& j_d_in[ji] > QAWS_LITERAL(1e-12))
			{
				half_angle = QAWS_FABS(j_angle[ji]) * QAWS_LITERAL(0.5);
				if (QAWS_FABS(QAWS_SIN(half_angle)) > QAWS_LITERAL(1e-10))
				{
					j_setback[ji] = radius / QAWS_FABS(QAWS_SIN(half_angle))
						* QAWS_FABS(QAWS_COS(half_angle));
					j_active[ji] = 1;
				}
			}
		}
	}

	/* ---- Pass 2: build trimmed segments and insert arcs ---- */
	total_segs = seg_count * 3;
	new_segments = (qaws_curve**)qaws_internal_zalloc((size_t)total_segs, sizeof(qaws_curve*));
	if (!new_segments || seg_count > 0xFFFFFFFFu / 3) { status = QAWS_STATUS_ALLOCATION_FAILURE; goto cleanup_fillet; }

	for (seg_i = 0; seg_i < seg_count; seg_i++)
	{
		qaws_scalar t_lo = (qaws_scalar)seg_i;
		qaws_scalar t_hi = (qaws_scalar)(seg_i + 1);
		qaws_scalar seg_span = t_hi - t_lo;
		unsigned int n_samp = 32;
		unsigned int si;
		qaws_scalar* samp_params;
		qaws_scalar* samp_coords;

		/* Estimate segment arc length from endpoints */
		{
			qaws_eval_result_2d er_lo, er_hi;
			qaws_scalar seg_len, trim_lo, trim_hi;

			memset(&er_lo, 0, sizeof(er_lo));
			memset(&er_hi, 0, sizeof(er_hi));
			qaws_curve_evaluate_2d(&er_lo, curve, t_lo, QAWS_EVAL_FLAG_POSITION);
			qaws_curve_evaluate_2d(&er_hi, curve, t_hi, QAWS_EVAL_FLAG_POSITION);
			seg_len = QAWS_SQRT(
				(er_hi.position.x - er_lo.position.x) * (er_hi.position.x - er_lo.position.x) +
				(er_hi.position.y - er_lo.position.y) * (er_hi.position.y - er_lo.position.y));
			if (seg_len < QAWS_LITERAL(1e-12)) seg_len = QAWS_LITERAL(1e-12);

			/* Trim from start (previous junction) */
			trim_lo = QAWS_ZERO;
			if (seg_i > 0 && j_active[seg_i - 1])
				trim_lo = j_setback[seg_i - 1] / seg_len * seg_span;

			/* Trim from end (next junction) */
			trim_hi = QAWS_ZERO;
			if (seg_i + 1 < seg_count && j_active[seg_i])
				trim_hi = j_setback[seg_i] / seg_len * seg_span;

			/* Clamp trims so they don't overlap */
			if (trim_lo + trim_hi > seg_span * QAWS_LITERAL(0.9))
			{
				qaws_scalar scale = seg_span * QAWS_LITERAL(0.9) / (trim_lo + trim_hi);
				trim_lo *= scale;
				trim_hi *= scale;
			}

			t_lo += trim_lo;
			t_hi -= trim_hi;
		}

		/* Sample trimmed segment as B-spline copy */
		samp_params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n_samp));
		samp_coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)n_samp, 2));
		if (!samp_params || !samp_coords)
		{
			qaws_internal_free(samp_params); qaws_internal_free(samp_coords);
			goto cleanup_fillet;
		}

		for (si = 0; si < n_samp; si++)
		{
			qaws_eval_result_2d er;
			qaws_scalar t = t_lo + (t_hi - t_lo) * (qaws_scalar)si / (qaws_scalar)(n_samp - 1);
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_2d(&er, curve, t, QAWS_EVAL_FLAG_POSITION);
			samp_params[si] = (qaws_scalar)si / (qaws_scalar)(n_samp - 1);
			samp_coords[si * 2] = er.position.x;
			samp_coords[si * 2 + 1] = er.position.y;
		}

		{
			qaws_curve* seg_copy = NULL;
			status = qaws_internal_fit_bspline_ex(&seg_copy, samp_params, samp_coords, QAWS_DIMENSION_2D, n_samp, 10, 3, curve->allocator);
			qaws_internal_free(samp_params); qaws_internal_free(samp_coords);
			if (status != QAWS_STATUS_OK) goto cleanup_fillet;
			if (new_count >= total_segs) { qaws_curve_destroy(seg_copy); goto cleanup_fillet; }
			new_segments[new_count++] = seg_copy;
		}

		/* Insert fillet arc at this segment's end junction */
		if (seg_i < n_junctions && j_active[seg_i])
		{
			qaws_vec2 n_out, n_in, fillet_center;
			qaws_arc_segment arc_seg;
			qaws_arc_desc arc_desc;
			qaws_curve* arc_curve = NULL;
			qaws_scalar sign, half_angle;

			half_angle = QAWS_FABS(j_angle[seg_i]) * QAWS_LITERAL(0.5);
			n_out.x = -j_tan_out[seg_i].y / j_d_out[seg_i];
			n_out.y =  j_tan_out[seg_i].x / j_d_out[seg_i];
			n_in.x = -j_tan_in[seg_i].y / j_d_in[seg_i];
			n_in.y =  j_tan_in[seg_i].x / j_d_in[seg_i];

			sign = (j_angle[seg_i] > QAWS_ZERO) ? QAWS_ONE : -QAWS_ONE;
			{
				qaws_scalar bx = n_out.x + n_in.x;
				qaws_scalar by = n_out.y + n_in.y;
				qaws_scalar blen = QAWS_SQRT(bx * bx + by * by);
				qaws_scalar offset;
				if (blen < QAWS_LITERAL(1e-12)) blen = QAWS_LITERAL(1e-12);
				offset = radius / QAWS_FABS(QAWS_SIN(half_angle));
				fillet_center.x = j_corner[seg_i].x + sign * offset * bx / blen;
				fillet_center.y = j_corner[seg_i].y + sign * offset * by / blen;
			}

			memset(&arc_seg, 0, sizeof(arc_seg));
			arc_seg.center[0] = fillet_center.x;
			arc_seg.center[1] = fillet_center.y;
			arc_seg.radius = radius;

			{
				qaws_vec2 p_start, p_end;
				p_start.x = j_corner[seg_i].x - j_setback[seg_i] * j_tan_out[seg_i].x / j_d_out[seg_i];
				p_start.y = j_corner[seg_i].y - j_setback[seg_i] * j_tan_out[seg_i].y / j_d_out[seg_i];
				p_end.x = j_corner[seg_i].x + j_setback[seg_i] * j_tan_in[seg_i].x / j_d_in[seg_i];
				p_end.y = j_corner[seg_i].y + j_setback[seg_i] * j_tan_in[seg_i].y / j_d_in[seg_i];

				arc_seg.angle_start = QAWS_ATAN2(
					p_start.y - fillet_center.y, p_start.x - fillet_center.x);
				arc_seg.angle_end = QAWS_ATAN2(
					p_end.y - fillet_center.y, p_end.x - fillet_center.x);
			}

			memset(&arc_desc, 0, sizeof(arc_desc));
			arc_desc.dimension = QAWS_DIMENSION_2D;
			arc_desc.segments = &arc_seg;
			arc_desc.segment_count = 1;

			status = qaws_curve_create_arc_ex(&arc_curve, &arc_desc, curve->allocator);
			if (status == QAWS_STATUS_OK && arc_curve && new_count < total_segs)
				new_segments[new_count++] = arc_curve;
		}
	}

	if (new_count == 0)
	{
		qaws_internal_free(new_segments);
		status = QAWS_STATUS_DEGENERATE_CURVE;
		goto cleanup_fillet;
	}

	/* Create composite from all segments */
	memset(&cdesc, 0, sizeof(cdesc));
	cdesc.dimension = QAWS_DIMENSION_2D;
	cdesc.segments = new_segments;
	cdesc.segment_count = new_count;
	status = qaws_curve_create_composite_ex(out_curve, &cdesc, curve->allocator);

	if (status != QAWS_STATUS_OK)
		goto cleanup_fillet;

	qaws_internal_free(new_segments);
	qaws_internal_free(j_setback); qaws_internal_free(j_angle); qaws_internal_free(j_corner);
	qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
	return QAWS_STATUS_OK;

cleanup_fillet:
	{
		unsigned int fi;
		for (fi = 0; fi < new_count; fi++)
			qaws_curve_destroy(new_segments[fi]);
		qaws_internal_free(new_segments);
	}
	qaws_internal_free(j_setback); qaws_internal_free(j_angle); qaws_internal_free(j_corner);
	qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
	return status;
}

qaws_status qaws_curve_chamfer_2d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar distance)
{
	qaws_curve_kind kind;
	unsigned int seg_count, total_segs;
	unsigned int seg_i, ji;
	qaws_curve** new_segments = NULL;
	unsigned int new_count = 0;
	qaws_composite_desc cdesc;
	qaws_status status = QAWS_STATUS_OK;

	/* Per-junction precomputed data */
	qaws_scalar* j_angle = NULL;
	qaws_vec2* j_corner = NULL;
	qaws_vec2* j_tan_out = NULL;
	qaws_vec2* j_tan_in = NULL;
	qaws_scalar* j_d_out = NULL;
	qaws_scalar* j_d_in = NULL;
	int* j_active = NULL;
	unsigned int n_junctions;

	if (!curve || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (distance <= QAWS_ZERO)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;

	*out_curve = NULL;
	kind = qaws_curve_get_kind(curve);

	if (kind != QAWS_CURVE_KIND_COMPOSITE)
	{
		/* Non-composite: just copy */
		qaws_range range = qaws_curve_get_parameter_range(curve);
		unsigned int n_samp = 64;
		qaws_scalar* params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n_samp));
		qaws_scalar* coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)n_samp, 2));
		unsigned int i;

		if (!params || !coords) { qaws_internal_free(params); qaws_internal_free(coords); return QAWS_STATUS_ALLOCATION_FAILURE; }

		for (i = 0; i < n_samp; i++)
		{
			qaws_eval_result_2d er;
			qaws_scalar t = range.min_value + (range.max_value - range.min_value) *
				(qaws_scalar)i / (qaws_scalar)(n_samp - 1);
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_2d(&er, curve, t, QAWS_EVAL_FLAG_POSITION);
			params[i] = t;
			coords[i * 2] = er.position.x;
			coords[i * 2 + 1] = er.position.y;
		}
		status = qaws_internal_fit_bspline_ex(out_curve, params, coords, QAWS_DIMENSION_2D, n_samp, 16, 3, curve->allocator);
		qaws_internal_free(params); qaws_internal_free(coords);
		return status;
	}

	/* Composite curve: two-pass approach */
	seg_count = qaws_curve_get_span_count(curve);
	n_junctions = (seg_count > 1) ? seg_count - 1 : 0;

	/* ---- Pass 1: precompute junction geometry ---- */
	if (n_junctions > 0)
	{
		j_angle   = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_corner  = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_tan_out = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_tan_in  = (qaws_vec2*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_vec2));
		j_d_out   = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_d_in    = (qaws_scalar*)qaws_internal_zalloc((size_t)n_junctions, sizeof(qaws_scalar));
		j_active  = (int*)qaws_internal_zalloc((size_t)n_junctions, sizeof(int));
		if (!j_angle || !j_corner || !j_tan_out || !j_tan_in
			|| !j_d_out || !j_d_in || !j_active)
		{
			qaws_internal_free(j_angle); qaws_internal_free(j_corner);
			qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}

		for (ji = 0; ji < n_junctions; ji++)
		{
			qaws_eval_result_2d er_end, er_start, er_corner;
			qaws_scalar t_junc = (qaws_scalar)(ji + 1);

			memset(&er_end, 0, sizeof(er_end));
			memset(&er_start, 0, sizeof(er_start));
			memset(&er_corner, 0, sizeof(er_corner));
			qaws_curve_evaluate_2d(&er_end, curve, t_junc - QAWS_LITERAL(1e-6), QAWS_EVAL_FLAG_D1);
			qaws_curve_evaluate_2d(&er_start, curve, t_junc + QAWS_LITERAL(1e-6), QAWS_EVAL_FLAG_D1);
			qaws_curve_evaluate_2d(&er_corner, curve, t_junc, QAWS_EVAL_FLAG_POSITION);

			j_tan_out[ji] = er_end.d1;
			j_tan_in[ji] = er_start.d1;
			j_corner[ji] = er_corner.position;
			j_angle[ji] = vec2_angle(er_end.d1, er_start.d1);

			j_d_out[ji] = QAWS_SQRT(j_tan_out[ji].x * j_tan_out[ji].x + j_tan_out[ji].y * j_tan_out[ji].y);
			j_d_in[ji] = QAWS_SQRT(j_tan_in[ji].x * j_tan_in[ji].x + j_tan_in[ji].y * j_tan_in[ji].y);

			if (QAWS_FABS(j_angle[ji]) > QAWS_LITERAL(0.087)
				&& j_d_out[ji] > QAWS_LITERAL(1e-12)
				&& j_d_in[ji] > QAWS_LITERAL(1e-12))
			{
				j_active[ji] = 1;
			}
		}
	}

	/* ---- Pass 2: build trimmed segments and insert chamfer lines ---- */
	total_segs = seg_count * 2;
	new_segments = (qaws_curve**)qaws_internal_zalloc((size_t)total_segs, sizeof(qaws_curve*));
	if (!new_segments || seg_count > 0xFFFFFFFFu / 2) { status = QAWS_STATUS_ALLOCATION_FAILURE; goto cleanup_chamfer; }

	for (seg_i = 0; seg_i < seg_count; seg_i++)
	{
		qaws_scalar t_lo = (qaws_scalar)seg_i;
		qaws_scalar t_hi = (qaws_scalar)(seg_i + 1);
		qaws_scalar seg_span = t_hi - t_lo;
		unsigned int n_samp = 32;
		unsigned int si;
		qaws_scalar* samp_params;
		qaws_scalar* samp_coords;

		/* Trim segment parameter range based on chamfer distance */
		{
			qaws_eval_result_2d er_lo, er_hi;
			qaws_scalar seg_len, trim_lo, trim_hi;

			memset(&er_lo, 0, sizeof(er_lo));
			memset(&er_hi, 0, sizeof(er_hi));
			qaws_curve_evaluate_2d(&er_lo, curve, t_lo, QAWS_EVAL_FLAG_POSITION);
			qaws_curve_evaluate_2d(&er_hi, curve, t_hi, QAWS_EVAL_FLAG_POSITION);
			seg_len = QAWS_SQRT(
				(er_hi.position.x - er_lo.position.x) * (er_hi.position.x - er_lo.position.x) +
				(er_hi.position.y - er_lo.position.y) * (er_hi.position.y - er_lo.position.y));
			if (seg_len < QAWS_LITERAL(1e-12)) seg_len = QAWS_LITERAL(1e-12);

			trim_lo = QAWS_ZERO;
			if (seg_i > 0 && j_active[seg_i - 1])
				trim_lo = distance / seg_len * seg_span;

			trim_hi = QAWS_ZERO;
			if (seg_i + 1 < seg_count && j_active[seg_i])
				trim_hi = distance / seg_len * seg_span;

			if (trim_lo + trim_hi > seg_span * QAWS_LITERAL(0.9))
			{
				qaws_scalar scale = seg_span * QAWS_LITERAL(0.9) / (trim_lo + trim_hi);
				trim_lo *= scale;
				trim_hi *= scale;
			}

			t_lo += trim_lo;
			t_hi -= trim_hi;
		}

		/* Copy trimmed segment as B-spline */
		samp_params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n_samp));
		samp_coords = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), (size_t)n_samp, 2));
		if (!samp_params || !samp_coords)
		{
			qaws_internal_free(samp_params); qaws_internal_free(samp_coords);
			goto cleanup_chamfer;
		}

		for (si = 0; si < n_samp; si++)
		{
			qaws_eval_result_2d er;
			qaws_scalar t = t_lo + (t_hi - t_lo) * (qaws_scalar)si / (qaws_scalar)(n_samp - 1);
			memset(&er, 0, sizeof(er));
			qaws_curve_evaluate_2d(&er, curve, t, QAWS_EVAL_FLAG_POSITION);
			samp_params[si] = (qaws_scalar)si / (qaws_scalar)(n_samp - 1);
			samp_coords[si * 2] = er.position.x;
			samp_coords[si * 2 + 1] = er.position.y;
		}

		{
			qaws_curve* seg_copy = NULL;
			status = qaws_internal_fit_bspline_ex(&seg_copy, samp_params, samp_coords, QAWS_DIMENSION_2D, n_samp, 10, 3, curve->allocator);
			qaws_internal_free(samp_params); qaws_internal_free(samp_coords);
			if (status != QAWS_STATUS_OK) goto cleanup_chamfer;
			if (new_count >= total_segs) { qaws_curve_destroy(seg_copy); goto cleanup_chamfer; }
			new_segments[new_count++] = seg_copy;
		}

		/* Insert chamfer line at junction */
		if (seg_i < n_junctions && j_active[seg_i])
		{
			qaws_vec2 p0, p1;
			qaws_scalar pts[4];
			qaws_bezier_desc bdesc;
			qaws_curve* line = NULL;

			p0.x = j_corner[seg_i].x - distance * j_tan_out[seg_i].x / j_d_out[seg_i];
			p0.y = j_corner[seg_i].y - distance * j_tan_out[seg_i].y / j_d_out[seg_i];
			p1.x = j_corner[seg_i].x + distance * j_tan_in[seg_i].x / j_d_in[seg_i];
			p1.y = j_corner[seg_i].y + distance * j_tan_in[seg_i].y / j_d_in[seg_i];

			pts[0] = p0.x; pts[1] = p0.y;
			pts[2] = p1.x; pts[3] = p1.y;

			memset(&bdesc, 0, sizeof(bdesc));
			bdesc.dimension = QAWS_DIMENSION_2D;
			bdesc.degree = 1;
			bdesc.control_points = pts;
			bdesc.control_point_count = 2;

			status = qaws_curve_create_bezier_ex(&line, &bdesc, curve->allocator);
			if (status == QAWS_STATUS_OK && line && new_count < total_segs)
				new_segments[new_count++] = line;
		}
	}

	if (new_count == 0)
	{
		qaws_internal_free(new_segments);
		status = QAWS_STATUS_DEGENERATE_CURVE;
		goto cleanup_chamfer;
	}

	memset(&cdesc, 0, sizeof(cdesc));
	cdesc.dimension = QAWS_DIMENSION_2D;
	cdesc.segments = new_segments;
	cdesc.segment_count = new_count;
	status = qaws_curve_create_composite_ex(out_curve, &cdesc, curve->allocator);

	if (status != QAWS_STATUS_OK)
		goto cleanup_chamfer;

	qaws_internal_free(new_segments);
	qaws_internal_free(j_angle); qaws_internal_free(j_corner);
	qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
	return QAWS_STATUS_OK;

cleanup_chamfer:
	{
		unsigned int fi;
		for (fi = 0; fi < new_count; fi++)
			qaws_curve_destroy(new_segments[fi]);
		qaws_internal_free(new_segments);
	}
	qaws_internal_free(j_angle); qaws_internal_free(j_corner);
	qaws_internal_free(j_tan_out); qaws_internal_free(j_tan_in); qaws_internal_free(j_d_out); qaws_internal_free(j_d_in); qaws_internal_free(j_active);
	return status;
}


/* ------------------------------------------------------------------------ */
/*  Blend and tween curves                                                   */
/* ------------------------------------------------------------------------ */

/* position and derivatives up to k at t, d components each, into D[j][0..d); 0 when one asked is missing */
static int op_derivs(double D[4][3], qaws_curve const* c, qaws_scalar t, unsigned int k, unsigned int d)
{
	unsigned int f = QAWS_EVAL_FLAG_POSITION | (k >= 1 ? QAWS_EVAL_FLAG_D1 : 0) | (k >= 2 ? QAWS_EVAL_FLAG_D2 : 0) | (k >= 3 ? QAWS_EVAL_FLAG_D3 : 0);
	unsigned int i;
	if (d == 2)
	{
		qaws_eval_result_2d e;
		qaws_vec2 const* v[4];
		if (qaws_curve_evaluate_2d(&e, c, t, f) != QAWS_STATUS_OK || (e.valid_flags & f) != f)
			return 0;
		v[0] = &e.position, v[1] = &e.d1, v[2] = &e.d2, v[3] = &e.d3;
		for (i = 0; i <= k; i++)
			D[i][0] = (double)v[i]->x, D[i][1] = (double)v[i]->y, D[i][2] = 0;
	}
	else
	{
		qaws_eval_result_3d e;
		qaws_vec3 const* v[4];
		if (qaws_curve_evaluate_3d(&e, c, t, f) != QAWS_STATUS_OK || (e.valid_flags & f) != f)
			return 0;
		v[0] = &e.position, v[1] = &e.d1, v[2] = &e.d2, v[3] = &e.d3;
		for (i = 0; i <= k; i++)
			D[i][0] = (double)v[i]->x, D[i][1] = (double)v[i]->y, D[i][2] = (double)v[i]->z;
	}
	return 1;
}

/* The blend Bezier's control points (degree ka + kb + 1) whose derivatives are sa^j A[j] at 0 (j <= ka) and sb^j B[j]
   at 1 (j <= kb): P_j from B^(j)(0) = n!/(n-j)! sum_i (-1)^(j-i) C(j,i) P_i, P_(n-j) from
   B^(j)(1) = n!/(n-j)! sum_i (-1)^i C(j,i) P_(n-i). */
static void op_blend_cps(double P[8][3], double const A[4][3], double const B[4][3], unsigned int ka, unsigned int kb, double sa, double sb)
{
	static double const binom[4][4] = { { 1, 0, 0, 0 }, { 1, 1, 0, 0 }, { 1, 2, 1, 0 }, { 1, 3, 3, 1 } };
	double fa = 1, fb = 1;
	unsigned int n = ka + kb + 1, i, j, c;
	for (j = 0; j <= ka; j++)
	{
		double ff = 1;
		for (i = 0; i < j; i++)
			ff *= (double)(n - i);
		for (c = 0; c < 3; c++)
		{
			double v = fa * A[j][c] / ff;
			for (i = 0; i < j; i++)
				v -= ((j - i) & 1 ? -1 : 1) * binom[j][i] * P[i][c];
			P[j][c] = v;
		}
		fa *= sa;
	}
	for (j = 0; j <= kb; j++)
	{
		double ff = 1;
		for (i = 0; i < j; i++)
			ff *= (double)(n - i);
		for (c = 0; c < 3; c++)
		{
			double v = fb * B[j][c] / ff;
			for (i = 0; i < j; i++)
				v -= (i & 1 ? -1 : 1) * binom[j][i] * P[n - i][c];
			P[n - j][c] = (j & 1 ? -1 : 1) * v;
		}
		fb *= sb;
	}
}

qaws_status qaws_curve_blend(qaws_curve** out_curve, qaws_curve_blend_desc const* desc)
{
	double A[4][3], B[4][3], P[8][3], dist, sa, sb, la, lb;
	qaws_scalar cp[8 * 3];
	qaws_bezier_desc bd;
	unsigned int d, n, ka, kb, j, c;
	qaws_range ra, rb;
	if (out_curve)
		*out_curve = NULL;
	if (!out_curve || !desc || !desc->curve_a || !desc->curve_b || desc->continuity_a > 3 || desc->continuity_b > 3
		|| !(desc->bulge_a >= 0) || !(desc->bulge_b >= 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(desc->curve_a) != qaws_curve_get_dimension(desc->curve_b))
		return QAWS_STATUS_INVALID_DIMENSION;
	d = qaws_curve_get_dimension(desc->curve_a) == QAWS_DIMENSION_2D ? 2 : 3;
	ka = desc->continuity_a, kb = desc->continuity_b, n = ka + kb + 1;
	ra = qaws_curve_get_parameter_range(desc->curve_a), rb = qaws_curve_get_parameter_range(desc->curve_b);
	if (!op_derivs(A, desc->curve_a, desc->end_a ? ra.max_value : ra.min_value, ka > 0 ? ka : 1, d)
		|| !op_derivs(B, desc->curve_b, desc->end_b ? rb.max_value : rb.min_value, kb > 0 ? kb : 1, d))
		return ka == 3 || kb == 3 ? QAWS_STATUS_UNSUPPORTED_OPERATION : QAWS_STATUS_NUMERICAL_FAILURE;
	dist = sqrt((B[0][0] - A[0][0]) * (B[0][0] - A[0][0]) + (B[0][1] - A[0][1]) * (B[0][1] - A[0][1]) + (B[0][2] - A[0][2]) * (B[0][2] - A[0][2]));
	la = sqrt(A[1][0] * A[1][0] + A[1][1] * A[1][1] + A[1][2] * A[1][2]);
	lb = sqrt(B[1][0] * B[1][0] + B[1][1] * B[1][1] + B[1][2] * B[1][2]);
	if (!(dist > 0) || (ka && !(la > 0)) || (kb && !(lb > 0)))
		return QAWS_STATUS_DEGENERATE_CURVE;
	/* the speeds: at a, going on past the curve's end (or back past its start); at b, coming into its start (or its end) */
	sa = (desc->bulge_a > 0 ? (double)desc->bulge_a : 1) * dist / (la > 0 ? la : 1) * (desc->end_a ? 1 : -1);
	sb = (desc->bulge_b > 0 ? (double)desc->bulge_b : 1) * dist / (lb > 0 ? lb : 1) * (desc->end_b ? -1 : 1);
	op_blend_cps(P, A, B, ka, kb, sa, sb);
	for (j = 0; j <= n; j++)
		for (c = 0; c < d; c++)
			cp[d * j + c] = (qaws_scalar)P[j][c];
	memset(&bd, 0, sizeof bd);
	bd.dimension = d == 2 ? QAWS_DIMENSION_2D : QAWS_DIMENSION_3D;
	bd.degree = n, bd.control_points = cp, bd.control_point_count = n + 1;
	return qaws_curve_create_bezier(out_curve, &bd);
}

/* m points at equal arc length along c into xy (d per point) */
static qaws_status op_samples(double* xy, qaws_curve const* c, unsigned int m, unsigned int d)
{
	qaws_range r = qaws_curve_get_parameter_range(c);
	qaws_scalar len = 0;
	unsigned int i;
	qaws_status st = qaws_curve_compute_arc_length(&len, c, r.min_value, r.max_value);
	if (st != QAWS_STATUS_OK)
		return st;
	for (i = 0; i < m; i++)
	{
		qaws_scalar t = i + 1 == m ? r.max_value : r.min_value;
		double D[4][3];
		if (i > 0 && i + 1 < m && qaws_curve_compute_parameter_at_arc_length(&t, c, r.min_value, (qaws_scalar)((double)len * i / (m - 1))) != QAWS_STATUS_OK)
			return QAWS_STATUS_NUMERICAL_FAILURE;
		if (!op_derivs(D, c, t, 0, d))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		memcpy(xy + (size_t)d * i, D[0], d * sizeof(double));
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_curve_tween(qaws_curve** out_curve, qaws_curve const* curve_a, qaws_curve const* curve_b, qaws_scalar factor,
	unsigned int sample_count)
{
	unsigned int d, m, i;
	double f = (double)factor, *xa = NULL, *xb = NULL;
	qaws_scalar* q = NULL;
	qaws_status st;
	if (out_curve)
		*out_curve = NULL;
	if (!out_curve || !curve_a || !curve_b || !(factor == factor))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve_a) != qaws_curve_get_dimension(curve_b))
		return QAWS_STATUS_INVALID_DIMENSION;
	d = qaws_curve_get_dimension(curve_a) == QAWS_DIMENSION_2D ? 2 : 3;
	if (qaws_curve_get_kind(curve_a) == QAWS_CURVE_KIND_BEZIER && qaws_curve_get_kind(curve_b) == QAWS_CURVE_KIND_BEZIER
		&& qaws_curve_get_degree(curve_a) == qaws_curve_get_degree(curve_b) && qaws_curve_get_degree(curve_a) <= 64)
	{
		qaws_scalar pa[65 * 3], pb[65 * 3];
		unsigned int na = 0, nb = 0;
		qaws_bezier_desc bd;
		if (qaws_curve_get_control_points(pa, &na, curve_a, 65) != QAWS_STATUS_OK || qaws_curve_get_control_points(pb, &nb, curve_b, 65) != QAWS_STATUS_OK
			|| na != nb)
			return QAWS_STATUS_INTERNAL_ERROR;
		for (i = 0; i < d * na; i++)
			pa[i] = (qaws_scalar)((1 - f) * (double)pa[i] + f * (double)pb[i]);
		memset(&bd, 0, sizeof bd);
		bd.dimension = d == 2 ? QAWS_DIMENSION_2D : QAWS_DIMENSION_3D;
		bd.degree = na - 1, bd.control_points = pa, bd.control_point_count = na;
		return qaws_curve_create_bezier(out_curve, &bd);
	}
	m = sample_count ? sample_count : 64;
	if (m < 8)
		m = 8;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	xa = (double*)qaws_internal_malloc(sizeof(double) * d * (size_t)m);
	xb = (double*)qaws_internal_malloc(sizeof(double) * d * (size_t)m);
	q = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * d * (size_t)m);
	if (xa && xb && q && (st = op_samples(xa, curve_a, m, d)) == QAWS_STATUS_OK && (st = op_samples(xb, curve_b, m, d)) == QAWS_STATUS_OK)
	{
		qaws_bspline_fit_desc fd;
		for (i = 0; i < d * m; i++)
			q[i] = (qaws_scalar)((1 - f) * xa[i] + f * xb[i]);
		memset(&fd, 0, sizeof fd);
		fd.dimension = d == 2 ? QAWS_DIMENSION_2D : QAWS_DIMENSION_3D;
		fd.data_points = q, fd.data_point_count = m, fd.degree = 3, fd.control_point_count = m / 2;
		st = qaws_curve_fit_bspline(out_curve, &fd);
	}
	qaws_internal_free(xa), qaws_internal_free(xb), qaws_internal_free(q);
	return st;
}


/* ------------------------------------------------------------------------ */
/*  Blend surface, grid fit                                                  */
/* ------------------------------------------------------------------------ */

/* the surface's edge as stations: per station the point and the derivatives across the edge up to k, signed by dir
   (+1 going on past the edge, -1 going into the surface); 0 on failure */
static int op_edge_derivs(double D[4][3], qaws_surface const* S, unsigned int edge, double w, unsigned int k, int dir)
{
	qaws_range ru = qaws_surface_get_u_range(S), rv = qaws_surface_get_v_range(S);
	int across_u = edge <= QAWS_SURFACE_EDGE_U_MAX, at_max = edge == QAWS_SURFACE_EDGE_U_MAX || edge == QAWS_SURFACE_EDGE_V_MAX;
	double u, v, sg = (at_max ? 1 : -1) * dir;
	unsigned int f = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | (k >= 2 ? (across_u ? QAWS_SURFACE_EVAL_DUU : QAWS_SURFACE_EVAL_DVV) : 0);
	qaws_surface_eval_result e;
	qaws_vec3 const* v3[3];
	unsigned int j;
	u = across_u ? (double)(at_max ? ru.max_value : ru.min_value) : (double)ru.min_value + w * ((double)ru.max_value - ru.min_value);
	v = across_u ? (double)rv.min_value + w * ((double)rv.max_value - rv.min_value) : (double)(at_max ? rv.max_value : rv.min_value);
	if (qaws_surface_evaluate(&e, S, (qaws_scalar)u, (qaws_scalar)v, f) != QAWS_STATUS_OK || (e.valid_flags & f) != f)
		return 0;
	v3[0] = &e.position, v3[1] = across_u ? &e.du : &e.dv, v3[2] = across_u ? &e.duu : &e.dvv;
	for (j = 0; j <= k && j < 3; j++)
	{
		double m = j == 1 ? sg : 1;   /* (sg^2 = 1) */
		D[j][0] = m * (double)v3[j]->x, D[j][1] = m * (double)v3[j]->y, D[j][2] = m * (double)v3[j]->z;
	}
	return 1;
}

/* rows: count curves of m points each (3 scalars a point), all fitted at the same parameters with n control points of
   degree p; their control points into ctrl (count * n points) and the shared knots into knots (n + p + 1) */
static qaws_status op_fit_rows(qaws_scalar* ctrl, qaws_scalar* knots, qaws_scalar const* rows, unsigned int count, unsigned int m,
	qaws_scalar const* params, unsigned int n, unsigned int p)
{
	unsigned int r;
	qaws_bspline_fit_desc fd;
	qaws_curve_fitter* fitter;
	qaws_status st;
	memset(&fd, 0, sizeof fd);
	fd.dimension = QAWS_DIMENSION_3D, fd.data_point_count = m;
	fd.degree = p, fd.control_point_count = n, fd.parameters = params;
	st = qaws_curve_fitter_create(&fitter, &fd);
	for (r = 0; r < count && st == QAWS_STATUS_OK; r++)
	{
		qaws_curve* c = NULL;
		unsigned int got = 0, kc = 0;
		if ((st = qaws_curve_fitter_solve(&c, fitter, rows + (size_t)3 * m * r)) != QAWS_STATUS_OK)
			break;
		st = qaws_curve_get_control_points(ctrl + (size_t)3 * n * r, &got, c, n);
		if (st == QAWS_STATUS_OK && r == 0)
			st = qaws_bspline_get_knots(knots, &kc, c, n + p + 1);
		qaws_curve_destroy(c);
	}
	qaws_curve_fitter_destroy(fitter);
	return st;
}

qaws_status qaws_surface_blend(qaws_surface** out_surface, qaws_surface_blend_desc const* desc)
{
	unsigned int ns, nc, ka, kb, n, i, j, c;
	double (*A)[4][3] = NULL, (*B)[4][3] = NULL, la = 0, lb = 0, dist = 0, sa, sb;
	qaws_scalar *rows = NULL, *ctrl = NULL, *params = NULL, knots[64 + 8];
	qaws_status st;
	if (out_surface)
		*out_surface = NULL;
	if (!out_surface || !desc || !desc->surface_a || !desc->surface_b || desc->edge_a > 3 || desc->edge_b > 3 || desc->continuity_a > 2
		|| desc->continuity_b > 2 || !(desc->bulge_a >= 0) || !(desc->bulge_b >= 0) || desc->station_count > 1024)
		return QAWS_STATUS_INVALID_ARGUMENT;
	ka = desc->continuity_a, kb = desc->continuity_b, n = ka + kb + 1;
	ns = desc->station_count ? desc->station_count : 32;
	if (ns < 8)
		ns = 8;
	nc = ns / 2 < 64 ? ns / 2 : 64;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	A = (double(*)[4][3])qaws_internal_malloc(sizeof *A * ns);
	B = (double(*)[4][3])qaws_internal_malloc(sizeof *B * ns);
	rows = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)ns * (n + 1));
	ctrl = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)nc * (n + 1));
	params = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ns);
	if (!A || !B || !rows || !ctrl || !params)
		goto done;
	st = QAWS_STATUS_NUMERICAL_FAILURE;
	for (i = 0; i < ns; i++)
	{
		double w = (double)i / (ns - 1);
		params[i] = (qaws_scalar)w;
		if (!op_edge_derivs(A[i], desc->surface_a, desc->edge_a, w, ka > 0 ? ka : 1, 1)
			|| !op_edge_derivs(B[i], desc->surface_b, desc->edge_b, desc->reverse_b ? 1 - w : w, kb > 0 ? kb : 1, -1))
			goto done;
		la += sqrt(A[i][1][0] * A[i][1][0] + A[i][1][1] * A[i][1][1] + A[i][1][2] * A[i][1][2]);
		lb += sqrt(B[i][1][0] * B[i][1][0] + B[i][1][1] * B[i][1][1] + B[i][1][2] * B[i][1][2]);
		dist += sqrt((B[i][0][0] - A[i][0][0]) * (B[i][0][0] - A[i][0][0]) + (B[i][0][1] - A[i][0][1]) * (B[i][0][1] - A[i][0][1])
			+ (B[i][0][2] - A[i][0][2]) * (B[i][0][2] - A[i][0][2]));
	}
	if (!(dist > 0) || (ka && !(la > 0)) || (kb && !(lb > 0)))
	{
		st = QAWS_STATUS_DEGENERATE_CURVE;
		goto done;
	}
	/* one speed per side (the mean distance over the mean cross speed): the joint is then a linear reparameterization
	   across, so C^k there and G^k */
	sa = (desc->bulge_a > 0 ? (double)desc->bulge_a : 1) * dist / (la > 0 ? la : dist);
	sb = (desc->bulge_b > 0 ? (double)desc->bulge_b : 1) * dist / (lb > 0 ? lb : dist);
	/* rows of the fit: one per control point across (v), the stations along (u) */
	for (i = 0; i < ns; i++)
	{
		double P[8][3];
		op_blend_cps(P, (double const(*)[3])A[i], (double const(*)[3])B[i], ka, kb, sa, sb);
		for (j = 0; j <= n; j++)
			for (c = 0; c < 3; c++)
				rows[(size_t)3 * (ns * j + i) + c] = (qaws_scalar)P[j][c];
	}
	if ((st = op_fit_rows(ctrl, knots, rows, n + 1, ns, params, nc, 3)) == QAWS_STATUS_OK)
	{
		qaws_vec3* grid = (qaws_vec3*)qaws_internal_malloc(sizeof(qaws_vec3) * (size_t)nc * (n + 1));
		qaws_surface_bspline_desc sd;
		if (!grid)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			goto done;
		}
		/* control grid row i (u) holds P[i][0..n] (v) */
		for (i = 0; i < nc; i++)
			for (j = 0; j <= n; j++)
			{
				qaws_scalar const* q = ctrl + (size_t)3 * (nc * j + i);
				grid[(size_t)(n + 1) * i + j].x = q[0], grid[(size_t)(n + 1) * i + j].y = q[1], grid[(size_t)(n + 1) * i + j].z = q[2];
			}
		memset(&sd, 0, sizeof sd);
		sd.u_degree = 3, sd.v_degree = n, sd.control_points = grid, sd.u_point_count = nc, sd.v_point_count = n + 1;
		sd.u_knots = knots, sd.u_knot_count = nc + 4;
		st = qaws_surface_create_bspline(out_surface, &sd);
		qaws_internal_free(grid);
	}
done:
	qaws_internal_free(A), qaws_internal_free(B), qaws_internal_free(rows), qaws_internal_free(ctrl), qaws_internal_free(params);
	return st;
}

/* parameters for count lines of m points (stride apart, step between a line's points): chord lengths averaged over the lines */
static void op_grid_params(qaws_scalar* t, qaws_vec3 const* pts, unsigned int lines, unsigned int m, size_t line_step, size_t point_step)
{
	unsigned int l, i;
	double* acc = (double*)qaws_internal_zalloc(m, sizeof(double));
	if (acc)
		for (l = 0; l < lines; l++)
		{
			double tot = 0, run = 0;
			for (i = 1; i < m; i++)
			{
				qaws_vec3 const *a = pts + l * line_step + (i - 1) * point_step, *b = a + point_step;
				tot += sqrt(((double)b->x - a->x) * ((double)b->x - a->x) + ((double)b->y - a->y) * ((double)b->y - a->y) + ((double)b->z - a->z) * ((double)b->z - a->z));
			}
			for (i = 1; i < m && tot > 0; i++)
			{
				qaws_vec3 const *a = pts + l * line_step + (i - 1) * point_step, *b = a + point_step;
				run += sqrt(((double)b->x - a->x) * ((double)b->x - a->x) + ((double)b->y - a->y) * ((double)b->y - a->y) + ((double)b->z - a->z) * ((double)b->z - a->z));
				acc[i] += run / tot;
			}
		}
	for (i = 0; i < m; i++)
		t[i] = (qaws_scalar)(i == 0 ? 0 : i + 1 == m ? 1 : acc && acc[m - 1] > 0 ? acc[i] / acc[m - 1] : (double)i / (m - 1));
	qaws_internal_free(acc);
}

qaws_status qaws_surface_fit_grid(qaws_surface** out_surface, qaws_vec3 const* points, unsigned int u_count, unsigned int v_count,
	unsigned int u_degree, unsigned int v_degree, unsigned int u_control_count, unsigned int v_control_count)
{
	unsigned int nu, nv, i, j;
	qaws_scalar *tu = NULL, *tv = NULL, *rows = NULL, *c1 = NULL, *cols = NULL, *c2 = NULL, *ku = NULL, *kv = NULL;
	qaws_vec3* grid = NULL;
	qaws_status st;
	if (out_surface)
		*out_surface = NULL;
	if (!out_surface || !points || u_degree < 1 || v_degree < 1)
		return QAWS_STATUS_INVALID_ARGUMENT;
	nu = u_control_count ? u_control_count : u_count, nv = v_control_count ? v_control_count : v_count;
	if (u_count < u_degree + 1 || v_count < v_degree + 1 || nu <= u_degree || nv <= v_degree || nu > u_count || nv > v_count)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	tu = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * u_count);
	tv = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * v_count);
	rows = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)u_count * v_count);
	c1 = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)u_count * nv);
	cols = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)u_count * nv);
	c2 = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)nu * nv);
	ku = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)nu + u_degree + 1));
	kv = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)nv + v_degree + 1));
	grid = (qaws_vec3*)qaws_internal_malloc(sizeof(qaws_vec3) * (size_t)nu * nv);
	if (!tu || !tv || !rows || !c1 || !cols || !c2 || !ku || !kv || !grid)
		goto done;
	/* points row-major, v fastest: rows along v at each u */
	op_grid_params(tu, points, v_count, u_count, 1, v_count);
	op_grid_params(tv, points, u_count, v_count, v_count, 1);
	for (i = 0; i < u_count * v_count; i++)
		rows[3 * (size_t)i] = points[i].x, rows[3 * (size_t)i + 1] = points[i].y, rows[3 * (size_t)i + 2] = points[i].z;
	/* the tensor least squares in two passes: every row along v, then every column of those control points along u */
	if ((st = op_fit_rows(c1, kv, rows, u_count, v_count, tv, nv, v_degree)) != QAWS_STATUS_OK)
		goto done;
	for (j = 0; j < nv; j++)
		for (i = 0; i < u_count; i++)
			memcpy(cols + (size_t)3 * (u_count * j + i), c1 + (size_t)3 * (nv * i + j), 3 * sizeof(qaws_scalar));
	if ((st = op_fit_rows(c2, ku, cols, nv, u_count, tu, nu, u_degree)) != QAWS_STATUS_OK)
		goto done;
	for (i = 0; i < nu; i++)
		for (j = 0; j < nv; j++)
		{
			qaws_scalar const* q = c2 + (size_t)3 * (nu * j + i);
			grid[(size_t)nv * i + j].x = q[0], grid[(size_t)nv * i + j].y = q[1], grid[(size_t)nv * i + j].z = q[2];
		}
	{
		qaws_surface_bspline_desc sd;
		memset(&sd, 0, sizeof sd);
		sd.u_degree = u_degree, sd.v_degree = v_degree, sd.control_points = grid, sd.u_point_count = nu, sd.v_point_count = nv;
		sd.u_knots = ku, sd.u_knot_count = nu + u_degree + 1, sd.v_knots = kv, sd.v_knot_count = nv + v_degree + 1;
		st = qaws_surface_create_bspline(out_surface, &sd);
	}
done:
	qaws_internal_free(tu), qaws_internal_free(tv), qaws_internal_free(rows), qaws_internal_free(c1), qaws_internal_free(cols);
	qaws_internal_free(c2), qaws_internal_free(ku), qaws_internal_free(kv), qaws_internal_free(grid);
	return st;
}

qaws_status qaws_surface_fit_loft(qaws_surface** out_surface, qaws_surface_fit_loft_desc const* desc)
{
	unsigned int ns, nc, i, k, pu, pv, cu, cv;
	qaws_vec3* grid = NULL;
	qaws_status st;
	if (out_surface)
		*out_surface = NULL;
	if (!out_surface || !desc || !desc->sections || desc->section_count < 2 || (desc->samples && desc->samples < 4) || desc->samples > 4096)
		return QAWS_STATUS_INVALID_ARGUMENT;
	nc = desc->section_count, ns = desc->samples ? desc->samples : 64;
	for (i = 0; i < nc; i++)
		if (!desc->sections[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	pu = desc->u_degree ? desc->u_degree : 3, pv = desc->v_degree ? desc->v_degree : (nc - 1 < 3 ? nc - 1 : 3);
	cu = desc->u_control_count ? desc->u_control_count : (ns / 4 > pu + 1 ? ns / 4 : pu + 1);
	cv = desc->v_control_count ? desc->v_control_count : nc;
	if (!(grid = (qaws_vec3*)qaws_internal_malloc(sizeof(qaws_vec3) * (size_t)ns * nc)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* each section at ns stations of equal arc length, so the sections' points line up by the fraction of their length;
	   grid row k (u, along the sections) holds station k of every section (v) */
	for (i = 0; i < nc; i++)
	{
		qaws_curve const* c = desc->sections[i];
		qaws_range r = qaws_curve_get_parameter_range(c);
		qaws_scalar len = 0;
		if ((st = qaws_curve_compute_arc_length(&len, c, r.min_value, r.max_value)) != QAWS_STATUS_OK)
			goto done;
		if (!(len > 0))
		{
			st = QAWS_STATUS_DEGENERATE_CURVE;
			goto done;
		}
		for (k = 0; k < ns; k++)
		{
			qaws_scalar t = r.max_value;
			qaws_eval_result_3d e;
			if (k + 1 < ns && (st = qaws_curve_compute_parameter_at_arc_length(&t, c, r.min_value, (qaws_scalar)((double)len * k / (ns - 1)))) != QAWS_STATUS_OK)
				goto done;
			if ((st = qaws_curve_evaluate_3d(&e, c, t, QAWS_EVAL_FLAG_POSITION)) != QAWS_STATUS_OK)
				goto done;
			grid[(size_t)nc * k + i] = e.position;
		}
	}
	st = qaws_surface_fit_grid(out_surface, grid, ns, nc, pu, pv, cu, cv);
done:
	qaws_internal_free(grid);
	return st;
}

/* eigenvectors of the symmetric 3 x 3 a (Jacobi rotations): columns of v, values on a's diagonal */
static void op_eigen3(double a[3][3], double v[3][3])
{
	int it, p, q, i;
	for (p = 0; p < 3; p++)
		for (q = 0; q < 3; q++)
			v[p][q] = p == q;
	for (it = 0; it < 50; it++)
	{
		double off = fabs(a[0][1]) + fabs(a[0][2]) + fabs(a[1][2]);
		if (off <= 1e-300 || off <= 1e-15 * (fabs(a[0][0]) + fabs(a[1][1]) + fabs(a[2][2])))
			break;
		for (p = 0; p < 2; p++)
			for (q = p + 1; q < 3; q++)
			{
				double th, t, c, s;
				if (a[p][q] == 0)
					continue;
				th = (a[q][q] - a[p][p]) / (2 * a[p][q]);
				t = (th >= 0 ? 1 : -1) / (fabs(th) + sqrt(th * th + 1)), c = 1 / sqrt(t * t + 1), s = t * c;
				for (i = 0; i < 3; i++)
				{
					double x = a[i][p], y = a[i][q];
					a[i][p] = c * x - s * y, a[i][q] = s * x + c * y;
				}
				for (i = 0; i < 3; i++)
				{
					double x = a[p][i], y = a[q][i];
					a[p][i] = c * x - s * y, a[q][i] = s * x + c * y;
				}
				for (i = 0; i < 3; i++)
				{
					double x = v[i][p], y = v[i][q];
					v[i][p] = c * x - s * y, v[i][q] = s * x + c * y;
				}
			}
	}
}

/* adds w * (sum c_r x_{idx_r})^2 to the banded normal matrix A (row i holds columns i .. i + band) */
static void op_band_add(double* A, unsigned int band, unsigned int const* idx, double const* c, unsigned int n, double w)
{
	unsigned int r, s;
	for (r = 0; r < n; r++)
		for (s = 0; s < n; s++)
			if (idx[s] >= idx[r])
				A[(size_t)idx[r] * (band + 1) + (idx[s] - idx[r])] += w * c[r] * c[s];
}

/* the banded symmetric positive system A x = b solved in place (Cholesky, A's upper band overwritten); 0 when not positive */
static int op_band_solve(double* A, double* b, unsigned int n, unsigned int band)
{
	unsigned int i, j, k;
	for (i = 0; i < n; i++)
	{
		double* ri = A + (size_t)i * (band + 1);
		for (k = i > band ? i - band : 0; k < i; k++)
		{
			double const* rk = A + (size_t)k * (band + 1);
			double f = rk[i - k];
			for (j = i; j <= i + band && j - k <= band && j < n; j++)
				ri[j - i] -= f * rk[j - k];
		}
		if (!(ri[0] > 0))
			return 0;
		ri[0] = sqrt(ri[0]);
		for (j = 1; j <= band && i + j < n; j++)
			ri[j] /= ri[0];
	}
	for (i = 0; i < n; i++)
	{
		double const* ri = A + (size_t)i * (band + 1);
		for (k = i > band ? i - band : 0; k < i; k++)
			b[i] -= A[(size_t)k * (band + 1) + (i - k)] * b[k];
		b[i] /= ri[0];
	}
	for (i = n; i-- > 0;)
	{
		double const* ri = A + (size_t)i * (band + 1);
		for (j = 1; j <= band && i + j < n; j++)
			b[i] -= ri[j] * b[i + j];
		b[i] /= ri[0];
	}
	return 1;
}

qaws_status qaws_surface_fit_patch(qaws_surface** out_surface, qaws_surface_fit_patch_desc const* desc)
{
	unsigned int su, sv, nu, nv, n, band, cs, np, i, j, k, m;
	double (*pt)[3] = NULL, *A = NULL, *b = NULL, cen[3] = { 0, 0, 0 }, ax[3][3], lo[2], hi[2], stiff, wu, wv, du, dv, L;
	qaws_scalar *ku = NULL, *kv = NULL;
	qaws_vec3* grid = NULL;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (out_surface)
		*out_surface = NULL;
	if (!out_surface || !desc || (desc->point_count && !desc->points) || (desc->curve_count && !desc->curves) || desc->u_spans > 100 ||
		desc->v_spans > 100 || !(desc->stiffness >= 0) || !isfinite((double)desc->stiffness) || desc->curve_samples > 4096 ||
		!isfinite((double)desc->normal.x) || !isfinite((double)desc->normal.y) || !isfinite((double)desc->normal.z))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->curve_count; i++)
		if (!desc->curves[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	su = desc->u_spans ? desc->u_spans : 10, sv = desc->v_spans ? desc->v_spans : 10, nu = su + 3, nv = sv + 3, n = nu * nv;
	cs = desc->curve_samples ? desc->curve_samples : 64, np = desc->point_count + desc->curve_count * cs;
	stiff = desc->stiffness > 0 ? (double)desc->stiffness : 1;
	if (np < 3)
		return QAWS_STATUS_INVALID_ARGUMENT;
	/* the points and the curves' samples (equal parameter steps, ends included) */
	if (!(pt = (double(*)[3])qaws_internal_malloc(sizeof *pt * np)))
		goto done;
	for (i = 0; i < desc->point_count; i++)
	{
		pt[i][0] = desc->points[i].x, pt[i][1] = desc->points[i].y, pt[i][2] = desc->points[i].z;
		if (!isfinite(pt[i][0] + pt[i][1] + pt[i][2]))
		{
			st = QAWS_STATUS_INVALID_ARGUMENT;
			goto done;
		}
	}
	for (k = 0, m = desc->point_count; k < desc->curve_count; k++)
	{
		qaws_range r = qaws_curve_get_parameter_range(desc->curves[k]);
		for (i = 0; i < cs; i++, m++)
		{
			qaws_eval_result_3d e;
			if ((st = qaws_curve_evaluate_3d(&e, desc->curves[k], (qaws_scalar)((double)r.min_value + ((double)r.max_value - r.min_value) * i / (cs - 1)), QAWS_EVAL_FLAG_POSITION)) != QAWS_STATUS_OK)
				goto done;
			pt[m][0] = e.position.x, pt[m][1] = e.position.y, pt[m][2] = e.position.z;
		}
	}
	/* the plane: through the centroid, normal desc's or the points' least spread; u along their widest spread in it */
	for (i = 0; i < np; i++)
		for (k = 0; k < 3; k++)
			cen[k] += pt[i][k] / np;
	{
		double C[3][3] = { { 0 } }, V[3][3], nn[3] = { (double)desc->normal.x, (double)desc->normal.y, (double)desc->normal.z };
		double ln = sqrt(nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]);
		int lo_e = 0, hi_e = 0;
		for (i = 0; i < np; i++)
			for (j = 0; j < 3; j++)
				for (k = 0; k < 3; k++)
					C[j][k] += (pt[i][j] - cen[j]) * (pt[i][k] - cen[k]);
		if (ln > 0)
		{
			/* the spread projected on the plane: C less its normal part, then its widest direction */
			double P[3][3];
			for (j = 0; j < 3; j++)
				nn[j] /= ln;
			for (j = 0; j < 3; j++)
				for (k = 0; k < 3; k++)
				{
					double s = 0;
					unsigned int a, c;
					for (a = 0; a < 3; a++)
						for (c = 0; c < 3; c++)
							s += ((j == a) - nn[j] * nn[a]) * C[a][c] * ((c == k) - nn[c] * nn[k]);
					P[j][k] = s;
				}
			op_eigen3(P, V);
			for (j = 1; j < 3; j++)
				if (P[j][j] > P[hi_e][hi_e])
					hi_e = (int)j;
			for (k = 0; k < 3; k++)
				ax[2][k] = nn[k], ax[0][k] = V[k][hi_e];
		}
		else
		{
			op_eigen3(C, V);
			for (j = 1; j < 3; j++)
			{
				if (C[j][j] < C[lo_e][lo_e])
					lo_e = (int)j;
				if (C[j][j] > C[hi_e][hi_e])
					hi_e = (int)j;
			}
			if (lo_e == hi_e)
				hi_e = (lo_e + 1) % 3;
			for (k = 0; k < 3; k++)
				ax[2][k] = V[k][lo_e], ax[0][k] = V[k][hi_e];
		}
		/* u's axis made square to the normal, v = normal x u */
		{
			double d = ax[0][0] * ax[2][0] + ax[0][1] * ax[2][1] + ax[0][2] * ax[2][2], l2;
			for (k = 0; k < 3; k++)
				ax[0][k] -= d * ax[2][k];
			l2 = sqrt(ax[0][0] * ax[0][0] + ax[0][1] * ax[0][1] + ax[0][2] * ax[0][2]);
			if (!(l2 > 0))
			{
				st = QAWS_STATUS_DEGENERATE_CURVE;
				goto done;
			}
			for (k = 0; k < 3; k++)
				ax[0][k] /= l2;
			ax[1][0] = ax[2][1] * ax[0][2] - ax[2][2] * ax[0][1], ax[1][1] = ax[2][2] * ax[0][0] - ax[2][0] * ax[0][2], ax[1][2] = ax[2][0] * ax[0][1] - ax[2][1] * ax[0][0];
		}
	}
	/* the points in the plane's frame (s, t, height) */
	lo[0] = lo[1] = HUGE_VAL, hi[0] = hi[1] = -HUGE_VAL;
	for (i = 0; i < np; i++)
	{
		double q[3], d[3] = { pt[i][0] - cen[0], pt[i][1] - cen[1], pt[i][2] - cen[2] };
		for (k = 0; k < 3; k++)
			q[k] = d[0] * ax[k][0] + d[1] * ax[k][1] + d[2] * ax[k][2];
		memcpy(pt[i], q, sizeof q);
		for (k = 0; k < 2; k++)
			lo[k] = fmin(lo[k], q[k]), hi[k] = fmax(hi[k], q[k]);
	}
	if (!(hi[0] > lo[0]) || !(hi[1] > lo[1]))
	{
		st = QAWS_STATUS_DEGENERATE_CURVE;
		goto done;
	}
	/* the heights of a bicubic over the points' rectangle, uniform clamped knots: least squares to the points plus
	   stiffness times the thin plate energy, taken on the control net's second differences.
	   shortcut: the energy on the net, not integrated on the surface (the end spans count as the inner ones); integrate
	   the basis products if patches need an exact bending measure */
	band = 3 * nv + 3;
	A = (double*)qaws_internal_zalloc((size_t)n * (band + 1), sizeof(double));
	b = (double*)qaws_internal_zalloc(n, sizeof(double));
	ku = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * (nu + 4));
	kv = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * (nv + 4));
	grid = (qaws_vec3*)qaws_internal_malloc(sizeof(qaws_vec3) * n);
	if (!A || !b || !ku || !kv || !grid)
		goto done;
	for (i = 0; i < nu + 4; i++)
		ku[i] = (qaws_scalar)(i < 4 ? 0 : i >= nu ? 1 : (double)(i - 3) / su);
	for (i = 0; i < nv + 4; i++)
		kv[i] = (qaws_scalar)(i < 4 ? 0 : i >= nv ? 1 : (double)(i - 3) / sv);
	for (m = 0; m < np; m++)
	{
		double s = (pt[m][0] - lo[0]) / (hi[0] - lo[0]), t = (pt[m][1] - lo[1]) / (hi[1] - lo[1]), c[16];
		qaws_scalar bu[4], bv[4];
		unsigned int a = (unsigned int)fmin(s * su, su - 1) + 3, e = (unsigned int)fmin(t * sv, sv - 1) + 3, idx[16];
		qaws_internal_bspline_basis(bu, ku, nu + 4, 3, a, (qaws_scalar)s);
		qaws_internal_bspline_basis(bv, kv, nv + 4, 3, e, (qaws_scalar)t);
		for (i = 0; i < 4; i++)
			for (j = 0; j < 4; j++)
			{
				idx[4 * i + j] = (a - 3 + i) * nv + (e - 3 + j), c[4 * i + j] = (double)bu[i] * bv[j];
				b[idx[4 * i + j]] += c[4 * i + j] * pt[m][2] / np;
			}
		op_band_add(A, band, idx, c, 16, 1.0 / np);
	}
	/* the energy in units of the rectangle's mean side L: h_ss ~ (second difference) / du^2 over cells du by dv */
	L = sqrt((hi[0] - lo[0]) * (hi[1] - lo[1])), du = (hi[0] - lo[0]) / su / L, dv = (hi[1] - lo[1]) / sv / L;
	wu = 1e-6 * stiff * du * dv / (du * du * du * du), wv = 1e-6 * stiff * du * dv / (dv * dv * dv * dv);
	for (i = 0; i < nu; i++)
		for (j = 0; j < nv; j++)
		{
			static double const d2[3] = { 1, -2, 1 }, dx[4] = { 1, -1, -1, 1 };
			unsigned int idx[4];
			if (i + 2 < nu)
			{
				idx[0] = i * nv + j, idx[1] = (i + 1) * nv + j, idx[2] = (i + 2) * nv + j;
				op_band_add(A, band, idx, d2, 3, wu);
			}
			if (j + 2 < nv)
			{
				idx[0] = i * nv + j, idx[1] = i * nv + j + 1, idx[2] = i * nv + j + 2;
				op_band_add(A, band, idx, d2, 3, wv);
			}
			if (i + 1 < nu && j + 1 < nv)
			{
				idx[0] = i * nv + j, idx[1] = i * nv + j + 1, idx[2] = (i + 1) * nv + j, idx[3] = (i + 1) * nv + j + 1;
				op_band_add(A, band, idx, dx, 4, 2e-6 * stiff / (du * dv));
			}
		}
	if (!op_band_solve(A, b, n, band))
	{
		st = QAWS_STATUS_NUMERICAL_FAILURE;
		goto done;
	}
	/* control points over the Greville abscissae, so the surface's (s, t) is its parameters' linear map exactly */
	for (i = 0; i < nu; i++)
		for (j = 0; j < nv; j++)
		{
			double gs = lo[0] + (hi[0] - lo[0]) * ((double)ku[i + 1] + ku[i + 2] + ku[i + 3]) / 3;
			double gt = lo[1] + (hi[1] - lo[1]) * ((double)kv[j + 1] + kv[j + 2] + kv[j + 3]) / 3, h = b[i * nv + j];
			grid[i * nv + j].x = (qaws_scalar)(cen[0] + gs * ax[0][0] + gt * ax[1][0] + h * ax[2][0]);
			grid[i * nv + j].y = (qaws_scalar)(cen[1] + gs * ax[0][1] + gt * ax[1][1] + h * ax[2][1]);
			grid[i * nv + j].z = (qaws_scalar)(cen[2] + gs * ax[0][2] + gt * ax[1][2] + h * ax[2][2]);
		}
	{
		qaws_surface_bspline_desc sd;
		memset(&sd, 0, sizeof sd);
		sd.u_degree = 3, sd.v_degree = 3, sd.control_points = grid, sd.u_point_count = nu, sd.v_point_count = nv;
		sd.u_knots = ku, sd.u_knot_count = nu + 4, sd.v_knots = kv, sd.v_knot_count = nv + 4;
		st = qaws_surface_create_bspline(out_surface, &sd);
	}
done:
	qaws_internal_free(pt), qaws_internal_free(A), qaws_internal_free(b), qaws_internal_free(ku), qaws_internal_free(kv), qaws_internal_free(grid);
	return st;
}
