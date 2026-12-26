#include "qaws_export.h"
#include <float.h>
#include <math.h>
#include "internal/qaws_internal_memory.h"
#include "qaws_bezier.h"
#include "qaws_bspline.h"
#include "qaws_curve.h"
#include "qaws_convert.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_rational_bezier.h"
#include "qaws_sampling.h"
#include "qaws_surface.h"
#include "qaws_surface_types.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_basis.h"
#include "internal/qaws_internal_fit.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <stdarg.h>

/* -------------------------------------------------------------------------- */
/*  Helpers                                                                    */
/* -------------------------------------------------------------------------- */


static qaws_scalar scalar_floor(qaws_scalar x)
{
#if QAWS_SCALAR_IS_FLOAT
	return floorf(x);
#else
	return floor(x);
#endif
}

/* LU with partial pivoting of the size x size matrix A (row major), in place; 0 when a pivot is below 1e-14 of the
   matrix's largest entry */
static int fit_lu(double* A, unsigned int* piv, unsigned int size)
{
	unsigned int i, j, k;
	double big = 0.0;
	for (i = 0; i < size * size; i++)
		big = fabs(A[i]) > big ? fabs(A[i]) : big;
	for (i = 0; i < size; i++) {
		unsigned int max_row = i;
		double max_val = fabs(A[(size_t)i * size + i]);
		for (k = i + 1; k < size; k++)
			if (fabs(A[(size_t)k * size + i]) > max_val) {
				max_val = fabs(A[(size_t)k * size + i]);
				max_row = k;
			}
		if (!(max_val > 1e-14 * big))
			return 0;
		piv[i] = max_row;
		if (max_row != i)
			for (j = 0; j < size; j++) {
				double t = A[(size_t)i * size + j];
				A[(size_t)i * size + j] = A[(size_t)max_row * size + j];
				A[(size_t)max_row * size + j] = t;
			}
		for (k = i + 1; k < size; k++) {
			double f = A[(size_t)k * size + i] /= A[(size_t)i * size + i];
			if (f != 0.0)
				for (j = i + 1; j < size; j++)
					A[(size_t)k * size + j] -= f * A[(size_t)i * size + j];
		}
	}
	return 1;
}

static void fit_lu_solve(double const* A, unsigned int const* piv, unsigned int size, double* b)
{
	unsigned int i, j;
	for (i = 0; i < size; i++) {
		double t = b[piv[i]];
		b[piv[i]] = b[i];
		b[i] = t;
		for (j = 0; j < i; j++)
			b[i] -= A[(size_t)i * size + j] * b[j];
	}
	for (i = size; i-- > 0; ) {
		for (j = i + 1; j < size; j++)
			b[i] -= A[(size_t)i * size + j] * b[j];
		b[i] /= A[(size_t)i * size + i];
	}
}

/* -------------------------------------------------------------------------- */
/*  B-spline least-squares fitting                                             */
/* -------------------------------------------------------------------------- */

/* What a fit takes from its parameters alone */
struct qaws_curve_fitter
{
	qaws_dimension dimension;
	unsigned int m, n, p;         /* points, control points, degree */
	unsigned int dim_count;
	qaws_scalar* knots;           /* n + p + 1 */
	unsigned int sys_size;        /* n - 2: the unknowns (0: the ends alone) */
	double* A;                    /* sys_size x sys_size: the LU of the collocation or normal matrix */
	unsigned int* piv;
	double* B;                    /* the interior points' p + 1 basis values */
	unsigned int* spans;
};

void qaws_curve_fitter_destroy(qaws_curve_fitter* f)
{
	if (!f)
		return;
	qaws_internal_free(f->knots);
	qaws_internal_free(f->A);
	qaws_internal_free(f->piv);
	qaws_internal_free(f->B);
	qaws_internal_free(f->spans);
	qaws_internal_free(f);
}

qaws_status qaws_curve_fitter_create(qaws_curve_fitter** out_fitter, qaws_bspline_fit_desc const* desc)
{
	unsigned int m, n, p, knot_count, sys_size;
	unsigned int i, j, k;
	qaws_curve_fitter* f;
	qaws_scalar* params = NULL;   /* m parameter values */
	qaws_scalar* basis = NULL;    /* p + 1 basis function values */
	qaws_scalar* knots;
	qaws_status status = QAWS_STATUS_ALLOCATION_FAILURE;

	if (out_fitter)
		*out_fitter = NULL;
	if (!desc || !out_fitter)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (desc->dimension != QAWS_DIMENSION_2D &&
	    desc->dimension != QAWS_DIMENSION_3D)
		return QAWS_STATUS_INVALID_DIMENSION;

	if ((!desc->data_points && !desc->parameters) || (unsigned int)desc->parameterization > QAWS_PARAMETERIZATION_CENTRIPETAL)
		return QAWS_STATUS_INVALID_ARGUMENT;

	m = desc->data_point_count;
	n = desc->control_point_count;
	p = desc->degree;

	if (p < 1)
		return QAWS_STATUS_INVALID_DEGREE;

	if (m < p + 1)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (n <= p)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;

	if (n > m)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;

	f = (qaws_curve_fitter*)qaws_internal_zalloc(1, sizeof *f);
	if (!f)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	f->dimension = desc->dimension;
	f->dim_count = (desc->dimension == QAWS_DIMENSION_2D) ? 2u : 3u;
	f->m = m; f->n = n; f->p = p;
	f->sys_size = sys_size = n - 2;

	/* --- Step 1: Parameter assignment ---------------------------------- */

	params = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)m));
	if (!params) goto done;

	if (desc->parameters) {
		memcpy(params, desc->parameters, sizeof(qaws_scalar) * (size_t)m);
	} else {
		qaws_internal_fit_parameters(params, (qaws_scalar const*)desc->data_points, f->dim_count, m, desc->parameterization);
	}

	/* --- Step 2: Knot placement (averaging) ---------------------------- */

	knot_count = n + p + 1;
	f->knots = knots = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)knot_count));
	if (!knots) goto done;

	/* First p+1 knots = 0 */
	for (i = 0; i <= p; i++)
		knots[i] = (qaws_scalar)0.0;

	/* Last p+1 knots = 1 */
	for (i = 0; i <= p; i++)
		knots[knot_count - 1 - i] = (qaws_scalar)1.0;

	/* Internal knots via averaging: interpolation (n = m) takes the mean of p parameters (Piegl & Tiller 9.8), so every
	   span holds a parameter; fewer control points, the spread of 9.68 */
	if (n == m) {
		for (j = 1; j <= n - p - 1; j++) {
			qaws_scalar sum = (qaws_scalar)0.0;
			for (i = j; i < j + p; i++)
				sum += params[i];
			knots[p + j] = sum / (qaws_scalar)p;
		}
	} else {
		qaws_scalar d_float = (qaws_scalar)(m - 1) / (qaws_scalar)(n - p);
		for (j = 1; j <= n - p - 1; j++) {
			qaws_scalar jd = (qaws_scalar)j * d_float;
			unsigned int ii = (unsigned int)scalar_floor(jd);
			qaws_scalar alpha = jd - (qaws_scalar)ii;
			/* Piegl & Tiller: knot[p+j] = (1-alpha)*t[i-1] + alpha*t[i] */
			knots[p + j] = ((qaws_scalar)1.0 - alpha) * params[ii - 1]
			             + alpha * params[ii];
		}
	}

	/* --- Step 3: the interior points' basis and the equations ---------- */
	/* An interpolation (n = m) has its square collocation system, a fit its normal equations N^T N Q = N^T R */

	if (sys_size > 0) {
		unsigned int rows = m - 2, ci;
		int square = n == m;
		basis = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), ((size_t)(p + 1))));
		f->spans = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), rows));
		f->B = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), rows, (size_t)p + 1));
		f->A = (double*)qaws_internal_zalloc(qaws_internal_mul2((size_t)sys_size, (size_t)sys_size), sizeof(double));
		f->piv = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), sys_size));
		if (!basis || !f->spans || !f->B || !f->A || !f->piv) goto done;

		for (k = 1; k < m - 1; k++) {
			double* bk = f->B + (size_t)(k - 1) * (p + 1);
			unsigned int span = qaws_internal_find_knot_span(knots, knot_count, p, n, params[k]);
			f->spans[k - 1] = span;
			qaws_internal_bspline_basis(basis, knots, knot_count, p, span, params[k]);
			for (j = 0; j <= p; j++)
				bk[j] = (double)basis[j];
			for (i = 0; i <= p; i++) {
				ci = span - p + i;
				if (ci < 1 || ci > n - 2)
					continue;
				if (square)
					f->A[(size_t)(k - 1) * sys_size + (ci - 1)] = bk[i];
				else
					for (j = 0; j <= p; j++) {
						unsigned int cj = span - p + j;
						if (cj >= 1 && cj <= n - 2)
							f->A[(size_t)(ci - 1) * sys_size + (cj - 1)] += bk[i] * bk[j];
					}
			}
		}
		if (!fit_lu(f->A, f->piv, sys_size)) { status = QAWS_STATUS_NUMERICAL_FAILURE; goto done; }
	}
	status = QAWS_STATUS_OK;

done:
	qaws_internal_free(params);
	qaws_internal_free(basis);
	if (status == QAWS_STATUS_OK)
		*out_fitter = f;
	else
		qaws_curve_fitter_destroy(f);
	return status;
}

qaws_status qaws_curve_fitter_solve(qaws_curve** out_curve, qaws_curve_fitter const* f, void const* data_points)
{
	qaws_scalar const* data = (qaws_scalar const*)data_points;
	double* R = NULL;             /* dim_count x (m - 2): the interior points less the end control points */
	double* sol = NULL;           /* dim_count x sys_size: the interior control points less the first point */
	double* res = NULL;           /* a residual and a correction */
	qaws_scalar* ctrl = NULL;     /* n * dim_count control point scalars */
	unsigned int m, n, p, dim_count, sys_size, i, j, k, d;
	qaws_status status = QAWS_STATUS_OK;

	if (out_curve)
		*out_curve = NULL;
	if (!out_curve || !f || !data)
		return QAWS_STATUS_INVALID_ARGUMENT;
	m = f->m; n = f->n; p = f->p; dim_count = f->dim_count; sys_size = f->sys_size;

	/* --- The interior control points ----------------------------------- */
	/* In double, about the first point (a B-spline moved is the fit moved, so a curve far from the origin costs no
	   digits), refined twice against its own residual. */

	if (sys_size > 0) {
		double const* B = f->B;
		unsigned int const* spans = f->spans;
		unsigned int rows = m - 2, step, ci;
		int square = n == m;
		R = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), rows, dim_count));
		sol = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), sys_size, dim_count));
		res = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)rows + sys_size));
		if (!R || !sol || !res) { status = QAWS_STATUS_ALLOCATION_FAILURE; goto cleanup; }

		/* R_k = D_k - c - N_{n-1,p}(t_k) (D_{m-1} - c), c = D_0 */
		for (k = 1; k < m - 1; k++) {
			double const* bk = B + (size_t)(k - 1) * (p + 1);
			for (d = 0; d < dim_count; d++) {
				double r_kd = (double)data[k * dim_count + d] - (double)data[d];
				for (j = 0; j <= p; j++)
					if (spans[k - 1] - p + j == n - 1)
						r_kd -= bk[j] * ((double)data[(m - 1) * dim_count + d] - (double)data[d]);
				R[(size_t)d * rows + (k - 1)] = r_kd;
			}
		}

		for (d = 0; d < dim_count; d++) {
			double* x = sol + (size_t)d * sys_size;
			double const* rd = R + (size_t)d * rows;
			memset(x, 0, sizeof(double) * sys_size);
			for (step = 0; step < 3; step++) {
				/* the residual of the points R - N Q, then (a fit) N^T of it: the correction's right-hand side */
				double* g = res + rows;
				for (k = 0; k < rows; k++) {
					double e = rd[k];
					for (j = 0; j <= p; j++) {
						ci = spans[k] - p + j;
						if (ci >= 1 && ci <= n - 2)
							e -= B[(size_t)k * (p + 1) + j] * x[ci - 1];
					}
					res[k] = e;
				}
				if (square)
					memcpy(g, res, sizeof(double) * sys_size);
				else {
					memset(g, 0, sizeof(double) * sys_size);
					for (k = 0; k < rows; k++)
						for (j = 0; j <= p; j++) {
							ci = spans[k] - p + j;
							if (ci >= 1 && ci <= n - 2)
								g[ci - 1] += B[(size_t)k * (p + 1) + j] * res[k];
						}
				}
				fit_lu_solve(f->A, f->piv, sys_size, g);
				for (i = 0; i < sys_size; i++)
					x[i] += g[i];
			}
			for (i = 0; i < sys_size; i++)
				if (!(fabs(x[i]) <= DBL_MAX)) { status = QAWS_STATUS_NUMERICAL_FAILURE; goto cleanup; }
		}
	}

	/* --- Assemble control points --------------------------------------- */

	ctrl = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), n, dim_count));
	if (!ctrl) { status = QAWS_STATUS_ALLOCATION_FAILURE; goto cleanup; }

	/* Q_0 = D_0 (first data point) */
	for (d = 0; d < dim_count; d++)
		ctrl[0 * dim_count + d] = data[0 * dim_count + d];

	/* Q_{n-1} = D_{m-1} (last data point) */
	for (d = 0; d < dim_count; d++)
		ctrl[(n - 1) * dim_count + d] = data[(m - 1) * dim_count + d];

	/* Interior control points from solved system */
	for (i = 0; i < sys_size; i++) {
		for (d = 0; d < dim_count; d++)
			ctrl[(i + 1) * dim_count + d] = (qaws_scalar)(sol[(size_t)d * sys_size + i] + (double)data[d]);
	}

	/* --- Create B-spline curve ----------------------------------------- */
	{
		qaws_bspline_desc bspline_desc;
		memset(&bspline_desc, 0, sizeof(bspline_desc));
		bspline_desc.dimension = f->dimension;
		bspline_desc.degree = p;
		bspline_desc.control_points = ctrl;
		bspline_desc.control_point_count = n;
		bspline_desc.knots = f->knots;
		bspline_desc.knot_count = n + p + 1;
		bspline_desc.is_uniform = 0;
		bspline_desc.is_closed = 0;

		status = qaws_curve_create_bspline(out_curve, &bspline_desc);
	}

cleanup:
	qaws_internal_free(R);
	qaws_internal_free(sol);
	qaws_internal_free(res);
	qaws_internal_free(ctrl);
	return status;
}

qaws_status qaws_curve_fit_bspline(
	qaws_curve** out_curve,
	qaws_bspline_fit_desc const* desc)
{
	qaws_curve_fitter* fitter;
	qaws_status status;
	if (!desc || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	/* (with parameters of its own a fitter would do without the points) */
	if (!desc->data_points && (desc->dimension == QAWS_DIMENSION_2D || desc->dimension == QAWS_DIMENSION_3D))
		return QAWS_STATUS_INVALID_ARGUMENT;
	status = qaws_curve_fitter_create(&fitter, desc);
	if (status == QAWS_STATUS_OK)
	{
		status = qaws_curve_fitter_solve(out_curve, fitter, desc->data_points);
		qaws_curve_fitter_destroy(fitter);
	}
	return status;
}

/* ========================================================================== */
/*  SVG path export                                                            */
/* ========================================================================== */

/* Safe snprintf into a bounded buffer, advancing the write position. */
typedef struct svg_buf
{
	char* data;
	unsigned int capacity;
	unsigned int pos;
} svg_buf;

static void svgbuf_append(svg_buf* b, char const* fmt, ...)
{
	va_list ap;
	int n;
	unsigned int avail;
	if (b->pos + 1 >= b->capacity) return; /* need at least 1 byte + null */
	avail = b->capacity - b->pos;
	va_start(ap, fmt);
	n = vsnprintf(b->data + b->pos, (size_t)avail, fmt, ap);
	va_end(ap);
	if (n < 0)
	{
		/* MSVC: truncation returns -1. Mark buffer as full. */
		b->pos = b->capacity;
	}
	else if ((unsigned int)n >= avail)
	{
		/* C99: returns would-be length. Buffer was truncated. */
		b->pos = b->capacity;
	}
	else
	{
		b->pos += (unsigned int)n;
	}
}

/* Write M (move-to) command */
static void svg_emit_move(svg_buf* b, qaws_scalar x, qaws_scalar y)
{
	svgbuf_append(b, "M%.6g %.6g", (double)x, (double)y);
}

/* Write C (cubic bezier) command */
static void svg_emit_cubic(svg_buf* b,
	qaws_scalar x1, qaws_scalar y1,
	qaws_scalar x2, qaws_scalar y2,
	qaws_scalar x3, qaws_scalar y3)
{
	svgbuf_append(b, " C%.6g %.6g %.6g %.6g %.6g %.6g",
		(double)x1, (double)y1, (double)x2, (double)y2, (double)x3, (double)y3);
}

/* Write Q (quadratic bezier) command */
static void svg_emit_quadratic(svg_buf* b,
	qaws_scalar x1, qaws_scalar y1,
	qaws_scalar x2, qaws_scalar y2)
{
	svgbuf_append(b, " Q%.6g %.6g %.6g %.6g",
		(double)x1, (double)y1, (double)x2, (double)y2);
}

/* Write L (line-to) command */
static void svg_emit_line(svg_buf* b, qaws_scalar x, qaws_scalar y)
{
	svgbuf_append(b, " L%.6g %.6g", (double)x, (double)y);
}

/* ---- Export strategies per family ---- */

/* Bezier: direct mapping. Degree 1=L, 2=Q, 3=C, higher=approx */
static qaws_status svg_export_bezier(qaws_curve const* curve, svg_buf* b)
{
	unsigned int deg = qaws_curve_get_degree(curve);
	qaws_vec2 cp[64];
	unsigned int n = 0;
	qaws_status s;

	s = qaws_bezier_get_control_points(cp, &n, curve, 64);
	if (s != QAWS_STATUS_OK) return s;

	svg_emit_move(b, cp[0].x, cp[0].y);

	if (deg == 1)
	{
		svg_emit_line(b, cp[1].x, cp[1].y);
	}
	else if (deg == 2)
	{
		svg_emit_quadratic(b, cp[1].x, cp[1].y, cp[2].x, cp[2].y);
	}
	else if (deg == 3)
	{
		svg_emit_cubic(b, cp[1].x, cp[1].y, cp[2].x, cp[2].y, cp[3].x, cp[3].y);
	}
	else
	{
		/* Higher degree: sample and fit cubic segments */
		unsigned int npts = 4 * deg;
		unsigned int i;
		qaws_eval_result_2d r;
		for (i = 1; i <= npts; i++)
		{
			qaws_scalar t = (qaws_scalar)i / (qaws_scalar)npts;
			qaws_curve_evaluate_2d(&r, curve, t, QAWS_EVAL_FLAG_POSITION);
			svg_emit_line(b, r.position.x, r.position.y);
		}
	}
	return QAWS_STATUS_OK;
}

/* Hermite: convert each span to cubic Bezier */
static qaws_status svg_export_hermite(qaws_curve const* curve, svg_buf* b)
{
	unsigned int span_count = qaws_curve_get_span_count(curve);
	unsigned int span;
	int first = 1;

	for (span = 0; span < span_count; span++)
	{
		qaws_curve* bez = NULL;
		qaws_vec2 cp[4];
		unsigned int n = 0;
		qaws_status s;

		s = qaws_curve_convert_hermite_to_bezier(&bez, curve, span);
		if (s != QAWS_STATUS_OK) return s;

		qaws_bezier_get_control_points(cp, &n, bez, 4);

		if (first)
		{
			svg_emit_move(b, cp[0].x, cp[0].y);
			first = 0;
		}
		svg_emit_cubic(b, cp[1].x, cp[1].y, cp[2].x, cp[2].y, cp[3].x, cp[3].y);
		qaws_curve_destroy(bez);
	}
	return QAWS_STATUS_OK;
}

/* Catmull-Rom: convert each span to cubic Bezier */
static qaws_status svg_export_catmull_rom(qaws_curve const* curve, svg_buf* b)
{
	unsigned int span_count = qaws_curve_get_span_count(curve);
	unsigned int span;
	int first = 1;

	for (span = 0; span < span_count; span++)
	{
		qaws_curve* bez = NULL;
		qaws_vec2 cp[4];
		unsigned int n = 0;
		qaws_status s;

		s = qaws_curve_convert_catmull_rom_to_bezier(&bez, curve, span);
		if (s != QAWS_STATUS_OK) return s;

		qaws_bezier_get_control_points(cp, &n, bez, 4);

		if (first)
		{
			svg_emit_move(b, cp[0].x, cp[0].y);
			first = 0;
		}
		svg_emit_cubic(b, cp[1].x, cp[1].y, cp[2].x, cp[2].y, cp[3].x, cp[3].y);
		qaws_curve_destroy(bez);
	}
	return QAWS_STATUS_OK;
}

/* Rational Bezier: quadratic = exact Q command, otherwise approximate */
static qaws_status svg_export_rational_bezier(qaws_curve const* curve, svg_buf* b,
	unsigned int sample_count)
{
	unsigned int deg = qaws_curve_get_degree(curve);

	if (deg == 2)
	{
		/* Rational quadratic maps to SVG Q only if w1=1 (non-rational case).
		   For general rational, we must approximate. */
	}

	/* Approximate via sampling */
	{
		qaws_range range = qaws_curve_get_parameter_range(curve);
		qaws_scalar len = range.max_value - range.min_value;
		unsigned int i;
		qaws_eval_result_2d r;

		qaws_curve_evaluate_2d(&r, curve, range.min_value, QAWS_EVAL_FLAG_POSITION);
		svg_emit_move(b, r.position.x, r.position.y);

		for (i = 1; i <= sample_count; i++)
		{
			qaws_scalar t = range.min_value + len * (qaws_scalar)i / (qaws_scalar)sample_count;
			qaws_curve_evaluate_2d(&r, curve, t, QAWS_EVAL_FLAG_POSITION);
			svg_emit_line(b, r.position.x, r.position.y);
		}
	}
	return QAWS_STATUS_OK;
}

/*
 * Generic fallback: sample curve, then fit piecewise cubic Bezier segments.
 * Uses cubic Hermite interpolation: at each segment boundary, evaluate
 * position and tangent, then derive Bezier CPs from the Hermite form.
 */
static qaws_status svg_export_sampled(qaws_curve const* curve, svg_buf* b,
	unsigned int sample_count)
{
	qaws_range range = qaws_curve_get_parameter_range(curve);
	qaws_scalar len = range.max_value - range.min_value;
	unsigned int seg_count;
	unsigned int i;
	qaws_eval_result_2d prev, curr;
	qaws_status s;

	if (sample_count < 4) sample_count = 4;
	/* We'll create segments: every 3 sample intervals = 1 cubic segment.
	   Actually, the simplest high-quality approach: evaluate position+tangent
	   at evenly spaced points, then each pair of consecutive points defines
	   a cubic Hermite segment that we convert to Bezier. */
	seg_count = sample_count;

	s = qaws_curve_evaluate_2d(&prev, curve,
		range.min_value, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	if (s != QAWS_STATUS_OK) return s;

	svg_emit_move(b, prev.position.x, prev.position.y);

	for (i = 1; i <= seg_count; i++)
	{
		qaws_scalar t = range.min_value + len * (qaws_scalar)i / (qaws_scalar)seg_count;
		qaws_scalar dt = len / (qaws_scalar)seg_count;
		qaws_vec2 b1, b2;

		s = qaws_curve_evaluate_2d(&curr, curve,
			t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (s != QAWS_STATUS_OK) return s;

		/* Hermite-to-Bezier: B1 = P0 + M0/(3), B2 = P1 - M1/(3)
		   where M0 = tangent * dt (scale to segment interval) */
		b1.x = prev.position.x + prev.d1.x * dt / (qaws_scalar)3;
		b1.y = prev.position.y + prev.d1.y * dt / (qaws_scalar)3;
		b2.x = curr.position.x - curr.d1.x * dt / (qaws_scalar)3;
		b2.y = curr.position.y - curr.d1.y * dt / (qaws_scalar)3;

		svg_emit_cubic(b, b1.x, b1.y, b2.x, b2.y,
			curr.position.x, curr.position.y);

		prev = curr;
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_curve_export_svg_path(
	char* out_path_data,
	unsigned int* out_length,
	qaws_curve const* curve,
	unsigned int capacity,
	unsigned int sample_count)
{
	svg_buf b;
	qaws_curve_kind kind;
	qaws_status s;

	if (!curve || !out_path_data || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;
	if (capacity == 0)
		return QAWS_STATUS_BUFFER_TOO_SMALL;
	if (sample_count == 0)
		sample_count = 64;

	b.data = out_path_data;
	b.capacity = capacity;
	b.pos = 0;
	b.data[0] = '\0';

	kind = qaws_curve_get_kind(curve);

	switch (kind)
	{
	case QAWS_CURVE_KIND_BEZIER:
		s = svg_export_bezier(curve, &b);
		break;
	case QAWS_CURVE_KIND_HERMITE:
		s = svg_export_hermite(curve, &b);
		break;
	case QAWS_CURVE_KIND_CATMULL_ROM:
		s = svg_export_catmull_rom(curve, &b);
		break;
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
		s = svg_export_rational_bezier(curve, &b, sample_count);
		break;
	default:
		/* All other families: sample + Hermite-to-Bezier fit */
		s = svg_export_sampled(curve, &b, sample_count);
		break;
	}

	/* Null-terminate */
	if (b.pos < b.capacity)
		b.data[b.pos] = '\0';
	else
		b.data[b.capacity - 1] = '\0';

	*out_length = b.pos;
	return s;
}

/* -------------------------------------------------------------------------- */
/*  Polyline export                                                           */
/* -------------------------------------------------------------------------- */

qaws_status qaws_polyline_export_2d(
	qaws_vec2* out_points,
	unsigned int* out_count,
	qaws_curve const* curve,
	unsigned int sample_count,
	qaws_polyline_sampling sampling)
{
	if (!curve || !out_points || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (sample_count < 2)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;

	if (sampling == QAWS_POLYLINE_CURVATURE)
	{
		return qaws_curve_sample_curvature_weighted_2d(
			out_points, out_count, curve, sample_count, sample_count);
	}
	else
	{
		qaws_range range;
		qaws_scalar t, dt;
		unsigned int i;

		range = qaws_curve_get_parameter_range(curve);
		dt = (range.max_value - range.min_value) / (qaws_scalar)(sample_count - 1);

		for (i = 0; i < sample_count; i++)
		{
			qaws_eval_result_2d r;
			qaws_status s;

			t = (i == sample_count - 1) ? range.max_value : range.min_value + dt * (qaws_scalar)i;
			s = qaws_curve_evaluate_2d(&r, curve, t, QAWS_EVAL_FLAG_POSITION);
			if (s != QAWS_STATUS_OK)
			{
				*out_count = i;
				return s;
			}
			out_points[i] = r.position;
		}

		*out_count = sample_count;
		return QAWS_STATUS_OK;
	}
}

qaws_status qaws_polyline_export_3d(
	qaws_vec3* out_points,
	unsigned int* out_count,
	qaws_curve const* curve,
	unsigned int sample_count,
	qaws_polyline_sampling sampling)
{
	if (!curve || !out_points || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (sample_count < 2)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_dimension(curve) != QAWS_DIMENSION_3D)
		return QAWS_STATUS_INVALID_DIMENSION;

	if (sampling == QAWS_POLYLINE_CURVATURE)
	{
		return qaws_curve_sample_curvature_weighted_3d(
			out_points, out_count, curve, sample_count, sample_count);
	}
	else
	{
		qaws_range range;
		qaws_scalar t, dt;
		unsigned int i;

		range = qaws_curve_get_parameter_range(curve);
		dt = (range.max_value - range.min_value) / (qaws_scalar)(sample_count - 1);

		for (i = 0; i < sample_count; i++)
		{
			qaws_eval_result_3d r;
			qaws_status s;

			t = (i == sample_count - 1) ? range.max_value : range.min_value + dt * (qaws_scalar)i;
			s = qaws_curve_evaluate_3d(&r, curve, t, QAWS_EVAL_FLAG_POSITION);
			if (s != QAWS_STATUS_OK)
			{
				*out_count = i;
				return s;
			}
			out_points[i] = r.position;
		}

		*out_count = sample_count;
		return QAWS_STATUS_OK;
	}
}

/* ========================================================================== */
/*  OBJ surface export                                                         */
/* ========================================================================== */

/* Safe snprintf into a bounded buffer, advancing the write position. */
typedef struct obj_buf
{
	char* data;
	unsigned int capacity;
	unsigned int pos;
} obj_buf;

static void objbuf_append(obj_buf* b, char const* fmt, ...)
{
	va_list ap;
	int n;
	unsigned int avail;
	if (b->pos + 1 >= b->capacity) return; /* need at least 1 byte + null */
	avail = b->capacity - b->pos;
	va_start(ap, fmt);
	n = vsnprintf(b->data + b->pos, (size_t)avail, fmt, ap);
	va_end(ap);
	if (n < 0)
	{
		/* MSVC: truncation returns -1. Mark buffer as full. */
		b->pos = b->capacity;
	}
	else if ((unsigned int)n >= avail)
	{
		/* C99: returns would-be length. Buffer was truncated. */
		b->pos = b->capacity;
	}
	else
	{
		b->pos += (unsigned int)n;
	}
}

qaws_status qaws_surface_export_obj(
	char* out_obj_data,
	unsigned int* out_length,
	qaws_surface const* surface,
	unsigned int capacity,
	unsigned int u_samples,
	unsigned int v_samples,
	int include_normals)
{
	obj_buf b;
	qaws_range ur, vr;
	qaws_scalar u_min, u_len, v_min, v_len;
	unsigned int ui, vi;
	unsigned int eval_flags;
	int flip = 0;

	/* --- Validation ---------------------------------------------------- */

	if (!surface || !out_obj_data || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (u_samples < 2 || v_samples < 2)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (capacity == 0)
		return QAWS_STATUS_BUFFER_TOO_SMALL;

	b.data = out_obj_data;
	b.capacity = capacity;
	b.pos = 0;
	b.data[0] = '\0';

	ur = qaws_surface_get_u_range(surface);
	vr = qaws_surface_get_v_range(surface);
	u_min = ur.min_value;
	u_len = ur.max_value - ur.min_value;
	v_min = vr.min_value;
	v_len = vr.max_value - vr.min_value;

	eval_flags = QAWS_SURFACE_EVAL_POSITION;
	if (include_normals)
		eval_flags |= QAWS_SURFACE_EVAL_NORMAL;

	/* --- Auto-detect normal orientation -------------------------------- */
	if (include_normals)
	{
		qaws_surface_eval_result rc, r00, r10, r01, r11, rv0, rv1;
		qaws_vec3 centroid;
		qaws_scalar dx, dy, dz, dot_val, gap, diag;

		memset(&rc, 0, sizeof(rc));
		memset(&r00, 0, sizeof(r00));
		memset(&r10, 0, sizeof(r10));
		memset(&r01, 0, sizeof(r01));
		memset(&r11, 0, sizeof(r11));
		memset(&rv0, 0, sizeof(rv0));
		memset(&rv1, 0, sizeof(rv1));

		qaws_surface_evaluate(&rc,
			surface,
			u_min + u_len * (qaws_scalar)0.5,
			v_min + v_len * (qaws_scalar)0.5, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
		qaws_surface_evaluate(&r00, surface, u_min,
			v_min, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&r10, surface, u_min + u_len,
			v_min, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&r01, surface, u_min,
			v_min + v_len, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&r11, surface, u_min + u_len,
			v_min + v_len, QAWS_SURFACE_EVAL_POSITION);

		/* V-closure: pipe/swept surfaces wrap in v */
		qaws_surface_evaluate(&rv0,
			surface, u_min + u_len * (qaws_scalar)0.5,
			v_min, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&rv1,
			surface, u_min + u_len * (qaws_scalar)0.5,
			v_min + v_len, QAWS_SURFACE_EVAL_POSITION);

		dx = rv1.position.x - rv0.position.x;
		dy = rv1.position.y - rv0.position.y;
		dz = rv1.position.z - rv0.position.z;
		gap = dx * dx + dy * dy + dz * dz;

		dx = r11.position.x - r00.position.x;
		dy = r11.position.y - r00.position.y;
		dz = r11.position.z - r00.position.z;
		diag = dx * dx + dy * dy + dz * dz;

		if (gap < diag * (qaws_scalar)0.0001 || gap < (qaws_scalar)1e-10)
		{
			flip = 1;
		}

		/* Centroid heuristic for open surfaces */
		if (!flip)
		{
			centroid.x = (r00.position.x + r10.position.x + r01.position.x + r11.position.x) * (qaws_scalar)0.25;
			centroid.y = (r00.position.y + r10.position.y + r01.position.y + r11.position.y) * (qaws_scalar)0.25;
			centroid.z = (r00.position.z + r10.position.z + r01.position.z + r11.position.z) * (qaws_scalar)0.25;

			dx = centroid.x - rc.position.x;
			dy = centroid.y - rc.position.y;
			dz = centroid.z - rc.position.z;

			dot_val = rc.normal.x * dx + rc.normal.y * dy + rc.normal.z * dz;
			if (dot_val > (qaws_scalar)0.01)
				flip = 1;
		}
	}

	/* --- Emit vertices ------------------------------------------------- */

	for (ui = 0; ui < u_samples; ui++)
	{
		qaws_scalar u = u_min + u_len * (qaws_scalar)ui / (qaws_scalar)(u_samples - 1);
		for (vi = 0; vi < v_samples; vi++)
		{
			qaws_scalar v = v_min + v_len * (qaws_scalar)vi / (qaws_scalar)(v_samples - 1);
			qaws_surface_eval_result r;
			memset(&r, 0, sizeof(r));
			qaws_surface_evaluate(&r, surface, u, v, eval_flags);
			objbuf_append(&b, "v %.6g %.6g %.6g\n",
				(double)r.position.x, (double)r.position.y, (double)r.position.z);
		}
	}

	/* --- Emit normals -------------------------------------------------- */

	if (include_normals)
	{
		qaws_scalar sign = flip ? (qaws_scalar)-1 : (qaws_scalar)1;
		for (ui = 0; ui < u_samples; ui++)
		{
			qaws_scalar u = u_min + u_len * (qaws_scalar)ui / (qaws_scalar)(u_samples - 1);
			for (vi = 0; vi < v_samples; vi++)
			{
				qaws_scalar v = v_min + v_len * (qaws_scalar)vi / (qaws_scalar)(v_samples - 1);
				qaws_surface_eval_result r;
				memset(&r, 0, sizeof(r));
				qaws_surface_evaluate(&r, surface, u,
					v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
				objbuf_append(&b, "vn %.6g %.6g %.6g\n",
					(double)(r.normal.x * sign),
					(double)(r.normal.y * sign),
					(double)(r.normal.z * sign));
			}
		}
	}

	/* --- Emit triangle faces ------------------------------------------- */

	for (ui = 0; ui < u_samples - 1; ui++)
	{
		for (vi = 0; vi < v_samples - 1; vi++)
		{
			/* OBJ is 1-indexed */
			unsigned int v00 = 1 + ui * v_samples + vi;
			unsigned int v01 = v00 + 1;
			unsigned int v10 = v00 + v_samples;
			unsigned int v11 = v10 + 1;

			if (include_normals)
			{
				if (flip)
				{
					objbuf_append(&b, "f %u//%u %u//%u %u//%u\n",
						v00, v00, v01, v01, v10, v10);
					objbuf_append(&b, "f %u//%u %u//%u %u//%u\n",
						v01, v01, v11, v11, v10, v10);
				}
				else
				{
					objbuf_append(&b, "f %u//%u %u//%u %u//%u\n",
						v00, v00, v10, v10, v01, v01);
					objbuf_append(&b, "f %u//%u %u//%u %u//%u\n",
						v10, v10, v11, v11, v01, v01);
				}
			}
			else
			{
				if (flip)
				{
					objbuf_append(&b, "f %u %u %u\n", v00, v01, v10);
					objbuf_append(&b, "f %u %u %u\n", v01, v11, v10);
				}
				else
				{
					objbuf_append(&b, "f %u %u %u\n", v00, v10, v01);
					objbuf_append(&b, "f %u %u %u\n", v10, v11, v01);
				}
			}
		}
	}

	/* Null-terminate */
	if (b.pos < b.capacity)
		b.data[b.pos] = '\0';
	else
		b.data[b.capacity - 1] = '\0';

	*out_length = b.pos;
	return (b.pos >= b.capacity) ? QAWS_STATUS_BUFFER_TOO_SMALL : QAWS_STATUS_OK;
}
