#include "qaws_alloc.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_convert.h"
#include "qaws_bezier.h"
#include "qaws_hermite.h"
#include "qaws_catmull_rom.h"
#include "qaws_bspline.h"
#include "qaws_nurbs.h"
#include "qaws_inspect.h"
#include "qaws_surface.h"
#include "qaws_surface_nurbs.h"
#include "internal/qaws_internal_surface.h"
#include "qaws_platform.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_kinds.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* -------------------------------------------------------------------------- */
/*  Hermite to Bezier (per span)                                              */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_convert_hermite_to_bezier(
	qaws_curve **out_bezier,
	qaws_curve const *curve,
	unsigned int span_index)
{
	qaws_hermite_impl const *impl;
	unsigned int dim_count;
	qaws_scalar const *P0;
	qaws_scalar const *P1;
	qaws_scalar const *M0;
	qaws_scalar const *M1;
	qaws_scalar *cp;
	size_t cp_size;
	qaws_bezier_desc desc;
	qaws_status status;
	unsigned int d;

	if (!curve || !out_bezier)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_bezier = NULL;

	if (curve->kind != QAWS_CURVE_KIND_HERMITE)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	if (span_index >= curve->span_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	impl = (qaws_hermite_impl const *)curve->impl;
	dim_count = (unsigned int)curve->dimension;

	P0 = impl->points + span_index * dim_count;
	P1 = impl->points + (span_index + 1) * dim_count;
	M0 = impl->tangents + span_index * dim_count;
	M1 = impl->tangents + (span_index + 1) * dim_count;

	cp_size = qaws_internal_mul3(4, dim_count, sizeof(qaws_scalar));
	cp = (qaws_scalar *)qaws_internal_malloc(cp_size);
	if (!cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	for (d = 0; d < dim_count; d++) {
		cp[0 * dim_count + d] = P0[d];
		cp[1 * dim_count + d] = P0[d] + M0[d] / (qaws_scalar)3.0;
		cp[2 * dim_count + d] = P1[d] - M1[d] / (qaws_scalar)3.0;
		cp[3 * dim_count + d] = P1[d];
	}

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = 3;
	desc.control_points = cp;
	desc.control_point_count = 4;

	status = qaws_curve_create_bezier_ex(out_bezier, &desc, curve->allocator);
	qaws_internal_free(cp);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  Catmull-Rom to Bezier (per span)                                          */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_convert_catmull_rom_to_bezier(
	qaws_curve **out_bezier,
	qaws_curve const *curve,
	unsigned int span_index)
{
	qaws_catmull_rom_impl const *impl;
	unsigned int dim_count;
	qaws_scalar const *coeffs;
	qaws_scalar *cp;
	size_t cp_size;
	qaws_bezier_desc desc;
	qaws_status status;
	unsigned int d;

	if (!curve || !out_bezier)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_bezier = NULL;

	if (curve->kind != QAWS_CURVE_KIND_CATMULL_ROM)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	if (span_index >= curve->span_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	impl = (qaws_catmull_rom_impl const *)curve->impl;
	dim_count = (unsigned int)curve->dimension;

	cp_size = qaws_internal_mul3(4, dim_count, sizeof(qaws_scalar));
	cp = (qaws_scalar *)qaws_internal_malloc(cp_size);
	if (!cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/*
	 * Coefficients are stored per span as dim_count groups of 4 scalars.
	 * For dimension d: coeffs[d*4+0]=a, [d*4+1]=b, [d*4+2]=c, [d*4+3]=d_coeff
	 *
	 * Polynomial: P(t) = a*t^3 + b*t^2 + c*t + d_coeff  over [0,1]
	 *
	 * Hermite-to-Bezier mapping:
	 *   B0 = d_coeff
	 *   B1 = d_coeff + c/3
	 *   B2 = d_coeff + 2c/3 + b/3
	 *   B3 = a + b + c + d_coeff
	 */
	coeffs = impl->segment_coeffs + span_index * dim_count * 4;

	for (d = 0; d < dim_count; d++) {
		qaws_scalar a = coeffs[d * 4 + 0];
		qaws_scalar b = coeffs[d * 4 + 1];
		qaws_scalar c = coeffs[d * 4 + 2];
		qaws_scalar d_coeff = coeffs[d * 4 + 3];

		cp[0 * dim_count + d] = d_coeff;
		cp[1 * dim_count + d] = d_coeff + c / (qaws_scalar)3.0;
		cp[2 * dim_count + d] = d_coeff + (qaws_scalar)2.0 * c / (qaws_scalar)3.0
		                      + b / (qaws_scalar)3.0;
		cp[3 * dim_count + d] = a + b + c + d_coeff;
	}

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = 3;
	desc.control_points = cp;
	desc.control_point_count = 4;

	status = qaws_curve_create_bezier_ex(out_bezier, &desc, curve->allocator);
	qaws_internal_free(cp);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  Bezier to B-Spline                                                        */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_convert_bezier_to_bspline(
	qaws_curve **out_bspline,
	qaws_curve const *curve)
{
	qaws_bezier_impl const *impl;
	unsigned int degree;
	unsigned int knot_count;
	qaws_scalar *knots;
	qaws_bspline_desc desc;
	qaws_status status;
	unsigned int i;

	if (!curve || !out_bspline)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_bspline = NULL;

	if (curve->kind != QAWS_CURVE_KIND_BEZIER)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	impl = (qaws_bezier_impl const *)curve->impl;
	degree = curve->degree;

	/* Clamped knot vector: [0,...,0, 1,...,1] with (degree+1) repeats each */
	knot_count = 2 * (degree + 1);
	knots = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)knot_count, sizeof(qaws_scalar)));
	if (!knots)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	for (i = 0; i <= degree; i++)
		knots[i] = (qaws_scalar)0.0;
	for (i = degree + 1; i < knot_count; i++)
		knots[i] = (qaws_scalar)1.0;

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = degree;
	desc.control_points = impl->control_points;
	desc.control_point_count = impl->control_point_count;
	desc.knots = knots;
	desc.knot_count = knot_count;
	desc.is_uniform = 0;
	desc.is_closed = 0;

	status = qaws_curve_create_bspline_ex(out_bspline, &desc, curve->allocator);
	qaws_internal_free(knots);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  B-Spline to NURBS                                                         */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_convert_bspline_to_nurbs(
	qaws_curve **out_nurbs,
	qaws_curve const *curve)
{
	qaws_bspline_impl const *impl;
	unsigned int cp_count;
	qaws_scalar *weights;
	qaws_nurbs_desc desc;
	qaws_status status;
	unsigned int i;

	if (!curve || !out_nurbs)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_nurbs = NULL;

	if (curve->kind != QAWS_CURVE_KIND_BSPLINE)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	impl = (qaws_bspline_impl const *)curve->impl;
	cp_count = impl->control_point_count;

	/* All weights = 1.0 for a non-rational B-Spline */
	weights = (qaws_scalar *)qaws_internal_malloc(qaws_internal_mul2((size_t)cp_count, sizeof(qaws_scalar)));
	if (!weights)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	for (i = 0; i < cp_count; i++)
		weights[i] = (qaws_scalar)1.0;

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = curve->degree;
	desc.control_points = impl->control_points;
	desc.control_point_count = cp_count;
	desc.knots = impl->knots;
	desc.knot_count = impl->knot_count;
	desc.weights = weights;
	desc.weight_count = cp_count;
	desc.is_closed = 0;

	status = qaws_curve_create_nurbs_ex(out_nurbs, &desc, curve->allocator);
	qaws_internal_free(weights);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  Degree elevation (Bezier only)                                            */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_elevate_degree(
	qaws_curve **out_elevated,
	qaws_curve const *curve)
{
	qaws_bezier_impl const *impl;
	unsigned int n;
	unsigned int dim_count;
	unsigned int new_count;
	qaws_scalar *new_cp;
	size_t new_cp_size;
	qaws_bezier_desc desc;
	qaws_status status;
	unsigned int i, d;

	if (!curve || !out_elevated)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_elevated = NULL;

	if (curve->kind != QAWS_CURVE_KIND_BEZIER)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	impl = (qaws_bezier_impl const *)curve->impl;
	n = curve->degree;
	dim_count = (unsigned int)curve->dimension;
	new_count = n + 2;

	new_cp_size = qaws_internal_mul3(new_count, dim_count, sizeof(qaws_scalar));
	new_cp = (qaws_scalar *)qaws_internal_malloc(new_cp_size);
	if (!new_cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/* Q[0] = P[0] */
	for (d = 0; d < dim_count; d++)
		new_cp[0 * dim_count + d] = impl->control_points[0 * dim_count + d];

	/* Q[i] = (i/(n+1)) * P[i-1] + (1 - i/(n+1)) * P[i]  for i = 1..n */
	for (i = 1; i <= n; i++) {
		qaws_scalar alpha = (qaws_scalar)i / (qaws_scalar)(n + 1);
		qaws_scalar one_minus_alpha = (qaws_scalar)1.0 - alpha;
		for (d = 0; d < dim_count; d++) {
			new_cp[i * dim_count + d] =
				alpha * impl->control_points[(i - 1) * dim_count + d]
				+ one_minus_alpha * impl->control_points[i * dim_count + d];
		}
	}

	/* Q[n+1] = P[n] */
	for (d = 0; d < dim_count; d++)
		new_cp[(n + 1) * dim_count + d] = impl->control_points[n * dim_count + d];

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = n + 1;
	desc.control_points = new_cp;
	desc.control_point_count = new_count;

	status = qaws_curve_create_bezier_ex(out_elevated, &desc, curve->allocator);
	qaws_internal_free(new_cp);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  Helper: binomial coefficient C(n, k) using multiplicative formula         */
/* -------------------------------------------------------------------------- */

static double deg_reduce_binom(unsigned int n, unsigned int k)
{
	double result = 1.0;
	unsigned int i;

	if (k > n)
		return 0.0;
	if (k > n - k)
		k = n - k;

	for (i = 0; i < k; i++) {
		result *= (double)(n - i);
		result /= (double)(i + 1);
	}
	return result;
}

/* -------------------------------------------------------------------------- */
/*  Helper: Gaussian elimination with partial pivoting                        */
/*  Solves A * x = b in-place. A is sys_n x sys_n, b is sys_n x 1.           */
/*  On return, b contains the solution.                                       */
/*  Returns 0 on success, -1 on singular matrix.                              */
/* -------------------------------------------------------------------------- */

static int deg_reduce_gauss_solve(double *A, double *b, unsigned int sys_n)
{
	unsigned int col, row, i;

	for (col = 0; col < sys_n; col++) {
		/* Partial pivoting: find row with largest absolute value in column */
		unsigned int pivot_row = col;
		double pivot_val = fabs(A[col * sys_n + col]);

		for (row = col + 1; row < sys_n; row++) {
			double v = fabs(A[row * sys_n + col]);
			if (v > pivot_val) {
				pivot_val = v;
				pivot_row = row;
			}
		}

		if (pivot_val < 1e-30)
			return -1; /* singular */

		/* Swap rows if needed */
		if (pivot_row != col) {
			for (i = 0; i < sys_n; i++) {
				double tmp = A[col * sys_n + i];
				A[col * sys_n + i] = A[pivot_row * sys_n + i];
				A[pivot_row * sys_n + i] = tmp;
			}
			{
				double tmp = b[col];
				b[col] = b[pivot_row];
				b[pivot_row] = tmp;
			}
		}

		/* Eliminate below */
		for (row = col + 1; row < sys_n; row++) {
			double factor = A[row * sys_n + col] / A[col * sys_n + col];
			for (i = col; i < sys_n; i++)
				A[row * sys_n + i] -= factor * A[col * sys_n + i];
			b[row] -= factor * b[col];
		}
	}

	/* Back substitution */
	for (i = sys_n; i > 0; i--) {
		unsigned int idx = i - 1;
		unsigned int j;
		double sum = b[idx];

		for (j = idx + 1; j < sys_n; j++)
			sum -= A[idx * sys_n + j] * b[j];
		b[idx] = sum / A[idx * sys_n + idx];
	}

	return 0;
}

/* -------------------------------------------------------------------------- */
/*  Degree reduction (Bezier only, n -> n-1)                                  */
/*  Least-squares with endpoint interpolation.                                */
/* -------------------------------------------------------------------------- */

qaws_status qaws_curve_reduce_degree(
	qaws_curve **out_reduced,
	qaws_curve const *curve)
{
	qaws_bezier_impl const *impl;
	unsigned int n;       /* original degree */
	unsigned int m;       /* reduced degree = n - 1 */
	unsigned int dim_count;
	unsigned int new_count; /* m + 1 */
	qaws_scalar *new_cp;
	size_t new_cp_size;
	qaws_bezier_desc desc;
	qaws_status status;
	unsigned int i, j, k, d;
	unsigned int sys_n;   /* interior unknowns count = m - 1 */
	double *gram;         /* Gram matrix for interior points */
	double *cross_mat;    /* Cross-term matrix (m+1) x (n+1) */
	double *rhs;          /* RHS vector per dimension solve */
	double *A_copy;       /* working copy of Gram for each solve */

	if (!curve || !out_reduced)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_reduced = NULL;

	if (curve->kind != QAWS_CURVE_KIND_BEZIER)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	impl = (qaws_bezier_impl const *)curve->impl;
	n = curve->degree;
	dim_count = (unsigned int)curve->dimension;

	if (n < 2)
		return QAWS_STATUS_INVALID_DEGREE;

	m = n - 1;        /* reduced degree */
	new_count = m + 1; /* number of reduced control points */
	sys_n = m - 1;     /* number of interior unknowns (indices 1..m-1) */

	new_cp_size = qaws_internal_mul3(new_count, dim_count, sizeof(qaws_scalar));
	new_cp = (qaws_scalar *)qaws_internal_malloc(new_cp_size);
	if (!new_cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/* Endpoint interpolation: Q[0] = P[0], Q[m] = P[n] */
	for (d = 0; d < dim_count; d++) {
		new_cp[0 * dim_count + d] = impl->control_points[0 * dim_count + d];
		new_cp[m * dim_count + d] = impl->control_points[n * dim_count + d];
	}

	/* Special case: degree 2 -> 1. No interior points to solve. */
	if (sys_n == 0) {
		memset(&desc, 0, sizeof(desc));
		desc.dimension = curve->dimension;
		desc.degree = m;
		desc.control_points = new_cp;
		desc.control_point_count = new_count;
		status = qaws_curve_create_bezier_ex(out_reduced, &desc, curve->allocator);
		qaws_internal_free(new_cp);
		return status;
	}

	/*
	 * Build the full cross-term matrix Cross[i][k] for i in [0..m], k in [0..n].
	 * Cross[i][k] = <B_i^m, B_k^n> = C(m,i)*C(n,k) / ((m+n+1)*C(m+n, i+k))
	 *
	 * Note: m + n = (n-1) + n = 2n - 1, so denominator = 2n * C(2n-1, i+k).
	 */
	cross_mat = (double *)qaws_internal_malloc(qaws_internal_mul3(((size_t)(new_count)), ((size_t)(n + 1)), sizeof(double)));
	if (!cross_mat) {
		qaws_internal_free(new_cp);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i <= m; i++) {
		for (k = 0; k <= n; k++) {
			cross_mat[i * (n + 1) + k] =
				deg_reduce_binom(m, i) * deg_reduce_binom(n, k)
				/ ((double)(m + n + 1) * deg_reduce_binom(m + n, i + k));
		}
	}

	/*
	 * Build the interior Gram matrix: sys_n x sys_n.
	 * Gram[a][b] = <B_{a+1}^m, B_{b+1}^m>
	 *            = C(m, a+1)*C(m, b+1) / ((2m+1)*C(2m, a+1+b+1))
	 */
	gram = (double *)qaws_internal_malloc(qaws_internal_mul3(((size_t)(sys_n)), ((size_t)(sys_n)), sizeof(double)));
	if (!gram) {
		qaws_internal_free(cross_mat);
		qaws_internal_free(new_cp);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < sys_n; i++) {
		unsigned int gi = i + 1; /* actual index in reduced basis */
		for (j = 0; j < sys_n; j++) {
			unsigned int gj = j + 1;
			gram[i * sys_n + j] =
				deg_reduce_binom(m, gi) * deg_reduce_binom(m, gj)
				/ ((double)(2 * m + 1) * deg_reduce_binom(2 * m, gi + gj));
		}
	}

	/* Allocate workspace for RHS and Gram copy */
	rhs = (double *)qaws_internal_malloc(qaws_internal_mul2((size_t)sys_n, sizeof(double)));
	A_copy = (double *)qaws_internal_malloc(qaws_internal_mul3(((size_t)(sys_n)), ((size_t)(sys_n)), sizeof(double)));
	if (!rhs || !A_copy) {
		qaws_internal_free(A_copy);
		qaws_internal_free(rhs);
		qaws_internal_free(gram);
		qaws_internal_free(cross_mat);
		qaws_internal_free(new_cp);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Solve per dimension */
	for (d = 0; d < dim_count; d++) {
		/*
		 * RHS[a] = sum_{k=0}^{n} Cross[a+1][k] * P_k[d]
		 *        - Gram[a][0-1=skip] * Q_0[d]      (from fixing Q_0)
		 *        - Gram[a][sys_n-1+1-1=skip] * Q_m[d] (from fixing Q_m)
		 *
		 * More precisely:
		 * Full system: M * Q_interior = R_interior
		 * where R[a] = sum_k Cross[a+1][k]*P_k[d]
		 *            - M_full[a+1][0] * Q_0[d]
		 *            - M_full[a+1][m] * Q_m[d]
		 *
		 * M_full[i][j] = <B_i^m, B_j^m>
		 * M_full[a+1][0] = <B_{a+1}^m, B_0^m>
		 *   = C(m, a+1)*C(m, 0) / ((2m+1)*C(2m, a+1))
		 *   = C(m, a+1) / ((2m+1)*C(2m, a+1))
		 * M_full[a+1][m] = <B_{a+1}^m, B_m^m>
		 *   = C(m, a+1)*C(m, m) / ((2m+1)*C(2m, a+1+m))
		 *   = C(m, a+1) / ((2m+1)*C(2m, a+1+m))
		 */
		double Q0d = (double)impl->control_points[0 * dim_count + d];
		double Qmd = (double)impl->control_points[n * dim_count + d];

		for (i = 0; i < sys_n; i++) {
			unsigned int gi = i + 1;
			double sum = 0.0;
			double gram_i0, gram_im;

			/* Cross-term contribution */
			for (k = 0; k <= n; k++)
				sum += cross_mat[gi * (n + 1) + k]
				       * (double)impl->control_points[k * dim_count + d];

			/* Subtract endpoint contributions from Gram */
			gram_i0 = deg_reduce_binom(m, gi) * deg_reduce_binom(m, 0)
			          / ((double)(2 * m + 1) * deg_reduce_binom(2 * m, gi + 0));
			gram_im = deg_reduce_binom(m, gi) * deg_reduce_binom(m, m)
			          / ((double)(2 * m + 1) * deg_reduce_binom(2 * m, gi + m));

			rhs[i] = sum - gram_i0 * Q0d - gram_im * Qmd;
		}

		/* Copy Gram matrix (solver modifies it in-place) */
		memcpy(A_copy, gram, (size_t)(sys_n) * (size_t)(sys_n) * sizeof(double));

		/* Solve */
		if (deg_reduce_gauss_solve(A_copy, rhs, sys_n) != 0) {
			qaws_internal_free(A_copy);
			qaws_internal_free(rhs);
			qaws_internal_free(gram);
			qaws_internal_free(cross_mat);
			qaws_internal_free(new_cp);
			return QAWS_STATUS_NUMERICAL_FAILURE;
		}

		/* Store interior control points */
		for (i = 0; i < sys_n; i++)
			new_cp[(i + 1) * dim_count + d] = (qaws_scalar)rhs[i];
	}

	qaws_internal_free(A_copy);
	qaws_internal_free(rhs);
	qaws_internal_free(gram);
	qaws_internal_free(cross_mat);

	memset(&desc, 0, sizeof(desc));
	desc.dimension = curve->dimension;
	desc.degree = m;
	desc.control_points = new_cp;
	desc.control_point_count = new_count;

	status = qaws_curve_create_bezier_ex(out_reduced, &desc, curve->allocator);
	qaws_internal_free(new_cp);
	return status;
}

/* -------------------------------------------------------------------------- */
/*  One NURBS for any curve with an exact form                                */
/* -------------------------------------------------------------------------- */

/* Every family is read as a chain of rational Bezier pieces in homogeneous
   form ((w x, w y, [w z], w) per point), each on its own parameter interval;
   the chain is then raised to one degree and written as one knot vector. */
typedef struct nf_pieces
{
	unsigned int hd;          /* scalars per homogeneous point */
	unsigned int count, cap;
	unsigned int* degree;
	size_t* first;            /* each piece's first point in h */
	qaws_scalar* t;           /* each piece's interval, 2 scalars */
	qaws_scalar* h;
	size_t used, room;        /* points */
	qaws_status status;
} nf_pieces;

/* Room for a piece of `degree` on [t0, t1]; NULL on failure (status set). */
static qaws_scalar* nf_add(nf_pieces* L, unsigned int degree, qaws_scalar t0, qaws_scalar t1)
{
	if (L->status != QAWS_STATUS_OK)
		return NULL;
	if (L->count == L->cap)
	{
		unsigned int cap = L->cap ? 2 * L->cap : 16;
		unsigned int* dg = (unsigned int*)qaws_internal_realloc(L->degree, sizeof(unsigned int) * cap);
		size_t* fi;
		qaws_scalar* tt;
		if (dg) L->degree = dg;
		fi = dg ? (size_t*)qaws_internal_realloc(L->first, sizeof(size_t) * cap) : NULL;
		if (fi) L->first = fi;
		tt = fi ? (qaws_scalar*)qaws_internal_realloc(L->t, sizeof(qaws_scalar) * 2 * cap) : NULL;
		if (!tt) { L->status = QAWS_STATUS_ALLOCATION_FAILURE; return NULL; }
		L->t = tt;
		L->cap = cap;
	}
	if (L->used + degree + 1 > L->room)
	{
		size_t room = 2 * L->room + degree + 1 + 64;
		qaws_scalar* h = (qaws_scalar*)qaws_internal_realloc(L->h, sizeof(qaws_scalar) * L->hd * room);
		if (!h) { L->status = QAWS_STATUS_ALLOCATION_FAILURE; return NULL; }
		L->h = h;
		L->room = room;
	}
	L->degree[L->count] = degree;
	L->first[L->count] = L->used;
	L->t[2 * L->count] = t0;
	L->t[2 * L->count + 1] = t1;
	L->count++;
	L->used += degree + 1;
	return L->h + L->first[L->count - 1] * L->hd;
}

static qaws_status nf_span_point(qaws_curve const* c, unsigned int span, qaws_scalar u, qaws_scalar* out)
{
	qaws_status s;
	if (c->dimension == QAWS_DIMENSION_2D)
	{
		qaws_eval_result_2d r;
		s = c->vtable->eval_span_2d(c, span, u, QAWS_EVAL_FLAG_POSITION, &r);
		out[0] = r.position.x; out[1] = r.position.y;
	}
	else
	{
		qaws_eval_result_3d r;
		s = c->vtable->eval_span_3d(c, span, u, QAWS_EVAL_FLAG_POSITION, &r);
		out[0] = r.position.x; out[1] = r.position.y; out[2] = r.position.z;
	}
	return s;
}

/* A family whose spans are polynomials of the curve's degree in the local
   parameter: each span's Bezier interpolated at the Chebyshev-Lobatto nodes
   (the ends are the span's own end points, so neighbours meet exactly). */
static void nf_polynomial_spans(nf_pieces* L, qaws_curve const* c)
{
	unsigned int d = c->degree, dim = L->hd - 1, n = d + 1, s, i, j, k;
	double M[32 * 32], R[32 * 3], u[32];
	if (d < 1 || d > 31) { L->status = QAWS_STATUS_UNSUPPORTED_OPERATION; return; }
	for (i = 0; i < n; i++)
		u[i] = i == 0 ? 0.0 : i == d ? 1.0 : 0.5 * (1.0 - cos(3.14159265358979323846 * (double)i / (double)d));
	for (s = 0; s < c->span_count && L->status == QAWS_STATUS_OK; s++)
	{
		qaws_scalar t0 = c->span_boundaries[s], t1 = c->span_boundaries[s + 1], p[3];
		qaws_scalar* out;
		if (!(t1 > t0))
			continue;
		for (i = 0; i < n; i++)
		{
			double binom = 1.0;
			qaws_status st = nf_span_point(c, s, (qaws_scalar)u[i], p);
			if (st != QAWS_STATUS_OK) { L->status = st; return; }
			for (k = 0; k < dim; k++)
				R[i * 3 + k] = (double)p[k];
			for (j = 0; j < n; j++)
			{
				M[i * n + j] = binom * pow(u[i], (double)j) * pow(1.0 - u[i], (double)(d - j));
				binom = binom * (double)(d - j) / (double)(j + 1);
			}
		}
		/* Gaussian elimination, partial pivoting */
		for (j = 0; j < n; j++)
		{
			unsigned int piv = j;
			for (i = j + 1; i < n; i++)
				if (fabs(M[i * n + j]) > fabs(M[piv * n + j])) piv = i;
			if (piv != j)
			{
				for (k = 0; k < n; k++) { double x = M[j * n + k]; M[j * n + k] = M[piv * n + k]; M[piv * n + k] = x; }
				for (k = 0; k < 3; k++) { double x = R[j * 3 + k]; R[j * 3 + k] = R[piv * 3 + k]; R[piv * 3 + k] = x; }
			}
			for (i = j + 1; i < n; i++)
			{
				double f = M[i * n + j] / M[j * n + j];
				if (f == 0.0) continue;
				for (k = j; k < n; k++) M[i * n + k] -= f * M[j * n + k];
				for (k = 0; k < dim; k++) R[i * 3 + k] -= f * R[j * 3 + k];
			}
		}
		for (j = n; j-- > 0;)
			for (k = 0; k < dim; k++)
			{
				double x = R[j * 3 + k];
				for (i = j + 1; i < n; i++) x -= M[j * n + i] * R[i * 3 + k];
				R[j * 3 + k] = x / M[j * n + j];
			}
		if (!(out = nf_add(L, d, t0, t1)))
			return;
		for (i = 0; i < n; i++)
		{
			for (k = 0; k < dim; k++)
				out[i * L->hd + k] = (qaws_scalar)R[i * 3 + k];
			out[i * L->hd + dim] = (qaws_scalar)1;
		}
		/* the ends exactly as evaluated */
		nf_span_point(c, s, (qaws_scalar)0, out);
		nf_span_point(c, s, (qaws_scalar)1, out + d * L->hd);
	}
}

/* A B-spline (weights NULL) or NURBS split into its Bezier pieces: every knot
   of the domain raised to multiplicity degree by knot insertion. */
static void nf_spline(nf_pieces* L, unsigned int p, unsigned int n, qaws_scalar const* cp, qaws_scalar const* w,
	qaws_scalar const* knots)
{
	unsigned int hd = L->hd, dim = hd - 1, k;
	size_t cap = (size_t)n + (size_t)p * ((size_t)n + p + 1) + 1, np = n, m = (size_t)n + p + 1, i, j;
	qaws_scalar *P = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * hd * (cap + 1));
	qaws_scalar *U = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * (cap + p + 2));
	qaws_scalar hi = knots[n], v;
	if (!P || !U)
	{
		qaws_internal_free(P); qaws_internal_free(U);
		L->status = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	for (i = 0; i < n; i++)
	{
		qaws_scalar wi = w ? w[i] : (qaws_scalar)1;
		for (k = 0; k < dim; k++) P[i * hd + k] = cp[i * dim + k] * wi;
		P[i * hd + dim] = wi;
	}
	memcpy(U, knots, sizeof(qaws_scalar) * m);
	v = U[p];
	for (;;)
	{
		size_t lo = 0, last = 0, s;
		while (U[lo] < v) lo++;
		for (last = lo; last + 1 < m && U[last + 1] == v; last++) {}
		for (s = last - lo + 1; s < p; s++)
		{
			/* insert v once: span `last`, multiplicity s (Boehm) */
			for (i = np; i > last - s; i--)
				memcpy(&P[i * hd], &P[(i - 1) * hd], sizeof(qaws_scalar) * hd);
			for (i = last - s; i >= last - p + 1 && i > 0; i--)
			{
				qaws_scalar a = (v - U[i]) / (U[i + p] - U[i]);
				for (k = 0; k < hd; k++)
					P[i * hd + k] = a * P[i * hd + k] + (1 - a) * P[(i - 1) * hd + k];
			}
			for (j = m; j > last + 1; j--) U[j] = U[j - 1];
			U[last + 1] = v;
			m++, np++, last++;
		}
		if (v >= hi)
			break;
		while (U[last + 1] == v) last++;
		v = U[last + 1];
		if (v > hi) v = hi;
	}
	for (i = p; i < np && L->status == QAWS_STATUS_OK; i++)
	{
		qaws_scalar* out;
		if (!(U[i] < U[i + 1]) || U[i] < knots[p] || U[i + 1] > hi)
			continue;
		if ((out = nf_add(L, p, U[i], U[i + 1])) != NULL)
			memcpy(out, &P[(i - p) * hd], sizeof(qaws_scalar) * hd * (p + 1));
	}
	qaws_internal_free(P);
	qaws_internal_free(U);
}

/* Arcs: each segment as rational quadratics of at most a quarter turn, the
   segment's parameter interval split evenly among them. */
static void nf_arc(nf_pieces* L, qaws_curve const* c)
{
	qaws_arc_impl const* impl = (qaws_arc_impl const*)c->impl;
	unsigned int dim = L->hd - 1, s, j, k;
	for (s = 0; s < impl->segment_count && L->status == QAWS_STATUS_OK; s++)
	{
		qaws_arc_segment const* g = &impl->segments[s];
		qaws_scalar ax[3] = { 1, 0, 0 }, ay[3] = { 0, 1, 0 };
		double sweep = (double)g->angle_end - (double)g->angle_start;
		/* a quarter turn given in floats can round a little past it */
		unsigned int m = (unsigned int)ceil(fabs(sweep) / (3.14159265358979323846 / 2) * (1 - 1e-6));
		qaws_scalar t0 = c->span_boundaries[s], t1 = c->span_boundaries[s + 1];
		if (m < 1) m = 1;
		if (dim == 3)
			for (k = 0; k < 3; k++) ax[k] = g->axis_u[k], ay[k] = g->axis_v[k];
		for (j = 0; j < m; j++)
		{
			double a0 = g->angle_start + sweep * j / m, a1 = j + 1 == m ? (double)g->angle_end : g->angle_start + sweep * (j + 1) / m;
			double half = 0.5 * (a1 - a0), mid = a0 + half, cw = cos(half);
			qaws_scalar* out = nf_add(L, 2, j == 0 ? t0 : t0 + (t1 - t0) * (qaws_scalar)j / (qaws_scalar)m,
				j + 1 == m ? t1 : t0 + (t1 - t0) * (qaws_scalar)(j + 1) / (qaws_scalar)m);
			if (!out)
				return;
			for (k = 0; k < dim; k++)
			{
				out[k] = g->center[k] + g->radius * (qaws_scalar)(cos(a0) * ax[k] + sin(a0) * ay[k]);
				out[L->hd + k] = (qaws_scalar)cw * g->center[k] + g->radius * (qaws_scalar)(cos(mid) * ax[k] + sin(mid) * ay[k]);
				out[2 * L->hd + k] = g->center[k] + g->radius * (qaws_scalar)(cos(a1) * ax[k] + sin(a1) * ay[k]);
			}
			out[dim] = 1, out[L->hd + dim] = (qaws_scalar)cw, out[2 * L->hd + dim] = 1;
		}
	}
}

static void nf_collect(nf_pieces* L, qaws_curve const* c, qaws_scalar ta, qaws_scalar tb)
{
	unsigned int start = L->count, i, k, dim = L->hd - 1;
	qaws_scalar r0 = c->parameter_range.min_value, r1 = c->parameter_range.max_value;
	if (L->status != QAWS_STATUS_OK)
		return;
	switch (c->kind)
	{
	case QAWS_CURVE_KIND_BEZIER:
	{
		qaws_bezier_impl const* b = (qaws_bezier_impl const*)c->impl;
		qaws_scalar* out = nf_add(L, b->control_point_count - 1, r0, r1);
		for (i = 0; out && i < b->control_point_count; i++)
		{
			for (k = 0; k < dim; k++) out[i * L->hd + k] = b->control_points[i * dim + k];
			out[i * L->hd + dim] = 1;
		}
		break;
	}
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
	{
		qaws_rational_bezier_impl const* b = (qaws_rational_bezier_impl const*)c->impl;
		qaws_scalar* out = nf_add(L, b->control_point_count - 1, r0, r1);
		if (out)
			memcpy(out, b->weighted_points, sizeof(qaws_scalar) * L->hd * b->control_point_count);
		break;
	}
	case QAWS_CURVE_KIND_BSPLINE:
	{
		qaws_bspline_impl const* b = (qaws_bspline_impl const*)c->impl;
		nf_spline(L, c->degree, b->control_point_count, b->control_points, NULL, b->knots);
		break;
	}
	case QAWS_CURVE_KIND_NURBS:
	{
		qaws_nurbs_impl const* b = (qaws_nurbs_impl const*)c->impl;
		nf_spline(L, c->degree, b->control_point_count, b->control_points, b->weights, b->knots);
		break;
	}
	case QAWS_CURVE_KIND_HERMITE:
	case QAWS_CURVE_KIND_CATMULL_ROM:
	case QAWS_CURVE_KIND_TRAJECTORY:
	case QAWS_CURVE_KIND_SUBDIVISION:
	case QAWS_CURVE_KIND_POLYNOMIAL:
		nf_polynomial_spans(L, c);
		break;
	case QAWS_CURVE_KIND_ARC:
		nf_arc(L, c);
		break;
	case QAWS_CURVE_KIND_COMPOSITE:
	{
		qaws_composite_impl const* b = (qaws_composite_impl const*)c->impl;
		for (i = 0; i < b->segment_count; i++)
			nf_collect(L, b->segments[i], c->span_boundaries[i], c->span_boundaries[i + 1]);
		break;
	}
	case QAWS_CURVE_KIND_VIEW:
	{
		qaws_curve* owned = NULL;
		qaws_status st = qaws_internal_curve_view_copy(&owned, c);
		if (st != QAWS_STATUS_OK) { L->status = st; return; }
		nf_collect(L, owned, ta, tb);
		qaws_curve_destroy(owned);
		return;
	}
	default:
		L->status = QAWS_STATUS_UNSUPPORTED_OPERATION;
		return;
	}
	/* the pieces from the curve's own range onto [ta, tb] */
	if (ta != r0 || tb != r1)
		for (i = 2 * start; i < 2 * L->count; i++)
			L->t[i] = L->t[i] == r0 ? ta : L->t[i] == r1 ? tb : ta + (L->t[i] - r0) / (r1 - r0) * (tb - ta);
}

/* The chain as one NURBS: every piece raised to the highest degree; a piece
   starting where the last ended shares that point (its weights scaled to the
   last one's end weight, which leaves its curve unchanged) behind a knot of
   multiplicity degree, otherwise a knot of multiplicity degree + 1. Out:
   *out_h homogeneous points and *out_knots, from qaws_internal_malloc. */
static qaws_status nf_assemble(nf_pieces* L, unsigned int* out_degree, unsigned int* out_count, qaws_scalar** out_h,
	qaws_scalar** out_knots)
{
	unsigned int hd = L->hd, dim = hd - 1, p = 1, i, j, k, e, d;
	size_t np = 0, nk = 0, q;
	qaws_scalar *H, *K, *buf, lo[3] = { 0, 0, 0 }, hi[3] = { 0, 0, 0 }, tol = 0;
	for (i = 0; i < L->count; i++)
		if (L->degree[i] > p) p = L->degree[i];
	H = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * hd * ((size_t)L->count * (p + 1) + (p + 2)));
	K = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)L->count * (p + 1) + p + 2));
	if (!H || !K)
	{
		qaws_internal_free(H); qaws_internal_free(K);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	buf = H + hd * (size_t)L->count * (p + 1);   /* room for one elevation step's carry */
	for (q = 0; q < L->used; q++)
		for (k = 0; k < dim; k++)
		{
			qaws_scalar x = L->h[q * hd + k] / L->h[q * hd + dim];
			if (q == 0 || x < lo[k]) lo[k] = x;
			if (q == 0 || x > hi[k]) hi[k] = x;
		}
	for (k = 0; k < dim; k++)
		tol += (hi[k] - lo[k]) * (hi[k] - lo[k]);
#if QAWS_SCALAR_IS_FLOAT
	tol = (qaws_scalar)sqrt((double)tol) * (qaws_scalar)1e-6;
#else
	tol = (qaws_scalar)sqrt((double)tol) * (qaws_scalar)1e-12;
#endif
	for (i = 0; i < L->count; i++)
	{
		qaws_scalar* src = L->h + L->first[i] * hd;
		qaws_scalar* cur = H + np * hd;   /* written in place, then elevated */
		int joined = 0;
		memmove(cur, src, sizeof(qaws_scalar) * hd * (L->degree[i] + 1));
		for (d = L->degree[i]; d < p; d++)
		{
			/* Q_j = j/(d+1) P_(j-1) + (1 - j/(d+1)) P_j, j = 0..d+1 (backwards, in place) */
			memcpy(buf, &cur[d * hd], sizeof(qaws_scalar) * hd);
			for (j = d; j >= 1; j--)
			{
				qaws_scalar a = (qaws_scalar)j / (qaws_scalar)(d + 1);
				for (k = 0; k < hd; k++)
					cur[j * hd + k] = a * cur[(j - 1) * hd + k] + (1 - a) * cur[j * hd + k];
			}
			memcpy(&cur[(d + 1) * hd], buf, sizeof(qaws_scalar) * hd);
		}
		if (i > 0)
		{
			qaws_scalar const* prev = cur - hd;
			qaws_scalar dist = 0;
			for (k = 0; k < dim; k++)
			{
				qaws_scalar x = prev[k] / prev[dim] - cur[k] / cur[dim];
				dist += x * x;
			}
			joined = (qaws_scalar)sqrt((double)dist) <= tol;
		}
		if (joined)
		{
			qaws_scalar f = (cur - hd)[dim] / cur[dim];
			for (j = 1; j <= p; j++)
				for (k = 0; k < hd; k++)
					cur[(j - 1) * hd + k] = cur[j * hd + k] * f;
			np += p;
			for (e = 0; e < p; e++) K[nk++] = L->t[2 * i];
		}
		else
		{
			np += p + 1;
			for (e = 0; e <= p; e++) K[nk++] = L->t[2 * i];
		}
	}
	for (e = 0; e <= p; e++) K[nk++] = L->t[2 * L->count - 1];
	*out_degree = p;
	*out_count = (unsigned int)np;
	*out_h = H;
	*out_knots = K;
	return QAWS_STATUS_OK;
}

static void nf_free(nf_pieces* L)
{
	qaws_internal_free(L->degree); qaws_internal_free(L->first); qaws_internal_free(L->t); qaws_internal_free(L->h);
}

qaws_status qaws_curve_get_nurbs_form(
	qaws_curve_nurbs_form* io_form,
	qaws_curve const* curve)
{
	unsigned int dim, degree = 0, count = 0, i, k;
	qaws_scalar *H = NULL, *K = NULL;
	nf_pieces L;
	qaws_status st;

	if (!io_form || !curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	dim = (unsigned int)curve->dimension;
	io_form->dimension = curve->dimension;

	/* a spline as it is: its own knots */
	if (curve->kind == QAWS_CURVE_KIND_BSPLINE || curve->kind == QAWS_CURVE_KIND_NURBS)
	{
		int rational = curve->kind == QAWS_CURVE_KIND_NURBS;
		qaws_scalar const* cp = rational ? ((qaws_nurbs_impl const*)curve->impl)->control_points : ((qaws_bspline_impl const*)curve->impl)->control_points;
		qaws_scalar const* kn = rational ? ((qaws_nurbs_impl const*)curve->impl)->knots : ((qaws_bspline_impl const*)curve->impl)->knots;
		qaws_scalar const* w = rational ? ((qaws_nurbs_impl const*)curve->impl)->weights : NULL;
		count = rational ? ((qaws_nurbs_impl const*)curve->impl)->control_point_count : ((qaws_bspline_impl const*)curve->impl)->control_point_count;
		io_form->degree = curve->degree;
		io_form->point_count = count;
		io_form->knot_count = count + curve->degree + 1;
		if (io_form->control_points) memcpy(io_form->control_points, cp, sizeof(qaws_scalar) * dim * count);
		for (i = 0; io_form->weights && i < count; i++) io_form->weights[i] = w ? w[i] : (qaws_scalar)1;
		if (io_form->knots) memcpy(io_form->knots, kn, sizeof(qaws_scalar) * io_form->knot_count);
		return QAWS_STATUS_OK;
	}

	memset(&L, 0, sizeof L);
	L.hd = dim + 1;
	L.status = QAWS_STATUS_OK;
	nf_collect(&L, curve, curve->parameter_range.min_value, curve->parameter_range.max_value);
	st = L.status;
	if (st == QAWS_STATUS_OK && L.count == 0)
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK)
		st = nf_assemble(&L, &degree, &count, &H, &K);
	nf_free(&L);
	if (st != QAWS_STATUS_OK)
		return st;
	io_form->degree = degree;
	io_form->point_count = count;
	io_form->knot_count = count + degree + 1;
	for (i = 0; i < count; i++)
	{
		qaws_scalar w = H[i * (dim + 1) + dim];
		for (k = 0; io_form->control_points && k < dim; k++)
			io_form->control_points[i * dim + k] = H[i * (dim + 1) + k] / w;
		if (io_form->weights)
			io_form->weights[i] = w;
	}
	if (io_form->knots)
		memcpy(io_form->knots, K, sizeof(qaws_scalar) * io_form->knot_count);
	qaws_internal_free(H);
	qaws_internal_free(K);
	return QAWS_STATUS_OK;
}

qaws_status qaws_curve_approximate_nurbs(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar tolerance)
{
	qaws_curve_nurbs_form form;
	qaws_nurbs_desc d;
	qaws_scalar* data;
	qaws_status st;

	if (!out_curve || !curve || !(tolerance > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	memset(&form, 0, sizeof form);
	st = qaws_curve_get_nurbs_form(&form, curve);
	if (st == QAWS_STATUS_UNSUPPORTED_OPERATION)
		/* the fit is checked at three probes per piece: a quarter of the tolerance kept as margin */
		return qaws_internal_curve_fit_cubic_within(out_curve, curve, curve->parameter_range.min_value,
			curve->parameter_range.max_value, tolerance * (qaws_scalar)0.25);
	if (st != QAWS_STATUS_OK)
		return st;
	data = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)form.point_count * ((unsigned int)form.dimension + 1) + form.knot_count));
	if (!data)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	form.control_points = data;
	form.weights = data + (size_t)form.point_count * (unsigned int)form.dimension;
	form.knots = form.weights + form.point_count;
	st = qaws_curve_get_nurbs_form(&form, curve);
	if (st == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof d);
		d.dimension = form.dimension;
		d.degree = form.degree;
		d.control_points = form.control_points;
		d.control_point_count = form.point_count;
		d.knots = form.knots;
		d.knot_count = form.knot_count;
		d.weights = form.weights;
		d.weight_count = form.point_count;
		st = qaws_curve_create_nurbs_ex(out_curve, &d, curve->allocator);
	}
	qaws_internal_free(data);
	return st;
}

/* the surface from a form held in one block (control points, weights, knots after the counting call) */
static qaws_status cv_surface_from_form(qaws_surface** out, qaws_surface const* surface, qaws_surface_nurbs_form* form,
	qaws_internal_spline_space const* su, qaws_internal_spline_space const* sv)
{
	size_t n = (size_t)form->u_point_count * form->v_point_count;
	qaws_surface_nurbs_desc d;
	void* data = qaws_internal_malloc(sizeof(qaws_vec3) * n + sizeof(qaws_scalar) * (n + form->u_knot_count + form->v_knot_count));
	qaws_status st;
	if (!data)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	form->control_points = (qaws_vec3*)data;
	form->weights = (qaws_scalar*)(form->control_points + n);
	form->u_knots = form->weights + n;
	form->v_knots = form->u_knots + form->u_knot_count;
	st = su ? qaws_internal_surface_fit_space(form, surface, su, sv) : qaws_surface_get_nurbs_form(form, surface);
	if (st == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof d);
		d.u_degree = form->u_degree, d.v_degree = form->v_degree;
		d.control_points = form->control_points, d.u_point_count = form->u_point_count, d.v_point_count = form->v_point_count;
		d.weights = form->weights;
		d.u_knots = form->u_knots, d.u_knot_count = form->u_knot_count, d.v_knots = form->v_knots, d.v_knot_count = form->v_knot_count;
		st = qaws_surface_create_nurbs_ex(out, &d, surface->allocator);
	}
	qaws_internal_free(data);
	memset(form, 0, sizeof *form);
	return st;
}

qaws_status qaws_surface_approximate_nurbs(
	qaws_surface** out_surface,
	qaws_surface const* surface,
	qaws_scalar tolerance)
{
	qaws_surface_nurbs_form form;
	qaws_status st;
	unsigned int spans;
	double u0, du, v0, dv;
	if (!out_surface || !surface || !(tolerance > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_surface = NULL;
	memset(&form, 0, sizeof form);
	st = qaws_surface_get_nurbs_form(&form, surface);
	if (st != QAWS_STATUS_UNSUPPORTED_OPERATION)
		return st == QAWS_STATUS_OK ? cv_surface_from_form(out_surface, surface, &form, NULL, NULL) : st;
	u0 = (double)surface->u_range.min_value, du = (double)surface->u_range.max_value - u0;
	v0 = (double)surface->v_range.min_value, dv = (double)surface->v_range.max_value - v0;
	for (spans = 1; spans <= 512; spans *= 2)
	{
		qaws_internal_spline_space su, sv;
		qaws_surface* fit = NULL;
		unsigned int a, b, q, r;
		double worst = 0;
		qaws_internal_spline_space_init(&su, 3);
		qaws_internal_spline_space_init(&sv, 3);
		st = qaws_internal_spline_space_add_uniform(&su, 3, spans);
		if (st == QAWS_STATUS_OK)
			st = qaws_internal_spline_space_add_uniform(&sv, 3, spans);
		if (st == QAWS_STATUS_OK && (st = qaws_internal_surface_fit_space(&form, surface, &su, &sv)) == QAWS_STATUS_OK)
			st = cv_surface_from_form(&fit, surface, &form, &su, &sv);
		qaws_internal_spline_space_free(&su);
		qaws_internal_spline_space_free(&sv);
		if (st != QAWS_STATUS_OK)
			return st;
		/* nine probes per cell, at its quarters */
		for (a = 0; a < spans && st == QAWS_STATUS_OK; a++)
			for (b = 0; b < spans && st == QAWS_STATUS_OK; b++)
				for (q = 1; q < 4 && st == QAWS_STATUS_OK; q++)
					for (r = 1; r < 4; r++)
					{
						qaws_scalar u = (qaws_scalar)(u0 + du * (a + 0.25 * q) / spans), v = (qaws_scalar)(v0 + dv * (b + 0.25 * r) / spans);
						qaws_surface_eval_result e, f;
						double dx, dy, dz;
						memset(&e, 0, sizeof e);
						memset(&f, 0, sizeof f);
						if ((st = qaws_surface_evaluate(&e, surface, u, v, QAWS_SURFACE_EVAL_POSITION)) != QAWS_STATUS_OK
							|| (st = qaws_surface_evaluate(&f, fit, u, v, QAWS_SURFACE_EVAL_POSITION)) != QAWS_STATUS_OK)
							break;
						dx = (double)e.position.x - f.position.x, dy = (double)e.position.y - f.position.y, dz = (double)e.position.z - f.position.z;
						dx = sqrt(dx * dx + dy * dy + dz * dz);
						if (dx > worst)
							worst = dx;
					}
		if (st == QAWS_STATUS_OK && worst <= 0.25 * (double)tolerance)
		{
			*out_surface = fit;
			return QAWS_STATUS_OK;
		}
		qaws_surface_destroy(fit);
		if (st != QAWS_STATUS_OK)
			return st;
	}
	return QAWS_STATUS_NUMERICAL_FAILURE;
}
