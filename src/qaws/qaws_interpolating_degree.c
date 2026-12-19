/*
 * Interpolating splines of a chosen degree.
 *
 * Each piece is written in its own scaled Taylor form, c_k = h^k s^(k)(x_i) / k!
 * over u in [0, 1]. Its even coefficients are the even derivatives at its
 * start, its odd ones follow from the even derivatives at its end (backward,
 * highest first), so the unknowns are only the even derivatives at the joins
 * (for an even degree, the degree-th derivative of each piece too): the
 * points and the even derivatives' continuity hold by construction, and the
 * odd derivatives' continuity and the end conditions form a banded system.
 * That system is scaled by powers of two (no rounding), factored by banded
 * LU with partial pivoting and refined twice, its residual summed in twice
 * the working precision.
 */

#include "qaws_interpolating.h"
#include "qaws_bezier.h"
#include "qaws_composite.h"
#include "qaws_curve.h"
#include "qaws_core_types.h"
#include "internal/qaws_internal_memory.h"
#include <float.h>
#include <math.h>
#include <string.h>

#define ID_MAX QAWS_CORE_MAX_DEGREE
#define ID_ROW (2 * ID_MAX + 2) /* a row touches two pieces' locals at most */

typedef struct id_row
{
	unsigned int anchor; /* the position of its knot in the column order */
	unsigned int seq;
	unsigned int count;
	unsigned int col[ID_ROW];
	double val[ID_ROW];
	double rhs[3];
} id_row;

typedef struct id_ctx
{
	unsigned int d, m, mo, dim, knots, pieces, subbotin, nk;
	double c[ID_MAX + 1][ID_MAX + 1]; /* Taylor coefficient k from local l */
	double const* h;                  /* the pieces' lengths */
	double const* y;                  /* the points, 3 per knot (at the knots unless subbotin) */
	unsigned int const* base;         /* each knot's first column */
} id_ctx;

static double id_falling(unsigned int k, unsigned int r)
{
	double f = 1.0;
	unsigned int i;
	for (i = 0; i < r; i++)
		f *= (double)(k - i);
	return f;
}

/* the locals of a piece: l <= m the even derivatives at its start (h^2l s^(2l)), l = m + 1 + t at its end (h^2t s^(2t)) */
static void id_taylor(id_ctx* x)
{
	unsigned int d = x->d, j, kk, l;
	int t;
	memset(x->c, 0, sizeof x->c);
	for (j = 0; j <= x->m; j++)
		x->c[2 * j][j] = 1.0 / id_falling(2 * j, 2 * j);
	for (t = (int)x->mo; t >= 0; t--)
	{
		unsigned int k = 2 * (unsigned int)t + 1;
		double fk = id_falling(k, 2 * (unsigned int)t);
		x->c[k][x->m + 1 + (unsigned int)t] = 1.0 / fk;
		for (kk = 2 * (unsigned int)t; kk <= d; kk++)
			if (kk != k)
			{
				double f = id_falling(kk, 2 * (unsigned int)t) / fk;
				for (l = 0; l <= d; l++)
					x->c[k][l] -= f * x->c[kk][l];
			}
	}
}

static void id_put(id_row* r, unsigned int col, double v)
{
	unsigned int i;
	for (i = 0; i < r->count; i++)
		if (r->col[i] == col)
		{
			r->val[i] += v;
			return;
		}
	r->col[r->count] = col;
	r->val[r->count++] = v;
}

/* adds factor h^order s^(order)(u) of a piece to a row */
static void id_add(id_ctx const* x, id_row* r, unsigned int piece, unsigned int order, double u, double factor)
{
	double w[ID_MAX + 1];
	unsigned int k, l, d = x->d;
	for (k = 0; k <= d; k++)
		w[k] = k < order ? 0.0 : id_falling(k, order) * pow(u, (double)(k - order));
	for (l = 0; l <= d; l++)
	{
		double cl = 0.0, scale;
		unsigned int j, knot, a;
		for (k = order; k <= d; k++)
			cl += w[k] * x->c[k][l];
		if (cl == 0.0)
			continue;
		cl *= factor;
		if (l <= x->m)
		{
			j = l;
			knot = piece;
		}
		else
		{
			j = l - x->m - 1;
			knot = (piece + 1) % x->knots;
		}
		scale = pow(x->h[piece], 2.0 * j);
		if (l <= x->m && j > x->mo)
			id_put(r, x->base[piece] + x->nk, cl * scale);
		else if (j == 0 && !x->subbotin)
			for (a = 0; a < x->dim; a++)
				r->rhs[a] -= cl * scale * x->y[3 * (size_t)knot + a];
		else
			id_put(r, x->base[knot] + j - (x->subbotin ? 0u : 1u), cl * scale);
	}
}

static int id_row_order(id_row const* a, id_row const* b)
{
	return a->anchor != b->anchor ? a->anchor < b->anchor : a->seq < b->seq;
}

/* a + b exactly as s + e */
static void id_two_sum(double a, double b, double* s, double* e)
{
	double z;
	*s = a + b;
	z = *s - a;
	*e = (a - (*s - z)) + (b - z);
}

/* b - A x for one right-hand side, summed in twice the precision */
static double id_residual(id_row const* r, double const* xs, unsigned int a)
{
	double s = r->rhs[a], e = 0.0, t, q;
	unsigned int i;
	for (i = 0; i < r->count; i++)
	{
		double p = -r->val[i] * xs[r->col[i]];
		double pe = fma(-r->val[i], xs[r->col[i]], -p);
		id_two_sum(s, p, &t, &q);
		s = t;
		e += q + pe;
	}
	return s + e;
}

#define ID_AB(i, j) ab[(size_t)(kv + (i) - (j)) + (size_t)(j) * ldab]

/* banded LU with partial pivoting; ab holds A(i, j) at ID_AB, ldab = 2 kl + ku + 1. 0 when a pivot is too small */
static int id_band_lu(double* ab, unsigned int* piv, unsigned int n, unsigned int kl, unsigned int ku)
{
	unsigned int kv = kl + ku, ldab = 2 * kl + ku + 1, j, i, c, ju = 0;
	for (j = 0; j < n; j++)
	{
		unsigned int km = kl < n - 1 - j ? kl : n - 1 - j, jp = 0;
		double best = fabs(ID_AB(j, j)), inv;
		for (i = 1; i <= km; i++)
			if (fabs(ID_AB(j + i, j)) > best)
			{
				best = fabs(ID_AB(j + i, j));
				jp = i;
			}
		piv[j] = j + jp;
		if (!(best > 64.0 * DBL_EPSILON))
			return 0;
		c = j + ku + jp < n - 1 ? j + ku + jp : n - 1;
		ju = ju > c ? ju : c;
		if (jp)
			for (c = j; c <= ju; c++)
			{
				double s = ID_AB(j, c);
				ID_AB(j, c) = ID_AB(j + jp, c);
				ID_AB(j + jp, c) = s;
			}
		inv = 1.0 / ID_AB(j, j);
		for (i = 1; i <= km; i++)
			ID_AB(j + i, j) *= inv;
		for (c = j + 1; c <= ju; c++)
		{
			double a = ID_AB(j, c);
			if (a != 0.0)
				for (i = 1; i <= km; i++)
					ID_AB(j + i, c) -= ID_AB(j + i, j) * a;
		}
	}
	return 1;
}

static void id_band_solve(double const* ab, unsigned int const* piv, unsigned int n, unsigned int kl, unsigned int ku, double* b)
{
	unsigned int kv = kl + ku, ldab = 2 * kl + ku + 1, j, i;
	for (j = 0; j + 1 < n; j++)
	{
		unsigned int km = kl < n - 1 - j ? kl : n - 1 - j;
		if (piv[j] != j)
		{
			double s = b[j];
			b[j] = b[piv[j]];
			b[piv[j]] = s;
		}
		for (i = 1; i <= km; i++)
			b[j + i] -= ID_AB(j + i, j) * b[j];
	}
	for (j = n; j-- > 0;)
	{
		b[j] /= ID_AB(j, j);
		for (i = j > kv ? j - kv : 0; i < j; i++)
			b[i] -= ID_AB(i, j) * b[j];
	}
}

/* solves the rows for the unknowns x (n per right-hand side, dim of them) */
static qaws_status id_solve(id_row* rows, unsigned int n, unsigned int dim, double* x)
{
	unsigned int i, k, a, kl = 0, ku = 0, step, ldab;
	double *colscale, *ab, *b;
	unsigned int* piv;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < n; i++)
	{
		double big = 0.0;
		int e;
		for (k = 0; k < rows[i].count; k++)
		{
			unsigned int c = rows[i].col[k];
			kl = c < i && i - c > kl ? i - c : kl;
			ku = c > i && c - i > ku ? c - i : ku;
			big = fabs(rows[i].val[k]) > big ? fabs(rows[i].val[k]) : big;
		}
		if (!(big > 0.0) || !(big <= DBL_MAX))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		frexp(big, &e);
		for (k = 0; k < rows[i].count; k++)
			rows[i].val[k] = ldexp(rows[i].val[k], -e);
		for (a = 0; a < dim; a++)
			rows[i].rhs[a] = ldexp(rows[i].rhs[a], -e);
	}
	ldab = 2 * kl + ku + 1;
	colscale = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)n * (dim + 1)));
	ab = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), ldab, n));
	piv = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), n));
	if (!colscale || !ab || !piv)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
	{
		unsigned int kv = kl + ku;
		b = colscale + n;
		memset(colscale, 0, sizeof(double) * n);
		for (i = 0; i < n; i++)
			for (k = 0; k < rows[i].count; k++)
				if (fabs(rows[i].val[k]) > colscale[rows[i].col[k]])
					colscale[rows[i].col[k]] = fabs(rows[i].val[k]);
		for (i = 0; i < n; i++)
		{
			int e;
			if (!(colscale[i] > 0.0))
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			frexp(colscale[i], &e);
			colscale[i] = ldexp(1.0, -e);
		}
		for (i = 0; st == QAWS_STATUS_OK && i < n; i++)
			for (k = 0; k < rows[i].count; k++)
				rows[i].val[k] *= colscale[rows[i].col[k]];
		memset(ab, 0, sizeof(double) * ldab * (size_t)n);
		for (i = 0; st == QAWS_STATUS_OK && i < n; i++)
			for (k = 0; k < rows[i].count; k++)
				ID_AB(i, rows[i].col[k]) = rows[i].val[k];
		if (st == QAWS_STATUS_OK && !id_band_lu(ab, piv, n, kl, ku))
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		for (a = 0; st == QAWS_STATUS_OK && a < dim; a++)
		{
			double* xs = b + (size_t)a * n;
			double* r = x + (size_t)a * n; /* (a scratch until the unscaling below) */
			for (i = 0; i < n; i++)
				xs[i] = rows[i].rhs[a];
			id_band_solve(ab, piv, n, kl, ku, xs);
			for (step = 0; step < 2; step++)
			{
				for (i = 0; i < n; i++)
					r[i] = id_residual(&rows[i], xs, a);
				id_band_solve(ab, piv, n, kl, ku, r);
				for (i = 0; i < n; i++)
					xs[i] += r[i];
			}
			for (i = 0; i < n; i++)
			{
				r[i] = xs[i] * colscale[i];
				if (!(fabs(r[i]) <= DBL_MAX))
					st = QAWS_STATUS_NUMERICAL_FAILURE;
			}
		}
	}
	qaws_internal_free(colscale);
	qaws_internal_free(ab);
	qaws_internal_free(piv);
	return st;
}

static qaws_status id_chain(qaws_curve** out_curve, double const* cp, unsigned int d, unsigned int dim, unsigned int segments)
{
	qaws_curve** seg = (qaws_curve**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve*), (size_t)segments));
	qaws_status st = seg ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	unsigned int i, j, made = 0;
	for (i = 0; st == QAWS_STATUS_OK && i < segments; i++)
	{
		qaws_scalar p[3 * (ID_MAX + 1)];
		qaws_bezier_desc bd;
		for (j = 0; j < dim * (d + 1); j++)
			p[j] = (qaws_scalar)cp[(size_t)i * dim * (d + 1) + j];
		memset(&bd, 0, sizeof bd);
		bd.dimension = dim == 3 ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
		bd.degree = d;
		bd.control_points = p;
		bd.control_point_count = d + 1;
		st = qaws_curve_create_bezier(&seg[i], &bd);
		made += st == QAWS_STATUS_OK;
	}
	if (st == QAWS_STATUS_OK)
	{
		qaws_composite_desc c;
		memset(&c, 0, sizeof c);
		c.dimension = dim == 3 ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
		c.segments = seg;
		c.segment_count = segments;
		st = qaws_curve_create_composite(out_curve, &c);
	}
	if (st != QAWS_STATUS_OK)
		for (i = 0; i < made; i++)
			qaws_curve_destroy(seg[i]);
	qaws_internal_free(seg);
	return st;
}

static int id_orders_ok(qaws_spline_end_condition const* e, unsigned int count, unsigned int d)
{
	unsigned int i, j;
	if (count && !e)
		return 0;
	for (i = 0; i < count; i++)
	{
		if (e[i].order < 1 || e[i].order >= d || !(fabs((double)e[i].value.x) <= DBL_MAX) ||
			!(fabs((double)e[i].value.y) <= DBL_MAX) || !(fabs((double)e[i].value.z) <= DBL_MAX))
			return 0;
		for (j = 0; j < i; j++)
			if (e[j].order == e[i].order)
				return 0;
	}
	return 1;
}

static void id_condition(id_ctx const* x, id_row* r, unsigned int piece, unsigned int order, double u, qaws_vec3 v)
{
	id_add(x, r, piece, order, u, 1.0);
	r->rhs[0] += (double)v.x;
	r->rhs[1] += (double)v.y;
	r->rhs[2] += x->dim == 3 ? (double)v.z : 0.0;
}

qaws_status qaws_curve_create_interpolating_degree(
	qaws_curve** out_curve,
	qaws_interpolating_degree_desc const* desc)
{
	id_ctx x;
	double *y = NULL, *t = NULL, *h = NULL, *u = NULL, *sol = NULL, *cp = NULL, mean;
	unsigned int *base = NULL, *order = NULL, n = 0, i, j, a, k, d, dim, closed, unknowns, rows_made = 0, natural;
	id_row* rows = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!out_curve || !desc || !desc->points || desc->point_count < 1)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if (desc->dimension != QAWS_DIMENSION_2D && desc->dimension != QAWS_DIMENSION_3D)
		return QAWS_STATUS_INVALID_DIMENSION;
	d = desc->degree;
	if (d < 1 || d > ID_MAX)
		return QAWS_STATUS_INVALID_DEGREE;
	dim = desc->dimension == QAWS_DIMENSION_3D ? 3u : 2u;
	closed = desc->closed != 0;
	natural = desc->start_condition_count + desc->end_condition_count == 0;
	if (closed && !natural)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!natural && (desc->start_condition_count + desc->end_condition_count != d - 1 ||
		!id_orders_ok(desc->start_conditions, desc->start_condition_count, d) ||
		!id_orders_ok(desc->end_conditions, desc->end_condition_count, d)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	y = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (size_t)desc->point_count + 1));
	t = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)desc->point_count + 2));
	if (!y || !t)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	/* the points, duplicates dropped when the parameters come from them */
	for (i = 0; st == QAWS_STATUS_OK && i < desc->point_count; i++)
	{
		double p[3] = { 0, 0, 0 };
		if (dim == 3)
		{
			qaws_vec3 const* q = (qaws_vec3 const*)desc->points + i;
			p[0] = (double)q->x;
			p[1] = (double)q->y;
			p[2] = (double)q->z;
		}
		else
		{
			qaws_vec2 const* q = (qaws_vec2 const*)desc->points + i;
			p[0] = (double)q->x;
			p[1] = (double)q->y;
		}
		for (a = 0; a < 3; a++)
			if (!(fabs(p[a]) <= DBL_MAX))
				st = QAWS_STATUS_INVALID_ARGUMENT;
		if (!desc->parameters && n && p[0] == y[3 * (n - 1)] && p[1] == y[3 * (n - 1) + 1] && p[2] == y[3 * (n - 1) + 2])
			continue;
		memcpy(y + 3 * (size_t)n, p, sizeof p);
		n++;
	}
	if (st == QAWS_STATUS_OK && closed && !desc->parameters)
		while (n > 1 && y[0] == y[3 * (n - 1)] && y[1] == y[3 * (n - 1) + 1] && y[2] == y[3 * (n - 1) + 2])
			n--;
	if (st == QAWS_STATUS_OK && (n < 2 || (closed && n < 3)))
		st = QAWS_STATUS_DEGENERATE_CURVE;
	/* the parameters: n values, closed n + 1 */
	for (i = 0; st == QAWS_STATUS_OK && i < n + closed; i++)
	{
		if (desc->parameters)
		{
			t[i] = (double)desc->parameters[i];
			if (!(fabs(t[i]) <= DBL_MAX) || (i && !(t[i] > t[i - 1])))
				st = QAWS_STATUS_INVALID_ARGUMENT;
		}
		else if (!i)
			t[i] = 0.0;
		else
		{
			double const* p = y + 3 * (size_t)(i - 1);
			double const* q = y + 3 * (size_t)(i % n);
			double l = sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2]));
			if (desc->parameterization == QAWS_PARAMETERIZATION_UNIFORM)
				l = 1.0;
			else if (desc->parameterization == QAWS_PARAMETERIZATION_CENTRIPETAL)
				l = sqrt(l);
			t[i] = t[i - 1] + l;
			if (!(t[i] > t[i - 1]) || !(t[i] <= DBL_MAX))
				st = QAWS_STATUS_INVALID_ARGUMENT;
		}
	}
	memset(&x, 0, sizeof x);
	x.d = d;
	x.m = d / 2;
	x.mo = (d - 1) / 2;
	x.dim = dim;
	x.knots = n;
	x.pieces = closed ? n : n - 1;
	x.subbotin = closed && d % 2 == 0;
	x.nk = x.subbotin ? x.m : x.mo;
	h = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, (size_t)n));
	base = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), 3, (size_t)n + 1));
	cp = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), (size_t)dim * (d + 1), n));
	if (st == QAWS_STATUS_OK && (!h || !base || !cp))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st != QAWS_STATUS_OK)
		goto done;
	u = h + n;
	order = base + 2 * (size_t)n + 2;
	/* the pieces' lengths, scaled to a mean of 1 (the unknowns' units follow; the result does not) */
	mean = (t[x.pieces] - t[0]) / x.pieces;
	for (i = 0; i < x.pieces; i++)
	{
		if (x.subbotin)
		{
			/* piece i from halfway through gap i - 1 to halfway through gap i, point i inside it */
			double before = t[i ? i : n] - t[i ? i - 1 : n - 1], after = t[i + 1] - t[i];
			h[i] = (before + after) / 2.0 / mean;
			u[i] = before / (before + after);
		}
		else
			h[i] = (t[i + 1] - t[i]) / mean;
	}
	x.h = h;
	x.y = y;
	x.base = base;
	id_taylor(&x);
	/* a natural open curve of two points: the straight segment */
	if (natural && !closed && n == 2)
	{
		for (k = 0; k <= d; k++)
			for (a = 0; a < dim; a++)
				cp[dim * k + a] = y[a] + (double)k / (double)d * (y[3 + a] - y[a]);
		st = id_chain(out_curve, cp, d, dim, 1);
		goto done;
	}
	/* the column order: by knot, interleaved from both ends when closed so the wrap stays in the band */
	for (i = 0; i < n; i++)
		order[i] = !closed ? i : (i % 2 == 0 ? i / 2 : n - 1 - i / 2);
	unknowns = 0;
	for (i = 0; i < n; i++)
	{
		unsigned int q = order[i];
		base[q] = unknowns;
		unknowns += x.nk + (d % 2 == 0 && q < x.pieces ? 1u : 0u);
	}
	if (unknowns)
	{
		unsigned int* pos = base + n + 1; /* each knot's position */
		unsigned int cap = unknowns + 1;
		for (i = 0; i < n; i++)
			pos[order[i]] = i;
		rows = (id_row*)qaws_internal_malloc(qaws_internal_mul2(sizeof(id_row), cap));
		sol = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), dim, unknowns));
		if (!rows || !sol)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			goto done;
		}
#define ID_NEW(knot) (rows_made < cap ? (memset(&rows[rows_made], 0, sizeof(id_row)), rows[rows_made].anchor = pos[(knot)], \
			rows[rows_made].seq = rows_made, &rows[rows_made++]) : NULL)
		if (!closed)
		{
			if (natural)
				for (k = d / 2 + 1; k < d; k++)
				{
					id_row* r = ID_NEW(0);
					qaws_vec3 zero = { 0, 0, 0 };
					if (r)
						id_condition(&x, r, 0, k, 0.0, zero);
				}
			else
				for (k = 0; k < desc->start_condition_count; k++)
				{
					id_row* r = ID_NEW(0);
					if (r)
						id_condition(&x, r, 0, desc->start_conditions[k].order, 0.0, desc->start_conditions[k].value);
				}
			if (natural && d % 2 == 0)
			{
				/* the degree-th derivative continuous at the second point */
				id_row* r = ID_NEW(1);
				if (r)
				{
					id_add(&x, r, 0, d, 1.0, 1.0 / pow(h[0], (double)d));
					id_add(&x, r, 1, d, 0.0, -1.0 / pow(h[1], (double)d));
				}
			}
		}
		for (i = closed ? 0 : 1; i < (closed ? n : n - 1); i++)
		{
			unsigned int before = i ? i - 1 : n - 1;
			for (k = 1; k < d; k += 2)
			{
				id_row* r = ID_NEW(i);
				if (r)
				{
					id_add(&x, r, before, k, 1.0, 1.0 / pow(h[before], (double)k));
					id_add(&x, r, i, k, 0.0, -1.0 / pow(h[i], (double)k));
				}
			}
			if (x.subbotin)
			{
				id_row* r = ID_NEW(i);
				if (r)
				{
					id_add(&x, r, i, 0, u[i], 1.0);
					for (a = 0; a < dim; a++)
						r->rhs[a] += y[3 * (size_t)i + a];
				}
			}
		}
		if (!closed)
		{
			if (natural)
				for (k = d / 2 + 1; k < d; k++)
				{
					id_row* r = ID_NEW(n - 1);
					qaws_vec3 zero = { 0, 0, 0 };
					if (r)
						id_condition(&x, r, n - 2, k, 1.0, zero);
				}
			else
				for (k = 0; k < desc->end_condition_count; k++)
				{
					id_row* r = ID_NEW(n - 1);
					if (r)
						id_condition(&x, r, n - 2, desc->end_conditions[k].order, 1.0, desc->end_conditions[k].value);
				}
		}
#undef ID_NEW
		if (rows_made != unknowns)
		{
			st = QAWS_STATUS_INTERNAL_ERROR;
			goto done;
		}
		/* rows by their knot's position (insertion: they come nearly sorted) */
		for (i = 1; i < rows_made; i++)
		{
			id_row tmp = rows[i];
			for (j = i; j > 0 && id_row_order(&tmp, &rows[j - 1]); j--)
				rows[j] = rows[j - 1];
			rows[j] = tmp;
		}
		st = id_solve(rows, unknowns, dim, sol);
		if (st != QAWS_STATUS_OK)
			goto done;
	}
	/* each piece's Taylor coefficients from its locals, then its Bezier points */
	for (i = 0; i < x.pieces; i++)
	{
		unsigned int next = (i + 1) % n;
		for (a = 0; a < dim; a++)
		{
			double v[ID_MAX + 1], c[ID_MAX + 1];
			unsigned int l;
			for (l = 0; l <= d; l++)
			{
				unsigned int jj = l <= x.m ? l : l - x.m - 1, knot = l <= x.m ? i : next;
				double value;
				if (l <= x.m && jj > x.mo)
					value = sol[(size_t)a * unknowns + base[i] + x.nk];
				else if (jj == 0 && !x.subbotin)
					value = y[3 * (size_t)knot + a];
				else
					value = sol[(size_t)a * unknowns + base[knot] + jj - (x.subbotin ? 0u : 1u)];
				v[l] = value * pow(h[i], 2.0 * jj);
			}
			for (k = 0; k <= d; k++)
			{
				c[k] = 0.0;
				for (l = 0; l <= d; l++)
					c[k] += x.c[k][l] * v[l];
			}
			for (k = 0; k <= d; k++)
			{
				/* b_k = sum over j <= k of C(k, j) / C(d, j) c_j */
				double s = 0.0, ratio = 1.0;
				for (j = 0; j <= k; j++)
				{
					s += ratio * c[j];
					ratio *= (double)(k - j) / (double)(d - j);
				}
				cp[((size_t)i * (d + 1) + k) * dim + a] = s;
			}
			if (!x.subbotin)
			{
				cp[((size_t)i * (d + 1)) * dim + a] = y[3 * (size_t)i + a];
				cp[((size_t)i * (d + 1) + d) * dim + a] = y[3 * (size_t)next + a];
			}
		}
	}
	for (i = 0; i < x.pieces * (d + 1) * dim; i++)
		if (!(fabs(cp[i]) <= DBL_MAX))
			st = QAWS_STATUS_NUMERICAL_FAILURE;
	if (st == QAWS_STATUS_OK)
		st = id_chain(out_curve, cp, d, dim, x.pieces);
done:
	qaws_internal_free(y);
	qaws_internal_free(t);
	qaws_internal_free(h);
	qaws_internal_free(base);
	qaws_internal_free(cp);
	qaws_internal_free(rows);
	qaws_internal_free(sol);
	return st;
}
