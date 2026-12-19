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
#include "qaws_surface_bspline.h"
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

/* the spline's Bezier points, (degree + 1) * dim per piece, from n points (3 doubles each) at parameters t (closed:
   n + 1 values); no end conditions: natural ends */
static qaws_status id_spline(double* cp, unsigned int* out_pieces, double const* y, double const* t, unsigned int n,
	unsigned int d, unsigned int dim, unsigned int closed, qaws_spline_end_condition const* sc, unsigned int nsc,
	qaws_spline_end_condition const* ec, unsigned int nec)
{
	id_ctx x;
	double *h = NULL, *u = NULL, *sol = NULL, mean;
	unsigned int *base = NULL, *order = NULL, i, j, a, k, unknowns, rows_made = 0, natural = nsc + nec == 0;
	id_row* rows = NULL;
	qaws_status st = QAWS_STATUS_OK;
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
	if (!h || !base)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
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
		*out_pieces = 1;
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
				for (k = 0; k < nsc; k++)
				{
					id_row* r = ID_NEW(0);
					if (r)
						id_condition(&x, r, 0, sc[k].order, 0.0, sc[k].value);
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
				for (k = 0; k < nec; k++)
				{
					id_row* r = ID_NEW(n - 1);
					if (r)
						id_condition(&x, r, n - 2, ec[k].order, 1.0, ec[k].value);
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
	*out_pieces = x.pieces;
	for (i = 0; i < x.pieces * (d + 1) * dim; i++)
		if (!(fabs(cp[i]) <= DBL_MAX))
			st = QAWS_STATUS_NUMERICAL_FAILURE;
done:
	qaws_internal_free(h);
	qaws_internal_free(base);
	qaws_internal_free(rows);
	qaws_internal_free(sol);
	return st;
}

qaws_status qaws_curve_create_interpolating_degree(
	qaws_curve** out_curve,
	qaws_interpolating_degree_desc const* desc)
{
	double *y = NULL, *t = NULL, *cp = NULL;
	unsigned int n = 0, i, a, d, dim, closed, natural, pieces = 0;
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
	cp = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), (size_t)dim * (d + 1), n));
	if (st == QAWS_STATUS_OK && !cp)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
		st = id_spline(cp, &pieces, y, t, n, d, dim, closed, desc->start_conditions, desc->start_condition_count,
			desc->end_conditions, desc->end_condition_count);
	if (st != QAWS_STATUS_OK)
		goto done;
	st = id_chain(out_curve, cp, d, dim, pieces);
done:
	qaws_internal_free(y);
	qaws_internal_free(t);
	qaws_internal_free(cp);
	return st;
}

/* one direction's parameters (count values, closed count + 1): given, or the lengths along each line scaled to a sum of
   1 and averaged over the lines; the line of point k at (line * line_stride + k * point_stride) */
static qaws_status id_grid_parameters(double* t, qaws_scalar const* given, qaws_vec3 const* p, unsigned int count,
	unsigned int closed, unsigned int lines, size_t line_stride, size_t point_stride, qaws_parameterization pz)
{
	unsigned int k, line, used = 0, gaps = count - 1 + closed;
	if (given)
	{
		for (k = 0; k <= gaps; k++)
		{
			t[k] = (double)given[k];
			if (!(fabs(t[k]) <= DBL_MAX) || (k && !(t[k] > t[k - 1])))
				return QAWS_STATUS_INVALID_ARGUMENT;
		}
		return QAWS_STATUS_OK;
	}
	for (k = 0; k <= gaps; k++)
		t[k] = 0.0;
	for (line = 0; line < lines; line++)
	{
		double total = 0.0;
		for (k = 0; k < gaps; k++)
		{
			qaws_vec3 const* a = p + line * line_stride + k * point_stride;
			qaws_vec3 const* b = p + line * line_stride + ((k + 1) % count) * point_stride;
			double dx = (double)b->x - (double)a->x, dy = (double)b->y - (double)a->y, dz = (double)b->z - (double)a->z;
			double l = pz == QAWS_PARAMETERIZATION_UNIFORM ? 1.0 : sqrt(dx * dx + dy * dy + dz * dz);
			total += pz == QAWS_PARAMETERIZATION_CENTRIPETAL ? sqrt(l) : l;
		}
		if (!(total > 0.0) || !(total <= DBL_MAX))
			continue;
		used++;
		for (k = 0; k < gaps; k++)
		{
			qaws_vec3 const* a = p + line * line_stride + k * point_stride;
			qaws_vec3 const* b = p + line * line_stride + ((k + 1) % count) * point_stride;
			double dx = (double)b->x - (double)a->x, dy = (double)b->y - (double)a->y, dz = (double)b->z - (double)a->z;
			double l = pz == QAWS_PARAMETERIZATION_UNIFORM ? 1.0 : sqrt(dx * dx + dy * dy + dz * dz);
			t[k + 1] += (pz == QAWS_PARAMETERIZATION_CENTRIPETAL ? sqrt(l) : l) / total;
		}
	}
	if (!used)
		return QAWS_STATUS_DEGENERATE_CURVE;
	for (k = 1; k <= gaps; k++)
	{
		if (!(t[k] > 0.0))
			return QAWS_STATUS_DEGENERATE_CURVE;
		t[k] = t[k - 1] + t[k] / used;
	}
	return QAWS_STATUS_OK;
}

/* the joins of one direction's pieces, scaled onto [0, 1], each repeated d times (d + 1 at the ends) */
static void id_grid_knots(qaws_scalar* knots, double const* t, unsigned int count, unsigned int closed, unsigned int d)
{
	unsigned int pieces = closed ? count : count - 1, i, r, at = 0;
	double first, span;
	if (closed && d % 2 == 0)
		first = (t[0] - (t[count] - t[count - 1])) * 0.5 + t[0] * 0.5;
	else
		first = t[0];
	span = t[pieces] - t[0];
	for (i = 0; i <= pieces; i++)
	{
		double b = closed && d % 2 == 0 ? (i < count ? (t[i ? i - 1 : 0] + t[i]) / 2.0 : first + span) : t[i];
		if (closed && d % 2 == 0 && i == 0)
			b = first;
		b = (b - first) / span;
		b = i == 0 ? 0.0 : i == pieces ? 1.0 : b;
		for (r = 0; r < (i == 0 || i == pieces ? d + 1 : d); r++)
			knots[at++] = (qaws_scalar)b;
	}
}

/* one direction's splines through `lines` lines of count points (3 doubles each, line l at in + l * count * 3), into
   lines of pieces * d + 1 points (out, the same layout), the points shared between pieces averaged */
static qaws_status id_grid_lines(double* out, double* cp, double* y, double const* in, double const* t, unsigned int lines,
	unsigned int count, unsigned int closed, unsigned int d)
{
	unsigned int line, pieces = 0, k, j, a;
	for (line = 0; line < lines; line++)
	{
		size_t len;
		double* o;
		qaws_status st;
		memcpy(y, in + (size_t)line * count * 3, sizeof(double) * 3 * count);
		st = id_spline(cp, &pieces, y, t, count, d, 3, closed, NULL, 0, NULL, 0);
		if (st != QAWS_STATUS_OK)
			return st;
		len = (size_t)pieces * d + 1;
		o = out + (size_t)line * len * 3;
		for (k = 0; k < pieces; k++)
			for (j = 0; j <= d; j++)
				for (a = 0; a < 3; a++)
				{
					double v = cp[((size_t)k * (d + 1) + j) * 3 + a];
					size_t at = ((size_t)k * d + j) * 3 + a;
					o[at] = j == 0 && k ? (o[at] + v) / 2.0 : v;
				}
		if (closed)
			for (a = 0; a < 3; a++)
				o[a] = o[(len - 1) * 3 + a] = (o[a] + o[(len - 1) * 3 + a]) / 2.0;
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_create_interpolating_grid(
	qaws_surface** out_surface,
	qaws_interpolating_grid_desc const* desc)
{
	unsigned int nu, nv, du, dv, uc, vc, pu, pv, lu, lv, i, j;
	double *tu = NULL, *tv = NULL, *grid = NULL, *rows = NULL, *cols = NULL, *net = NULL, *cp = NULL, *y = NULL;
	qaws_scalar *ku = NULL, *kv = NULL;
	qaws_vec3* ctrl = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!out_surface || !desc || !desc->points)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_surface = NULL;
	nu = desc->u_count;
	nv = desc->v_count;
	du = desc->u_degree;
	dv = desc->v_degree;
	uc = desc->u_closed != 0;
	vc = desc->v_closed != 0;
	if (du < 1 || du > ID_MAX || dv < 1 || dv > ID_MAX)
		return QAWS_STATUS_INVALID_DEGREE;
	if (nu < 2 + uc || nv < 2 + vc)
		return QAWS_STATUS_DEGENERATE_CURVE;
	for (i = 0; i < nu * nv; i++)
		if (!(fabs((double)desc->points[i].x) <= DBL_MAX) || !(fabs((double)desc->points[i].y) <= DBL_MAX) ||
			!(fabs((double)desc->points[i].z) <= DBL_MAX))
			return QAWS_STATUS_INVALID_ARGUMENT;
	pu = uc ? nu : nu - 1;
	pv = vc ? nv : nv - 1;
	lu = pu * du + 1;
	lv = pv * dv + 1;
	tu = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)nu + nv + 2));
	grid = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (size_t)nu * nv));
	rows = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3 * (size_t)nu, lv));
	cols = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3 * (size_t)lv, nu));
	net = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3 * (size_t)lv, lu));
	cp = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3 * (size_t)(nu > nv ? nu : nv), ID_MAX + 1));
	y = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), 3 * (size_t)(nu > nv ? nu : nv) + 3));
	ku = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)lu + du + 1 + lv + dv + 1));
	ctrl = (qaws_vec3*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_vec3), lu, lv));
	if (!tu || !grid || !rows || !cols || !net || !cp || !y || !ku || !ctrl)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
	{
		tv = tu + nu + 1;
		kv = ku + lu + du + 1;
		st = id_grid_parameters(tu, desc->u_parameters, desc->points, nu, uc, nv, 1, nv, desc->parameterization);
	}
	if (st == QAWS_STATUS_OK)
		st = id_grid_parameters(tv, desc->v_parameters, desc->points, nv, vc, nu, nv, 1, desc->parameterization);
	for (i = 0; st == QAWS_STATUS_OK && i < nu * nv; i++)
	{
		grid[3 * (size_t)i] = (double)desc->points[i].x;
		grid[3 * (size_t)i + 1] = (double)desc->points[i].y;
		grid[3 * (size_t)i + 2] = (double)desc->points[i].z;
	}
	/* along v, row by row; then along u, through each column of the rows' control points */
	if (st == QAWS_STATUS_OK)
		st = id_grid_lines(rows, cp, y, grid, tv, nu, nv, vc, dv);
	for (i = 0; st == QAWS_STATUS_OK && i < nu; i++)
		for (j = 0; j < lv; j++)
			memcpy(cols + ((size_t)j * nu + i) * 3, rows + ((size_t)i * lv + j) * 3, sizeof(double) * 3);
	if (st == QAWS_STATUS_OK)
		st = id_grid_lines(net, cp, y, cols, tu, lv, nu, uc, du);
	if (st == QAWS_STATUS_OK)
	{
		qaws_surface_bspline_desc b;
		for (i = 0; i < lu; i++)
			for (j = 0; j < lv; j++)
			{
				double const* q = net + ((size_t)j * lu + i) * 3;
				ctrl[(size_t)i * lv + j].x = (qaws_scalar)q[0];
				ctrl[(size_t)i * lv + j].y = (qaws_scalar)q[1];
				ctrl[(size_t)i * lv + j].z = (qaws_scalar)q[2];
			}
		/* the grid's own points back exactly at the joins' corners */
		if (!(uc && du % 2 == 0) && !(vc && dv % 2 == 0))
			for (i = 0; i < nu; i++)
				for (j = 0; j < nv; j++)
					ctrl[(size_t)i * du * lv + (size_t)j * dv] = desc->points[(size_t)i * nv + j];
		if (uc && !(du % 2 == 0) && !(vc && dv % 2 == 0))
			for (j = 0; j < nv; j++)
				ctrl[(size_t)nu * du * lv + (size_t)j * dv] = desc->points[j];
		if (vc && !(dv % 2 == 0) && !(uc && du % 2 == 0))
			for (i = 0; i <= pu; i++)
				ctrl[(size_t)i * du * lv + (size_t)nv * dv] = desc->points[(size_t)(i % nu) * nv];
		id_grid_knots(ku, tu, nu, uc, du);
		id_grid_knots(kv, tv, nv, vc, dv);
		memset(&b, 0, sizeof b);
		b.u_degree = du;
		b.v_degree = dv;
		b.control_points = ctrl;
		b.u_point_count = lu;
		b.v_point_count = lv;
		b.u_knots = ku;
		b.u_knot_count = lu + du + 1;
		b.v_knots = kv;
		b.v_knot_count = lv + dv + 1;
		st = qaws_surface_create_bspline(out_surface, &b);
	}
	qaws_internal_free(tu);
	qaws_internal_free(grid);
	qaws_internal_free(rows);
	qaws_internal_free(cols);
	qaws_internal_free(net);
	qaws_internal_free(cp);
	qaws_internal_free(y);
	qaws_internal_free(ku);
	qaws_internal_free(ctrl);
	return st;
}
