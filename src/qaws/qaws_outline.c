#include "qaws_alloc.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_outline.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_nurbs.h"
#include "qaws_bspline.h"
#include "qaws_clip_engine.h"
#include "qaws_operations.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_flatten.h"
#include <math.h>
#include <string.h>

struct qaws_outline
{
	qaws_curve** curves;                /* owned, path after path */
	unsigned int curve_count;
	qaws_path_2d* paths;
	unsigned int path_count;
};

/* a piece: its ends, and whether it is used */
typedef struct ol_piece
{
	qaws_curve const* c;
	double a[2], b[2];
	int used;
} ol_piece;

/* a step of a chain: a piece run forward or backward, or (piece ~0u) a bridging line to the next step's start */
typedef struct ol_step
{
	unsigned int piece;
	int reversed;
	double from[2], to[2];              /* where this step starts and ends after snapping */
} ol_step;

static double ol_dist(double const* p, double const* q)
{
	return hypot(p[0] - q[0], p[1] - q[1]);
}

/* the free piece end nearest p: its piece and 1 for its end b (else a); HUGE_VAL when none.
   shortcut: a scan over all pieces per step (quadratic in the count); bucket the ends in a grid past ~10^4 pieces */
static double ol_nearest(ol_piece const* P, unsigned int n, double const* p, unsigned int* out_piece, int* out_end_b)
{
	double best = HUGE_VAL;
	unsigned int i;
	for (i = 0; i < n; i++)
	{
		double da, db;
		if (P[i].used)
			continue;
		da = ol_dist(p, P[i].a), db = ol_dist(p, P[i].b);
		if (da < best)
			best = da, *out_piece = i, *out_end_b = 0;
		if (db < best)
			best = db, *out_piece = i, *out_end_b = 1;
	}
	return best;
}

/* a copy of c (reversed when asked) as a NURBS with its ends at from and to (clamped forms only; others keep theirs) */
static qaws_status ol_copy(qaws_curve** out, qaws_curve const* c, int reversed, double const* from, double const* to)
{
	qaws_curve_nurbs_form f;
	qaws_nurbs_desc d;
	qaws_scalar *cp = NULL, *w = NULL, *k = NULL;
	unsigned int i, n;
	qaws_status st;
	memset(&f, 0, sizeof f);
	if ((st = qaws_curve_get_nurbs_form(&f, c)) != QAWS_STATUS_OK)
		return st;
	n = f.point_count;
	cp = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 2 * (n + 1));
	w = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * (n + 1));
	k = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * (f.knot_count + 1));
	if (!cp || !w || !k)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	f.control_points = cp, f.weights = w, f.knots = k;
	if ((st = qaws_curve_get_nurbs_form(&f, c)) != QAWS_STATUS_OK)
		goto done;
	if (reversed)
	{
		qaws_scalar lo = k[0], hi = k[f.knot_count - 1];
		for (i = 0; i < n / 2; i++)
		{
			unsigned int j = n - 1 - i;
			qaws_scalar t0 = cp[2 * i], t1 = cp[2 * i + 1], tw = w[i];
			cp[2 * i] = cp[2 * j], cp[2 * i + 1] = cp[2 * j + 1], w[i] = w[j];
			cp[2 * j] = t0, cp[2 * j + 1] = t1, w[j] = tw;
		}
		for (i = 0; i < f.knot_count / 2; i++)
		{
			qaws_scalar t = k[i];
			k[i] = lo + hi - k[f.knot_count - 1 - i], k[f.knot_count - 1 - i] = lo + hi - t;
		}
		if (f.knot_count % 2)
			k[f.knot_count / 2] = lo + hi - k[f.knot_count / 2];
	}
	/* (a clamped form runs through its first and last control points: those are its ends) */
	{
		int clamped = 1;
		for (i = 1; i <= f.degree && clamped; i++)
			clamped = k[i] == k[0] && k[f.knot_count - 1 - i] == k[f.knot_count - 1];
		if (clamped && n >= 2)
			cp[0] = (qaws_scalar)from[0], cp[1] = (qaws_scalar)from[1], cp[2 * (n - 1)] = (qaws_scalar)to[0], cp[2 * (n - 1) + 1] = (qaws_scalar)to[1];
	}
	{
		/* (unit weights: a B-spline, so polynomial pieces stay polynomial for what reads them next) */
		int rational = 0;
		for (i = 0; i < n && !rational; i++)
			rational = w[i] != 1;
		if (!rational)
		{
			qaws_bspline_desc b;
			memset(&b, 0, sizeof b);
			b.dimension = QAWS_DIMENSION_2D, b.degree = f.degree, b.control_points = cp, b.control_point_count = n, b.knots = k, b.knot_count = f.knot_count;
			st = qaws_curve_create_bspline(out, &b);
			goto done;
		}
	}
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_2D, d.degree = f.degree, d.control_points = cp, d.control_point_count = n, d.knots = k, d.knot_count = f.knot_count;
	d.weights = w, d.weight_count = n;
	st = qaws_curve_create_nurbs(out, &d);
done:
	qaws_internal_free(cp), qaws_internal_free(w), qaws_internal_free(k);
	return st;
}

void qaws_outline_destroy(qaws_outline* O)
{
	unsigned int i;
	if (!O)
		return;
	for (i = 0; i < O->curve_count; i++)
		qaws_curve_destroy(O->curves[i]);
	qaws_internal_free(O->curves), qaws_internal_free(O->paths), qaws_internal_free(O);
}

unsigned int qaws_outline_get_path_count(qaws_outline const* O)
{
	return O ? O->path_count : 0;
}

qaws_status qaws_outline_get_path(qaws_path_2d* out_path, qaws_outline const* O, unsigned int index)
{
	if (!out_path || !O || index >= O->path_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_path = O->paths[index];
	return QAWS_STATUS_OK;
}

qaws_status qaws_outline_close(qaws_outline** out_outline, qaws_outline_close_report* report, qaws_curve const* const* curves, unsigned int curve_count,
	qaws_outline_close_desc const* desc)
{
	qaws_outline_close_report R;
	qaws_outline* O = NULL;
	ol_piece* P = NULL;
	ol_step* S = NULL;
	unsigned int *chain_start = NULL, *chain_closed = NULL, chains = 0, ns = 0, i, k;
	double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL }, tol, gap;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (out_outline)
		*out_outline = NULL;
	if (!out_outline || (curve_count && !curves) || (desc && (!(desc->tolerance >= 0) || !isfinite((double)desc->tolerance) ||
		!(desc->max_gap >= 0) || !isfinite((double)desc->max_gap))))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&R, 0, sizeof R);
	for (i = 0; i < curve_count; i++)
		if (!curves[i] || qaws_curve_get_dimension(curves[i]) != QAWS_DIMENSION_2D)
			return QAWS_STATUS_INVALID_ARGUMENT;
	P = (ol_piece*)qaws_internal_zalloc((size_t)curve_count + 1, sizeof *P);
	/* (a step per piece and at most one line per piece, the chains' starts and whether each closed) */
	S = (ol_step*)qaws_internal_malloc(sizeof *S * (2 * (size_t)curve_count + 1));
	chain_start = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * ((size_t)curve_count + 2));
	chain_closed = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * ((size_t)curve_count + 2));
	O = (qaws_outline*)qaws_internal_zalloc(1, sizeof *O);
	if (!P || !S || !chain_start || !chain_closed || !O)
		goto fail;
	for (i = 0; i < curve_count; i++)
	{
		qaws_range r = qaws_curve_get_parameter_range(curves[i]);
		qaws_eval_result_2d ea, eb;
		if ((st = qaws_curve_evaluate_2d(&ea, curves[i], r.min_value, QAWS_EVAL_FLAG_POSITION)) != QAWS_STATUS_OK ||
			(st = qaws_curve_evaluate_2d(&eb, curves[i], r.max_value, QAWS_EVAL_FLAG_POSITION)) != QAWS_STATUS_OK)
			goto fail;
		P[i].c = curves[i], P[i].a[0] = ea.position.x, P[i].a[1] = ea.position.y, P[i].b[0] = eb.position.x, P[i].b[1] = eb.position.y;
		for (k = 0; k < 2; k++)
			lo[k] = fmin(lo[k], fmin(P[i].a[k], P[i].b[k])), hi[k] = fmax(hi[k], fmax(P[i].a[k], P[i].b[k]));
	}
	tol = desc && desc->tolerance > 0 ? (double)desc->tolerance
		: (curve_count ? (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-9) * fmax(hypot(hi[0] - lo[0], hi[1] - lo[1]), 1e-300) : 0);
	gap = desc && desc->max_gap > tol ? (double)desc->max_gap : tol;
	/* pieces shorter than the tolerance (ends together and no length between) drop */
	for (i = 0; i < curve_count; i++)
	{
		qaws_scalar len = 0;
		qaws_range r = qaws_curve_get_parameter_range(curves[i]);
		if (ol_dist(P[i].a, P[i].b) <= tol && qaws_curve_compute_arc_length(&len, curves[i], r.min_value, r.max_value) == QAWS_STATUS_OK &&
			(double)len <= tol)
			P[i].used = 1, R.dropped++;
	}
	for (i = 0; i < curve_count; i++)
	{
		unsigned int first, piece;
		int end_b;
		double head[2], tail[2];
		if (P[i].used)
			continue;
		chain_start[chains] = ns, first = ns;
		P[i].used = 1, S[ns].piece = i, S[ns].reversed = 0;
		memcpy(S[ns].from, P[i].a, sizeof head), memcpy(S[ns].to, P[i].b, sizeof head), ns++;
		memcpy(head, P[i].a, sizeof head), memcpy(tail, P[i].b, sizeof tail);
		for (;;)
		{
			double dn = ol_nearest(P, curve_count, tail, &piece, &end_b), dc = ol_dist(tail, head);
			if (dc <= gap && dc <= dn)
			{
				/* (closed: the last end and the first start made one, or joined by a line) */
				if (dc <= tol)
				{
					double m[2] = { 0.5 * (tail[0] + head[0]), 0.5 * (tail[1] + head[1]) };
					memcpy(S[ns - 1].to, m, sizeof m), memcpy(S[first].from, m, sizeof m);
					R.snapped += dc > 0, R.largest_snap = (qaws_scalar)fmax((double)R.largest_snap, dc);
				}
				else
				{
					S[ns].piece = ~0u, S[ns].reversed = 0, memcpy(S[ns].from, tail, sizeof tail), memcpy(S[ns].to, head, sizeof head), ns++;
					R.bridged++, R.largest_bridge = (qaws_scalar)fmax((double)R.largest_bridge, dc);
				}
				chain_closed[chains++] = 1;
				break;
			}
			if (dn > gap)
			{
				chain_closed[chains++] = 0;
				break;
			}
			{
				double const *pa = end_b ? P[piece].b : P[piece].a, *pb = end_b ? P[piece].a : P[piece].b;
				if (dn <= tol)
				{
					double m[2] = { 0.5 * (tail[0] + pa[0]), 0.5 * (tail[1] + pa[1]) };
					memcpy(S[ns - 1].to, m, sizeof m);
					S[ns].piece = piece, S[ns].reversed = end_b, memcpy(S[ns].from, m, sizeof m), memcpy(S[ns].to, pb, sizeof tail), ns++;
					R.snapped += dn > 0, R.largest_snap = (qaws_scalar)fmax((double)R.largest_snap, dn);
				}
				else
				{
					S[ns].piece = ~0u, S[ns].reversed = 0, memcpy(S[ns].from, tail, sizeof tail), memcpy(S[ns].to, pa, sizeof tail), ns++;
					S[ns].piece = piece, S[ns].reversed = end_b, memcpy(S[ns].from, pa, sizeof tail), memcpy(S[ns].to, pb, sizeof tail), ns++;
					R.bridged++, R.largest_bridge = (qaws_scalar)fmax((double)R.largest_bridge, dn);
				}
				P[piece].used = 1, memcpy(tail, pb, sizeof tail);
			}
		}
	}
	chain_start[chains] = ns;
	/* the curves made, closed chains first */
	O->curves = (qaws_curve**)qaws_internal_zalloc((size_t)ns + 1, sizeof *O->curves);
	O->paths = (qaws_path_2d*)qaws_internal_zalloc((size_t)chains + 1, sizeof *O->paths);
	if (!O->curves || !O->paths)
		goto fail;
	{
		unsigned int pass, c;
		for (pass = 0; pass < 2; pass++)
			for (c = 0; c < chains; c++)
			{
				if ((int)chain_closed[c] != !pass)
					continue;
				O->paths[O->path_count].curves = (qaws_curve const* const*)(O->curves + O->curve_count);
				O->paths[O->path_count].curve_count = chain_start[c + 1] - chain_start[c];
				O->paths[O->path_count].closed = (int)chain_closed[c];
				for (k = chain_start[c]; k < chain_start[c + 1]; k++)
				{
					ol_step const* s = S + k;
					if (s->piece == ~0u)
					{
						qaws_scalar pts[4] = { (qaws_scalar)s->from[0], (qaws_scalar)s->from[1], (qaws_scalar)s->to[0], (qaws_scalar)s->to[1] };
						st = qaws_curve_create_polyline_2d(&O->curves[O->curve_count], pts, 2, 0);
					}
					else
						st = ol_copy(&O->curves[O->curve_count], P[s->piece].c, s->reversed, s->from, s->to);
					if (st != QAWS_STATUS_OK)
						goto fail;
					O->curve_count++;
				}
				O->path_count++;
				if (chain_closed[c])
					R.closed++;
				else
					R.open++;
			}
	}
	qaws_internal_free(P), qaws_internal_free(S), qaws_internal_free(chain_start), qaws_internal_free(chain_closed);
	if (report)
		*report = R;
	*out_outline = O;
	return QAWS_STATUS_OK;
fail:
	qaws_outline_destroy(O);
	qaws_internal_free(P), qaws_internal_free(S), qaws_internal_free(chain_start), qaws_internal_free(chain_closed);
	return st;
}

/* ======================================================================== */
/*  Placing                                                                 */
/* ======================================================================== */

#define OL_CELLS 16                     /* arc-length cells per span of the guide */
#define OL_BEND_DEPTH 14                /* a bent curve's shortest cubic: 2^-14 of its span */

/* a guide by arc length: the length at the start of each cell */
typedef struct ol_guide
{
	qaws_curve const* c;
	unsigned int n;                     /* cells */
	double *t, *s;                      /* n + 1 of each */
	double start;
	int closed;
} ol_guide;

/* the length of c from a to b (Gauss, 8 points; inside one span) */
static double ol_length(qaws_curve const* c, double a, double b)
{
	static double const x[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
	static double const w[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
	double m = 0.5 * (a + b), h = 0.5 * (b - a), l = 0;
	unsigned int i;
	for (i = 0; i < 8; i++)
	{
		qaws_eval_result_2d e;
		if (qaws_curve_evaluate_2d(&e, c, (qaws_scalar)(m + (i & 1 ? -h : h) * x[i / 2]), QAWS_EVAL_FLAG_D1) == QAWS_STATUS_OK)
			l += w[i / 2] * hypot(e.d1.x, e.d1.y);
	}
	return l * h;
}

static qaws_status ol_guide_make(ol_guide* g, qaws_curve const* c, double start)
{
	unsigned int k, i;
	g->c = c, g->start = start, g->closed = qaws_curve_is_closed(c);
	g->t = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), OL_CELLS, (size_t)c->span_count + 1));
	g->s = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), OL_CELLS, (size_t)c->span_count + 1));
	if (!g->t || !g->s)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	g->t[0] = c->span_boundaries[0], g->s[0] = 0;
	for (k = 0; k < c->span_count; k++)
	{
		double a = c->span_boundaries[k], b = c->span_boundaries[k + 1];
		for (i = 1; i <= OL_CELLS && b > a; i++)
		{
			g->n++;
			g->t[g->n] = i == OL_CELLS ? b : a + (b - a) * i / OL_CELLS;
			g->s[g->n] = g->s[g->n - 1] + ol_length(c, g->t[g->n - 1], g->t[g->n]);
		}
	}
	return g->n && g->s[g->n] > 0 && isfinite(g->s[g->n]) ? QAWS_STATUS_OK : QAWS_STATUS_INVALID_ARGUMENT;
}

/* the guide at layout x: its point, unit tangent and curvature */
static void ol_guide_at(ol_guide const* g, double x, double* p, double* t, double* k)
{
	double s = x + g->start, all = g->s[g->n], past = 0, u, v;
	unsigned int lo = 0, hi = g->n, it;
	qaws_eval_result_2d e;
	if (g->closed)
		s -= all * floor(s / all);
	else if (s < 0)
		past = s, s = 0;
	else if (s > all)
		past = s - all, s = all;
	while (hi - lo > 1)
	{
		unsigned int m = (lo + hi) / 2;
		if (g->s[m] <= s) lo = m;
		else hi = m;
	}
	{
		double a = g->t[lo], b = g->t[lo + 1], l = g->s[lo + 1] - g->s[lo];
		u = l > 0 ? a + (b - a) * (s - g->s[lo]) / l : a;
		for (it = 0; it < 20 && l > 0; it++)
		{
			double d, was = u;
			qaws_curve_evaluate_2d(&e, g->c, (qaws_scalar)u, QAWS_EVAL_FLAG_D1);
			v = hypot(e.d1.x, e.d1.y);
			if (!(v > 0))
				break;
			d = (g->s[lo] + ol_length(g->c, a, u) - s) / v;
			u -= d;
			u = u < a ? a : (u > b ? b : u);
			if (fabs(d) <= 1e-15 * (fabs(b) + fabs(a)) || u == was)
				break;
		}
	}
	qaws_curve_evaluate_2d(&e, g->c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
	v = hypot(e.d1.x, e.d1.y);
	t[0] = v > 0 ? e.d1.x / v : 1, t[1] = v > 0 ? e.d1.y / v : 0;
	*k = v > 0 && past == 0 ? ((double)e.d1.x * e.d2.y - (double)e.d1.y * e.d2.x) / (v * v * v) : 0;
	p[0] = e.position.x + past * t[0], p[1] = e.position.y + past * t[1];
}

typedef struct ol_bend
{
	ol_guide const* g;
	qaws_curve const* c;                /* one span */
	double tol;
	qaws_scalar* cp;                    /* cubics end to end: 3 count + 1 points */
	unsigned int count, cap;
	qaws_status st;
} ol_bend;

/* the bent curve at u: P = G(x) + y N(x); its derivative with G' = T, N' = -k T */
static void ol_bent_at(ol_bend const* b, double u, double* p, double* d)
{
	qaws_eval_result_2d e;
	double g[2], t[2], k, f;
	qaws_curve_evaluate_2d(&e, b->c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	ol_guide_at(b->g, e.position.x, g, t, &k);
	f = e.d1.x * (1 - e.position.y * k);
	p[0] = g[0] - e.position.y * t[1], p[1] = g[1] + e.position.y * t[0];
	d[0] = f * t[0] - e.d1.y * t[1], d[1] = f * t[1] + e.d1.y * t[0];
}

/* the Hermite cubic from ua to ub, halved while it misses the bent curve */
static void ol_bend_fit(ol_bend* b, double ua, double const* pa, double const* da, double ub, double const* pb, double const* db, unsigned int depth)
{
	double h = (ub - ua) / 3, q[4][2], mid[2][2], err = 0;
	unsigned int i, k;
	if (b->st != QAWS_STATUS_OK)
		return;
	for (k = 0; k < 2; k++)
		q[0][k] = pa[k], q[1][k] = pa[k] + h * da[k], q[2][k] = pb[k] - h * db[k], q[3][k] = pb[k];
	for (i = 1; i < 4; i++)
	{
		double w = 0.25 * i, v = 1 - w, p[2], d[2], r[2];
		ol_bent_at(b, ua + (ub - ua) * w, p, d);
		if (i == 2)
			memcpy(mid[0], p, sizeof p), memcpy(mid[1], d, sizeof d);
		for (k = 0; k < 2; k++)
			r[k] = v * v * v * q[0][k] + 3 * v * v * w * q[1][k] + 3 * v * w * w * q[2][k] + w * w * w * q[3][k] - p[k];
		err = fmax(err, hypot(r[0], r[1]));
	}
	if (err > b->tol && depth < OL_BEND_DEPTH)
	{
		double um = 0.5 * (ua + ub);
		ol_bend_fit(b, ua, pa, da, um, mid[0], mid[1], depth + 1);
		ol_bend_fit(b, um, mid[0], mid[1], ub, pb, db, depth + 1);
		return;
	}
	if (b->count == b->cap)
	{
		unsigned int cap = qaws_internal_grow(b->cap, (size_t)b->count + 1, 16);
		qaws_scalar* m = cap ? (qaws_scalar*)qaws_internal_realloc(b->cp, qaws_internal_mul3(sizeof(qaws_scalar), 6, (size_t)cap + 1)) : NULL;
		if (!m)
		{
			b->st = QAWS_STATUS_ALLOCATION_FAILURE;
			return;
		}
		b->cp = m, b->cap = cap;
	}
	for (i = b->count ? 1 : 0; i < 4; i++)
		for (k = 0; k < 2; k++)
			b->cp[2 * (3 * b->count + i) + k] = (qaws_scalar)q[i][k];
	b->count++;
}

/* span k of c bent along g: a line where it stays one (across the guide, or along a straight part), else a B-spline */
static qaws_status ol_bend_span(qaws_curve** out, qaws_curve const* c, unsigned int span, ol_guide const* g, double tol)
{
	ol_bend b;
	qaws_curve* piece = NULL;
	double pa[2], da[2], pb[2], db[2], l;
	qaws_range r;
	unsigned int i, line = 1;
	memset(&b, 0, sizeof b);
	b.g = g, b.c = c, b.tol = tol;
	/* (a span alone: its end derivatives are its own) */
	if (c->span_count > 1)
	{
		if ((b.st = qaws_curve_extract(&piece, c, c->span_boundaries[span], c->span_boundaries[span + 1])) != QAWS_STATUS_OK)
			return b.st;
		b.c = piece;
	}
	r = qaws_curve_get_parameter_range(b.c);
	ol_bent_at(&b, r.min_value, pa, da), ol_bent_at(&b, r.max_value, pb, db);
	ol_bend_fit(&b, r.min_value, pa, da, r.max_value, pb, db, 0);
	l = hypot(pb[0] - pa[0], pb[1] - pa[1]);
	for (i = 1; i < 3 * b.count && line; i++)
	{
		double x = b.cp[2 * i] - pa[0], y = b.cp[2 * i + 1] - pa[1], along = l > 0 ? (x * (pb[0] - pa[0]) + y * (pb[1] - pa[1])) / l : -1;
		line = along >= 0 && along <= l && fabs(x * (pb[1] - pa[1]) - y * (pb[0] - pa[0])) <= 1e-3 * tol * l;
	}
	if (b.st == QAWS_STATUS_OK && line)
	{
		qaws_scalar q[4] = { (qaws_scalar)pa[0], (qaws_scalar)pa[1], (qaws_scalar)pb[0], (qaws_scalar)pb[1] };
		b.st = qaws_curve_create_polyline_2d(out, q, 2, 0);
	}
	else if (b.st == QAWS_STATUS_OK)
	{
		unsigned int n = 3 * b.count + 1;
		qaws_scalar* kn = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n + 4));
		qaws_bspline_desc d;
		if (!kn)
			b.st = QAWS_STATUS_ALLOCATION_FAILURE;
		else
		{
			for (i = 0; i < n + 4; i++)
				kn[i] = (qaws_scalar)(i == 0 ? 0 : (i == n + 3 ? b.count : (i - 1) / 3));
			memset(&d, 0, sizeof d);
			d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = b.cp, d.control_point_count = n, d.knots = kn, d.knot_count = n + 4;
			b.st = qaws_curve_create_bspline(out, &d);
			qaws_internal_free(kn);
		}
	}
	qaws_internal_free(b.cp);
	qaws_curve_destroy(piece);
	return b.st;
}

/* curves and paths made on the way (paths by first curve and count) */
typedef struct ol_set
{
	qaws_curve** c;
	unsigned int n, cap;
	unsigned int *first, *count, np, capp;
} ol_set;

static qaws_status ol_set_add(ol_set* S, qaws_curve* c)
{
	if (S->n == S->cap)
	{
		unsigned int cap = qaws_internal_grow(S->cap, (size_t)S->n + 1, 256);
		qaws_curve** m = cap ? (qaws_curve**)qaws_internal_realloc(S->c, qaws_internal_mul2(sizeof *m, cap)) : NULL;
		if (!m)
		{
			qaws_curve_destroy(c);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		S->c = m, S->cap = cap;
	}
	S->c[S->n++] = c;
	S->count[S->np - 1]++;
	return QAWS_STATUS_OK;
}

static qaws_status ol_set_path(ol_set* S)
{
	if (S->np == S->capp)
	{
		unsigned int cap = qaws_internal_grow(S->capp, (size_t)S->np + 1, 64);
		unsigned int* a = cap ? (unsigned int*)qaws_internal_realloc(S->first, qaws_internal_mul2(sizeof *a, cap)) : NULL;
		if (a) S->first = a;
		a = a ? (unsigned int*)qaws_internal_realloc(S->count, qaws_internal_mul2(sizeof *a, cap)) : NULL;
		if (!a)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		S->count = a, S->capp = cap;
	}
	S->first[S->np] = S->n, S->count[S->np] = 0, S->np++;
	return QAWS_STATUS_OK;
}

static void ol_set_free(ol_set* S)
{
	unsigned int i;
	for (i = 0; i < S->n; i++)
		qaws_curve_destroy(S->c[i]);
	qaws_internal_free(S->c), qaws_internal_free(S->first), qaws_internal_free(S->count);
}

/* one placed path: the curves under m, travel turned round when m mirrors */
static qaws_status ol_place_path(ol_set* S, qaws_path_2d const* p, double const* m)
{
	int mirror = m[0] * m[4] - m[1] * m[3] < 0;
	qaws_scalar q[6];
	unsigned int i;
	qaws_status st = ol_set_path(S);
	for (i = 0; i < 6; i++)
		q[i] = (qaws_scalar)m[i];
	for (i = 0; i < p->curve_count && st == QAWS_STATUS_OK; i++)
	{
		qaws_curve *c = NULL, *r = NULL;
		st = qaws_curve_transform_2d(&c, p->curves[mirror ? p->curve_count - 1 - i : i], q);
		if (st == QAWS_STATUS_OK && mirror)
		{
			st = qaws_curve_reverse(&r, c);
			qaws_curve_destroy(c);
			c = r;
		}
		if (st == QAWS_STATUS_OK)
			st = ol_set_add(S, c);
	}
	return st;
}

static int ol_place_valid(qaws_outline_place_desc const* d)
{
	unsigned int i, j;
	if (!d || (d->shape_count && !d->shapes) || (d->placement_count && !d->placements) || !(d->tolerance >= 0) || !isfinite((double)d->tolerance) ||
		(d->guide && (qaws_curve_get_dimension(d->guide) != QAWS_DIMENSION_2D || !isfinite((double)d->guide_start))))
		return 0;
	for (i = 0; i < d->shape_count; i++)
	{
		if (d->shapes[i].path_count && !d->shapes[i].paths)
			return 0;
		for (j = 0; j < d->shapes[i].path_count; j++)
			if (!d->shapes[i].paths[j].closed)
				return 0;
	}
	for (i = 0; i < d->placement_count; i++)
	{
		if (d->placements[i].shape >= d->shape_count || !isfinite((double)d->placements[i].anchor))
			return 0;
		for (j = 0; j < 6; j++)
			if (!isfinite((double)d->placements[i].m[j]))
				return 0;
	}
	return 1;
}

qaws_status qaws_outline_place(qaws_clip_result** out_result, qaws_outline_place_desc const* desc)
{
	qaws_clip_result** simple = NULL;   /* each used shape as a simple region */
	double* scale = NULL;               /* its largest placement's */
	ol_set flat, bent;
	ol_set* last = &flat;
	ol_guide g;
	qaws_path_2d* paths = NULL;
	qaws_clip_desc cd;
	unsigned int i, j, k;
	qaws_status st = QAWS_STATUS_OK;
	if (out_result)
		*out_result = NULL;
	if (!out_result || !ol_place_valid(desc))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&flat, 0, sizeof flat), memset(&bent, 0, sizeof bent), memset(&g, 0, sizeof g);
	simple = (qaws_clip_result**)qaws_internal_zalloc((size_t)desc->shape_count + 1, sizeof *simple);
	scale = (double*)qaws_internal_zalloc((size_t)desc->shape_count + 1, sizeof *scale);
	if (!simple || !scale)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK && desc->guide)
		st = ol_guide_make(&g, desc->guide, (double)desc->guide_start);
	for (i = 0; i < desc->placement_count && st == QAWS_STATUS_OK; i++)
	{
		qaws_scalar const* m = desc->placements[i].m;
		scale[desc->placements[i].shape] = fmax(scale[desc->placements[i].shape], fmax(hypot(m[0], m[3]), hypot(m[1], m[4])));
	}
	for (i = 0; i < desc->placement_count && st == QAWS_STATUS_OK; i++)
	{
		qaws_outline_placement const* q = &desc->placements[i];
		double m[6];
		for (k = 0; k < 6; k++)
			m[k] = q->m[k];
		if (!simple[q->shape])
		{
			memset(&cd, 0, sizeof cd);
			cd.subjects = desc->shapes[q->shape].paths, cd.subject_count = desc->shapes[q->shape].path_count;
			cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = desc->fill_rule, cd.executor = desc->executor;
			cd.tolerance = (qaws_scalar)(scale[q->shape] > 0 ? (double)desc->tolerance / scale[q->shape] : 0);
			if ((st = qaws_clip_execute(&simple[q->shape], &cd)) != QAWS_STATUS_OK)
				break;
		}
		if (desc->guide && !desc->bend)
		{
			/* (x, y) to G(a) + (x - a) T + y N */
			double p[2], t[2], kk, w[6];
			ol_guide_at(&g, (double)q->anchor, p, t, &kk);
			for (k = 0; k < 3; k++)
			{
				double x = m[k] - (k == 2 ? (double)q->anchor : 0), y = m[3 + k];
				w[k] = t[0] * x - t[1] * y + (k == 2 ? p[0] : 0);
				w[3 + k] = t[1] * x + t[0] * y + (k == 2 ? p[1] : 0);
			}
			memcpy(m, w, sizeof m);
		}
		for (j = 0; j < qaws_clip_result_get_path_count(simple[q->shape]) && st == QAWS_STATUS_OK; j++)
		{
			qaws_path_2d p;
			st = qaws_clip_result_get_path(&p, simple[q->shape], j);
			if (st == QAWS_STATUS_OK)
				st = ol_place_path(&flat, &p, m);
		}
	}
	if (st == QAWS_STATUS_OK && desc->guide && desc->bend && flat.n)
	{
		double tol = desc->tolerance > 0 ? (double)desc->tolerance
			: (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-6) * (double)qaws_internal_flatten_extent((qaws_curve const* const*)flat.c, flat.n, 2, NULL, 0);
		last = &bent;
		for (i = 0; i < flat.np && st == QAWS_STATUS_OK; i++)
		{
			st = ol_set_path(&bent);
			for (j = 0; j < flat.count[i] && st == QAWS_STATUS_OK; j++)
			{
				qaws_curve const* c = flat.c[flat.first[i] + j];
				for (k = 0; k < c->span_count && st == QAWS_STATUS_OK; k++)
				{
					qaws_curve* b = NULL;
					if (!(c->span_boundaries[k + 1] > c->span_boundaries[k]))
						continue;
					st = ol_bend_span(&b, c, k, &g, tol);
					if (st == QAWS_STATUS_OK)
						st = ol_set_add(&bent, b);
				}
			}
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		paths = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof *paths, (size_t)last->np + 1));
		if (!paths)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	if (st == QAWS_STATUS_OK)
	{
		for (i = 0; i < last->np; i++)
			paths[i].curves = (qaws_curve const* const*)(last->c + last->first[i]), paths[i].curve_count = last->count[i], paths[i].closed = 1;
		memset(&cd, 0, sizeof cd);
		cd.subjects = paths, cd.subject_count = last->np, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
		cd.tolerance = desc->tolerance, cd.executor = desc->executor;
		st = qaws_clip_execute(out_result, &cd);
	}
	for (i = 0; simple && i < desc->shape_count; i++)
		qaws_clip_result_destroy(simple[i]);
	qaws_internal_free(simple), qaws_internal_free(scale), qaws_internal_free(paths);
	qaws_internal_free(g.t), qaws_internal_free(g.s);
	ol_set_free(&flat), ol_set_free(&bent);
	return st;
}
