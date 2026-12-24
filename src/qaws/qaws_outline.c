#include "qaws_platform.h"
#if QAWS_SCALAR_IS_FLOAT
#include "qaws_both.h"                  /* (strokes are worked out in double) */
#endif
#include "qaws_alloc.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_outline.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_nurbs.h"
#include "qaws_bspline.h"
#include "qaws_arc.h"
#include "qaws_clip_engine.h"
#include "qaws_operations.h"
#include "qaws_triangulate.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_flatten.h"
#include "internal/qaws_internal_triangulate.h"
#include <math.h>
#include <stdlib.h>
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
/* shortcut: a deformed curve's shortest cubic is 2^-14 of its span, reached only where the guide has a corner, placed that
   closely; cut the curves at the guide's corners if such guides come up */
#define OL_BEND_DEPTH 14

/* a guide by arc length: the length at the start of each cell */
typedef struct ol_guide
{
	qaws_curve const* c;
	unsigned int n;                     /* cells */
	double *t, *s;                      /* n + 1 of each */
	double start;
	int closed;
} ol_guide;

/* the speed of c at t, in the plane (a 3D curve's z apart) */
static double ol_speed(qaws_curve const* c, double t)
{
	if (c->dimension == QAWS_DIMENSION_3D)
	{
		qaws_eval_result_3d e;
		return qaws_curve_evaluate_3d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_D1) == QAWS_STATUS_OK ? hypot(e.d1.x, e.d1.y) : 0;
	}
	else
	{
		qaws_eval_result_2d e;
		return qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_D1) == QAWS_STATUS_OK ? hypot(e.d1.x, e.d1.y) : 0;
	}
}

/* the length of c from a to b (Gauss, 8 points; inside one span) */
static double ol_length(qaws_curve const* c, double a, double b)
{
	static double const x[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
	static double const w[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
	double m = 0.5 * (a + b), h = 0.5 * (b - a), l = 0;
	unsigned int i;
	for (i = 0; i < 8; i++)
		l += w[i / 2] * ol_speed(c, m + (i & 1 ? -h : h) * x[i / 2]);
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

/* the parameter at length s from the curve's start, s within it */
static double ol_guide_param(ol_guide const* g, double s)
{
	unsigned int lo = 0, hi = g->n, it;
	double a, b, l, u;
	while (hi - lo > 1)
	{
		unsigned int m = (lo + hi) / 2;
		if (g->s[m] <= s) lo = m;
		else hi = m;
	}
	a = g->t[lo], b = g->t[lo + 1], l = g->s[lo + 1] - g->s[lo];
	u = l > 0 ? a + (b - a) * (s - g->s[lo]) / l : a;
	for (it = 0; it < 20 && l > 0; it++)
	{
		double d, was = u, v = ol_speed(g->c, u);
		if (!(v > 0))
			break;
		d = (g->s[lo] + ol_length(g->c, a, u) - s) / v;
		u -= d;
		u = u < a ? a : (u > b ? b : u);
		if (fabs(d) <= 1e-15 * (fabs(b) + fabs(a)) || u == was)
			break;
	}
	return u;
}

/* the guide at layout x: its point, unit tangent and curvature */
static void ol_guide_at(ol_guide const* g, double x, double* p, double* t, double* k)
{
	double s = x + g->start, all = g->s[g->n], past = 0, u, v;
	qaws_eval_result_2d e;
	if (g->closed)
		s -= all * floor(s / all);
	else if (s < 0)
		past = s, s = 0;
	else if (s > all)
		past = s - all, s = all;
	u = ol_guide_param(g, s);
	qaws_curve_evaluate_2d(&e, g->c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
	v = hypot(e.d1.x, e.d1.y);
	t[0] = v > 0 ? e.d1.x / v : 1, t[1] = v > 0 ? e.d1.y / v : 0;
	*k = v > 0 && past == 0 ? ((double)e.d1.x * e.d2.y - (double)e.d1.y * e.d2.x) / (v * v * v) : 0;
	p[0] = e.position.x + past * t[0], p[1] = e.position.y + past * t[1];
}

/* the image of a curve, fitted by cubics end to end */
typedef struct ol_fit
{
	void (*at)(void const* user, double u, double* p, double* d);   /* the image at u and its derivative */
	void const* user;
	double tol;
	qaws_scalar* cp;                    /* 3 count + 1 points */
	unsigned int count, cap;
	qaws_status st;
} ol_fit;

/* the Hermite cubic from ua to ub, halved while it misses the image */
static void ol_fit_piece(ol_fit* b, double ua, double const* pa, double const* da, double ub, double const* pb, double const* db, unsigned int depth)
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
		b->at(b->user, ua + (ub - ua) * w, p, d);
		if (i == 2)
			memcpy(mid[0], p, sizeof p), memcpy(mid[1], d, sizeof d);
		for (k = 0; k < 2; k++)
			r[k] = v * v * v * q[0][k] + 3 * v * v * w * q[1][k] + 3 * v * w * w * q[2][k] + w * w * w * q[3][k] - p[k];
		err = fmax(err, hypot(r[0], r[1]));
	}
	if (err > b->tol && depth < OL_BEND_DEPTH)
	{
		double um = 0.5 * (ua + ub);
		ol_fit_piece(b, ua, pa, da, um, mid[0], mid[1], depth + 1);
		ol_fit_piece(b, um, mid[0], mid[1], ub, pb, db, depth + 1);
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

static void ol_fit_range(ol_fit* b, double ua, double ub)
{
	double pa[2], da[2], pb[2], db[2];
	b->at(b->user, ua, pa, da), b->at(b->user, ub, pb, db);
	ol_fit_piece(b, ua, pa, da, ub, pb, db, 0);
}

/* the fitted cubics as one curve (a line where they stay on one), the fit freed */
static qaws_status ol_fit_end(qaws_curve** out, ol_fit* b)
{
	unsigned int i, line = 1, n = 3 * b->count + 1;
	*out = NULL;
	if (b->st == QAWS_STATUS_OK)
	{
		qaws_scalar const *a = b->cp, *z = b->cp + 2 * (n - 1);
		double x1 = (double)z[0] - a[0], y1 = (double)z[1] - a[1], l = hypot(x1, y1);
		for (i = 1; i + 1 < n && line; i++)
		{
			double x = (double)b->cp[2 * i] - a[0], y = (double)b->cp[2 * i + 1] - a[1], along = l > 0 ? (x * x1 + y * y1) / l : -1;
			line = along >= 0 && along <= l && fabs(x * y1 - y * x1) <= 1e-3 * b->tol * l;
		}
		if (line)
		{
			qaws_scalar q[4] = { a[0], a[1], z[0], z[1] };
			b->st = qaws_curve_create_polyline_2d(out, q, 2, 0);
		}
		else
		{
			qaws_scalar* kn = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (size_t)n + 4));
			qaws_bspline_desc d;
			if (!kn)
				b->st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
			{
				for (i = 0; i < n + 4; i++)
					kn[i] = (qaws_scalar)(i == 0 ? 0 : (i == n + 3 ? b->count : (i - 1) / 3));
				memset(&d, 0, sizeof d);
				d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = b->cp, d.control_point_count = n, d.knots = kn, d.knot_count = n + 4;
				b->st = qaws_curve_create_bspline(out, &d);
				qaws_internal_free(kn);
			}
		}
	}
	qaws_internal_free(b->cp);
	return b->st;
}

/* c at u, its derivative as seen from inside the span [a, b] (at a corner between spans each side has its own) */
static void ol_eval_in(qaws_curve const* c, double a, double b, double u, double* p, double* d)
{
	qaws_eval_result_2d e, f;
	double in = (b - a) * (sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-9), v = u < a + in ? a + in : (u > b - in ? b - in : u);
	qaws_curve_evaluate_2d(&e, c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION);
	qaws_curve_evaluate_2d(&f, c, (qaws_scalar)v, QAWS_EVAL_FLAG_D1);
	p[0] = e.position.x, p[1] = e.position.y, d[0] = f.d1.x, d[1] = f.d1.y;
}

typedef struct ol_morph
{
	ol_guide const* g;
	qaws_curve const* c;
	double a, b;                        /* the span */
} ol_morph;

/* the morphed curve at u: P = G(x) + y N(x); its derivative with G' = T, N' = -k T */
static void ol_morph_at(void const* user, double u, double* p, double* d)
{
	ol_morph const* m = (ol_morph const*)user;
	double q[2], e[2], g[2], t[2], k, f;
	ol_eval_in(m->c, m->a, m->b, u, q, e);
	ol_guide_at(m->g, q[0], g, t, &k);
	f = e[0] * (1 - q[1] * k);
	p[0] = g[0] - q[1] * t[1], p[1] = g[1] + q[1] * t[0];
	d[0] = f * t[0] - e[1] * t[1], d[1] = f * t[1] + e[1] * t[0];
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

/* paths [first, np) of flat morphed onto g, into out */
static qaws_status ol_morph_paths(ol_set* out, ol_set const* flat, unsigned int first, ol_guide const* g, double tol)
{
	unsigned int i, j, k;
	qaws_status st = QAWS_STATUS_OK;
	for (i = first; i < flat->np && st == QAWS_STATUS_OK; i++)
	{
		st = ol_set_path(out);
		for (j = 0; j < flat->count[i] && st == QAWS_STATUS_OK; j++)
		{
			qaws_curve const* c = flat->c[flat->first[i] + j];
			for (k = 0; k < c->span_count && st == QAWS_STATUS_OK; k++)
			{
				ol_morph m;
				ol_fit b;
				qaws_curve* r;
				m.g = g, m.c = c, m.a = c->span_boundaries[k], m.b = c->span_boundaries[k + 1];
				if (!(m.b > m.a))
					continue;
				memset(&b, 0, sizeof b);
				b.at = ol_morph_at, b.user = &m, b.tol = tol;
				ol_fit_range(&b, m.a, m.b);
				st = ol_fit_end(&r, &b);
				if (st == QAWS_STATUS_OK)
					st = ol_set_add(out, r);
			}
		}
	}
	return st;
}

/* ------------------------------------------------------------------------ */
/*  As rigid as possible                                                    */
/* ------------------------------------------------------------------------ */

#define OL_ARAP_ROUNDS 1000             /* turn, then solve; most stop well before */
#define OL_ARAP_PULL 2                  /* the pull to the morphed place over the rigidity, at stiffness 1 */

/* a meshed shape: rest places v, places now p, their targets m */
typedef struct ol_mesh
{
	unsigned int nv, nt;
	unsigned int* t;                    /* 3 per triangle */
	double *w;                          /* 3 per triangle: half the cotangent across from its edge k -> k + 1 */
	double *v, *p, *m;                  /* 2 per vertex */
	double *pull, *diag;                /* per vertex */
	double *f;                          /* 4 per vertex: the map near it, row by row */
	double *work;                       /* 6 per vertex */
	double* l;                          /* the band factor */
	unsigned int *place, band;          /* each vertex's row */
} ol_mesh;

/* L L^T = Laplacian + pull as a band: the vertices ordered by distance from one far end of each part, which for strokes
   is along them, so the band stays narrow; row i holds columns i - band to i */
static qaws_status ol_mesh_factor(ol_mesh* M)
{
	unsigned int n = M->nv, i, k, seen = 0, turn, *deg, *nb, *queue;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	size_t w;
	M->place = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), n));
	deg = (unsigned int*)qaws_internal_zalloc((size_t)n + 2, sizeof *deg);
	nb = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof *nb, 6, (size_t)M->nt + 1));
	queue = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *queue, n));
	if (!M->place || !deg || !nb || !queue)
		goto done;
	/* neighbours (one across an inner edge twice) */
	for (i = 0; i < 3 * M->nt; i++)
		deg[M->t[i] + 2] += 2;
	for (i = 2; i < n + 2; i++)
		deg[i] += deg[i - 1];
	for (i = 0; i < M->nt; i++)
		for (k = 0; k < 3; k++)
			nb[deg[M->t[3 * i + k] + 1]++] = M->t[3 * i + (k + 1) % 3], nb[deg[M->t[3 * i + k] + 1]++] = M->t[3 * i + (k + 2) % 3];
	for (i = 0; i < n; i++)
		M->place[i] = ~0u;
	for (i = 0; i < n; i++)
	{
		unsigned int from = i, first = seen, head;
		if (M->place[i] != ~0u)
			continue;
		/* (the last vertex reached from any one is at a far end: from there again) */
		for (turn = 0; turn < 3; turn++)
		{
			for (k = first; k < seen; k++)
				M->place[queue[k]] = ~0u;
			seen = head = first;
			queue[seen] = from, M->place[from] = seen++;
			for (; head < seen; head++)
				for (k = deg[queue[head]]; k < deg[queue[head] + 1]; k++)
					if (M->place[nb[k]] == ~0u)
						queue[seen] = nb[k], M->place[nb[k]] = seen++;
			from = queue[seen - 1];
		}
	}
	M->band = 0;
	for (i = 0; i < 3 * M->nt; i++)
	{
		unsigned int a = M->place[M->t[i]], b = M->place[M->t[i % 3 == 2 ? i - 2 : i + 1]];
		M->band = a > b + M->band ? a - b : (b > a + M->band ? b - a : M->band);
	}
	w = (size_t)M->band + 1;
	M->l = (double*)qaws_internal_zalloc(qaws_internal_mul2(n, w), sizeof(double));
	if (!M->l)
		goto done;
	for (i = 0; i < n; i++)
		M->l[M->place[i] * w + M->band] = M->diag[i];
	for (i = 0; i < 3 * M->nt; i++)
	{
		unsigned int a = M->place[M->t[i]], b = M->place[M->t[i % 3 == 2 ? i - 2 : i + 1]], hi = a > b ? a : b, lo = a > b ? b : a;
		M->l[hi * w + M->band - (hi - lo)] -= M->w[i];
	}
	st = QAWS_STATUS_OK;
	for (i = 0; i < n; i++)
	{
		double* row = M->l + i * w;
		unsigned int a = i > M->band ? i - M->band : 0, c, e;
		for (c = a; c <= i; c++)
		{
			double const* up = M->l + c * w;
			double v = row[M->band - (i - c)];
			for (e = c > M->band && c - M->band > a ? c - M->band : a; e < c; e++)
				v -= row[M->band - (i - e)] * up[M->band - (c - e)];
			if (c < i)
				row[M->band - (i - c)] = v / up[M->band];
			else if (v > 0)
				row[M->band] = sqrt(v);
			else
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				goto done;
			}
		}
	}
done:
	qaws_internal_free(deg), qaws_internal_free(nb), qaws_internal_free(queue);
	return st;
}

/* x with (L L^T) x = b, 2 columns, both by vertex; y: room for one vector */
static void ol_mesh_back(ol_mesh const* M, double const* b, double* x, double* y)
{
	unsigned int n = M->nv, i, c, k, w = M->band + 1;
	for (i = 0; i < n; i++)
		y[2 * M->place[i]] = b[2 * i], y[2 * M->place[i] + 1] = b[2 * i + 1];
	for (i = 0; i < n; i++)
	{
		double const* row = M->l + (size_t)i * w;
		for (c = i > M->band ? i - M->band : 0; c < i; c++)
			for (k = 0; k < 2; k++)
				y[2 * i + k] -= row[M->band - (i - c)] * y[2 * c + k];
		y[2 * i] /= row[M->band], y[2 * i + 1] /= row[M->band];
	}
	for (i = n; i-- > 0;)
	{
		double const* row = M->l + (size_t)i * w;
		y[2 * i] /= row[M->band], y[2 * i + 1] /= row[M->band];
		for (c = i > M->band ? i - M->band : 0; c < i; c++)
			for (k = 0; k < 2; k++)
				y[2 * c + k] -= row[M->band - (i - c)] * y[2 * i + k];
	}
	for (i = 0; i < n; i++)
		x[2 * i] = y[2 * M->place[i]], x[2 * i + 1] = y[2 * M->place[i] + 1];
}

/* triangle i's rotation nearest its map now: cos, sin */
static void ol_mesh_turn(ol_mesh const* M, unsigned int i, double* r)
{
	double c = 0, s = 0, l;
	unsigned int k;
	for (k = 0; k < 3; k++)
	{
		double const *a = M->v + 2 * M->t[3 * i + k], *b = M->v + 2 * M->t[3 * i + (k + 1) % 3];
		double const *p = M->p + 2 * M->t[3 * i + k], *q = M->p + 2 * M->t[3 * i + (k + 1) % 3];
		double e[2] = { b[0] - a[0], b[1] - a[1] }, g[2] = { q[0] - p[0], q[1] - p[1] };
		c += M->w[3 * i + k] * (e[0] * g[0] + e[1] * g[1]), s += M->w[3 * i + k] * (e[0] * g[1] - e[1] * g[0]);
	}
	l = hypot(c, s);
	r[0] = l > 0 ? c / l : 1, r[1] = l > 0 ? s / l : 0;
}

/* the places that minimize sum over triangles of area |J - R|^2 plus the pull, from p: rotations, then a linear solve */
static qaws_status ol_mesh_solve(ol_mesh* M, double size)
{
	unsigned int n = 2 * M->nv, round, i, k;
	double *b = M->work, *x = b + n, *y = x + n;
	qaws_status st = ol_mesh_factor(M);
	for (round = 0; round < OL_ARAP_ROUNDS && st == QAWS_STATUS_OK; round++)
	{
		double moved = 0;
		for (i = 0; i < n; i++)
			b[i] = M->pull[i / 2] * M->m[i];
		for (i = 0; i < M->nt; i++)
		{
			double t[2];
			ol_mesh_turn(M, i, t);
			for (k = 0; k < 3; k++)
			{
				unsigned int u = M->t[3 * i + k], v = M->t[3 * i + (k + 1) % 3];
				double e[2] = { M->v[2 * u] - M->v[2 * v], M->v[2 * u + 1] - M->v[2 * v + 1] }, w = M->w[3 * i + k];
				double gx = w * (t[0] * e[0] - t[1] * e[1]), gy = w * (t[1] * e[0] + t[0] * e[1]);
				b[2 * u] += gx, b[2 * u + 1] += gy, b[2 * v] -= gx, b[2 * v + 1] -= gy;
			}
		}
		ol_mesh_back(M, b, x, y);
		for (i = 0; i < n; i++)
			moved = fmax(moved, fabs(x[i] - M->p[i])), M->p[i] = x[i];
		if (moved <= 1e-5 * size)
			break;
	}
	return st;
}

/* between two mesh vertices along a boundary curve: near each, the curve moves by the map there, smoothly from one to the
   other, so that it stays smooth across them and keeps its corners */
typedef struct ol_drag
{
	qaws_curve const* c;
	double a, b;                        /* the span */
	double t0, t1;                      /* the vertices' parameters (they may lie past the span) */
	double const *v[2], *p[2], *f[2];
} ol_drag;

static void ol_drag_at(void const* user, double u, double* p, double* d)
{
	ol_drag const* g = (ol_drag const*)user;
	double q[2], e[2], x[2][2], y[2][2], l = g->t1 - g->t0, w = l > 0 ? (u - g->t0) / l : 0, s, ds;
	unsigned int i, k;
	w = w < 0 ? 0 : (w > 1 ? 1 : w);
	s = w * w * (3 - 2 * w), ds = l > 0 ? 6 * w * (1 - w) / l : 0;
	ol_eval_in(g->c, g->a, g->b, u, q, e);
	for (i = 0; i < 2; i++)
		for (k = 0; k < 2; k++)
			x[i][k] = g->p[i][k] + g->f[i][2 * k] * (q[0] - g->v[i][0]) + g->f[i][2 * k + 1] * (q[1] - g->v[i][1]),
			y[i][k] = g->f[i][2 * k] * e[0] + g->f[i][2 * k + 1] * e[1];
	for (k = 0; k < 2; k++)
		p[k] = x[0][k] + s * (x[1][k] - x[0][k]), d[k] = y[0][k] + s * (y[1][k] - y[0][k]) + ds * (x[1][k] - x[0][k]);
}

typedef struct ol_stop { double t; unsigned int v; } ol_stop;

static int ol_cmp_stop(void const* a, void const* b)
{
	double s = ((ol_stop const*)a)->t, t = ((ol_stop const*)b)->t;
	return s < t ? -1 : s > t;
}

static unsigned int ol_mesh_nearest(qaws_mesh_2d const* T, unsigned int nv, double const* q)
{
	double best = HUGE_VAL;
	unsigned int i, at = 0, c;
	qaws_scalar t;
	for (i = 0; i < nv; i++)
	{
		double d = hypot(qaws_mesh_2d_get_vertex(T, i).x - q[0], qaws_mesh_2d_get_vertex(T, i).y - q[1]);
		if (d < best && qaws_mesh_2d_get_vertex_source(&c, &t, T, i))
			best = d, at = i;
	}
	return at;
}

/* the mesh's boundary curves moved with it, into out: paths from curves in turn, each closed where it comes back */
static qaws_status ol_mesh_curves(ol_set* out, ol_mesh const* M, qaws_mesh_2d const* T, double tol)
{
	unsigned int nc = qaws_mesh_2d_get_boundary_curve_count(T), i, j, k, open = 0, first = 0;
	unsigned int* at = (unsigned int*)qaws_internal_zalloc((size_t)nc + 2, sizeof *at);
	ol_stop* S = (ol_stop*)qaws_internal_malloc(qaws_internal_mul2(sizeof *S, qaws_internal_add2(M->nv, 2 * (size_t)nc + 2)));
	qaws_status st = at && S ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	/* each curve's inner vertices, by curve then parameter */
	for (i = 0; i < M->nv && st == QAWS_STATUS_OK; i++)
	{
		unsigned int c;
		qaws_scalar t;
		if (qaws_mesh_2d_get_vertex_source(&c, &t, T, i))
			at[c + 2]++;
	}
	for (i = 2; i < nc + 2 && st == QAWS_STATUS_OK; i++)
		at[i] += at[i - 1];
	for (i = 0; i < M->nv && st == QAWS_STATUS_OK; i++)
	{
		unsigned int c;
		qaws_scalar t;
		if (qaws_mesh_2d_get_vertex_source(&c, &t, T, i))
		{
			S[at[c + 1]].t = t, S[at[c + 1]++].v = i;
		}
	}
	for (i = 0; i < nc && st == QAWS_STATUS_OK; i++)
		qsort(S + at[i], at[i + 1] - at[i], sizeof *S, ol_cmp_stop);
	for (i = 0; i < nc && st == QAWS_STATUS_OK; i++)
	{
		qaws_curve const* c = qaws_mesh_2d_get_boundary_curve(T, i);
		qaws_range r = qaws_curve_get_parameter_range(c);
		double a[2], b[2], d[2];
		ol_stop lo, hi;
		ol_eval_in(c, r.min_value, r.max_value, r.min_value, a, d), ol_eval_in(c, r.min_value, r.max_value, r.max_value, b, d);
		lo.t = r.min_value, lo.v = ol_mesh_nearest(T, M->nv, a), hi.t = r.max_value, hi.v = ol_mesh_nearest(T, M->nv, b);
		if (!open)
			st = ol_set_path(out), first = lo.v, open = 1;
		for (k = 0, j = at[i]; k < c->span_count && st == QAWS_STATUS_OK; k++)
		{
			ol_drag g;
			ol_fit f;
			qaws_curve* moved;
			double u;
			g.c = c, g.a = c->span_boundaries[k], g.b = c->span_boundaries[k + 1];
			if (!(g.b > g.a))
				continue;
			memset(&f, 0, sizeof f);
			f.at = ol_drag_at, f.user = &g, f.tol = tol;
			for (u = g.a; u < g.b;)
			{
				ol_stop const *from, *to;
				double e;
				while (j < at[i + 1] && S[j].t <= u)
					j++;
				from = j > at[i] && S[j - 1].t > lo.t ? &S[j - 1] : &lo, to = j < at[i + 1] && S[j].t < hi.t ? &S[j] : &hi;
				g.t0 = from->t, g.t1 = to->t;
				g.v[0] = M->v + 2 * from->v, g.p[0] = M->p + 2 * from->v, g.f[0] = M->f + 4 * from->v;
				g.v[1] = M->v + 2 * to->v, g.p[1] = M->p + 2 * to->v, g.f[1] = M->f + 4 * to->v;
				e = fmin(g.b, to->t);
				ol_fit_range(&f, u, e);
				u = e;
			}
			st = ol_fit_end(&moved, &f);
			if (st == QAWS_STATUS_OK)
				st = ol_set_add(out, moved);
		}
		if (hi.v == first)
			open = 0;
	}
	qaws_internal_free(at), qaws_internal_free(S);
	return st;
}

static qaws_scalar ol_arap_size(void* user, qaws_vec2 point)
{
	(void)point;
	return *(qaws_scalar const*)user;
}

/* paths [first, np) of flat, one placed shape, moved toward their morph as rigidly as possible, into out */
static qaws_status ol_arap_paths(ol_set* out, ol_set const* flat, unsigned int first, ol_guide const* g, double stiffness, double tol)
{
	unsigned int n = flat->np - first, i, k;
	qaws_path_2d* paths;
	qaws_mesh_2d* T = NULL;
	qaws_triangulate_desc td;
	qaws_scalar edge;
	double size, *all = NULL;
	ol_mesh M;
	qaws_status st;
	if (!n)
		return QAWS_STATUS_OK;
	memset(&M, 0, sizeof M);
	paths = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof *paths, n));
	if (!paths)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++)
		paths[i].curves = (qaws_curve const* const*)(flat->c + flat->first[first + i]), paths[i].curve_count = flat->count[first + i], paths[i].closed = 1;
	size = (double)qaws_internal_flatten_extent(paths[0].curves, flat->n - flat->first[first], 2, NULL, 0);
	edge = (qaws_scalar)(size / 24);
	memset(&td, 0, sizeof td);
	td.paths = paths, td.path_count = n, td.fill_rule = QAWS_FILL_NON_ZERO, td.tolerance = (qaws_scalar)(2e-3 * size), td.min_angle = 20;
	td.size_fn = ol_arap_size, td.size_user = &edge;
	st = qaws_triangulate_region_2d(&T, &td);
	qaws_internal_free(paths);
	if (st != QAWS_STATUS_OK)
		return st;
	M.nv = qaws_mesh_2d_get_vertex_count(T), M.nt = qaws_mesh_2d_get_triangle_count(T);
	M.t = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof *M.t, 3, (size_t)M.nt + 1));
	/* (18 per vertex: v, p, m, pull, diag, f, work; 3 per triangle: w) */
	all = (double*)qaws_internal_zalloc(qaws_internal_add2(qaws_internal_mul2(18, M.nv), qaws_internal_mul2(3, (size_t)M.nt + 1)), sizeof *all);
	if (!M.t || !all)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK && M.nt)
	{
		double sum = 0, mid[4] = { 0, 0, 0, 0 }, c = 0, s = 0, l;
		size_t nv = M.nv;
		M.v = all, M.p = all + 2 * nv, M.m = all + 4 * nv, M.pull = all + 6 * nv, M.diag = all + 7 * nv, M.f = all + 8 * nv, M.work = all + 12 * nv;
		M.w = all + 18 * nv;
		for (i = 0; i < M.nv; i++)
		{
			qaws_vec2 q = qaws_mesh_2d_get_vertex(T, i);
			double p[2], t[2], kk;
			M.v[2 * i] = q.x, M.v[2 * i + 1] = q.y;
			ol_guide_at(g, q.x, p, t, &kk);
			M.m[2 * i] = p[0] - q.y * t[1], M.m[2 * i + 1] = p[1] + q.y * t[0];
		}
		for (i = 0; i < M.nt; i++)
		{
			double const *a, *b, *d;
			double A;
			qaws_mesh_2d_get_triangle(M.t + 3 * i, T, i);
			a = M.v + 2 * M.t[3 * i], b = M.v + 2 * M.t[3 * i + 1], d = M.v + 2 * M.t[3 * i + 2];
			A = 0.5 * ((b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]));
			for (k = 0; k < 3; k++)
			{
				double const *o = M.v + 2 * M.t[3 * i + (k + 2) % 3], *x = M.v + 2 * M.t[3 * i + k], *y = M.v + 2 * M.t[3 * i + (k + 1) % 3];
				M.w[3 * i + k] = A > 0 ? ((x[0] - o[0]) * (y[0] - o[0]) + (x[1] - o[1]) * (y[1] - o[1])) / (4 * A) : 0;
				M.pull[M.t[3 * i + k]] += A > 0 ? OL_ARAP_PULL * A / (3 * stiffness * size * size) : 0;
				M.diag[M.t[3 * i + k]] += M.w[3 * i + k], M.diag[M.t[3 * i + (k + 1) % 3]] += M.w[3 * i + k];
			}
		}
		/* start: the turn and the move that bring the shape nearest its morph */
		for (i = 0; i < M.nv; i++)
			for (k = 0, sum += M.pull[i]; k < 2; k++)
				mid[k] += M.pull[i] * M.v[2 * i + k], mid[2 + k] += M.pull[i] * M.m[2 * i + k];
		for (k = 0; k < 4; k++)
			mid[k] /= sum > 0 ? sum : 1;
		for (i = 0; i < M.nv; i++)
		{
			double x = M.v[2 * i] - mid[0], y = M.v[2 * i + 1] - mid[1], u = M.m[2 * i] - mid[2], w = M.m[2 * i + 1] - mid[3];
			c += M.pull[i] * (x * u + y * w), s += M.pull[i] * (x * w - y * u);
		}
		l = hypot(c, s), c = l > 0 ? c / l : 1, s = l > 0 ? s / l : 0;
		for (i = 0; i < M.nv; i++)
		{
			double x = M.v[2 * i] - mid[0], y = M.v[2 * i + 1] - mid[1];
			M.p[2 * i] = mid[2] + c * x - s * y, M.p[2 * i + 1] = mid[3] + s * x + c * y;
			M.diag[i] += M.pull[i];
			/* (a vertex in no triangle, or with nothing across from it, stays where it is put) */
			if (!(M.diag[i] > 0))
				M.diag[i] = 1;
		}
		st = ol_mesh_solve(&M, size);
		/* the map near each vertex: its triangles' maps by area */
		memset(M.work, 0, sizeof(double) * nv);
		for (i = 0; i < M.nt; i++)
		{
			unsigned int const* t = M.t + 3 * i;
			double e[4] = { M.v[2 * t[1]] - M.v[2 * t[0]], M.v[2 * t[2]] - M.v[2 * t[0]], M.v[2 * t[1] + 1] - M.v[2 * t[0] + 1], M.v[2 * t[2] + 1] - M.v[2 * t[0] + 1] };
			double q[4] = { M.p[2 * t[1]] - M.p[2 * t[0]], M.p[2 * t[2]] - M.p[2 * t[0]], M.p[2 * t[1] + 1] - M.p[2 * t[0] + 1], M.p[2 * t[2] + 1] - M.p[2 * t[0] + 1] };
			double A = e[0] * e[3] - e[1] * e[2];
			/* (A times q e^-1) */
			double J[4] = { q[0] * e[3] - q[1] * e[2], q[1] * e[0] - q[0] * e[1], q[2] * e[3] - q[3] * e[2], q[3] * e[0] - q[2] * e[1] };
			unsigned int j;
			for (k = 0; k < 3; k++)
				for (j = 0, M.work[t[k]] += A; j < 4; j++)
					M.f[4 * t[k] + j] += J[j];
		}
		for (i = 0; i < 4 * M.nv; i++)
			M.f[i] = M.work[i / 4] > 0 ? M.f[i] / M.work[i / 4] : (i % 4 == 0 || i % 4 == 3);
		if (st == QAWS_STATUS_OK)
			st = ol_mesh_curves(out, &M, T, tol);
	}
	qaws_internal_free(M.t), qaws_internal_free(all), qaws_internal_free(M.l), qaws_internal_free(M.place);
	qaws_mesh_2d_destroy(T);
	return st;
}

static int ol_place_valid(qaws_outline_place_desc const* d)
{
	unsigned int i, j;
	if (!d || (d->shape_count && !d->shapes) || (d->placement_count && !d->placements) || !(d->tolerance >= 0) || !isfinite((double)d->tolerance) ||
		!(d->stiffness >= 0) || !isfinite((double)d->stiffness) || (unsigned int)d->mode > QAWS_OUTLINE_ARAP ||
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
	unsigned int* starts = NULL;        /* each placement's first path */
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
	starts = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *starts, (size_t)desc->placement_count + 1));
	if (!simple || !scale || !starts)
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
		starts[i] = flat.np;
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
		if (desc->guide && desc->mode == QAWS_OUTLINE_CARRY)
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
	if (st == QAWS_STATUS_OK && desc->guide && desc->mode != QAWS_OUTLINE_CARRY && flat.n)
	{
		double tol = desc->tolerance > 0 ? (double)desc->tolerance
			: (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-6) * (double)qaws_internal_flatten_extent((qaws_curve const* const*)flat.c, flat.n, 2, NULL, 0);
		last = &bent;
		if (desc->mode == QAWS_OUTLINE_MORPH)
			st = ol_morph_paths(&bent, &flat, 0, &g, tol);
		else
		{
			/* one shape at a time: the set cut off after it */
			unsigned int np = flat.np, n = flat.n;
			for (i = 0; i < desc->placement_count && st == QAWS_STATUS_OK; i++)
			{
				flat.np = i + 1 < desc->placement_count ? starts[i + 1] : np;
				flat.n = flat.np < np ? flat.first[flat.np] : n;
				st = ol_arap_paths(&bent, &flat, starts[i], &g, desc->stiffness > 0 ? (double)desc->stiffness : 1, tol);
			}
			flat.np = np, flat.n = n;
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
	qaws_internal_free(simple), qaws_internal_free(scale), qaws_internal_free(starts), qaws_internal_free(paths);
	qaws_internal_free(g.t), qaws_internal_free(g.s);
	ol_set_free(&flat), ol_set_free(&bent);
	return st;
}

/* ======================================================================== */
/*  Centerline                                                              */
/* ======================================================================== */

#define OC_ANGLE 0.35                   /* the boundary's samples: seen from across at most this wide */
#define OC_FORK 0.5                     /* a branch worth less leaves no point of its own where it was */
#define OC_HOPS 8                       /* spans a nearest point may slide over from its sample */

struct qaws_outline_centerline
{
	qaws_outline_centerline_curve* c;
	unsigned int n, cap, nodes;
};

/* a place on the boundary: span s of curve c, parameter t */
typedef struct oc_foot
{
	unsigned int c, s;
	double t;
	double p[2];
	double d;                           /* distance to the point it is the foot of */
	double u[2];                        /* unit vector from the foot to the point */
} oc_foot;

/* a point of the axis with its direction and its radius's slope along it */
typedef struct oc_point
{
	double p[3], in[3], out[3];         /* (x, y, r); per unit length, arriving and leaving */
	oc_foot from[3], to[3];             /* its feet arriving and leaving: left, right, and at a fork the third side's
	                                       (d = 0: none) */
} oc_point;

typedef struct oc_axis
{
	qaws_mesh_2d* T;
	unsigned int nv, nt, nc;
	double* v;
	unsigned int *t, *nb;               /* per triangle: its vertices; the triangle across edge k -> k + 1, ~0u at the boundary */
	unsigned char* live;                /* per triangle edge: the axis crosses it */
	unsigned int *prev, *next;          /* per boundary curve: the ones before and after it on its path */
	double *at, *loop;                  /* per vertex: length along its loop, the loop's length */
	unsigned int* ring;                 /* per vertex: its loop */
	double size;
} oc_axis;

/* f slid along its span to the nearest point to m (Newton, kept to the span) */
static void oc_slide(oc_axis const* X, double const* m, oc_foot* f)
{
	qaws_curve const* c = qaws_mesh_2d_get_boundary_curve(X->T, f->c);
	double a = c->span_boundaries[f->s], b = c->span_boundaries[f->s + 1], in = (b - a) * (sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-9), best = HUGE_VAL, keep = f->t;
	unsigned int i;
	for (i = 0; i < 20; i++)
	{
		qaws_eval_result_2d e;
		double t = f->t < a + in ? a + in : (f->t > b - in ? b - in : f->t), x, y, g, h, step, d;
		qaws_curve_evaluate_2d(&e, c, (qaws_scalar)f->t, QAWS_EVAL_FLAG_POSITION);
		x = e.position.x - m[0], y = e.position.y - m[1], d = hypot(x, y);
		if (!(d < best))
			break;
		best = d, keep = f->t, f->p[0] = e.position.x, f->p[1] = e.position.y;
		qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
		g = x * e.d1.x + y * e.d1.y, h = (double)e.d1.x * e.d1.x + (double)e.d1.y * e.d1.y;
		step = h + x * e.d2.x + y * e.d2.y;
		step = g / (step > 0.1 * h ? step : h);
		if (!(h > 0) || !isfinite(step))
			break;
		f->t = f->t - step < a ? a : (f->t - step > b ? b : f->t - step);
		if (f->t == keep)
			break;
	}
	f->t = keep, f->d = best;
}

/* the nearest boundary point to m near f: over the ends of its span while that brings it nearer */
static void oc_foot_of(oc_axis const* X, double const* m, oc_foot* f)
{
	unsigned int i;
	oc_slide(X, m, f);
	for (i = 0; i < OC_HOPS; i++)
	{
		qaws_curve const* c = qaws_mesh_2d_get_boundary_curve(X->T, f->c);
		oc_foot g = *f;
		if (f->t == c->span_boundaries[f->s])
		{
			if (g.s)
				g.s--;
			else
				g.c = X->prev[f->c], g.s = qaws_mesh_2d_get_boundary_curve(X->T, g.c)->span_count - 1;
			g.t = qaws_mesh_2d_get_boundary_curve(X->T, g.c)->span_boundaries[g.s + 1];
		}
		else if (f->t == c->span_boundaries[f->s + 1])
		{
			if (g.s + 1 < c->span_count)
				g.s++;
			else
				g.c = X->next[f->c], g.s = 0;
			g.t = qaws_mesh_2d_get_boundary_curve(X->T, g.c)->span_boundaries[g.s];
		}
		else
			break;
		oc_slide(X, m, &g);
		if (!(g.d < f->d * (1 - 1e-12)))
			break;
		*f = g;
	}
	f->u[0] = f->d > 0 ? (m[0] - f->p[0]) / f->d : 0, f->u[1] = f->d > 0 ? (m[1] - f->p[1]) / f->d : 0;
}

static void oc_foot_at(oc_axis const* X, unsigned int v, oc_foot* f)
{
	qaws_scalar t = 0;
	qaws_curve const* c;
	memset(f, 0, sizeof *f);
	qaws_mesh_2d_get_vertex_source(&f->c, &t, X->T, v);
	c = qaws_mesh_2d_get_boundary_curve(X->T, f->c);
	f->t = t;
	while (f->s + 1 < c->span_count && (double)c->span_boundaries[f->s + 1] <= f->t)
		f->s++;
}

/* feet f and g to m slid together from vertices a and b: one that is a corner starts over on its other side */
static void oc_part(oc_axis const* X, double const* m, unsigned int a, oc_foot* f, unsigned int b, oc_foot* g)
{
	unsigned int k;
	if (hypot(f->p[0] - g->p[0], f->p[1] - g->p[1]) > 1e-7 * X->size)
		return;
	for (k = 0; k < 2; k++)
	{
		oc_foot h, *o = k ? g : f;
		qaws_curve const* c;
		oc_foot_at(X, k ? b : a, &h);
		c = qaws_mesh_2d_get_boundary_curve(X->T, h.c);
		if (h.t != c->span_boundaries[h.s])
			continue;
		if (h.s)
			h.s--;
		else
			h.c = X->prev[h.c], h.s = qaws_mesh_2d_get_boundary_curve(X->T, h.c)->span_count - 1;
		h.t = qaws_mesh_2d_get_boundary_curve(X->T, h.c)->span_boundaries[h.s + 1];
		oc_slide(X, m, &h);
		if (hypot(h.p[0] - f->p[0], h.p[1] - f->p[1]) > 1e-7 * X->size)
		{
			h.u[0] = h.d > 0 ? (m[0] - h.p[0]) / h.d : 0, h.u[1] = h.d > 0 ? (m[1] - h.p[1]) / h.d : 0;
			*o = h;
			return;
		}
	}
}

/* triangle i's circumcentre; its radius */
static double oc_centre(oc_axis const* X, unsigned int i, double* c)
{
	double const *A = X->v + 2 * X->t[3 * i], *B = X->v + 2 * X->t[3 * i + 1], *C = X->v + 2 * X->t[3 * i + 2];
	double bx = B[0] - A[0], by = B[1] - A[1], cx = C[0] - A[0], cy = C[1] - A[1], d = 2 * (bx * cy - by * cx), b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
	double x = d != 0 ? (cy * b2 - by * c2) / d : HUGE_VAL, y = d != 0 ? (bx * c2 - cx * b2) / d : HUGE_VAL;
	c[0] = A[0] + x, c[1] = A[1] + y;
	return hypot(x, y);
}

/* the axis's direction where p and q are the feet, with p on its left: along it both fall behind alike. dir[2]: the
   radius's slope */
static void oc_direction(oc_foot const* p, oc_foot const* q, double* dir)
{
	double x = p->u[0] - q->u[0], y = p->u[1] - q->u[1], l = hypot(x, y);
	dir[0] = l > 0 ? -y / l : 0, dir[1] = l > 0 ? x / l : 0;
	dir[2] = dir[0] * p->u[0] + dir[1] * p->u[1];
}

/* the axis's point across edge k of triangle i, going out of i: from between the circumcentres, moved along the edge to
   where both sides are equally far */
static void oc_line_cross(oc_axis const* X, unsigned int i, unsigned int k, oc_point* o)
{
	unsigned int a = X->t[3 * i + k], b = X->t[3 * i + (k + 1) % 3], j = X->nb[3 * i + k], it;
	double const *A = X->v + 2 * a, *B = X->v + 2 * b;
	double c[2][2], m[2] = { 0.5 * (A[0] + B[0]), 0.5 * (A[1] + B[1]) }, e[2] = { B[0] - A[0], B[1] - A[1] }, l = hypot(e[0], e[1]), h[2], s;
	oc_foot p, q;
	oc_foot_at(X, a, &p), oc_foot_at(X, b, &q);
	oc_centre(X, i, c[0]), oc_centre(X, j, c[1]);
	/* (both on the edge's bisector: the middle of what they span, as far off the edge as the edge is long at most) */
	for (it = 0; it < 2; it++)
	{
		h[it] = ((c[it][0] - m[0]) * -e[1] + (c[it][1] - m[1]) * e[0]) / l;
		h[it] = !(h[it] < l) ? l : (!(h[it] > -l) ? -l : h[it]);
	}
	s = 0.5 * (h[0] + h[1]) / l;
	m[0] -= s * e[1], m[1] += s * e[0];
	e[0] /= l, e[1] /= l;
	for (it = 0; it < 12; it++)
	{
		double g, d;
		oc_foot_of(X, m, &p), oc_foot_of(X, m, &q), oc_part(X, m, a, &p, b, &q);
		g = p.d - q.d, d = e[0] * (p.u[0] - q.u[0]) + e[1] * (p.u[1] - q.u[1]);
		if (!(fabs(d) > 1e-3) || fabs(g) <= 1e-14 * X->size)
			break;
		g = g / d, g = g > 0.25 * l ? 0.25 * l : (g < -0.25 * l ? -0.25 * l : g);
		m[0] -= g * e[0], m[1] -= g * e[1];
	}
	/* (out of i across a -> b, which runs with i on its left: b is on the way's left) */
	o->p[0] = m[0], o->p[1] = m[1], o->p[2] = 0.5 * (p.d + q.d);
	oc_direction(&q, &p, o->out);
	memcpy(o->in, o->out, sizeof o->in);
	o->from[0] = o->to[0] = q, o->from[1] = o->to[1] = p;
	memset(&o->from[2], 0, sizeof o->from[2]), memset(&o->to[2], 0, sizeof o->to[2]);
}

/* the point equally far from the three sides of triangle i, its feet by vertex */
static void oc_fork(oc_axis const* X, unsigned int i, double* m, oc_foot* f)
{
	double r = oc_centre(X, i, m), start[2];
	unsigned int k, it;
	memcpy(start, m, sizeof start);
	for (k = 0; k < 3; k++)
		oc_foot_at(X, X->t[3 * i + k], &f[k]);
	for (it = 0; it < 12; it++)
	{
		double a[2], b[2], g, h, d, x, y;
		for (k = 0; k < 3; k++)
			oc_foot_of(X, m, &f[k]);
		for (k = 0; k < 3; k++)
			oc_part(X, m, X->t[3 * i + k], &f[k], X->t[3 * i + (k + 1) % 3], &f[(k + 1) % 3]);
		a[0] = f[0].u[0] - f[1].u[0], a[1] = f[0].u[1] - f[1].u[1], b[0] = f[0].u[0] - f[2].u[0], b[1] = f[0].u[1] - f[2].u[1];
		g = f[0].d - f[1].d, h = f[0].d - f[2].d, d = a[0] * b[1] - a[1] * b[0];
		if (!(fabs(d) > 1e-6) || fmax(fabs(g), fabs(h)) <= 1e-14 * X->size)
			break;
		x = (g * b[1] - h * a[1]) / d, y = (a[0] * h - b[0] * g) / d;
		if (!(hypot(m[0] - x - start[0], m[1] - y - start[1]) <= 0.5 * r))
			break;
		m[0] -= x, m[1] -= y;
	}
}

static int oc_cmp_edge(void const* a, void const* b)
{
	unsigned int const *p = (unsigned int const*)a, *q = (unsigned int const*)b;
	return p[0] != q[0] ? (p[0] < q[0] ? -1 : 1) : p[1] != q[1] ? (p[1] < q[1] ? -1 : 1) : 0;
}

/* the triangles, who is across each edge, the boundary's loops with lengths along them, and the paths of its curves */
static qaws_status oc_make(oc_axis* X)
{
	unsigned int i, k, *E, *go, loops = 0;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	X->nv = qaws_mesh_2d_get_vertex_count(X->T), X->nt = qaws_mesh_2d_get_triangle_count(X->T), X->nc = qaws_mesh_2d_get_boundary_curve_count(X->T);
	X->v = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, (size_t)X->nv + 1));
	X->t = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), 3, (size_t)X->nt + 1));
	X->nb = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), 3, (size_t)X->nt + 1));
	X->live = (unsigned char*)qaws_internal_malloc(qaws_internal_mul2(3, (size_t)X->nt + 1));
	X->prev = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)X->nc + 1));
	X->next = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)X->nc + 1));
	X->at = (double*)qaws_internal_zalloc((size_t)X->nv + 1, sizeof(double));
	X->loop = (double*)qaws_internal_zalloc((size_t)X->nv + 1, sizeof(double));
	X->ring = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)X->nv + 1));
	E = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), 9, (size_t)X->nt + 1));
	go = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)X->nv + 1));
	if (!X->v || !X->t || !X->nb || !X->live || !X->prev || !X->next || !X->at || !X->loop || !X->ring || !E || !go)
		goto done;
	st = QAWS_STATUS_OK;
	for (i = 0; i < X->nv; i++)
	{
		qaws_vec2 p = qaws_mesh_2d_get_vertex(X->T, i);
		X->v[2 * i] = p.x, X->v[2 * i + 1] = p.y, X->ring[i] = go[i] = ~0u;
	}
	for (i = 0; i < X->nt; i++)
	{
		qaws_mesh_2d_get_triangle(X->t + 3 * i, X->T, i);
		for (k = 0; k < 3; k++)
		{
			unsigned int a = X->t[3 * i + k], b = X->t[3 * i + (k + 1) % 3], *e = E + 3 * (3 * i + k);
			e[0] = a < b ? a : b, e[1] = a < b ? b : a, e[2] = 3 * i + k;
		}
	}
	qsort(E, 3 * (size_t)X->nt, 3 * sizeof *E, oc_cmp_edge);
	for (i = 0; i < 3 * X->nt; i++)
	{
		int pair = i + 1 < 3 * X->nt && E[3 * i] == E[3 * i + 3] && E[3 * i + 1] == E[3 * i + 4];
		unsigned int e = E[3 * i + 2];
		X->nb[e] = pair ? E[3 * i + 5] / 3 : ~0u, X->live[e] = (unsigned char)pair;
		if (pair)
			X->nb[E[3 * i + 5]] = e / 3, X->live[E[3 * i + 5]] = 1, i++;
		else
			go[X->t[e]] = X->t[e % 3 == 2 ? e - 2 : e + 1];
	}
	/* (where two loops touch at a vertex, go keeps one way: their lengths run together) */
	for (i = 0; i < X->nv; i++)
	{
		unsigned int a = i;
		double l = 0;
		if (X->ring[i] != ~0u)
			continue;
		for (; a != ~0u && X->ring[a] == ~0u; a = go[a])
		{
			X->ring[a] = loops, X->at[a] = l;
			if (go[a] != ~0u)
				l += hypot(X->v[2 * go[a]] - X->v[2 * a], X->v[2 * go[a] + 1] - X->v[2 * a + 1]);
		}
		for (a = i; a != ~0u && X->ring[a] == loops && !(X->loop[a] > 0) && l > 0; a = go[a])
			X->loop[a] = l;
		loops++;
	}
	/* the curves come path after path: each path ends where it comes back to its start */
	for (i = 0; i < X->nc;)
	{
		qaws_curve const* c = qaws_mesh_2d_get_boundary_curve(X->T, i);
		qaws_eval_result_2d a, b;
		unsigned int first = i;
		qaws_curve_evaluate_2d(&a, c, qaws_curve_get_parameter_range(c).min_value, QAWS_EVAL_FLAG_POSITION);
		for (; i < X->nc; i++)
		{
			c = qaws_mesh_2d_get_boundary_curve(X->T, i);
			X->prev[i] = i ? i - 1 : 0, X->next[i] = i + 1;
			qaws_curve_evaluate_2d(&b, c, qaws_curve_get_parameter_range(c).max_value, QAWS_EVAL_FLAG_POSITION);
			if (hypot((double)b.position.x - a.position.x, (double)b.position.y - a.position.y) <= (sizeof(qaws_scalar) == 4 ? 1e-6 : 1e-12) * X->size)
			{
				i++;
				break;
			}
		}
		X->prev[first] = i - 1, X->next[i - 1] = first;
	}
done:
	qaws_internal_free(E), qaws_internal_free(go);
	return st;
}

/* how much longer the boundary between the ends of edge e is than the edge, over the radius of its triangle: how much of
   a branch the axis beyond it is */
static double oc_worth(oc_axis const* X, unsigned int e)
{
	unsigned int a = X->t[e], b = X->t[e % 3 == 2 ? e - 2 : e + 1];
	double l, r, c[2];
	if (X->ring[a] != X->ring[b])
		return HUGE_VAL;
	l = fabs(X->at[a] - X->at[b]), l = fmin(l, X->loop[a] - l);
	r = fmin(oc_centre(X, e / 3, c), X->nb[e] != ~0u ? oc_centre(X, X->nb[e], c) : HUGE_VAL);
	return (l - hypot(X->v[2 * a] - X->v[2 * b], X->v[2 * a + 1] - X->v[2 * b + 1])) / fmax(r, 1e-300);
}

static unsigned int oc_live(oc_axis const* X, unsigned int i)
{
	return X->live[3 * i] + X->live[3 * i + 1] + X->live[3 * i + 2];
}

static unsigned int oc_back(oc_axis const* X, unsigned int i, unsigned int from)
{
	return X->nb[3 * i] == from && X->live[3 * i] ? 0u : (X->nb[3 * i + 1] == from && X->live[3 * i + 1] ? 1u : 2u);
}

/* end branches taken off, triangle by triangle from their tips, while they are worth less than prune; a part they all go
   from (a dot) leaves its last triangle marked in whole */
static void oc_prune(oc_axis* X, double prune, unsigned char* whole)
{
	unsigned int i, k;
	for (i = 0; i < X->nt; i++)
	{
		unsigned int j = i;
		while (oc_live(X, j) == 1)
		{
			unsigned int n;
			k = X->live[3 * j] ? 0u : (X->live[3 * j + 1] ? 1u : 2u);
			if (!(oc_worth(X, 3 * j + k) < prune))
				break;
			n = X->nb[3 * j + k];
			X->live[3 * n + oc_back(X, n, j)] = 0, X->live[3 * j + k] = 0;
			j = n;
		}
		if (j != i && !oc_live(X, j))
			whole[j] = 1;
	}
}

/* the cubic from a to b at w: position with Hermite ends over their distance */
static void oc_hermite(oc_point const* a, oc_point const* b, double q[4][3])
{
	double l = hypot(b->p[0] - a->p[0], b->p[1] - a->p[1]) / 3;
	unsigned int k;
	for (k = 0; k < 3; k++)
		q[0][k] = a->p[k], q[1][k] = a->p[k] + l * a->out[k], q[2][k] = b->p[k] - l * b->in[k], q[3][k] = b->p[k];
}

/* do the points between a and b lie on the cubic from a to b, within tol? (each against its nearest of 32 samples'
   chords) */
static int oc_fits(oc_point const* P, unsigned int a, unsigned int b, double tol)
{
	double q[4][3], c[33][3];
	unsigned int i, j, k, at = 0;
	oc_hermite(P + a, P + b, q);
	for (j = 0; j <= 32; j++)
	{
		double w = j / 32.0, v = 1 - w;
		for (k = 0; k < 3; k++)
			c[j][k] = v * v * v * q[0][k] + 3 * v * v * w * q[1][k] + 3 * v * w * w * q[2][k] + w * w * w * q[3][k];
	}
	for (i = a + 1; i < b; i++)
	{
		double best = HUGE_VAL;
		for (j = at; j < 32; j++)
		{
			double e[3], f[3], l = 0, s = 0, d = 0;
			for (k = 0; k < 3; k++)
				e[k] = c[j + 1][k] - c[j][k], f[k] = P[i].p[k] - c[j][k], l += e[k] * e[k], s += e[k] * f[k];
			s = l > 0 ? s / l : 0, s = s < 0 ? 0 : (s > 1 ? 1 : s);
			for (k = 0; k < 3; k++)
				d += (f[k] - s * e[k]) * (f[k] - s * e[k]);
			if (d < best)
				best = d, at = j;
		}
		/* (the chords' own distance from the cubic is under a thousandth of the piece's) */
		if (!(sqrt(best) <= tol))
			return 0;
	}
	return 1;
}

typedef struct oc_points
{
	oc_point* p;
	unsigned int n, cap;
} oc_points;

static qaws_status oc_push(oc_points* Q, oc_point const* p)
{
	if (Q->n == Q->cap)
	{
		unsigned int cap = qaws_internal_grow(Q->cap, (size_t)Q->n + 1, 256);
		oc_point* m = cap ? (oc_point*)qaws_internal_realloc(Q->p, qaws_internal_mul2(sizeof *m, cap)) : NULL;
		if (!m)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		Q->p = m, Q->cap = cap;
	}
	Q->p[Q->n++] = *p;
	return QAWS_STATUS_OK;
}

/* b and what lies between a and b, onto Q: where the cubic from a to b has its middle off the axis (which bends anew
   wherever a foot passes from one curve to the next), the axis's own point there comes between */
static qaws_status oc_between(oc_axis const* X, oc_points* Q, oc_point const* a, oc_point const* b, double tol, unsigned int depth)
{
	double q[4][3], m[3];
	oc_point o;
	unsigned int k, i, it;
	qaws_status st;
	oc_hermite(a, b, q);
	for (k = 0; k < 3; k++)
		m[k] = 0.125 * (q[0][k] + q[3][k]) + 0.375 * (q[1][k] + q[2][k]);
	if (depth && (a->to[0].d > 0 || b->from[0].d > 0) && hypot(a->p[0] - b->p[0], a->p[1] - b->p[1]) > tol)
	{
		double w[2] = { m[0], m[1] };
		memset(&o, 0, sizeof o);
		for (it = 0; it < 12; it++)
		{
			double x, y, l, g, d;
			for (i = 0; i < 2; i++)
			{
				/* (from the feet of both ends, the nearer) */
				oc_foot f = a->to[i], h = b->from[i];
				if (f.d > 0)
					oc_foot_of(X, w, &f);
				if (h.d > 0)
					oc_foot_of(X, w, &h);
				o.to[i] = !(h.d > 0) || (f.d > 0 && f.d <= h.d) ? f : h;
			}
			x = o.to[1].u[0] - o.to[0].u[0], y = o.to[1].u[1] - o.to[0].u[1], l = hypot(x, y), g = o.to[1].d - o.to[0].d;
			if (!(l > 1e-3) || fabs(g) <= 1e-14 * X->size)
				break;
			d = g / l, w[0] -= d * x / l, w[1] -= d * y / l;
		}
		o.p[0] = w[0], o.p[1] = w[1], o.p[2] = 0.5 * (o.to[0].d + o.to[1].d);
		oc_direction(&o.to[0], &o.to[1], o.out);
		memcpy(o.in, o.out, sizeof o.in), memcpy(o.from, o.to, sizeof o.from);
		if (sqrt((w[0] - m[0]) * (w[0] - m[0]) + (w[1] - m[1]) * (w[1] - m[1]) + (o.p[2] - m[2]) * (o.p[2] - m[2])) > 0.5 * tol &&
			hypot(w[0] - m[0], w[1] - m[1]) < 0.5 * hypot(a->p[0] - b->p[0], a->p[1] - b->p[1]))
		{
			st = oc_between(X, Q, a, &o, tol, depth - 1);
			return st == QAWS_STATUS_OK ? oc_between(X, Q, &o, b, tol, depth - 1) : st;
		}
	}
	return oc_push(Q, b);
}

/* the points as one 3D curve, as few cubics as keep within tol, added between two nodes */
static qaws_status oc_line_add(qaws_outline_centerline* C, oc_point const* P, unsigned int n, double tol, unsigned int start, unsigned int end, int closed)
{
	qaws_scalar *cp = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 9, (size_t)n + 1)), *kn;
	unsigned int a = 0, m = 0, i, k;
	qaws_curve* c = NULL;
	qaws_status st;
	kn = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 3, (size_t)n + 2));
	if (!cp || !kn)
	{
		qaws_internal_free(cp), qaws_internal_free(kn);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	while (a + 1 < n)
	{
		unsigned int good = a + 1, step = 1;
		double q[4][3];
		while (good + step < n && oc_fits(P, a, good + step, tol))
			good += step, step *= 2;
		for (; step; step /= 2)
			if (good + step < n && oc_fits(P, a, good + step, tol))
				good += step;
		oc_hermite(P + a, P + good, q);
		for (i = m ? 1 : 0; i < 4; i++)
			for (k = 0; k < 3; k++)
				cp[3 * (3 * m + i) + k] = (qaws_scalar)q[i][k];
		m++, a = good;
	}
	for (i = 0; i < 3 * m + 5; i++)
		kn[i] = (qaws_scalar)(i == 0 ? 0 : (i == 3 * m + 4 ? m : (i - 1) / 3));
	{
		qaws_bspline_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.control_points = cp, d.control_point_count = 3 * m + 1, d.knots = kn, d.knot_count = 3 * m + 5;
		st = qaws_curve_create_bspline(&c, &d);
	}
	qaws_internal_free(cp), qaws_internal_free(kn);
	if (st == QAWS_STATUS_OK && C->n == C->cap)
	{
		unsigned int cap = qaws_internal_grow(C->cap, (size_t)C->n + 1, 16);
		qaws_outline_centerline_curve* g = cap ? (qaws_outline_centerline_curve*)qaws_internal_realloc(C->c, qaws_internal_mul2(sizeof *g, cap)) : NULL;
		if (!g)
		{
			qaws_curve_destroy(c);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		C->c = g, C->cap = cap;
	}
	if (st == QAWS_STATUS_OK)
		C->c[C->n].curve = c, C->c[C->n].start = start, C->c[C->n].end = end, C->c[C->n].closed = closed, C->n++;
	return st;
}

/* the point of triangle i, passed from edge in (~0u: starting there) to edge out (~0u: ending); 0 when it has none of its
   own (a boundary edge: nothing meets there) */
static int oc_through(oc_axis const* X, unsigned int i, unsigned int in, unsigned int out, oc_point* o)
{
	oc_foot f[3];
	unsigned int k;
	for (k = 0; k < 3; k++)
		if (X->nb[3 * i + k] == ~0u)
			break;
	/* (a branch of nothing taken off on the way: two of the three sides are one, and there is no fork to solve) */
	if (k == 3 && in != ~0u && out != ~0u && oc_worth(X, 3 * i + 3 - in - out) < OC_FORK)
		return 0;
	if (k == 3)
	{
		memset(o, 0, sizeof *o);
		oc_fork(X, i, o->p, f);
		o->p[2] = (f[0].d + f[1].d + f[2].d) / 3;
		/* (in across a -> b: a on the way's left; out across it: b) */
		if (in != ~0u)
			o->from[0] = f[in], o->from[1] = f[(in + 1) % 3], o->from[2] = f[(in + 2) % 3], oc_direction(&o->from[0], &o->from[1], o->in);
		if (out != ~0u)
			o->to[0] = f[(out + 1) % 3], o->to[1] = f[out], o->to[2] = f[(out + 2) % 3], oc_direction(&o->to[0], &o->to[1], o->out);
		if (in == ~0u)
			memcpy(o->in, o->out, sizeof o->in), memcpy(o->from, o->to, sizeof o->from);
		if (out == ~0u)
			memcpy(o->out, o->in, sizeof o->out), memcpy(o->to, o->from, sizeof o->to);
		return 1;
	}
	/* a tip in a corner of the boundary: the corner itself, at radius 0 */
	k = in != ~0u ? in : out;
	if ((in == ~0u) != (out == ~0u) && X->nb[3 * i + (k + 1) % 3] == ~0u && X->nb[3 * i + (k + 2) % 3] == ~0u)
	{
		double const *c = X->v + 2 * X->t[3 * i + (k + 2) % 3], *a = X->v + 2 * X->t[3 * i + k], *b = X->v + 2 * X->t[3 * i + (k + 1) % 3];
		double x = a[0] - c[0], y = a[1] - c[1], u = b[0] - c[0], v = b[1] - c[1], l = hypot(x, y), g = hypot(u, v), s;
		if (!(l > 0 && g > 0) || !(x * u + y * v > 0))
			return 0;
		x = x / l + u / g, y = y / l + v / g, l = hypot(x, y);
		s = fabs(x * v - y * u) / (l * g) * (in != ~0u ? -1 : 1);
		x = x / l * (in != ~0u ? -1 : 1), y = y / l * (in != ~0u ? -1 : 1);
		memset(o, 0, sizeof *o);
		o->p[0] = c[0], o->p[1] = c[1];
		o->in[0] = o->out[0] = x, o->in[1] = o->out[1] = y, o->in[2] = o->out[2] = s;
		return 1;
	}
	return 0;
}

/* is p past a fork: nearer to the fork's third side than to its own two? */
static int oc_past(oc_axis const* X, oc_point const* p, oc_foot const* third)
{
	oc_foot f = *third;
	if (!(f.d > 0) || p->from[2].d > 0 || !(p->from[0].d > 0))
		return 0;
	oc_foot_of(X, p->p, &f);
	return f.d < p->p[2] * (1 - 1e-9);
}

/* the points past the forks next to them taken out */
static unsigned int oc_trim(oc_axis const* X, oc_point* P, unsigned int n)
{
	unsigned int i, m = 0;
	for (i = 0; i < n; i++)
	{
		/* (behind: those kept already, back from a fork; ahead: on from the last fork kept) */
		if (P[i].from[2].d > 0)
			while (m && oc_past(X, &P[m - 1], &P[i].from[2]))
				m--;
		P[m++] = P[i];
		if (P[m - 1].to[2].d > 0)
			while (i + 1 < n && oc_past(X, &P[i + 1], &P[m - 1].to[2]))
				i++;
	}
	return m;
}

/* the live edges walked from every end and fork, then the loops left */
static qaws_status oc_trace(qaws_outline_centerline* C, oc_axis* X, double tol, unsigned char const* whole)
{
	oc_point* P = (oc_point*)qaws_internal_malloc(qaws_internal_mul3(sizeof *P, 2, (size_t)X->nt + 2));
	unsigned int* node = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *node, (size_t)X->nt + 1));
	unsigned char* deg = (unsigned char*)qaws_internal_malloc((size_t)X->nt + 1);
	oc_points Q = { NULL, 0, 0 };
	unsigned int i, k, pass;
	qaws_status st = P && node && deg ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < X->nt && st == QAWS_STATUS_OK; i++)
		node[i] = ~0u, deg[i] = (unsigned char)oc_live(X, i);
	for (i = 0; i < X->nt && st == QAWS_STATUS_OK; i++)
		if (whole[i])
		{
			/* a dot: the middle of its last triangle's sides, twice */
			oc_foot f[3];
			memset(&P[0], 0, sizeof P[0]);
			oc_fork(X, i, P[0].p, f);
			P[0].p[2] = fmin(f[0].d, fmin(f[1].d, f[2].d)), P[1] = P[0];
			st = oc_line_add(C, P, 2, tol, C->nodes, C->nodes, 0), C->nodes++;
		}
	for (pass = 0; pass < 2; pass++)
		for (i = 0; i < X->nt && st == QAWS_STATUS_OK; i++)
			for (k = 0; k < 3 && st == QAWS_STATUS_OK && (pass || (deg[i] && deg[i] != 2)); k++)
			{
				unsigned int j = i, out = k, n = 0, in;
				int closed = 0;
				if (!X->live[3 * i + k])
					continue;
				if (node[i] == ~0u)
					node[i] = C->nodes++;
				if (!pass)
					n += (unsigned int)oc_through(X, i, ~0u, k, &P[n]);
				for (;;)
				{
					unsigned int g = X->nb[3 * j + out];
					oc_line_cross(X, j, out, &P[n++]);
					in = oc_back(X, g, j);
					X->live[3 * j + out] = X->live[3 * g + in] = 0;
					j = g;
					if (j == i || deg[j] != 2)
						break;
					out = X->live[3 * j] ? 0u : (X->live[3 * j + 1] ? 1u : 2u);
					n += (unsigned int)oc_through(X, j, in, out, &P[n]);
				}
				if (pass)
				{
					/* a loop: through where it began and on to its first point */
					closed = 1;
					n += (unsigned int)oc_through(X, i, in, k, &P[n]);
					P[n++] = P[0];
				}
				else
					n += (unsigned int)oc_through(X, j, in, ~0u, &P[n]);
				if (node[j] == ~0u)
					node[j] = C->nodes++;
				n = oc_trim(X, P, n);
				if (closed)
					P[n - 1] = P[0];
				/* points on top of each other are one */
				{
					unsigned int a, b = 1;
					for (a = 1; a < n; a++)
						if (hypot(P[a].p[0] - P[b - 1].p[0], P[a].p[1] - P[b - 1].p[1]) > 1e-9 * X->size)
							P[b++] = P[a];
						else
							memcpy(P[b - 1].out, P[a].out, sizeof P[a].out), memcpy(P[b - 1].to, P[a].to, sizeof P[a].to);
					n = b;
				}
				if (n == 1 && node[i] != node[j])
				{
					/* its two ends are one place: one node (a dot when nothing else meets there) */
					unsigned int a, gone = node[j], kept = node[i];
					for (a = 0; a < X->nt; a++)
						node[a] = node[a] == gone ? kept : node[a];
					for (a = 0; a < C->n; a++)
						C->c[a].start = C->c[a].start == gone ? kept : C->c[a].start, C->c[a].end = C->c[a].end == gone ? kept : C->c[a].end;
					if (deg[i] == 1 && deg[j] == 1)
						P[1] = P[0], st = oc_line_add(C, P, 2, tol, kept, kept, 0);
				}
				if (n > 1)
				{
					unsigned int a;
					Q.n = 0, st = oc_push(&Q, &P[0]);
					for (a = 1; a < n && st == QAWS_STATUS_OK; a++)
						st = oc_between(X, &Q, &P[a - 1], &P[a], tol, 12);
					if (st == QAWS_STATUS_OK)
						st = oc_line_add(C, Q.p, Q.n, tol, node[i], node[j], closed);
				}
			}
	/* the nodes in use numbered on */
	if (st == QAWS_STATUS_OK && C->nodes)
	{
		unsigned int* map = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *map, C->nodes));
		if (!map)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		else
		{
			memset(map, 0xff, sizeof *map * C->nodes);
			for (i = 0, k = 0; i < C->n; i++)
			{
				unsigned int *a = &C->c[i].start, *b = &C->c[i].end;
				map[*a] = map[*a] == ~0u ? k++ : map[*a], *a = map[*a];
				map[*b] = map[*b] == ~0u ? k++ : map[*b], *b = map[*b];
			}
			C->nodes = k;
			qaws_internal_free(map);
		}
	}
	qaws_internal_free(P), qaws_internal_free(node), qaws_internal_free(deg), qaws_internal_free(Q.p);
	return st;
}

qaws_status qaws_outline_centerline_create(qaws_outline_centerline** out_centerline, qaws_outline_centerline_desc const* desc)
{
	qaws_outline_centerline* C;
	qaws_triangulate_desc td;
	oc_axis X;
	double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL };
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	if (out_centerline)
		*out_centerline = NULL;
	if (!out_centerline || !desc || (desc->path_count && !desc->paths) || !(desc->prune >= 0) || !isfinite((double)desc->prune) || !(desc->tolerance >= 0) ||
		!isfinite((double)desc->tolerance))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->path_count; i++)
	{
		qaws_vec2 a, b;
		if (!desc->paths[i].closed)
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (desc->paths[i].curve_count && qaws_path_compute_bounds_2d(&a, &b, &desc->paths[i]) == QAWS_STATUS_OK)
			lo[0] = fmin(lo[0], a.x), lo[1] = fmin(lo[1], a.y), hi[0] = fmax(hi[0], b.x), hi[1] = fmax(hi[1], b.y);
	}
	C = (qaws_outline_centerline*)qaws_internal_zalloc(1, sizeof *C);
	if (!C)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memset(&X, 0, sizeof X);
	X.size = hypot(hi[0] - lo[0], hi[1] - lo[1]);
	if (hi[0] > lo[0] && hi[1] > lo[1])
	{
		memset(&td, 0, sizeof td);
		td.paths = desc->paths, td.path_count = desc->path_count, td.fill_rule = desc->fill_rule, td.tolerance = (qaws_scalar)(1e-5 * X.size);
		st = qaws_internal_triangulate_sampled(&X.T, &td, OC_ANGLE, (sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-5) * X.size);
		if (st == QAWS_STATUS_OK)
			st = oc_make(&X);
		if (st == QAWS_STATUS_OK)
		{
			unsigned char* whole = (unsigned char*)qaws_internal_zalloc((size_t)X.nt + 1, 1);
			if (whole)
				oc_prune(&X, desc->prune > 0 ? (double)desc->prune : 1, whole);
			st = whole ? oc_trace(C, &X, desc->tolerance > 0 ? (double)desc->tolerance : 1e-5 * X.size, whole) : QAWS_STATUS_ALLOCATION_FAILURE;
			qaws_internal_free(whole);
		}
	}
	qaws_mesh_2d_destroy(X.T);
	qaws_internal_free(X.v), qaws_internal_free(X.t), qaws_internal_free(X.nb), qaws_internal_free(X.live), qaws_internal_free(X.prev), qaws_internal_free(X.next);
	qaws_internal_free(X.at), qaws_internal_free(X.loop), qaws_internal_free(X.ring);
	if (st != QAWS_STATUS_OK)
	{
		qaws_outline_centerline_destroy(C);
		return st;
	}
	*out_centerline = C;
	return QAWS_STATUS_OK;
}

void qaws_outline_centerline_destroy(qaws_outline_centerline* C)
{
	unsigned int i;
	if (!C)
		return;
	for (i = 0; i < C->n; i++)
		qaws_curve_destroy((qaws_curve*)C->c[i].curve);
	qaws_internal_free(C->c), qaws_internal_free(C);
}

unsigned int qaws_outline_centerline_get_curve_count(qaws_outline_centerline const* C)
{
	return C ? C->n : 0;
}

qaws_status qaws_outline_centerline_get_curve(qaws_outline_centerline_curve* out_curve, qaws_outline_centerline const* C, unsigned int index)
{
	if (!out_curve || !C || index >= C->n)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = C->c[index];
	return QAWS_STATUS_OK;
}

unsigned int qaws_outline_centerline_get_node_count(qaws_outline_centerline const* C)
{
	return C ? C->nodes : 0;
}

/* ======================================================================== */
/*  Thicker, thinner                                                        */
/* ======================================================================== */

#define OE_STEPS 16                     /* places looked at per cubic of the centerline */
#define OE_CORNER 0.25                  /* an end whose radius grows faster than this along the centerline is a corner's */
#define OE_SQUASH (1.0 / 64)            /* the least of dx and dy over the other, when it is not 0 */
#define OE_DEGREE 7                      /* the highest degree a piece keeps its own points of */
#define OE_TURNS 32                     /* first room for a curve's extrema */

/* a piece of a centerline curve within one of its cubics */
typedef struct oe_piece
{
	qaws_curve const* c;
	double a, b, in;                    /* its cubic's ends moved in a little: derivatives are taken between them */
	double from, to;                    /* the way it is run */
	double r;                           /* its discs' radius (0: the centerline's own) */
	double side;                        /* 1: the envelope to the right of the curve's travel, -1: to the left */
	unsigned int span;                  /* the cubic's place in the curve */
	unsigned int fold;                  /* 1: the right side runs back, 2: the left one: inside the discs, not drawn; 4: cut where they
	                                       start and end */
	double h[OE_DEGREE + 1][4];         /* its cubic's Bezier points (x w, y w, z w, w), when degree is not 0 */
	unsigned int degree;
} oe_piece;

/* a piece's own points at u: the point and two derivatives, in double whatever the scalar (near a cusp a direction is a
   small difference that float loses) */
static void oe_own(oe_piece const* g, double u, double* p, double* d1, double* d2)
{
	double b[OE_DEGREE + 1][4], w = g->c->span_boundaries[g->span + 1] - (double)g->c->span_boundaries[g->span], c[3][4];
	double v = (u - (double)g->c->span_boundaries[g->span]) / w;
	unsigned int n = g->degree, i, j, k;
	memcpy(b, g->h, sizeof b), memset(c, 0, sizeof c);
	for (j = n; j > 0; j--)
	{
		if (j == 2)
			for (k = 0; k < 4; k++)
				c[2][k] = n * (n - 1) * (b[2][k] - 2 * b[1][k] + b[0][k]) / (w * w);
		if (j == 1)
			for (k = 0; k < 4; k++)
				c[1][k] = n * (b[1][k] - b[0][k]) / w;
		for (i = 0; i < j; i++)
			for (k = 0; k < 4; k++)
				b[i][k] = (1 - v) * b[i][k] + v * b[i + 1][k];
	}
	for (k = 0; k < 3; k++)
	{
		p[k] = b[0][k] / b[0][3];
		d1[k] = (c[1][k] - p[k] * c[1][3]) / b[0][3];
		d2[k] = (c[2][k] - 2 * d1[k] * c[1][3] - p[k] * c[2][3]) / b[0][3];
	}
}

/* the centerline at u: point and radius q, its unit direction and its radius's slope t */
static void oe_axis(oe_piece const* g, double u, double* q, double* d1, double* d2)
{
	qaws_eval_result_3d e, f;
	double v = u < g->a + g->in ? g->a + g->in : (u > g->b - g->in ? g->b - g->in : u);
	if (g->degree)
	{
		double z[3], z1[3], z2[3];
		oe_own(g, u, q, z1, z2), oe_own(g, v, z, d1, d2);
		q[2] = fmax(q[2], 0);
		return;
	}
	qaws_curve_evaluate_3d(&e, g->c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION);
	qaws_curve_evaluate_3d(&f, g->c, (qaws_scalar)v, QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
	q[0] = e.position.x, q[1] = e.position.y, q[2] = g->r > 0 ? g->r : fmax((double)e.position.z, 0);
	d1[0] = f.d1.x, d1[1] = f.d1.y, d1[2] = g->r > 0 ? 0 : f.d1.z;
	d2[0] = f.d2.x, d2[1] = f.d2.y, d2[2] = g->r > 0 ? 0 : f.d2.z;
}

/* the discs' envelope on one side at u: c + r n, n = -s t + side sqrt(1 - s^2) m, with t the direction, m its right
   normal and s the radius's slope */
static void oe_side_at(void const* user, double u, double* p, double* d)
{
	oe_piece const* g = (oe_piece const*)user;
	double q[3], a[3], b[3], v, s, w, dv, ds, dw, t[2], m[2], k, n[2], dn[2];
	unsigned int i;
	oe_axis(g, u, q, a, b);
	v = hypot(a[0], a[1]);
	if (!(v > 0))
	{
		p[0] = q[0], p[1] = q[1], d[0] = d[1] = 0;
		return;
	}
	t[0] = a[0] / v, t[1] = a[1] / v, m[0] = g->side * t[1], m[1] = -g->side * t[0];
	k = (a[0] * b[1] - a[1] * b[0]) / (v * v), dv = (a[0] * b[0] + a[1] * b[1]) / v;
	s = a[2] / v, ds = b[2] / v - a[2] * dv / (v * v);
	if (fabs(s) > 0.999)
		s = s > 0 ? 0.999 : -0.999, ds = 0;
	w = sqrt(1 - s * s), dw = -s * ds / w;
	for (i = 0; i < 2; i++)
	{
		/* t' = -side k m, m' = side k t */
		n[i] = -s * t[i] + w * m[i];
		dn[i] = -ds * t[i] + s * g->side * k * m[i] + dw * m[i] + w * g->side * k * t[i];
		p[i] = q[i] + q[2] * n[i], d[i] = a[i] + a[2] * n[i] + q[2] * dn[i];
	}
}

/* a path of S being built: its start and where it has come */
typedef struct oe_pen
{
	ol_set* S;
	double tol, start[2], at[2];
	int down;
} oe_pen;

static qaws_status oe_draw(oe_pen* P, void (*at)(void const* user, double u, double* p, double* d), void const* user, double from, double to)
{
	ol_fit b;
	qaws_curve* c;
	qaws_status st;
	memset(&b, 0, sizeof b);
	b.at = at, b.user = user, b.tol = P->tol, b.st = QAWS_STATUS_OK;
	ol_fit_range(&b, from, to);
	if (b.st == QAWS_STATUS_OK)
	{
		qaws_scalar* z = b.cp + 6 * b.count;
		if (P->down)
			b.cp[0] = (qaws_scalar)P->at[0], b.cp[1] = (qaws_scalar)P->at[1];
		else
			P->start[0] = b.cp[0], P->start[1] = b.cp[1], P->down = 1;
		P->at[0] = z[0], P->at[1] = z[1];
	}
	st = ol_fit_end(&c, &b);
	return st == QAWS_STATUS_OK ? ol_set_add(P->S, c) : st;
}

static qaws_status oe_line(oe_pen* P, double const* p)
{
	qaws_scalar l[4] = { (qaws_scalar)P->at[0], (qaws_scalar)P->at[1], (qaws_scalar)p[0], (qaws_scalar)p[1] };
	qaws_curve* c;
	qaws_status st;
	if (!P->down)
		P->start[0] = l[0], P->start[1] = l[1], P->down = 1;
	P->at[0] = l[2], P->at[1] = l[3];
	if (l[0] == l[2] && l[1] == l[3])
		return QAWS_STATUS_OK;
	st = qaws_curve_create_polyline_2d(&c, l, 2, 0);
	return st == QAWS_STATUS_OK ? ol_set_add(P->S, c) : st;
}

/* is the envelope along a piece no more than its chord: shorter than an arc the tolerance tells from it, or running back
   somewhere? (the discs are inscribed: a true envelope never runs back, only the centerline's fit where it ends a cubic) */
static int oe_plain(oe_piece const* g, double tol)
{
	double p[2], d[2], q[3], a[3], b[3], from[2], to[2];
	unsigned int i;
	oe_axis(g, g->from, q, a, b);
	oe_side_at(g, g->from, from, d), oe_side_at(g, g->to, to, d);
	if ((to[0] - from[0]) * (to[0] - from[0]) + (to[1] - from[1]) * (to[1] - from[1]) <= 8 * q[2] * tol)
		return 1;
	for (i = 0; i <= 8 && !(g->fold & 4); i++)
	{
		oe_side_at(g, g->from + (g->to - g->from) * i / 8, p, d), oe_axis(g, g->from + (g->to - g->from) * i / 8, q, a, b);
		if (d[0] * a[0] + d[1] * a[1] < 0)
			return 1;
	}
	return 0;
}

/* an exact arc: discs of one node, whatever is swept from it, lie on one circle */
static qaws_status oe_arc(ol_set* S, double const* q, double from, double to)
{
	qaws_arc_segment g;
	qaws_arc_desc d;
	qaws_curve* c;
	qaws_status st;
	memset(&g, 0, sizeof g), memset(&d, 0, sizeof d);
	g.center[0] = (qaws_scalar)q[0], g.center[1] = (qaws_scalar)q[1], g.radius = (qaws_scalar)q[2];
	g.angle_start = (qaws_scalar)from, g.angle_end = (qaws_scalar)to;
	d.dimension = QAWS_DIMENSION_2D, d.segments = &g, d.segment_count = 1;
	st = qaws_curve_create_arc(&c, &d);
	return st == QAWS_STATUS_OK ? ol_set_add(S, c) : st;
}

/* round the disc (q, its radius q[2]) counter-clockwise from the pen to p; a step back or a short one is left to the
   next curve's start, which is moved to the pen */
static qaws_status oe_round(oe_pen* P, double const* q, double const* p, int cap)
{
	double a = atan2(P->at[1] - q[1], P->at[0] - q[0]), z = atan2(p[1] - q[1], p[0] - q[0]);
	if (z < a)
		z += 6.283185307179586476925287;
	if (hypot(p[0] - P->at[0], p[1] - P->at[1]) <= P->tol || !(q[2] > P->tol))
		return QAWS_STATUS_OK;
	if (!cap && z - a > 3.14159265358979323846)
	{
		/* the inside of a corner: by the centre, so that nothing is run round backwards */
		qaws_status st = oe_line(P, q);
		return st == QAWS_STATUS_OK ? oe_line(P, p) : st;
	}
	P->at[0] = p[0], P->at[1] = p[1];
	return oe_arc(P->S, q, a, z);
}

/* back to the path's start */
static qaws_status oe_shut(oe_pen* P)
{
	qaws_status st = oe_line(P, P->start);
	P->down = 0;
	return st;
}

static qaws_status oe_disc(ol_set* S, double const* q)
{
	qaws_status st = ol_set_path(S);
	return st == QAWS_STATUS_OK ? oe_arc(S, q, 0, 6.283185307179586476925287) : st;
}

/* a side run by the root of the distance from u0: at w, its place at u0 + way w^2 */
typedef struct oe_root { oe_piece const* g; double u0, way; } oe_root;

static void oe_root_at(void const* user, double w, double* p, double* d)
{
	oe_root const* r = (oe_root const*)user;
	oe_side_at(r->g, r->u0 + r->way * w * w, p, d);
	d[0] *= 2 * r->way * w, d[1] *= 2 * r->way * w;
}

/* how far past u, going way, the radius would grow or shrink as fast as the curve goes: the side runs there as a square
   root does (0: it does not come near) */
static double oe_steep(oe_piece const* g, double u, double way)
{
	double q[3], a[3], b[3], v, s, ds;
	oe_axis(g, u, q, a, b);
	v = hypot(a[0], a[1]);
	if (!(v > 0))
		return 0;
	s = a[2] / v, ds = way * (b[2] / v - a[2] * (a[0] * b[0] + a[1] * b[1]) / (v * v * v));
	return fabs(s) > 0.8 && fabs(s) < 1 && s * ds > 0 ? (1 - fabs(s)) / fabs(ds) : 0;
}

/* one side of a piece */
static qaws_status oe_side(oe_pen* P, oe_piece const* g)
{
	double way = g->to > g->from ? 1 : -1, e = g->fold & 4 ? oe_steep(g, g->from, -way) : 0, f = g->fold & 4 ? oe_steep(g, g->to, way) : 0;
	double m = e > 0 ? (f > 0 ? 0.5 * (g->from + g->to) : g->to) : g->from;
	oe_root r;
	qaws_status st = QAWS_STATUS_OK;
	r.g = g;
	if (!(e > 0) && !(f > 0))
		return oe_draw(P, oe_side_at, g, g->from, g->to);
	if (e > 0)
		r.u0 = g->from - way * e, r.way = way, st = oe_draw(P, oe_root_at, &r, sqrt(e), sqrt(fabs(m - r.u0)));
	if (f > 0 && st == QAWS_STATUS_OK)
		r.u0 = g->to + way * f, r.way = -way, st = oe_draw(P, oe_root_at, &r, sqrt(fabs(m - r.u0)), sqrt(f));
	return st;
}

/* the pen put down at p, or drawn there */
static qaws_status oe_to(oe_pen* P, double const* p)
{
	if (P->down)
		return oe_line(P, p);
	P->start[0] = P->at[0] = p[0], P->start[1] = P->at[1] = p[1], P->down = 1;
	return QAWS_STATUS_OK;
}

/* how many steps a folded piece's discs are taken in: no farther apart than the least radius, so that they
   hold the lines between their centres */
static unsigned int oe_steps(oe_piece const* g)
{
	double q[3], a[3], b[3], was[2] = { 0, 0 }, l = 0, r = 1e300;
	unsigned int i;
	for (i = 0; i <= 16; i++)
	{
		oe_axis(g, g->from + (g->to - g->from) * i / 16, q, a, b);
		if (i)
			l += hypot(q[0] - was[0], q[1] - was[1]);
		was[0] = q[0], was[1] = q[1], r = fmin(r, q[2]);
	}
	/* shortcut: 64 discs at most, more when a folded stretch is over 32 times as long as the pen is wide */
	return l < 64 * r ? 1 + (unsigned int)(l / r) : 64;
}

/* the region the pieces' discs sweep: down the right side, round the end, back up the left, round the start; a loop's
   two sides are a path each */
static qaws_status oe_sweep(ol_set* S, oe_piece* G, unsigned int n, int loop, double tol)
{
	oe_pen P;
	unsigned int side, i;
	double p[2], d[2], q[3], a[3], b[3];
	qaws_status st = QAWS_STATUS_OK;
	memset(&P, 0, sizeof P), P.S = S, P.tol = tol;
	for (side = 0; side < 2 && st == QAWS_STATUS_OK; side++)
	{
		if (!side || loop)
			st = ol_set_path(S);
		for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		{
			oe_piece g = G[side ? n - 1 - i : i];
			unsigned int k, m, before = i ? G[side ? n - i : i - 1].fold >> side & 1 : (side && !loop ? G[n - 1].fold & 1 : 0);
			g.side = side ? -1 : 1;
			if (side)
				d[0] = g.from, g.from = g.to, g.to = d[0];
			oe_side_at(&g, g.from, p, d), oe_axis(&g, g.from, q, a, b);
			if (g.fold >> side & 1)
			{
				/* a side that runs back is no part of the outline: along the centres instead */
				st = oe_to(&P, q);
				for (k = 1, m = oe_steps(&g); k <= m && st == QAWS_STATUS_OK; k++)
					oe_axis(&g, k == m ? g.to : g.from + (g.to - g.from) * k / m, q, a, b), st = oe_line(&P, q);
			}
			else if (P.down)
				st = before ? oe_line(&P, p) : oe_round(&P, q, p, side && !i);
			if (st != QAWS_STATUS_OK || g.fold >> side & 1)
				;
			else if (g.c->degree == 1 || oe_plain(&g, tol))
			{
				if (!P.down)
					P.at[0] = p[0], P.at[1] = p[1];
				oe_side_at(&g, g.to, p, d);
				st = oe_line(&P, p);
			}
			else
				st = oe_side(&P, &g);
			if (st == QAWS_STATUS_OK && i + 1 == n && (side || loop))
			{
				oe_axis(&g, g.to, q, a, b);
				memcpy(p, P.start, sizeof p);
				if (!((g.fold | G[side && loop ? n - 1 : 0].fold) >> side & 1) && (loop || !(G[0].fold & 1)))
					st = oe_round(&P, q, p, !loop);
				if (st == QAWS_STATUS_OK)
					st = oe_shut(&P);
			}
		}
	}
	return st;
}

/* a place looked at along a centerline curve */
typedef struct oe_stop
{
	double u, r, l;                     /* parameter, radius, length from the curve's start */
	double over;                        /* what thinning leaves of the radius past half the least width */
	unsigned int span;
} oe_stop;

typedef struct oe_pieces { oe_piece* g; unsigned int n; } oe_pieces;

static void oe_piece_add(oe_pieces* L, qaws_curve const* c, unsigned int span, double from, double to, double r)
{
	oe_piece* g = L->g + L->n;
	if (!(to > from))
		return;
	if (L->n && g[-1].a == span && g[-1].r == r)
	{
		g[-1].to = to;
		return;
	}
	g->c = c, g->a = span, g->b = span + 1.0, g->in = sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-9;
	g->from = from, g->to = to, g->r = r, g->side = 1, g->fold = 0, g->span = span, g->degree = 0;
	L->n++;
}

/* stops i to j of a centerline curve swept with discs of its own radius, half at most */
static qaws_status oe_hold(ol_set* S, qaws_curve const* c, oe_stop const* s, unsigned int i, unsigned int j, int loop, double half, double tol)
{
	oe_pieces L;
	unsigned int k, it;
	qaws_status st;
	L.n = 0, L.g = (oe_piece*)qaws_internal_malloc(qaws_internal_mul3(sizeof *L.g, 2, (size_t)(j - i) + 1));
	if (!L.g)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = i; k < j; k++)
	{
		int wide = s[k].r >= half, end = s[k + 1].r >= half;
		double lo = s[k].u, hi = s[k + 1].u;
		if (s[k + 1].span != s[k].span)
			continue;                   /* (one place, seen from two cubics) */
		if (wide == end)
			lo = hi;
		for (it = 0; it < 60 && hi > lo; it++)
		{
			qaws_eval_result_3d e;
			double m = 0.5 * (lo + hi);
			qaws_curve_evaluate_3d(&e, c, (qaws_scalar)m, QAWS_EVAL_FLAG_POSITION);
			if (((double)e.position.z >= half) == wide)
				lo = m;
			else
				hi = m;
		}
		oe_piece_add(&L, c, s[k].span, s[k].u, hi, wide ? half : 0);
		oe_piece_add(&L, c, s[k].span, hi, s[k + 1].u, end ? half : 0);
	}
	if (L.n)
		st = oe_sweep(S, L.g, L.n, loop, tol);
	else
	{
		qaws_eval_result_3d e;
		double q[3];
		qaws_curve_evaluate_3d(&e, c, (qaws_scalar)s[i].u, QAWS_EVAL_FLAG_POSITION);
		q[0] = e.position.x, q[1] = e.position.y, q[2] = fmin(half, (double)e.position.z);
		st = oe_disc(S, q);
	}
	qaws_internal_free(L.g);
	return st;
}

/* what thinning by (dx, dy) leaves of the radius at a stop, less half: the least over the disc's two nearest boundary
   points, each moved in by the ellipse's reach along its normal */
static void oe_look(oe_stop* s, qaws_curve const* c, double dx, double dy, double half)
{
	oe_piece g;
	double q[3], a[3], b[3], v, t, w, reach = 0;
	int k;
	memset(&g, 0, sizeof g), g.c = c, g.a = s->span, g.b = s->span + 1.0, g.in = sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-9;
	oe_axis(&g, s->u, q, a, b);
	v = hypot(a[0], a[1]), s->r = q[2];
	if (v > 0)
	{
		t = fmax(-1, fmin(1, a[2] / v)), w = sqrt(1 - t * t), a[0] /= v, a[1] /= v;
		for (k = -1; k < 2; k += 2)
			reach = fmax(reach, hypot(dx * (-t * a[0] + k * w * a[1]), dy * (-t * a[1] - k * w * a[0])));
	}
	else
		reach = fmax(dx, dy);
	s->over = s->r - reach - half;
}

/* the strokes of a simple region that thinning by (dx, dy) leaves narrower than 2 half, as paths onto S (nonzero) */
static qaws_status oe_strokes(ol_set* S, unsigned int* held, qaws_path_2d const* paths, unsigned int path_count, double dx, double dy, double half, double tol)
{
	qaws_outline_centerline_desc cd;
	qaws_outline_centerline* C = NULL;
	unsigned int *deg = NULL, i, k, n, spans, most = 0;
	oe_stop* s = NULL;
	qaws_status st;
	memset(&cd, 0, sizeof cd);
	cd.paths = paths, cd.path_count = path_count, cd.fill_rule = QAWS_FILL_NON_ZERO, cd.tolerance = (qaws_scalar)tol;
	st = qaws_outline_centerline_create(&C, &cd);
	if (st != QAWS_STATUS_OK)
		return st;
	for (i = 0; i < C->n; i++)
	{
		spans = qaws_curve_get_span_count(C->c[i].curve);
		most = spans > most ? spans : most;
	}
	deg = (unsigned int*)qaws_internal_zalloc((size_t)C->nodes + 1, sizeof *deg);
	s = (oe_stop*)qaws_internal_malloc(qaws_internal_mul3(sizeof *s, OE_STEPS + 1, (size_t)most + 1));
	if (!deg || !s)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < C->n && st == QAWS_STATUS_OK; i++)
		deg[C->c[i].start]++, deg[C->c[i].end]++;
	for (i = 0; i < C->n && st == QAWS_STATUS_OK; i++)
	{
		qaws_outline_centerline_curve const* c = C->c + i;
		qaws_range range = qaws_curve_get_parameter_range(c->curve);
		unsigned int a, b, from, to;
		spans = range.max_value > range.min_value ? qaws_curve_get_span_count(c->curve) : 0;
		for (n = 0, k = 0; n < (spans ? spans * (OE_STEPS + 1) : 1); n++)
		{
			qaws_eval_result_3d e;
			double p[2];
			s[n].span = n / (OE_STEPS + 1), s[n].u = s[n].span + (double)(n % (OE_STEPS + 1)) / OE_STEPS;
			oe_look(s + n, c->curve, dx, dy, half);
			qaws_curve_evaluate_3d(&e, c->curve, (qaws_scalar)s[n].u, QAWS_EVAL_FLAG_POSITION);
			s[n].l = n ? s[n - 1].l + hypot(e.position.x - p[0], e.position.y - p[1]) : 0;
			p[0] = e.position.x, p[1] = e.position.y;
		}
		for (a = 0; a < n && st == QAWS_STATUS_OK; a = b)
		{
			int first, last;
			for (b = a; b < n && s[b].over < 0; b++)
				;
			if (b == a)
			{
				b++;
				continue;
			}
			/* stops a to b - 1 come out too narrow. A run from a free end whose radius grows fast is a corner drawing back,
			   as any corner does when thinned */
			first = !a && deg[c->start] == 1, last = b == n && deg[c->end] == 1;
			if (first != last)
			{
				unsigned int tip = first ? 0 : n - 1, root = first ? (b < n ? b : n - 1) : (a ? a - 1 : 0);
				if (s[root].r - s[tip].r > OE_CORNER * fabs(s[root].l - s[tip].l))
				{
					/* (the fork it hangs from is held where it is narrow too) */
					if (first ? b == n : !a)
					{
						qaws_eval_result_3d e;
						double q[3];
						qaws_curve_evaluate_3d(&e, c->curve, (qaws_scalar)s[root].u, QAWS_EVAL_FLAG_POSITION);
						q[0] = e.position.x, q[1] = e.position.y, q[2] = fmin(half, s[root].r);
						st = oe_disc(S, q);
					}
					continue;
				}
			}
			/* on until well inside what thinning leaves */
			for (from = a; from && s[from].over < 0.5 * half; from--)
				;
			for (to = b - 1; to + 1 < n && s[to].over < 0.5 * half; to++)
				;
			for (b = to > b ? to : b; b < n && s[b].over < 0.5 * half; b++)
				;
			st = oe_hold(S, c->curve, s, from, to, c->closed && !from && to + 1 == n, half, tol);
			++*held;
		}
	}
	qaws_internal_free(deg), qaws_internal_free(s);
	qaws_outline_centerline_destroy(C);
	return st;
}

static qaws_status oe_views(qaws_path_2d** out, unsigned int* count, qaws_clip_result const* r)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	*count = qaws_clip_result_get_path_count(r);
	*out = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof **out, (size_t)*count + 1));
	if (!*out)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < *count && st == QAWS_STATUS_OK; i++)
		st = qaws_clip_result_get_path(*out + i, r, i);
	return st;
}

/* the region's paths stretched by sx and sy, onto S */
static qaws_status oe_scaled(ol_set* S, qaws_path_2d const* p, unsigned int n, double sx, double sy)
{
	double const m[6] = { sx, 0, 0, 0, sy, 0 };
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		st = ol_place_path(S, p + i, m);
	return st;
}

/* c from t0 to t1 slid by (dx, dy) and by (-dx, -dy), the region between the two as a counter-clockwise path onto S; the
   piece crosses the direction it slides in one way only */
static qaws_status oe_slide_piece(ol_set* S, qaws_curve const* c, double t0, double t1, double dx, double dy)
{
	qaws_curve *piece = NULL, *side[2] = { NULL, NULL }, *back = NULL, *l;
	qaws_eval_result_2d e, f;
	double x, y;
	unsigned int k;
	int left;
	qaws_status st = QAWS_STATUS_OK;
	qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t0, QAWS_EVAL_FLAG_POSITION);
	qaws_curve_evaluate_2d(&f, c, (qaws_scalar)t1, QAWS_EVAL_FLAG_POSITION);
	x = (double)f.position.x - e.position.x, y = (double)f.position.y - e.position.y;
	if (x * dy == y * dx)
		return QAWS_STATUS_OK;          /* (along the direction it covers nothing) */
	left = x * dy - y * dx > 0;
	st = qaws_curve_extract(&piece, c, (qaws_scalar)t0, (qaws_scalar)t1);
	for (k = 0; k < 2 && st == QAWS_STATUS_OK; k++)
	{
		/* side 0 on the right of travel */
		double const s = (k == 0) == left ? -1 : 1;
		qaws_scalar const m[6] = { 1, 0, (qaws_scalar)(s * dx), 0, 1, (qaws_scalar)(s * dy) };
		st = qaws_curve_transform_2d(&side[k], piece, m);
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_curve_reverse(&back, side[1]);
	if (st == QAWS_STATUS_OK)
		st = ol_set_path(S);
	if (st == QAWS_STATUS_OK)
		st = ol_set_add(S, side[0]), side[0] = NULL;
	for (k = 0; k < 2 && st == QAWS_STATUS_OK; k++)
	{
		qaws_eval_result_2d const* g = k ? &e : &f;
		double const s = left == !k ? 1 : -1;
		qaws_scalar const q[4] = { (qaws_scalar)(g->position.x - s * dx), (qaws_scalar)(g->position.y - s * dy),
			(qaws_scalar)(g->position.x + s * dx), (qaws_scalar)(g->position.y + s * dy) };
		st = qaws_curve_create_polyline_2d(&l, q, 2, 0);
		if (st == QAWS_STATUS_OK)
			st = ol_set_add(S, l);
		if (st == QAWS_STATUS_OK && !k)
			st = ol_set_add(S, back), back = NULL;
	}
	qaws_curve_destroy(piece), qaws_curve_destroy(side[0]), qaws_curve_destroy(side[1]), qaws_curve_destroy(back);
	return st;
}

/* what the boundary covers as it slides along one axis, dx or dy being 0, as paths onto S (nonzero): the curves cut where
   they run along that axis, and at every span boundary (a corner turns without running along it) */
static qaws_status oe_slide(ol_set* S, qaws_path_2d const* paths, unsigned int path_count, double dx, double dy)
{
	unsigned int i, j, k, s, n, cap = OE_TURNS;
	qaws_scalar* t = (qaws_scalar*)qaws_internal_malloc(sizeof *t * cap);
	qaws_status st = t ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < path_count && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < paths[i].curve_count && st == QAWS_STATUS_OK; j++)
		{
			qaws_curve const* c = paths[i].curves[j];
			double from = c->span_boundaries[0];
			st = qaws_curve_find_extrema(t, &n, c, cap, dx > 0);
			if (st == QAWS_STATUS_BUFFER_TOO_SMALL)
			{
				qaws_scalar* m = (qaws_scalar*)qaws_internal_realloc(t, qaws_internal_mul2(sizeof *t, n));
				if (m)
					t = m, cap = n;
				st = m ? qaws_curve_find_extrema(t, &n, c, cap, dx > 0) : QAWS_STATUS_ALLOCATION_FAILURE;
			}
			for (k = s = 0; s < c->span_count && st == QAWS_STATUS_OK; s++)
			{
				double const to = c->span_boundaries[s + 1], near = (to - from) * (sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-8);
				for (; k < n && t[k] < to - near && st == QAWS_STATUS_OK; k++)
					if (t[k] > from + near)
						st = oe_slide_piece(S, c, from, (double)t[k], dx, dy), from = t[k];
				if (st == QAWS_STATUS_OK)
					st = oe_slide_piece(S, c, from, to, dx, dy);
				from = to;
			}
		}
	qaws_internal_free(t);
	return st;
}

static qaws_status oe_set_views(qaws_path_2d** out, ol_set const* S)
{
	unsigned int i;
	*out = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof **out, (size_t)S->np + 1));
	for (i = 0; *out && i < S->np; i++)
		(*out)[i].curves = (qaws_curve const* const*)(S->c + S->first[i]), (*out)[i].curve_count = S->count[i], (*out)[i].closed = 1;
	return *out ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
}

qaws_status qaws_outline_embolden(qaws_clip_result** out_result, unsigned int* out_held, qaws_outline_embolden_desc const* desc)
{
	qaws_clip_result *simple = NULL, *moved = NULL;
	qaws_path_2d *paths = NULL, *wide = NULL, *back = NULL, *all = NULL;
	unsigned int count = 0, moved_count = 0, i, held = 0;
	ol_set scaled, last;
	qaws_clip_desc cd;
	qaws_offset_group group;
	qaws_offset_desc od;
	double dx, dy, d, sx, sy, tol = 0;
	int thin;
	qaws_status st;
	if (out_result)
		*out_result = NULL;
	if (out_held)
		*out_held = 0;
	if (!out_result || !desc || (desc->path_count && !desc->paths) || !isfinite((double)desc->dx) || !isfinite((double)desc->dy) ||
		(double)desc->dx * (double)desc->dy < 0 || !(desc->min_width >= 0) || !isfinite((double)desc->min_width) || !(desc->tolerance >= 0) ||
		!isfinite((double)desc->tolerance) || !(desc->miter_limit >= 0) || (unsigned int)desc->join_type > QAWS_JOIN_MITER)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->path_count; i++)
		if (!desc->paths[i].closed)
			return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&scaled, 0, sizeof scaled), memset(&last, 0, sizeof last);
	memset(&cd, 0, sizeof cd);
	cd.subjects = desc->paths, cd.subject_count = desc->path_count, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = desc->fill_rule;
	cd.tolerance = desc->tolerance, cd.executor = desc->executor;
	st = qaws_clip_execute(&simple, &cd);
	dx = fabs((double)desc->dx), dy = fabs((double)desc->dy), d = fmax(dx, dy);
	if (st != QAWS_STATUS_OK || !(d > 0) || !qaws_clip_result_get_path_count(simple))
	{
		*out_result = simple;
		return st;
	}
	st = oe_views(&paths, &count, simple);
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		tol = fmax(tol, (double)qaws_internal_flatten_extent(paths[i].curves, paths[i].curve_count, 2, NULL, 0));
	tol = desc->tolerance > 0 ? (double)desc->tolerance : (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-6) * fmax(tol, d);
	thin = desc->dx + desc->dy < 0;
	sx = sy = 1;
	if (!(dx > 0 && dy > 0))
	{
		/* along one axis: the region with what its boundary covers as it slides, or without it */
		if (st == QAWS_STATUS_OK)
			st = oe_slide(&scaled, paths, count, dx, dy);
		if (st == QAWS_STATUS_OK && !thin)
			st = oe_scaled(&scaled, paths, count, 1, 1);
		if (st == QAWS_STATUS_OK)
			st = oe_set_views(&wide, &scaled);
		if (st == QAWS_STATUS_OK)
		{
			cd.fill_rule = QAWS_FILL_NON_ZERO;
			cd.subjects = thin ? paths : wide, cd.subject_count = thin ? count : scaled.np;
			cd.clips = thin ? wide : NULL, cd.clip_count = thin ? scaled.np : 0, cd.clip_type = thin ? QAWS_CLIP_DIFFERENCE : QAWS_CLIP_UNION;
			st = qaws_clip_execute(&moved, &cd);
			cd.clips = NULL, cd.clip_count = 0, cd.clip_type = QAWS_CLIP_UNION;
		}
	}
	else
	{
		/* the ellipse of half axes dx and dy is a circle of radius d where each axis is stretched by d over its own */
		sx = d / fmax(dx, d * OE_SQUASH), sy = d / fmax(dy, d * OE_SQUASH);
		if (st == QAWS_STATUS_OK)
			st = oe_scaled(&scaled, paths, count, sx, sy);
		if (st == QAWS_STATUS_OK)
			st = oe_set_views(&wide, &scaled);
		if (st == QAWS_STATUS_OK)
		{
			memset(&group, 0, sizeof group), memset(&od, 0, sizeof od);
			group.paths = wide, group.path_count = scaled.np, group.join_type = desc->join_type, group.end_type = QAWS_END_POLYGON;
			od.groups = &group, od.group_count = 1, od.delta = (qaws_scalar)(thin ? -d : d), od.miter_limit = desc->miter_limit;
			od.tolerance = (qaws_scalar)tol, od.executor = desc->executor;
			st = qaws_offset_execute(&moved, &od);
		}
	}
	if (st == QAWS_STATUS_OK && desc->min_width > 0 && thin)
		st = oe_strokes(&last, &held, paths, count, dx, dy, 0.5 * (double)desc->min_width, tol);
	if (st == QAWS_STATUS_OK && sx == 1 && sy == 1 && !last.np)
		*out_result = moved, moved = NULL;
	else if (st == QAWS_STATUS_OK)
	{
		st = oe_views(&back, &moved_count, moved);
		if (st == QAWS_STATUS_OK)
			st = oe_scaled(&last, back, moved_count, 1 / sx, 1 / sy);
		if (st == QAWS_STATUS_OK)
			st = oe_set_views(&all, &last);
		if (st == QAWS_STATUS_OK)
		{
			cd.subjects = all, cd.subject_count = last.np, cd.fill_rule = QAWS_FILL_NON_ZERO;
			st = qaws_clip_execute(out_result, &cd);
		}
	}
	if (out_held && st == QAWS_STATUS_OK)
		*out_held = held;
	qaws_clip_result_destroy(simple), qaws_clip_result_destroy(moved);
	qaws_internal_free(paths), qaws_internal_free(wide), qaws_internal_free(back), qaws_internal_free(all);
	ol_set_free(&scaled), ol_set_free(&last);
	return st;
}

/* ======================================================================== */
/*  Strokes                                                                 */
/* ======================================================================== */

#define OW_LOOKS 32                     /* places a span is looked at for sides that run back */
#define OW_LESS 2.0                     /* how much smaller a folded stretch's discs are, in tolerances */
#define OW_DASHES 1000000               /* the most dashes on a path */

enum { OW_RING, OW_OPEN, OW_DOT, OW_KINDS };   /* paths by how they end: closed, with caps, a square dot's own line */

typedef struct ow_line { unsigned int first, count, kind; } ow_line;

typedef struct ow_ctx
{
	qaws_outline_stroke_desc const* d;
	double tol;
	qaws_curve const** c;               /* the 2D paths to offset: their curves, in order */
	qaws_curve** made;                  /* those cut for dashes */
	ow_line* l;
	oe_piece* g;                        /* the pieces of one 3D path */
	unsigned int nc, capc, nmade, capmade, nl, capl, ng, capg;
	ol_set S;                           /* what the 3D paths sweep */
} ow_ctx;

/* a path by length */
typedef struct ow_path
{
	qaws_path_2d const* p;
	ol_guide* g;                        /* of each curve (n = 0: one of no length) */
	double* s;                          /* the length where each curve starts, and the whole */
	int solid;                          /* its curves are 3D */
} ow_path;

/* room for one more */
static int ow_room(void* list, unsigned int* cap, unsigned int n, size_t size)
{
	void* m;
	unsigned int c;
	if (n < *cap)
		return 1;
	memcpy(&m, list, sizeof m);
	c = qaws_internal_grow(*cap, (size_t)n + 1, 32);
	m = c ? qaws_internal_realloc(m, qaws_internal_mul2(size, c)) : NULL;
	if (!m)
		return 0;
	memcpy(list, &m, sizeof m);
	*cap = c;
	return 1;
}

static qaws_status ow_line_add(ow_ctx* x, unsigned int kind)
{
	if (!ow_room(&x->l, &x->capl, x->nl, sizeof *x->l))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	x->l[x->nl].first = x->nc, x->l[x->nl].count = 0, x->l[x->nl].kind = kind, x->nl++;
	return QAWS_STATUS_OK;
}

/* a curve onto the last line; made: it is x's to free */
static qaws_status ow_curve_add(ow_ctx* x, qaws_curve const* c, qaws_curve* made)
{
	if ((made && !ow_room(&x->made, &x->capmade, x->nmade, sizeof *x->made)) || !ow_room(&x->c, &x->capc, x->nc, sizeof *x->c))
	{
		qaws_curve_destroy(made);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	if (made)
		x->made[x->nmade++] = made;
	x->c[x->nc++] = c, x->l[x->nl - 1].count++;
	return QAWS_STATUS_OK;
}

/* which sides of a piece run back at u (both where the radius grows as fast as the curve goes: one disc holds the next) */
static unsigned int ow_folds(oe_piece const* g, double u, double* t)
{
	double q[3], a[3], b[3], p[2], d[2], v;
	oe_piece h = *g;
	unsigned int k, fold = 0;
	oe_axis(g, u, q, a, b);
	v = hypot(a[0], a[1]), t[0] = a[0], t[1] = a[1];
	if (!(v > 0) || fabs(a[2]) >= 0.999 * v)
		return 3;
	for (k = 0; k < 2; k++)
	{
		h.side = k ? -1 : 1;
		oe_side_at(&h, u, p, d);
		if (d[0] * a[0] + d[1] * a[1] <= 0)
			fold |= 1u << k;
	}
	return fold;
}

/* the Bezier points of g's span, from the curve's NURBS form; left out (the curve evaluated instead) for a degree too
   high or a curve that runs along that form at another pace */
static qaws_status ow_own(oe_piece* g)
{
	qaws_curve_nurbs_form f;
	qaws_scalar *v, *k;
	double lo = g->c->span_boundaries[g->span], hi = g->c->span_boundaries[g->span + 1], p[3], d1[3], d2[3], size = 0;
	unsigned int n, i, j, s, at, e;
	int same = 1;
	qaws_status st;
	memset(&f, 0, sizeof f);
	if (qaws_curve_get_nurbs_form(&f, g->c) != QAWS_STATUS_OK || !f.degree || f.degree > OE_DEGREE)
		return QAWS_STATUS_OK;
	n = f.degree;
	v = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof *v, 4 * (size_t)f.point_count + f.knot_count + 1));
	if (!v)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	k = v + 4 * (size_t)f.point_count, f.control_points = v, f.weights = v + 3 * (size_t)f.point_count, f.knots = k;
	for (i = 0; i < f.point_count; i++)
		f.weights[i] = 1;
	st = qaws_curve_get_nurbs_form(&f, g->c);
	for (s = n; st == QAWS_STATUS_OK && s + n + 1 < f.knot_count && !((double)k[s] <= lo && (double)k[s + 1] >= hi && k[s + 1] > k[s]); s++)
		;
	if (st == QAWS_STATUS_OK && s + n + 1 < f.knot_count)
	{
		/* Bezier point at: the blossom of n - at times lo and at times hi */
		for (at = 0; at <= n; at++)
		{
			double b[OE_DEGREE + 1][4];
			for (i = 0; i <= n; i++)
				for (e = 0; e < 4; e++)
					b[i][e] = (e < 3 ? (double)v[3 * (s - n + i) + e] : 1) * (double)f.weights[s - n + i];
			for (j = 1; j <= n; j++)
				for (i = n; i >= j; i--)
				{
					double u = j <= n - at ? lo : hi, a = k[s - n + i], z = k[s + 1 + i - j], w = (u - a) / (z - a);
					for (e = 0; e < 4; e++)
						b[i][e] = (1 - w) * b[i - 1][e] + w * b[i][e];
				}
			memcpy(g->h[at], b[n], sizeof b[n]);
			size = fmax(size, fabs(b[n][0] / b[n][3]) + fabs(b[n][1] / b[n][3]) + fabs(b[n][2] / b[n][3]));
		}
		g->degree = n;
		for (i = 0; i < 5 && same; i++)
		{
			qaws_eval_result_3d r;
			double u = lo + (hi - lo) * (0.1 + 0.2 * i);
			qaws_curve_evaluate_3d(&r, g->c, (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION);
			oe_own(g, (double)(qaws_scalar)u, p, d1, d2);
			same = fabs(p[0] - r.position.x) + fabs(p[1] - r.position.y) + fabs(p[2] - r.position.z) <= (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-12) * size;
		}
		if (!same)
			g->degree = 0;
	}
	qaws_internal_free(v);
	return st;
}

/* a place along a piece as ow_folds sees it */
typedef struct ow_look { double u, t[2]; unsigned int fold; } ow_look;

/* the piece g from its start to u onto the pieces, g left to go on from there; cusp: the curve turns back at u */
static qaws_status ow_cut(ow_ctx* x, oe_piece* g, double u, int cusp)
{
	double t[2];
	unsigned int k;
	oe_piece* o;
	if (!(u > g->from))
		return QAWS_STATUS_OK;
	if (!ow_room(&x->g, &x->capg, x->ng, sizeof *x->g))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	o = x->g + x->ng++, *o = *g, o->to = u;
	/* (derivatives are taken from this side of a cusp) */
	if (cusp)
		o->b = u, g->a = u;
	o->fold = ow_folds(o, 0.5 * (o->from + u), t) | 4;
	/* a side that runs back by less than the tolerance needs no discs: round a corner of a shape whose centerline is
	   stroked it stands still, give or take rounding */
	for (k = 0; k < 2; k++)
		if (o->fold & 1u << k)
		{
			oe_piece e = *o;
			double p[2], q[2], d[2];
			e.side = k ? -1 : 1;
			oe_side_at(&e, e.from, p, d), oe_side_at(&e, e.to, q, d);
			if (hypot(q[0] - p[0], q[1] - p[1]) < x->tol)
				o->fold &= ~(1u << k);
		}
	g->from = u;
	return QAWS_STATUS_OK;
}

/* the cuts between two looks: halved while they differ or the curve turns much between them */
static qaws_status ow_between(ow_ctx* x, oe_piece* g, ow_look const* p, ow_look const* q, unsigned int depth)
{
	double c = p->t[0] * q->t[0] + p->t[1] * q->t[1], l = hypot(p->t[0], p->t[1]) * hypot(q->t[0], q->t[1]);
	ow_look m;
	qaws_status st;
	if (p->fold == q->fold && c > 0 && (c > 0.9 * l || depth > 6))
		return QAWS_STATUS_OK;
	m.u = 0.5 * (p->u + q->u);
	if (depth == 40 || !(m.u > p->u && m.u < q->u))
		return ow_cut(x, g, q->u, !(c > 0));
	m.fold = ow_folds(g, m.u, m.t);
	st = ow_between(x, g, p, &m, depth + 1);
	return st == QAWS_STATUS_OK ? ow_between(x, g, &m, q, depth + 1) : st;
}

/* a stretch of a curve's span onto the pieces, cut where a side starts or ends running back and at cusps */
static qaws_status ow_pieces(ow_ctx* x, qaws_curve const* c, unsigned int span, double from, double to)
{
	oe_piece g;
	ow_look p, q;
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	if (!(to > from))
		return st;
	memset(&g, 0, sizeof g);
	g.c = c, g.span = span, g.a = c->span_boundaries[span], g.b = c->span_boundaries[span + 1], g.from = from, g.side = 1;
	st = ow_own(&g);
	g.in = (sizeof(qaws_scalar) == 4 && !g.degree ? 1e-4 : 1e-9) * (g.b - g.a);
	/* shortcut: a fold narrower than a step is missed where the curve hardly turns, more looks when one shows */
	p.u = from, p.fold = ow_folds(&g, from, p.t);
	for (i = 1; i <= OW_LOOKS && st == QAWS_STATUS_OK; i++, p = q)
	{
		q.u = i == OW_LOOKS ? to : from + (to - from) * i / OW_LOOKS, q.fold = ow_folds(&g, q.u, q.t);
		st = ow_between(x, &g, &p, &q, 0);
	}
	return st == QAWS_STATUS_OK ? ow_cut(x, &g, to, 0) : st;
}

/* the discs of the pieces with a side that runs back. One that the last one put down holds is left out, and each is a
   little smaller than it is: they touch the sides and one another, and would run along them for long */
static qaws_status ow_discs(ow_ctx* x)
{
	double z[3] = { 0, 0, -1 };             /* the last one put down */
	double const less = OW_LESS * x->tol;
	unsigned int i, k, m;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < x->ng; i++)
	{
		oe_piece const* g = x->g + i;
		for (k = 0, m = g->fold & 3 ? oe_steps(g) : 0; m && k <= m; k++)
		{
			double q[3], a[3], b[3], l;
			oe_axis(g, k == m ? g->to : g->from + (g->to - g->from) * k / m, q, a, b);
			l = hypot(q[0] - z[0], q[1] - z[1]);
			if (z[2] > 0 && l + q[2] > z[2] + less && l + z[2] > q[2] + less)
			{
				st = oe_disc(&x->S, z);
				if (st != QAWS_STATUS_OK)
					return st;
			}
			else if (z[2] > q[2] - less)
				continue;
			memcpy(z, q, sizeof z), z[2] -= less;
		}
	}
	return z[2] > 0 ? oe_disc(&x->S, z) : st;
}

/* a path's stretch from length a to b (past its end: round again) as a stroke; whole: the closed path all round */
static qaws_status ow_stretch(ow_ctx* x, ow_path const* P, double a, double b, int whole)
{
	unsigned int n = P->p->curve_count, i, k, turn;
	double all = P->s[n], least = 1e-12 * all;
	qaws_status st = QAWS_STATUS_OK;
	if (!(b - a > least))
	{
		/* a dot */
		double s = a > all ? a - all : a, u;
		qaws_scalar q[4] = { 0, 0, 0, 0 };
		qaws_curve* c = NULL;
		for (i = 0; i + 1 < n && (!P->g[i].n || P->s[i + 1] <= s); i++)
			;
		while (i && !P->g[i].n)
			i--;
		u = P->g[i].n ? ol_guide_param(P->g + i, fmax(0, fmin(s - P->s[i], P->s[i + 1] - P->s[i]))) : (double)P->p->curves[i]->parameter_range.min_value;
		if (P->solid)
		{
			qaws_eval_result_3d e;
			double z[3];
			qaws_curve_evaluate_3d(&e, P->p->curves[i], (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION);
			z[0] = e.position.x, z[1] = e.position.y, z[2] = e.position.z;
			return z[2] > 0 ? oe_disc(&x->S, z) : QAWS_STATUS_OK;
		}
		else if (x->d->cap != QAWS_OUTLINE_CAP_BUTT)
		{
			qaws_eval_result_2d e;
			double v, h = x->d->cap == QAWS_OUTLINE_CAP_SQUARE ? 0.5 * (double)x->d->width : 0, tx = 1, ty = 0;
			qaws_curve_evaluate_2d(&e, P->p->curves[i], (qaws_scalar)u, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
			v = hypot(e.d1.x, e.d1.y);
			if (v > 0)
				tx = e.d1.x / v, ty = e.d1.y / v;
			if (!(h > 0))
			{
				double z[3];
				z[0] = e.position.x, z[1] = e.position.y, z[2] = 0.5 * (double)x->d->width;
				return oe_disc(&x->S, z);
			}
			q[0] = (qaws_scalar)(e.position.x - h * tx), q[1] = (qaws_scalar)(e.position.y - h * ty);
			q[2] = (qaws_scalar)(e.position.x + h * tx), q[3] = (qaws_scalar)(e.position.y + h * ty);
			st = qaws_curve_create_polyline_2d(&c, q, 2, 0);
			if (st == QAWS_STATUS_OK && (st = ow_line_add(x, OW_DOT)) != QAWS_STATUS_OK)
				qaws_curve_destroy(c);
			return st == QAWS_STATUS_OK ? ow_curve_add(x, c, c) : st;
		}
		return QAWS_STATUS_OK;
	}
	x->ng = 0;
	if (!P->solid)
		st = ow_line_add(x, whole ? OW_RING : OW_OPEN);
	for (turn = 0; turn < 2; turn++)
		for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		{
			qaws_curve const* c = P->p->curves[i];
			double s0 = P->s[i] + turn * all, l = P->s[i + 1] - P->s[i], from = fmax(a - s0, 0), to = fmin(b - s0, l), t0, t1;
			qaws_curve* cut = NULL;
			if (!P->g[i].n || !(to - from > least))
				continue;
			t0 = from > least ? ol_guide_param(P->g + i, from) : (double)c->parameter_range.min_value;
			t1 = to < l - least ? ol_guide_param(P->g + i, to) : (double)c->parameter_range.max_value;
			if (P->solid)
				for (k = 0; k < c->span_count && st == QAWS_STATUS_OK; k++)
					st = ow_pieces(x, c, k, fmax(t0, (double)c->span_boundaries[k]), fmin(t1, (double)c->span_boundaries[k + 1]));
			else if (t0 <= (double)c->parameter_range.min_value && t1 >= (double)c->parameter_range.max_value)
				st = ow_curve_add(x, c, NULL);
			else if (t1 > t0)
			{
				st = qaws_curve_extract(&cut, c, (qaws_scalar)t0, (qaws_scalar)t1);
				if (st == QAWS_STATUS_OK)
					st = ow_curve_add(x, cut, cut);
			}
		}
	if (x->ng && st == QAWS_STATUS_OK)
	{
		st = oe_sweep(&x->S, x->g, x->ng, whole, x->tol);
		if (st == QAWS_STATUS_OK)
			st = ow_discs(x);
	}
	return st;
}

/* one path, solid or in dashes */
static qaws_status ow_draw(ow_ctx* x, ow_path const* P)
{
	qaws_outline_stroke_desc const* d = x->d;
	double all = P->s[P->p->curve_count], sum = 0, at, first_end = -1, a = 0, b = -1, least = 1e-12 * all;
	unsigned int i, n = d->dash_count, k;
	int closed = P->p->closed;
	qaws_status st = QAWS_STATUS_OK;
	if (!n || !(all > 0))
		return ow_stretch(x, P, 0, all, closed && all > 0);
	for (i = 0; i < n; i++)
		sum += (double)d->dashes[i];
	if (all / sum * n > OW_DASHES)
		return QAWS_STATUS_INVALID_ARGUMENT;
	/* the pattern twice round has an even count: dash i of it is drawn when i is even */
	at = -fmod((double)d->dash_offset, 2 * sum);
	at -= at > 0 ? 2 * sum : 0;
	for (i = 0; at <= all && st == QAWS_STATUS_OK; i++)
	{
		double l = (double)d->dashes[i % n], from = at, to = at + l;
		k = i;
		at = to;
		if (k & 1 || to < 0 || (from < 0 && to <= least) || (from >= all - least && closed) || from > all)
			continue;
		from = fmax(from, 0), to = fmin(to, all);
		if (b >= a && from - b <= least)
		{
			b = to;                     /* (nothing skipped between them) */
			continue;
		}
		if (b >= a)
		{
			/* a closed path's first dash waits for the last one, which may run on into it */
			if (closed && first_end < 0 && a <= least)
				first_end = b;
			else
				st = ow_stretch(x, P, a, b, 0);
		}
		a = from, b = to;
	}
	if (st != QAWS_STATUS_OK || b < a)
		return st;
	if (closed && a <= least && b >= all - least)
		return ow_stretch(x, P, 0, all, 1);
	if (first_end >= 0 && b >= all - least)
		return ow_stretch(x, P, a, all + first_end, 0);
	if (first_end >= 0)
		st = ow_stretch(x, P, 0, first_end, 0);
	return st == QAWS_STATUS_OK ? ow_stretch(x, P, a, b, 0) : st;
}

/* the lines of x offset into one region */
static qaws_status ow_offset(qaws_clip_result** out, ow_ctx const* x)
{
	static qaws_end_type const ends[3] = { QAWS_END_BUTT, QAWS_END_SQUARE, QAWS_END_ROUND };
	qaws_offset_group g[OW_KINDS];
	qaws_offset_desc od;
	qaws_path_2d* v = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof *v, (size_t)x->nl + 1));
	unsigned int k, i, n = 0;
	qaws_status st;
	if (!v)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memset(g, 0, sizeof g), memset(&od, 0, sizeof od);
	od.groups = g;
	for (k = 0; k < OW_KINDS; k++)
	{
		qaws_offset_group* o = g + od.group_count;
		o->paths = v + n, o->path_count = 0, o->join_type = x->d->join_type;
		o->end_type = k == OW_RING ? QAWS_END_JOINED : (k == OW_DOT ? QAWS_END_BUTT : ends[x->d->cap]);
		for (i = 0; i < x->nl; i++)
			if (x->l[i].kind == k)
				v[n].curves = x->c + x->l[i].first, v[n].curve_count = x->l[i].count, v[n++].closed = k == OW_RING, o->path_count++;
		od.group_count += o->path_count > 0;
	}
	od.delta = (qaws_scalar)(0.5 * (double)x->d->width), od.miter_limit = x->d->miter_limit, od.tolerance = (qaws_scalar)x->tol;
	od.executor = x->d->executor;
	st = qaws_offset_execute(out, &od);
	qaws_internal_free(v);
	return st;
}

#if QAWS_SCALAR_IS_FLOAT
/* a curve in the other precision, by its NURBS form */
#define OW_OTHER(name, from, to) \
static qaws_status name(qaws_curve_##to** out, qaws_curve_##from const* c) \
{ \
	qaws_curve_nurbs_form_##from f; \
	qaws_nurbs_desc_##to d; \
	qaws_##from* v; \
	qaws_##to* w; \
	unsigned int i, n; \
	qaws_status st; \
	*out = NULL; \
	memset(&f, 0, sizeof f), memset(&d, 0, sizeof d); \
	st = qaws_curve_get_nurbs_form_##from(&f, c); \
	if (st != QAWS_STATUS_OK) \
		return st; \
	n = f.point_count * ((unsigned int)f.dimension + 1) + f.knot_count; \
	v = (qaws_##from*)qaws_internal_malloc(qaws_internal_mul2(sizeof *v, n)); \
	w = (qaws_##to*)qaws_internal_malloc(qaws_internal_mul2(sizeof *w, n)); \
	st = v && w ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE; \
	if (st == QAWS_STATUS_OK) \
	{ \
		f.control_points = v, f.weights = v + f.point_count * (unsigned int)f.dimension, f.knots = f.weights + f.point_count; \
		st = qaws_curve_get_nurbs_form_##from(&f, c); \
	} \
	for (i = 0; st == QAWS_STATUS_OK && i < n; i++) \
		w[i] = (qaws_##to)v[i]; \
	if (st == QAWS_STATUS_OK) \
	{ \
		d.dimension = f.dimension, d.degree = f.degree, d.control_points = w, d.control_point_count = f.point_count; \
		d.weights = w + f.point_count * (unsigned int)f.dimension, d.weight_count = f.point_count; \
		d.knots = d.weights + f.point_count, d.knot_count = f.knot_count; \
		st = qaws_curve_create_nurbs_##to(out, &d); \
	} \
	qaws_internal_free(v), qaws_internal_free(w); \
	return st; \
}
OW_OTHER(ow_double, f32, f64)
OW_OTHER(ow_single, f64, f32)
#undef OW_OTHER

/* the stroke worked out in double, whose region is clean, taken over by a union in float: where a path turns tighter than
   the pen, discs, sides and their ends come closer together than float tells apart. UNSUPPORTED_OPERATION: a curve with no
   NURBS form */
static qaws_status ow_in_double(qaws_clip_result** out, qaws_outline_stroke_desc const* desc, double tol)
{
	qaws_outline_stroke_desc_f64 d;
	qaws_path_2d_f64* p = NULL;
	qaws_curve_f64** c = NULL;
	qaws_f64* dashes = NULL;
	qaws_clip_result_f64* r = NULL;
	qaws_path_2d* v = NULL;
	qaws_curve** b = NULL;
	qaws_clip_desc cd;
	unsigned int i, k, n = 0, m = 0, paths;
	qaws_status st;
	for (i = 0; i < desc->path_count; i++)
		n += desc->paths[i].curve_count;
	p = (qaws_path_2d_f64*)qaws_internal_malloc(qaws_internal_mul2(sizeof *p, (size_t)desc->path_count + 1));
	c = (qaws_curve_f64**)qaws_internal_zalloc((size_t)n + 1, sizeof *c);
	dashes = (qaws_f64*)qaws_internal_malloc(qaws_internal_mul2(sizeof *dashes, (size_t)desc->dash_count + 1));
	st = p && c && dashes ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0, n = 0; i < desc->path_count && st == QAWS_STATUS_OK; i++)
	{
		p[i].curves = (qaws_curve_f64 const* const*)(c + n), p[i].curve_count = desc->paths[i].curve_count, p[i].closed = desc->paths[i].closed;
		for (k = 0; k < p[i].curve_count && st == QAWS_STATUS_OK; k++, n++)
			st = ow_double(&c[n], desc->paths[i].curves[k]);
	}
	if (st == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof d);
		for (i = 0; i < desc->dash_count; i++)
			dashes[i] = desc->dashes[i];
		d.paths = p, d.path_count = desc->path_count, d.width = desc->width, d.cap = desc->cap, d.join_type = desc->join_type;
		d.miter_limit = desc->miter_limit, d.dashes = dashes, d.dash_count = desc->dash_count, d.dash_offset = desc->dash_offset;
		d.tolerance = tol, d.executor = desc->executor;
		st = qaws_outline_stroke_f64(&r, &d);
	}
	paths = r ? qaws_clip_result_get_path_count_f64(r) : 0;
	for (i = 0; i < paths; i++)
	{
		qaws_path_2d_f64 q;
		qaws_clip_result_get_path_f64(&q, r, i);
		m += q.curve_count;
	}
	if (st == QAWS_STATUS_OK)
	{
		v = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof *v, (size_t)paths + 1));
		b = (qaws_curve**)qaws_internal_zalloc((size_t)m + 1, sizeof *b);
		st = v && b ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0, k = 0; i < paths && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d_f64 q;
		unsigned int j;
		qaws_clip_result_get_path_f64(&q, r, i);
		v[i].curves = (qaws_curve const* const*)(b + k), v[i].curve_count = q.curve_count, v[i].closed = 1;
		for (j = 0; j < q.curve_count && st == QAWS_STATUS_OK; j++, k++)
			st = ow_single(&b[k], q.curves[j]);
	}
	if (st == QAWS_STATUS_OK)
	{
		memset(&cd, 0, sizeof cd);
		cd.subjects = v, cd.subject_count = paths, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
		cd.tolerance = (qaws_scalar)tol, cd.executor = desc->executor;
		st = qaws_clip_execute(out, &cd);
	}
	for (i = 0; c && i < n; i++)
		qaws_curve_destroy_f64(c[i]);
	for (i = 0; b && i < m; i++)
		qaws_curve_destroy(b[i]);
	qaws_clip_result_destroy_f64(r);
	qaws_internal_free(p), qaws_internal_free(c), qaws_internal_free(dashes), qaws_internal_free(v), qaws_internal_free(b);
	return st;
}
#endif

qaws_status qaws_outline_stroke(qaws_clip_result** out_result, qaws_outline_stroke_desc const* desc)
{
	ow_ctx x;
	qaws_clip_result* flat = NULL;
	qaws_path_2d* all = NULL;
	qaws_clip_desc cd;
	double sum = 0, size = 0;
	unsigned int i, k, n = 0;
	qaws_status st = QAWS_STATUS_OK;
	if (out_result)
		*out_result = NULL;
	if (!out_result || !desc || (desc->path_count && !desc->paths) || (desc->dash_count && !desc->dashes) ||
		!(desc->width >= 0) || !isfinite((double)desc->width) || !(desc->miter_limit >= 0) || !isfinite((double)desc->miter_limit) ||
		!(desc->tolerance >= 0) || !isfinite((double)desc->tolerance) || !isfinite((double)desc->dash_offset) ||
		(unsigned int)desc->cap > QAWS_OUTLINE_CAP_ROUND || (unsigned int)desc->join_type > QAWS_JOIN_MITER)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->dash_count; i++)
	{
		if (!(desc->dashes[i] >= 0) || !isfinite((double)desc->dashes[i]))
			return QAWS_STATUS_INVALID_ARGUMENT;
		sum += (double)desc->dashes[i];
	}
	if (desc->dash_count && !(sum > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->path_count; i++)
	{
		qaws_path_2d const* p = desc->paths + i;
		if (p->curve_count && !p->curves)
			return QAWS_STATUS_INVALID_ARGUMENT;
		for (k = 0; k < p->curve_count; k++)
			if (!p->curves[k] || p->curves[k]->dimension != p->curves[0]->dimension || (p->curves[k]->dimension == QAWS_DIMENSION_2D && !(desc->width > 0)))
				return QAWS_STATUS_INVALID_ARGUMENT;
		if (p->curve_count)
			size = fmax(size, (double)qaws_internal_flatten_extent(p->curves, p->curve_count, p->curves[0]->dimension == QAWS_DIMENSION_2D ? 2 : 3, NULL, 0));
	}
	memset(&x, 0, sizeof x);
	x.d = desc;
	x.tol = desc->tolerance > 0 ? (double)desc->tolerance : (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-6) * fmax(size, (double)desc->width);
#if QAWS_SCALAR_IS_FLOAT
	st = ow_in_double(out_result, desc, x.tol);
	if (st != QAWS_STATUS_UNSUPPORTED_OPERATION)
		return st;
	st = QAWS_STATUS_OK;
#endif
	for (i = 0; i < desc->path_count && st == QAWS_STATUS_OK; i++)
	{
		ow_path P;
		n = desc->paths[i].curve_count;
		if (!n)
			continue;
		P.p = desc->paths + i, P.solid = P.p->curves[0]->dimension == QAWS_DIMENSION_3D;
		P.g = (ol_guide*)qaws_internal_zalloc(n, sizeof *P.g);
		P.s = (double*)qaws_internal_zalloc((size_t)n + 1, sizeof *P.s);
		if (!P.g || !P.s)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			st = ol_guide_make(P.g + k, P.p->curves[k], 0);
			if (st == QAWS_STATUS_INVALID_ARGUMENT && (!P.g[k].n || P.g[k].s[P.g[k].n] == 0))
				st = QAWS_STATUS_OK, P.g[k].n = 0;
			P.s[k + 1] = P.s[k] + (st == QAWS_STATUS_OK && P.g[k].n ? P.g[k].s[P.g[k].n] : 0);
		}
		if (st == QAWS_STATUS_OK)
			st = ow_draw(&x, &P);
		for (k = 0; P.g && k < n; k++)
			qaws_internal_free(P.g[k].t), qaws_internal_free(P.g[k].s);
		qaws_internal_free(P.g), qaws_internal_free(P.s);
	}
	if (st == QAWS_STATUS_OK && (x.nl || !x.S.np))
		st = ow_offset(&flat, &x);
	if (st == QAWS_STATUS_OK && !x.S.np)
		*out_result = flat, flat = NULL;
	else if (st == QAWS_STATUS_OK)
	{
		n = flat ? qaws_clip_result_get_path_count(flat) : 0;
		all = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof *all, (size_t)x.S.np + n + 1));
		if (!all)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; all && i < x.S.np; i++)
			all[i].curves = (qaws_curve const* const*)(x.S.c + x.S.first[i]), all[i].curve_count = x.S.count[i], all[i].closed = 1;
		for (i = 0; all && i < n; i++)
			qaws_clip_result_get_path(all + x.S.np + i, flat, i);
		if (st == QAWS_STATUS_OK)
		{
			memset(&cd, 0, sizeof cd);
			cd.subjects = all, cd.subject_count = x.S.np + n, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
			cd.executor = desc->executor;
			/* (float's default is wider than the discs' margin) */
			cd.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? x.tol : 0);
			st = qaws_clip_execute(out_result, &cd);
		}
	}
	for (i = 0; i < x.nmade; i++)
		qaws_curve_destroy(x.made[i]);
	qaws_clip_result_destroy(flat);
	qaws_internal_free((void*)x.c), qaws_internal_free(x.made), qaws_internal_free(x.l), qaws_internal_free(x.g), qaws_internal_free(all);
	ol_set_free(&x.S);
	return st;
}

/*
 * Bands and coverage.
 */
#define OB_BANDS 64                     /* the most bands each way, unless told */
#define OB_DEPTH 24                     /* halvings of a span into quadratics */

struct qaws_outline_bands
{
	qaws_scalar* q;                     /* 6 per curve */
	unsigned int n, cap;
	unsigned int count[2];              /* horizontal, vertical */
	unsigned int* first;                /* count[0] + count[1] + 1 */
	unsigned int* list;
	double lo[2], hi[2];
};

static double ob_at(double const* q, double t)
{
	return ((q[0] - 2 * q[1] + q[2]) * t + 2 * (q[1] - q[0])) * t + q[0];
}

/* the range of a quadratic's coordinate k */
static void ob_range(double* r, qaws_scalar const* q, unsigned int k)
{
	double c[3], d;
	c[0] = q[k], c[1] = q[2 + k], c[2] = q[4 + k];
	r[0] = fmin(c[0], c[2]), r[1] = fmax(c[0], c[2]);
	if (c[1] >= r[0] && c[1] <= r[1])
		return;
	d = c[0] - 2 * c[1] + c[2], d = ob_at(c, (c[0] - c[1]) / d);
	r[0] = fmin(r[0], d), r[1] = fmax(r[1], d);
}

static qaws_status ob_add(qaws_outline_bands* B, double const* a, double const* m, double const* b)
{
	qaws_scalar* q;
	unsigned int k;
	if (B->n == B->cap)
	{
		unsigned int cap = qaws_internal_grow(B->cap, (size_t)B->n + 1, 64);
		q = cap ? (qaws_scalar*)qaws_internal_realloc(B->q, qaws_internal_mul2(qaws_internal_mul2(cap, 6), sizeof *q)) : NULL;
		if (!q)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		B->q = q, B->cap = cap;
	}
	q = B->q + 6 * (size_t)B->n;
	for (k = 0; k < 2; k++)
		q[k] = (qaws_scalar)a[k], q[2 + k] = (qaws_scalar)m[k], q[4 + k] = (qaws_scalar)b[k];
	B->n += memcmp(q, q + 4, 2 * sizeof *q) != 0 || memcmp(q, q + 2, 2 * sizeof *q) != 0;
	return QAWS_STATUS_OK;
}

static int ob_point(double* p, qaws_curve const* c, double t)
{
	qaws_eval_result_2d e;
	if (qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK)
		return 0;
	p[0] = e.position.x, p[1] = e.position.y;
	return isfinite(p[0]) && isfinite(p[1]);
}

/* the curve from t0 (at a) to t1 (at b), as quadratics through its middle, halved until within the tolerance */
static qaws_status ob_fit(qaws_outline_bands* B, qaws_curve const* c, double t0, double const* a, double t1, double const* b, double tol, unsigned int depth)
{
	static double const at[4] = { 0.1, 0.211324865405187, 0.788675134594813, 0.9 };   /* (where a cubic is farthest off, and by the ends) */
	double mid = 0.5 * (t0 + t1), p[2], m[2], k[2], off = 0;
	unsigned int i;
	qaws_status st;
	if (!ob_point(p, c, mid))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < 2; i++)
		k[i] = 2 * p[i] - 0.5 * (a[i] + b[i]);
	for (i = 0; i < 4; i++)
	{
		double x[3], y[3];
		if (!ob_point(m, c, t0 + (t1 - t0) * at[i]))
			return QAWS_STATUS_INVALID_ARGUMENT;
		x[0] = a[0], x[1] = k[0], x[2] = b[0], y[0] = a[1], y[1] = k[1], y[2] = b[1];
		off = fmax(off, hypot(ob_at(x, at[i]) - m[0], ob_at(y, at[i]) - m[1]));
	}
	if (off <= tol || depth == OB_DEPTH || !(mid > t0 && mid < t1))
		return ob_add(B, a, k, b);
	st = ob_fit(B, c, t0, a, mid, p, tol, depth + 1);
	return st == QAWS_STATUS_OK ? ob_fit(B, c, mid, p, t1, b, tol, depth + 1) : st;
}

/* a closed path's quadratics, each starting where the last one ended */
static qaws_status ob_path(qaws_outline_bands* B, qaws_path_2d const* p, double tol)
{
	double start[2] = { 0, 0 }, at[2] = { 0, 0 }, e[2], m[2];
	unsigned int i, s;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < p->curve_count && st == QAWS_STATUS_OK; i++)
	{
		qaws_curve const* c = p->curves[i];
		if (!ob_point(e, c, c->span_boundaries[0]))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (!i)
			memcpy(start, e, sizeof start), memcpy(at, e, sizeof at);
		else if (ol_dist(at, e) > tol)
		{
			m[0] = 0.5 * (at[0] + e[0]), m[1] = 0.5 * (at[1] + e[1]);
			st = ob_add(B, at, m, e), memcpy(at, e, sizeof at);
		}
		for (s = 0; s < c->span_count && st == QAWS_STATUS_OK; s++)
		{
			if (!(c->span_boundaries[s + 1] > c->span_boundaries[s]))
				continue;
			if (!ob_point(e, c, c->span_boundaries[s + 1]))
				return QAWS_STATUS_INVALID_ARGUMENT;
			if (i + 1 == p->curve_count && s + 1 == c->span_count && ol_dist(e, start) <= tol)
				memcpy(e, start, sizeof e);
			st = ob_fit(B, c, c->span_boundaries[s], at, c->span_boundaries[s + 1], e, tol, 0);
			memcpy(at, e, sizeof at);
		}
	}
	m[0] = 0.5 * (at[0] + start[0]), m[1] = 0.5 * (at[1] + start[1]);
	return st == QAWS_STATUS_OK && memcmp(at, start, sizeof at) ? ob_add(B, at, m, start) : st;
}

/* the band of n on [lo, hi] that v is in */
static unsigned int ob_band(double v, double lo, double hi, unsigned int n)
{
	double t = (v - lo) / (hi - lo) * n;
	return !(t > 0) ? 0 : (t >= n ? n - 1 : (unsigned int)t);
}

/* a curve is in the bands it comes this near to, against a point's band rounded the other way */
static double ob_slack(qaws_outline_bands const* B, unsigned int k)
{
	return 4 * (sizeof(qaws_scalar) == 4 ? 1.2e-7 : 2.3e-16) * (fabs(B->lo[k]) + fabs(B->hi[k]));
}

typedef struct ob_item { double far; unsigned int curve; } ob_item;

static int ob_farther(void const* p, void const* q)
{
	ob_item const *a = (ob_item const*)p, *b = (ob_item const*)q;
	return a->far != b->far ? (a->far > b->far ? -1 : 1) : (a->curve > b->curve) - (a->curve < b->curve);
}

/* The bands cut along axis k (1: horizontal ones), their curves appended to the list. A curve that runs along them all the
   way crosses no line in them and is left out. */
static qaws_status ob_sort(qaws_outline_bands* B, unsigned int k, unsigned int most, unsigned int* start)
{
	double lo = B->lo[k], hi = B->hi[k], slack = ob_slack(B, k);
	double* r = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof *r, 2 * (size_t)B->n));
	unsigned int* c = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *c, (size_t)most + 1));
	unsigned int* longest = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof *longest, (size_t)most + 1));
	unsigned int *first = B->first + (k ? 0 : B->count[0]), *list;
	ob_item* v = NULL;
	unsigned int i, j, n, least = 0xffffffffu;
	size_t total = *start;
	qaws_status st = r && c && longest ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < B->n && st == QAWS_STATUS_OK; i++)
		ob_range(r + 2 * (size_t)i, B->q + 6 * (size_t)i, k);
	for (n = 1; n <= most && st == QAWS_STATUS_OK; n++)
	{
		/* how many curves each band has, by where they start and stop */
		int on = 0;
		unsigned int max = 0;
		memset(c, 0, sizeof *c * ((size_t)n + 1));
		for (i = 0; i < B->n; i++)
			if (r[2 * i + 1] > r[2 * i])
				c[ob_band(r[2 * i] - slack, lo, hi, n)]++, c[ob_band(r[2 * i + 1] + slack, lo, hi, n) + 1]--;
		for (i = 0; i < n; i++)
			on += (int)c[i], max = (unsigned int)on > max ? (unsigned int)on : max;
		longest[n] = max, least = max < least ? max : least;
	}
	for (n = 1; st == QAWS_STATUS_OK && longest[n] > least + least / 8; n++)
		;
	if (st == QAWS_STATUS_OK)
	{
		B->count[k ? 0 : 1] = n;
		memset(first, 0, sizeof *first * ((size_t)n + 1));
		for (i = 0; i < B->n; i++)
			if (r[2 * i + 1] > r[2 * i])
				for (j = ob_band(r[2 * i] - slack, lo, hi, n); j <= ob_band(r[2 * i + 1] + slack, lo, hi, n); j++)
					first[j + 1]++, total++;
		first[0] = *start;
		for (i = 0; i < n; i++)
			first[i + 1] += first[i];
		list = total < 0xffffffffu ? (unsigned int*)qaws_internal_realloc(B->list, qaws_internal_mul2(sizeof *list, total + 1)) : NULL;
		v = (ob_item*)qaws_internal_malloc(qaws_internal_mul2(sizeof *v, total - *start + 1));
		if (list)
			B->list = list;
		if (!list || !v)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	if (st == QAWS_STATUS_OK)
	{
		memcpy(c, first, sizeof *c * n);
		for (i = 0; i < B->n; i++)
		{
			double o[2];
			if (!(r[2 * i + 1] > r[2 * i]))
				continue;
			ob_range(o, B->q + 6 * (size_t)i, 1 - k);
			for (j = ob_band(r[2 * i] - slack, lo, hi, n); j <= ob_band(r[2 * i + 1] + slack, lo, hi, n); j++)
				v[c[j] - *start].far = o[1], v[c[j]++ - *start].curve = i;
		}
		for (j = 0; j < n; j++)
			qsort(v + (first[j] - *start), first[j + 1] - first[j], sizeof *v, ob_farther);
		for (i = 0; i < total - *start; i++)
			B->list[*start + i] = v[i].curve;
		*start = (unsigned int)total;
	}
	qaws_internal_free(r), qaws_internal_free(c), qaws_internal_free(longest), qaws_internal_free(v);
	return st;
}

qaws_status qaws_outline_bands_create(qaws_outline_bands** out_bands, qaws_outline_bands_desc const* desc)
{
	qaws_outline_bands* B;
	double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL }, tol;
	unsigned int i, k, most, start = 0;
	qaws_status st = QAWS_STATUS_OK;
	if (out_bands)
		*out_bands = NULL;
	if (!out_bands || !desc || (desc->path_count && !desc->paths) || !(desc->tolerance >= 0) || !isfinite((double)desc->tolerance) || desc->max_bands > 4096)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->path_count; i++)
	{
		qaws_path_2d const* p = desc->paths + i;
		qaws_vec2 a, b;
		if (!p->closed || (p->curve_count && !p->curves))
			return QAWS_STATUS_INVALID_ARGUMENT;
		for (k = 0; k < p->curve_count; k++)
			if (!p->curves[k] || p->curves[k]->dimension != QAWS_DIMENSION_2D)
				return QAWS_STATUS_INVALID_ARGUMENT;
		if (p->curve_count && qaws_path_compute_bounds_2d(&a, &b, p) == QAWS_STATUS_OK)
			lo[0] = fmin(lo[0], a.x), lo[1] = fmin(lo[1], a.y), hi[0] = fmax(hi[0], b.x), hi[1] = fmax(hi[1], b.y);
	}
	most = desc->max_bands ? desc->max_bands : OB_BANDS;
	tol = desc->tolerance > 0 ? (double)desc->tolerance : (hi[0] >= lo[0] ? 1e-5 * fmax(hi[0] - lo[0], hi[1] - lo[1]) : 0);
	B = (qaws_outline_bands*)qaws_internal_zalloc(1, sizeof *B);
	if (!B)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < desc->path_count && st == QAWS_STATUS_OK; i++)
		st = ob_path(B, desc->paths + i, tol);
	B->first = (unsigned int*)qaws_internal_zalloc(2 * (size_t)most + 1, sizeof *B->first);
	if (!B->first && st == QAWS_STATUS_OK)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = 0; k < 2; k++)
	{
		/* the quadratics' own box */
		B->lo[k] = B->n ? HUGE_VAL : 0, B->hi[k] = B->n ? -HUGE_VAL : 0;
		for (i = 0; i < B->n; i++)
		{
			double r[2];
			ob_range(r, B->q + 6 * (size_t)i, k);
			B->lo[k] = fmin(B->lo[k], r[0]), B->hi[k] = fmax(B->hi[k], r[1]);
		}
		/* (read back as the caller's shader has them) */
		B->lo[k] = (qaws_scalar)B->lo[k], B->hi[k] = (qaws_scalar)B->hi[k];
	}
	if (!(B->hi[0] > B->lo[0] && B->hi[1] > B->lo[1]))
		B->n = 0;                       /* (nothing with an area) */
	if (B->n && st == QAWS_STATUS_OK)
		st = ob_sort(B, 1, most, &start);
	if (B->n && st == QAWS_STATUS_OK)
		st = ob_sort(B, 0, most, &start);
	if (st != QAWS_STATUS_OK)
	{
		qaws_outline_bands_destroy(B);
		return st;
	}
	*out_bands = B;
	return QAWS_STATUS_OK;
}

void qaws_outline_bands_destroy(qaws_outline_bands* B)
{
	if (B)
		qaws_internal_free(B->q), qaws_internal_free(B->first), qaws_internal_free(B->list), qaws_internal_free(B);
}

qaws_status qaws_outline_bands_get_view(qaws_outline_bands_view* out_view, qaws_outline_bands const* B)
{
	if (!out_view || !B)
		return QAWS_STATUS_INVALID_ARGUMENT;
	out_view->curves = B->q, out_view->band_first = B->first, out_view->band_curves = B->list, out_view->curve_count = B->n;
	out_view->horizontal_count = B->count[0], out_view->vertical_count = B->count[1];
	out_view->min_point.x = (qaws_scalar)B->lo[0], out_view->min_point.y = (qaws_scalar)B->lo[1];
	out_view->max_point.x = (qaws_scalar)B->hi[0], out_view->max_point.y = (qaws_scalar)B->hi[1];
	return QAWS_STATUS_OK;
}

static double ob_unit(double v)
{
	return v < 0 ? 0 : (v > 1 ? 1 : v);
}

/* The line through p along axis k = 0 (x) or 1 (y) against its band's curves, in pixels: the signed share of the pixel
   ahead of the crossings, and how near the closest one is. Which roots count follows from the signs of the three control
   values across the line alone, so that a crossing at the end of two curves counts once whatever the rounding. */
static void ob_ray(qaws_outline_bands const* B, unsigned int k, double const* p, double const* pixel, double* cover, double* weight)
{
	unsigned int const* first = B->first + (k ? B->count[0] : 0);
	unsigned int band, i, j, o = 1 - k;
	*cover = *weight = 0;
	if (!B->n || p[o] < B->lo[o] || p[o] > B->hi[o])
		return;
	band = ob_band(p[o], B->lo[o], B->hi[o], B->count[k]);
	for (i = first[band]; i < first[band + 1]; i++)
	{
		qaws_scalar const* q = B->q + 6 * (size_t)B->list[i];
		double u[3], v[3], a, b, d, t[2];
		unsigned int code;
		for (j = 0; j < 3; j++)
			u[j] = ((double)q[2 * j + k] - p[k]) / pixel[k], v[j] = ((double)q[2 * j + o] - p[o]) / pixel[o];
		if (fmax(fmax(u[0], u[1]), u[2]) < -0.5)
		{
			double r[2];
			ob_range(r, q, k);
			if ((r[1] - p[k]) / pixel[k] < -0.5)
				break;                  /* (nor do the ones after it reach the pixel) */
		}
		code = 0x2e74u >> ((v[0] < 0) | (v[1] < 0) << 1 | (v[2] < 0) << 2) & 0x0101u;
		if (!code)
			continue;
		a = v[0] - 2 * v[1] + v[2], b = v[0] - v[1], d = sqrt(fmax(b * b - a * v[0], 0));
		if (fabs(a) < 1e-12 * (fabs(v[0]) + fabs(v[1]) + fabs(v[2])))
			t[0] = t[1] = 0.5 * v[0] / b;
		else
			t[0] = b > 0 ? v[0] / (b + d) : (b - d) / a, t[1] = b < 0 ? v[0] / (b - d) : (b + d) / a;
		for (j = 0; j < 2; j++)
			if (j ? code > 1 : code & 1)
			{
				double x = ob_at(u, t[j]);
				*cover += (j ? -1 : 1) * ob_unit(x + 0.5);
				*weight = fmax(*weight, ob_unit(1 - 2 * fabs(x)));
			}
	}
}

/* the integral of (x held to [x0, x1]) - x0 along the part of a quadratic with y in [y0, y1], over dy */
static double ob_strip(qaws_scalar const* q, double const* lo, double const* hi)
{
	double c[2][3], t[10], sum = 0;
	unsigned int k, i, j, n = 0;
	t[n++] = 0, t[n++] = 1;
	for (k = 0; k < 2; k++)
	{
		double a, b, e;
		c[k][0] = (double)q[k] - lo[k], c[k][1] = (double)q[2 + k] - lo[k], c[k][2] = (double)q[4 + k] - lo[k];
		a = c[k][0] - 2 * c[k][1] + c[k][2], b = c[k][0] - c[k][1];
		for (e = 0, i = 0; i < 2; i++, e = hi[k] - lo[k])
		{
			double d = b * b - a * (c[k][0] - e), w, r[2];
			if (d < 0)
				continue;
			w = b + (b < 0 ? -sqrt(d) : sqrt(d));
			r[0] = a != 0 ? w / a : -1, r[1] = w != 0 ? (c[k][0] - e) / w : -1;
			for (j = 0; j < 2; j++)
				if (r[j] > 0 && r[j] < 1)
					t[n++] = r[j];
		}
	}
	for (i = 1; i < n; i++)
	{
		double v = t[i];
		for (j = i; j && t[j - 1] > v; j--)
			t[j] = t[j - 1];
		t[j] = v;
	}
	for (i = 0; i + 1 < n; i++)
	{
		double u = t[i], w = t[i + 1], m = 0.5 * (u + w), x = ob_at(c[0], m), y = ob_at(c[1], m), y0, y1, x0, x1;
		if (!(w > u) || !(y > 0 && y < hi[1] - lo[1]) || !(x > 0))
			continue;
		y0 = ob_at(c[1], u), y1 = ob_at(c[1], w);
		if (x >= hi[0] - lo[0])
			sum += (hi[0] - lo[0]) * (y1 - y0);
		else
		{
			/* x dy over a quadratic piece, from its ends and control point */
			double kx, ky;
			x0 = ob_at(c[0], u), x1 = ob_at(c[0], w), kx = 2 * x - 0.5 * (x0 + x1), ky = 2 * y - 0.5 * (y0 + y1);
			sum += (x0 * (2 * ky + y1 - 3 * y0) + 2 * kx * (y1 - y0) + x1 * (3 * y1 - 2 * ky - y0)) / 6;
		}
	}
	return sum;
}

static qaws_status ob_coverage(qaws_scalar* out, qaws_outline_bands const* B, qaws_vec2 const* points, unsigned int n, qaws_vec2 pixel, int exact)
{
	double size[2];
	unsigned int i;
	size[0] = pixel.x, size[1] = pixel.y;
	if (!B || (n && (!out || !points)) || !(size[0] > 0) || !(size[1] > 0) || !isfinite(size[0]) || !isfinite(size[1]))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < n; i++)
	{
		double p[2];
		p[0] = points[i].x, p[1] = points[i].y;
		if (!isfinite(p[0]) || !isfinite(p[1]))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (!exact)
		{
			double c[2], w[2];
			ob_ray(B, 0, p, size, c, w), ob_ray(B, 1, p, size, c + 1, w + 1);
			/* (the two rays turn opposite ways round the region) */
			out[i] = (qaws_scalar)ob_unit(fmax(fabs(c[0] * w[0] - c[1] * w[1]) / fmax(w[0] + w[1], 1.0 / 65536), fmin(fabs(c[0]), fabs(c[1]))));
		}
		else
		{
			double lo[2], hi[2], sum = 0;
			unsigned int k, j, b0, b1, b;
			for (k = 0; k < 2; k++)
				lo[k] = p[k] - 0.5 * size[k], hi[k] = p[k] + 0.5 * size[k];
			out[i] = 0;
			if (!B->n || hi[0] <= B->lo[0] || lo[0] >= B->hi[0] || hi[1] <= B->lo[1] || lo[1] >= B->hi[1])
				continue;
			b0 = ob_band(lo[1], B->lo[1], B->hi[1], B->count[0]), b1 = ob_band(hi[1], B->lo[1], B->hi[1], B->count[0]);
			for (b = b0; b <= b1; b++)
				for (j = B->first[b]; j < B->first[b + 1]; j++)
				{
					qaws_scalar const* q = B->q + 6 * (size_t)B->list[j];
					double r[2];
					ob_range(r, q, 0);
					if (r[1] <= lo[0])
						break;
					/* a curve of several bands counts in the first one the pixel and it share */
					if (b > b0)
					{
						ob_range(r, q, 1);
						if (ob_band(r[0] - ob_slack(B, 1), B->lo[1], B->hi[1], B->count[0]) < b)
							continue;
					}
					sum += ob_strip(q, lo, hi);
				}
			out[i] = (qaws_scalar)ob_unit(fabs(sum) / (size[0] * size[1]));
		}
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_outline_bands_estimate_coverage(qaws_scalar* out_coverage, qaws_outline_bands const* bands, qaws_vec2 const* points,
	unsigned int point_count, qaws_vec2 pixel)
{
	return ob_coverage(out_coverage, bands, points, point_count, pixel, 0);
}

qaws_status qaws_outline_bands_compute_coverage(qaws_scalar* out_coverage, qaws_outline_bands const* bands, qaws_vec2 const* points,
	unsigned int point_count, qaws_vec2 pixel)
{
	return ob_coverage(out_coverage, bands, points, point_count, pixel, 1);
}
