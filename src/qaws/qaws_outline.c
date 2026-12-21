#include "qaws_alloc.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_outline.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_nurbs.h"
#include "qaws_bspline.h"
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
