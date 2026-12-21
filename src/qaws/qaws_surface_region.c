/*
 * Regions on surfaces (qaws_surface_region.h): Booleans through the 2D
 * engine on the curves' (u, v) images, areas and integrals by Green's
 * theorem with the surface's area element.
 *
 * For a density h(u, v) (the area element sqrt(E G - F^2) times f), with
 * P(u, v) = integral from u_ref to u of h(s, v) ds,
 *
 *     double integral of h du dv = sum over the loops of the line integral of P dv,
 *
 * outside loops counter-clockwise and holes clockwise. P is computed by
 * Gauss-Legendre panels along u (8 points per eighth of the domain), the
 * loop integral by 8-point Gauss on every span of the boundary curves.
 */
#include "qaws_platform.h"
#include "qaws_surface_region.h"
#include "internal/qaws_internal_progress.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface.h"
#include "qaws_surface_trim.h"
#include "qaws_curve.h"
#include "qaws_bezier.h"
#include "qaws_diff.h"
#include "qaws_bspline.h"
#include "qaws_composite.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_operations.h"
#include "qaws_region_sample.h"
#include "qaws_triangulate.h"
#include "qaws_exact.h"
#include "qaws_path.h"
#include "internal/qaws_internal_surface_region.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

struct qaws_surface_region
{
	qaws_surface const* s;
	qaws_internal_sg_ctx ctx;
	qaws_clip_result* res;
};

#if QAWS_SCALAR_IS_FLOAT
#define SR_EXACT_BITS 26
#define SR_EXACT_PARAM_BITS 24
#else
#define SR_EXACT_BITS 32   /* the kernel's widest coordinates */
#define SR_EXACT_PARAM_BITS 48   /* long splines: their pieces' ends a rounding off the true cuts */
#endif

static double const sr_x8[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
static double const sr_w8[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };

/* the paths' (u, v) images */
static qaws_path_2d* sr_paths(qaws_surface const* s, qaws_surface_path const* p, unsigned int n, qaws_curve const*** keep, qaws_status* st)
{
	qaws_path_2d* out;
	qaws_curve const** cv;
	unsigned int i, k, total = 0, at = 0;
	*st = QAWS_STATUS_OK;
	for (i = 0; i < n; i++) total += p[i].curve_count;
	out = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (n + 1)));
	cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), (total + 1)));
	if (!out || !cv)
	{
		qaws_internal_free(out); qaws_internal_free(cv);
		*st = QAWS_STATUS_ALLOCATION_FAILURE;
		return NULL;
	}
	for (i = 0; i < n; i++)
	{
		out[i].curves = cv + at;
		out[i].curve_count = p[i].curve_count;
		out[i].closed = p[i].closed;
		for (k = 0; k < p[i].curve_count; k++)
		{
			if (!p[i].curves[k] || qaws_surface_curve_get_surface(p[i].curves[k]) != s)
				*st = QAWS_STATUS_INVALID_ARGUMENT;
			cv[at++] = p[i].curves[k] ? qaws_surface_curve_get_uv(p[i].curves[k]) : NULL;
		}
	}
	*keep = cv;
	return out;
}

/* ------------------------------------------------------------------------ */
/*  Closed directions: the regions cut into one period                      */
/* ------------------------------------------------------------------------ */

/* curves made on the way, destroyed after the clip */
typedef struct sr_pool
{
	qaws_curve** c;
	unsigned int n, cap;
	qaws_curve const** views;   /* path curve arrays */
	unsigned int nv, capv;
	qaws_path_2d* paths;
	unsigned int np, capp;
	qaws_clip_result** res;
	unsigned int nr, capr;
} sr_pool;

static int sr_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	unsigned int n;
	void* q;
	if (need <= *cap)
		return 1;
	n = qaws_internal_grow(*cap, need, 16);
	if (!n)
		return 0;
	q = qaws_internal_realloc(*p, qaws_internal_mul2(size, n));
	if (!q)
		return 0;
	*p = q;
	*cap = n;
	return 1;
}

static qaws_status sr_keep(sr_pool* pl, qaws_curve* c)
{
	if (!c)
		return QAWS_STATUS_NUMERICAL_FAILURE;
	if (!sr_grow((void**)&pl->c, &pl->cap, (size_t)pl->n + 1, sizeof(qaws_curve*)))
	{
		qaws_curve_destroy(c);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	pl->c[pl->n++] = c;
	return QAWS_STATUS_OK;
}

static void sr_pool_free(sr_pool* pl)
{
	unsigned int i;
	for (i = 0; i < pl->n; i++) qaws_curve_destroy(pl->c[i]);
	for (i = 0; i < pl->nr; i++) qaws_clip_result_destroy(pl->res[i]);
	qaws_internal_free(pl->c); qaws_internal_free(pl->views); qaws_internal_free(pl->paths); qaws_internal_free(pl->res);
	memset(pl, 0, sizeof(*pl));
}

static qaws_status sr_line(sr_pool* pl, double x0, double y0, double x1, double y1, qaws_curve const** out)
{
	qaws_bezier_desc d;
	qaws_scalar cp[4];
	qaws_curve* c = NULL;
	qaws_status st;
	cp[0] = (qaws_scalar)x0; cp[1] = (qaws_scalar)y0; cp[2] = (qaws_scalar)x1; cp[3] = (qaws_scalar)y1;
	memset(&d, 0, sizeof(d));
	d.dimension = QAWS_DIMENSION_2D; d.degree = 1; d.control_points = cp; d.control_point_count = 2;
	st = qaws_curve_create_bezier(&c, &d);
	if (st != QAWS_STATUS_OK)
		return st;
	*out = c;
	return sr_keep(pl, c);
}

/* a path of n curves (copied views) */
static qaws_status sr_add_path(sr_pool* pl, qaws_curve const* const* curves, unsigned int n)
{
	unsigned int i;
	if (!sr_grow((void**)&pl->views, &pl->capv, (size_t)pl->nv + n, sizeof(qaws_curve const*)) ||
		!sr_grow((void**)&pl->paths, &pl->capp, (size_t)pl->np + 1, sizeof(qaws_path_2d)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++) pl->views[pl->nv + i] = curves[i];
	/* the views move when the array grows: offsets until the end */
	pl->paths[pl->np].curves = (qaws_curve const* const*)(size_t)pl->nv;
	pl->paths[pl->np].curve_count = n;
	pl->paths[pl->np].closed = 1;
	pl->nv += n;
	pl->np++;
	return QAWS_STATUS_OK;
}

static void sr_fix_views(sr_pool* pl)
{
	unsigned int i;
	for (i = 0; i < pl->np; i++)
		pl->paths[i].curves = pl->views + (size_t)pl->paths[i].curves;
}

static double sr_signed_area(qaws_path_2d const* p)
{
	qaws_scalar a = 0;
	qaws_path_compute_area_2d(&a, p);
	return (double)a;
}

/* a piece cut at a period cell, cleaned for the Boolean that follows (a
   curve that touches or runs along a seam a few ulps off it meets its
   copies across the seam nearly tangentially, which the clip resolves
   badly):
   - an end span of no length (a cut a rounding away from a knot leaves
     one, its tangent noise) dropped where the knot joining it to the next
     span is C0 (multiplicity >= the degree), the end point kept exactly;
   - control points within rounding of the cell's lines put on them.
   Lines: lines[2j] is 0 for u = const, 1 for v = const, lines[2j + 1] the
   value. Kinds other than Bezier and B-spline are kept. */
static qaws_status sr_snap_cell(qaws_curve const* cv, double const* lines, unsigned int nl, qaws_curve** out)
{
	qaws_curve_kind kind = qaws_curve_get_kind(cv);
	unsigned int n = 0, nk = 0, deg = qaws_curve_get_degree(cv), i, j, f = 0, b = 0, changed = 0;
	qaws_scalar probe[2], *cp, *kn = NULL;
	qaws_status st;
#if QAWS_SCALAR_IS_FLOAT
	double const near_line = 4e-6, tiny = 2e-5;   /* tiny: past what snapping can fold to a point */
#else
	double const near_line = 1e-13, tiny = 1e-12;
#endif
	*out = NULL;
	if (kind != QAWS_CURVE_KIND_BEZIER && kind != QAWS_CURVE_KIND_BSPLINE)
		return QAWS_STATUS_OK;
	qaws_curve_get_control_points(probe, &n, cv, 0);
	if (kind == QAWS_CURVE_KIND_BSPLINE)
		qaws_bspline_get_knots(probe, &nk, cv, 0);
	cp = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (2 * n + nk + 2)));
	if (!cp)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if ((st = qaws_curve_get_control_points(cp, &n, cv, n)) == QAWS_STATUS_OK && nk)
	{
		kn = cp + 2 * n;
		st = qaws_bspline_get_knots(kn, &nk, cv, nk);
	}
	/* f, b: control points dropped at the front and the back */
	if (st == QAWS_STATUS_OK && kn && deg > 1 && nk == n + deg + 1)
	{
		unsigned int e;
		for (e = 0; e < 2; e++)
		{
			/* the end span's control points: deg + 1 from the end; its far knot's
			   multiplicity */
			unsigned int m = 1, k, base = e ? n - 1 - deg - b : f;
			double kfar = (double)kn[e ? nk - deg - 2 - b : deg + 1 + f], span = 0;
			if (n - f - b < 2 * deg + 1)
				break;
			for (k = 1; k < nk; k++)
			{
				unsigned int idx = e ? nk - deg - 2 - b - k : deg + 1 + f + k;
				if (idx >= nk || (double)kn[idx] != kfar) break;
				m++;
			}
			if (m < deg)
				continue;
			for (k = 0; k <= deg; k++)
			{
				double dx = (double)cp[2 * (base + k)] - cp[2 * (e ? n - 1 - b : f)];
				double dy = (double)cp[2 * (base + k) + 1] - cp[2 * (e ? n - 1 - b : f) + 1];
				if (hypot(dx, dy) > span) span = hypot(dx, dy);
			}
			if (span <= tiny * (1 + fabs((double)cp[2 * base]) + fabs((double)cp[2 * base + 1])))
			{
				if (e) b += deg; else f += deg;
			}
		}
	}
	if (f || b)
	{
		/* the new ends where the old ones were; the clamped knots */
		qaws_scalar s0x = cp[0], s0y = cp[1], s1x = cp[2 * n - 2], s1y = cp[2 * n - 1];
		unsigned int nn = n - f - b, nnk = nn + deg + 1;
		qaws_scalar* k2 = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), (nnk + 1)));
		if (!k2)
		{
			qaws_internal_free(cp);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		for (i = 0; i < nnk; i++)
			k2[i] = kn[i + f];
		for (i = 0; i <= deg; i++)
		{
			k2[i] = kn[f + deg];
			k2[nnk - 1 - i] = kn[nk - 1 - b - deg];
		}
		memmove(cp, cp + 2 * f, sizeof(qaws_scalar) * 2 * nn);
		n = nn;
		kn = cp + 2 * n;
		memcpy(kn, k2, sizeof(qaws_scalar) * nnk);
		nk = nnk;
		qaws_internal_free(k2);
		cp[0] = s0x; cp[1] = s0y;
		cp[2 * n - 2] = s1x; cp[2 * n - 1] = s1y;
		changed = 1;
	}
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < nl; j++)
		{
			unsigned int k = (unsigned int)lines[2 * j];
			double x = (double)cp[2 * i + k], l = lines[2 * j + 1];
			if (x != l && fabs(x - l) <= near_line * (1 + fabs(l)))
			{
				cp[2 * i + k] = (qaws_scalar)l;
				changed = 1;
			}
		}
	if (st == QAWS_STATUS_OK && changed)
	{
		if (kind == QAWS_CURVE_KIND_BEZIER)
		{
			qaws_bezier_desc d;
			memset(&d, 0, sizeof(d));
			d.dimension = QAWS_DIMENSION_2D; d.degree = deg; d.control_points = cp; d.control_point_count = n;
			st = qaws_curve_create_bezier(out, &d);
		}
		else
		{
			qaws_bspline_desc d;
			memset(&d, 0, sizeof(d));
			d.dimension = QAWS_DIMENSION_2D; d.degree = deg; d.control_points = cp; d.control_point_count = n;
			d.knots = kn; d.knot_count = nk;
			st = qaws_curve_create_bspline(out, &d);
		}
	}
	qaws_internal_free(cp);
	return st;
}

/* the Booleans' path: float (qaws_clip) or exact topology (the caller's
   exact region Boolean on its lattice) */
typedef struct sr_mode
{
	int exact;
	qaws_exact_desc ex;
	qaws_region_boolean_fn boolean;   /* the caller's exact Boolean */
	void* user;
} sr_mode;

static qaws_status sr_bool(sr_mode const* md, qaws_clip_type type, qaws_fill_rule rule, qaws_path_2d const* a, unsigned int na,
	qaws_path_2d const* b, unsigned int nb, qaws_clip_result** out)
{
	if (!md || !md->exact)
		return qaws_clip_boolean(out, a, b, na, nb, type, rule);
	return md->boolean(md->user, out, nb && type != QAWS_CLIP_NONE ? type : QAWS_CLIP_UNION, rule, a, na, nb ? b : NULL, nb, &md->ex);
}

/* the loop's part in each period cell, translated into the first, its
   orientation kept */
static qaws_status sr_cut_loop(qaws_internal_sg_ctx const* c, sr_pool* pl, qaws_path_2d const* loop, sr_mode const* md)
{
	qaws_vec2 lo, hi;
	double area = sr_signed_area(loop);
	int k0 = 0, k1 = 0, m0 = 0, m1 = 0, k, m;
	qaws_status st = qaws_path_compute_bounds_2d(&lo, &hi, loop);
	if (st != QAWS_STATUS_OK)
		return st;
	if (area == 0)
		return QAWS_STATUS_OK;
	if (c->pu > 0) { k0 = (int)floor(((double)lo.x - c->u0) / c->pu); k1 = (int)floor(((double)hi.x - c->u0) / c->pu - 1e-12); }
	if (c->pv > 0) { m0 = (int)floor(((double)lo.y - c->v0) / c->pv); m1 = (int)floor(((double)hi.y - c->v0) / c->pv - 1e-12); }
	if (k0 == k1 && m0 == m1)
	{
		/* in one cell: the loop itself, moved into the first (no clip, so an
		   exact path takes no pieces back as input) */
		qaws_curve const* moved[1024];
		qaws_scalar t[6];
		unsigned int j;
		if (loop->curve_count > 1024)
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		t[0] = 1; t[1] = 0; t[2] = (qaws_scalar)(c->pu > 0 ? -k0 * c->pu : 0);
		t[3] = 0; t[4] = 1; t[5] = (qaws_scalar)(c->pv > 0 ? -m0 * c->pv : 0);
		for (j = 0; j < loop->curve_count; j++)
		{
			qaws_curve* mv = NULL;
			if ((st = qaws_curve_transform_2d(&mv, loop->curves[j], t)) != QAWS_STATUS_OK)
				return st;
			if ((st = sr_keep(pl, mv)) != QAWS_STATUS_OK)
				return st;
			moved[j] = mv;
		}
		return sr_add_path(pl, moved, loop->curve_count);
	}
	for (k = k0; k <= k1; k++)
		for (m = m0; m <= m1; m++)
		{
			qaws_curve const* rc[4];
			qaws_path_2d cell;
			qaws_clip_result* res = NULL;
			double big = 0.25 * (c->diag + (double)hi.x - lo.x + (double)hi.y - lo.y);   /* past the loop, not so far as to hurt float clips */
			double ua = c->pu > 0 ? c->u0 + k * c->pu : (double)lo.x - big, ub = c->pu > 0 ? c->u0 + (k + 1) * c->pu : (double)hi.x + big;
			double va = c->pv > 0 ? c->v0 + m * c->pv : (double)lo.y - big, vb = c->pv > 0 ? c->v0 + (m + 1) * c->pv : (double)hi.y + big;
			unsigned int np, i, j;
			/* the cell runs the way the loop does: the rule applies to both */
			if (area > 0)
			{
				if ((st = sr_line(pl, ua, va, ub, va, &rc[0])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ub, va, ub, vb, &rc[1])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ub, vb, ua, vb, &rc[2])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ua, vb, ua, va, &rc[3])) != QAWS_STATUS_OK) return st;
			}
			else
			{
				if ((st = sr_line(pl, ua, va, ua, vb, &rc[0])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ua, vb, ub, vb, &rc[1])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ub, vb, ub, va, &rc[2])) != QAWS_STATUS_OK) return st;
				if ((st = sr_line(pl, ub, va, ua, va, &rc[3])) != QAWS_STATUS_OK) return st;
			}
			cell.curves = rc; cell.curve_count = 4; cell.closed = 1;
			st = sr_bool(md, QAWS_CLIP_INTERSECTION, area > 0 ? QAWS_FILL_POSITIVE : QAWS_FILL_NEGATIVE, loop, 1, &cell, 1, &res);
			if (st != QAWS_STATUS_OK)
				return st;
			if (!sr_grow((void**)&pl->res, &pl->capr, (size_t)pl->nr + 1, sizeof(qaws_clip_result*)))
			{
				qaws_clip_result_destroy(res);
				return QAWS_STATUS_ALLOCATION_FAILURE;
			}
			pl->res[pl->nr++] = res;
			np = qaws_clip_result_get_path_count(res);
			for (i = 0; i < np; i++)
			{
				qaws_path_2d p;
				qaws_curve const* moved[512];
				qaws_scalar t[6];
				if ((st = qaws_clip_result_get_path(&p, res, i)) != QAWS_STATUS_OK)
					return st;
				if (p.curve_count > 512)
					return QAWS_STATUS_UNSUPPORTED_OPERATION;
				t[0] = 1; t[1] = 0; t[2] = (qaws_scalar)(c->pu > 0 ? -k * c->pu : 0);
				t[3] = 0; t[4] = 1; t[5] = (qaws_scalar)(c->pv > 0 ? -m * c->pv : 0);
				for (j = 0; j < p.curve_count; j++)
				{
					qaws_curve *mv = NULL, *rv = NULL;
					unsigned int src = area > 0 ? j : p.curve_count - 1 - j;
					qaws_curve* snapped = NULL;
					double lines[8];
					unsigned int nl = 0;
					if (c->pu > 0) { lines[2 * nl] = 0; lines[2 * nl + 1] = ua; nl++; lines[2 * nl] = 0; lines[2 * nl + 1] = ub; nl++; }
					if (c->pv > 0) { lines[2 * nl] = 1; lines[2 * nl + 1] = va; nl++; lines[2 * nl] = 1; lines[2 * nl + 1] = vb; nl++; }
					if ((!md || !md->exact) && (st = sr_snap_cell(p.curves[src], lines, nl, &snapped)) != QAWS_STATUS_OK)
						return st;
					st = qaws_curve_transform_2d(&mv, snapped ? snapped : p.curves[src], t);
					qaws_curve_destroy(snapped);
					if (st != QAWS_STATUS_OK)
						return st;
					if (area < 0)
					{
						/* a negative loop stays negative: its pieces run back */
						st = qaws_curve_reverse(&rv, mv);
						qaws_curve_destroy(mv);
						if (st != QAWS_STATUS_OK)
							return st;
						mv = rv;
					}
					if ((st = sr_keep(pl, mv)) != QAWS_STATUS_OK)
						return st;
					moved[j] = mv;
				}
				if ((st = sr_add_path(pl, moved, p.curve_count)) != QAWS_STATUS_OK)
					return st;
			}
		}
	return QAWS_STATUS_OK;
}

/* an operand's paths as loops of one period: loops going once round a
   closed direction capped along the domain's edge (u loops down to v0, v
   loops left to u0), their constant restored by whole periods */
static qaws_status sr_period(qaws_internal_sg_ctx const* c, qaws_path_2d const* in, unsigned int n, sr_pool* pl, sr_mode const* md)
{
	unsigned int i;
	int wu = 0, wv = 0;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d const* p = &in[i];
		qaws_eval_result_2d a, b;
		qaws_range r0, r1;
		double du, dv;
		int ku = 0, kv = 0;
		if (p->curve_count == 0)
			continue;
		r0 = qaws_curve_get_parameter_range(p->curves[0]);
		r1 = qaws_curve_get_parameter_range(p->curves[p->curve_count - 1]);
		qaws_curve_evaluate_2d(&a, p->curves[0], r0.min_value, QAWS_EVAL_FLAG_POSITION);
		qaws_curve_evaluate_2d(&b, p->curves[p->curve_count - 1], r1.max_value, QAWS_EVAL_FLAG_POSITION);
		du = (double)b.position.x - a.position.x;
		dv = (double)b.position.y - a.position.y;
		if (c->pu > 0) ku = (int)floor(du / c->pu + 0.5);
		if (c->pv > 0) kv = (int)floor(dv / c->pv + 0.5);
		if (ku == 0 && kv == 0)
			st = sr_cut_loop(c, pl, p, md);
		else if ((ku == 1 || ku == -1) && kv == 0 && c->pv <= 0)
		{
			/* round u once: capped down to v0 */
			qaws_curve const* cv[1024];
			qaws_path_2d q;
			unsigned int j;
			if (p->curve_count > 1020)
				return QAWS_STATUS_UNSUPPORTED_OPERATION;
			for (j = 0; j < p->curve_count; j++) cv[j] = p->curves[j];
			if ((st = sr_line(pl, b.position.x, b.position.y, b.position.x, c->v0, &cv[j])) != QAWS_STATUS_OK) return st;
			if ((st = sr_line(pl, b.position.x, c->v0, a.position.x, c->v0, &cv[j + 1])) != QAWS_STATUS_OK) return st;
			if ((st = sr_line(pl, a.position.x, c->v0, a.position.x, a.position.y, &cv[j + 2])) != QAWS_STATUS_OK) return st;
			q.curves = cv; q.curve_count = p->curve_count + 3; q.closed = 1;
			st = sr_cut_loop(c, pl, &q, md);
			wu += ku;
		}
		else if ((kv == 1 || kv == -1) && ku == 0 && c->pu <= 0)
		{
			/* round v once: capped left to u0 */
			qaws_curve const* cv[1024];
			qaws_path_2d q;
			unsigned int j;
			if (p->curve_count > 1020)
				return QAWS_STATUS_UNSUPPORTED_OPERATION;
			for (j = 0; j < p->curve_count; j++) cv[j] = p->curves[j];
			if ((st = sr_line(pl, b.position.x, b.position.y, c->u0, b.position.y, &cv[j])) != QAWS_STATUS_OK) return st;
			if ((st = sr_line(pl, c->u0, b.position.y, c->u0, a.position.y, &cv[j + 1])) != QAWS_STATUS_OK) return st;
			if ((st = sr_line(pl, c->u0, a.position.y, a.position.x, a.position.y, &cv[j + 2])) != QAWS_STATUS_OK) return st;
			q.curves = cv; q.curve_count = p->curve_count + 3; q.closed = 1;
			st = sr_cut_loop(c, pl, &q, md);
			wv += kv;
		}
		else
			return QAWS_STATUS_UNSUPPORTED_OPERATION;      /* round several times, or round both ways */
	}
	/* the constant: a loop round u capped down counts -1 below it, while its
	   inside is above (its left) */
	for (i = 0; st == QAWS_STATUS_OK && (int)i < (wu > 0 ? wu : 0) + (wv < 0 ? -wv : 0); i++)
	{
		qaws_curve const* rc[4];
		double ua = c->u0, ub = c->pu > 0 ? c->u0 + c->pu : c->u1, va = c->v0, vb = c->pv > 0 ? c->v0 + c->pv : c->v1;
		if ((st = sr_line(pl, ua, va, ub, va, &rc[0])) != QAWS_STATUS_OK) return st;
		if ((st = sr_line(pl, ub, va, ub, vb, &rc[1])) != QAWS_STATUS_OK) return st;
		if ((st = sr_line(pl, ub, vb, ua, vb, &rc[2])) != QAWS_STATUS_OK) return st;
		if ((st = sr_line(pl, ua, vb, ua, va, &rc[3])) != QAWS_STATUS_OK) return st;
		st = sr_add_path(pl, rc, 4);
	}
	return st;
}

/* (exact mode) a copy of curve c with its end moved onto `to`: its last interpolated point (Hermite, Catmull-Rom) or
   control point (Bezier, B-spline, NURBS: clamped, they end there); NULL when it has neither or the copy does not end
   there */
static qaws_curve* sr_end_moved(qaws_curve const* c, double const* to)
{
	qaws_field_desc fd[16];
	unsigned int nf = 0, i, field = QAWS_FIELD_NONE, count = 0, got = 0;
	qaws_scalar* v;
	qaws_curve* out = NULL;
	if (qaws_curve_describe_fields(fd, &nf, c, 16) != QAWS_STATUS_OK)
		return NULL;
	for (i = 0; i < nf && i < 16 && field == QAWS_FIELD_NONE; i++)
		if (fd[i].field == QAWS_FIELD_POINTS || fd[i].field == QAWS_FIELD_CONTROL_POINTS)
			field = fd[i].field, count = fd[i].count;
	if (field == QAWS_FIELD_NONE || !count)
		return NULL;
	v = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 2, count));
	if (v && qaws_curve_read_field(v, &got, c, 2 * count, (qaws_diff_field)field) == QAWS_STATUS_OK && got == 2 * count)
	{
		qaws_field_view fv;
		qaws_diff_views dv;
		v[2 * (count - 1)] = (qaws_scalar)to[0];
		v[2 * (count - 1) + 1] = (qaws_scalar)to[1];
		memset(&fv, 0, sizeof fv);
		memset(&dv, 0, sizeof dv);
		fv.field = (qaws_diff_field)field;
		fv.data = v;
		fv.count = count;
		fv.components = 2;
		dv.fields = &fv;
		dv.field_count = 1;
		if (qaws_curve_clone_with_fields(&out, c, &dv) == QAWS_STATUS_OK)
		{
			qaws_eval_result_2d e;
			qaws_range rg = qaws_curve_get_parameter_range(out);
			memset(&e, 0, sizeof e);
			qaws_curve_evaluate_2d(&e, out, rg.max_value, QAWS_EVAL_FLAG_POSITION);
			/* (the end evaluated through the basis may round: its last point is the target itself) */
			if (hypot((double)e.position.x - to[0], (double)e.position.y - to[1]) > 1e-12 * (1 + fabs(to[0]) + fabs(to[1])))
			{
				qaws_curve_destroy(out);
				out = NULL;
			}
		}
	}
	qaws_internal_free(v);
	return out;
}

/* (exact mode) paths whose curves stop a hair short of the next one's start - a geodesic from a to b ends where its
   shooting landed, within its tolerance of b - made to meet it exactly, as the exact Boolean needs (a gap of a lattice
   step is a sliver it cannot certify): each such curve replaced by a copy ending there (kept in *made, destroyed after) */
static qaws_status sr_snap_joints(qaws_path_2d* paths, unsigned int n, qaws_curve*** made, unsigned int* nmade, unsigned int* capm)
{
	unsigned int i, k;
	for (i = 0; i < n; i++)
	{
		qaws_curve const** cv = (qaws_curve const**)paths[i].curves;
		unsigned int nc = paths[i].curve_count;
		for (k = 0; k < nc; k++)
		{
			qaws_curve const *a = cv[k], *b;
			qaws_eval_result_2d ea, eb;
			qaws_curve* m;
			double to[2], gap;
			if (k + 1 == nc && !paths[i].closed)
				break;
			b = cv[(k + 1) % nc];
			if (!a || !b || (nc == 1 && k == 0 && !paths[i].closed))
				continue;
			memset(&ea, 0, sizeof ea);
			memset(&eb, 0, sizeof eb);
			qaws_curve_evaluate_2d(&ea, a, qaws_curve_get_parameter_range(a).max_value, QAWS_EVAL_FLAG_POSITION);
			qaws_curve_evaluate_2d(&eb, b, qaws_curve_get_parameter_range(b).min_value, QAWS_EVAL_FLAG_POSITION);
			to[0] = (double)eb.position.x, to[1] = (double)eb.position.y;
			gap = hypot((double)ea.position.x - to[0], (double)ea.position.y - to[1]);
			if (!(gap > 0) || gap > 1e-6 * (1 + fabs(to[0]) + fabs(to[1])))
				continue;
			m = sr_end_moved(a, to);
			if (!m)
				continue;
			if (!sr_grow((void**)made, capm, (size_t)*nmade + 1, sizeof(qaws_curve*)))
			{
				qaws_curve_destroy(m);
				return QAWS_STATUS_ALLOCATION_FAILURE;
			}
			(*made)[(*nmade)++] = m;
			cv[k] = m;
		}
	}
	return QAWS_STATUS_OK;
}

static qaws_status sr_clip(qaws_surface const* surface, qaws_clip_type clip_type, qaws_fill_rule fill_rule,
	qaws_surface_path const* subjects, unsigned int subject_count,
	qaws_surface_path const* clips, unsigned int clip_count,
	sr_mode const* md, qaws_surface_region** out_region)
{
	qaws_surface_region* r;
	qaws_path_2d *ps = NULL, *pc = NULL;
	qaws_curve const **ks = NULL, **kc = NULL;
	qaws_curve** made = NULL;           /* curves snapped onto their next one (exact mode) */
	unsigned int nmade = 0, capm = 0, im;
	qaws_clip_desc d;
	qaws_status st, st2 = QAWS_STATUS_OK;
	if (!surface || !out_region || (!subjects && subject_count) || (!clips && clip_count))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	r = (qaws_surface_region*)qaws_internal_zalloc(1, sizeof(*r));
	if (!r)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	r->s = surface;
	if ((st = qaws_internal_sg_init(surface, 0, &r->ctx)) != QAWS_STATUS_OK)
	{
		qaws_internal_free(r);
		return st;
	}
	ps = sr_paths(surface, subjects, subject_count, &ks, &st);
	if (st == QAWS_STATUS_OK && clip_count)
		pc = sr_paths(surface, clips, clip_count, &kc, &st2);
	if (st == QAWS_STATUS_OK) st = st2;
	if (st == QAWS_STATUS_OK && md && md->exact)
		st = sr_snap_joints(ps, subject_count, &made, &nmade, &capm);
	if (st == QAWS_STATUS_OK && md && md->exact && pc)
		st = sr_snap_joints(pc, clip_count, &made, &nmade, &capm);
	if (st == QAWS_STATUS_OK && r->ctx.pu <= 0 && r->ctx.pv <= 0)
	{
		memset(&d, 0, sizeof(d));
		d.subjects = ps; d.subject_count = subject_count;
		d.clips = pc; d.clip_count = clip_count;
		d.clip_type = clip_count && clip_type != QAWS_CLIP_NONE ? clip_type : QAWS_CLIP_UNION;
		d.fill_rule = fill_rule;
		st = sr_bool(md, d.clip_type, d.fill_rule, d.subjects, d.subject_count, d.clips, d.clip_count, &r->res);
	}
	else if (st == QAWS_STATUS_OK)
	{
		/* each operand in one period under its rule, then the Boolean there */
		sr_pool pa, pb;
		qaws_clip_result *ua = NULL, *ub = NULL;
		memset(&pa, 0, sizeof(pa));
		memset(&pb, 0, sizeof(pb));
		st = sr_period(&r->ctx, ps, subject_count, &pa, md);
		if (st == QAWS_STATUS_OK && clip_count)
			st = sr_period(&r->ctx, pc, clip_count, &pb, md);
		sr_fix_views(&pa);
		sr_fix_views(&pb);
		if (st == QAWS_STATUS_OK)
			st = sr_bool(md, QAWS_CLIP_UNION, fill_rule, pa.paths, pa.np, NULL, 0, &ua);
		if (st == QAWS_STATUS_OK && clip_count)
			st = sr_bool(md, QAWS_CLIP_UNION, fill_rule, pb.paths, pb.np, NULL, 0, &ub);
		if (st == QAWS_STATUS_OK)
		{
			unsigned int na = qaws_clip_result_get_path_count(ua), nb = ub ? qaws_clip_result_get_path_count(ub) : 0, i;
			qaws_path_2d* qa = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (na + 1)));
			qaws_path_2d* qb = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (nb + 1)));
			if (!qa || !qb)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			for (i = 0; i < na && st == QAWS_STATUS_OK; i++) st = qaws_clip_result_get_path(&qa[i], ua, i);
			for (i = 0; i < nb && st == QAWS_STATUS_OK; i++) st = qaws_clip_result_get_path(&qb[i], ub, i);
			if (st == QAWS_STATUS_OK)
			{
				memset(&d, 0, sizeof(d));
				d.subjects = qa; d.subject_count = na;
				d.clips = qb; d.clip_count = nb;
				d.clip_type = clip_count && clip_type != QAWS_CLIP_NONE ? clip_type : QAWS_CLIP_UNION;
				d.fill_rule = QAWS_FILL_NON_ZERO;
				st = sr_bool(md, d.clip_type, d.fill_rule, d.subjects, d.subject_count, d.clips, d.clip_count, &r->res);
			}
			qaws_internal_free(qa); qaws_internal_free(qb);
		}
		qaws_clip_result_destroy(ua);
		qaws_clip_result_destroy(ub);
		sr_pool_free(&pa);
		sr_pool_free(&pb);
	}
	qaws_internal_free(ps); qaws_internal_free(pc); qaws_internal_free(ks); qaws_internal_free(kc);
	for (im = 0; im < nmade; im++)
		qaws_curve_destroy(made[im]);
	qaws_internal_free(made);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_region_destroy(r);
		return st;
	}
	*out_region = r;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_clip(qaws_surface_region** out_region, qaws_surface const* surface, qaws_surface_path const* subjects,
	qaws_surface_path const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule)
{
	return sr_clip(surface, clip_type, fill_rule, subjects, subject_count, clips, clip_count, NULL, out_region);
}

qaws_status qaws_surface_clip_exact(qaws_surface_region** out_region, qaws_surface const* surface, qaws_surface_path const* subjects,
	qaws_surface_path const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_exact_desc const* exact,
	qaws_clip_type clip_type, qaws_fill_rule fill_rule, qaws_region_boolean_fn boolean, void* boolean_user)
{
	sr_mode md;
	if (!boolean)
		return QAWS_STATUS_INVALID_ARGUMENT;
	md.exact = 1;
	md.boolean = boolean;
	md.user = boolean_user;
	if (exact)
		md.ex = *exact;
	else
	{
		/* the lattice over the domain and a period either side of it, fine
		   enough for the (u, v) images' tolerance */
		qaws_internal_sg_ctx c;
		qaws_status st;
		double ext;
		int e;
		if (!surface)
			return QAWS_STATUS_INVALID_ARGUMENT;
		if ((st = qaws_internal_sg_init(surface, 0, &c)) != QAWS_STATUS_OK)
			return st;
		ext = fabs(c.u0) > fabs(c.u1) ? fabs(c.u0) : fabs(c.u1);
		if (fabs(c.v0) > ext) ext = fabs(c.v0);
		if (fabs(c.v1) > ext) ext = fabs(c.v1);
		ext += (c.pu > c.pv ? c.pu : c.pv) + 0.5 * c.diag;
		qaws_exact_desc_default(&md.ex);
		md.ex.coord_bits = SR_EXACT_BITS;
		md.ex.param_bits = SR_EXACT_PARAM_BITS;
		e = (int)ceil(log2(ext > 0 ? ext : 1));
		md.ex.space_exp2 = e - (int)md.ex.coord_bits;
	}
	return sr_clip(surface, clip_type, fill_rule, subjects, subject_count, clips, clip_count, &md, out_region);
}

qaws_surface const* qaws_surface_region_get_surface(qaws_surface_region const* region)
{
	return region ? region->s : NULL;
}

void qaws_surface_region_destroy(qaws_surface_region* region)
{
	if (!region)
		return;
	qaws_clip_result_destroy(region->res);
	qaws_internal_free(region);
}

unsigned int qaws_surface_region_get_path_count(qaws_surface_region const* region)
{
	return region ? qaws_clip_result_get_path_count(region->res) : 0;
}

qaws_status qaws_surface_region_get_path(qaws_path_2d* out_uv_path, qaws_surface_region const* region, unsigned int index)
{
	if (!region || !out_uv_path)
		return QAWS_STATUS_INVALID_ARGUMENT;
	return qaws_clip_result_get_path(out_uv_path, region->res, index);
}

int qaws_surface_region_is_hole(qaws_surface_region const* region, unsigned int index)
{
	return region ? qaws_clip_result_is_hole(region->res, index) : 0;
}

/* P(u, v): the integral of h along u from u_ref; dim values */
typedef struct sr_job
{
	qaws_surface_region const* r;
	qaws_surface_region_fn fn;
	void* user;
	unsigned int dim;
	double u_ref, panel;
} sr_job;

static qaws_status sr_density(sr_job const* jb, double u, double v, double* out)
{
	qaws_surface_eval_result e;
	double a;
	unsigned int k;
	qaws_status st = qaws_internal_sg_area_element(&a, u, v, &jb->r->ctx);
	if (st != QAWS_STATUS_OK)
		return st;
	if (!jb->fn)
	{
		out[0] = a;
		return QAWS_STATUS_OK;
	}
	{
		qaws_scalar vals[16];
		st = qaws_internal_sg_eval(&e, u, v, QAWS_SURFACE_EVAL_POSITION, &jb->r->ctx);
		if (st != QAWS_STATUS_OK)
			return st;
		jb->fn(jb->user, (qaws_scalar)u, (qaws_scalar)v, e.position, vals);
		for (k = 0; k < jb->dim; k++)
			out[k] = (double)vals[k] * a;
	}
	return QAWS_STATUS_OK;
}

static qaws_status sr_potential(sr_job const* jb, double u, double v, double* out)
{
	double len = u - jb->u_ref, t[16];
	unsigned int m, p, i, k, d = jb->dim;
	for (k = 0; k < d; k++) out[k] = 0;
	if (len == 0)
		return QAWS_STATUS_OK;
	m = (unsigned int)ceil(fabs(len) / jb->panel);
	if (m < 1) m = 1;
	for (p = 0; p < m; p++)
	{
		double a = jb->u_ref + len * p / m, b = jb->u_ref + len * (p + 1) / m;
		for (i = 0; i < 4; i++)
		{
			unsigned int side;
			for (side = 0; side < 2; side++)
			{
				double s = 0.5 * (a + b) + (side ? 0.5 : -0.5) * (b - a) * sr_x8[i];
				qaws_status st = sr_density(jb, s, v, t);
				if (st != QAWS_STATUS_OK)
					return st;
				for (k = 0; k < d; k++)
					out[k] += 0.5 * (b - a) * sr_w8[i] * t[k];
			}
		}
	}
	return QAWS_STATUS_OK;
}

static qaws_status sr_green(sr_job const* jb, double* out)
{
	unsigned int np = qaws_clip_result_get_path_count(jb->r->res), pi, ci, k, d = jb->dim;
	for (k = 0; k < d; k++) out[k] = 0;
	for (pi = 0; pi < np; pi++)
	{
		qaws_path_2d path;
		qaws_status st = qaws_clip_result_get_path(&path, jb->r->res, pi);
		if (st != QAWS_STATUS_OK)
			return st;
		for (ci = 0; ci < path.curve_count; ci++)
		{
			qaws_curve const* c = path.curves[ci];
			qaws_range rg = qaws_curve_get_parameter_range(c);
			unsigned int spans = qaws_curve_get_span_count(c), sp, i, side;
			double t0 = (double)rg.min_value, t1 = (double)rg.max_value;
			if (spans < 1) spans = 1;
			for (sp = 0; sp < 2 * spans; sp++)
			{
				double a = t0 + (t1 - t0) * sp / (2 * spans), b = t0 + (t1 - t0) * (sp + 1) / (2 * spans);
				for (i = 0; i < 4; i++)
					for (side = 0; side < 2; side++)
					{
						double t = 0.5 * (a + b) + (side ? 0.5 : -0.5) * (b - a) * sr_x8[i], P[16];
						qaws_eval_result_2d e;
						st = qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
						if (st != QAWS_STATUS_OK)
							return st;
						st = sr_potential(jb, (double)e.position.x, (double)e.position.y, P);
						if (st != QAWS_STATUS_OK)
							return st;
						for (k = 0; k < d; k++)
							out[k] += 0.5 * (b - a) * sr_w8[i] * P[k] * (double)e.d1.y;
					}
			}
		}
	}
	return QAWS_STATUS_OK;
}

static void sr_job_init(sr_job* jb, qaws_surface_region const* r)
{
	memset(jb, 0, sizeof(*jb));
	jb->r = r;
	jb->dim = 1;
	jb->u_ref = r->ctx.u0;
	jb->panel = (r->ctx.u1 - r->ctx.u0) / 8;
}

qaws_status qaws_surface_region_get_area(qaws_scalar* out_area, qaws_surface_region const* region)
{
	sr_job jb;
	double a;
	qaws_status st;
	if (!region || !out_area)
		return QAWS_STATUS_INVALID_ARGUMENT;
	sr_job_init(&jb, region);
	st = sr_green(&jb, &a);
	*out_area = (qaws_scalar)a;
	return st;
}

qaws_status qaws_surface_region_integrate(qaws_scalar* out_values, qaws_surface_region const* region, unsigned int dim,
	qaws_surface_region_fn fn, void* user)
{
	sr_job jb;
	double v[16];
	unsigned int k;
	qaws_status st;
	if (!region || !fn || !out_values || dim == 0 || dim > 16)
		return QAWS_STATUS_INVALID_ARGUMENT;
	sr_job_init(&jb, region);
	jb.fn = fn; jb.user = user; jb.dim = dim;
	st = sr_green(&jb, v);
	for (k = 0; k < dim; k++)
		out_values[k] = (qaws_scalar)v[k];
	return st;
}

/* a boundary piece along a seam line (a cut, not the region's edge) */
static int sr_on_seam(qaws_internal_sg_ctx const* c, qaws_curve const* cv, double ta, double tb)
{
	unsigned int k, j;
	for (j = 0; j < 2; j++)
	{
		double line = j ? c->v0 : c->u0, per = j ? c->pv : c->pu;
		int all = per > 0;
		for (k = 0; k <= 4 && all; k++)
		{
			qaws_eval_result_2d e;
			double x, t;
			qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(ta + (tb - ta) * k / 4), QAWS_EVAL_FLAG_POSITION);
			x = j ? (double)e.position.y : (double)e.position.x;
			t = fmod(x - line, per);
			if (t < 0) t += per;
			/* the cuts are the cell's lines themselves: within rounding */
#if QAWS_SCALAR_IS_FLOAT
			if (!(t <= 1e-5 * (1 + fabs(line) + per) || per - t <= 1e-5 * (1 + fabs(line) + per)))
#else
			if (!(t <= 1e-12 * (1 + fabs(line) + per) || per - t <= 1e-12 * (1 + fabs(line) + per)))
#endif
				all = 0;
		}
		if (all)
			return 1;
	}
	return 0;
}

qaws_status qaws_surface_region_get_perimeter(qaws_scalar* out_length, qaws_surface_region const* region)
{
	unsigned int np, pi, ci;
	double total = 0;
	if (!region || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	np = qaws_clip_result_get_path_count(region->res);
	for (pi = 0; pi < np; pi++)
	{
		qaws_path_2d path;
		qaws_status st = qaws_clip_result_get_path(&path, region->res, pi);
		if (st != QAWS_STATUS_OK)
			return st;
		for (ci = 0; ci < path.curve_count; ci++)
		{
			qaws_curve const* c = path.curves[ci];
			qaws_range rg = qaws_curve_get_parameter_range(c);
			unsigned int spans = qaws_curve_get_span_count(c), sp, i, side;
			double t0 = (double)rg.min_value, t1 = (double)rg.max_value;
			if (spans < 1) spans = 1;
			for (sp = 0; sp < 2 * spans; sp++)
			{
				double a = t0 + (t1 - t0) * sp / (2 * spans), b = t0 + (t1 - t0) * (sp + 1) / (2 * spans);
				if (sr_on_seam(&region->ctx, c, a, b))
					continue;          /* a cut along a seam, not the region's edge */
				for (i = 0; i < 4; i++)
					for (side = 0; side < 2; side++)
					{
						double t = 0.5 * (a + b) + (side ? 0.5 : -0.5) * (b - a) * sr_x8[i], g[3];
						qaws_eval_result_2d e;
						st = qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
						if (st != QAWS_STATUS_OK)
							return st;
						st = qaws_internal_sg_first_form(g, (double)e.position.x, (double)e.position.y, &region->ctx);
						if (st != QAWS_STATUS_OK)
							return st;
						total += 0.5 * (b - a) * sr_w8[i] * sqrt(g[0] * e.d1.x * e.d1.x + 2 * g[1] * e.d1.x * e.d1.y + g[2] * e.d1.y * e.d1.y);
					}
			}
		}
	}
	*out_length = (qaws_scalar)total;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_region_contains(int* out_inside, qaws_surface_region const* region, qaws_vec2 uv)
{
	unsigned int np, i;
	qaws_path_2d* paths;
	qaws_point_location loc = QAWS_POINT_OUTSIDE;
	qaws_status st = QAWS_STATUS_OK;
	if (!region || !out_inside)
		return QAWS_STATUS_INVALID_ARGUMENT;
	np = qaws_clip_result_get_path_count(region->res);
	*out_inside = 0;
	if (np == 0)
		return QAWS_STATUS_OK;
	paths = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), np));
	if (!paths)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
		st = qaws_clip_result_get_path(&paths[i], region->res, i);
	if (region->ctx.pu > 0)
	{
		double t = fmod((double)uv.x - region->ctx.u0, region->ctx.pu);
		if (t < 0) t += region->ctx.pu;
		uv.x = (qaws_scalar)(region->ctx.u0 + t);
	}
	if (region->ctx.pv > 0)
	{
		double t = fmod((double)uv.y - region->ctx.v0, region->ctx.pv);
		if (t < 0) t += region->ctx.pv;
		uv.y = (qaws_scalar)(region->ctx.v0 + t);
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_region_locate_point_2d(&loc, paths, np, QAWS_FILL_NON_ZERO, uv, (qaws_scalar)region->ctx.tol);
	qaws_internal_free(paths);
	*out_inside = loc == QAWS_POINT_ON ? -1 : (loc == QAWS_POINT_INSIDE ? 1 : 0);
	return st;
}

qaws_status qaws_surface_region_create_trimmed(qaws_surface** out_surface, qaws_surface_region const* region)
{
	unsigned int np, i;
	qaws_trim_loop* loops;
	qaws_surface_trim_desc d;
	qaws_status st = QAWS_STATUS_OK;
	if (!region || !out_surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	np = qaws_clip_result_get_path_count(region->res);
	loops = (qaws_trim_loop*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_trim_loop), (np + 1)));
	if (!loops)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d p;
		st = qaws_clip_result_get_path(&p, region->res, i);
		loops[i].curves = p.curves;
		loops[i].curve_count = p.curve_count;
		loops[i].is_outer = !qaws_clip_result_is_hole(region->res, i);
	}
	if (st == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof(d));
		d.base = region->s;
		d.loops = loops;
		d.loop_count = np;
		st = qaws_surface_create_trimmed(out_surface, &d);
	}
	qaws_internal_free(loops);
	return st;
}

/* ------------------------------------------------------------------------ */
/*  Offsets                                                                 */
/* ------------------------------------------------------------------------ */

/* the curves made for an offset, and the corners already given a circle */
typedef struct sr_tube
{
	qaws_surface const* s;
	qaws_internal_sg_ctx const* c;
	double r, tol;
	sr_pool raw;
	qaws_surface_curve** disks;
	unsigned int nd, capd;
	double* centres;
	unsigned int nc, capc;
	qaws_pg* pg;              /* NULL: none; a chunk per strip and circle */
	unsigned int swept;
} sr_tube;

/* the strip swept by the conormal geodesics of length |sd| on the side of
   sd (> 0 left), counter-clockwise */
static qaws_status sr_strip(sr_tube* tb, qaws_curve const* base, double sd)
{
	sr_pool* pl = &tb->raw;
	qaws_curve *off = NULL, *r0 = NULL, *r1 = NULL, *x = NULL, *y = NULL;
	qaws_curve const* loop[4];
	qaws_status st;
	if (tb->pg && qaws_pg_chunk(tb->pg, ++tb->swept))
		return QAWS_STATUS_CANCELLED;
	st = qaws_internal_sg_offset(&off, &r0, &r1, base, sd, tb->c);
	if (st != QAWS_STATUS_OK)
		return st;
	if ((st = sr_keep(pl, off)) != QAWS_STATUS_OK) { qaws_curve_destroy(r0); qaws_curve_destroy(r1); return st; }
	if ((st = sr_keep(pl, r0)) != QAWS_STATUS_OK) { qaws_curve_destroy(r1); return st; }
	if ((st = sr_keep(pl, r1)) != QAWS_STATUS_OK) return st;
	if (sd > 0)
	{
		/* along the base, out to the offset's end, back along it, in */
		if ((st = qaws_curve_reverse(&x, off)) != QAWS_STATUS_OK || (st = sr_keep(pl, x)) != QAWS_STATUS_OK) return st;
		if ((st = qaws_curve_reverse(&y, r0)) != QAWS_STATUS_OK || (st = sr_keep(pl, y)) != QAWS_STATUS_OK) return st;
		loop[0] = base; loop[1] = r1; loop[2] = x; loop[3] = y;
	}
	else
	{
		/* along the offset, in to the base's end, back along it, out */
		if ((st = qaws_curve_reverse(&x, r1)) != QAWS_STATUS_OK || (st = sr_keep(pl, x)) != QAWS_STATUS_OK) return st;
		if ((st = qaws_curve_reverse(&y, base)) != QAWS_STATUS_OK || (st = sr_keep(pl, y)) != QAWS_STATUS_OK) return st;
		loop[0] = off; loop[1] = x; loop[2] = y; loop[3] = r0;
	}
	return sr_add_path(pl, loop, 4);
}

/* a geodesic circle of radius r about the point (once per point: wrapped
   into the period and compared within the tolerance) */
static qaws_status sr_disk(sr_tube* tb, qaws_vec2 p)
{
	qaws_surface_curve* d = NULL;
	qaws_curve const* one[1];
	double u = (double)p.x, v = (double)p.y;
	unsigned int i;
	qaws_status st;
	if (tb->c->pu > 0) { u = fmod(u - tb->c->u0, tb->c->pu); if (u < 0) u += tb->c->pu; }
	if (tb->c->pv > 0) { v = fmod(v - tb->c->v0, tb->c->pv); if (v < 0) v += tb->c->pv; }
	for (i = 0; i < tb->nc; i++)
	{
		double du = fabs(tb->centres[2 * i] - u), dv = fabs(tb->centres[2 * i + 1] - v);
		if (tb->c->pu > 0 && du > 0.5 * tb->c->pu) du = tb->c->pu - du;
		if (tb->c->pv > 0 && dv > 0.5 * tb->c->pv) dv = tb->c->pv - dv;
		if (du <= tb->c->tol && dv <= tb->c->tol)
			return QAWS_STATUS_OK;
	}
	if (!sr_grow((void**)&tb->centres, &tb->capc, qaws_internal_mul2(2, (size_t)tb->nc + 1), sizeof(double)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	tb->centres[2 * tb->nc] = u; tb->centres[2 * tb->nc + 1] = v; tb->nc++;
	if (tb->pg && qaws_pg_chunk(tb->pg, ++tb->swept))
		return QAWS_STATUS_CANCELLED;
	st = qaws_surface_curve_create_geodesic_arc(&d, tb->s, p, (qaws_scalar)tb->r, 0, (qaws_scalar)(2 * 3.14159265358979323846), (qaws_scalar)tb->tol);
	if (st != QAWS_STATUS_OK)
		return st;
	if (!sr_grow((void**)&tb->disks, &tb->capd, (size_t)tb->nd + 1, sizeof(qaws_surface_curve*)))
	{
		qaws_surface_curve_destroy(d);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	tb->disks[tb->nd++] = d;
	one[0] = qaws_surface_curve_get_uv(d);
	return sr_add_path(&tb->raw, one, 1);
}

/* a piece of no length on the surface (along a pole) */
static int sr_on_pole(qaws_internal_sg_ctx const* c, qaws_curve const* cv, double ta, double tb)
{
	unsigned int k;
	for (k = 1; k <= 3; k++)
	{
		qaws_eval_result_2d e;
		double g[3], d2;
		qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(ta + (tb - ta) * k / 4), QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		if (qaws_internal_sg_first_form(g, (double)e.position.x, (double)e.position.y, c) != QAWS_STATUS_OK)
			return 0;
		d2 = (double)e.d1.x * e.d1.x + (double)e.d1.y * e.d1.y;
		if (!(g[0] * e.d1.x * e.d1.x + 2 * g[1] * e.d1.x * e.d1.y + g[2] * e.d1.y * e.d1.y <= 1e-16 * (g[0] + g[2]) * d2))
			return 0;
	}
	return 1;
}

/* a corner at t: the tangents' directions just before and after it apart */
static int sr_kink(qaws_curve const* cv, double t, qaws_range rg)
{
#if QAWS_SCALAR_IS_FLOAT
	double const eps = 1e-4, ang = 1e-2;
#else
	double const eps = 1e-9, ang = 1e-5;
#endif
	double h = eps * ((double)rg.max_value - rg.min_value), la, lb, cr, dt;
	qaws_eval_result_2d a, b;
	qaws_curve_evaluate_2d(&a, cv, (qaws_scalar)(t - h), QAWS_EVAL_FLAG_D1);
	qaws_curve_evaluate_2d(&b, cv, (qaws_scalar)(t + h), QAWS_EVAL_FLAG_D1);
	la = hypot((double)a.d1.x, (double)a.d1.y);
	lb = hypot((double)b.d1.x, (double)b.d1.y);
	if (!(la > 0) || !(lb > 0))
		return 1;
	cr = ((double)a.d1.x * b.d1.y - (double)a.d1.y * b.d1.x) / (la * lb);
	dt = ((double)a.d1.x * b.d1.x + (double)a.d1.y * b.d1.y) / (la * lb);
	return atan2(fabs(cr), dt) > ang;
}

/* a piece [lo, hi]'s end: its point, and its tangent from inside the piece
   (at a knot the curve's own derivative is the next piece's) */
static void sr_piece_end(qaws_curve const* cv, double lo, double hi, qaws_eval_result_2d* r)
{
	qaws_eval_result_2d d;
#if QAWS_SCALAR_IS_FLOAT
	double const eps = 1e-4;
#else
	double const eps = 1e-9;
#endif
	qaws_curve_evaluate_2d(r, cv, (qaws_scalar)hi, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	qaws_curve_evaluate_2d(&d, cv, (qaws_scalar)(hi - eps * (hi - lo)), QAWS_EVAL_FLAG_D1);
	r->d1 = d.d1;
}

/* the knot span of a B-spline at t (0 for other curves): the distinct interior knots up to t */
static unsigned int sr_span(qaws_curve const* cv, double t)
{
	qaws_scalar probe[2], *kn;
	unsigned int nk = 0, i, span = 0, deg;
	qaws_curve_kind kind = qaws_curve_get_kind(cv);
	if (kind != QAWS_CURVE_KIND_BSPLINE && kind != QAWS_CURVE_KIND_NURBS)
		return 0;
	deg = qaws_curve_get_degree(cv);
	qaws_bspline_get_knots(probe, &nk, cv, 0);
	kn = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), nk + 1));
	if (!kn)
		return 0;
	if (qaws_bspline_get_knots(kn, &nk, cv, nk) == QAWS_STATUS_OK)
		for (i = deg + 1; i + 1 + deg < nk; i++)
			if ((double)kn[i] > (double)kn[i - 1] && (double)kn[i] <= t)
				span++;
	qaws_internal_free(kn);
	return span;
}

/* the parameters splitting the curve into smooth pieces: its ends and the
   knots of a B-spline where it turns a corner (malloc'ed) */
static qaws_status sr_breaks(qaws_curve const* cv, double** out, unsigned int* out_n)
{
	qaws_range rg = qaws_curve_get_parameter_range(cv);
	qaws_curve_kind kind = qaws_curve_get_kind(cv);
	double* br = NULL;
	unsigned int nb = 0, i;
	*out = NULL;
	*out_n = 0;
	br = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), 2));
	if (!br)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	br[nb++] = (double)rg.min_value;
	if (kind == QAWS_CURVE_KIND_BSPLINE || kind == QAWS_CURVE_KIND_NURBS)
	{
		unsigned int nk = 0, deg = qaws_curve_get_degree(cv);
		qaws_scalar probe[2];
		qaws_bspline_get_knots(probe, &nk, cv, 0);
		if (nk > 0)
		{
			qaws_scalar* kn = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), nk));
			double* nbr = (double*)qaws_internal_realloc(br, qaws_internal_mul2(sizeof(double), (nk + 2)));
			if (!kn || !nbr)
			{
				qaws_internal_free(kn); qaws_internal_free(nbr ? nbr : br);
				return QAWS_STATUS_ALLOCATION_FAILURE;
			}
			br = nbr;
			if (qaws_bspline_get_knots(kn, &nk, cv, nk) == QAWS_STATUS_OK)
				for (i = 0; i < nk;)
				{
					unsigned int m = 1;
					while (i + m < nk && kn[i + m] == kn[i]) m++;
					if (m >= deg && (double)kn[i] > br[nb - 1] && (double)kn[i] < (double)rg.max_value && sr_kink(cv, (double)kn[i], rg))
						br[nb++] = (double)kn[i];
					i += m;
				}
			qaws_internal_free(kn);
		}
	}
	br[nb++] = (double)rg.max_value;
	*out = br;
	*out_n = nb;
	return QAWS_STATUS_OK;
}

/* the curve in smooth pieces (sr_breaks), less its cuts along seams and
   poles: each piece's strips on the sides asked (bit 1 left, bit 2
   right), circles at its ends */
static qaws_status sr_tube_curve(sr_tube* tb, qaws_curve const* cv, int sides, int disks)
{
	double* br = NULL;
	unsigned int nb = 0, i;
	qaws_status st = sr_breaks(cv, &br, &nb);
	if (st != QAWS_STATUS_OK)
		return st;
	for (i = 0; i + 1 < nb && st == QAWS_STATUS_OK; i++)
	{
		double ta = br[i], tb2 = br[i + 1];
		qaws_curve* piece = NULL;
		qaws_curve const* base = cv;
		qaws_eval_result_2d e0, e1;
		if (!(tb2 > ta) || sr_on_seam(tb->c, cv, ta, tb2) || sr_on_pole(tb->c, cv, ta, tb2))
			continue;
		if (nb > 2)
		{
			if ((st = qaws_curve_extract(&piece, cv, (qaws_scalar)ta, (qaws_scalar)tb2)) != QAWS_STATUS_OK || (st = sr_keep(&tb->raw, piece)) != QAWS_STATUS_OK)
				break;
			base = piece;
		}
		if (sides & 1) st = sr_strip(tb, base, tb->r);
		if (st == QAWS_STATUS_OK && (sides & 2)) st = sr_strip(tb, base, -tb->r);
		if (st == QAWS_STATUS_OK && disks)
		{
			qaws_range pr = qaws_curve_get_parameter_range(base);
			qaws_curve_evaluate_2d(&e0, base, pr.min_value, QAWS_EVAL_FLAG_POSITION);
			qaws_curve_evaluate_2d(&e1, base, pr.max_value, QAWS_EVAL_FLAG_POSITION);
			st = sr_disk(tb, e0.position);
			if (st == QAWS_STATUS_OK) st = sr_disk(tb, e1.position);
		}
	}
	qaws_internal_free(br);
	return st;
}

/* the circles a region's corners need: where its boundary's smooth pieces
   meet turning left (convex, inside on the left) when it grows, right
   (reflex) when it shrinks; none at smooth joins. A piece ending at a cut
   along a seam goes on from the piece leaving the same point on the
   seam's other side (another loop, maybe): matched there by the point
   modulo the periods. */
typedef struct sr_end
{
	double p[2], d[2];          /* the point and the tangent there */
} sr_end;

static double sr_turn(qaws_internal_sg_ctx const* c, double const* at, double const* din, double const* dout, int* ok)
{
	double aa = 0, ab = 0;
	*ok = qaws_internal_sg_angle(&aa, din, at[0], at[1], c) == QAWS_STATUS_OK &&
		qaws_internal_sg_angle(&ab, dout, at[0], at[1], c) == QAWS_STATUS_OK;
	return remainder(ab - aa, 2 * 3.14159265358979323846);
}

static qaws_status sr_corner_disks(sr_tube* tb, qaws_clip_result const* res, int grow)
{
	typedef struct sr_piece { qaws_curve const* cv; double lo, hi; } sr_piece;
	sr_piece* seq = NULL;
	sr_end *arr = NULL, *dep = NULL;
	unsigned int ns, cap = 0, na = 0, capa = 0, nd = 0, capd = 0, i, j, k, np = qaws_clip_result_get_path_count(res);
	qaws_status st = QAWS_STATUS_OK;
	qaws_internal_sg_ctx const* c = tb->c;
#if QAWS_SCALAR_IS_FLOAT
	double const turn_min = 1e-3, same = 1e-5;
#else
	double const turn_min = 1e-6, same = 1e-9;
#endif
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d p;
		if ((st = qaws_clip_result_get_path(&p, res, i)) != QAWS_STATUS_OK)
			break;
		/* the loop's pieces in order, a cut as cv NULL */
		ns = 0;
		for (j = 0; j < p.curve_count && st == QAWS_STATUS_OK; j++)
		{
			qaws_curve const* cv = p.curves[j];
			double* br = NULL;
			unsigned int nb = 0;
			if ((st = sr_breaks(cv, &br, &nb)) != QAWS_STATUS_OK)
				break;
			for (k = 0; k + 1 < nb; k++)
			{
				if (!(br[k + 1] > br[k]))
					continue;
				if (!sr_grow((void**)&seq, &cap, (size_t)ns + 1, sizeof(sr_piece)))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				seq[ns].cv = sr_on_seam(c, cv, br[k], br[k + 1]) || sr_on_pole(c, cv, br[k], br[k + 1]) ? NULL : cv;
				seq[ns].lo = br[k]; seq[ns].hi = br[k + 1];
				ns++;
			}
			qaws_internal_free(br);
		}
		for (j = 0; j < ns && st == QAWS_STATUS_OK; j++)
		{
			sr_piece const* cur = &seq[j];
			sr_piece const* prev = &seq[(j + ns - 1) % ns];
			sr_piece const* next = &seq[(j + 1) % ns];
			qaws_eval_result_2d a, b;
			if (!cur->cv)
				continue;
			qaws_curve_evaluate_2d(&b, cur->cv, (qaws_scalar)cur->lo, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
			if (!prev->cv)
			{
				/* leaving a cut: a departure to match */
				if (!sr_grow((void**)&dep, &capd, (size_t)nd + 1, sizeof(sr_end))) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
				dep[nd].p[0] = b.position.x; dep[nd].p[1] = b.position.y; dep[nd].d[0] = b.d1.x; dep[nd].d[1] = b.d1.y;
				nd++;
			}
			else
			{
				double da[2], db[2], at[2], turn;
				int ok;
				sr_piece_end(prev->cv, prev->lo, prev->hi, &a);
				da[0] = a.d1.x; da[1] = a.d1.y; db[0] = b.d1.x; db[1] = b.d1.y;
				at[0] = b.position.x; at[1] = b.position.y;
				turn = sr_turn(c, at, da, db, &ok);
				if (!ok || (grow && turn > turn_min) || (!grow && turn < -turn_min))
					st = sr_disk(tb, b.position);
			}
			if (st == QAWS_STATUS_OK && !next->cv)
			{
				/* arriving at a cut: an arrival to match */
				sr_piece_end(cur->cv, cur->lo, cur->hi, &a);
				if (!sr_grow((void**)&arr, &capa, (size_t)na + 1, sizeof(sr_end))) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
				arr[na].p[0] = a.position.x; arr[na].p[1] = a.position.y; arr[na].d[0] = a.d1.x; arr[na].d[1] = a.d1.y;
				na++;
			}
		}
	}
	/* the arrivals at cuts, each with the departure from its point */
	for (i = 0; i < na && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < nd; j++)
		{
			double du = arr[i].p[0] - dep[j].p[0], dv = arr[i].p[1] - dep[j].p[1], turn;
			int ok;
			if (c->pu > 0) du -= c->pu * floor(du / c->pu + 0.5);
			if (c->pv > 0) dv -= c->pv * floor(dv / c->pv + 0.5);
			if (fabs(du) > same * (c->u1 - c->u0) || fabs(dv) > same * (c->v1 - c->v0))
				continue;
			turn = sr_turn(c, dep[j].p, arr[i].d, dep[j].d, &ok);
			if (!ok || (grow && turn > turn_min) || (!grow && turn < -turn_min))
			{
				qaws_vec2 q;
				q.x = (qaws_scalar)dep[j].p[0]; q.y = (qaws_scalar)dep[j].p[1];
				st = sr_disk(tb, q);
			}
			break;
		}
	qaws_internal_free(seq); qaws_internal_free(arr); qaws_internal_free(dep);
	return st;
}

qaws_status qaws_surface_offset(qaws_surface_region** out_region, qaws_surface const* surface,
	qaws_surface_path const* paths, unsigned int path_count, qaws_fill_rule fill_rule, qaws_scalar distance,
	qaws_scalar tolerance, qaws_progress const* progress)
{
	static char const* const names[4] = { "region", "tube", "union", "result" };
	qaws_pg pg;
	double d = (double)distance, r = fabs(d);
	qaws_surface_region *R = NULL, *out = NULL;
	qaws_surface_path* closed = NULL;
	unsigned int nc = 0, i, k;
	sr_tube tb;
	sr_pool cut;
	qaws_clip_result* T = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!surface || !out_region || (!paths && path_count) || !(r == r))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	memset(&tb, 0, sizeof(tb));
	memset(&cut, 0, sizeof(cut));
	qaws_pg_init(&pg, progress, names, 4);
	tb.pg = &pg;
	/* shortcut: the region, the union and the result (Booleans) poll only at their stages' starts, poll inside if many
	   paths cancel late */
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	closed = (qaws_surface_path*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_path), (path_count + 1)));
	out = (qaws_surface_region*)qaws_internal_zalloc(1, sizeof(*out));
	if (!closed || !out)
	{
		qaws_internal_free(closed); qaws_internal_free(out);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	out->s = surface;
	st = qaws_internal_sg_init(surface, (double)tolerance, &out->ctx);
	tb.s = surface; tb.c = &out->ctx; tb.r = r; tb.tol = (double)tolerance;
	for (i = 0; i < path_count && st == QAWS_STATUS_OK; i++)
	{
		for (k = 0; k < paths[i].curve_count; k++)
			if (!paths[i].curves[k] || qaws_surface_curve_get_surface(paths[i].curves[k]) != surface)
				st = QAWS_STATUS_INVALID_ARGUMENT;
		if (paths[i].closed && paths[i].curve_count)
			closed[nc++] = paths[i];
	}
	/* the region the closed paths bound */
	if (st == QAWS_STATUS_OK && nc)
		st = qaws_surface_clip(&R, surface, closed, NULL, nc, 0, QAWS_CLIP_NONE, fill_rule);
	/* the tube: its boundary (inside on the left of its loops) swept along
	   the conormal geodesics on the side the offset moves to, circles round
	   the corners; open paths on both sides, circles at every vertex */
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, 0))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK && r > 0)
	{
		unsigned int np = R ? qaws_clip_result_get_path_count(R->res) : 0;
		for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
		{
			qaws_path_2d p;
			if ((st = qaws_clip_result_get_path(&p, R->res, i)) != QAWS_STATUS_OK)
				break;
			for (k = 0; k < p.curve_count && st == QAWS_STATUS_OK; k++)
				st = sr_tube_curve(&tb, p.curves[k], d > 0 ? 2 : 1, 0);
		}
		if (st == QAWS_STATUS_OK && R)
			st = sr_corner_disks(&tb, R->res, d > 0);
		for (i = 0; i < path_count && st == QAWS_STATUS_OK; i++)
			if (!paths[i].closed)
				for (k = 0; k < paths[i].curve_count && st == QAWS_STATUS_OK; k++)
					st = sr_tube_curve(&tb, qaws_surface_curve_get_uv(paths[i].curves[k]), 3, 1);
	}
	sr_fix_views(&tb.raw);
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 2, 0))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK && tb.raw.np)
	{
		/* in one period on closed surfaces, then united */
		if (out->ctx.pu > 0 || out->ctx.pv > 0)
		{
			st = sr_period(&out->ctx, tb.raw.paths, tb.raw.np, &cut, NULL);
			sr_fix_views(&cut);
			if (st == QAWS_STATUS_OK)
				st = qaws_clip_boolean(&T, cut.paths, NULL, cut.np, 0, QAWS_CLIP_UNION, QAWS_FILL_NON_ZERO);
		}
		else
			st = qaws_clip_boolean(&T, tb.raw.paths, NULL, tb.raw.np, 0, QAWS_CLIP_UNION, QAWS_FILL_NON_ZERO);
	}
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 3, 0))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK)
	{
		/* the region with the tube (grown) or less it (shrunk) */
		unsigned int na = R ? qaws_clip_result_get_path_count(R->res) : 0, nb = T ? qaws_clip_result_get_path_count(T) : 0;
		qaws_path_2d* qa = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (na + 1)));
		qaws_path_2d* qb = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (nb + 1)));
		if (!qa || !qb)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < na && st == QAWS_STATUS_OK; i++) st = qaws_clip_result_get_path(&qa[i], R->res, i);
		for (i = 0; i < nb && st == QAWS_STATUS_OK; i++) st = qaws_clip_result_get_path(&qb[i], T, i);
		if (st == QAWS_STATUS_OK)
			st = qaws_clip_boolean(&out->res, qa, qb, na, nb, d < 0 && na ? QAWS_CLIP_DIFFERENCE : QAWS_CLIP_UNION, QAWS_FILL_NON_ZERO);
		qaws_internal_free(qa); qaws_internal_free(qb);
	}
	qaws_clip_result_destroy(T);
	sr_pool_free(&tb.raw);
	sr_pool_free(&cut);
	for (i = 0; i < tb.nd; i++) qaws_surface_curve_destroy(tb.disks[i]);
	qaws_internal_free(tb.disks);
	qaws_internal_free(tb.centres);
	qaws_surface_region_destroy(R);
	qaws_internal_free(closed);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_region_destroy(out);
		return st;
	}
	qaws_pg_end(&pg);
	*out_region = out;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Sampling and meshing                                                    */
/* ------------------------------------------------------------------------ */

/* the region's loops in (u, v) (views into its result) */
static qaws_status sr_loops(qaws_surface_region const* r, qaws_path_2d** out, unsigned int* n)
{
	unsigned int np = qaws_clip_result_get_path_count(r->res), i;
	qaws_status st = QAWS_STATUS_OK;
	*out = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (np + 1)));
	*n = np;
	if (!*out)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
		st = qaws_clip_result_get_path(&(*out)[i], r->res, i);
	return st;
}

/* the sampler's density: the area element, times the caller's */
typedef struct sr_dens
{
	qaws_internal_sg_ctx const* c;
	qaws_scalar (*f)(void*, qaws_scalar, qaws_scalar);
	void* user;
} sr_dens;

static qaws_scalar sr_area_density(void* user, qaws_scalar u, qaws_scalar v)
{
	sr_dens const* d = (sr_dens const*)user;
	double a = 0;
	if (qaws_internal_sg_area_element(&a, (double)u, (double)v, d->c) != QAWS_STATUS_OK)
		return 0;
	if (d->f)
		a *= (double)d->f(d->user, u, v);
	return (qaws_scalar)(a > 0 ? a : 0);
}

/* sample elimination (Yuksel 2015) in space: of the m candidates the n
   kept, each removal the candidate most crowded by its neighbours within
   2 r_max, r_max the densest packing's radius for n points over the area */
typedef struct sr_cell_key
{
	long long x, y, z;
	unsigned int i;
} sr_cell_key;

static int sr_key_cmp(void const* a, void const* b)
{
	sr_cell_key const* p = (sr_cell_key const*)a;
	sr_cell_key const* q = (sr_cell_key const*)b;
	if (p->x != q->x) return p->x < q->x ? -1 : 1;
	if (p->y != q->y) return p->y < q->y ? -1 : 1;
	if (p->z != q->z) return p->z < q->z ? -1 : 1;
	return 0;
}

static void sr_heap_down(unsigned int* heap, unsigned int* pos, double const* w, unsigned int n, unsigned int i)
{
	for (;;)
	{
		unsigned int l = 2 * i + 1, r = l + 1, m = i, t;
		if (l < n && w[heap[l]] > w[heap[m]]) m = l;
		if (r < n && w[heap[r]] > w[heap[m]]) m = r;
		if (m == i)
			return;
		t = heap[i]; heap[i] = heap[m]; heap[m] = t;
		pos[heap[i]] = i; pos[heap[m]] = m;
		i = m;
	}
}

static qaws_status sr_eliminate(qaws_vec3 const* p, unsigned int m, unsigned int n, double area, unsigned char* keep, qaws_pg* pg)
{
	double rmax = sqrt(area / (2 * sqrt(3.0) * (n ? n : 1))), rr = 2 * rmax;
	sr_cell_key* keys = (sr_cell_key*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sr_cell_key), (m + 1)));
	unsigned int *start = NULL, *nbr = NULL, *heap = NULL, *pos = NULL, nn = 0, cap = 0, i, left;
	double *w = NULL, *wd = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!keys)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < m; i++)
	{
		keys[i].x = (long long)floor((double)p[i].x / rr);
		keys[i].y = (long long)floor((double)p[i].y / rr);
		keys[i].z = (long long)floor((double)p[i].z / rr);
		keys[i].i = i;
		keep[i] = 1;
	}
	qsort(keys, m, sizeof(sr_cell_key), sr_key_cmp);
	/* the neighbour lists, as one array with starts */
	start = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (m + 1)));
	w = (double*)qaws_internal_zalloc(m + 1, sizeof(double));
	if (!start || !w)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	{
		unsigned int* order = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (m + 1)));
		if (!order) st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < m && st == QAWS_STATUS_OK; i++) order[keys[i].i] = i;
		for (i = 0; i < m && st == QAWS_STATUS_OK; i++)
		{
			sr_cell_key const* ki = &keys[order[i]];
			int dx, dy, dz;
			if (QAWS_PG_STEP(pg, i / 2))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			start[i] = nn;
			for (dx = -1; dx <= 1; dx++)
				for (dy = -1; dy <= 1; dy++)
					for (dz = -1; dz <= 1; dz++)
					{
						sr_cell_key probe;
						unsigned int lo = 0, hi = m;
						probe.x = ki->x + dx; probe.y = ki->y + dy; probe.z = ki->z + dz;
						/* the first key not below the cell */
						while (lo < hi)
						{
							unsigned int mid = lo + (hi - lo) / 2;
							if (sr_key_cmp(&keys[mid], &probe) < 0) lo = mid + 1; else hi = mid;
						}
						for (; lo < m && sr_key_cmp(&keys[lo], &probe) == 0; lo++)
						{
							unsigned int j = keys[lo].i;
							double d;
							if (j == i)
								continue;
							d = sqrt(((double)p[i].x - p[j].x) * ((double)p[i].x - p[j].x) + ((double)p[i].y - p[j].y) * ((double)p[i].y - p[j].y) +
								((double)p[i].z - p[j].z) * ((double)p[i].z - p[j].z));
							if (d >= rr)
								continue;
							if (!sr_grow((void**)&nbr, &cap, (size_t)nn + 1, sizeof(unsigned int)))
							{
								st = QAWS_STATUS_ALLOCATION_FAILURE;
								break;
							}
							nbr[nn++] = j;
						}
					}
		}
		start[m] = nn;
		qaws_internal_free(order);
	}
	qaws_internal_free(keys);
	/* the weights: sum over the neighbours of (1 - d / 2 r_max)^8 */
	if (st == QAWS_STATUS_OK)
	{
		wd = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (nn + 1)));
		heap = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (m + 1)));
		pos = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (m + 1)));
		if (!wd || !heap || !pos)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < m && st == QAWS_STATUS_OK; i++)
	{
		unsigned int k;
		for (k = start[i]; k < start[i + 1]; k++)
		{
			unsigned int j = nbr[k];
			double d = sqrt(((double)p[i].x - p[j].x) * ((double)p[i].x - p[j].x) + ((double)p[i].y - p[j].y) * ((double)p[i].y - p[j].y) +
				((double)p[i].z - p[j].z) * ((double)p[i].z - p[j].z));
			wd[k] = pow(1 - d / rr, 8);
			w[i] += wd[k];
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		for (i = 0; i < m; i++) { heap[i] = i; pos[i] = i; }
		for (i = m / 2 + 1; i-- > 0;) sr_heap_down(heap, pos, w, m, i);
		left = m;
		while (left > n)
		{
			unsigned int top = heap[0], k;
			if (QAWS_PG_STEP(pg, m / 2 + (unsigned long long)(m - left) * (m - m / 2) / (m - n)))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			keep[top] = 0;
			left--;
			heap[0] = heap[left];
			pos[heap[0]] = 0;
			sr_heap_down(heap, pos, w, left, 0);
			/* its neighbours less crowded: their weights fall, they sift down */
			for (k = start[top]; k < start[top + 1]; k++)
			{
				unsigned int j = nbr[k];
				if (!keep[j])
					continue;
				w[j] -= wd[k];
				sr_heap_down(heap, pos, w, left, pos[j]);
			}
		}
	}
	qaws_internal_free(start); qaws_internal_free(nbr); qaws_internal_free(w); qaws_internal_free(wd); qaws_internal_free(heap); qaws_internal_free(pos);
	return st;
}

qaws_status qaws_surface_region_sample(qaws_vec2* out_uv, qaws_vec3* out_points,
	qaws_surface_region const* region, unsigned int count, qaws_surface_sample_desc const* desc)
{
	static char const* const stages[4] = { "prepare", "draw", "eliminate", "evaluate" };
	unsigned int kind = desc ? desc->kind : QAWS_REGION_SAMPLE_RANDOM, np = 0, i;
	unsigned long long seed = desc ? desc->seed : 0;
	qaws_pg pg;
	qaws_progress inner;
	qaws_path_2d* loops = NULL;
	qaws_region_sampler_desc sd;
	qaws_region_sampler* sm = NULL;
	qaws_vec2* uv = NULL;
	sr_dens dens;
	qaws_status st;
	if (!region || (count && !out_uv && !out_points))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (count == 0)
		return QAWS_STATUS_OK;
	if ((kind & QAWS_REGION_SAMPLE_BOX) || (kind == QAWS_REGION_SAMPLE_BLUE_NOISE && desc && desc->density))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if ((st = sr_loops(region, &loops, &np)) != QAWS_STATUS_OK || np == 0)
	{
		qaws_internal_free(loops);
		return st != QAWS_STATUS_OK ? st : QAWS_STATUS_INVALID_ARGUMENT;
	}
	/* the inner sampler calls get the cancel only: their stages are not this call's */
	qaws_pg_init(&pg, desc ? &desc->progress : NULL, stages, 4);
	memset(&inner, 0, sizeof inner);
	if (pg.p)
		inner.cancel = pg.p->cancel, inner.user_data = pg.p->user_data;
	if (qaws_pg_stage(&pg, 0, 1))
	{
		qaws_internal_free(loops);
		return QAWS_STATUS_CANCELLED;
	}
	dens.c = &region->ctx;
	dens.f = desc ? desc->density : NULL;
	dens.user = desc ? desc->density_user : NULL;
	memset(&sd, 0, sizeof(sd));
	sd.paths = loops; sd.path_count = np; sd.fill_rule = QAWS_FILL_NON_ZERO;
	sd.density = sr_area_density; sd.density_user = &dens;
	sd.progress = inner;
	st = qaws_region_sampler_create(&sm, &sd);
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, kind == QAWS_REGION_SAMPLE_BLUE_NOISE ? 5ull * count : count))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK)
	{
		if (kind == QAWS_REGION_SAMPLE_BLUE_NOISE)
		{
			/* five candidates a point, uniform in area, thinned in space */
			unsigned int m = 5 * count, k = 0;
			qaws_vec2* cu = (qaws_vec2*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec2), m));
			qaws_vec3* cp = (qaws_vec3*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec3), m));
			unsigned char* keep = (unsigned char*)qaws_internal_malloc(m);
			uv = (qaws_vec2*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec2), count));
			if (count > 0xFFFFFFFFu / 5)   /* m = 5 count counts in unsigned int */
				st = QAWS_STATUS_INVALID_ARGUMENT;
			else if (!cu || !cp || !keep || !uv)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			if (st == QAWS_STATUS_OK)
				st = qaws_region_sampler_generate(cu, sm, m, QAWS_REGION_SAMPLE_RANDOM, seed, &inner);
			for (i = 0; i < m && st == QAWS_STATUS_OK; i++)
			{
				qaws_surface_eval_result e;
				if (QAWS_PG_STEP(&pg, i))
				{
					st = QAWS_STATUS_CANCELLED;
					break;
				}
				st = qaws_internal_sg_eval(&e, (double)cu[i].x, (double)cu[i].y, QAWS_SURFACE_EVAL_POSITION, &region->ctx);
				cp[i] = e.position;
			}
			if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 2, m))
				st = QAWS_STATUS_CANCELLED;
			if (st == QAWS_STATUS_OK)
				st = sr_eliminate(cp, m, count, (double)qaws_region_sampler_get_mass(sm), keep, &pg);
			for (i = 0; i < m && st == QAWS_STATUS_OK; i++)
				if (keep[i] && k < count)
					uv[k++] = cu[i];
			qaws_internal_free(cu); qaws_internal_free(cp); qaws_internal_free(keep);
		}
		else
		{
			uv = (qaws_vec2*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec2), count));
			if (!uv)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
				st = qaws_region_sampler_generate(uv, sm, count, kind, seed, &inner);
		}
	}
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 3, count))
		st = QAWS_STATUS_CANCELLED;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		if (QAWS_PG_STEP(&pg, i))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		if (out_uv)
			out_uv[i] = uv[i];
		if (out_points)
		{
			qaws_surface_eval_result e;
			st = qaws_internal_sg_eval(&e, (double)uv[i].x, (double)uv[i].y, QAWS_SURFACE_EVAL_POSITION, &region->ctx);
			out_points[i] = e.position;
		}
	}
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	qaws_internal_free(uv);
	qaws_region_sampler_destroy(sm);
	qaws_internal_free(loops);
	return st;
}

/* the mesh's size field: the surface length L in (u, v) along the metric's
   stretchiest direction */
typedef struct sr_size
{
	qaws_internal_sg_ctx const* c;
	double L;
} sr_size;

static double sr_stretch(qaws_internal_sg_ctx const* c, double u, double v)
{
	double g[3];
	if (qaws_internal_sg_first_form(g, u, v, c) != QAWS_STATUS_OK)
		return 0;
	return sqrt(0.5 * (g[0] + g[2] + sqrt((g[0] - g[2]) * (g[0] - g[2]) + 4 * g[1] * g[1])));
}

static qaws_scalar sr_size_fn(void* user, qaws_vec2 p)
{
	sr_size const* s = (sr_size const*)user;
	double k = sr_stretch(s->c, (double)p.x, (double)p.y);
	return (qaws_scalar)(k > 0 ? s->L / k : s->L);
}

qaws_status qaws_surface_region_triangulate(struct qaws_mesh_2d** out_mesh, qaws_surface_region const* region,
	qaws_surface_mesh_desc const* desc)
{
	qaws_path_2d* loops = NULL;
	unsigned int np = 0, i, j;
	qaws_triangulate_desc td;
	qaws_vec2 lo, hi;
	sr_size sz;
	double L = desc ? (double)desc->edge_length : 0, tol = desc ? (double)desc->tolerance : 0, kmax = 0;
	qaws_status st;
	if (!region || !out_mesh)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_mesh = NULL;
	if ((st = sr_loops(region, &loops, &np)) != QAWS_STATUS_OK || np == 0)
	{
		qaws_internal_free(loops);
		return st != QAWS_STATUS_OK ? st : QAWS_STATUS_INVALID_ARGUMENT;
	}
	if (!(L > 0))
	{
		qaws_scalar a = 0;
		qaws_surface_region_get_area(&a, region);
		L = sqrt((double)a) / 30;
	}
	if (!(tol > 0))
		tol = L / 100;
	/* the boundary tolerance in (u, v): at the stretchiest point of the box */
	{
		qaws_vec2 a, b;
		lo.x = lo.y = (qaws_scalar)1e30; hi.x = hi.y = (qaws_scalar)-1e30;
		for (i = 0; i < np; i++)
			if (qaws_path_compute_bounds_2d(&a, &b, &loops[i]) == QAWS_STATUS_OK)
			{
				if (a.x < lo.x) lo.x = a.x;
				if (a.y < lo.y) lo.y = a.y;
				if (b.x > hi.x) hi.x = b.x;
				if (b.y > hi.y) hi.y = b.y;
			}
	}
	for (i = 0; i <= 16; i++)
		for (j = 0; j <= 16; j++)
		{
			double k = sr_stretch(&region->ctx, (double)lo.x + ((double)hi.x - lo.x) * i / 16, (double)lo.y + ((double)hi.y - lo.y) * j / 16);
			if (k > kmax) kmax = k;
		}
	sz.c = &region->ctx;
	sz.L = L;
	memset(&td, 0, sizeof(td));
	td.paths = loops; td.path_count = np; td.fill_rule = QAWS_FILL_NON_ZERO;
	td.tolerance = (qaws_scalar)(kmax > 0 ? tol / kmax : tol);
	td.min_angle = (qaws_scalar)(desc && desc->min_angle > 0 ? desc->min_angle : 25);
	td.size_fn = sr_size_fn; td.size_user = &sz;
	if (desc)
		td.progress = desc->progress;
	st = qaws_triangulate_region_2d(out_mesh, &td);
	if (st == QAWS_STATUS_OK && desc && desc->remesh_iterations)
	{
		/* (the remeshing polls the cancel, not the reports: the triangulation's stages ended) */
		qaws_progress inner;
		memset(&inner, 0, sizeof inner);
		inner.cancel = desc->progress.cancel;
		inner.user_data = desc->progress.user_data;
		st = qaws_mesh_2d_remesh(*out_mesh, (qaws_scalar)L, sr_size_fn, &sz, desc->remesh_iterations, &inner);
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_mesh_2d_destroy(*out_mesh);
		*out_mesh = NULL;
	}
	qaws_internal_free(loops);
	return st;
}

/* ------------------------------------------------------------------------ */
/*  Medial axis                                                             */
/* ------------------------------------------------------------------------ */

#if QAWS_SCALAR_IS_FLOAT
#define SM_FD_STEP 1e-4     /* the junction's difference step (of the diagonal), past the rounding */
#define SM_CORNER 1e-3     /* a turn this sharp (radians) is a corner */
#else
#define SM_FD_STEP 1e-7
#define SM_CORNER 1e-6
#endif

/* a boundary feature: a smooth piece of a loop's curve, or a corner (a
   point; it is the nearest boundary only inside a reflex corner) */
typedef struct sm_feature
{
	int point;
	qaws_curve const* cv;
	double lo, hi;
	double p[2];
	double w;                       /* weight: its distances divided by it */
	double th0, span;               /* an end: the wedge where it is nearest, from angle th0 (sg_dir's) over span (0:
	                                   none, a convex corner; -1: unknown, the whole turn) */
} sm_feature;

/* the corner where pieces a and b meet (one's end the other's start, in (u, v)): 1 and *out_uv, else 0 */
static int sm_joint_of(sm_feature const* fa, sm_feature const* fb, double* out_uv)
{
	qaws_eval_result_2d ea, eb;
	if (fa->point || fb->point ||
		qaws_curve_evaluate_2d(&ea, fa->cv, (qaws_scalar)fa->hi, QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK ||
		qaws_curve_evaluate_2d(&eb, fb->cv, (qaws_scalar)fb->lo, QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK)
		return 0;
	if (hypot((double)ea.position.x - eb.position.x, (double)ea.position.y - eb.position.y) >
		1e-6 * (1 + fabs((double)eb.position.x) + fabs((double)eb.position.y)))
		return 0;
	out_uv[0] = eb.position.x, out_uv[1] = eb.position.y;
	return 1;
}

/* a traced point: on the geodesic from feature f leaving at s (a piece's
   parameter, a corner's angle), at distance t */
typedef struct sm_trace
{
	double x[3];
	unsigned int f;
	double s, t;
	long long cell[3];
} sm_trace;

/* the nearest boundary of a point */
typedef struct sm_label
{
	unsigned int f;
	double s, t;
	double foot[3];
} sm_label;

typedef struct sm_seg
{
	double uv[4];
	double r[2];
} sm_seg;

struct qaws_surface_medial_axis
{
	sm_seg* seg;
	unsigned int nseg, capseg;
	double* junction;            /* u, v, radius */
	unsigned int njun, capjun;
	double best[3];              /* the largest inscribed circle: u, v, radius */
};

typedef struct sm_ctx
{
	qaws_internal_sg_ctx const* c;
	sm_feature* f;
	unsigned int nf, capf;
	sm_trace* tr;
	unsigned int ntr, captr;
	double cell;
} sm_ctx;

/* the corner two features meet at, either way round */
static int sm_joint(sm_ctx const* m, unsigned int a, unsigned int b, double* out_uv)
{
	if (a >= m->nf || b >= m->nf)
		return 0;
	return sm_joint_of(&m->f[a], &m->f[b], out_uv) || sm_joint_of(&m->f[b], &m->f[a], out_uv);
}

static int sm_trace_cmp(void const* a, void const* b)
{
	sm_trace const* p = (sm_trace const*)a;
	sm_trace const* q = (sm_trace const*)b;
	unsigned int k;
	for (k = 0; k < 3; k++)
		if (p->cell[k] != q->cell[k])
			return p->cell[k] < q->cell[k] ? -1 : 1;
	return 0;
}

static qaws_status sm_point3(qaws_internal_sg_ctx const* c, double u, double v, double* x)
{
	qaws_surface_eval_result e;
	qaws_status st = qaws_internal_sg_eval(&e, u, v, QAWS_SURFACE_EVAL_POSITION, c);
	x[0] = e.position.x; x[1] = e.position.y; x[2] = e.position.z;
	return st;
}

static double sm_d3(double const* a, double const* b)
{
	return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

static qaws_status sm_add_trace(sm_ctx* m, double const* uv, unsigned int f, double s, double t)
{
	sm_trace* q;
	qaws_status st;
	if (!sr_grow((void**)&m->tr, &m->captr, (size_t)m->ntr + 1, sizeof(sm_trace)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	q = &m->tr[m->ntr];
	if ((st = sm_point3(m->c, uv[0], uv[1], q->x)) != QAWS_STATUS_OK)
		return st;
	q->f = f; q->s = s; q->t = t;
	m->ntr++;
	return QAWS_STATUS_OK;
}

/* the geodesic from state y traced in steps h up to D, every point kept;
   it stops quietly where it leaves the domain */
static qaws_status sm_trace_ray(sm_ctx* m, double* y, unsigned int f, double s, double h, double D)
{
	double t = 0;
	qaws_status st = sm_add_trace(m, y, f, s, 0);
	while (st == QAWS_STATUS_OK && t < D)
	{
		if (qaws_internal_sg_integrate(y, h, m->c) != QAWS_STATUS_OK)
			return QAWS_STATUS_OK;
		t += h;
		if (!(y[1] >= m->c->v0 - 1e-9 && y[1] <= m->c->v1 + 1e-9) || (m->c->pu <= 0 && !(y[0] >= m->c->u0 - 1e-9 && y[0] <= m->c->u1 + 1e-9)))
			return QAWS_STATUS_OK;
		st = sm_add_trace(m, y, f, s, t);
	}
	return st;
}

/* the traced point minimising (t + |x - p|) / w among those near x (out->t the distance) */
static int sm_nearest(sm_ctx const* m, double const* x, sm_label* out)
{
	long long c0[3];
	int ring, found = 0, k;
	double best = 1e300;
	for (k = 0; k < 3; k++) c0[k] = (long long)floor(x[k] / m->cell);
	for (ring = 1; ring <= 8 && !found; ring *= 2)
	{
		long long dx, dy, dz;
		for (dx = -ring; dx <= ring; dx++)
			for (dy = -ring; dy <= ring; dy++)
				for (dz = -ring; dz <= ring; dz++)
				{
					sm_trace key;
					unsigned int lo = 0, hi = m->ntr;
					key.cell[0] = c0[0] + dx; key.cell[1] = c0[1] + dy; key.cell[2] = c0[2] + dz;
					while (lo < hi)
					{
						unsigned int mid = lo + (hi - lo) / 2;
						if (sm_trace_cmp(&m->tr[mid], &key) < 0) lo = mid + 1; else hi = mid;
					}
					for (; lo < m->ntr && sm_trace_cmp(&m->tr[lo], &key) == 0; lo++)
					{
						double d = m->tr[lo].t + sm_d3(x, m->tr[lo].x);
						if (d / m->f[m->tr[lo].f].w < best)
						{
							best = d / m->f[m->tr[lo].f].w;
							out->f = m->tr[lo].f;
							out->s = m->tr[lo].s;
							out->t = d;
							found = 1;
						}
					}
				}
	}
	return found;
}

/* the distance from x (u, v) to feature f, refined from (s, t): a piece by
   its foot (Newton on the conormal geodesic), a corner by the geodesic to
   it; 1e300 when it does not land */
static double sm_dist_raw(sm_ctx const* m, unsigned int f, double const* x, double* s, double* t)
{
	sm_feature const* ft = &m->f[f];
	double s0 = *s, t0 = *t, best = 1e300, bs = 0, bt = 0, x3[3], q3[3];
	unsigned int k;
	int ok;
	if (!(t0 > 0))
		t0 = 1e-3 * m->c->diag;
	*t = t0;
	ok = ft->point ? qaws_internal_sg_reach(s, t, ft->p, x, m->c) : qaws_internal_sg_foot(s, t, ft->cv, x, 1, ft->lo, ft->hi, m->c);
	if (ok)
		return *t;
	/* from a fan of starts: along the piece, or round the corner; the
	   nearest that lands (the chord in space for the length) */
	if (sm_point3(m->c, x[0], x[1], x3) != QAWS_STATUS_OK)
		return 1e300;
	for (k = 0; k < 8; k++)
	{
		double ss, tt;
		if (ft->point)
		{
			ss = 2 * 3.14159265358979323846 * k / 8;
			sm_point3(m->c, ft->p[0], ft->p[1], q3);
			tt = sm_d3(x3, q3);
			ok = qaws_internal_sg_reach(&ss, &tt, ft->p, x, m->c);
		}
		else
		{
			qaws_eval_result_2d r;
			ss = ft->lo + (ft->hi - ft->lo) * (k + 0.5) / 8;
			qaws_curve_evaluate_2d(&r, ft->cv, (qaws_scalar)ss, QAWS_EVAL_FLAG_POSITION);
			sm_point3(m->c, r.position.x, r.position.y, q3);
			tt = sm_d3(x3, q3);
			ok = tt > 0 && qaws_internal_sg_foot(&ss, &tt, ft->cv, x, 1, ft->lo, ft->hi, m->c);
		}
		if (ok && tt < best)
		{
			best = tt; bs = ss; bt = tt;
		}
	}
	(void)s0;
	if (best < 1e300)
	{
		*s = bs; *t = bt;
	}
	return best;
}

/* the same over the feature's weight (*t the distance) */
static double sm_dist(sm_ctx const* m, unsigned int f, double const* x, double* s, double* t)
{
	double d = sm_dist_raw(m, f, x, s, t);
	return d < 1e299 ? d / m->f[f].w : d;
}

static qaws_status sm_add_seg(qaws_surface_medial_axis* a, double const* p, double rp, double const* q, double rq)
{
	sm_seg* g;
	if (!sr_grow((void**)&a->seg, &a->capseg, (size_t)a->nseg + 1, sizeof(sm_seg)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	g = &a->seg[a->nseg++];
	g->uv[0] = p[0]; g->uv[1] = p[1]; g->uv[2] = q[0]; g->uv[3] = q[1];
	g->r[0] = rp; g->r[1] = rq;
	return QAWS_STATUS_OK;
}

/* ---- the pure axis: no element touching the border ---- */

typedef struct sm_pure_key
{
	double u;
	unsigned int i;
} sm_pure_key;
static int sm_pure_cmp_key(void const* a, void const* b)
{
	double const x = ((sm_pure_key const*)a)->u, y = ((sm_pure_key const*)b)->u;
	return x < y ? -1 : x > y;
}
static unsigned int sm_pure_find(unsigned int* p, unsigned int i)
{
	while (p[i] != i)
		i = p[i] = p[p[i]];
	return i;
}

/* the segments' ends within eps made one node; every branch (segments chained through nodes of two) with an end on the
   border dropped: a flood from the border's nodes through the nodes of two. seg: n segments, 4 doubles each (u0, v0,
   u1, v1); bnd: per end (2 k, 2 k + 1), 1 on the border; near (may be NULL): asked of an end that ends its branch (a
   node of one), 1 when it is on the border all the same (stopped short of it). keep[k]: segment k kept. A node of three or more (a junction)
   left with no segment: a point, its (u, v) in pts (room for n) and *np counted. 0 on an allocation failure */
static int sm_pure_mask(double const* seg, unsigned int n, unsigned char const* bnd, int (*near)(void*, unsigned int), void* user,
	double eps, unsigned char* keep, double* pts, unsigned int* np)
{
	unsigned int const e = 2 * n;
	sm_pure_key* key = (sm_pure_key*)qaws_internal_malloc(sizeof(sm_pure_key) * (e + 1));
	unsigned int* par = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (4 * e + 2));
	unsigned char* flag = (unsigned char*)qaws_internal_malloc(e + 1);
	unsigned int *deg, *start, *list, *stack, a, b, ns = 0;
	*np = 0;
	if (!key || !par || !flag)
	{
		qaws_internal_free(key), qaws_internal_free(par), qaws_internal_free(flag);
		return 0;
	}
	deg = par + e, start = deg + e, list = start + e + 1, stack = key ? (unsigned int*)key : NULL;
	for (a = 0; a < e; a++)
		key[a].u = seg[2 * a], key[a].i = a, par[a] = a, deg[a] = 0, flag[a] = 0;
	qsort(key, e, sizeof(sm_pure_key), sm_pure_cmp_key);
	for (a = 0; a < e; a++)
		for (b = a + 1; b < e && key[b].u - key[a].u <= eps; b++)
			if (fabs(seg[2 * key[a].i + 1] - seg[2 * key[b].i + 1]) <= eps)
				par[sm_pure_find(par, key[a].i)] = sm_pure_find(par, key[b].i);
	/* per node (its root end): its degree, its ends listed, whether it is on the border (flag bit 1) */
	for (a = 0; a < e; a++)
	{
		unsigned int const r = sm_pure_find(par, a);
		par[a] = r;
		deg[r]++;
		if (bnd[a])
			flag[r] |= 1;
	}
	for (a = 0; near && a < e; a++)
		if (deg[par[a]] == 1 && !(flag[par[a]] & 1) && near(user, a))
			flag[par[a]] |= 1;
	start[0] = 0;
	for (a = 0; a < e; a++)
		start[a + 1] = start[a] + deg[a];
	for (a = 0; a < e; a++)
		keep[a / 2] = 1;
	{
		/* (the list filled through a cursor per node: the stack's room, free until the flood) */
		unsigned int* cur = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (e + 1));
		if (!cur)
		{
			qaws_internal_free(key), qaws_internal_free(par), qaws_internal_free(flag);
			return 0;
		}
		for (a = 0; a < e; a++)
			cur[a] = start[a];
		for (a = 0; a < e; a++)
			list[cur[par[a]]++] = a;
		qaws_internal_free(cur);
	}
	/* the flood: a node on the border, or one of two reached, drops its segments (flag bit 2: queued) */
	for (a = 0; a < e; a++)
		if (par[a] == a && (flag[a] & 1))
			flag[a] |= 2, stack[ns++] = a;
	while (ns)
	{
		unsigned int const x = stack[--ns];
		for (b = start[x]; b < start[x + 1]; b++)
		{
			unsigned int const end = list[b], s = end / 2, y = par[end ^ 1u];
			if (!keep[s])
				continue;
			keep[s] = 0;
			if (!(flag[y] & 2) && deg[y] == 2)
				flag[y] |= 2, stack[ns++] = y;
		}
	}
	/* the junctions left bare: points */
	for (a = 0; a < e; a++)
		if (par[a] == a && deg[a] >= 3 && !(flag[a] & 1))
		{
			int any = 0;
			for (b = start[a]; b < start[a + 1] && !any; b++)
				any = keep[list[b] / 2];
			if (!any)
				pts[2 * *np] = seg[2 * a], pts[2 * *np + 1] = seg[2 * a + 1], (*np)++;
		}
	qaws_internal_free(key), qaws_internal_free(par), qaws_internal_free(flag);
	return 1;
}

typedef struct sm_pure_near_ctx
{
	qaws_surface_medial_axis const* a;
	double L;
} sm_pure_near_ctx;
/* a branch's last end within a few resolutions of the boundary (its radius): on it, stopped short (the axis breaks off
   within two or three mesh edges of a corner, where the corner's own feature ties with its two pieces) */
static int sm_pure_near(void* user, unsigned int end)
{
	sm_pure_near_ctx const* q = (sm_pure_near_ctx const*)user;
	return q->a->seg[end / 2].r[end & 1] <= 4 * q->L;
}

/* the axis made pure: every branch with an end on the boundary (radius 0 there, or the branch's last end within 4 L, L
   the resolution, of it) dropped; the junctions kept (each a point when its branches are all gone) */
static qaws_status sm_pure(qaws_surface_medial_axis* a, double L)
{
	sm_pure_near_ctx nq;
	unsigned int const n = a->nseg;
	double* seg = (double*)qaws_internal_malloc(sizeof(double) * (6 * (size_t)n + 2));
	unsigned char* bnd = (unsigned char*)qaws_internal_malloc(3 * (size_t)n + 1);
	double maxr = 0, span = 0, *pts;
	unsigned int k, w = 0, np = 0;
	if (!seg || !bnd)
	{
		qaws_internal_free(seg), qaws_internal_free(bnd);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	pts = seg + 4 * (size_t)n;
	for (k = 0; k < n; k++)
	{
		memcpy(seg + 4 * k, a->seg[k].uv, sizeof a->seg[k].uv);
		maxr = fmax(maxr, fmax(a->seg[k].r[0], a->seg[k].r[1]));
		span = fmax(span, fmax(fabs(a->seg[k].uv[0] - a->seg[0].uv[0]) + fabs(a->seg[k].uv[1] - a->seg[0].uv[1]),
			fabs(a->seg[k].uv[2] - a->seg[0].uv[0]) + fabs(a->seg[k].uv[3] - a->seg[0].uv[1])));
	}
	for (k = 0; k < 2 * n; k++)
		bnd[k] = a->seg[k / 2].r[k & 1] <= 1e-6 * maxr;
	nq.a = a, nq.L = L;
	if (!sm_pure_mask(seg, n, bnd, sm_pure_near, &nq, 1e-9 * span, bnd + 2 * n, pts, &np))
	{
		qaws_internal_free(seg), qaws_internal_free(bnd);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < n; k++)
		if (bnd[2 * n + k])
			a->seg[w++] = a->seg[k];
	a->nseg = w;
	qaws_internal_free(seg), qaws_internal_free(bnd);
	return QAWS_STATUS_OK;
}

/* ---- a plane: the planar skeleton ---- */

/* whether the surface is a plane parametrized affinely, S(u, v) = O + u Su + v Sv (7 x 7 samples within 1e-9 of its
   extent, 1e-5 in float): then its geodesics are straight and m (6) maps (u, v) to an isometric frame of the plane,
   inv back */
static int sm_flat(qaws_internal_sg_ctx const* c, double* m, double* inv)
{
	qaws_surface_eval_result e00, e10, e01, e;
	double su[3], sv[3], o[3], e1[3], e2[3], ls, d, ext = 0, tol;
	unsigned int i, j, k;
	if (qaws_surface_evaluate(&e00, c->s, (qaws_scalar)c->u0, (qaws_scalar)c->v0, QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK ||
		qaws_surface_evaluate(&e10, c->s, (qaws_scalar)c->u1, (qaws_scalar)c->v0, QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK ||
		qaws_surface_evaluate(&e01, c->s, (qaws_scalar)c->u0, (qaws_scalar)c->v1, QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
		return 0;
	for (k = 0; k < 3; k++)
	{
		double const p00 = (&e00.position.x)[k];
		su[k] = ((&e10.position.x)[k] - p00) / (c->u1 - c->u0);
		sv[k] = ((&e01.position.x)[k] - p00) / (c->v1 - c->v0);
		o[k] = p00 - c->u0 * su[k] - c->v0 * sv[k];
	}
	ext = sqrt(su[0] * su[0] + su[1] * su[1] + su[2] * su[2]) * (c->u1 - c->u0) + sqrt(sv[0] * sv[0] + sv[1] * sv[1] + sv[2] * sv[2]) * (c->v1 - c->v0);
	tol = (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9) * ext;
	for (i = 0; i <= 6; i++)
		for (j = 0; j <= 6; j++)
		{
			double const u = c->u0 + (c->u1 - c->u0) * i / 6, v = c->v0 + (c->v1 - c->v0) * j / 6;
			double gap = 0;
			if (qaws_surface_evaluate(&e, c->s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
				return 0;
			for (k = 0; k < 3; k++)
			{
				double const g = (&e.position.x)[k] - (o[k] + u * su[k] + v * sv[k]);
				gap += g * g;
			}
			if (!(sqrt(gap) <= tol))
				return 0;
		}
	ls = sqrt(su[0] * su[0] + su[1] * su[1] + su[2] * su[2]);
	if (!(ls > 0))
		return 0;
	for (k = 0; k < 3; k++)
		e1[k] = su[k] / ls;
	d = sv[0] * e1[0] + sv[1] * e1[1] + sv[2] * e1[2];
	for (k = 0; k < 3; k++)
		e2[k] = sv[k] - d * e1[k];
	ls = sqrt(e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2]);
	if (!(ls > 1e-12 * ext))
		return 0;
	for (k = 0; k < 3; k++)
		e2[k] /= ls;
	/* x = a u + b v, y = c v (e1 along Su: y has no u term) */
	m[0] = su[0] * e1[0] + su[1] * e1[1] + su[2] * e1[2], m[1] = d, m[2] = 0;
	m[3] = 0, m[4] = sv[0] * e2[0] + sv[1] * e2[1] + sv[2] * e2[2], m[5] = 0;
	inv[0] = 1 / m[0], inv[1] = -m[1] / (m[0] * m[4]), inv[2] = 0;
	inv[3] = 0, inv[4] = 1 / m[4], inv[5] = 0;
	return 1;
}

/* the axis of a region of a plane: its loops mapped to the plane's isometric frame, qaws_skeleton at the splice angle
   sigma (pi: the medial axis; 0: mitered), each arc back in (u, v) - a line in one segment, a conic in pieces within the
   resolution L - with its times as the radii; junctions where three arcs or more meet, inside. Progress: the stages
   after the first in turn (each a poll), the last one's work the arcs and nodes (a poll each) */
static qaws_status sm_flat_axis(qaws_surface_medial_axis** out, qaws_surface_region const* region, qaws_surface_medial_desc const* desc,
	double sigma, double L, double const* m, double const* inv, qaws_pg* pg, unsigned int stages)
{
	unsigned int const np = qaws_surface_region_get_path_count(region);
	unsigned int i, k, nc = 0, *deg = NULL;
	qaws_path_2d* paths = (qaws_path_2d*)qaws_internal_malloc(sizeof(qaws_path_2d) * (np + 1));
	qaws_curve** cv = NULL;
	qaws_curve const** cvc = NULL;
	qaws_skeleton* sk = NULL;
	qaws_skeleton_desc sd;
	qaws_surface_medial_axis* ax = NULL;
	qaws_status st = paths ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	*out = NULL;
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		st = qaws_surface_region_get_path(&paths[i], region, i);
		nc += st == QAWS_STATUS_OK ? paths[i].curve_count : 0;
	}
	if (st == QAWS_STATUS_OK)
	{
		cv = (qaws_curve**)qaws_internal_malloc(sizeof(qaws_curve*) * (nc + 1));
		cvc = (qaws_curve const**)qaws_internal_malloc(sizeof(qaws_curve const*) * (nc + 1));
		if (!cv || !cvc)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0, nc = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		qaws_curve const* const* const src = paths[i].curves;
		paths[i].curves = cvc + nc;
		for (k = 0; k < paths[i].curve_count && st == QAWS_STATUS_OK; k++, nc++)
		{
			qaws_scalar mm[6];
			unsigned int q;
			for (q = 0; q < 6; q++)
				mm[q] = (qaws_scalar)m[q];
			cv[nc] = NULL;
			st = qaws_curve_transform_2d(&cv[nc], src[k], mm);
			cvc[nc] = cv[nc];
		}
	}
	for (i = 1; i + 1 < stages && st == QAWS_STATUS_OK; i++)
		if (qaws_pg_stage(pg, i, 0))
			st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK)
	{
		memset(&sd, 0, sizeof sd);
		sd.paths = paths, sd.path_count = np, sd.fill_rule = QAWS_FILL_NON_ZERO;
		sd.weight_fn = desc ? desc->weight_fn : NULL, sd.weight_user = desc ? desc->weight_user : NULL;
		sd.splice_angle = (qaws_scalar)sigma;
		st = qaws_skeleton_create(&sk, &sd);
	}
	if (st == QAWS_STATUS_OK)
	{
		ax = (qaws_surface_medial_axis*)qaws_internal_malloc(sizeof(*ax));
		deg = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (qaws_skeleton_get_node_count(sk) + 1));
		if (!ax || !deg)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		else
		{
			memset(ax, 0, sizeof(*ax));
			memset(deg, 0, sizeof(unsigned int) * (qaws_skeleton_get_node_count(sk) + 1));
		}
		if (st == QAWS_STATUS_OK && qaws_pg_stage(pg, stages - 1, (unsigned long long)qaws_skeleton_get_arc_count(sk) + qaws_skeleton_get_node_count(sk)))
			st = QAWS_STATUS_CANCELLED;
	}
	for (i = 0; st == QAWS_STATUS_OK && i < qaws_skeleton_get_arc_count(sk); i++)
	{
		qaws_skeleton_arc a;
		qaws_vec2 p0 = { 0, 0 }, p1 = { 0, 0 }, pm = { 0, 0 };
		qaws_scalar t0 = 0, t1 = 0, tm = 0;
		double chord, off, prev[3];
		unsigned int n, q;
		if (qaws_pg_chunk(pg, i + 1))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		st = qaws_skeleton_get_arc(&a, sk, i);
		if (st != QAWS_STATUS_OK || a.smooth)
			continue;
		deg[a.node_a]++, deg[a.node_b]++;
		st = qaws_skeleton_evaluate_arc(&p0, &t0, sk, i, 0);
		if (st == QAWS_STATUS_OK)
			st = qaws_skeleton_evaluate_arc(&p1, &t1, sk, i, 1);
		if (st == QAWS_STATUS_OK)
			st = qaws_skeleton_evaluate_arc(&pm, &tm, sk, i, (qaws_scalar)0.5);
		if (st != QAWS_STATUS_OK)
			break;
		/* (a line when the middle is on the chord: one segment) */
		chord = hypot((double)p1.x - p0.x, (double)p1.y - p0.y);
		off = fabs(((double)p1.x - p0.x) * ((double)pm.y - p0.y) - ((double)p1.y - p0.y) * ((double)pm.x - p0.x)) / (chord + 1e-300);
		n = off <= 1e-9 * (chord + L) ? 1u : (unsigned int)fmax(4, ceil(chord / L));
		prev[0] = p0.x, prev[1] = p0.y, prev[2] = t0;
		for (q = 1; q <= n && st == QAWS_STATUS_OK; q++)
		{
			qaws_vec2 pq;
			qaws_scalar tq;
			double a0[2], b0[2];
			st = q == n ? (pq = p1, tq = t1, QAWS_STATUS_OK) : qaws_skeleton_evaluate_arc(&pq, &tq, sk, i, (qaws_scalar)((double)q / n));
			if (st != QAWS_STATUS_OK)
				break;
			a0[0] = inv[0] * prev[0] + inv[1] * prev[1], a0[1] = inv[4] * prev[1];
			b0[0] = inv[0] * pq.x + inv[1] * pq.y, b0[1] = inv[4] * pq.y;
			st = sm_add_seg(ax, a0, prev[2], b0, tq);
			if (tq > ax->best[2])
				ax->best[0] = b0[0], ax->best[1] = b0[1], ax->best[2] = tq;
			prev[0] = pq.x, prev[1] = pq.y, prev[2] = tq;
		}
	}
	for (i = 0; st == QAWS_STATUS_OK && i < qaws_skeleton_get_node_count(sk); i++)
	{
		qaws_skeleton_node nd;
		if (qaws_pg_chunk(pg, (unsigned long long)qaws_skeleton_get_arc_count(sk) + i + 1))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		st = qaws_skeleton_get_node(&nd, sk, i);
		if (st != QAWS_STATUS_OK || deg[i] < 3 || !(nd.time > 0))
			continue;
		if (!sr_grow((void**)&ax->junction, &ax->capjun, qaws_internal_mul2(3, (size_t)ax->njun + 1), sizeof(double)))
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		else
		{
			ax->junction[3 * ax->njun] = inv[0] * nd.position.x + inv[1] * nd.position.y;
			ax->junction[3 * ax->njun + 1] = inv[4] * nd.position.y;
			ax->junction[3 * ax->njun + 2] = nd.time;
			ax->njun++;
		}
	}
	qaws_skeleton_destroy(sk);
	for (i = 0; cv && i < nc; i++)
		qaws_curve_destroy(cv[i]);
	qaws_internal_free(cv), qaws_internal_free(cvc), qaws_internal_free(paths), qaws_internal_free(deg);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_medial_axis_destroy(ax);
		return st;
	}
	*out = ax;
	return QAWS_STATUS_OK;
}

/* a crossing on a mesh edge: where the distances to the two ends' nearest
   features agree */
typedef struct sm_cross
{
	unsigned int a, b;              /* the edge's vertices (a < b), or none */
	int ok;
	double uv[2], r;
	unsigned int fa, fb;
	double sa, ta, sb, tb;          /* the features' foot data there */
	int dom;                        /* a third feature nearer: off the axis proper */
	unsigned int fc;
	double sc, tc;
} sm_cross;

qaws_status qaws_surface_region_medial_axis(qaws_surface_medial_axis** out_axis, qaws_surface_region const* region,
	qaws_surface_medial_desc const* desc)
{
	sm_ctx m;
	qaws_surface_medial_axis* ax = NULL;
	qaws_path_2d* loops = NULL;
	unsigned int np = 0, i, j, k;
	qaws_mesh_2d* mesh = NULL;
	qaws_surface_mesh_desc md;
	qaws_scalar area = 0;
	double L, h, D;
	sm_label* lab = NULL;
	double* vx3 = NULL;
	sm_cross* cr = NULL;
	unsigned int ncr = 0, capcr = 0, *hash = NULL, hsize = 0;
	qaws_status st;
	static char const* const names[5] = { "features", "traces", "mesh", "labels", "axis" };
	qaws_pg pg;
	if (!region || !out_axis)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_axis = NULL;
	qaws_pg_init(&pg, desc ? &desc->progress : NULL, names, 5);
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	memset(&m, 0, sizeof(m));
	m.c = &region->ctx;
	qaws_surface_region_get_area(&area, region);
	L = desc && desc->resolution > 0 ? (double)desc->resolution : sqrt((double)area) / 40;
	{
		/* (a plane: the planar medial axis, exact) */
		double fm[6], fi[6];
		if (sm_flat(m.c, fm, fi))
		{
			st = sm_flat_axis(&ax, region, desc, 3.14159265358979323846, L, fm, fi, &pg, 5);
			if (st == QAWS_STATUS_OK && desc && desc->pure)
				st = sm_pure(ax, L);
			if (st == QAWS_STATUS_OK)
			{
				qaws_pg_end(&pg);
				*out_axis = ax;
				return QAWS_STATUS_OK;
			}
			qaws_surface_medial_axis_destroy(ax), ax = NULL;
			/* (the exact planar skeleton can fail where many events nearly coincide, as between nearly tangent arcs:
			   the general method below, on the mesh, then gives the axis to the resolution) */
			if (st != QAWS_STATUS_NUMERICAL_FAILURE)
				return st;
		}
	}
	h = 0.5 * L;
	D = 2 * sqrt((double)area) + L;
	m.cell = 2 * h;
	ax = (qaws_surface_medial_axis*)qaws_internal_zalloc(1, sizeof(*ax));
	if (!ax)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* the features: each loop's smooth pieces (cuts along seams and poles
	   left out), and its corners: where one piece ends and the next starts
	   turning (not across a cut, where the boundary goes on smoothly) */
	st = sr_loops(region, &loops, &np);
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		/* the loop's pieces in order, a cut marked by cv NULL */
		sm_feature* seq = NULL;
		unsigned int ns = 0, caps = 0, first = m.nf;
		for (j = 0; j < loops[i].curve_count && st == QAWS_STATUS_OK; j++)
		{
			qaws_curve const* cv = loops[i].curves[j];
			double* br = NULL;
			unsigned int nb = 0;
			if ((st = sr_breaks(cv, &br, &nb)) != QAWS_STATUS_OK)
				break;
			for (k = 0; k + 1 < nb && st == QAWS_STATUS_OK; k++)
			{
				int cut;
				if (!(br[k + 1] > br[k]))
					continue;
				cut = sr_on_seam(m.c, cv, br[k], br[k + 1]) || sr_on_pole(m.c, cv, br[k], br[k + 1]);
				if (!sr_grow((void**)&seq, &caps, (size_t)ns + 1, sizeof(sm_feature)))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				seq[ns].point = 0; seq[ns].cv = cut ? NULL : cv; seq[ns].lo = br[k]; seq[ns].hi = br[k + 1];
				seq[ns].w = desc && desc->weight_fn ? (double)desc->weight_fn(desc->weight_user, i, j, sr_span(cv, br[k])) : 1;
				if (!(seq[ns].w > 0))
					st = QAWS_STATUS_INVALID_ARGUMENT;
				ns++;
			}
			qaws_internal_free(br);
		}
		for (j = 0; j < ns && st == QAWS_STATUS_OK; j++)
		{
			sm_feature const* cur = &seq[j];
			sm_feature const* prev = &seq[(j + ns - 1) % ns];
			if (!cur->cv)
				continue;
			if (!sr_grow((void**)&m.f, &m.capf, (size_t)m.nf + 2, sizeof(sm_feature)))
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			m.f[m.nf++] = *cur;
			/* a corner at its start: the previous piece's end tangent and its
			   start tangent apart (as angles in the metric) */
			if (prev->cv)
			{
				qaws_eval_result_2d a, b;
				double da[2], db[2], aa = 0, ab = 0, turn;
				sr_piece_end(prev->cv, prev->lo, prev->hi, &a);
				qaws_curve_evaluate_2d(&b, cur->cv, (qaws_scalar)cur->lo, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
				da[0] = a.d1.x; da[1] = a.d1.y; db[0] = b.d1.x; db[1] = b.d1.y;
				qaws_internal_sg_angle(&aa, da, (double)b.position.x, (double)b.position.y, m.c);
				qaws_internal_sg_angle(&ab, db, (double)b.position.x, (double)b.position.y, m.c);
				turn = fabs(remainder(ab - aa, 2 * 3.14159265358979323846));
				if (turn > SM_CORNER)
				{
					/* (the region on the loop's left: a left turn is convex, no point inside nearest it; a right one
					   reflex, nearest it between the two pieces' inward normals, from the next one's) */
					double const signed_turn = remainder(ab - aa, 2 * 3.14159265358979323846);
					m.f[m.nf].point = 1; m.f[m.nf].cv = NULL;
					m.f[m.nf].th0 = ab + 0.5 * 3.14159265358979323846;
					m.f[m.nf].span = signed_turn > 0 ? 0 : -signed_turn;
					m.f[m.nf].p[0] = b.position.x; m.f[m.nf].p[1] = b.position.y;
					m.f[m.nf].w = prev->w > cur->w ? prev->w : cur->w;   /* (the faster piece's) */
					m.nf++;
				}
			}
		}
		(void)first;
		qaws_internal_free(seq);
	}
	/* the traces: conormal geodesics inward from every piece, fans from every
	   end */
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, m.nf))
		st = QAWS_STATUS_CANCELLED;
	for (i = 0; i < m.nf && st == QAWS_STATUS_OK; i++)
	{
		sm_feature const* ft = &m.f[i];
		if (qaws_pg_chunk(&pg, i))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		if (!ft->point)
		{
			/* samples about h apart on the surface */
			double len = 0, prev[3], cur[3];
			unsigned int n, q;
			for (q = 0; q <= 32; q++)
			{
				qaws_eval_result_2d r;
				qaws_curve_evaluate_2d(&r, ft->cv, (qaws_scalar)(ft->lo + (ft->hi - ft->lo) * q / 32), QAWS_EVAL_FLAG_POSITION);
				sm_point3(m.c, r.position.x, r.position.y, cur);
				if (q) len += sm_d3(prev, cur);
				prev[0] = cur[0]; prev[1] = cur[1]; prev[2] = cur[2];
			}
			n = (unsigned int)ceil(len / h);
			if (n < 2) n = 2;
			for (q = 0; q <= n && st == QAWS_STATUS_OK; q++)
			{
				double y[4], s = ft->lo + (ft->hi - ft->lo) * q / n;
				if (qaws_internal_sg_conormal(y, ft->cv, s, 1, m.c) != QAWS_STATUS_OK)
					continue;
				st = sm_trace_ray(&m, y, i, s, h, D);
			}
		}
		else
		{
			/* (the fan over the corner's wedge and two rays past each side; the whole turn at a pole, where the
			   angles are another frame's) */
			unsigned int na = (unsigned int)ceil(2 * 3.14159265358979323846 * D / h), q, nw;
			double th0 = 0, dth;
			if (na > 4096) na = 4096;
			dth = 2 * 3.14159265358979323846 / na;
			nw = na;
			if (!qaws_internal_sg_pole(ft->p, m.c))
			{
				if (!(ft->span > 0))
					continue;
				th0 = ft->th0 - 2 * dth;
				nw = (unsigned int)ceil(ft->span / dth) + 5;
				if (nw > na) nw = na, th0 = 0;
			}
			for (q = 0; q < nw && st == QAWS_STATUS_OK; q++)
			{
				double th = th0 + dth * q, end[2], vel[2], y[4];
				if (qaws_internal_sg_shoot(end, vel, ft->p, th, 0, m.c) != QAWS_STATUS_OK)
					continue;
				y[0] = end[0]; y[1] = end[1]; y[2] = vel[0]; y[3] = vel[1];
				st = sm_trace_ray(&m, y, i, th, h, D);
			}
		}
	}
	for (i = 0; i < m.ntr; i++)
		for (k = 0; k < 3; k++)
			m.tr[i].cell[k] = (long long)floor(m.tr[i].x[k] / m.cell);
	if (st == QAWS_STATUS_OK)
		qsort(m.tr, m.ntr, sizeof(sm_trace), sm_trace_cmp);
	/* the mesh, its vertices labelled by their nearest feature */
	if (st == QAWS_STATUS_OK)
	{
		memset(&md, 0, sizeof(md));
		md.edge_length = (qaws_scalar)L;
		if (pg.p)
		{
			md.progress.cancel = pg.p->cancel;
			md.progress.user_data = pg.p->user_data;
		}
		st = qaws_pg_stage(&pg, 2, 0) ? QAWS_STATUS_CANCELLED : qaws_surface_region_triangulate(&mesh, region, &md);
	}
	if (st == QAWS_STATUS_OK)
	{
		unsigned int nv = qaws_mesh_2d_get_vertex_count(mesh), nt = qaws_mesh_2d_get_triangle_count(mesh);
		if (qaws_pg_stage(&pg, 3, (unsigned long long)nv + nt))
			st = QAWS_STATUS_CANCELLED;
		lab = (sm_label*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sm_label), (nv + 1)));
		vx3 = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (nv + 1)));
		hsize = 1;
		while (hsize < 4 * nt + 16) hsize <<= 1;
		hash = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), hsize));
		if (!lab || !vx3 || !hash)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < hsize && st == QAWS_STATUS_OK; i++) hash[i] = 0xffffffffu;
		for (i = 0; i < nv && st == QAWS_STATUS_OK; i++)
		{
			qaws_vec2 w = qaws_mesh_2d_get_vertex(mesh, i);
			sm_feature const* ft;
			if (QAWS_PG_STEP(&pg, i))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			st = sm_point3(m.c, w.x, w.y, vx3 + 3 * i);
			if (!sm_nearest(&m, vx3 + 3 * i, &lab[i]))
			{
				lab[i].f = 0xffffffffu;
				continue;
			}
			ft = &m.f[lab[i].f];
			if (ft->point)
				sm_point3(m.c, ft->p[0], ft->p[1], lab[i].foot);
			else
			{
				qaws_eval_result_2d r;
				qaws_curve_evaluate_2d(&r, ft->cv, (qaws_scalar)lab[i].s, QAWS_EVAL_FLAG_POSITION);
				sm_point3(m.c, r.position.x, r.position.y, lab[i].foot);
			}
		}
		/* the labels checked across the edges whose ends' nearest boundary
		   points are far apart: an end truly nearer the other end's feature
		   (the traced field is first order) takes it, so the crossings
		   bracket */
		for (i = 0; i < nt && st == QAWS_STATUS_OK; i++)
		{
			unsigned int v[3], e;
			if (QAWS_PG_STEP(&pg, (unsigned long long)nv + i))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			qaws_mesh_2d_get_triangle(v, mesh, i);
			for (e = 0; e < 3; e++)
			{
				unsigned int a = v[e], b = v[(e + 1) % 3], z;
				if (lab[a].f == 0xffffffffu || lab[b].f == 0xffffffffu || lab[a].f == lab[b].f ||
					sm_d3(lab[a].foot, lab[b].foot) <= 3 * sm_d3(vx3 + 3 * a, vx3 + 3 * b))
					continue;
				for (z = 0; z < 2; z++)
				{
					/* end p labelled with its feature; the other's feature tried there */
					unsigned int p = z ? b : a, o = z ? a : b;
					qaws_vec2 w = qaws_mesh_2d_get_vertex(mesh, p);
					double x[2], s0 = lab[p].s, t0 = lab[p].t, s1 = lab[o].s, t1 = lab[o].t, d0, d1;
					x[0] = w.x; x[1] = w.y;
					d0 = sm_dist(&m, lab[p].f, x, &s0, &t0);
					d1 = sm_dist(&m, lab[o].f, x, &s1, &t1);
					if (d1 < d0 - m.c->tol && d1 < 1e299)
					{
						sm_feature const* ft = &m.f[lab[o].f];
						lab[p].f = lab[o].f; lab[p].s = s1; lab[p].t = t1;
						if (ft->point)
							sm_point3(m.c, ft->p[0], ft->p[1], lab[p].foot);
						else
						{
							qaws_eval_result_2d r;
							qaws_curve_evaluate_2d(&r, ft->cv, (qaws_scalar)s1, QAWS_EVAL_FLAG_POSITION);
							sm_point3(m.c, r.position.x, r.position.y, lab[p].foot);
						}
					}
					else if (d0 < 1e299)
					{
						lab[p].s = s0; lab[p].t = t0;
					}
				}
			}
		}
		/* the triangles: their edges crossing the axis (the ends' nearest
		   boundary points far apart), each crossing found once */
		if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 4, nt))
			st = QAWS_STATUS_CANCELLED;
		for (i = 0; i < nt && st == QAWS_STATUS_OK; i++)
		{
			unsigned int v[3], e, ids[3], nc = 0, cfa[3] = { 0, 0, 0 }, cfb[3] = { 0, 0, 0 };
			double cuv[3][2], crad[3];
			if (QAWS_PG_STEP(&pg, i))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			qaws_mesh_2d_get_triangle(v, mesh, i);
			for (e = 0; e < 3; e++)
			{
				unsigned int a = v[e] < v[(e + 1) % 3] ? v[e] : v[(e + 1) % 3], b = v[e] < v[(e + 1) % 3] ? v[(e + 1) % 3] : v[e];
				unsigned int slot = (unsigned int)((a * 2654435761u) ^ (b * 40503u)) & (hsize - 1), id = 0xffffffffu;
				while (hash[slot] != 0xffffffffu)
				{
					if (cr[hash[slot]].a == a && cr[hash[slot]].b == b) { id = hash[slot]; break; }
					slot = (slot + 1) & (hsize - 1);
				}
				if (id == 0xffffffffu)
				{
					/* a new edge: find its crossing */
					sm_cross* x;
					if (!sr_grow((void**)&cr, &capcr, (size_t)ncr + 1, sizeof(sm_cross)))
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					x = &cr[ncr];
					memset(x, 0, sizeof(*x));
					x->a = a; x->b = b;
					if (lab[a].f != 0xffffffffu && lab[b].f != 0xffffffffu &&
						sm_d3(lab[a].foot, lab[b].foot) > 3 * sm_d3(vx3 + 3 * a, vx3 + 3 * b))
					{
						qaws_vec2 pa = qaws_mesh_2d_get_vertex(mesh, a), pb = qaws_mesh_2d_get_vertex(mesh, b);
						double xa[2], xb[2], sA = lab[a].s, tA = lab[a].t, sB = lab[b].s, tB = lab[b].t, l0 = 0, l1 = 1, g0, g1;
						unsigned int fa = lab[a].f, fb = lab[b].f, it;
						double sA1, tA1, sB0, tB0;
						xa[0] = pa.x; xa[1] = pa.y; xb[0] = pb.x; xb[1] = pb.y;
						/* g = d_A - d_B at both ends, each feature's foot carried along */
						g0 = sm_dist(&m, fa, xa, &sA, &tA);
						sB0 = sB; tB0 = tB;
						g0 -= sm_dist(&m, fb, xa, &sB0, &tB0);
						sA1 = sA; tA1 = tA;
						g1 = sm_dist(&m, fa, xb, &sA1, &tA1);
						g1 -= sm_dist(&m, fb, xb, &sB, &tB);
						if (g0 <= 0 && g1 >= 0 && g1 - g0 < 1e299)
						{
							/* the Illinois method on the edge */
							double gl = g0, gr = g1, lm = 0, sAm = sA, tAm = tA, sBm = sB0, tBm = tB0;
							int side = 0;
							for (it = 0; it < 60; it++)
							{
								double xm[2], gm, da, db;
								lm = gr != gl ? (l0 * gr - l1 * gl) / (gr - gl) : 0.5 * (l0 + l1);
								if (!(lm > l0 && lm < l1)) lm = 0.5 * (l0 + l1);
								xm[0] = xa[0] + lm * (xb[0] - xa[0]); xm[1] = xa[1] + lm * (xb[1] - xa[1]);
								da = sm_dist(&m, fa, xm, &sAm, &tAm);
								db = sm_dist(&m, fb, xm, &sBm, &tBm);
								if (!(da < 1e299 && db < 1e299))
									break;
								gm = da - db;
								x->uv[0] = xm[0]; x->uv[1] = xm[1]; x->r = 0.5 * (da + db);
								/* kept only once found: the distances agree, or the bracket is down to the tolerance */
								if (fabs(gm) <= 1e-3 * m.c->tol || (l1 - l0) * hypot(xb[0] - xa[0], xb[1] - xa[1]) <= 0.05 * m.c->tol)
								{
									x->ok = 1;
									break;
								}
								if (gm < 0) { l0 = lm; gl = gm; if (side == -1) gr *= 0.5; side = -1; }
								else { l1 = lm; gr = gm; if (side == 1) gl *= 0.5; side = 1; }
							}
							x->fa = fa; x->fb = fb;
							x->sa = sAm; x->ta = tAm; x->sb = sBm; x->tb = tBm;
							if (x->ok)
							{
								/* on the axis proper only when no third feature is nearer:
								   then a candidate for the largest inscribed circle */
								double p3[3];
								sm_label l3;
								int dom = 0;
								if (sm_point3(m.c, x->uv[0], x->uv[1], p3) == QAWS_STATUS_OK && sm_nearest(&m, p3, &l3) && l3.f != fa && l3.f != fb)
								{
									double s3 = l3.s, t3 = l3.t, d3 = sm_dist(&m, l3.f, x->uv, &s3, &t3);
									if (d3 < x->r - 10 * m.c->tol)
									{
										dom = 1;
										x->fc = l3.f; x->sc = s3; x->tc = t3;
									}
								}
								x->dom = dom;
								if (!dom && x->r > ax->best[2]) { ax->best[0] = x->uv[0]; ax->best[1] = x->uv[1]; ax->best[2] = x->r; }
							}
						}
					}
					hash[slot] = ncr;
					id = ncr++;
				}
				ids[e] = id;
			}
			if (st != QAWS_STATUS_OK)
				break;
			/* the triangle's crossings on the axis proper, and the features met
			   (a dominated crossing's third feature among them) */
			{
				unsigned int fs[6], nfs = 0, q, w;
				double fsd[6][2];
				for (e = 0; e < 3; e++)
				{
					sm_cross const* x = &cr[ids[e]];
					unsigned int ff[3], nff = 0, z;
					double fd[3][2];
					if (!x->ok)
						continue;
					if (!x->dom)
					{
						cuv[nc][0] = x->uv[0]; cuv[nc][1] = x->uv[1]; crad[nc] = x->r;
						cfa[nc] = x->fa; cfb[nc] = x->fb;
						nc++;
					}
					ff[nff] = x->fa; fd[nff][0] = x->sa; fd[nff][1] = x->ta; nff++;
					ff[nff] = x->fb; fd[nff][0] = x->sb; fd[nff][1] = x->tb; nff++;
					if (x->dom) { ff[nff] = x->fc; fd[nff][0] = x->sc; fd[nff][1] = x->tc; nff++; }
					for (q = 0; q < nff; q++)
					{
						int seen = 0;
						for (z = 0; z < nfs; z++) if (fs[z] == ff[q]) seen = 1;
						if (!seen && nfs < 6) { fs[nfs] = ff[q]; fsd[nfs][0] = fd[q][0]; fsd[nfs][1] = fd[q][1]; nfs++; }
					}
				}
				/* the vertices' own features when their nearest boundary points are
				   all far apart: a junction inside, though its crossings did not
				   settle */
				{
					double emax = 0;
					int far = 1;
					for (q = 0; q < 3; q++)
					{
						double ed = sm_d3(vx3 + 3 * v[q], vx3 + 3 * v[(q + 1) % 3]);
						if (ed > emax) emax = ed;
					}
					for (q = 0; q < 3; q++)
						if (lab[v[q]].f == 0xffffffffu || sm_d3(lab[v[q]].foot, lab[v[(q + 1) % 3]].foot) <= 3 * emax)
							far = 0;
					if (far)
						for (q = 0; q < 3; q++)
						{
							unsigned int z;
							int seen = 0;
							for (z = 0; z < nfs; z++) if (fs[z] == lab[v[q]].f) seen = 1;
							if (!seen && nfs < 6) { fs[nfs] = lab[v[q]].f; fsd[nfs][0] = lab[v[q]].s; fsd[nfs][1] = lab[v[q]].t; nfs++; }
						}
				}
				if (nfs >= 3)
				{
					/* a junction: three features equally far, by Newton in (u, v)
					   from the triangle's centre; accepted by its residual */
					double p[2], r = 0, bestres = 1e300, bp[2] = { 0, 0 }, br = 0;
					unsigned int itn, a2;
					qaws_vec2 w0 = qaws_mesh_2d_get_vertex(mesh, v[0]), w1 = qaws_mesh_2d_get_vertex(mesh, v[1]), w2 = qaws_mesh_2d_get_vertex(mesh, v[2]);
					p[0] = ((double)w0.x + w1.x + w2.x) / 3;
					p[1] = ((double)w0.y + w1.y + w2.y) / 3;
					for (itn = 0; itn < 30; itn++)
					{
						double d[3], F[2], J[4], det, res;
						for (q = 0; q < 3; q++) d[q] = sm_dist(&m, fs[q], p, &fsd[q][0], &fsd[q][1]);
						if (!(d[0] < 1e299 && d[1] < 1e299 && d[2] < 1e299))
							break;
						F[0] = d[0] - d[1]; F[1] = d[0] - d[2];
						res = fabs(F[0]) + fabs(F[1]);
						if (res < bestres) { bestres = res; bp[0] = p[0]; bp[1] = p[1]; br = (d[0] + d[1] + d[2]) / 3; }
						if (res <= 1e-3 * m.c->tol)
							break;
						for (a2 = 0; a2 < 2; a2++)
						{
							double px[2], dd[3], sv[3][2], hs = SM_FD_STEP * m.c->diag;
							for (q = 0; q < 3; q++) { sv[q][0] = fsd[q][0]; sv[q][1] = fsd[q][1]; }
							px[0] = p[0] + (a2 == 0 ? hs : 0); px[1] = p[1] + (a2 == 1 ? hs : 0);
							for (q = 0; q < 3; q++) dd[q] = sm_dist(&m, fs[q], px, &sv[q][0], &sv[q][1]);
							J[a2] = ((dd[0] - dd[1]) - F[0]) / hs;
							J[2 + a2] = ((dd[0] - dd[2]) - F[1]) / hs;
						}
						det = J[0] * J[3] - J[1] * J[2];
						if (!(fabs(det) > 0))
							break;
						p[0] -= (J[3] * F[0] - J[1] * F[1]) / det;
						p[1] -= (J[0] * F[1] - J[2] * F[0]) / det;
					}
					r = br;
					/* equally far within the tolerance, and inside (a radius of 0 is the
					   boundary at a corner, not a junction) */
					if (bestres <= 10 * m.c->tol && br > 100 * m.c->tol)
					{
						/* found already from a neighbouring triangle: the same junction */
						unsigned int z, dup = 0;
						for (z = 0; z < ax->njun && !dup; z++)
							if (hypot(ax->junction[3 * z] - bp[0], ax->junction[3 * z + 1] - bp[1]) <= 100 * m.c->tol)
							{
								bp[0] = ax->junction[3 * z]; bp[1] = ax->junction[3 * z + 1]; r = ax->junction[3 * z + 2];
								dup = 1;
							}
						if (dup)
							;
						else if (!sr_grow((void**)&ax->junction, &ax->capjun, qaws_internal_mul2(3, (size_t)ax->njun + 1), sizeof(double)))
							st = QAWS_STATUS_ALLOCATION_FAILURE;
						else
						{
							ax->junction[3 * ax->njun] = bp[0]; ax->junction[3 * ax->njun + 1] = bp[1]; ax->junction[3 * ax->njun + 2] = r;
							ax->njun++;
							if (r > ax->best[2]) { ax->best[0] = bp[0]; ax->best[1] = bp[1]; ax->best[2] = r; }
						}
						for (q = 0; q < nc && st == QAWS_STATUS_OK; q++)
							st = sm_add_seg(ax, bp, r, cuv[q], crad[q]);
						continue;
					}
				}
				if (nc == 2)
					st = sm_add_seg(ax, cuv[0], crad[0], cuv[1], crad[1]);
				else if (nc == 1)
				{
					/* the axis ending in the triangle between two pieces meeting at a corner (the mesh is finer by the
					   border, where the corner's own label takes over, so the branch stops short, its last crossings in
					   pieces): each such end within two mesh edges of the border joined to the corner, when the corner is
					   within ten of its radii (on a convex corner's bisector the corner is r / sin(half angle) away) */
					double cj[2], a3[3], b3[3];
					if (crad[0] <= 2 * L && sm_joint(&m, cfa[0], cfb[0], cj) && sm_point3(m.c, cuv[0][0], cuv[0][1], a3) == QAWS_STATUS_OK &&
						sm_point3(m.c, cj[0], cj[1], b3) == QAWS_STATUS_OK && sm_d3(a3, b3) <= 10 * crad[0])
						st = sm_add_seg(ax, cuv[0], crad[0], cj, 0);
				}
				(void)w;
			}
		}
	}
	qaws_internal_free(lab); qaws_internal_free(vx3); qaws_internal_free(hash); qaws_internal_free(cr);
	qaws_mesh_2d_destroy(mesh);
	qaws_internal_free(m.f); qaws_internal_free(m.tr);
	qaws_internal_free(loops);
	if (st == QAWS_STATUS_OK && desc && desc->pure)
		st = sm_pure(ax, L);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_medial_axis_destroy(ax);
		return st;
	}
	qaws_pg_end(&pg);
	*out_axis = ax;
	return QAWS_STATUS_OK;
}

void qaws_surface_medial_axis_destroy(qaws_surface_medial_axis* axis)
{
	if (!axis)
		return;
	qaws_internal_free(axis->seg);
	qaws_internal_free(axis->junction);
	qaws_internal_free(axis);
}

unsigned int qaws_surface_medial_axis_get_segment_count(qaws_surface_medial_axis const* axis)
{
	return axis ? axis->nseg : 0;
}

qaws_status qaws_surface_medial_axis_get_segment(qaws_vec2 out_uv[2], qaws_scalar out_radius[2],
	qaws_surface_medial_axis const* axis, unsigned int index)
{
	if (!axis || index >= axis->nseg || !out_uv)
		return QAWS_STATUS_INVALID_ARGUMENT;
	out_uv[0].x = (qaws_scalar)axis->seg[index].uv[0]; out_uv[0].y = (qaws_scalar)axis->seg[index].uv[1];
	out_uv[1].x = (qaws_scalar)axis->seg[index].uv[2]; out_uv[1].y = (qaws_scalar)axis->seg[index].uv[3];
	if (out_radius)
	{
		out_radius[0] = (qaws_scalar)axis->seg[index].r[0];
		out_radius[1] = (qaws_scalar)axis->seg[index].r[1];
	}
	return QAWS_STATUS_OK;
}

unsigned int qaws_surface_medial_axis_get_junction_count(qaws_surface_medial_axis const* axis)
{
	return axis ? axis->njun : 0;
}

qaws_status qaws_surface_medial_axis_get_junction(qaws_vec2* out_uv, qaws_scalar* out_radius,
	qaws_surface_medial_axis const* axis, unsigned int index)
{
	if (!axis || index >= axis->njun || !out_uv)
		return QAWS_STATUS_INVALID_ARGUMENT;
	out_uv->x = (qaws_scalar)axis->junction[3 * index]; out_uv->y = (qaws_scalar)axis->junction[3 * index + 1];
	if (out_radius) *out_radius = (qaws_scalar)axis->junction[3 * index + 2];
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_medial_axis_get_max_inscribed(qaws_vec2* out_centre, qaws_scalar* out_radius,
	qaws_surface_medial_axis const* axis)
{
	if (!axis || !out_centre || !out_radius)
		return QAWS_STATUS_INVALID_ARGUMENT;
	out_centre->x = (qaws_scalar)axis->best[0]; out_centre->y = (qaws_scalar)axis->best[1];
	*out_radius = (qaws_scalar)axis->best[2];
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Mitered skeletons                                                       */
/* ------------------------------------------------------------------------ */

/* an edge: the boundary between two corners, carried on by the geodesics
   leaving its ends along its tangents (the line it moves as) */
typedef struct mk_edge
{
	qaws_curve* cv;
	double lo, hi;
	unsigned int prev, next;
	int convex[2];                  /* the corners at its start and end */
	double corner[5];               /* its start corner: (u, v), point */
	double w;                       /* its speed */
} mk_edge;

/* the signed distance from x to edge e's line: a foot on its left (the
   region's side) from (s, t) or a fan of starts; -1e300 when none lands
   (x right of the line) */
static double mk_dist_raw(qaws_internal_sg_ctx const* c, mk_edge const* e, double const* x, double* s, double* t)
{
	double best = -1e300, x3[3], q3[3], side;
	unsigned int k;
	qaws_scalar tp = 0;
	qaws_vec2 xp;
	qaws_eval_result_2d r;
	if (*t > 0 && qaws_internal_sg_foot(s, t, e->cv, x, 1, e->lo, e->hi, c))
		return *t;
	if (sm_point3(c, x[0], x[1], x3) != QAWS_STATUS_OK)
		return best;
	/* the side first, in (u, v) (the map keeps it): right of the line, none;
	   on it, 0; left, the foot from the nearest point */
	xp.x = (qaws_scalar)x[0]; xp.y = (qaws_scalar)x[1];
	if (qaws_curve_find_closest_parameter_2d(&tp, e->cv, xp) == QAWS_STATUS_OK &&
		qaws_curve_evaluate_2d(&r, e->cv, tp, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1) == QAWS_STATUS_OK && hypot((double)r.d1.x, (double)r.d1.y) > 0)
	{
		side = ((double)r.d1.x * (x[1] - r.position.y) - (double)r.d1.y * (x[0] - r.position.x)) / hypot((double)r.d1.x, (double)r.d1.y);
		if (side < -10 * c->tol)
			return best;
		*s = tp;
		if (side <= 10 * c->tol)
		{
			*t = 0;
			return 0;
		}
		sm_point3(c, r.position.x, r.position.y, q3);
		*t = sm_d3(x3, q3);
		if (qaws_internal_sg_foot(s, t, e->cv, x, 1, e->lo, e->hi, c))
			return *t;
	}
	for (k = 0; k < 8; k++)
	{
		double ss = e->lo + (e->hi - e->lo) * (k + 0.5) / 8, tt;
		qaws_curve_evaluate_2d(&r, e->cv, (qaws_scalar)ss, QAWS_EVAL_FLAG_POSITION);
		sm_point3(c, r.position.x, r.position.y, q3);
		tt = sm_d3(x3, q3);
		if (tt > 0 && qaws_internal_sg_foot(&ss, &tt, e->cv, x, 1, e->lo, e->hi, c) && (best < 0 || tt < best))
		{
			best = tt; *s = ss; *t = tt;
		}
	}
	return best;
}

/* the same over the edge's weight: the time its front sweeps x (*t the distance) */
static double mk_dist(qaws_internal_sg_ctx const* c, mk_edge const* e, double const* x, double* s, double* t)
{
	double d = mk_dist_raw(c, e, x, s, t);
	return d > -1e299 ? d / e->w : d;
}

/* the edge whose front sweeps x first, and when: the least distance among
   the edges whose wedge holds x (at a convex corner nearer its own line
   than its neighbour's, at a reflex one farther); 0xffffffff when none.
   st holds each edge's foot (s, t), carried from call to call.
   shortcut: the wedges alone, against the edges' first neighbours (a front
   cut off by another, or beside a collapsed one, still counts); exact for
   convex polygons, used for a reflex corner only when the wavefront
   (mw_run) fails */
static unsigned int mk_label(qaws_internal_sg_ctx const* c, mk_edge const* e, unsigned int ne, double const* x, double* st, double* d, double* out_t)
{
	unsigned int k, best = 0xffffffffu;
	double bt = 1e300, tol = c->tol;
	for (k = 0; k < ne; k++)
		d[k] = mk_dist(c, &e[k], x, &st[2 * k], &st[2 * k + 1]);
	for (k = 0; k < ne; k++)
	{
		double dp = d[e[k].prev], dn = d[e[k].next];
		if (d[k] < -tol || d[k] >= bt)
			continue;
		if (e[k].convex[0] ? d[k] > dp + tol : d[k] < dp - tol)
			continue;
		if (e[k].convex[1] ? d[k] > dn + tol : d[k] < dn - tol)
			continue;
		best = k; bt = d[k];
	}
	*out_t = bt;
	return best;
}

/* an edge's line sampled: n points (its parameters, (u, v) and on the surface), a 3D step within L / 2 */
typedef struct mk_poly
{
	unsigned int n;
	double* s;                      /* n parameters, then n (u, v), then n points */
	double step;                    /* the mean (u, v) step */
} mk_poly;

static qaws_status mk_poly_build(qaws_internal_sg_ctx const* c, mk_edge const* e, double L, mk_poly* out)
{
	double len = 0, prev[3] = { 0, 0, 0 };
	unsigned int k, n;
	qaws_eval_result_2d r;
	out->n = 0, out->s = NULL;
	for (k = 0; k <= 64; k++)
	{
		double q[3];
		qaws_curve_evaluate_2d(&r, e->cv, (qaws_scalar)(e->lo + (e->hi - e->lo) * k / 64), QAWS_EVAL_FLAG_POSITION);
		sm_point3(c, r.position.x, r.position.y, q);
		if (k)
			len += sm_d3(prev, q);
		memcpy(prev, q, sizeof prev);
	}
	n = (unsigned int)fmin(8192, fmax(16, ceil(2 * len / L))) + 1;
	out->s = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), 6 * (size_t)n));
	if (!out->s)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = 0; k < n; k++)
	{
		double const t = e->lo + (e->hi - e->lo) * k / (n - 1);
		qaws_curve_evaluate_2d(&r, e->cv, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION);
		out->s[k] = t, out->s[n + 2 * k] = r.position.x, out->s[n + 2 * k + 1] = r.position.y;
		sm_point3(c, r.position.x, r.position.y, out->s + 3 * n + 3 * k);
	}
	out->n = n;
	out->step = 0;
	for (k = 0; k + 1 < n; k++)
		out->step += hypot(out->s[n + 2 * k + 2] - out->s[n + 2 * k], out->s[n + 2 * k + 3] - out->s[n + 2 * k + 1]) / (n - 1);
	return QAWS_STATUS_OK;
}

/* the straight distance from x3 to an edge's sampled line, its nearest parameter, and whether that is a decided side:
   *side +1 left (the region's), -1 right, 0 undecided (within 2 L of the line, at its ends, or across a seam) */
static double mk_poly_est(mk_poly const* P, double const* x, double const* x3, double L, double* out_s, int* side)
{
	unsigned int const n = P->n;
	double const* uv = P->s + n, *q = P->s + 3 * n;
	double best = 1e300, bf = 0, a[2], b[2], du, dv, cr;
	unsigned int k, bk = 0;
	for (k = 0; k + 1 < n; k++)
	{
		double const* p0 = q + 3 * k, *p1 = q + 3 * k + 3;
		double d[3], w[3], dd = 0, f = 0, g = 0;
		unsigned int z;
		for (z = 0; z < 3; z++)
			d[z] = p1[z] - p0[z], w[z] = x3[z] - p0[z], dd += d[z] * d[z], f += d[z] * w[z];
		f = dd > 0 ? fmin(1, fmax(0, f / dd)) : 0;
		for (z = 0; z < 3; z++)
			g += (w[z] - f * d[z]) * (w[z] - f * d[z]);
		if (g < best)
			best = g, bk = k, bf = f;
	}
	best = sqrt(best);
	*out_s = P->s[bk] + bf * (P->s[bk + 1] - P->s[bk]);
	a[0] = uv[2 * bk], a[1] = uv[2 * bk + 1], b[0] = uv[2 * bk + 2], b[1] = uv[2 * bk + 3];
	du = b[0] - a[0], dv = b[1] - a[1];
	cr = du * (x[1] - a[1]) - dv * (x[0] - a[0]);
	*side = cr > 0 ? 1 : -1;
	/* (near the line, at its ends, or a step across a seam: undecided) */
	if (best <= 2 * L || (bk == 0 && bf <= 0) || (bk + 2 == n && bf >= 1) || hypot(du, dv) > 8 * P->step)
		*side = 0;
	return best;
}

/* a label as its class's: the first edge on its geodesic (rep), none kept as it is */
static unsigned int mk_rep(unsigned int const* rep, unsigned int k)
{
	return k < 0xfffffffeu ? rep[k] : k;
}

#define MK_REFS 256u   /* the solved vertices kept for the labels' intervals */

/* a comparison of two times known within intervals ([lo, hi], -1e300 for an edge with x on its right): +1 a > b, -1
   a < b, 0 undecided */
static int mk_cmp(double alo, double ahi, double blo, double bhi)
{
	return alo > bhi ? 1 : ahi < blo ? -1 : 0;
}

/* mk_label from intervals of the times (lo, hi per edge): the same choices when each is decided by them, 0xfffffffe
   when one is not (solve it) */
static unsigned int mk_label_iv(mk_edge const* e, unsigned int ne, double const* lo, double const* hi)
{
	unsigned int k, best = 0xffffffffu;
	for (k = 0; k < ne; k++)
	{
		unsigned int const pv = e[k].prev, nx = e[k].next;
		int c;
		if (hi[k] < 0)
			continue;
		if (lo[k] < 0)
			return 0xfffffffeu;
		if (best != 0xffffffffu)
		{
			c = mk_cmp(lo[k], hi[k], lo[best], hi[best]);
			if (c == 0)
				return 0xfffffffeu;
			if (c > 0)
				continue;
		}
		c = mk_cmp(lo[k], hi[k], lo[pv], hi[pv]);
		if (c == 0)
			return 0xfffffffeu;
		if (e[k].convex[0] ? c > 0 : c < 0)
			continue;
		c = mk_cmp(lo[k], hi[k], lo[nx], hi[nx]);
		if (c == 0)
			return 0xfffffffeu;
		if (e[k].convex[1] ? c > 0 : c < 0)
			continue;
		best = k;
	}
	return best == 0xffffffffu ? 0xfffffffeu : best;
}

/* the uv curve of the geodesic from p along d (reversed: arriving at p),
   as long as it stays in the domain up to len (halved till it does) */
static qaws_curve* mk_ray(qaws_surface const* s, qaws_vec2 p, qaws_vec2 d, double len, int reversed)
{
	unsigned int k;
	for (k = 0; k < 8; k++, len *= 0.5)
	{
		qaws_surface_curve* sc = NULL;
		qaws_curve *a = NULL, *b = NULL;
		qaws_range rg;
		if (qaws_surface_curve_create_geodesic_ray(&sc, s, p, d, (qaws_scalar)len, 0) != QAWS_STATUS_OK)
			continue;
		rg = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(sc));
		if (qaws_curve_extract(&a, qaws_surface_curve_get_uv(sc), rg.min_value, rg.max_value) == QAWS_STATUS_OK && reversed)
		{
			qaws_curve_reverse(&b, a);
			qaws_curve_destroy(a);
			a = b;
		}
		qaws_surface_curve_destroy(sc);
		if (a)
			return a;
	}
	return NULL;
}

/* the labels of a region whose corners all turn toward it (convex): there the edge sweeping a point first is the edge
   whose line is nearest it, as for a medial axis of the lines. Conormal geodesics traced from samples of each line (its
   edge and rays, h apart, run to D while in the region's box) label each vertex with the nearest traced point's edge
   (and its foot, the seed); then every vertex at an edge of the mesh whose ends' labels differ is solved (mk_label),
   again until none changes: a traced label is off within a step or so of where the labels change, never elsewhere */
static qaws_status mk_label_traced(qaws_internal_sg_ctx const* c, mk_edge const* E, unsigned int ne, qaws_mesh_2d const* mesh, double L,
	double D, unsigned int* lab, double* vst, double* dd, qaws_pg* pg)
{
	unsigned int const nv = qaws_mesh_2d_get_vertex_count(mesh), nt = qaws_mesh_2d_get_triangle_count(mesh);
	double const h = 0.5 * L;
	double box[4] = { 1e300, -1e300, 1e300, -1e300 }, mu, mv;
	unsigned char* solved = (unsigned char*)qaws_internal_zalloc(nv + 1, 1);
	sm_ctx m;
	unsigned int i, k, pass;
	qaws_status st = QAWS_STATUS_OK;
	memset(&m, 0, sizeof m);
	m.c = c;
	m.cell = 2 * h;
	m.f = (sm_feature*)qaws_internal_zalloc(ne + 1, sizeof(sm_feature));
	if (!solved || !m.f)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = 0; k < ne && st == QAWS_STATUS_OK; k++)
		m.f[k].cv = E[k].cv, m.f[k].lo = E[k].lo, m.f[k].hi = E[k].hi, m.f[k].w = E[k].w;
	m.nf = ne;
	for (i = 0; i < nv; i++)
	{
		qaws_vec2 const w = qaws_mesh_2d_get_vertex(mesh, i);
		box[0] = fmin(box[0], w.x), box[1] = fmax(box[1], w.x), box[2] = fmin(box[2], w.y), box[3] = fmax(box[3], w.y);
	}
	mu = 0.05 * (box[1] - box[0]) + 1e-12, mv = 0.05 * (box[3] - box[2]) + 1e-12;
	box[0] -= mu, box[1] += mu, box[2] -= mv, box[3] += mv;
	/* the traces */
	for (k = 0; k < ne && st == QAWS_STATUS_OK; k++)
	{
		double len = 0, prev[3] = { 0, 0, 0 }, cur[3];
		unsigned int n, q;
		for (q = 0; q <= 64; q++)
		{
			qaws_eval_result_2d r;
			qaws_curve_evaluate_2d(&r, E[k].cv, (qaws_scalar)(E[k].lo + (E[k].hi - E[k].lo) * q / 64), QAWS_EVAL_FLAG_POSITION);
			sm_point3(c, r.position.x, r.position.y, cur);
			if (q) len += sm_d3(prev, cur);
			memcpy(prev, cur, sizeof prev);
		}
		n = (unsigned int)fmin(20000, fmax(2, ceil(len / h)));
		for (q = 0; q <= n && st == QAWS_STATUS_OK; q++)
		{
			double y[4], t = 0, sq = E[k].lo + (E[k].hi - E[k].lo) * q / n;
			if (QAWS_PG_STEP(pg, q))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			if (qaws_internal_sg_conormal(y, E[k].cv, sq, 1, c) != QAWS_STATUS_OK)
				continue;
			while (st == QAWS_STATUS_OK && t <= D && y[0] >= box[0] && y[0] <= box[1] && y[1] >= box[2] && y[1] <= box[3])
			{
				st = sm_add_trace(&m, y, k, sq, t);
				if (st != QAWS_STATUS_OK || qaws_internal_sg_integrate(y, h, c) != QAWS_STATUS_OK)
					break;
				t += h;
			}
		}
	}
	for (i = 0; i < m.ntr; i++)
		for (k = 0; k < 3; k++)
			m.tr[i].cell[k] = (long long)floor(m.tr[i].x[k] / m.cell);
	if (st == QAWS_STATUS_OK)
		qsort(m.tr, m.ntr, sizeof(sm_trace), sm_trace_cmp);
	/* the labels from the traces, the foot of the nearest one the seed of its edge */
	for (i = 0; i < nv && st == QAWS_STATUS_OK; i++)
	{
		qaws_vec2 const w = qaws_mesh_2d_get_vertex(mesh, i);
		double x3[3];
		sm_label lb;
		if (QAWS_PG_STEP(pg, i))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		if (sm_point3(c, w.x, w.y, x3) == QAWS_STATUS_OK && sm_nearest(&m, x3, &lb))
		{
			lab[i] = lb.f;
			vst[2 * ne * i + 2 * lb.f] = lb.s, vst[2 * ne * i + 2 * lb.f + 1] = lb.t;
		}
		else
		{
			double x[2], tm;
			x[0] = w.x, x[1] = w.y;
			lab[i] = mk_label(c, E, ne, x, vst + 2 * ne * i, dd, &tm);
			solved[i] = 1;
		}
	}
	/* the vertices about a change of label solved, until none changes */
	for (pass = 0, k = 1; k && pass < 64 && st == QAWS_STATUS_OK; pass++)
	{
		k = 0;
		for (i = 0; i < nt && st == QAWS_STATUS_OK; i++)
		{
			unsigned int v[3], e;
			qaws_mesh_2d_get_triangle(v, mesh, i);
			for (e = 0; e < 3; e++)
			{
				unsigned int const a = v[e], b = v[(e + 1) % 3], z0 = a, z1 = b;
				unsigned int zz;
				if (lab[a] == lab[b])
					continue;
				for (zz = 0; zz < 2; zz++)
				{
					unsigned int const z = zz ? z1 : z0, o = zz ? z0 : z1;
					qaws_vec2 const w = qaws_mesh_2d_get_vertex(mesh, z);
					double x[2], tm, *seed = vst + 2 * ne * z;
					unsigned int got;
					if (solved[z])
						continue;
					/* (the other end's feet a seed for the edges this one has none for) */
					{
						unsigned int q;
						for (q = 0; q < ne; q++)
							if (!(seed[2 * q + 1] > 0))
								seed[2 * q] = vst[2 * ne * o + 2 * q], seed[2 * q + 1] = vst[2 * ne * o + 2 * q + 1];
					}
					x[0] = w.x, x[1] = w.y;
					got = mk_label(c, E, ne, x, seed, dd, &tm);
					solved[z] = 1;
					if (got != lab[z])
						lab[z] = got, k++;
				}
			}
		}
	}
	qaws_internal_free(m.tr), qaws_internal_free(m.f), qaws_internal_free(solved);
	return st;
}

/* ---- the wavefront: each vertex where its two fronts arrive together, events changing who neighbours whom ---- */

/* a piece of the wavefront: the part of an edge's front between two vertices; v its end vertex (between it and the
   next piece) */
typedef struct mw_vertex
{
	double uv[2];
	double sa, ta, sb, tb;          /* feet (parameter, distance) on this piece's line and on the next's */
	double vel[2];                  /* (u, v) per unit of time */
	double last[3];                 /* the last point recorded: (u, v), time */
	int flat;                       /* between collinear fronts the same way: no skeleton, carried along the conormal */
	int anti;                       /* between parallel fronts facing each other: they meet along their overlap */
	int fast;                       /* its speed without bound (fronts nearly parallel where nearest): traced, its way vel's */
	unsigned int born;              /* the third edge of the junction it started at (none: 0xffffffff), not met again there */
	double born_uv[2];              /* that junction */
} mw_vertex;

typedef struct mw_piece
{
	unsigned int e, prev, next;
	int alive;
	mw_vertex v;
} mw_piece;

typedef struct mw_ctx
{
	qaws_internal_sg_ctx const* c;
	mk_edge const* E;
	mk_poly* poly;
	unsigned int ne;
	mw_piece* p;
	unsigned int np, capp;
	double L, hs, res, eps;         /* resolution, difference step, Newton residual, a length that is none */
	qaws_surface_medial_axis* ax;
} mw_ctx;

#if QAWS_SCALAR_IS_FLOAT
#define MW_PARALLEL 1e-4   /* fronts whose directions' sine is below this are parallel */
#define MW_TIE 1e-4        /* two overlaps of facing fronts this near in length (relative) are as long */
#define MW_GROW 1e-4       /* a time growing less than this (of the resolution) along a quarter of it does not grow */
#else
#define MW_PARALLEL 1e-7
#define MW_TIE 1e-9
#define MW_GROW 0
#endif

static double mw_time(mw_ctx const* w, unsigned int e, double const* x, double* s, double* t)
{
	return mk_dist(w->c, &w->E[e], x, s, t);
}

static double mw_d3(mw_ctx const* w, double const* a, double const* b)
{
	double p[3], q[3];
	if (sm_point3(w->c, a[0], a[1], p) != QAWS_STATUS_OK || sm_point3(w->c, b[0], b[1], q) != QAWS_STATUS_OK)
		return 1e300;
	return sm_d3(p, q);
}

/* where the fronts of edges ea and eb arrive at time t: Newton in (u, v) from uv, the feet as seeds; 1 when settled */
static int mw_solve(mw_ctx const* w, unsigned int ea, unsigned int eb, double t, mw_vertex* v)
{
	double x[2], s[4], F[2], res = 1e300;
	unsigned int it;
	x[0] = v->uv[0], x[1] = v->uv[1];
	s[0] = v->sa, s[1] = v->ta, s[2] = v->sb, s[3] = v->tb;
	for (it = 0; it < 40; it++)
	{
		double J[4], det, dx[2], lam = 1;
		unsigned int a2, k;
		if (it == 0)
		{
			double fa = mw_time(w, ea, x, &s[0], &s[1]), fb = mw_time(w, eb, x, &s[2], &s[3]);
			if (!(fa > -1e299 && fb > -1e299))
				return 0;
			F[0] = fa - t, F[1] = fb - t;
			res = fabs(F[0]) + fabs(F[1]);
		}
		if (res <= w->res)
			break;
		for (a2 = 0; a2 < 2; a2++)
		{
			double px[2], s2[4], ga, gb;
			memcpy(s2, s, sizeof s2);
			px[0] = x[0] + (a2 == 0 ? w->hs : 0), px[1] = x[1] + (a2 == 1 ? w->hs : 0);
			ga = mw_time(w, ea, px, &s2[0], &s2[1]), gb = mw_time(w, eb, px, &s2[2], &s2[3]);
			if (!(ga > -1e299 && gb > -1e299))
				return 0;
			J[a2] = (ga - t - F[0]) / w->hs, J[2 + a2] = (gb - t - F[1]) / w->hs;
		}
		det = J[0] * J[3] - J[1] * J[2];
		if (!(fabs(det) > 0))
			return 0;
		dx[0] = -(J[3] * F[0] - J[1] * F[1]) / det, dx[1] = -(J[0] * F[1] - J[2] * F[0]) / det;
		/* (damped: halved till the residual drops) */
		for (k = 0; k < 12; k++, lam *= 0.5)
		{
			double px[2], s2[4], fa, fb, r2;
			memcpy(s2, s, sizeof s2);
			px[0] = x[0] + lam * dx[0], px[1] = x[1] + lam * dx[1];
			fa = mw_time(w, ea, px, &s2[0], &s2[1]), fb = mw_time(w, eb, px, &s2[2], &s2[3]);
			if (!(fa > -1e299 && fb > -1e299))
				continue;
			r2 = fabs(fa - t) + fabs(fb - t);
			if (r2 < res)
			{
				x[0] = px[0], x[1] = px[1];
				memcpy(s, s2, sizeof s);
				F[0] = fa - t, F[1] = fb - t;
				res = r2;
				break;
			}
		}
		if (k == 12)
			break;
	}
	if (!(res <= 1e3 * w->res))
		return 0;
	v->uv[0] = x[0], v->uv[1] = x[1];
	v->sa = s[0], v->ta = s[1], v->sb = s[2], v->tb = s[3];
	return 1;
}

/* the point equally far in time from three edges' lines, Newton from uv (feet seeds s, 6); 1 when settled */
static int mw_triple(mw_ctx const* w, unsigned int const* e3, double* uv, double* s, double* out_t)
{
	double p[2], bp[2], bres = 1e300, bt = 0;
	unsigned int it, q, a2;
	p[0] = uv[0], p[1] = uv[1];
	for (it = 0; it < 30; it++)
	{
		double d3[3], F[2], J[4], det, res;
		for (q = 0; q < 3; q++)
			d3[q] = mw_time(w, e3[q], p, &s[2 * q], &s[2 * q + 1]);
		if (!(d3[0] > -1e299 && d3[1] > -1e299 && d3[2] > -1e299))
			break;
		F[0] = d3[0] - d3[1], F[1] = d3[0] - d3[2];
		res = fabs(F[0]) + fabs(F[1]);
		if (res < bres)
			bres = res, bp[0] = p[0], bp[1] = p[1], bt = (d3[0] + d3[1] + d3[2]) / 3;
		if (res <= w->res)
			break;
		for (a2 = 0; a2 < 2; a2++)
		{
			double px[2], e[3], s2[6];
			memcpy(s2, s, sizeof s2);
			px[0] = p[0] + (a2 == 0 ? w->hs : 0), px[1] = p[1] + (a2 == 1 ? w->hs : 0);
			for (q = 0; q < 3; q++)
				e[q] = mw_time(w, e3[q], px, &s2[2 * q], &s2[2 * q + 1]);
			J[a2] = ((e[0] - e[1]) - F[0]) / w->hs, J[2 + a2] = ((e[0] - e[2]) - F[1]) / w->hs;
		}
		det = J[0] * J[3] - J[1] * J[2];
		if (!(fabs(det) > 0))
			break;
		p[0] -= (J[3] * F[0] - J[1] * F[1]) / det, p[1] -= (J[0] * F[1] - J[2] * F[0]) / det;
		/* (only near the start: a far root is another meeting) */
		if (mw_d3(w, p, uv) > 4 * w->L)
			break;
	}
	if (!(bres <= 1e3 * w->res))
		return 0;
	uv[0] = bp[0], uv[1] = bp[1], *out_t = bt;
	return 1;
}

/* the vertex's velocity in (u, v) per unit of time from its two fronts' directions there (v.n = weight in the
   surface's metric): 0, 1 for collinear fronts the same way, 2 for parallel fronts facing each other, -1 on failure;
   cosab (may be NULL) the cosine between the fronts' directions, na a's direction as a covector (G n) */
static int mw_velocity(mw_ctx const* w, unsigned int ea, unsigned int eb, mw_vertex* v, double* cosab, double* na)
{
	double ya[4], yb[4], g[3], a[2], b[2], det, sn, dot, wa = w->E[ea].w, wb = w->E[eb].w;
	if (qaws_internal_sg_conormal(ya, w->E[ea].cv, v->sa, 1, w->c) != QAWS_STATUS_OK ||
		(v->ta > 0 && qaws_internal_sg_integrate(ya, v->ta, w->c) != QAWS_STATUS_OK) ||
		qaws_internal_sg_conormal(yb, w->E[eb].cv, v->sb, 1, w->c) != QAWS_STATUS_OK ||
		(v->tb > 0 && qaws_internal_sg_integrate(yb, v->tb, w->c) != QAWS_STATUS_OK) ||
		qaws_internal_sg_metric(g, NULL, v->uv[0], v->uv[1], w->c) != QAWS_STATUS_OK)
		return -1;
	a[0] = g[0] * ya[2] + g[1] * ya[3], a[1] = g[1] * ya[2] + g[2] * ya[3];
	b[0] = g[0] * yb[2] + g[1] * yb[3], b[1] = g[1] * yb[2] + g[2] * yb[3];
	det = a[0] * b[1] - a[1] * b[0];
	sn = det / sqrt(fmax(g[0] * g[2] - g[1] * g[1], 1e-300));
	dot = a[0] * yb[2] + a[1] * yb[3];
	if (cosab)
		*cosab = dot, na[0] = a[0], na[1] = a[1];
	if (fabs(sn) <= MW_PARALLEL)
	{
		v->vel[0] = ya[2] * wa, v->vel[1] = ya[3] * wa;
		return dot > 0 ? 1 : 2;
	}
	v->vel[0] = (wa * b[1] - wb * a[1]) / det, v->vel[1] = (wb * a[0] - wa * b[0]) / det;
	return 0;
}

/* y put on the curve where edges ea and eb arrive together: Newton on the difference of the times along its gradient
   (feet seeds s, 4); its time, or -1e300 when it does not settle */
static double mw_project(mw_ctx const* w, unsigned int ea, unsigned int eb, double* y, double* s)
{
	unsigned int k;
	for (k = 0; k < 8; k++)
	{
		double g, gu, gv, q[2], s2[4], gg;
		memcpy(s2, s, sizeof s2);
		g = mw_time(w, ea, y, &s[0], &s[1]) - mw_time(w, eb, y, &s[2], &s[3]);
		if (!(fabs(g) < 1e299))
			return -1e300;
		if (fabs(g) <= w->res)
			return mw_time(w, ea, y, &s[0], &s[1]);
		q[0] = y[0] + w->hs, q[1] = y[1];
		gu = (mw_time(w, ea, q, &s2[0], &s2[1]) - mw_time(w, eb, q, &s2[2], &s2[3]) - g) / w->hs;
		memcpy(s2, s, sizeof s2);
		q[0] = y[0], q[1] = y[1] + w->hs;
		gv = (mw_time(w, ea, q, &s2[0], &s2[1]) - mw_time(w, eb, q, &s2[2], &s2[3]) - g) / w->hs;
		gg = gu * gu + gv * gv;
		if (!(gg > 0))
			return -1e300;
		y[0] -= g * gu / gg, y[1] -= g * gv / gg;
	}
	return fabs(mw_time(w, ea, y, &s[0], &s[1]) - mw_time(w, eb, y, &s[2], &s[3])) <= 1e3 * w->res ? mw_time(w, ea, y, &s[0], &s[1]) : -1e300;
}

/* the vertex moved along the curve where its two fronts arrive together (time equal on both) from where it is, the way
   of its velocity, in steps of an eighth of the resolution on the surface, till the time reaches t1, then placed there by
   bisection, every point put back on the curve; for a vertex whose speed has no bound (fronts nearly parallel where
   they are nearest), 1 when reached */
static int mw_trace(mw_ctx const* w, unsigned int ea, unsigned int eb, double t1, mw_vertex* v)
{
	double x[2], dir[2], s[4], tx, h, n, x3[3], y3[3];
	unsigned int step;
	x[0] = v->uv[0], x[1] = v->uv[1];
	s[0] = v->sa, s[1] = v->ta, s[2] = v->sb, s[3] = v->tb;
	n = hypot(v->vel[0], v->vel[1]);
	if (!(n > 0))
		return 0;
	dir[0] = v->vel[0] / n, dir[1] = v->vel[1] / n;
	tx = mw_time(w, ea, x, &s[0], &s[1]);
	/* (the (u, v) step a resolution's eighth on the surface) */
	{
		double y[2];
		y[0] = x[0] + 1e-4 * dir[0], y[1] = x[1] + 1e-4 * dir[1];
		if (sm_point3(w->c, x[0], x[1], x3) != QAWS_STATUS_OK || sm_point3(w->c, y[0], y[1], y3) != QAWS_STATUS_OK || !(sm_d3(x3, y3) > 0))
			return 0;
		h = 0.125 * w->L * 1e-4 / sm_d3(x3, y3);
	}
	for (step = 0; step < 64; step++)
	{
		double y[2], sy[4], ty, lo = 0, hi = 1, best[2], sb[4];
		unsigned int it;
		memcpy(sy, s, sizeof sy);
		y[0] = x[0] + h * dir[0], y[1] = x[1] + h * dir[1];
		ty = mw_project(w, ea, eb, y, sy);
		if (!(ty > -1e299) || ty < tx - 1e3 * w->res)
			return 0;
		if (ty < t1)
		{
			double const du = y[0] - x[0], dv = y[1] - x[1], dn = hypot(du, dv);
			if (dn > 0)
				dir[0] = du / dn, dir[1] = dv / dn;
			x[0] = y[0], x[1] = y[1], tx = ty;
			memcpy(s, sy, sizeof s);
			continue;
		}
		/* (t1 between x and y: bisection along the chord, each point put back on the curve) */
		best[0] = y[0], best[1] = y[1];
		memcpy(sb, sy, sizeof sb);
		for (it = 0; it < 40 && fabs(ty - t1) > w->res; it++)
		{
			double const f = 0.5 * (lo + hi);
			double m[2], sm[4], tm;
			m[0] = x[0] + f * (y[0] - x[0]), m[1] = x[1] + f * (y[1] - x[1]);
			memcpy(sm, s, sizeof sm);
			tm = mw_project(w, ea, eb, m, sm);
			if (!(tm > -1e299))
				return 0;
			if (tm < t1)
				lo = f;
			else
				hi = f;
			best[0] = m[0], best[1] = m[1], ty = tm;
			memcpy(sb, sm, sizeof sb);
		}
		v->uv[0] = best[0], v->uv[1] = best[1];
		v->sa = sb[0], v->ta = sb[1], v->sb = sb[2], v->tb = sb[3];
		return 1;
	}
	return 0;
}

/* the vertex at the end of piece i moved to time t1 from where it was at t0 (its velocity the guess) */
static int mw_advance(mw_ctx const* w, unsigned int i, double t0, double t1, mw_vertex* v)
{
	unsigned int const ea = w->p[i].e, eb = w->p[w->p[i].next].e;
	if (v->flat)
	{
		/* carried along a's conormal from its foot, b's foot found there */
		double y[4];
		if (qaws_internal_sg_conormal(y, w->E[ea].cv, v->sa, 1, w->c) != QAWS_STATUS_OK ||
			(t1 > 0 && qaws_internal_sg_integrate(y, t1 * w->E[ea].w, w->c) != QAWS_STATUS_OK))
			return 0;
		v->uv[0] = y[0], v->uv[1] = y[1], v->ta = t1 * w->E[ea].w;
		return mw_time(w, eb, v->uv, &v->sb, &v->tb) > -1e299;
	}
	if (v->fast)
		return t1 <= t0 || mw_trace(w, ea, eb, t1, v);
	{
		/* (not against its velocity: near-parallel fronts meet on two branches, Newton may jump to the other; then the
		   bisector traced) */
		mw_vertex g = *v;
		double du, dv, dd, vv;
		g.uv[0] += g.vel[0] * (t1 - t0), g.uv[1] += g.vel[1] * (t1 - t0);
		if (mw_solve(w, ea, eb, t1, &g))
		{
			du = g.uv[0] - v->uv[0], dv = g.uv[1] - v->uv[1];
			dd = du * v->vel[0] + dv * v->vel[1];
			vv = hypot(du, dv) * hypot(v->vel[0], v->vel[1]);
			if (dd >= -0.5 * vv || mw_d3(w, v->uv, g.uv) <= w->eps)
			{
				*v = g;
				return 1;
			}
		}
		return mw_trace(w, ea, eb, t1, v);
	}
}

/* the length of piece i along its line (parameter): its start vertex's foot to its end vertex's */
static double mw_len(mw_ctx const* w, mw_vertex const* vs, unsigned int i)
{
	if (!vs)
		return w->p[i].v.sa - w->p[w->p[i].prev].v.sb;
	return vs[i].sa - vs[w->p[i].prev].sb;
}

static qaws_status mw_junction(mw_ctx* w, double const* uv, double t)
{
	qaws_surface_medial_axis* ax = w->ax;
	unsigned int q;
	for (q = 0; q < ax->njun; q++)
		if (hypot(ax->junction[3 * q] - uv[0], ax->junction[3 * q + 1] - uv[1]) <= 100 * w->c->tol)
			return QAWS_STATUS_OK;
	if (!sr_grow((void**)&ax->junction, &ax->capjun, qaws_internal_mul2(3, (size_t)ax->njun + 1), sizeof(double)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	ax->junction[3 * ax->njun] = uv[0], ax->junction[3 * ax->njun + 1] = uv[1], ax->junction[3 * ax->njun + 2] = t;
	ax->njun++;
	if (t > ax->best[2])
		ax->best[0] = uv[0], ax->best[1] = uv[1], ax->best[2] = t;
	return QAWS_STATUS_OK;
}

/* the path of a vertex from its last recorded point to uv at time t */
static qaws_status mw_record(mw_ctx* w, mw_vertex* v, double const* uv, double t)
{
	qaws_status st = QAWS_STATUS_OK;
	if (!v->flat && mw_d3(w, v->last, uv) > w->eps)
		st = sm_add_seg(w->ax, v->last, v->last[2], uv, t);
	if (t > w->ax->best[2])
		w->ax->best[0] = uv[0], w->ax->best[1] = uv[1], w->ax->best[2] = t;
	v->last[0] = uv[0], v->last[1] = uv[1], v->last[2] = t;
	return st;
}

static unsigned int mw_new_piece(mw_ctx* w)
{
	if (!sr_grow((void**)&w->p, &w->capp, (size_t)w->np + 1, sizeof(mw_piece)))
		return 0xffffffffu;
	memset(&w->p[w->np], 0, sizeof(mw_piece));
	return w->np++;
}

/* the vertex at the end of piece i set up anew at uv (its feet as given): recorded from there, its kind and velocity */
/* the time on the curve where the fronts at piece i's end arrive together, a quarter of the resolution from uv along
   dir ((u, v), unit), grows past t: 1; stays (parallel fronts, as far apart all along): 0; -1 on failure */
static int mw_grows(mw_ctx const* w, unsigned int i, double const* uv, double const* dir, double t, mw_vertex const* v)
{
	double y[2], sy[4], x3[3], y3[3], hh, ty;
	y[0] = uv[0] + 1e-4 * dir[0], y[1] = uv[1] + 1e-4 * dir[1];
	if (sm_point3(w->c, uv[0], uv[1], x3) != QAWS_STATUS_OK || sm_point3(w->c, y[0], y[1], y3) != QAWS_STATUS_OK || !(sm_d3(x3, y3) > 0))
		return -1;
	hh = 0.25 * w->L * 1e-4 / sm_d3(x3, y3);
	y[0] = uv[0] + hh * dir[0], y[1] = uv[1] + hh * dir[1];
	sy[0] = v->sa, sy[1] = v->ta, sy[2] = v->sb, sy[3] = v->tb;
	ty = mw_project(w, w->p[i].e, w->p[w->p[i].next].e, y, sy);
	if (!(ty > -1e299))
		return -1;
	return ty > t + 1e3 * w->res + MW_GROW * w->L;
}

static int mw_restart(mw_ctx* w, unsigned int i, double const* uv, double t)
{
	mw_vertex* v = &w->p[i].v;
	double cosab = 0, na[2] = { 0, 0 };
	int kind;
	v->uv[0] = uv[0], v->uv[1] = uv[1];
	v->last[0] = uv[0], v->last[1] = uv[1], v->last[2] = t;
	v->born = 0xffffffffu;
	v->born_uv[0] = uv[0], v->born_uv[1] = uv[1];
	kind = mw_velocity(w, w->p[i].e, w->p[w->p[i].next].e, v, &cosab, na);
	v->flat = kind == 1, v->anti = kind == 2, v->fast = 0;
	if (kind == 0 && cosab < -0.99)
	{
		/* (fronts nearly opposite: their meeting point moves fast and either way to first order, two branches near where
		   they are nearest; facing each other (b's part on a's side) it runs toward the two parts, back to back away) */
		double const* q = w->p[w->p[i].prev].v.uv;
		double const* r = w->p[w->p[i].next].v.uv;
		double const body[2] = { q[0] + r[0] - 2 * uv[0], q[1] + r[1] - 2 * uv[1] };
		int const facing = na[0] * (r[0] - q[0]) + na[1] * (r[1] - q[1]) > 0;
		double const toward = v->vel[0] * body[0] + v->vel[1] * body[1];
		if (facing ? toward < 0 : toward > 0)
			v->vel[0] = -v->vel[0], v->vel[1] = -v->vel[1];
		v->fast = 1;
		/* (facing and as far apart all along their overlap, as latitudes of a torus: they meet along it at once, zipped) */
		if (facing)
		{
			double const n = hypot(v->vel[0], v->vel[1]);
			double const dir[2] = { v->vel[0] / n, v->vel[1] / n };
			if (n > 0 && mw_grows(w, i, uv, dir, t, v) == 0)
				v->fast = 0, v->anti = 1;
		}
	}
	return kind;
}

/* the fronts of the pieces facing each other at the end of piece a (they meet along their overlap at once): the overlap
   is a ridge at time t, the shorter piece gone, the other's end at the ridge's far end */
static qaws_status mw_zip(mw_ctx* w, unsigned int a, double t, int* changed)
{
	mw_piece* p = w->p;
	unsigned int const n = p[a].next, z = p[a].prev, m = p[n].next;
	double const* x = p[a].v.uv;
	double q[2], r[2], dq, dr;
	qaws_status st;
	q[0] = p[z].v.uv[0], q[1] = p[z].v.uv[1];
	r[0] = p[n].v.uv[0], r[1] = p[n].v.uv[1];
	dq = mw_d3(w, x, q), dr = mw_d3(w, x, r);
	if (fmin(dq, dr) > w->eps && ((st = sm_add_seg(w->ax, x, t, dq <= dr ? q : r, t)) != QAWS_STATUS_OK ||
		(st = mw_junction(w, dq <= dr ? q : r, t)) != QAWS_STATUS_OK))
		return st;
	if (fabs(dq - dr) <= MW_TIE * fmax(dq, dr) + w->eps && z != n && m != a)
	{
		/* as long: both gone, z's end vertex now between z and m, at q */
		double s = p[n].v.sb, tt = p[n].v.tb;
		if (!(mw_time(w, p[m].e, q, &s, &tt) > -1e299))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		p[a].alive = 0, p[n].alive = 0;
		p[z].next = m, p[m].prev = z;
		p[z].v.sb = s, p[z].v.tb = tt;
		if (z != m && mw_restart(w, z, q, t) < 0)
			return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	else if (dq <= dr)
	{
		/* a gone: z's end vertex now between z and n, at q */
		double s = p[a].v.sb, tt = p[a].v.tb;
		if (!(mw_time(w, p[n].e, q, &s, &tt) > -1e299))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		p[a].alive = 0;
		p[z].next = n, p[n].prev = z;
		p[z].v.sb = s, p[z].v.tb = tt;
		if (mw_restart(w, z, q, t) < 0)
			return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	else
	{
		/* n gone: a's end vertex now between a and m, at r */
		double s = p[a].v.sa, tt = p[a].v.ta;
		if (!(mw_time(w, p[a].e, r, &s, &tt) > -1e299))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		p[n].alive = 0;
		p[a].next = m, p[m].prev = a;
		p[a].v.sa = s, p[a].v.ta = tt, p[a].v.sb = p[n].v.sb, p[a].v.tb = p[n].v.tb;
		if (mw_restart(w, a, r, t) < 0)
			return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	*changed = 1;
	return QAWS_STATUS_OK;
}

/* piece i collapsed at uv (its two vertices met there) at time t: gone, its neighbours meeting there */
static qaws_status mw_collapse(mw_ctx* w, unsigned int i, double const* uv, double t)
{
	mw_piece* p = w->p;
	unsigned int const a = p[i].prev, n = p[i].next;
	qaws_status st;
	if ((st = mw_record(w, &p[a].v, uv, t)) != QAWS_STATUS_OK || (st = mw_record(w, &p[i].v, uv, t)) != QAWS_STATUS_OK ||
		(st = mw_junction(w, uv, t)) != QAWS_STATUS_OK)
		return st;
	p[i].alive = 0;
	if (a == i)
		return QAWS_STATUS_OK;
	p[a].next = n, p[n].prev = a;
	p[a].v.sb = p[i].v.sb, p[a].v.tb = p[i].v.tb;
	if (a == n)
	{
		/* (one piece left: nothing to sweep) */
		p[a].alive = 0;
		return QAWS_STATUS_OK;
	}
	if (mw_restart(w, a, uv, t) < 0)
		return QAWS_STATUS_NUMERICAL_FAILURE;
	p[a].v.born = p[i].e;
	return QAWS_STATUS_OK;
}

/* the vertex at the end of piece i reached piece k's front at its foot s at uv, time t: k cut in two there, the
   vertex's fronts each joined to one part */
static qaws_status mw_split(mw_ctx* w, unsigned int i, unsigned int k, double const* uv, double s, double tk, double t)
{
	unsigned int const b = w->p[i].next, kn = w->p[k].next, k2 = mw_new_piece(w);
	mw_piece* p = w->p;
	qaws_status st;
	if (k2 == 0xffffffffu)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if ((st = mw_record(w, &p[i].v, uv, t)) != QAWS_STATUS_OK || (st = mw_junction(w, uv, t)) != QAWS_STATUS_OK)
		return st;
	/* i -> k2 (k after the hit) -> k's next; k (before the hit) -> b */
	p[k2] = p[k];
	p[k2].prev = i, p[k2].next = kn, p[kn].prev = k2;
	p[k].next = b, p[b].prev = k;
	p[k].v.sa = s, p[k].v.ta = tk, p[k].v.sb = p[i].v.sb, p[k].v.tb = p[i].v.tb;
	p[i].next = k2;
	p[i].v.sb = s, p[i].v.tb = tk;
	if (mw_restart(w, i, uv, t) < 0 || mw_restart(w, k, uv, t) < 0)
		return QAWS_STATUS_NUMERICAL_FAILURE;
	p[i].v.born = p[b].e, p[k].v.born = p[i].e;
	return QAWS_STATUS_OK;
}

/* the point of edge e's front at time t whose foot is s (on its conormal from s, its weight times t along) */
static int mw_front_point(mw_ctx const* w, unsigned int e, double s, double t, double* uv)
{
	double y[4];
	if (qaws_internal_sg_conormal(y, w->E[e].cv, s, 1, w->c) != QAWS_STATUS_OK ||
		(t > 0 && qaws_internal_sg_integrate(y, t * w->E[e].w, w->c) != QAWS_STATUS_OK))
		return 0;
	uv[0] = y[0], uv[1] = y[1];
	return 1;
}

/* how far ahead (time) of edge k's front at t is the point of edge a's front with foot s; 1e300 when k cannot reach it */
static double mw_ahead(mw_ctx const* w, unsigned int a, double s, unsigned int k, double t, double* sk, double* tk)
{
	double x[2], x3[3], ds, f;
	int side;
	if (!mw_front_point(w, a, s, t, x) || sm_point3(w->c, x[0], x[1], x3) != QAWS_STATUS_OK)
		return 1e300;
	ds = mk_poly_est(&w->poly[k], x, x3, w->L, sk, &side);
	if ((ds - 0.01 * w->L) / w->E[k].w > t)
		return 1e300;
	*tk = ds;
	f = mw_time(w, k, x, sk, tk);
	return f > -1e299 ? f - t : 1e300;
}

/* the least of mw_ahead over feet in [lo, hi] (golden section), its foot in *s */
static double mw_ahead_min(mw_ctx const* w, unsigned int a, double lo, double hi, unsigned int k, double t, double* s, double* sk, double* tk)
{
	double const g = 0.6180339887498949;
	double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), s1 = *sk, t1 = *tk, s2 = *sk, t2 = *tk;
	double f1 = mw_ahead(w, a, x1, k, t, &s1, &t1), f2 = mw_ahead(w, a, x2, k, t, &s2, &t2);
	unsigned int it;
	for (it = 0; it < 24; it++)
	{
		if (f1 <= f2)
		{
			hi = x2, x2 = x1, f2 = f1, s2 = s1, t2 = t1;
			x1 = hi - g * (hi - lo), s1 = s2, t1 = t2;
			f1 = mw_ahead(w, a, x1, k, t, &s1, &t1);
		}
		else
		{
			lo = x1, x1 = x2, f1 = f2, s1 = s2, t1 = t2;
			x2 = lo + g * (hi - lo), s2 = s1, t2 = t1;
			f2 = mw_ahead(w, a, x2, k, t, &s2, &t2);
		}
	}
	if (f1 <= f2)
	{
		*s = x1, *sk = s1, *tk = t1;
		return f1;
	}
	*s = x2, *sk = s2, *tk = t2;
	return f2;
}

/* pieces a and k touched inside both (curved fronts: where they are nearest) at uv, time t, a's foot sa and k's sk: both
   cut in two there, a's part before joined to k's part after and k's before to a's after; the two vertices leave the
   point each way along the ridge, traced */
static qaws_status mw_contact(mw_ctx* w, unsigned int a, unsigned int k, double const* uv, double sa, double ta, double sk, double tk, double t)
{
	unsigned int const an = w->p[a].next, kn = w->p[k].next, a2 = mw_new_piece(w), k2 = a2 == 0xffffffffu ? a2 : mw_new_piece(w);
	mw_piece* p = w->p;
	unsigned int q;
	if (k2 == 0xffffffffu)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	p[a2] = p[a], p[k2] = p[k];
	/* a -> k2 -> kn; k -> a2 -> an */
	p[a].next = k2, p[k2].prev = a, p[k2].next = kn, p[kn].prev = k2;
	p[k].next = a2, p[a2].prev = k, p[a2].next = an, p[an].prev = a2;
	p[a].v.sa = sa, p[a].v.ta = ta, p[a].v.sb = sk, p[a].v.tb = tk;
	p[k].v.sa = sk, p[k].v.ta = tk, p[k].v.sb = sa, p[k].v.tb = ta;
	for (q = 0; q < 2; q++)
	{
		unsigned int const i = q ? k : a;
		mw_vertex* v = &p[i].v;
		double const* qq = p[p[i].prev].v.uv;
		double const* r = p[p[i].next].v.uv;
		double b[2], n;
		if (mw_restart(w, i, uv, t) < 0)
			return QAWS_STATUS_NUMERICAL_FAILURE;
		/* (toward its two parts: the ridge's way on their side) */
		b[0] = qq[0] + r[0] - 2 * uv[0], b[1] = qq[1] + r[1] - 2 * uv[1];
		n = hypot(b[0], b[1]);
		if (!(n > 0))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		v->vel[0] = b[0] / n, v->vel[1] = b[1] / n;
		v->flat = 0;
		/* (fronts as far apart all along, as latitudes of a torus: they meet along their overlap at once, zipped; else
		   the time grows away from the touch, traced) */
		if (v->anti || v->fast)
		{
			int const g = mw_grows(w, i, uv, v->vel, t, v);
			if (g < 0)
				return QAWS_STATUS_NUMERICAL_FAILURE;
			v->anti = !g;
		}
		v->fast = !v->anti;
	}
	return QAWS_STATUS_OK;
}

/* after an event at time t: pieces of no length collapsed, facing fronts zipped, cycles of one or two pieces closed
   (two: the ridge between their vertices), till none is left */
static qaws_status mw_settle(mw_ctx* w, double t)
{
	unsigned int i, round;
	qaws_status st = QAWS_STATUS_OK;
	for (round = 0; round < 4 * w->np + 16; round++)
	{
		int changed = 0;
		for (i = 0; i < w->np && st == QAWS_STATUS_OK && !changed; i++)
		{
			mw_piece* p = w->p;
			unsigned int const a = p[i].prev, n = p[i].next;
			if (!p[i].alive)
				continue;
			if (n == i || p[n].next == i)
			{
				/* (two pieces left: their fronts lie on each other between the vertices) */
				if (n != i && mw_d3(w, p[i].v.uv, p[n].v.uv) > w->eps && !p[i].v.flat && !p[n].v.flat)
					st = sm_add_seg(w->ax, p[i].v.uv, t, p[n].v.uv, t);
				p[i].alive = 0, p[n].alive = 0;
				changed = 1;
			}
			else if (mw_d3(w, p[a].v.uv, p[i].v.uv) <= w->eps && !(p[a].v.flat && p[i].v.flat))
			{
				double uv[2];
				uv[0] = p[i].v.uv[0], uv[1] = p[i].v.uv[1];
				st = mw_collapse(w, i, uv, t);
				changed = 1;
			}
			else if (p[i].v.anti)
				st = mw_zip(w, i, t, &changed);
		}
		if (st != QAWS_STATUS_OK || !changed)
			return st;
	}
	return QAWS_STATUS_NUMERICAL_FAILURE;
}

/* vertex i (in state vs) against piece k's line at time t: f the time k's front reaches it less t (its foot s, tk); 0 when
   it cannot be behind it (right of the line, or farther than a step) */
static int mw_hits(mw_ctx const* w, mw_vertex const* vs, unsigned int i, unsigned int k, double t, double* f, double* s, double* tk)
{
	mw_piece const* p = w->p;
	unsigned int const ek = p[k].e;
	double x3[3], ds;
	int side;
	if (sm_point3(w->c, vs[i].uv[0], vs[i].uv[1], x3) != QAWS_STATUS_OK)
		return 0;
	ds = mk_poly_est(&w->poly[ek], vs[i].uv, x3, w->L, s, &side);
	/* (the chord is no longer than the geodesic: far ahead of the front, no hit) */
	if ((ds - 0.01 * w->L) / w->E[ek].w > t)
		return 0;
	*tk = ds;
	*f = mw_time(w, ek, vs[i].uv, s, tk);
	if (!(*f > -1e299))
		return 0;
	*f -= t;
	return 1;
}

/* the foot s on piece k's line inside k's part at time t (its two vertices moved there from the committed state at t0) */
static int mw_inside(mw_ctx const* w, unsigned int k, double t0, double t, double s)
{
	mw_vertex a = w->p[w->p[k].prev].v, b = w->p[k].v;
	double slack;
	if (!mw_advance(w, w->p[k].prev, t0, t, &a) || !mw_advance(w, k, t0, t, &b))
		return 0;
	slack = 1e-9 * (fabs(a.sb) + fabs(b.sa) + 1);
	return s >= a.sb - slack && s <= b.sa + slack;
}

/* the mitered skeleton by its wavefront: the loops' edges as pieces, each vertex (a corner at first) moved in steps
   of time, segments its paths; edge events (a piece of no length: its two vertices meet, a junction) and split events (a
   vertex reaching another piece's front inside it: that piece cut in two) found in each step, the earliest found
   in time by bisection and placed by Newton on the three lines, the fronts then joined anew */
static qaws_status mw_run(qaws_internal_sg_ctx const* c, mk_edge* E, unsigned int ne, double L, qaws_surface_medial_axis* ax,
	qaws_pg* pg)
{
	mw_ctx w;
	mw_vertex* tr = NULL;
	double t = 0, dt, dt0, wmax = 0;
	unsigned int i, k, step = 0, nalive, trcap = 2 * ne + 2;
	qaws_status st = QAWS_STATUS_OK;
	memset(&w, 0, sizeof w);
	w.c = c, w.E = E, w.ne = ne, w.L = L, w.ax = ax;
	w.hs = SM_FD_STEP * c->diag;
	w.res = 1e-3 * c->tol;
	w.eps = fmax(1e-7 * L, 100 * c->tol);
	w.poly = (mk_poly*)qaws_internal_zalloc(ne + 1, sizeof(mk_poly));
	if (!w.poly)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = 0; k < ne && st == QAWS_STATUS_OK; k++)
		st = mk_poly_build(c, &E[k], L, &w.poly[k]);
	/* the pieces: the edges, each vertex at the corner ending it */
	for (k = 0; k < ne && st == QAWS_STATUS_OK; k++)
	{
		unsigned int const q = mw_new_piece(&w), nx = E[k].next;
		qaws_vec2 cv;
		qaws_scalar pa = 0, pb = 0;
		if (q == 0xffffffffu)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		w.p[q].e = k, w.p[q].prev = E[k].prev, w.p[q].next = nx, w.p[q].alive = 1;
		cv.x = (qaws_scalar)E[nx].corner[0], cv.y = (qaws_scalar)E[nx].corner[1];
		if (qaws_curve_find_closest_parameter_2d(&pa, E[k].cv, cv) != QAWS_STATUS_OK || qaws_curve_find_closest_parameter_2d(&pb, E[nx].cv, cv) != QAWS_STATUS_OK)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		w.p[q].v.sa = pa, w.p[q].v.sb = pb;
		w.p[q].v.uv[0] = E[nx].corner[0], w.p[q].v.uv[1] = E[nx].corner[1];
		wmax = fmax(wmax, E[k].w);
	}
	for (k = 0; k < ne && st == QAWS_STATUS_OK; k++)
		if (mw_restart(&w, k, E[E[k].next].corner, 0) != 0)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
	tr = (mw_vertex*)qaws_internal_malloc(qaws_internal_mul2(sizeof(mw_vertex), 2 * (size_t)ne + 2));
	if (st == QAWS_STATUS_OK && !tr)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	dt0 = dt = L / wmax;
	for (nalive = ne; st == QAWS_STATUS_OK && nalive; step++)
	{
		double t1 = t + dt, te = 1e300, best_s = 0, best_tk = 0, best_sa = 0;
		unsigned int ev = 0xffffffffu, evk = 0xffffffffu, fail = 0, evtype = 0;
		if (step > 200000 || t > 1e6 * dt0)
		{
			st = QAWS_STATUS_NUMERICAL_FAILURE;
			break;
		}
		if (QAWS_PG_STEP(pg, step))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		/* (trial states: the pieces may have grown with splits) */
		if (w.np > trcap)
		{
			mw_vertex* g = (mw_vertex*)qaws_internal_realloc(tr, qaws_internal_mul2(sizeof(mw_vertex), w.capp + 1));
			if (!g)
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			tr = g, trcap = w.capp + 1;
		}
		for (i = 0; i < w.np && !fail; i++)
		{
			if (!w.p[i].alive)
				continue;
			tr[i] = w.p[i].v;
			if (!mw_advance(&w, i, t, t1, &tr[i]) || mw_d3(&w, w.p[i].v.uv, tr[i].uv) > 2 * L)
				fail = 1;
		}
		if (fail)
		{
			dt *= 0.5;
			if (dt < 1e-9 * dt0)
				st = QAWS_STATUS_NUMERICAL_FAILURE;
			continue;
		}
		/* the events in (t, t1]: a piece's length turning over, a vertex passing a piece's front inside it */
		for (i = 0; i < w.np; i++)
		{
			if (!w.p[i].alive)
				continue;
			if (mw_len(&w, tr, i) <= 0)
			{
				/* (by bisection: both its vertices moved to the middle time) */
				double lo = t, hi = t1, glo = mw_len(&w, NULL, i), ghi = mw_len(&w, tr, i);
				unsigned int it;
				int sd = 0;
				/* (regula falsi, Illinois, on the length: smooth in time; bisection where it is not defined) */
				for (it = 0; it < 60 && hi - lo > 1e-12 * (1 + hi); it++)
				{
					double const tm = glo > 0 && ghi <= 0 && glo - ghi > 0 ? fmin(hi - 0.01 * (hi - lo), fmax(lo + 0.01 * (hi - lo), lo + glo * (hi - lo) / (glo - ghi))) : 0.5 * (lo + hi);
					mw_vertex va = w.p[w.p[i].prev].v, vb = w.p[i].v;
					int ok = mw_advance(&w, w.p[i].prev, t, tm, &va) && mw_advance(&w, i, t, tm, &vb);
					double const g = ok ? vb.sa - va.sb : -1;
					if (ok && g > 0)
					{
						lo = tm, glo = g;
						if (sd > 0) ghi *= 0.5;
						sd = 1;
					}
					else
					{
						hi = tm, ghi = g;
						if (sd < 0) glo *= 0.5;
						sd = -1;
					}
					if (fabs(g) <= 1e-12 * (fabs(va.sb) + 1))
					{
						hi = tm;
						break;
					}
				}
				if (fmax(hi, t) < te)
					te = fmax(hi, t), ev = i, evk = 0xffffffffu, evtype = 0;
			}
			if (w.p[i].v.flat)
				continue;
			for (k = 0; k < w.np; k++)
			{
				double f1, s1, tk1, s2, tk2, f2;
				if (!w.p[k].alive || k == i || k == w.p[i].next || w.p[k].e == w.p[i].e || w.p[k].e == w.p[w.p[i].next].e ||
					(w.p[k].e == w.p[i].v.born && mw_d3(&w, w.p[i].v.uv, w.p[i].v.born_uv) <= w.eps))
					continue;
				if (!mw_hits(&w, tr, i, k, t1, &f1, &s1, &tk1) || f1 > 0)
					continue;
				/* (ahead of k's front at t: committed state) */
				s2 = s1, tk2 = tk1, f2 = mw_time(&w, w.p[k].e, w.p[i].v.uv, &s2, &tk2);
				if (!(f2 > -1e299) || f2 - t <= -1e3 * w.res)
					continue;
				/* (the foot inside k's part at the step's start or end, else no hit to look for: a vertex passing beside a
				   part's end) */
				{
					double const lo0 = w.p[w.p[k].prev].v.sb, hi0 = w.p[k].v.sa, lo1 = tr[w.p[k].prev].sb, hi1 = tr[k].sa;
					double const sl = 1e-6 * (fabs(lo0) + fabs(hi0) + 1);
					if (!((s2 >= lo0 - sl && s2 <= hi0 + sl) || (s1 >= lo1 - sl && s1 <= hi1 + sl)))
						continue;
				}
				{
					double lo = t, hi = t1, sh = s1, tkh = tk1, flo = f2 - t, fhi = f1;
					unsigned int it;
					int sd = 0;
					/* (regula falsi, Illinois, on the lead) */
					for (it = 0; it < 60 && hi - lo > 1e-12 * (1 + hi); it++)
					{
						double const tm = flo > 0 && fhi <= 0 && flo - fhi > 0 ? fmin(hi - 0.01 * (hi - lo), fmax(lo + 0.01 * (hi - lo), lo + flo * (hi - lo) / (flo - fhi))) : 0.5 * (lo + hi);
						mw_vertex vm = w.p[i].v;
						double sm = sh, tkm = tkh, fm;
						if (!mw_advance(&w, i, t, tm, &vm))
						{
							hi = tm, fhi = 0, sd = 0;
							continue;
						}
						fm = mw_time(&w, w.p[k].e, vm.uv, &sm, &tkm);
						if (fm > -1e299 && fm - tm > 0)
						{
							lo = tm, flo = fm - tm;
							if (sd > 0) fhi *= 0.5;
							sd = 1;
						}
						else
						{
							hi = tm, sh = sm, tkh = tkm, fhi = fm > -1e299 ? fm - tm : 0;
							if (sd < 0) flo *= 0.5;
							sd = -1;
						}
						if (fm > -1e299 && fabs(fm - tm) <= w.res)
						{
							hi = tm, sh = sm, tkh = tkm;
							break;
						}
					}
					if (fmax(hi, t) < te && mw_inside(&w, k, t, hi, sh))
						te = fmax(hi, t), ev = i, evk = k, best_s = sh, best_tk = tkh, evtype = 1;
				}
			}
		}
		/* contacts: each piece's front sampled about a resolution apart, a sample passing another piece's front inside
		   it, the lead growing on both sides of the touch (curved fronts first touch inside both; fronts as far apart all
		   along meet their ends first, the vertices' events) */
		for (i = 0; i < w.np; i++)
		{
			double lo, hi, len3, pts[32][5], foot[32][5];
			unsigned int m, j, ok[32];
			if (!w.p[i].alive)
				continue;
			lo = tr[w.p[i].prev].sb, hi = tr[i].sa;
			len3 = mw_d3(&w, tr[w.p[i].prev].uv, tr[i].uv);
			if (!(hi > lo) || !(len3 < 1e299))
				continue;
			m = (unsigned int)fmin(32, fmax(2, ceil(len3 / L)));
			/* (each sample's foot on the line: the front point lies its weight times t1 from it, so a line farther from the
			   foot than that plus t1 at its weight cannot have reached it; the front point found only when needed) */
			for (j = 0; j < m; j++)
			{
				qaws_eval_result_2d r;
				ok[j] = qaws_curve_evaluate_2d(&r, E[w.p[i].e].cv, (qaws_scalar)(lo + (hi - lo) * (j + 0.5) / m), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK ? 1u : 0u;
				foot[j][0] = r.position.x, foot[j][1] = r.position.y;
				if (ok[j] && sm_point3(c, foot[j][0], foot[j][1], foot[j] + 2) != QAWS_STATUS_OK)
					ok[j] = 0;
			}
			for (k = 0; k < w.np; k++)
			{
				if (!w.p[k].alive || k == i || k == w.p[i].next || k == w.p[i].prev || w.p[k].e == w.p[i].e)
					continue;
				unsigned int jb = m;
				double fb = 0, skj = 0, tkj = 0;
				/* (the sample farthest behind k's front, inside its part) */
				for (j = 0; j < m; j++)
				{
					double sk = 0, tk = 0, f1, ds;
					int side;
					if (!ok[j])
						continue;
					ds = mk_poly_est(&w.poly[w.p[k].e], foot[j], foot[j] + 2, L, &sk, &side);
					if ((ds - 0.01 * L - E[w.p[i].e].w * t1) / E[w.p[k].e].w > t1)
						continue;
					if (ok[j] == 1)
						ok[j] = mw_front_point(&w, w.p[i].e, lo + (hi - lo) * (j + 0.5) / m, t1, pts[j]) &&
							sm_point3(c, pts[j][0], pts[j][1], pts[j] + 2) == QAWS_STATUS_OK ? 2u : 0u;
					if (!ok[j])
						continue;
					ds = mk_poly_est(&w.poly[w.p[k].e], pts[j], pts[j] + 2, L, &sk, &side);
					if ((ds - 0.01 * L) / E[w.p[k].e].w > t1)
						continue;
					tk = ds;
					f1 = mw_time(&w, w.p[k].e, pts[j], &sk, &tk);
					if (!(f1 > -1e299) || f1 - t1 > 0 || sk < tr[w.p[k].prev].sb || sk > tr[k].sa)
						continue;
					if (jb == m || f1 - t1 < fb)
						jb = j, fb = f1 - t1, skj = sk, tkj = tk;
				}
				for (j = jb; j < m; j = m)
				{
					double const sj = lo + (hi - lo) * (j + 0.5) / m;
					double sk = skj, tk = tkj, f0, a, b;
					unsigned int it;
					f0 = mw_ahead(&w, w.p[i].e, sj, w.p[k].e, t, &sk, &tk);
					if (!(f0 > 1e3 * w.res))
						continue;
					/* (the time: bisection on the least lead about the sample) */
					a = t, b = t1;
					{
						double const sl = lo + (hi - lo) * fmax(0.0, (double)j - 0.5) / m, sr = lo + (hi - lo) * fmin((double)m, j + 1.5) / m;
						double const dl = 0.25 * (hi - lo) / m;
						double sb = sj, skb = sk, tkb = tk, fl, fr, fm, s2, t2;
						for (it = 0; it < 40 && b - a > 1e-12 * (1 + b); it++)
						{
							double const tm = 0.5 * (a + b);
							double ss, sk2 = sk, tk2 = tk, f = mw_ahead_min(&w, w.p[i].e, sl, sr, w.p[k].e, tm, &ss, &sk2, &tk2);
							if (f > 0)
								a = tm;
							else
								b = tm, sb = ss, skb = sk2, tkb = tk2;
						}
						/* (a touch: the lead grows away from it on both sides) */
						s2 = skb, t2 = tkb;
						fm = mw_ahead(&w, w.p[i].e, sb, w.p[k].e, b, &s2, &t2);
						s2 = skb, t2 = tkb;
						fl = mw_ahead(&w, w.p[i].e, sb - dl, w.p[k].e, b, &s2, &t2);
						s2 = skb, t2 = tkb;
						fr = mw_ahead(&w, w.p[i].e, sb + dl, w.p[k].e, b, &s2, &t2);
						if (fl > fm + 1e3 * w.res && fr > fm + 1e3 * w.res && fmax(b, t) < te && mw_inside(&w, k, t, b, skb))
							te = fmax(b, t), ev = i, evk = k, best_s = skb, best_tk = tkb, best_sa = sb, evtype = 2;
					}
				}
			}
		}
		if (ev == 0xffffffffu)
		{
			/* no event: the step kept, the paths recorded */
			for (i = 0; i < w.np && st == QAWS_STATUS_OK; i++)
				if (w.p[i].alive)
				{
					double uv[2];
					uv[0] = tr[i].uv[0], uv[1] = tr[i].uv[1];
					/* (the velocity from the step, when it moved past the rounding) */
					if (!tr[i].flat && mw_d3(&w, w.p[i].v.uv, uv) > w.eps)
						{ tr[i].vel[0] = (uv[0] - w.p[i].v.uv[0]) / (t1 - t), tr[i].vel[1] = (uv[1] - w.p[i].v.uv[1]) / (t1 - t); if (tr[i].fast && mw_d3(&w, w.p[i].v.uv, uv) < 3 * wmax * (t1 - t)) tr[i].fast = 0; }
					w.p[i].v = tr[i];
					st = mw_record(&w, &w.p[i].v, uv, t1);
				}
			t = t1;
			dt = fmin(2 * dt, dt0);
			continue;
		}
		/* every vertex moved to the event's time, the event placed exactly (Newton on the three lines) */
		for (i = 0; i < w.np && st == QAWS_STATUS_OK; i++)
			if (w.p[i].alive)
			{
				mw_vertex v = w.p[i].v;
				if (mw_advance(&w, i, t, te, &v))
				{
					double uv[2];
					uv[0] = v.uv[0], uv[1] = v.uv[1];
					w.p[i].v = v;
					st = mw_record(&w, &w.p[i].v, uv, te);
				}
			}
		if (st != QAWS_STATUS_OK)
			break;
		if (evtype == 2)
		{
			double uv[2], sk = best_s, tk = best_tk;
			if (!mw_front_point(&w, w.p[ev].e, best_sa, te, uv) || !(mw_time(&w, w.p[evk].e, uv, &sk, &tk) > -1e299))
				st = QAWS_STATUS_NUMERICAL_FAILURE;
			if (st == QAWS_STATUS_OK)
				st = mw_contact(&w, ev, evk, uv, best_sa, te * E[w.p[ev].e].w, sk, tk, te);
			if (st == QAWS_STATUS_OK)
				st = mw_settle(&w, te);
			t = fmax(t, te);
		}
		else if (evk == 0xffffffffu)
		{
			unsigned int const a = w.p[ev].prev, n = w.p[ev].next, e3[3] = { w.p[a].e, w.p[ev].e, w.p[n].e };
			double uv[2], s6[6], tj = te;
			uv[0] = 0.5 * (w.p[a].v.uv[0] + w.p[ev].v.uv[0]), uv[1] = 0.5 * (w.p[a].v.uv[1] + w.p[ev].v.uv[1]);
			s6[0] = w.p[a].v.sa, s6[1] = w.p[a].v.ta, s6[2] = w.p[ev].v.sa, s6[3] = w.p[ev].v.ta, s6[4] = w.p[ev].v.sb, s6[5] = w.p[ev].v.tb;
			if (e3[0] != e3[2] && !mw_triple(&w, e3, uv, s6, &tj))
				tj = te;
			st = mw_collapse(&w, ev, uv, tj);
			if (st == QAWS_STATUS_OK)
				st = mw_settle(&w, tj);
			t = fmax(t, tj);
		}
		else
		{
			unsigned int const b = w.p[ev].next, e3[3] = { w.p[ev].e, w.p[b].e, w.p[evk].e };
			double uv[2], s6[6], tj = te;
			uv[0] = w.p[ev].v.uv[0], uv[1] = w.p[ev].v.uv[1];
			s6[0] = w.p[ev].v.sa, s6[1] = w.p[ev].v.ta, s6[2] = w.p[ev].v.sb, s6[3] = w.p[ev].v.tb, s6[4] = best_s, s6[5] = best_tk;
			if (!mw_triple(&w, e3, uv, s6, &tj))
				tj = te;
			else
				best_s = s6[4], best_tk = s6[5];
			st = mw_split(&w, ev, evk, uv, best_s, best_tk, tj);
			if (st == QAWS_STATUS_OK)
				st = mw_settle(&w, tj);
			t = fmax(t, tj);
		}
		dt = dt0;
		for (i = 0, nalive = 0; i < w.np; i++)
			nalive += w.p[i].alive ? 1u : 0u;
	}
	qaws_internal_free(tr);
	for (k = 0; k < ne; k++)
		qaws_internal_free(w.poly[k].s);
	qaws_internal_free(w.poly);
	qaws_internal_free(w.p);
	return st;
}

qaws_status qaws_surface_region_mitered_skeleton(qaws_surface_medial_axis** out_axis, qaws_surface_region const* region,
	qaws_surface_medial_desc const* desc)
{
	qaws_internal_sg_ctx const* c;
	qaws_surface_medial_axis* ax = NULL;
	qaws_path_2d* loops = NULL;
	mk_edge* E = NULL;
	unsigned int np = 0, ne = 0, cape = 0, i, j, k, nv = 0, nt, *lab = NULL, *hash = NULL, hsize = 1, ncr = 0, capcr = 0;
	qaws_mesh_2d* mesh = NULL;
	qaws_surface_mesh_desc md;
	qaws_scalar area = 0;
	double L, D, *vst = NULL, *vt = NULL, *dd = NULL, *ws = NULL, *ed = NULL;
	unsigned int nref = 0, iref = 0, *rep = NULL;
	int allconvex = 0, waved = 0;
	int* eside = NULL;
	mk_poly* poly = NULL;
	sm_cross* cr = NULL;
	qaws_status st;
	static char const* const names[4] = { "edges", "mesh", "labels", "crossings" };
	qaws_pg pg;
	if (!region || !out_axis)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_axis = NULL;
	qaws_pg_init(&pg, desc ? &desc->progress : NULL, names, 4);
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	c = &region->ctx;
	qaws_surface_region_get_area(&area, region);
	L = desc && desc->resolution > 0 ? (double)desc->resolution : sqrt((double)area) / 40;
	{
		/* (a plane: the planar straight skeleton, exact, split events included) */
		double fm[6], fi[6];
		if (sm_flat(c, fm, fi))
		{
			st = sm_flat_axis(&ax, region, desc, 0, L, fm, fi, &pg, 4);
			if (st == QAWS_STATUS_OK && desc && desc->pure)
				st = sm_pure(ax, L);
			if (st != QAWS_STATUS_OK)
			{
				qaws_surface_medial_axis_destroy(ax);
				return st;
			}
			qaws_pg_end(&pg);
			*out_axis = ax;
			return QAWS_STATUS_OK;
		}
	}
	D = 2 * sqrt((double)area) + L;
	ax = (qaws_surface_medial_axis*)qaws_internal_zalloc(1, sizeof(*ax));
	if (!ax)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* the edges: each loop's pieces between corners, smooth joins merged */
	st = sr_loops(region, &loops, &np);
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		sm_feature* seq = NULL;
		double* turn = NULL;
		unsigned int ns = 0, caps = 0, c0 = 0, first = ne, q;
		for (j = 0; j < loops[i].curve_count && st == QAWS_STATUS_OK; j++)
		{
			qaws_curve const* cv = loops[i].curves[j];
			double* br = NULL;
			unsigned int nb = 0;
			if ((st = sr_breaks(cv, &br, &nb)) != QAWS_STATUS_OK)
				break;
			for (k = 0; k + 1 < nb && st == QAWS_STATUS_OK; k++)
			{
				if (!(br[k + 1] > br[k]))
					continue;
				/* shortcut: cuts along seams or poles are refused, upgrade by
				   joining the edge across the cut */
				if (sr_on_seam(c, cv, br[k], br[k + 1]) || sr_on_pole(c, cv, br[k], br[k + 1]))
					st = QAWS_STATUS_UNSUPPORTED_OPERATION;
				else if (!sr_grow((void**)&seq, &caps, (size_t)ns + 1, sizeof(sm_feature)))
					st = QAWS_STATUS_ALLOCATION_FAILURE;
				else
				{
					seq[ns].point = 0; seq[ns].cv = cv; seq[ns].lo = br[k]; seq[ns].hi = br[k + 1];
					seq[ns].w = desc && desc->weight_fn ? (double)desc->weight_fn(desc->weight_user, i, j, sr_span(cv, br[k])) : 1;
					if (!(seq[ns].w > 0))
						st = QAWS_STATUS_INVALID_ARGUMENT;
					ns++;
				}
			}
			qaws_internal_free(br);
		}
		turn = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (ns + 1)));
		if (st == QAWS_STATUS_OK && !turn)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		/* the turn at each piece's start (left: a convex corner) */
		for (j = 0; j < ns && st == QAWS_STATUS_OK; j++)
		{
			sm_feature const* cur = &seq[j];
			sm_feature const* prev = &seq[(j + ns - 1) % ns];
			qaws_eval_result_2d a, b;
			double da[2], db[2], aa = 0, ab = 0;
			sr_piece_end(prev->cv, prev->lo, prev->hi, &a);
			qaws_curve_evaluate_2d(&b, cur->cv, (qaws_scalar)cur->lo, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
			da[0] = a.d1.x; da[1] = a.d1.y; db[0] = b.d1.x; db[1] = b.d1.y;
			qaws_internal_sg_angle(&aa, da, (double)b.position.x, (double)b.position.y, c);
			qaws_internal_sg_angle(&ab, db, (double)b.position.x, (double)b.position.y, c);
			turn[j] = remainder(ab - aa, 2 * 3.14159265358979323846);
			if (fabs(turn[j]) > SM_CORNER && fabs(turn[c0]) <= SM_CORNER)
				c0 = j;
		}
		/* shortcut: a loop with no corner (a smooth boundary) is refused; its
		   mitered skeleton is its medial axis */
		if (st == QAWS_STATUS_OK && (ns == 0 || fabs(turn[c0]) <= SM_CORNER))
			st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		for (j = 0; j < ns && st == QAWS_STATUS_OK;)
		{
			/* the pieces from corner c0 + j to the next */
			qaws_curve* part[66];
			unsigned int n = 0, j0 = j, z;
			qaws_composite_desc cd;
			qaws_eval_result_2d r0, r1;
			sm_feature const* f0 = &seq[(c0 + j) % ns];
			sm_feature const* f1;
			qaws_vec2 back;
			do
			{
				sm_feature const* f = &seq[(c0 + j) % ns];
				if (n < 64 && qaws_curve_extract(&part[n + 1], f->cv, (qaws_scalar)f->lo, (qaws_scalar)f->hi) == QAWS_STATUS_OK)
					n++;
				j++;
			} while (j < ns && fabs(turn[(c0 + j) % ns]) <= SM_CORNER);
			if (!sr_grow((void**)&E, &cape, (size_t)ne + 1, sizeof(mk_edge)))
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				for (z = 1; z <= n; z++) qaws_curve_destroy(part[z]);
				break;
			}
			/* carried on past both ends along the geodesics of their tangents */
			f1 = &seq[(c0 + j - 1) % ns];
			qaws_curve_evaluate_2d(&r0, f0->cv, (qaws_scalar)f0->lo, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
			sr_piece_end(f1->cv, f1->lo, f1->hi, &r1);
			back.x = -r0.d1.x; back.y = -r0.d1.y;
			part[0] = mk_ray(region->s, r0.position, back, D, 1);
			part[n + 1] = mk_ray(region->s, r1.position, r1.d1, D, 0);
			memset(&cd, 0, sizeof(cd));
			cd.dimension = QAWS_DIMENSION_2D;
			cd.segments = part[0] ? part : part + 1;
			cd.segment_count = n + (part[0] ? 1 : 0) + (part[n + 1] ? 1 : 0);
			E[ne].cv = NULL;
			st = qaws_curve_create_composite(&E[ne].cv, &cd);
			if (st != QAWS_STATUS_OK)
				for (z = 0; z <= n + 1; z++) qaws_curve_destroy(part[z]);
			else
			{
				qaws_range rg = qaws_curve_get_parameter_range(E[ne].cv);
				E[ne].lo = rg.min_value; E[ne].hi = rg.max_value;
				E[ne].corner[0] = r0.position.x; E[ne].corner[1] = r0.position.y;
				sm_point3(c, E[ne].corner[0], E[ne].corner[1], E[ne].corner + 2);
				E[ne].w = f0->w;
				E[ne].convex[0] = turn[(c0 + j0) % ns] > 0;
				E[ne].convex[1] = turn[(c0 + j) % ns] > 0;
				ne++;
			}
		}
		for (q = first; q < ne; q++)
		{
			E[q].prev = q == first ? ne - 1 : q - 1;
			E[q].next = q + 1 == ne ? first : q + 1;
		}
		qaws_internal_free(seq); qaws_internal_free(turn);
	}
	/* a reflex corner: the wavefront (the mesh's labels below when it fails) */
	for (k = 0, allconvex = 1; k < ne; k++)
		allconvex = allconvex && E[k].convex[0] && E[k].convex[1];
	if (st == QAWS_STATUS_OK && !allconvex)
	{
		st = qaws_pg_stage(&pg, 2, 0) ? QAWS_STATUS_CANCELLED : mw_run(c, E, ne, L, ax, &pg);
		if (st == QAWS_STATUS_OK)
			waved = 1;
		else if (st != QAWS_STATUS_CANCELLED && st != QAWS_STATUS_ALLOCATION_FAILURE)
		{
			ax->nseg = 0, ax->njun = 0, ax->best[0] = ax->best[1] = ax->best[2] = 0;
			st = QAWS_STATUS_OK;
		}
	}
	/* the mesh, each vertex labelled with the edge whose front sweeps it first */
	if (st == QAWS_STATUS_OK && !waved)
	{
		memset(&md, 0, sizeof(md));
		md.edge_length = (qaws_scalar)L;
		if (pg.p)
		{
			md.progress.cancel = pg.p->cancel;
			md.progress.user_data = pg.p->user_data;
		}
		st = qaws_pg_stage(&pg, 1, 0) ? QAWS_STATUS_CANCELLED : qaws_surface_region_triangulate(&mesh, region, &md);
	}
	if (st == QAWS_STATUS_OK && !waved)
	{
		nv = qaws_mesh_2d_get_vertex_count(mesh);
		if (qaws_pg_stage(&pg, 2, nv))
			st = QAWS_STATUS_CANCELLED;
		lab = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nv + 1)));
		vt = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (nv + 1)));
		vst = (double*)qaws_internal_zalloc(qaws_internal_mul3(2, ne, (nv + 1)), sizeof(double));
		dd = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (ne + 1)));
		ws = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, (ne + 1)));
		if (!lab || !vt || !vst || !dd || !ws)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		/* (a vertex near one solved - within 16 L, the last 256 kept - has each edge's time within the step between them,
		   1.05 times the chord, over the edge's weight: the distance to a line moves no faster than the point; its label
		   taken from those intervals when they decide it, the sides from the sampled lines away from them) */
		/* (every corner convex: the traced labels) */
		for (k = 0, allconvex = 1; k < ne; k++)
			allconvex = allconvex && E[k].convex[0] && E[k].convex[1];
		if (st == QAWS_STATUS_OK && allconvex)
			st = mk_label_traced(c, E, ne, mesh, L, D, lab, vst, dd, &pg);
		poly = (mk_poly*)qaws_internal_zalloc(ne + 1, sizeof(mk_poly));
		ed = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 4 + MK_REFS * 6, (ne + 1)));
		eside = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (MK_REFS + 1) * (ne + 1)));
		if (st == QAWS_STATUS_OK && (!poly || !ed || !eside))
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; !allconvex && k < ne && st == QAWS_STATUS_OK; k++)
			st = mk_poly_build(c, &E[k], L, &poly[k]);
		for (i = 0; !allconvex && i < nv && st == QAWS_STATUS_OK; i++)
		{
			qaws_vec2 w = qaws_mesh_2d_get_vertex(mesh, i);
			double x[2], x3[3], *seed = vst + 2 * ne * i, *ilo = ed + 2 * ne, *ihi = ilo + ne, *ref = ihi + ne;
			int* rside = eside + ne;
			unsigned int got = 0xfffffffeu, q, bq = MK_REFS;
			double bc = 16 * L;
			if (QAWS_PG_STEP(&pg, i))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			/* the feet carried from the last vertex */
			if (i) memcpy(seed, seed - 2 * ne, sizeof(double) * 2 * ne);
			x[0] = w.x; x[1] = w.y;
			if (sm_point3(c, x[0], x[1], x3) == QAWS_STATUS_OK)
			{
				/* (ref: per kept vertex its point, then its times; rside its sides) */
				for (q = 0; q < nref; q++)
				{
					double const ch = sm_d3(x3, ref + (3 + 3 * ne) * q);
					if (ch < bc)
						bc = ch, bq = q;
				}
				if (bq < MK_REFS)
				{
					got = 0;
					for (k = 0; k < ne && got != 0xfffffffeu; k++)
					{
						double const tk = ref[(3 + 3 * ne) * bq + 3 + k], dl = 1.05 * bc / E[k].w;
						double sk;
						int sd;
						/* (left of the line at the kept vertex and farther from it than the step: left here too; else the
						   sampled line tells the side, away from it) */
						if (rside[ne * bq + k] > 0 && tk - dl > 0)
							ilo[k] = tk - dl, ihi[k] = tk + dl;
						else
						{
							mk_poly_est(&poly[k], x, x3, L, &sk, &sd);
							if (sd < 0 && rside[ne * bq + k] < 0)
								ilo[k] = ihi[k] = -1e300;
							else
								got = 0xfffffffeu;
						}
					}
					if (got != 0xfffffffeu)
						got = mk_label_iv(E, ne, ilo, ihi);
				}
			}
			if (got != 0xfffffffeu)
			{
				lab[i] = got;
				continue;
			}
			/* (solved from the feet of the nearest kept vertex, when there is one) */
			if (bq < MK_REFS)
				memcpy(seed, ref + (3 + 3 * ne) * bq + 3 + ne, sizeof(double) * 2 * ne);
			lab[i] = mk_label(c, E, ne, x, seed, dd, &vt[i]);
			/* (kept: its point, times, feet and sides, the oldest replaced) */
			q = nref < MK_REFS ? nref++ : iref++ % MK_REFS;
			sm_point3(c, x[0], x[1], ref + (3 + 3 * ne) * q);
			memcpy(ref + (3 + 3 * ne) * q + 3 + ne, seed, sizeof(double) * 2 * ne);
			for (k = 0; k < ne; k++)
			{
				ref[(3 + 3 * ne) * q + 3 + k] = dd[k];
				rside[ne * q + k] = dd[k] > -1e299 ? 1 : -1;
			}
		}
	}
	/* edges on one geodesic, the same way and at one weight, sweep as one front once their fronts join (two collinear
	   walls across a gap): one label, else their equal times make a crossing anywhere between them */
	if (st == QAWS_STATUS_OK && !waved)
	{
		unsigned int a, b;
		rep = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), ne + 1));
		if (!rep)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (b = 0; rep && b < ne; b++)
		{
			rep[b] = b;
			for (a = 0; a < b; a++)
			{
				double s0 = 0, t0 = 0, s1 = 0, t1 = 0, y[4], q[2], mid[2];
				qaws_scalar p0 = 0, p1 = 0;
				qaws_vec2 w0, w1;
				if (E[a].w != E[b].w || mk_dist_raw(c, &E[a], E[b].corner, &s0, &t0) != 0 || mk_dist_raw(c, &E[a], E[E[b].next].corner, &s1, &t1) != 0)
					continue;
				/* (and the same way: a point left of b, off its middle, as far from a's line) */
				w0.x = (qaws_scalar)E[b].corner[0], w0.y = (qaws_scalar)E[b].corner[1];
				w1.x = (qaws_scalar)E[E[b].next].corner[0], w1.y = (qaws_scalar)E[E[b].next].corner[1];
				if (qaws_curve_find_closest_parameter_2d(&p0, E[b].cv, w0) != QAWS_STATUS_OK || qaws_curve_find_closest_parameter_2d(&p1, E[b].cv, w1) != QAWS_STATUS_OK ||
					qaws_internal_sg_conormal(y, E[b].cv, 0.5 * ((double)p0 + p1), 1, c) != QAWS_STATUS_OK || qaws_internal_sg_integrate(y, 4 * L, c) != QAWS_STATUS_OK)
					continue;
				mid[0] = y[0], mid[1] = y[1], t0 = 0;
				q[0] = mk_dist_raw(c, &E[a], mid, &s1, &t0);
				if (fabs(q[0] - 4 * L) <= 1e-3 * L)
				{
					rep[b] = rep[a];
					break;
				}
			}
		}
		for (i = 0; rep && i < nv; i++)
			if (lab[i] < ne)
				lab[i] = rep[lab[i]];
	}
	/* the crossings: on each mesh edge between differently labelled
	   vertices, where the label changes (bisection), each found once */
	if (st == QAWS_STATUS_OK && !waved)
	{
		nt = qaws_mesh_2d_get_triangle_count(mesh);
		while (hsize < 4 * nt + 16) hsize <<= 1;
		hash = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), hsize));
		if (!hash)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < hsize && st == QAWS_STATUS_OK; i++) hash[i] = 0xffffffffu;
		if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 3, nt))
			st = QAWS_STATUS_CANCELLED;
		for (i = 0; i < nt && st == QAWS_STATUS_OK; i++)
		{
			unsigned int v[3], e, ids[3], nc = 0, lv[3];
			double cuv[3][2], crad[3];
			if (QAWS_PG_STEP(&pg, i))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			qaws_mesh_2d_get_triangle(v, mesh, i);
			for (e = 0; e < 3; e++)
			{
				unsigned int a = v[e] < v[(e + 1) % 3] ? v[e] : v[(e + 1) % 3], b = v[e] < v[(e + 1) % 3] ? v[(e + 1) % 3] : v[e];
				unsigned int slot = (unsigned int)((a * 2654435761u) ^ (b * 40503u)) & (hsize - 1), id = 0xffffffffu;
				while (hash[slot] != 0xffffffffu)
				{
					if (cr[hash[slot]].a == a && cr[hash[slot]].b == b) { id = hash[slot]; break; }
					slot = (slot + 1) & (hsize - 1);
				}
				if (id == 0xffffffffu)
				{
					sm_cross* x;
					if (!sr_grow((void**)&cr, &capcr, (size_t)ncr + 1, sizeof(sm_cross)))
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					x = &cr[ncr];
					memset(x, 0, sizeof(*x));
					x->a = a; x->b = b;
					if (lab[a] != 0xffffffffu && lab[b] != 0xffffffffu && lab[a] != lab[b])
					{
						qaws_vec2 pa = qaws_mesh_2d_get_vertex(mesh, a), pb = qaws_mesh_2d_get_vertex(mesh, b);
						double l0 = 0, l1 = 1, len = hypot((double)pb.x - pa.x, (double)pb.y - pa.y), tm = 0;
						unsigned int it;
						memcpy(ws, vst + 2 * ne * a, sizeof(double) * 2 * ne);
						for (it = 0; it < 60 && (l1 - l0) * len > 0.05 * c->tol && (l1 - l0) * len > L / 32; it++)
						{
							double xm[2], lm = 0.5 * (l0 + l1);
							xm[0] = pa.x + lm * ((double)pb.x - pa.x); xm[1] = pa.y + lm * ((double)pb.y - pa.y);
							if (mk_rep(rep, mk_label(c, E, ne, xm, ws, dd, &tm)) == lab[a]) l0 = lm; else l1 = lm;
						}
						{
							/* (then where the two edges' times agree, by regula falsi (Illinois) when they bracket it; else on
							   by bisection) */
							unsigned int const fa = lab[a], fb = lab[b];
							double g0, g1, xm[2];
							int sideflag = 0;
							xm[0] = pa.x + l0 * ((double)pb.x - pa.x); xm[1] = pa.y + l0 * ((double)pb.y - pa.y);
							g0 = mk_dist(c, &E[fa], xm, &ws[2 * fa], &ws[2 * fa + 1]) - mk_dist(c, &E[fb], xm, &ws[2 * fb], &ws[2 * fb + 1]);
							xm[0] = pa.x + l1 * ((double)pb.x - pa.x); xm[1] = pa.y + l1 * ((double)pb.y - pa.y);
							g1 = mk_dist(c, &E[fa], xm, &ws[2 * fa], &ws[2 * fa + 1]) - mk_dist(c, &E[fb], xm, &ws[2 * fb], &ws[2 * fb + 1]);
							if (g0 <= 0 && g1 >= 0 && g1 - g0 > 0 && fabs(g0) < 1e299 && fabs(g1) < 1e299)
							{
								for (it = 0; it < 30 && (l1 - l0) * len > 0.05 * c->tol; it++)
								{
									double const lm = fmin(l1, fmax(l0, l0 - g0 * (l1 - l0) / (g1 - g0)));
									double g;
									xm[0] = pa.x + lm * ((double)pb.x - pa.x); xm[1] = pa.y + lm * ((double)pb.y - pa.y);
									g = mk_dist(c, &E[fa], xm, &ws[2 * fa], &ws[2 * fa + 1]) - mk_dist(c, &E[fb], xm, &ws[2 * fb], &ws[2 * fb + 1]);
									if (!(fabs(g) < 1e299))
										break;
									if (fabs(g) <= 1e-12 * L)
									{
										l0 = l1 = lm;
										break;
									}
									if (g < 0)
									{
										l0 = lm, g0 = g;
										if (sideflag < 0) g1 *= 0.5;
										sideflag = -1;
									}
									else
									{
										l1 = lm, g1 = g;
										if (sideflag > 0) g0 *= 0.5;
										sideflag = 1;
									}
								}
							}
							for (; it < 60 && (l1 - l0) * len > 0.05 * c->tol; it++)
							{
								double lm = 0.5 * (l0 + l1);
								xm[0] = pa.x + lm * ((double)pb.x - pa.x); xm[1] = pa.y + lm * ((double)pb.y - pa.y);
								if (mk_rep(rep, mk_label(c, E, ne, xm, ws, dd, &tm)) == lab[a]) l0 = lm; else l1 = lm;
							}
						}
						x->uv[0] = pa.x + 0.5 * (l0 + l1) * ((double)pb.x - pa.x);
						x->uv[1] = pa.y + 0.5 * (l0 + l1) * ((double)pb.y - pa.y);
						mk_label(c, E, ne, x->uv, ws, dd, &x->r);
						x->ok = x->r < 1e299;
						/* at the boundary (feet so near a line do not settle): the
						   skeleton meets it only at corners, so the corner within a
						   mesh edge, else nothing */
						if (x->ok && x->r < 1e-3 * L)
						{
							double p3[3], dc = 1e300;
							unsigned int q, kc = 0;
							sm_point3(c, x->uv[0], x->uv[1], p3);
							for (q = 0; q < ne; q++)
								if (sm_d3(p3, E[q].corner + 2) < dc) { dc = sm_d3(p3, E[q].corner + 2); kc = q; }
							x->ok = dc <= 2 * L;
							x->uv[0] = E[kc].corner[0]; x->uv[1] = E[kc].corner[1]; x->r = 0;
						}
						x->fa = lab[a]; x->fb = lab[b];
						if (x->ok && x->r > ax->best[2]) { ax->best[0] = x->uv[0]; ax->best[1] = x->uv[1]; ax->best[2] = x->r; }
					}
					hash[slot] = ncr;
					id = ncr++;
				}
				ids[e] = id;
			}
			if (st != QAWS_STATUS_OK)
				break;
			for (e = 0; e < 3; e++)
			{
				sm_cross const* x = &cr[ids[e]];
				lv[e] = lab[v[e]];
				if (x->ok)
				{
					cuv[nc][0] = x->uv[0]; cuv[nc][1] = x->uv[1]; crad[nc] = x->r;
					nc++;
				}
			}
			if (nc == 2)
				st = sm_add_seg(ax, cuv[0], crad[0], cuv[1], crad[1]);
			else if (nc == 3 && lv[0] != lv[1] && lv[1] != lv[2] && lv[0] != lv[2])
			{
				/* three fronts meet: equally far from the three lines, by Newton
				   from the crossings' centre (kept there if it does not settle) */
				double p[2], sv[6], bp[2], br = (crad[0] + crad[1] + crad[2]) / 3, bres = 1e300;
				double span = hypot(cuv[1][0] - cuv[0][0], cuv[1][1] - cuv[0][1]) + hypot(cuv[2][0] - cuv[0][0], cuv[2][1] - cuv[0][1]);
				unsigned int itn, a2, q, dup = 0;
				p[0] = bp[0] = (cuv[0][0] + cuv[1][0] + cuv[2][0]) / 3;
				p[1] = bp[1] = (cuv[0][1] + cuv[1][1] + cuv[2][1]) / 3;
				for (q = 0; q < 3; q++) { sv[2 * q] = vst[2 * ne * v[q] + 2 * lv[q]]; sv[2 * q + 1] = vst[2 * ne * v[q] + 2 * lv[q] + 1]; }
				for (itn = 0; itn < 20; itn++)
				{
					double d3[3], F[2], J[4], det, res;
					for (q = 0; q < 3; q++) d3[q] = mk_dist(c, &E[lv[q]], p, &sv[2 * q], &sv[2 * q + 1]);
					if (!(d3[0] > -1e299 && d3[1] > -1e299 && d3[2] > -1e299))
						break;
					F[0] = d3[0] - d3[1]; F[1] = d3[0] - d3[2];
					res = fabs(F[0]) + fabs(F[1]);
					/* (only near the triangle: a far root is another meeting) */
					if (res < bres && hypot(p[0] - cuv[0][0], p[1] - cuv[0][1]) <= 2 * span + 4 * c->tol)
					{
						bres = res; bp[0] = p[0]; bp[1] = p[1]; br = (d3[0] + d3[1] + d3[2]) / 3;
					}
					if (res <= 1e-3 * c->tol)
						break;
					for (a2 = 0; a2 < 2; a2++)
					{
						double px[2], e3[3], s2[6], hs = SM_FD_STEP * c->diag;
						memcpy(s2, sv, sizeof(s2));
						px[0] = p[0] + (a2 == 0 ? hs : 0); px[1] = p[1] + (a2 == 1 ? hs : 0);
						for (q = 0; q < 3; q++) e3[q] = mk_dist(c, &E[lv[q]], px, &s2[2 * q], &s2[2 * q + 1]);
						J[a2] = ((e3[0] - e3[1]) - F[0]) / hs;
						J[2 + a2] = ((e3[0] - e3[2]) - F[1]) / hs;
					}
					det = J[0] * J[3] - J[1] * J[2];
					if (!(fabs(det) > 0))
						break;
					p[0] -= (J[3] * F[0] - J[1] * F[1]) / det;
					p[1] -= (J[0] * F[1] - J[2] * F[0]) / det;
				}
				/* found already from a neighbouring triangle: the same junction */
				for (q = 0; q < ax->njun && !dup; q++)
					if (hypot(ax->junction[3 * q] - bp[0], ax->junction[3 * q + 1] - bp[1]) <= 100 * c->tol)
					{
						bp[0] = ax->junction[3 * q]; bp[1] = ax->junction[3 * q + 1]; br = ax->junction[3 * q + 2];
						dup = 1;
					}
				if (!dup)
				{
					if (!sr_grow((void**)&ax->junction, &ax->capjun, qaws_internal_mul2(3, (size_t)ax->njun + 1), sizeof(double)))
						st = QAWS_STATUS_ALLOCATION_FAILURE;
					else
					{
						ax->junction[3 * ax->njun] = bp[0]; ax->junction[3 * ax->njun + 1] = bp[1]; ax->junction[3 * ax->njun + 2] = br;
						ax->njun++;
						if (br > ax->best[2]) { ax->best[0] = bp[0]; ax->best[1] = bp[1]; ax->best[2] = br; }
					}
				}
				for (q = 0; q < 3 && st == QAWS_STATUS_OK; q++)
					st = sm_add_seg(ax, bp, br, cuv[q], crad[q]);
			}
		}
	}
	for (i = 0; poly && i < ne; i++) qaws_internal_free(poly[i].s);
	qaws_internal_free(poly); qaws_internal_free(ed); qaws_internal_free(eside); qaws_internal_free(rep);
	for (i = 0; i < ne; i++) qaws_curve_destroy(E[i].cv);
	qaws_internal_free(E); qaws_internal_free(lab); qaws_internal_free(vt); qaws_internal_free(vst); qaws_internal_free(dd); qaws_internal_free(ws); qaws_internal_free(hash); qaws_internal_free(cr);
	qaws_mesh_2d_destroy(mesh);
	qaws_internal_free(loops);
	if (st == QAWS_STATUS_OK && desc && desc->pure)
		st = sm_pure(ax, L);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_medial_axis_destroy(ax);
		return st;
	}
	qaws_pg_end(&pg);
	*out_axis = ax;
	return QAWS_STATUS_OK;
}
