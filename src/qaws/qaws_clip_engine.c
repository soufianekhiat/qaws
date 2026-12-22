/*
 * Boolean operations on regions of curves: a planar arrangement of the input
 * curves, faces with subject / clip winding numbers, Clipper2's truth tables.
 *
 *   1. sources: every curve of every path (an unclosed closed-operand path
 *      gets a closing line)
 *   2. hits: one batched intersection of all sources, self-intersections
 *      included; crossings, touches and shared stretches
 *   3. vertices: curve ends and hits, clustered within the tolerance; a
 *      vertex within the tolerance of a source cuts it there (snap rounding)
 *   4. edges: each source cut at its vertices; edges of closed operands that
 *      run along each other merged, their winding steps summed; edges whose
 *      steps cancel dropped
 *   5. graph: half-edges sorted around each vertex by tangent (ties by the
 *      curves' bending); faces are the cycles of "next" (turn clockwise)
 *   6. faces: counter-clockwise cycles bound faces; each clockwise cycle is
 *      a component's outside and belongs to the face around it
 *   7. windings from the unbounded face across edges; inside by the clip
 *      type on the fill rule
 *   8. output: half-edges with the inside on the left walked into loops,
 *      pieces of one source fused, line runs joined into polylines; nesting
 *      from the face components
 *   9. open subjects: cut at the closed sources, each piece kept by where
 *      its middle lies
 */

#include "qaws_platform.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_operations.h"
#include "qaws_curve_batch.h"
#include "qaws_curve_batch_intersect.h"
#include "qaws_bezier.h"
#include "qaws_rational_bezier.h"
#include "qaws_bspline.h"
#include "qaws_nurbs.h"
#include "qaws_composite.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_flatten.h"
#include "internal/qaws_internal_span.h"
#include "internal/qaws_internal_path.h"
#include "internal/qaws_internal_broadphase.h"
#include "internal/qaws_internal_progress.h"
#include "internal/qaws_internal_clip.h"
#include "internal/qaws_internal_clip64.h"
#include "internal/qaws_internal_clip_faces.h"
#include "qaws_clip_engine.h"
#include "qaws_clip_engine.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define cl_eval QAWS_SFX(qaws_internal_clip_cl_eval)
#define cl_is_line_src QAWS_SFX(qaws_internal_clip_cl_is_line_src)
#define cl_origin QAWS_SFX(qaws_internal_clip_cl_origin)
#define cl_target QAWS_SFX(qaws_internal_clip_cl_target)
#define cl_half_area QAWS_SFX(qaws_internal_clip_cl_half_area)
#define cl_vfind QAWS_SFX(qaws_internal_clip_cl_vfind)
#define cl_res_vertex QAWS_SFX(qaws_internal_clip_cl_res_vertex)
#define cl_vertex_record QAWS_SFX(qaws_internal_clip_cl_vertex_record)
#define cl_emit_pieces QAWS_SFX(qaws_internal_clip_cl_emit_pieces)
#define cl_push_path QAWS_SFX(qaws_internal_clip_cl_push_path)
#define cl_output QAWS_SFX(qaws_internal_clip_cl_output)
#define cl_free_ctx QAWS_SFX(qaws_internal_clip_cl_free_ctx)

#include "internal/qaws_internal_clip_core.h"

typedef struct cl_cut
{
	double t;
	unsigned int v;
	double leave;   /* once cuts of one vertex are one, t the first: a corner of the curve among them, or t: where it leaves */
} cl_cut;

typedef struct cl_loop_curve
{
	qaws_curve* c;
} cl_loop_curve;


static double cl_tmin(qaws_curve const* c) { return c->parameter_range.min_value; }
static double cl_tmax(qaws_curve const* c) { return c->parameter_range.max_value; }

/* ======================================================================== */
/*  1. Sources                                                              */
/* ======================================================================== */

static qaws_status cl_temp_room(cl_ctx* x)
{
	CL_GROW(x->temp, x->ntemp, x->captemp, qaws_curve*);
	return QAWS_STATUS_OK;
}

/* c held by the context; destroyed when there is no room to hold it (it would leak) */
static qaws_status cl_temp(cl_ctx* x, qaws_curve* c)
{
	qaws_status s = cl_temp_room(x);
	if (s != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(c);
		return s;
	}
	x->temp[x->ntemp++] = c;
	return QAWS_STATUS_OK;
}

static qaws_status cl_line(cl_ctx* x, double const* a, double const* b, qaws_curve** out)
{
	qaws_scalar cp[4];
	qaws_bezier_desc bd;
	qaws_status s;
	cp[0] = (qaws_scalar)a[0]; cp[1] = (qaws_scalar)a[1];
	cp[2] = (qaws_scalar)b[0]; cp[3] = (qaws_scalar)b[1];
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	s = qaws_curve_create_bezier(out, &bd);
	if (s == QAWS_STATUS_OK)
		s = cl_temp(x, *out);
	return s;
}

qaws_status cl_eval(qaws_curve const* c, double t, double* p, double* d);

#define CL_FOLDS 8

/* the parameters where a straight curve (all of it on one line, to rounding) turns back along itself, at most CL_FOLDS;
   0 for any other. Such a curve lies on itself, which no crossing of two sources shows. */
static unsigned int cl_folds(qaws_curve const* c, double* at)
{
	double const eps = sizeof(qaws_scalar) == 4 ? 1e-6 : 1e-14;
	unsigned int n = c->degree, k, i, turns = 0, pass;
	double o[2], dir[2] = { 0, 0 }, far = 0, lim, was = 0, last = 0;
	if (n < 2 || (c->kind != QAWS_CURVE_KIND_BEZIER && c->kind != QAWS_CURVE_KIND_RATIONAL_BEZIER && c->kind != QAWS_CURVE_KIND_BSPLINE &&
		c->kind != QAWS_CURVE_KIND_NURBS))
		return 0;
	cl_eval(c, cl_tmin(c), o, NULL);
	/* degree + 1 points on the line put a whole span on it: the farthest gives its direction, then all are held against it */
	lim = eps * (fabs(o[0]) + fabs(o[1]));
	for (pass = 0; pass < 2; pass++)
	{
		for (k = 0; k < c->span_count; k++)
			for (i = 0; i <= n; i++)
			{
				double a = c->span_boundaries[k], p[2];
				cl_eval(c, a + (c->span_boundaries[k + 1] - a) * i / n, p, NULL);
				p[0] -= o[0], p[1] -= o[1];
				if (pass && fabs(dir[0] * p[1] - dir[1] * p[0]) > lim)
					return 0;
				if (!pass && hypot(p[0], p[1]) > far)
					far = hypot(p[0], p[1]), dir[0] = p[0] / far, dir[1] = p[1] / far;
			}
		lim += eps * far;
		if (!(far > lim))
			return 0;
	}
	/* where its way along the line changes, between the middles of 4 parts per degree */
	for (i = 0; i < 4 * n * c->span_count; i++)
	{
		double a = c->span_boundaries[i / (4 * n)], t = a + (c->span_boundaries[i / (4 * n) + 1] - a) * (i % (4 * n) + 0.5) / (4 * n), p[2], d[2], w;
		cl_eval(c, t, p, d);
		w = d[0] * dir[0] + d[1] * dir[1];
		if (w == 0)
			continue;
		if (last != 0 && (w < 0) != (last < 0) && turns < CL_FOLDS)
		{
			double lo = was, hi = t;
			for (k = 0; k < 60; k++)
			{
				double m = 0.5 * (lo + hi);
				cl_eval(c, m, p, d);
				if ((d[0] * dir[0] + d[1] * dir[1] < 0) == (last < 0)) lo = m;
				else hi = m;
			}
			at[turns++] = hi;
		}
		last = w, was = t;
	}
	return turns;
}

/* A source curve. A straight one that turns back is taken as the lines between its turns (parameters along them in
   proportion). Polylines (degree-1 B-splines) are split into one line
   per segment and composites into their segments, so every corner is a
   vertex and a path doubling back on itself meets itself as two sources;
   (base, scale) maps a source's parameter back to the input curve's. */
static qaws_status cl_add_curve(cl_ctx* x, qaws_curve const* c, unsigned int operand, unsigned int path, unsigned int curve,
	double base, double scale)
{
	if (c->kind == QAWS_CURVE_KIND_BSPLINE && c->degree == 1)
	{
		qaws_bspline_impl const* impl = (qaws_bspline_impl const*)c->impl;
		unsigned int k;
		for (k = 0; k + 1 < impl->control_point_count; k++)
		{
			double a[2], b[2], t0 = impl->knots[k + 1], t1 = impl->knots[k + 2];
			qaws_curve* line = NULL;
			qaws_status s;
			a[0] = impl->control_points[2 * k]; a[1] = impl->control_points[2 * k + 1];
			b[0] = impl->control_points[2 * k + 2]; b[1] = impl->control_points[2 * k + 3];
			if ((a[0] == b[0] && a[1] == b[1]) || !(t1 > t0))
				continue;
			s = cl_line(x, a, b, &line);
			if (s == QAWS_STATUS_OK)
				s = cl_add_curve(x, line, operand, path, curve, base + scale * t0, scale * (t1 - t0));
			if (s != QAWS_STATUS_OK)
				return s;
		}
		return QAWS_STATUS_OK;
	}
	if (c->kind == QAWS_CURVE_KIND_COMPOSITE)
	{
		qaws_composite_impl const* impl = (qaws_composite_impl const*)c->impl;
		unsigned int k;
		for (k = 0; k < impl->segment_count; k++)
		{
			qaws_curve const* g = impl->segments[k];
			double a = cl_tmin(g), b = cl_tmax(g);
			/* composite parameter k + (t - a) / (b - a) */
			qaws_status s = cl_add_curve(x, g, operand, path, curve, base + scale * (k - a / (b - a)), scale / (b - a));
			if (s != QAWS_STATUS_OK)
				return s;
		}
		return QAWS_STATUS_OK;
	}
	if (operand < 2)
	{
		double at[CL_FOLDS + 2];
		unsigned int k, n = cl_folds(c, at + 1);
		at[0] = cl_tmin(c), at[n + 1] = cl_tmax(c);
		for (k = 0; k <= n && n; k++)
		{
			double a[2], b[2];
			qaws_curve* line = NULL;
			qaws_status s;
			cl_eval(c, at[k], a, NULL), cl_eval(c, at[k + 1], b, NULL);
			if (a[0] == b[0] && a[1] == b[1])
				continue;
			s = cl_line(x, a, b, &line);
			if (s == QAWS_STATUS_OK)
				s = cl_add_curve(x, line, operand, path, curve, base + scale * at[k], scale * (at[k + 1] - at[k]));
			if (s != QAWS_STATUS_OK)
				return s;
		}
		if (n)
			return QAWS_STATUS_OK;
	}
	CL_GROW(x->src, x->nsrc, x->capsrc, cl_src);
	x->src[x->nsrc].c = c;
	x->src[x->nsrc].operand = operand;
	x->src[x->nsrc].path = path;
	x->src[x->nsrc].curve = curve;
	x->src[x->nsrc].base = base;
	x->src[x->nsrc].scale = scale;
	x->nsrc++;
	return QAWS_STATUS_OK;
}
qaws_status cl_eval(qaws_curve const* c, double t, double* p, double* d);


static qaws_status cl_add_paths(cl_ctx* x, qaws_path_2d const* paths, unsigned int count, unsigned int operand)
{
	unsigned int i, j;
	for (i = 0; i < count; i++)
	{
		qaws_path_2d const* p = &paths[i];
		qaws_status s;
		if (p->curve_count && !p->curves)
			return QAWS_STATUS_INVALID_ARGUMENT;
		for (j = 0; j < p->curve_count; j++)
		{
			if (!p->curves[j])
				return QAWS_STATUS_INVALID_ARGUMENT;
			if (p->curves[j]->dimension != QAWS_DIMENSION_2D)
				return QAWS_STATUS_INVALID_DIMENSION;
			s = cl_add_curve(x, p->curves[j], operand, i, j, 0.0, 1.0);
			if (s != QAWS_STATUS_OK)
				return s;
		}
		/* a region's path that does not close gets the line back to its start */
		if (operand < 2 && p->curve_count)
		{
			qaws_curve const* f = p->curves[0];
			qaws_curve const* l = p->curves[p->curve_count - 1];
			double a[2], b[2];
			cl_eval(f, cl_tmin(f), a, NULL);
			cl_eval(l, cl_tmax(l), b, NULL);
			if (hypot(a[0] - b[0], a[1] - b[1]) > x->tol)
			{
				qaws_curve* line = NULL;
				s = cl_line(x, b, a, &line);
				if (s == QAWS_STATUS_OK)
					s = cl_add_curve(x, line, operand, i, p->curve_count, 0.0, 1.0);
				if (s != QAWS_STATUS_OK)
					return s;
			}
		}
	}
	return QAWS_STATUS_OK;
}

/* ======================================================================== */
/*  2-3. Hits and vertices                                                  */
/* ======================================================================== */

static qaws_status cl_point_add(cl_ctx* x, double const* p, unsigned int sa, double ta, unsigned int sb, double tb)
{
	cl_point* q;
	CL_GROW(x->pts, x->npts, x->cappts, cl_point);
	q = &x->pts[x->npts];
	q->p[0] = p[0]; q->p[1] = p[1];
	q->sa = sa; q->ta = ta; q->sb = sb; q->tb = tb;
	q->parent = x->npts;
	x->npts++;
	return QAWS_STATUS_OK;
}

static unsigned int cl_find(cl_point* pts, unsigned int i)
{
	while (pts[i].parent != i)
	{
		pts[i].parent = pts[pts[i].parent].parent;
		i = pts[i].parent;
	}
	return i;
}

static unsigned int cl_cell_hash(long long cx, long long cy, unsigned int mask)
{
	unsigned long long h = (unsigned long long)cx * 0x9E3779B97F4A7C15ull ^ (unsigned long long)cy * 0xC2B2AE3D27D4EB4Full;
	return (unsigned int)(h >> 32) & mask;
}

/* points within the tolerance are one vertex: a hash grid of tolerance-sized
   cells, each point joined with the points of the 9 cells around it */
static qaws_status cl_cluster(cl_ctx* x)
{
	unsigned int size = 1, mask, i, *head, *link;
	while (size < 2 * x->npts + 16) size <<= 1;
	mask = size - 1;
	head = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size + x->npts + 1)));
	if (!head)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	link = head + size;
	for (i = 0; i < size; i++) head[i] = CL_NONE;
	for (i = 0; i < x->npts; i++)
	{
		long long cx = (long long)floor(x->pts[i].p[0] / x->tol), cy = (long long)floor(x->pts[i].p[1] / x->tol);
		int dx, dy;
		for (dx = -1; dx <= 1; dx++)
			for (dy = -1; dy <= 1; dy++)
			{
				unsigned int k = head[cl_cell_hash(cx + dx, cy + dy, mask)];
				for (; k != CL_NONE; k = link[k])
					if (hypot(x->pts[k].p[0] - x->pts[i].p[0], x->pts[k].p[1] - x->pts[i].p[1]) <= x->tol)
					{
						unsigned int a = cl_find(x->pts, k), b = cl_find(x->pts, i);
						if (a != b) x->pts[a > b ? a : b].parent = a < b ? a : b;
					}
			}
		{
			unsigned int hsh = cl_cell_hash(cx, cy, mask);
			link[i] = head[hsh];
			head[hsh] = i;
		}
	}
	qaws_internal_free(head);
	/* compact roots into vertices: averaged position, a crossing's sources
	   preferred for the record */
	{
		unsigned int* id = (unsigned int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(unsigned int), (x->npts + 1)));
		unsigned int* cnt;
		if (!id)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		x->nv = 0;
		for (i = 0; i < x->npts; i++)
			id[i] = cl_find(x->pts, i) == i ? x->nv++ : CL_NONE;
		/* every point straight to its root before parents are reused below */
		for (i = 0; i < x->npts; i++)
			x->pts[i].parent = cl_find(x->pts, i);
		x->v = (cl_vertex*)qaws_internal_zalloc(x->nv ? x->nv : 1, sizeof(cl_vertex));
		cnt = (unsigned int*)qaws_internal_scratch_zalloc(x->nv ? x->nv : 1, sizeof(unsigned int));
		if (!x->v || !cnt)
		{
			qaws_internal_free(id); qaws_internal_free(cnt);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		for (i = 0; i < x->nv; i++)
			x->v[i].sa = x->v[i].sb = CL_NONE;
		for (i = 0; i < x->npts; i++)
		{
			unsigned int r = id[x->pts[i].parent];
			cl_vertex* v = &x->v[r];
			v->p[0] += x->pts[i].p[0];
			v->p[1] += x->pts[i].p[1];
			cnt[r]++;
			if (v->sa == CL_NONE || (v->sb == CL_NONE && x->pts[i].sb != CL_NONE))
			{
				v->sa = x->pts[i].sa; v->ta = x->pts[i].ta;
				v->sb = x->pts[i].sb; v->tb = x->pts[i].tb;
			}
			x->pts[i].parent = r;   /* from here on: the vertex id */
		}
		for (i = 0; i < x->nv; i++)
		{
			x->v[i].p[0] /= cnt[i];
			x->v[i].p[1] /= cnt[i];
		}
		qaws_internal_free(id);
		qaws_internal_free(cnt);
	}
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Line x line hits, in double: from float or integer inputs the cross     */
/*  products are exact, so each hit is one rounding away; collinear lines   */
/*  overlap exactly                                                         */
/* ------------------------------------------------------------------------ */

typedef struct cl_lseg
{
	double a[2], b[2], lo[2], hi[2];
	unsigned int src;
} cl_lseg;

static double cl_cross(double ax, double ay, double bx, double by)
{
	return ax * by - ay * bx;
}

/* an end of one line within the tolerance of the other line's inside cuts it
   there, though the rounded crossing missed */
static qaws_status cl_line_near_end(cl_ctx* x, cl_lseg const* A, cl_lseg const* B, double l1, double l2)
{
	cl_lseg const* S[2] = { A, B };
	double L[2] = { l1, l2 };
	unsigned int k, e;
	for (k = 0; k < 2; k++)
	{
		cl_lseg const* P = S[k];      /* the line cut */
		cl_lseg const* Q = S[1 - k];  /* the line whose end is near */
		double d[2] = { P->b[0] - P->a[0], P->b[1] - P->a[1] };
		if (!(L[k] > 0))
			continue;
		for (e = 0; e < 2; e++)
		{
			double const* q = e ? Q->b : Q->a;
			double t = ((q[0] - P->a[0]) * d[0] + (q[1] - P->a[1]) * d[1]) / L[k], c;
			qaws_status s;
			if (!(t > 0 && t < 1))
				continue;
			c = cl_cross(q[0] - P->a[0], q[1] - P->a[1], d[0], d[1]);
			if (c * c > x->tol * x->tol * L[k])
				continue;
			s = k == 0 ? cl_point_add(x, q, A->src, t, B->src, (double)e) : cl_point_add(x, q, A->src, (double)e, B->src, t);
			if (s != QAWS_STATUS_OK)
				return s;
		}
	}
	return QAWS_STATUS_OK;
}

/* the line's parameter at its end points t = 0 and 1 (a Bezier: [0, 1]) */
static qaws_status cl_line_pair(cl_ctx* x, cl_lseg const* A, cl_lseg const* B)
{
	double d1[2] = { A->b[0] - A->a[0], A->b[1] - A->a[1] }, d2[2] = { B->b[0] - B->a[0], B->b[1] - B->a[1] };
	double w[2] = { B->a[0] - A->a[0], B->a[1] - A->a[1] };
	double den = cl_cross(d1[0], d1[1], d2[0], d2[1]);
	double l1 = d1[0] * d1[0] + d1[1] * d1[1];
	double l2 = d2[0] * d2[0] + d2[1] * d2[1];
	int a_open = x->src[A->src].operand == 2, b_open = x->src[B->src].operand == 2;
	int collinear;
	if (a_open && b_open)
		return QAWS_STATUS_OK;
	/* lines whose ends lie within the tolerance of the other's line are
	   collinear: an almost parallel crossing lands anywhere along them */
	{
		double tl = x->tol;
		double ea = cl_cross(w[0], w[1], d1[0], d1[1]);
		double eb = cl_cross(B->b[0] - A->a[0], B->b[1] - A->a[1], d1[0], d1[1]);
		double fa = cl_cross(A->a[0] - B->a[0], A->a[1] - B->a[1], d2[0], d2[1]);
		double fb = cl_cross(A->b[0] - B->a[0], A->b[1] - B->a[1], d2[0], d2[1]);
		collinear = (l1 > 0 && ea * ea <= tl * tl * l1 && eb * eb <= tl * tl * l1) ||
			(l2 > 0 && fa * fa <= tl * tl * l2 && fb * fb <= tl * tl * l2);
	}
	if (den != 0 && !collinear)
	{
		double t = cl_cross(w[0], w[1], d2[0], d2[1]) / den, u = cl_cross(w[0], w[1], d1[0], d1[1]) / den, p[2];
		if (t < 0 || t > 1 || u < 0 || u > 1)
			return cl_line_near_end(x, A, B, l1, l2);
		/* both at their ends: a corner or a junction, already a point */
		if ((t == 0 || t == 1) && (u == 0 || u == 1))
			return QAWS_STATUS_OK;
		p[0] = A->a[0] + t * d1[0];
		p[1] = A->a[1] + t * d1[1];
		/* an end exactly on the other line stays exact */
		if (t == 0) { p[0] = A->a[0]; p[1] = A->a[1]; }
		else if (t == 1) { p[0] = A->b[0]; p[1] = A->b[1]; }
		else if (u == 0) { p[0] = B->a[0]; p[1] = B->a[1]; }
		else if (u == 1) { p[0] = B->b[0]; p[1] = B->b[1]; }
		return cl_point_add(x, p, A->src, t, B->src, u);
	}
	/* parallel: collinear lines overlap on the projections of their ends */
	if (!collinear || !(l1 > 0) || !(l2 > 0))
		return QAWS_STATUS_OK;
	{
		double sc = (B->a[0] - A->a[0]) * d1[0] + (B->a[1] - A->a[1]) * d1[1];
		double sd = (B->b[0] - A->a[0]) * d1[0] + (B->b[1] - A->a[1]) * d1[1];
		double s0 = sc / l1, s1 = sd / l1, lo = s0 < s1 ? s0 : s1, hi = s0 < s1 ? s1 : s0;
		double ta, tb, ua, ub, pa[2], pb[2];
		qaws_status s;
		if (lo < 0) lo = 0;
		if (hi > 1) hi = 1;
		if (!(hi >= lo))
			return QAWS_STATUS_OK;
		/* (B shorter than the tolerance and across A: no length along it to measure by) */
		if (s0 == s1)
			return cl_line_near_end(x, A, B, l1, l2);
		/* B's parameters at the overlap's ends: u = (s - s0) / (s1 - s0) */
		ta = lo; tb = hi;
		ua = (lo - s0) / (s1 - s0); ub = (hi - s0) / (s1 - s0);
		pa[0] = A->a[0] + ta * d1[0]; pa[1] = A->a[1] + ta * d1[1];
		pb[0] = A->a[0] + tb * d1[0]; pb[1] = A->a[1] + tb * d1[1];
		if (ta == 0) { pa[0] = A->a[0]; pa[1] = A->a[1]; }
		if (tb == 1) { pb[0] = A->b[0]; pb[1] = A->b[1]; }
		if (ua == 0 || ua == 1) { pa[0] = ua == 0 ? B->a[0] : B->b[0]; pa[1] = ua == 0 ? B->a[1] : B->b[1]; }
		if (ub == 0 || ub == 1) { pb[0] = ub == 0 ? B->a[0] : B->b[0]; pb[1] = ub == 0 ? B->a[1] : B->b[1]; }
		s = cl_point_add(x, pa, A->src, ta, B->src, ua);
		if (s == QAWS_STATUS_OK && hi > lo)
			s = cl_point_add(x, pb, A->src, tb, B->src, ub);
		return s;
	}
}

typedef struct cl_line_ctx
{
	cl_ctx* x;
	cl_lseg const* L;
} cl_line_ctx;

static qaws_status cl_line_visit(void* user, unsigned int i, unsigned int j)
{
	cl_line_ctx* c = (cl_line_ctx*)user;
	cl_lseg const* A = &c->L[i];
	cl_lseg const* B = &c->L[j];
	return A->src < B->src ? cl_line_pair(c->x, A, B) : cl_line_pair(c->x, B, A);
}
int cl_is_line_src(cl_ctx const* x, unsigned int i);


static qaws_status cl_line_hits(cl_ctx* x)
{
	unsigned int n = 0, i, j;
	cl_lseg* L = (cl_lseg*)qaws_internal_malloc(qaws_internal_mul2(sizeof(cl_lseg), (x->nsrc ? x->nsrc : 1)));
	qaws_status s = QAWS_STATUS_OK;
	if (!L)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < x->nsrc; i++)
	{
		qaws_bezier_impl const* impl;
		cl_lseg* g;
		if (!cl_is_line_src(x, i))
			continue;
		impl = (qaws_bezier_impl const*)x->src[i].c->impl;
		g = &L[n++];
		g->a[0] = impl->control_points[0]; g->a[1] = impl->control_points[1];
		g->b[0] = impl->control_points[2]; g->b[1] = impl->control_points[3];
		g->lo[0] = g->a[0] < g->b[0] ? g->a[0] : g->b[0];
		g->lo[1] = g->a[1] < g->b[1] ? g->a[1] : g->b[1];
		g->hi[0] = g->a[0] < g->b[0] ? g->b[0] : g->a[0];
		g->hi[1] = g->a[1] < g->b[1] ? g->b[1] : g->a[1];
		g->src = i;
	}
	/* the pairs of overlapping boxes, from the shared uniform grid */
	if (n > 1)
	{
		qaws_bp_box* boxes = (qaws_bp_box*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(qaws_bp_box), n));
		cl_line_ctx lc;
		if (!boxes) { qaws_internal_free(L); return QAWS_STATUS_ALLOCATION_FAILURE; }
		for (i = 0; i < n; i++)
		{
			boxes[i].lo[0] = L[i].lo[0]; boxes[i].hi[0] = L[i].hi[0];
			boxes[i].lo[1] = L[i].lo[1]; boxes[i].hi[1] = L[i].hi[1];
			boxes[i].lo[2] = boxes[i].hi[2] = 0;
		}
		lc.x = x;
		lc.L = L;
		s = qaws_internal_broadphase(NULL, boxes, n, 2, NULL, cl_line_visit, &lc);
		qaws_internal_free(boxes);
	}
	(void)j;
	qaws_internal_free(L);
	return s;
}

static double cl_project(cl_ctx const* x, unsigned int src, double const* q, double t);

/* snap rounding: a vertex within the tolerance of a source's inside cuts the
   source there, so none passes a vertex that clustering moved onto it, and
   sources along each other share their vertices (and so their edges) */
typedef struct cl_vsnap
{
	cl_ctx* x;
	unsigned int const* line_src;   /* boxes [0, nline): lines; then the curves' flat pieces */
	unsigned int nline;
	qaws_flat_seg const* segs;
	unsigned int v;
	qaws_status s;
} cl_vsnap;

static void cl_snap_visit(void* user, unsigned int item)
{
	cl_vsnap* sn = (cl_vsnap*)user;
	cl_ctx* x = sn->x;
	unsigned int src;
	qaws_scalar const* cp;
	double a[4];
	double const* q = x->v[sn->v].p;
	double d[2], l, t, c;
	if (item >= sn->nline)
	{
		qaws_flat_seg const* g = &sn->segs[item - sn->nline];
		double p[2], g0[2], u;
		if (sn->s != QAWS_STATUS_OK || q[0] < g->lo[0] - x->tol || q[0] > g->hi[0] + x->tol || q[1] < g->lo[1] - x->tol || q[1] > g->hi[1] + x->tol)
			return;
		g0[0] = g->p0[0]; g0[1] = g->p0[1];
		d[0] = g->p1[0] - g0[0]; d[1] = g->p1[1] - g0[1];
		l = d[0] * d[0] + d[1] * d[1];
		u = l > 0 ? ((q[0] - g0[0]) * d[0] + (q[1] - g0[1]) * d[1]) / l : 0;
		u = u < 0 ? 0 : (u > 1 ? 1 : u);
		if (hypot(q[0] - g0[0] - u * d[0], q[1] - g0[1] - u * d[1]) > g->r + x->tol)
			return;
		t = g->t0 + u * (g->t1 - g->t0);
		if (16 * g->r * g->r > l)
		{
			/* a piece bent far off its chord (a circle smaller than the flattening's tolerance is one piece): from the
			   nearest of its samples, not from the chord */
			double best = HUGE_VAL;
			unsigned int i;
			for (i = 0; i <= 16; i++)
			{
				double w = g->t0 + (g->t1 - g->t0) * i / 16.0, m;
				cl_eval(x->src[g->owner].c, w, p, NULL);
				m = hypot(p[0] - q[0], p[1] - q[1]);
				if (m < best)
					best = m, t = w;
			}
		}
		t = cl_project(x, g->owner, q, t);
		cl_eval(x->src[g->owner].c, t, p, NULL);
		if (!(t > cl_tmin(x->src[g->owner].c) && t < cl_tmax(x->src[g->owner].c)) || hypot(p[0] - q[0], p[1] - q[1]) > x->tol)
			return;
		sn->s = cl_point_add(x, q, g->owner, t, CL_NONE, 0);
		if (sn->s == QAWS_STATUS_OK)
			x->pts[x->npts - 1].parent = sn->v;
		return;
	}
	src = sn->line_src[item];
	cp = ((qaws_bezier_impl const*)x->src[src].c->impl)->control_points;
	a[0] = cp[0]; a[1] = cp[1]; a[2] = cp[2]; a[3] = cp[3];
	d[0] = a[2] - a[0]; d[1] = a[3] - a[1];
	l = d[0] * d[0] + d[1] * d[1];
	if (sn->s != QAWS_STATUS_OK || !(l > 0))
		return;
	t = ((q[0] - a[0]) * d[0] + (q[1] - a[1]) * d[1]) / l;
	if (!(t > 0 && t < 1))
		return;
	c = cl_cross(q[0] - a[0], q[1] - a[1], d[0], d[1]);
	if (c * c > x->tol * x->tol * l)
		return;
	sn->s = cl_point_add(x, q, src, t, CL_NONE, 0);
	if (sn->s == QAWS_STATUS_OK)
		x->pts[x->npts - 1].parent = sn->v;
}

static qaws_status cl_snap(cl_ctx* x)
{
	unsigned int n = 0, i, k, nseg = 0, capseg = 0;
	unsigned int* line_src = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (x->nsrc ? x->nsrc : 1)));
	qaws_flat_seg* segs = NULL;
	qaws_bp_box* boxes = NULL;
	qaws_bp_grid* grid = NULL;
	cl_vsnap sn;
	qaws_status s = line_src ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < x->nsrc && s == QAWS_STATUS_OK; i++)
		if (!cl_is_line_src(x, i))
			s = qaws_internal_flatten_curve(&segs, &nseg, &capseg, x->src[i].c, 2, (qaws_scalar)(x->ext / 1024), i);
	if (s == QAWS_STATUS_OK)
		boxes = (qaws_bp_box*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_bp_box), qaws_internal_add2(x->nsrc, (size_t)nseg + 1)));
	if (!boxes)
	{
		qaws_internal_free(line_src); qaws_internal_free(segs);
		return s == QAWS_STATUS_OK ? QAWS_STATUS_ALLOCATION_FAILURE : s;
	}
	for (i = 0; i < x->nsrc; i++)
	{
		qaws_scalar const* a;
		if (!cl_is_line_src(x, i))
			continue;
		a = ((qaws_bezier_impl const*)x->src[i].c->impl)->control_points;
		boxes[n].lo[0] = (a[0] < a[2] ? a[0] : a[2]) - x->tol;
		boxes[n].hi[0] = (a[0] < a[2] ? a[2] : a[0]) + x->tol;
		boxes[n].lo[1] = (a[1] < a[3] ? a[1] : a[3]) - x->tol;
		boxes[n].hi[1] = (a[1] < a[3] ? a[3] : a[1]) + x->tol;
		boxes[n].lo[2] = boxes[n].hi[2] = 0;
		line_src[n++] = i;
	}
	sn.nline = n;
	sn.segs = segs;
	for (i = 0; i < nseg; i++, n++)
	{
		for (k = 0; k < 2; k++)
		{
			boxes[n].lo[k] = segs[i].lo[k] - x->tol;
			boxes[n].hi[k] = segs[i].hi[k] + x->tol;
		}
		boxes[n].lo[2] = boxes[n].hi[2] = 0;
	}
	sn.x = x;
	sn.line_src = line_src;
	sn.s = QAWS_STATUS_OK;
	if (n && x->nv && qaws_internal_grid_create(&grid, boxes, n, 2) == QAWS_STATUS_OK)
	{
		for (i = 0; i < x->nv && sn.s == QAWS_STATUS_OK; i++)
		{
			double p[3];
			p[0] = x->v[i].p[0]; p[1] = x->v[i].p[1]; p[2] = 0;
			sn.v = i;
			qaws_internal_grid_ring(grid, p, 0, cl_snap_visit, &sn);
		}
		qaws_internal_grid_destroy(grid);
	}
	qaws_internal_free(line_src); qaws_internal_free(boxes); qaws_internal_free(segs);
	return sn.s;
}

/* the parameter of src nearest q, by Gauss-Newton from t on its range */
static double cl_project(cl_ctx const* x, unsigned int src, double const* q, double t)
{
	qaws_curve const* c = x->src[src].c;
	double lo = cl_tmin(c), hi = cl_tmax(c), p[2], d[2];
	unsigned int it;
	for (it = 0; it < 30; it++)
	{
		double dd, step, was = t;
		cl_eval(c, t, p, d);
		dd = d[0] * d[0] + d[1] * d[1];
		if (!(dd > 0))
			break;
		step = ((p[0] - q[0]) * d[0] + (p[1] - q[1]) * d[1]) / dd;
		t -= step;
		if (t < lo) t = lo;
		if (t > hi) t = hi;
		if (fabs(step) <= (hi - lo) * 1e-15 || t == was)
			break;
	}
	return t;
}

/* a tangent contact is found anywhere within sqrt(r * tolerance) of the
   true one (the curves part only quadratically there): one that near a
   source's end is at that end, where the sources meet at a corner */
static void cl_tangent_snap(cl_ctx const* x, unsigned int sa, unsigned int sb, double* ta, double* tb, double* p)
{
	double pa[2], da[2], pb[2], db[2], na, nb, reach, best;
	unsigned int k, e;
	int which = -1;
	cl_eval(x->src[sa].c, *ta, pa, da);
	cl_eval(x->src[sb].c, *tb, pb, db);
	na = hypot(da[0], da[1]);
	nb = hypot(db[0], db[1]);
	if (!(na > 0 && nb > 0) || fabs(cl_cross(da[0], da[1], db[0], db[1])) > CL_TANGENT_SIN * na * nb)
		return;
	reach = sqrt(x->ext * x->tol);
	best = reach;
	for (k = 0; k < 2; k++)
		for (e = 0; e < 2; e++)
		{
			qaws_curve const* c = x->src[k ? sb : sa].c;
			double q[2], d;
			cl_eval(c, e ? cl_tmax(c) : cl_tmin(c), q, NULL);
			d = hypot(q[0] - p[0], q[1] - p[1]);
			if (d <= best)
			{
				best = d;
				which = (int)(2 * k + e);
			}
		}
	if (which < 0)
		return;
	{
		qaws_curve const* c = x->src[which >= 2 ? sb : sa].c;
		double t = (which & 1) ? cl_tmax(c) : cl_tmin(c), end[2], q[2], u;
		cl_eval(c, t, end, NULL);
		/* (an end the other source passes by is no contact: the hit is where it was found) */
		u = which >= 2 ? cl_project(x, sa, end, *ta) : cl_project(x, sb, end, *tb);
		cl_eval(x->src[which >= 2 ? sa : sb].c, u, q, NULL);
		if (hypot(q[0] - end[0], q[1] - end[1]) > 4 * x->tol)
			return;
		p[0] = end[0], p[1] = end[1];
		if (which >= 2) { *tb = t; *ta = u; }
		else { *ta = t; *tb = u; }
	}
}

/* the derivative of c along the piece that ends (side < 0) or starts at t: at a boundary between spans it is read a
   little off it, on the piece's own span (the evaluator takes the next span's there, and at a cusp it vanishes) */
static void cl_eval_side(qaws_curve const* c, double t, int side, double* p, double* d)
{
	unsigned int k;
	cl_eval(c, t, p, d);
	for (k = 1; k < c->span_count; k++)
		if (c->span_boundaries[k] == (qaws_scalar)t)
		{
			double q[2];
			cl_eval(c, t + (c->span_boundaries[side < 0 ? k - 1 : k + 1] - t) * CL_SIDE_STEP, q, d);
			break;
		}
}

/* does c turn away at boundary k between its spans (a corner, a cusp)? */
static int cl_corner(qaws_curve const* c, unsigned int k)
{
	double u = c->span_boundaries[k], p[2], d0[2], d1[2];
	cl_eval_side(c, u, -1, p, d0);
	cl_eval_side(c, u, 1, p, d1);
	return !(d0[0] * d1[0] + d0[1] * d1[1] > 0) ||
		fabs(cl_cross(d0[0], d0[1], d1[0], d1[1])) > CL_TANGENT_SIN * hypot(d0[0], d0[1]) * hypot(d1[0], d1[1]);
}

/* a hit p at t on source i within the tolerance of a corner between the curve's spans: the corner is a point too, so
   that the edges there leave along what follows it */
static qaws_status cl_span_corner(cl_ctx* x, unsigned int i, double t, double const* p)
{
	qaws_curve const* c = x->src[i].c;
	unsigned int k, e;
	qaws_scalar local;
	if (c->span_count < 2)
		return QAWS_STATUS_OK;
	k = qaws_internal_find_span(&local, c, (qaws_scalar)t);
	for (e = k; e <= k + 1; e++)
	{
		double o[2];
		qaws_status s;
		if (e == 0 || e >= c->span_count)
			continue;
		cl_eval(c, c->span_boundaries[e], o, NULL);
		if (hypot(o[0] - p[0], o[1] - p[1]) > x->tol || !cl_corner(c, e))
			continue;
		s = cl_point_add(x, o, i, c->span_boundaries[e], CL_NONE, 0);
		if (s != QAWS_STATUS_OK)
			return s;
	}
	return QAWS_STATUS_OK;
}

/* is t a corner between c's spans? */
static int cl_at_corner(qaws_curve const* c, double t)
{
	unsigned int k;
	for (k = 1; k < c->span_count; k++)
		if (c->span_boundaries[k] == (qaws_scalar)t)
			return cl_corner(c, k);
	return 0;
}

static qaws_status cl_hits(cl_ctx* x, qaws_progress const* cancel)
{
	qaws_curve const** curves = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve*), (x->nsrc ? x->nsrc : 1)));
	unsigned int* fam = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (x->nsrc ? x->nsrc : 1)));
	qaws_curve_batch_desc bd;
	qaws_curve_batch_hit_2d* hits = NULL;
	unsigned int n = 0, cap = 0, i, ncurved = 0;
	qaws_status s = QAWS_STATUS_OK;
	if (!curves || !fam)
	{
		qaws_internal_free((void*)curves); qaws_internal_free(fam);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* lines meet lines below (exactly); the batch takes every pair with a
	   curve in it: all lines in one family, each curve in its own */
	for (i = 0; i < x->nsrc; i++)
	{
		curves[i] = x->src[i].c;
		fam[i] = cl_is_line_src(x, i) ? 0u : i + 1;
		ncurved += fam[i] != 0;
	}
	memset(&bd, 0, sizeof(bd));
	bd.curves = curves;
	bd.curve_count = x->nsrc;
	bd.families = fam;
	bd.flags = QAWS_CURVE_BATCH_SELF;
	bd.executor = x->d->executor;
	bd.progress = cancel;
	/* (a caller's own tolerance reaches the hits: two crossings closer than the batch's default, a hairline's sides or
	   a shallow lens, stay two, and only a stretch within it is called shared) */
	if (x->d->tolerance > 0)
		bd.tolerance = (qaws_scalar)x->tol;
	if (ncurved)
	{
		cap = 4 * x->nsrc + 64;
		hits = (qaws_curve_batch_hit_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve_batch_hit_2d), cap));
		if (!hits)
			s = QAWS_STATUS_ALLOCATION_FAILURE;
		else
			s = qaws_curve_batch_find_intersections_2d(hits, &n, NULL, cap, &bd);
		if (s == QAWS_STATUS_OK && n > cap)
		{
			/* more than guessed: once more with room for all */
			qaws_internal_free(hits);
			cap = n;
			hits = (qaws_curve_batch_hit_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve_batch_hit_2d), cap));
			if (!hits)
				s = QAWS_STATUS_ALLOCATION_FAILURE;
			else
				s = qaws_curve_batch_find_intersections_2d(hits, &n, NULL, cap, &bd);
		}
		if (n > cap) n = cap;
	}
	if (s == QAWS_STATUS_OK)
		s = cl_line_hits(x);
	/* curve ends */
	for (i = 0; s == QAWS_STATUS_OK && i < x->nsrc; i++)
	{
		double p[2];
		cl_eval(x->src[i].c, cl_tmin(x->src[i].c), p, NULL);
		s = cl_point_add(x, p, i, cl_tmin(x->src[i].c), CL_NONE, 0);
		if (s == QAWS_STATUS_OK)
		{
			cl_eval(x->src[i].c, cl_tmax(x->src[i].c), p, NULL);
			s = cl_point_add(x, p, i, cl_tmax(x->src[i].c), CL_NONE, 0);
		}
	}
	for (i = 0; s == QAWS_STATUS_OK && i < n; i++)
	{
		qaws_curve_batch_hit_2d const* h = &hits[i];
		double p[2];
		double ta, tb;
		/* open subjects are not cut by each other */
		if (x->src[h->curve_a].operand == 2 && x->src[h->curve_b].operand == 2)
			continue;
		/* two sources meeting at their ends (a corner, a junction): the ends
		   are points already */
		if (h->kind != QAWS_CURVE_HIT_OVERLAP &&
			(h->parameter_a <= cl_tmin(x->src[h->curve_a].c) || h->parameter_a >= cl_tmax(x->src[h->curve_a].c)) &&
			(h->parameter_b <= cl_tmin(x->src[h->curve_b].c) || h->parameter_b >= cl_tmax(x->src[h->curve_b].c)))
			continue;
		p[0] = h->position.x; p[1] = h->position.y;
		ta = h->parameter_a; tb = h->parameter_b;
		if (h->kind != QAWS_CURVE_HIT_OVERLAP)
			cl_tangent_snap(x, h->curve_a, h->curve_b, &ta, &tb, p);
		s = cl_point_add(x, p, h->curve_a, ta, h->curve_b, tb);
		if (s == QAWS_STATUS_OK && h->kind == QAWS_CURVE_HIT_OVERLAP)
		{
			cl_eval(x->src[h->curve_a].c, h->parameter_a_end, p, NULL);
			s = cl_point_add(x, p, h->curve_a, h->parameter_a_end, h->curve_b, h->parameter_b_end);
		}
		else if (s == QAWS_STATUS_OK)
		{
			s = cl_span_corner(x, h->curve_a, ta, p);
			if (s == QAWS_STATUS_OK)
				s = cl_span_corner(x, h->curve_b, tb, p);
		}
	}
	qaws_internal_free(hits);
	qaws_internal_free((void*)curves);
	qaws_internal_free(fam);
	if (s == QAWS_STATUS_OK)
		s = cl_cluster(x);
	return s == QAWS_STATUS_OK ? cl_snap(x) : s;
}

/* ======================================================================== */
/*  4. Edges                                                                */
/* ======================================================================== */

static int cl_cmp_cut(void const* a, void const* b)
{
	double ta = ((cl_cut const*)a)->t, tb = ((cl_cut const*)b)->t;
	return ta < tb ? -1 : (ta > tb ? 1 : 0);
}

/* the cuts of one source by t: insertion sort for runs of 16, then merges (stable, inline compare) */
static void cl_sort_cuts(cl_cut* c, unsigned int n)
{
	unsigned int a, b, w;
	cl_cut* tmp;
	for (a = 0; a < n; a += 16)
	{
		unsigned int e = a + 16 < n ? a + 16 : n, i;
		for (i = a + 1; i < e; i++)
		{
			cl_cut key = c[i];
			for (b = i; b > a && c[b - 1].t > key.t; b--)
				c[b] = c[b - 1];
			c[b] = key;
		}
	}
	if (n <= 16)
		return;
	tmp = (cl_cut*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(cl_cut), n));
	if (!tmp)
	{
		qsort(c, n, sizeof(cl_cut), cl_cmp_cut);
		return;
	}
	/* (the merge passes bound runs by differences and cap w at n, so their indices do not wrap) */
	for (w = 16; w < n; w = w <= (n - 1) / 2 ? 2 * w : n)
	{
		for (a = 0; a < n;)
		{
			unsigned int i = a, im = w < n - a ? a + w : n, j = im, jm = w < n - im ? im + w : n, k = a;
			while (i < im && j < jm)
				tmp[k++] = c[j].t < c[i].t ? c[j++] : c[i++];
			while (i < im) tmp[k++] = c[i++];
			while (j < jm) tmp[k++] = c[j++];
			a = jm;
		}
		memcpy(c, tmp, sizeof(cl_cut) * n);
	}
	qaws_internal_free(tmp);
}

/* distance from q to the curve of an edge (Gauss-Newton on its range) */
static double cl_dist_to_edge(cl_ctx const* x, cl_edge const* e, double const* q)
{
	qaws_curve const* c = x->src[e->src].c;
	double t = 0.5 * (e->t0 + e->t1), p[2], d[2];
	unsigned int it;
	/* start from the best of a few samples */
	{
		double best = 1e300;
		unsigned int k;
		for (k = 0; k <= 8; k++)
		{
			double tk = e->t0 + (e->t1 - e->t0) * k / 8, dk;
			cl_eval(c, tk, p, NULL);
			dk = hypot(p[0] - q[0], p[1] - q[1]);
			if (dk < best) { best = dk; t = tk; }
		}
	}
	for (it = 0; it < 30; it++)
	{
		double dd, step;
		cl_eval(c, t, p, d);
		dd = d[0] * d[0] + d[1] * d[1];
		if (!(dd > 0)) break;
		step = ((p[0] - q[0]) * d[0] + (p[1] - q[1]) * d[1]) / dd;
		t -= step;
		if (t < e->t0) t = e->t0;
		if (t > e->t1) t = e->t1;
		if (fabs(step) <= (e->t1 - e->t0) * 1e-15) break;
	}
	cl_eval(c, t, p, NULL);
	return hypot(p[0] - q[0], p[1] - q[1]);
}

/* each source cut at its vertices into edges */
static qaws_status cl_edges(cl_ctx* x)
{
	cl_cut* cuts = NULL;
	unsigned int* count = (unsigned int*)qaws_internal_scratch_zalloc(x->nsrc + 1, sizeof(unsigned int));
	unsigned int* start = (unsigned int*)qaws_internal_scratch_zalloc(x->nsrc + 1, sizeof(unsigned int));
	unsigned int i, s;
	if (!count || !start)
	{
		qaws_internal_free(count); qaws_internal_free(start);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < x->npts; i++)
	{
		count[x->pts[i].sa]++;
		if (x->pts[i].sb != CL_NONE) count[x->pts[i].sb]++;
	}
	for (s = 0; s < x->nsrc; s++)
		start[s + 1] = start[s] + count[s];
	cuts = (cl_cut*)qaws_internal_malloc(qaws_internal_mul2(sizeof(cl_cut), (start[x->nsrc] + 1)));
	if (!cuts)
	{
		qaws_internal_free(count); qaws_internal_free(start);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	memset(count, 0, sizeof(unsigned int) * x->nsrc);
	for (i = 0; i < x->npts; i++)
	{
		cl_point const* q = &x->pts[i];
		cuts[start[q->sa] + count[q->sa]].t = q->ta;
		cuts[start[q->sa] + count[q->sa]++].v = q->parent;
		if (q->sb != CL_NONE)
		{
			cuts[start[q->sb] + count[q->sb]].t = q->tb;
			cuts[start[q->sb] + count[q->sb]++].v = q->parent;
		}
	}
	for (s = 0; s < x->nsrc; s++)
	{
		cl_cut* c = &cuts[start[s]];
		unsigned int n = count[s], k, m = 0;
		int open = x->src[s].operand == 2;
		cl_sort_cuts(c, n);
		/* cuts of one vertex next to each other are one cut, unless the curve
		   leaves the vertex between them (a closed curve's two ends) */
		for (k = 0; k < n; k++)
		{
			if (m && c[m - 1].v == c[k].v)
			{
				double mid[2];
				cl_eval(x->src[s].c, 0.5 * (c[m - 1].t + c[k].t), mid, NULL);
				if (hypot(mid[0] - x->v[c[k].v].p[0], mid[1] - x->v[c[k].v].p[1]) <= 2 * x->tol)
				{
					if (cl_at_corner(x->src[s].c, c[k].t))
						c[m - 1].leave = c[k].t;
					continue;
				}
			}
			c[k].leave = c[k].t;
			c[m++] = c[k];
		}
		for (k = 0; k + 1 < m; k++)
		{
			cl_edge e;
			memset(&e, 0, sizeof(e));
			e.src = s;
			/* (two vertices at one parameter: from the first cut, or no edge joins them) */
			e.t0 = c[k].leave < c[k + 1].t ? c[k].leave : c[k].t; e.t1 = c[k + 1].t;
			e.v0 = c[k].v; e.v1 = c[k + 1].v;
			e.ds = x->src[s].operand == 0 ? 1 : 0;
			e.dc = x->src[s].operand == 1 ? 1 : 0;
			e.alive = x->src[s].operand == 3 ? 2 : 1;   /* 2: a cut's, kept with no winding step */
			if (!(e.t1 > e.t0))
				continue;
			if (e.v0 == e.v1)
			{
				/* a loop only when it leaves the vertex */
				double mid[2];
				cl_eval(x->src[s].c, 0.5 * (e.t0 + e.t1), mid, NULL);
				if (hypot(mid[0] - x->v[e.v0].p[0], mid[1] - x->v[e.v0].p[1]) <= 2 * x->tol)
					continue;
			}
			if (open)
			{
				if (x->noe == x->capoe)
				{
					unsigned int nc = qaws_internal_grow(x->capoe, (size_t)x->noe + 1, 64);
					cl_edge* ne = nc ? (cl_edge*)qaws_internal_realloc(x->oe, qaws_internal_mul2(sizeof(cl_edge), nc)) : NULL;
					if (!ne) { qaws_internal_free(cuts); qaws_internal_free(count); qaws_internal_free(start); return QAWS_STATUS_ALLOCATION_FAILURE; }
					x->oe = ne; x->capoe = nc;
				}
				x->oe[x->noe++] = e;
			}
			else
			{
				if (x->ne == x->cape || x->ne >= 0x7FFFFFFFu)   /* 2 ne half-edges count in unsigned int */
				{
					unsigned int nc = x->ne >= 0x7FFFFFFFu ? 0 : qaws_internal_grow(x->cape, (size_t)x->ne + 1, 64);
					cl_edge* ne = nc ? (cl_edge*)qaws_internal_realloc(x->e, qaws_internal_mul2(sizeof(cl_edge), nc)) : NULL;
					if (!ne) { qaws_internal_free(cuts); qaws_internal_free(count); qaws_internal_free(start); return QAWS_STATUS_ALLOCATION_FAILURE; }
					x->e = ne; x->cape = nc;
				}
				x->e[x->ne++] = e;
			}
		}
	}
	qaws_internal_free(cuts); qaws_internal_free(count); qaws_internal_free(start);
	return QAWS_STATUS_OK;
}

/* edges joining the same two vertices that run along each other become one
   edge; then edges whose winding steps cancel go, but those a cut runs along */

typedef struct cl_pair_key { unsigned int lo, hi, e; } cl_pair_key;

static int cl_cmp_key(void const* a, void const* b)
{
	cl_pair_key const* p = (cl_pair_key const*)a;
	cl_pair_key const* q = (cl_pair_key const*)b;
	if (p->lo != q->lo) return p->lo < q->lo ? -1 : 1;
	if (p->hi != q->hi) return p->hi < q->hi ? -1 : 1;
	return p->e < q->e ? -1 : (p->e > q->e ? 1 : 0);
}

/* the keys by (lo, hi, e): a counting sort on lo (a vertex), then each
   vertex's few keys by insertion */
static qaws_status cl_sort_keys(cl_pair_key* k, unsigned int n, unsigned int nv)
{
	unsigned int* start = (unsigned int*)qaws_internal_scratch_zalloc(nv + 2, sizeof(unsigned int));
	cl_pair_key* tmp = (cl_pair_key*)qaws_internal_malloc(qaws_internal_mul2(sizeof(cl_pair_key), (n ? n : 1)));
	unsigned int i, v;
	if (!start || !tmp)
	{
		qaws_internal_free(start);
		qaws_internal_free(tmp);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < n; i++) start[k[i].lo + 1]++;
	for (v = 0; v < nv; v++) start[v + 1] += start[v];
	for (i = 0; i < n; i++) tmp[start[k[i].lo]++] = k[i];
	for (v = 0, i = 0; v < nv; v++)
	{
		unsigned int e = start[v], a, b;
		for (a = i + 1; a < e; a++)
		{
			cl_pair_key key = tmp[a];
			for (b = a; b > i && cl_cmp_key(&tmp[b - 1], &key) > 0; b--)
				tmp[b] = tmp[b - 1];
			tmp[b] = key;
		}
		i = e;
	}
	memcpy(k, tmp, sizeof(cl_pair_key) * n);
	qaws_internal_free(start);
	qaws_internal_free(tmp);
	return QAWS_STATUS_OK;
}

static qaws_status cl_merge_edges(cl_ctx* x)
{
	cl_pair_key* k = (cl_pair_key*)qaws_internal_malloc(qaws_internal_mul2(sizeof(cl_pair_key), (x->ne ? x->ne : 1)));
	unsigned int i, j, n = 0;
	if (!k)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < x->ne; i++)
	{
		k[i].lo = x->e[i].v0 < x->e[i].v1 ? x->e[i].v0 : x->e[i].v1;
		k[i].hi = x->e[i].v0 < x->e[i].v1 ? x->e[i].v1 : x->e[i].v0;
		k[i].e = i;
	}
	if (cl_sort_keys(k, x->ne, x->nv) != QAWS_STATUS_OK)
	{
		qaws_internal_free(k);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < x->ne; i = j)
	{
		for (j = i + 1; j < x->ne && k[j].lo == k[i].lo && k[j].hi == k[i].hi; j++)
			;
		if (j - i < 2)
			continue;
		{
			unsigned int a, b;
			for (a = i; a < j; a++)
			{
				cl_edge* ea = &x->e[k[a].e];
				double ma[2];
				if (!ea->alive) continue;
				cl_eval(x->src[ea->src].c, 0.5 * (ea->t0 + ea->t1), ma, NULL);
				for (b = a + 1; b < j; b++)
				{
					cl_edge* eb = &x->e[k[b].e];
					double mb[2];
					int same;
					if (!eb->alive) continue;
					cl_eval(x->src[eb->src].c, 0.5 * (eb->t0 + eb->t1), mb, NULL);
					if (cl_dist_to_edge(x, ea, mb) > 4 * x->tol || cl_dist_to_edge(x, eb, ma) > 4 * x->tol)
						continue;
					/* direction: same end vertices, or for a loop the same tangent sense */
					if (ea->v0 != ea->v1)
						same = ea->v0 == eb->v0;
					else
					{
						double pa[2], da[2], pb[2], db[2];
						cl_eval(x->src[ea->src].c, ea->t0, pa, da);
						cl_eval(x->src[eb->src].c, eb->t0, pb, db);
						same = da[0] * db[0] + da[1] * db[1] >= 0;
					}
					ea->ds += same ? eb->ds : -eb->ds;
					ea->dc += same ? eb->dc : -eb->dc;
					if (eb->alive == 2)
						ea->alive = 2;
					eb->alive = 0;
				}
			}
		}
	}
	qaws_internal_free(k);
	for (i = 0; i < x->ne; i++)
		if (x->e[i].alive && (x->e[i].ds || x->e[i].dc || x->e[i].alive == 2))
			x->e[n++] = x->e[i];
	x->ne = n;
	return QAWS_STATUS_OK;
}

/* a point at arc distance about s from the origin along half-edge h */
static void cl_probe(cl_ctx const* x, unsigned int h, double s, double* q)
{
	cl_edge const* e = &x->e[h >> 1];
	qaws_curve const* c = x->src[e->src].c;
	double t = (h & 1) ? e->t1 : e->t0, p[2], d[2], sp, dt;
	cl_eval(c, t, p, d);
	sp = hypot(d[0], d[1]);
	dt = sp > 0 ? s / sp : 1e-3 * (e->t1 - e->t0);
	if (dt > 0.5 * (e->t1 - e->t0)) dt = 0.5 * (e->t1 - e->t0);
	cl_eval(c, (h & 1) ? t - dt : t + dt, q, NULL);
}
unsigned int cl_origin(cl_ctx const* x, unsigned int h);


static void cl_half_setup(cl_ctx* x, unsigned int h)
{
	cl_edge const* e = &x->e[h >> 1];
	qaws_curve const* c = x->src[e->src].c;
	double p[2], d[2], q[2], n;
	cl_half* hh = &x->h[h];
	if (cl_is_line_src(x, e->src))
	{
		/* a straight edge: its vertices give the direction and the length */
		double const* a = x->v[cl_origin(x, h)].p;
		double const* b = x->v[cl_origin(x, h ^ 1)].p;
		p[0] = a[0]; p[1] = a[1];
		q[0] = b[0]; q[1] = b[1];
		d[0] = q[0] - p[0]; d[1] = q[1] - p[1];
	}
	else
	{
		cl_eval_side(c, (h & 1) ? e->t1 : e->t0, (h & 1) ? -1 : 1, p, d);
		if (h & 1) { d[0] = -d[0]; d[1] = -d[1]; }
		cl_eval(c, (h & 1) ? e->t0 : e->t1, q, NULL);
	}
	hh->len = hypot(q[0] - p[0], q[1] - p[1]);
	if (!cl_is_line_src(x, e->src) && hh->len < 1e-3 * x->ext)
	{
		/* a closed edge (a whole circle cut at one point) ends where it starts: its length from its middle, or tangent
		   ties would probe 1e-6 of the extent along it, a bend below float's resolution */
		double m[2];
		cl_eval(c, 0.5 * (e->t0 + e->t1), m, NULL);
		hh->len = fmax(hh->len, hypot(m[0] - p[0], m[1] - p[1]));
	}
	n = hypot(d[0], d[1]);
	if (!cl_is_line_src(x, e->src) && !(n * (e->t1 - e->t0) > CL_STILL_REL * hh->len))
	{
		/* a cusp, its derivative nothing but rounding: the direction of a nearby point */
		double r[2], s = 1e-2 * (e->t1 - e->t0);
		cl_eval(c, (h & 1) ? e->t1 - s : e->t0 + s, r, NULL);
		d[0] = r[0] - p[0]; d[1] = r[1] - p[1];
		n = hypot(d[0], d[1]);
	}
	hh->dir[0] = n > 0 ? d[0] / n : 1;
	hh->dir[1] = n > 0 ? d[1] / n : 0;
	hh->ang = 0;   /* set when its fan is sorted (cl_half_angle) */
	hh->area = NAN;
	hh->next = hh->face = CL_NONE;
	hh->out = hh->seen = 0;
}

/* the tangent angle, for the fans that are sorted (three edges and more) */
static void cl_half_angle(cl_ctx* x, unsigned int h)
{
	cl_half* hh = &x->h[h];
	hh->ang = atan2(hh->dir[1], hh->dir[0]);
	/* a direction along -x may come out at -pi or at pi by rounding: one side
	   of the cut, so near ones there tie instead of sorting apart */
	if (hh->ang <= -CL_PI + CL_ANG_NEAR)
		hh->ang += 2 * CL_PI;
}

/* which side of half-edge b half-edge a (the shorter) leaves to, both from one vertex: a signed distance, left positive.
   Curves almost along each other part by less than the tolerance the vertex moved them by for a long way: probed farther
   out until they are clearly apart, else as they are at a's middle (the same seen from its other end) */
static double cl_side(cl_ctx const* x, unsigned int a, unsigned int b)
{
	cl_edge const* eb = &x->e[b >> 1];
	qaws_curve const* c = x->src[eb->src].c;
	double len = x->h[a].len, s = CL_PROBE_REL * len;
	if (!(s > 0)) s = 1e-6 * x->ext;
	for (;; s *= 4)
	{
		double q[2], p[2], d[2], t = (b & 1) ? eb->t1 : eb->t0, n, side;
		cl_probe(x, a, s, q);
		cl_eval(c, t, p, d);
		n = hypot(d[0], d[1]);
		t += (b & 1 ? -1 : 1) * fmin(n > 0 ? s / n : 0, 0.5 * (eb->t1 - eb->t0));
		t = cl_project(x, eb->src, q, t);
		cl_eval(c, t, p, d);
		n = hypot(d[0], d[1]);
		side = n > 0 ? cl_cross(d[0], d[1], q[0] - p[0], q[1] - p[1]) / n : 0;
		if (b & 1) side = -side;
		if (fabs(side) > 4 * x->tol || !(s < len))
			return side;
	}
}

double cl_half_area(cl_ctx const* x, unsigned int h);

/* CCW order of half-edges leaving one vertex: by tangent angle; near ties
   by where the curves are a way along (the one bending left last) */
static int cl_before(cl_ctx const* x, unsigned int a, unsigned int b)
{
	cl_half const* ha = &x->h[a];
	cl_half const* hb = &x->h[b];
	double da = ha->ang - hb->ang;
	int lines = cl_is_line_src(x, x->e[a >> 1].src) && cl_is_line_src(x, x->e[b >> 1].src);
	if (fabs(da) > (lines ? CL_ANG_TIE : CL_ANG_NEAR))
		return da < 0;
	/* a loop's own two ends: what lies between them is its inside, left of it when it runs counter-clockwise */
	if (a >> 1 == b >> 1)
		return (cl_half_area(x, a & ~1u) > 0) == !(a & 1);
	if (!lines)
	{
		double side = ha->len <= hb->len ? cl_side(x, a, b) : -cl_side(x, b, a);
		return side != 0 ? side < 0 : a < b;
	}
	{
		double s = CL_PROBE_REL * (ha->len < hb->len ? ha->len : hb->len), qa[2], qb[2], o[2], ca, cb;
		unsigned int v = cl_origin(x, a);
		o[0] = x->v[v].p[0]; o[1] = x->v[v].p[1];
		if (!(s > 0)) s = 1e-6 * x->ext;
		cl_probe(x, a, s, qa);
		cl_probe(x, b, s, qb);
		/* signed side of each probe from the common tangent */
		ca = ha->dir[0] * (qa[1] - o[1]) - ha->dir[1] * (qa[0] - o[0]);
		cb = ha->dir[0] * (qb[1] - o[1]) - ha->dir[1] * (qb[0] - o[0]);
		if (ca != cb)
			return ca < cb;
		return a < b;
	}
}

static qaws_status cl_graph(cl_ctx* x)
{
	unsigned int nh = 2 * x->ne, i, *cnt;
	x->h = (cl_half*)qaws_internal_malloc(qaws_internal_mul2(sizeof(cl_half), (nh ? nh : 1)));
	x->vout = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nh ? nh : 1)));
	cnt = (unsigned int*)qaws_internal_zalloc(x->nv + 1, sizeof(unsigned int));
	if (!x->h || !x->vout || !cnt)
	{
		qaws_internal_free(cnt);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < nh; i++)
	{
		cl_half_setup(x, i);
		cnt[cl_origin(x, i)]++;
	}
	{
		unsigned int acc = 0;
		for (i = 0; i < x->nv; i++)
		{
			x->v[i].first = acc;
			acc += cnt[i];
			x->v[i].count = 0;
		}
	}
	for (i = 0; i < nh; i++)
	{
		cl_vertex* v = &x->v[cl_origin(x, i)];
		x->vout[v->first + v->count++] = i;
	}
	/* sort each vertex's fan (small: insertion sort) */
	for (i = 0; i < x->nv; i++)
	{
		unsigned int* f = &x->vout[x->v[i].first];
		unsigned int n = x->v[i].count, a, b;
		if (n >= 3)
			for (a = 0; a < n; a++)
				cl_half_angle(x, f[a]);
		for (a = 1; a < n; a++)
		{
			unsigned int key = f[a];
			for (b = a; b > 0 && cl_before(x, key, f[b - 1]); b--)
				f[b] = f[b - 1];
			f[b] = key;
		}
		for (a = 0; a < n; a++)
			x->h[f[a]].pos = a;
	}
	/* next(h) = the half-edge clockwise of twin(h) around h's target */
	for (i = 0; i < nh; i++)
	{
		unsigned int tw = i ^ 1;
		cl_vertex const* v = &x->v[cl_origin(x, tw)];
		unsigned int p = x->h[tw].pos;
		x->h[i].next = x->vout[v->first + (p + v->count - 1) % v->count];
	}
	qaws_internal_free(cnt);
	return QAWS_STATUS_OK;
}

/* winding of the cycle starting at half-edge h0 around point q: chords of
   pieces split until none can pass on the wrong side of q */
static double cl_piece_angle(cl_ctx const* x, qaws_curve const* c, double t0, double t1, double const* p0, double const* p1,
	double const* q, unsigned int depth)
{
	double tm = 0.5 * (t0 + t1), pm[2], ab[2], dev, dist, l2, u, cx, cy;
	cl_eval(c, tm, pm, NULL);
	ab[0] = p1[0] - p0[0]; ab[1] = p1[1] - p0[1];
	l2 = ab[0] * ab[0] + ab[1] * ab[1];
	/* deviation of the middle from the chord, distance of q from the chord */
	u = l2 > 0 ? ((pm[0] - p0[0]) * ab[0] + (pm[1] - p0[1]) * ab[1]) / l2 : 0;
	dev = hypot(pm[0] - p0[0] - u * ab[0], pm[1] - p0[1] - u * ab[1]);
	u = l2 > 0 ? ((q[0] - p0[0]) * ab[0] + (q[1] - p0[1]) * ab[1]) / l2 : 0;
	if (u < 0) u = 0;
	if (u > 1) u = 1;
	dist = hypot(q[0] - p0[0] - u * ab[0], q[1] - p0[1] - u * ab[1]);
	if (depth < 40 && (dist <= 8 * dev || depth < 2))
		return cl_piece_angle(x, c, t0, tm, p0, pm, q, depth + 1) + cl_piece_angle(x, c, tm, t1, pm, p1, q, depth + 1);
	cx = (p0[0] - q[0]) * (p1[1] - q[1]) - (p0[1] - q[1]) * (p1[0] - q[0]);
	cy = (p0[0] - q[0]) * (p1[0] - q[0]) + (p0[1] - q[1]) * (p1[1] - q[1]);
	return atan2(cx, cy);
}
unsigned int cl_target(cl_ctx const* x, unsigned int h);


static int cl_cycle_winding(cl_ctx const* x, unsigned int h0, double const* q)
{
	double angle = 0.0;
	unsigned int h = h0;
	do
	{
		cl_edge const* e = &x->e[h >> 1];
		qaws_curve const* c = x->src[e->src].c;
		double t0 = (h & 1) ? e->t1 : e->t0, t1 = (h & 1) ? e->t0 : e->t1;
		double const* p0 = x->v[cl_origin(x, h)].p;
		double const* p1 = x->v[cl_target(x, h)].p;
		angle += cl_piece_angle(x, c, t0, t1, p0, p1, q, 0);
		h = x->h[h].next;
	} while (h != h0);
	return (int)floor(angle / (2 * CL_PI) + 0.5);
}

typedef struct cl_cycle
{
	unsigned int h0;
	double area;
	double lo[2], hi[2];
	unsigned int comp;
} cl_cycle;

/* faces: CCW cycles; each CW cycle belongs to the face around it (the
   smallest CCW cycle of another component that winds around it), or to the
   unbounded face 0. Writes x->h[].face and returns the face count. */
/* nesting of outer cycles: boxes [0, npos) are positive cycles, the rest
   the outer cycles' first vertices */
typedef struct cl_nest
{
	cl_ctx const* x;
	cl_cycle const* cyc;
	unsigned int npos;
	unsigned int* cyc_of;       /* box -> cycle */
	unsigned int* best;         /* per query: the smallest positive cycle round it */
	double* best_area;
} cl_nest;

static int cl_nest_accept(void* user, unsigned int i, unsigned int j)
{
	cl_nest const* n = (cl_nest const*)user;
	return i < n->npos && j >= n->npos;
}

static qaws_status cl_nest_visit(void* user, unsigned int i, unsigned int j)
{
	cl_nest* n = (cl_nest*)user;
	unsigned int c = n->cyc_of[i], q = j - n->npos, o = n->cyc_of[j];
	cl_cycle const* C = &n->cyc[c];
	double const* p;
	if (C->comp == n->cyc[o].comp) return QAWS_STATUS_OK;
	/* the smallest wins, the lower cycle on a tie (the order of a plain scan) */
	if (C->area > n->best_area[q] || (C->area == n->best_area[q] && c > n->best[q])) return QAWS_STATUS_OK;
	p = n->x->v[cl_origin(n->x, n->cyc[o].h0)].p;
	if (cl_cycle_winding(n->x, C->h0, p) != 0)
	{
		n->best[q] = c;
		n->best_area[q] = C->area;
	}
	return QAWS_STATUS_OK;
}

/* the positive cycles whose boxes hold query q's point: from the grid cell holding it */
typedef struct cl_nest_ring
{
	cl_nest* n;
	qaws_bp_box const* boxes;
	unsigned int q;
	double p[3];
} cl_nest_ring;

static void cl_nest_ring_visit(void* user, unsigned int item)
{
	cl_nest_ring* r = (cl_nest_ring*)user;
	qaws_bp_box const* b = &r->boxes[item];
	if (r->p[0] < b->lo[0] || r->p[0] > b->hi[0] || r->p[1] < b->lo[1] || r->p[1] > b->hi[1])
		return;
	cl_nest_visit(r->n, item, r->n->npos + r->q);
}
unsigned int cl_vfind(unsigned int* p, unsigned int i);


static qaws_status cl_faces(cl_ctx* x, unsigned int* out_faces, unsigned int** out_cycle_face, cl_cycle** out_cycles,
	unsigned int* out_ncycles)
{
	unsigned int nh = 2 * x->ne, i, ncyc = 0, capc = 0, nfaces = 1;
	cl_cycle* cyc = NULL;
	unsigned int* cface = NULL;
	unsigned int* vcomp = (unsigned int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(unsigned int), (x->nv ? x->nv : 1)));
	unsigned int* hcyc = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nh ? nh : 1)));
	if (!vcomp || !hcyc)
	{
		qaws_internal_free(vcomp); qaws_internal_free(hcyc);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* connected components of the graph */
	for (i = 0; i < x->nv; i++) vcomp[i] = i;
	for (i = 0; i < x->ne; i++)
	{
		unsigned int a = cl_vfind(vcomp, x->e[i].v0), b = cl_vfind(vcomp, x->e[i].v1);
		if (a != b) vcomp[a] = b;
	}
	/* cycles */
	for (i = 0; i < nh; i++) hcyc[i] = CL_NONE;
	for (i = 0; i < nh; i++)
	{
		unsigned int h = i;
		cl_cycle c;
		if (hcyc[i] != CL_NONE) continue;
		c.h0 = i; c.area = 0.0;
		c.lo[0] = c.lo[1] = 1e300; c.hi[0] = c.hi[1] = -1e300;
		c.comp = cl_vfind(vcomp, cl_origin(x, i));
		do
		{
			double const* p = x->v[cl_origin(x, h)].p;
			hcyc[h] = ncyc;
			if (x->h[h].area != x->h[h].area)
				x->h[h].area = cl_half_area(x, h);
			c.area += x->h[h].area;
			if (p[0] < c.lo[0]) c.lo[0] = p[0];
			if (p[1] < c.lo[1]) c.lo[1] = p[1];
			if (p[0] > c.hi[0]) c.hi[0] = p[0];
			if (p[1] > c.hi[1]) c.hi[1] = p[1];
			/* the box of the curve between, roughly: its middle (a line's ends
			   are its box) */
			if (!cl_is_line_src(x, x->e[h >> 1].src))
			{
				cl_edge const* e = &x->e[h >> 1];
				double m[2];
				unsigned int k;
				for (k = 1; k < 4; k++)
				{
					cl_eval(x->src[e->src].c, e->t0 + (e->t1 - e->t0) * k / 4, m, NULL);
					if (m[0] < c.lo[0]) c.lo[0] = m[0];
					if (m[1] < c.lo[1]) c.lo[1] = m[1];
					if (m[0] > c.hi[0]) c.hi[0] = m[0];
					if (m[1] > c.hi[1]) c.hi[1] = m[1];
				}
			}
			h = x->h[h].next;
		} while (h != i && hcyc[h] == CL_NONE);
		if (ncyc == capc)
		{
			unsigned int nc = qaws_internal_grow(capc, (size_t)ncyc + 1, 64);
			cl_cycle* g = nc ? (cl_cycle*)qaws_internal_realloc(cyc, qaws_internal_mul2(sizeof(cl_cycle), nc)) : NULL;
			if (!g) { qaws_internal_free(cyc); qaws_internal_free(vcomp); qaws_internal_free(hcyc); return QAWS_STATUS_ALLOCATION_FAILURE; }
			cyc = g; capc = nc;
		}
		cyc[ncyc++] = c;
	}
	cface = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (ncyc ? ncyc : 1)));
	if (!cface)
	{
		qaws_internal_free(cyc); qaws_internal_free(vcomp); qaws_internal_free(hcyc);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < ncyc; i++)
		cface[i] = cyc[i].area > 0 ? nfaces++ : CL_NONE;
	/* each outer cycle (negative) lies in the smallest positive cycle of
	   another part that winds round its first vertex: the candidates from
	   the grid (positive cycles' boxes against the query points) */
	{
		cl_nest n;
		unsigned int npos = 0, nq = 0;
		qaws_bp_box* boxes;
		memset(&n, 0, sizeof(n));
		for (i = 0; i < ncyc; i++) { if (cface[i] != CL_NONE) npos++; else nq++; }
		boxes = (qaws_bp_box*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_bp_box), (npos + nq + 1)));
		n.cyc_of = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (npos + nq + 1)));
		n.best = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nq + 1)));
		n.best_area = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (nq + 1)));
		if (!boxes || !n.cyc_of || !n.best || !n.best_area)
		{
			qaws_internal_free(boxes); qaws_internal_free(n.cyc_of); qaws_internal_free(n.best); qaws_internal_free(n.best_area);
			qaws_internal_free(cyc); qaws_internal_free(cface); qaws_internal_free(vcomp); qaws_internal_free(hcyc);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		n.x = x; n.cyc = cyc; n.npos = npos;
		npos = nq = 0;
		for (i = 0; i < ncyc; i++)
			if (cface[i] != CL_NONE)
			{
				boxes[npos].lo[0] = cyc[i].lo[0]; boxes[npos].lo[1] = cyc[i].lo[1];
				boxes[npos].hi[0] = cyc[i].hi[0]; boxes[npos].hi[1] = cyc[i].hi[1];
				boxes[npos].lo[2] = boxes[npos].hi[2] = 0;
				n.cyc_of[npos++] = i;
			}
		for (i = 0; i < ncyc; i++)
			if (cface[i] == CL_NONE)
			{
				double const* p = x->v[cl_origin(x, cyc[i].h0)].p;
				qaws_bp_box* b = &boxes[n.npos + nq];
				b->lo[0] = b->hi[0] = p[0]; b->lo[1] = b->hi[1] = p[1]; b->lo[2] = b->hi[2] = 0;
				n.cyc_of[n.npos + nq] = i;
				n.best[nq] = CL_NONE;
				n.best_area[nq] = 1e300;
				nq++;
			}
		if (nq && n.npos)
		{
			/* point location: a grid over the positive cycles, each query in its own cell */
			qaws_bp_grid* grid = NULL;
			if (qaws_internal_grid_create(&grid, boxes, n.npos, 2) == QAWS_STATUS_OK)
			{
				cl_nest_ring rg;
				rg.n = &n;
				rg.boxes = boxes;
				for (i = 0; i < nq; i++)
				{
					qaws_bp_box const* b = &boxes[n.npos + i];
					rg.q = i;
					rg.p[0] = b->lo[0];
					rg.p[1] = b->lo[1];
					rg.p[2] = 0;
					qaws_internal_grid_ring(grid, rg.p, 0, cl_nest_ring_visit, &rg);
				}
				qaws_internal_grid_destroy(grid);
			}
			else
				qaws_internal_broadphase(NULL, boxes, n.npos + nq, 2, cl_nest_accept, cl_nest_visit, &n);
		}
		for (i = 0; i < nq; i++)
		{
			unsigned int c = n.cyc_of[n.npos + i];
			cface[c] = n.best[i] == CL_NONE ? 0 : cface[n.best[i]];
		}
		qaws_internal_free(boxes); qaws_internal_free(n.cyc_of); qaws_internal_free(n.best); qaws_internal_free(n.best_area);
	}
	for (i = 0; i < nh; i++)
		x->h[i].face = cface[hcyc[i]];
	qaws_internal_free(vcomp);
	qaws_internal_free(hcyc);
	*out_faces = nfaces;
	*out_cycle_face = cface;
	*out_cycles = cyc;
	*out_ncycles = ncyc;
	return QAWS_STATUS_OK;
}

static int cl_inside(qaws_clip_type ct, qaws_fill_rule fr, int ws, int wc)
{
	int s = qaws_fill_rule_inside(fr, ws), c = qaws_fill_rule_inside(fr, wc);
	switch (ct)
	{
	case QAWS_CLIP_INTERSECTION: return s && c;
	case QAWS_CLIP_UNION: return s || c;
	case QAWS_CLIP_DIFFERENCE: return s && !c;
	case QAWS_CLIP_XOR: return s != c;
	default: return 0;
	}
}

/* windings from the unbounded face (0, 0) across edges: crossing h's edge
   from its right to its left adds its steps when h runs along the edge */
static qaws_status cl_windings(cl_ctx* x, unsigned int nfaces, int* ws, int* wc, int* known)
{
	unsigned int nh = 2 * x->ne, i, *queue, *first, *list, qh = 0, qt = 0;
	queue = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nfaces + 1)));
	first = (unsigned int*)qaws_internal_zalloc(nfaces + 2, sizeof(unsigned int));
	list = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nh ? nh : 1)));
	if (!queue || !first || !list)
	{
		qaws_internal_free(queue); qaws_internal_free(first); qaws_internal_free(list);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < nh; i++) first[x->h[i].face + 1]++;
	for (i = 0; i < nfaces; i++) first[i + 1] += first[i];
	{
		unsigned int* fill = (unsigned int*)qaws_internal_scratch_zalloc(nfaces + 1, sizeof(unsigned int));
		if (!fill) { qaws_internal_free(queue); qaws_internal_free(first); qaws_internal_free(list); return QAWS_STATUS_ALLOCATION_FAILURE; }
		for (i = 0; i < nh; i++)
			list[first[x->h[i].face] + fill[x->h[i].face]++] = i;
		qaws_internal_free(fill);
	}
	for (i = 0; i < nfaces; i++) known[i] = 0;
	ws[0] = wc[0] = 0;
	known[0] = 1;
	queue[qt++] = 0;
	while (qh < qt)
	{
		unsigned int f = queue[qh++], k;
		for (k = first[f]; k < first[f + 1]; k++)
		{
			unsigned int h = list[k], g = x->h[h ^ 1].face;
			cl_edge const* e = &x->e[h >> 1];
			int sg = (h & 1) ? -1 : 1;
			if (known[g]) continue;
			ws[g] = ws[f] - sg * e->ds;
			wc[g] = wc[f] - sg * e->dc;
			known[g] = 1;
			queue[qt++] = g;
		}
	}
	qaws_internal_free(queue); qaws_internal_free(first); qaws_internal_free(list);
	return QAWS_STATUS_OK;
}

qaws_status cl_res_vertex(qaws_clip_result* r, qaws_clip_vertex const* v);
void cl_vertex_record(cl_ctx const* x, unsigned int vi, qaws_clip_vertex* o);
qaws_status cl_emit_pieces(cl_ctx* x, cl_piece const* pc, unsigned int n, int closed, struct cl_out_path* op);
qaws_status cl_push_path(qaws_clip_result* r, int open, struct cl_out_path const* op);


/* ======================================================================== */
/*  9. Open subjects                                                        */
/* ======================================================================== */

static qaws_status cl_open(cl_ctx* x)
{
	qaws_clip_desc const* d = x->d;
	unsigned int i = 0;
	cl_piece* pc = NULL;
	unsigned int np = 0, cappc = 0;
	qaws_status s = QAWS_STATUS_OK;
	unsigned int last_path = CL_NONE, last_v = CL_NONE;
	/* open edges are in source order, each source's in parameter order */
	for (i = 0; i <= x->noe && s == QAWS_STATUS_OK; i++)
	{
		int keep = 0;
		cl_edge const* e = i < x->noe ? &x->oe[i] : NULL;
		if (e)
		{
			double m[2];
			qaws_vec2 q;
			qaws_point_location ls = QAWS_POINT_OUTSIDE, lc = QAWS_POINT_OUTSIDE;
			int in_s, in_c;
			cl_eval(x->src[e->src].c, 0.5 * (e->t0 + e->t1), m, NULL);
			q.x = (qaws_scalar)m[0]; q.y = (qaws_scalar)m[1];
			if (d->subject_count)
				s = qaws_region_locate_point_2d(&ls, d->subjects, d->subject_count, d->fill_rule, q, (qaws_scalar)x->tol);
			if (s == QAWS_STATUS_OK && d->clip_count)
				s = qaws_region_locate_point_2d(&lc, d->clips, d->clip_count, d->fill_rule, q, (qaws_scalar)x->tol);
			in_s = ls == QAWS_POINT_INSIDE;
			in_c = lc == QAWS_POINT_INSIDE;
			switch (d->clip_type)
			{
			case QAWS_CLIP_INTERSECTION: keep = in_c; break;
			case QAWS_CLIP_UNION: keep = !in_s && !in_c; break;
			case QAWS_CLIP_NONE: keep = 0; break;
			default: keep = !in_c; break;
			}
		}
		/* close the current run when this piece does not continue it */
		if (np && (!keep || x->src[e->src].path != last_path || e->v0 != last_v))
		{
			struct cl_out_path op;
			memset(&op, 0, sizeof(op));
			op.parent = CL_NONE;
			s = cl_emit_pieces(x, pc, np, 0, &op);
			if (s == QAWS_STATUS_OK)
			{
				qaws_clip_vertex vr;
				/* the run's end vertex */
				cl_vertex_record(x, pc[np - 1].vb, &vr);
				s = cl_res_vertex(x->r, &vr);
				op.vcount++;
			}
			if (s == QAWS_STATUS_OK)
				s = cl_push_path(x->r, 1, &op);
			np = 0;
		}
		if (keep)
		{
			if (np == cappc)
			{
				unsigned int nc = qaws_internal_grow(cappc, (size_t)np + 1, 64);
				cl_piece* g = nc ? (cl_piece*)qaws_internal_realloc(pc, qaws_internal_mul2(sizeof(cl_piece), nc)) : NULL;
				if (!g) { qaws_internal_free(pc); return QAWS_STATUS_ALLOCATION_FAILURE; }
				pc = g; cappc = nc;
			}
			pc[np].src = e->src; pc[np].ta = e->t0; pc[np].tb = e->t1; pc[np].va = e->v0; pc[np].vb = e->v1;
			np++;
			last_path = x->src[e->src].path;
			last_v = e->v1;
		}
	}
	qaws_internal_free(pc);
	return s;
}
qaws_status cl_output(cl_ctx* x, unsigned int nfaces, int const* inside);
void cl_free_ctx(cl_ctx* x);


/* the result's const views of its curves, for the path views */
static qaws_status cl_views(qaws_clip_result* r)
{
	unsigned int i;
	r->views = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve*), (r->curve_count ? r->curve_count : 1)));
	if (!r->views)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < r->curve_count; i++)
		r->views[i] = r->curves[i];
	return QAWS_STATUS_OK;
}

/* one face of the subjects cut along the cuts (faces mode): its loops as their own result */
static qaws_status cl_face_result(cl_ctx* x, unsigned int nfaces, int* inside, unsigned int f, qaws_clip_result** out)
{
	qaws_clip_result* keep = x->r;
	unsigned int i;
	qaws_status s;
	*out = (qaws_clip_result*)qaws_internal_zalloc(1, sizeof(qaws_clip_result));
	if (!*out)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < nfaces; i++)
		inside[i] = i == f;
	x->r = *out;
	s = cl_output(x, nfaces, inside);
	x->r = keep;
	if (s == QAWS_STATUS_OK)
		s = cl_views(*out);
	return s;
}

/* The clip; with out_faces (faces mode), the subjects' region cut along the cuts instead: each face of their
   arrangement inside the subjects its own result (*out_faces, *out_face_count of them). */
static char const* const cl_stages[5] = { "paths", "crossings", "graph", "faces", "output" };

static qaws_status cl_run(qaws_clip_result** out_result, qaws_clip_result*** out_faces, unsigned int* out_face_count, qaws_clip_desc const* desc,
	qaws_path_2d const* cuts, unsigned int cut_count, qaws_progress const* progress)
{
	qaws_pg pg;
	qaws_progress cancel;
	cl_ctx x;
	qaws_status s;
	unsigned int nfaces = 0, *cface = NULL, ncyc = 0;
	cl_cycle* cyc = NULL;
	int *ws = NULL, *wc = NULL, *known = NULL, *inside = NULL;
	unsigned int i, npaths;
	if (!desc || (!out_result && !out_faces) || (desc->subject_count && !desc->subjects) || (desc->clip_count && !desc->clips) ||
		(desc->open_subject_count && !desc->open_subjects) || (cut_count && !cuts))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_result)
		*out_result = NULL;
	if (out_faces)
	{
		*out_faces = NULL;
		*out_face_count = 0;
	}
	memset(&x, 0, sizeof(x));
	x.d = desc;
	qaws_pg_init(&pg, progress, cl_stages, 5);
	memset(&cancel, 0, sizeof cancel);
	cancel.cancel = pg.p ? pg.p->cancel : NULL;
	cancel.user_data = pg.p ? pg.p->user_data : NULL;
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	x.r = (qaws_clip_result*)qaws_internal_zalloc(1, sizeof(qaws_clip_result));
	npaths = desc->subject_count + desc->clip_count;
	(void)npaths;
	if (!x.r)
	{
		qaws_internal_free(x.r);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* the extent and the tolerance, from the curves' sampling */
	{
		qaws_curve const** all;
		unsigned int n = 0, k, j;
		for (k = 0; k < desc->subject_count; k++) n += desc->subjects[k].curve_count;
		for (k = 0; k < desc->clip_count; k++) n += desc->clips[k].curve_count;
		for (k = 0; k < desc->open_subject_count; k++) n += desc->open_subjects[k].curve_count;
		for (k = 0; k < cut_count; k++) n += cuts[k].curve_count;
		all = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve*), (n ? n : 1)));
		if (!all) { cl_free_ctx(&x); qaws_internal_free(x.r); return QAWS_STATUS_ALLOCATION_FAILURE; }
		n = 0;
		for (k = 0; k < desc->subject_count; k++)
			for (j = 0; j < desc->subjects[k].curve_count; j++) if (desc->subjects[k].curves[j]) all[n++] = desc->subjects[k].curves[j];
		for (k = 0; k < desc->clip_count; k++)
			for (j = 0; j < desc->clips[k].curve_count; j++) if (desc->clips[k].curves[j]) all[n++] = desc->clips[k].curves[j];
		for (k = 0; k < desc->open_subject_count; k++)
			for (j = 0; j < desc->open_subjects[k].curve_count; j++) if (desc->open_subjects[k].curves[j]) all[n++] = desc->open_subjects[k].curves[j];
		for (k = 0; k < cut_count; k++)
			for (j = 0; j < cuts[k].curve_count; j++) if (cuts[k].curves[j]) all[n++] = cuts[k].curves[j];
		x.ext = n ? (double)qaws_internal_flatten_extent(all, n, 2, NULL, 0) : 1.0;
		qaws_internal_free((void*)all);
		if (!(x.ext > 0)) x.ext = 1.0;
		x.tol = desc->tolerance > 0 ? (double)desc->tolerance : x.ext * CL_TOL_REL;
	}
	s = cl_add_paths(&x, desc->subjects, desc->subject_count, 0);
	if (s == QAWS_STATUS_OK) s = cl_add_paths(&x, desc->clips, desc->clip_count, 1);
	if (s == QAWS_STATUS_OK) s = cl_add_paths(&x, desc->open_subjects, desc->open_subject_count, 2);
	if (s == QAWS_STATUS_OK) s = cl_add_paths(&x, cuts, cut_count, 3);
	/* lines only: every hit is computed in double from the end points, one
	   rounding away, so vertices need only a rounding-sized tolerance */
	if (s == QAWS_STATUS_OK && !(desc->tolerance > 0))
	{
		unsigned int lines = 0;
		for (i = 0; i < x.nsrc; i++)
			lines += cl_is_line_src(&x, i);
		if (lines == x.nsrc)
			x.tol = x.ext * 1e-11;
	}
	if (s == QAWS_STATUS_OK && (desc->clip_type != QAWS_CLIP_NONE || out_faces) && x.nsrc)
	{
		/* room for the ends and a few crossings per source, so the point list rarely grows */
		if (x.cappts < 8 * x.nsrc + 64)
		{
			cl_point* g = (cl_point*)qaws_internal_realloc(x.pts, qaws_internal_mul2(sizeof(cl_point), (8 * x.nsrc + 64)));
			if (g)
			{
				x.pts = g;
				x.cappts = 8 * x.nsrc + 64;
			}
		}
		s = qaws_pg_stage(&pg, 1, 0) ? QAWS_STATUS_CANCELLED : cl_hits(&x, cancel.cancel ? &cancel : NULL);
		if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 2, 0)) s = QAWS_STATUS_CANCELLED;
		if (s == QAWS_STATUS_OK) s = cl_edges(&x);
		if (s == QAWS_STATUS_OK) s = cl_merge_edges(&x);
		if (s == QAWS_STATUS_OK) s = cl_graph(&x);
		if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 3, 0)) s = QAWS_STATUS_CANCELLED;
		if (s == QAWS_STATUS_OK) s = cl_faces(&x, &nfaces, &cface, &cyc, &ncyc);
		if (s == QAWS_STATUS_OK)
		{
			ws = (int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(int), (nfaces + 1)));
			wc = (int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(int), (nfaces + 1)));
			known = (int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(int), (nfaces + 1)));
			inside = (int*)qaws_internal_scratch_malloc(qaws_internal_mul2(sizeof(int), (nfaces + 1)));
			if (!ws || !wc || !known || !inside)
				s = QAWS_STATUS_ALLOCATION_FAILURE;
		}
		if (s == QAWS_STATUS_OK) s = cl_windings(&x, nfaces, ws, wc, known);
		if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 4, 0)) s = QAWS_STATUS_CANCELLED;
		if (s == QAWS_STATUS_OK && out_faces)
		{
			/* faces mode: every face inside the subjects alone */
			unsigned int nin = 0, f;
			for (f = 1; f < nfaces; f++)
				nin += known[f] && qaws_fill_rule_inside(desc->fill_rule, ws[f]);
			*out_faces = nin ? (qaws_clip_result**)qaws_internal_zalloc(nin, sizeof(qaws_clip_result*)) : NULL;
			if (nin && !*out_faces)
				s = QAWS_STATUS_ALLOCATION_FAILURE;
			for (f = 1; f < nfaces && s == QAWS_STATUS_OK; f++)
				if (known[f] && qaws_fill_rule_inside(desc->fill_rule, ws[f]))
					s = cl_face_result(&x, nfaces, inside, f, &(*out_faces)[(*out_face_count)++]);
		}
		else if (s == QAWS_STATUS_OK)
		{
			for (i = 0; i < nfaces; i++)
				inside[i] = known[i] && cl_inside(desc->clip_type, desc->fill_rule, ws[i], wc[i]);
			s = cl_output(&x, nfaces, inside);
		}
		if (s == QAWS_STATUS_OK && x.noe && !out_faces)
			s = cl_open(&x);
	}
	qaws_internal_free(cface); qaws_internal_free(cyc); qaws_internal_free(ws); qaws_internal_free(wc); qaws_internal_free(known); qaws_internal_free(inside);
	cl_free_ctx(&x);
	if (s == QAWS_STATUS_OK && !out_faces)
		s = cl_views(x.r);
	if (s != QAWS_STATUS_OK || out_faces)
		qaws_clip_result_destroy(x.r);
	if (s != QAWS_STATUS_OK)
	{
		if (out_faces && *out_faces)
		{
			for (i = 0; i < *out_face_count; i++)
				if ((*out_faces)[i])
					qaws_clip_result_destroy((*out_faces)[i]);
			qaws_internal_free(*out_faces);
			*out_faces = NULL;
			*out_face_count = 0;
		}
		return s;
	}
	qaws_pg_end(&pg);
	if (out_result)
		*out_result = x.r;
	return QAWS_STATUS_OK;
}

qaws_status qaws_clip_execute(qaws_clip_result** out_result, qaws_clip_desc const* desc)
{
	return qaws_clip_execute_ex(out_result, desc, NULL);
}

qaws_status qaws_clip_execute_ex(qaws_clip_result** out_result, qaws_clip_desc const* desc, qaws_progress const* progress)
{
	if (!out_result)
		return QAWS_STATUS_INVALID_ARGUMENT;
	return cl_run(out_result, NULL, NULL, desc, NULL, 0, progress);
}

qaws_status qaws_internal_clip_cut_faces(qaws_clip_result*** out_faces, unsigned int* out_count, qaws_clip_desc const* desc,
	qaws_path_2d const* cuts, unsigned int cut_count)
{
	if (!out_faces || !out_count || !desc || desc->clip_count || desc->open_subject_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	return cl_run(NULL, out_faces, out_count, desc, cuts, cut_count, NULL);
}

qaws_status qaws_clip_boolean(qaws_clip_result** out_result, qaws_path_2d const* subjects,
	qaws_path_2d const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule)
{
	qaws_clip_desc d;
	memset(&d, 0, sizeof(d));
	d.subjects = subjects;
	d.subject_count = subject_count;
	d.clips = clips;
	d.clip_count = clip_count;
	d.clip_type = clip_type;
	d.fill_rule = fill_rule;
	return qaws_clip_execute(out_result, &d);
}
