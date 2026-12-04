/*
 * Geodesic queries on a surface (qaws_surface_region.h): distances, a
 * curve's closest point, two curves' crossings and closest points, a
 * point's distance to a region.
 *
 * Each distance is the length of the geodesic between two points, aimed
 * by shooting (qaws_internal_sg_reach) from the chord. A curve's closest
 * point to p inside it is where the geodesic from the curve to p leaves it
 * square: the root of f(t) = g(c'(t), w(t)), w the geodesic's unit
 * starting velocity, bracketed round the nearest sample.
 */

#include "qaws_platform.h"
#include "qaws_surface_region.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_operations.h"
#include "qaws_shell_region.h"
#include "qaws_bezier.h"
#include "qaws_composite.h"
#include "internal/qaws_internal_surface_region.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define SQ_SAMPLES 64

static double sq_dist3(qaws_vec3 a, qaws_vec3 b)
{
	double dx = (double)a.x - b.x, dy = (double)a.y - b.y, dz = (double)a.z - b.z;
	return sqrt(dx * dx + dy * dy + dz * dz);
}

static qaws_vec3 sq_pos(qaws_internal_sg_ctx const* c, double const* uv)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof(r));
	qaws_internal_sg_eval(&r, uv[0], uv[1], QAWS_SURFACE_EVAL_POSITION, c);
	return r.position;
}

/* the geodesic from a to x: its length, and (may be NULL) its unit (u, v)
   velocity leaving a; th and L warm starts (L <= 0: from the chord; from a
   pole along the meridian through x, the one a revolution's geodesic takes) */
static int sq_geo(qaws_internal_sg_ctx const* c, double const* a, double const* x, double* th, double* L, double* w)
{
	double end[2], vel[2];
	int const pole = qaws_internal_sg_pole(a, c);
	if (!(*L > 0) && pole)
	{
		*th = 2 * 3.14159265358979323846 * (x[0] - c->u0) / (c->pu * (pole > 0 ? 1 : -1));
		*L = sq_dist3(sq_pos(c, a), sq_pos(c, x));
	}
	else if (!(*L > 0))
	{
		double d[2];
		d[0] = x[0] - a[0]; d[1] = x[1] - a[1];
		if (c->pu > 0) d[0] -= c->pu * floor(d[0] / c->pu + 0.5);
		if (c->pv > 0) d[1] -= c->pv * floor(d[1] / c->pv + 0.5);
		if (!(hypot(d[0], d[1]) > 0) || qaws_internal_sg_angle(th, d, a[0], a[1], c) != QAWS_STATUS_OK)
			return 0;
		*L = sq_dist3(sq_pos(c, a), sq_pos(c, x));
	}
	if (!qaws_internal_sg_reach(th, L, a, x, c))
		return 0;
	if (w)
	{
		if (qaws_internal_sg_shoot(end, vel, a, *th, 0, c) != QAWS_STATUS_OK)
			return 0;
		w[0] = vel[0]; w[1] = vel[1];
	}
	return 1;
}

qaws_status qaws_surface_distance(qaws_scalar* out_distance, qaws_surface const* surface, qaws_vec2 a, qaws_vec2 b, qaws_scalar tolerance)
{
	qaws_internal_sg_ctx c;
	double pa[2], pb[2], th = 0, L = 0;
	qaws_status st;
	if (!surface || !out_distance)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = qaws_internal_sg_init(surface, (double)tolerance, &c)) != QAWS_STATUS_OK)
		return st;
	pa[0] = a.x; pa[1] = a.y; pb[0] = b.x; pb[1] = b.y;
	if (sq_dist3(sq_pos(&c, pa), sq_pos(&c, pb)) <= 1e-3 * c.tol)
	{
		*out_distance = 0;
		return QAWS_STATUS_OK;
	}
	if (qaws_internal_sg_pole(pb, &c) && !qaws_internal_sg_pole(pa, &c))
	{
		/* to a pole: from it (a shot leaves a pole along a meridian, but cannot be aimed to end on one) */
		double const t0 = pa[0], t1 = pa[1];
		pa[0] = pb[0]; pa[1] = pb[1]; pb[0] = t0; pb[1] = t1;
	}
	if (!sq_geo(&c, pa, pb, &th, &L, NULL))
	{
		/* over a pole (a shot cannot pass one: the coordinates are singular there): the two legs from it, the geodesic when
		   they leave it along opposite meridians - straight through */
		unsigned int k;
		for (k = 0; k < 2; k++)
		{
			double pp[2], ta = 0, tb = 0, La = 0, Lb = 0, gap;
			pp[0] = c.u0, pp[1] = k ? c.v1 : c.v0;
			if (!qaws_internal_sg_pole(pp, &c) || !sq_geo(&c, pp, pa, &ta, &La, NULL) || !sq_geo(&c, pp, pb, &tb, &Lb, NULL))
				continue;
			gap = fmod(fabs(ta - tb), 2 * 3.14159265358979323846);
			if (fabs(gap - 3.14159265358979323846) <= 1e-4)
			{
				*out_distance = (qaws_scalar)(La + Lb);
				return QAWS_STATUS_OK;
			}
		}
		return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	*out_distance = (qaws_scalar)L;
	return QAWS_STATUS_OK;
}

/* the curve's point and (u, v) derivative at t */
static void sq_curve_at(qaws_curve const* cv, double t, double* p, double* d)
{
	qaws_eval_result_2d e;
	qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	p[0] = e.position.x; p[1] = e.position.y;
	if (d) { d[0] = e.d1.x; d[1] = e.d1.y; }
}

/* f(t) = g(c'(t), w(t)) and the distance at t; 0 when the geodesic fails */
static int sq_angle_at(qaws_internal_sg_ctx const* c, qaws_curve const* cv, double t, double const* x, double* th, double* L, double* f,
	double* dist)
{
	double p[2], d[2], w[2], g[3];
	sq_curve_at(cv, t, p, d);
	if (sq_dist3(sq_pos(c, p), sq_pos(c, x)) <= 1e-3 * c->tol)
	{
		*f = 0;
		*dist = 0;
		return 1;
	}
	if (!sq_geo(c, p, x, th, L, w) || qaws_internal_sg_first_form(g, p[0], p[1], c) != QAWS_STATUS_OK)
		return 0;
	*f = g[0] * d[0] * w[0] + g[1] * (d[0] * w[1] + d[1] * w[0]) + g[2] * d[1] * w[1];
	*dist = *L;
	return 1;
}

/* the closest point of the (u, v) curve cv to x: parameter, distance */
static int sq_closest(qaws_internal_sg_ctx const* c, qaws_curve const* cv, double const* x, double* out_t, double* out_d)
{
	qaws_range rg = qaws_curve_get_parameter_range(cv);
	double t0 = (double)rg.min_value, t1 = (double)rg.max_value, best = 1e300, bt = t0, e3[SQ_SAMPLES + 1];
	unsigned int i, k, cand[3], nc = 0;
	qaws_vec3 X = sq_pos(c, x);
	for (i = 0; i <= SQ_SAMPLES; i++)
	{
		double p[2];
		sq_curve_at(cv, t0 + (t1 - t0) * i / SQ_SAMPLES, p, NULL);
		e3[i] = sq_dist3(sq_pos(c, p), X);
	}
	/* the three nearest local minima of the samples (by the chord in space) */
	for (k = 0; k < 3; k++)
	{
		unsigned int bi = SQ_SAMPLES + 1;
		for (i = 0; i <= SQ_SAMPLES; i++)
		{
			unsigned int j;
			int used = 0;
			if ((i > 0 && e3[i - 1] < e3[i]) || (i < SQ_SAMPLES && e3[i + 1] < e3[i]))
				continue;
			for (j = 0; j < nc; j++) used |= cand[j] == i;
			if (!used && (bi > SQ_SAMPLES || e3[i] < e3[bi]))
				bi = i;
		}
		if (bi <= SQ_SAMPLES)
			cand[nc++] = bi;
	}
	for (k = 0; k < nc; k++)
	{
		/* the angle's root in the samples either side, by regula falsi
		   (Illinois); an end of the curve taken as it is */
		unsigned int ia = cand[k] > 0 ? cand[k] - 1 : 0, ib = cand[k] < SQ_SAMPLES ? cand[k] + 1 : SQ_SAMPLES, it;
		double a = t0 + (t1 - t0) * ia / SQ_SAMPLES, b = t0 + (t1 - t0) * ib / SQ_SAMPLES, fa, fb, da, db, tha = 0, La = 0, thb = 0, Lb = 0;
		int okA = sq_angle_at(c, cv, a, x, &tha, &La, &fa, &da), okB = sq_angle_at(c, cv, b, x, &thb, &Lb, &fb, &db), side = 0;
		if (okA && da < best) { best = da; bt = a; }
		if (okB && db < best) { best = db; bt = b; }
		if (!okA || !okB || (fa > 0) == (fb > 0))
		{
			/* no root between: the sample itself, then an end */
			double tm = t0 + (t1 - t0) * cand[k] / SQ_SAMPLES, fm, dm, th = 0, L = 0;
			if (sq_angle_at(c, cv, tm, x, &th, &L, &fm, &dm) && dm < best) { best = dm; bt = tm; }
			continue;
		}
		for (it = 0; it < 80 && fabs(b - a) > 1e-14 * (fabs(t1 - t0) + 1); it++)
		{
			double m = (a * fb - b * fa) / (fb - fa), fm, dm, th = tha, L = La;
			if (!(m > a && m < b)) m = 0.5 * (a + b);
			if (!sq_angle_at(c, cv, m, x, &th, &L, &fm, &dm))
				break;
			if (dm < best) { best = dm; bt = m; }
			if (fm == 0)
				break;
			if ((fm > 0) == (fa > 0))
			{
				a = m; fa = fm; tha = th; La = L;
				if (side == -1) fb *= 0.5;
				side = -1;
			}
			else
			{
				b = m; fb = fm;
				if (side == 1) fa *= 0.5;
				side = 1;
			}
		}
	}
	{
		/* the ends */
		double th = 0, L = 0, f, d;
		if (sq_angle_at(c, cv, t0, x, &th, &L, &f, &d) && d < best) { best = d; bt = t0; }
		th = 0; L = 0;
		if (sq_angle_at(c, cv, t1, x, &th, &L, &f, &d) && d < best) { best = d; bt = t1; }
	}
	if (!(best < 1e300))
		return 0;
	*out_t = bt;
	*out_d = best;
	return 1;
}

qaws_status qaws_surface_curve_closest_point(qaws_scalar* out_parameter, qaws_vec2* out_point, qaws_scalar* out_distance,
	qaws_surface_curve const* curve, qaws_vec2 p, qaws_scalar tolerance)
{
	qaws_internal_sg_ctx c;
	double x[2], t, d, q[2];
	qaws_curve const* cv;
	qaws_status st;
	if (!curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = qaws_internal_sg_init(qaws_surface_curve_get_surface(curve), (double)tolerance, &c)) != QAWS_STATUS_OK)
		return st;
	cv = qaws_surface_curve_get_uv(curve);
	x[0] = p.x; x[1] = p.y;
	if (!sq_closest(&c, cv, x, &t, &d))
		return QAWS_STATUS_NUMERICAL_FAILURE;
	sq_curve_at(cv, t, q, NULL);
	if (out_parameter) *out_parameter = (qaws_scalar)t;
	if (out_point) { out_point->x = (qaws_scalar)q[0]; out_point->y = (qaws_scalar)q[1]; }
	if (out_distance) *out_distance = (qaws_scalar)d;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_curve_intersect(qaws_surface_crossing* out_crossings, unsigned int* out_count, qaws_surface_curve const* a,
	qaws_surface_curve const* b, unsigned int capacity)
{
	qaws_internal_sg_ctx c;
	qaws_curve const *ca, *cb;
	unsigned int count = 0;
	int ku, kv, nu, nv;
	qaws_status st;
	if (!a || !b || !out_count || (capacity && !out_crossings))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_surface_curve_get_surface(a) != qaws_surface_curve_get_surface(b))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = qaws_internal_sg_init(qaws_surface_curve_get_surface(a), 0, &c)) != QAWS_STATUS_OK)
		return st;
	ca = qaws_surface_curve_get_uv(a);
	cb = qaws_surface_curve_get_uv(b);
	/* b's copies a period either way in each closed direction (the images
	   live in the covering plane) */
	nu = c.pu > 0 ? 2 : 0;
	nv = c.pv > 0 ? 2 : 0;
	for (ku = -nu; ku <= nu && st == QAWS_STATUS_OK; ku++)
		for (kv = -nv; kv <= nv && st == QAWS_STATUS_OK; kv++)
		{
			qaws_curve* moved = NULL;
			qaws_intersection_2d hits[64];
			unsigned int n = 0, i;
			qaws_scalar m[6];
			m[0] = 1; m[1] = 0; m[2] = (qaws_scalar)(ku * c.pu); m[3] = 0; m[4] = 1; m[5] = (qaws_scalar)(kv * c.pv);
			if ((ku || kv) && (st = qaws_curve_transform_2d(&moved, cb, m)) != QAWS_STATUS_OK)
				break;
			st = qaws_curve_find_intersections_2d(hits, &n, ca, moved ? moved : cb, 64);
			qaws_curve_destroy(moved);
			if (st == QAWS_STATUS_BUFFER_TOO_SMALL)
				st = QAWS_STATUS_OK;
			for (i = 0; i < n && i < 64 && st == QAWS_STATUS_OK; i++, count++)
				if (count < capacity)
				{
					out_crossings[count].parameter_a = hits[i].parameter_a;
					out_crossings[count].parameter_b = hits[i].parameter_b;
					out_crossings[count].point = hits[i].position;
				}
		}
	*out_count = count;
	return st;
}

qaws_status qaws_surface_curve_closest_points(qaws_scalar* out_parameter_a, qaws_scalar* out_parameter_b, qaws_vec2* out_point_a,
	qaws_vec2* out_point_b, qaws_scalar* out_distance, qaws_surface_curve const* a, qaws_surface_curve const* b,
	qaws_scalar tolerance)
{
	qaws_internal_sg_ctx c;
	qaws_curve const *ca, *cb;
	qaws_surface_crossing x;
	unsigned int n = 0, i, j, it;
	double ta, tb, d = 0, pa[2], pb[2];
	qaws_status st;
	if (!a || !b)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = qaws_surface_curve_intersect(&x, &n, a, b, 1)) != QAWS_STATUS_OK)
		return st;
	if ((st = qaws_internal_sg_init(qaws_surface_curve_get_surface(a), (double)tolerance, &c)) != QAWS_STATUS_OK)
		return st;
	ca = qaws_surface_curve_get_uv(a);
	cb = qaws_surface_curve_get_uv(b);
	if (n)
	{
		ta = x.parameter_a; tb = x.parameter_b;
		sq_curve_at(ca, ta, pa, NULL);
		sq_curve_at(cb, tb, pb, NULL);
	}
	else
	{
		/* the nearest pair of samples (in space), then closest points in turn */
		qaws_range ra = qaws_curve_get_parameter_range(ca), rb = qaws_curve_get_parameter_range(cb);
		qaws_vec3 P[SQ_SAMPLES + 1], Q[SQ_SAMPLES + 1];
		double best = 1e300, prev = 1e300;
		ta = ra.min_value; tb = rb.min_value;
		for (i = 0; i <= SQ_SAMPLES; i++)
		{
			sq_curve_at(ca, ra.min_value + (ra.max_value - ra.min_value) * (double)i / SQ_SAMPLES, pa, NULL);
			sq_curve_at(cb, rb.min_value + (rb.max_value - rb.min_value) * (double)i / SQ_SAMPLES, pb, NULL);
			P[i] = sq_pos(&c, pa);
			Q[i] = sq_pos(&c, pb);
		}
		for (i = 0; i <= SQ_SAMPLES; i++)
			for (j = 0; j <= SQ_SAMPLES; j++)
				if (sq_dist3(P[i], Q[j]) < best)
				{
					best = sq_dist3(P[i], Q[j]);
					ta = ra.min_value + (ra.max_value - ra.min_value) * (double)i / SQ_SAMPLES;
					tb = rb.min_value + (rb.max_value - rb.min_value) * (double)j / SQ_SAMPLES;
				}
		for (it = 0; it < 60; it++)
		{
			double t2;
			sq_curve_at(ca, ta, pa, NULL);
			if (!sq_closest(&c, cb, pa, &tb, &d))
				return QAWS_STATUS_NUMERICAL_FAILURE;
			sq_curve_at(cb, tb, pb, NULL);
			t2 = ta;
			if (!sq_closest(&c, ca, pb, &ta, &d))
				return QAWS_STATUS_NUMERICAL_FAILURE;
			if (fabs(ta - t2) <= 1e-13 * (ra.max_value - ra.min_value) || !(d < prev - 1e-15 * (d + 1)))
				break;
			prev = d;
		}
		sq_curve_at(ca, ta, pa, NULL);
		sq_curve_at(cb, tb, pb, NULL);
	}
	if (out_parameter_a) *out_parameter_a = (qaws_scalar)ta;
	if (out_parameter_b) *out_parameter_b = (qaws_scalar)tb;
	if (out_point_a) { out_point_a->x = (qaws_scalar)pa[0]; out_point_a->y = (qaws_scalar)pa[1]; }
	if (out_point_b) { out_point_b->x = (qaws_scalar)pb[0]; out_point_b->y = (qaws_scalar)pb[1]; }
	if (out_distance) *out_distance = (qaws_scalar)(n ? 0 : d);
	return QAWS_STATUS_OK;
}

/* a region's cut along a seam: a curve on a closed direction's line */
static int sq_on_seam(qaws_internal_sg_ctx const* c, qaws_curve const* cv)
{
	qaws_range rg = qaws_curve_get_parameter_range(cv);
	unsigned int i, ax;
	for (ax = 0; ax < 2; ax++)
	{
		double per = ax ? c->pv : c->pu, base = ax ? c->v0 : c->u0, w0 = 0;
		int on = per > 0;
		for (i = 0; i <= 4 && on; i++)
		{
			double p[2], w;
			sq_curve_at(cv, rg.min_value + (rg.max_value - rg.min_value) * i / 4.0, p, NULL);
			w = (p[ax] - base) / per;
			if (i == 0) w0 = w;
			on = fabs(w - floor(w + 0.5)) <= 1e-9 && fabs(w - w0) <= 1e-9;
		}
		if (on)
			return 1;
	}
	return 0;
}

qaws_status qaws_surface_region_distance(qaws_scalar* out_distance, qaws_vec2* out_nearest, qaws_surface_region const* region,
	qaws_vec2 p, qaws_scalar tolerance)
{
	qaws_internal_sg_ctx c;
	unsigned int np, i, j;
	double x[2], best = 1e300, bq[2] = { 0, 0 };
	int inside = 0;
	qaws_status st;
	if (!region || !out_distance)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = qaws_internal_sg_init(qaws_surface_region_get_surface(region), (double)tolerance, &c)) != QAWS_STATUS_OK)
		return st;
	x[0] = p.x; x[1] = p.y;
	np = qaws_surface_region_get_path_count(region);
	{
		/* the boundary's curves by a lower bound on their distance (the chord
		   in space to 16 samples less the samples' spacing: a geodesic is no
		   shorter than its chord), the nearest first; past the best, done */
		qaws_curve const** cv = NULL;
		double* lb = NULL;
		unsigned int n = 0, cap = 0, k;
		qaws_vec3 X = sq_pos(&c, x);
		for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
		{
			qaws_path_2d path;
			if ((st = qaws_surface_region_get_path(&path, region, i)) != QAWS_STATUS_OK)
				break;
			for (j = 0; j < path.curve_count; j++)
			{
				qaws_range rg = qaws_curve_get_parameter_range(path.curves[j]);
				double lo = 1e300, gap = 0, q[2];
				qaws_vec3 prev = X;
				if (sq_on_seam(&c, path.curves[j]))
					continue;
				if (n == cap)
				{
					unsigned int nc = qaws_internal_grow(cap, (size_t)n + 1, 64);
					qaws_curve const** g1 = nc ? (qaws_curve const**)qaws_internal_realloc((void*)cv, qaws_internal_mul2(sizeof(*cv), nc)) : NULL;
					double* g2;
					if (g1) cv = g1;
					g2 = g1 ? (double*)qaws_internal_realloc(lb, qaws_internal_mul2(sizeof(double), nc)) : NULL;
					if (!g1 || !g2)
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					lb = g2;
					cap = nc;
				}
				for (k = 0; k <= 16; k++)
				{
					qaws_vec3 y;
					sq_curve_at(path.curves[j], (double)rg.min_value + ((double)rg.max_value - rg.min_value) * k / 16.0, q, NULL);
					y = sq_pos(&c, q);
					if (sq_dist3(y, X) < lo) lo = sq_dist3(y, X);
					if (k && sq_dist3(y, prev) > gap) gap = sq_dist3(y, prev);
					prev = y;
				}
				cv[n] = path.curves[j];
				lb[n] = lo - gap;
				n++;
			}
		}
		while (st == QAWS_STATUS_OK)
		{
			unsigned int bi = n;
			double t, d;
			for (k = 0; k < n; k++)
				if (cv[k] && (bi == n || lb[k] < lb[bi]))
					bi = k;
			if (bi == n || lb[bi] > best)
				break;
			if (sq_closest(&c, cv[bi], x, &t, &d) && d < best)
			{
				best = d;
				sq_curve_at(cv[bi], t, bq, NULL);
			}
			cv[bi] = NULL;
		}
		qaws_internal_free((void*)cv);
		qaws_internal_free(lb);
		if (st != QAWS_STATUS_OK)
			return st;
	}
	if (!(best < 1e300))
		return QAWS_STATUS_NUMERICAL_FAILURE;
	if ((st = qaws_surface_region_contains(&inside, region, p)) != QAWS_STATUS_OK)
		return st;
	*out_distance = (qaws_scalar)(inside == 1 ? -best : inside == -1 ? 0 : best);
	if (out_nearest) { out_nearest->x = (qaws_scalar)bq[0]; out_nearest->y = (qaws_scalar)bq[1]; }
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Shortest paths round regions                                            */
/* ------------------------------------------------------------------------ */

static qaws_status sq_line(double x0, double y0, double x1, double y1, qaws_curve** out)
{
	qaws_bezier_desc bd;
	qaws_scalar cp[4];
	cp[0] = (qaws_scalar)x0; cp[1] = (qaws_scalar)y0; cp[2] = (qaws_scalar)x1; cp[3] = (qaws_scalar)y1;
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	return qaws_curve_create_bezier(out, &bd);
}

qaws_status qaws_surface_curve_create_shortest_path(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_surface_region const* obstacles,
	qaws_vec2 p0, qaws_vec2 p1, qaws_scalar tolerance, qaws_progress const* progress)
{
	qaws_internal_sg_ctx c;
	qaws_curve** own = NULL;            /* every curve made here: the loops' */
	qaws_curve const** views = NULL;
	qaws_path_2d* loops = NULL;
	unsigned int nown = 0, nl = 0, np, i, j, total = 0, nout = 0;
	qaws_shell_face_desc fd;
	qaws_shell_atlas* atlas = NULL;
	qaws_shell_curve* sc = NULL;
	qaws_status st;
	if (!surface || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if ((st = qaws_internal_sg_init(surface, (double)tolerance, &c)) != QAWS_STATUS_OK)
		return st;
	np = obstacles ? qaws_surface_region_get_path_count(obstacles) : 0;
	for (i = 0; i < np; i++)
	{
		qaws_path_2d p;
		if ((st = qaws_surface_region_get_path(&p, obstacles, i)) != QAWS_STATUS_OK)
			return st;
		for (j = 0; j < p.curve_count; j++)
			if (sq_on_seam(&c, p.curves[j]))
				return QAWS_STATUS_UNSUPPORTED_OPERATION;
		total += p.curve_count;
	}
	/* (no obstacles: the whole surface, no loops) */
	nout = !np || (c.pu > 0 && c.pv > 0) ? 0 : c.pu > 0 || c.pv > 0 ? 2 : 4;
	own = (qaws_curve**)qaws_internal_zalloc(total + nout + 1, sizeof(qaws_curve*));
	views = (qaws_curve const**)qaws_internal_zalloc(total + nout + 1, sizeof(qaws_curve*));
	loops = (qaws_path_2d*)qaws_internal_zalloc(np + 3, sizeof(qaws_path_2d));
	if (!own || !views || !loops)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* the outside: the domain's edges, or a closed direction's two rims
	   (each a loop wrapping round, the face on its left) */
	if (nout == 4)
	{
		st = sq_line(c.u0, c.v0, c.u1, c.v0, &own[0]);
		if (st == QAWS_STATUS_OK) st = sq_line(c.u1, c.v0, c.u1, c.v1, &own[1]);
		if (st == QAWS_STATUS_OK) st = sq_line(c.u1, c.v1, c.u0, c.v1, &own[2]);
		if (st == QAWS_STATUS_OK) st = sq_line(c.u0, c.v1, c.u0, c.v0, &own[3]);
		nown = 4;
		for (i = 0; i < 4; i++) views[i] = own[i];
		loops[0].curves = views; loops[0].curve_count = 4; loops[0].closed = 1;
		nl = 1;
	}
	else if (nout == 2)
	{
		if (c.pu > 0)
		{
			st = sq_line(c.u0, c.v0, c.u1, c.v0, &own[0]);
			if (st == QAWS_STATUS_OK) st = sq_line(c.u1, c.v1, c.u0, c.v1, &own[1]);
		}
		else
		{
			st = sq_line(c.u1, c.v0, c.u1, c.v1, &own[0]);
			if (st == QAWS_STATUS_OK) st = sq_line(c.u0, c.v1, c.u0, c.v0, &own[1]);
		}
		nown = 2;
		for (i = 0; i < 2; i++)
		{
			views[i] = own[i];
			loops[i].curves = &views[i]; loops[i].curve_count = 1; loops[i].closed = 1;
		}
		nl = 2;
	}
	/* the obstacles' loops run backwards: holes of the free part */
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d p;
		unsigned int first = nown;
		qaws_surface_region_get_path(&p, obstacles, i);
		for (j = 0; j < p.curve_count && st == QAWS_STATUS_OK; j++)
		{
			st = qaws_curve_reverse(&own[nown], p.curves[p.curve_count - 1 - j]);
			if (st == QAWS_STATUS_OK)
			{
				views[nown] = own[nown];
				nown++;
			}
		}
		loops[nl].curves = &views[first]; loops[nl].curve_count = p.curve_count; loops[nl].closed = 1;
		nl++;
	}
	if (st != QAWS_STATUS_OK)
		goto done;
	memset(&fd, 0, sizeof(fd));
	fd.surface = surface; fd.trims = loops; fd.trim_count = nl;
	if ((st = qaws_shell_atlas_create_trimmed(&atlas, &fd, 1, 0)) == QAWS_STATUS_OK)
	{
		qaws_shell_point a, b;
		a.face = b.face = 0; a.uv = p0; b.uv = p1;
		/* shortcut: the trimmed atlas before it is not polled, poll there if many obstacles cancel late */
		st = qaws_shell_curve_create_shortest_path(&sc, atlas, a, b, tolerance, progress);
	}
	if (st == QAWS_STATUS_OK)
	{
		/* the runs end to end, as one curve in (u, v) */
		unsigned int nr = qaws_shell_curve_get_run_count(sc);
		qaws_curve** seg = (qaws_curve**)qaws_internal_zalloc(nr + 1, sizeof(qaws_curve*));
		qaws_curve* comp = NULL;
		if (!seg)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < nr && st == QAWS_STATUS_OK; i++)
		{
			unsigned int fw;
			qaws_surface_curve const* run;
			qaws_range rg;
			if ((st = qaws_shell_curve_get_run(&fw, &run, sc, i)) != QAWS_STATUS_OK)
				break;
			rg = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(run));
			st = qaws_curve_extract(&seg[i], qaws_surface_curve_get_uv(run), rg.min_value, rg.max_value);
		}
		if (st == QAWS_STATUS_OK)
		{
			qaws_composite_desc cd;
			memset(&cd, 0, sizeof(cd));
			cd.dimension = QAWS_DIMENSION_2D; cd.segments = seg; cd.segment_count = nr;
			st = qaws_curve_create_composite(&comp, &cd);
		}
		else if (seg)
			for (i = 0; i < nr; i++) qaws_curve_destroy(seg[i]);
		if (st == QAWS_STATUS_OK)
			st = qaws_surface_curve_create_uv(out_curve, surface, comp);
		qaws_curve_destroy(comp);
		qaws_internal_free(seg);
	}
done:
	qaws_shell_curve_destroy(sc);
	qaws_shell_atlas_destroy(atlas);
	for (i = 0; i < nown; i++) qaws_curve_destroy(own[i]);
	qaws_internal_free(own); qaws_internal_free((void*)views); qaws_internal_free(loops);
	return st;
}
