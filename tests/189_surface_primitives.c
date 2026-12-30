/*
 * 189_surface_primitives.c - planes, cylinders, cones, spheres and tori as such (qaws_surface_primitive.h), ellipses
 * (qaws_arc.h)
 *
 *   - the surface is its formula, the derivatives those of central differences, the normal S_u x S_v, and defined at a
 *     pole and an apex;
 *   - what a primitive is made of comes back;
 *   - the closest point of random places, over whole and part ranges: never farther than the nearest of a dense grid, at
 *     the distance it says;
 *   - the box: holds a dense grid and is no larger than it needs;
 *   - qaws_surface_enclose holds the samples of random boxes, to third derivatives, and shrinks with the box;
 *   - the offset has the base's kind and is the base moved along its normal; where it folds, the general offset;
 *   - the NURBS copy at the changed parameters is the primitive;
 *   - derivatives by the origin, the radii and the slope: against differences, and the adjoint's identity;
 *   - proved geodesics: a line on a plane, a helix round a cylinder's seam, a great circle, over a sphere's pole too;
 *   - ellipses: points, proved ranges, NURBS form, parts, what one is made of;
 *   - the area and the volume under a patch with a hole: plain sums over its (u, v), and the same on the NURBS copy;
 *   - refusals.
 */
#include "test_diff.h"
#include "qaws_surface.h"
#include "qaws_surface_primitive.h"
#include "qaws_surface_offset.h"
#include "qaws_surface_region.h"
#include "qaws_inspect.h"
#include "qaws_convert.h"
#include "qaws_operations.h"
#include "qaws_arc.h"
#include "qaws_brep.h"
#include "qaws_surface_trim.h"
#include "internal/qaws_internal_brep.h"

#define PI 3.14159265358979323846
#define SHAPES 9
#if QAWS_SCALAR_IS_FLOAT
#define TOL 4e-6
#else
#define TOL 1e-14
#endif

static qaws_surface_kind const g_kind[SHAPES] = { QAWS_SURFACE_KIND_PLANE, QAWS_SURFACE_KIND_CYLINDER, QAWS_SURFACE_KIND_CONE, QAWS_SURFACE_KIND_SPHERE,
	QAWS_SURFACE_KIND_TORUS, QAWS_SURFACE_KIND_CYLINDER, QAWS_SURFACE_KIND_CONE, QAWS_SURFACE_KIND_SPHERE, QAWS_SURFACE_KIND_TORUS };

static qaws_range range(double a, double b)
{
	qaws_range r;
	r.min_value = (qaws_scalar)a, r.max_value = (qaws_scalar)b;
	return r;
}

static qaws_status make(qaws_surface** out, qaws_surface_kind kind, qaws_surface_primitive_desc const* d)
{
	switch (kind)
	{
	case QAWS_SURFACE_KIND_PLANE: return qaws_surface_create_plane(out, d);
	case QAWS_SURFACE_KIND_CYLINDER: return qaws_surface_create_cylinder(out, d);
	case QAWS_SURFACE_KIND_CONE: return qaws_surface_create_cone(out, d);
	case QAWS_SURFACE_KIND_SPHERE: return qaws_surface_create_sphere(out, d);
	default: return qaws_surface_create_torus(out, d);
	}
}

/* shape i: the five kinds whole (the cone to its apex), then four of them in part */
static qaws_surface_primitive_desc shape(unsigned int i)
{
	qaws_surface_primitive_desc d;
	memset(&d, 0, sizeof d);
	d.origin = qaws_v3((qaws_scalar)0.3, (qaws_scalar)-0.7, (qaws_scalar)1.1);
	d.axis = qaws_v3((qaws_scalar)0.4, (qaws_scalar)-1.2, (qaws_scalar)2);
	d.x_axis = qaws_v3(1, 1, (qaws_scalar)0.25);
	d.radius = (qaws_scalar)(i == 4 || i == 8 ? 1.5 : 0.8);
	if (i == 4 || i == 8) d.tube_radius = (qaws_scalar)0.45;
	if (i == 0) d.u_range = range(-0.6, 1.4), d.v_range = range(0.2, 1.7);
	if (i == 1) d.v_range = range(-0.5, 1.25);
	if (i == 2) d.slope = (qaws_scalar)-0.5, d.v_range = range(-0.4, 1.6);
	if (i > 4) d.u_range = range(-0.9, 1.3);
	if (i == 5) d.v_range = range(0.25, 1);
	if (i == 6) d.slope = (qaws_scalar)0.75, d.v_range = range(-0.5, 0.75);
	if (i == 7) d.v_range = range(-0.4, 1.1);
	if (i == 8) d.u_range = range(2, 5), d.v_range = range(1, 4.5);
	return d;
}

static qaws_surface_eval_result at(qaws_surface const* s, double u, double v)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof r);
	qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV
		| QAWS_SURFACE_EVAL_NORMAL | QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV);
	return r;
}

static double dist(qaws_vec3 a, qaws_vec3 b)
{
	double const x = (double)a.x - b.x, y = (double)a.y - b.y, z = (double)a.z - b.z;
	return sqrt(x * x + y * y + z * z);
}

static double lerp(qaws_range r, double t)
{
	return t <= 0 ? (double)r.min_value : t >= 1 ? (double)r.max_value : (double)r.min_value + ((double)r.max_value - r.min_value) * t;
}

static double rnd(void)
{
	return 0.5 + 0.5 * (double)diff_rand();
}

/* the formula, from what the primitive says it is made of */
static qaws_vec3 formula(qaws_surface const* s, double u, double v)
{
	qaws_surface_primitive_desc d;
	qaws_vec3 y;
	double x[3], a, b, c;
	unsigned int k;
	qaws_surface_get_primitive(&d, s);
	y = qaws_v3_cross(d.axis, d.x_axis);
	switch (qaws_surface_get_kind(s))
	{
	case QAWS_SURFACE_KIND_PLANE: a = u, b = v, c = 0; break;
	case QAWS_SURFACE_KIND_CYLINDER: a = d.radius * cos(u), b = d.radius * sin(u), c = v; break;
	case QAWS_SURFACE_KIND_CONE: a = (d.radius + d.slope * v) * cos(u), b = (d.radius + d.slope * v) * sin(u), c = v; break;
	case QAWS_SURFACE_KIND_SPHERE: a = d.radius * cos(v) * cos(u), b = d.radius * cos(v) * sin(u), c = d.radius * sin(v); break;
	default: a = (d.radius + d.tube_radius * cos(v)) * cos(u), b = (d.radius + d.tube_radius * cos(v)) * sin(u), c = d.tube_radius * sin(v); break;
	}
	for (k = 0; k < 3; k++)
		x[k] = (double)(&d.origin.x)[k] + a * (double)(&d.x_axis.x)[k] + b * (double)(&y.x)[k] + c * (double)(&d.axis.x)[k];
	return qaws_v3((qaws_scalar)x[0], (qaws_scalar)x[1], (qaws_scalar)x[2]);
}

static void test_values(void)
{
	unsigned int i, k, bad = 0, badd = 0, badn = 0, badm = 0;
	double const h = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-5, tol = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-8;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
	{
		qaws_surface_primitive_desc const d = shape(i);
		qaws_surface_primitive_desc g = d;
		qaws_surface* s = NULL;
		qaws_range ur, vr;
		TEST_ASSERT_STATUS(make(&s, g_kind[i], &d));
		if (!s)
			return;
		ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
		badm += qaws_surface_get_kind(s) != g_kind[i] || qaws_surface_get_primitive(&g, s) != QAWS_STATUS_OK || dist(g.origin, d.origin) > 0
			|| fabs((double)qaws_v3_dot(g.axis, g.axis) - 1) > TOL || fabs((double)qaws_v3_dot(g.axis, g.x_axis)) > TOL
			|| (double)qaws_v3_dot(g.axis, d.axis) < 2 || (double)qaws_v3_dot(g.x_axis, d.x_axis) < 1
			|| (i && g.radius != d.radius) || g.tube_radius != d.tube_radius || g.slope != d.slope || g.u_range.max_value != ur.max_value
			|| g.v_range.min_value != vr.min_value;
		for (k = 0; k < 200; k++)
		{
			double const u = lerp(ur, 0.02 + 0.96 * rnd()), v = lerp(vr, 0.02 + 0.96 * rnd());
			qaws_surface_eval_result const r = at(s, u, v), a = at(s, u - h, v), b = at(s, u + h, v), c = at(s, u, v - h), e = at(s, u, v + h);
			qaws_scalar const f = (qaws_scalar)(0.5 / h);
			qaws_vec3 const n = qaws_v3_cross(r.du, r.dv);
			bad += dist(r.position, formula(s, (double)(qaws_scalar)u, (double)(qaws_scalar)v)) > 4 * TOL;
			badd += dist(r.du, qaws_v3_scale(qaws_v3_sub(b.position, a.position), f)) > tol || dist(r.dv, qaws_v3_scale(qaws_v3_sub(e.position, c.position), f)) > tol
				|| dist(r.duu, qaws_v3_scale(qaws_v3_sub(b.du, a.du), f)) > tol || dist(r.duv, qaws_v3_scale(qaws_v3_sub(b.dv, a.dv), f)) > tol
				|| dist(r.dvv, qaws_v3_scale(qaws_v3_sub(e.dv, c.dv), f)) > tol;
			badn += dist(r.normal, qaws_v3_scale(n, (qaws_scalar)(1 / sqrt((double)qaws_v3_dot(n, n))))) > 40 * TOL;
		}
		/* the last edge in v: a pole's normal the axis, an apex's square to the line that reaches it */
		if (i == 2 || i == 3)
		{
			qaws_surface_eval_result const r = at(s, 0.7, vr.max_value), q = at(s, 0.7, lerp(vr, 0.5));
			badn += i == 3 ? dist(r.normal, g.axis) > 4 * TOL : dist(r.normal, q.normal) > 4 * TOL;
		}
		qaws_surface_destroy(s);
	}
	sprintf(msg, "9 primitives at 200 places each: %u off their formula, %u off their differences, %u normals, %u read back wrong", bad, badd, badn, badm);
	TEST_ASSERT(!bad && !badd && !badn && !badm, msg);
}

static void test_closest(void)
{
	unsigned int i, k, a, b, far_off = 0, bad = 0, badbox = 0;
	double worst = 0, slack = 0;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
	{
		enum { N = 240 };
		qaws_surface_primitive_desc const d = shape(i);
		qaws_surface* s = NULL;
		static qaws_vec3 grid[(N + 1) * (N + 1)];
		qaws_vec3 lo, hi, gl = { 1e9f, 1e9f, 1e9f }, gh = { -1e9f, -1e9f, -1e9f };
		qaws_range ur, vr;
		make(&s, g_kind[i], &d);
		ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
		for (a = 0; a <= N; a++)
			for (b = 0; b <= N; b++)
			{
				qaws_vec3 const p = at(s, lerp(ur, (double)a / N), lerp(vr, (double)b / N)).position;
				grid[a * (N + 1) + b] = p;
				for (k = 0; k < 3; k++)
				{
					(&gl.x)[k] = (qaws_scalar)fmin((double)(&gl.x)[k], (double)(&p.x)[k]);
					(&gh.x)[k] = (qaws_scalar)fmax((double)(&gh.x)[k], (double)(&p.x)[k]);
				}
			}
		TEST_ASSERT_STATUS(qaws_surface_compute_bounds(&lo, &hi, s));
		for (k = 0; k < 3; k++)
		{
			double const x = (double)(&gl.x)[k] - (double)(&lo.x)[k], y = (double)(&hi.x)[k] - (double)(&gh.x)[k];
			badbox += x < -TOL || y < -TOL || x > 2e-3 || y > 2e-3;
			slack = fmax(slack, fmax(x, y));
		}
		for (k = 0; k < 60; k++)
		{
			qaws_vec3 p = qaws_v3((qaws_scalar)(0.3 + 3 * diff_rand()), (qaws_scalar)(-0.7 + 3 * diff_rand()), (qaws_scalar)(1.1 + 3 * diff_rand())), q;
			qaws_scalar u, v, dd, gap;
			double best = 1e9;
			if (k == 0) p = d.origin;                    /* (the centre: every place of a sphere as near) */
			for (a = 0; a < (N + 1) * (N + 1); a++)
				best = fmin(best, dist(grid[a], p));
			if (qaws_surface_find_closest_point_certified(&u, &v, &q, &dd, &gap, s, p) != QAWS_STATUS_OK)
			{
				bad++;
				continue;
			}
			far_off += (double)dd > best + 4 * TOL;
			worst = fmax(worst, best - (double)dd);
			bad += fabs(dist(p, q) - (double)dd) > 8 * TOL || dist(q, at(s, u, v).position) > 0 || (double)gap > 1e2 * TOL || u < ur.min_value || u > ur.max_value
				|| v < vr.min_value || v > vr.max_value;
		}
		qaws_surface_destroy(s);
	}
	sprintf(msg, "closest points of 540 places: %u farther than a grid's nearest (the grid's at most %.2g farther), %u not as told; boxes: %u wrong, at most "
		"%.2g past a grid's", far_off, worst, bad, badbox, slack);
	TEST_ASSERT(!far_off && !bad && !badbox && worst < 2e-2, msg);
}

static void test_enclose(void)
{
	unsigned int i, k, q, t, out = 0, wide = 0, fail = 0;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
	{
		qaws_surface_primitive_desc const d = shape(i);
		qaws_surface* s = NULL;
		qaws_range ur, vr;
		make(&s, g_kind[i], &d);
		ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
		for (k = 0; k < 60; k++)
		{
			double const w = k % 3 == 0 ? 1e-3 : k % 3 == 1 ? 0.1 : 0.5, a = rnd() * (1 - w), b = rnd() * (1 - w);
			double const u0 = lerp(ur, a), u1 = lerp(ur, a + w), v0 = lerp(vr, b), v1 = lerp(vr, b + w);
			double lo[30], hi[30];
			if (qaws_surface_enclose(lo, hi, s, u0, u1, v0, v1, 3) != QAWS_STATUS_OK)
			{
				fail++;
				continue;
			}
			for (t = 0; t < 20; t++)
			{
				/* (in doubles: the formula's own values and, for the third derivatives, those of the jets) */
				double const u = u0 + (u1 - u0) * rnd(), v = v0 + (v1 - v0) * rnd();
				qaws_scalar const us = (qaws_scalar)u, vs = (qaws_scalar)v;
				qaws_surface_jet j;
				if ((double)us < u0 || (double)us > u1 || (double)vs < v0 || (double)vs > v1 || qaws_surface_eval_jet(&j, s, us, vs, QAWS_SJET_ORDER3) != QAWS_STATUS_OK)
					continue;
				for (q = 0; q < 30; q++)
				{
					double const x = (double)(&j.d[q / 3].x)[q % 3];
					out += x < lo[q] - 8 * TOL || x > hi[q] + 8 * TOL;
				}
			}
			for (q = 0; q < 30 && k % 3 == 0; q++)
				wide += hi[q] - lo[q] > 0.03;
		}
		qaws_surface_destroy(s);
	}
	sprintf(msg, "540 boxes proved, to third derivatives: %u failed, %u samples outside, %u small boxes with wide ranges", fail, out, wide);
	TEST_ASSERT(!fail && !out && !wide, msg);
}

static void test_offset(void)
{
	static double const by[2] = { 0.35, -0.3 };
	unsigned int i, j, k, bad = 0, kind = 0;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
		for (j = 0; j < 2; j++)
		{
			qaws_surface_primitive_desc const d = shape(i);
			qaws_surface *s = NULL, *o = NULL;
			qaws_surface_offset_desc od;
			qaws_range ur, vr;
			int const folds = i == 2 && j == 1;   /* (inside a cone the offset crosses the axis before the apex's height) */
			make(&s, g_kind[i], &d);
			od.base = s, od.distance = (qaws_scalar)by[j];
			if (qaws_surface_create_offset(&o, &od) != QAWS_STATUS_OK)
			{
				bad++;
				qaws_surface_destroy(s);
				continue;
			}
			kind += qaws_surface_get_kind(o) != (folds ? QAWS_SURFACE_KIND_OFFSET : g_kind[i]);
			ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
			for (k = 0; k < 50; k++)
			{
				double const u = lerp(ur, rnd()), v = lerp(vr, 0.95 * rnd());
				qaws_surface_eval_result const r = at(s, u, v);
				bad += dist(at(o, u, v).position, qaws_v3_axpy(r.position, r.normal, (qaws_scalar)by[j])) > 10 * TOL;
			}
			qaws_surface_destroy(o);
			qaws_surface_destroy(s);
		}
	sprintf(msg, "18 offsets: %u of another kind than expected, %u places off the base moved along its normal", kind, bad);
	TEST_ASSERT(!bad && !kind, msg);
}

static void test_nurbs(void)
{
	unsigned int i, k, bad = 0, back = 0, form = 0;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
	{
		qaws_surface_primitive_desc const d = shape(i);
		qaws_surface *s = NULL, *n = NULL;
		qaws_surface_nurbs_form f;
		qaws_range ur, vr;
		make(&s, g_kind[i], &d);
		TEST_ASSERT_STATUS(qaws_surface_convert_primitive_to_nurbs(&n, s));
		ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
		bad += !n || qaws_surface_get_kind(n) != QAWS_SURFACE_KIND_NURBS || qaws_surface_get_u_range(n).max_value != ur.max_value
			|| qaws_surface_get_v_range(n).min_value != vr.min_value;
		memset(&f, 0, sizeof f);
		form += qaws_surface_get_nurbs_form(&f, s) != (i ? QAWS_STATUS_UNSUPPORTED_OPERATION : QAWS_STATUS_OK);
		for (k = 0; n && k < 300; k++)
		{
			qaws_vec2 p, q, r;
			p.x = (qaws_scalar)lerp(ur, k < 20 ? k % 5 * 0.25 : rnd()), p.y = (qaws_scalar)lerp(vr, k < 20 ? k / 5 / 3.0 : rnd());
			qaws_surface_convert_primitive_parameters(&q, s, p, 0);
			qaws_surface_convert_primitive_parameters(&r, s, q, 1);
			bad += dist(at(s, p.x, p.y).position, at(n, q.x, q.y).position) > 20 * TOL;
			back += fabs((double)p.x - r.x) > 40 * TOL || fabs((double)p.y - r.y) > 40 * TOL;
		}
		qaws_surface_destroy(n);
		qaws_surface_destroy(s);
	}
	sprintf(msg, "NURBS copies at 300 places each: %u off the primitive, %u parameters not back, %u forms wrong", bad, back, form);
	TEST_ASSERT(!bad && !back && !form, msg);
}

static void test_derivatives(void)
{
	unsigned int i, k, c, ch, fd = 0, ad = 0;
	double const h = DIFF_FD_STEP;
	char msg[256];
	for (i = 0; i < SHAPES; i++)
	{
		qaws_surface_primitive_desc const d = shape(i);
		qaws_surface* s = NULL;
		qaws_field_desc fields[3];
		unsigned int nf = 0;
		make(&s, g_kind[i], &d);
		TEST_ASSERT_STATUS(qaws_surface_describe_fields(fields, &nf, s, 3));
		TEST_ASSERT(nf == (i == 0 ? 1u : g_kind[i] == QAWS_SURFACE_KIND_CONE || g_kind[i] == QAWS_SURFACE_KIND_TORUS ? 3u : 2u), "a primitive's fields");
		for (k = 0; k < 10; k++)
		{
			double const u = lerp(qaws_surface_get_u_range(s), 0.05 + 0.9 * rnd()), v = lerp(qaws_surface_get_v_range(s), 0.05 + 0.9 * rnd());
			qaws_scalar dir[3][3], bar[3][3], ud = diff_rand(), vd = diff_rand(), ub = 0, vb = 0;
			qaws_field_view fv[3], bv[3];
			qaws_diff_views views, bviews;
			qaws_surface_jet p, t, jp, jm, y;
			qaws_surface_primitive_desc a = d, b = d;
			qaws_surface *sa = NULL, *sb = NULL;
			double lhs = 0, rhs;
			memset(bar, 0, sizeof bar);
			memset(fv, 0, sizeof fv);
			memset(bv, 0, sizeof bv);
			for (c = 0; c < nf; c++)
			{
				diff_rand_fill(dir[c], 3);
				fv[c] = qaws_field_view_make(dir[c], 1, fields[c].field, c ? 1 : 3);
				bv[c] = qaws_field_view_make(bar[c], 1, fields[c].field, c ? 1 : 3);
			}
			memset(&views, 0, sizeof views);
			memset(&bviews, 0, sizeof bviews);
			views.fields = fv, views.field_count = nf;
			bviews.fields = bv, bviews.field_count = nf;
			TEST_ASSERT_STATUS(qaws_surface_eval_tangent(&p, &t, s, &views, (qaws_scalar)u, (qaws_scalar)v, ud, vd, QAWS_SJET_ORDER3, NULL));
			a.origin = qaws_v3_axpy(d.origin, qaws_v3(dir[0][0], dir[0][1], dir[0][2]), (qaws_scalar)h);
			b.origin = qaws_v3_axpy(d.origin, qaws_v3(dir[0][0], dir[0][1], dir[0][2]), (qaws_scalar)-h);
			if (nf > 1) a.radius += (qaws_scalar)h * dir[1][0], b.radius -= (qaws_scalar)h * dir[1][0];
			if (d.tube_radius > 0) a.tube_radius += (qaws_scalar)h * dir[2][0], b.tube_radius -= (qaws_scalar)h * dir[2][0];
			if (g_kind[i] == QAWS_SURFACE_KIND_CONE)
			{
				a.slope += (qaws_scalar)h * dir[2][0], b.slope -= (qaws_scalar)h * dir[2][0];
				a.v_range = b.v_range = range(d.v_range.min_value, d.v_range.max_value - 0.06);   /* (short of either's apex) */
			}
			if (make(&sa, g_kind[i], &a) != QAWS_STATUS_OK || make(&sb, g_kind[i], &b) != QAWS_STATUS_OK)
			{
				fd++;
				qaws_surface_destroy(sa);
				qaws_surface_destroy(sb);
				continue;
			}
			qaws_surface_eval_jet(&jp, sa, (qaws_scalar)(u + h * ud), (qaws_scalar)(v + h * vd), QAWS_SJET_ORDER3);
			qaws_surface_eval_jet(&jm, sb, (qaws_scalar)(u - h * ud), (qaws_scalar)(v - h * vd), QAWS_SJET_ORDER3);
			for (ch = 0; ch < QAWS_SURFACE_JET_COUNT && v + 2 * h < (double)a.v_range.max_value + (g_kind[i] == QAWS_SURFACE_KIND_CONE ? 0 : 9); ch++)
			{
				fd += dist(qaws_v3_scale(qaws_v3_sub(jp.d[ch], jm.d[ch]), (qaws_scalar)(0.5 / h)), t.d[ch]) > DIFF_TOL * 100;
				y.d[ch] = qaws_v3(diff_rand(), diff_rand(), diff_rand());
			}
			for (ch = 0; ch < QAWS_SURFACE_JET_COUNT; ch++)
			{
				y.d[ch] = qaws_v3(diff_rand(), diff_rand(), diff_rand());
				lhs += (double)qaws_v3_dot(y.d[ch], t.d[ch]);
			}
			y.channels = QAWS_SJET_ORDER3;
			TEST_ASSERT_STATUS(qaws_surface_eval_adjoint(&bviews, &ub, &vb, s, &y, (qaws_scalar)u, (qaws_scalar)v, QAWS_SJET_ORDER3, NULL));
			rhs = (double)ub * ud + (double)vb * vd;
			for (c = 0; c < nf; c++)
				rhs += diff_dot(bar[c], dir[c], c ? 1 : 3);
			ad += !diff_close(lhs, rhs, DIFF_TOL * 10);
			qaws_surface_destroy(sa);
			qaws_surface_destroy(sb);
		}
		qaws_surface_destroy(s);
	}
	sprintf(msg, "derivatives by the origin, radii and slope: %u off their differences, %u adjoints off", fd, ad);
	TEST_ASSERT(!fd && !ad, msg);
}

/* the geodesic from (u, v) along (du, dv) for a length: its end box holds the place the geometry says (its u by whole turns) */
static int ends_at(qaws_surface const* s, double u, double v, double du, double dv, double length, double ue, double ve, double* side)
{
	qaws_geodesic_enclosure* e = NULL;
	qaws_vec2 p, d, lo = { 0, 0 }, hi = { 0, 0 }, vl, vh;
	int ok = 0;
	double const slack = QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-14;
	qaws_status st;
	p.x = (qaws_scalar)u, p.y = (qaws_scalar)v, d.x = (qaws_scalar)du, d.y = (qaws_scalar)dv;
	st = qaws_surface_geodesic_enclose(&e, s, 0, p, d, (qaws_scalar)length, NULL);
	if (st == QAWS_STATUS_OK && qaws_geodesic_enclosure_get_end(&lo, &hi, &vl, &vh, e) == QAWS_STATUS_OK)
	{
		*side = fmax((double)hi.x - lo.x, (double)hi.y - lo.y);
		if (qaws_surface_get_kind(s) != QAWS_SURFACE_KIND_PLANE)
			ue += 2 * PI * floor((0.5 * ((double)lo.x + hi.x) - ue) / (2 * PI) + 0.5);
		ok = ue >= lo.x - slack && ue <= hi.x + slack && ve >= lo.y - slack && ve <= hi.y + slack;
	}
	if (!ok)
		printf("    kind %d: status %d, end (%.9g, %.9g) in [%.9g, %.9g] x [%.9g, %.9g]\n", (int)qaws_surface_get_kind(s), (int)st, ue, ve, (double)lo.x,
			(double)hi.x, (double)lo.y, (double)hi.y);
	qaws_geodesic_enclosure_destroy(e);
	return ok;
}

static void test_geodesics(void)
{
	qaws_surface* s[5] = { NULL, NULL, NULL, NULL, NULL };
	double side[6] = { 0, 0, 0, 0, 0, 0 };
	unsigned int i, good = 0;
	char msg[256];
	for (i = 0; i < 5; i++)
	{
		qaws_surface_primitive_desc d = shape(i);
		if (i == 1) d.v_range = range(-2, 3);
		make(&s[i], g_kind[i], &d);
	}
	good += ends_at(s[0], 0, 0.5, 3, 4, 1, 0.6, 1.3, &side[0]);
	/* round the cylinder (radius 0.8) by its seam: 6 / 5 of a length 2.5 along, 8 / 10 of it round */
	good += ends_at(s[1], 5.5, -1, 0.8 / 0.8, 0.6, 2.5, 5.5 + 2 / (double)(qaws_scalar)0.8, 0.5, &side[1]);
	/* the sphere's equator, and a meridian over the pole: 1.2 of angle from v = 1 up comes down to pi - 2.2 on the other side */
	good += ends_at(s[3], 5, 0, 1, 0, 0.8 * 3, 8, 0, &side[2]);
	good += ends_at(s[3], 1, 1, 0, 1, 0.8 * 1.2, 1 + PI, PI - 2.2, &side[3]);
	/* the torus's outer circle and a meridian all round the tube */
	good += ends_at(s[4], 1, 0, 1, 0, 1.95 * 1.5, 2.5, 0, &side[4]);
	/* a line of the cone, down from the middle: v by the length's cosine */
	good += ends_at(s[2], 2, 0.8, 0, -1, 1, 2, 0.8 - 1 / sqrt(1.25), &side[5]);
	sprintf(msg, "%u of 6 proved geodesics end where the geometry says (boxes %.1g %.1g %.1g %.1g %.1g %.1g)", good, side[0], side[1], side[2], side[3], side[4],
		side[5]);
	TEST_ASSERT(good == 6, msg);
	for (i = 0; i < 5; i++)
		qaws_surface_destroy(s[i]);
}

static void test_ellipse(void)
{
	qaws_ellipse_desc d, g;
	qaws_curve *c = NULL, *n = NULL, *part = NULL, *bad = NULL;
	qaws_range r;
	unsigned int k, q, off = 0, out = 0, shape_off = 0;
	char msg[256];
	memset(&d, 0, sizeof d);
	d.center = qaws_v3(1, 2, 3);
	d.axis_u = qaws_v3((qaws_scalar)1.5, 0, (qaws_scalar)0.5);
	d.axis_v = qaws_v3(0, (qaws_scalar)0.7, 0);
	d.angle_start = (qaws_scalar)0.4, d.angle_end = (qaws_scalar)5;
	TEST_ASSERT_STATUS(qaws_curve_create_ellipse(&c, &d));
	if (!c)
		return;
	r = qaws_curve_get_parameter_range(c);
	TEST_ASSERT(r.min_value == 0 && fabs((double)r.max_value - 4.6) < 1e-6, "an ellipse's parameter is its angle from the start");
	TEST_ASSERT_STATUS(qaws_curve_get_ellipse(&g, c));
	TEST_ASSERT(dist(g.center, d.center) == 0 && dist(g.axis_u, d.axis_u) == 0 && dist(g.axis_v, d.axis_v) == 0 && g.angle_start == d.angle_start
		&& g.angle_end == d.angle_end, "an ellipse read back");
	TEST_ASSERT_STATUS(qaws_curve_approximate_nurbs(&n, c, (qaws_scalar)1e-3));
	TEST_ASSERT_STATUS(qaws_curve_extract(&part, c, 1, 2));
	for (k = 0; k <= 200; k++)
	{
		double const t = 4.6 * k / 200, a = 0.4 + t;
		qaws_eval_result_3d e;
		qaws_vec3 const x = qaws_v3((qaws_scalar)(1 + 1.5 * cos(a)), (qaws_scalar)(2 + 0.7 * sin(a)), (qaws_scalar)(3 + 0.5 * cos(a)));
		double lo[12], hi[12];
		qaws_curve_evaluate_3d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		off += dist(e.position, x) > 10 * TOL || dist(e.d1, qaws_v3((qaws_scalar)(-1.5 * sin(a)), (qaws_scalar)(0.7 * cos(a)), (qaws_scalar)(-0.5 * sin(a)))) > 10 * TOL;
		if (k < 200 && qaws_curve_enclose(lo, hi, c, t, fmin(t + 0.02, (double)r.max_value), 1) == QAWS_STATUS_OK)
			for (q = 0; q < 6; q++)
			{
				double const y = (double)(q < 3 ? (&e.position.x)[q] : (&e.d1.x)[q - 3]);
				out += y < lo[q] - 10 * TOL || y > hi[q] + 10 * TOL || hi[q] - lo[q] > 0.05;
			}
		else
			out += k < 200;
		/* the NURBS form's own places: on the ellipse */
		qaws_curve_evaluate_3d(&e, n, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION);
		{
			double const x1 = ((double)e.position.x - 1) / 1.5, y1 = ((double)e.position.y - 2) / 0.7;
			shape_off += fabs(x1 * x1 + y1 * y1 - 1) > 40 * TOL || fabs((double)e.position.z - 3 - 0.5 * x1) > 40 * TOL;
		}
	}
	sprintf(msg, "an ellipse at 201 places: %u off, %u out of the proved ranges, %u of its NURBS form's off it", off, out, shape_off);
	TEST_ASSERT(!off && !out && !shape_off, msg);
	TEST_ASSERT(qaws_curve_get_ellipse(&g, part) == QAWS_STATUS_OK && fabs((double)g.angle_start - 1.4) < 1e-6 && fabs((double)g.angle_end - 2.4) < 1e-6
		&& dist(g.axis_u, d.axis_u) < TOL, "a part of an ellipse is an ellipse");
	TEST_ASSERT(qaws_curve_get_ellipse(&g, n) == QAWS_STATUS_UNSUPPORTED_OPERATION, "a NURBS curve is no ellipse");
	d.axis_v = qaws_v3_scale(d.axis_u, 2);
	TEST_ASSERT(qaws_curve_create_ellipse(&bad, &d) == QAWS_STATUS_INVALID_ARGUMENT && !bad, "axes along one line refused");
	d.axis_v = qaws_v3(0, 1, 0);
	d.angle_start = d.angle_end = 0;
	TEST_ASSERT(qaws_curve_create_ellipse(&bad, &d) == QAWS_STATUS_OK && qaws_curve_is_closed(bad), "no angles: the whole ellipse");
	qaws_curve_destroy(bad);
	qaws_curve_destroy(part);
	qaws_curve_destroy(n);
	qaws_curve_destroy(c);
}

/* over the box a .. b of (u, v): the area, and the integral of (S - o) . (S_u x S_v) / 3 */
static void box_sums(qaws_surface const* s, double const* a, double const* b, double const* o, double sign, double* sums)
{
	unsigned int const n = 400;
	unsigned int i, j;
	double const h = (b[0] - a[0]) / n, k = (b[1] - a[1]) / n;
	/* (Simpson's weights) */
	for (i = 0; i <= n; i++)
		for (j = 0; j <= n; j++)
		{
			qaws_surface_eval_result const r = at(s, a[0] + h * i, a[1] + k * j);
			double const w = sign * h * k / 9 * (i % n ? i % 2 ? 4 : 2 : 1) * (j % n ? j % 2 ? 4 : 2 : 1);
			double const c[3] = { (double)r.du.y * r.dv.z - (double)r.du.z * r.dv.y, (double)r.du.z * r.dv.x - (double)r.du.x * r.dv.z,
				(double)r.du.x * r.dv.y - (double)r.du.y * r.dv.x };
			sums[0] += w * sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
			sums[1] += w / 3 * (((double)r.position.x - o[0]) * c[0] + ((double)r.position.y - o[1]) * c[1] + ((double)r.position.z - o[2]) * c[2]);
		}
}

static void test_measures(void)
{
	double const o[3] = { 0.7, -1.3, 2.1 };
	unsigned int i, l, k;
	for (i = 0; i < 4 * SHAPES; i++)
	{
		qaws_surface_primitive_desc const d = shape(i % SHAPES);
		int const nurbs = i >= 2 * SHAPES;
		qaws_surface *s = NULL, *t = NULL, *g = NULL;
		qaws_curve* c[2] = { NULL, NULL };
		qaws_curve const* pc[2];
		qaws_trim_loop loop[2];
		qaws_surface_trim_desc td;
		qaws_brep_face_desc fd;
		qaws_brep_shell* b = NULL;
		qaws_range ru, rv;
		qaws_scalar area = 0;
		double sums[2] = { 0, 0 }, vol;
		/* (a small patch the second time) */
		double const f = i / SHAPES % 2 ? 0.01 : 1;
		char msg[160];
		TEST_ASSERT_STATUS(make(&s, g_kind[i % SHAPES], &d));
		if (!s)
			continue;
		ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
		for (l = 0; l < 2; l++)
		{
			double const e = l ? 0.12 : 0.25;
			double const lo[2] = { lerp(ru, 0.55 - e * f), lerp(rv, 0.45 - e * f) }, hi[2] = { lerp(ru, 0.55 + e * f), lerp(rv, 0.45 + e * f) };
			qaws_scalar p[10];
			for (k = 0; k < 5; k++)
				p[2 * k] = (qaws_scalar)(k == 1 || k == 2 ? hi[0] : lo[0]), p[2 * k + 1] = (qaws_scalar)(k == 2 || k == 3 ? hi[1] : lo[1]);
			/* (each parameter of the copy goes by the same one here: the same box) */
			for (k = 0; k < 5 && nurbs; k++)
			{
				qaws_vec2 q, w;
				q.x = p[2 * k], q.y = p[2 * k + 1];
				TEST_ASSERT_STATUS(qaws_surface_convert_primitive_parameters(&w, s, q, 0));
				p[2 * k] = w.x, p[2 * k + 1] = w.y;
			}
			TEST_ASSERT_STATUS(qaws_curve_create_polyline_2d(&c[l], p, 5, 0));
			pc[l] = c[l], loop[l].curves = &pc[l], loop[l].curve_count = 1, loop[l].is_outer = !l;
			box_sums(s, lo, hi, o, l ? -1 : 1, sums);
		}
		if (nurbs)
			TEST_ASSERT_STATUS(qaws_surface_convert_primitive_to_nurbs(&g, s));
		td.base = nurbs ? g : s, td.loops = loop, td.loop_count = 2;
		TEST_ASSERT_STATUS(qaws_surface_create_trimmed(&t, &td));
		memset(&fd, 0, sizeof fd);
		fd.surface = t;
		TEST_ASSERT_STATUS(qaws_brep_create(&b));
		TEST_ASSERT_STATUS(qaws_brep_add_face(&k, b, NULL, NULL, 0, &fd));
		TEST_ASSERT_STATUS(qaws_brep_compute_surface_area(&area, b));
		vol = qaws_internal_brep_face_volume(b, k, o);
		sprintf(msg, "shape %u%s%s: area %.12g of %.12g, volume %.12g of %.12g", i % SHAPES, nurbs ? ", NURBS" : "", i / SHAPES % 2 ? ", small" : "", (double)area, sums[0], vol, sums[1]);
		TEST_ASSERT(fabs((double)area - sums[0]) <= (QAWS_SCALAR_IS_FLOAT ? 2e-4 : 1e-9) * sums[0]
			&& fabs(vol - sums[1]) <= (QAWS_SCALAR_IS_FLOAT ? 6e-4 : 1e-8) * sums[0], msg);
		qaws_brep_destroy(b);
		qaws_surface_destroy(t), qaws_curve_destroy(c[0]), qaws_curve_destroy(c[1]), qaws_surface_destroy(g), qaws_surface_destroy(s);
	}
}

static void test_refusals(void)
{
	qaws_surface_primitive_desc d;
	qaws_surface* s = NULL;
	qaws_vec2 uv = { 0, 0 };
	unsigned int bad = 0;
	d = shape(1), d.radius = 0;
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(1), d.axis = qaws_v3(0, 0, 0);
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(1), d.x_axis = d.axis;
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(1), d.v_range = range(0, 0);
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(1), d.u_range = range(0, 6.5);
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(1), d.v_range = range(1, NAN);
	bad += qaws_surface_create_cylinder(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(2), d.v_range = range(0, 1.7);
	bad += qaws_surface_create_cone(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(2), d.slope = 0;
	bad += qaws_surface_create_cone(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(3), d.v_range = range(-1, 1.6);
	bad += qaws_surface_create_sphere(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	d = shape(4), d.radius = (qaws_scalar)0.3;
	bad += qaws_surface_create_torus(&s, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	bad += qaws_surface_create_torus(&s, NULL) != QAWS_STATUS_INVALID_ARGUMENT || qaws_surface_create_torus(NULL, &d) != QAWS_STATUS_INVALID_ARGUMENT;
	TEST_ASSERT(!bad && !s, "radii, axes and ranges that make no surface refused");
	/* past its apex a cone is one again; a torus's inner radius may be 0 or its outer part alone taken */
	d = shape(2), d.radius = -1, d.slope = (qaws_scalar)0.5, d.v_range = range(2, 3);
	TEST_ASSERT_STATUS(qaws_surface_create_cone(&s, &d));
	qaws_surface_destroy(s);
	d = shape(4), d.radius = (qaws_scalar)0.3, d.v_range = range(-1.5, 1.5);
	TEST_ASSERT_STATUS(qaws_surface_create_torus(&s, &d));
	qaws_surface_destroy(s);
	d = shape(0);
	d.x_axis = qaws_v3(0, 0, 0);
	TEST_ASSERT_STATUS(qaws_surface_create_plane(&s, &d));
	TEST_ASSERT(qaws_surface_get_u_degree(s) == 1, "a plane is bilinear");
	{
		qaws_surface* n = NULL;
		TEST_ASSERT_STATUS(qaws_surface_convert_primitive_to_nurbs(&n, s));
		TEST_ASSERT(qaws_surface_get_primitive(&d, n) == QAWS_STATUS_UNSUPPORTED_OPERATION && qaws_surface_convert_primitive_to_nurbs(&s, NULL)
			== QAWS_STATUS_INVALID_ARGUMENT && qaws_surface_convert_primitive_parameters(&uv, n, uv, 0) == QAWS_STATUS_UNSUPPORTED_OPERATION,
			"a NURBS surface is no primitive");
		qaws_surface_destroy(n);
	}
	qaws_surface_destroy(s);
}

int test_189_surface_primitives_main(void)
{
	g_pass = 0;
	g_fail = 0;
	diff_seed(189);
	test_values();
	test_closest();
	test_enclose();
	test_offset();
	test_nurbs();
	test_derivatives();
	test_geodesics();
	test_ellipse();
	test_measures();
	test_refusals();
	printf("189_surface_primitives: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail > 0 ? 1 : 0;
}
