/*
 * Test 187: Bezier curves on a surface (qaws_surface_curve_create_bezier)
 *
 *   - a plate: the plane's Bezier curve; a cylinder, controls going round it more than once: the same unrolled;
 *   - a sphere: de Casteljau's construction with great circles, point by point; the controls turned round;
 *   - a torus: the construction made again of qaws_surface_curve_create_geodesic's curves, across the seam too;
 *   - its ends and its speed there; controls in one place; refusals.
 */

#include "test_common.h"
#include "qaws_surface_region.h"
#include "qaws_surface_revolution.h"
#include "qaws_surface_bilinear.h"
#include "qaws_arc.h"
#include "qaws_bezier.h"
#include <math.h>
#include <string.h>

#define SB_PI 3.14159265358979323846
#define SB_F32 (sizeof(qaws_scalar) == 4)

static qaws_vec2 sb_uv(double u, double v)
{
	qaws_vec2 p;
	p.x = (qaws_scalar)u; p.y = (qaws_scalar)v;
	return p;
}

static void sb_at(double* x, qaws_surface const* s, double u, double v)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof(r));
	qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION);
	x[0] = r.position.x; x[1] = r.position.y; x[2] = r.position.z;
}

/* the curve at t of [0, 1]: (u, v) and space */
static void sb_curve(double* uv, double* x, qaws_surface_curve const* c, double t)
{
	qaws_range const g = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(c));
	qaws_vec2 p;
	qaws_vec3 q;
	qaws_surface_curve_evaluate(&p, &q, c, (qaws_scalar)((double)g.min_value + t * ((double)g.max_value - (double)g.min_value)));
	uv[0] = p.x; uv[1] = p.y;
	x[0] = q.x; x[1] = q.y; x[2] = q.z;
}

static void sb_plane(double* out, double const* c, unsigned int n, double t)
{
	double q[16];
	unsigned int i, r;
	memcpy(q, c, sizeof(double) * 2 * n);
	for (r = n; r > 1; r--)
		for (i = 0; i < 2 * (r - 1); i++) q[i] = (1 - t) * q[i] + t * q[i + 2];
	out[0] = q[0]; out[1] = q[1];
}

/* an arc of radius r about (cx, 0), or the line of radius r from 0 to height, turned about z */
static qaws_surface* sb_round(double cx, double r, double a0, double a1, double height, qaws_curve** prof)
{
	qaws_surface_revolution_desc rd;
	qaws_surface* s = NULL;
	if (height > 0)
	{
		qaws_scalar const p[4] = { (qaws_scalar)r, 0, (qaws_scalar)r, (qaws_scalar)height };
		qaws_bezier_desc b;
		memset(&b, 0, sizeof(b));
		b.dimension = QAWS_DIMENSION_2D; b.degree = 1; b.control_points = p; b.control_point_count = 2;
		qaws_curve_create_bezier(prof, &b);
	}
	else
	{
		qaws_arc_segment g;
		qaws_arc_desc ad;
		memset(&g, 0, sizeof(g));
		g.center[0] = (qaws_scalar)cx; g.radius = (qaws_scalar)r; g.angle_start = (qaws_scalar)a0; g.angle_end = (qaws_scalar)a1;
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
		qaws_curve_create_arc(prof, &ad);
	}
	memset(&rd, 0, sizeof(rd));
	rd.profile = *prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	return s;
}

static void test_flat(void)
{
	static double const at[5][2] = { { 0.1, 0.2 }, { 0.3, 0.95 }, { 0.8, 0.9 }, { 0.9, 0.1 }, { 0.4, 0.3 } };
	double const tol = SB_F32 ? 2e-5 : 1e-9;
	qaws_curve* prof = NULL;
	qaws_surface* cy = sb_round(0, 0.7, 0, 0, 2, &prof);
	qaws_surface_bilinear_desc bd;
	qaws_surface* s = NULL;
	qaws_vec2 c[5];
	double w[10];
	unsigned int n, i, k;
	char msg[200];
	/* 2 x 1, so (u, v) is not to scale */
	static qaws_scalar const corners[4][3] = { { 0, 0, 0 }, { 2, 0, 0 }, { 0, 1, 0 }, { 2, 1, 0 } };
	memset(&bd, 0, sizeof(bd));
	for (k = 0; k < 3; k++)
	{
		((qaws_scalar*)&bd.p00)[k] = corners[0][k]; ((qaws_scalar*)&bd.p10)[k] = corners[1][k];
		((qaws_scalar*)&bd.p01)[k] = corners[2][k]; ((qaws_scalar*)&bd.p11)[k] = corners[3][k];
	}
	TEST_ASSERT(qaws_surface_create_bilinear(&s, &bd) == QAWS_STATUS_OK && cy, "surfaces");
	for (k = 0; k < 2; k++)
		for (n = 2; n <= 5; n++)
		{
			qaws_surface_curve* q = NULL;
			double off = 0, uv[2], x[3], p[2];
			qaws_status st;
			for (i = 0; i < n; i++)
			{
				/* (the cylinder: 0.45 of a turn on each time) */
				w[2 * i] = k ? 0.1 + 0.45 * i : at[i][0]; w[2 * i + 1] = at[i][1];
				c[i] = sb_uv(w[2 * i], w[2 * i + 1]);
			}
			st = qaws_surface_curve_create_bezier(&q, k ? cy : s, c, n, 0);
			TEST_ASSERT(st == QAWS_STATUS_OK, "a Bezier curve on a plate or a cylinder");
			if (st != QAWS_STATUS_OK)
				continue;
			for (i = 0; i <= 50; i++)
			{
				sb_curve(uv, x, q, i / 50.0);
				sb_plane(p, w, n, i / 50.0);
				off = fmax(off, hypot(uv[0] - p[0], uv[1] - p[1]));
			}
			sprintf(msg, "%u controls on a %s: %.2g off the plane's curve", n, k ? "cylinder" : "plate", off);
			TEST_ASSERT(off <= (k ? 10 : 1) * tol, msg);
			qaws_surface_curve_destroy(q);
		}
	/* two in one place, and refusals */
	{
		qaws_surface_curve* q = NULL;
		double uv[2], x[3], p[2], off = 0;
		c[0] = c[1] = sb_uv(at[0][0], at[0][1]); c[2] = c[3] = sb_uv(at[3][0], at[3][1]);
		for (i = 0; i < 4; i++) w[2 * i] = at[i < 2 ? 0 : 3][0], w[2 * i + 1] = at[i < 2 ? 0 : 3][1];
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 4, 0) == QAWS_STATUS_OK, "controls in one place two by two");
		for (i = 0; q && i <= 50; i++)
		{
			sb_curve(uv, x, q, i / 50.0);
			sb_plane(p, w, 4, i / 50.0);
			off = fmax(off, hypot(uv[0] - p[0], uv[1] - p[1]));
		}
		sprintf(msg, "controls in one place two by two: %.2g off", off);
		TEST_ASSERT(off <= tol, msg);
		qaws_surface_curve_destroy(q);
		q = NULL;
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 2, 0) == QAWS_STATUS_INVALID_ARGUMENT && !q, "all in one place refused");
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 1, 0) == QAWS_STATUS_INVALID_ARGUMENT && !q, "one control refused");
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 4, -1) == QAWS_STATUS_INVALID_ARGUMENT && !q, "a tolerance below 0 refused");
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, NULL, c, 4, 0) == QAWS_STATUS_INVALID_ARGUMENT && !q, "no surface refused");
		c[2].x = (qaws_scalar)NAN;
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 4, 0) == QAWS_STATUS_INVALID_ARGUMENT && !q, "a NaN control refused");
	}
	qaws_surface_destroy(s);
	qaws_surface_destroy(cy);
	qaws_curve_destroy(prof);
}

/* t of the way along the great circle from a to b, on the sphere of radius r */
static void sb_slerp(double* a, double const* b, double r, double t)
{
	double const d = fmin(1, (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / (r * r)), g = acos(d), s = sin(g);
	int k;
	for (k = 0; k < 3 && s > 1e-12; k++) a[k] = (sin((1 - t) * g) * a[k] + sin(t * g) * b[k]) / s;
}

static void test_sphere(void)
{
	double const R = 1.3, tol = SB_F32 ? 2e-4 : 1e-9;
	qaws_curve* prof = NULL;
	qaws_surface* s = sb_round(0, R, -SB_PI / 2, SB_PI / 2, 0, &prof);
	qaws_range const gv = qaws_surface_get_v_range(s);
	double const v0 = gv.min_value, dv = (double)gv.max_value - v0;
	unsigned int round, i, j, k, r;
	char msg[200];
	for (round = 0; round < 6; round++)
	{
		qaws_vec2 c[5], e[5];
		double w[5][3], off = 0, back = 0, speed = 0;
		unsigned int const n = 3 + round % 3;
		qaws_surface_curve *q = NULL, *z = NULL;
		for (i = 0; i < n; i++)
		{
			/* (u counts turns: some legs go over its seam, u below 0) */
			c[i] = sb_uv((-0.6 + 0.55 * i + 0.2 * sin(3.0 * i + round)) / (2 * SB_PI), v0 + dv * (0.5 + 0.3 * sin(2.1 * i + 1.7 * round)));
			e[n - 1 - i] = c[i];
			sb_at(w[i], s, (double)c[i].x < 0 ? (double)c[i].x + 1 : (double)c[i].x, c[i].y);
		}
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, n, 0) == QAWS_STATUS_OK, "a Bezier curve on a sphere");
		TEST_ASSERT(qaws_surface_curve_create_bezier(&z, s, e, n, 0) == QAWS_STATUS_OK, "its controls turned round");
		for (j = 0; q && z && j <= 40; j++)
		{
			double x[5][3], uv[2], p[3], b[3];
			memcpy(x, w, sizeof(x));
			for (r = n; r > 1; r--)
				for (i = 0; i + 1 < r; i++) sb_slerp(x[i], x[i + 1], R, j / 40.0);
			sb_curve(uv, p, q, j / 40.0);
			sb_curve(uv, b, z, 1 - j / 40.0);
			for (k = 0; k < 3; k++) off = fmax(off, fabs(p[k] - x[0][k])), back = fmax(back, fabs(p[k] - b[k]));
		}
		if (q)
		{
			/* its speed at the start: n - 1 times the first leg */
			double const h = SB_F32 ? 1e-2 : 1e-4;
			double uv[2], a[3], b[3], d = 0, g = 0;
			sb_curve(uv, a, q, 0);
			sb_curve(uv, b, q, h);
			for (k = 0; k < 3; k++) d += (b[k] - a[k]) * (b[k] - a[k]), g += w[0][k] * w[1][k];
			speed = fabs(sqrt(d) / h / ((n - 1) * R * acos(g / (R * R))) - 1);
			TEST_ASSERT(speed < 30 * h, "the speed at its start the degree times the first leg");
		}
		sprintf(msg, "sphere %u, %u controls: %.2g off the great circles' construction, %.2g turned round", round, n, off, back);
		TEST_ASSERT(q && z && off <= tol && back <= 2 * tol, msg);
		qaws_surface_curve_destroy(q);
		qaws_surface_curve_destroy(z);
	}
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

static void test_torus(void)
{
	double const tol = SB_F32 ? 2e-4 : 2e-8;
	qaws_curve* prof = NULL;
	qaws_surface* s = sb_round(2, 0.8, 0, 2 * SB_PI, 0, &prof);
	qaws_range const gv = qaws_surface_get_v_range(s);
	double const v0 = gv.min_value, dv = (double)gv.max_value - v0;
	unsigned int round, i, j, r;
	char msg[200];
	for (round = 0; round < 4; round++)
	{
		qaws_vec2 c[4];
		double off = 0;
		qaws_surface_curve* q = NULL;
		for (i = 0; i < 4; i++) c[i] = sb_uv(-0.1 + 0.09 * i, v0 + dv * (0.9 + 0.12 * i * (round % 2 ? 1 : -1) + 0.07 * sin(4.0 * i + round)));
		TEST_ASSERT(qaws_surface_curve_create_bezier(&q, s, c, 4, 0) == QAWS_STATUS_OK, "a Bezier curve on a torus");
		for (j = 1; q && j < 8; j++)
		{
			double const t = j / 8.0;
			double x[4][2], uv[2], p[3];
			for (i = 0; i < 4; i++) x[i][0] = c[i].x, x[i][1] = c[i].y;
			for (r = 4; r > 1; r--)
				for (i = 0; i + 1 < r; i++)
				{
					qaws_surface_curve* g = NULL;
					double y[3];
					TEST_ASSERT(qaws_surface_curve_create_geodesic(&g, s, sb_uv(x[i][0], x[i][1]), sb_uv(x[i + 1][0], x[i + 1][1]), 0) == QAWS_STATUS_OK, "a geodesic");
					if (g)
						sb_curve(x[i], y, g, t);
					qaws_surface_curve_destroy(g);
				}
			sb_curve(uv, p, q, t);
			off = fmax(off, hypot(uv[0] - x[0][0], uv[1] - x[0][1]));
		}
		sprintf(msg, "torus %u: %.2g off the geodesics' construction", round, off);
		TEST_ASSERT(q && off <= tol, msg);
		qaws_surface_curve_destroy(q);
	}
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

int test_187_surface_bezier_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 187: Bezier curves on a surface\n");
	test_flat();
	test_sphere();
	test_torus();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
