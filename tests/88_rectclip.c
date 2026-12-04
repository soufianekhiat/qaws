/*
 * Test 88: Rectangle clipping and Minkowski sums
 *
 *   - a polygon and a circle clipped to a rectangle (areas in closed form),
 *     paths clipped on their own (two overlapping squares stay two)
 *   - an open zig-zag clipped to a rectangle: the pieces inside
 *   - int64: the same rectangles exactly
 *   - Minkowski: a square swept along a square path (band area 12^2 - 8^2),
 *     an open segment (a stadium of squares), sum and difference, int64
 */

#include "test_common.h"
#include "test_progress.h"
#include <stdint.h>
#include <math.h>
#include <string.h>

static double rct_area(qaws_clip_result const* r)
{
	unsigned int i, n = qaws_clip_result_get_path_count(r);
	double s = 0.0;
	for (i = 0; i < n; i++)
	{
		qaws_path_2d p;
		qaws_scalar a = 0;
		qaws_clip_result_get_path(&p, r, i);
		qaws_path_compute_area_2d(&a, &p);
		s += a;
	}
	return s;
}

static double rct_area64(qaws_clip_int_result const* r)
{
	unsigned int i, n = qaws_clip_int_result_get_path_count(r);
	double s = 0.0;
	for (i = 0; i < n; i++)
	{
		int64_t const* p;
		unsigned int m;
		qaws_clip_int_result_get_path(&p, &m, r, i);
		s += 0.5 * qaws_path_int_area2(p, m);
	}
	return s;
}

static void test_rect(void)
{
	qaws_scalar const rect[4] = { 0, 0, 10, 5 };
	qaws_scalar sa[8] = { -5, -5, 5, -5, 5, 5, -5, 5 }, sb[8] = { 2, 2, 8, 2, 8, 8, 2, 8 };
	qaws_curve *a = NULL, *b = NULL, *circle = NULL;
	qaws_curve const* cs[3];
	qaws_path_2d p[3];
	qaws_clip_result* r = NULL;
	char msg[256];
	unsigned int i;
	qaws_curve_create_polyline_2d(&a, sa, 4, 1);
	qaws_curve_create_polyline_2d(&b, sb, 4, 1);
	qaws_curve_create_ellipse_2d(&circle, 10, 5, 2, 2, 0);
	cs[0] = a; cs[1] = b; cs[2] = circle;
	for (i = 0; i < 3; i++) { p[i].curves = &cs[i]; p[i].curve_count = 1; p[i].closed = 1; }
	qaws_rect_clip_2d(&r, rect, p, 3, NULL);
	/* a: [0,5]x[0,5] = 25; b: [2,8]x[2,5] = 18; circle at the corner: a quarter, pi */
	sprintf(msg, "rect clip: 3 paths on their own (%u), areas 25 + 18 + pi (%.12g)", r ? qaws_clip_result_get_path_count(r) : 0, r ? rct_area(r) : 0);
	TEST_ASSERT(r && qaws_clip_result_get_path_count(r) == 3 && fabs(rct_area(r) - (43 + 3.14159265358979323846)) < 1e-6, msg);
	qaws_clip_result_destroy(r);
	{
		qaws_scalar z[12] = { -2, 1, 3, 4, 6, 1, 9, 4, 12, 1, 14, 3 };
		qaws_curve* zz = NULL;
		qaws_curve const* zc;
		qaws_path_2d zp;
		unsigned int n;
		qaws_curve_create_polyline_2d(&zz, z, 6, 0);
		zc = zz;
		zp.curves = &zc; zp.curve_count = 1; zp.closed = 0;
		r = NULL;
		qaws_rect_clip_lines_2d(&r, rect, &zp, 1, NULL);
		n = r ? qaws_clip_result_get_open_path_count(r) : 0;
		sprintf(msg, "rect clip lines: a zig-zag leaves one piece inside (%u)", n);
		TEST_ASSERT(n == 1, msg);
		qaws_clip_result_destroy(r);
		qaws_curve_destroy(zz);
	}
	{
		int64_t const r64[4] = { 0, 0, 10, 5 };
		int64_t pa[8] = { -5, -5, 5, -5, 5, 5, -5, 5 }, pb[8] = { 2, 2, 8, 2, 8, 8, 2, 8 };
		qaws_path_int q[2];
		qaws_clip_int_result* x = NULL;
		q[0].points = pa; q[0].point_count = 4;
		q[1].points = pb; q[1].point_count = 4;
		qaws_rect_clip_int(&x, r64, q, 2, NULL);
		sprintf(msg, "int64 rect clip: 2 paths, area 43 (%u, %g)", x ? qaws_clip_int_result_get_path_count(x) : 0, x ? rct_area64(x) : 0);
		TEST_ASSERT(x && qaws_clip_int_result_get_path_count(x) == 2 && rct_area64(x) == 43, msg);
		qaws_clip_int_result_destroy(x);
	}
	qaws_curve_destroy(a); qaws_curve_destroy(b); qaws_curve_destroy(circle);
}

static void test_minkowski(void)
{
	qaws_scalar pat[8] = { -1, -1, 1, -1, 1, 1, -1, 1 }, sq[8] = { 0, 0, 10, 0, 10, 10, 0, 10 }, seg[4] = { 0, 0, 10, 0 };
	qaws_clip_result* r = NULL;
	char msg[256];
	qaws_minkowski_sum_2d(&r, pat, sq, 4, 4, 1, NULL);
	sprintf(msg, "Minkowski sum of a square along a square path: the band 144 - 64 (%.12g), 2 paths (%u)",
		r ? rct_area(r) : 0, r ? qaws_clip_result_get_path_count(r) : 0);
	TEST_ASSERT(r && fabs(rct_area(r) - 80) < 1e-9 && qaws_clip_result_get_path_count(r) == 2, msg);
	qaws_clip_result_destroy(r);
	r = NULL;
	qaws_minkowski_sum_2d(&r, pat, seg, 4, 2, 0, NULL);
	sprintf(msg, "Minkowski sum of a square along a segment: 12 x 2 (%.12g)", r ? rct_area(r) : 0);
	TEST_ASSERT(r && fabs(rct_area(r) - 24) < 1e-9, msg);
	qaws_clip_result_destroy(r);
	{
		/* a triangle pattern: sum and difference are point reflections of each other */
		qaws_scalar tri[6] = { 0, 0, 2, 0, 0, 1 };
		qaws_clip_result *s1 = NULL, *s2 = NULL;
		qaws_minkowski_sum_2d(&s1, tri, seg, 3, 2, 0, NULL);
		qaws_minkowski_diff_2d(&s2, tri, seg, 3, 2, 0, NULL);
		sprintf(msg, "Minkowski sum and difference of a triangle along a segment: equal areas (%.12g, %.12g)",
			s1 ? rct_area(s1) : 0, s2 ? rct_area(s2) : 0);
		TEST_ASSERT(s1 && s2 && fabs(rct_area(s1) - rct_area(s2)) < 1e-9 && rct_area(s1) > 0, msg);
		qaws_clip_result_destroy(s1);
		qaws_clip_result_destroy(s2);
	}
	{
		int64_t p64[8] = { -1, -1, 1, -1, 1, 1, -1, 1 }, s64[8] = { 0, 0, 10, 0, 10, 10, 0, 10 };
		qaws_clip_int_result* x = NULL;
		qaws_minkowski_sum_int(&x, p64, s64, 4, 4, 1, NULL);
		sprintf(msg, "int64 Minkowski band: area 80 exactly (%g)", x ? rct_area64(x) : 0);
		TEST_ASSERT(x && rct_area64(x) == 80, msg);
		qaws_clip_int_result_destroy(x);
	}
	{
		/* paths of many edges: the quads unioned run by run and merged give the same sweeps.
		   A closed square path of side 100 walked in unit steps: the band 102^2 - 98^2; an open
		   path of 1000 unit steps: a 1002 x 2 rectangle. */
		unsigned int n = 400, m = 1001, i;
		qaws_scalar* ring = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 2 * n);
		qaws_scalar* line = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 2 * m);
		int64_t* ring64 = (int64_t*)malloc(sizeof(int64_t) * 2 * n);
		int64_t p64[8] = { -1, -1, 1, -1, 1, 1, -1, 1 };
		qaws_clip_int_result* x = NULL;
		for (i = 0; i < n; i++)
		{
			unsigned int side = i / 100, f = i % 100;
			int64_t X = side == 0 ? f : (side == 1 ? 100 : (side == 2 ? 100 - f : 0));
			int64_t Y = side == 0 ? 0 : (side == 1 ? f : (side == 2 ? 100 : 100 - f));
			ring64[2 * i] = X; ring64[2 * i + 1] = Y;
			ring[2 * i] = (qaws_scalar)X; ring[2 * i + 1] = (qaws_scalar)Y;
		}
		for (i = 0; i < m; i++)
		{
			line[2 * i] = (qaws_scalar)i;
			line[2 * i + 1] = 0;
		}
		r = NULL;
		qaws_minkowski_sum_2d(&r, pat, ring, 4, n, 1, NULL);
		sprintf(msg, "Minkowski sum along a closed path of 400 edges: the band 800 (%.12g), 2 paths (%u)",
			r ? rct_area(r) : 0, r ? qaws_clip_result_get_path_count(r) : 0);
		TEST_ASSERT(r && fabs(rct_area(r) - 800) < 1e-7 && qaws_clip_result_get_path_count(r) == 2, msg);
		qaws_clip_result_destroy(r);
		r = NULL;
		qaws_minkowski_diff_2d(&r, pat, line, 4, m, 0, NULL);
		sprintf(msg, "Minkowski difference along an open path of 1000 edges: 1002 x 2 (%.12g), 1 path (%u)",
			r ? rct_area(r) : 0, r ? qaws_clip_result_get_path_count(r) : 0);
		TEST_ASSERT(r && fabs(rct_area(r) - 2004) < 1e-7 && qaws_clip_result_get_path_count(r) == 1, msg);
		qaws_clip_result_destroy(r);
		qaws_minkowski_sum_int(&x, p64, ring64, 4, n, 1, NULL);
		sprintf(msg, "int64 Minkowski band along 400 edges: area 800 exactly (%g)", x ? rct_area64(x) : 0);
		TEST_ASSERT(x && rct_area64(x) == 800, msg);
		qaws_clip_int_result_destroy(x);
		free(ring); free(line); free(ring64);
	}
}

/* the calls with progress: the rectangle clips of 8 circles and the Minkowski sums along a ring of 400 edges
   (4 runs, 3 merges), float and int64 */
typedef struct rc_pg
{
	unsigned int what;
	qaws_path_2d const* paths;
	qaws_path_int const* paths64;
	qaws_scalar const* ring;
	int64_t const* ring64;
} rc_pg;

static qaws_status rc_pg_run(void* u, qaws_progress const* p)
{
	rc_pg const* c = (rc_pg const*)u;
	qaws_scalar const rect[4] = { -1, -1, 1, 1 }, pat[8] = { -1, -1, 1, -1, 1, 1, -1, 1 };
	int64_t const rect64[4] = { -1000, -1000, 1000, 1000 }, pat64[8] = { -1, -1, 1, -1, 1, 1, -1, 1 };
	qaws_clip_result* r = NULL;
	qaws_clip_int_result* x = NULL;
	qaws_status st;
	if (c->what == 0)
		st = qaws_rect_clip_2d(&r, rect, c->paths, 8, p);
	else if (c->what == 1)
		st = qaws_rect_clip_int(&x, rect64, c->paths64, 8, p);
	else if (c->what == 2)
		st = qaws_minkowski_sum_2d(&r, pat, c->ring, 4, 400, 1, p);
	else
		st = qaws_minkowski_sum_int(&x, pat64, c->ring64, 4, 400, 1, p);
	st = st == QAWS_STATUS_CANCELLED && (r || x) ? QAWS_STATUS_INTERNAL_ERROR : st;
	qaws_clip_result_destroy(r);
	qaws_clip_int_result_destroy(x);
	return st;
}

static void test_progress(void)
{
	static char const* const names[4] = { "rectangle clip", "int64 rectangle clip", "Minkowski sum", "int64 Minkowski sum" };
	unsigned int n = 2000, i, k;
	qaws_scalar* pts = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 2 * n);
	int64_t* pts64 = (int64_t*)malloc(sizeof(int64_t) * 2 * n * 8);
	qaws_scalar* ring = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 2 * 400);
	int64_t* ring64 = (int64_t*)malloc(sizeof(int64_t) * 2 * 400);
	qaws_curve* cs[8];
	qaws_curve const* cv[8];
	qaws_path_2d paths[8];
	qaws_path_int paths64[8];
	rc_pg c;
	char msg[512];
	for (k = 0; k < 8; k++)
	{
		for (i = 0; i < n; i++)
		{
			double a = 6.283185307179586 * i / n, cx = 0.25 * (double)k - 0.9;
			pts[2 * i] = (qaws_scalar)(cx + 0.5 * cos(a));
			pts[2 * i + 1] = (qaws_scalar)(0.5 * sin(a));
			pts64[2 * (n * k + i)] = (int64_t)floor(1000 * (cx + 0.5 * cos(a)));
			pts64[2 * (n * k + i) + 1] = (int64_t)floor(500 * sin(a));
		}
		cs[k] = NULL;
		qaws_curve_create_polyline_2d(&cs[k], pts, n, 1);
		cv[k] = cs[k];
		paths[k].curves = &cv[k];
		paths[k].curve_count = 1;
		paths[k].closed = 1;
		paths64[k].points = pts64 + 2 * n * k;
		paths64[k].point_count = n;
	}
	for (i = 0; i < 400; i++)
	{
		unsigned int side = i / 100, f = i % 100;
		int64_t X = side == 0 ? f : (side == 1 ? 100 : (side == 2 ? 100 - f : 0));
		int64_t Y = side == 0 ? 0 : (side == 1 ? f : (side == 2 ? 100 : 100 - f));
		ring64[2 * i] = X; ring64[2 * i + 1] = Y;
		ring[2 * i] = (qaws_scalar)X; ring[2 * i + 1] = (qaws_scalar)Y;
	}
	c.paths = paths;
	c.paths64 = paths64;
	c.ring = ring;
	c.ring64 = ring64;
	for (k = 0; k < 4; k++)
	{
		tp_sweep_result r;
		c.what = k;
		tp_sweep(&r, rc_pg_run, &c);
		sprintf(msg, "%s with progress: %u reports, %u out of order, last stage open %d, last stage %u, %d polls; cancelled at fractions "
			"of them: %d of 4 (%s)", names[k], r.reports, r.bad, r.open, r.stage, r.polls, r.cancelled, qaws_status_to_string(r.status));
		printf("  %s\n", msg);
		TEST_ASSERT(r.status == QAWS_STATUS_OK && r.reports >= 2 && !r.bad && !r.open && r.stage == (k < 2 ? 0u : 1u) && r.polls >= 3 &&
			r.cancelled == 4, msg);
	}
	for (k = 0; k < 8; k++)
		qaws_curve_destroy(cs[k]);
	free(pts); free(pts64); free(ring); free(ring64);
}

int test_88_rectclip_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 88: Rectangle clipping and Minkowski sums\n");
	test_rect();
	test_minkowski();
	test_progress();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
