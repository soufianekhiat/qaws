/*
 * Test 87: Offsetting paths of curves (qaws_offset)
 *
 *   - a 10 x 10 square grown by 1 with each join type: miter 144, square
 *     132 + 8 sqrt 2, bevel 142, round 140 + pi; shrunk by 1: 64; by 6: empty
 *   - a square with a hole: the outer grows, the hole shrinks
 *   - a segment of length 10 with each end type: butt 20, square 24, round
 *     20 + pi, joined (round) 20 + pi
 *   - circles: an arc-kind circle stays exact (concentric arcs), a NURBS
 *     circle's offset is fitted within the tolerance
 *   - an open Bezier with round ends: 2 d L + pi d^2
 *   - a thin spike with miter joins stays within the miter limit
 *   - a clockwise group grows like a counter-clockwise one
 *   - the delta callback, constant, gives the plain offset
 *   - an almost straight corner (a few 1e-8 rad, as rounding leaves on a
 *     split edge) shrunk and grown with each join: no degenerate round join
 */

#include "test_common.h"
#include "test_progress.h"
#include <math.h>
#include <string.h>

#define OST_PI 3.14159265358979323846

#if QAWS_SCALAR_IS_FLOAT
#define OST_TOL 2e-3
#else
#define OST_TOL 1e-8
#endif

static double ost_area(qaws_clip_result const* r)
{
	unsigned int i, n = qaws_clip_result_get_path_count(r);
	double sum = 0.0;
	for (i = 0; i < n; i++)
	{
		qaws_path_2d p;
		qaws_scalar a = 0;
		qaws_clip_result_get_path(&p, r, i);
		qaws_path_compute_area_2d(&a, &p);
		sum += a;
	}
	return sum;
}

static qaws_curve* ost_poly(double const* xy, unsigned int n, int closed)
{
	qaws_scalar p[64];
	qaws_curve* c = NULL;
	unsigned int i;
	for (i = 0; i < 2 * n; i++) p[i] = (qaws_scalar)xy[i];
	qaws_curve_create_polyline_2d(&c, p, n, closed);
	return c;
}

static double ost_run(qaws_curve const** cs, unsigned int n, int closed, double delta, qaws_join_type jt, qaws_end_type et,
	unsigned int* out_paths)
{
	qaws_path_2d p[4];
	qaws_clip_result* r = NULL;
	unsigned int i;
	double a = -1e9;
	for (i = 0; i < n; i++) { p[i].curves = &cs[i]; p[i].curve_count = 1; p[i].closed = closed; }
	if (qaws_offset_paths(&r, p, n, (qaws_scalar)delta, jt, et) == QAWS_STATUS_OK)
	{
		a = ost_area(r);
		if (out_paths) *out_paths = qaws_clip_result_get_path_count(r);
	}
	qaws_clip_result_destroy(r);
	return a;
}

static void test_square(void)
{
	static double const sq[8] = { 0, 0, 10, 0, 10, 10, 0, 10 };
	qaws_curve* c = ost_poly(sq, 4, 1);
	qaws_curve const* cc = c;
	double am = ost_run(&cc, 1, 1, 1, QAWS_JOIN_MITER, QAWS_END_POLYGON, NULL);
	double as = ost_run(&cc, 1, 1, 1, QAWS_JOIN_SQUARE, QAWS_END_POLYGON, NULL);
	double ab = ost_run(&cc, 1, 1, 1, QAWS_JOIN_BEVEL, QAWS_END_POLYGON, NULL);
	double ar = ost_run(&cc, 1, 1, 1, QAWS_JOIN_ROUND, QAWS_END_POLYGON, NULL);
	double ai = ost_run(&cc, 1, 1, -1, QAWS_JOIN_ROUND, QAWS_END_POLYGON, NULL);
	unsigned int ne = 9;
	double az = ost_run(&cc, 1, 1, -6, QAWS_JOIN_MITER, QAWS_END_POLYGON, &ne);
	char msg[300];
	sprintf(msg, "square grown by 1: miter 144 (%.10g), square 132 + 8 sqrt 2 (%.10g), bevel 142 (%.10g), round 140 + pi (%.10g)", am, as, ab, ar);
	TEST_ASSERT(fabs(am - 144) < OST_TOL * 100 && fabs(as - (132 + 8 * sqrt(2.0))) < OST_TOL * 100 && fabs(ab - 142) < OST_TOL * 100 &&
		fabs(ar - (140 + OST_PI)) < OST_TOL * 100, msg);
	sprintf(msg, "square shrunk by 1: 64 (%.10g); by 6: nothing (%u paths, area %.3g)", ai, ne, az);
	TEST_ASSERT(fabs(ai - 64) < OST_TOL * 100 && ne == 0 && az == 0, msg);
	qaws_curve_destroy(c);
}

static void test_hole_and_orientation(void)
{
	static double const o[8] = { 0, 0, 10, 0, 10, 10, 0, 10 }, h[8] = { 3, 3, 3, 7, 7, 7, 7, 3 };
	static double const cw[8] = { 0, 0, 0, 10, 10, 10, 10, 0 };
	qaws_curve *co = ost_poly(o, 4, 1), *ch = ost_poly(h, 4, 1), *ccw = ost_poly(cw, 4, 1);
	qaws_curve const* cs[2];
	unsigned int np = 0;
	double a, b;
	char msg[256];
	cs[0] = co; cs[1] = ch;
	a = ost_run(cs, 2, 1, 1, QAWS_JOIN_MITER, QAWS_END_POLYGON, &np);
	sprintf(msg, "square with a hole grown by 1 (miter): 144 - 4 (%.10g), 2 paths (%u)", a, np);
	TEST_ASSERT(fabs(a - 140) < OST_TOL * 100 && np == 2, msg);
	cs[0] = ccw;
	b = ost_run(cs, 1, 1, 1, QAWS_JOIN_MITER, QAWS_END_POLYGON, NULL);
	sprintf(msg, "a clockwise square grows too, keeping its orientation (area %.10g)", b);
	TEST_ASSERT(fabs(b + 144) < OST_TOL * 100, msg);
	qaws_curve_destroy(co); qaws_curve_destroy(ch); qaws_curve_destroy(ccw);
}

static void test_open(void)
{
	static double const seg[4] = { 0, 0, 10, 0 };
	qaws_curve* c = ost_poly(seg, 2, 0);
	qaws_curve const* cc = c;
	double ab = ost_run(&cc, 1, 0, 1, QAWS_JOIN_ROUND, QAWS_END_BUTT, NULL);
	double as = ost_run(&cc, 1, 0, 1, QAWS_JOIN_ROUND, QAWS_END_SQUARE, NULL);
	double ar = ost_run(&cc, 1, 0, 1, QAWS_JOIN_ROUND, QAWS_END_ROUND, NULL);
	double aj = ost_run(&cc, 1, 0, 1, QAWS_JOIN_ROUND, QAWS_END_JOINED, NULL);
	char msg[300];
	sprintf(msg, "segment of length 10, delta 1: butt 20 (%.10g), square 24 (%.10g), round 20 + pi (%.10g), joined round 20 + pi (%.10g)",
		ab, as, ar, aj);
	TEST_ASSERT(fabs(ab - 20) < OST_TOL * 100 && fabs(as - 24) < OST_TOL * 100 && fabs(ar - (20 + OST_PI)) < OST_TOL * 100 &&
		fabs(aj - (20 + OST_PI)) < OST_TOL * 100, msg);
	qaws_curve_destroy(c);
}

static void test_curves(void)
{
	char msg[300];
	/* an arc-kind circle of radius 5: concentric arcs, exact */
	{
		qaws_arc_segment s[2];
		qaws_arc_desc ad;
		qaws_curve* c = NULL;
		qaws_curve const* cc;
		double a;
		memset(s, 0, sizeof(s));
		s[0].radius = 5; s[0].angle_start = 0; s[0].angle_end = (qaws_scalar)OST_PI;
		s[1].radius = 5; s[1].angle_start = (qaws_scalar)OST_PI; s[1].angle_end = (qaws_scalar)(2 * OST_PI);
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segments = s; ad.segment_count = 2;
		qaws_curve_create_arc(&c, &ad);
		cc = c;
		a = ost_run(&cc, 1, 1, 1, QAWS_JOIN_ROUND, QAWS_END_POLYGON, NULL);
		sprintf(msg, "arc circle r 5 grown by 1: 36 pi (%.12g vs %.12g)", a, 36 * OST_PI);
		TEST_ASSERT(fabs(a - 36 * OST_PI) < OST_TOL * 100, msg);
		qaws_curve_destroy(c);
	}
	/* a NURBS circle: fitted offset */
	{
		qaws_curve* c = NULL;
		qaws_curve const* cc;
		double a, b;
		qaws_curve_create_ellipse_2d(&c, 0, 0, 5, 5, 0);
		cc = c;
		a = ost_run(&cc, 1, 1, 1, QAWS_JOIN_ROUND, QAWS_END_POLYGON, NULL);
		b = ost_run(&cc, 1, 1, -2, QAWS_JOIN_ROUND, QAWS_END_POLYGON, NULL);
		sprintf(msg, "NURBS circle r 5: grown by 1 36 pi (%.10g), shrunk by 2 9 pi (%.10g), within the fit tolerance", a, b);
		TEST_ASSERT(fabs(a - 36 * OST_PI) < 1e-4 && fabs(b - 9 * OST_PI) < 1e-4, msg);
		qaws_curve_destroy(c);
	}
	/* an open gentle Bezier with round ends: 2 d L + pi d^2 */
	{
		static double const cp[8] = { 0, 0, 4, 3, 8, -3, 12, 0 };
		qaws_scalar p[8];
		qaws_bezier_desc d;
		qaws_curve* c = NULL;
		qaws_curve const* cc;
		qaws_path_2d path;
		qaws_scalar L = 0;
		double a, want;
		unsigned int i;
		for (i = 0; i < 8; i++) p[i] = (qaws_scalar)cp[i];
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.degree = 3; d.control_points = p; d.control_point_count = 4;
		qaws_curve_create_bezier(&c, &d);
		cc = c;
		path.curves = &cc; path.curve_count = 1; path.closed = 0;
		qaws_path_compute_length_2d(&L, &path);
		{
			/* the reference length by a dense chord sum, against the path length
			   (agreeing to 1e-9) */
			double acc = 0.0, px = 0, py = 0;
			unsigned int k;
			for (k = 0; k <= 200000; k++)
			{
				qaws_eval_result_2d ev;
				qaws_curve_evaluate_2d(&ev, c, (qaws_scalar)(k / 200000.0), QAWS_EVAL_FLAG_POSITION);
				if (k) acc += hypot(ev.position.x - px, ev.position.y - py);
				px = ev.position.x; py = ev.position.y;
			}
			sprintf(msg, "path length by Gauss-Legendre against a dense chord sum (%.12g vs %.12g)", (double)L, acc);
			TEST_ASSERT(fabs(L - acc) < 1e-8 * acc + (double)OST_TOL, msg);
			L = (qaws_scalar)acc;
		}
		a = ost_run(&cc, 1, 0, 0.5, QAWS_JOIN_ROUND, QAWS_END_ROUND, NULL);
		want = 2 * 0.5 * L + OST_PI * 0.25;
		sprintf(msg, "open Bezier, round ends, delta 0.5: 2 d L + pi d^2 (%.10g vs %.10g)", a, want);
		TEST_ASSERT(fabs(a - want) < 1e-5 * want, msg);
		qaws_curve_destroy(c);
	}
}

static qaws_scalar ost_const(void* user, unsigned int group, unsigned int path, qaws_vec2 point, qaws_vec2 normal)
{
	(void)user; (void)group; (void)path; (void)point; (void)normal;
	return 1;
}

static void test_miter_and_callback(void)
{
	/* a thin isosceles triangle (apex angle about 11 degrees) */
	static double const tri[6] = { 0, 0, 10, 0, 5, 50 };
	qaws_curve* c = ost_poly(tri, 3, 1);
	qaws_curve const* cc = c;
	qaws_path_2d p;
	qaws_offset_group g;
	qaws_offset_desc d;
	qaws_clip_result* r = NULL;
	qaws_vec2 lo, hi;
	double am, ac, ap;
	char msg[256];
	unsigned int n = 0;
	p.curves = &cc; p.curve_count = 1; p.closed = 1;
	memset(&d, 0, sizeof(d));
	g.paths = &p; g.path_count = 1; g.join_type = QAWS_JOIN_MITER; g.end_type = QAWS_END_POLYGON;
	d.groups = &g; d.group_count = 1; d.delta = 1; d.miter_limit = 2;
	qaws_offset_execute(&r, &d);
	lo.y = hi.y = 0;
	if (r && qaws_clip_result_get_path_count(r) == 1)
	{
		qaws_path_2d o;
		qaws_clip_result_get_path(&o, r, 0);
		qaws_path_compute_bounds_2d(&lo, &hi, &o);
		n = 1;
	}
	am = r ? ost_area(r) : 0;
	qaws_clip_result_destroy(r);
	sprintf(msg, "thin triangle, miter limit 2: the apex squared off within 2 deltas (top %.6g <= 52), one path (%u)", (double)hi.y, n);
	TEST_ASSERT(n == 1 && hi.y <= 52 + 1e-9 && hi.y > 50.9, msg);
	/* constant callback = plain delta */
	r = NULL;
	d.delta_fn = ost_const;
	qaws_offset_execute(&r, &d);
	ac = r ? ost_area(r) : 0;
	qaws_clip_result_destroy(r);
	ap = ost_run(&cc, 1, 1, 1, QAWS_JOIN_MITER, QAWS_END_POLYGON, NULL);
	sprintf(msg, "a constant delta callback gives the plain offset (%.10g vs %.10g, miter run %.10g)", ac, ap, am);
	TEST_ASSERT(fabs(ac - ap) < OST_TOL * 100 && fabs(am - ap) < OST_TOL * 100, msg);
	qaws_curve_destroy(c);
}

/* a user's case: an almost straight corner, as rounding leaves on a straight
   edge split in two, bends by a few 1e-8 rad. Its round join's sweep is
   below the scalars' step at its angle, so the arc's two angles are one
   value (in float): the join is skipped, not an error. Their polygon (a
   reflex corner, shrunk), and a convex corner found the same way (grown). */
static void test_near_straight(void)
{
	double xy[8] = { 0.209918812, -5.63191128, 0.25, -5.62916517, 0.290081203, -5.62641907, 0.25, -5.4 };
	static qaws_join_type const joins[3] = { QAWS_JOIN_ROUND, QAWS_JOIN_MITER, QAWS_JOIN_SQUARE };
	static char const* const names[3] = { "round", "miter", "square" };
	unsigned int c, j, k;
	char msg[240];
	for (c = 0; c < 2; c++)
	{
		double delta = c ? 0.02 : -0.02, turn = 0;
		if (c)
		{
			/* a corner on the bottom edge bending left by under 3e-8 rad: a
			   point of the edge's line, rounded to the scalars */
			double ax = (qaws_scalar)xy[0], ay = (qaws_scalar)xy[1], bx = (qaws_scalar)xy[4], by = (qaws_scalar)xy[5];
			for (k = 0; k < 100000; k++)
			{
				double t = 0.3 + 0.4 * k / 100000.0;
				double mx = (qaws_scalar)(ax + t * (bx - ax)), my = (qaws_scalar)(ay + t * (by - ay));
				double ux = mx - ax, uy = my - ay, vx = bx - mx, vy = by - my;
				turn = (ux * vy - uy * vx) / (sqrt(ux * ux + uy * uy) * sqrt(vx * vx + vy * vy));
				if (turn > 0 && turn < 3e-8)
				{
					xy[2] = mx; xy[3] = my;
					break;
				}
			}
		}
		for (j = 0; j < 3; j++)
		{
			qaws_curve* p = ost_poly(xy, 4, 1);
			qaws_curve const* pv = p;
			qaws_path_2d path;
			qaws_clip_result* r = NULL;
			qaws_status s;
			path.curves = &pv; path.curve_count = 1; path.closed = 1;
			s = qaws_offset_paths(&r, &path, 1, (qaws_scalar)delta, joins[j], QAWS_END_POLYGON);
			sprintf(msg, "an almost straight %s corner %s by 0.02, %s joins: status %d, %u loops (its turn %.3g rad)",
				c ? "convex" : "reflex", c ? "grown" : "shrunk", names[j], (int)s, r ? qaws_clip_result_get_path_count(r) : 0, turn);
			TEST_ASSERT(s == QAWS_STATUS_OK && r && qaws_clip_result_get_path_count(r) == 1, msg);
			qaws_clip_result_destroy(r);
			qaws_curve_destroy(p);
		}
	}
}

/* progress (qaws_progress): 40 squares in a row grown by 1.5 (round joins, merging) report their stages in order and
   make the same area as without; cancelled at the first poll, a quarter, half and the last of their polls:
   QAWS_STATUS_CANCELLED and no result */
/* a square whose top side carries straight quadratics that stop or turn back: a control point on an end, a spike out and
   back (its ends one point). Their curvature is rounding over a speed that
   vanishes: the fit took 140000 curves for one of them. Turned by several angles, so that straight holds to rounding. */
static void test_straight_folds(void)
{
	double const pi = 3.14159265358979323846, d = 0.02;
	unsigned int k, i, j, curves = 0;
	double worst = 0;
	char msg[256];
	for (k = 0; k < 24; k++)
	{
		/* (0,0) (1,0) (1,1), then the top from (1,1) to (0,1): a stop at 0.7 and at 0.25, a spike of 0.1 up from (0.5, 1) */
		double const top[5][6] = { { 1, 1, 0.7, 1, 0.7, 1 }, { 0.7, 1, 0.6, 1, 0.5, 1 }, { 0.5, 1, 0.5, 1.2, 0.5, 1 },
			{ 0.5, 1, 0.25, 1, 0.25, 1 }, { 0.25, 1, 0.1, 1, 0, 1 } };
		double const side[3][4] = { { 0, 0, 1, 0 }, { 1, 0, 1, 1 }, { 0, 1, 0, 0 } };
		double a = k * pi / 12, c = cos(a), s = sin(a), want;
		qaws_curve* cv[8];
		qaws_path_2d p;
		qaws_clip_result* r = NULL;
		for (i = 0; i < 8; i++)
		{
			int line = i < 2 || i == 7;
			double const* q = line ? side[i == 7 ? 2 : i] : top[i - 2];
			qaws_scalar cp[6];
			qaws_bezier_desc bd;
			for (j = 0; j < (line ? 2u : 3u); j++)
			{
				cp[2 * j] = (qaws_scalar)(c * q[2 * j] - s * q[2 * j + 1]);
				cp[2 * j + 1] = (qaws_scalar)(s * q[2 * j] + c * q[2 * j + 1]);
			}
			memset(&bd, 0, sizeof bd);
			bd.dimension = QAWS_DIMENSION_2D, bd.degree = line ? 1 : 2, bd.control_points = cp, bd.control_point_count = line ? 2 : 3;
			qaws_curve_create_bezier(&cv[i], &bd);
		}
		p.curves = (qaws_curve const* const*)cv, p.curve_count = 8, p.closed = 1;
		/* the square grown, its corners rounded; the spike a capsule of half width d standing on it */
		want = 1 + 4 * d + pi * d * d + 2 * d * (0.1 - d) + pi * d * d / 2;
		if (qaws_offset_paths(&r, &p, 1, (qaws_scalar)d, QAWS_JOIN_ROUND, QAWS_END_POLYGON) != QAWS_STATUS_OK)
			worst = 1;
		else
		{
			worst = fmax(worst, fabs(ost_area(r) - want));
			for (i = 0, j = 0; i < qaws_clip_result_get_path_count(r); i++)
			{
				qaws_path_2d q;
				qaws_clip_result_get_path(&q, r, i), j += q.curve_count;
			}
			if (j > curves) curves = j;
		}
		qaws_clip_result_destroy(r);
		for (i = 0; i < 8; i++) qaws_curve_destroy(cv[i]);
	}
	sprintf(msg, "straight sides that stop and turn back, 24 turns: area off by %.2e at most, %u curves at most", worst, curves);
	printf("  %s\n", msg);
	TEST_ASSERT(worst < (sizeof(qaws_scalar) == 4 ? 2e-4 : 1e-7) && curves < 60, msg);
}

static void test_progress(void)
{
	qaws_curve* c[40];
	qaws_curve const* cv[40];
	qaws_path_2d paths[40];
	qaws_offset_group g;
	qaws_offset_desc d;
	qaws_clip_result *r = NULL, *rp = NULL;
	tp_log log;
	qaws_status st, sp;
	unsigned int i, k, cancelled = 0, polls;
	double a = 0, ap = 0;
	int at[4];
	char msg[300];
	for (i = 0; i < 40; i++)
	{
		double sq[8] = { 12.0 * i, 0, 12.0 * i + 10, 0, 12.0 * i + 10, 10, 12.0 * i, 10 };
		c[i] = ost_poly(sq, 4, 1);
		cv[i] = c[i];
		paths[i].curves = &cv[i]; paths[i].curve_count = 1; paths[i].closed = 1;
	}
	g.paths = paths; g.path_count = 40; g.join_type = QAWS_JOIN_ROUND; g.end_type = QAWS_END_POLYGON;
	memset(&d, 0, sizeof d);
	d.groups = &g;
	d.group_count = 1;
	d.delta = (qaws_scalar)1.5;
	sp = qaws_offset_execute(&rp, &d);
	tp_attach(&d.progress, &log, 0);
	st = qaws_offset_execute(&r, &d);
	if (r) a = ost_area(r);
	if (rp) ap = ost_area(rp);
	polls = (unsigned int)log.polls;
	sprintf(msg, "offset progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; area %.10g (%.10g without; %s, %s)",
		log.reports, log.bad, log.open, log.stage, polls, a, ap, qaws_status_to_string(st), qaws_status_to_string(sp));
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && sp == QAWS_STATUS_OK && a == ap && log.bad == 0 && !log.open && log.stage >= 1 && polls >= 40, msg);
	qaws_clip_result_destroy(r);
	qaws_clip_result_destroy(rp);
	at[0] = 1; at[1] = (int)polls / 4; at[2] = (int)polls / 2; at[3] = (int)polls;
	for (k = 0; k < 4; k++)
	{
		r = NULL;
		tp_attach(&d.progress, &log, at[k]);
		st = qaws_offset_execute(&r, &d);
		cancelled += st == QAWS_STATUS_CANCELLED && !r;
		qaws_clip_result_destroy(r);
	}
	sprintf(msg, "offset cancelled at polls 1, %d, %d, %d of %u: %u of 4 with no result", at[1], at[2], at[3], polls, cancelled);
	printf("  %s\n", msg);
	TEST_ASSERT(cancelled == 4, msg);
	for (i = 0; i < 40; i++) qaws_curve_destroy(c[i]);
}

int test_87_offset_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 87: Offsetting paths of curves\n");
	test_square();
	test_hole_and_orientation();
	test_open();
	test_curves();
	test_miter_and_callback();
	test_near_straight();
	test_straight_folds();
	test_progress();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
