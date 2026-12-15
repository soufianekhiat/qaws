/*
 * Test 83: 2D paths and regions
 *
 *   - area: polygons (both orientations), ellipses, a circle as two arcs, a
 *     Bezier closed by a line, and closed curves of other kinds against the
 *     shoelace area of a dense sampling
 *   - bounds: a circle (exact), a Bezier against dense sampling
 *   - point location: inside / outside / on for a circle, a square with a
 *     hole under every fill rule, points just off a boundary, winding 2
 *   - transforms: arcs under similarities stay arcs, under a shear become
 *     NURBS, every point mapped
 *   - polylines: duplicates, collinear points and spikes, SimplifyPath, RDP
 *   - visibility: an L (exact area), a room with a pillar (against sampling),
 *     rays, refusals
 */

#include "test_common.h"
#include <math.h>
#include <string.h>

#define PTT_PI 3.14159265358979323846

#if QAWS_SCALAR_IS_FLOAT
#define PTT_REL 2e-4
#else
#define PTT_REL 1e-10
#endif

static qaws_path_2d ptt_one(qaws_curve const** c, int closed)
{
	qaws_path_2d p;
	p.curves = c;
	p.curve_count = 1;
	p.closed = closed;
	return p;
}

/* shoelace area of a dense sampling of a closed path */
static double ptt_sampled_area(qaws_path_2d const* p)
{
	double a = 0.0, x0 = 0, y0 = 0, px = 0, py = 0;
	unsigned int i, j, first = 1;
	for (i = 0; i < p->curve_count; i++)
	{
		qaws_range r = qaws_curve_get_parameter_range(p->curves[i]);
		for (j = 0; j <= 20000; j++)
		{
			qaws_eval_result_2d e;
			qaws_curve_evaluate_2d(&e, p->curves[i],
				(qaws_scalar)(r.min_value + (r.max_value - r.min_value) * j / 20000.0), QAWS_EVAL_FLAG_POSITION);
			if (first) { x0 = px = e.position.x; y0 = py = e.position.y; first = 0; continue; }
			a += 0.5 * (px * e.position.y - e.position.x * py);
			px = e.position.x; py = e.position.y;
		}
	}
	a += 0.5 * (px * y0 - x0 * py);
	return a;
}

static void test_area(void)
{
	char msg[256];
	/* square, both ways */
	{
		qaws_scalar sq[] = { 0, 0, 2, 0, 2, 2, 0, 2 }, rv[] = { 0, 0, 0, 2, 2, 2, 2, 0 };
		qaws_curve *a = NULL, *b = NULL;
		qaws_curve const* c;
		qaws_path_2d p;
		qaws_scalar aa = 0, ab = 0;
		qaws_curve_create_polyline_2d(&a, sq, 4, 1);
		qaws_curve_create_polyline_2d(&b, rv, 4, 1);
		c = a; p = ptt_one(&c, 1); qaws_path_compute_area_2d(&aa, &p);
		TEST_ASSERT(qaws_path_is_positive_2d(&p), "a counter-clockwise square is positive");
		c = b; p = ptt_one(&c, 1); qaws_path_compute_area_2d(&ab, &p);
		sprintf(msg, "square areas +4 / -4 (%.12g, %.12g)", (double)aa, (double)ab);
		TEST_ASSERT(fabs(aa - 4) < 1e-12 && fabs(ab + 4) < 1e-12, msg);
		TEST_ASSERT(qaws_curve_is_closed(a), "a closed polyline is closed");
		qaws_curve_destroy(a);
		qaws_curve_destroy(b);
	}
	/* ellipse, rotated */
	{
		qaws_curve* e = NULL;
		qaws_curve const* c;
		qaws_path_2d p;
		qaws_scalar a = 0;
		qaws_curve_create_ellipse_2d(&e, 1, -2, 3, (qaws_scalar)1.5, (qaws_scalar)0.4);
		c = e; p = ptt_one(&c, 1);
		qaws_path_compute_area_2d(&a, &p);
		sprintf(msg, "ellipse area pi 3 1.5 (%.15g vs %.15g)", (double)a, PTT_PI * 4.5);
		TEST_ASSERT(fabs(a - PTT_PI * 4.5) < 4.5 * PTT_REL * 10, msg);
		qaws_curve_destroy(e);
	}
	/* a circle as two arcs (two curves), and a Bezier closed by a line */
	{
		qaws_arc_segment s;
		qaws_arc_desc ad;
		qaws_curve* h[2] = { NULL, NULL };
		qaws_curve const* cs[2];
		qaws_path_2d p;
		qaws_scalar a = 0;
		memset(&s, 0, sizeof(s));
		s.radius = 2; s.angle_start = 0; s.angle_end = (qaws_scalar)PTT_PI;
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segments = &s; ad.segment_count = 1;
		qaws_curve_create_arc(&h[0], &ad);
		s.angle_start = (qaws_scalar)PTT_PI; s.angle_end = (qaws_scalar)(2 * PTT_PI);
		qaws_curve_create_arc(&h[1], &ad);
		cs[0] = h[0]; cs[1] = h[1];
		p.curves = cs; p.curve_count = 2; p.closed = 1;
		qaws_path_compute_area_2d(&a, &p);
		sprintf(msg, "circle of two arcs: area 4 pi (%.15g)", (double)a);
		TEST_ASSERT(fabs(a - 4 * PTT_PI) < 4 * PTT_REL * 10, msg);
		qaws_curve_destroy(h[0]);
		qaws_curve_destroy(h[1]);
	}
	{
		/* y = 1 - x^2 on [-1, 1] as a quadratic Bezier, closed along y = 0: 4/3 */
		qaws_scalar cp[] = { -1, 0, 0, 2, 1, 0 };
		qaws_bezier_desc d;
		qaws_curve* b = NULL;
		qaws_curve const* c;
		qaws_path_2d p;
		qaws_scalar a = 0;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.degree = 2; d.control_points = cp; d.control_point_count = 3;
		qaws_curve_create_bezier(&b, &d);
		c = b; p = ptt_one(&c, 0);
		qaws_path_compute_area_2d(&a, &p);
		sprintf(msg, "open parabola closed by its chord: area -4/3 (%.15g)", (double)a);
		TEST_ASSERT(fabs(a + 4.0 / 3.0) < 1e-12 + PTT_REL, msg);
		qaws_curve_destroy(b);
	}
	/* closed curves of other kinds against a dense shoelace */
	{
		qaws_scalar cr[] = { 0, 0, 3, 0, 4, 2, 2, 4, -1, 2 };
		qaws_catmull_rom_desc cd;
		qaws_subdivision_desc sd;
		qaws_curve *k[2] = { NULL, NULL };
		unsigned int i, bad = 0;
		memset(&cd, 0, sizeof(cd));
		cd.dimension = QAWS_DIMENSION_2D; cd.control_points = cr; cd.control_point_count = 5;
		cd.parameterization = QAWS_PARAMETERIZATION_CHORDAL; cd.closed = 1;
		qaws_curve_create_catmull_rom(&k[0], &cd);
		memset(&sd, 0, sizeof(sd));
		sd.dimension = QAWS_DIMENSION_2D; sd.scheme = QAWS_SUBDIVISION_LANE_RIESENFELD_3;
		sd.control_points = cr; sd.control_point_count = 5; sd.closed = 1; sd.refinement_levels = 3;
		qaws_curve_create_subdivision(&k[1], &sd);
		for (i = 0; i < 2; i++)
		{
			qaws_curve const* c = k[i];
			qaws_path_2d p = ptt_one(&c, 1);
			qaws_scalar a = 0;
			double ref = ptt_sampled_area(&p);
			qaws_path_compute_area_2d(&a, &p);
			if (fabs(a - ref) > 1e-6 * fabs(ref) + PTT_REL * 10)
			{
				printf("    kind %d: area %.12g, sampled %.12g\n", (int)qaws_curve_get_kind(k[i]), (double)a, ref);
				bad++;
			}
			qaws_curve_destroy(k[i]);
		}
		TEST_ASSERT(bad == 0, "closed Catmull-Rom and subdivision areas match a dense sampling");
	}
}

static void test_bounds(void)
{
	char msg[200];
	qaws_curve* e = NULL;
	qaws_curve const* c;
	qaws_path_2d p;
	qaws_vec2 lo, hi;
	qaws_curve_create_ellipse_2d(&e, 1, 2, 3, 3, 0);
	c = e; p = ptt_one(&c, 1);
	qaws_path_compute_bounds_2d(&lo, &hi, &p);
	sprintf(msg, "circle bounds exact (%.15g %.15g %.15g %.15g)", (double)lo.x, (double)lo.y, (double)hi.x, (double)hi.y);
	TEST_ASSERT(fabs(lo.x + 2) < 1e-12 + PTT_REL && fabs(hi.x - 4) < 1e-12 + PTT_REL &&
		fabs(lo.y + 1) < 1e-12 + PTT_REL && fabs(hi.y - 5) < 1e-12 + PTT_REL, msg);
	qaws_curve_destroy(e);
	{
		qaws_scalar cp[] = { 0, 0, 1, 3, 3, -2, 4, 1 };
		qaws_bezier_desc d;
		qaws_curve* b = NULL;
		double slo[2] = { 1e9, 1e9 }, shi[2] = { -1e9, -1e9 };
		unsigned int i;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.degree = 3; d.control_points = cp; d.control_point_count = 4;
		qaws_curve_create_bezier(&b, &d);
		for (i = 0; i <= 100000; i++)
		{
			qaws_eval_result_2d r;
			qaws_curve_evaluate_2d(&r, b, (qaws_scalar)(i / 100000.0), QAWS_EVAL_FLAG_POSITION);
			if (r.position.x < slo[0]) slo[0] = r.position.x;
			if (r.position.y < slo[1]) slo[1] = r.position.y;
			if (r.position.x > shi[0]) shi[0] = r.position.x;
			if (r.position.y > shi[1]) shi[1] = r.position.y;
		}
		c = b; p = ptt_one(&c, 0);
		qaws_path_compute_bounds_2d(&lo, &hi, &p);
		sprintf(msg, "Bezier bounds tight (y %.12g..%.12g vs sampled %.12g..%.12g)", (double)lo.y, (double)hi.y, slo[1], shi[1]);
		TEST_ASSERT(lo.y <= slo[1] + 1e-12 + PTT_REL && hi.y >= shi[1] - 1e-12 - PTT_REL && slo[1] - lo.y < 1e-8 + PTT_REL && hi.y - shi[1] < 1e-8 + PTT_REL, msg);
		qaws_curve_destroy(b);
	}
}

static void test_locate(void)
{
	char msg[256];
	qaws_vec2 q;
	qaws_point_location loc;
	/* circle */
	{
		qaws_curve* e = NULL;
		qaws_curve const* c;
		qaws_path_2d p;
		int okc;
		qaws_curve_create_ellipse_2d(&e, 0, 0, 2, 2, 0);
		c = e; p = ptt_one(&c, 1);
		q.x = 0; q.y = 0; qaws_region_locate_point_2d(&loc, &p, 1, QAWS_FILL_NON_ZERO, q, 0);
		okc = loc == QAWS_POINT_INSIDE;
		q.x = 3; q.y = 0; qaws_region_locate_point_2d(&loc, &p, 1, QAWS_FILL_NON_ZERO, q, 0);
		okc = okc && loc == QAWS_POINT_OUTSIDE;
		q.x = (qaws_scalar)sqrt(2.0); q.y = (qaws_scalar)sqrt(2.0); qaws_region_locate_point_2d(&loc, &p, 1, QAWS_FILL_NON_ZERO, q, 0);
		okc = okc && loc == QAWS_POINT_ON;
#if !QAWS_SCALAR_IS_FLOAT
		q.x = (qaws_scalar)(2 - 1e-7); q.y = 0; qaws_region_locate_point_2d(&loc, &p, 1, QAWS_FILL_NON_ZERO, q, 0);
		okc = okc && loc == QAWS_POINT_INSIDE;
		q.x = (qaws_scalar)(2 + 1e-7); q.y = 0; qaws_region_locate_point_2d(&loc, &p, 1, QAWS_FILL_NON_ZERO, q, 0);
		okc = okc && loc == QAWS_POINT_OUTSIDE;
#endif
		TEST_ASSERT(okc, "circle: centre inside, far point outside, boundary point on, points 1e-7 off on the right side");
		qaws_curve_destroy(e);
	}
	/* a square with a square hole, and two overlapping squares, under every rule */
	{
		qaws_scalar outer[] = { 0, 0, 4, 0, 4, 4, 0, 4 }, hole[] = { 1, 1, 1, 3, 3, 3, 3, 1 };
		qaws_scalar same[] = { 1, 1, 3, 1, 3, 3, 1, 3 };
		qaws_curve *o = NULL, *h = NULL, *s = NULL;
		qaws_curve const *c0, *c1;
		qaws_path_2d p[2];
		int w = 0, okh;
		qaws_curve_create_polyline_2d(&o, outer, 4, 1);
		qaws_curve_create_polyline_2d(&h, hole, 4, 1);
		qaws_curve_create_polyline_2d(&s, same, 4, 1);
		c0 = o; c1 = h;
		p[0] = ptt_one(&c0, 1); p[1] = ptt_one(&c1, 1);
		q.x = 2; q.y = 2;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_NON_ZERO, q, 0);
		okh = loc == QAWS_POINT_OUTSIDE;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_EVEN_ODD, q, 0);
		okh = okh && loc == QAWS_POINT_OUTSIDE;
		q.x = (qaws_scalar)0.5;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_NON_ZERO, q, 0);
		okh = okh && loc == QAWS_POINT_INSIDE;
		TEST_ASSERT(okh, "square with a hole: hole outside, ring inside");
		/* same orientation: winding 2 in the overlap */
		c1 = s; p[1] = ptt_one(&c1, 1);
		q.x = 2; q.y = 2;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_EVEN_ODD, q, 0);
		okh = loc == QAWS_POINT_OUTSIDE;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_NON_ZERO, q, 0);
		okh = okh && loc == QAWS_POINT_INSIDE;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_POSITIVE, q, 0);
		okh = okh && loc == QAWS_POINT_INSIDE;
		qaws_region_locate_point_2d(&loc, p, 2, QAWS_FILL_NEGATIVE, q, 0);
		okh = okh && loc == QAWS_POINT_OUTSIDE;
		qaws_path_compute_winding_2d(&w, &p[0], q);
		sprintf(msg, "nested squares of one orientation: winding 2 in the overlap, each fill rule right (outer winding %d)", w);
		TEST_ASSERT(okh && w == 1, msg);
		qaws_curve_destroy(o);
		qaws_curve_destroy(h);
		qaws_curve_destroy(s);
	}
}

static void test_transform(void)
{
	char msg[256];
	qaws_arc_segment s;
	qaws_arc_desc ad;
	qaws_curve *arc = NULL, *rot = NULL, *shear = NULL;
	qaws_scalar const mr[6] = { (qaws_scalar)(2 * cos(0.7)), (qaws_scalar)(-2 * sin(0.7)), 1,
		(qaws_scalar)(2 * sin(0.7)), (qaws_scalar)(2 * cos(0.7)), -3 };
	qaws_scalar const ms[6] = { 1, (qaws_scalar)0.5, 0, 0, 2, 1 };
	double worst = 0.0;
	unsigned int i;
	memset(&s, 0, sizeof(s));
	s.center[0] = 1; s.center[1] = 1; s.radius = 2; s.angle_start = (qaws_scalar)0.3; s.angle_end = (qaws_scalar)2.9;
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &s; ad.segment_count = 1;
	qaws_curve_create_arc(&arc, &ad);
	qaws_curve_transform_2d(&rot, arc, mr);
	qaws_curve_transform_2d(&shear, arc, ms);
	for (i = 0; i <= 64; i++)
	{
		qaws_range ra = qaws_curve_get_parameter_range(arc), rr = qaws_curve_get_parameter_range(rot), rs = qaws_curve_get_parameter_range(shear);
		qaws_eval_result_2d a, b, c;
		double f = i / 64.0, x, y;
		qaws_curve_evaluate_2d(&a, arc, (qaws_scalar)(ra.min_value + f * (ra.max_value - ra.min_value)), QAWS_EVAL_FLAG_POSITION);
		qaws_curve_evaluate_2d(&b, rot, (qaws_scalar)(rr.min_value + f * (rr.max_value - rr.min_value)), QAWS_EVAL_FLAG_POSITION);
		qaws_curve_evaluate_2d(&c, shear, (qaws_scalar)(rs.min_value + f * (rs.max_value - rs.min_value)), QAWS_EVAL_FLAG_POSITION);
		x = mr[0] * a.position.x + mr[1] * a.position.y + mr[2];
		y = mr[3] * a.position.x + mr[4] * a.position.y + mr[5];
		if (hypot(x - b.position.x, y - b.position.y) > worst) worst = hypot(x - b.position.x, y - b.position.y);
		x = ms[0] * a.position.x + ms[1] * a.position.y + ms[2];
		y = ms[3] * a.position.x + ms[4] * a.position.y + ms[5];
		/* the NURBS is not arc-length parameterized: compare by distance to the mapped point set at the ends only */
		if (i == 0 || i == 64)
			if (hypot(x - c.position.x, y - c.position.y) > worst) worst = hypot(x - c.position.x, y - c.position.y);
	}
	sprintf(msg, "an arc rotated and scaled stays an arc (%d), sheared becomes NURBS (%d); points mapped within %.1e",
		(int)qaws_curve_get_kind(rot), (int)qaws_curve_get_kind(shear), worst);
	TEST_ASSERT(qaws_curve_get_kind(rot) == QAWS_CURVE_KIND_ARC && qaws_curve_get_kind(shear) == QAWS_CURVE_KIND_NURBS &&
		worst < 1e-12 + PTT_REL * 10, msg);
	/* the sheared arc's area equals det(m) times the arc's segment area */
	{
		qaws_curve const* c;
		qaws_path_2d p;
		qaws_scalar a0 = 0, a1 = 0;
		c = arc; p = ptt_one(&c, 0); qaws_path_compute_area_2d(&a0, &p);
		c = shear; p = ptt_one(&c, 0); qaws_path_compute_area_2d(&a1, &p);
		sprintf(msg, "sheared arc area = det 2 x arc area (%.12g vs %.12g)", (double)a1, 2.0 * a0);
		TEST_ASSERT(fabs(a1 - 2 * a0) < 1e-10 + PTT_REL * 10, msg);
	}
	qaws_curve_destroy(arc);
	qaws_curve_destroy(rot);
	qaws_curve_destroy(shear);
}

static void test_polylines(void)
{
	char msg[200];
	qaws_scalar out[64];
	unsigned int n = 0;
	{
		qaws_scalar p[] = { 0, 0, 0, 0, 1, 0, 1, 1, 1, 1, 0, 0 };
		qaws_polyline_strip_duplicates_2d(out, &n, p, 6, 1);
		TEST_ASSERT(n == 3, "strip duplicates: 6 points with repeats and a closing copy keep 3");
	}
	{
		/* a square with midpoints and a spike */
		qaws_scalar p[] = { 0, 0, 1, 0, 2, 0, 2, 1, 2, 2, 1, 2, 0, 2, 0, 1, 0, 3, 0, 1 };
		qaws_polyline_trim_collinear_2d(out, &n, p, 10, 1);
		sprintf(msg, "trim collinear: midpoints and a spike go, the 4 corners stay (%u)", n);
		TEST_ASSERT(n == 4, msg);
	}
	{
		/* Clipper2's TestSimplifyPath: an open zig-zag within epsilon of a line */
		qaws_scalar p[] = { 0, 0, 1, (qaws_scalar)-0.1, 2, (qaws_scalar)0.1, 3, (qaws_scalar)-0.1, 4, (qaws_scalar)0.1, 100, 0 };
		qaws_polyline_simplify_2d(out, &n, p, 6, 0, 1);
		sprintf(msg, "simplify: an open zig-zag within epsilon keeps its 2 ends (%u)", n);
		TEST_ASSERT(n == 2 && out[0] == 0 && out[2] == 100, msg);
	}
	{
		qaws_scalar p[] = { 0, 0, 1, (qaws_scalar)0.05, 2, 0, 3, 5, 4, 0, 5, (qaws_scalar)0.02, 6, 0 };
		qaws_polyline_rdp_2d(out, &n, p, 7, (qaws_scalar)0.5);
		sprintf(msg, "RDP keeps the ends, the peak and its feet (%u)", n);
		TEST_ASSERT(n == 5 && out[4] == 3, msg);
	}
}

/* shoelace area of a polygon of qaws_vec2 */
static double ptt_poly_area(qaws_vec2 const* p, unsigned int n)
{
	double a = 0;
	unsigned int i;
	for (i = 0; i < n; i++)
		a += 0.5 * ((double)p[i].x * p[(i + 1) % n].y - (double)p[(i + 1) % n].x * p[i].y);
	return a;
}

/* a point seen from another inside a polygon set: the segment between crosses no edge */
static int ptt_sees(qaws_scalar const* const* polys, unsigned int const* counts, unsigned int np, double ax, double ay, double bx, double by)
{
	unsigned int k, i;
	for (k = 0; k < np; k++)
		for (i = 0; i < counts[k]; i++)
		{
			double cx = polys[k][2 * i], cy = polys[k][2 * i + 1], dx = polys[k][2 * ((i + 1) % counts[k])], dy = polys[k][2 * ((i + 1) % counts[k]) + 1];
			double d1 = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax), d2 = (bx - ax) * (dy - ay) - (by - ay) * (dx - ax);
			double d3 = (dx - cx) * (ay - cy) - (dy - cy) * (ax - cx), d4 = (dx - cx) * (by - cy) - (dy - cy) * (bx - cx);
			if (((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0)))
				return 0;
		}
	return 1;
}

static void test_visibility(void)
{
	char msg[240];
	qaws_vec2 out[64], pt;
	unsigned int n = 0;
	qaws_status st;
	{
		/* an L: from (3, 1) the corner (2, 2) hides the upper arm's part where x + y > 4: 10 of 12 seen */
		qaws_scalar L[] = { 0, 0, 4, 0, 4, 2, 2, 2, 2, 4, 0, 4 };
		qaws_curve* c = NULL;
		qaws_curve const* c0;
		qaws_path_2d p;
		qaws_vec2 dirs[4] = { { -1, 0 }, { 0, 1 }, { -1, 1 }, { 1, 0 } }, hits[4];
		qaws_scalar dist[4];
		double area;
		qaws_curve_create_polyline_2d(&c, L, 6, 1);
		c0 = c;
		p = ptt_one(&c0, 1);
		pt.x = 3, pt.y = 1;
		st = qaws_region_compute_visibility_2d(out, &n, 64, &p, 1, QAWS_FILL_NON_ZERO, pt, 0);
		area = st == QAWS_STATUS_OK ? ptt_poly_area(out, n) : 0;
		sprintf(msg, "visibility in an L from (3, 1): status %d, %u corners, area %.12f (10)", (int)st, n, area);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && n == 6 && fabs(area - 10) < 10 * PTT_REL, msg);
		st = qaws_region_compute_visibility_2d(out, &n, 3, &p, 1, QAWS_FILL_NON_ZERO, pt, 0);
		TEST_ASSERT(st == QAWS_STATUS_BUFFER_TOO_SMALL && n == 6, "visibility: a short buffer reports the corner count");
		pt.x = 5, pt.y = 1;
		TEST_ASSERT(qaws_region_compute_visibility_2d(out, &n, 64, &p, 1, QAWS_FILL_NON_ZERO, pt, 0) == QAWS_STATUS_INVALID_ARGUMENT,
			"visibility: a point outside refused");
		pt.x = 3, pt.y = 1;
		st = qaws_region_cast_rays_2d(hits, dist, &p, 1, pt, dirs, 4, 0, 0);
		sprintf(msg, "rays from (3, 1): %.6f %.6f %.6f %.6f (3, 1, sqrt 2, 1), the third's hit (%.6f, %.6f)", (double)dist[0], (double)dist[1], (double)dist[2],
			(double)dist[3], (double)hits[2].x, (double)hits[2].y);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(dist[0] - 3) < PTT_REL * 10 && fabs(dist[1] - 1) < PTT_REL * 10 && fabs(dist[2] - sqrt(2.0)) < PTT_REL * 10
			&& fabs(dist[3] - 1) < PTT_REL * 10 && fabs(hits[2].x - 2) < PTT_REL * 10 && fabs(hits[2].y - 2) < PTT_REL * 10, msg);
		qaws_region_cast_rays_2d(NULL, dist, &p, 1, pt, dirs, 4, (qaws_scalar)0.5, 0);
		TEST_ASSERT(dist[0] == (qaws_scalar)0.5 && dist[1] == (qaws_scalar)0.5, "rays: max_distance caps the distances");
		qaws_curve_destroy(c);
	}
	{
		/* a room with a pillar (a hole): the area against a sampling of what the point sees */
		qaws_scalar room[] = { 0, 0, 6, 0, 6, 4, 0, 4 }, pillar[] = { 2, 1, 2, 2, 3, 2, 3, 1 };
		qaws_scalar const* polys[2] = { room, pillar };
		unsigned int counts[2] = { 4, 4 }, i, j, seen = 0, inside = 0;
		qaws_curve *a = NULL, *b = NULL;
		qaws_curve const *c0, *c1;
		qaws_path_2d p[2];
		double area;
		qaws_curve_create_polyline_2d(&a, room, 4, 1);
		qaws_curve_create_polyline_2d(&b, pillar, 4, 1);
		c0 = a, c1 = b;
		p[0] = ptt_one(&c0, 1), p[1] = ptt_one(&c1, 1);
		pt.x = (qaws_scalar)0.7, pt.y = (qaws_scalar)1.3;
		st = qaws_region_compute_visibility_2d(out, &n, 64, p, 2, QAWS_FILL_NON_ZERO, pt, 0);
		area = st == QAWS_STATUS_OK ? ptt_poly_area(out, n) : 0;
		for (i = 0; i < 600; i++)
			for (j = 0; j < 400; j++)
			{
				double x = (i + 0.5) / 100, y = (j + 0.5) / 100;
				if (x > 2 && x < 3 && y > 1 && y < 2)
					continue;
				inside++;
				seen += ptt_sees(polys, counts, 2, (double)pt.x, (double)pt.y, x, y);
			}
		sprintf(msg, "visibility round a pillar: status %d, %u corners, area %.4f, sampled %.4f", (int)st, n, area, 23.0 * seen / inside);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(area - 23.0 * seen / inside) < 0.02, msg);
		pt.x = (qaws_scalar)2.5, pt.y = (qaws_scalar)1.5;
		TEST_ASSERT(qaws_region_compute_visibility_2d(out, &n, 64, p, 2, QAWS_FILL_NON_ZERO, pt, 0) == QAWS_STATUS_INVALID_ARGUMENT,
			"visibility: a point in the hole refused");
		qaws_curve_destroy(a);
		qaws_curve_destroy(b);
	}
}

int test_83_path_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 83: 2D paths and regions\n");
	test_area();
	test_bounds();
	test_locate();
	test_transform();
	test_polylines();
	test_visibility();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
