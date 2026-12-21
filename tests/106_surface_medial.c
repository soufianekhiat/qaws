/*
 * Test 106: medial axes of regions on surfaces
 * (qaws_surface_region_medial_axis)
 *
 *   - a sphere: a band between two latitudes has the middle latitude for
 *     its axis, every point at the half-width; a geodesic triangle's
 *     junction and largest inscribed circle have the inradius,
 *     tan r = sqrt(sin(s - a) sin(s - b) sin(s - c) / sin s)
 *   - a cylinder (developable): a rectangle's axis, unrolled, lies on the
 *     plane rectangle's (a middle segment and four bisectors), each point at
 *     its distance to the nearest side
 *   - a wavy bicubic patch, by the geodesic offsets: an axis point at radius
 *     r is inside the region shrunk by r - d and outside it shrunk by r + d;
 *     shrunk by the largest inscribed radius less d a part is left, by it
 *     plus d nothing
 *   - a plane parametrized with a shear (x = 2 u + v, y = 2 v): a unit square's
 *     medial axis and mitered skeleton are its diagonals (the planar skeleton,
 *     exact), one junction at the centre at radius 1/2; pure, that point alone
 *   - mitered skeletons of polygons with reflex corners on a cylinder (a
 *     notch, a comb, a star, a staircase, an H): unrolled, the plane
 *     polygon's straight skeleton both ways (split events, edge events
 *     at one time, collinear fronts joining)
 *   - weighted, on a flat patch: a rectangle with its bottom at weight 2;
 *     the medial axis and the mitered skeleton against the plane's weighted
 *     distance (each side's distance over its weight)
 */

#include "test_common.h"
#include "test_progress.h"
#include "qaws_surface_region.h"
#include "qaws_skeleton.h"
#include "qaws_bezier.h"
#include "qaws_bspline.h"
#include "qaws_inspect.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define SMT_PI 3.14159265358979323846
#define SMT_F32 (sizeof(qaws_scalar) == 4)

static qaws_vec2 smt_uv(double u, double v)
{
	qaws_vec2 p;
	p.x = (qaws_scalar)u; p.y = (qaws_scalar)v;
	return p;
}

static qaws_surface_curve* smt_line(qaws_surface const* s, double a, double b, double c, double d, qaws_curve** k)
{
	qaws_bezier_desc bd;
	qaws_scalar cp[4];
	qaws_surface_curve* r = NULL;
	cp[0] = (qaws_scalar)a; cp[1] = (qaws_scalar)b; cp[2] = (qaws_scalar)c; cp[3] = (qaws_scalar)d;
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	*k = NULL;
	qaws_curve_create_bezier(k, &bd);
	qaws_surface_curve_create_uv(&r, s, *k);
	return r;
}

static qaws_surface* smt_sphere(double R, qaws_curve** prof)
{
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_surface_revolution_desc rd;
	qaws_surface* s = NULL;
	memset(&g, 0, sizeof(g));
	g.radius = (qaws_scalar)R; g.angle_start = (qaws_scalar)(-SMT_PI / 2); g.angle_end = (qaws_scalar)(SMT_PI / 2);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(prof, &ad);
	memset(&rd, 0, sizeof(rd));
	rd.profile = *prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	return s;
}

static void test_sphere(void)
{
	double R = 1.3, tol = SMT_F32 ? 2e-4 : 1e-9;
	qaws_curve* prof = NULL;
	qaws_surface* s = smt_sphere(R, &prof);
	qaws_surface_medial_desc md;
	char msg[300];
	memset(&md, 0, sizeof(md));
	md.resolution = (qaws_scalar)0.06;
	/* the band v in [0.4, 0.6]: the equator, at 0.1 pi R */
	{
		qaws_curve *k1, *k2;
		qaws_surface_curve *a = smt_line(s, 0, 0.4, 1, 0.4, &k1), *b = smt_line(s, 1, 0.6, 0, 0.6, &k2);
		qaws_surface_curve const *pa[1], *pb[1];
		qaws_surface_path B[2];
		qaws_surface_region* r = NULL;
		qaws_surface_medial_axis* m = NULL;
		qaws_status st;
		double worst = 0;
		unsigned int i, n = 0;
		pa[0] = a; pb[0] = b;
		B[0].curves = pa; B[0].curve_count = 1; B[0].closed = 1;
		B[1].curves = pb; B[1].curve_count = 1; B[1].closed = 1;
		qaws_surface_clip(&r, s, B, NULL, 2, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
		st = qaws_surface_region_medial_axis(&m, r, &md);
		if (st == QAWS_STATUS_OK)
			for (i = 0; i < (n = qaws_surface_medial_axis_get_segment_count(m)); i++)
			{
				qaws_vec2 p[2];
				qaws_scalar rr[2];
				unsigned int k;
				qaws_surface_medial_axis_get_segment(p, rr, m, i);
				for (k = 0; k < 2; k++)
				{
					if (fabs(p[k].y - 0.5) * SMT_PI * R > worst) worst = fabs(p[k].y - 0.5) * SMT_PI * R;
					if (fabs(rr[k] - 0.1 * SMT_PI * R) > worst) worst = fabs(rr[k] - 0.1 * SMT_PI * R);
				}
			}
		sprintf(msg, "sphere: a band between latitudes, its axis (%u segments) on the equator at the half-width within %.2g", n, worst);
		TEST_ASSERT(st == QAWS_STATUS_OK && n > 50 && worst <= tol, msg);
		qaws_surface_medial_axis_destroy(m);
		qaws_surface_region_destroy(r);
		qaws_surface_curve_destroy(a); qaws_surface_curve_destroy(b);
		qaws_curve_destroy(k1); qaws_curve_destroy(k2);
	}
	/* a geodesic triangle: the inradius */
	{
		qaws_vec2 v[3];
		qaws_surface_curve* t[3] = { 0 };
		qaws_surface_curve const* pt[3];
		qaws_surface_path T;
		qaws_surface_region* r = NULL;
		qaws_surface_medial_axis* m = NULL;
		qaws_scalar la[3], jr = 0, br = 0;
		qaws_vec2 jp, bp;
		double ss, inr, a[3];
		unsigned int i, nj = 0;
		qaws_status st;
		v[0] = smt_uv(0.3, 0.4); v[1] = smt_uv(0.45, 0.42); v[2] = smt_uv(0.37, 0.65);
		for (i = 0; i < 3; i++)
		{
			qaws_surface_curve_create_geodesic(&t[i], s, v[i], v[(i + 1) % 3], 0);
			pt[i] = t[i];
			qaws_surface_curve_get_length(&la[i], t[i]);
			a[i] = (double)la[i] / R;
		}
		T.curves = pt; T.curve_count = 3; T.closed = 1;
		qaws_surface_clip(&r, s, &T, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
		ss = 0.5 * (a[0] + a[1] + a[2]);
		inr = R * atan(sqrt(sin(ss - a[0]) * sin(ss - a[1]) * sin(ss - a[2]) / sin(ss)));
		st = qaws_surface_region_medial_axis(&m, r, &md);
		if (st == QAWS_STATUS_OK)
		{
			nj = qaws_surface_medial_axis_get_junction_count(m);
			if (nj) qaws_surface_medial_axis_get_junction(&jp, &jr, m, 0);
			qaws_surface_medial_axis_get_max_inscribed(&bp, &br, m);
		}
		sprintf(msg, "sphere: a geodesic triangle, %u junction at the inradius %.2g off, the largest inscribed circle %.2g off",
			nj, fabs((double)jr - inr), fabs((double)br - inr));
		TEST_ASSERT(st == QAWS_STATUS_OK && nj == 1 && fabs((double)jr - inr) <= tol && fabs((double)br - inr) <= tol, msg);
		/* the axis reaches each (convex) corner: a segment ends there with radius 0 */
		{
			unsigned int reached = 0, k, q;
			for (k = 0; st == QAWS_STATUS_OK && k < 3; k++)
			{
				int hit = 0;
				for (q = 0; q < qaws_surface_medial_axis_get_segment_count(m) && !hit; q++)
				{
					qaws_vec2 p[2];
					qaws_scalar rr[2];
					unsigned int e;
					qaws_surface_medial_axis_get_segment(p, rr, m, q);
					for (e = 0; e < 2; e++)
						hit |= hypot((double)p[e].x - v[k].x, (double)p[e].y - v[k].y) <= 1e-6 && rr[e] == 0;
				}
				reached += (unsigned int)hit;
			}
			sprintf(msg, "sphere: the geodesic triangle's axis reaches %u of its 3 corners", reached);
			TEST_ASSERT(reached == 3, msg);
		}
		qaws_surface_medial_axis_destroy(m);
		qaws_surface_region_destroy(r);
		for (i = 0; i < 3; i++) qaws_surface_curve_destroy(t[i]);
	}
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

/* the distance from (x, y) to the plane rectangle [0, W] x [0, H]'s medial axis */
static double smt_rect_axis(double x, double y, double W, double H)
{
	double h = 0.5 * H, best = 1e300, seg[5][4];
	unsigned int i;
	seg[0][0] = h; seg[0][1] = h; seg[0][2] = W - h; seg[0][3] = h;
	seg[1][0] = 0; seg[1][1] = 0; seg[1][2] = h; seg[1][3] = h;
	seg[2][0] = 0; seg[2][1] = H; seg[2][2] = h; seg[2][3] = h;
	seg[3][0] = W; seg[3][1] = 0; seg[3][2] = W - h; seg[3][3] = h;
	seg[4][0] = W; seg[4][1] = H; seg[4][2] = W - h; seg[4][3] = h;
	for (i = 0; i < 5; i++)
	{
		double dx = seg[i][2] - seg[i][0], dy = seg[i][3] - seg[i][1], t = ((x - seg[i][0]) * dx + (y - seg[i][1]) * dy) / (dx * dx + dy * dy), d;
		if (t < 0) t = 0;
		if (t > 1) t = 1;
		d = hypot(x - seg[i][0] - t * dx, y - seg[i][1] - t * dy);
		if (d < best) best = d;
	}
	return best;
}

static void test_cylinder(void)
{
	double Rc = 0.8, Hc = 2.0, tol = SMT_F32 ? 2e-4 : 1e-9, worst = 0, P;
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_curve* circle = NULL;
	qaws_surface_extrusion_desc ed;
	qaws_surface* cy = NULL;
	qaws_curve* k[4];
	qaws_surface_curve* e[4];
	qaws_surface_curve const* pe[4];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	qaws_surface_medial_axis* m = NULL;
	qaws_surface_medial_desc md;
	qaws_range ru;
	double u0, u1, v0 = 0.25, v1 = 0.55, W, H;
	unsigned int i, n = 0;
	qaws_status st;
	char msg[300];
	memset(&g, 0, sizeof(g));
	g.radius = (qaws_scalar)Rc; g.angle_end = (qaws_scalar)(2 * SMT_PI);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&circle, &ad);
	memset(&ed, 0, sizeof(ed));
	ed.profile = circle; ed.direction.z = 1; ed.length = (qaws_scalar)Hc;
	qaws_surface_create_extrusion(&cy, &ed);
	ru = qaws_surface_get_u_range(cy);
	P = (double)ru.max_value - ru.min_value;
	u0 = ru.min_value + 0.2 * P; u1 = ru.min_value + 0.55 * P;
	W = (u1 - u0) / P * 2 * SMT_PI * Rc;
	H = (v1 - v0) * Hc;
	e[0] = smt_line(cy, u0, v0, u1, v0, &k[0]); e[1] = smt_line(cy, u1, v0, u1, v1, &k[1]);
	e[2] = smt_line(cy, u1, v1, u0, v1, &k[2]); e[3] = smt_line(cy, u0, v1, u0, v0, &k[3]);
	for (i = 0; i < 4; i++) pe[i] = e[i];
	Q.curves = pe; Q.curve_count = 4; Q.closed = 1;
	qaws_surface_clip(&r, cy, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	memset(&md, 0, sizeof(md));
	md.resolution = (qaws_scalar)0.05;
	st = qaws_surface_region_medial_axis(&m, r, &md);
	if (st == QAWS_STATUS_OK)
		for (i = 0; i < (n = qaws_surface_medial_axis_get_segment_count(m)); i++)
		{
			qaws_vec2 p[2];
			qaws_scalar rr[2];
			unsigned int q;
			qaws_surface_medial_axis_get_segment(p, rr, m, i);
			for (q = 0; q < 2; q++)
			{
				double x = ((double)p[q].x - u0) / P * 2 * SMT_PI * Rc, y = ((double)p[q].y - v0) * Hc;
				double dside = fmin(fmin(x, W - x), fmin(y, H - y));
				if (smt_rect_axis(x, y, W, H) > worst) worst = smt_rect_axis(x, y, W, H);
				if (fabs((double)rr[q] - dside) > worst) worst = fabs((double)rr[q] - dside);
			}
		}
	sprintf(msg, "cylinder: a rectangle's axis, unrolled (%u segments), on the plane rectangle's within %.2g, radii the distances to the sides", n, worst);
	TEST_ASSERT(st == QAWS_STATUS_OK && n > 20 && worst <= tol, msg);
	qaws_surface_medial_axis_destroy(m);
	qaws_surface_region_destroy(r);
	for (i = 0; i < 4; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); }
	qaws_surface_destroy(cy);
	qaws_curve_destroy(circle);
}

/* the plane L [0, 3] x [0, 1] u [0, 1] x [0, 3]: its straight skeleton's
   segments, with the times at their ends (linear along each) */
static double const smt_lsk[8][6] = {
	{ 0, 0, 0, 0.5, 0.5, 0.5 }, { 1, 1, 0, 0.5, 0.5, 0.5 }, { 0.5, 0.5, 0.5, 2.5, 0.5, 0.5 }, { 3, 0, 0, 2.5, 0.5, 0.5 },
	{ 3, 1, 0, 2.5, 0.5, 0.5 }, { 0.5, 0.5, 0.5, 0.5, 2.5, 0.5 }, { 0, 3, 0, 0.5, 2.5, 0.5 }, { 1, 3, 0, 0.5, 2.5, 0.5 } };

/* (x, y)'s distance to the L's skeleton, and the time there */
static double smt_l_skeleton(double x, double y, double* time)
{
	double best = 1e300;
	unsigned int i;
	for (i = 0; i < 8; i++)
	{
		double const* g = smt_lsk[i];
		double dx = g[3] - g[0], dy = g[4] - g[1], l = ((x - g[0]) * dx + (y - g[1]) * dy) / (dx * dx + dy * dy), d;
		l = l < 0 ? 0 : l > 1 ? 1 : l;
		d = hypot(x - g[0] - l * dx, y - g[1] - l * dy);
		if (d < best) { best = d; *time = g[2] + l * (g[5] - g[2]); }
	}
	return best;
}

/* the mitered skeleton of an L on a cylinder (developable): unrolled, on
   the plane L's straight skeleton, times the distances swept; the mitre
   from the reflex corner (not on the medial axis) found */
static void test_mitered(void)
{
	double Rc = 0.8, Hc = 2.0, w = 0.4, tol = SMT_F32 ? 2e-4 : 1e-8, worst = 0, cworst = 0, P, u0, v0 = 0.2, best = 1e300;
	static double const L[6][2] = { { 0, 0 }, { 3, 0 }, { 3, 1 }, { 1, 1 }, { 1, 3 }, { 0, 3 } };
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_curve* circle = NULL;
	qaws_surface_extrusion_desc ed;
	qaws_surface* cy = NULL;
	qaws_curve* k[6];
	qaws_surface_curve* e[6];
	qaws_surface_curve const* pe[6];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	qaws_surface_medial_axis* m = NULL;
	qaws_surface_medial_desc md;
	qaws_range ru;
	unsigned int i, n = 0;
	qaws_status st;
	char msg[300];
	memset(&g, 0, sizeof(g));
	g.radius = (qaws_scalar)Rc; g.angle_end = (qaws_scalar)(2 * SMT_PI);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&circle, &ad);
	memset(&ed, 0, sizeof(ed));
	ed.profile = circle; ed.direction.z = 1; ed.length = (qaws_scalar)Hc;
	qaws_surface_create_extrusion(&cy, &ed);
	ru = qaws_surface_get_u_range(cy);
	P = (double)ru.max_value - ru.min_value;
	u0 = ru.min_value + 0.2 * P;
	/* (x, y) unrolled in units of w: u = u0 + x w P / (2 pi Rc), v = v0 + y w / Hc */
	for (i = 0; i < 6; i++)
	{
		double const* a = L[i];
		double const* b = L[(i + 1) % 6];
		e[i] = smt_line(cy, u0 + a[0] * w * P / (2 * SMT_PI * Rc), v0 + a[1] * w / Hc, u0 + b[0] * w * P / (2 * SMT_PI * Rc), v0 + b[1] * w / Hc, &k[i]);
		pe[i] = e[i];
	}
	Q.curves = pe; Q.curve_count = 6; Q.closed = 1;
	qaws_surface_clip(&r, cy, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	memset(&md, 0, sizeof(md));
	md.resolution = (qaws_scalar)0.04;
	st = qaws_surface_region_mitered_skeleton(&m, r, &md);
	if (st == QAWS_STATUS_OK)
		for (i = 0; i < (n = qaws_surface_medial_axis_get_segment_count(m)); i++)
		{
			qaws_vec2 p[2];
			qaws_scalar rr[2];
			unsigned int q;
			qaws_surface_medial_axis_get_segment(p, rr, m, i);
			for (q = 0; q < 2; q++)
			{
				double x = ((double)p[q].x - u0) / P * 2 * SMT_PI * Rc / w, y = ((double)p[q].y - v0) * Hc / w, t = 0, d = smt_l_skeleton(x, y, &t);
				/* (an end at a corner, radius about 0: the feet so near a line settle to about 1e-6) */
				if ((double)rr[q] / w < 1e-4) cworst = fmax(cworst, d); else worst = fmax(worst, fmax(d, fabs((double)rr[q] / w - t)));
				best = fmin(best, hypot(x - 0.75, y - 0.75));
			}
		}
	sprintf(msg, "mitered skeleton: an L on a cylinder, unrolled (%u segments, status %d), on the plane L's straight skeleton within %.2g (times too), its reflex mitre met %.2g from its middle, ends at corners within %.2g",
		n, (int)st, worst, best, cworst);
	TEST_ASSERT(st == QAWS_STATUS_OK && n > 20 && worst <= tol && best <= 0.2 && cworst <= (SMT_F32 ? 1e-3 : 1e-5), msg);
	qaws_surface_medial_axis_destroy(m);
	qaws_surface_region_destroy(r);
	for (i = 0; i < 6; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); }
	qaws_surface_destroy(cy);
	qaws_curve_destroy(circle);
}

/* the distance from (x, y) to the segment a b, and the parameter of its foot */
static double smt_seg_dist(double x, double y, double const* a, double const* b, double* f)
{
	double dx = b[0] - a[0], dy = b[1] - a[1], dd = dx * dx + dy * dy, l = dd > 0 ? ((x - a[0]) * dx + (y - a[1]) * dy) / dd : 0;
	l = l < 0 ? 0 : l > 1 ? 1 : l;
	*f = l;
	return hypot(x - a[0] - l * dx, y - a[1] - l * dy);
}

/* the mitered skeleton of a polygon on a cylinder (developable): unrolled, against the plane polygon's straight
   skeleton (qaws_skeleton, mitered), every point found on it at its time, and every point of it (clear of the
   corners) found */
static void smt_mitered_case(char const* name, double const (*N)[2], unsigned int nn)
{
	double Rc = 0.8, Hc = 2.0, w = 0.4, tol = SMT_F32 ? 2e-4 : 1e-8, worst = 0, tworst = 0, miss = 0, P, u0, v0 = 0.2;
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_curve* circle = NULL;
	qaws_surface_extrusion_desc ed;
	qaws_surface* cy = NULL;
	qaws_curve* k[16];
	qaws_curve* pk[16];
	qaws_surface_curve* e[16];
	qaws_surface_curve const* pe[16];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	qaws_surface_medial_axis* m = NULL;
	qaws_surface_medial_desc md;
	qaws_skeleton_desc sd;
	qaws_skeleton* sk = NULL;
	qaws_path_2d pp;
	qaws_range ru;
	double* ref = NULL;             /* the plane skeleton sampled: per arc 33 points (x, y, time) */
	double* got = NULL;             /* the segments found, unrolled: (x0, y0, x1, y1) */
	unsigned int i, q, n = 0, na = 0, nref = 0;
	qaws_status st, sst;
	char msg[600];
	memset(&g, 0, sizeof(g));
	g.radius = (qaws_scalar)Rc; g.angle_end = (qaws_scalar)(2 * SMT_PI);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&circle, &ad);
	memset(&ed, 0, sizeof(ed));
	ed.profile = circle; ed.direction.z = 1; ed.length = (qaws_scalar)Hc;
	qaws_surface_create_extrusion(&cy, &ed);
	ru = qaws_surface_get_u_range(cy);
	P = (double)ru.max_value - ru.min_value;
	u0 = ru.min_value + 0.2 * P;
	for (i = 0; i < nn; i++)
	{
		double const* a = N[i];
		double const* b = N[(i + 1) % nn];
		e[i] = smt_line(cy, u0 + a[0] * w * P / (2 * SMT_PI * Rc), v0 + a[1] * w / Hc, u0 + b[0] * w * P / (2 * SMT_PI * Rc), v0 + b[1] * w / Hc, &k[i]);
		qaws_surface_curve_destroy(smt_line(cy, a[0], a[1], b[0], b[1], &pk[i]));
		pe[i] = e[i];
	}
	/* the plane polygon's skeleton, in units of w */
	pp.curves = (qaws_curve const* const*)pk; pp.curve_count = nn; pp.closed = 1;
	memset(&sd, 0, sizeof(sd));
	sd.paths = &pp; sd.path_count = 1; sd.fill_rule = QAWS_FILL_NON_ZERO;
	sst = qaws_skeleton_create(&sk, &sd);
	if (sst == QAWS_STATUS_OK)
	{
		unsigned int const narc = qaws_skeleton_get_arc_count(sk);
		ref = (double*)malloc(sizeof(double) * 3 * 33 * (narc + 1));
		for (i = 0; ref && i < narc; i++)
		{
			qaws_skeleton_arc a;
			qaws_skeleton_get_arc(&a, sk, i);
			if (a.smooth)
				continue;
			for (q = 0; q <= 32; q++)
			{
				qaws_vec2 p;
				qaws_scalar t;
				qaws_skeleton_evaluate_arc(&p, &t, sk, i, (qaws_scalar)(q / 32.0));
				ref[3 * nref] = p.x, ref[3 * nref + 1] = p.y, ref[3 * nref + 2] = t;
				nref++;
			}
			na++;
		}
	}
	Q.curves = pe; Q.curve_count = nn; Q.closed = 1;
	qaws_surface_clip(&r, cy, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	memset(&md, 0, sizeof(md));
	md.resolution = (qaws_scalar)0.02;
	st = qaws_surface_region_mitered_skeleton(&m, r, &md);
	if (st == QAWS_STATUS_OK && ref)
	{
		n = qaws_surface_medial_axis_get_segment_count(m);
		got = (double*)malloc(sizeof(double) * 4 * (n + 1));
		for (i = 0; got && i < n; i++)
		{
			qaws_vec2 p[2];
			qaws_scalar rr[2];
			qaws_surface_medial_axis_get_segment(p, rr, m, i);
			for (q = 0; q < 2; q++)
			{
				double x = ((double)p[q].x - u0) / P * 2 * SMT_PI * Rc / w, y = ((double)p[q].y - v0) * Hc / w, best = 1e300, bt = 0;
				unsigned int z;
				got[4 * i + 2 * q] = x, got[4 * i + 2 * q + 1] = y;
				if ((double)rr[q] / w < 1e-4)
					continue;
				/* (nearest on the plane skeleton's polyline: consecutive samples of one arc) */
				for (z = 0; z + 1 < nref; z++)
				{
					double f, d;
					if (z % 33 == 32)
						continue;
					d = smt_seg_dist(x, y, ref + 3 * z, ref + 3 * z + 3, &f);
					if (d < best)
						best = d, bt = ref[3 * z + 2] + f * (ref[3 * z + 5] - ref[3 * z + 2]);
				}
				worst = fmax(worst, best);
				tworst = fmax(tworst, fabs((double)rr[q] / w - bt));
			}
		}
		/* every point of the plane skeleton (clear of the corners: time 0.02) near a segment found */
		for (q = 0; got && q < nref; q++)
		{
			double best = 1e300, f;
			if (ref[3 * q + 2] < 0.02)
				continue;
			for (i = 0; i < n; i++)
				best = fmin(best, smt_seg_dist(ref[3 * q], ref[3 * q + 1], got + 4 * i, got + 4 * i + 2, &f));
			miss = fmax(miss, best);
		}
	}
	sprintf(msg, "mitered skeleton: %s on a cylinder, unrolled (%u segments, status %d; the plane's %u arcs, status %d): every point on the plane skeleton within %.2g, times within %.2g; every plane skeleton point found within %.2g",
		name, n, (int)st, na, (int)sst, worst, tworst, miss);
	TEST_ASSERT(st == QAWS_STATUS_OK && sst == QAWS_STATUS_OK && n > 20 && worst <= tol && tworst <= tol && miss <= tol, msg);
	free(ref); free(got);
	qaws_skeleton_destroy(sk);
	qaws_surface_medial_axis_destroy(m);
	qaws_surface_region_destroy(r);
	for (i = 0; i < nn; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); qaws_curve_destroy(pk[i]); }
	qaws_surface_destroy(cy);
	qaws_curve_destroy(circle);
}

/* polygons with reflex corners: a notch whose corner splits the bottom's front (a split event), a comb (slots whose
   walls meet along ridges, many events at one time), a star (tips collapsing, then reflex corners splitting the
   fronts across), a staircase, an H (collinear walls whose fronts join across the bar) */
static void test_mitered_split(void)
{
	static double const notch[7][2] = { { 0, 0 }, { 4, 0 }, { 4, 1.2 }, { 2.3, 1.2 }, { 2, 0.5 }, { 1.7, 1.2 }, { 0, 1.2 } };
	static double const comb[12][2] = { { 0, 0 }, { 3.6, 0 }, { 3.6, 2 }, { 3.0, 2 }, { 3.0, 0.6 }, { 2.1, 0.6 }, { 2.1, 2 }, { 1.5, 2 }, { 1.5, 0.6 }, { 0.6, 0.6 }, { 0.6, 2 }, { 0, 2 } };
	static double const star[10][2] = { { 2, 0 }, { 2.5, 1.3 }, { 3.9, 1.3 }, { 2.8, 2.1 }, { 3.2, 3.5 }, { 2, 2.6 }, { 0.8, 3.5 }, { 1.2, 2.1 }, { 0.1, 1.3 }, { 1.5, 1.3 } };
	static double const stairs[10][2] = { { 0, 0 }, { 3.5, 0 }, { 3.5, 0.8 }, { 2.6, 0.8 }, { 2.6, 1.6 }, { 1.7, 1.6 }, { 1.7, 2.4 }, { 0.8, 2.4 }, { 0.8, 3.2 }, { 0, 3.2 } };
	static double const aitch[12][2] = { { 0, 0 }, { 1, 0 }, { 1, 1.2 }, { 2.4, 1.2 }, { 2.4, 0 }, { 3.4, 0 }, { 3.4, 3 }, { 2.4, 3 }, { 2.4, 1.8 }, { 1, 1.8 }, { 1, 3 }, { 0, 3 } };
	smt_mitered_case("a notched rectangle (a split event)", notch, 7);
	smt_mitered_case("a comb (three slots)", comb, 12);
	smt_mitered_case("a five-pointed star", star, 10);
	smt_mitered_case("a staircase", stairs, 10);
	smt_mitered_case("an H", aitch, 12);
}

static void test_wavy(void)
{
	static double const z[16] = { 0, 0.3, -0.2, 0, 0.35, 0.8, 0.5, 0.1, -0.3, 0.6, 0.9, 0.35, 0, -0.15, 0.3, 0 };
	qaws_vec3 cp[16];
	qaws_surface_bezier_desc bd;
	qaws_surface* s = NULL;
	qaws_vec2 corner[4];
	qaws_surface_curve* q[4] = { 0 };
	qaws_surface_curve const* pq[4];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	qaws_surface_medial_axis* m = NULL;
	qaws_surface_medial_desc md;
	double dlt = SMT_F32 ? 2e-3 : 1e-6;
	unsigned int i, n = 0, checked = 0, good = 0, want = test_heavy() ? 5 : 2;   /* axis points checked (each costs two offsets) */
	qaws_status st;
	char msg[300];
	for (i = 0; i < 16; i++) { cp[i].x = (qaws_scalar)((i / 4) / 3.0 * 2); cp[i].y = (qaws_scalar)((i % 4) / 3.0 * 2); cp[i].z = (qaws_scalar)z[i]; }
	memset(&bd, 0, sizeof(bd));
	bd.u_degree = 3; bd.v_degree = 3; bd.control_points = cp; bd.u_point_count = 4; bd.v_point_count = 4;
	qaws_surface_create_bezier(&s, &bd);
	corner[0] = smt_uv(0.15, 0.2); corner[1] = smt_uv(0.85, 0.25); corner[2] = smt_uv(0.75, 0.7); corner[3] = smt_uv(0.2, 0.8);
	for (i = 0; i < 4; i++) { qaws_surface_curve_create_geodesic(&q[i], s, corner[i], corner[(i + 1) % 4], 0); pq[i] = q[i]; }
	Q.curves = pq; Q.curve_count = 4; Q.closed = 1;
	qaws_surface_clip(&r, s, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	memset(&md, 0, sizeof(md));
	md.resolution = (qaws_scalar)0.06;
	st = qaws_surface_region_medial_axis(&m, r, &md);
	if (st == QAWS_STATUS_OK)
	{
		n = qaws_surface_medial_axis_get_segment_count(m);
		/* a few axis points, each against the region shrunk to either side of
		   its radius */
		for (i = 0; i < n && checked < want; i += 7)
		{
			qaws_vec2 p[2];
			qaws_scalar rr[2];
			qaws_surface_region *in = NULL, *out = NULL;
			int c1 = 0, c2 = 1;
			qaws_status s1, s2;
			qaws_surface_medial_axis_get_segment(p, rr, m, i);
			if (rr[0] < 1e-3 || rr[1] < 1e-3)
				continue;      /* (a segment with an end at a corner, on the boundary: the axis joined to it) */
			s1 = qaws_surface_offset(&in, s, &Q, 1, QAWS_FILL_NON_ZERO, -(rr[0] - (qaws_scalar)dlt), 0, NULL);
			s2 = qaws_surface_offset(&out, s, &Q, 1, QAWS_FILL_NON_ZERO, -(rr[0] + (qaws_scalar)dlt), 0, NULL);
			if (s1 == QAWS_STATUS_OK && s2 == QAWS_STATUS_OK)
			{
				qaws_surface_region_contains(&c1, in, p[0]);
				if (out) qaws_surface_region_contains(&c2, out, p[0]);
				checked++;
				if (c1 == 1 && c2 == 0) good++;
			}
			qaws_surface_region_destroy(in); qaws_surface_region_destroy(out);
		}
	}
	sprintf(msg, "wavy patch: a geodesic quadrilateral's axis (%u segments): %u of %u points inside the region shrunk by r - %.0e and outside it shrunk by r + %.0e",
		n, good, checked, dlt, dlt);
	TEST_ASSERT(st == QAWS_STATUS_OK && checked == want && good == checked, msg);
	/* the largest inscribed circle: the region shrunk by just less keeps a
	   part, shrunk by just more vanishes */
	{
		qaws_vec2 bc;
		qaws_scalar br = 0, a1 = 0, a2 = 0;
		qaws_surface_region *in = NULL, *out = NULL;
		qaws_status s1 = QAWS_STATUS_INVALID_ARGUMENT, s2 = QAWS_STATUS_INVALID_ARGUMENT;
		if (st == QAWS_STATUS_OK)
		{
			qaws_surface_medial_axis_get_max_inscribed(&bc, &br, m);
			s1 = qaws_surface_offset(&in, s, &Q, 1, QAWS_FILL_NON_ZERO, -(br - (qaws_scalar)dlt), 0, NULL);
			s2 = qaws_surface_offset(&out, s, &Q, 1, QAWS_FILL_NON_ZERO, -(br + (qaws_scalar)dlt), 0, NULL);
			if (in) qaws_surface_region_get_area(&a1, in);
			if (out) qaws_surface_region_get_area(&a2, out);
		}
		sprintf(msg, "wavy patch: the region shrunk by the largest inscribed radius %.6f less %.0e keeps %.2g, by it plus %.0e keeps %.2g",
			(double)br, dlt, (double)a1, dlt, (double)a2);
		TEST_ASSERT(s1 == QAWS_STATUS_OK && s2 == QAWS_STATUS_OK && a1 > 0 && a2 == 0, msg);
		qaws_surface_region_destroy(in); qaws_surface_region_destroy(out);
	}
	qaws_surface_medial_axis_destroy(m);
	qaws_surface_region_destroy(r);
	for (i = 0; i < 4; i++) qaws_surface_curve_destroy(q[i]);
	qaws_surface_destroy(s);
}

/* the weight of the region's boundary piece: 2 along the bottom (v = 0.1), else 1; the piece found by its curve's knot
   span (a polyline's segment) */
static qaws_scalar smt_weight(void* user, unsigned int path, unsigned int curve, unsigned int span)
{
	qaws_path_2d p;
	qaws_eval_result_2d e;
	qaws_range rg;
	double a, b;
	if (qaws_surface_region_get_path(&p, (qaws_surface_region const*)user, path) != QAWS_STATUS_OK || curve >= p.curve_count)
		return 1;
	rg = qaws_curve_get_parameter_range(p.curves[curve]);
	a = rg.min_value;
	b = rg.max_value;
	if (qaws_curve_get_kind(p.curves[curve]) == QAWS_CURVE_KIND_BSPLINE)
	{
		qaws_scalar kn[64];
		unsigned int nk = 0, deg = qaws_curve_get_degree(p.curves[curve]), i, s = 0;
		if (qaws_bspline_get_knots(kn, &nk, p.curves[curve], 64) == QAWS_STATUS_OK)
			for (i = deg; i + deg + 1 < nk; i++)
				if (kn[i + 1] > kn[i] && s++ == span)
				{
					a = kn[i];
					b = kn[i + 1];
					break;
				}
	}
	qaws_curve_evaluate_2d(&e, p.curves[curve], (qaws_scalar)(0.5 * (a + b)), QAWS_EVAL_FLAG_POSITION);
	return (qaws_scalar)(fabs((double)e.position.y - 0.1) < 1e-6 ? 2 : 1);
}

/* a flat patch x = 4 u, y = 2 v; the region [0.1, 0.9]^2 in (u, v), [0.4, 3.6] x [0.2, 1.8] in the plane, its bottom at
   weight 2: every axis point's radius the least of the sides' distances over their weights, the two least equal; the
   largest inscribed radius 1.6 / 3 (the bottom and top meet at 2 t = 1.6 - t); the same for the mitered skeleton */
static void test_weighted(void)
{
	qaws_vec3 cp[4];
	qaws_surface_bezier_desc bd;
	qaws_surface* s = NULL;
	qaws_curve* k[4];
	qaws_surface_curve* e[4];
	qaws_surface_curve const* pe[4];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	static double const c[4][2] = { { 0.1, 0.1 }, { 0.9, 0.1 }, { 0.9, 0.9 }, { 0.1, 0.9 } };
	double tol = SMT_F32 ? 2e-4 : 1e-7;
	unsigned int i, pass;
	char msg[300];
	for (i = 0; i < 4; i++) { cp[i].x = (qaws_scalar)(4.0 * (i / 2)); cp[i].y = (qaws_scalar)(2.0 * (i % 2)); cp[i].z = 0; }
	memset(&bd, 0, sizeof(bd));
	bd.u_degree = 1; bd.v_degree = 1; bd.control_points = cp; bd.u_point_count = 2; bd.v_point_count = 2;
	qaws_surface_create_bezier(&s, &bd);
	for (i = 0; i < 4; i++) { e[i] = smt_line(s, c[i][0], c[i][1], c[(i + 1) % 4][0], c[(i + 1) % 4][1], &k[i]); pe[i] = e[i]; }
	Q.curves = pe; Q.curve_count = 4; Q.closed = 1;
	qaws_surface_clip(&r, s, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	for (pass = 0; pass < 2; pass++)
	{
		qaws_surface_medial_axis* m = NULL;
		qaws_surface_medial_desc md;
		qaws_vec2 bc;
		qaws_scalar br = 0;
		double worst = 0;
		unsigned int n = 0;
		qaws_status st;
		memset(&md, 0, sizeof(md));
		md.resolution = (qaws_scalar)0.1;
		md.weight_fn = smt_weight;
		md.weight_user = r;
		st = pass ? qaws_surface_region_mitered_skeleton(&m, r, &md) : qaws_surface_region_medial_axis(&m, r, &md);
		if (st == QAWS_STATUS_OK)
		{
			for (i = 0; i < (n = qaws_surface_medial_axis_get_segment_count(m)); i++)
			{
				qaws_vec2 p[2];
				qaws_scalar rr[2];
				unsigned int q;
				qaws_surface_medial_axis_get_segment(p, rr, m, i);
				for (q = 0; q < 2; q++)
				{
					double x = 4 * (double)p[q].x, y = 2 * (double)p[q].y, d[4], a = 1e300, b = 1e300;
					unsigned int z;
					d[0] = (y - 0.2) / 2; d[1] = 3.6 - x; d[2] = 1.8 - y; d[3] = x - 0.4;
					for (z = 0; z < 4; z++)
						if (d[z] < a) { b = a; a = d[z]; } else if (d[z] < b) b = d[z];
					if ((double)rr[q] < 1e-4)
						continue;      /* (an end at a corner) */
					worst = fmax(worst, fmax(fabs((double)rr[q] - a), b - a));
				}
			}
			qaws_surface_medial_axis_get_max_inscribed(&bc, &br, m);
		}
		sprintf(msg, "weighted %s: a rectangle on a flat patch, its bottom at weight 2 (%u segments, status %d): radii against the weighted distances within %.2g, the largest %.9f (1.6 / 3)",
			pass ? "mitered skeleton" : "medial axis", n, (int)st, worst, (double)br);
		TEST_ASSERT(st == QAWS_STATUS_OK && n >= 5 && worst <= tol && fabs((double)br - 1.6 / 3) <= tol, msg);
		qaws_surface_medial_axis_destroy(m);
	}
	qaws_surface_region_destroy(r);
	for (i = 0; i < 4; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); }
	qaws_surface_destroy(s);
}

/* the segments of two axes the same */
static int smt_same(qaws_surface_medial_axis const* a, qaws_surface_medial_axis const* b)
{
	unsigned int n = qaws_surface_medial_axis_get_segment_count(a), i;
	if (n != qaws_surface_medial_axis_get_segment_count(b))
		return 0;
	for (i = 0; i < n; i++)
	{
		qaws_vec2 p[2], q[2];
		qaws_scalar rp[2], rq[2];
		qaws_surface_medial_axis_get_segment(p, rp, a, i);
		qaws_surface_medial_axis_get_segment(q, rq, b, i);
		if (memcmp(p, q, sizeof p) || memcmp(rp, rq, sizeof rp))
			return 0;
	}
	return 1;
}

/* progress (qaws_progress) of the medial axis and the mitered skeleton of a rectangle on a flat patch: their stages in order,
   the same axis as without; cancelled at the first poll, a quarter, half and the last of their polls: QAWS_STATUS_CANCELLED
   and no axis */
static void test_progress(void)
{
	qaws_vec3 cp[4];
	qaws_surface_bezier_desc bd;
	qaws_surface* s = NULL;
	qaws_curve* k[4];
	qaws_surface_curve* e[4];
	qaws_surface_curve const* pe[4];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	static double const c[4][2] = { { 0.1, 0.1 }, { 0.9, 0.1 }, { 0.9, 0.9 }, { 0.1, 0.9 } };
	unsigned int i, pass;
	char msg[300];
	for (i = 0; i < 4; i++) { cp[i].x = (qaws_scalar)(4.0 * (i / 2)); cp[i].y = (qaws_scalar)(2.0 * (i % 2)); cp[i].z = 0; }
	memset(&bd, 0, sizeof(bd));
	bd.u_degree = 1; bd.v_degree = 1; bd.control_points = cp; bd.u_point_count = 2; bd.v_point_count = 2;
	qaws_surface_create_bezier(&s, &bd);
	for (i = 0; i < 4; i++) { e[i] = smt_line(s, c[i][0], c[i][1], c[(i + 1) % 4][0], c[(i + 1) % 4][1], &k[i]); pe[i] = e[i]; }
	Q.curves = pe; Q.curve_count = 4; Q.closed = 1;
	qaws_surface_clip(&r, s, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	for (pass = 0; pass < 2; pass++)
	{
		qaws_surface_medial_axis *m = NULL, *mp = NULL;
		qaws_surface_medial_desc md;
		tp_log log;
		qaws_status st, sp;
		unsigned int q, cancelled = 0, polls;
		int at[4];
		char const* name = pass ? "mitered skeleton" : "medial axis";
		memset(&md, 0, sizeof(md));
		md.resolution = (qaws_scalar)0.1;
		sp = pass ? qaws_surface_region_mitered_skeleton(&mp, r, &md) : qaws_surface_region_medial_axis(&mp, r, &md);
		tp_attach(&md.progress, &log, 0);
		st = pass ? qaws_surface_region_mitered_skeleton(&m, r, &md) : qaws_surface_region_medial_axis(&m, r, &md);
		polls = (unsigned int)log.polls;
		sprintf(msg, "%s progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; as without: %d (%s, %s)", name, log.reports,
			log.bad, log.open, log.stage, polls, m && mp && smt_same(m, mp), qaws_status_to_string(st), qaws_status_to_string(sp));
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && sp == QAWS_STATUS_OK && smt_same(m, mp) && log.bad == 0 && !log.open && log.stage == (pass ? 3u : 4u)
			&& polls >= 8, msg);
		qaws_surface_medial_axis_destroy(m);
		qaws_surface_medial_axis_destroy(mp);
		at[0] = 1; at[1] = (int)polls / 4; at[2] = (int)polls / 2; at[3] = (int)polls;
		for (q = 0; q < 4; q++)
		{
			m = NULL;
			tp_attach(&md.progress, &log, at[q]);
			st = pass ? qaws_surface_region_mitered_skeleton(&m, r, &md) : qaws_surface_region_medial_axis(&m, r, &md);
			cancelled += st == QAWS_STATUS_CANCELLED && !m;
			qaws_surface_medial_axis_destroy(m);
		}
		sprintf(msg, "%s cancelled at polls 1, %d, %d, %d of %u: %u of 4 with no axis", name, at[1], at[2], at[3], polls, cancelled);
		printf("  %s\n", msg);
		TEST_ASSERT(cancelled == 4, msg);
	}
	qaws_surface_region_destroy(r);
	for (i = 0; i < 4; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); }
	qaws_surface_destroy(s);
}

static void test_plane(void)
{
	static double const c[4][2] = { { 0.375, 0.25 }, { 0.875, 0.25 }, { 0.625, 0.75 }, { 0.125, 0.75 } };
	double const tol = SMT_F32 ? 1e-5 : 1e-9;
	qaws_vec3 cp[4];
	qaws_surface_bezier_desc bd;
	qaws_surface* s = NULL;
	qaws_curve* k[4];
	qaws_surface_curve* e[4];
	qaws_surface_curve const* pe[4];
	qaws_surface_path Q;
	qaws_surface_region* r = NULL;
	unsigned int i, pass;
	char msg[300];
	for (i = 0; i < 4; i++) { cp[i].x = (qaws_scalar)(2.0 * (i / 2) + (i % 2)); cp[i].y = (qaws_scalar)(2.0 * (i % 2)); cp[i].z = 0; }
	memset(&bd, 0, sizeof(bd));
	bd.u_degree = 1; bd.v_degree = 1; bd.control_points = cp; bd.u_point_count = 2; bd.v_point_count = 2;
	qaws_surface_create_bezier(&s, &bd);
	for (i = 0; i < 4; i++) { e[i] = smt_line(s, c[i][0], c[i][1], c[(i + 1) % 4][0], c[(i + 1) % 4][1], &k[i]); pe[i] = e[i]; }
	Q.curves = pe; Q.curve_count = 4; Q.closed = 1;
	qaws_surface_clip(&r, s, &Q, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	for (pass = 0; pass < 4; pass++)
	{
		qaws_surface_medial_axis* m = NULL;
		qaws_surface_medial_desc md;
		qaws_vec2 jp = { 0, 0 };
		qaws_scalar jr = 0;
		unsigned int ns = 0, nj = 0, good = 0;
		qaws_status st;
		memset(&md, 0, sizeof(md));
		md.pure = pass >= 2;
		st = pass & 1 ? qaws_surface_region_mitered_skeleton(&m, r, &md) : qaws_surface_region_medial_axis(&m, r, &md);
		if (st == QAWS_STATUS_OK)
		{
			ns = qaws_surface_medial_axis_get_segment_count(m);
			nj = qaws_surface_medial_axis_get_junction_count(m);
			if (nj)
				qaws_surface_medial_axis_get_junction(&jp, &jr, m, 0);
			/* (a diagonal: one end at a corner at radius 0, the other the centre at 1/2) */
			for (i = 0; i < ns; i++)
			{
				qaws_vec2 p[2];
				qaws_scalar rr[2];
				unsigned int q, z;
				qaws_surface_medial_axis_get_segment(p, rr, m, i);
				for (q = 0; q < 2; q++)
					for (z = 0; z < 4; z++)
						good += fabs((double)p[q].x - c[z][0]) <= tol && fabs((double)p[q].y - c[z][1]) <= tol && fabs((double)rr[q]) <= tol
							&& fabs((double)p[1 - q].x - 0.5) <= tol && fabs((double)p[1 - q].y - 0.5) <= tol && fabs((double)rr[1 - q] - 0.5) <= tol;
			}
		}
		sprintf(msg, "plane with a shear: a square's %s%s, %u segments (%u diagonals), %u junctions, the first at (%.9f, %.9f) radius %.9f",
			pass >= 2 ? "pure " : "", pass & 1 ? "mitered skeleton" : "medial axis", ns, good, nj, (double)jp.x, (double)jp.y, (double)jr);
		TEST_ASSERT(st == QAWS_STATUS_OK && (pass >= 2 ? ns == 0 : ns == 4 && good == 4) && nj == 1 && fabs((double)jp.x - 0.5) <= tol
			&& fabs((double)jp.y - 0.5) <= tol && fabs((double)jr - 0.5) <= tol, msg);
		qaws_surface_medial_axis_destroy(m);
	}
	qaws_surface_region_destroy(r);
	for (i = 0; i < 4; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(k[i]); }
	qaws_surface_destroy(s);
}

/* a ring between two concentric circles drawn as cubics, on an affine plane: the exact planar skeleton cannot take the
   circles' arcs meeting smoothly round a hole, and the medial axis falls back to the mesh method: the axis on the middle
   circle, its radius half the ring's width */
static void test_plane_ring(void)
{
	double const R = 0.3, r = 0.18, cx = 0.5, cy = 0.5, k = 0.5522847498307936;
	qaws_vec3 cp[4];
	qaws_surface_bezier_desc bd;
	qaws_surface* s = NULL;
	qaws_curve* cv[8];
	qaws_surface_curve* e[8];
	qaws_surface_curve const* pe[8];
	qaws_surface_path Q[2];
	qaws_surface_region* reg = NULL;
	qaws_surface_medial_axis* m = NULL;
	unsigned int i, q, ns = 0;
	double worst_r = 0, worst_d = 0;
	qaws_status st;
	char msg[300];
	for (i = 0; i < 4; i++) { cp[i].x = (qaws_scalar)(2.0 * (i / 2)); cp[i].y = (qaws_scalar)(2.0 * (i % 2)); cp[i].z = 0; }
	memset(&bd, 0, sizeof(bd));
	bd.u_degree = 1; bd.v_degree = 1; bd.control_points = cp; bd.u_point_count = 2; bd.v_point_count = 2;
	qaws_surface_create_bezier(&s, &bd);
	for (i = 0; i < 8; i++)
	{
		/* quarter i % 4 of the outer circle (counter-clockwise) or of the inner one (clockwise) */
		double rad = i < 4 ? R : r, a0 = (i % 4) * 1.5707963267948966, a1 = a0 + 1.5707963267948966, p[8];
		qaws_vec2 qv[4];
		qaws_bezier_desc d;
		unsigned int j;
		p[0] = cx + rad * cos(a0), p[1] = cy + rad * sin(a0), p[2] = p[0] - k * rad * sin(a0), p[3] = p[1] + k * rad * cos(a0);
		p[6] = cx + rad * cos(a1), p[7] = cy + rad * sin(a1), p[4] = p[6] + k * rad * sin(a1), p[5] = p[7] - k * rad * cos(a1);
		for (j = 0; j < 4; j++)
		{
			unsigned int src = i < 4 ? j : 3 - j;
			qv[j].x = (qaws_scalar)p[2 * src], qv[j].y = (qaws_scalar)p[2 * src + 1];
		}
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = qv, d.control_point_count = 4;
		qaws_curve_create_bezier(&cv[i < 4 ? i : 4 + (3 - (i - 4))], &d);
	}
	for (i = 0; i < 8; i++) { qaws_surface_curve_create_uv(&e[i], s, cv[i]); pe[i] = e[i]; }
	Q[0].curves = pe; Q[0].curve_count = 4; Q[0].closed = 1;
	Q[1].curves = pe + 4; Q[1].curve_count = 4; Q[1].closed = 1;
	st = qaws_surface_clip(&reg, s, Q, NULL, 2, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_region_medial_axis(&m, reg, NULL);
	if (st == QAWS_STATUS_OK)
	{
		/* on the surface (twice the parameters) the middle circle has radius R + r, the axis radius R - r */
		ns = qaws_surface_medial_axis_get_segment_count(m);
		for (i = 0; i < ns; i++)
		{
			qaws_vec2 p[2];
			qaws_scalar rr[2];
			qaws_surface_medial_axis_get_segment(p, rr, m, i);
			for (q = 0; q < 2; q++)
			{
				double dx = 2 * ((double)p[q].x - cx), dy = 2 * ((double)p[q].y - cy);
				worst_d = fmax(worst_d, fabs(hypot(dx, dy) - (R + r)));
				worst_r = fmax(worst_r, fabs((double)rr[q] - (R - r)));
			}
		}
	}
	sprintf(msg, "plane, a ring of cubic circles: medial axis status %d, %u segments, off the middle circle %.2e, radius off %.2e", (int)st, ns, worst_d, worst_r);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && ns > 20 && worst_d < 5e-3 && worst_r < 5e-3, msg);
	qaws_surface_medial_axis_destroy(m);
	qaws_surface_region_destroy(reg);
	for (i = 0; i < 8; i++) { qaws_surface_curve_destroy(e[i]); qaws_curve_destroy(cv[i]); }
	qaws_surface_destroy(s);
}

int test_106_surface_medial_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 106: medial axes of regions on surfaces\n");
	test_sphere();
	test_cylinder();
	test_wavy();
	test_mitered();
	test_mitered_split();
	test_plane();
	test_plane_ring();
	test_weighted();
	test_progress();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
