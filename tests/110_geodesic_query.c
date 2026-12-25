/*
 * Test 110: geodesic queries on a surface (qaws_surface_distance,
 * qaws_surface_curve_closest_point, qaws_surface_curve_intersect,
 * qaws_surface_curve_closest_points, qaws_surface_region_distance)
 *
 *   - a sphere: the distance between two points against the great circle;
 *     a point's distance to a geodesic against the angle to its plane; two
 *     geodesics' crossing against the great circles' meeting (closest
 *     points then 0); a point's signed distance to a geodesic disk outside
 *     and inside against the distance to its centre less the radius
 *   - a cylinder: two geodesic segments apart, their closest distance
 *     against the unrolled segments'
 *   - shortest paths round a disk on a plate and on a cylinder against the
 *     taut string (unrolled)
 *   - shortest paths ending on a patch's domain corners, flat and saddle
 *   - the logarithmic map (qaws_surface_log): a sphere against great circles, from and to its poles too; a cylinder
 *     unrolled; a torus against the distances above; a wavy patch by the exponential map back to every point
 *   - averages of points (qaws_surface_find_center): a sphere's by closed forms, a torus and a patch against places about and all over
 */

#include "test_common.h"
#include "test_progress.h"
#include "qaws_surface_region.h"
#include "qaws_surface_revolution.h"
#include "qaws_bezier.h"
#include "qaws_surface_bilinear.h"
#include "reference/110_torus_distance.h"
#include <math.h>
#include <string.h>

#define GQ_PI 3.14159265358979323846
#define GQ_F32 (sizeof(qaws_scalar) == 4)

static qaws_vec2 gq_uv(double u, double v)
{
	qaws_vec2 p;
	p.x = (qaws_scalar)u; p.y = (qaws_scalar)v;
	return p;
}

static void gq_at(qaws_surface const* s, double u, double v, double* x)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof(r));
	qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION);
	x[0] = r.position.x; x[1] = r.position.y; x[2] = r.position.z;
}

static double gq_dot(double const* a, double const* b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static void gq_cross(double const* a, double const* b, double* c)
{
	c[0] = a[1] * b[2] - a[2] * b[1]; c[1] = a[2] * b[0] - a[0] * b[2]; c[2] = a[0] * b[1] - a[1] * b[0];
}

/* the point's distance to the segment ab in the plane */
static double gq_seg(double const* a, double const* b, double const* p)
{
	double dx = b[0] - a[0], dy = b[1] - a[1], t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy);
	if (t < 0) t = 0;
	if (t > 1) t = 1;
	return hypot(a[0] + t * dx - p[0], a[1] + t * dy - p[1]);
}

static void test_sphere(void)
{
	double R = 1.3, tol = GQ_F32 ? 1e-5 : 1e-9;
	double A[2] = { 0.1, 0.4 }, B[2] = { 0.3, 0.65 }, X[2] = { 0.25, 0.35 }, C[2] = { 0.12, 0.62 }, D[2] = { 0.3, 0.38 };
	double a3[3], b3[3], x3[3], c3[3], d3[3], n[3], m[3], k[3], kn, p3[3], ref, off;
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_surface_revolution_desc rd;
	qaws_curve* prof = NULL;
	qaws_surface* s = NULL;
	qaws_surface_curve *ab = NULL, *cd = NULL;
	qaws_surface_crossing xs[4];
	qaws_scalar d = 0, d2 = 1;
	unsigned int nx = 0;
	qaws_status st;
	char msg[300];
	memset(&g, 0, sizeof(g));
	g.radius = (qaws_scalar)R; g.angle_start = (qaws_scalar)(-GQ_PI / 2); g.angle_end = (qaws_scalar)(GQ_PI / 2);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&prof, &ad);
	memset(&rd, 0, sizeof(rd));
	rd.profile = prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	gq_at(s, A[0], A[1], a3); gq_at(s, B[0], B[1], b3); gq_at(s, X[0], X[1], x3); gq_at(s, C[0], C[1], c3); gq_at(s, D[0], D[1], d3);
	st = qaws_surface_distance(&d, s, gq_uv(A[0], A[1]), gq_uv(B[0], B[1]), 0);
	ref = R * acos(gq_dot(a3, b3) / (R * R));
	sprintf(msg, "geodesic distance on a sphere against the great circle: %.2g (status %d)", fabs((double)d - ref), (int)st);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs((double)d - ref) <= tol, msg);
	qaws_surface_curve_create_geodesic(&ab, s, gq_uv(A[0], A[1]), gq_uv(B[0], B[1]), 0);
	qaws_surface_curve_create_geodesic(&cd, s, gq_uv(C[0], C[1]), gq_uv(D[0], D[1]), 0);
	gq_cross(a3, b3, n);
	st = qaws_surface_curve_closest_point(NULL, NULL, &d, ab, gq_uv(X[0], X[1]), 0);
	ref = R * asin(fabs(gq_dot(n, x3)) / (sqrt(gq_dot(n, n)) * R));
	sprintf(msg, "a point's distance to a geodesic on a sphere against the angle to its plane: %.2g (status %d)", fabs((double)d - ref), (int)st);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs((double)d - ref) <= tol, msg);
	st = qaws_surface_curve_intersect(xs, &nx, ab, cd, 4);
	gq_cross(c3, d3, m); gq_cross(n, m, k); kn = sqrt(gq_dot(k, k));
	off = 1;
	if (nx)
	{
		gq_at(s, xs[0].point.x, xs[0].point.y, p3);
		off = fmin(sqrt(pow(p3[0] - R * k[0] / kn, 2) + pow(p3[1] - R * k[1] / kn, 2) + pow(p3[2] - R * k[2] / kn, 2)),
			sqrt(pow(p3[0] + R * k[0] / kn, 2) + pow(p3[1] + R * k[1] / kn, 2) + pow(p3[2] + R * k[2] / kn, 2)));
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_curve_closest_points(NULL, NULL, NULL, NULL, &d2, ab, cd, 0);
	sprintf(msg, "two geodesics on a sphere: %u crossing, off the great circles' meeting %.2g, closest distance %.2g (status %d)", nx, off, (double)d2, (int)st);
	TEST_ASSERT(st == QAWS_STATUS_OK && nx == 1 && off <= (GQ_F32 ? 1e-4 : 1e-8) && d2 == 0, msg);
	{
		/* a geodesic disk about A, radius 0.3 */
		qaws_surface_curve* cc = NULL;
		qaws_surface_curve const* pc[1];
		qaws_surface_path pp;
		qaws_surface_region* rg = NULL;
		double Y[2] = { 0.2, 0.5 }, Z[2] = { 0.11, 0.42 }, y3[3], z3[3], ry, rz;
		qaws_scalar dy = 0, dz = 0;
		qaws_status s1, s2;
		qaws_surface_curve_create_geodesic_arc(&cc, s, gq_uv(A[0], A[1]), (qaws_scalar)0.3, 0, (qaws_scalar)(2 * GQ_PI), 0);
		pc[0] = cc;
		pp.curves = pc; pp.curve_count = 1; pp.closed = 1;
		qaws_surface_clip(&rg, s, &pp, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
		gq_at(s, Y[0], Y[1], y3); gq_at(s, Z[0], Z[1], z3);
		s1 = qaws_surface_region_distance(&dy, NULL, rg, gq_uv(Y[0], Y[1]), 0);
		s2 = qaws_surface_region_distance(&dz, NULL, rg, gq_uv(Z[0], Z[1]), 0);
		ry = R * acos(gq_dot(a3, y3) / (R * R)) - 0.3;
		rz = R * acos(gq_dot(a3, z3) / (R * R)) - 0.3;
		sprintf(msg, "signed distance to a geodesic disk, outside %.2g and inside %.2g off (status %d %d)", fabs((double)dy - ry), fabs((double)dz - rz), (int)s1, (int)s2);
		TEST_ASSERT(s1 == QAWS_STATUS_OK && s2 == QAWS_STATUS_OK && dy > 0 && dz < 0 && fabs((double)dy - ry) <= (GQ_F32 ? 1e-5 : 1e-8) &&
			fabs((double)dz - rz) <= (GQ_F32 ? 2e-5 : 1e-8), msg);
		qaws_surface_region_destroy(rg);
		qaws_surface_curve_destroy(cc);
	}
	qaws_surface_curve_destroy(ab); qaws_surface_curve_destroy(cd);
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

static void test_cylinder(void)
{
	/* radius 0.5, height pi: unrolled, (pi u, pi v) up to a reflection */
	qaws_bezier_desc bd;
	qaws_scalar cp[4];
	qaws_surface_revolution_desc rd;
	qaws_curve* line = NULL;
	qaws_surface* cy = NULL;
	qaws_surface_curve *e = NULL, *f = NULL;
	double a[2] = { 0.1, 0.2 }, b[2] = { 0.45, 0.35 }, c[2] = { 0.2, 0.6 }, dd[2] = { 0.55, 0.45 }, ua[2], ub[2], uc[2], ud[2], ref;
	qaws_scalar d = 0;
	qaws_status st;
	unsigned int i;
	char msg[200];
	cp[0] = (qaws_scalar)0.5; cp[1] = 0; cp[2] = (qaws_scalar)0.5; cp[3] = (qaws_scalar)-GQ_PI;
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	qaws_curve_create_bezier(&line, &bd);
	memset(&rd, 0, sizeof(rd));
	rd.profile = line; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&cy, &rd);
	qaws_surface_curve_create_geodesic(&e, cy, gq_uv(a[0], a[1]), gq_uv(b[0], b[1]), 0);
	qaws_surface_curve_create_geodesic(&f, cy, gq_uv(c[0], c[1]), gq_uv(dd[0], dd[1]), 0);
	for (i = 0; i < 2; i++) { ua[i] = GQ_PI * a[i]; ub[i] = GQ_PI * b[i]; uc[i] = GQ_PI * c[i]; ud[i] = GQ_PI * dd[i]; }
	ref = fmin(fmin(gq_seg(ua, ub, uc), gq_seg(ua, ub, ud)), fmin(gq_seg(uc, ud, ua), gq_seg(uc, ud, ub)));
	st = qaws_surface_curve_closest_points(NULL, NULL, NULL, NULL, &d, e, f, 0);
	sprintf(msg, "two geodesic segments on a cylinder: closest distance against the unrolled segments' %.2g (status %d)", fabs((double)d - ref), (int)st);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs((double)d - ref) <= (GQ_F32 ? 1e-5 : 1e-9), msg);
	qaws_surface_curve_destroy(e); qaws_surface_curve_destroy(f);
	qaws_surface_destroy(cy);
	qaws_curve_destroy(line);
}

/* the taut length from a to b round the circle of radius R at the origin */
static double gq_taut(double ax, double ay, double bx, double by, double R)
{
	double da = hypot(ax, ay), db = hypot(bx, by), d = fabs(atan2(ay, ax) - atan2(by, bx)), cr;
	if (d > GQ_PI) d = 2 * GQ_PI - d;
	cr = fabs(ax * by - ay * bx) / hypot(bx - ax, by - ay);
	if (cr >= R || (ax * (bx - ax) + ay * (by - ay)) * (bx * (bx - ax) + by * (by - ay)) > 0)
		return hypot(bx - ax, by - ay);
	return sqrt(da * da - R * R) + sqrt(db * db - R * R) + R * (d - acos(R / da) - acos(R / db));
}

static qaws_surface_region* gq_disk(qaws_surface const* s, double u, double v, double r, qaws_surface_curve** keep)
{
	qaws_surface_curve const* pc[1];
	qaws_surface_path pp;
	qaws_surface_region* rg = NULL;
	qaws_surface_curve_create_geodesic_arc(keep, s, gq_uv(u, v), (qaws_scalar)r, 0, (qaws_scalar)(2 * GQ_PI), 0);
	pc[0] = *keep;
	pp.curves = pc; pp.curve_count = 1; pp.closed = 1;
	qaws_surface_clip(&rg, s, &pp, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	return rg;
}

static void test_shortest_round(void)
{
	/* a disk in the way on a plate and on a cylinder (unrolled: the taut string) */
	qaws_surface_bilinear_desc d;
	qaws_bezier_desc bd;
	qaws_surface_revolution_desc rd;
	qaws_scalar cp[4];
	qaws_curve* line = NULL;
	qaws_surface *plate = NULL, *cy = NULL;
	qaws_surface_curve *k1 = NULL, *k2 = NULL, *c1 = NULL, *c2 = NULL;
	qaws_surface_region *r1, *r2;
	qaws_scalar L1 = 0, L2 = 0;
	qaws_status s1, s2;
	double t1 = gq_taut(-1.2, 0.3, 0.9, 0.2, 0.5), t2 = gq_taut(GQ_PI * -0.15, GQ_PI * -0.05, GQ_PI * 0.15, GQ_PI * 0.05, 0.3), tol = GQ_F32 ? 5e-5 : 1e-8;
	char msg[300];
	memset(&d, 0, sizeof(d));
	d.p00.x = -2; d.p00.y = -2; d.p10.x = 2; d.p10.y = -2; d.p01.x = -2; d.p01.y = 2; d.p11.x = 2; d.p11.y = 2;
	qaws_surface_create_bilinear(&plate, &d);
	cp[0] = (qaws_scalar)0.5; cp[1] = 0; cp[2] = (qaws_scalar)0.5; cp[3] = (qaws_scalar)-GQ_PI;
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	qaws_curve_create_bezier(&line, &bd);
	memset(&rd, 0, sizeof(rd));
	rd.profile = line; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&cy, &rd);
	r1 = gq_disk(plate, 0.5, 0.5, 0.5, &k1);
	r2 = gq_disk(cy, 0.5, 0.5, 0.3, &k2);
	s1 = qaws_surface_curve_create_shortest_path(&c1, plate, r1, gq_uv((-1.2 + 2) / 4, (0.3 + 2) / 4), gq_uv((0.9 + 2) / 4, (0.2 + 2) / 4), 0, NULL);
	s2 = qaws_surface_curve_create_shortest_path(&c2, cy, r2, gq_uv(0.35, 0.45), gq_uv(0.65, 0.55), 0, NULL);
	if (c1) qaws_surface_curve_get_length(&L1, c1);
	if (c2) qaws_surface_curve_get_length(&L2, c2);
	sprintf(msg, "shortest paths round a disk, on a plate %.2g and on a cylinder %.2g off the taut string (status %d %d)",
		fabs((double)L1 - t1), fabs((double)L2 - t2), (int)s1, (int)s2);
	TEST_ASSERT(s1 == QAWS_STATUS_OK && s2 == QAWS_STATUS_OK && fabs((double)L1 - t1) <= tol && fabs((double)L2 - t2) <= tol, msg);
	qaws_surface_curve_destroy(c1); qaws_surface_curve_destroy(c2);
	qaws_surface_region_destroy(r1); qaws_surface_region_destroy(r2);
	qaws_surface_curve_destroy(k1); qaws_surface_curve_destroy(k2);
	qaws_surface_destroy(plate); qaws_surface_destroy(cy);
	qaws_curve_destroy(line);
}

/* progress (qaws_progress): the shortest path round a disk on a plate reports the shell path's stages in order and has
   the same length as without; cancelled at the first poll, a quarter, half and the last of its polls:
   QAWS_STATUS_CANCELLED and no curve */
static void test_progress(void)
{
	qaws_surface_bilinear_desc d;
	qaws_surface* plate = NULL;
	qaws_surface_curve *k1 = NULL, *c = NULL, *cp = NULL;
	qaws_surface_region* r1;
	qaws_progress pr;
	qaws_scalar L = 0, Lp = 0;
	qaws_vec2 p0 = gq_uv((-1.2 + 2) / 4, (0.3 + 2) / 4), p1 = gq_uv((0.9 + 2) / 4, (0.2 + 2) / 4);
	tp_log log;
	qaws_status st, sp;
	unsigned int k, cancelled = 0, polls;
	int at[4];
	char msg[300];
	memset(&d, 0, sizeof(d));
	d.p00.x = -2; d.p00.y = -2; d.p10.x = 2; d.p10.y = -2; d.p01.x = -2; d.p01.y = 2; d.p11.x = 2; d.p11.y = 2;
	qaws_surface_create_bilinear(&plate, &d);
	r1 = gq_disk(plate, 0.5, 0.5, 0.5, &k1);
	sp = qaws_surface_curve_create_shortest_path(&cp, plate, r1, p0, p1, 0, NULL);
	tp_attach(&pr, &log, 0);
	st = qaws_surface_curve_create_shortest_path(&c, plate, r1, p0, p1, 0, &pr);
	if (c) qaws_surface_curve_get_length(&L, c);
	if (cp) qaws_surface_curve_get_length(&Lp, cp);
	polls = (unsigned int)log.polls;
	sprintf(msg, "shortest path progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; length as without: %d (%s, %s)",
		log.reports, log.bad, log.open, log.stage, polls, L == Lp && L > 0, qaws_status_to_string(st), qaws_status_to_string(sp));
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && sp == QAWS_STATUS_OK && L == Lp && L > 0 && log.bad == 0 && !log.open && log.stage == 2 && polls >= 2, msg);
	qaws_surface_curve_destroy(c);
	qaws_surface_curve_destroy(cp);
	at[0] = 1; at[1] = polls >= 4 ? (int)polls / 4 : 1; at[2] = polls >= 2 ? (int)polls / 2 : 1; at[3] = (int)polls;
	for (k = 0; k < 4; k++)
	{
		c = NULL;
		tp_attach(&pr, &log, at[k]);
		st = qaws_surface_curve_create_shortest_path(&c, plate, r1, p0, p1, 0, &pr);
		cancelled += st == QAWS_STATUS_CANCELLED && !c;
		qaws_surface_curve_destroy(c);
	}
	sprintf(msg, "shortest path cancelled at polls 1, %d, %d, %d of %u: %u of 4 with no curve", at[1], at[2], at[3], polls, cancelled);
	printf("  %s\n", msg);
	TEST_ASSERT(cancelled == 4, msg);
	qaws_surface_region_destroy(r1);
	qaws_surface_curve_destroy(k1);
	qaws_surface_destroy(plate);
}

static void test_torus_shortest(void)
{
	/* the torus R = 1, r = 0.35: the global shortest geodesics (Mathematica,
	   shooting from 360 first angles), which the chord does not always lead to */
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_surface_revolution_desc rd;
	qaws_curve* prof = NULL;
	qaws_surface* s = NULL;
	unsigned int i, bad = 0;
	double worst = 0;
	char msg[200];
	memset(&g, 0, sizeof(g));
	g.center[0] = 1; g.radius = (qaws_scalar)0.35; g.angle_start = 0; g.angle_end = (qaws_scalar)(2 * GQ_PI);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&prof, &ad);
	memset(&rd, 0, sizeof(rd));
	rd.profile = prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	for (i = 0; i < 4; i++)
	{
		qaws_surface_curve* c = NULL;
		qaws_scalar L = 0;
		double const* p = g110_torus_pairs[i];
		if (qaws_surface_curve_create_shortest_path(&c, s, NULL, gq_uv(p[0], p[1]), gq_uv(p[2], p[3]), 0, NULL) != QAWS_STATUS_OK)
		{
			bad++;
			continue;
		}
		qaws_surface_curve_get_length(&L, c);
		worst = fmax(worst, fabs((double)L - g110_torus_distance[i]));
		qaws_surface_curve_destroy(c);
	}
	sprintf(msg, "torus: shortest paths of four pairs against the global geodesic distances (Mathematica): %u failed, %.2g off", bad, worst);
	TEST_ASSERT(bad == 0 && worst <= (GQ_F32 ? 1e-4 : 1e-8), msg);
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

static void test_corner_shortest(void)
{
	/* ends on the domain's corners (part of the surface): the flat patch 2 by 1 corner to corner sqrt(5),
	   from inside to a corner 0.9 sqrt(5); the saddle (corner (1,1) raised 0.8) both diagonals, each
	   between its chord (sqrt(5.64), sqrt(5)) and the length of the straight line in (u, v) (2.41439, 2.28289) */
	static double const z[2] = { 0, 0.8 }, ends[3][4] = { { 0, 0, 1, 1 }, { 0, 1, 1, 0 }, { 0.1, 0.1, 1, 1 } };
	unsigned int i, j, bad = 0;
	double flat[3] = { 0, 0, 0 }, sad[2] = { 0, 0 }, tl = GQ_F32 ? 1e-3 : 1e-5;
	char msg[240];
	for (i = 0; i < 2; i++)
	{
		qaws_surface_bilinear_desc bd;
		qaws_surface* s = NULL;
		memset(&bd, 0, sizeof(bd));
		bd.p10.x = 2; bd.p01.y = 1; bd.p11.x = 2; bd.p11.y = 1; bd.p11.z = (qaws_scalar)z[i];
		qaws_surface_create_bilinear(&s, &bd);
		for (j = 0; j < 3; j++)
		{
			qaws_surface_curve* c = NULL;
			qaws_scalar L = 0;
			if (qaws_surface_curve_create_shortest_path(&c, s, NULL, gq_uv(ends[j][0], ends[j][1]), gq_uv(ends[j][2], ends[j][3]),
				(qaws_scalar)1e-7, NULL) != QAWS_STATUS_OK)
			{
				bad++;
				continue;
			}
			qaws_surface_curve_get_length(&L, c);
			if (i == 0) flat[j] = (double)L;
			else if (j < 2) sad[j] = (double)L;
			qaws_surface_curve_destroy(c);
		}
		qaws_surface_destroy(s);
	}
	sprintf(msg, "corners: %u failed; flat %.9f %.9f (sqrt 5), %.9f (0.9 sqrt 5); saddle %.6f %.6f", bad, flat[0], flat[1], flat[2], sad[0], sad[1]);
	TEST_ASSERT(bad == 0 && fabs(flat[0] - sqrt(5.0)) <= tl && fabs(flat[1] - sqrt(5.0)) <= tl
		&& fabs(flat[2] - 0.9 * sqrt(5.0)) <= tl && sad[0] > sqrt(5.64) && sad[0] < 2.41439 && sad[1] > sqrt(5.0)
		&& sad[1] < 2.28289, msg);
}

static qaws_surface* gq_round(double cx, double r, double a0, double a1, qaws_curve** prof)
{
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_surface_revolution_desc rd;
	qaws_surface* s = NULL;
	memset(&g, 0, sizeof(g));
	g.center[0] = (qaws_scalar)cx; g.radius = (qaws_scalar)r; g.angle_start = (qaws_scalar)a0; g.angle_end = (qaws_scalar)a1;
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(prof, &ad);
	memset(&rd, 0, sizeof(rd));
	rd.profile = *prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	return s;
}

/* how far from q the exponential map of x y lands, in space */
static double gq_back(qaws_surface const* s, qaws_vec2 p, qaws_vec2 xy, qaws_vec2 q)
{
	qaws_scalar g[3];
	qaws_vec2 d, e;
	double E, F, det, x[3], y[3], L = hypot((double)xy.x, (double)xy.y);
	if (!isfinite(L) || qaws_surface_get_metric(g, NULL, s, p.x, p.y) != QAWS_STATUS_OK)
		return 1e300;
	E = g[0]; F = g[1]; det = E * g[2] - F * F;
	d.x = (qaws_scalar)((double)xy.x / sqrt(E) - (double)xy.y * F / sqrt(E * det));
	d.y = (qaws_scalar)((double)xy.y * E / sqrt(E * det));
	if (qaws_surface_exp(&e, NULL, s, p, d, (qaws_scalar)L, 0) != QAWS_STATUS_OK)
		return 1e300;
	gq_at(s, e.x, e.y, x); gq_at(s, q.x, q.y, y);
	return sqrt((x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]) + (x[2] - y[2]) * (x[2] - y[2]));
}

static void test_log(void)
{
	enum { N = 12 };
	double const tol = GQ_F32 ? 2e-4 : 1e-8, R = 1.3;
	qaws_vec2 q[N * N], xy[N * N];
	qaws_curve* prof = NULL;
	qaws_surface* s = gq_round(0, R, -GQ_PI / 2, GQ_PI / 2, &prof);
	unsigned int i, k;
	char msg[260];
	/* the sphere: from three places, a pole and places ever closer to one, the direction against the great circle's */
	for (k = 0; k < 7; k++)
	{
		static double const from[7][2] = { { 0.1, 0.4 }, { 0.97, 0.75 }, { 0.5, 0.06 }, { 0, 1 }, { 0.13, 0.99 }, { 0.3, 0.9999 }, { 0.53, 1e-3 } };
		qaws_range const ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
		double const lu = (double)ru.max_value - ru.min_value, lv = (double)rv.max_value - rv.min_value;
		qaws_vec2 const p = gq_uv(ru.min_value + lu * from[k][0], rv.min_value + lv * from[k][1]);
		double worst = 0, turned = 0, a[3], n[3], e1[3], e2[3];
		unsigned int lost = 0;
		qaws_surface_eval_result r;
		for (i = 0; i < N * N; i++)
			q[i] = gq_uv(ru.min_value + lu * ((i % N) + 0.37) / N, rv.min_value + lv * (i / N) / (N - 1));
		TEST_ASSERT(qaws_surface_log(xy, s, p, q, N * N, 0) == QAWS_STATUS_OK, "sphere: a log map");
		gq_at(s, p.x, p.y, a);
		memset(&r, 0, sizeof(r));
		qaws_surface_evaluate(&r, s, p.x, k == 3 ? (qaws_scalar)(rv.max_value - 0.01 * lv) : p.y, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		for (i = 0; i < 3; i++) n[i] = a[i] / R;
		/* (at the pole at v1 x is along the meridian u0, away from it) */
		if (k == 3) { e1[0] = -r.dv.x; e1[1] = -r.dv.y; e1[2] = 0; }
		else { e1[0] = r.du.x; e1[1] = r.du.y; e1[2] = r.du.z; }
		{
			double const l = sqrt(gq_dot(e1, e1));
			for (i = 0; i < 3; i++) e1[i] /= l;
		}
		gq_cross(n, e1, e2);
		{
			double du[3], dv[3], w[3];
			du[0] = r.du.x; du[1] = r.du.y; du[2] = r.du.z; dv[0] = r.dv.x; dv[1] = r.dv.y; dv[2] = r.dv.z;
			gq_cross(du, dv, w);
			if (k != 3 && gq_dot(w, n) < 0) for (i = 0; i < 3; i++) e2[i] = -e2[i];
		}
		for (i = 0; i < N * N; i++)
		{
			double b[3], x, y, l, d;
			gq_at(s, q[i].x, q[i].y, b);
			x = gq_dot(b, e1); y = gq_dot(b, e2); l = hypot(x, y);
			d = R * atan2(l, gq_dot(b, n));
			if (d > 0.95 * GQ_PI * R || d < 1e-3)
				continue;
			if (!isfinite((double)xy[i].x)) { lost++; continue; }
			worst = fmax(worst, fabs(hypot((double)xy[i].x, (double)xy[i].y) - d));
			turned = fmax(turned, hypot((double)xy[i].x - d * x / l, (double)xy[i].y - d * y / l));
		}
		sprintf(msg, "sphere from %u: log map against great circles, lengths %.2g off, places %.2g, %u lost", k, worst, turned, lost);
		TEST_ASSERT(lost == 0 && worst <= tol && turned <= 10 * tol, msg);
	}
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
	/* the torus: the shortest, not the chord's */
	{
		double worst = 0, back = 0;
		s = gq_round(1, 0.35, 0, 2 * GQ_PI, &prof);
		for (i = 0; i < 4; i++)
		{
			double const* t = g110_torus_pairs[i];
			qaws_vec2 const b = gq_uv(t[2], t[3]);
			qaws_vec2 o = gq_uv(HUGE_VAL, 0);
			qaws_surface_log(&o, s, gq_uv(t[0], t[1]), &b, 1, 0);
			worst = fmax(worst, fabs(hypot((double)o.x, (double)o.y) - g110_torus_distance[i]));
			back = fmax(back, gq_back(s, gq_uv(t[0], t[1]), o, b));
		}
		sprintf(msg, "torus: log map's lengths against the global distances %.2g off, the way back %.2g", worst, back);
		TEST_ASSERT(worst <= tol && back <= 10 * tol, msg);
		/* points close by asked for with one far off: straight there, not once round the ring */
		{
			qaws_range const ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
			double const lu = (double)ru.max_value - ru.min_value, lv = (double)rv.max_value - rv.min_value;
			qaws_vec2 const p = gq_uv(ru.min_value + 0.06 * lu, rv.min_value + 0.17 * lv);
			unsigned int bad = 0;
			q[0] = gq_uv(ru.min_value + 0.6 * lu, rv.min_value + 0.5 * lv);
			for (i = 1; i < N * N; i++)
			{
				double const a = 2.4 * i, d = 0.03 * i / (N * N);
				q[i] = gq_uv(p.x + d * lu * cos(a), p.y + d * lv * sin(a));
			}
			TEST_ASSERT(qaws_surface_log(xy, s, p, q, N * N, 0) == QAWS_STATUS_OK, "torus: a log map of points close by");
			for (i = 1; i < N * N; i++)
			{
				double a[3], b[3], d;
				gq_at(s, p.x, p.y, a); gq_at(s, q[i].x, q[i].y, b);
				d = sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
				bad += !(fabs(hypot((double)xy[i].x, (double)xy[i].y) - d) <= 0.05 * d + (GQ_F32 ? 1e-5 : 1e-9));
			}
			sprintf(msg, "torus: %u of %u points close by not reached straight", bad, N * N - 1);
			TEST_ASSERT(bad == 0, msg);
		}
		qaws_surface_destroy(s);
		qaws_curve_destroy(prof);
	}
	/* a wavy patch: back by the exponential map, no longer than the straight (u, v) way's geodesic */
	{
		qaws_vec3 cp[16];
		qaws_surface_bezier_desc d;
		qaws_vec2 const p = gq_uv(0.35, 0.45);
		double back = 0, longer = -1e300;
		unsigned int lost = 0;
		for (i = 0; i < 16; i++)
		{
			cp[i].x = (qaws_scalar)(i % 4); cp[i].y = (qaws_scalar)(i / 4);
			cp[i].z = (qaws_scalar)(i == 5 ? 3 : i == 10 ? 3 : i == 6 || i == 9 ? -2 : 0);
		}
		memset(&d, 0, sizeof(d));
		d.u_degree = 3; d.v_degree = 3; d.control_points = cp; d.u_point_count = 4; d.v_point_count = 4;
		s = NULL;
		qaws_surface_create_bezier(&s, &d);
		for (i = 0; i < N * N; i++)
			q[i] = gq_uv(0.02 + 0.96 * (i % N) / (N - 1), 0.02 + 0.96 * (i / N) / (N - 1));
		TEST_ASSERT(qaws_surface_log(xy, s, p, q, N * N, 0) == QAWS_STATUS_OK, "patch: a log map");
		for (i = 0; i < N * N; i++)
		{
			qaws_scalar l = 0;
			if (!isfinite((double)xy[i].x)) { lost++; continue; }
			back = fmax(back, gq_back(s, p, xy[i], q[i]));
			if (qaws_surface_distance(&l, s, p, q[i], 0) == QAWS_STATUS_OK)
				longer = fmax(longer, hypot((double)xy[i].x, (double)xy[i].y) - (double)l);
		}
		sprintf(msg, "patch: the exponential map of the log map %.2g off, %u lost, longer than the chord's geodesic by %.2g", back, lost, longer);
		TEST_ASSERT(lost == 0 && back <= 10 * tol && longer <= tol, msg);
		{
			qaws_vec2 o = gq_uv(1, 1);
			TEST_ASSERT(qaws_surface_log(&o, s, p, &p, 1, 0) == QAWS_STATUS_OK && o.x == 0 && o.y == 0, "patch: the point itself");
			TEST_ASSERT(qaws_surface_log(NULL, s, p, &p, 1, 0) == QAWS_STATUS_INVALID_ARGUMENT, "patch: no output");
		}
		qaws_surface_destroy(s);
	}
}

/* the sum of w d^power from p to the points */
static double gq_sum(qaws_surface const* s, qaws_vec2 p, qaws_vec2 const* q, qaws_scalar const* w, unsigned int n, unsigned int power)
{
	qaws_vec2 xy[16];
	double sum = 0;
	unsigned int i;
	if (qaws_surface_log(xy, s, p, q, n, 0) != QAWS_STATUS_OK)
		return HUGE_VAL;
	for (i = 0; i < n; i++)
		sum += (double)w[i] * pow(hypot((double)xy[i].x, (double)xy[i].y), power);
	return sum;
}

/* averages: two points of a sphere against the arc between them, four round its pole, the third-of-a-turn angles of a median;
   on a torus and a patch no place about nor anywhere on a grid sums to less */
static void test_center(void)
{
	double const tol = GQ_F32 ? 2e-3 : 1e-7, R = 1.3;
	qaws_curve* prof = NULL;
	qaws_surface* s = gq_round(0, R, -GQ_PI / 2, GQ_PI / 2, &prof);
	qaws_vec2 q[16], c, xy[16];
	qaws_scalar w[16], sum;
	unsigned int i, k, power;
	char msg[260];
	{
		qaws_range const ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
		double const lu = (double)ru.max_value - ru.min_value, lv = (double)rv.max_value - rv.min_value;
		double a[3], b[3], x[3], th, off = 0;
		q[0] = gq_uv(ru.min_value + 0.95 * lu, rv.min_value + 0.4 * lv); q[1] = gq_uv(ru.min_value + 0.2 * lu, rv.min_value + 0.8 * lv);
		w[0] = 1; w[1] = 3;
		TEST_ASSERT(qaws_surface_find_center(&c, &sum, s, q, w, 2, 2, 0) == QAWS_STATUS_OK, "sphere: a mean");
		gq_at(s, q[0].x, q[0].y, a); gq_at(s, q[1].x, q[1].y, b); gq_at(s, c.x, c.y, x);
		th = acos(gq_dot(a, b) / (R * R));
		for (i = 0; i < 3; i++)
			off = fmax(off, fabs(x[i] - (sin(0.25 * th) * a[i] + sin(0.75 * th) * b[i]) / sin(th)));
		sprintf(msg, "sphere: two points' mean %.2g off the arc's, its sum %.2g", off, fabs((double)sum - 0.75 * R * R * th * th));
		TEST_ASSERT(off <= tol && fabs((double)sum - 0.75 * R * R * th * th) <= tol, msg);
		for (i = 0; i < 4; i++)
			q[i] = gq_uv(ru.min_value + (0.1 + 0.25 * i) * lu, rv.min_value + 0.8 * lv), w[i] = 1;
		for (power = 1; power <= 2; power++)
		{
			TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, NULL, 4, power, 0) == QAWS_STATUS_OK, "sphere: about a pole");
			gq_at(s, c.x, c.y, x);
			sprintf(msg, "sphere: power %u of four points round the pole %.2g off it", power, hypot(x[0], x[1]));
			TEST_ASSERT(hypot(x[0], x[1]) <= tol && x[2] > 0, msg);
		}
		q[0] = gq_uv(ru.min_value + 0.1 * lu, rv.min_value + 0.4 * lv); q[1] = gq_uv(ru.min_value + 0.3 * lu, rv.min_value + 0.45 * lv);
		q[2] = gq_uv(ru.min_value + 0.18 * lu, rv.min_value + 0.7 * lv);
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, NULL, 3, 1, 0) == QAWS_STATUS_OK, "sphere: a median");
		qaws_surface_log(xy, s, c, q, 3, 0);
		for (off = 0, i = 0; i < 3; i++)
		{
			double const l = hypot((double)xy[i].x, (double)xy[i].y), m = hypot((double)xy[(i + 1) % 3].x, (double)xy[(i + 1) % 3].y);
			off = fmax(off, fabs(((double)xy[i].x * xy[(i + 1) % 3].x + (double)xy[i].y * xy[(i + 1) % 3].y) / (l * m) + 0.5));
		}
		sprintf(msg, "sphere: a median's cosines %.2g off a third of a turn", off);
		TEST_ASSERT(off <= 10 * tol, msg);
		w[1] = 5; w[0] = w[2] = 1;
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, w, 3, 1, 0) == QAWS_STATUS_OK && c.x == q[1].x && c.y == q[1].y, "sphere: a heavy point holds the median");
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, w, 0, 1, 0) == QAWS_STATUS_INVALID_ARGUMENT, "no point");
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, w, 3, 3, 0) == QAWS_STATUS_INVALID_ARGUMENT, "power 3");
		w[1] = -1;
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, w, 3, 2, 0) == QAWS_STATUS_INVALID_ARGUMENT, "a negative weight");
		w[0] = w[1] = w[2] = 0;
		TEST_ASSERT(qaws_surface_find_center(&c, NULL, s, q, w, 3, 2, 0) == QAWS_STATUS_INVALID_ARGUMENT, "no weight");
	}
	qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
	prof = NULL;
	for (k = 0; k < 2; k++)
	{
		qaws_vec3 cp[16];
		qaws_surface_bezier_desc d;
		qaws_range ru, rv;
		double lu, lv;
		if (k == 0)
			s = gq_round(1, 0.35, 0, 2 * GQ_PI, &prof);
		else
		{
			for (i = 0; i < 16; i++)
			{
				cp[i].x = (qaws_scalar)(i % 4); cp[i].y = (qaws_scalar)(i / 4);
				cp[i].z = (qaws_scalar)(i == 5 ? 3 : i == 10 ? 3 : i == 6 || i == 9 ? -2 : 0);
			}
			memset(&d, 0, sizeof(d));
			d.u_degree = 3; d.v_degree = 3; d.control_points = cp; d.u_point_count = 4; d.v_point_count = 4;
			s = NULL;
			qaws_surface_create_bezier(&s, &d);
		}
		ru = qaws_surface_get_u_range(s); rv = qaws_surface_get_v_range(s);
		lu = (double)ru.max_value - ru.min_value; lv = (double)rv.max_value - rv.min_value;
		for (i = 0; i < 9; i++)
		{
			/* on the torus about the seams, both ways */
			double const u = k ? 0.15 + 0.7 * fmod(0.618 * i + 0.1, 1) : fmod(0.9 + 0.3 * fmod(0.618 * i, 1), 1);
			double const v = k ? 0.15 + 0.7 * fmod(0.414 * i + 0.3, 1) : fmod(0.85 + 0.4 * fmod(0.414 * i, 1), 1);
			q[i] = gq_uv(ru.min_value + u * lu, rv.min_value + v * lv);
			w[i] = (qaws_scalar)(1 + i % 3);
		}
		for (power = 1; power <= 2; power++)
		{
			double about = HUGE_VAL, grid = HUGE_VAL;
			TEST_ASSERT(qaws_surface_find_center(&c, &sum, s, q, w, 9, power, 0) == QAWS_STATUS_OK, "an average");
			for (i = 0; i < 8; i++)
				about = fmin(about, gq_sum(s, gq_uv(c.x + (i % 2 ? 1e-2 : 1e-3) * lu * cos(0.79 * i), c.y + (i % 2 ? 1e-2 : 1e-3) * lv * sin(0.79 * i)), q, w, 9, power));
			for (i = 0; i < 25; i++)
				grid = fmin(grid, gq_sum(s, gq_uv(ru.min_value + lu * ((i % 5) + 0.5) / 5, rv.min_value + lv * ((i / 5) + 0.5) / 5), q, w, 9, power));
			sprintf(msg, "%s: power %u at (%.4f, %.4f) sums to %.9g; about it %.9g, on a grid %.9g", k ? "patch" : "torus", power, (double)c.x, (double)c.y, (double)sum, about, grid);
			TEST_ASSERT((double)sum <= about * (1 + (GQ_F32 ? 1e-6 : 1e-12)) && (double)sum <= grid, msg);
		}
		qaws_surface_destroy(s);
		if (prof) qaws_curve_destroy(prof);
		prof = NULL;
	}
}

int test_110_geodesic_query_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 110: geodesic queries\n");
	test_sphere();
	test_cylinder();
	test_shortest_round();
	test_torus_shortest();
	test_corner_shortest();
	test_log();
	test_center();
	test_progress();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
