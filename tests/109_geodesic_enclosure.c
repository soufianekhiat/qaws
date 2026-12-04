/*
 * Test 109: validated enclosures of geodesics on polynomial surfaces
 * (qaws_surface_geodesic_enclose, qaws_geodesic_enclosure_cross)
 *
 *   - a parabolic cylinder z = x^2 (Bezier, degree 2 x 1): developable, its
 *     geodesics straight once unrolled by arc length; the end box holds the
 *     closed form's end
 *   - a plane with a non-uniform bicubic parametrization: geodesics
 *     straight in space; the end box holds the closed form's end
 *   - a bicubic B-spline bump with interior knots: the end box holds the
 *     float geodesic's end (f64)
 *   - crossings on the bump: one certified, its box holding the float
 *     geodesics' crossing (f64); none for a pair apart
 *   - a biquadratic B-spline egg crate, only C1 at its inner knots (the
 *     second derivatives jump there): geodesics across several knot lines
 *     and through a knot corner, the end boxes holding the accurate
 *     geodesics' ends; one leaving the domain refused
 *   - a biquadratic B-spline symmetric about its knot line u = 0.5 (S_uu
 *     jumping across it): the line, a geodesic, run along both ways across
 *     v's three knot lines, the ends by its arc length inside the end boxes
 *   - a NURBS hemisphere (rational, its double knots C1 by its weights):
 *     great circles across the knot lines, the closed form's ends inside
 *     the end boxes; a spherical triangle's area bounded round Girard's;
 *     across its seam u = 0 = 1: a great circle's end (its box a period
 *     over), and two great circles' crossing there, from either side,
 *     also certified as an arrangement; a spherical triangle over it, its
 *     area bounded round Girard's; a triangle round the pole (its chain
 *     round the closed direction, no region's boundary) refused
 *   - surfaces of revolution: a cylinder (a straight profile; its geodesics
 *     straight in (u, v)) round its seam, the line's end inside the end
 *     box; a torus of a NURBS circle (closed both ways) across both seams,
 *     the accurate geodesic's end inside; of arcs: a sphere's zone (its
 *     great circles' ends, (u, v) in closed form, inside) and a torus of a
 *     whole circle across both seams; the whole sphere of a half circle,
 *     through its north pole (a meridian over it, a great circle by it, one
 *     from it), the closed form's ends inside, and one ending at it (its
 *     box every u, reaching the pole); the NURBS hemisphere's pole alike;
 *     over a NURBS half-ellipsoid's pole (a quadric's cap, no sphere's), four
 *     geodesics' ends by RK4 on the implicit ellipsoid inside, two of them
 *     along knot lines; over a B-spline dome's pole (on no quadric, only G1),
 *     its mirror meridian's end by the arc length and two by the pole by RK4
 *     in (u, v) inside, and alike on a dome quadratic in u (its knots C1
 *     lines through the pole), a meridian along one too; over the pole of a revolution of a cubic Bezier
 *     profile, a meridian's end by the arc length and two by RK4 inside;
 *     cones' apexes (of revolution, of a B-spline): a meridian into one
 *     refused, one passing it inside its box;
 *     crossings at poles certified: two meridians at the pole (a box
 *     reaching it), a meridian and a great circle by it (the true point
 *     inside), the hemisphere's two meridians; a spherical triangle with a
 *     corner by the pole certified (its corners met in the cap chart) and
 *     its area bounded round Girard's
 *   - refusals: a surface of revolution of a Hermite profile (unsupported), a geodesic leaving
 *     the domain, a double knot whose sides meet at a kink (one meeting
 *     with the same tangent taken), a profile of arcs round a corner (one
 *     joined with the same tangent taken), a NURBS double knot whose
 *     weights break its tangent
 */

#include "test_common.h"
#include "test_progress.h"
#include "qaws_surface_region.h"
#include "qaws_surface_bezier.h"
#include "qaws_surface_bspline.h"
#include "qaws_surface_bilinear.h"
#include "qaws_surface_nurbs.h"
#include "qaws_surface_revolution.h"
#include "qaws_inspect.h"
#include "qaws_bezier.h"
#include "qaws_nurbs.h"
#include "qaws_hermite.h"
#include <math.h>
#include <string.h>

#define GET_F32 (sizeof(qaws_scalar) == 4)

static qaws_vec2 get_uv(double u, double v)
{
	qaws_vec2 p;
	p.x = (qaws_scalar)u; p.y = (qaws_scalar)v;
	return p;
}

static int get_inside(qaws_geodesic_enclosure const* e, double u, double v, double* side)
{
	qaws_vec2 lo, hi;
	qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, e);
	*side = fmax((double)(hi.x - lo.x), (double)(hi.y - lo.y));
	return u >= (double)lo.x && u <= (double)hi.x && v >= (double)lo.y && v <= (double)hi.y;
}

/* arc length along z = x^2 from 0 */
static double get_sx(double x) { return 0.5 * x * sqrt(1 + 4 * x * x) + 0.25 * asinh(2 * x); }

static double get_bez3(double const* c, double u)
{
	double a = 1 - u;
	return a * a * a * c[0] + 3 * a * a * u * c[1] + 3 * a * u * u * c[2] + u * u * u * c[3];
}

static double get_dbez3(double const* c, double u)
{
	double a = 1 - u;
	return 3 * (a * a * (c[1] - c[0]) + 2 * a * u * (c[2] - c[1]) + u * u * (c[3] - c[2]));
}

static double get_inv3(double const* c, double X)
{
	double lo = 0, hi = 1;
	unsigned int i;
	for (i = 0; i < 200; i++)
	{
		double m = 0.5 * (lo + hi);
		if (get_bez3(c, m) < X) lo = m; else hi = m;
	}
	return 0.5 * (lo + hi);
}

static void test_closed_forms(void)
{
	char msg[300];
	{
		/* x = -1 + 2u, y = -1 + 2v, z = x^2 */
		static double const xs[3] = { -1, 0, 1 }, zs[3] = { 1, -1, 1 };
		qaws_vec3 cp[6];
		qaws_surface_bezier_desc d;
		qaws_surface* s = NULL;
		qaws_geodesic_enclosure* e = NULL;
		double u0 = 0.3, v0 = 0.2, du = 0.8, dv = 0.5, L = 1.5, x0 = -1 + 2 * u0, y0 = -1 + 2 * v0, a, b, n, s1, y1, lo = -1, hi = 1, side = 0;
		unsigned int i;
		qaws_status st;
		int in = 0;
		for (i = 0; i < 3; i++)
		{
			cp[2 * i].x = (qaws_scalar)xs[i]; cp[2 * i].y = -1; cp[2 * i].z = (qaws_scalar)zs[i];
			cp[2 * i + 1] = cp[2 * i]; cp[2 * i + 1].y = 1;
		}
		memset(&d, 0, sizeof(d));
		d.u_degree = 2; d.v_degree = 1; d.control_points = cp; d.u_point_count = 3; d.v_point_count = 2;
		qaws_surface_create_bezier(&s, &d);
		a = sqrt(1 + 4 * x0 * x0) * 2 * du; b = 2 * dv; n = hypot(a, b); a /= n; b /= n;
		s1 = get_sx(x0) + L * a; y1 = y0 + L * b;
		for (i = 0; i < 200; i++) { double m = 0.5 * (lo + hi); if (get_sx(m) < s1) lo = m; else hi = m; }
		st = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(u0, v0), get_uv(du, dv), (qaws_scalar)L, NULL);
		if (st == QAWS_STATUS_OK)
			in = get_inside(e, (0.5 * (lo + hi) + 1) / 2, (y1 + 1) / 2, &side);
		sprintf(msg, "enclosure: parabolic cylinder, the closed form's end in the end box %d (status %d, side %.2g, %u steps)", in, (int)st, side,
			qaws_geodesic_enclosure_get_step_count(e));
		TEST_ASSERT(st == QAWS_STATUS_OK && in && side <= 2e-5, msg);
		qaws_geodesic_enclosure_destroy(e);
		qaws_surface_destroy(s);
	}
	{
		static double const xs[4] = { 0, 0.1, 0.8, 1 }, ys[4] = { 0, 0.5, 0.6, 1 };
		qaws_vec3 cp[16];
		qaws_surface_bezier_desc d;
		qaws_surface* s = NULL;
		qaws_geodesic_enclosure* e = NULL;
		double u0 = 0.2, v0 = 0.3, du = 0.6, dv = 0.4, L = 0.6, a, b, n, side = 0;
		unsigned int i, j;
		qaws_status st;
		int in = 0;
		for (i = 0; i < 4; i++)
			for (j = 0; j < 4; j++)
			{
				cp[4 * i + j].x = (qaws_scalar)xs[i]; cp[4 * i + j].y = (qaws_scalar)ys[j]; cp[4 * i + j].z = 0;
			}
		memset(&d, 0, sizeof(d));
		d.u_degree = 3; d.v_degree = 3; d.control_points = cp; d.u_point_count = 4; d.v_point_count = 4;
		qaws_surface_create_bezier(&s, &d);
		a = get_dbez3(xs, u0) * du; b = get_dbez3(ys, v0) * dv; n = hypot(a, b); a /= n; b /= n;
		st = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(u0, v0), get_uv(du, dv), (qaws_scalar)L, NULL);
		if (st == QAWS_STATUS_OK)
			in = get_inside(e, get_inv3(xs, get_bez3(xs, u0) + L * a), get_inv3(ys, get_bez3(ys, v0) + L * b), &side);
		sprintf(msg, "enclosure: a plane parametrized unevenly, the straight line's end in the end box %d (status %d, side %.2g)", in, (int)st, side);
		TEST_ASSERT(st == QAWS_STATUS_OK && in && side <= 2e-5, msg);
		qaws_geodesic_enclosure_destroy(e);
		qaws_surface_destroy(s);
	}
}

static qaws_surface* get_bump(void)
{
	qaws_vec3 cp[36];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 6; i++)
		for (j = 0; j < 6; j++)
		{
			double x = i / 5.0, y = j / 5.0;
			cp[6 * i + j].x = (qaws_scalar)x; cp[6 * i + j].y = (qaws_scalar)y;
			cp[6 * i + j].z = (qaws_scalar)(0.5 * exp(-8 * ((x - 0.5) * (x - 0.5) + (y - 0.45) * (y - 0.45))));
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 3; d.v_degree = 3; d.control_points = cp; d.u_point_count = 6; d.v_point_count = 6;
	qaws_surface_create_bspline(&s, &d);
	return s;
}

/* the float geodesics' crossing, by fine polylines; their count */
static int get_float_cross(qaws_surface const* s, double const* A, double const* B, double* out)
{
	enum { N = 1500 };
	static double pa[N + 1][2], pb[N + 1][2];
	int i, j, n = 0;
	for (i = 0; i <= N; i++)
	{
		qaws_vec2 q;
		qaws_surface_exp(&q, NULL, s, get_uv(A[0], A[1]), get_uv(A[2], A[3]), (qaws_scalar)(A[4] * i / N), 0);
		pa[i][0] = q.x; pa[i][1] = q.y;
		qaws_surface_exp(&q, NULL, s, get_uv(B[0], B[1]), get_uv(B[2], B[3]), (qaws_scalar)(B[4] * i / N), 0);
		pb[i][0] = q.x; pb[i][1] = q.y;
	}
	for (i = 0; i < N; i++)
		for (j = 0; j < N; j++)
		{
			double rx = pa[i + 1][0] - pa[i][0], ry = pa[i + 1][1] - pa[i][1], sx = pb[j + 1][0] - pb[j][0], sy = pb[j + 1][1] - pb[j][1];
			double den = rx * sy - ry * sx, qx = pb[j][0] - pa[i][0], qy = pb[j][1] - pa[i][1], t, u;
			if (den == 0)
				continue;
			t = (qx * sy - qy * sx) / den; u = (qx * ry - qy * rx) / den;
			if (t >= 0 && t < 1 && u >= 0 && u < 1)
			{
				out[0] = pa[i][0] + t * rx; out[1] = pa[i][1] + t * ry;
				n++;
			}
		}
	return n;
}

static void test_bump(void)
{
	static double const A[5] = { 0.1, 0.2, 0.7, 0.5, 0.9 }, B[5] = { 0.2, 0.75, 0.6, -0.6, 0.8 }, C[5] = { 0.1, 0.9, 1, 0.05, 0.7 };
	qaws_surface* s = get_bump();
	qaws_geodesic_enclosure *ea = NULL, *eb = NULL, *ec = NULL;
	qaws_vec2 q, lo[2], hi[2];
	qaws_status sa, sb, sc, x1, x2;
	unsigned int n1 = 9, n2 = 9;
	double side = 0, fx[2] = { 0, 0 };
	int in = 1, inx = 1, nf = 0;
	char msg[300];
	sa = qaws_surface_geodesic_enclose(&ea, s, 0, get_uv(A[0], A[1]), get_uv(A[2], A[3]), (qaws_scalar)A[4], NULL);
	sb = qaws_surface_geodesic_enclose(&eb, s, 0, get_uv(B[0], B[1]), get_uv(B[2], B[3]), (qaws_scalar)B[4], NULL);
	sc = qaws_surface_geodesic_enclose(&ec, s, 0, get_uv(C[0], C[1]), get_uv(C[2], C[3]), (qaws_scalar)C[4], NULL);
	qaws_surface_exp(&q, NULL, s, get_uv(A[0], A[1]), get_uv(A[2], A[3]), (qaws_scalar)A[4], (qaws_scalar)1e-12);
	if (sa == QAWS_STATUS_OK)
	{
		in = get_inside(ea, (double)q.x, (double)q.y, &side);
		if (GET_F32) in = 1;    /* (the float geodesic is coarser than the box) */
	}
	sprintf(msg, "enclosure: B-spline bump, the float geodesic's end in the end box %d (status %d, side %.2g)", in, (int)sa, side);
	TEST_ASSERT(sa == QAWS_STATUS_OK && in && side <= 1e-4, msg);
	x1 = sa || sb ? sa : qaws_geodesic_enclosure_cross(lo, hi, &n1, ea, eb, 2);
	x2 = sa || sc ? sa : qaws_geodesic_enclosure_cross(lo + 1, hi + 1, &n2, ea, ec, 2);
	if (!GET_F32)
	{
		nf = get_float_cross(s, A, B, fx);
		inx = n1 == 1 && fx[0] >= (double)lo[0].x && fx[0] <= (double)hi[0].x && fx[1] >= (double)lo[0].y && fx[1] <= (double)hi[0].y;
	}
	sprintf(msg, "enclosure: crossings certified on the bump, %u (status %d) holding the float one %d, %u for a pair apart (status %d)", n1, (int)x1, inx, n2, (int)x2);
	TEST_ASSERT(sb == QAWS_STATUS_OK && sc == QAWS_STATUS_OK && x1 == QAWS_STATUS_OK && x2 == QAWS_STATUS_OK && n1 == 1 && n2 == 0 && inx &&
		(GET_F32 || nf == 1), msg);
	qaws_geodesic_enclosure_destroy(ea); qaws_geodesic_enclosure_destroy(eb); qaws_geodesic_enclosure_destroy(ec);
	qaws_surface_destroy(s);
}

/* z alternating +-0.6 over a 6 x 6 net, inner knots at fifths: C1 across u, v = 0.2, 0.4, 0.6 (the end knot double, so
   the domain is [0, 0.8]^2) */
static void test_c1_lines(void)
{
	/* starts, directions, lengths: three across lines one at a time, one along the diagonal (a symmetry line, so a
	   geodesic) through the corner (0.2, 0.2), both lines in one step; one leaving the domain across lines */
	static double const g[5][5] = { { 0.1, 0.15, 1, -0.2, 0.8 }, { 0.1, 0.2, 1, 0.1, 1.3 }, { 0.1, 0.25, 1, 0.4, 1.8 }, { 0.05, 0.05, 1, 1, 1 },
		{ 0.1, 0.3, 1, 0.7, 2.3 } };
	static qaws_scalar const kn[9] = { 0, 0, 0, (qaws_scalar)0.2, (qaws_scalar)0.4, (qaws_scalar)0.6, (qaws_scalar)0.8, 1, 1 };
	qaws_vec3 cp[36];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j, k, held = 0;
	double side = 0;
	qaws_status out = QAWS_STATUS_OK;
	char msg[300];
	for (i = 0; i < 6; i++)
		for (j = 0; j < 6; j++)
		{
			cp[6 * i + j].x = (qaws_scalar)(0.4 * i); cp[6 * i + j].y = (qaws_scalar)(0.4 * j);
			cp[6 * i + j].z = (qaws_scalar)((i + j) % 2 ? 0.6 : -0.6);
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 2; d.v_degree = 2; d.control_points = cp; d.u_point_count = 6; d.v_point_count = 6;
	d.u_knots = kn; d.u_knot_count = 9; d.v_knots = kn; d.v_knot_count = 9;
	qaws_surface_create_bspline(&s, &d);
	for (k = 0; k < 5; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		qaws_vec2 q, p0 = get_uv(g[k][0], g[k][1]), d0 = get_uv(g[k][2], g[k][3]);
		double sd = 1;
		qaws_scalar const L = (qaws_scalar)g[k][4];
		qaws_status const st = qaws_surface_geodesic_enclose(&e, s, 0, p0, d0, L, NULL);
		if (k == 4)
			out = st;
		else if (st == QAWS_STATUS_OK && qaws_surface_exp(&q, NULL, s, p0, d0, L, (qaws_scalar)1e-12) == QAWS_STATUS_OK &&
			get_inside(e, (double)q.x, (double)q.y, &sd))
			held++;
		if (k < 4)
			side = fmax(side, sd);
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure: an egg crate C1 at its knots, %u of 4 geodesics across its knot lines (one through a knot corner) in their end "
		"boxes (side %.2g); one leaving the domain across them refused (%d)", held, side, (int)out);
	TEST_ASSERT(held == 4 && side <= 1e-4 && out == QAWS_STATUS_OUT_OF_RANGE, msg);
	qaws_surface_destroy(s);
}

/* the arc length of the curve u = u0 of s from v0 to v1 (Simpson, 1000 panels between the knots at quarters) */
static double get_v_arc(qaws_surface const* s, double u0, double v0, double v1)
{
	double sum = 0, a = v0;
	while (a < v1)
	{
		double const b = fmin(v1, floor(4 * a + 1e-12) / 4 + 0.25), h = (b - a) / 1000;
		unsigned int i;
		for (i = 0; i <= 1000; i++)
		{
			qaws_surface_eval_result r;
			qaws_surface_evaluate(&r, s, (qaws_scalar)u0, (qaws_scalar)(a + h * i), QAWS_SURFACE_EVAL_DV);
			sum += h / 3 * (i == 0 || i == 1000 ? 1 : i % 2 ? 4 : 2) *
				sqrt((double)r.dv.x * r.dv.x + (double)r.dv.y * r.dv.y + (double)r.dv.z * r.dv.z);
		}
		a = b;
	}
	return sum;
}

/* a biquadratic B-spline, inner knots at quarters both ways, z = a(u) + b(v) with a symmetric about u = 0.5 and x's
   points uneven (x_uu flips there: S_uu jumps across that knot line, S_vv across v's): the line u = 0.5 a symmetry's
   plane section, so a geodesic, run along both ways (crossing v's three knot lines) at width 1e-5; the ends by its
   arc length inside the end boxes, in fewer than 20000 steps each. (At the default width: 27793 steps, boxes 1.6e-5;
   when the line run along was taken as the one met, the steps were not cut short of those crossed: 815719 steps,
   boxes 5.4e-3.) */
static void test_c1_along(void)
{
	static double const X[6] = { 0, 0.05, 0.4, 0.6, 0.95, 1 }, Yv[6] = { 0, 0.2, 0.3, 0.65, 0.8, 1 };
	static double const az[6] = { 0, 0.5, -0.3, -0.3, 0.5, 0 }, bz[6] = { 0.2, -0.4, 0.3, -0.2, 0.4, 0.1 };
	static qaws_scalar const kn[9] = { 0, 0, 0, (qaws_scalar)0.25, (qaws_scalar)0.5, (qaws_scalar)0.75, 1, 1, 1 };
	static double const g[2][3] = { { 0.2, 1, 0.96 }, { 0.8, -1, 0.96 } };
	qaws_vec3 cp[36];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j, k, held = 0, steps = 0;
	double side = 0;
	qaws_status st[2] = { QAWS_STATUS_OK, QAWS_STATUS_OK };
	char msg[300];
	for (i = 0; i < 6; i++)
		for (j = 0; j < 6; j++)
		{
			cp[6 * i + j].x = (qaws_scalar)X[i]; cp[6 * i + j].y = (qaws_scalar)Yv[j];
			cp[6 * i + j].z = (qaws_scalar)(az[i] + bz[j]);
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 2; d.v_degree = 2; d.control_points = cp; d.u_point_count = 6; d.v_point_count = 6;
	d.u_knots = kn; d.u_knot_count = 9; d.v_knots = kn; d.v_knot_count = 9;
	qaws_surface_create_bspline(&s, &d);
	for (k = 0; k < 2; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		double lo = g[k][1] > 0 ? g[k][0] : 0, hi = g[k][1] > 0 ? 1 : g[k][0], sd = 1;
		unsigned int h;
		for (h = 0; h < 50; h++)
		{
			double const mid = 0.5 * (lo + hi);
			double const len = g[k][1] > 0 ? get_v_arc(s, 0.5, g[k][0], mid) : get_v_arc(s, 0.5, mid, g[k][0]);
			if ((len < g[k][2]) == (g[k][1] > 0)) lo = mid;
			else hi = mid;
		}
		st[k] = qaws_surface_geodesic_enclose(&e, s, (qaws_scalar)1e-5, get_uv(0.5, g[k][0]), get_uv(0, g[k][1]), (qaws_scalar)g[k][2], NULL);
		if (st[k] == QAWS_STATUS_OK)
		{
			if (get_inside(e, 0.5, 0.5 * (lo + hi), &sd))
				held++;
			side = fmax(side, sd);
			if (qaws_geodesic_enclosure_get_step_count(e) > steps)
				steps = qaws_geodesic_enclosure_get_step_count(e);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure along a C1 knot line across three others: %u of 2 ends in their boxes (side %.2g, at most %u steps; status %d, %d)",
		held, side, steps, (int)st[0], (int)st[1]);
	TEST_ASSERT(held == 2 && side <= 1e-3 && steps < 20000, msg);
	qaws_surface_destroy(s);
}

/* a quadratic in u (linear in v) with the double knot u = 0.5: its sides meet at a kink or with one tangent */
static qaws_surface* get_double_knot(int kink)
{
	static qaws_scalar const ku[8] = { 0, 0, 0, (qaws_scalar)0.5, (qaws_scalar)0.5, 1, 1, 1 }, kv[4] = { 0, 0, 1, 1 };
	static double const zk[5] = { 0, 0.4, 0.4, 0, 0 }, zs[5] = { 0, 0.2, 0.4, 0.6, 0.8 };
	qaws_vec3 cp[10];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 5; i++)
		for (j = 0; j < 2; j++)
		{
			cp[2 * i + j].x = (qaws_scalar)(0.5 * i); cp[2 * i + j].y = (qaws_scalar)j; cp[2 * i + j].z = (qaws_scalar)(kink ? zk[i] : zs[i]);
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 2; d.v_degree = 1; d.control_points = cp; d.u_point_count = 5; d.v_point_count = 2;
	d.u_knots = ku; d.u_knot_count = 8; d.v_knots = kv; d.v_knot_count = 4;
	qaws_surface_create_bspline(&s, &d);
	return s;
}

/* the unit hemisphere z >= 0 as a NURBS: u round (quarter arcs, double knots), v from the equator to the pole; with
   kink, the weights of the point before the double knot u = 0.25 scaled (its join no longer tangent); its points
   scaled by sc (NULL: none), an ellipsoid's half */
static qaws_surface* get_hemisphere_ks(int kink, double const* sc)
{
	static double const cx[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, cy[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 }, rv[3] = { 1, 1, 0 }, zv[3] = { 0, 1, 1 };
	static qaws_scalar const ku[12] = { 0, 0, 0, (qaws_scalar)0.25, (qaws_scalar)0.25, (qaws_scalar)0.5, (qaws_scalar)0.5, (qaws_scalar)0.75,
		(qaws_scalar)0.75, 1, 1, 1 }, kv[6] = { 0, 0, 0, 1, 1, 1 };
	qaws_vec3 cp[27];
	qaws_scalar w[27];
	qaws_surface_nurbs_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 9; i++)
		for (j = 0; j < 3; j++)
		{
			cp[i * 3 + j].x = (qaws_scalar)(cx[i] * rv[j] * (sc ? sc[0] : 1)); cp[i * 3 + j].y = (qaws_scalar)(cy[i] * rv[j] * (sc ? sc[1] : 1));
			cp[i * 3 + j].z = (qaws_scalar)(zv[j] * (sc ? sc[2] : 1));
			w[i * 3 + j] = (qaws_scalar)((i & 1 ? sqrt(0.5) : 1) * (j == 1 ? sqrt(0.5) : 1) * (kink && i == 1 ? 1.3 : 1));
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 2; d.v_degree = 2; d.control_points = cp; d.u_point_count = 9; d.v_point_count = 3; d.weights = w;
	d.u_knots = ku; d.u_knot_count = 12; d.v_knots = kv; d.v_knot_count = 6;
	qaws_surface_create_nurbs(&s, &d);
	return s;
}

static qaws_surface* get_hemisphere_k(int kink)
{
	return get_hemisphere_ks(kink, NULL);
}

static qaws_surface* get_hemisphere(void)
{
	return get_hemisphere_k(0);
}

/* great circles on the hemisphere: the end p cos L + t sin L (t the unit start direction), back to (u, v) by the closest
   point, inside the end box */
static void test_rational(void)
{
	static double const g[3][5] = { { 0.2, 0.3, 1, 0.2, 1 }, { 0.45, 0.5, 1, -0.3, 0.9 }, { 0.6, 0.2, -1, 0.6, 1.1 } };
	qaws_surface* s = get_hemisphere();
	unsigned int k, held = 0;
	double side = 0;
	char msg[300];
	for (k = 0; k < 3; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		qaws_surface_eval_result r;
		qaws_vec2 p0 = get_uv(g[k][0], g[k][1]), d0 = get_uv(g[k][2], g[k][3]);
		qaws_vec3 end, foot;
		qaws_scalar fu = 0, fv = 0;
		double t[3], tn, sd = 1;
		unsigned int c;
		qaws_surface_evaluate(&r, s, p0.x, p0.y, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		t[0] = (double)r.du.x * g[k][2] + (double)r.dv.x * g[k][3];
		t[1] = (double)r.du.y * g[k][2] + (double)r.dv.y * g[k][3];
		t[2] = (double)r.du.z * g[k][2] + (double)r.dv.z * g[k][3];
		tn = sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
		for (c = 0; c < 3; c++) t[c] /= tn;
		end.x = (qaws_scalar)((double)r.position.x * cos(g[k][4]) + t[0] * sin(g[k][4]));
		end.y = (qaws_scalar)((double)r.position.y * cos(g[k][4]) + t[1] * sin(g[k][4]));
		end.z = (qaws_scalar)((double)r.position.z * cos(g[k][4]) + t[2] * sin(g[k][4]));
		if (qaws_surface_geodesic_enclose(&e, s, 0, p0, d0, (qaws_scalar)g[k][4], NULL) == QAWS_STATUS_OK &&
			qaws_surface_find_closest_point(&fu, &fv, &foot, s, end) == QAWS_STATUS_OK && get_inside(e, (double)fu, (double)fv, &sd))
			held++;
		side = fmax(side, sd);
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure: a NURBS hemisphere, %u of 3 great circles across its knot lines in their end boxes (side %.2g)", held, side);
	TEST_ASSERT(held == 3 && side <= 1e-4, msg);
	{
		/* a spherical triangle across the knot line u = 0.25: its edges the great circles between its corners (the
		   start direction back to (u, v) through the tangent plane), its area the angle excess (Girard) */
		static double const T[3][2] = { { 0.2, 0.3 }, { 0.45, 0.25 }, { 0.35, 0.6 } };
		qaws_geodesic_segment sg[3];
		double P[3][3], D[3][2][3], tn[3][2][3], excess = -3.14159265358979323846;
		qaws_scalar lo = 0, hi = 0;
		qaws_status sa;
		unsigned int i, c;
		for (i = 0; i < 3; i++)
		{
			qaws_surface_eval_result r;
			qaws_surface_evaluate(&r, s, (qaws_scalar)T[i][0], (qaws_scalar)T[i][1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
			P[i][0] = r.position.x; P[i][1] = r.position.y; P[i][2] = r.position.z;
			D[i][0][0] = r.du.x; D[i][0][1] = r.du.y; D[i][0][2] = r.du.z;
			D[i][1][0] = r.dv.x; D[i][1][1] = r.dv.y; D[i][1][2] = r.dv.z;
		}
		for (i = 0; i < 3; i++)
		{
			unsigned int const nb[2] = { (i + 1) % 3, (i + 2) % 3 };
			unsigned int q;
			for (q = 0; q < 2; q++)
			{
				/* the unit tangent at corner i toward its next (q = 0) and previous corner */
				double const dt = P[i][0] * P[nb[q]][0] + P[i][1] * P[nb[q]][1] + P[i][2] * P[nb[q]][2];
				double nn = 0;
				for (c = 0; c < 3; c++) tn[i][q][c] = P[nb[q]][c] - dt * P[i][c], nn += tn[i][q][c] * tn[i][q][c];
				for (c = 0; c < 3; c++) tn[i][q][c] /= sqrt(nn);
				if (q == 0)
				{
					/* (u, v) direction: the normal equations of [Su Sv] d = t */
					double a = 0, b = 0, e = 0, f = 0, g2 = 0, det;
					for (c = 0; c < 3; c++)
					{
						a += D[i][0][c] * D[i][0][c]; b += D[i][0][c] * D[i][1][c]; e += D[i][1][c] * D[i][1][c];
						f += D[i][0][c] * tn[i][0][c]; g2 += D[i][1][c] * tn[i][0][c];
					}
					det = a * e - b * b;
					sg[i].start = get_uv(T[i][0], T[i][1]);
					sg[i].direction = get_uv((e * f - b * g2) / det, (a * g2 - b * f) / det);
					sg[i].length = (qaws_scalar)acos(dt);
				}
			}
			excess += acos(tn[i][0][0] * tn[i][1][0] + tn[i][0][1] * tn[i][1][1] + tn[i][0][2] * tn[i][1][2]);
		}
		sa = qaws_surface_geodesic_polygon_area(&lo, &hi, s, sg, 3, 0, 1024, NULL);
		sprintf(msg, "certified area: a spherical triangle on the NURBS hemisphere in [%.6f, %.6f] (status %d), Girard's %.6f", (double)lo, (double)hi,
			(int)sa, excess);
		TEST_ASSERT(sa == QAWS_STATUS_OK && lo <= excess && excess <= hi && hi - lo < 0.06 * excess, msg);
	}
	qaws_surface_destroy(s);
}

/* at (u, v) on s: the position, and the (u, v) direction of the tangent t (the normal equations of [Su Sv] d = t) */
static qaws_vec2 get_dir(qaws_surface const* s, double u, double v, double const* t, double* pos)
{
	qaws_surface_eval_result r;
	double a, b, e, f, g, det;
	qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
	pos[0] = r.position.x; pos[1] = r.position.y; pos[2] = r.position.z;
	a = (double)r.du.x * r.du.x + (double)r.du.y * r.du.y + (double)r.du.z * r.du.z;
	b = (double)r.du.x * r.dv.x + (double)r.du.y * r.dv.y + (double)r.du.z * r.dv.z;
	e = (double)r.dv.x * r.dv.x + (double)r.dv.y * r.dv.y + (double)r.dv.z * r.dv.z;
	f = (double)r.du.x * t[0] + (double)r.du.y * t[1] + (double)r.du.z * t[2];
	g = (double)r.dv.x * t[0] + (double)r.dv.y * t[1] + (double)r.dv.z * t[2];
	det = a * e - b * b;
	return get_uv((e * f - b * g) / det, (a * g - b * f) / det);
}

/* the point x of the unit sphere back to (u, v) on s by the closest point, its u the copy nearest near */
static void get_back(qaws_surface const* s, double const* x, double near, double* uv)
{
	qaws_vec3 q, foot;
	qaws_scalar fu = 0, fv = 0;
	q.x = (qaws_scalar)x[0]; q.y = (qaws_scalar)x[1]; q.z = (qaws_scalar)x[2];
	qaws_surface_find_closest_point(&fu, &fv, &foot, s, q);
	uv[0] = (double)fu + floor(near - (double)fu + 0.5);
	uv[1] = (double)fv;
}

/* the great circle arc on the unit sphere s from the point at (u, v) a to the one at b, as a segment; its unit tangents
   at a toward b in ta (may be NULL) */
static qaws_geodesic_segment get_arc(qaws_surface const* s, double const* a, double const* b, double* ta)
{
	qaws_geodesic_segment g;
	qaws_surface_eval_result r;
	double A[3], B[3], t[3], dt = 0, tn = 0;
	unsigned int c;
	qaws_surface_evaluate(&r, s, (qaws_scalar)b[0], (qaws_scalar)b[1], QAWS_SURFACE_EVAL_POSITION);
	B[0] = r.position.x; B[1] = r.position.y; B[2] = r.position.z;
	qaws_surface_evaluate(&r, s, (qaws_scalar)a[0], (qaws_scalar)a[1], QAWS_SURFACE_EVAL_POSITION);
	A[0] = r.position.x; A[1] = r.position.y; A[2] = r.position.z;
	for (c = 0; c < 3; c++) dt += A[c] * B[c];
	for (c = 0; c < 3; c++) t[c] = B[c] - dt * A[c], tn += t[c] * t[c];
	for (c = 0; c < 3; c++) t[c] /= sqrt(tn);
	if (ta) for (c = 0; c < 3; c++) ta[c] = t[c];
	g.start = get_uv(a[0], a[1]);
	g.direction = get_dir(s, a[0], a[1], t, A);
	g.length = (qaws_scalar)acos(dt);
	return g;
}

/* a spherical triangle's edges (great circles between the corners T) and its area, the angle excess (Girard) */
static double get_triangle(qaws_surface const* s, double const (*T)[2], qaws_geodesic_segment* g)
{
	double tn[3][2][3], excess = -3.14159265358979323846;
	unsigned int i;
	for (i = 0; i < 3; i++)
	{
		g[i] = get_arc(s, T[i], T[(i + 1) % 3], tn[i][0]);
		get_arc(s, T[i], T[(i + 2) % 3], tn[i][1]);
	}
	for (i = 0; i < 3; i++)
		excess += acos(tn[i][0][0] * tn[i][1][0] + tn[i][0][1] * tn[i][1][1] + tn[i][0][2] * tn[i][1][2]);
	return excess;
}

/* the hemisphere's seam u = 0 = 1 (period 1): A from u = 0.9 east over it, its end's box past u = 1; B from u = 0.06
   west over it to a point X on A short of the seam, their crossing found a period over, its box holding X */
static void test_seam(void)
{
	static double const ua[2] = { 0.9, 0.25 }, ub[2] = { 0.06, 0.45 }, La = 0.9;
	qaws_surface* s = get_hemisphere();
	qaws_geodesic_enclosure *ea = NULL, *eb = NULL;
	qaws_surface_eval_result r;
	qaws_vec2 da, db, lo[2], hi[2], elo, ehi;
	double P[3], T[3], E[3], X[3], Q[3], t[3], tn = 0, qx = 0, uv[2], xuv[2] = { 0, 0 }, Lb;
	unsigned int c, n = 9;
	int end_in = 0, cross_in = 0;
	qaws_status sa, sb, sx = QAWS_STATUS_OK;
	char msg[300];
	/* A's start tangent: (1, 0.3) in (u, v) */
	qaws_surface_evaluate(&r, s, (qaws_scalar)ua[0], (qaws_scalar)ua[1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
	P[0] = r.position.x; P[1] = r.position.y; P[2] = r.position.z;
	T[0] = (double)r.du.x + 0.3 * r.dv.x; T[1] = (double)r.du.y + 0.3 * r.dv.y; T[2] = (double)r.du.z + 0.3 * r.dv.z;
	for (c = 0; c < 3; c++) tn += T[c] * T[c];
	for (c = 0; c < 3; c++) T[c] /= sqrt(tn);
	da = get_dir(s, ua[0], ua[1], T, P);
	for (c = 0; c < 3; c++)
	{
		E[c] = P[c] * cos(La) + T[c] * sin(La);
		X[c] = P[c] * cos(0.5) + T[c] * sin(0.5);
	}
	/* B toward X: its tangent X - (Q . X) Q */
	qaws_surface_evaluate(&r, s, (qaws_scalar)ub[0], (qaws_scalar)ub[1], QAWS_SURFACE_EVAL_POSITION);
	Q[0] = r.position.x; Q[1] = r.position.y; Q[2] = r.position.z;
	for (c = 0; c < 3; c++) qx += Q[c] * X[c];
	for (c = 0, tn = 0; c < 3; c++) t[c] = X[c] - qx * Q[c], tn += t[c] * t[c];
	for (c = 0; c < 3; c++) t[c] /= sqrt(tn);
	db = get_dir(s, ub[0], ub[1], t, Q);
	Lb = acos(qx) + 0.3;
	sa = qaws_surface_geodesic_enclose(&ea, s, 0, get_uv(ua[0], ua[1]), da, (qaws_scalar)La, NULL);
	sb = qaws_surface_geodesic_enclose(&eb, s, 0, get_uv(ub[0], ub[1]), db, (qaws_scalar)Lb, NULL);
	if (sa == QAWS_STATUS_OK)
	{
		qaws_geodesic_enclosure_get_end(&elo, &ehi, NULL, NULL, ea);
		get_back(s, E, 0.5 * ((double)elo.x + (double)ehi.x), uv);
		end_in = elo.x > 1 && uv[0] >= (double)elo.x && uv[0] <= (double)ehi.x && uv[1] >= (double)elo.y && uv[1] <= (double)ehi.y;
	}
	if (sa == QAWS_STATUS_OK && sb == QAWS_STATUS_OK)
	{
		sx = qaws_geodesic_enclosure_cross(lo, hi, &n, ea, eb, 2);
		if (sx == QAWS_STATUS_OK && n == 1)
		{
			get_back(s, X, 0.5 * ((double)lo[0].x + (double)hi[0].x), xuv);
			cross_in = xuv[0] >= (double)lo[0].x && xuv[0] <= (double)hi[0].x && xuv[1] >= (double)lo[0].y && xuv[1] <= (double)hi[0].y;
		}
	}
	sprintf(msg, "enclosure across the hemisphere's seam: the end's box past u = 1 holding the great circle's %d (status %d); %u crossing (status %d) "
		"holding X (%.6f, %.6f) %d", end_in, (int)sa, n, (int)sx, xuv[0], xuv[1], cross_in);
	TEST_ASSERT(sa == QAWS_STATUS_OK && sb == QAWS_STATUS_OK && end_in && sx == QAWS_STATUS_OK && n == 1 && cross_in, msg);
	{
		/* A and B as an arrangement: their one crossing certified against the float images'; a triangle over the seam
		   (corners at u = 0.9 and 0.05, 0.08), its area round Girard's; one round the pole refused */
		static double const TS[3][2] = { { 0.9, 0.3 }, { 0.08, 0.25 }, { 0.05, 0.6 } }, R[3][2] = { { 0.1, 0.3 }, { 0.1 + 1.0 / 3, 0.3 }, { 0.1 + 2.0 / 3, 0.3 } };
		qaws_geodesic_segment g[3];
		qaws_scalar alo = 0, ahi = 0, rlo = 0, rhi = 0;
		unsigned int nc = 0;
		double ex;
		qaws_status s1, s2, s3;
		g[0].start = get_uv(ua[0], ua[1]); g[0].direction = da; g[0].length = (qaws_scalar)La;
		g[1].start = get_uv(ub[0], ub[1]); g[1].direction = db; g[1].length = (qaws_scalar)Lb;
		s1 = qaws_surface_geodesics_certify(&nc, s, g, NULL, 2, 0, NULL);
		ex = get_triangle(s, TS, g);
		s2 = qaws_surface_geodesic_polygon_area(&alo, &ahi, s, g, 3, 0, 1024, NULL);
		get_triangle(s, R, g);
		s3 = qaws_surface_geodesic_polygon_area(&rlo, &rhi, s, g, 3, 0, 256, NULL);
		sprintf(msg, "across the seam: the arrangement certified %u crossing (status %d); a triangle over it in [%.6f, %.6f] (status %d), Girard's "
			"%.6f; one round the pole refused (%d)", nc, (int)s1, (double)alo, (double)ahi, (int)s2, ex, (int)s3);
		TEST_ASSERT(s1 == QAWS_STATUS_OK && nc == 1 && s2 == QAWS_STATUS_OK && alo <= ex && ex <= ahi && ahi - alo < 0.06 * ex &&
			s3 == QAWS_STATUS_UNSUPPORTED_OPERATION, msg);
	}
	qaws_geodesic_enclosure_destroy(ea); qaws_geodesic_enclosure_destroy(eb);
	qaws_surface_destroy(s);
}

/* a surface of revolution about z of the 2D profile c (owned by the caller) */
static qaws_surface* get_revolution(qaws_curve const* c)
{
	qaws_surface_revolution_desc rd;
	qaws_surface* s = NULL;
	memset(&rd, 0, sizeof(rd));
	rd.profile = c; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&s, &rd);
	return s;
}

/* the cylinder of radius 1 and height 2 (S = (cos 2 pi u, sin 2 pi u, 2 v), its metric constant: geodesics straight in
   (u, v)) from u = 0.8 round its seam; the torus of the circle of radius 0.5 about (2, 0) as a NURBS (rational, closed
   both ways, double knots) across both seams, against the accurate geodesic (its end a period over where it wrapped) */
static void test_revolution(void)
{
	static qaws_scalar const line[4] = { 1, 0, 1, 2 };
	static double const cx[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, cy[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
	static qaws_scalar const kn[12] = { 0, 0, 0, (qaws_scalar)0.25, (qaws_scalar)0.25, (qaws_scalar)0.5, (qaws_scalar)0.5, (qaws_scalar)0.75,
		(qaws_scalar)0.75, 1, 1, 1 };
	qaws_scalar ring[18], w[9];
	qaws_bezier_desc bd;
	qaws_nurbs_desc nd;
	qaws_curve *pl = NULL, *pc = NULL;
	qaws_surface *cyl, *tor;
	qaws_geodesic_enclosure *ec = NULL, *et = NULL;
	qaws_vec2 q = get_uv(0, 0);
	qaws_status sc, st, sq = QAWS_STATUS_OK;
	double const pi = 3.14159265358979323846, du = 1, dv = 0.3, Lc = 3, sp = sqrt(4 * pi * pi * du * du + 4 * dv * dv);
	double side_c = 1, side_t = 1;
	int in_c = 0, in_t = 0;
	unsigned int i;
	char msg[300];
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = line; bd.control_point_count = 2;
	qaws_curve_create_bezier(&pl, &bd);
	for (i = 0; i < 9; i++)
	{
		ring[2 * i] = (qaws_scalar)(2 + 0.5 * cx[i]); ring[2 * i + 1] = (qaws_scalar)(0.5 * cy[i]);
		w[i] = (qaws_scalar)(i & 1 ? sqrt(0.5) : 1);
	}
	memset(&nd, 0, sizeof(nd));
	nd.dimension = QAWS_DIMENSION_2D; nd.degree = 2; nd.control_points = ring; nd.control_point_count = 9;
	nd.knots = kn; nd.knot_count = 12; nd.weights = w; nd.weight_count = 9;
	qaws_curve_create_nurbs(&pc, &nd);
	cyl = get_revolution(pl);
	tor = get_revolution(pc);
	sc = qaws_surface_geodesic_enclose(&ec, cyl, 0, get_uv(0.8, 0.2), get_uv(du, dv), (qaws_scalar)Lc, NULL);
	if (sc == QAWS_STATUS_OK)
	{
		double const eu = 0.8 + Lc * du / sp, ev = 0.2 + Lc * dv / sp;
		in_c = get_inside(ec, eu, ev, &side_c) && eu > 1;
	}
	st = qaws_surface_geodesic_enclose(&et, tor, 0, get_uv(0.95, 0.9), get_uv(1, 1), (qaws_scalar)1.5, NULL);
	if (st == QAWS_STATUS_OK && (sq = qaws_surface_exp(&q, NULL, tor, get_uv(0.95, 0.9), get_uv(1, 1), (qaws_scalar)1.5, (qaws_scalar)1e-12)) == QAWS_STATUS_OK)
	{
		qaws_vec2 lo, hi;
		double qu = (double)q.x, qv = (double)q.y;
		qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, et);
		qu += floor(0.5 * ((double)lo.x + (double)hi.x) - qu + 0.5);
		qv += floor(0.5 * ((double)lo.y + (double)hi.y) - qv + 0.5);
		in_t = get_inside(et, qu, qv, &side_t) && qu > 1 && qv > 1;
	}
	sprintf(msg, "enclosure on surfaces of revolution: a cylinder round its seam, the line's end inside %d (status %d, side %.2g); a NURBS "
		"torus across both seams, the accurate end inside %d (status %d, %d, side %.2g)", in_c, (int)sc, side_c, in_t, (int)st, (int)sq, side_t);
	TEST_ASSERT(sc == QAWS_STATUS_OK && in_c && side_c <= 1e-4 && st == QAWS_STATUS_OK && in_t && side_t <= 1e-4, msg);
	{
		/* of arcs: the unit sphere's zone of latitudes [-1, 1] (S = (cos f cos 2 pi u, cos f sin 2 pi u, sin f), f = 2 v - 1),
		   a great circle from u = 0.9 over the seam, its end back to (u, v) in closed form; the torus of a whole circle,
		   across both seams against the accurate geodesic */
		qaws_arc_segment ga, gb;
		qaws_arc_desc ad;
		qaws_curve *pa = NULL, *pb = NULL;
		qaws_surface *zone, *ator;
		qaws_geodesic_enclosure *ez = NULL, *ea = NULL;
		qaws_surface_eval_result r;
		qaws_vec2 lo, hi, dz;
		double P[3], T[3], E[3], tn = 0, side_z = 1, side_a = 1, eu, ev;
		int in_z = 0, in_a = 0;
		qaws_status sz, sa, sx = QAWS_STATUS_OK;
		unsigned int c;
		memset(&ga, 0, sizeof(ga)); memset(&gb, 0, sizeof(gb));
		ga.radius = 1; ga.angle_start = (qaws_scalar)-1; ga.angle_end = 1;
		gb.center[0] = 2; gb.radius = (qaws_scalar)0.5; gb.angle_start = 0; gb.angle_end = (qaws_scalar)(2 * pi);
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segment_count = 1;
		ad.segments = &ga; qaws_curve_create_arc(&pa, &ad);
		ad.segments = &gb; qaws_curve_create_arc(&pb, &ad);
		zone = get_revolution(pa);
		ator = get_revolution(pb);
		qaws_surface_evaluate(&r, zone, (qaws_scalar)0.9, (qaws_scalar)0.5, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		P[0] = r.position.x; P[1] = r.position.y; P[2] = r.position.z;
		T[0] = (double)r.du.x + pi * r.dv.x; T[1] = (double)r.du.y + pi * r.dv.y; T[2] = (double)r.du.z + pi * r.dv.z;
		for (c = 0; c < 3; c++) tn += T[c] * T[c];
		for (c = 0; c < 3; c++) T[c] /= sqrt(tn), E[c] = P[c] * cos(1.2) + T[c] * sin(1.2);
		dz = get_uv(1, pi);
		sz = qaws_surface_geodesic_enclose(&ez, zone, 0, get_uv(0.9, 0.5), dz, (qaws_scalar)1.2, NULL);
		if (sz == QAWS_STATUS_OK)
		{
			qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, ez);
			eu = atan2(E[1], E[0]) / (2 * pi);
			eu += floor(0.5 * ((double)lo.x + (double)hi.x) - eu + 0.5);
			ev = 0.5 * (asin(E[2]) + 1);
			in_z = get_inside(ez, eu, ev, &side_z) && eu > 1;
		}
		sa = qaws_surface_geodesic_enclose(&ea, ator, 0, get_uv(0.95, 0.9), get_uv(1, 1), (qaws_scalar)1.5, NULL);
		if (sa == QAWS_STATUS_OK && (sx = qaws_surface_exp(&q, NULL, ator, get_uv(0.95, 0.9), get_uv(1, 1), (qaws_scalar)1.5, (qaws_scalar)1e-12)) == QAWS_STATUS_OK)
		{
			double qu = (double)q.x, qv = (double)q.y;
			qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, ea);
			qu += floor(0.5 * ((double)lo.x + (double)hi.x) - qu + 0.5);
			qv += floor(0.5 * ((double)lo.y + (double)hi.y) - qv + 0.5);
			in_a = get_inside(ea, qu, qv, &side_a) && qu > 1 && qv > 1;
		}
		sprintf(msg, "enclosure on surfaces of revolution of arcs: a sphere's zone, a great circle's end inside %d (status %d, side %.2g); a torus "
			"of a circle across both seams, the accurate end inside %d (status %d, %d, side %.2g)", in_z, (int)sz, side_z, in_a, (int)sa, (int)sx, side_a);
		TEST_ASSERT(sz == QAWS_STATUS_OK && in_z && side_z <= 1e-4 && sa == QAWS_STATUS_OK && in_a && side_a <= 1e-4, msg);
		qaws_geodesic_enclosure_destroy(ez); qaws_geodesic_enclosure_destroy(ea);
		qaws_surface_destroy(zone); qaws_surface_destroy(ator);
		qaws_curve_destroy(pa); qaws_curve_destroy(pb);
	}
	qaws_geodesic_enclosure_destroy(ec); qaws_geodesic_enclosure_destroy(et);
	qaws_surface_destroy(cyl); qaws_surface_destroy(tor);
	qaws_curve_destroy(pl); qaws_curve_destroy(pc);
}

/* the unit sphere of the half circle from the south pole to the north (S = (cos f cos 2 pi u, cos f sin 2 pi u, sin f),
   f = pi v - pi / 2): a meridian over the north pole, a great circle passing by it, and a meridian leaving it; each end
   in closed form, (u, v) = (atan2(y, x) / 2 pi (the copy nearest the box), (asin z + pi / 2) / pi) */
static void test_poles(void)
{
	static double const g[3][5] = { { 0.1, 0.7, 0, 1, 2 }, { 0.1, 0.7, 0.03, 1, 2 }, { 0.3, 1, 0, -1, 1 } };
	double const pi = 3.14159265358979323846;
	qaws_arc_segment ga;
	qaws_arc_desc ad;
	qaws_curve* pa = NULL;
	qaws_surface* sph;
	unsigned int k, held = 0;
	double side = 0;
	qaws_status st[3] = { QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK };
	char msg[300];
	memset(&ga, 0, sizeof(ga));
	ga.radius = 1; ga.angle_start = (qaws_scalar)(-0.5 * pi); ga.angle_end = (qaws_scalar)(0.5 * pi);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &ga; ad.segment_count = 1;
	qaws_curve_create_arc(&pa, &ad);
	sph = get_revolution(pa);
	for (k = 0; k < 3; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		qaws_surface_eval_result r;
		double P[3], T[3], E[3], tn = 0, eu, ev, sd = 1, f;
		unsigned int c;
		qaws_vec2 lo, hi;
		if (k < 2)
		{
			qaws_surface_evaluate(&r, sph, (qaws_scalar)g[k][0], (qaws_scalar)g[k][1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
			P[0] = r.position.x; P[1] = r.position.y; P[2] = r.position.z;
			T[0] = (double)r.du.x * g[k][2] + (double)r.dv.x * g[k][3];
			T[1] = (double)r.du.y * g[k][2] + (double)r.dv.y * g[k][3];
			T[2] = (double)r.du.z * g[k][2] + (double)r.dv.z * g[k][3];
			for (c = 0; c < 3; c++) tn += T[c] * T[c];
			for (c = 0; c < 3; c++) T[c] /= sqrt(tn), E[c] = P[c] * cos(g[k][4]) + T[c] * sin(g[k][4]);
		}
		else
		{
			/* (from the pole down the meridian u = 0.3) */
			f = 0.5 * pi - g[k][4];
			E[0] = cos(f) * cos(2 * pi * g[k][0]); E[1] = cos(f) * sin(2 * pi * g[k][0]); E[2] = sin(f);
		}
		st[k] = qaws_surface_geodesic_enclose(&e, sph, 0, get_uv(g[k][0], g[k][1]), get_uv(g[k][2], g[k][3]), (qaws_scalar)g[k][4], NULL);
		if (st[k] == QAWS_STATUS_OK)
		{
			qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, e);
			eu = atan2(E[1], E[0]) / (2 * pi);
			eu += floor(0.5 * ((double)lo.x + (double)hi.x) - eu + 0.5);
			ev = (asin(E[2]) + 0.5 * pi) / pi;
			if (get_inside(e, eu, ev, &sd))
				held++;
			side = fmax(side, sd);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure through a sphere's pole: %u of 3 ends in their boxes (side %.2g; status %d, %d, %d)", held, side, (int)st[0], (int)st[1],
		(int)st[2]);
	TEST_ASSERT(held == 3 && side <= 1e-4, msg);
	{
		/* (ending at the pole: the end's box every u, its v reaching the pole) */
		qaws_geodesic_enclosure* e = NULL;
		qaws_vec2 lo = get_uv(0, 0), hi = get_uv(0, 0);
		qaws_status const se = qaws_surface_geodesic_enclose(&e, sph, 0, get_uv(0.1, 0.7), get_uv(0, 1), (qaws_scalar)(0.5 * pi - (0.7 * pi - 0.5 * pi)), NULL);
		if (se == QAWS_STATUS_OK)
			qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, e);
		sprintf(msg, "enclosure ending at a sphere's pole: status %d, the end's box [%.3f, %.3f] x [%.6f, %.6f]", (int)se, (double)lo.x, (double)hi.x,
			(double)lo.y, (double)hi.y);
		TEST_ASSERT(se == QAWS_STATUS_OK && hi.x - lo.x >= 1 && hi.y >= 1 && lo.y > 0.99, msg);
		qaws_geodesic_enclosure_destroy(e);
	}
	qaws_surface_destroy(sph);
	qaws_curve_destroy(pa);
}

/* the NURBS hemisphere's pole (its edge v = 1 collapsed, the surface about it on the unit sphere): a meridian over it, a
   great circle by it, one from it (the closed form's ends, back by the closest point), and one ending at it */
static void test_nurbs_pole(void)
{
	static double const g[3][5] = { { 0.2, 0.5, 0, 1, 1.5 }, { 0.2, 0.5, 0.02, 1, 1.5 }, { 0.2, 1, 0, -1, 1 } };
	double const pi = 3.14159265358979323846;
	qaws_surface* s = get_hemisphere();
	unsigned int k, held = 0;
	double side = 0;
	qaws_status st[4] = { QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK };
	qaws_geodesic_enclosure* e = NULL;
	qaws_vec2 lo = get_uv(0, 0), hi = get_uv(0, 0);
	char msg[300];
	for (k = 0; k < 3; k++)
	{
		qaws_surface_eval_result r;
		double P[3], T[3], E[3], tn = 0, uv[2], sd = 1;
		unsigned int c;
		qaws_surface_evaluate(&r, s, (qaws_scalar)g[k][0], (qaws_scalar)g[k][1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		P[0] = r.position.x; P[1] = r.position.y; P[2] = r.position.z;
		T[0] = (double)r.du.x * g[k][2] + (double)r.dv.x * g[k][3];
		T[1] = (double)r.du.y * g[k][2] + (double)r.dv.y * g[k][3];
		T[2] = (double)r.du.z * g[k][2] + (double)r.dv.z * g[k][3];
		for (c = 0; c < 3; c++) tn += T[c] * T[c];
		for (c = 0; c < 3; c++) T[c] /= sqrt(tn), E[c] = P[c] * cos(g[k][4]) + T[c] * sin(g[k][4]);
		e = NULL;
		st[k] = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(g[k][0], g[k][1]), get_uv(g[k][2], g[k][3]), (qaws_scalar)g[k][4], NULL);
		if (st[k] == QAWS_STATUS_OK)
		{
			qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, e);
			get_back(s, E, 0.5 * ((double)lo.x + (double)hi.x), uv);
			if (get_inside(e, uv[0], uv[1], &sd))
				held++;
			side = fmax(side, sd);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	/* ending at the pole: from latitude 45 degrees (v = 0.5) up the meridian a quarter of pi */
	e = NULL;
	st[3] = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(0.2, 0.5), get_uv(0, 1), (qaws_scalar)(0.25 * pi), NULL);
	if (st[3] == QAWS_STATUS_OK)
		qaws_geodesic_enclosure_get_end(&lo, &hi, NULL, NULL, e);
	qaws_geodesic_enclosure_destroy(e);
	sprintf(msg, "enclosure through the NURBS hemisphere's pole: %u of 3 ends in their boxes (side %.2g; status %d, %d, %d); ending at it (status %d), "
		"its box [%.3f, %.3f] x [%.6f, %.6f]", held, side, (int)st[0], (int)st[1], (int)st[2], (int)st[3], (double)lo.x, (double)hi.x, (double)lo.y,
		(double)hi.y);
	TEST_ASSERT(held == 3 && side <= 1e-4 && st[3] == QAWS_STATUS_OK && hi.x - lo.x >= 1 && hi.y >= 1 && lo.y > 0.9, msg);
	qaws_surface_destroy(s);
}

/* the unit tangent at (u, v) of s along the (u, v) direction d, and the point */
static void get_unit(qaws_surface const* s, double u, double v, double du, double dv, double* P, double* T)
{
	qaws_surface_eval_result r;
	double tn = 0;
	unsigned int c;
	qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
	P[0] = r.position.x; P[1] = r.position.y; P[2] = r.position.z;
	T[0] = (double)r.du.x * du + (double)r.dv.x * dv; T[1] = (double)r.du.y * du + (double)r.dv.y * dv; T[2] = (double)r.du.z * du + (double)r.dv.z * dv;
	for (c = 0; c < 3; c++) tn += T[c] * T[c];
	for (c = 0; c < 3; c++) T[c] /= sqrt(tn);
}

/* crossings at poles: on the unit sphere of a half circle, two meridians over the north pole (crossing at it: the box
   reaching v = 1), a meridian and a great circle passing by it (their crossing +-(n1 x n2), the one north, inside its
   box); on the NURBS hemisphere two meridians over its pole */
static void test_pole_crossings(void)
{
	double const pi = 3.14159265358979323846;
	qaws_arc_segment ga;
	qaws_arc_desc ad;
	qaws_curve* pa = NULL;
	qaws_surface *sph, *hs = get_hemisphere();
	qaws_geodesic_enclosure *ea = NULL, *eb = NULL, *ec = NULL, *ha = NULL, *hb = NULL;
	qaws_vec2 lo[2], hi[2], lo2[2], hi2[2], lo3[2], hi3[2];
	unsigned int n1 = 9, n2 = 9, n3 = 9, c;
	qaws_status x1 = QAWS_STATUS_OK, x2 = QAWS_STATUS_OK, x3 = QAWS_STATUS_OK;
	double PA[3], TA[3], PC[3], TC[3], na[3], nc[3], X[3], xn = 0, xu = 0, xv = 0;
	int in2 = 0;
	char msg[400];
	memset(&ga, 0, sizeof(ga));
	ga.radius = 1; ga.angle_start = (qaws_scalar)(-0.5 * pi); ga.angle_end = (qaws_scalar)(0.5 * pi);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &ga; ad.segment_count = 1;
	qaws_curve_create_arc(&pa, &ad);
	sph = get_revolution(pa);
	qaws_surface_geodesic_enclose(&ea, sph, 0, get_uv(0.1, 0.7), get_uv(0, 1), 2, NULL);
	qaws_surface_geodesic_enclose(&eb, sph, 0, get_uv(0.35, 0.7), get_uv(0, 1), 2, NULL);
	qaws_surface_geodesic_enclose(&ec, sph, 0, get_uv(0.35, 0.7), get_uv(0.02, 1), 2, NULL);
	if (ea && eb)
		x1 = qaws_geodesic_enclosure_cross(lo, hi, &n1, ea, eb, 2);
	if (ea && ec)
	{
		x2 = qaws_geodesic_enclosure_cross(lo2, hi2, &n2, ea, ec, 2);
		/* the true crossing: the great circles' planes met, the point to the north */
		get_unit(sph, 0.1, 0.7, 0, 1, PA, TA);
		get_unit(sph, 0.35, 0.7, 0.02, 1, PC, TC);
		na[0] = PA[1] * TA[2] - PA[2] * TA[1]; na[1] = PA[2] * TA[0] - PA[0] * TA[2]; na[2] = PA[0] * TA[1] - PA[1] * TA[0];
		nc[0] = PC[1] * TC[2] - PC[2] * TC[1]; nc[1] = PC[2] * TC[0] - PC[0] * TC[2]; nc[2] = PC[0] * TC[1] - PC[1] * TC[0];
		X[0] = na[1] * nc[2] - na[2] * nc[1]; X[1] = na[2] * nc[0] - na[0] * nc[2]; X[2] = na[0] * nc[1] - na[1] * nc[0];
		for (c = 0; c < 3; c++) xn += X[c] * X[c];
		for (c = 0; c < 3; c++) X[c] /= (X[2] < 0 ? -1 : 1) * sqrt(xn);
		if (x2 == QAWS_STATUS_OK && n2 == 1)
		{
			xu = atan2(X[1], X[0]) / (2 * pi);
			xu += floor(0.5 * ((double)lo2[0].x + (double)hi2[0].x) - xu + 0.5);
			xv = (asin(X[2]) + 0.5 * pi) / pi;
			in2 = xu >= (double)lo2[0].x && xu <= (double)hi2[0].x && xv >= (double)lo2[0].y && xv <= (double)hi2[0].y;
		}
	}
	qaws_surface_geodesic_enclose(&ha, hs, 0, get_uv(0.2, 0.5), get_uv(0, 1), (qaws_scalar)1.5, NULL);
	qaws_surface_geodesic_enclose(&hb, hs, 0, get_uv(0.45, 0.5), get_uv(0, 1), (qaws_scalar)1.5, NULL);
	if (ha && hb)
		x3 = qaws_geodesic_enclosure_cross(lo3, hi3, &n3, ha, hb, 2);
	sprintf(msg, "crossings at poles certified: two meridians %u (status %d, v to %.6f), a meridian and a great circle by the pole %u (status %d, "
		"(%.5f, %.5f) inside %d), the NURBS hemisphere's meridians %u (status %d, v to %.6f)", n1, (int)x1, n1 ? (double)hi[0].y : 0, n2, (int)x2, xu,
		xv, in2, n3, (int)x3, n3 ? (double)hi3[0].y : 0);
	TEST_ASSERT(ea && eb && ec && ha && hb && x1 == QAWS_STATUS_OK && n1 == 1 && hi[0].y >= 1 && x2 == QAWS_STATUS_OK && n2 == 1 && in2 &&
		x3 == QAWS_STATUS_OK && n3 == 1 && hi3[0].y >= 1, msg);
	{
		/* a triangle with its corner C by the pole (colatitude 0.094), all of it within the cap's reach: an arrangement
		   with its corners declared, met in the cap chart; its area round Girard's */
		static double const T[3][2] = { { 0.1, 0.75 }, { 0.35, 0.75 }, { 0.2, 0.97 } };
		static unsigned int const next[3] = { 1, 2, 0 };
		qaws_geodesic_segment g[3];
		qaws_scalar alo = 0, ahi = 0;
		unsigned int ncr = 9;
		double const ex = get_triangle(sph, T, g);
		qaws_status const sc = qaws_surface_geodesics_certify(&ncr, sph, g, next, 3, 0, NULL);
		qaws_status const sa = qaws_surface_geodesic_polygon_area(&alo, &ahi, sph, g, 3, 0, 1024, NULL);
		sprintf(msg, "a triangle by the pole: certified (status %d, %u crossings), its area in [%.6f, %.6f] (status %d), Girard's %.6f", (int)sc, ncr,
			(double)alo, (double)ahi, (int)sa, ex);
		TEST_ASSERT(sc == QAWS_STATUS_OK && ncr == 0 && sa == QAWS_STATUS_OK && alo <= ex && ex <= ahi && ahi - alo < 0.1 * ex, msg);
	}
	qaws_geodesic_enclosure_destroy(ea); qaws_geodesic_enclosure_destroy(eb); qaws_geodesic_enclosure_destroy(ec);
	qaws_geodesic_enclosure_destroy(ha); qaws_geodesic_enclosure_destroy(hb);
	qaws_surface_destroy(sph); qaws_surface_destroy(hs);
	qaws_curve_destroy(pa);
}

/* the geodesic on the ellipsoid of semi-axes ax from the point y[0..2] along the unit tangent y[3..5], moved to arc
   length L: RK4 (20000 steps) on x'' = -(t . H t / |g|^2) g, g the gradient and H the Hessian of
   x^2/a^2 + y^2/b^2 + z^2/c^2 */
static void get_ellipsoid_geodesic(double const* ax, double* y, double L)
{
	double const h = L / 20000;
	unsigned int i, k, c;
	for (i = 0; i < 20000; i++)
	{
		double d[4][6];
		for (k = 0; k < 4; k++)
		{
			double p[6], tt = 0, xx = 0;
			for (c = 0; c < 6; c++) p[c] = y[c] + (k ? (k == 3 ? h : 0.5 * h) * d[k - 1][c] : 0);
			for (c = 0; c < 3; c++) tt += p[3 + c] * p[3 + c] / (ax[c] * ax[c]), xx += p[c] * p[c] / (ax[c] * ax[c] * ax[c] * ax[c]);
			for (c = 0; c < 3; c++) d[k][c] = p[3 + c], d[k][3 + c] = -tt / xx * p[c] / (ax[c] * ax[c]);
		}
		for (c = 0; c < 6; c++) y[c] += h / 6 * (d[0][c] + 2 * d[1][c] + 2 * d[2][c] + d[3][c]);
	}
}

/* the NURBS half-ellipsoid of semi-axes 1.5, 1, 0.8 (the hemisphere's points scaled): its pole on no sphere, a quadric's
   cap. Four geodesics from latitude 45 degrees (v = 0.5) up along the parameter's meridian, over the pole 1.6 long:
   two along the knot lines u = 0 and u = 0.25 (the principal sections; C1 lines, the Christoffel symbols jumping
   across them), two 0.02 off them; their ends by RK4 on the implicit ellipsoid, back to (u, v) by the closest point,
   inside the end boxes, in fewer than 20000 steps each (first-order steps along a line took 100000 and more) */
static void test_ellipsoid_pole(void)
{
	static double const sc[3] = { 1.5, 1, 0.8 }, L = 1.6;
	qaws_surface* s = get_hemisphere_ks(0, sc);
	unsigned int k, held = 0, steps = 0;
	double side = 0;
	qaws_status st[4] = { QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK };
	char msg[300];
	for (k = 0; k < 4; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		qaws_surface_eval_result r;
		double const u0 = 0.25 * (k & 1) + 0.02 * (k >> 1);
		double y[6], tn = 0, uv[2], sd = 1;
		unsigned int c;
		qaws_surface_evaluate(&r, s, (qaws_scalar)u0, (qaws_scalar)0.5, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DV);
		y[0] = r.position.x; y[1] = r.position.y; y[2] = r.position.z;
		y[3] = r.dv.x; y[4] = r.dv.y; y[5] = r.dv.z;
		for (c = 3; c < 6; c++) tn += y[c] * y[c];
		for (c = 3; c < 6; c++) y[c] /= sqrt(tn);
		get_ellipsoid_geodesic(sc, y, L);
		st[k] = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(u0, 0.5), get_uv(0, 1), (qaws_scalar)L, NULL);
		if (st[k] == QAWS_STATUS_OK)
		{
			qaws_vec2 elo, ehi;
			qaws_geodesic_enclosure_get_end(&elo, &ehi, NULL, NULL, e);
			get_back(s, y, 0.5 * ((double)elo.x + (double)ehi.x), uv);
			if (get_inside(e, uv[0], uv[1], &sd))
				held++;
			side = fmax(side, sd);
			if (qaws_geodesic_enclosure_get_step_count(e) > steps)
				steps = qaws_geodesic_enclosure_get_step_count(e);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure over an ellipsoid's pole: %u of 4 geodesics' ends in their boxes (side %.2g, at most %u steps; status %d, %d, %d, %d)",
		held, side, steps, (int)st[0], (int)st[1], (int)st[2], (int)st[3]);
	TEST_ASSERT(held == 4 && side <= 1e-4 && steps < 20000, msg);
	qaws_surface_destroy(s);
}

/* a dome closed in u, a B-spline of degree du (3 or 2) periodic in u (8 points a ring at angles 2 pi i / 8, wrapped
   by du; uniform knots, so C^(du - 1) across them and its seam) and cubic clamped in v (6 rings, knots at quarters),
   ring 0 its pole and ring 1 level with it (a tangent plane there): on no quadric. Each point's parameter u =
   (i + (1 - du) / 2) / 8 (a knot when du = 3) a mirror's plane section, and so halfway between two (a knot when
   du = 2), each such meridian and the one opposite one geodesic through the pole */
static qaws_surface* get_dome(unsigned int du)
{
	static double const R[6] = { 0, 0.2, 0.45, 0.65, 0.85, 0.95 }, Z[6] = { 1, 1, 0.9, 0.7, 0.35, 0 };
	static qaws_scalar const kv[10] = { 0, 0, 0, 0, (qaws_scalar)0.25, (qaws_scalar)0.5, 1, 1, 1, 1 };
	qaws_scalar ku[15];
	qaws_vec3 cp[66];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 9 + 2 * du; i++) ku[i] = (qaws_scalar)(((double)i - du) / 8);
	for (i = 0; i < 8 + du; i++)
		for (j = 0; j < 6; j++)
		{
			double const a = 6.283185307179586 * (i % 8) / 8;
			cp[6 * i + j].x = (qaws_scalar)(R[j] * cos(a)); cp[6 * i + j].y = (qaws_scalar)(R[j] * sin(a)); cp[6 * i + j].z = (qaws_scalar)Z[j];
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = du; d.v_degree = 3; d.control_points = cp; d.u_point_count = 8 + du; d.v_point_count = 6;
	d.u_knots = ku; d.u_knot_count = 9 + 2 * du; d.v_knots = kv; d.v_knot_count = 10;
	qaws_surface_create_bspline(&s, &d);
	return s;
}

/* the geodesic of s from y = (u, v, u', v') moved to arc length L: RK4 in (u, v), n steps, the Christoffel symbols
   from the evaluator's derivatives to the second order */
static void get_uv_geodesic(qaws_surface const* s, double* y, double L, unsigned int n)
{
	double const h = L / n;
	unsigned int i, k, c;
	for (i = 0; i < n; i++)
	{
		double d[4][4];
		for (k = 0; k < 4; k++)
		{
			double p[4], S[5][3], E = 0, F = 0, G = 0, a[3][2] = { { 0, 0 }, { 0, 0 }, { 0, 0 } }, q0, q1;
			qaws_surface_eval_result r;
			for (c = 0; c < 4; c++) p[c] = y[c] + (k ? (k == 3 ? h : 0.5 * h) * d[k - 1][c] : 0);
			qaws_surface_evaluate(&r, s, (qaws_scalar)p[0], (qaws_scalar)p[1], QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DUU |
				QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV);
			S[0][0] = r.du.x; S[0][1] = r.du.y; S[0][2] = r.du.z; S[1][0] = r.dv.x; S[1][1] = r.dv.y; S[1][2] = r.dv.z;
			S[2][0] = r.duu.x; S[2][1] = r.duu.y; S[2][2] = r.duu.z; S[3][0] = r.duv.x; S[3][1] = r.duv.y; S[3][2] = r.duv.z;
			S[4][0] = r.dvv.x; S[4][1] = r.dvv.y; S[4][2] = r.dvv.z;
			for (c = 0; c < 3; c++)
			{
				E += S[0][c] * S[0][c]; F += S[0][c] * S[1][c]; G += S[1][c] * S[1][c];
				a[0][0] += S[2][c] * S[0][c]; a[0][1] += S[2][c] * S[1][c]; a[1][0] += S[3][c] * S[0][c]; a[1][1] += S[3][c] * S[1][c];
				a[2][0] += S[4][c] * S[0][c]; a[2][1] += S[4][c] * S[1][c];
			}
			/* a^k = -G^k_ij w^i w^j, G^k_ij = g^kl S_ij . S_l */
			q0 = a[0][0] * p[2] * p[2] + 2 * a[1][0] * p[2] * p[3] + a[2][0] * p[3] * p[3];
			q1 = a[0][1] * p[2] * p[2] + 2 * a[1][1] * p[2] * p[3] + a[2][1] * p[3] * p[3];
			d[k][0] = p[2]; d[k][1] = p[3];
			d[k][2] = -(G * q0 - F * q1) / (E * G - F * F);
			d[k][3] = -(E * q1 - F * q0) / (E * G - F * F);
		}
		for (c = 0; c < 4; c++) y[c] += h / 6 * (d[0][c] + 2 * d[1][c] + 2 * d[2][c] + d[3][c]);
	}
}

/* the dome's pole, on no quadric: its cap chart the surface's own graph over the tangent plane, the pole only G1 (F's
   second derivatives there depending on the way in). At width 1e-5, from v = 0.6 1.2 long: the meridian u = 0.3125
   over the pole, its end on u = 0.8125 by the arc length (a period copy); two geodesics heading 0.02 and 0.05 off it
   in u, by the pole (within v = 0.018 and 0.045 of it, in the cap), their ends by RK4 in (u, v) (f64; in floats the
   evaluator is coarser than the boxes); inside the end boxes, in fewer than 20000 steps each. (At the default width the
   meridian takes 18578 steps, its box 9.4e-6.) With du = 2 every knot in u a C1 line, the seam one, F's second
   derivatives jumping across their images (curves through the pole), the steps across them first order: those, and
   the meridian u = 0.25 along one into u = 0.75 by the arc length too, the RK4 ends by 400000 steps (100000 miss by
   3e-5 there); the meridians' boxes 2.7e-3 and 9.8e-4, no narrower from the default width (3.6e-3 and 8.9e-4, in
   39253 and 141317 steps) */
static void test_general_pole(unsigned int du)
{
	static double const off[4] = { 0, 0.02, 0.05, 0 }, ua[4] = { 0.3125, 0.3125, 0.3125, 0.25 };
	qaws_surface* s = get_dome(du);
	double const L = 1.2;
	double vend[4] = { 0, 0, 0, 0 }, side = 0;
	unsigned int h, k, held = 0, steps = 0, n = du == 2 ? 4 : 3;
	qaws_status st[4] = { QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK };
	char msg[300];
	for (k = 0; k < 4; k += 3)
	{
		double const s1 = get_v_arc(s, ua[k], 0, 0.6);
		double lo = 0, hi = 1;
		for (h = 0; h < 50; h++)
		{
			double const mid = 0.5 * (lo + hi);
			if (get_v_arc(s, ua[k] + 0.5, 0, mid) < L - s1) lo = mid;
			else hi = mid;
		}
		vend[k] = 0.5 * (lo + hi);
	}
	for (k = 0; k < n; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		double y[4] = { ua[k] + 0.5, vend[k], 0, 0 }, sd = 1;
		st[k] = qaws_surface_geodesic_enclose(&e, s, (qaws_scalar)1e-5, get_uv(ua[k], 0.6), get_uv(off[k], -1), (qaws_scalar)L, NULL);
		if (off[k] != 0 && !GET_F32)
		{
			qaws_surface_eval_result r;
			double nr = 0;
			qaws_surface_evaluate(&r, s, (qaws_scalar)ua[k], (qaws_scalar)0.6, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
			nr += (off[k] * r.du.x - r.dv.x) * (off[k] * r.du.x - r.dv.x) + (off[k] * r.du.y - r.dv.y) * (off[k] * r.du.y - r.dv.y);
			nr += (off[k] * r.du.z - r.dv.z) * (off[k] * r.du.z - r.dv.z);
			y[0] = ua[k]; y[1] = 0.6; y[2] = off[k] / sqrt(nr); y[3] = -1 / sqrt(nr);
			get_uv_geodesic(s, y, L, du == 2 ? 400000 : 100000);
		}
		if (st[k] == QAWS_STATUS_OK)
		{
			qaws_vec2 elo, ehi;
			qaws_geodesic_enclosure_get_end(&elo, &ehi, NULL, NULL, e);
			y[0] += floor(0.5 * ((double)elo.x + (double)ehi.x) - y[0] + 0.5);
			if (get_inside(e, y[0], y[1], &sd) || (off[k] != 0 && GET_F32))
				held++;
			side = fmax(side, sd);
			if (qaws_geodesic_enclosure_get_step_count(e) > steps)
				steps = qaws_geodesic_enclosure_get_step_count(e);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure over a pole on no quadric (a B-spline dome's, degree %u in u): %u of %u ends in their boxes (side %.2g, at most %u steps; status %d, %d, %d, %d)",
		du, held, n, side, steps, (int)st[0], (int)st[1], (int)st[2], (int)st[3]);
	TEST_ASSERT(held == n && side <= (du == 2 ? 5e-3 : 1e-3) && steps < 20000, msg);
	qaws_surface_destroy(s);
}

/* a whole turn of a cubic Bezier profile (r, h) from (0, 1) on the axis, its tangent there across it ((0.4, 1) next),
   to (1, 0): a pole on no sphere, its cap chart F(x, y) = f(rho) from the profile (f''' not vanishing at the pole, so
   F only C2 there). From v = 0.6, 1.2 long: the meridian u = 0.1 over the pole, its end on u = 0.6 by the arc length
   (a period copy); two geodesics heading 0.05 and 0.15 off it in u, by the pole, their ends by RK4 in (u, v) (f64);
   inside the end boxes, in fewer than 20000 steps each */
static void test_rev_pole(void)
{
	static qaws_scalar const pts[8] = { 0, 1, (qaws_scalar)0.4, 1, (qaws_scalar)0.8, (qaws_scalar)0.6, 1, 0 };
	static double const off[3] = { 0, 0.05, 0.15 };
	qaws_bezier_desc bd;
	qaws_curve* c = NULL;
	qaws_surface* s;
	double const L = 1.2;
	double lo = 0, hi = 1, side = 0, s1;
	unsigned int h, k, held = 0, steps = 0;
	qaws_status st[3] = { QAWS_STATUS_OK, QAWS_STATUS_OK, QAWS_STATUS_OK };
	char msg[300];
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 3; bd.control_points = pts; bd.control_point_count = 4;
	qaws_curve_create_bezier(&c, &bd);
	s = get_revolution(c);
	s1 = get_v_arc(s, 0.1, 0, 0.6);
	for (h = 0; h < 50; h++)
	{
		double const mid = 0.5 * (lo + hi);
		if (get_v_arc(s, 0.6, 0, mid) < L - s1) lo = mid;
		else hi = mid;
	}
	for (k = 0; k < 3; k++)
	{
		qaws_geodesic_enclosure* e = NULL;
		double y[4] = { 0.6, 0.5 * (lo + hi), 0, 0 }, sd = 1;
		st[k] = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(0.1, 0.6), get_uv(off[k], -1), (qaws_scalar)L, NULL);
		if (k > 0 && !GET_F32)
		{
			qaws_surface_eval_result r;
			double nr = 0;
			qaws_surface_evaluate(&r, s, (qaws_scalar)0.1, (qaws_scalar)0.6, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
			nr += (off[k] * r.du.x - r.dv.x) * (off[k] * r.du.x - r.dv.x) + (off[k] * r.du.y - r.dv.y) * (off[k] * r.du.y - r.dv.y);
			nr += (off[k] * r.du.z - r.dv.z) * (off[k] * r.du.z - r.dv.z);
			y[0] = 0.1; y[1] = 0.6; y[2] = off[k] / sqrt(nr); y[3] = -1 / sqrt(nr);
			get_uv_geodesic(s, y, L, 100000);
		}
		if (st[k] == QAWS_STATUS_OK)
		{
			qaws_vec2 elo, ehi;
			qaws_geodesic_enclosure_get_end(&elo, &ehi, NULL, NULL, e);
			y[0] += floor(0.5 * ((double)elo.x + (double)ehi.x) - y[0] + 0.5);
			if (get_inside(e, y[0], y[1], &sd) || (k > 0 && GET_F32))
				held++;
			side = fmax(side, sd);
			if (qaws_geodesic_enclosure_get_step_count(e) > steps)
				steps = qaws_geodesic_enclosure_get_step_count(e);
		}
		qaws_geodesic_enclosure_destroy(e);
	}
	sprintf(msg, "enclosure over a revolution's pole of a spline profile: %u of 3 ends in their boxes (side %.2g, at most %u steps; status %d, %d, %d)",
		held, side, steps, (int)st[0], (int)st[1], (int)st[2]);
	TEST_ASSERT(held == 3 && side <= 1e-4 && steps < 20000, msg);
	qaws_surface_destroy(s);
	qaws_curve_destroy(c);
}

/* cones' apexes (an edge in v one point with no tangent plane: no pole's chart): a whole turn of the segment (0, 1) to
   (1, 0), and a periodic bicubic B-spline in u whose rings (8 points) fall away from their apex. A meridian into the
   apex refused (NUMERICAL_FAILURE: the steps shrank with the distance, without end); on the cone of revolution a
   geodesic heading 0.3 off it, passing the apex, its end by RK4 in (u, v) inside its box (f64) */
static void test_cone_apex(void)
{
	static qaws_scalar const pts[4] = { 0, 1, 1, 0 };
	static double const R[4] = { 0, 0.3, 0.6, 0.9 }, Z[4] = { 1, 0.7, 0.4, 0.1 };
	static qaws_scalar const kv[8] = { 0, 0, 0, 0, 1, 1, 1, 1 };
	qaws_bezier_desc bd;
	qaws_surface_bspline_desc d;
	qaws_scalar ku[15];
	qaws_vec3 cp[44];
	qaws_curve* c = NULL;
	qaws_surface *s, *sb = NULL;
	qaws_geodesic_enclosure* e = NULL;
	qaws_status s1, s2, s3;
	double y[4] = { 0.1, 0.6, 0, 0 }, side = 1, nr = 0;
	unsigned int i, j;
	int in = 0;
	char msg[300];
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = pts; bd.control_point_count = 2;
	qaws_curve_create_bezier(&c, &bd);
	s = get_revolution(c);
	s1 = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(0.1, 0.6), get_uv(0, -1), (qaws_scalar)1.2, NULL);
	qaws_geodesic_enclosure_destroy(e);
	e = NULL;
	s2 = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(0.1, 0.6), get_uv(0.3, -1), (qaws_scalar)1.2, NULL);
	if (s2 == QAWS_STATUS_OK)
	{
		qaws_surface_eval_result r;
		qaws_vec2 elo, ehi;
		qaws_surface_evaluate(&r, s, (qaws_scalar)0.1, (qaws_scalar)0.6, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		nr = (0.3 * r.du.x - r.dv.x) * (0.3 * r.du.x - r.dv.x) + (0.3 * r.du.y - r.dv.y) * (0.3 * r.du.y - r.dv.y) +
			(0.3 * r.du.z - r.dv.z) * (0.3 * r.du.z - r.dv.z);
		y[2] = 0.3 / sqrt(nr); y[3] = -1 / sqrt(nr);
		if (!GET_F32)
			get_uv_geodesic(s, y, 1.2, 100000);
		qaws_geodesic_enclosure_get_end(&elo, &ehi, NULL, NULL, e);
		y[0] += floor(0.5 * ((double)elo.x + (double)ehi.x) - y[0] + 0.5);
		in = get_inside(e, y[0], y[1], &side) || GET_F32;
	}
	qaws_geodesic_enclosure_destroy(e);
	e = NULL;
	for (i = 0; i < 15; i++) ku[i] = (qaws_scalar)(((double)i - 3) / 8);
	for (i = 0; i < 11; i++)
		for (j = 0; j < 4; j++)
		{
			double const a = 6.283185307179586 * (i % 8) / 8;
			cp[4 * i + j].x = (qaws_scalar)(R[j] * cos(a)); cp[4 * i + j].y = (qaws_scalar)(R[j] * sin(a)); cp[4 * i + j].z = (qaws_scalar)Z[j];
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 3; d.v_degree = 3; d.control_points = cp; d.u_point_count = 11; d.v_point_count = 4;
	d.u_knots = ku; d.u_knot_count = 15; d.v_knots = kv; d.v_knot_count = 8;
	qaws_surface_create_bspline(&sb, &d);
	s3 = qaws_surface_geodesic_enclose(&e, sb, 0, get_uv(0.3125, 0.6), get_uv(0, -1), (qaws_scalar)1.2, NULL);
	qaws_geodesic_enclosure_destroy(e);
	sprintf(msg, "enclosure by cones' apexes: a meridian into one refused (%d; of a B-spline, %d), one passing it ending in its box %d (side %.2g, status %d)",
		(int)s1, (int)s3, in, side, (int)s2);
	TEST_ASSERT(s1 == QAWS_STATUS_NUMERICAL_FAILURE && s3 == QAWS_STATUS_NUMERICAL_FAILURE && s2 == QAWS_STATUS_OK && in && side <= 1e-4, msg);
	qaws_surface_destroy(s); qaws_surface_destroy(sb);
	qaws_curve_destroy(c);
}

/* two geodesic triangles on the bump (edges: shortest paths): their crossings
   certified as the float curves' count; one's area bounded round the float
   region's */
static void test_polygons(void)
{
	static double const T[2][3][2] = { { { 0.15, 0.2 }, { 0.75, 0.3 }, { 0.4, 0.8 } }, { { 0.3, 0.45 }, { 0.85, 0.55 }, { 0.6, 0.15 } } };
	qaws_surface* s = get_bump();
	qaws_surface_curve* c[6] = { NULL };
	qaws_geodesic_segment g[6];
	qaws_surface_crossing x[8];
	qaws_surface_path p;
	qaws_surface_region* rg = NULL;
	qaws_scalar A = 0, lo = 0, hi = 0;
	qaws_status st = QAWS_STATUS_OK, sc, sa, nc;
	unsigned int i, j, n = 0, nf = 0, ni, m = 0;
	static unsigned int const corner[6] = { 1, 2, 0, 4, 5, 3 };   /* each triangle closed: an edge ends where the next starts */
	/* (in f32 the edges' data, a float fit's start and tangent, miss the corners by about
	   1e-5: tubes that wide, so a corner's two tubes meet) */
	qaws_scalar const tube = (qaws_scalar)(GET_F32 ? 1e-4 : 0);
	char msg[300];
	for (i = 0; i < 6 && st == QAWS_STATUS_OK; i++)
	{
		double const* a = T[i / 3][i % 3];
		double const* b = T[i / 3][(i + 1) % 3];
		qaws_eval_result_2d e;
		qaws_range r;
		if ((st = qaws_surface_curve_create_shortest_path(&c[i], s, NULL, get_uv(a[0], a[1]), get_uv(b[0], b[1]), 0, NULL)) != QAWS_STATUS_OK)
			break;
		r = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(c[i]));
		qaws_curve_evaluate_2d(&e, qaws_surface_curve_get_uv(c[i]), r.min_value, QAWS_EVAL_FLAG_D1);
		g[i].start = get_uv(a[0], a[1]); g[i].direction = e.d1;
		qaws_surface_curve_get_length(&g[i].length, c[i]);
	}
	sc = st ? st : qaws_surface_geodesics_certify(&n, s, g, corner, 6, tube, NULL);
	/* the same corners undeclared: ends a hair apart, never taken as shared */
	nc = st ? st : qaws_surface_geodesics_certify(&m, s, g, NULL, 6, tube, NULL);
	sprintf(msg, "certified arrangement: the triangles' corners undeclared fail (status %d)", (int)nc);
	TEST_ASSERT(nc == QAWS_STATUS_CERTIFICATION_FAILED, msg);
	for (i = 0; i < 3 && st == QAWS_STATUS_OK; i++)
		for (j = 3; j < 6; j++)
			if (qaws_surface_curve_intersect(x, &ni, c[i], c[j], 8) == QAWS_STATUS_OK)
				nf += ni;
	sprintf(msg, "certified arrangement: two geodesic triangles on the bump, %u crossings (status %d), the float curves' %u", n, (int)sc, nf);
	TEST_ASSERT(st == QAWS_STATUS_OK && sc == QAWS_STATUS_OK && n == nf && n > 0, msg);
	sa = st;
	if (st == QAWS_STATUS_OK)
	{
		p.curves = (qaws_surface_curve const* const*)c; p.curve_count = 3; p.closed = 1;
		if (qaws_surface_clip(&rg, s, &p, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO) == QAWS_STATUS_OK)
			qaws_surface_region_get_area(&A, rg);
		sa = qaws_surface_geodesic_polygon_area(&lo, &hi, s, g, 3, 0, 512, NULL);
	}
	sprintf(msg, "certified area: a geodesic triangle in [%.6f, %.6f] (status %d), the float region's %.6f", (double)lo, (double)hi, (int)sa, (double)A);
	TEST_ASSERT(sa == QAWS_STATUS_OK && lo <= A && A <= hi && hi - lo < 0.06 * A, msg);
	qaws_surface_region_destroy(rg);
	for (i = 0; i < 6; i++) qaws_surface_curve_destroy(c[i]);
	qaws_surface_destroy(s);
}

/* the identity plane: straight segments, their exact geometry known */
static qaws_geodesic_segment get_line(double x0, double y0, double x1, double y1)
{
	qaws_geodesic_segment g;
	g.start = get_uv(x0, y0); g.direction = get_uv(x1 - x0, y1 - y0);
	g.length = (qaws_scalar)hypot(x1 - x0, y1 - y0);
	return g;
}

/* two false certifications found in review, kept as regressions:
   - a C (a square less a cavity reached by a passage 0.002 wide): the
     tubes' cells close the passage, so the cavity was taken as inside;
     its area 0.4796 must lie in the bounds;
   - two segments crossing 5e-8 from one's end and the other's start: their
     ends near was taken as a shared corner, the crossing dropped; it must
     be counted or fail, never certified as none */
static void test_review_cases(void)
{
	static double const C[12][2] = { { 0.1, 0.1 }, { 0.9, 0.1 }, { 0.9, 0.9 }, { 0.1, 0.9 }, { 0.1, 0.501 }, { 0.3, 0.501 },
		{ 0.3, 0.7 }, { 0.7, 0.7 }, { 0.7, 0.3 }, { 0.3, 0.3 }, { 0.3, 0.499 }, { 0.1, 0.499 } };
	qaws_surface_bilinear_desc d;
	qaws_surface* s = NULL;
	qaws_geodesic_segment g[12], h[2];
	qaws_scalar lo = 0, hi = 0;
	qaws_status sa, sc;
	unsigned int i, n = 99;
	char msg[300];
	memset(&d, 0, sizeof(d));
	d.p10.x = 1; d.p01.y = 1; d.p11.x = 1; d.p11.y = 1;
	qaws_surface_create_bilinear(&s, &d);
	for (i = 0; i < 12; i++) g[i] = get_line(C[i][0], C[i][1], C[(i + 1) % 12][0], C[(i + 1) % 12][1]);
	sa = qaws_surface_geodesic_polygon_area(&lo, &hi, s, g, 12, 0, 0, NULL);
	sprintf(msg, "certified area: a C whose passage the grid closes, [%.6f, %.6f] (status %d) holding 0.4796", (double)lo, (double)hi, (int)sa);
	TEST_ASSERT(sa == QAWS_STATUS_CERTIFICATION_FAILED || (sa == QAWS_STATUS_OK && lo <= 0.4796 && 0.4796 <= hi), msg);
	TEST_ASSERT(sa == QAWS_STATUS_OK && hi - lo < 0.05, "certified area: the C's bounds proven, not refused");
	h[0] = get_line(0.2, 0.5, 0.5, 0.5);
	h[1] = get_line(0.49999995, 0.49999995, 0.49999995, 0.79999995);
	sc = qaws_surface_geodesics_certify(&n, s, h, NULL, 2, 0, NULL);
	sprintf(msg, "certified arrangement: a crossing 5e-8 from the ends, %u (status %d), never certified as none", n, (int)sc);
	TEST_ASSERT(sc == QAWS_STATUS_CERTIFICATION_FAILED || (sc == QAWS_STATUS_OK && n == 1), msg);
	qaws_surface_destroy(s);
}

static void test_refusals(void)
{
	static qaws_scalar const hp[4] = { 1, (qaws_scalar)-0.5, 1, (qaws_scalar)0.5 }, hd[4] = { 0, 1, 0, 1 };
	qaws_hermite_desc hd2;
	qaws_curve* prof = NULL;
	qaws_surface_revolution_desc rd;
	qaws_surface *rev = NULL, *s = get_bump();
	qaws_geodesic_enclosure* e = NULL;
	qaws_status s1, s2;
	char msg[200];
	memset(&hd2, 0, sizeof(hd2));
	hd2.dimension = QAWS_DIMENSION_2D; hd2.degree = 3; hd2.points = hp; hd2.derivatives = hd; hd2.point_count = 2; hd2.derivative_count = 2;
	qaws_curve_create_hermite(&prof, &hd2);
	memset(&rd, 0, sizeof(rd));
	rd.profile = prof; rd.axis_direction.z = 1;
	qaws_surface_create_revolution(&rev, &rd);
	s1 = qaws_surface_geodesic_enclose(&e, rev, 0, get_uv(0.5, 0.5), get_uv(1, 0), (qaws_scalar)0.5, NULL);
	qaws_geodesic_enclosure_destroy(e);
	e = NULL;
	s2 = qaws_surface_geodesic_enclose(&e, s, 0, get_uv(0.5, 0.5), get_uv(1, 0.2), (qaws_scalar)3, NULL);
	qaws_geodesic_enclosure_destroy(e);
	sprintf(msg, "enclosure refused: a surface of revolution of a Hermite profile (%d), a geodesic leaving the domain (%d)", (int)s1, (int)s2);
	TEST_ASSERT(s1 == QAWS_STATUS_UNSUPPORTED_OPERATION && s2 == QAWS_STATUS_OUT_OF_RANGE, msg);
	{
		qaws_surface *kinked = get_double_knot(1), *smooth = get_double_knot(0);
		qaws_status s3, s4;
		s3 = qaws_surface_geodesic_enclose(&e, kinked, 0, get_uv(0.2, 0.5), get_uv(1, 0.1), (qaws_scalar)0.9, NULL);
		qaws_geodesic_enclosure_destroy(e);
		e = NULL;
		s4 = qaws_surface_geodesic_enclose(&e, smooth, 0, get_uv(0.2, 0.5), get_uv(1, 0.1), (qaws_scalar)0.9, NULL);
		qaws_geodesic_enclosure_destroy(e);
		e = NULL;
		sprintf(msg, "enclosure: a double knot meeting at a kink refused (%d), one meeting with the same tangent taken (%d)", (int)s3, (int)s4);
		TEST_ASSERT(s3 == QAWS_STATUS_UNSUPPORTED_OPERATION && s4 == QAWS_STATUS_OK, msg);
		qaws_surface_destroy(kinked); qaws_surface_destroy(smooth);
	}
	{
		/* a profile of two arcs from (1.5, 0): on along an S (the same tangent) taken, or round a corner refused */
		static double const hpi = 1.57079632679489661923;
		qaws_arc_segment ar[2];
		qaws_arc_desc ad;
		qaws_curve *ps = NULL, *pk = NULL;
		qaws_surface *rs, *rk;
		qaws_status s5, s6;
		memset(ar, 0, sizeof(ar));
		ar[0].center[0] = 1; ar[0].radius = (qaws_scalar)0.5; ar[0].angle_start = (qaws_scalar)-hpi; ar[0].angle_end = 0;
		ar[1].center[0] = 2; ar[1].radius = (qaws_scalar)0.5; ar[1].angle_start = (qaws_scalar)(2 * hpi); ar[1].angle_end = (qaws_scalar)hpi;
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segments = ar; ad.segment_count = 2;
		qaws_curve_create_arc(&ps, &ad);
		ar[1].center[0] = (qaws_scalar)1.5; ar[1].center[1] = (qaws_scalar)0.5; ar[1].angle_start = (qaws_scalar)-hpi; ar[1].angle_end = 0;
		qaws_curve_create_arc(&pk, &ad);
		rs = get_revolution(ps);
		rk = get_revolution(pk);
		s5 = qaws_surface_geodesic_enclose(&e, rs, 0, get_uv(0.3, 0.4), get_uv(0.2, 1), (qaws_scalar)0.5, NULL);
		qaws_geodesic_enclosure_destroy(e);
		e = NULL;
		s6 = qaws_surface_geodesic_enclose(&e, rk, 0, get_uv(0.3, 0.4), get_uv(0.2, 1), (qaws_scalar)0.5, NULL);
		qaws_geodesic_enclosure_destroy(e);
		e = NULL;
		sprintf(msg, "enclosure: a profile of two arcs joined with one tangent taken (%d), round a corner refused (%d)", (int)s5, (int)s6);
		TEST_ASSERT(s5 == QAWS_STATUS_OK && s6 == QAWS_STATUS_UNSUPPORTED_OPERATION, msg);
		{
			/* (a NURBS double knot its weights no longer make tangent: refused) */
			qaws_surface* hk = get_hemisphere_k(1);
			qaws_status const s7 = qaws_surface_geodesic_enclose(&e, hk, 0, get_uv(0.1, 0.3), get_uv(1, 0.1), (qaws_scalar)0.5, NULL);
			qaws_geodesic_enclosure_destroy(e);
			e = NULL;
			sprintf(msg, "enclosure: a NURBS double knot whose weights break its tangent refused (%d)", (int)s7);
			TEST_ASSERT(s7 == QAWS_STATUS_UNSUPPORTED_OPERATION, msg);
			qaws_surface_destroy(hk);
		}
		qaws_surface_destroy(rs); qaws_surface_destroy(rk);
		qaws_curve_destroy(ps); qaws_curve_destroy(pk);
	}
	qaws_surface_destroy(rev); qaws_surface_destroy(s);
	qaws_curve_destroy(prof);
}

/* progress (qaws_progress) on test_polygons' two triangles: one edge enclosed, the arrangement certified, a triangle's
   area; each with its stages in order and as without, then cancelled at the first poll, a quarter, half and the last of
   its polls: QAWS_STATUS_CANCELLED, no enclosure, the outputs untouched */
static qaws_surface* get_pg_s;
static qaws_geodesic_segment get_pg_g[6];

static int get_pg_run(unsigned int what, tp_log* log, int cancel_at)
{
	static unsigned int const corner[6] = { 1, 2, 0, 4, 5, 3 };
	qaws_scalar const tube = (qaws_scalar)(GET_F32 ? 1e-4 : 0);
	qaws_progress pr;
	qaws_status st = QAWS_STATUS_OK, sp = QAWS_STATUS_OK;
	int same = 0;
	tp_attach(&pr, log, cancel_at);
	if (what == 0)
	{
		qaws_geodesic_enclosure *e = NULL, *ep = NULL;
		st = qaws_surface_geodesic_enclose(&e, get_pg_s, 0, get_pg_g[0].start, get_pg_g[0].direction, get_pg_g[0].length, &pr);
		if (cancel_at)
			same = !e;
		else
		{
			qaws_vec2 a[2], b[2];
			sp = qaws_surface_geodesic_enclose(&ep, get_pg_s, 0, get_pg_g[0].start, get_pg_g[0].direction, get_pg_g[0].length, NULL);
			if (e && ep)
			{
				qaws_geodesic_enclosure_get_end(&a[0], &a[1], NULL, NULL, e);
				qaws_geodesic_enclosure_get_end(&b[0], &b[1], NULL, NULL, ep);
				same = qaws_geodesic_enclosure_get_step_count(e) == qaws_geodesic_enclosure_get_step_count(ep) && memcmp(a, b, sizeof a) == 0;
			}
		}
		qaws_geodesic_enclosure_destroy(e);
		qaws_geodesic_enclosure_destroy(ep);
	}
	else if (what == 1)
	{
		unsigned int n = 777, np = 0;
		st = qaws_surface_geodesics_certify(&n, get_pg_s, get_pg_g, corner, 6, tube, &pr);
		if (cancel_at)
			same = n == 777;
		else
		{
			sp = qaws_surface_geodesics_certify(&np, get_pg_s, get_pg_g, corner, 6, tube, NULL);
			same = n == np && n > 0;
		}
	}
	else
	{
		qaws_scalar lo = -7, hi = -7, lp = 0, hp = 0;
		st = qaws_surface_geodesic_polygon_area(&lo, &hi, get_pg_s, get_pg_g, 3, 0, 256, &pr);
		if (cancel_at)
			same = lo == -7 && hi == -7;
		else
		{
			sp = qaws_surface_geodesic_polygon_area(&lp, &hp, get_pg_s, get_pg_g, 3, 0, 256, NULL);
			same = lo == lp && hi == hp && lo > 0;
		}
	}
	return same && st == (cancel_at ? QAWS_STATUS_CANCELLED : QAWS_STATUS_OK) && sp == QAWS_STATUS_OK;
}

static void test_progress(void)
{
	static double const T[2][3][2] = { { { 0.15, 0.2 }, { 0.75, 0.3 }, { 0.4, 0.8 } }, { { 0.3, 0.45 }, { 0.85, 0.55 }, { 0.6, 0.15 } } };
	static char const* const name[3] = { "enclose", "certify", "polygon area" };
	static unsigned int const last[3] = { 0, 1, 1 };
	qaws_surface_curve* c[6] = { NULL };
	unsigned int i, w;
	qaws_status st = QAWS_STATUS_OK;
	char msg[300];
	get_pg_s = get_bump();
	for (i = 0; i < 6 && st == QAWS_STATUS_OK; i++)
	{
		double const* a = T[i / 3][i % 3];
		double const* b = T[i / 3][(i + 1) % 3];
		qaws_eval_result_2d e;
		qaws_range r;
		if ((st = qaws_surface_curve_create_shortest_path(&c[i], get_pg_s, NULL, get_uv(a[0], a[1]), get_uv(b[0], b[1]), 0, NULL)) != QAWS_STATUS_OK)
			break;
		r = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(c[i]));
		qaws_curve_evaluate_2d(&e, qaws_surface_curve_get_uv(c[i]), r.min_value, QAWS_EVAL_FLAG_D1);
		get_pg_g[i].start = get_uv(a[0], a[1]); get_pg_g[i].direction = e.d1;
		qaws_surface_curve_get_length(&get_pg_g[i].length, c[i]);
	}
	TEST_ASSERT(st == QAWS_STATUS_OK, "progress: the triangles' edges");
	for (w = 0; w < 3 && st == QAWS_STATUS_OK; w++)
	{
		tp_log log;
		unsigned int k, cancelled = 0, polls;
		int at[4], same = get_pg_run(w, &log, 0);
		polls = (unsigned int)log.polls;
		sprintf(msg, "%s progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; as without: %d", name[w], log.reports, log.bad,
			log.open, log.stage, polls, same);
		printf("  %s\n", msg);
		TEST_ASSERT(same && log.bad == 0 && !log.open && log.stage == last[w] && polls >= 2, msg);
		at[0] = 1; at[1] = (int)polls / 4; at[2] = (int)polls / 2; at[3] = (int)polls;
		for (k = 0; k < 4; k++)
			cancelled += (unsigned int)get_pg_run(w, &log, at[k]);
		sprintf(msg, "%s cancelled at polls 1, %d, %d, %d of %u: %u of 4 with nothing published", name[w], at[1], at[2], at[3], polls, cancelled);
		printf("  %s\n", msg);
		TEST_ASSERT(cancelled == 4, msg);
	}
	for (i = 0; i < 6; i++) qaws_surface_curve_destroy(c[i]);
	qaws_surface_destroy(get_pg_s);
}

int test_109_geodesic_enclosure_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 109: validated enclosures of geodesics\n");
	test_closed_forms();
	test_bump();
	test_c1_lines();
	test_c1_along();
	test_rational();
	test_seam();
	test_revolution();
	test_poles();
	test_nurbs_pole();
	test_ellipsoid_pole();
	test_general_pole(3);
	test_general_pole(2);
	test_rev_pole();
	test_cone_apex();
	test_pole_crossings();
	test_polygons();
	test_review_cases();
	test_progress();
	test_refusals();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
