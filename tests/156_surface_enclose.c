/*
 * Test 156: guaranteed ranges of surfaces over parameter boxes (qaws_surface_enclose)
 *
 *   - a NURBS torus (rational), a cubic B-spline surface (several spans), a bicubic Bezier patch: over boxes of a half, a
 *     tenth and a hundredth of the domain, every sampled S, S_u, S_v, S_uu, S_uv, S_vv inside its range;
 *   - the ranges shrink with the box (a point box: the position to rounding);
 *   - order 3: the third derivatives (central differences of the second) inside their ranges on the torus beside a knot,
 *     the B-spline (its simple cubic knots C2) and the Bezier patch; unbounded over the torus's double knot (C1 there), bounded beside it;
 *   - surfaces from curves and corners (a ball turned from an arc about a leaning axis, an extruded spline, a ruled strip, a
 *     bilinear patch): the same checks, the third derivatives unbounded only over the ruled strip's bend;
 *   - a rational patch closing to a point, far from the origin: its slopes' ranges by that point as small as the box;
 *   - the refusals: a box past the domain, an empty one, an order past 3, an unsupported surface.
 */

#include "test_common.h"
#include <math.h>
#include <string.h>

static qaws_surface* se_torus(void)
{
	static double const cx[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, cy[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
	static qaws_scalar const kn[12] = { 0, 0, 0, 0.25f, 0.25f, 0.5f, 0.5f, 0.75f, 0.75f, 1, 1, 1 };
	qaws_vec3 cp[81];
	qaws_scalar w[81];
	qaws_surface_nurbs_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 9; i++)
		for (j = 0; j < 9; j++)
		{
			double const rad = 2 + 0.7 * cx[j];
			cp[i * 9 + j].x = (qaws_scalar)(rad * cx[i]);
			cp[i * 9 + j].y = (qaws_scalar)(rad * cy[i]);
			cp[i * 9 + j].z = (qaws_scalar)(0.7 * cy[j]);
			w[i * 9 + j] = (qaws_scalar)((i & 1 ? sqrt(0.5) : 1) * (j & 1 ? sqrt(0.5) : 1));
		}
	memset(&d, 0, sizeof d);
	d.u_degree = 2, d.v_degree = 2;
	d.control_points = cp, d.u_point_count = 9, d.v_point_count = 9;
	d.weights = w;
	d.u_knots = kn, d.u_knot_count = 12, d.v_knots = kn, d.v_knot_count = 12;
	qaws_surface_create_nurbs(&s, &d);
	return s;
}

static qaws_surface* se_bspline(void)
{
	static qaws_scalar const kn[10] = { 0, 0, 0, 0, 0.3f, 0.6f, 1, 1, 1, 1 };
	qaws_vec3 cp[36];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 6; i++)
		for (j = 0; j < 6; j++)
		{
			cp[i * 6 + j].x = (qaws_scalar)i;
			cp[i * 6 + j].y = (qaws_scalar)j;
			cp[i * 6 + j].z = (qaws_scalar)sin(1.3 * i + 0.7 * j);
		}
	memset(&d, 0, sizeof d);
	d.u_degree = 3, d.v_degree = 3;
	d.control_points = cp, d.u_point_count = 6, d.v_point_count = 6;
	d.u_knots = kn, d.u_knot_count = 10, d.v_knots = kn, d.v_knot_count = 10;
	qaws_surface_create_bspline(&s, &d);
	return s;
}

static qaws_surface* se_bezier(void)
{
	qaws_vec3 cp[16];
	qaws_surface_bezier_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
		{
			cp[i * 4 + j].x = (qaws_scalar)i;
			cp[i * 4 + j].y = (qaws_scalar)(j + 0.3 * i);
			cp[i * 4 + j].z = (qaws_scalar)(((i * 3 + j * 5) % 7) * 0.25);
		}
	memset(&d, 0, sizeof d);
	d.u_degree = 3, d.v_degree = 3;
	d.control_points = cp, d.u_point_count = 4, d.v_point_count = 4;
	qaws_surface_create_bezier(&s, &d);
	return s;
}

/* every sample of the box inside the ranges (a slack for the evaluation's own rounding); the ranges' widest width */
static int se_check(qaws_surface const* s, double u0, double u1, double v0, double v1, double* widest)
{
	double lo[18], hi[18];
	unsigned int i, j, q, k;
	int ok = qaws_surface_enclose(lo, hi, s, u0, u1, v0, v1, 2) == QAWS_STATUS_OK;
	double const slack = sizeof(qaws_scalar) == sizeof(double) ? 1e-9 : 2e-3;
	*widest = 0;
	for (q = 0; ok && q < 18; q++)
		*widest = fmax(*widest, hi[q] - lo[q]);
	for (i = 0; ok && i <= 8; i++)
		for (j = 0; ok && j <= 8; j++)
		{
			qaws_surface_eval_result r;
			qaws_vec3 const* v[6];
			double const u = u0 + (u1 - u0) * i / 8, w = v0 + (v1 - v0) * j / 8;
			qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)w,
				QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV
					| QAWS_SURFACE_EVAL_DVV);
			v[0] = &r.position, v[1] = &r.du, v[2] = &r.dv, v[3] = &r.duu, v[4] = &r.duv, v[5] = &r.dvv;
			for (q = 0; q < 6; q++)
				for (k = 0; k < 3; k++)
				{
					double const x = k == 0 ? (double)v[q]->x : k == 1 ? (double)v[q]->y : (double)v[q]->z;
					double const scale = 1 + fabs(x);
					if (x < lo[q * 3 + k] - slack * scale || x > hi[q * 3 + k] + slack * scale)
						ok = 0;
				}
		}
	return ok;
}

static qaws_curve* se_curve(unsigned int dim, unsigned int degree, qaws_scalar const* cp, unsigned int n)
{
	qaws_bspline_desc d;
	qaws_curve* c = NULL;
	qaws_scalar kn[16];
	unsigned int i;
	for (i = 0; i < n + degree + 1; i++)
		kn[i] = i <= degree ? 0 : i >= n ? (qaws_scalar)(n - degree) : (qaws_scalar)(i - degree);
	memset(&d, 0, sizeof d);
	d.dimension = dim == 2 ? QAWS_DIMENSION_2D : QAWS_DIMENSION_3D, d.degree = degree;
	d.control_points = cp, d.control_point_count = n;
	d.knots = kn, d.knot_count = n + degree + 1;
	qaws_curve_create_bspline(&c, &d);
	return c;
}

/* the third derivatives inside their ranges, against differences of the second at the box's middle */
static int se_third(qaws_surface const* s, double u, double v)
{
	double const h = 1e-4, slack = sizeof(qaws_scalar) == sizeof(double) ? 1e-5 : 0.5;
	unsigned int const flags = QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV;
	double lo[30], hi[30];
	qaws_surface_eval_result r[4];
	unsigned int k, t;
	int ok = qaws_surface_enclose(lo, hi, s, u - 0.02, u + 0.02, v - 0.02, v + 0.02, 3) == QAWS_STATUS_OK;
	qaws_surface_evaluate(&r[0], s, (qaws_scalar)(u - h), (qaws_scalar)v, flags);
	qaws_surface_evaluate(&r[1], s, (qaws_scalar)(u + h), (qaws_scalar)v, flags);
	qaws_surface_evaluate(&r[2], s, (qaws_scalar)u, (qaws_scalar)(v - h), flags);
	qaws_surface_evaluate(&r[3], s, (qaws_scalar)u, (qaws_scalar)(v + h), flags);
	for (k = 0; ok && k < 3; k++)
	{
		double d[4];
		d[0] = ((double)(&r[1].duu.x)[k] - (double)(&r[0].duu.x)[k]) / (2 * h);
		d[1] = ((double)(&r[3].duu.x)[k] - (double)(&r[2].duu.x)[k]) / (2 * h);
		d[2] = ((double)(&r[3].duv.x)[k] - (double)(&r[2].duv.x)[k]) / (2 * h);
		d[3] = ((double)(&r[3].dvv.x)[k] - (double)(&r[2].dvv.x)[k]) / (2 * h);
		for (t = 0; t < 4; t++)
			ok = ok && isfinite(lo[18 + 3 * t + k]) && d[t] >= lo[18 + 3 * t + k] - slack * (1 + fabs(d[t]))
				&& d[t] <= hi[18 + 3 * t + k] + slack * (1 + fabs(d[t]));
	}
	return ok;
}

static void se_formulas(void)
{
	static qaws_scalar const wave[12] = { 0, 0, 1, 2, 2, -1, 3, 1, 4, 0, 5, 2 };
	static qaws_scalar const low[12] = { 0, 0, 0, 1, 1, 0, 2, -1, 1, 3, 0, 0 };
	static qaws_scalar const bend[9] = { 0, 0, 2, 1, 0.5f, 3, 3, 0, 2 };
	char const* names[4] = { "a ball turned from an arc", "an extruded spline", "a ruled strip", "a bilinear patch" };
	qaws_curve* c[4] = { NULL, NULL, NULL, NULL };
	qaws_surface* s[4] = { NULL, NULL, NULL, NULL };
	double lo[30], hi[30];
	unsigned int k, z;
	{
		qaws_arc_segment g;
		qaws_arc_desc d;
		qaws_surface_revolution_desc r;
		memset(&g, 0, sizeof g), memset(&d, 0, sizeof d), memset(&r, 0, sizeof r);
		g.radius = 2, g.angle_start = (qaws_scalar)-1.5707963267948966, g.angle_end = (qaws_scalar)1.5707963267948966;
		d.dimension = QAWS_DIMENSION_2D, d.segments = &g, d.segment_count = 1;
		qaws_curve_create_arc(&c[0], &d);
		r.profile = c[0], r.axis_origin.x = 1, r.axis_direction.x = 1, r.axis_direction.y = 2, r.axis_direction.z = 3;
		qaws_surface_create_revolution(&s[0], &r);
	}
	{
		qaws_surface_extrusion_desc e;
		memset(&e, 0, sizeof e);
		c[1] = se_curve(2, 3, wave, 6);
		e.profile = c[1], e.direction.x = 1, e.direction.z = 2, e.length = 3;
		qaws_surface_create_extrusion(&s[1], &e);
	}
	{
		qaws_surface_ruled_desc r;
		c[2] = se_curve(3, 3, low, 4), c[3] = se_curve(3, 1, bend, 3);
		r.curve_a = c[2], r.curve_b = c[3];
		qaws_surface_create_ruled(&s[2], &r);
	}
	{
		qaws_surface_bilinear_desc b;
		memset(&b, 0, sizeof b);
		b.p10.x = 2, b.p01.y = 3, b.p11.x = 2.5f, b.p11.y = 3.5f, b.p11.z = 1.25f;
		qaws_surface_create_bilinear(&s[3], &b);
	}
	for (k = 0; k < 4; k++)
	{
		static double const size[3] = { 0.5, 0.1, 0.01 };
		double w[3] = { 0, 0, 0 };
		char msg[200];
		int ok = s[k] != NULL;
		for (z = 0; ok && z < 3; z++)
			ok = se_check(s[k], 0.37 - size[z] / 2, 0.37 + size[z] / 2, 0.61 - size[z] / 2, 0.61 + size[z] / 2, &w[z]);
		ok = ok && se_check(s[k], 0, 1, 0, 1, &w[0]) && w[2] < w[1] && w[1] < w[0] && se_third(s[k], 0.31, 0.43);
		sprintf(msg, "%s: every sample and third derivative inside; widest range %.3g whole, %.3g, %.3g over boxes of 0.1, 0.01", names[k], w[0], w[1], w[2]);
		TEST_ASSERT(ok, msg);
	}
	TEST_ASSERT(qaws_surface_enclose(lo, hi, s[2], 0.4, 0.6, 0, 1, 3) == QAWS_STATUS_OK && lo[18] == -INFINITY && isfinite(lo[9])
		&& qaws_surface_enclose(lo, hi, s[2], 0.5, 0.6, 0, 1, 3) == QAWS_STATUS_OK && isfinite(lo[18]), "third derivatives unbounded only over the bend");
	for (k = 0; k < 4; k++)
		qaws_surface_destroy(s[k]);
	for (k = 0; k < 4; k++)
		qaws_curve_destroy(c[k]);
}

int test_156_surface_enclose_main(void)
{
	qaws_surface* surfaces[3];
	char const* names[3] = { "a NURBS torus", "a cubic B-spline surface", "a bicubic Bezier patch" };
	char msg[300];
	unsigned int k;
	g_pass = 0;
	g_fail = 0;
	printf("Test 156: guaranteed ranges of surfaces over parameter boxes (qaws_surface_enclose)\n");
	surfaces[0] = se_torus();
	surfaces[1] = se_bspline();
	surfaces[2] = se_bezier();
	TEST_ASSERT(surfaces[0] && surfaces[1] && surfaces[2], "a torus, a B-spline surface, a Bezier patch");
	for (k = 0; k < 3; k++)
	{
		static double const size[3] = { 0.5, 0.1, 0.01 };
		double widths[3] = { 0, 0, 0 }, point_lo[3], point_hi[3];
		unsigned int z;
		int all = 1;
		if (!surfaces[k])
			continue;
		for (z = 0; z < 3; z++)
		{
			double const u0 = 0.37 - size[z] / 2, v0 = 0.61 - size[z] / 2;
			all = all && se_check(surfaces[k], u0, u0 + size[z], v0, v0 + size[z], &widths[z]);
		}
		qaws_surface_enclose(point_lo, point_hi, surfaces[k], 0.37, 0.37, 0.61, 0.61, 0);
		sprintf(msg, "%s: every sample inside; widest range %.3g, %.3g, %.3g over boxes of 0.5, 0.1, 0.01; a point's %.1e", names[k], widths[0],
			widths[1], widths[2], fmax(point_hi[0] - point_lo[0], fmax(point_hi[1] - point_lo[1], point_hi[2] - point_lo[2])));
		printf("    %s\n", msg);
		TEST_ASSERT(all && widths[1] < widths[0] && widths[2] < widths[1] && point_hi[0] - point_lo[0] < 1e-12, msg);
	}
	/* order 3: S_uuu ... S_vvv against central differences of the second derivatives at a box's samples */
	{
		unsigned int inside = 1, bounded = 1, z;
		double lo[30], hi[30];
		double const step = 1e-4, slack = sizeof(qaws_scalar) == sizeof(double) ? 1e-5 : 0.5;
		for (k = 0; k < 3; k++)
		{
			/* (the B-spline's box across its knot 0.3; the torus's beside its knot 0.25, rational) */
			double const u0 = k ? 0.25 : 0.27, u1 = k ? 0.4 : 0.33, v0 = 0.5, v1 = 0.6;
			bounded &= qaws_surface_enclose(lo, hi, surfaces[k], u0, u1, v0, v1, 3) == QAWS_STATUS_OK;
			for (z = 0; bounded && z < 25; z++)
			{
				double const u = u0 + step + (u1 - u0 - 2 * step) * (z % 5) / 4, v = v0 + step + (v1 - v0 - 2 * step) * (z / 5) / 4;
				qaws_surface_eval_result a, b, c, e;
				unsigned int q;
				unsigned int const flags = QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV;
				qaws_surface_evaluate(&a, surfaces[k], (qaws_scalar)(u + step), (qaws_scalar)v, flags);
				qaws_surface_evaluate(&b, surfaces[k], (qaws_scalar)(u - step), (qaws_scalar)v, flags);
				qaws_surface_evaluate(&c, surfaces[k], (qaws_scalar)u, (qaws_scalar)(v + step), flags);
				qaws_surface_evaluate(&e, surfaces[k], (qaws_scalar)u, (qaws_scalar)(v - step), flags);
				for (q = 0; q < 3; q++)
				{
					double d3[4];
#define SE_C(r, f) ((double)(q == 0 ? (r).f.x : q == 1 ? (r).f.y : (r).f.z))
					d3[0] = (SE_C(a, duu) - SE_C(b, duu)) / (2 * step);
					d3[1] = (SE_C(c, duu) - SE_C(e, duu)) / (2 * step);
					d3[2] = (SE_C(c, duv) - SE_C(e, duv)) / (2 * step);
					d3[3] = (SE_C(c, dvv) - SE_C(e, dvv)) / (2 * step);
#undef SE_C
					{
						unsigned int t;
						for (t = 0; t < 4; t++)
							if (d3[t] < lo[18 + 3 * t + q] - slack * (1 + fabs(d3[t])) || d3[t] > hi[18 + 3 * t + q] + slack * (1 + fabs(d3[t])))
								inside = 0;
					}
				}
			}
		}
		/* the torus: across its double knot u = 0.25 unbounded, beside it bounded */
		bounded &= qaws_surface_enclose(lo, hi, surfaces[0], 0.2, 0.3, 0.6, 0.7, 3) == QAWS_STATUS_OK && lo[18] == -INFINITY && hi[29] == INFINITY;
		bounded &= qaws_surface_enclose(lo, hi, surfaces[0], 0.26, 0.3, 0.6, 0.7, 3) == QAWS_STATUS_OK && isfinite(lo[18]) && isfinite(hi[29]);
		bounded &= qaws_surface_enclose(lo, hi, surfaces[0], 0.25, 0.3, 0.6, 0.7, 3) == QAWS_STATUS_OK && isfinite(lo[18]) && isfinite(hi[29]);
		sprintf(msg, "order 3: the third derivatives inside their ranges %u, unbounded only across the torus's double knot %u", inside, bounded);
		printf("    %s\n", msg);
		TEST_ASSERT(inside && bounded, msg);
	}
	se_formulas();
	{
		/* an eighth of a ball of quarter circles, all of v = 0 its pole: the slope along u there is 0, near it no more than about v */
		static double const c[3][2] = { { 1, 0 }, { 1, 1 }, { 0, 1 } };
		static qaws_scalar const kn[6] = { 0, 0, 0, 1, 1, 1 };
		double const h = 0.70710678118654752, v = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-5;
		double lo[9], hi[9], wide = 0;
		qaws_vec3 cp[9];
		qaws_scalar w[9];
		qaws_surface_nurbs_desc d;
		qaws_surface* s = NULL;
		unsigned int i, j;
		char msg[120];
		for (i = 0; i < 3; i++)
			for (j = 0; j < 3; j++)
			{
				cp[3 * i + j].x = (qaws_scalar)(10 + c[i][0] * c[j][1]), cp[3 * i + j].y = (qaws_scalar)(20 + c[i][1] * c[j][1]), cp[3 * i + j].z = (qaws_scalar)(30 + c[j][0]);
				w[3 * i + j] = (qaws_scalar)((i == 1 ? h : 1) * (j == 1 ? h : 1));
			}
		memset(&d, 0, sizeof d);
		d.u_degree = d.v_degree = 2, d.control_points = cp, d.weights = w, d.u_point_count = d.v_point_count = 3, d.u_knots = d.v_knots = kn, d.u_knot_count = d.v_knot_count = 6;
		qaws_surface_create_nurbs(&s, &d);
		TEST_ASSERT_STATUS(qaws_surface_enclose(lo, hi, s, 0.2, 0.7, 0, v, 1));
		for (i = 3; i < 6; i++)
			wide = fmax(wide, fmax(-lo[i], hi[i]));
		sprintf(msg, "by its pole a ball's slope round it is within %.3g, v up to %.3g", wide, v);
		TEST_ASSERT(wide < 20 * v, msg);
		qaws_surface_destroy(s);
	}
	/* refusals */
	{
		double lo[18], hi[18];
		qaws_surface* ex = NULL;
		qaws_surface_pipe_desc ed;
		qaws_curve* line = NULL;
		qaws_vec3 pts[2];
		pts[0].x = 0, pts[0].y = 0, pts[0].z = 0, pts[1].x = 1, pts[1].y = 0, pts[1].z = 0;
		TEST_ASSERT(qaws_surface_enclose(lo, hi, surfaces[0], -0.1, 0.2, 0, 1, 0) == QAWS_STATUS_INVALID_ARGUMENT, "a box past the domain refused");
		TEST_ASSERT(qaws_surface_enclose(lo, hi, surfaces[0], 0.3, 0.2, 0, 1, 0) == QAWS_STATUS_INVALID_ARGUMENT, "an empty box refused");
		TEST_ASSERT(qaws_surface_enclose(lo, hi, surfaces[0], 0, 1, 0, 1, 4) == QAWS_STATUS_INVALID_ARGUMENT, "an order past 3 refused");
		{
			qaws_bezier_desc bd;
			memset(&bd, 0, sizeof bd);
			bd.dimension = QAWS_DIMENSION_3D, bd.degree = 1, bd.control_points = pts, bd.control_point_count = 2;
			qaws_curve_create_bezier(&line, &bd);
		}
		memset(&ed, 0, sizeof ed);
		ed.path = line;
		ed.radius_x = 1;
		qaws_surface_create_pipe(&ex, &ed);
		TEST_ASSERT(ex && qaws_surface_enclose(lo, hi, ex, 0, 0.5, 0, 0.5, 0) == QAWS_STATUS_UNSUPPORTED_OPERATION, "a pipe unsupported");
		qaws_surface_destroy(ex);
		qaws_curve_destroy(line);
	}
	for (k = 0; k < 3; k++)
		qaws_surface_destroy(surfaces[k]);
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
