/*
 * 190_transform_geometry.c - curves and surfaces placed by a qaws_transform (qaws_transform_geometry.h)
 *
 *   - curves of nine kinds: at every parameter the first one's point carried over (an arc's by its share of the range),
 *     their kinds kept, arcs ellipses under unequal scales;
 *   - surfaces of fifteen kinds under turns, equal and unequal scales, mirrors: S'(uv(u, v)) = T S(u, v), the derivatives
 *     and the normal carried along, the kinds that should stay;
 *   - qaws_surface_enclose of a transformed one holds its samples, to third derivatives;
 *   - its derivatives by the base's numbers: against differences, and the adjoint's identity;
 *   - one placed twice looks at the first surface; refusals.
 */
#include "test_diff.h"
#include "qaws_arc.h"
#include "qaws_bezier.h"
#include "qaws_bspline.h"
#include "qaws_catmull_rom.h"
#include "qaws_composite.h"
#include "qaws_hermite.h"
#include "qaws_inspect.h"
#include "qaws_nurbs.h"
#include "qaws_polynomial.h"
#include "qaws_rational_bezier.h"
#include "qaws_surface.h"
#include "qaws_surface_bezier.h"
#include "qaws_surface_bilinear.h"
#include "qaws_surface_bspline.h"
#include "qaws_surface_extrusion.h"
#include "qaws_surface_nurbs.h"
#include "qaws_surface_offset.h"
#include "qaws_surface_primitive.h"
#include "qaws_surface_revolution.h"
#include "qaws_surface_ruled.h"
#include "qaws_surface_trim.h"
#include "qaws_transform_geometry.h"

#if QAWS_SCALAR_IS_FLOAT
#define TOL 2e-5
#else
#define TOL 2e-13
#endif
#define CURVES 9
#define SURFACES 15

static double rnd(void)
{
	return (double)diff_rand();
}

static double dist(qaws_vec3 a, qaws_vec3 b)
{
	double const x = (double)a.x - b.x, y = (double)a.y - b.y, z = (double)a.z - b.z;
	return sqrt(x * x + y * y + z * z);
}

/* way 0: a turn, 1: with equal scales, 2: and a mirror, 3: unequal scales, 4: unequal with a mirror */
static qaws_transform transform_of(unsigned int way)
{
	qaws_transform t;
	unsigned int k;
	memset(&t, 0, sizeof t);
	for (k = 0; k < 4; k++)
		t.rotation[k] = (qaws_scalar)rnd();
	for (k = 0; k < 3; k++)
	{
		t.translation[k] = (qaws_scalar)(2 * rnd());
		t.scale[k] = (qaws_scalar)(way == 0 ? 1 : way < 3 ? 1.3 : 0.5 + 0.4 * k);
	}
	if (way == 2 || way == 4)
		t.scale[1] = -t.scale[1];
	return t;
}

/* T's linear part times d */
static qaws_vec3 carried(qaws_transform const* t, qaws_vec3 d)
{
	qaws_transform s = *t;
	s.translation[0] = s.translation[1] = s.translation[2] = 0;
	qaws_transform_points(&d.x, &s, &d.x, 1);
	return d;
}

static qaws_curve* curve_of(unsigned int i)
{
	static qaws_scalar const cp[15] = { 0, 0, 0, 1, (qaws_scalar)0.5, 0, (qaws_scalar)1.5, 1, 1, 2, 0, (qaws_scalar)0.5, 3, 1, 1 };
	static qaws_scalar const w[5] = { 1, 2, (qaws_scalar)0.7, 1, (qaws_scalar)1.5 }, kn[9] = { 0, 0, 0, 0, (qaws_scalar)0.4, 1, 1, 1, 1 };
	qaws_curve* c = NULL;
	qaws_bezier_desc b;
	memset(&b, 0, sizeof b);
	b.dimension = QAWS_DIMENSION_3D, b.degree = 4, b.control_points = cp, b.control_point_count = 5;
	switch (i)
	{
	case 0: qaws_curve_create_bezier(&c, &b); break;
	case 1:
	{
		qaws_rational_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 4, d.control_points = cp, d.control_point_count = 5, d.weights = w, d.weight_count = 5;
		qaws_curve_create_rational_bezier(&c, &d);
		break;
	}
	case 2:
	{
		qaws_bspline_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.control_points = cp, d.control_point_count = 5, d.knots = kn, d.knot_count = 9;
		qaws_curve_create_bspline(&c, &d);
		break;
	}
	case 3:
	{
		qaws_nurbs_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.control_points = cp, d.control_point_count = 5, d.knots = kn, d.knot_count = 9, d.weights = w, d.weight_count = 5;
		qaws_curve_create_nurbs(&c, &d);
		break;
	}
	case 4:
	{
		qaws_hermite_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.points = cp, d.point_count = 2, d.derivatives = cp + 6, d.derivative_count = 2;
		qaws_curve_create_hermite(&c, &d);
		break;
	}
	case 5:
	{
		qaws_polynomial_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 4, d.coefficients = cp, d.coefficient_count = 5, d.t_min = -1, d.t_max = 1;
		qaws_curve_create_polynomial(&c, &d);
		break;
	}
	case 6:
	{
		qaws_arc_segment g;
		qaws_arc_desc d;
		memset(&g, 0, sizeof g), memset(&d, 0, sizeof d);
		g.center[0] = 1, g.radius = (qaws_scalar)0.7, g.angle_start = (qaws_scalar)0.3, g.angle_end = 4;
		g.axis_u[0] = (qaws_scalar)0.6, g.axis_u[1] = (qaws_scalar)0.8, g.axis_v[2] = 1;
		d.dimension = QAWS_DIMENSION_3D, d.segments = &g, d.segment_count = 1;
		qaws_curve_create_arc(&c, &d);
		break;
	}
	case 7:
	{
		qaws_curve* seg[2];
		qaws_composite_desc d;
		memset(&d, 0, sizeof d);
		seg[0] = curve_of(6), seg[1] = curve_of(3);
		d.dimension = QAWS_DIMENSION_3D, d.segments = seg, d.segment_count = 2;
		qaws_curve_create_composite(&c, &d);
		break;
	}
	default:
	{
		qaws_catmull_rom_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.control_points = cp, d.control_point_count = 5;
		qaws_curve_create_catmull_rom(&c, &d);
		break;
	}
	}
	return c;
}

static void test_curves(void)
{
	unsigned int i, way, k, off = 0, kind = 0, made = 0;
	char msg[200];
	for (i = 0; i < CURVES; i++)
	{
		qaws_curve* c = curve_of(i);
		qaws_range const r = qaws_curve_get_parameter_range(c);
		for (way = 0; way < 5; way++)
		{
			qaws_transform const t = transform_of(way);
			qaws_curve* d = NULL;
			qaws_range s;
			TEST_ASSERT_STATUS(qaws_curve_transform_3d(&d, c, &t));
			if (!d)
				continue;
			made++;
			s = qaws_curve_get_parameter_range(d);
			kind += i < 8 && qaws_curve_get_kind(d) != qaws_curve_get_kind(c);
			if (i == 6)
			{
				qaws_ellipse_desc e;
				int const round = way < 3;
				kind += qaws_curve_get_ellipse(&e, d) != QAWS_STATUS_OK
					|| (fabs(sqrt((double)qaws_v3_dot(e.axis_u, e.axis_u)) - sqrt((double)qaws_v3_dot(e.axis_v, e.axis_v))) < 1e-5) != round;
			}
			for (k = 0; k <= 40; k++)
			{
				double const h = k / 40.0;
				qaws_eval_result_3d a, b;
				qaws_curve_evaluate_3d(&a, c, (qaws_scalar)((double)r.min_value + h * ((double)r.max_value - r.min_value)), QAWS_EVAL_FLAG_POSITION);
				qaws_curve_evaluate_3d(&b, d, (qaws_scalar)((double)s.min_value + h * ((double)s.max_value - s.min_value)), QAWS_EVAL_FLAG_POSITION);
				qaws_transform_points(&a.position.x, &t, &a.position.x, 1);
				off += dist(a.position, b.position) > TOL;
			}
		}
		qaws_curve_destroy(c);
	}
	sprintf(msg, "%u curves placed: %u of another kind than expected, %u places off", made, kind, off);
	TEST_ASSERT(made == 45 && !kind && !off, msg);
}

static qaws_curve* g_c[4];
static qaws_surface* g_under;

static void surface_done(qaws_surface* s)
{
	unsigned int k;
	qaws_surface_destroy(s);
	qaws_surface_destroy(g_under);
	g_under = NULL;
	for (k = 0; k < 4; k++)
		qaws_curve_destroy(g_c[k]), g_c[k] = NULL;
}

static qaws_curve* profile(void)
{
	static qaws_scalar const p[8] = { (qaws_scalar)0.5, 0, (qaws_scalar)1.2, (qaws_scalar)0.4, (qaws_scalar)0.3, (qaws_scalar)0.9, (qaws_scalar)0.8, 2 };
	qaws_curve* c = NULL;
	qaws_bezier_desc b;
	memset(&b, 0, sizeof b);
	b.dimension = QAWS_DIMENSION_2D, b.degree = 3, b.control_points = p, b.control_point_count = 4;
	qaws_curve_create_bezier(&c, &b);
	return c;
}

static qaws_surface* surface_of(unsigned int i)
{
	static qaws_scalar const kn[7] = { 0, 0, 0, (qaws_scalar)0.3, 1, 1, 1 };
	qaws_vec3 net[16];
	qaws_scalar w[16];
	qaws_surface* s = NULL;
	qaws_surface_primitive_desc p;
	unsigned int k;
	for (k = 0; k < 16; k++)
	{
		net[k] = qaws_v3((qaws_scalar)(k / 4), (qaws_scalar)(k % 4), (qaws_scalar)(0.3 * ((k * 7) % 5)));
		w[k] = (qaws_scalar)(1 + 0.2 * ((k * 3) % 4));
	}
	memset(&p, 0, sizeof p);
	p.origin = qaws_v3(1, 0, 2), p.axis = qaws_v3(1, 1, 3), p.radius = 1, p.tube_radius = (qaws_scalar)0.3, p.slope = (qaws_scalar)0.4;
	p.u_range.min_value = (qaws_scalar)0.2, p.u_range.max_value = 2, p.v_range.min_value = (qaws_scalar)-0.5, p.v_range.max_value = 1;
	switch (i)
	{
	case 0:
	{
		qaws_surface_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = d.v_degree = 3, d.control_points = net, d.u_point_count = d.v_point_count = 4;
		qaws_surface_create_bezier(&s, &d);
		break;
	}
	case 1:
	{
		qaws_surface_bspline_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = d.v_degree = 2, d.control_points = net, d.u_point_count = d.v_point_count = 4, d.u_knots = d.v_knots = kn, d.u_knot_count = d.v_knot_count = 7;
		qaws_surface_create_bspline(&s, &d);
		break;
	}
	case 2:
	{
		qaws_surface_nurbs_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = d.v_degree = 2, d.control_points = net, d.u_point_count = d.v_point_count = 4, d.weights = w, d.u_knots = d.v_knots = kn, d.u_knot_count = d.v_knot_count = 7;
		qaws_surface_create_nurbs(&s, &d);
		break;
	}
	case 3:
	{
		qaws_surface_bilinear_desc d;
		d.p00 = net[0], d.p10 = net[12], d.p01 = net[3], d.p11 = net[15];
		qaws_surface_create_bilinear(&s, &d);
		break;
	}
	case 4: qaws_surface_create_plane(&s, &p); break;
	case 5: qaws_surface_create_cylinder(&s, &p); break;
	case 6: qaws_surface_create_cone(&s, &p); break;
	case 7: qaws_surface_create_sphere(&s, &p); break;
	case 8: qaws_surface_create_torus(&s, &p); break;
	case 9:   /* a cylinder and scales about its own axis */
	case 14:  /* a plane whose axes the scales keep square */
		p.axis = qaws_v3(0, 0, 1);
		if (i == 9) qaws_surface_create_cylinder(&s, &p); else p.x_axis = qaws_v3(1, 0, 0), qaws_surface_create_plane(&s, &p);
		break;
	case 10:
	{
		qaws_surface_revolution_desc d;
		memset(&d, 0, sizeof d);
		d.profile = g_c[0] = profile(), d.axis_direction = qaws_v3(1, 2, 2), d.angle = 5;
		qaws_surface_create_revolution(&s, &d);
		break;
	}
	case 11:
	{
		qaws_surface_extrusion_desc d;
		memset(&d, 0, sizeof d);
		d.profile = g_c[0] = curve_of(0), d.direction = qaws_v3(0, 1, 1), d.length = 2;
		qaws_surface_create_extrusion(&s, &d);
		break;
	}
	case 12:
	{
		qaws_surface_ruled_desc d;
		qaws_transform t = transform_of(0);
		memset(&d, 0, sizeof d);
		g_c[0] = curve_of(0);
		qaws_curve_transform_3d(&g_c[1], g_c[0], &t);
		d.curve_a = g_c[0], d.curve_b = g_c[1];
		qaws_surface_create_ruled(&s, &d);
		break;
	}
	default:
	{
		qaws_surface_offset_desc d;
		qaws_surface_bezier_desc b;
		memset(&b, 0, sizeof b);
		b.u_degree = b.v_degree = 3, b.control_points = net, b.u_point_count = b.v_point_count = 4;
		qaws_surface_create_bezier(&g_under, &b);
		d.base = g_under, d.distance = (qaws_scalar)0.1;
		qaws_surface_create_offset(&s, &d);
		break;
	}
	}
	return s;
}

static void test_surfaces(void)
{
	unsigned int i, way, k, q, made = 0, kind = 0, off = 0, slope = 0, normal = 0, out = 0, proved = 0;
	char msg[320];
	for (i = 0; i < SURFACES; i++)
	{
		for (way = 0; way < 5; way++)
		{
			qaws_surface* s = surface_of(i);
			qaws_range const ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
			qaws_transform t = transform_of(way);
			qaws_surface* p = NULL;
			qaws_scalar uv[6];
			int stays;
			if (i == 9 && way > 2)
				t.scale[0] = 2, t.scale[1] = way == 4 ? (qaws_scalar)-2 : (qaws_scalar)2, t.scale[2] = (qaws_scalar)0.5;
			TEST_ASSERT_STATUS(qaws_surface_transform(&p, uv, s, &t));
			if (!p)
			{
				surface_done(s);
				continue;
			}
			made++;
			stays = i < 4 || i == 9 || i == 14 || (i < 9 && way < 3);
			kind += qaws_surface_get_kind(p) != (stays ? qaws_surface_get_kind(s) : i == 4 ? QAWS_SURFACE_KIND_BILINEAR : QAWS_SURFACE_KIND_TRANSFORMED);
			for (k = 0; k < 40; k++)
			{
				double const u = (double)ur.min_value + (0.5 + 0.49 * rnd()) * ((double)ur.max_value - ur.min_value);
				double const v = (double)vr.min_value + (0.5 + 0.49 * rnd()) * ((double)vr.max_value - vr.min_value);
				double const u2 = (double)uv[0] * u + (double)uv[1] * v + (double)uv[2], v2 = (double)uv[3] * u + (double)uv[4] * v + (double)uv[5];
				qaws_surface_eval_result a, b;
				qaws_vec3 n;
				double const turn = (double)uv[0] * (double)uv[4] < 0 ? -1 : 1;
				qaws_surface_evaluate(&a, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
				qaws_surface_evaluate(&b, p, (qaws_scalar)u2, (qaws_scalar)v2, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
				qaws_transform_points(&a.position.x, &t, &a.position.x, 1);
				off += dist(a.position, b.position) > 10 * TOL;
				/* S'_u u'_u = T S_u */
				slope += dist(carried(&t, a.du), qaws_v3_scale(b.du, uv[0])) > 100 * TOL || dist(carried(&t, a.dv), qaws_v3_scale(b.dv, uv[4])) > 100 * TOL;
				n = qaws_v3_cross(carried(&t, a.du), carried(&t, a.dv));
				n = qaws_v3_scale(n, (qaws_scalar)(turn / sqrt((double)qaws_v3_dot(n, n))));
				normal += dist(n, b.normal) > 100 * TOL;
			}
			for (k = 0; k < 6 && qaws_surface_get_kind(p) == QAWS_SURFACE_KIND_TRANSFORMED; k++)
			{
				double const a = 0.4 * (1 + rnd()), b = 0.4 * (1 + rnd());
				double const u0 = (double)ur.min_value + a * ((double)ur.max_value - ur.min_value), u1 = u0 + 0.1 * ((double)ur.max_value - ur.min_value);
				double const v0 = (double)vr.min_value + b * ((double)vr.max_value - vr.min_value), v1 = v0 + 0.1 * ((double)vr.max_value - vr.min_value);
				double lo[30], hi[30];
				qaws_status const st = qaws_surface_enclose(lo, hi, p, u0, u1, v0, v1, 3), base = qaws_surface_enclose(lo, hi, s, u0, u1, v0, v1, 3);
				unsigned int j;
				out += st != base;
				if (st != QAWS_STATUS_OK || qaws_surface_enclose(lo, hi, p, u0, u1, v0, v1, 3) != QAWS_STATUS_OK)
					continue;
				proved++;
				for (j = 0; j < 8; j++)
				{
					qaws_surface_jet g;
					if (qaws_surface_eval_jet(&g, p, (qaws_scalar)(u0 + (u1 - u0) * (0.5 + 0.49 * rnd())), (qaws_scalar)(v0 + (v1 - v0) * (0.5 + 0.49 * rnd())), QAWS_SJET_ORDER3)
						!= QAWS_STATUS_OK)
					{
						out++;
						continue;
					}
					for (q = 0; q < 30; q++)
					{
						double const x = (double)(&g.d[q / 3].x)[q % 3], e = 100 * TOL * (1 + fabs(x));
						out += x < lo[q] - e || x > hi[q] + e;
					}
				}
			}
			qaws_surface_destroy(p);
			surface_done(s);
		}
	}
	sprintf(msg, "%u surfaces placed: %u of another kind than expected; %u places, %u derivatives, %u normals off; %u boxes proved, %u wrong", made, kind, off, slope,
		normal, proved, out);
	printf("  %s\n", msg);
	TEST_ASSERT(made == 5 * SURFACES && !kind && !off && !slope && !normal && proved > 60 && !out, msg);
}

/* a revolution seen through a transform, by its axis's place and its angle */
static void test_derivatives(void)
{
	qaws_transform const t = transform_of(4);
	qaws_surface *s = surface_of(10), *p = NULL;
	qaws_diff_child child[1];
	unsigned int k, ch, n = 0, fd = 0, ad = 0;
	double const h = DIFF_FD_STEP;
	TEST_ASSERT_STATUS(qaws_surface_transform(&p, NULL, s, &t));
	TEST_ASSERT_STATUS(qaws_surface_diff_children(child, &n, p, 1));
	TEST_ASSERT(n == 1 && child[0].surface == s && qaws_surface_get_transform_base(p) == s && !qaws_surface_get_transform_base(s), "a transformed surface's one child");
	for (k = 0; k < 10; k++)
	{
		qaws_scalar const u = (qaws_scalar)(0.5 + 0.4 * rnd()), v = (qaws_scalar)(0.5 + 0.4 * rnd()), ud = diff_rand(), vd = diff_rand();
		qaws_scalar o[3], a[1], ob[3] = { 0, 0, 0 }, ab[1] = { 0 }, ub = 0, vb = 0;
		qaws_field_view f[2], g[2];
		qaws_diff_views in, inb, top, topb;
		qaws_surface_jet x, dx, y, jp, jm;
		qaws_surface *q[2] = { NULL, NULL }, *r[2] = { NULL, NULL };
		double lhs = 0;
		unsigned int e;
		diff_rand_fill(o, 3), diff_rand_fill(a, 1);
		f[0] = qaws_field_view_make(o, 1, QAWS_FIELD_CENTER, 3), f[1] = qaws_field_view_make(a, 1, QAWS_FIELD_ANGLE_END, 1);
		g[0] = qaws_field_view_make(ob, 1, QAWS_FIELD_CENTER, 3), g[1] = qaws_field_view_make(ab, 1, QAWS_FIELD_ANGLE_END, 1);
		memset(&in, 0, sizeof in), memset(&inb, 0, sizeof inb), memset(&top, 0, sizeof top), memset(&topb, 0, sizeof topb);
		in.fields = f, in.field_count = 2, inb.fields = g, inb.field_count = 2;
		top.children = &in, top.child_count = 1, topb.children = &inb, topb.child_count = 1;
		TEST_ASSERT_STATUS(qaws_surface_eval_tangent(&x, &dx, p, &top, u, v, ud, vd, QAWS_SJET_ORDER3, NULL));
		for (e = 0; e < 2; e++)
		{
			double const w = e ? -h : h;
			qaws_surface_revolution_desc d;
			memset(&d, 0, sizeof d);
			d.profile = g_c[0], d.axis_direction = qaws_v3(1, 2, 2), d.angle = (qaws_scalar)(5 + w * (double)a[0]);
			d.axis_origin = qaws_v3((qaws_scalar)(w * (double)o[0]), (qaws_scalar)(w * (double)o[1]), (qaws_scalar)(w * (double)o[2]));
			qaws_surface_create_revolution(&q[e], &d);
			qaws_surface_transform(&r[e], NULL, q[e], &t);
			qaws_surface_eval_jet(e ? &jm : &jp, r[e], (qaws_scalar)((double)u + w * (double)ud), (qaws_scalar)((double)v + w * (double)vd), QAWS_SJET_ORDER3);
		}
		for (ch = 0; ch < QAWS_SURFACE_JET_COUNT; ch++)
		{
			qaws_vec3 const c = qaws_v3_scale(qaws_v3_sub(jp.d[ch], jm.d[ch]), (qaws_scalar)(0.5 / h));
			fd += dist(c, dx.d[ch]) > (QAWS_SCALAR_IS_FLOAT ? 5e-2 : 1e-5) * (1 + sqrt((double)qaws_v3_dot(c, c)));
			y.d[ch] = qaws_v3(diff_rand(), diff_rand(), diff_rand());
			lhs += (double)qaws_v3_dot(y.d[ch], dx.d[ch]);
		}
		y.channels = QAWS_SJET_ORDER3;
		TEST_ASSERT_STATUS(qaws_surface_eval_adjoint(&topb, &ub, &vb, p, &y, u, v, QAWS_SJET_ORDER3, NULL));
		ad += !diff_close(lhs, (double)ub * ud + (double)vb * vd + diff_dot(ob, o, 3) + diff_dot(ab, a, 1), DIFF_TOL * 10);
		for (e = 0; e < 2; e++)
			qaws_surface_destroy(r[e]), qaws_surface_destroy(q[e]);
	}
	{
		char msg[160];
		sprintf(msg, "a transformed revolution's derivatives by its numbers: %u off their differences, %u adjoints off", fd, ad);
		TEST_ASSERT(!fd && !ad, msg);
	}
	{
		/* placed again: straight at the first one */
		qaws_surface* q = NULL;
		qaws_surface_eval_result a, b;
		TEST_ASSERT_STATUS(qaws_surface_transform(&q, NULL, p, &t));
		qaws_surface_evaluate(&a, p, (qaws_scalar)0.3, (qaws_scalar)0.6, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&b, q, (qaws_scalar)0.3, (qaws_scalar)0.6, QAWS_SURFACE_EVAL_POSITION);
		qaws_transform_points(&a.position.x, &t, &a.position.x, 1);
		TEST_ASSERT(qaws_surface_get_transform_base(q) == s && dist(a.position, b.position) < 10 * TOL, "one placed twice");
		qaws_surface_destroy(q);
	}
	qaws_surface_destroy(p);
	surface_done(s);
}

static void test_refusals(void)
{
	qaws_surface *s = surface_of(4), *cut = NULL, *p = s;
	qaws_curve *c = curve_of(0), *f = profile(), *d = c;
	qaws_surface_trim_desc td;
	qaws_transform t = transform_of(1), bad = t;
	bad.scale[2] = INFINITY;
	memset(&td, 0, sizeof td);
	td.base = s;
	TEST_ASSERT(qaws_surface_transform(&p, NULL, s, &bad) == QAWS_STATUS_INVALID_ARGUMENT && !p && qaws_surface_transform(&p, NULL, NULL, &t) == QAWS_STATUS_INVALID_ARGUMENT
		&& qaws_surface_transform(NULL, NULL, s, &t) == QAWS_STATUS_INVALID_ARGUMENT && qaws_surface_transform(&p, NULL, s, NULL) == QAWS_STATUS_INVALID_ARGUMENT,
		"surfaces not to be placed");
	TEST_ASSERT(qaws_curve_transform_3d(&d, c, &bad) == QAWS_STATUS_INVALID_ARGUMENT && !d && qaws_curve_transform_3d(&d, f, &t) == QAWS_STATUS_INVALID_DIMENSION
		&& qaws_curve_transform_3d(NULL, c, &t) == QAWS_STATUS_INVALID_ARGUMENT, "curves not to be placed");
	if (qaws_surface_create_trimmed(&cut, &td) == QAWS_STATUS_OK)
		TEST_ASSERT(qaws_surface_transform(&p, NULL, cut, &t) == QAWS_STATUS_UNSUPPORTED_OPERATION && !p, "a trimmed surface");
	qaws_surface_destroy(cut);
	qaws_curve_destroy(c);
	qaws_curve_destroy(f);
	surface_done(s);
}

int test_190_transform_geometry_main(void)
{
	g_pass = 0;
	g_fail = 0;
	diff_seed(190);
	test_curves();
	test_surfaces();
	test_derivatives();
	test_refusals();
	printf("190_transform_geometry: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail > 0 ? 1 : 0;
}
