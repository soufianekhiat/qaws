#include "test_common.h"

static int scalar_is_finite(qaws_scalar v)
{
	return (v == v) && (v - v == 0);
}

static void test_inspect(void)
{
	printf("test_inspect\n");

	qaws_vec2 points[] = { {0, 0}, {1, 2}, {3, 1} };
	qaws_bezier_desc desc;
	desc.dimension = QAWS_DIMENSION_2D;
	desc.degree = 2;
	desc.control_points = points;
	desc.control_point_count = 3;

	qaws_curve* curve = NULL;
	qaws_status s = qaws_curve_create_bezier(&curve, &desc);
	TEST_ASSERT_STATUS(s);

	/* Bounds */
	qaws_vec2 bmin, bmax;
	s = qaws_curve_compute_bounds_2d(&bmin, &bmax, curve);
	TEST_ASSERT_STATUS(s);
	TEST_ASSERT(bmin.x >= (qaws_scalar)-0.1, "bounds min x reasonable");
	TEST_ASSERT(bmax.x <= (qaws_scalar)3.1, "bounds max x reasonable");

	/* Get control points back */
	qaws_vec2 out_pts[3];
	unsigned int out_count = 0;
	s = qaws_bezier_get_control_points(out_pts, &out_count, curve, 3);
	TEST_ASSERT_STATUS(s);
	TEST_ASSERT(out_count == 3, "got 3 control points");
	TEST_ASSERT(approx_eq(out_pts[0].x, (qaws_scalar)0.0), "cp0 x");

	qaws_curve_destroy(curve);
}

static void test_closest_point(void)
{
	printf("test_closest_point\n");

	/* Straight line from (0,0) to (10,0): closest to (5,3) should be t=0.5 */
	qaws_vec2 points[] = { {0, 0}, {10, 0} };
	qaws_bezier_desc desc;
	desc.dimension = QAWS_DIMENSION_2D;
	desc.degree = 1;
	desc.control_points = points;
	desc.control_point_count = 2;

	qaws_curve* curve = NULL;
	qaws_status s = qaws_curve_create_bezier(&curve, &desc);
	TEST_ASSERT_STATUS(s);

	qaws_vec2 target = { 5, 3 };
	qaws_scalar param = 0;
	s = qaws_curve_find_closest_parameter_2d(&param, curve, target);
	TEST_ASSERT_STATUS(s);
	TEST_ASSERT(approx_eq(param, (qaws_scalar)0.5), "closest param == 0.5");

	qaws_curve_destroy(curve);
}

static void test_span_continuity(void)
{
	printf("test_span_continuity\n");

	/* Multi-span Hermite: 3 points => 2 spans => 1 interior boundary */
	qaws_vec2 pts[] = { {0, 0}, {1, 1}, {2, 0} };
	qaws_vec2 tans[] = { {1, 0}, {0, 0}, {1, 0} };

	qaws_hermite_desc desc;
	desc.dimension = QAWS_DIMENSION_2D;
	desc.degree = 3;
	desc.points = pts;
	desc.derivatives = tans;
	desc.point_count = 3;
	desc.derivative_count = 3;

	qaws_curve* curve = NULL;
	qaws_status s = qaws_curve_create_hermite(&curve, &desc);
	TEST_ASSERT_STATUS(s);
	TEST_ASSERT(qaws_curve_get_span_count(curve) == 2, "hermite 3pt span_count == 2");

	qaws_continuity cont;
	s = qaws_curve_get_span_continuity(&cont, curve, 0);
	TEST_ASSERT_STATUS(s);
	TEST_ASSERT(cont >= QAWS_CONTINUITY_C0, "span continuity >= C0");

	qaws_curve_destroy(curve);
}

static void test_family_inspection(void)
{
	printf("test_family_inspection\n");

	/* bspline_get_knots */
	{
		qaws_vec2 points[] = { {0, 0}, {1, 2}, {3, 2}, {4, 0} };
		qaws_bspline_desc desc;
		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = points;
		desc.control_point_count = 4;
		desc.knots = NULL;
		desc.knot_count = 0;
		desc.is_uniform = 1;
		desc.is_closed = 0;

		qaws_curve* curve = NULL;
		qaws_status s = qaws_curve_create_bspline(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		qaws_scalar knots[16];
		unsigned int knot_count = 0;
		s = qaws_bspline_get_knots(knots, &knot_count, curve, 16);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(knot_count > 0, "bspline knot_count > 0");
		/* Clamped: first degree+1 knots should be equal */
		TEST_ASSERT(approx_eq(knots[0], knots[1]), "clamped knots start equal");

		/* Wrong family: bezier_get_control_points on bspline */
		qaws_vec2 dummy[4];
		unsigned int dummy_count = 0;
		s = qaws_bezier_get_control_points(dummy, &dummy_count, curve, 4);
		TEST_ASSERT(s == QAWS_STATUS_UNSUPPORTED_OPERATION, "bezier_get_cp on bspline => UNSUPPORTED");

		qaws_curve_destroy(curve);
	}

	/* nurbs_get_weights */
	{
		qaws_vec2 points[] = { {1, 0}, {1, 1}, {0, 1} };
		qaws_scalar knots[] = { 0, 0, 0, 1, 1, 1 };
		qaws_scalar weights[] = { 1, (qaws_scalar)0.707, 1 };

		qaws_nurbs_desc desc;
		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = points;
		desc.control_point_count = 3;
		desc.knots = knots;
		desc.knot_count = 6;
		desc.weights = weights;
		desc.weight_count = 3;
		desc.is_closed = 0;

		qaws_curve* curve = NULL;
		qaws_status s = qaws_curve_create_nurbs(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		qaws_scalar out_w[3];
		unsigned int w_count = 0;
		s = qaws_nurbs_get_weights(out_w, &w_count, curve, 3);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(w_count == 3, "nurbs weight_count == 3");
		TEST_ASSERT(approx_eq(out_w[0], (qaws_scalar)1.0), "weight 0 == 1");

		qaws_curve_destroy(curve);
	}
}

static void test_frenet_frame(void)
{
	printf("test_frenet_frame\n");

	/* 2D normal: perpendicular to tangent */
	{
		qaws_vec2 pts[] = { {0, 0}, {2, 0} };
		qaws_bezier_desc bdesc;
		qaws_curve *curve = NULL;
		qaws_vec2 normal;
		qaws_status status;

		bdesc.dimension = QAWS_DIMENSION_2D;
		bdesc.degree = 1;
		bdesc.control_points = pts;
		bdesc.control_point_count = 2;

		status = qaws_curve_create_bezier(&curve, &bdesc);
		TEST_ASSERT_STATUS(status);

		/* Horizontal line: tangent is (1,0), normal should be (0,1) */
		status = qaws_curve_compute_normal_2d(&normal, curve, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(approx_eq(normal.x, (qaws_scalar)0.0), "2D normal x=0 for horizontal");
		TEST_ASSERT(approx_eq(normal.y, (qaws_scalar)1.0), "2D normal y=1 for horizontal");

		qaws_curve_destroy(curve);
	}

	/* 2D normal for vertical line */
	{
		qaws_vec2 pts[] = { {0, 0}, {0, 2} };
		qaws_bezier_desc bdesc;
		qaws_curve *curve = NULL;
		qaws_vec2 normal;
		qaws_status status;

		bdesc.dimension = QAWS_DIMENSION_2D;
		bdesc.degree = 1;
		bdesc.control_points = pts;
		bdesc.control_point_count = 2;

		status = qaws_curve_create_bezier(&curve, &bdesc);
		TEST_ASSERT_STATUS(status);

		/* Vertical line going up: tangent (0,1), normal (-1,0) */
		status = qaws_curve_compute_normal_2d(&normal, curve, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(approx_eq(normal.x, (qaws_scalar)-1.0), "2D normal x=-1 for vertical");
		TEST_ASSERT(approx_eq(normal.y, (qaws_scalar)0.0), "2D normal y=0 for vertical");

		qaws_curve_destroy(curve);
	}

	/* 3D Frenet frame: planar curve in XY */
	{
		qaws_vec3 pts[] = { {0,0,0}, {1,2,0}, {2,0,0} };
		qaws_bezier_desc bdesc;
		qaws_curve *curve = NULL;
		qaws_vec3 T, N, B;
		qaws_scalar dot_TN, dot_TB, dot_NB;
		qaws_scalar T_len, N_len, B_len;
		qaws_status status;

		bdesc.dimension = QAWS_DIMENSION_3D;
		bdesc.degree = 2;
		bdesc.control_points = pts;
		bdesc.control_point_count = 3;

		status = qaws_curve_create_bezier(&curve, &bdesc);
		TEST_ASSERT_STATUS(status);

		status = qaws_curve_compute_frenet_frame_3d(
			&T, &N, &B, curve, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);

		/* T, N, B should be orthonormal */
		T_len = (qaws_scalar)sqrt((double)(T.x*T.x + T.y*T.y + T.z*T.z));
		N_len = (qaws_scalar)sqrt((double)(N.x*N.x + N.y*N.y + N.z*N.z));
		B_len = (qaws_scalar)sqrt((double)(B.x*B.x + B.y*B.y + B.z*B.z));
		TEST_ASSERT(approx_eq(T_len, (qaws_scalar)1.0), "T is unit length");
		TEST_ASSERT(approx_eq(N_len, (qaws_scalar)1.0), "N is unit length");
		TEST_ASSERT(approx_eq(B_len, (qaws_scalar)1.0), "B is unit length");

		dot_TN = T.x*N.x + T.y*N.y + T.z*N.z;
		dot_TB = T.x*B.x + T.y*B.y + T.z*B.z;
		dot_NB = N.x*B.x + N.y*B.y + N.z*B.z;
		TEST_ASSERT(approx_eq(dot_TN, (qaws_scalar)0.0), "T perpendicular to N");
		TEST_ASSERT(approx_eq(dot_TB, (qaws_scalar)0.0), "T perpendicular to B");
		TEST_ASSERT(approx_eq(dot_NB, (qaws_scalar)0.0), "N perpendicular to B");

		/* For planar XY curve, binormal should point along Z */
		TEST_ASSERT(B.z != (qaws_scalar)0.0, "B has Z component for XY curve");

		qaws_curve_destroy(curve);
	}

	/* 3D Frenet frame: straight line (degenerate) */
	{
		qaws_vec3 pts[] = { {0,0,0}, {1,0,0} };
		qaws_bezier_desc bdesc;
		qaws_curve *curve = NULL;
		qaws_vec3 T, N, B;
		qaws_scalar dot_TN;
		qaws_status status;

		bdesc.dimension = QAWS_DIMENSION_3D;
		bdesc.degree = 1;
		bdesc.control_points = pts;
		bdesc.control_point_count = 2;

		status = qaws_curve_create_bezier(&curve, &bdesc);
		TEST_ASSERT_STATUS(status);

		/* Straight line: D1xD2=0, should still produce valid frame */
		status = qaws_curve_compute_frenet_frame_3d(
			&T, &N, &B, curve, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(approx_eq(T.x, (qaws_scalar)1.0), "straight line T along X");

		dot_TN = T.x*N.x + T.y*N.y + T.z*N.z;
		TEST_ASSERT(approx_eq(dot_TN, (qaws_scalar)0.0), "T perp N for straight line");

		qaws_curve_destroy(curve);
	}

	/* Dimension mismatch */
	{
		qaws_vec2 pts[] = { {0,0}, {1,1} };
		qaws_bezier_desc bdesc;
		qaws_curve *curve = NULL;
		qaws_vec3 T, N, B;
		qaws_vec2 normal2d;
		qaws_status status;

		bdesc.dimension = QAWS_DIMENSION_2D;
		bdesc.degree = 1;
		bdesc.control_points = pts;
		bdesc.control_point_count = 2;
		status = qaws_curve_create_bezier(&curve, &bdesc);
		TEST_ASSERT_STATUS(status);

		status = qaws_curve_compute_frenet_frame_3d(
			&T, &N, &B, curve, (qaws_scalar)0.5);
		TEST_ASSERT(status == QAWS_STATUS_INVALID_DIMENSION, "3D frame rejects 2D curve");

		status = qaws_curve_compute_normal_2d(&normal2d, NULL, (qaws_scalar)0.5);
		TEST_ASSERT(status == QAWS_STATUS_INVALID_ARGUMENT, "null curve");

		qaws_curve_destroy(curve);
	}
}

static void test_geometric_helpers(void)
{
	printf("test_geometric_helpers\n");

	/* Create a known curve: quadratic Bezier in 2D */
	qaws_vec2 pts2d[] = { {0, 0}, {1, 2}, {2, 0} };
	qaws_bezier_desc bdesc;
	qaws_curve *curve2d = NULL;
	qaws_status status;
	qaws_vec2 tangent2d;
	qaws_scalar curvature2d, speed_val;

	bdesc.dimension = QAWS_DIMENSION_2D;
	bdesc.degree = 2;
	bdesc.control_points = pts2d;
	bdesc.control_point_count = 3;

	status = qaws_curve_create_bezier(&curve2d, &bdesc);
	TEST_ASSERT_STATUS(status);

	/* Tangent at t=0 should point roughly toward (1,2), normalized */
	status = qaws_curve_compute_tangent_2d(&tangent2d, curve2d, (qaws_scalar)0.0);
	TEST_ASSERT_STATUS(status);
	{
		qaws_scalar len = (qaws_scalar)sqrt(
			(double)(tangent2d.x * tangent2d.x + tangent2d.y * tangent2d.y));
		TEST_ASSERT(approx_eq(len, (qaws_scalar)1.0), "tangent is unit length");
	}
	TEST_ASSERT(tangent2d.x > (qaws_scalar)0.0, "tangent2d x > 0 at t=0");
	TEST_ASSERT(tangent2d.y > (qaws_scalar)0.0, "tangent2d y > 0 at t=0");

	/* Tangent at t=0.5 should be horizontal (symmetric parabola) */
	status = qaws_curve_compute_tangent_2d(&tangent2d, curve2d, (qaws_scalar)0.5);
	TEST_ASSERT_STATUS(status);
	TEST_ASSERT(approx_eq(tangent2d.y, (qaws_scalar)0.0), "tangent horizontal at midpoint");

	/* Curvature should be negative (concave down parabola) */
	status = qaws_curve_compute_curvature_2d(
		&curvature2d, curve2d, (qaws_scalar)0.5);
	TEST_ASSERT_STATUS(status);
	TEST_ASSERT(curvature2d < (qaws_scalar)0.0, "negative curvature for concave-down");

	/* Speed at t=0 */
	status = qaws_curve_compute_speed(&speed_val, curve2d, (qaws_scalar)0.0);
	TEST_ASSERT_STATUS(status);
	TEST_ASSERT(speed_val > (qaws_scalar)0.0, "speed > 0");

	/* Dimension mismatch errors */
	{
		qaws_vec3 tangent3d;
		qaws_scalar curvature3d, torsion;

		status = qaws_curve_compute_tangent_3d(
			&tangent3d, curve2d, (qaws_scalar)0.5);
		TEST_ASSERT(status == QAWS_STATUS_INVALID_DIMENSION,
			"tangent_3d rejects 2D curve");

		status = qaws_curve_compute_curvature_3d(
			&curvature3d, curve2d, (qaws_scalar)0.5);
		TEST_ASSERT(status == QAWS_STATUS_INVALID_DIMENSION,
			"curvature_3d rejects 2D curve");

		status = qaws_curve_compute_torsion_3d(
			&torsion, curve2d, (qaws_scalar)0.5);
		TEST_ASSERT(status == QAWS_STATUS_INVALID_DIMENSION,
			"torsion_3d rejects 2D curve");
	}

	qaws_curve_destroy(curve2d);

	/* 3D curve tests */
	{
		qaws_vec3 pts3d[] = { {0,0,0}, {1,2,0}, {2,0,0} };
		qaws_curve *curve3d = NULL;
		qaws_vec3 tangent3d;
		qaws_scalar curvature3d, torsion, speed3d;

		bdesc.dimension = QAWS_DIMENSION_3D;
		bdesc.degree = 2;
		bdesc.control_points = pts3d;
		bdesc.control_point_count = 3;

		status = qaws_curve_create_bezier(&curve3d, &bdesc);
		TEST_ASSERT_STATUS(status);

		status = qaws_curve_compute_tangent_3d(
			&tangent3d, curve3d, (qaws_scalar)0.0);
		TEST_ASSERT_STATUS(status);
		{
			qaws_scalar len = (qaws_scalar)sqrt((double)(
				tangent3d.x * tangent3d.x +
				tangent3d.y * tangent3d.y +
				tangent3d.z * tangent3d.z));
			TEST_ASSERT(approx_eq(len, (qaws_scalar)1.0), "3D tangent is unit length");
		}

		status = qaws_curve_compute_curvature_3d(
			&curvature3d, curve3d, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(curvature3d > (qaws_scalar)0.0, "3D curvature > 0");

		/* Planar curve has zero torsion */
		status = qaws_curve_compute_torsion_3d(
			&torsion, curve3d, (qaws_scalar)0.5);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(approx_eq(torsion, (qaws_scalar)0.0),
			"planar curve has zero torsion");

		status = qaws_curve_compute_speed(
			&speed3d, curve3d, (qaws_scalar)0.0);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(speed3d > (qaws_scalar)0.0, "3D speed > 0");

		qaws_curve_destroy(curve3d);
	}

	/* NULL argument tests */
	status = qaws_curve_compute_tangent_2d(&tangent2d, NULL, (qaws_scalar)0.0);
	TEST_ASSERT(status == QAWS_STATUS_INVALID_ARGUMENT, "tangent null curve");

	status = qaws_curve_compute_speed(&speed_val, NULL, (qaws_scalar)0.0);
	TEST_ASSERT(status == QAWS_STATUS_INVALID_ARGUMENT, "speed null curve");
}

static void test_inflection_points(void)
{
	printf("test_inflection_points\n");

	/* 1. Cubic Bezier S-curve: CPs (0,0),(1,4),(2,-2),(3,0)
	 *    inflection at t = 5/9 ~ 0.556 (avoids exact sample alignment) */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 4}, {2, -2}, {3, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_inflection_points(params, &count, curve, 4);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(count == 1, "S-curve has 1 inflection point");

		if (count >= 1) {
			qaws_scalar diff = params[0] - (qaws_scalar)(5.0 / 9.0);
			if (diff < 0) diff = -diff;
			TEST_ASSERT(diff < (qaws_scalar)0.1, "inflection near t=5/9");

			/* Curvature at inflection should be near 0 */
			{
				qaws_scalar curv = 0;
				s = qaws_curve_compute_curvature_2d(&curv, curve, params[0]);
				TEST_ASSERT_STATUS(s);
				if (curv < 0) curv = -curv;
				TEST_ASSERT(curv < (qaws_scalar)0.1, "curvature ~0 at inflection");
			}
		}

		qaws_curve_destroy(curve);
	}

	/* 2. Straight line: collinear points, no inflection */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 1}, {2, 2}, {3, 3} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 99;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_inflection_points(params, &count, curve, 4);
		TEST_ASSERT(s == QAWS_STATUS_OK || s == QAWS_STATUS_DEGENERATE_CURVE,
			"collinear inflection handled gracefully");
		if (s == QAWS_STATUS_OK) {
			TEST_ASSERT(count == 0, "collinear has 0 inflections");
		}

		qaws_curve_destroy(curve);
	}

	/* 3. Quadratic Bezier: constant curvature sign, 0 inflections */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {2, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 99;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_inflection_points(params, &count, curve, 4);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(count == 0, "quadratic has 0 inflections");

		qaws_curve_destroy(curve);
	}

	/* 4. Null out_parameters: requires non-NULL => INVALID_ARGUMENT */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 4}, {2, -2}, {3, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_inflection_points(NULL, &count, curve, 0);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
			"null out_parameters => INVALID_ARGUMENT");

		qaws_curve_destroy(curve);
	}

	/* 6. A point-symmetric cubic, its one inflection at t = 0.5, on a sample: found once, in 2D and in 3D (in a plane,
	   and that plane tilted); a 3D S-curve's off the samples found; a space cubic (not planar) has none */
	{
		qaws_vec3 const p3[4] = { { 0, 0, 0 }, { 1, 1, 0 }, { 2, -1, 0 }, { 3, 0, 0 } };
		qaws_vec3 const tilt[4] = { { 0, 0, 0 }, { 1, 1, 1 }, { 2, -1, -1 }, { 3, 0, 0 } };
		qaws_vec3 const s3[4] = { { 0, 0, 0 }, { 1, 2, 2 }, { 3, -1, -1 }, { 4, 0, 0 } };
		qaws_vec3 const twisted[4] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 } };
		qaws_vec2 const p2[4] = { { 0, 0 }, { 1, 1 }, { 2, -1 }, { 3, 0 } };
		qaws_vec3 const* const c3[4] = { p3, tilt, s3, twisted };
		unsigned int const want[5] = { 1, 1, 1, 0, 1 };
		double const at[5] = { 0.5, 0.5, (234 - sqrt(234.0 * 234 - 4 * 18 * 126)) / 36, 0, 0.5 };
		unsigned int k;
		for (k = 0; k < 5; k++)
		{
			qaws_bezier_desc desc;
			qaws_curve* curve = NULL;
			qaws_scalar params[8];
			unsigned int count = 99;
			char msg[160];
			desc.dimension = k < 4 ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
			desc.degree = 3;
			desc.control_points = k < 4 ? (void const*)c3[k] : (void const*)p2;
			desc.control_point_count = 4;
			TEST_ASSERT_STATUS(qaws_curve_create_bezier(&curve, &desc));
			TEST_ASSERT_STATUS(qaws_curve_find_inflection_points(params, &count, curve, 8));
			sprintf(msg, "cubic %u: %u inflection(s), want %u", k, count, want[k]);
			TEST_ASSERT(count == want[k], msg);
			if (count == 1 && want[k] == 1)
			{
				sprintf(msg, "cubic %u: the inflection at %.9f, want %.9f", k, (double)params[0], at[k]);
				TEST_ASSERT(fabs((double)params[0] - at[k]) < (sizeof(qaws_scalar) < sizeof(double) ? 1e-4 : 1e-9), msg);
			}
			qaws_curve_destroy(curve);
		}
	}

	/* 5. Null args */
	{
		qaws_status s;
		unsigned int count = 0;

		s = qaws_curve_find_inflection_points(NULL, &count, NULL, 0);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT, "null curve => INVALID_ARGUMENT");

		/* Null out_count */
		{
			qaws_vec2 pts[] = { {0, 0}, {1, 3}, {2, -3}, {3, 0} };
			qaws_bezier_desc desc;
			qaws_curve* curve = NULL;
			qaws_scalar params[4];

			desc.dimension = QAWS_DIMENSION_2D;
			desc.degree = 3;
			desc.control_points = pts;
			desc.control_point_count = 4;

			s = qaws_curve_create_bezier(&curve, &desc);
			TEST_ASSERT_STATUS(s);

			s = qaws_curve_find_inflection_points(params, NULL, curve, 4);
			TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
				"null out_count => INVALID_ARGUMENT");

			qaws_curve_destroy(curve);
		}
	}
}

static void test_extrema(void)
{
	printf("test_extrema\n");

	/* 1. Cubic Bezier: (0,0),(1,4),(2,1),(3,0) - Y extremum near t~0.377
	 *    (asymmetric to avoid landing on exact sample grid) */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 4}, {2, 1}, {3, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_extrema(params, &count, curve, 4, 1);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(count >= 1, "cubic has >=1 Y-extremum");

		if (count >= 1) {
			qaws_scalar diff = params[0] - (qaws_scalar)0.377;
			if (diff < 0) diff = -diff;
			TEST_ASSERT(diff < (qaws_scalar)0.1,
				"Y-extremum near t~0.377");

			/* D1.y should be ~0 at the extremum */
			{
				qaws_eval_result_2d r;
				s = qaws_curve_evaluate_2d(&r, curve,
					params[0], QAWS_EVAL_FLAG_D1);
				TEST_ASSERT_STATUS(s);
				{
					qaws_scalar d1y = r.d1.y;
					if (d1y < 0) d1y = -d1y;
					TEST_ASSERT(d1y < (qaws_scalar)0.1,
						"D1.y ~0 at Y-extremum");
				}
			}
		}

		qaws_curve_destroy(curve);
	}

	/* 2. X-extrema of S-curve */
	{
		qaws_vec2 pts[] = { {0, 0}, {2, 1}, {-1, 2}, {1, 3} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_extrema(params, &count, curve, 4, 0);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(count >= 1, "S-curve has X-extrema");

		qaws_curve_destroy(curve);
	}

	/* 3. Invalid axis: axis=2 for 2D curve */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {2, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_extrema(params, &count, curve, 4, 2);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT
			|| s == QAWS_STATUS_OUT_OF_RANGE,
			"axis=2 on 2D curve => error");

		qaws_curve_destroy(curve);
	}

	/* 4. 3D curve: find z-axis extrema (axis=2) using cubic
	 *    (0,0,0),(1,1,4),(2,0,1),(3,0,0) -> z extremum at t~0.377 */
	{
		qaws_vec3 pts[] = { {0, 0, 0}, {1, 1, 4}, {2, 0, 1}, {3, 0, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_scalar params[4];
		unsigned int count = 0;

		desc.dimension = QAWS_DIMENSION_3D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_find_extrema(params, &count, curve, 4, 2);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(count >= 1, "3D curve has z-extremum");

		if (count >= 1) {
			qaws_scalar diff = params[0] - (qaws_scalar)0.377;
			if (diff < 0) diff = -diff;
			TEST_ASSERT(diff < (qaws_scalar)0.1,
				"z-extremum near t~0.377");
		}

		qaws_curve_destroy(curve);
	}

	/* 5. Null args */
	{
		qaws_status s;
		unsigned int count = 0;

		s = qaws_curve_find_extrema(NULL, &count, NULL, 0, 0);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
			"null curve extrema => INVALID_ARGUMENT");
	}
}

static void test_curvature_comb(void)
{
	printf("test_curvature_comb\n");

	/* 1. 2D curvature comb on quadratic parabola */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {2, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_curvature_sample_2d samples[10];
		unsigned int i;

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_curvature_comb_2d(samples, curve, 10, 10);
		TEST_ASSERT_STATUS(s);

		for (i = 0; i < 10; i++) {
			TEST_ASSERT(scalar_is_finite(samples[i].position.x),
				"2d comb position.x finite");
			TEST_ASSERT(scalar_is_finite(samples[i].position.y),
				"2d comb position.y finite");
			TEST_ASSERT(scalar_is_finite(samples[i].curvature),
				"2d comb curvature finite");
			{
				qaws_scalar nx = samples[i].normal.x;
				qaws_scalar ny = samples[i].normal.y;
				qaws_scalar nlen = (qaws_scalar)sqrt(
					(double)(nx * nx + ny * ny));
				TEST_ASSERT(approx_eq(nlen, (qaws_scalar)1.0),
					"2d comb normal is unit length");
			}
		}

		qaws_curve_destroy(curve);
	}

	/* 2. 3D curvature comb */
	{
		qaws_vec3 pts[] = { {0, 0, 0}, {1, 2, 1}, {2, 0, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_curvature_sample_3d samples[10];
		unsigned int i;

		desc.dimension = QAWS_DIMENSION_3D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_curvature_comb_3d(samples, curve, 10, 10);
		TEST_ASSERT_STATUS(s);

		for (i = 0; i < 10; i++) {
			qaws_scalar nx = samples[i].normal.x;
			qaws_scalar ny = samples[i].normal.y;
			qaws_scalar nz = samples[i].normal.z;
			qaws_scalar nlen = (qaws_scalar)sqrt(
				(double)(nx * nx + ny * ny + nz * nz));
			TEST_ASSERT(approx_eq(nlen, (qaws_scalar)1.0),
				"3d comb normal is unit length");
		}

		qaws_curve_destroy(curve);
	}

	/* 3. Buffer too small: capacity < sample_count */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {2, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_curvature_sample_2d samples[3];

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_curvature_comb_2d(samples, curve, 10, 3);
		TEST_ASSERT(s == QAWS_STATUS_BUFFER_TOO_SMALL,
			"comb buffer too small");

		qaws_curve_destroy(curve);
	}

	/* 4. sample_count < 2 => INVALID_ARGUMENT */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {2, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		qaws_curvature_sample_2d samples[2];

		desc.dimension = QAWS_DIMENSION_2D;
		desc.degree = 2;
		desc.control_points = pts;
		desc.control_point_count = 3;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_curvature_comb_2d(samples, curve, 1, 2);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
			"sample_count < 2 => INVALID_ARGUMENT");

		qaws_curve_destroy(curve);
	}

	/* 5. Null args */
	{
		qaws_status s;
		qaws_curvature_sample_2d samples[10];

		s = qaws_curve_compute_curvature_comb_2d(samples, NULL, 10, 10);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
			"null curve comb => INVALID_ARGUMENT");
	}
}

static void test_winding_number(void)
{
	printf("test_winding_number\n");

	/* 1. Closed Catmull-Rom circle: inside and outside points */
	{
		qaws_vec2 points[8];
		qaws_catmull_rom_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		int winding = 0;
		unsigned int pi;

		/* 8 points around a circle of radius 2 */
		for (pi = 0; pi < 8; pi++) {
			qaws_scalar angle = (qaws_scalar)(2.0 * 3.14159265358979323846)
				* (qaws_scalar)pi / (qaws_scalar)8;
			points[pi].x = (qaws_scalar)(2.0 * cos((double)angle));
			points[pi].y = (qaws_scalar)(2.0 * sin((double)angle));
		}

		desc.dimension = QAWS_DIMENSION_2D;
		desc.control_points = points;
		desc.control_point_count = 8;
		desc.parameterization = QAWS_PARAMETERIZATION_CENTRIPETAL;
		desc.closed = 1;

		s = qaws_curve_create_catmull_rom(&curve, &desc);
		TEST_ASSERT_STATUS(s);
		TEST_ASSERT(qaws_curve_is_closed(curve) == 1, "circle is closed");

		/* Inside point (origin): winding number should be +/-1 */
		{
			qaws_vec2 inside = { 0, 0 };
			s = qaws_curve_compute_winding_number_2d(&winding, curve, inside);
			TEST_ASSERT_STATUS(s);
			{
				int abs_w = winding < 0 ? -winding : winding;
				TEST_ASSERT(abs_w == 1, "inside winding = +/-1");
			}
		}

		/* Outside point: winding number should be 0 */
		{
			qaws_vec2 outside = { 100, 100 };
			s = qaws_curve_compute_winding_number_2d(&winding, curve, outside);
			TEST_ASSERT_STATUS(s);
			TEST_ASSERT(winding == 0, "outside winding = 0");
		}

		qaws_curve_destroy(curve);
	}

	/* 2. Non-closed curve => error */
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 1}, {2, 0}, {3, 1} };
		qaws_catmull_rom_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		int winding = 0;
		qaws_vec2 pt = { 1, 0 };

		desc.dimension = QAWS_DIMENSION_2D;
		desc.control_points = pts;
		desc.control_point_count = 4;
		desc.parameterization = QAWS_PARAMETERIZATION_CENTRIPETAL;
		desc.closed = 0;

		s = qaws_curve_create_catmull_rom(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_winding_number_2d(&winding, curve, pt);
		TEST_ASSERT(s != QAWS_STATUS_OK,
			"open curve winding => error");

		qaws_curve_destroy(curve);
	}

	/* 3. Dimension check: 3D curve => INVALID_DIMENSION */
	{
		qaws_vec3 pts[] = { {0, 0, 0}, {1, 1, 0}, {2, 0, 0}, {0, 0, 0} };
		qaws_bezier_desc desc;
		qaws_curve* curve = NULL;
		qaws_status s;
		int winding = 0;
		qaws_vec2 pt = { 1, 0 };

		desc.dimension = QAWS_DIMENSION_3D;
		desc.degree = 3;
		desc.control_points = pts;
		desc.control_point_count = 4;

		s = qaws_curve_create_bezier(&curve, &desc);
		TEST_ASSERT_STATUS(s);

		s = qaws_curve_compute_winding_number_2d(&winding, curve, pt);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_DIMENSION,
			"3D curve winding => INVALID_DIMENSION");

		qaws_curve_destroy(curve);
	}

	/* 4. Null args */
	{
		qaws_status s;
		int winding = 0;
		qaws_vec2 pt = { 0, 0 };

		s = qaws_curve_compute_winding_number_2d(&winding, NULL, pt);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT,
			"null curve winding => INVALID_ARGUMENT");
	}
}

/* The box of a curve: its true extremes, interior ones included - a quadratic Bezier's top (4/3 at t = 2/3), a rational
   arc's right end (x = 1 at its middle) - and, on a noisy cubic B-spline and a NURBS, every one of 20000 samples
   inside it with the sampled extremes within a step's sag of its sides. */
static void bounds_check(qaws_curve const* c, unsigned int dim, char const* name)
{
	qaws_vec3 lo3, hi3;
	qaws_vec2 lo2, hi2;
	double lo[3], hi[3], smin[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, smax[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL };
	double out = 0, gap = 0, size = 0, tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-12;
	qaws_range r = qaws_curve_get_parameter_range(c);
	unsigned int i, k, n = 20000;
	qaws_status st;
	char msg[200];
	if (dim == 2)
	{
		st = qaws_curve_compute_bounds_2d(&lo2, &hi2, c);
		lo[0] = lo2.x, lo[1] = lo2.y, hi[0] = hi2.x, hi[1] = hi2.y;
	}
	else
	{
		st = qaws_curve_compute_bounds_3d(&lo3, &hi3, c);
		lo[0] = lo3.x, lo[1] = lo3.y, lo[2] = lo3.z, hi[0] = hi3.x, hi[1] = hi3.y, hi[2] = hi3.z;
	}
	TEST_ASSERT_STATUS(st);
	for (i = 0; i <= n; i++)
	{
		qaws_scalar t = r.min_value + (r.max_value - r.min_value) * (qaws_scalar)i / (qaws_scalar)n;
		double x[3];
		if (dim == 2)
		{
			qaws_eval_result_2d e;
			qaws_curve_evaluate_2d(&e, c, t, QAWS_EVAL_FLAG_POSITION);
			x[0] = e.position.x, x[1] = e.position.y;
		}
		else
		{
			qaws_eval_result_3d e;
			qaws_curve_evaluate_3d(&e, c, t, QAWS_EVAL_FLAG_POSITION);
			x[0] = e.position.x, x[1] = e.position.y, x[2] = e.position.z;
		}
		for (k = 0; k < dim; k++)
		{
			smin[k] = fmin(smin[k], x[k]), smax[k] = fmax(smax[k], x[k]);
			out = fmax(out, fmax(lo[k] - x[k], x[k] - hi[k]));
		}
	}
	for (k = 0; k < dim; k++)
	{
		size = fmax(size, smax[k] - smin[k]);
		gap = fmax(gap, fmax(smin[k] - lo[k], hi[k] - smax[k]));
	}
	sprintf(msg, "%s: every sample inside the box (past it by %.3g), its sides within %.3g of the sampled extremes", name, out, gap);
	TEST_ASSERT(out <= tol * (1 + size) && gap <= 1e-6 * (1 + size), msg);
}

static void test_bounds_exact(void)
{
	qaws_curve* c = NULL;
	qaws_vec2 lo, hi;
	qaws_status st;
	double tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-12;
	char msg[200];
	printf("test_bounds_exact\n");
	{
		qaws_vec2 pts[] = { {0, 0}, {1, 2}, {3, 1} };
		qaws_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = pts, d.control_point_count = 3;
		qaws_curve_create_bezier(&c, &d);
		st = qaws_curve_compute_bounds_2d(&lo, &hi, c);
		sprintf(msg, "quadratic Bezier: box [%.17g, %.17g] x [%.17g, %.17g], its top 4/3 at t = 2/3", (double)lo.x, (double)hi.x, (double)lo.y, (double)hi.y);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(hi.y - 4.0 / 3.0) <= tol && lo.x == 0 && lo.y == 0 && fabs(hi.x - 3) <= tol, msg);
		bounds_check(c, 2, "quadratic Bezier");
		qaws_curve_destroy(c);
	}
	{
		/* 120 degrees of the unit circle: ends at -60 and 60 degrees, the middle point where the tangents meet, weight cos 60 */
		qaws_scalar pts[] = { (qaws_scalar)0.5, (qaws_scalar)-0.8660254037844386, 2, 0, (qaws_scalar)0.5, (qaws_scalar)0.8660254037844386 };
		qaws_scalar w[] = { 1, (qaws_scalar)0.5, 1 };
		qaws_rational_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = pts, d.control_point_count = 3, d.weights = w, d.weight_count = 3;
		qaws_curve_create_rational_bezier(&c, &d);
		st = qaws_curve_compute_bounds_2d(&lo, &hi, c);
		sprintf(msg, "rational arc: box x [%.17g, %.17g], its right side 1 at the arc's middle", (double)lo.x, (double)hi.x);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(hi.x - 1) <= tol && fabs(lo.x - 0.5) <= tol, msg);
		bounds_check(c, 2, "rational arc");
		qaws_curve_destroy(c);
	}
	{
		qaws_vec3 p[24];
		qaws_scalar w[24], knots[28];
		qaws_bspline_desc bd;
		qaws_nurbs_desc nd;
		unsigned int i;
		for (i = 0; i < 24; i++)
		{
			p[i].x = (qaws_scalar)(cos(0.5 * i) + 0.3 * sin(7.0 * i));
			p[i].y = (qaws_scalar)(sin(0.5 * i) + 0.3 * cos(5.0 * i));
			p[i].z = (qaws_scalar)(0.1 * i + 0.4 * sin(3.0 * i));
			w[i] = (qaws_scalar)(1.25 + 0.75 * sin(2.0 * i));
		}
		memset(&bd, 0, sizeof bd);
		bd.dimension = QAWS_DIMENSION_3D, bd.degree = 3, bd.control_points = p, bd.control_point_count = 24, bd.is_uniform = 1;
		qaws_curve_create_bspline(&c, &bd);
		bounds_check(c, 3, "noisy cubic B-spline");
		qaws_curve_destroy(c);
		for (i = 0; i < 28; i++)
			knots[i] = (qaws_scalar)(i < 4 ? 0 : i >= 24 ? 21 : i - 3);
		memset(&nd, 0, sizeof nd);
		nd.dimension = QAWS_DIMENSION_3D, nd.degree = 3, nd.control_points = p, nd.control_point_count = 24;
		nd.knots = knots, nd.knot_count = 28, nd.weights = w, nd.weight_count = 24;
		qaws_curve_create_nurbs(&c, &nd);
		bounds_check(c, 3, "NURBS, weights 0.5 to 2");
		qaws_curve_destroy(c);
	}
}

/* A surface read back through its NURBS form and rebuilt with
   qaws_surface_create_nurbs: the same surface, evaluated on a grid. */
static void nurbs_form_round_trip(qaws_surface const* surface, char const* what)
{
	qaws_surface_nurbs_form form;
	qaws_surface_nurbs_desc nd;
	qaws_surface* back = NULL;
	qaws_status s;
	double worst = 0;
	unsigned int i, j, n;

	memset(&form, 0, sizeof form);
	s = qaws_surface_get_nurbs_form(&form, surface);
	TEST_ASSERT(s == QAWS_STATUS_OK, what);
	if (s != QAWS_STATUS_OK)
		return;
	n = form.u_point_count * form.v_point_count;
	TEST_ASSERT(form.u_knot_count == form.u_point_count + form.u_degree + 1
		&& form.v_knot_count == form.v_point_count + form.v_degree + 1, "nurbs form: knot counts");
	form.control_points = (qaws_vec3*)malloc(sizeof(qaws_vec3) * n);
	form.weights = (qaws_scalar*)malloc(sizeof(qaws_scalar) * n);
	form.u_knots = (qaws_scalar*)malloc(sizeof(qaws_scalar) * form.u_knot_count);
	form.v_knots = (qaws_scalar*)malloc(sizeof(qaws_scalar) * form.v_knot_count);
	TEST_ASSERT_STATUS(qaws_surface_get_nurbs_form(&form, surface));

	memset(&nd, 0, sizeof nd);
	nd.u_degree = form.u_degree, nd.v_degree = form.v_degree;
	nd.control_points = form.control_points, nd.u_point_count = form.u_point_count, nd.v_point_count = form.v_point_count;
	nd.weights = form.weights;
	nd.u_knots = form.u_knots, nd.u_knot_count = form.u_knot_count;
	nd.v_knots = form.v_knots, nd.v_knot_count = form.v_knot_count;
	TEST_ASSERT_STATUS(qaws_surface_create_nurbs(&back, &nd));
	if (back)
	{
		qaws_range ur = qaws_surface_get_u_range(surface), vr = qaws_surface_get_v_range(surface);
		for (i = 0; i <= 8; i++)
			for (j = 0; j <= 8; j++)
			{
				qaws_scalar u = ur.min_value + (ur.max_value - ur.min_value) * (qaws_scalar)i / 8;
				qaws_scalar v = vr.min_value + (vr.max_value - vr.min_value) * (qaws_scalar)j / 8;
				qaws_surface_eval_result a, b;
				memset(&a, 0, sizeof a);
				memset(&b, 0, sizeof b);
				qaws_surface_evaluate(&a, surface, u, v, QAWS_SURFACE_EVAL_POSITION);
				qaws_surface_evaluate(&b, back, u, v, QAWS_SURFACE_EVAL_POSITION);
				worst = fmax(worst, fabs((double)(a.position.x - b.position.x)));
				worst = fmax(worst, fabs((double)(a.position.y - b.position.y)));
				worst = fmax(worst, fabs((double)(a.position.z - b.position.z)));
			}
		qaws_surface_destroy(back);
	}
	printf("  %s: degrees (%u, %u), %u x %u points, rebuilt within %.3g\n", what, form.u_degree, form.v_degree,
		form.u_point_count, form.v_point_count, worst);
	TEST_ASSERT(worst <= TOLERANCE, what);
	free(form.control_points);
	free(form.weights);
	free(form.u_knots);
	free(form.v_knots);
}

static void curve_point(double* out, qaws_curve const* c, qaws_scalar t)
{
	if (qaws_curve_get_dimension(c) == QAWS_DIMENSION_2D)
	{
		qaws_eval_result_2d r;
		memset(&r, 0, sizeof r);
		qaws_curve_evaluate_2d(&r, c, t, QAWS_EVAL_FLAG_POSITION);
		out[0] = (double)r.position.x, out[1] = (double)r.position.y, out[2] = 0;
	}
	else
	{
		qaws_eval_result_3d r;
		memset(&r, 0, sizeof r);
		qaws_curve_evaluate_3d(&r, c, t, QAWS_EVAL_FLAG_POSITION);
		out[0] = (double)r.position.x, out[1] = (double)r.position.y, out[2] = (double)r.position.z;
	}
}

/* The largest distance between two curves at n + 1 parameters of a's range (the ends and, when skip_middle, the
   middle left out: a gap's two sides). */
static double curves_apart(qaws_curve const* a, qaws_curve const* b, unsigned int n, int skip_middle)
{
	qaws_range r = qaws_curve_get_parameter_range(a);
	double worst = 0, p[3], q[3];
	unsigned int i;
	for (i = 0; i <= n; i++)
	{
		qaws_scalar t = r.min_value + (r.max_value - r.min_value) * (qaws_scalar)i / (qaws_scalar)n;
		if (skip_middle && 2 * i == n)
			continue;
		curve_point(p, a, t);
		curve_point(q, b, t);
		worst = fmax(worst, sqrt((p[0] - q[0]) * (p[0] - q[0]) + (p[1] - q[1]) * (p[1] - q[1]) + (p[2] - q[2]) * (p[2] - q[2])));
	}
	return worst;
}

/* A curve read back through its NURBS form (both calls) and rebuilt with qaws_curve_create_nurbs; form's arrays
   malloc'd, freed by curve_form_free. */
static qaws_curve* curve_form_rebuild(qaws_curve_nurbs_form* form, qaws_curve const* c, char const* what)
{
	qaws_nurbs_desc nd;
	qaws_curve* back = NULL;
	unsigned int dim = (unsigned int)qaws_curve_get_dimension(c);
	memset(form, 0, sizeof *form);
	if (qaws_curve_get_nurbs_form(form, c) != QAWS_STATUS_OK)
	{
		TEST_ASSERT(0, what);
		return NULL;
	}
	TEST_ASSERT(form->dimension == (qaws_dimension)dim && form->knot_count == form->point_count + form->degree + 1, what);
	form->control_points = (qaws_scalar*)malloc(sizeof(qaws_scalar) * dim * form->point_count);
	form->weights = (qaws_scalar*)malloc(sizeof(qaws_scalar) * form->point_count);
	form->knots = (qaws_scalar*)malloc(sizeof(qaws_scalar) * form->knot_count);
	TEST_ASSERT_STATUS(qaws_curve_get_nurbs_form(form, c));
	memset(&nd, 0, sizeof nd);
	nd.dimension = form->dimension, nd.degree = form->degree;
	nd.control_points = form->control_points, nd.control_point_count = form->point_count;
	nd.knots = form->knots, nd.knot_count = form->knot_count;
	nd.weights = form->weights, nd.weight_count = form->point_count;
	TEST_ASSERT_STATUS(qaws_curve_create_nurbs(&back, &nd));
	return back;
}

static void curve_form_free(qaws_curve_nurbs_form* form)
{
	free(form->control_points), free(form->weights), free(form->knots);
}

/* Rebuilt, then the same points at the same parameters. */
static void curve_form_round_trip(qaws_curve* c, char const* what, int skip_middle)
{
	qaws_curve_nurbs_form form;
	qaws_curve* back = curve_form_rebuild(&form, c, what);
	double worst = back ? curves_apart(c, back, 256, skip_middle) : 1, size = 0, p[3];
	unsigned int i;
	for (i = 0; i <= 16; i++)
	{
		qaws_range r = qaws_curve_get_parameter_range(c);
		curve_point(p, c, r.min_value + (r.max_value - r.min_value) * (qaws_scalar)i / 16);
		size = fmax(size, fabs(p[0]) + fabs(p[1]) + fabs(p[2]));
	}
	printf("  %s: degree %u, %u points, rebuilt within %.3g\n", what, form.degree, form.point_count, worst);
	/* relative to the curve's size: a float polynomial's own evaluation is that noisy */
	TEST_ASSERT(worst <= TOLERANCE * (1 + size), what);
	qaws_curve_destroy(back);
	curve_form_free(&form);
	qaws_curve_destroy(c);
}

/* How many knots equal v. */
static unsigned int knot_multiplicity(qaws_curve_nurbs_form const* form, qaws_scalar v)
{
	unsigned int i, m = 0;
	for (i = 0; i < form->knot_count; i++)
		m += form->knots[i] == v;
	return m;
}

static void test_curve_nurbs_form(void)
{
	qaws_scalar p3[18] = {0, 0, 0, 1, 2, 0, 3, 2, 1, 4, 0, (qaws_scalar)0.5, 5, -1, 2, 6, 1, 1};
	qaws_scalar p2[12] = {0, 0, 1, 2, 3, 1, 4, 3, 6, 0, 7, 2};
	qaws_scalar w3[3] = {1, (qaws_scalar)0.5, 2};
	qaws_scalar kn[9] = {0, 0, 0, 0, (qaws_scalar)0.4, 1, 1, 1, 1};
	qaws_scalar w5[5] = {1, 2, (qaws_scalar)0.5, 1, 3};
	qaws_curve* c = NULL;
	qaws_curve_nurbs_form form;
	unsigned int i;

	printf("test_curve_nurbs_form\n");
	{
		qaws_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.control_points = p3, d.control_point_count = 4;
		TEST_ASSERT_STATUS(qaws_curve_create_bezier(&c, &d));
		curve_form_round_trip(c, "cubic Bezier", 0);
	}
	{
		qaws_rational_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = p2, d.control_point_count = 3;
		d.weights = w3, d.weight_count = 3;
		TEST_ASSERT_STATUS(qaws_curve_create_rational_bezier(&c, &d));
		curve_form_round_trip(c, "rational quadratic Bezier", 0);
	}
	{
		qaws_nurbs_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = p2, d.control_point_count = 5;
		d.knots = kn, d.knot_count = 9, d.weights = w5, d.weight_count = 5;
		TEST_ASSERT_STATUS(qaws_curve_create_nurbs(&c, &d));
		curve_form_round_trip(c, "NURBS (its own knots)", 0);
	}
	{
		qaws_scalar tangents[18] = {1, 0, 0, 0, 1, 1, -1, 0, 2, 0, 0, 1, 1, 1, 0, 2, 0, 0};
		qaws_hermite_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 3, d.points = p3, d.point_count = 6;
		d.derivatives = tangents, d.derivative_count = 6;
		TEST_ASSERT_STATUS(qaws_curve_create_hermite(&c, &d));
		curve_form_round_trip(c, "cubic Hermite, 5 spans", 0);
	}
	{
		qaws_catmull_rom_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.control_points = p2, d.control_point_count = 6;
		d.parameterization = QAWS_PARAMETERIZATION_CENTRIPETAL;
		TEST_ASSERT_STATUS(qaws_curve_create_catmull_rom(&c, &d));
		curve_form_round_trip(c, "centripetal Catmull-Rom", 0);
	}
	{
		qaws_polynomial_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = 5, d.coefficients = p3, d.coefficient_count = 6;
		d.t_min = -1, d.t_max = 2;
		TEST_ASSERT_STATUS(qaws_curve_create_polynomial(&c, &d));
		curve_form_round_trip(c, "quintic polynomial on [-1, 2]", 0);
	}
	{
		/* a quarter arc: weights 1, cos 45, 1; every point on the circle, the ends the arc's */
		qaws_arc_segment g;
		qaws_arc_desc d;
		qaws_curve* back;
		double worst = 0, p[3], q[3];
		memset(&g, 0, sizeof g);
		g.center[0] = 1, g.center[1] = 2, g.radius = 3, g.angle_start = 0, g.angle_end = (qaws_scalar)(3.14159265358979323846 / 2);
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D, d.segments = &g, d.segment_count = 1;
		TEST_ASSERT_STATUS(qaws_curve_create_arc(&c, &d));
		back = curve_form_rebuild(&form, c, "quarter arc");
		TEST_ASSERT(form.degree == 2 && form.point_count == 3, "quarter arc: one rational quadratic");
		TEST_ASSERT(fabs((double)form.weights[0] - 1) <= TOLERANCE && fabs((double)form.weights[1] - sqrt(0.5)) <= TOLERANCE
			&& fabs((double)form.weights[2] - 1) <= TOLERANCE, "quarter arc: weights 1, cos 45, 1");
		for (i = 0; back && i <= 256; i++)
		{
			qaws_range r = qaws_curve_get_parameter_range(back);
			curve_point(p, back, r.min_value + (r.max_value - r.min_value) * (qaws_scalar)i / 256);
			worst = fmax(worst, fabs(sqrt((p[0] - 1) * (p[0] - 1) + (p[1] - 2) * (p[1] - 2)) - 3));
		}
		TEST_ASSERT(back && worst <= TOLERANCE, "quarter arc: on the circle");
		curve_point(p, c, qaws_curve_get_parameter_range(c).max_value);
		if (back) curve_point(q, back, qaws_curve_get_parameter_range(back).max_value);
		TEST_ASSERT(back && fabs(p[0] - q[0]) + fabs(p[1] - q[1]) <= TOLERANCE, "quarter arc: same end");
		printf("  quarter arc: weights %g %g %g, off the circle %.3g\n", (double)form.weights[0], (double)form.weights[1],
			(double)form.weights[2], worst);
		qaws_curve_destroy(back);
		curve_form_free(&form);
		qaws_curve_destroy(c);
	}
	{
		/* a cubic C2 interpolating spline through 4 points: 3 cubics, joins of multiplicity 3 */
		qaws_vec2 pts[4];
		qaws_interpolating_spline_desc d;
		qaws_curve* back;
		pts[0].x = 0, pts[0].y = 0, pts[1].x = 1, pts[1].y = 2, pts[2].x = 3, pts[2].y = 1, pts[3].x = 4, pts[3].y = 3;
		memset(&d, 0, sizeof d);
		d.points = pts, d.point_count = 4, d.method = QAWS_INTERPOLATING_CUBIC_C2;
		TEST_ASSERT_STATUS(qaws_curve_create_interpolating_spline(&c, &d));
		back = curve_form_rebuild(&form, c, "interpolating cubic C2");
		TEST_ASSERT(form.degree == 3 && form.point_count == 10, "interpolating cubic C2: degree 3, 10 points");
		TEST_ASSERT(knot_multiplicity(&form, 1) == 3 && knot_multiplicity(&form, 2) == 3, "interpolating cubic C2: joins of multiplicity 3");
		TEST_ASSERT(back && curves_apart(c, back, 256, 0) <= TOLERANCE, "interpolating cubic C2: rebuilt");
		qaws_curve_destroy(back);
		curve_form_free(&form);
		qaws_curve_destroy(c);
	}
	{
		/* a composite: a quadratic Bezier, the NURBS (split at its inner knot) and a half circle: all raised to degree 3 */
		qaws_curve* seg[3];
		qaws_composite_desc cd;
		qaws_bezier_desc bd;
		qaws_nurbs_desc nd;
		qaws_arc_segment g;
		qaws_arc_desc ad;
		qaws_scalar q2[6] = {-2, 0, -1, 1, 0, 0};
		qaws_scalar moved[10];
		qaws_curve* back;
		for (i = 0; i < 10; i++) moved[i] = p2[i];
		memset(&bd, 0, sizeof bd);
		bd.dimension = QAWS_DIMENSION_2D, bd.degree = 2, bd.control_points = q2, bd.control_point_count = 3;
		qaws_curve_create_bezier(&seg[0], &bd);
		memset(&nd, 0, sizeof nd);
		nd.dimension = QAWS_DIMENSION_2D, nd.degree = 3, nd.control_points = moved, nd.control_point_count = 5;
		nd.knots = kn, nd.knot_count = 9, nd.weights = w5, nd.weight_count = 5;
		qaws_curve_create_nurbs(&seg[1], &nd);
		/* the NURBS ends at (6, 0): a half circle from there to (8, 0) */
		memset(&g, 0, sizeof g);
		g.center[0] = 7, g.radius = 1, g.angle_start = (qaws_scalar)3.14159265358979323846, g.angle_end = 0;
		memset(&ad, 0, sizeof ad);
		ad.dimension = QAWS_DIMENSION_2D, ad.segments = &g, ad.segment_count = 1;
		qaws_curve_create_arc(&seg[2], &ad);
		memset(&cd, 0, sizeof cd);
		cd.dimension = QAWS_DIMENSION_2D, cd.segments = seg, cd.segment_count = 3;
		TEST_ASSERT_STATUS(qaws_curve_create_composite(&c, &cd));
		back = curve_form_rebuild(&form, c, "composite");
		/* 1 + 2 Bezier pieces (shared ends) + 2 quarter turns: 5 pieces of degree 3, all joined */
		TEST_ASSERT(form.degree == 3 && form.point_count == 16, "composite: degree 3, 5 joined pieces");
		/* the arc's parameter differs inside its pieces: compare the Bezier and NURBS segments, and the ends */
		{
			double worst = 0, p[3], q[3];
			for (i = 0; back && i <= 200; i++)
			{
				qaws_scalar t = (qaws_scalar)2 * (qaws_scalar)i / 200;
				curve_point(p, c, t), curve_point(q, back, t);
				worst = fmax(worst, fabs(p[0] - q[0]) + fabs(p[1] - q[1]));
			}
			curve_point(p, c, 3), curve_point(q, back, 3);
			worst = fmax(worst, fabs(p[0] - q[0]) + fabs(p[1] - q[1]));
			printf("  composite: degree %u, %u points, rebuilt within %.3g\n", form.degree, form.point_count, worst);
			TEST_ASSERT(back && worst <= TOLERANCE, "composite: rebuilt");
		}
		qaws_curve_destroy(back);
		curve_form_free(&form);
		qaws_curve_destroy(c);
	}
	{
		/* two segments apart: a knot of multiplicity degree + 1 between them */
		qaws_curve* seg[2];
		qaws_composite_desc cd;
		qaws_bezier_desc bd;
		qaws_scalar l0[4] = {0, 0, 1, 0}, l1[4] = {2, 0, 3, 1};
		memset(&bd, 0, sizeof bd);
		bd.dimension = QAWS_DIMENSION_2D, bd.degree = 1, bd.control_points = l0, bd.control_point_count = 2;
		qaws_curve_create_bezier(&seg[0], &bd);
		bd.control_points = l1;
		qaws_curve_create_bezier(&seg[1], &bd);
		memset(&cd, 0, sizeof cd);
		cd.dimension = QAWS_DIMENSION_2D, cd.segments = seg, cd.segment_count = 2;
		TEST_ASSERT_STATUS(qaws_curve_create_composite(&c, &cd));
		memset(&form, 0, sizeof form);
		TEST_ASSERT_STATUS(qaws_curve_get_nurbs_form(&form, c));
		TEST_ASSERT(form.degree == 1 && form.point_count == 4 && form.knot_count == 6, "gap: 4 points, the join twice");
		curve_form_round_trip(c, "composite with a gap", 1);
	}
	{
		/* the clothoid: no exact form; fitted within 1e-6 (1e-3 in float) */
		qaws_clothoid_desc d;
		qaws_curve* fit = NULL;
		qaws_scalar tol = QAWS_SCALAR_IS_FLOAT ? (qaws_scalar)1e-3 : (qaws_scalar)1e-6;
		double worst;
		memset(&d, 0, sizeof d);
		d.start_angle = (qaws_scalar)0.3, d.start_curvature = 0, d.end_curvature = 2, d.length = 4;
		TEST_ASSERT_STATUS(qaws_curve_create_clothoid(&c, &d));
		memset(&form, 0, sizeof form);
		TEST_ASSERT(qaws_curve_get_nurbs_form(&form, c) == QAWS_STATUS_UNSUPPORTED_OPERATION, "clothoid: no exact form");
		TEST_ASSERT_STATUS(qaws_curve_approximate_nurbs(&fit, c, tol));
		worst = fit ? curves_apart(c, fit, 1000, 0) : 1;
		TEST_ASSERT(fit && qaws_curve_get_nurbs_form(&form, fit) == QAWS_STATUS_OK && form.degree == 3, "clothoid: a cubic B-spline");
		printf("  clothoid fitted: %u points, within %.3g of %.3g\n", form.point_count, worst, (double)tol);
		TEST_ASSERT(worst <= (double)tol, "clothoid: within the tolerance at 1000 samples");
		TEST_ASSERT(qaws_curve_approximate_nurbs(&fit, c, 0) == QAWS_STATUS_INVALID_ARGUMENT, "approximate: tolerance 0");
		qaws_curve_destroy(fit);
		qaws_curve_destroy(c);
	}
	TEST_ASSERT(qaws_curve_get_nurbs_form(NULL, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "curve nurbs form: NULL");
}

static void test_surface_nurbs_form(void)
{
	qaws_vec3 grid[15];
	qaws_scalar weights[15];
	qaws_scalar uk[9] = {0, 0, 0, 0, (qaws_scalar)0.3, 1, 1, 1, 1};
	qaws_scalar vk[6] = {0, 0, 0, 1, 1, 1};
	qaws_surface* srf = NULL;
	qaws_surface* off = NULL;
	qaws_surface_nurbs_form form;
	unsigned int i, j;

	printf("test_surface_nurbs_form\n");
	for (i = 0; i < 5; i++)
		for (j = 0; j < 3; j++)
		{
			grid[i * 3 + j].x = (qaws_scalar)i;
			grid[i * 3 + j].y = (qaws_scalar)j;
			grid[i * 3 + j].z = (qaws_scalar)((i * 7 + j * 3) % 5) * (qaws_scalar)0.25;
			weights[i * 3 + j] = (qaws_scalar)(1 + (i + 2 * j) % 3) * (qaws_scalar)0.5;
		}

	{ /* NURBS: its own data back, exactly */
		qaws_surface_nurbs_desc nd;
		memset(&nd, 0, sizeof nd);
		nd.u_degree = 3, nd.v_degree = 2;
		nd.control_points = grid, nd.u_point_count = 5, nd.v_point_count = 3;
		nd.weights = weights;
		nd.u_knots = uk, nd.u_knot_count = 9, nd.v_knots = vk, nd.v_knot_count = 6;
		TEST_ASSERT_STATUS(qaws_surface_create_nurbs(&srf, &nd));
		if (srf)
		{
			qaws_vec3 cp[15];
			qaws_scalar w[15], u9[9], v6[6];
			memset(&form, 0, sizeof form);
			form.control_points = cp, form.weights = w, form.u_knots = u9, form.v_knots = v6;
			TEST_ASSERT_STATUS(qaws_surface_get_nurbs_form(&form, srf));
			TEST_ASSERT(memcmp(cp, grid, sizeof cp) == 0 && memcmp(w, weights, sizeof w) == 0
				&& memcmp(u9, uk, sizeof u9) == 0 && memcmp(v6, vk, sizeof v6) == 0, "nurbs form: NURBS data unchanged");
			nurbs_form_round_trip(srf, "NURBS");

			/* an offset has no exact NURBS form */
			{
				qaws_surface_offset_desc od;
				od.base = srf, od.distance = (qaws_scalar)0.1;
				TEST_ASSERT_STATUS(qaws_surface_create_offset(&off, &od));
				memset(&form, 0, sizeof form);
				TEST_ASSERT(off && qaws_surface_get_nurbs_form(&form, off) == QAWS_STATUS_UNSUPPORTED_OPERATION,
					"nurbs form: offset unsupported");
				qaws_surface_destroy(off);
			}
			TEST_ASSERT(qaws_surface_get_nurbs_form(NULL, srf) == QAWS_STATUS_INVALID_ARGUMENT, "nurbs form: NULL form");
			qaws_surface_destroy(srf);
			srf = NULL;
		}
	}
	{
		qaws_surface_bspline_desc bd;
		memset(&bd, 0, sizeof bd);
		bd.u_degree = 2, bd.v_degree = 2;
		bd.control_points = grid, bd.u_point_count = 5, bd.v_point_count = 3;
		TEST_ASSERT_STATUS(qaws_surface_create_bspline(&srf, &bd));
		if (srf) nurbs_form_round_trip(srf, "B-spline");
		qaws_surface_destroy(srf);
		srf = NULL;
	}
	{
		qaws_surface_bezier_desc zd;
		memset(&zd, 0, sizeof zd);
		zd.u_degree = 4, zd.v_degree = 2;
		zd.control_points = grid, zd.u_point_count = 5, zd.v_point_count = 3;
		TEST_ASSERT_STATUS(qaws_surface_create_bezier(&srf, &zd));
		if (srf) nurbs_form_round_trip(srf, "Bezier");
		qaws_surface_destroy(srf);
		srf = NULL;
	}
	{
		qaws_surface_bilinear_desc ld;
		ld.p00 = grid[0], ld.p10 = grid[4], ld.p01 = grid[1], ld.p11 = grid[13];
		TEST_ASSERT_STATUS(qaws_surface_create_bilinear(&srf, &ld));
		if (srf) nurbs_form_round_trip(srf, "bilinear");
		qaws_surface_destroy(srf);
		srf = NULL;
	}
	{
		qaws_surface_biquadratic_desc qd;
		for (i = 0; i < 9; i++)
			qd.control_points[i] = grid[i + 3];
		TEST_ASSERT_STATUS(qaws_surface_create_biquadratic(&srf, &qd));
		if (srf) nurbs_form_round_trip(srf, "biquadratic");
		qaws_surface_destroy(srf);
		srf = NULL;
	}
}

static qaws_curve* bezier3(unsigned int degree, qaws_scalar const* pts)
{
	qaws_bezier_desc d;
	qaws_curve* c = NULL;
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_3D, d.degree = degree, d.control_points = pts, d.control_point_count = degree + 1;
	qaws_curve_create_bezier(&c, &d);
	return c;
}

/* the largest distance between two surfaces on a 17 x 17 grid of [0, 1]^2 */
static double surface_gap(qaws_surface const* a, qaws_surface const* b)
{
	double worst = 0;
	unsigned int i, j;
	for (i = 0; i <= 16; i++)
		for (j = 0; j <= 16; j++)
		{
			qaws_surface_eval_result ra, rb;
			memset(&ra, 0, sizeof ra);
			memset(&rb, 0, sizeof rb);
			qaws_surface_evaluate(&ra, a, (qaws_scalar)i / 16, (qaws_scalar)j / 16, QAWS_SURFACE_EVAL_POSITION);
			qaws_surface_evaluate(&rb, b, (qaws_scalar)i / 16, (qaws_scalar)j / 16, QAWS_SURFACE_EVAL_POSITION);
			worst = fmax(worst, fabs((double)(ra.position.x - rb.position.x)));
			worst = fmax(worst, fabs((double)(ra.position.y - rb.position.y)));
			worst = fmax(worst, fabs((double)(ra.position.z - rb.position.z)));
		}
	return worst;
}

static void test_coons_gordon_nurbs_form(void)
{
	qaws_surface* srf = NULL;
	qaws_surface* fit = NULL;
	printf("test_coons_gordon_nurbs_form\n");
	{ /* four segments */
		qaws_scalar c0p[6] = {0, 0, 0, 1, 0, 0}, c1p[6] = {0, 1, 1, 1, 1, 0}, d0p[6] = {0, 0, 0, 0, 1, 1}, d1p[6] = {1, 0, 0, 1, 1, 0};
		qaws_curve *c0 = bezier3(1, c0p), *c1 = bezier3(1, c1p), *d0 = bezier3(1, d0p), *d1 = bezier3(1, d1p);
		qaws_surface_coons_desc cd;
		cd.c0 = c0, cd.c1 = c1, cd.d0 = d0, cd.d1 = d1;
		TEST_ASSERT_STATUS(qaws_surface_create_coons(&srf, &cd));
		if (srf) nurbs_form_round_trip(srf, "Coons of four segments");
		qaws_surface_destroy(srf);
		srf = NULL;
		qaws_curve_destroy(c0), qaws_curve_destroy(c1), qaws_curve_destroy(d0), qaws_curve_destroy(d1);
	}
	{ /* a cubic B-spline with an inner knot, a quadratic and two cubic Beziers: degrees and knots merged */
		qaws_scalar c0p[15] = {0, 0, 0, (qaws_scalar)0.2, (qaws_scalar)-0.1, (qaws_scalar)0.3, (qaws_scalar)0.5, 0, (qaws_scalar)-0.2,
			(qaws_scalar)0.8, (qaws_scalar)0.1, (qaws_scalar)0.1, 1, 0, 0};
		qaws_scalar knots[9] = {0, 0, 0, 0, (qaws_scalar)0.35, 1, 1, 1, 1};
		qaws_scalar c1p[9] = {0, 1, (qaws_scalar)0.5, (qaws_scalar)0.5, (qaws_scalar)1.3, 0, 1, 1, (qaws_scalar)0.2};
		qaws_scalar d0p[12] = {0, 0, 0, (qaws_scalar)-0.2, (qaws_scalar)0.3, (qaws_scalar)0.1, (qaws_scalar)0.1, (qaws_scalar)0.7, (qaws_scalar)0.4, 0, 1, (qaws_scalar)0.5};
		qaws_scalar d1p[12] = {1, 0, 0, (qaws_scalar)1.2, (qaws_scalar)0.4, (qaws_scalar)-0.3, (qaws_scalar)0.9, (qaws_scalar)0.6, (qaws_scalar)0.3, 1, 1, (qaws_scalar)0.2};
		qaws_bspline_desc bd;
		qaws_curve *c0 = NULL, *c1 = bezier3(2, c1p), *d0 = bezier3(3, d0p), *d1 = bezier3(3, d1p);
		qaws_surface_coons_desc cd;
		memset(&bd, 0, sizeof bd);
		bd.dimension = QAWS_DIMENSION_3D, bd.degree = 3, bd.control_points = c0p, bd.control_point_count = 5, bd.knots = knots, bd.knot_count = 9;
		TEST_ASSERT_STATUS(qaws_curve_create_bspline(&c0, &bd));
		cd.c0 = c0, cd.c1 = c1, cd.d0 = d0, cd.d1 = d1;
		TEST_ASSERT_STATUS(qaws_surface_create_coons(&srf, &cd));
		if (srf)
		{
			nurbs_form_round_trip(srf, "Coons of a B-spline and Beziers");
			TEST_ASSERT_STATUS(qaws_surface_approximate_nurbs(&fit, srf, (qaws_scalar)1e-3));
			TEST_ASSERT(fit && surface_gap(fit, srf) <= TOLERANCE, "approximate: the exact form when there is one");
			qaws_surface_destroy(fit);
			fit = NULL;
		}
		qaws_surface_destroy(srf);
		srf = NULL;
		qaws_curve_destroy(c0), qaws_curve_destroy(c1), qaws_curve_destroy(d0), qaws_curve_destroy(d1);
	}
	{ /* a rational edge: no exact form, approximated within the tolerance */
		qaws_scalar c0p[9] = {0, 0, 0, (qaws_scalar)0.5, (qaws_scalar)-0.5, 0, 1, 0, 0}, w[3] = {1, (qaws_scalar)0.4, 1};
		qaws_scalar knots[6] = {0, 0, 0, 1, 1, 1};
		qaws_scalar c1p[6] = {0, 1, 0, 1, 1, 0}, d0p[6] = {0, 0, 0, 0, 1, 0}, d1p[6] = {1, 0, 0, 1, 1, 0};
		qaws_nurbs_desc nd;
		qaws_curve *c0 = NULL, *c1 = bezier3(1, c1p), *d0 = bezier3(1, d0p), *d1 = bezier3(1, d1p);
		qaws_surface_coons_desc cd;
		qaws_surface_nurbs_form form;
		double gap;
		memset(&nd, 0, sizeof nd);
		nd.dimension = QAWS_DIMENSION_3D, nd.degree = 2, nd.control_points = c0p, nd.control_point_count = 3;
		nd.knots = knots, nd.knot_count = 6, nd.weights = w, nd.weight_count = 3;
		TEST_ASSERT_STATUS(qaws_curve_create_nurbs(&c0, &nd));
		cd.c0 = c0, cd.c1 = c1, cd.d0 = d0, cd.d1 = d1;
		TEST_ASSERT_STATUS(qaws_surface_create_coons(&srf, &cd));
		if (srf)
		{
			memset(&form, 0, sizeof form);
			TEST_ASSERT(qaws_surface_get_nurbs_form(&form, srf) == QAWS_STATUS_UNSUPPORTED_OPERATION, "Coons of a rational edge: no exact form");
			TEST_ASSERT_STATUS(qaws_surface_approximate_nurbs(&fit, srf, (qaws_scalar)1e-3));
			gap = fit ? surface_gap(fit, srf) : 1;
			memset(&form, 0, sizeof form);
			if (fit)
				qaws_surface_get_nurbs_form(&form, fit);
			printf("  Coons of a rational edge, approximated: %u x %u points, within %.3g (tolerance 1e-3)\n", form.u_point_count,
				form.v_point_count, gap);
			TEST_ASSERT(gap <= 1e-3, "approximate: within the tolerance");
			TEST_ASSERT(qaws_surface_approximate_nurbs(&fit, srf, 0) == QAWS_STATUS_INVALID_ARGUMENT, "approximate: tolerance 0 refused");
			qaws_surface_destroy(fit);
			fit = NULL;
		}
		qaws_surface_destroy(srf);
		srf = NULL;
		qaws_curve_destroy(c0), qaws_curve_destroy(c1), qaws_curve_destroy(d0), qaws_curve_destroy(d1);
	}
	{ /* Gordon: three u-curves (quadratics) at v 0, 0.4, 1, three v-curves (segments) at u 0, 0.5, 1, on
	     (u, v, u (1 - u) v) */
		qaws_scalar vp[3] = {0, (qaws_scalar)0.4, 1}, up[3] = {0, (qaws_scalar)0.5, 1};
		qaws_curve* uc[3];
		qaws_curve* vc[3];
		qaws_surface_gordon_desc gd;
		unsigned int i;
		for (i = 0; i < 3; i++)
		{
			qaws_scalar v = vp[i], u = up[i];
			qaws_scalar q[9] = {0, v, 0, (qaws_scalar)0.5, v, v / 2, 1, v, 0};
			qaws_scalar l[6] = {u, 0, 0, u, 1, u * (1 - u)};
			uc[i] = bezier3(2, q);
			vc[i] = bezier3(1, l);
		}
		gd.u_curves = (qaws_curve const* const*)uc, gd.u_curve_count = 3, gd.v_params = vp;
		gd.v_curves = (qaws_curve const* const*)vc, gd.v_curve_count = 3, gd.u_params = up;
		TEST_ASSERT_STATUS(qaws_surface_create_gordon(&srf, &gd));
		if (srf) nurbs_form_round_trip(srf, "Gordon of quadratics and segments");
		qaws_surface_destroy(srf);
		srf = NULL;
		for (i = 0; i < 3; i++) qaws_curve_destroy(uc[i]), qaws_curve_destroy(vc[i]);
	}
}

int test_17_inspection_main(void)
{
	g_pass = 0; g_fail = 0;

	test_inspect();
	test_closest_point();
	test_span_continuity();
	test_family_inspection();
	test_frenet_frame();
	test_geometric_helpers();
	test_inflection_points();
	test_extrema();
	test_curvature_comb();
	test_winding_number();
	test_bounds_exact();
	test_surface_nurbs_form();
	test_curve_nurbs_form();
	test_coons_gordon_nurbs_form();

	printf("17_inspection: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail > 0 ? 1 : 0;
}
