#include "test_common.h"

static void test_surface_bezier(void)
{
	/* Bilinear Bezier patch: 4 corner points, degree (1,1).
	   S(u,v) = (1-u)(1-v)*P00 + u*(1-v)*P10 + (1-u)*v*P01 + u*v*P11
	   Corners: (0,0,0), (2,0,0), (0,3,0), (2,3,1) */
	qaws_surface* surf = NULL;
	qaws_surface_bezier_desc desc;
	qaws_surface_eval_result r;
	qaws_status s;
	qaws_vec3 cp[4];
	qaws_range ur, vr;

	printf("test_surface_bezier\n");

	cp[0].x = 0; cp[0].y = 0; cp[0].z = 0;  /* P[0][0] */
	cp[1].x = 0; cp[1].y = 3; cp[1].z = 0;  /* P[0][1] */
	cp[2].x = 2; cp[2].y = 0; cp[2].z = 0;  /* P[1][0] */
	cp[3].x = 2; cp[3].y = 3; cp[3].z = 1;  /* P[1][1] */

	desc.u_degree = 1;
	desc.v_degree = 1;
	desc.control_points = cp;
	desc.u_point_count = 2;
	desc.v_point_count = 2;

	s = qaws_surface_create_bezier(&surf, &desc);
	TEST_ASSERT(s == QAWS_STATUS_OK, "bezier surface create");
	TEST_ASSERT(surf != NULL, "bezier surface not null");
	TEST_ASSERT(qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_BEZIER, "bezier kind");
	TEST_ASSERT(qaws_surface_get_u_degree(surf) == 1, "bezier u degree");
	TEST_ASSERT(qaws_surface_get_v_degree(surf) == 1, "bezier v degree");
	TEST_ASSERT(qaws_surface_is_rational(surf) == 0, "bezier not rational");

	ur = qaws_surface_get_u_range(surf);
	vr = qaws_surface_get_v_range(surf);
	TEST_ASSERT(ur.min_value == 0 && ur.max_value == 1, "bezier u range");
	TEST_ASSERT(vr.min_value == 0 && vr.max_value == 1, "bezier v range");

	/* Evaluate at corner (0,0) -> P00 = (0,0,0) */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 0, 0, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "bezier eval (0,0)");
	TEST_ASSERT(fabs(r.position.x) < 0.01f && fabs(r.position.y) < 0.01f
		&& fabs(r.position.z) < 0.01f, "bezier pos (0,0) = origin");

	/* Evaluate at corner (1,1) -> P11 = (2,3,1) */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 1, 1, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "bezier eval (1,1)");
	TEST_ASSERT(fabs(r.position.x - 2) < 0.01f && fabs(r.position.y - 3) < 0.01f
		&& fabs(r.position.z - 1) < 0.01f, "bezier pos (1,1) = (2,3,1)");

	/* Evaluate at center (0.5,0.5) -> average = (1, 1.5, 0.25) */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, (qaws_scalar)0.5,
		(qaws_scalar)0.5, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
	TEST_ASSERT(s == QAWS_STATUS_OK, "bezier eval center");
	TEST_ASSERT(fabs(r.position.x - 1) < 0.01f && fabs(r.position.y - 1.5f) < 0.01f,
		"bezier center position");
	TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_NORMAL, "bezier normal computed");

	/* Sample grid */
	{
		qaws_vec3 pts[25];
		unsigned int count = 0;
		s = qaws_surface_sample(pts, &count, surf, 5, 5, 25);
		TEST_ASSERT(s == QAWS_STATUS_OK, "bezier sample ok");
		TEST_ASSERT(count == 25, "bezier sample count 25");
	}

	qaws_surface_destroy(surf);
}

static void test_surface_bspline(void)
{
	/* Bicubic B-spline surface: 5x5 control points, degree (3,3).
	   Create a simple hill shape. */
	qaws_surface* surf = NULL;
	qaws_surface_bspline_desc desc;
	qaws_surface_eval_result r;
	qaws_status s;
	qaws_vec3 cp[25]; /* 5x5 */
	unsigned int i, j;

	printf("test_surface_bspline\n");

	for (i = 0; i < 5; i++)
	{
		for (j = 0; j < 5; j++)
		{
			unsigned int idx = i * 5 + j;
			cp[idx].x = (qaws_scalar)i;
			cp[idx].y = (qaws_scalar)j;
			/* Smooth hill: z peaks at center */
			cp[idx].z = (qaws_scalar)(2.0 * exp(-0.5 * ((i - 2.0) * (i - 2.0) + (j - 2.0) * (j - 2.0))));
		}
	}

	memset(&desc, 0, sizeof(desc));
	desc.u_degree = 3;
	desc.v_degree = 3;
	desc.control_points = cp;
	desc.u_point_count = 5;
	desc.v_point_count = 5;
	desc.u_knot_count = 0; /* auto uniform */
	desc.v_knot_count = 0;

	s = qaws_surface_create_bspline(&surf, &desc);
	TEST_ASSERT(s == QAWS_STATUS_OK, "bspline surface create");
	TEST_ASSERT(surf != NULL, "bspline surface not null");
	TEST_ASSERT(qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_BSPLINE, "bspline kind");
	TEST_ASSERT(qaws_surface_get_u_degree(surf) == 3, "bspline u degree 3");
	TEST_ASSERT(qaws_surface_is_rational(surf) == 0, "bspline not rational");

	/* Evaluate position + derivatives at domain center */
	{
		qaws_range ur = qaws_surface_get_u_range(surf);
		qaws_range vr = qaws_surface_get_v_range(surf);
		qaws_scalar um = (ur.min_value + ur.max_value) * (qaws_scalar)0.5;
		qaws_scalar vm = (vr.min_value + vr.max_value) * (qaws_scalar)0.5;

		memset(&r, 0, sizeof(r));
		s = qaws_surface_evaluate(&r, surf, um,
			vm, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU
			| QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_NORMAL);
		TEST_ASSERT(s == QAWS_STATUS_OK, "bspline eval center ok");
		TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_POSITION, "bspline pos valid");
		TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_NORMAL, "bspline normal valid");
		/* Z should be positive at the hill */
		TEST_ASSERT(r.position.z > 0, "bspline z > 0 at hill");
	}

	/* Sample grid */
	{
		qaws_vec3 pts[100];
		unsigned int count = 0;
		s = qaws_surface_sample(pts, &count, surf, 10, 10, 100);
		TEST_ASSERT(s == QAWS_STATUS_OK, "bspline sample ok");
		TEST_ASSERT(count == 100, "bspline sample count 100");
	}

	qaws_surface_destroy(surf);
}

static void test_surface_nurbs(void)
{
	/* NURBS sphere octant: degree (2,2) with 3x3 CPs and weights.
	   This tests rational surface evaluation. */
	qaws_surface* surf = NULL;
	qaws_surface_nurbs_desc desc;
	qaws_surface_eval_result r;
	qaws_status s;
	qaws_scalar w = (qaws_scalar)0.707106781f; /* 1/sqrt(2) */

	/* 3x3 control points for a quarter sphere octant */
	qaws_vec3 cp[9] = {
		{0, 0, 1}, {0, 0, w}, {0, 0, 0},    /* row 0 */
		{0, 0, w}, {0, 0, 0.5f}, {0, w, 0},  /* row 1 */
		{1, 0, 0}, {w, 0, 0}, {0, 1, 0}      /* row 2 */
	};
	qaws_scalar weights[9] = {
		1,  w,  1,
		w,  0.5f, w,
		1,  w,  1
	};

	printf("test_surface_nurbs\n");

	memset(&desc, 0, sizeof(desc));
	desc.u_degree = 2;
	desc.v_degree = 2;
	desc.control_points = cp;
	desc.u_point_count = 3;
	desc.v_point_count = 3;
	desc.weights = weights;
	desc.u_knot_count = 0; /* auto uniform */
	desc.v_knot_count = 0;

	s = qaws_surface_create_nurbs(&surf, &desc);
	TEST_ASSERT(s == QAWS_STATUS_OK, "nurbs surface create");
	TEST_ASSERT(surf != NULL, "nurbs surface not null");
	TEST_ASSERT(qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_NURBS, "nurbs kind");
	TEST_ASSERT(qaws_surface_is_rational(surf) == 1, "nurbs is rational");

	/* Evaluate at domain center */
	{
		qaws_range ur = qaws_surface_get_u_range(surf);
		qaws_range vr = qaws_surface_get_v_range(surf);
		qaws_scalar um = (ur.min_value + ur.max_value) * (qaws_scalar)0.5;
		qaws_scalar vm = (vr.min_value + vr.max_value) * (qaws_scalar)0.5;

		memset(&r, 0, sizeof(r));
		s = qaws_surface_evaluate(&r, surf, um,
			vm, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
		TEST_ASSERT(s == QAWS_STATUS_OK, "nurbs eval center");
		TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_POSITION, "nurbs pos valid");
		TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_NORMAL, "nurbs normal valid");
	}

	/* Evaluate at corners */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 0, 0, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "nurbs eval corner (0,0)");

	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 1, 1, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "nurbs eval corner (1,1)");

	/* Sample grid */
	{
		qaws_vec3 pts[64];
		unsigned int count = 0;
		s = qaws_surface_sample(pts, &count, surf, 8, 8, 64);
		TEST_ASSERT(s == QAWS_STATUS_OK, "nurbs sample ok");
		TEST_ASSERT(count == 64, "nurbs sample count 64");
	}

	qaws_surface_destroy(surf);
}

static void test_surface_error_handling(void)
{
	qaws_surface* surf = NULL;
	qaws_surface_bezier_desc bdesc;
	qaws_surface_bspline_desc sdesc;
	qaws_surface_nurbs_desc ndesc;
	qaws_status s;

	printf("test_surface_error_handling\n");

	/* Null desc */
	s = qaws_surface_create_bezier(&surf, NULL);
	TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT, "bezier null desc");

	/* Null output */
	memset(&bdesc, 0, sizeof(bdesc));
	s = qaws_surface_create_bezier(NULL, &bdesc);
	TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT, "bezier null out");

	/* Bad degree */
	bdesc.u_degree = 0;
	bdesc.v_degree = 1;
	s = qaws_surface_create_bezier(&surf, &bdesc);
	TEST_ASSERT(s == QAWS_STATUS_INVALID_DEGREE, "bezier bad degree");

	/* Bad point count */
	{
		qaws_vec3 cp[4] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0}};
		bdesc.u_degree = 1;
		bdesc.v_degree = 1;
		bdesc.control_points = cp;
		bdesc.u_point_count = 3; /* wrong: should be 2 for degree 1 */
		bdesc.v_point_count = 2;
		s = qaws_surface_create_bezier(&surf, &bdesc);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_CONTROL_POINT_COUNT, "bezier bad cp count");
	}

	/* B-spline null desc */
	s = qaws_surface_create_bspline(&surf, NULL);
	TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT, "bspline null desc");

	/* B-spline too few CPs */
	memset(&sdesc, 0, sizeof(sdesc));
	{
		qaws_vec3 cp2[4] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0}};
		sdesc.u_degree = 3;
		sdesc.v_degree = 3;
		sdesc.control_points = cp2;
		sdesc.u_point_count = 2;
		sdesc.v_point_count = 2;
		s = qaws_surface_create_bspline(&surf, &sdesc);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_CONTROL_POINT_COUNT, "bspline too few CPs");
	}

	/* NURBS null weights */
	memset(&ndesc, 0, sizeof(ndesc));
	{
		qaws_vec3 cp3[4] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0}};
		ndesc.u_degree = 1;
		ndesc.v_degree = 1;
		ndesc.control_points = cp3;
		ndesc.u_point_count = 2;
		ndesc.v_point_count = 2;
		ndesc.weights = NULL;
		s = qaws_surface_create_nurbs(&surf, &ndesc);
		TEST_ASSERT(s == QAWS_STATUS_INVALID_ARGUMENT, "nurbs null weights");
	}

	/* Null surface queries */
	TEST_ASSERT(qaws_surface_get_kind(NULL) == QAWS_SURFACE_KIND_INVALID, "null kind");
	TEST_ASSERT(qaws_surface_get_u_degree(NULL) == 0, "null u_degree");
	TEST_ASSERT(qaws_surface_get_v_degree(NULL) == 0, "null v_degree");
	TEST_ASSERT(qaws_surface_is_rational(NULL) == 0, "null rational");
}

static void test_surface_ruled(void)
{
	/* Ruled surface between two 3D Bezier curves */
	qaws_curve* ca = NULL;
	qaws_curve* cb = NULL;
	qaws_surface* surf = NULL;
	qaws_surface_ruled_desc rdesc;
	qaws_surface_eval_result r;
	qaws_status s;

	printf("test_surface_ruled\n");

	/* Curve A: straight line from (0,0,0) to (4,0,0) */
	{
		qaws_scalar pts_a[] = {0,0,0, 4,0,0};
		qaws_bezier_desc d;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_3D;
		d.degree = 1;
		d.control_points = pts_a;
		d.control_point_count = 2;
		qaws_curve_create_bezier(&ca, &d);
	}

	/* Curve B: arc from (0,0,2) through (2,2,2) to (4,0,2) */
	{
		qaws_scalar pts_b[] = {0,0,2, 1,2,2, 3,2,2, 4,0,2};
		qaws_bezier_desc d;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_3D;
		d.degree = 3;
		d.control_points = pts_b;
		d.control_point_count = 4;
		qaws_curve_create_bezier(&cb, &d);
	}

	rdesc.curve_a = ca;
	rdesc.curve_b = cb;
	s = qaws_surface_create_ruled(&surf, &rdesc);
	TEST_ASSERT(s == QAWS_STATUS_OK, "ruled create ok");
	TEST_ASSERT(qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_RULED, "ruled kind");

	/* At v=0 should be on curve A */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 0, 0, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "ruled eval (0,0)");
	TEST_ASSERT(fabs(r.position.x) < 0.01f && fabs(r.position.z) < 0.01f,
		"ruled v=0 on curve A start");

	/* At v=1 should be on curve B */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 0, 1, QAWS_SURFACE_EVAL_POSITION);
	TEST_ASSERT(s == QAWS_STATUS_OK, "ruled eval (0,1)");
	TEST_ASSERT(fabs(r.position.z - 2) < 0.01f, "ruled v=1 on curve B");

	/* dv should be B-A direction (upward) */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, (qaws_scalar)0.5,
		(qaws_scalar)0.5, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU
		| QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_NORMAL);
	TEST_ASSERT(s == QAWS_STATUS_OK, "ruled eval center");
	TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_NORMAL, "ruled normal valid");
	/* Position z should be ~1 at v=0.5 */
	TEST_ASSERT(fabs(r.position.z - 1) < 0.2f, "ruled midpoint z ~1");

	/* dvv should be 0 (linear in v) */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, (qaws_scalar)0.5,
		(qaws_scalar)0.5, QAWS_SURFACE_EVAL_DVV);
	TEST_ASSERT(s == QAWS_STATUS_OK, "ruled dvv eval");
	TEST_ASSERT(fabs(r.dvv.x) < 0.01f && fabs(r.dvv.y) < 0.01f
		&& fabs(r.dvv.z) < 0.01f, "ruled dvv = 0");

	/* Sample grid */
	{
		qaws_vec3 pts[100];
		unsigned int count = 0;
		s = qaws_surface_sample(pts, &count, surf, 10, 10, 100);
		TEST_ASSERT(s == QAWS_STATUS_OK, "ruled sample ok");
		TEST_ASSERT(count == 100, "ruled sample count 100");
	}

	qaws_surface_destroy(surf);
	qaws_curve_destroy(ca);
	qaws_curve_destroy(cb);
}

static void test_surface_swept(void)
{
	/* Swept surface: circle cross-section swept along a 3D Bezier path */
	qaws_curve* path = NULL;
	qaws_curve* profile = NULL;
	qaws_surface* surf = NULL;
	qaws_surface_swept_desc sdesc;
	qaws_surface_eval_result r;
	qaws_status s;
	unsigned int i;

	printf("test_surface_swept\n");

	/* Path: cubic Bezier curve going from (0,0,0) to (4,0,3) with some curvature */
	{
		qaws_scalar pts[] = {0,0,0, 1,2,1, 3,2,2, 4,0,3};
		qaws_bezier_desc d;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_3D;
		d.degree = 3;
		d.control_points = pts;
		d.control_point_count = 4;
		qaws_curve_create_bezier(&path, &d);
	}

	/* Profile: circle approximation using 2D cubic Bezier */
	{
		qaws_scalar pts[26]; /* 13 points x 2 */
		qaws_bezier_desc d;
		for (i = 0; i < 13; i++)
		{
			double angle = 2.0 * M_PI * (double)i / 12.0;
			pts[i * 2 + 0] = (qaws_scalar)cos(angle);
			pts[i * 2 + 1] = (qaws_scalar)sin(angle);
		}
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D;
		d.degree = 12;
		d.control_points = pts;
		d.control_point_count = 13;
		qaws_curve_create_bezier(&profile, &d);
	}

	memset(&sdesc, 0, sizeof(sdesc));
	sdesc.path = path;
	sdesc.profile = profile;
	sdesc.scale = (qaws_scalar)0.3;

	s = qaws_surface_create_swept(&surf, &sdesc);
	TEST_ASSERT(s == QAWS_STATUS_OK, "swept create ok");
	TEST_ASSERT(qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_SWEPT, "swept kind");

	/* Evaluate at path start, profile center-ish */
	memset(&r, 0, sizeof(r));
	s = qaws_surface_evaluate(&r, surf, 0,
		0, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_NORMAL);
	TEST_ASSERT(s == QAWS_STATUS_OK, "swept eval ok");
	TEST_ASSERT(r.valid_flags & QAWS_SURFACE_EVAL_POSITION, "swept pos valid");

	/* Sample grid */
	{
		qaws_vec3 pts[200];
		unsigned int count = 0;
		s = qaws_surface_sample(pts, &count, surf, 20, 10, 200);
		TEST_ASSERT(s == QAWS_STATUS_OK, "swept sample ok");
		TEST_ASSERT(count == 200, "swept sample count 200");
	}

	qaws_surface_destroy(surf);
	qaws_curve_destroy(path);
	qaws_curve_destroy(profile);
}

/* a bicubic Bezier patch over [x0, x0 + 3] x [0, 3], heights z(i, j) */
static qaws_surface* sbt_patch(double x0, double const* z)
{
	qaws_vec3 cp[16];
	qaws_surface_bezier_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
			cp[4 * i + j].x = (qaws_scalar)(x0 + i), cp[4 * i + j].y = (qaws_scalar)j, cp[4 * i + j].z = (qaws_scalar)z[4 * i + j];
	memset(&d, 0, sizeof d);
	d.u_degree = 3, d.v_degree = 3, d.control_points = cp, d.u_point_count = 4, d.v_point_count = 4;
	qaws_surface_create_bezier(&s, &d);
	return s;
}

static double sbt_len(qaws_vec3 a)
{
	return sqrt((double)a.x * a.x + (double)a.y * a.y + (double)a.z * a.z);
}

/* blend surfaces between two bicubic patches (a's u max edge to b's u min edge): at stations along the edge the blend's
   position, cross derivative and second cross derivative are the patch's own times s^j (the edges' functions are
   cubics, so the fit along is exact); the grid fit reproduces a plane and goes through a grid's points */
static void test_surface_blend_fit(void)
{
	double const tol = sizeof(qaws_scalar) == 4 ? 2e-3 : 1e-8;
	double za[16] = { 0, 0.2, 0.1, 0, 0.3, 0.5, 0.4, 0.2, 0.6, 0.9, 0.8, 0.5, 1.0, 1.2, 1.1, 0.9 };
	double zb[16] = { -1, -0.8, -0.9, -1.2, -0.7, -0.4, -0.5, -0.9, -0.6, -0.2, -0.3, -0.7, -0.6, -0.1, -0.2, -0.6 };
	qaws_surface *a = sbt_patch(0, za), *b = sbt_patch(6, zb), *bl = NULL, *g = NULL;
	qaws_surface_blend_desc d;
	unsigned int k, i, j;
	char msg[200];
	printf("test_surface_blend_fit\n");
	for (k = 0; k <= 2; k++)
	{
		double miss = 0;
		memset(&d, 0, sizeof d);
		d.surface_a = a, d.edge_a = QAWS_SURFACE_EDGE_U_MAX, d.continuity_a = k;
		d.surface_b = b, d.edge_b = QAWS_SURFACE_EDGE_U_MIN, d.continuity_b = k;
		TEST_ASSERT(qaws_surface_blend(&bl, &d) == QAWS_STATUS_OK, "blend surface created");
		if (!bl)
			continue;
		for (i = 0; i <= 10; i++)
		{
			double w = i / 10.0, sa, sb;
			qaws_surface_eval_result e0, e1, fa, fb;
			unsigned int f = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DVV;
			qaws_surface_evaluate(&e0, bl, (qaws_scalar)w, 0, f);
			qaws_surface_evaluate(&e1, bl, (qaws_scalar)w, 1, f);
			qaws_surface_evaluate(&fa, a, 1, (qaws_scalar)w, f);
			qaws_surface_evaluate(&fb, b, 0, (qaws_scalar)w, f);
			miss = fmax(miss, fmax(sbt_len((qaws_vec3){ e0.position.x - fa.position.x, e0.position.y - fa.position.y, e0.position.z - fa.position.z }),
				sbt_len((qaws_vec3){ e1.position.x - fb.position.x, e1.position.y - fb.position.y, e1.position.z - fb.position.z })));
			if (k >= 1)
			{
				sa = sbt_len(e0.dv) / sbt_len(fa.du), sb = sbt_len(e1.dv) / sbt_len(fb.du);
				miss = fmax(miss, sbt_len((qaws_vec3){ (qaws_scalar)(e0.dv.x - sa * fa.du.x), (qaws_scalar)(e0.dv.y - sa * fa.du.y), (qaws_scalar)(e0.dv.z - sa * fa.du.z) }));
				miss = fmax(miss, sbt_len((qaws_vec3){ (qaws_scalar)(e1.dv.x - sb * fb.du.x), (qaws_scalar)(e1.dv.y - sb * fb.du.y), (qaws_scalar)(e1.dv.z - sb * fb.du.z) }));
				if (k >= 2)
				{
					miss = fmax(miss, sbt_len((qaws_vec3){ (qaws_scalar)(e0.dvv.x - sa * sa * fa.duu.x), (qaws_scalar)(e0.dvv.y - sa * sa * fa.duu.y), (qaws_scalar)(e0.dvv.z - sa * sa * fa.duu.z) }) / (1 + sbt_len(e0.dvv)));
					miss = fmax(miss, sbt_len((qaws_vec3){ (qaws_scalar)(e1.dvv.x - sb * sb * fb.duu.x), (qaws_scalar)(e1.dvv.y - sb * sb * fb.duu.y), (qaws_scalar)(e1.dvv.z - sb * sb * fb.duu.z) }) / (1 + sbt_len(e1.dvv)));
				}
			}
		}
		sprintf(msg, "blend surface G%u: v degree %u, miss %.2e", k, qaws_surface_get_v_degree(bl), miss);
		printf("  %s\n", msg);
		TEST_ASSERT(qaws_surface_get_v_degree(bl) == 2 * k + 1 && miss < tol, msg);
		qaws_surface_destroy(bl);
		bl = NULL;
	}
	/* grid fit: a tilted plane on a uniform 7 x 6 grid with 5 x 4 control points is reproduced */
	{
		qaws_vec3 pts[42];
		double miss = 0;
		for (i = 0; i < 7; i++)
			for (j = 0; j < 6; j++)
				pts[6 * i + j].x = (qaws_scalar)i, pts[6 * i + j].y = (qaws_scalar)j, pts[6 * i + j].z = (qaws_scalar)(0.5 * i - 0.25 * j);
		TEST_ASSERT(qaws_surface_fit_grid(&g, pts, 7, 6, 3, 3, 5, 4) == QAWS_STATUS_OK, "grid fit created");
		if (g)
		{
			for (i = 0; i <= 8; i++)
				for (j = 0; j <= 8; j++)
				{
					qaws_surface_eval_result e;
					double u = i / 8.0, v = j / 8.0;
					qaws_surface_evaluate(&e, g, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION);
					miss = fmax(miss, sbt_len((qaws_vec3){ (qaws_scalar)(e.position.x - 6 * u), (qaws_scalar)(e.position.y - 5 * v), (qaws_scalar)(e.position.z - (3 * u - 1.25 * v)) }));
				}
			sprintf(msg, "grid fit of a plane, 5 x 4 control points: miss %.2e", miss);
			printf("  %s\n", msg);
			TEST_ASSERT(miss < tol, msg);
			qaws_surface_destroy(g);
			g = NULL;
		}
		/* a bumpy grid interpolated: through every point at its parameters (uniform rows here: x, y uniform, z by row) */
		for (i = 0; i < 7; i++)
			for (j = 0; j < 6; j++)
				pts[6 * i + j].z = (qaws_scalar)(0.3 * sin(1.3 * i) * cos(0.9 * j));
		TEST_ASSERT(qaws_surface_fit_grid(&g, pts, 7, 6, 3, 3, 0, 0) == QAWS_STATUS_OK, "grid interpolation created");
		if (g)
		{
			qaws_surface_eval_result e;
			qaws_surface_evaluate(&e, g, 0, 0, QAWS_SURFACE_EVAL_POSITION);
			miss = sbt_len((qaws_vec3){ e.position.x - pts[0].x, e.position.y - pts[0].y, e.position.z - pts[0].z });
			qaws_surface_evaluate(&e, g, 1, 1, QAWS_SURFACE_EVAL_POSITION);
			miss = fmax(miss, sbt_len((qaws_vec3){ e.position.x - pts[41].x, e.position.y - pts[41].y, e.position.z - pts[41].z }));
			sprintf(msg, "grid interpolation: %u x %u control points, corners miss %.2e", 7u, 6u, miss);
			printf("  %s\n", msg);
			TEST_ASSERT(miss < tol, msg);
			qaws_surface_destroy(g);
		}
	}
	/* fit loft: five sections of a plane (lines of different lengths, one a cubic) fitted by 3 control points across */
	{
		qaws_curve* sec[5] = { NULL };
		qaws_surface_fit_loft_desc fl;
		qaws_bspline_desc bd;
		double miss = 0;
		for (i = 0; i < 5; i++)
		{
			qaws_vec3 cp[4];
			unsigned int n = i == 2 ? 4 : 2;
			for (j = 0; j < n; j++)
			{
				double x = -0.3 * i + (6 + 0.5 * i) * j / (n - 1.0), y = i + 0.2 * j;
				cp[j].x = (qaws_scalar)x, cp[j].y = (qaws_scalar)y, cp[j].z = (qaws_scalar)(0.5 * x - 0.25 * y);
			}
			memset(&bd, 0, sizeof bd);
			bd.dimension = QAWS_DIMENSION_3D, bd.degree = n - 1, bd.control_points = cp, bd.control_point_count = n, bd.is_uniform = 1;
			TEST_ASSERT_STATUS(qaws_curve_create_bspline(&sec[i], &bd));
		}
		memset(&fl, 0, sizeof fl);
		fl.sections = (qaws_curve const* const*)sec, fl.section_count = 5, fl.samples = 24, fl.v_degree = 2, fl.v_control_count = 3;
		TEST_ASSERT(qaws_surface_fit_loft(&g, &fl) == QAWS_STATUS_OK, "fit loft created");
		if (g)
		{
			qaws_surface_eval_result e;
			for (i = 0; i <= 8; i++)
				for (j = 0; j <= 8; j++)
				{
					qaws_surface_evaluate(&e, g, (qaws_scalar)(i / 8.0), (qaws_scalar)(j / 8.0), QAWS_SURFACE_EVAL_POSITION);
					miss = fmax(miss, fabs((double)e.position.z - (0.5 * e.position.x - 0.25 * e.position.y)));
				}
			qaws_surface_evaluate(&e, g, 0, 0, QAWS_SURFACE_EVAL_POSITION);
			miss = fmax(miss, sbt_len((qaws_vec3){ e.position.x, e.position.y, e.position.z }));
			sprintf(msg, "fit loft of a plane's 5 sections, 3 control points across, degree %u: off the plane %.2e", qaws_surface_get_v_degree(g), miss);
			printf("  %s\n", msg);
			TEST_ASSERT(qaws_surface_get_v_degree(g) == 2 && miss < tol, msg);
			qaws_surface_destroy(g);
			g = NULL;
		}
		fl.section_count = 1;
		TEST_ASSERT(qaws_surface_fit_loft(&g, &fl) == QAWS_STATUS_INVALID_ARGUMENT && !g, "fit loft: one section refused");
		for (i = 0; i < 5; i++)
			qaws_curve_destroy(sec[i]);
	}
	/* patch: a tilted plane's points come back as the plane; a bump's points and a boundary curve within a few
	   thousandths at stiffness 1, flatter at stiffness 100 */
	{
		static qaws_vec3 pts[400];
		qaws_surface_fit_patch_desc pd;
		qaws_curve* rim = NULL;
		qaws_bspline_desc bd;
		qaws_vec3 cp[9];
		double miss = 0, dev[2] = { 0, 0 };
		unsigned int s2;
		for (i = 0; i < 400; i++)
		{
			double x = -1 + 2 * (i % 20 + 0.3 * sin(1.7 * i)) / 19.0, y = -1 + 2 * (i / 20 + 0.3 * cos(2.3 * i)) / 19.0;   /* a jittered 20 x 20 grid */
			pts[i].x = (qaws_scalar)x, pts[i].y = (qaws_scalar)y, pts[i].z = (qaws_scalar)(0.3 * x + 0.2 * y + 1);
		}
		memset(&pd, 0, sizeof pd);
		pd.points = pts, pd.point_count = 400;
		TEST_ASSERT(qaws_surface_fit_patch(&g, &pd) == QAWS_STATUS_OK, "patch created");
		if (g)
		{
			qaws_surface_eval_result e;
			for (i = 0; i <= 10; i++)
				for (j = 0; j <= 10; j++)
				{
					qaws_surface_evaluate(&e, g, (qaws_scalar)(i / 10.0), (qaws_scalar)(j / 10.0), QAWS_SURFACE_EVAL_POSITION);
					miss = fmax(miss, fabs((double)e.position.z - (0.3 * e.position.x + 0.2 * e.position.y + 1)));
				}
			sprintf(msg, "patch of a tilted plane's 400 points: off the plane %.2e", miss);
			printf("  %s\n", msg);
			TEST_ASSERT(miss < tol, msg);
			qaws_surface_destroy(g);
			g = NULL;
		}
		for (i = 0; i < 400; i++)
			pts[i].z = (qaws_scalar)(0.4 * exp(-3 * ((double)pts[i].x * pts[i].x + (double)pts[i].y * pts[i].y)));
		for (i = 0; i < 9; i++)
		{
			double an = 6.283185307179586 * i / 8;
			cp[i].x = (qaws_scalar)(0.9 * cos(an)), cp[i].y = (qaws_scalar)(0.9 * sin(an)), cp[i].z = (qaws_scalar)(0.4 * exp(-3 * 0.81));
		}
		memset(&bd, 0, sizeof bd);
		bd.dimension = QAWS_DIMENSION_3D, bd.degree = 1, bd.control_points = cp, bd.control_point_count = 9, bd.is_uniform = 1;
		TEST_ASSERT_STATUS(qaws_curve_create_bspline(&rim, &bd));
		pd.curves = (qaws_curve const* const*)&rim, pd.curve_count = 1, pd.normal.z = 1, pd.u_spans = pd.v_spans = 12;
		for (s2 = 0; s2 < 2; s2++)
		{
			pd.stiffness = (qaws_scalar)(s2 ? 100 : 1);
			TEST_ASSERT(qaws_surface_fit_patch(&g, &pd) == QAWS_STATUS_OK, "patch of a bump created");
			if (!g)
				continue;
			for (i = 0; i <= 20; i++)
				for (j = 0; j <= 20; j++)
				{
					qaws_surface_eval_result e;
					double x, y;
					qaws_surface_evaluate(&e, g, (qaws_scalar)(i / 20.0), (qaws_scalar)(j / 20.0), QAWS_SURFACE_EVAL_POSITION);
					x = e.position.x, y = e.position.y;
					dev[s2] = fmax(dev[s2], fabs((double)e.position.z - 0.4 * exp(-3 * (x * x + y * y))));
				}
			qaws_surface_destroy(g);
			g = NULL;
		}
		sprintf(msg, "patch of a bump's 400 points and a rim curve, 12 x 12 spans: off the bump %.2e at stiffness 1, %.2e at 100", dev[0], dev[1]);
		printf("  %s\n", msg);
		TEST_ASSERT(dev[0] < 0.01 && dev[1] > 2 * dev[0], msg);
		pd.stiffness = -1;
		TEST_ASSERT(qaws_surface_fit_patch(&g, &pd) == QAWS_STATUS_INVALID_ARGUMENT && !g, "patch: a negative stiffness refused");
		pd.stiffness = 1, pd.point_count = 0, pd.curve_count = 0;
		TEST_ASSERT(qaws_surface_fit_patch(&g, &pd) == QAWS_STATUS_INVALID_ARGUMENT && !g, "patch: no points refused");
		qaws_curve_destroy(rim);
	}
	qaws_surface_destroy(a);
	qaws_surface_destroy(b);
}

/* a silhouette's lines with their length */
typedef struct sil_lines
{
	unsigned int n, points, off[64];
	unsigned char closed[64];
	qaws_surface_silhouette_point* p;
	double length;
} sil_lines;

static qaws_curve* sil_curve(unsigned int degree, qaws_vec2 const* p, qaws_scalar const* w, unsigned int n)
{
	qaws_scalar k[16];
	qaws_nurbs_desc nd;
	qaws_curve* c = NULL;
	unsigned int i;
	for (i = 0; i <= n + degree; i++)
		k[i] = (qaws_scalar)(i <= degree ? 0 : i >= n ? (n - 1) / degree : degree == 1 ? i - 1 : (i - 1) / 2);
	memset(&nd, 0, sizeof nd), nd.dimension = QAWS_DIMENSION_2D, nd.degree = degree, nd.control_points = p, nd.control_point_count = n, nd.knots = k, nd.knot_count = n + degree + 1;
	nd.weights = w, nd.weight_count = n;
	TEST_ASSERT_STATUS(qaws_curve_create_nurbs(&c, &nd));
	return c;
}

/* how much the surface faces the viewer past the angle */
static double sil_facing(qaws_surface const* s, double u, double v, qaws_surface_silhouette_desc const* d)
{
	qaws_surface_eval_result e;
	double w[3], l;
	qaws_surface_evaluate(&e, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
	w[0] = d->perspective ? (double)d->eye.x - e.position.x : -(double)d->direction.x, w[1] = d->perspective ? (double)d->eye.y - e.position.y : -(double)d->direction.y;
	w[2] = d->perspective ? (double)d->eye.z - e.position.z : -(double)d->direction.z, l = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
	return (e.normal.x * w[0] + e.normal.y * w[1] + e.normal.z * w[2]) / l - sin((double)d->angle);
}

static sil_lines sil_take(qaws_surface const* s, qaws_surface_silhouette_desc const* d)
{
	qaws_surface_silhouette* o = NULL;
	sil_lines L;
	unsigned int i, k;
	memset(&L, 0, sizeof L);
	TEST_ASSERT_STATUS(qaws_surface_silhouette_create(&o, s, d));
	qaws_surface_silhouette_get_counts(&L.n, &L.points, o);
	L.p = (qaws_surface_silhouette_point*)malloc(sizeof *L.p * (L.points + 1));
	TEST_ASSERT(L.n < 64, "silhouette: few lines");
	if (L.n < 64)
		qaws_surface_silhouette_get_lines(L.p, L.off, L.closed, o);
	for (i = 0; i < L.n && L.n < 64; i++)
		for (k = L.off[i]; k < L.off[i + 1]; k++)
		{
			unsigned int m = k + 1 < L.off[i + 1] ? k + 1 : L.closed[i] ? L.off[i] : k;
			L.length += sqrt(pow((double)L.p[m].position.x - L.p[k].position.x, 2) + pow((double)L.p[m].position.y - L.p[k].position.y, 2) + pow((double)L.p[m].position.z - L.p[k].position.z, 2));
		}
	qaws_surface_silhouette_destroy(o);
	return L;
}

static void test_surface_silhouette(void)
{
	double const eps = sizeof(qaws_scalar) == 4 ? 2e-5 : 1e-10, pi = 3.14159265358979323846;
	qaws_scalar const half = (qaws_scalar)0.70710678118654752;
	qaws_vec2 const arc[] = { { 0, -2 }, { 2, -2 }, { 2, 0 }, { 2, 2 }, { 0, 2 } }, ring[] = { { 4, 0 }, { 4, 1 }, { 3, 1 }, { 2, 1 }, { 2, 0 }, { 2, -1 }, { 3, -1 }, { 4, -1 }, { 4, 0 } };
	qaws_scalar const weights[] = { 1, half, 1, half, 1, half, 1, half, 1 }, even[] = { 1, 1, 1, 1, 1 };
	qaws_curve *ca = sil_curve(2, arc, weights, 5), *cr = sil_curve(2, ring, weights, 9);
	qaws_surface *ball = NULL, *torus = NULL, *pipe = NULL, *ground = NULL, *roof = NULL, *cut[2] = { NULL, NULL };
	qaws_surface_silhouette_desc d;
	qaws_vec3 g[49];
	sil_lines L;
	double off = 0, seen, err[6] = { 0 };
	unsigned int i, k, ok = 0, wrong = 0, tried = 0;
	char msg[600];
	{
		qaws_surface_revolution_desc rd;
		qaws_surface_extrusion_desc xd;
		memset(&rd, 0, sizeof rd), rd.axis_direction.z = 1, rd.profile = ca;
		TEST_ASSERT_STATUS(qaws_surface_create_revolution(&ball, &rd));
		rd.profile = cr;
		TEST_ASSERT_STATUS(qaws_surface_create_revolution(&torus, &rd));
		memset(&xd, 0, sizeof xd), xd.profile = cr, xd.direction.z = 5;
		TEST_ASSERT_STATUS(qaws_surface_create_extrusion(&pipe, &xd));
	}
	memset(&d, 0, sizeof d);
	/* the ball of radius 2: a great circle aslant, through both poles, round the equator; from a point; at 30 degrees */
	for (k = 0; k < 5; k++)
	{
		qaws_vec3 const dirs[5] = { { 1, 2, -1 }, { 1, 0, 0 }, { 0, 0, -1 }, { 0, 0, 0 }, { 1, 2, -1 } };
		double w[3], h = 0, r, sum = 0;
		memset(&d, 0, sizeof d), d.direction = dirs[k], d.tolerance = (qaws_scalar)1e-4;
		w[0] = -(double)dirs[k].x, w[1] = -(double)dirs[k].y, w[2] = -(double)dirs[k].z;
		if (k == 3)
			d.perspective = 1, d.eye.x = 3, d.eye.y = 1, d.eye.z = 2, w[0] = 3, w[1] = 1, w[2] = 2, h = 4 / sqrt(14.0);
		if (k == 4)
			d.angle = (qaws_scalar)(pi / 6), h = 1;
		r = sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
		L = sil_take(ball, &d), ok += L.n == 1 && L.closed[0];
		for (i = 0; i < L.points; i++)
		{
			double t = (L.p[i].position.x * w[0] + L.p[i].position.y * w[1] + L.p[i].position.z * w[2]) / r;
			sum = fmax(sum, fabs((k == 4 ? fabs(t) : t) - h));
		}
		off = fmax(off, sum), err[0] = fmax(err[0], fabs(L.length - 2 * pi * sqrt(4 - h * h))), free(L.p);
	}
	/* the torus (radii 3 and 1) aslant: two closed lines, on both its normal is square to the view */
	memset(&d, 0, sizeof d), d.direction.x = 1, d.direction.y = (qaws_scalar)0.5, d.direction.z = -2, L = sil_take(torus, &d), ok += L.n == 2 && L.closed[0] && L.closed[1];
	for (i = 0; i < L.points; i++)
	{
		double x = (double)L.p[i].position.x, y = (double)L.p[i].position.y, z = (double)L.p[i].position.z, h = hypot(x, y);
		off = fmax(off, fabs((x * (1 - 3 / h) + 0.5 * y * (1 - 3 / h) - 2 * z) / sqrt(5.25))), off = fmax(off, fabs(hypot(h - 3, z) - 1));
	}
	free(L.p);
	/* a straight tube: two lines its length; along itself all of it edge-on: none */
	memset(&d, 0, sizeof d), d.direction.x = 1, d.direction.y = (qaws_scalar)0.25, d.direction.z = (qaws_scalar)0.5, L = sil_take(pipe, &d), ok += L.n == 2 && !L.closed[0] && !L.closed[1], err[1] = fabs(L.length - 10), free(L.p);
	d.direction.x = d.direction.y = 0, d.direction.z = 1, L = sil_take(pipe, &d), ok += L.n == 0, free(L.p);
	/* a bumpy ground seen low: between any two parameters the lines are crossed an odd number of times where one side
	   faces the viewer and the other not */
	for (i = 0; i < 49; i++)
		g[i].x = (qaws_scalar)(i / 7), g[i].y = (qaws_scalar)(i % 7), g[i].z = (qaws_scalar)(1.4 * sin(2.1 * (i / 7) + 1.3 * (i % 7)) + 0.8 * cos(3.7 * (i % 7) - (double)(i / 7)));
	{
		qaws_surface_bspline_desc bd;
		qaws_vec3 const rp[6] = { { -1, 0, 0 }, { -1, 2, 0 }, { 0, 0, 1 }, { 0, 2, 1 }, { 1, 0, 0 }, { 1, 2, 0 } };
		memset(&bd, 0, sizeof bd), bd.u_degree = bd.v_degree = 3, bd.control_points = g, bd.u_point_count = bd.v_point_count = 7;
		TEST_ASSERT_STATUS(qaws_surface_create_bspline(&ground, &bd));
		memset(&bd, 0, sizeof bd), bd.u_degree = bd.v_degree = 1, bd.control_points = rp, bd.u_point_count = 3, bd.v_point_count = 2;
		TEST_ASSERT_STATUS(qaws_surface_create_bspline(&roof, &bd));
	}
	memset(&d, 0, sizeof d), d.perspective = 1, d.eye.x = -8, d.eye.y = -5, d.eye.z = 3, d.tolerance = (qaws_scalar)1e-5, L = sil_take(ground, &d);
	{
		qaws_range ru = qaws_surface_get_u_range(ground), rv = qaws_surface_get_v_range(ground);
		for (i = 0; i < L.points; i++)
			err[2] = fmax(err[2], fabs(sil_facing(ground, (double)L.p[i].uv.x, (double)L.p[i].uv.y, &d)));
		for (i = 0; i < 4000; i++)
		{
			double a[2], b[2], fa, fb;
			unsigned int j, m, cross = 0;
			for (k = 0; k < 2; k++)
			{
				qaws_range r = k ? rv : ru;
				a[k] = r.min_value + (r.max_value - r.min_value) * fmod(0.5 + (i + 1) * (k ? 0.7548776662466927 : 0.5698402909980532), 1.0);
				b[k] = r.min_value + (r.max_value - r.min_value) * fmod(0.5 + (i + 9) * (k ? 0.8191725133961645 : 0.6710436067037893), 1.0);
			}
			fa = sil_facing(ground, a[0], a[1], &d), fb = sil_facing(ground, b[0], b[1], &d);
			if (fabs(fa) < 1e-3 || fabs(fb) < 1e-3)
				continue;
			for (j = 0; j < L.n; j++)
				for (k = L.off[j]; k < L.off[j + 1]; k++)
				{
					qaws_vec2 p = L.p[k].uv, q;
					double s0, s1, t0, t1;
					m = k + 1 < L.off[j + 1] ? k + 1 : L.closed[j] ? L.off[j] : k, q = L.p[m].uv;
					s0 = (b[0] - a[0]) * (p.y - a[1]) - (b[1] - a[1]) * (p.x - a[0]), s1 = (b[0] - a[0]) * (q.y - a[1]) - (b[1] - a[1]) * (q.x - a[0]);
					t0 = ((double)q.x - p.x) * (a[1] - p.y) - ((double)q.y - p.y) * (a[0] - p.x), t1 = ((double)q.x - p.x) * (b[1] - p.y) - ((double)q.y - p.y) * (b[0] - p.x);
					cross += (s0 > 0) != (s1 > 0) && (t0 > 0) != (t1 > 0);
				}
			tried++, wrong += (cross & 1) != (unsigned int)((fa > 0) != (fb > 0));
		}
	}
	seen = L.length, i = L.n, free(L.p);
	/* trimmed to a disc and to all but it: the two's lines add up to the whole's */
	{
		qaws_range r = qaws_surface_get_u_range(ground);
		double mid = 0.5 * ((double)r.min_value + r.max_value), rad = 0.3 * ((double)r.max_value - r.min_value), sum = 0;
		qaws_vec2 c[9], sq[5];
		qaws_curve *disc = NULL, *frame = NULL;
		qaws_trim_loop loops[2];
		qaws_surface_trim_desc td;
		for (k = 0; k < 9; k++)
		{
			static int const cx[] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, cy[] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
			c[k].x = (qaws_scalar)(mid + rad * cx[k]), c[k].y = (qaws_scalar)(mid + rad * cy[k]);
		}
		for (k = 0; k < 5; k++)
			sq[k].x = k == 1 || k == 2 ? r.max_value : r.min_value, sq[k].y = k == 2 || k == 3 ? r.max_value : r.min_value;
		disc = sil_curve(2, c, weights, 9), frame = sil_curve(1, sq, even, 5);
		memset(loops, 0, sizeof loops), memset(&td, 0, sizeof td), td.base = ground, td.loops = loops;
		loops[0].curves = (qaws_curve const* const*)&disc, loops[0].curve_count = 1, loops[0].is_outer = 1, td.loop_count = 1;
		TEST_ASSERT_STATUS(qaws_surface_create_trimmed(&cut[0], &td));
		loops[0].curves = (qaws_curve const* const*)&frame, loops[1].curves = (qaws_curve const* const*)&disc, loops[1].curve_count = 1, td.loop_count = 2;
		TEST_ASSERT_STATUS(qaws_surface_create_trimmed(&cut[1], &td));
		for (k = 0; k < 2; k++)
			L = sil_take(cut[k], &d), sum += L.length, ok += L.n > 0 && L.length < seen, free(L.p);
		err[3] = fabs(sum - seen);
		for (k = 0; k < 2; k++)
			qaws_surface_destroy(cut[k]);
		qaws_curve_destroy(disc), qaws_curve_destroy(frame);
	}
	/* a roof's ridge, on a grid that has no line there */
	memset(&d, 0, sizeof d), d.direction.x = 1, d.direction.z = (qaws_scalar)-0.1, d.grid_samples = 7, L = sil_take(roof, &d), ok += L.n == 1 && !L.closed[0], err[4] = fabs(L.length - 2);
	for (k = 0; k < L.points; k++)
		err[4] = fmax(err[4], fabs((double)L.p[k].position.z - 1));
	free(L.p);
	sprintf(msg, "silhouettes: a ball's and a torus's off by %.1e, lengths %.1e; a tube's %.1e; a ground's %u lines, n . w %.1e, %u of %u pairs wrong, trimmed lengths %.1e; a ridge %.1e; %u of 11",
		off, err[0], err[1], i, err[2], wrong, tried, err[3], err[4], ok);
	printf("  %s\n", msg);
	TEST_ASSERT(off < 10 * eps && err[0] < 2e-2 && err[1] < 1e2 * eps && err[2] < 1e2 * eps && i > 0 && tried > 3000 && wrong == 0 && err[3] < 1e-3 && err[4] < 1e2 * eps && ok == 11, msg);
	{
		qaws_surface_silhouette* o = NULL;
		memset(&d, 0, sizeof d), k = qaws_surface_silhouette_create(&o, ball, &d) == QAWS_STATUS_INVALID_ARGUMENT;
		d.direction.x = 1, d.angle = 2, k += qaws_surface_silhouette_create(&o, ball, &d) == QAWS_STATUS_INVALID_ARGUMENT && !o;
		TEST_ASSERT(k == 2, "silhouette: refusals");
	}
	qaws_surface_destroy(ball), qaws_surface_destroy(torus), qaws_surface_destroy(pipe), qaws_surface_destroy(ground), qaws_surface_destroy(roof);
	qaws_curve_destroy(ca), qaws_curve_destroy(cr);
}

/* the length of the straight line of parameters from a to b, on the surface */
static double div_length(qaws_surface const* s, qaws_surface_divide_point const* a, qaws_surface_divide_point const* b)
{
	qaws_surface_eval_result r, q = { 0 };
	double l = 0;
	int i;
	for (i = 0; i <= 400; i++, q = r)
	{
		double t = i / 400.0;
		qaws_surface_evaluate(&r, s, (qaws_scalar)(a->uv.x + t * (b->uv.x - a->uv.x)), (qaws_scalar)(a->uv.y + t * (b->uv.y - a->uv.y)), QAWS_SURFACE_EVAL_POSITION);
		if (i)
			l += sqrt(pow((double)r.position.x - q.position.x, 2) + pow((double)r.position.y - q.position.y, 2) + pow((double)r.position.z - q.position.z, 2));
	}
	return l;
}

static double div_chord(qaws_surface_divide_point const* a, qaws_surface_divide_point const* b)
{
	return sqrt(pow((double)a->position.x - b->position.x, 2) + pow((double)a->position.y - b->position.y, 2) + pow((double)a->position.z - b->position.z, 2));
}

static void test_surface_divide(void)
{
	double const eps = sizeof(qaws_scalar) == 4 ? 2e-4 : 2e-6;   /* (div_length's own 400 chords are short by 1e-6) */
	qaws_scalar const half = (qaws_scalar)0.70710678118654752;
	qaws_vec2 const ring[] = { { 4, 0 }, { 4, 1 }, { 3, 1 }, { 2, 1 }, { 2, 0 }, { 2, -1 }, { 3, -1 }, { 4, -1 }, { 4, 0 } };
	qaws_scalar const weights[] = { 1, half, 1, half, 1, half, 1, half, 1 };
	qaws_curve* cr = sil_curve(2, ring, weights, 9);
	qaws_surface *torus = NULL, *patch = NULL;
	qaws_surface_revolution_desc rd;
	qaws_surface_bilinear_desc bl;
	qaws_surface_divide_desc d;
	static qaws_surface_divide_point p[4096];
	qaws_range ru, rv;
	qaws_vec2 ref;
	qaws_scalar us[3], vs[4];
	unsigned int nu = 0, nv = 0, i, j, k;
	double worst;
	int ok;
	memset(&rd, 0, sizeof rd), rd.axis_direction.z = 1, rd.profile = cr;
	TEST_ASSERT_STATUS(qaws_surface_create_revolution(&torus, &rd));
	memset(&bl, 0, sizeof bl), bl.p10.x = 4, bl.p01.y = 1, bl.p11.x = 4, bl.p11.y = 3;
	TEST_ASSERT_STATUS(qaws_surface_create_bilinear(&patch, &bl));
	ru = qaws_surface_get_u_range(torus), rv = qaws_surface_get_v_range(torus);
	memset(&d, 0, sizeof d), d.u_count = 8, d.v_count = 5;
	TEST_ASSERT(qaws_surface_divide(NULL, &nu, &nv, torus, &d, 0) == QAWS_STATUS_BUFFER_TOO_SMALL && nu == 9 && nv == 6, "divide: the counts asked for");
	TEST_ASSERT_STATUS(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096));
	for (ok = 1, i = 0; i < nu; i++)
		for (j = 0; j < nv; j++)
		{
			qaws_surface_eval_result r;
			qaws_surface_divide_point const* q = p + i * nv + j;
			qaws_surface_evaluate(&r, torus, q->uv.x, q->uv.y, QAWS_SURFACE_EVAL_POSITION);
			ok &= memcmp(&r.position, &q->position, sizeof r.position) == 0;
			ok &= fabs((double)q->uv.x - (ru.min_value + (double)(ru.max_value - ru.min_value) * i / 8)) < 1e-6
				&& fabs((double)q->uv.y - (rv.min_value + (double)(rv.max_value - rv.min_value) * j / 5)) < 1e-6;
		}
	TEST_ASSERT(ok && p[nu * nv - 1].uv.x == ru.max_value && p[nu * nv - 1].uv.y == rv.max_value, "divide: equal spans of the domain, to its far corner");
	/* by lengths, from a reference inside: along the reference's two curves; by straight distances; column by column */
	ref.x = (qaws_scalar)(ru.min_value + 0.37 * (ru.max_value - ru.min_value)), ref.y = (qaws_scalar)(rv.min_value + 0.41 * (rv.max_value - rv.min_value));
	for (k = 1; k < 5; k += k == 2 ? 2 : 1)
	{
		unsigned int ri = 0, rj = 0, found = 0;
		double least = 1e30, most = 0;
		memset(&d, 0, sizeof d), d.mode = (qaws_surface_divide_mode)k, d.u_length = (qaws_scalar)0.9, d.v_length = (qaws_scalar)0.35, d.reference = &ref;
		TEST_ASSERT_STATUS(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096));
		for (i = 0; i < nu * nv; i++)
			if (p[i].uv.x == ref.x && p[i].uv.y == ref.y)
				ri = i / nv, rj = i % nv, found++;
		TEST_ASSERT(found == 1 && nu > 5 && nv > 5, "divide: the reference is a point of the grid");
		for (worst = 0, i = 0; i + 1 < nu; i++)
		{
			qaws_surface_divide_point const *a = p + i * nv + rj, *b = a + nv;
			worst = fmax(worst, fabs((k == QAWS_SURFACE_DIVIDE_CHORD ? div_chord(a, b) : div_length(torus, a, b)) - 0.9));
		}
		for (i = 0; i < nu; i++)
			for (j = 0; j + 1 < nv; j++)
			{
				qaws_surface_divide_point const *a = p + i * nv + j, *b = a + 1;
				double l = k == QAWS_SURFACE_DIVIDE_CHORD ? div_chord(a, b) : div_length(torus, a, b);
				if (i == ri || k == QAWS_SURFACE_DIVIDE_DISTANCE)
					worst = fmax(worst, fabs(l - 0.35));
				least = fmin(least, l), most = fmax(most, l);
			}
		printf("    divide by %s: %u x %u points, spacings off by %.1e; along v %.3f to %.3f over all columns\n",
			k == 1 ? "lengths" : k == 2 ? "chords" : "distances", nu, nv, worst, least, most);
		TEST_ASSERT(worst < eps, "divide: the spacings asked for");
		TEST_ASSERT(most - least < 2 * eps, "divide: a torus's columns are all the same circle");
	}
	/* a patch whose columns grow longer: by lengths they are cut like the reference's, by distances each on its own */
	for (k = 1; k < 5; k += 3)
	{
		double least = 1e30, most = 0;
		ref.x = ref.y = (qaws_scalar)0.5;
		memset(&d, 0, sizeof d), d.mode = (qaws_surface_divide_mode)k, d.u_length = (qaws_scalar)0.5, d.v_length = (qaws_scalar)0.19, d.reference = &ref;
		TEST_ASSERT_STATUS(qaws_surface_divide(p, &nu, &nv, patch, &d, 4096));
		for (i = 0; i < nu; i++)
			for (j = 0; j + 1 < nv; j++)
				worst = div_length(patch, p + i * nv + j, p + i * nv + j + 1), least = fmin(least, worst), most = fmax(most, worst);
		printf("    a widening patch by %s: %u x %u points, along v %.3f to %.3f\n", k == 1 ? "lengths" : "distances", nu, nv, least, most);
		TEST_ASSERT(k == 1 ? most > 0.25 && least < 0.1 && nv == 11 : most - least < eps && fabs(least - 0.19) < eps && nv == 5, "divide: the spacing off the reference's curves");
	}
	ru = qaws_surface_get_u_range(torus), rv = qaws_surface_get_v_range(torus);
	us[0] = (qaws_scalar)(ru.min_value + 0.3), us[1] = (qaws_scalar)(us[0] + 0.01), us[2] = ru.max_value, vs[0] = rv.min_value, vs[1] = (qaws_scalar)(rv.min_value + 0.3), vs[2] = (qaws_scalar)(vs[1] + 0.02), vs[3] = rv.max_value;
	memset(&d, 0, sizeof d), d.mode = QAWS_SURFACE_DIVIDE_PARAMETERS, d.u_parameters = us, d.v_parameters = vs, d.u_count = 3, d.v_count = 4;
	TEST_ASSERT_STATUS(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096));
	TEST_ASSERT(nu == 3 && nv == 4 && p[1 * 4 + 2].uv.x == us[1] && p[1 * 4 + 2].uv.y == vs[2], "divide: the parameters given");
	vs[2] = vs[1];
	TEST_ASSERT(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096) == QAWS_STATUS_INVALID_ARGUMENT, "divide: parameters not increasing");
	d.mode = QAWS_SURFACE_DIVIDE_LENGTH;
	TEST_ASSERT(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096) == QAWS_STATUS_INVALID_ARGUMENT, "divide: no lengths");
	d.u_length = d.v_length = 1, ref.x = (qaws_scalar)(ru.max_value + 1), d.reference = &ref;
	TEST_ASSERT(qaws_surface_divide(p, &nu, &nv, torus, &d, 4096) == QAWS_STATUS_INVALID_ARGUMENT, "divide: a reference out of the domain");
	TEST_ASSERT(qaws_surface_divide(p, &nu, &nv, NULL, &d, 4096) == QAWS_STATUS_INVALID_ARGUMENT, "divide: no surface");
	qaws_surface_destroy(torus), qaws_surface_destroy(patch), qaws_curve_destroy(cr);
}

int test_22_surfaces_main(void)
{
	g_pass = 0;
	g_fail = 0;

	test_surface_bezier();
	test_surface_bspline();
	test_surface_nurbs();
	test_surface_error_handling();
	test_surface_ruled();
	test_surface_swept();
	test_surface_blend_fit();
	test_surface_silhouette();
	test_surface_divide();

	printf("22_surfaces: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail > 0 ? 1 : 0;
}
