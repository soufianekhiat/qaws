/*
 * Test 185: interpolating splines of a chosen degree
 *
 *   - a polynomial of the spline's degree, its derivatives given at the ends,
 *     comes back exactly (every degree, 2D and 3D, uneven parameters): every
 *     derivative order is continuous and every end condition holds
 *   - natural ends reproduce polynomials of half the degree
 *   - the cubic with natural ends on equal steps is the CUBIC_C2 method's
 *     curve, open and closed
 *   - closed curves: through the points (odd degrees at the joins, even
 *     degrees inside their pieces), continuous across every join
 *   - a high degree on many points stays finite and through its points
 *   - duplicates, two points, invalid input
 *   - surfaces through grids: a tensor polynomial of half the degrees comes
 *     back, closed directions (odd and even degrees) through their points,
 *     invalid input
 *   - qaws_curve_fit_bspline interpolating (as many control points as points)
 *     at degree 13 through 200 points far from the origin: builds, through
 *     its points to the coordinates' rounding
 */

#include "test_common.h"
#include <math.h>

#if QAWS_SCALAR_IS_FLOAT
#define ID_TOL(d) (2e-4 * (double)(d))
#else
#define ID_TOL(d) (1e-11 * (double)(d) * (double)(d))
#endif

/* the r-th derivative of sum a_k t^k */
static double id_poly(double const* a, unsigned int degree, double t, unsigned int r)
{
	double s = 0.0;
	unsigned int k, i;
	for (k = degree + 1; k-- > r;)
	{
		double f = 1.0;
		for (i = 0; i < r; i++)
			f *= (double)(k - i);
		s = s * t + f * a[k];
	}
	return s;
}

static double id_eval(qaws_curve const* c, unsigned int dim, double s, unsigned int axis, unsigned int flags, unsigned int which)
{
	if (dim == 3)
	{
		qaws_eval_result_3d r;
		qaws_vec3 v;
		memset(&r, 0, sizeof r);
		qaws_curve_evaluate_3d(&r, c, (qaws_scalar)s, flags);
		v = which == 0 ? r.position : which == 1 ? r.d1 : which == 2 ? r.d2 : r.d3;
		return axis == 0 ? (double)v.x : axis == 1 ? (double)v.y : (double)v.z;
	}
	else
	{
		qaws_eval_result_2d r;
		qaws_vec2 v;
		memset(&r, 0, sizeof r);
		qaws_curve_evaluate_2d(&r, c, (qaws_scalar)s, flags);
		v = which == 0 ? r.position : which == 1 ? r.d1 : which == 2 ? r.d2 : r.d3;
		return axis == 0 ? (double)v.x : (double)v.y;
	}
}

#define ID_ALL (QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2 | QAWS_EVAL_FLAG_D3)

/* the worst distance, over samples of every piece, between the spline and the polynomial it should be */
static double id_reproduce(unsigned int d, unsigned int dim, unsigned int n, int clamped, qaws_status* out_status)
{
	double a[3][17], t[24], worst = 0.0;
	qaws_scalar ts[24];
	qaws_vec3 p3[24];
	qaws_vec2 p2[24];
	qaws_spline_end_condition sc[16], ec[16];
	qaws_interpolating_degree_desc desc;
	qaws_curve* c = NULL;
	unsigned int pd = clamped ? d : d / 2, i, k, axis, starts = d / 2, ends = (d - 1) - d / 2;
	for (axis = 0; axis < 3; axis++)
		for (k = 0; k <= pd; k++)
			a[axis][k] = sin(1.3 * k + 2.1 * axis + 0.4) / (1.0 + 0.2 * k);
	for (i = 0; i < n; i++)
	{
		t[i] = ((double)i + 0.3 * sin(1.7 * i)) / (double)(n - 1);
		ts[i] = (qaws_scalar)t[i];
		t[i] = (double)ts[i];
		p3[i].x = (qaws_scalar)id_poly(a[0], pd, t[i], 0);
		p3[i].y = (qaws_scalar)id_poly(a[1], pd, t[i], 0);
		p3[i].z = (qaws_scalar)id_poly(a[2], pd, t[i], 0);
		p2[i].x = p3[i].x;
		p2[i].y = p3[i].y;
	}
	for (k = 0; k < starts; k++)
	{
		double h = pow(t[1] - t[0], (double)(k + 1));
		sc[k].order = k + 1;
		sc[k].value.x = (qaws_scalar)(id_poly(a[0], pd, t[0], k + 1) * h);
		sc[k].value.y = (qaws_scalar)(id_poly(a[1], pd, t[0], k + 1) * h);
		sc[k].value.z = (qaws_scalar)(id_poly(a[2], pd, t[0], k + 1) * h);
	}
	for (k = 0; k < ends; k++)
	{
		double h = pow(t[n - 1] - t[n - 2], (double)(k + 1));
		ec[k].order = k + 1;
		ec[k].value.x = (qaws_scalar)(id_poly(a[0], pd, t[n - 1], k + 1) * h);
		ec[k].value.y = (qaws_scalar)(id_poly(a[1], pd, t[n - 1], k + 1) * h);
		ec[k].value.z = (qaws_scalar)(id_poly(a[2], pd, t[n - 1], k + 1) * h);
	}
	memset(&desc, 0, sizeof desc);
	desc.dimension = dim == 3 ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
	desc.points = dim == 3 ? (void const*)p3 : (void const*)p2;
	desc.point_count = n;
	desc.degree = d;
	desc.parameters = ts;
	if (clamped)
	{
		desc.start_conditions = sc;
		desc.start_condition_count = starts;
		desc.end_conditions = ec;
		desc.end_condition_count = ends;
	}
	*out_status = qaws_curve_create_interpolating_degree(&c, &desc);
	if (*out_status != QAWS_STATUS_OK)
		return HUGE_VAL;
	for (i = 0; i + 1 < n; i++)
		for (k = 0; k <= 8; k++)
		{
			double u = k / 8.0, tt = t[i] + u * (t[i + 1] - t[i]);
			for (axis = 0; axis < dim; axis++)
			{
				double e = fabs(id_eval(c, dim, i + u, axis, QAWS_EVAL_FLAG_POSITION, 0) - id_poly(a[axis], pd, tt, 0));
				worst = e > worst ? e : worst;
			}
		}
	qaws_curve_destroy(c);
	return worst;
}

static void test_reproduction(void)
{
	unsigned int d, dim;
	for (dim = 2; dim <= 3; dim++)
		for (d = 1; d <= 16; d++)
		{
			qaws_status st;
			double e = id_reproduce(d, dim, 9, 1, &st);
			char msg[160];
			snprintf(msg, sizeof msg, "degree %u, %uD, clamped: the polynomial comes back (error %.3g)", d, dim, e);
			TEST_ASSERT(st == QAWS_STATUS_OK && e <= ID_TOL(d), msg);
			e = id_reproduce(d, dim, 12, 0, &st);
			snprintf(msg, sizeof msg, "degree %u, %uD, natural: half the degree comes back (error %.3g)", d, dim, e);
			TEST_ASSERT(st == QAWS_STATUS_OK && e <= ID_TOL(d), msg);
		}
}

static qaws_vec2 const id_ring[7] = { { 0, 0 }, { 2, 1 }, { 4, 0.5f }, { 5, 3 }, { 3, 4.5f }, { 0.5f, 3.5f }, { -1, 1.5f } };

static void test_cubic_c2(void)
{
	int closed;
	for (closed = 0; closed <= 1; closed++)
	{
		qaws_interpolating_spline_desc o;
		qaws_interpolating_degree_desc n;
		qaws_curve *a = NULL, *b = NULL;
		double worst = 0.0;
		unsigned int i, axis, segments = closed ? 7 : 6;
		memset(&o, 0, sizeof o);
		o.points = id_ring;
		o.point_count = 7;
		o.method = QAWS_INTERPOLATING_CUBIC_C2;
		o.closed = closed;
		memset(&n, 0, sizeof n);
		n.dimension = QAWS_DIMENSION_2D;
		n.points = id_ring;
		n.point_count = 7;
		n.degree = 3;
		n.parameterization = QAWS_PARAMETERIZATION_UNIFORM;
		n.closed = closed;
		TEST_ASSERT(qaws_curve_create_interpolating_spline(&a, &o) == QAWS_STATUS_OK, "CUBIC_C2 builds");
		TEST_ASSERT(qaws_curve_create_interpolating_degree(&b, &n) == QAWS_STATUS_OK, "degree 3 on equal steps builds");
		if (!a || !b)
		{
			qaws_curve_destroy(a);
			qaws_curve_destroy(b);
			continue;
		}
		for (i = 0; i <= 10 * segments; i++)
			for (axis = 0; axis < 2; axis++)
			{
				double e = fabs(id_eval(a, 2, i / 10.0, axis, QAWS_EVAL_FLAG_POSITION, 0) - id_eval(b, 2, i / 10.0, axis, QAWS_EVAL_FLAG_POSITION, 0));
				worst = e > worst ? e : worst;
			}
		TEST_ASSERT(worst <= ID_TOL(30), closed ? "closed: the CUBIC_C2 curve" : "open: the CUBIC_C2 curve");
		qaws_curve_destroy(a);
		qaws_curve_destroy(b);
	}
}

/* the jump of the position and derivatives 1 to 3 across composite parameter s, relative to their size; hl and hr
   the pieces' lengths on either side (a derivative along the parameters is the composite's over the length to its order) */
static double id_jump(qaws_curve const* c, double s, unsigned int which, double hl, double hr)
{
	double big = 1.0, e = 0.0, delta = sizeof(qaws_scalar) == sizeof(double) ? 1e-7 : 1e-3;
	unsigned int axis;
	for (axis = 0; axis < 2; axis++)
	{
		double l = id_eval(c, 2, s - delta, axis, ID_ALL, which), r = id_eval(c, 2, s + delta, axis, ID_ALL, which);
		double ll = id_eval(c, 2, s - 2 * delta, axis, ID_ALL, which), rr = id_eval(c, 2, s + 2 * delta, axis, ID_ALL, which);
		/* the one-sided limits by linear extrapolation */
		double jl = (2 * l - ll) / pow(hl, (double)which), jr = (2 * r - rr) / pow(hr, (double)which);
		big = fmax(big, fabs(jl));
		e = fmax(e, fabs(jl - jr));
	}
	return e / big;
}

/* the length of closed piece i over the 7 points: a gap, or for an even degree the halves of the gaps around point i */
static double id_piece(qaws_scalar const* params, int given, unsigned int d, unsigned int i)
{
	double gap = given ? (double)params[i + 1] - (double)params[i] : 1.0;
	double before = given ? (double)params[i ? i : 7] - (double)params[i ? i - 1 : 6] : 1.0;
	return d % 2 ? gap : (before + gap) / 2.0;
}

static void test_closed(void)
{
	unsigned int d;
	qaws_scalar params[8] = { 0, 1, 1.5f, 3, 3.5f, 5, 5.25f, 7 };
	for (d = 1; d <= 9; d++)
	{
		int given;
		for (given = 0; given <= 1; given++)
		{
			qaws_interpolating_degree_desc n;
			qaws_curve* c = NULL;
			qaws_status st;
			double off = 0.0, jump = 0.0;
			unsigned int i, axis, w;
			char msg[160];
			memset(&n, 0, sizeof n);
			n.dimension = QAWS_DIMENSION_2D;
			n.points = id_ring;
			n.point_count = 7;
			n.degree = d;
			n.parameters = given ? params : NULL;
			n.parameterization = QAWS_PARAMETERIZATION_UNIFORM;
			n.closed = 1;
			st = qaws_curve_create_interpolating_degree(&c, &n);
			snprintf(msg, sizeof msg, "closed degree %u, %s parameters: builds", d, given ? "given" : "equal");
			TEST_ASSERT(st == QAWS_STATUS_OK, msg);
			if (st != QAWS_STATUS_OK)
				continue;
			for (i = 0; i < 7; i++)
			{
				/* even degrees: point i inside piece i, at its share of the half gaps around it */
				double s = i;
				if (d % 2 == 0)
				{
					double before = given ? (double)params[i ? i : 7] - (double)params[i ? i - 1 : 6] : 1.0;
					double after = given ? (double)params[i + 1] - (double)params[i] : 1.0;
					s += before / (before + after);
				}
				for (axis = 0; axis < 2; axis++)
				{
					double p = axis ? (double)id_ring[i].y : (double)id_ring[i].x;
					off = fmax(off, fabs(id_eval(c, 2, s, axis, QAWS_EVAL_FLAG_POSITION, 0) - p));
				}
				if (i)
				{
					double hl = id_piece(params, given, d, i - 1), hr = id_piece(params, given, d, i);
					for (w = 0; w < 4 && w < d; w++)
						jump = fmax(jump, id_jump(c, i, w, hl, hr));
				}
			}
			snprintf(msg, sizeof msg, "closed degree %u, %s parameters: through the points (%.3g)", d, given ? "given" : "equal", off);
			TEST_ASSERT(off <= ID_TOL(d) * 10, msg);
			snprintf(msg, sizeof msg, "closed degree %u, %s parameters: continuous at the joins (%.3g)", d, given ? "given" : "equal", jump);
			TEST_ASSERT(jump <= (sizeof(qaws_scalar) == sizeof(double) ? 1e-5 : 2e-2), msg);
			qaws_curve_destroy(c);
		}
	}
}

static void test_high_degree(void)
{
	qaws_vec2 p[40];
	qaws_interpolating_degree_desc n;
	qaws_curve* c = NULL;
	unsigned int i;
	double off = 0.0;
	for (i = 0; i < 40; i++)
	{
		p[i].x = (qaws_scalar)(i / 39.0 * 3.0);
		p[i].y = (qaws_scalar)sin(i / 39.0 * 6.0 * 3.14159265358979);
	}
	memset(&n, 0, sizeof n);
	n.dimension = QAWS_DIMENSION_2D;
	n.points = p;
	n.point_count = 40;
	n.degree = 15;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_OK, "degree 15 on 40 points builds");
	if (!c)
		return;
	for (i = 0; i < 40; i++)
	{
		off = fmax(off, fabs(id_eval(c, 2, i, 0, QAWS_EVAL_FLAG_POSITION, 0) - (double)p[i].x));
		off = fmax(off, fabs(id_eval(c, 2, i, 1, QAWS_EVAL_FLAG_POSITION, 0) - (double)p[i].y));
	}
	TEST_ASSERT(off <= ID_TOL(15), "degree 15 on 40 points: through its points");
	TEST_ASSERT(qaws_curve_get_span_count(c) >= 39, "degree 15 on 40 points: a piece per gap");
	qaws_curve_destroy(c);
}

static void test_edge_cases(void)
{
	qaws_vec2 dup[5] = { { 0, 0 }, { 0, 0 }, { 1, 1 }, { 2, 0 }, { 2, 0 } };
	qaws_vec2 bad[3] = { { 0, 0 }, { 1, 1 }, { 2, 0 } };
	qaws_scalar up[3] = { 0, 1, 2 }, down[3] = { 0, 2, 1 };
	qaws_spline_end_condition e[3];
	qaws_interpolating_degree_desc n;
	qaws_curve* c = NULL;
	memset(e, 0, sizeof e);
	memset(&n, 0, sizeof n);
	n.dimension = QAWS_DIMENSION_2D;
	n.points = dup;
	n.point_count = 5;
	n.degree = 3;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_OK && qaws_curve_get_span_count(c) == 2,
		"duplicates are dropped: 3 points, 2 pieces");
	qaws_curve_destroy(c);
	c = NULL;
	n.point_count = 2;
	n.points = bad;
	n.degree = 6;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_OK, "two natural points build");
	if (c)
	{
		double mid = id_eval(c, 2, 0.5, 1, QAWS_EVAL_FLAG_POSITION, 0);
		TEST_ASSERT(fabs(mid - 0.5) <= 1e-6, "two natural points: the straight segment");
		qaws_curve_destroy(c);
		c = NULL;
	}
	n.point_count = 1;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_DEGENERATE_CURVE, "one point is degenerate");
	n.point_count = 3;
	n.degree = 0;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_DEGREE, "degree 0 is refused");
	n.degree = 17;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_DEGREE, "degree 17 is refused");
	n.degree = 3;
	n.dimension = (qaws_dimension)5;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_DIMENSION, "an unknown dimension is refused");
	n.dimension = QAWS_DIMENSION_2D;
	n.parameters = down;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "decreasing parameters are refused");
	n.parameters = up;
	e[0].order = 1;
	e[1].order = 1;
	n.start_conditions = e;
	n.start_condition_count = 1;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "one condition for a cubic is refused");
	n.start_condition_count = 2;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "a repeated order is refused");
	e[1].order = 3;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "an order of the degree is refused");
	e[1].order = 2;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_OK, "orders 1 and 2 at the start build");
	qaws_curve_destroy(c);
	c = NULL;
	n.closed = 1;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "conditions on a closed curve are refused");
	n.closed = 0;
	n.start_condition_count = 0;
	n.parameters = NULL;
	bad[1].x = (qaws_scalar)NAN;
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, &n) == QAWS_STATUS_INVALID_ARGUMENT, "a NaN point is refused");
	TEST_ASSERT(qaws_curve_create_interpolating_degree(NULL, &n) == QAWS_STATUS_INVALID_ARGUMENT, "no output is refused");
	TEST_ASSERT(qaws_curve_create_interpolating_degree(&c, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "no desc is refused");
}


/* sum over k, l of a[k][l] u^k v^l */
static double id_poly2(double (*a)[9], unsigned int ku, unsigned int kv, double u, double v)
{
	double s = 0.0;
	unsigned int k, l;
	for (k = 0; k <= ku; k++)
		for (l = 0; l <= kv; l++)
			s += a[k][l] * pow(u, (double)k) * pow(v, (double)l);
	return s;
}

static void test_grid(void)
{
	static unsigned int const degrees[6][2] = { { 1, 1 }, { 3, 3 }, { 5, 2 }, { 4, 7 }, { 2, 2 }, { 9, 6 } };
	qaws_vec3 p[11 * 9];
	qaws_scalar tu[12], tv[10];
	double a[3][9][9];
	unsigned int c, i, j, k, l, axis, nu = 11, nv = 9;
	for (axis = 0; axis < 3; axis++)
		for (k = 0; k < 9; k++)
			for (l = 0; l < 9; l++)
				a[axis][k][l] = sin(0.7 * k + 1.1 * l + 2.3 * axis) / (1.0 + k + l);
	for (c = 0; c < 6; c++)
	{
		unsigned int du = degrees[c][0], dv = degrees[c][1];
		qaws_interpolating_grid_desc g;
		qaws_surface* s = NULL;
		double worst = 0.0;
		char msg[160];
		for (i = 0; i < nu; i++)
			tu[i] = (qaws_scalar)(((double)i + 0.3 * sin(1.9 * i) * (i && i + 1 < nu)) / (nu - 1));
		for (j = 0; j < nv; j++)
			tv[j] = (qaws_scalar)(((double)j + 0.25 * sin(2.3 * j) * (j && j + 1 < nv)) / (nv - 1));
		for (i = 0; i < nu; i++)
			for (j = 0; j < nv; j++)
			{
				p[i * nv + j].x = (qaws_scalar)id_poly2(a[0], du / 2, dv / 2, (double)tu[i], (double)tv[j]);
				p[i * nv + j].y = (qaws_scalar)id_poly2(a[1], du / 2, dv / 2, (double)tu[i], (double)tv[j]);
				p[i * nv + j].z = (qaws_scalar)id_poly2(a[2], du / 2, dv / 2, (double)tu[i], (double)tv[j]);
			}
		memset(&g, 0, sizeof g);
		g.points = p;
		g.u_count = nu;
		g.v_count = nv;
		g.u_degree = du;
		g.v_degree = dv;
		g.u_parameters = tu;
		g.v_parameters = tv;
		snprintf(msg, sizeof msg, "grid of degrees %u x %u builds", du, dv);
		TEST_ASSERT(qaws_surface_create_interpolating_grid(&s, &g) == QAWS_STATUS_OK, msg);
		if (!s)
			continue;
		for (i = 0; i <= 20; i++)
			for (j = 0; j <= 20; j++)
			{
				qaws_surface_eval_result r;
				double u = i / 20.0, v = j / 20.0;
				memset(&r, 0, sizeof r);
				qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_EVAL_FLAG_POSITION);
				worst = fmax(worst, fabs((double)r.position.x - id_poly2(a[0], du / 2, dv / 2, u, v)));
				worst = fmax(worst, fabs((double)r.position.y - id_poly2(a[1], du / 2, dv / 2, u, v)));
				worst = fmax(worst, fabs((double)r.position.z - id_poly2(a[2], du / 2, dv / 2, u, v)));
			}
		snprintf(msg, sizeof msg, "grid of degrees %u x %u: the polynomial of half the degrees comes back (%.3g)", du, dv, worst);
		TEST_ASSERT(worst <= ID_TOL(du + dv) * 10, msg);
		qaws_surface_destroy(s);
	}
	/* a tube: closed along u (around), open along v */
	for (c = 2; c <= 5; c++)
	{
		qaws_interpolating_grid_desc g;
		qaws_surface* s = NULL;
		double off = 0.0;
		char msg[160];
		nu = 8;
		nv = 5;
		for (i = 0; i < nu; i++)
			for (j = 0; j < nv; j++)
			{
				double ang = 6.283185307179586 * i / nu, rad = 1.0 + 0.3 * cos(3.0 * ang) + 0.1 * j;
				p[i * nv + j].x = (qaws_scalar)(rad * cos(ang));
				p[i * nv + j].y = (qaws_scalar)(rad * sin(ang));
				p[i * nv + j].z = (qaws_scalar)(0.7 * j + 0.2 * sin(ang));
			}
		memset(&g, 0, sizeof g);
		g.points = p;
		g.u_count = nu;
		g.v_count = nv;
		g.u_degree = c;
		g.v_degree = 3;
		g.u_closed = 1;
		g.parameterization = QAWS_PARAMETERIZATION_UNIFORM;
		snprintf(msg, sizeof msg, "a tube of degree %u around builds", c);
		TEST_ASSERT(qaws_surface_create_interpolating_grid(&s, &g) == QAWS_STATUS_OK, msg);
		if (!s)
			continue;
		for (i = 0; i < nu; i++)
			for (j = 0; j < nv; j++)
			{
				qaws_surface_eval_result r;
				/* odd: at i / nu; even: inside its patch, halfway between the joins around it */
				double u = (i + (c % 2 ? 0.0 : 0.5)) / nu, v = (double)j / (nv - 1);
				memset(&r, 0, sizeof r);
				qaws_surface_evaluate(&r, s, (qaws_scalar)u, (qaws_scalar)v, QAWS_EVAL_FLAG_POSITION);
				off = fmax(off, fabs((double)r.position.x - (double)p[i * nv + j].x) + fabs((double)r.position.y - (double)p[i * nv + j].y) +
					fabs((double)r.position.z - (double)p[i * nv + j].z));
			}
		snprintf(msg, sizeof msg, "a tube of degree %u around: through its points (%.3g)", c, off);
		TEST_ASSERT(off <= ID_TOL(c) * 30, msg);
		{
			/* around the seam: the surface closes */
			qaws_surface_eval_result r0, r1;
			memset(&r0, 0, sizeof r0);
			memset(&r1, 0, sizeof r1);
			qaws_surface_evaluate(&r0, s, 0, (qaws_scalar)0.4, QAWS_EVAL_FLAG_POSITION);
			qaws_surface_evaluate(&r1, s, 1, (qaws_scalar)0.4, QAWS_EVAL_FLAG_POSITION);
			snprintf(msg, sizeof msg, "a tube of degree %u around: closes at its seam", c);
			TEST_ASSERT(fabs((double)r0.position.x - (double)r1.position.x) + fabs((double)r0.position.y - (double)r1.position.y) +
				fabs((double)r0.position.z - (double)r1.position.z) <= ID_TOL(c) * 30, msg);
		}
		qaws_surface_destroy(s);
	}
	{
		qaws_interpolating_grid_desc g;
		qaws_surface* s = NULL;
		qaws_scalar down[3] = { 0, 1, (qaws_scalar)0.5 };
		memset(&g, 0, sizeof g);
		g.points = p;
		g.u_count = 3;
		g.v_count = 3;
		g.u_degree = 3;
		g.v_degree = 3;
		TEST_ASSERT(qaws_surface_create_interpolating_grid(NULL, &g) == QAWS_STATUS_INVALID_ARGUMENT, "grid: no output is refused");
		g.u_degree = 17;
		TEST_ASSERT(qaws_surface_create_interpolating_grid(&s, &g) == QAWS_STATUS_INVALID_DEGREE, "grid: degree 17 is refused");
		g.u_degree = 3;
		g.u_count = 1;
		TEST_ASSERT(qaws_surface_create_interpolating_grid(&s, &g) == QAWS_STATUS_DEGENERATE_CURVE, "grid: one row is degenerate");
		g.u_count = 3;
		g.v_parameters = down;
		TEST_ASSERT(qaws_surface_create_interpolating_grid(&s, &g) == QAWS_STATUS_INVALID_ARGUMENT, "grid: decreasing parameters are refused");
	}
}

static void test_fit_interpolating(void)
{
	static qaws_vec2 p[200];
	qaws_bspline_fit_desc d;
	qaws_curve* c = NULL;
	double off = 0.0, offset = sizeof(qaws_scalar) == sizeof(double) ? 1e5 : 10.0;
	qaws_scalar params[200];
	unsigned int i;
	for (i = 0; i < 200; i++)
	{
		double t = i / 199.0;
		p[i].x = (qaws_scalar)(offset + 3 * t + 0.1 * sin(17 * t));
		p[i].y = (qaws_scalar)(sin(9 * t) + 0.2 * cos(31 * t));
	}
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_2D;
	d.data_points = p;
	d.data_point_count = 200;
	d.degree = 13;
	d.control_point_count = 200;
	for (i = 0; i < 200; i++)
		params[i] = (qaws_scalar)(i / 199.0);
	d.parameters = params;
	TEST_ASSERT(qaws_curve_fit_bspline(&c, &d) == QAWS_STATUS_OK, "fit: degree 13 interpolating 200 points builds");
	if (!c)
		return;
	for (i = 0; i < 200; i++)
	{
		off = fmax(off, fabs(id_eval(c, 2, (double)params[i], 0, QAWS_EVAL_FLAG_POSITION, 0) - (double)p[i].x));
		off = fmax(off, fabs(id_eval(c, 2, (double)params[i], 1, QAWS_EVAL_FLAG_POSITION, 0) - (double)p[i].y));
	}
	{
		char msg[120];
		snprintf(msg, sizeof msg, "fit: degree 13 interpolating 200 points, through them (%.3g)", off);
		TEST_ASSERT(off <= (sizeof(qaws_scalar) == sizeof(double) ? 1e-9 : 2e-3), msg);
	}
	qaws_curve_destroy(c);
}

int test_185_interpolating_degree_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 185: interpolating splines of a chosen degree\n");
	test_reproduction();
	test_cubic_c2();
	test_closed();
	test_high_degree();
	test_edge_cases();
	test_grid();
	test_fit_interpolating();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
