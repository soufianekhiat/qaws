/*
 * Test 79: Batched curve / curve intersection
 *
 *   - heightfield h = x^2 + 2 y^2: contours h = L are ellipses (NURBS conics),
 *     gradient lines are the parabolas y = c x^2 and the y axis. With the two
 *     families, every contour / gradient pair crosses twice at
 *     x^2 = (sqrt(1 + 8 c^2 L) - 1) / (4 c^2), y = c x^2 (closed form); the
 *     gradient lines' common point at the critical point is skipped
 *   - the same curves lifted onto the surface z = h(x, y) in 3D: the same
 *     crossings at height L
 *   - random cubic Beziers without families: every pair as found by the
 *     pairwise qaws_curve_find_intersections_2d
 *   - self-intersections: a looped cubic against qaws_curve_find_self_intersections_2d
 *   - timing: the batch against all pairs of the pairwise call
 */

#include "test_common.h"
#include "qaws_curve_batch.h"
#include <math.h>
#include <string.h>
#include <time.h>
#include "test_progress.h"
#include "qaws_surface_batch.h"
#include "qaws_surface_batch_intersect.h"

#define CBT_PI 3.14159265358979323846
/* the shallow cap: 0.001 deep, 0.004 in f32 (its crossings clear of a tangent contact's noise) */
#define CBT_CAP_R (sizeof(qaws_scalar) == 4 ? 0.996 : 0.999)

static qaws_curve* cbt_ellipse(double a, double b, int lift, double z)
{
	static double const ux[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, uy[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
	qaws_scalar cps[27], ws[9], kn[12] = { 0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1 };
	qaws_nurbs_desc d;
	qaws_curve* c = NULL;
	unsigned int i, dim = lift ? 3 : 2;
	for (i = 0; i < 9; i++)
	{
		cps[i * dim] = (qaws_scalar)(a * ux[i]);
		cps[i * dim + 1] = (qaws_scalar)(b * uy[i]);
		if (lift)
			cps[i * dim + 2] = (qaws_scalar)z;
		ws[i] = (qaws_scalar)(i % 2 ? sqrt(0.5) : 1);
	}
	memset(&d, 0, sizeof(d));
	d.dimension = lift ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
	d.degree = 2;
	d.control_points = cps;
	d.control_point_count = 9;
	d.knots = kn;
	d.knot_count = 12;
	d.weights = ws;
	d.weight_count = 9;
	qaws_curve_create_nurbs(&c, &d);
	return c;
}

/* gradient line y = c x^2 for x in [-R, R], or the y axis when vertical;
   lifted: z = x^2 + 2 y^2 */
static qaws_curve* cbt_gradient(double c, int vertical, double R, int lift)
{
	qaws_scalar co[15];
	qaws_polynomial_desc d;
	qaws_curve* out = NULL;
	unsigned int dim = lift ? 3 : 2, deg = lift ? 4 : 2;
	memset(co, 0, sizeof(co));
	if (vertical)
	{
		co[1 * dim + 1] = 1;                       /* y = t */
		if (lift)
			co[2 * dim + 2] = 2;                   /* z = 2 t^2 */
	}
	else
	{
		co[1 * dim + 0] = 1;                       /* x = t */
		co[2 * dim + 1] = (qaws_scalar)c;          /* y = c t^2 */
		if (lift)
		{
			co[2 * dim + 2] = 1;                   /* z = t^2 + 2 c^2 t^4 */
			co[4 * dim + 2] = (qaws_scalar)(2 * c * c);
		}
	}
	memset(&d, 0, sizeof(d));
	d.dimension = lift ? QAWS_DIMENSION_3D : QAWS_DIMENSION_2D;
	d.degree = deg;
	d.coefficients = co;
	d.coefficient_count = deg + 1;
	d.t_min = (qaws_scalar)-R;
	d.t_max = (qaws_scalar)R;
	qaws_curve_create_polynomial(&out, &d);
	return out;
}

#define CBT_LEVELS 12
#define CBT_LINES 13

static double cbt_level(unsigned int i) { return 0.25 + 0.5 * i; }
static double cbt_slope(unsigned int j) { return j == CBT_LINES - 1 ? 0 : tan(CBT_PI * ((double)j / (CBT_LINES - 1) - 0.5) * 0.9) * 0.6; }

/* expected crossing of contour L and gradient line j: (x >= 0, y) and (-x, y) */
static void cbt_expect(double L, unsigned int j, double* x, double* y)
{
	if (j == CBT_LINES - 1)
	{
		*x = 0;
		*y = sqrt(L / 2);
	}
	else
	{
		double c = cbt_slope(j);
		double x2 = fabs(c) < 1e-12 ? L : (sqrt(1 + 8 * c * c * L) - 1) / (4 * c * c);
		*x = sqrt(x2);
		*y = c * x2;
	}
}

static void test_heightfield(int lift)
{
	qaws_curve* cs[CBT_LEVELS + CBT_LINES];
	unsigned int fam[CBT_LEVELS + CBT_LINES], i, j, n = 0, expected = 0, matched = 0;
	static qaws_curve_batch_hit_2d h2[1024];
	static qaws_curve_batch_hit_3d h3[1024];
	qaws_curve_batch_desc d;
	qaws_curve_batch_stats st;
	qaws_status s;
	double worst = 0, R = sqrt(cbt_level(CBT_LEVELS - 1)) * 1.05;
	char msg[200];
	for (i = 0; i < CBT_LEVELS; i++)
	{
		double L = cbt_level(i);
		cs[i] = cbt_ellipse(sqrt(L), sqrt(L / 2), lift, L);
		fam[i] = 0;
	}
	for (j = 0; j < CBT_LINES; j++)
	{
		cs[CBT_LEVELS + j] = cbt_gradient(cbt_slope(j), j == CBT_LINES - 1, j == CBT_LINES - 1 ? R : R, lift);
		fam[CBT_LEVELS + j] = 1;
	}
	memset(&d, 0, sizeof(d));
	d.curves = (qaws_curve const* const*)cs;
	d.curve_count = CBT_LEVELS + CBT_LINES;
	d.families = fam;
	s = lift ? qaws_curve_batch_find_intersections_3d(h3, &n, &st, 1024, &d)
		: qaws_curve_batch_find_intersections_2d(h2, &n, &st, 1024, &d);
	/* every expected crossing must be found once */
	for (i = 0; i < CBT_LEVELS; i++)
		for (j = 0; j < CBT_LINES; j++)
		{
			double L = cbt_level(i), x, y;
			int side;
			cbt_expect(L, j, &x, &y);
			for (side = 0; side < 2; side++)
			{
				double ex = j == CBT_LINES - 1 ? 0 : (side ? -x : x), ey = j == CBT_LINES - 1 ? (side ? -y : y) : y, best = 1e30;
				unsigned int k, hits = 0;
				expected++;
				for (k = 0; k < n && k < 1024; k++)
				{
					unsigned int a = lift ? h3[k].curve_a : h2[k].curve_a, b = lift ? h3[k].curve_b : h2[k].curve_b;
					double px = lift ? h3[k].position.x : h2[k].position.x, py = lift ? h3[k].position.y : h2[k].position.y;
					double dd;
					if (a != i || b != CBT_LEVELS + j)
						continue;
					dd = hypot(px - ex, py - ey);
					if (lift)
						dd = fmax(dd, fabs(h3[k].position.z - L));
					if (dd < 1e-3)
						hits++;
					if (dd < best)
						best = dd;
				}
				if (hits == 1)
					matched++;
				if (best > worst)
					worst = best;
			}
		}
	printf("    %s: %u curves, %u segments, %u cells, %u candidate segment pairs, %u refined, %u hits; worst error %.2e\n",
		lift ? "3D lifted" : "2D", d.curve_count, st.segment_count, st.cell_count, st.candidate_count, st.newton_count, n, worst);
	sprintf(msg, "%s heightfield: every one of the %u contour / gradient crossings found once", lift ? "3D" : "2D", expected);
	TEST_ASSERT(s == QAWS_STATUS_OK && matched == expected && n == expected, msg);
	TEST_ASSERT(worst < (QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-9), "crossings agree with the closed form");
	for (i = 0; i < CBT_LEVELS + CBT_LINES; i++)
		qaws_curve_destroy(cs[i]);
}

static unsigned long long g_cbt_state = 0x9E3779B97F4A7C15ull;
static double cbt_rand(void)
{
	g_cbt_state ^= g_cbt_state << 13; g_cbt_state ^= g_cbt_state >> 7; g_cbt_state ^= g_cbt_state << 17;
	return (double)(g_cbt_state >> 11) / 9007199254740992.0;
}

static qaws_curve* cbt_cubic(void)
{
	qaws_scalar cp[8];
	qaws_bezier_desc d;
	qaws_curve* c = NULL;
	unsigned int k;
	for (k = 0; k < 8; k++)
		cp[k] = (qaws_scalar)cbt_rand();
	memset(&d, 0, sizeof(d));
	d.dimension = QAWS_DIMENSION_2D;
	d.degree = 3;
	d.control_points = cp;
	d.control_point_count = 4;
	qaws_curve_create_bezier(&c, &d);
	return c;
}

#define CBT_RANDOM 24

static void test_against_pairwise(void)
{
	qaws_curve* cs[CBT_RANDOM];
	static qaws_curve_batch_hit_2d hb[4096];
	qaws_intersection_2d hp[64];
	qaws_curve_batch_desc d;
	unsigned int i, j, nb = 0, total = 0, found = 0;
	char msg[200];
	for (i = 0; i < CBT_RANDOM; i++)
		cs[i] = cbt_cubic();
	memset(&d, 0, sizeof(d));
	d.curves = (qaws_curve const* const*)cs;
	d.curve_count = CBT_RANDOM;
	qaws_curve_batch_find_intersections_2d(hb, &nb, NULL, 4096, &d);
	for (i = 0; i < CBT_RANDOM; i++)
		for (j = i + 1; j < CBT_RANDOM; j++)
		{
			unsigned int np = 0, k, m;
			qaws_curve_find_intersections_2d(hp, &np, cs[i], cs[j], 64);
			for (k = 0; k < np && k < 64; k++)
			{
				total++;
				for (m = 0; m < nb; m++)
					if (hb[m].curve_a == i && hb[m].curve_b == j
						&& hypot(hb[m].position.x - hp[k].position.x, hb[m].position.y - hp[k].position.y) < 1e-3)
					{
						found++;
						break;
					}
			}
		}
	printf("    %u random cubics: batch %u hits, pairwise %u, pairwise hits found by the batch %u\n", CBT_RANDOM, nb, total, found);
	sprintf(msg, "batch finds every one of the %u pairwise intersections", total);
	TEST_ASSERT(found == total && nb >= total, msg);
	for (i = 0; i < CBT_RANDOM; i++)
		qaws_curve_destroy(cs[i]);
}

static void test_self(void)
{
	qaws_scalar cp[8] = { 0, 0, 1.5, 1, -0.5, 1, 1, 0 };
	qaws_bezier_desc bd;
	qaws_curve* c = NULL;
	qaws_curve* cs[2];
	qaws_curve_batch_desc d;
	qaws_curve_batch_hit_2d hb[8];
	qaws_intersection_2d hp[8];
	unsigned int nb = 0, np = 0, nn = 0;
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D;
	bd.degree = 3;
	bd.control_points = cp;
	bd.control_point_count = 4;
	qaws_curve_create_bezier(&c, &bd);
	cs[0] = c;
	memset(&d, 0, sizeof(d));
	d.curves = (qaws_curve const* const*)cs;
	d.curve_count = 1;
	qaws_curve_batch_find_intersections_2d(hb, &nn, NULL, 8, &d);
	d.flags = QAWS_CURVE_BATCH_SELF;
	qaws_curve_batch_find_intersections_2d(hb, &nb, NULL, 8, &d);
	qaws_curve_find_self_intersections_2d(hp, &np, c, 8);
	printf("    looped cubic: batch self %u at (%.6f, %.6f), t %.6f / %.6f; pairwise self %u\n", nb,
		nb ? hb[0].position.x : 0, nb ? hb[0].position.y : 0, nb ? hb[0].parameter_a : 0, nb ? hb[0].parameter_b : 0, np);
	TEST_ASSERT(nn == 0, "without the self flag a single curve has no hits");
	TEST_ASSERT(nb == 1 && np == 1 && hypot(hb[0].position.x - hp[0].position.x, hb[0].position.y - hp[0].position.y) < 1e-3
		&& fabs(hb[0].position.x - 0.5) < 1e-6 && fabs(hb[0].position.y - 3.0 / 7) < 1e-6
		&& fabs(hb[0].parameter_a - (7 - sqrt(21.0)) / 14) < 1e-6 && fabs(hb[0].parameter_b - (7 + sqrt(21.0)) / 14) < 1e-6,
		"self-intersection of the looped cubic, once, at (1/2, 3/7), t = (7 -+ sqrt 21) / 14");
	qaws_curve_destroy(c);
}

static double cbt_now(void)
{
	return (double)clock() / CLOCKS_PER_SEC;
}

/* the heightfield with n contours and n gradient lines: batch against all pairs */
static void test_timing(void)
{
	unsigned int sizes[3] = { 16, 48, 128 }, z;
	for (z = 0; z < 3; z++)
	{
		unsigned int n = sizes[z], i, j, nb = 0, np = 0;
		qaws_curve** cs = (qaws_curve**)malloc(2 * n * sizeof(qaws_curve*));
		unsigned int* fam = (unsigned int*)malloc(2 * n * sizeof(unsigned int));
		qaws_curve_batch_hit_2d* hb = (qaws_curve_batch_hit_2d*)malloc(4 * n * n * sizeof(qaws_curve_batch_hit_2d));
		qaws_intersection_2d hp[16];
		qaws_curve_batch_desc d;
		qaws_curve_batch_stats st;
		double t0, tb, tp, R = sqrt(0.25 + 0.5 * (n - 1)) * 1.05;
		char msg[200];
		for (i = 0; i < n; i++)
		{
			double L = 0.25 + 0.5 * i, c = tan(CBT_PI * ((double)i / n - 0.5) * 0.9) * 0.6;
			cs[i] = cbt_ellipse(sqrt(L), sqrt(L / 2), 0, 0);
			cs[n + i] = cbt_gradient(c, 0, R, 0);
			fam[i] = 0;
			fam[n + i] = 1;
		}
		memset(&d, 0, sizeof(d));
		d.curves = (qaws_curve const* const*)cs;
		d.curve_count = 2 * n;
		d.families = fam;
		t0 = cbt_now();
		qaws_curve_batch_find_intersections_2d(hb, &nb, &st, 4 * n * n, &d);
		tb = cbt_now() - t0;
		t0 = cbt_now();
		for (i = 0; i < n; i++)
			for (j = 0; j < n; j++)
			{
				unsigned int k = 0;
				qaws_curve_find_intersections_2d(hp, &k, cs[i], cs[n + j], 16);
				np += k;
			}
		tp = cbt_now() - t0;
		printf("    %u contours x %u gradient lines: batch %u hits in %.3f s (%u segments, %u candidates), pairwise %u hits in %.3f s: x%.0f\n",
			n, n, nb, tb, st.segment_count, st.candidate_count, np, tp, tp / (tb > 1e-4 ? tb : 1e-4));
		sprintf(msg, "%u x %u: batch finds the %u crossings", n, n, 2 * n * n);
		TEST_ASSERT(nb == 2 * n * n, msg);
		for (i = 0; i < 2 * n; i++)
			qaws_curve_destroy(cs[i]);
		free(cs);
		free(fam);
		free(hb);
	}
}

#define CBT_SET_N 64
#define CBT_FRAMES 6
#define CBT_SET_FLAT 0.004   /* one flatness for both paths */

/* fixed contours prepared once, queried against gradient lines that change */
static void test_sets(void)
{
	qaws_curve* contours[CBT_SET_N];
	qaws_curve* grads[CBT_SET_N];
	qaws_curve* all[2 * CBT_SET_N];
	unsigned int fam[2 * CBT_SET_N], i, f, same = 1, total = 0, self_same;
	qaws_curve_set* cset = NULL;
	qaws_curve_batch_desc d;
	qaws_curve_batch_hit_2d* hs = (qaws_curve_batch_hit_2d*)malloc(8192 * sizeof(qaws_curve_batch_hit_2d));
	qaws_curve_batch_hit_2d* ho = (qaws_curve_batch_hit_2d*)malloc(8192 * sizeof(qaws_curve_batch_hit_2d));
	double R = sqrt(0.25 + 0.5 * (CBT_SET_N - 1)) * 1.05, t0, t_set = 0, t_once = 0;
	char msg[200];
	for (i = 0; i < CBT_SET_N; i++)
	{
		double L = 0.25 + 0.5 * i;
		contours[i] = cbt_ellipse(sqrt(L), sqrt(L / 2), 0, 0);
	}
	memset(&d, 0, sizeof(d));
	d.curves = (qaws_curve const* const*)contours;
	d.curve_count = CBT_SET_N;
	d.flatness = (qaws_scalar)CBT_SET_FLAT;
	t0 = cbt_now();
	qaws_curve_set_create(&cset, &d);
	t_set += cbt_now() - t0;
	for (f = 0; f < CBT_FRAMES; f++)
	{
		qaws_curve_set* gset = NULL;
		qaws_curve_batch_desc gd;
		unsigned int ns = 0, no = 0, k;
		for (i = 0; i < CBT_SET_N; i++)
			grads[i] = cbt_gradient(tan(CBT_PI * ((i + 0.37 * f) / CBT_SET_N - 0.5) * 0.9) * 0.6, 0, R, 0);
		memset(&gd, 0, sizeof(gd));
		gd.curves = (qaws_curve const* const*)grads;
		gd.curve_count = CBT_SET_N;
		gd.flatness = (qaws_scalar)CBT_SET_FLAT;
		/* the prepared contours against this frame's gradient lines */
		t0 = cbt_now();
		qaws_curve_set_create(&gset, &gd);
		qaws_curve_set_find_intersections_2d(hs, &ns, NULL, cset, gset, 8192);
		t_set += cbt_now() - t0;
		/* the one-shot call on everything, two families */
		for (i = 0; i < CBT_SET_N; i++)
		{
			all[i] = contours[i];
			all[CBT_SET_N + i] = grads[i];
			fam[i] = 0;
			fam[CBT_SET_N + i] = 1;
		}
		memset(&gd, 0, sizeof(gd));
		gd.curves = (qaws_curve const* const*)all;
		gd.curve_count = 2 * CBT_SET_N;
		gd.families = fam;
		gd.flatness = (qaws_scalar)CBT_SET_FLAT;
		t0 = cbt_now();
		qaws_curve_batch_find_intersections_2d(ho, &no, NULL, 8192, &gd);
		t_once += cbt_now() - t0;
		same &= ns == no;
		for (k = 0; k < ns && k < no && same; k++)
			same &= hs[k].curve_a == ho[k].curve_a && hs[k].curve_b + CBT_SET_N == ho[k].curve_b
				&& fabs(hs[k].parameter_a - ho[k].parameter_a) < 1e-9 && fabs(hs[k].parameter_b - ho[k].parameter_b) < 1e-9;
		total += ns;
		qaws_curve_set_destroy(gset);
		for (i = 0; i < CBT_SET_N; i++)
			qaws_curve_destroy(grads[i]);
	}
	/* a set with itself: the one-shot call on the same curves */
	{
		unsigned int ns = 0, no = 0, k;
		qaws_curve_set_find_intersections_2d(hs, &ns, NULL, cset, NULL, 8192);
		qaws_curve_batch_find_intersections_2d(ho, &no, NULL, 8192, &d);
		self_same = ns == no;
		for (k = 0; k < ns && k < no; k++)
			self_same &= hs[k].curve_a == ho[k].curve_a && hs[k].curve_b == ho[k].curve_b;
	}
	printf("    prepared contours (%u segments) x %u frames of %u gradient lines: %u hits, %.3f s; one-shot calls %.3f s\n",
		qaws_curve_set_get_segment_count(cset), CBT_FRAMES, CBT_SET_N, total, t_set, t_once);
	sprintf(msg, "prepared set queries equal the one-shot batch on all %u frames (%u hits)", CBT_FRAMES, total);
	TEST_ASSERT(same && total == CBT_FRAMES * 2 * CBT_SET_N * CBT_SET_N, msg);
	TEST_ASSERT(self_same, "a set with itself equals the one-shot call");
	qaws_curve_set_destroy(cset);
	for (i = 0; i < CBT_SET_N; i++)
		qaws_curve_destroy(contours[i]);
	free(hs);
	free(ho);
}

static qaws_scalar cbt_field(void* user, qaws_scalar const* p, qaws_scalar* g)
{
	(void)user;
	if (g)
	{
		g[0] = 2 * p[0];
		g[1] = 4 * p[1];
	}
	return p[0] * p[0] + 2 * p[1] * p[1];
}

static qaws_scalar cbt_field_no_gradient(void* user, qaws_scalar const* p, qaws_scalar* g)
{
	(void)user;
	(void)g;
	return p[0] * p[0] + 2 * p[1] * p[1];
}

/* the gradient lines against the levels of h = x^2 + 2 y^2, without contour curves */
static void test_levels(void)
{
	qaws_curve* cs[CBT_LINES];
	qaws_scalar lv[CBT_LEVELS];
	static qaws_level_crossing lc[1024];
	qaws_level_crossing_desc d;
	unsigned int i, j, pass, n[2] = { 0, 0 }, matched[2] = { 0, 0 }, expected = 0;
	double worst[2] = { 0, 0 }, R = sqrt(cbt_level(CBT_LEVELS - 1)) * 1.05;
	char msg[200];
	for (i = 0; i < CBT_LEVELS; i++)
		lv[i] = (qaws_scalar)cbt_level(i);
	for (j = 0; j < CBT_LINES; j++)
		cs[j] = cbt_gradient(cbt_slope(j), j == CBT_LINES - 1, R, 0);
	for (pass = 0; pass < 2; pass++)
	{
		memset(&d, 0, sizeof(d));
		d.curves = (qaws_curve const* const*)cs;
		d.curve_count = CBT_LINES;
		d.field = pass ? cbt_field_no_gradient : cbt_field;
		d.levels = lv;
		d.level_count = CBT_LEVELS;
		qaws_curve_batch_find_level_crossings(lc, &n[pass], 1024, &d);
		expected = 0;
		for (i = 0; i < CBT_LEVELS; i++)
			for (j = 0; j < CBT_LINES; j++)
			{
				double x, y;
				int side;
				cbt_expect(cbt_level(i), j, &x, &y);
				for (side = 0; side < 2; side++)
				{
					double ex = j == CBT_LINES - 1 ? 0 : (side ? -x : x), ey = j == CBT_LINES - 1 ? (side ? -y : y) : y, best = 1e30;
					unsigned int k, hits = 0;
					expected++;
					for (k = 0; k < n[pass] && k < 1024; k++)
						if (lc[k].curve == j && lc[k].level == i)
						{
							double dd = hypot(lc[k].position.x - ex, lc[k].position.y - ey);
							if (dd < 1e-3)
								hits++;
							if (dd < best)
								best = dd;
						}
					matched[pass] += hits == 1;
					if (best > worst[pass])
						worst[pass] = best;
				}
			}
	}
	printf("    level crossings, %u gradient lines x %u levels: %u with the gradient (worst %.1e), %u without (worst %.1e)\n", CBT_LINES, CBT_LEVELS,
		n[0], worst[0], n[1], worst[1]);
	sprintf(msg, "every one of the %u level crossings found once, with and without the gradient", expected);
	TEST_ASSERT(n[0] == expected && n[1] == expected && matched[0] == expected && matched[1] == expected, msg);
	TEST_ASSERT(worst[0] < (QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-9) && worst[1] < (QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-9), "level crossings agree with the closed form");
	for (j = 0; j < CBT_LINES; j++)
		qaws_curve_destroy(cs[j]);
	/* timing: 128 gradient lines x 128 levels against the batch with contour curves */
	{
		unsigned int nn = 128, nb = 0, nl = 0;
		qaws_curve** g = (qaws_curve**)malloc(2 * nn * sizeof(qaws_curve*));
		qaws_scalar* lv2 = (qaws_scalar*)malloc(nn * sizeof(qaws_scalar));
		unsigned int* fam = (unsigned int*)malloc(2 * nn * sizeof(unsigned int));
		qaws_level_crossing* out = (qaws_level_crossing*)malloc(4 * nn * nn * sizeof(qaws_level_crossing));
		qaws_curve_batch_hit_2d* hb = (qaws_curve_batch_hit_2d*)malloc(4 * nn * nn * sizeof(qaws_curve_batch_hit_2d));
		qaws_curve_batch_desc bd;
		double t0, tl, tb, R2 = sqrt(0.25 + 0.5 * (nn - 1)) * 1.05;
		for (i = 0; i < nn; i++)
		{
			double L = 0.25 + 0.5 * i;
			lv2[i] = (qaws_scalar)L;
			g[i] = cbt_gradient(tan(CBT_PI * ((double)i / nn - 0.5) * 0.9) * 0.6, 0, R2, 0);
			g[nn + i] = cbt_ellipse(sqrt(L), sqrt(L / 2), 0, 0);
			fam[i] = 1;
			fam[nn + i] = 0;
		}
		memset(&d, 0, sizeof(d));
		d.curves = (qaws_curve const* const*)g;
		d.curve_count = nn;
		d.field = cbt_field;
		d.levels = lv2;
		d.level_count = nn;
		t0 = cbt_now();
		qaws_curve_batch_find_level_crossings(out, &nl, 4 * nn * nn, &d);
		tl = cbt_now() - t0;
		memset(&bd, 0, sizeof(bd));
		bd.curves = (qaws_curve const* const*)g;
		bd.curve_count = 2 * nn;
		bd.families = fam;
		t0 = cbt_now();
		qaws_curve_batch_find_intersections_2d(hb, &nb, NULL, 4 * nn * nn, &bd);
		tb = cbt_now() - t0;
		printf("    %u gradient lines x %u levels: level crossings %u in %.3f s; batch against %u contour curves %u in %.3f s\n", nn, nn, nl, tl, nn, nb, tb);
		sprintf(msg, "%u x %u: the level crossings equal the batch with contour curves (%u)", nn, nn, nb);
		TEST_ASSERT(nl == nb && nl == 2 * nn * nn, msg);
		for (i = 0; i < 2 * nn; i++)
			qaws_curve_destroy(g[i]);
		free(g);
		free(lv2);
		free(fam);
		free(out);
		free(hb);
	}
}

#define CBT_RINGS 40
#define CBT_QUERIES 2000

/* nearest of concentric circles of radii 0.05 k: min |rho - r_k| */
static void test_closest(void)
{
	qaws_curve* cs[CBT_RINGS];
	qaws_curve* cs3[CBT_RINGS];
	static qaws_scalar pts[CBT_QUERIES * 3], pts3[CBT_QUERIES * 3];
	static qaws_closest_point out[CBT_QUERIES], out3[CBT_QUERIES], outs[CBT_QUERIES];
	qaws_closest_desc d;
	qaws_curve_batch_stats st;
	qaws_curve_set* set = NULL;
	qaws_curve_batch_desc sd;
	unsigned int i, k, ok = 0, ok3 = 0, none_ok = 0, nfar = 0, same_set = 1, brute_ok = 0;
	double worst = 0, worst3 = 0, t0, tb, tp, tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9;
	char msg[200];
	for (k = 0; k < CBT_RINGS; k++)
	{
		double r = 0.05 * (k + 1);
		cs[k] = cbt_ellipse(r, r, 0, 0);
		cs3[k] = cbt_ellipse(r, r, 1, 0);
	}
	for (i = 0; i < CBT_QUERIES; i++)
	{
		double a = 2 * CBT_PI * cbt_rand(), rho = 2.2 * cbt_rand();
		pts[2 * i] = (qaws_scalar)(rho * cos(a));
		pts[2 * i + 1] = (qaws_scalar)(rho * sin(a));
		pts3[3 * i] = pts[2 * i];
		pts3[3 * i + 1] = pts[2 * i + 1];
		pts3[3 * i + 2] = (qaws_scalar)(0.2 * (cbt_rand() - 0.5));
	}
	memset(&d, 0, sizeof(d));
	d.curves = (qaws_curve const* const*)cs;
	d.curve_count = CBT_RINGS;
	d.points = pts;
	d.point_count = CBT_QUERIES;
	t0 = cbt_now();
	qaws_curve_batch_find_closest(out, &st, &d);
	tb = cbt_now() - t0;
	for (i = 0; i < CBT_QUERIES; i++)
	{
		double rho = hypot(pts[2 * i], pts[2 * i + 1]), best = 1e30;
		unsigned int bk = 0;
		for (k = 0; k < CBT_RINGS; k++)
			if (fabs(rho - 0.05 * (k + 1)) < best)
			{
				best = fabs(rho - 0.05 * (k + 1));
				bk = k;
			}
		/* a point midway between two circles may go to either */
		if (out[i].curve != QAWS_CURVE_BATCH_NONE && fabs(out[i].distance - best) < tol && (out[i].curve == bk || fabs(fabs(rho - 0.05 * (out[i].curve + 1)) - best) < tol))
			ok++;
		if (fabs(out[i].distance - best) > worst)
			worst = fabs(out[i].distance - best);
	}
	/* 3D: the circles in z = 0, points off the plane: sqrt((rho - r)^2 + z^2) */
	d.curves = (qaws_curve const* const*)cs3;
	d.points = pts3;
	qaws_curve_batch_find_closest(out3, NULL, &d);
	for (i = 0; i < CBT_QUERIES; i++)
	{
		double rho = hypot(pts3[3 * i], pts3[3 * i + 1]), z = pts3[3 * i + 2], best = 1e30;
		for (k = 0; k < CBT_RINGS; k++)
			if (hypot(rho - 0.05 * (k + 1), z) < best)
				best = hypot(rho - 0.05 * (k + 1), z);
		ok3 += out3[i].curve != QAWS_CURVE_BATCH_NONE && fabs(out3[i].distance - best) < tol;
		if (fabs(out3[i].distance - best) > worst3)
			worst3 = fabs(out3[i].distance - best);
	}
	/* max_distance: beyond 2.0 + 0.1 no circle is near */
	d.curves = (qaws_curve const* const*)cs;
	d.points = pts;
	d.max_distance = (qaws_scalar)0.1;
	qaws_curve_batch_find_closest(out3, NULL, &d);
	for (i = 0; i < CBT_QUERIES; i++)
	{
		double rho = hypot(pts[2 * i], pts[2 * i + 1]);
		if (rho > 2.1 + 1e-9)
		{
			nfar++;
			none_ok += out3[i].curve == QAWS_CURVE_BATCH_NONE;
		}
	}
	/* the prepared set gives the same answers */
	memset(&sd, 0, sizeof(sd));
	sd.curves = (qaws_curve const* const*)cs;
	sd.curve_count = CBT_RINGS;
	qaws_curve_set_create(&set, &sd);
	qaws_curve_set_find_closest(outs, NULL, set, pts, CBT_QUERIES, 0);
	for (i = 0; i < CBT_QUERIES; i++)
		same_set &= outs[i].curve == out[i].curve && fabs(outs[i].distance - out[i].distance) < 1e-12;
	qaws_curve_set_destroy(set);
	/* every point against every curve with the pairwise call (a tenth of the points) */
	t0 = cbt_now();
	for (i = 0; i < CBT_QUERIES / 10; i++)
	{
		qaws_vec2 q;
		double best = 1e30;
		q.x = pts[2 * i];
		q.y = pts[2 * i + 1];
		for (k = 0; k < CBT_RINGS; k++)
		{
			qaws_scalar t = 0;
			qaws_eval_result_2d e;
			qaws_curve_find_closest_parameter_2d(&t, cs[k], q);
			qaws_curve_evaluate_2d(&e, cs[k], t, QAWS_EVAL_FLAG_POSITION);
			if (hypot(e.position.x - q.x, e.position.y - q.y) < best)
				best = hypot(e.position.x - q.x, e.position.y - q.y);
		}
		brute_ok += fabs(best - out[i].distance) < 1e-6;
	}
	tp = (cbt_now() - t0) * 10;
	printf("    closest points: %u queries x %u circles in %.4f s (%u segments, %u refined); 3D worst %.1e; pairwise calls (extrapolated) %.3f s, agreeing on %u of %u\n",
		CBT_QUERIES, CBT_RINGS, tb, st.segment_count, st.candidate_count, worst3, tp, brute_ok, CBT_QUERIES / 10);
	sprintf(msg, "closest points: all %u queries at the closed-form distance (worst %.1e), in 2D and 3D", CBT_QUERIES, worst);
	TEST_ASSERT(ok == CBT_QUERIES && ok3 == CBT_QUERIES && worst < tol && worst3 < tol, msg);
	TEST_ASSERT(nfar > 0 && none_ok == nfar, "max_distance: points farther than it from every curve get none");
	TEST_ASSERT(same_set, "the prepared set gives the same closest points");
	for (k = 0; k < CBT_RINGS; k++)
	{
		qaws_curve_destroy(cs[k]);
		qaws_curve_destroy(cs3[k]);
	}
}


/* crossing, touch and overlap kinds */
static qaws_curve* cbt_poly(qaws_scalar const* xy, unsigned int n)
{
	qaws_bspline_desc d;
	qaws_curve* c = NULL;
	memset(&d, 0, sizeof(d));
	d.dimension = QAWS_DIMENSION_2D; d.degree = 1; d.control_points = xy; d.control_point_count = n;
	qaws_curve_create_bspline(&c, &d);
	return c;
}

static qaws_curve* cbt_circle(double cx, double cy, double r)
{
	static double const ux[9] = { 1, 1, 0, -1, -1, -1, 0, 1, 1 }, uy[9] = { 0, 1, 1, 1, 0, -1, -1, -1, 0 };
	qaws_scalar cps[18], ws[9], kn[12] = { 0, 0, 0, (qaws_scalar)0.25, (qaws_scalar)0.25, (qaws_scalar)0.5,
		(qaws_scalar)0.5, (qaws_scalar)0.75, (qaws_scalar)0.75, 1, 1, 1 };
	qaws_nurbs_desc d;
	qaws_curve* c = NULL;
	unsigned int i;
	for (i = 0; i < 9; i++)
	{
		cps[2 * i] = (qaws_scalar)(cx + r * ux[i]);
		cps[2 * i + 1] = (qaws_scalar)(cy + r * uy[i]);
		ws[i] = (qaws_scalar)(i % 2 ? sqrt(0.5) : 1);
	}
	memset(&d, 0, sizeof(d));
	d.dimension = QAWS_DIMENSION_2D; d.degree = 2; d.control_points = cps; d.control_point_count = 9;
	d.knots = kn; d.knot_count = 12; d.weights = ws; d.weight_count = 9;
	qaws_curve_create_nurbs(&c, &d);
	return c;
}

static unsigned int cbt_kinds_of(qaws_curve const* a, qaws_curve const* b, qaws_curve_batch_hit_2d* h, unsigned int cap)
{
	qaws_curve const* cs[2];
	unsigned int fam[2] = { 0, 1 }, n = 0;
	qaws_curve_batch_desc d;
	cs[0] = a; cs[1] = b;
	memset(&d, 0, sizeof(d));
	d.curves = cs; d.curve_count = 2; d.families = fam;
	qaws_curve_batch_find_intersections_2d(h, &n, NULL, cap, &d);
	return n;
}

static void test_kinds(void)
{
	qaws_curve_batch_hit_2d h[16];
	unsigned int n;
	char msg[200];
	/* two squares sharing part of an edge: [0,2]^2 and [1,3] x [-1,0] (their
	   edges on y = 0 overlap on x in [1, 2], running opposite ways) */
	{
		qaws_scalar sa[] = { 0, 0, 2, 0, 2, 2, 0, 2, 0, 0 };
		qaws_scalar sb[] = { 1, 0, 1, -1, 3, -1, 3, 0, 1, 0 };
		qaws_curve *a = cbt_poly(sa, 5), *b = cbt_poly(sb, 5);
		int ok;
		n = cbt_kinds_of(a, b, h, 16);
		ok = n == 1 && h[0].kind == QAWS_CURVE_HIT_OVERLAP &&
			fabs(h[0].parameter_a - 0.5) < 1e-6 && fabs(h[0].parameter_a_end - 1.0) < 1e-6 &&
			fabs(h[0].parameter_b - 4.0) < 1e-6 && fabs(h[0].parameter_b_end - 3.5) < 1e-6;
		sprintf(msg, "polygons sharing an edge stretch: one OVERLAP, ends on both (%u hits, kind %u, a [%.4f, %.4f], b [%.4f, %.4f])",
			n, n ? h[0].kind : 9, n ? (double)h[0].parameter_a : 0.0, n ? (double)h[0].parameter_a_end : 0.0,
			n ? (double)h[0].parameter_b : 0.0, n ? (double)h[0].parameter_b_end : 0.0);
		TEST_ASSERT(ok, msg);
		qaws_curve_destroy(a);
		qaws_curve_destroy(b);
	}
	/* a circle and the same circle's arc as a different kind: overlap with a
	   non-linear parameter map */
	{
		qaws_arc_segment s;
		qaws_arc_desc ad;
		qaws_curve *circle = cbt_circle(0, 0, 2), *arc = NULL;
		memset(&s, 0, sizeof(s));
		s.radius = 2; s.angle_start = (qaws_scalar)0.5; s.angle_end = (qaws_scalar)2.0;
		memset(&ad, 0, sizeof(ad));
		ad.dimension = QAWS_DIMENSION_2D; ad.segments = &s; ad.segment_count = 1;
		qaws_curve_create_arc(&arc, &ad);
		n = cbt_kinds_of(circle, arc, h, 16);
		sprintf(msg, "an arc lying on a circle: one OVERLAP over the whole arc (%u hits, kind %u, arc [%.4f, %.4f] of 3)",
			n, n ? h[0].kind : 9, n ? (double)h[0].parameter_b : 0.0, n ? (double)h[0].parameter_b_end : 0.0);
		TEST_ASSERT(n == 1 && h[0].kind == QAWS_CURVE_HIT_OVERLAP &&
			fabs(h[0].parameter_b) < 1e-6 && fabs(h[0].parameter_b_end - 3.0) < 1e-6, msg);
		qaws_curve_destroy(circle);
		qaws_curve_destroy(arc);
	}
	/* tangencies: circles touching outside, a line tangent to a circle,
	   and y = x^3 against the x axis (tangent, but crossing) */
	{
		qaws_curve *c1 = cbt_circle(0, 0, 1), *c2 = cbt_circle(3, 0, 2);
		qaws_scalar ln[] = { -2, 1, 2, 1 };
		qaws_scalar cu[] = { -1, -1, (qaws_scalar)(-1.0 / 3), 1, (qaws_scalar)(1.0 / 3), -1, 1, 1 };
		qaws_scalar ax[] = { -2, 0, 2, 0 };
		qaws_curve *line = cbt_poly(ln, 2), *axis = cbt_poly(ax, 2), *cubic = NULL;
		qaws_bezier_desc bd;
		unsigned int n1, n2, n3, k1, k2, k3;
		memset(&bd, 0, sizeof(bd));
		bd.dimension = QAWS_DIMENSION_2D; bd.degree = 3; bd.control_points = cu; bd.control_point_count = 4;
		qaws_curve_create_bezier(&cubic, &bd);
		n1 = cbt_kinds_of(c1, c2, h, 16); k1 = n1 ? h[0].kind : 9;
		n2 = cbt_kinds_of(c1, line, h, 16); k2 = n2 ? h[0].kind : 9;
		n3 = cbt_kinds_of(cubic, axis, h, 16); k3 = n3 ? h[0].kind : 9;
		sprintf(msg, "tangent circles TOUCH (%u, kind %u), tangent line TOUCH (%u, kind %u), y = x^3 on its inflection tangent CROSSING (%u, kind %u)",
			n1, k1, n2, k2, n3, k3);
		TEST_ASSERT(n1 == 1 && k1 == QAWS_CURVE_HIT_TOUCH && n2 == 1 && k2 == QAWS_CURVE_HIT_TOUCH &&
			n3 == 1 && k3 == QAWS_CURVE_HIT_CROSSING, msg);
		/* a transversal crossing, and an end lying on another curve */
		{
			qaws_scalar l1[] = { -2, -2, 2, 2 }, l2[] = { 0, 0, 1, -3 };
			qaws_curve *d1 = cbt_poly(l1, 2), *d2 = cbt_poly(l2, 2);
			unsigned int n4 = cbt_kinds_of(d1, axis, h, 16), k4 = n4 ? h[0].kind : 9;
			unsigned int n5 = cbt_kinds_of(axis, d2, h, 16), k5 = n5 ? h[0].kind : 9;
			sprintf(msg, "transversal lines CROSSING (%u, kind %u); a line ending on another TOUCH (%u, kind %u)", n4, k4, n5, k5);
			TEST_ASSERT(n4 == 1 && k4 == QAWS_CURVE_HIT_CROSSING && n5 == 1 && k5 == QAWS_CURVE_HIT_TOUCH, msg);
			qaws_curve_destroy(d1);
			qaws_curve_destroy(d2);
		}
		qaws_curve_destroy(c1); qaws_curve_destroy(c2);
		qaws_curve_destroy(line); qaws_curve_destroy(axis); qaws_curve_destroy(cubic);
	}
}
/* a line cutting a shallow cap off a circle: both crossings lie inside one
   chord of the circle's flattening, each must still be found */
static void test_shallow_cap(void)
{
	unsigned int k, missed = 0, total = 0;
	char msg[200];
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_curve* circle = NULL;
	memset(&g, 0, sizeof(g));
	g.radius = 1;
	g.angle_start = 0; g.angle_end = (qaws_scalar)(2 * CBT_PI);
	memset(&ad, 0, sizeof(ad));
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	qaws_curve_create_arc(&circle, &ad);
	for (k = 0; k < 64; k++)
	{
		/* the line at distance CBT_CAP_R from the centre, normal at angle a:
		   crossings at a +- acos(CBT_CAP_R) */
		double a = 2 * CBT_PI * (k + 0.37) / 64, r = CBT_CAP_R, c = cos(a), s = sin(a);
		qaws_scalar lp[4];
		qaws_curve* line = NULL;
		qaws_curve const* cs[2];
		unsigned int fam[2] = { 0, 1 }, n = 0;
		qaws_curve_batch_desc bd;
		qaws_curve_batch_hit_2d hits[8];
		lp[0] = (qaws_scalar)(r * c + 0.5 * s); lp[1] = (qaws_scalar)(r * s - 0.5 * c);
		lp[2] = (qaws_scalar)(r * c - 0.5 * s); lp[3] = (qaws_scalar)(r * s + 0.5 * c);
		qaws_curve_create_polyline_2d(&line, lp, 2, 0);
		cs[0] = line; cs[1] = circle;
		memset(&bd, 0, sizeof(bd));
		bd.curves = cs; bd.curve_count = 2; bd.families = fam;
		bd.flatness = (qaws_scalar)0.02;
		qaws_curve_batch_find_intersections_2d(hits, &n, NULL, 8, &bd);
		total++;
		if (n != 2) missed++;
		qaws_curve_destroy(line);
	}
	sprintf(msg, "a line %.3f inside a circle, flattened to 0.02: both crossings found at %u of %u angles", 1 - CBT_CAP_R, total - missed, total);
	TEST_ASSERT(missed == 0, msg);
	qaws_curve_destroy(circle);
}

/* two circles, from far apart to one inside the other, their crossings against the closed form; the last ones cut each
   other a hair past touching, their two crossings close together */
static void test_circles(void)
{
	double const hair = sizeof(qaws_scalar) == 4 ? 1e-2 : 1e-4;   /* (float takes closer ones for one contact) */
	double const at[] = { 2.2, 1.7, 1.1, 0.6, 0.41, 0.39, 0.1, 1.6 - hair, 0.4 + hair };
	unsigned int k, i, bad = 0;
	double worst = 0;
	char msg[200];
	for (k = 0; k < sizeof at / sizeof at[0]; k++)
	{
		double const r = 1, q = 0.6, d = at[k], turn = 0.7 + k;
		unsigned int const want = d < r + q && d > r - q ? 2 : 0;
		double const a = (r * r - q * q + d * d) / (2 * d);
		qaws_curve const* c[2];
		qaws_curve_batch_desc bd;
		qaws_curve_batch_hit_2d h[8];
		unsigned int n = 0;
		c[0] = cbt_circle(0, 0, 1), c[1] = cbt_circle(d * cos(turn), d * sin(turn), q);
		memset(&bd, 0, sizeof bd);
		bd.curves = c, bd.curve_count = 2;
		qaws_curve_batch_find_intersections_2d(h, &n, NULL, 8, &bd);
		bad += n != want;
		for (i = 0; i < n && n == want; i++)
		{
			double x = h[i].position.x * cos(turn) + h[i].position.y * sin(turn), y = h[i].position.y * cos(turn) - h[i].position.x * sin(turn);
			double e = hypot(x - a, fabs(y) - sqrt(1 - a * a));
			qaws_eval_result_2d p, s;
			qaws_curve_evaluate_2d(&p, c[0], h[i].parameter_a, QAWS_EVAL_FLAG_POSITION);
			qaws_curve_evaluate_2d(&s, c[1], h[i].parameter_b, QAWS_EVAL_FLAG_POSITION);
			e = fmax(e, hypot(p.position.x - s.position.x, p.position.y - s.position.y));
			worst = fmax(worst, e);
			bad += h[i].kind != QAWS_CURVE_HIT_CROSSING;
		}
		qaws_curve_destroy((qaws_curve*)c[0]), qaws_curve_destroy((qaws_curve*)c[1]);
	}
	sprintf(msg, "two circles crossing, apart and nested: hits as the closed form has them (%u wrong), within %.1e", bad, worst);
	TEST_ASSERT(bad == 0 && worst < (sizeof(qaws_scalar) == 4 ? 2e-4 : 1e-9), msg);
}

/* the batch under progress (the desc's qaws_progress), the level crossings, and a set against itself (the _ex form) */
typedef struct cbt_pg
{
	qaws_curve_batch_desc d;
	qaws_level_crossing_desc ld;
	qaws_curve_set* set;
	qaws_curve_batch_hit_2d* h;
	qaws_level_crossing* lc;
	unsigned int cap, what;
} cbt_pg;

static qaws_status cbt_pg_run(void* u, qaws_progress const* p)
{
	cbt_pg* c = (cbt_pg*)u;
	qaws_progress q = *p;
	unsigned int n = 0;
	qaws_status st;
	if (c->what == 0)
	{
		c->d.progress = &q;
		st = qaws_curve_batch_find_intersections_2d(c->h, &n, NULL, c->cap, &c->d);
		c->d.progress = NULL;
	}
	else if (c->what == 1)
	{
		c->ld.progress = &q;
		st = qaws_curve_batch_find_level_crossings(c->lc, &n, c->cap, &c->ld);
		c->ld.progress = NULL;
	}
	else
		st = qaws_curve_set_find_intersections_2d_ex(c->h, &n, NULL, c->set, NULL, c->cap, p);
	return st == QAWS_STATUS_CANCELLED && n ? QAWS_STATUS_INTERNAL_ERROR : st;
}

static void test_progress(void)
{
	static char const* const names[3] = { "a batch find", "level crossings", "a set's find" };
	unsigned int n = 128, i, k;
	qaws_curve** cs = (qaws_curve**)malloc(2 * n * sizeof(qaws_curve*));
	unsigned int* fam = (unsigned int*)malloc(2 * n * sizeof(unsigned int));
	qaws_scalar lv[CBT_LEVELS];
	cbt_pg c;
	double R = sqrt(0.25 + 0.5 * (n - 1)) * 1.05;
	char msg[300];
	memset(&c, 0, sizeof c);
	for (i = 0; i < n; i++)
	{
		double L = 0.25 + 0.5 * i, sl = tan(CBT_PI * ((double)i / n - 0.5) * 0.9) * 0.6;
		cs[i] = cbt_ellipse(sqrt(L), sqrt(L / 2), 0, 0);
		cs[n + i] = cbt_gradient(sl, 0, R, 0);
		fam[i] = 0;
		fam[n + i] = 1;
	}
	for (i = 0; i < CBT_LEVELS; i++)
		lv[i] = (qaws_scalar)cbt_level(i);
	c.cap = 4 * n * n;
	c.h = (qaws_curve_batch_hit_2d*)malloc(c.cap * sizeof(qaws_curve_batch_hit_2d));
	c.lc = (qaws_level_crossing*)malloc(c.cap * sizeof(qaws_level_crossing));
	c.d.curves = (qaws_curve const* const*)cs;
	c.d.curve_count = 2 * n;
	c.d.families = fam;
	c.ld.curves = (qaws_curve const* const*)(cs + n);
	c.ld.curve_count = n;
	c.ld.field = cbt_field;
	c.ld.levels = lv;
	c.ld.level_count = CBT_LEVELS;
	qaws_curve_set_create(&c.set, &c.d);
	for (k = 0; k < 3; k++)
	{
		tp_sweep_result r;
		c.what = k;
		tp_sweep(&r, cbt_pg_run, &c);
		sprintf(msg, "%s with progress (%u curves): %u reports, %u out of order, last stage open %d, %d polls; cancelled at fractions of them: "
			"%d of 4 (%s)", names[k], k == 1 ? n : 2 * n, r.reports, r.bad, r.open, r.polls, r.cancelled, qaws_status_to_string(r.status));
		printf("  %s\n", msg);
		/* (the pairs walked by sweep, as these are, are polled before and after the walk only: the level crossings alone poll
		   through their work) */
		TEST_ASSERT(r.status == QAWS_STATUS_OK && r.reports >= 2 && !r.bad && !r.open && r.polls >= (k == 1 ? 3 : 1) && r.cancelled == 4, msg);
	}
	qaws_curve_set_destroy(c.set);
	for (i = 0; i < 2 * n; i++)
		qaws_curve_destroy(cs[i]);
	free(cs);
	free(fam);
	free(c.h);
	free(c.lc);
}

/* a quadratic Bezier patch over [-1, 1]^2: z = sign (x^2 + y^2) + c, its control net's */
static qaws_surface* cbt_bowl(double c, double sign)
{
	static double const a[3] = { 1, -1, 1 };
	qaws_vec3 cp[9];
	qaws_surface_bezier_desc d;
	qaws_surface* s = NULL;
	unsigned int i, j;
	for (i = 0; i < 3; i++)
		for (j = 0; j < 3; j++)
		{
			cp[i * 3 + j].x = (qaws_scalar)(-1.0 + i);
			cp[i * 3 + j].y = (qaws_scalar)(-1.0 + j);
			cp[i * 3 + j].z = (qaws_scalar)(sign * (a[i] + a[j]) + c);
		}
	memset(&d, 0, sizeof(d));
	d.u_degree = 2;
	d.v_degree = 2;
	d.control_points = cp;
	d.u_point_count = 3;
	d.v_point_count = 3;
	qaws_surface_create_bezier(&s, &d);
	return s;
}

#define CBT_BOWLS 6
#define CBT_RAYS 20000

/* surfaces under progress: bowls up against bowls down (the batch, then the set's _ex), and rays down on them */
typedef struct cbt_spg
{
	qaws_surface_batch_desc d;
	qaws_surface_ray_desc rd;
	qaws_surface_set* set;
	qaws_surface_batch_curve* cv;
	qaws_ssi_point* pt;
	qaws_surface_ray_hit* rh;
	unsigned int what;
} cbt_spg;

static qaws_status cbt_spg_run(void* u, qaws_progress const* p)
{
	cbt_spg* c = (cbt_spg*)u;
	qaws_progress q = *p;
	unsigned int nc = 0, np = 0;
	qaws_status st;
	if (c->what == 0)
	{
		c->d.progress = &q;
		st = qaws_surface_batch_find_intersections(c->cv, &nc, c->pt, &np, NULL, 4096, 1 << 18, &c->d);
		c->d.progress = NULL;
	}
	else if (c->what == 1)
		st = qaws_surface_set_find_intersections_ex(c->cv, &nc, c->pt, &np, NULL, c->set, NULL, 4096, 1 << 18, p);
	else
	{
		c->rd.progress = &q;
		st = qaws_surface_batch_raycast(c->rh, NULL, &c->rd);
		c->rd.progress = NULL;
	}
	return st == QAWS_STATUS_CANCELLED && (nc || np) ? QAWS_STATUS_INTERNAL_ERROR : st;
}

static void test_surface_progress(void)
{
	static char const* const names[3] = { "surfaces met in a batch", "surfaces met in a set", "rays on surfaces" };
	qaws_surface* sf[2 * CBT_BOWLS];
	unsigned int fam[2 * CBT_BOWLS], i, k;
	qaws_scalar* o = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 3 * CBT_RAYS);
	qaws_scalar* dir = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 3 * CBT_RAYS);
	cbt_spg c;
	char msg[300];
	memset(&c, 0, sizeof c);
	for (i = 0; i < CBT_BOWLS; i++)
	{
		sf[i] = cbt_bowl(0.1 * i - 1, 1);
		sf[CBT_BOWLS + i] = cbt_bowl(1 - 0.1 * i, -1);
		fam[i] = 0;
		fam[CBT_BOWLS + i] = 1;
	}
	for (i = 0; i < CBT_RAYS; i++)
	{
		o[3 * i] = (qaws_scalar)(1.8 * ((i % 141) / 140.0) - 0.9);
		o[3 * i + 1] = (qaws_scalar)(1.8 * ((i / 141) / 141.0) - 0.9);
		o[3 * i + 2] = 10;
		dir[3 * i] = dir[3 * i + 1] = 0;
		dir[3 * i + 2] = -1;
	}
	c.cv = (qaws_surface_batch_curve*)malloc(4096 * sizeof(qaws_surface_batch_curve));
	c.pt = (qaws_ssi_point*)malloc((1 << 18) * sizeof(qaws_ssi_point));
	c.rh = (qaws_surface_ray_hit*)malloc(CBT_RAYS * sizeof(qaws_surface_ray_hit));
	c.d.surfaces = (qaws_surface const* const*)sf;
	c.d.surface_count = 2 * CBT_BOWLS;
	c.d.families = fam;
	c.d.flatness = (qaws_scalar)0.002;
	c.rd.surfaces = (qaws_surface const* const*)sf;
	c.rd.surface_count = 2 * CBT_BOWLS;
	c.rd.origins = o;
	c.rd.directions = dir;
	c.rd.ray_count = CBT_RAYS;
	c.rd.flatness = (qaws_scalar)0.002;
	qaws_surface_set_create(&c.set, &c.d);
	for (k = 0; k < 3; k++)
	{
		tp_sweep_result r;
		c.what = k;
		tp_sweep(&r, cbt_spg_run, &c);
		sprintf(msg, "%s with progress (%u surfaces): %u reports, %u out of order, last stage open %d, %d polls; cancelled at fractions of them: "
			"%d of 4 (%s)", names[k], 2 * CBT_BOWLS, r.reports, r.bad, r.open, r.polls, r.cancelled, qaws_status_to_string(r.status));
		printf("  %s\n", msg);
		TEST_ASSERT(r.status == QAWS_STATUS_OK && r.reports >= 2 && !r.bad && !r.open && r.polls >= 1 && r.cancelled == 4, msg);
	}
	qaws_surface_set_destroy(c.set);
	for (i = 0; i < 2 * CBT_BOWLS; i++)
		qaws_surface_destroy(sf[i]);
	free(o);
	free(dir);
	free(c.cv);
	free(c.pt);
	free(c.rh);
}

int test_79_curve_batch_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 79: Batched curve / curve intersection\n");
	test_heightfield(0);
	test_heightfield(1);
	test_against_pairwise();
	test_self();
	test_timing();
	test_sets();
	test_levels();
	test_closest();
	test_kinds();
	test_shallow_cap();
	test_circles();
	test_progress();
	test_surface_progress();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
