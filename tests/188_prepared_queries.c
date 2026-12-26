/*
 * Test 188: questions asked many times of one thing
 *
 *   - qaws_trim_query: qaws_surface_trim_contains's answers, in a loop's box and right beside its curves;
 *   - surface sets that keep to the trims: closest points against a dense sampling of what is kept, rays and curves going
 *     through holes; without the flag the answers of the whole surfaces;
 *   - qaws_curve_fitter: qaws_curve_fit_bspline's curve to the last digit;
 *   - qaws_tangent_map: qaws_surface_log's coordinates, and back;
 *   - qaws_curve_geometry_batch, qaws_surface_geometry_batch: the quantities asked one at a time;
 *   - the same through an executor; refusals.
 */

#include "test_common.h"
#include "test_threads.h"
#include "qaws_surface_trim.h"
#include "qaws_surface_batch.h"
#include "qaws_surface_batch_intersect.h"
#include "qaws_surface_region.h"
#include "qaws_surface_revolution.h"
#include "qaws_diff_geometry.h"
#include "qaws_export.h"
#include "qaws_arc.h"
#include "qaws_bezier.h"
#include <math.h>
#include <string.h>
#include <time.h>

#define PQ_F32 (sizeof(qaws_scalar) == 4)
#define PQ_N 4000

static unsigned int pq_seed = 12345;
static double pq_rand(void)
{
	pq_seed = pq_seed * 1664525u + 1013904223u;
	return (pq_seed >> 8) / 16777216.0;
}

/* an executor of 4 threads, the chunks dealt out in turn */
typedef struct pq_part { qaws_batch_task_fn task; void* ctx; unsigned int first, count; } pq_part;
static void pq_run_part(void* arg)
{
	pq_part const* p = (pq_part const*)arg;
	unsigned int i;
	for (i = p->first; i < p->count; i += 4)
		p->task(p->ctx, i, i + 1);
}
static void pq_parallel_for(void* user, unsigned int count, qaws_batch_task_fn task, void* ctx)
{
	pq_part part[4];
	void* args[4];
	unsigned int i;
	(void)user;
	for (i = 0; i < 4; i++)
	{
		part[i].task = task; part[i].ctx = ctx; part[i].first = i; part[i].count = count;
		args[i] = &part[i];
	}
	test_run_threads(4, pq_run_part, args);
}

/* a wavy square 4 x 4 in space over (u, v) in [0, 1]^2, about the height z */
static qaws_surface* pq_wavy(double z, double wave)
{
	qaws_vec3 c[8 * 8];
	qaws_surface_bspline_desc d;
	qaws_surface* s = NULL;
	qaws_scalar k[12];
	unsigned int i, j;
	for (i = 0; i < 8; i++)
		for (j = 0; j < 8; j++)
		{
			c[8 * i + j].x = (qaws_scalar)(4.0 * i / 7); c[8 * i + j].y = (qaws_scalar)(4.0 * j / 7);
			c[8 * i + j].z = (qaws_scalar)(z + wave * sin(1.7 * i) * cos(1.3 * j));
		}
	for (i = 0; i < 12; i++)
		k[i] = (qaws_scalar)(i < 4 ? 0 : i > 7 ? 1 : (i - 3) / 5.0);
	memset(&d, 0, sizeof d);
	d.u_degree = d.v_degree = 3; d.control_points = c; d.u_point_count = d.v_point_count = 8;
	d.u_knots = d.v_knots = k; d.u_knot_count = d.v_knot_count = 12;
	TEST_ASSERT_STATUS(qaws_surface_create_bspline(&s, &d));
	return s;
}

static qaws_curve* pq_bezier(double x0, double y0, double x1, double y1, double x2, double y2, double x3, double y3)
{
	qaws_vec2 p[4];
	qaws_bezier_desc d;
	qaws_curve* c = NULL;
	p[0].x = (qaws_scalar)x0; p[0].y = (qaws_scalar)y0; p[1].x = (qaws_scalar)x1; p[1].y = (qaws_scalar)y1;
	p[2].x = (qaws_scalar)x2; p[2].y = (qaws_scalar)y2; p[3].x = (qaws_scalar)x3; p[3].y = (qaws_scalar)y3;
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_2D; d.degree = 3; d.control_points = p; d.control_point_count = 4;
	TEST_ASSERT_STATUS(qaws_curve_create_bezier(&c, &d));
	return c;
}

/* an outer loop of four bulging sides and two round holes, one of them close to the border */
typedef struct pq_trimmed { qaws_curve* c[12]; qaws_surface* s; } pq_trimmed;

static void pq_ring(qaws_curve** c, double x, double y, double r)
{
	double const k = 0.5522847498 * r;
	c[0] = pq_bezier(x + r, y, x + r, y + k, x + k, y + r, x, y + r);
	c[1] = pq_bezier(x, y + r, x - k, y + r, x - r, y + k, x - r, y);
	c[2] = pq_bezier(x - r, y, x - r, y - k, x - k, y - r, x, y - r);
	c[3] = pq_bezier(x, y - r, x + k, y - r, x + r, y - k, x + r, y);
}

static void pq_trim(pq_trimmed* o, qaws_surface const* base)
{
	qaws_trim_loop l[3];
	qaws_surface_trim_desc d;
	unsigned int i;
	o->c[0] = pq_bezier(0.1, 0.1, 0.4, 0.0, 0.6, 0.3, 0.9, 0.1);
	o->c[1] = pq_bezier(0.9, 0.1, 1.0, 0.4, 0.7, 0.6, 0.9, 0.9);
	o->c[2] = pq_bezier(0.9, 0.9, 0.6, 1.0, 0.4, 0.8, 0.1, 0.9);
	o->c[3] = pq_bezier(0.1, 0.9, 0.0, 0.6, 0.3, 0.4, 0.1, 0.1);
	pq_ring(o->c + 4, 0.4, 0.45, 0.13);
	pq_ring(o->c + 8, 0.7, 0.72, 0.09);
	memset(l, 0, sizeof l);
	for (i = 0; i < 3; i++)
	{
		l[i].curves = (qaws_curve const* const*)(o->c + 4 * i);
		l[i].curve_count = 4;
		l[i].is_outer = i == 0;
	}
	memset(&d, 0, sizeof d);
	d.base = base; d.loops = l; d.loop_count = 3;
	o->s = NULL;
	TEST_ASSERT_STATUS(qaws_surface_create_trimmed(&o->s, &d));
}

static void pq_untrim(pq_trimmed* o)
{
	unsigned int i;
	qaws_surface_destroy(o->s);
	for (i = 0; i < 12; i++)
		qaws_curve_destroy(o->c[i]);
}

static double pq_ms(clock_t t) { return 1000.0 * (double)(clock() - t) / CLOCKS_PER_SEC; }

static void pq_test_trim_query(qaws_batch_executor const* ex)
{
	static qaws_vec2 p[PQ_N];
	static int in[PQ_N], in4[PQ_N];
	qaws_surface* base = pq_wavy(0, 0.3);
	pq_trimmed t;
	qaws_trim_query* q = NULL;
	unsigned int i, bad = 0, kept = 0;
	clock_t c0;
	double one, all;
	pq_trim(&t, base);
	TEST_ASSERT_STATUS(qaws_trim_query_create(&q, t.s));
	for (i = 0; i < PQ_N; i++)
	{
		p[i].x = (qaws_scalar)(1.2 * pq_rand() - 0.1); p[i].y = (qaws_scalar)(1.2 * pq_rand() - 0.1);
		if (i % 2)
		{
			/* beside a curve, from far to a rounding error */
			qaws_eval_result_2d r;
			double const off = pow(10, -(PQ_F32 ? 7 : 15) * pq_rand());
			qaws_curve_evaluate_2d(&r, t.c[i / 2 % 12], (qaws_scalar)pq_rand(), QAWS_EVAL_FLAG_POSITION);
			p[i].x = (qaws_scalar)(r.position.x + off * (pq_rand() - 0.5)); p[i].y = (qaws_scalar)(r.position.y + off * (pq_rand() - 0.5));
		}
	}
	p[0].x = (qaws_scalar)HUGE_VAL; p[1].y = (qaws_scalar)-HUGE_VAL;
	p[2].x = p[2].x * 0 / (p[2].y * 0);
	TEST_ASSERT_STATUS(qaws_trim_query_contains(in, q, p, PQ_N, NULL));
	c0 = clock();
	for (i = 0; i < 100; i++)
		qaws_trim_query_contains(in, q, p, PQ_N, NULL);
	all = pq_ms(c0) / 100;
	TEST_ASSERT_STATUS(qaws_trim_query_contains(in4, q, p, PQ_N, ex));
	TEST_ASSERT(!memcmp(in, in4, sizeof in), "trim query: the same through an executor");
	c0 = clock();
	for (i = 0; i < PQ_N; i++)
	{
		int one_in = -1;
		qaws_surface_trim_contains(&one_in, t.s, p[i].x, p[i].y);
		bad += one_in != in[i];
		kept += one_in;
	}
	one = pq_ms(c0);
	TEST_ASSERT(!bad && kept > PQ_N / 4 && kept < 3 * PQ_N / 4, "trim query: qaws_surface_trim_contains's answers");
	TEST_ASSERT(!in[0] && !in[1] && !in[2], "trim query: places that are not finite are outside");
	printf("  trim: %u places, one by one %.2f ms, prepared %.3f ms\n", PQ_N, one, all);
	TEST_ASSERT(all < one, "trim query: faster than one by one");
	/* on the curves' ends, and on a curve that sets off at no speed: no more work than elsewhere */
	{
		qaws_curve* still[2];
		qaws_trim_loop l;
		qaws_surface_trim_desc d;
		qaws_surface* s = NULL;
		int a = 0;
		still[0] = pq_bezier(0.3, 0.3, 0.3, 0.3, 0.3, 0.3, 0.8, 0.7);
		still[1] = pq_bezier(0.8, 0.7, 0.2, 0.9, 0.3, 0.3, 0.3, 0.3);
		memset(&l, 0, sizeof l); memset(&d, 0, sizeof d);
		l.curves = (qaws_curve const* const*)still; l.curve_count = 2; l.is_outer = 1;
		d.base = base; d.loops = &l; d.loop_count = 1;
		TEST_ASSERT_STATUS(qaws_surface_create_trimmed(&s, &d));
		c0 = clock();
		for (i = 0; i < 12; i++)
		{
			qaws_eval_result_2d r;
			qaws_curve_evaluate_2d(&r, t.c[i], 0, QAWS_EVAL_FLAG_POSITION);
			TEST_ASSERT_STATUS(qaws_surface_trim_contains(&a, t.s, r.position.x, r.position.y));
		}
		TEST_ASSERT_STATUS(qaws_surface_trim_contains(&a, s, (qaws_scalar)0.3, (qaws_scalar)0.3));
		TEST_ASSERT(pq_ms(c0) < 100, "trim: a place on a curve's very end answered at once");
		qaws_surface_destroy(s);
		qaws_curve_destroy(still[0]); qaws_curve_destroy(still[1]);
	}
	qaws_trim_query_destroy(q);
	TEST_ASSERT(qaws_trim_query_create(&q, base) == QAWS_STATUS_INVALID_ARGUMENT && !q, "trim query: of a surface that is not trimmed refused");
	TEST_ASSERT_STATUS(qaws_trim_query_create(&q, t.s));
	TEST_ASSERT(qaws_trim_query_contains(NULL, q, p, 1, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "trim query: no room for the answers refused");
	qaws_trim_query_destroy(q);
	pq_untrim(&t);
	qaws_surface_destroy(base);
}

#define PQ_GRID 400

static void pq_test_set(qaws_batch_executor const* ex)
{
	static qaws_vec3 dense[(PQ_GRID + 1) * (PQ_GRID + 1)];
	static qaws_scalar o[3 * 400], dir[3 * 400];
	static qaws_surface_batch_closest c[400], c4[400], w[400];
	static qaws_surface_ray_hit h[400], h4[400], hw[400];
	qaws_surface* base[2];
	qaws_surface const* s[2];
	pq_trimmed t;
	qaws_surface_batch_desc d;
	qaws_surface_set *set = NULL, *whole = NULL, *set4 = NULL;
	qaws_trim_query* q = NULL;
	unsigned int i, j, n = 0, bad_far = 0, bad_place = 0, edge = 0, through = 0, bad_ray = 0;
	double worst = 0;
	base[0] = pq_wavy(0, 0.5); base[1] = pq_wavy(-1.5, 0.2);
	pq_trim(&t, base[0]);
	TEST_ASSERT_STATUS(qaws_trim_query_create(&q, t.s));
	s[0] = t.s; s[1] = base[1];
	memset(&d, 0, sizeof d);
	d.surfaces = s; d.surface_count = 1;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&whole, &d));
	d.trims = 1;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&set, &d));
	d.executor = ex;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&set4, &d));
	for (i = 0; i <= PQ_GRID; i++)
		for (j = 0; j <= PQ_GRID; j++)
		{
			qaws_surface_eval_result r;
			int in = 0;
			qaws_scalar const u = (qaws_scalar)i / PQ_GRID, v = (qaws_scalar)j / PQ_GRID;
			qaws_vec2 at;
			at.x = u; at.y = v;
			qaws_trim_query_contains(&in, q, &at, 1, NULL);
			if (!in)
				continue;
			qaws_surface_evaluate(&r, base[0], u, v, QAWS_SURFACE_EVAL_POSITION);
			dense[n++] = r.position;
		}
	for (i = 0; i < 400; i++)
	{
		o[3 * i] = (qaws_scalar)(5 * pq_rand() - 0.5); o[3 * i + 1] = (qaws_scalar)(5 * pq_rand() - 0.5); o[3 * i + 2] = (qaws_scalar)(3 * pq_rand() - 1.5);
	}
	TEST_ASSERT_STATUS(qaws_surface_set_find_closest(c, NULL, set, o, 400, 0));
	TEST_ASSERT_STATUS(qaws_surface_set_find_closest(c4, NULL, set4, o, 400, 0));
	TEST_ASSERT_STATUS(qaws_surface_set_find_closest(w, NULL, whole, o, 400, 0));
	TEST_ASSERT(!memcmp(c, c4, sizeof c), "trimmed set: the same through an executor");
	for (i = 0; i < 400; i++)
	{
		double best = HUGE_VAL, off = HUGE_VAL;
		qaws_surface_eval_result r;
		int in = 0;
		for (j = 0; j < n; j++)
		{
			double const x = (double)dense[j].x - o[3 * i], y = (double)dense[j].y - o[3 * i + 1], z = (double)dense[j].z - o[3 * i + 2];
			double const l = x * x + y * y + z * z;
			best = l < best ? l : best;
		}
		best = sqrt(best);
		worst = fmax(worst, (double)c[i].distance - best);
		bad_far += c[i].surface != 0 || c[i].distance > best + 1e-5 || c[i].distance < best - 0.02 || c[i].distance < w[i].distance - 1e-5;
		qaws_surface_evaluate(&r, base[0], c[i].u, c[i].v, QAWS_SURFACE_EVAL_POSITION);
		bad_place += hypot(hypot((double)r.position.x - c[i].position.x, (double)r.position.y - c[i].position.y), (double)r.position.z - c[i].position.z) > (PQ_F32 ? 1e-5 : 1e-12);
		/* kept, or within a hair of a trim curve */
		qaws_surface_trim_contains(&in, t.s, c[i].u, c[i].v);
		if (!in)
		{
			for (j = 0; j < 9; j++)
			{
				int near_in = 0;
				double const e = PQ_F32 ? 1e-5 : 1e-9;
				qaws_surface_trim_contains(&near_in, t.s, (qaws_scalar)(c[i].u + e * ((int)(j % 3) - 1)), (qaws_scalar)(c[i].v + e * ((int)(j / 3) - 1)));
				if (near_in)
					off = 0;
			}
			bad_place += off != 0;
			edge++;
		}
	}
	printf("  closest of what is kept: at most %.2g farther than %u samples' nearest, %u just off a trim curve\n", worst, n, edge);
	TEST_ASSERT(!bad_far, "trimmed set: closest points as near as a dense sampling's");
	TEST_ASSERT(!bad_place, "trimmed set: closest points are kept, or on a trim curve");
	TEST_ASSERT_STATUS(qaws_surface_set_find_closest(c4, NULL, set, o, 400, (qaws_scalar)0.3));
	for (i = j = 0; i < 400; i++)
		j += (c4[i].surface == QAWS_CURVE_BATCH_NONE) != ((double)c[i].distance > 0.3);
	TEST_ASSERT(!j, "trimmed set: none past the greatest distance");
	qaws_surface_set_destroy(set); qaws_surface_set_destroy(set4); qaws_surface_set_destroy(whole);

	/* rays straight down on two sheets, the upper one trimmed */
	d.surface_count = 2; d.executor = NULL;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&set, &d));
	d.executor = ex;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&set4, &d));
	d.trims = 0;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&whole, &d));
	for (i = 0; i < 400; i++)
	{
		o[3 * i] = (qaws_scalar)(3.8 * pq_rand() + 0.1); o[3 * i + 1] = (qaws_scalar)(3.8 * pq_rand() + 0.1); o[3 * i + 2] = 3;
		dir[3 * i] = (qaws_scalar)(0.1 * pq_rand() - 0.05); dir[3 * i + 1] = 0; dir[3 * i + 2] = -1;
	}
	TEST_ASSERT_STATUS(qaws_surface_set_raycast(h, NULL, set, o, dir, 400, 0));
	TEST_ASSERT_STATUS(qaws_surface_set_raycast(h4, NULL, set4, o, dir, 400, 0));
	TEST_ASSERT_STATUS(qaws_surface_set_raycast(hw, NULL, whole, o, dir, 400, 0));
	TEST_ASSERT(!memcmp(h, h4, sizeof h), "trimmed set: rays the same through an executor");
	for (i = 0; i < 400; i++)
	{
		int in = 0;
		if (hw[i].surface != 0)
			continue;
		qaws_surface_trim_contains(&in, t.s, hw[i].u, hw[i].v);
		/* where the whole sheet's hit is kept it is the hit, else the ray goes on to the sheet below */
		bad_ray += in ? memcmp(&h[i], &hw[i], sizeof h[i]) != 0 : h[i].surface == 0;
		through += !in && h[i].surface == 1;
	}
	TEST_ASSERT(!bad_ray && through > 50, "trimmed set: rays go through what a trim took away");
	{
		/* the same with a curve through both sheets, five places in and out of the holes */
		static double const at[5][2] = { { 0.4, 0.45 }, { 0.7, 0.72 }, { 0.55, 0.6 }, { 0.02, 0.5 }, { 0.8, 0.3 } };
		qaws_curve const* lines[5];
		qaws_curve_set* cs = NULL;
		qaws_curve_batch_desc cd;
		qaws_curve_surface_batch_hit hit[32];
		unsigned int count = 0, bad = 0, want = 0;
		for (i = 0; i < 5; i++)
		{
			qaws_vec3 p[2];
			qaws_bezier_desc b;
			qaws_curve* l = NULL;
			p[0].x = p[1].x = (qaws_scalar)(4 * at[i][0]); p[0].y = p[1].y = (qaws_scalar)(4 * at[i][1]); p[0].z = 3; p[1].z = -4;
			memset(&b, 0, sizeof b);
			b.dimension = QAWS_DIMENSION_3D; b.degree = 1; b.control_points = p; b.control_point_count = 2;
			qaws_curve_create_bezier(&l, &b);
			lines[i] = l;
		}
		memset(&cd, 0, sizeof cd);
		cd.curves = lines; cd.curve_count = 5;
		TEST_ASSERT_STATUS(qaws_curve_set_create(&cs, &cd));
		TEST_ASSERT_STATUS(qaws_curve_set_find_surface_intersections(hit, &count, NULL, cs, whole, 32));
		for (i = 0; i < count; i++)
		{
			int in = 1;
			if (hit[i].surface == 0)
				qaws_surface_trim_contains(&in, t.s, hit[i].u, hit[i].v);
			want += in;
		}
		j = count;
		TEST_ASSERT_STATUS(qaws_curve_set_find_surface_intersections(hit, &count, NULL, cs, set, 32));
		for (i = 0; i < count; i++)
		{
			int in = 1;
			if (hit[i].surface == 0)
				qaws_surface_trim_contains(&in, t.s, hit[i].u, hit[i].v);
			bad += !in;
		}
		TEST_ASSERT(!bad && count == want && j == 10 && count < j, "trimmed set: curves meet only what is kept");
		qaws_curve_set_destroy(cs);
		for (i = 0; i < 5; i++)
			qaws_curve_destroy((qaws_curve*)lines[i]);
	}
	qaws_surface_set_destroy(set); qaws_surface_set_destroy(set4); qaws_surface_set_destroy(whole);
	qaws_trim_query_destroy(q);
	pq_untrim(&t);
	qaws_surface_destroy(base[0]); qaws_surface_destroy(base[1]);
}

/* a set of one flat patch, much of it taken away: nothing but the trim curves is near */
static void pq_test_flat(void)
{
	qaws_surface* base = pq_wavy(0, 0);
	qaws_surface const* s;
	pq_trimmed t;
	qaws_surface_batch_desc d;
	qaws_surface_set* set = NULL;
	qaws_surface_batch_closest c;
	qaws_scalar p[3] = { (qaws_scalar)1.6, (qaws_scalar)1.8, 1 };
	pq_trim(&t, base);
	s = t.s;
	memset(&d, 0, sizeof d);
	d.surfaces = &s; d.surface_count = 1; d.trims = 1;
	TEST_ASSERT_STATUS(qaws_surface_set_create(&set, &d));
	TEST_ASSERT_STATUS(qaws_surface_set_find_closest(&c, NULL, set, p, 1, 0));
	/* above the middle of a hole of radius about 0.13 of (u, v): as far as its nearest rim */
	{
		double best = HUGE_VAL;
		unsigned int i;
		for (i = 0; i <= 40000; i++)
		{
			qaws_eval_result_2d r;
			qaws_surface_eval_result e;
			qaws_curve_evaluate_2d(&r, t.c[4 + i % 4], (qaws_scalar)(i / 40000.0), QAWS_EVAL_FLAG_POSITION);
			qaws_surface_evaluate(&e, base, r.position.x, r.position.y, QAWS_SURFACE_EVAL_POSITION);
			best = fmin(best, hypot(hypot((double)e.position.x - p[0], (double)e.position.y - p[1]), (double)e.position.z - p[2]));
		}
		TEST_ASSERT(c.surface == 0 && fabs((double)c.distance - best) < 1e-6, "trimmed plane: a hole's rim is the nearest from above its middle");
	}
	qaws_surface_set_destroy(set);
	pq_untrim(&t);
	qaws_surface_destroy(base);
}

static int pq_same_curve(qaws_curve const* a, qaws_curve const* b, unsigned int n, unsigned int dim)
{
	qaws_scalar ca[3 * 200], cb[3 * 200], ka[210], kb[210];
	unsigned int na = 0, nb = 0, la = 0, lb = 0;
	return a && b && qaws_curve_get_control_points(ca, &na, a, 200) == QAWS_STATUS_OK && qaws_curve_get_control_points(cb, &nb, b, 200) == QAWS_STATUS_OK
		&& qaws_bspline_get_knots(ka, &la, a, 210) == QAWS_STATUS_OK && qaws_bspline_get_knots(kb, &lb, b, 210) == QAWS_STATUS_OK
		&& na == n && nb == n && la == lb && !memcmp(ca, cb, n * dim * sizeof(qaws_scalar)) && !memcmp(ka, kb, la * sizeof(qaws_scalar));
}

static void pq_test_fitter(void)
{
	static qaws_scalar data[3 * 600], params[600];
	static unsigned int const count[4][3] = { { 600, 160, 3 }, { 90, 90, 5 }, { 40, 12, 2 }, { 5, 2, 1 } };
	unsigned int k, i, dim, round, bad = 0;
	for (k = 0; k < 4; k++)
		for (dim = 2; dim <= 3; dim++)
		{
			unsigned int const m = count[k][0], n = count[k][1];
			qaws_bspline_fit_desc d;
			qaws_curve_fitter* f = NULL;
			clock_t c0;
			double one = 0, all = 0;
			for (i = 0; i < m; i++)
				params[i] = (qaws_scalar)(i == 0 ? 0 : i + 1 == m ? 1 : (i + 0.4 * pq_rand()) / m);
			memset(&d, 0, sizeof d);
			d.dimension = dim == 2 ? QAWS_DIMENSION_2D : QAWS_DIMENSION_3D;
			d.data_point_count = m; d.control_point_count = n; d.degree = count[k][2]; d.parameters = params;
			TEST_ASSERT_STATUS(qaws_curve_fitter_create(&f, &d));
			for (round = 0; round < 10; round++)
			{
				qaws_curve *a = NULL, *b = NULL;
				for (i = 0; i < dim * m; i++)
					data[i] = (qaws_scalar)(sin(0.02 * i + round) + 0.1 * pq_rand());
				d.data_points = data;
				c0 = clock();
				qaws_curve_fit_bspline(&a, &d);
				one += pq_ms(c0);
				c0 = clock();
				qaws_curve_fitter_solve(&b, f, data);
				all += pq_ms(c0);
				bad += !pq_same_curve(a, b, n, dim);
				qaws_curve_destroy(a); qaws_curve_destroy(b);
			}
			if (k == 0)
				printf("  fit of %u control points to %u points in %uD, 10 times: one by one %.1f ms, prepared %.1f ms\n", n, m, dim, one, all);
			qaws_curve_fitter_destroy(f);
		}
	TEST_ASSERT(!bad, "fitter: qaws_curve_fit_bspline's curve to the last digit");
	{
		qaws_bspline_fit_desc d;
		qaws_curve_fitter* f = NULL;
		qaws_curve* c = NULL;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_2D; d.data_point_count = 10; d.control_point_count = 5; d.degree = 3;
		TEST_ASSERT(qaws_curve_fitter_create(&f, &d) == QAWS_STATUS_INVALID_ARGUMENT && !f, "fitter: neither points nor parameters refused");
		d.data_points = data;
		TEST_ASSERT_STATUS(qaws_curve_fitter_create(&f, &d));
		TEST_ASSERT(qaws_curve_fitter_solve(&c, f, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !c, "fitter: no points refused");
		qaws_curve_fitter_destroy(f);
		d.data_points = NULL; d.parameters = params;
		TEST_ASSERT(qaws_curve_fit_bspline(&c, &d) == QAWS_STATUS_INVALID_ARGUMENT, "fit: no points refused as before");
	}
}

#define PQ_LOG 24

static void pq_test_tangent_map(qaws_batch_executor const* ex)
{
	qaws_surface* s[2];
	unsigned int k, i;
	qaws_surface_revolution_desc rd;
	qaws_arc_segment g;
	qaws_arc_desc ad;
	qaws_curve* arc = NULL;
	s[0] = pq_wavy(0, 0.3);
	/* a torus of radii 2 and 0.7 */
	memset(&g, 0, sizeof g);
	g.center[0] = 2; g.radius = (qaws_scalar)0.7; g.angle_end = (qaws_scalar)(2 * M_PI);
	memset(&ad, 0, sizeof ad);
	ad.dimension = QAWS_DIMENSION_2D; ad.segments = &g; ad.segment_count = 1;
	TEST_ASSERT_STATUS(qaws_curve_create_arc(&arc, &ad));
	memset(&rd, 0, sizeof rd);
	rd.profile = arc; rd.axis_direction.z = 1;
	s[1] = NULL;
	TEST_ASSERT_STATUS(qaws_surface_create_revolution(&s[1], &rd));
	for (k = 0; k < 2; k++)
	{
		qaws_range const ur = qaws_surface_get_u_range(s[k]), vr = qaws_surface_get_v_range(s[k]);
		qaws_vec2 p, q[PQ_LOG], a[PQ_LOG], b[PQ_LOG], b4[PQ_LOG], back[PQ_LOG];
		qaws_tangent_map* m = NULL;
		double off = 0, home = 0;
		p.x = (qaws_scalar)(ur.min_value + 0.4 * (ur.max_value - ur.min_value)); p.y = (qaws_scalar)(vr.min_value + 0.55 * (vr.max_value - vr.min_value));
		for (i = 0; i < PQ_LOG; i++)
		{
			q[i].x = (qaws_scalar)(p.x + (0.5 * pq_rand() - 0.25) * (ur.max_value - ur.min_value));
			q[i].y = (qaws_scalar)(p.y + (0.5 * pq_rand() - 0.25) * (vr.max_value - vr.min_value));
		}
		q[0] = p;
		TEST_ASSERT_STATUS(qaws_surface_log(a, s[k], p, q, PQ_LOG, 0));
		TEST_ASSERT_STATUS(qaws_tangent_map_create(&m, s[k], p, 0, 0));
		TEST_ASSERT_STATUS(qaws_tangent_map_log(b, m, q, PQ_LOG, NULL));
		TEST_ASSERT_STATUS(qaws_tangent_map_log(b4, m, q, PQ_LOG, ex));
		TEST_ASSERT(!memcmp(b, b4, sizeof b), "tangent map: the same through an executor");
		TEST_ASSERT_STATUS(qaws_tangent_map_exp(back, m, b, PQ_LOG, ex));
		for (i = 0; i < PQ_LOG; i++)
		{
			qaws_surface_eval_result x, y;
			off = fmax(off, hypot((double)a[i].x - b[i].x, (double)a[i].y - b[i].y));
			qaws_surface_evaluate(&x, s[k], q[i].x, q[i].y, QAWS_SURFACE_EVAL_POSITION);
			qaws_surface_evaluate(&y, s[k], back[i].x, back[i].y, QAWS_SURFACE_EVAL_POSITION);
			home = fmax(home, hypot(hypot((double)x.position.x - y.position.x, (double)x.position.y - y.position.y), (double)x.position.z - y.position.z));
		}
		printf("  tangent map %u: %.2g off qaws_surface_log, there and back %.2g off\n", k, off, home);
		TEST_ASSERT(off < (PQ_F32 ? 2e-3 : 1e-8), "tangent map: qaws_surface_log's coordinates");
		TEST_ASSERT(home < (PQ_F32 ? 2e-3 : 1e-8), "tangent map: there and back");
		TEST_ASSERT(b[0].x == 0 && b[0].y == 0, "tangent map: its own point at the origin");
		{
			qaws_vec2 far_way, end;
			far_way.x = 10; far_way.y = 0;
			TEST_ASSERT_STATUS(qaws_tangent_map_exp(&end, m, &far_way, 1, NULL));
			TEST_ASSERT(k == 1 || !(end.x < 1e30), "tangent map: off the surface's border");
			far_way.x = (qaws_scalar)HUGE_VAL;
			TEST_ASSERT(qaws_tangent_map_exp(&end, m, &far_way, 1, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "tangent map: not finite refused");
		}
		qaws_tangent_map_destroy(m);
		TEST_ASSERT(qaws_tangent_map_create(&m, s[k], p, -1, 0) == QAWS_STATUS_INVALID_ARGUMENT && !m, "tangent map: a negative distance refused");
	}
	qaws_surface_destroy(s[0]); qaws_surface_destroy(s[1]);
	qaws_curve_destroy(arc);
}

static void pq_test_geometry(qaws_batch_executor const* ex)
{
	static qaws_scalar u[2000], v[2000];
	static qaws_surface_geometry g[2000], g4[2000];
	static qaws_diff_validity ok[2000];
	qaws_surface* s = pq_wavy(0, 0.6);
	qaws_curve* c = pq_bezier(0, 0, 1, 2, 2, -2, 3, 1);
	unsigned int i;
	double off = 0;
	clock_t c0;
	double one, all;
	for (i = 0; i < 2000; i++)
		u[i] = (qaws_scalar)pq_rand(), v[i] = (qaws_scalar)pq_rand();
	c0 = clock();
	TEST_ASSERT_STATUS(qaws_surface_geometry_batch(g, ok, s, u, v, 2000, NULL));
	all = pq_ms(c0);
	TEST_ASSERT_STATUS(qaws_surface_geometry_batch(g4, NULL, s, u, v, 2000, ex));
	TEST_ASSERT(!memcmp(g, g4, sizeof g), "surface quantities: the same through an executor");
	c0 = clock();
	for (i = 0; i < 2000; i++)
	{
		qaws_surface_curvature_result r;
		qaws_surface_compute_principal_curvatures(&r, s, u[i], v[i]);
		off = fmax(off, fabs((double)r.gaussian - g[i].gaussian) + fabs((double)r.mean - g[i].mean) + (ok[i] == QAWS_DIFF_VALID ? fabs((double)r.kappa1 - g[i].kappa1) + fabs((double)r.kappa2 - g[i].kappa2) : 0));
	}
	one = pq_ms(c0);
	printf("  curvatures at 2000 places: %.2g off one by one's (%.2f ms and %.2f ms)\n", off, all, one);
	TEST_ASSERT(off < (PQ_F32 ? 2e-2 : 1e-10), "surface quantities: the curvatures asked one at a time");
	{
		static qaws_curve_geometry_2d q[2000];
		off = 0;
		TEST_ASSERT_STATUS(qaws_curve_geometry_batch_2d(q, ok, c, u, 2000, ex));
		for (i = 0; i < 2000; i++)
		{
			qaws_scalar k = 0, sp = 0;
			qaws_curve_compute_curvature_2d(&k, c, u[i]);
			qaws_curve_compute_speed(&sp, c, u[i]);
			off = fmax(off, fabs((double)k - q[i].curvature) + fabs((double)sp - q[i].speed));
		}
		TEST_ASSERT(off < (PQ_F32 ? 1e-3 : 1e-11), "curve quantities in 2D: curvature and speed asked one at a time");
		TEST_ASSERT(qaws_curve_geometry_batch_3d(NULL, NULL, c, u, 0, NULL) == QAWS_STATUS_INVALID_DIMENSION, "curve quantities: another dimension refused");
	}
	{
		static qaws_curve_geometry_3d q[500];
		qaws_vec3 p[4] = { { 0, 0, 0 }, { 1, 2, 0 }, { 2, 0, 2 }, { 3, 1, 1 } };
		qaws_bezier_desc b;
		qaws_curve* e = NULL;
		memset(&b, 0, sizeof b);
		b.dimension = QAWS_DIMENSION_3D; b.degree = 3; b.control_points = p; b.control_point_count = 4;
		qaws_curve_create_bezier(&e, &b);
		off = 0;
		TEST_ASSERT_STATUS(qaws_curve_geometry_batch_3d(q, NULL, e, u, 500, NULL));
		for (i = 0; i < 500; i++)
		{
			qaws_scalar k = 0, tor = 0;
			qaws_curve_compute_curvature_3d(&k, e, u[i]);
			qaws_curve_compute_torsion_3d(&tor, e, u[i]);
			off = fmax(off, fabs((double)k - q[i].curvature) + fabs((double)tor - q[i].torsion));
		}
		TEST_ASSERT(off < (PQ_F32 ? 1e-3 : 1e-11), "curve quantities in 3D: curvature and torsion asked one at a time");
		qaws_curve_destroy(e);
	}
	TEST_ASSERT(qaws_surface_geometry_batch(g, NULL, s, u, NULL, 1, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "surface quantities: no v refused");
	qaws_curve_destroy(c);
	qaws_surface_destroy(s);
}

int test_188_prepared_queries_main(void)
{
	qaws_batch_executor ex;
	ex.parallel_for = pq_parallel_for; ex.user = NULL;
	g_pass = g_fail = 0;
	printf("Test 188: prepared queries\n");
	pq_test_trim_query(&ex);
	pq_test_set(&ex);
	pq_test_flat();
	pq_test_fitter();
	pq_test_tangent_map(&ex);
	pq_test_geometry(&ex);
	printf("Passed: %d, Failed: %d\n", g_pass, g_fail);
	return g_fail;
}
