/*
 * 184_fabricate.c - slits in crossing panels, nesting on sheets (qaws_fabricate.h)
 */

#include "test_common.h"

#define FB_MAX 64

/* regions made for a test: polygons and circles, each its own region of 1 or 2 paths */
typedef struct fb_region
{
	qaws_curve* c[2];
	qaws_path_2d p[2];
	unsigned int n;
} fb_region;

static void fb_loop(fb_region* r, qaws_curve* c)
{
	r->c[r->n] = c, r->p[r->n].curves = (qaws_curve const* const*)&r->c[r->n], r->p[r->n].curve_count = 1, r->p[r->n].closed = 1, r->n++;
}

static void fb_polygon(fb_region* r, double const* xy, unsigned int n)
{
	qaws_scalar p[32];
	qaws_curve* c = NULL;
	unsigned int i;
	for (i = 0; i < 2 * n; i++)
		p[i] = (qaws_scalar)xy[i];
	TEST_ASSERT_STATUS(qaws_curve_create_polyline_2d(&c, p, n, 1));
	fb_loop(r, c);
}

static void fb_box(fb_region* r, double x0, double y0, double x1, double y1)
{
	double const p[8] = { x0, y0, x1, y0, x1, y1, x0, y1 };
	fb_polygon(r, p, 4);
}

static void fb_circle(fb_region* r, double x, double y, double radius)
{
	qaws_curve* c = NULL;
	TEST_ASSERT_STATUS(qaws_curve_create_ellipse_2d(&c, (qaws_scalar)x, (qaws_scalar)y, (qaws_scalar)radius, (qaws_scalar)radius, 0));
	fb_loop(r, c);
}

static void fb_drop(fb_region* r)
{
	unsigned int i;
	for (i = 0; i < r->n; i++)
		qaws_curve_destroy(r->c[i]);
	memset(r, 0, sizeof *r);
}

static double fb_result_area(qaws_clip_result const* r)
{
	double s = 0;
	unsigned int i;
	for (i = 0; i < qaws_clip_result_get_path_count(r); i++)
	{
		qaws_path_2d p;
		qaws_scalar a = 0;
		qaws_clip_result_get_path(&p, r, i), qaws_path_compute_area_2d(&a, &p), s += (double)a;
	}
	return s;
}

static int fb_result_inside(qaws_clip_result const* r, double x, double y)
{
	int w = 0;
	unsigned int i;
	for (i = 0; i < qaws_clip_result_get_path_count(r); i++)
	{
		qaws_path_2d p;
		qaws_vec2 q;
		int k = 0;
		q.x = (qaws_scalar)x, q.y = (qaws_scalar)y, qaws_clip_result_get_path(&p, r, i);
		if (qaws_path_compute_winding_2d(&k, &p, q) == QAWS_STATUS_OK)
			w += k;
	}
	return w != 0;
}

static qaws_vec3 fb_v3(double x, double y, double z)
{
	qaws_vec3 v;
	v.x = (qaws_scalar)x, v.y = (qaws_scalar)y, v.z = (qaws_scalar)z;
	return v;
}

static qaws_panel fb_panel(fb_region const* r, qaws_vec3 o, qaws_vec3 x, qaws_vec3 y, double t)
{
	qaws_panel p;
	memset(&p, 0, sizeof p), p.paths = r->p, p.path_count = r->n, p.origin = o, p.x_axis = x, p.y_axis = y, p.thickness = (qaws_scalar)t;
	return p;
}

static double fb_random(unsigned int* s)
{
	*s = *s * 1664525u + 1013904223u;
	return (*s >> 8) / 16777216.0;
}

static void test_slits(void)
{
	fb_region r[10] = { 0 };
	qaws_panel p[10];
	qaws_clip_result* out[10];
	qaws_slit_desc d;
	qaws_slit_report rep;
	unsigned int i, j, k, seed = 5, both = 0, met = 0, whole = 1;
	double worst;

	printf("test_slits\n");

	/* two boards crossing square: half the height cut from each, the first from its top */
	fb_box(&r[0], -2, 0, 2, 3), fb_box(&r[1], -1, 0, 2, 3);
	p[0] = fb_panel(&r[0], fb_v3(0, 0, 0), fb_v3(1, 0, 0), fb_v3(0, 0, 1), 0.2);
	p[1] = fb_panel(&r[1], fb_v3(0.5, 0, 0), fb_v3(0, 2, 0), fb_v3(0, 1, 1), 0.1);
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
	TEST_ASSERT(rep.joints == 1, "one joint");
	TEST_ASSERT(fabs(fb_result_area(out[0]) - (12 - 1.5 * 0.1)) < TEST_BOUND(1e-9, 64), "as wide as the other board");
	TEST_ASSERT(fabs(fb_result_area(out[1]) - (9 - 1.5 * 0.2)) < TEST_BOUND(1e-9, 64), "and the other as this one");
	TEST_ASSERT(!fb_result_inside(out[0], 0.5, 2.9) && !fb_result_inside(out[0], 0.46, 1.55) && fb_result_inside(out[0], 0.5, 1.45) && fb_result_inside(out[0], 0.44, 2.9), "the first open above");
	TEST_ASSERT(!fb_result_inside(out[1], 0, 0.1) && fb_result_inside(out[1], 0, 1.55), "the second below");
	qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);

	/* the other way up, with play and a gap */
	memset(&d, 0, sizeof d), d.direction = fb_v3(0, 0, -1), d.clearance = (qaws_scalar)0.02, d.gap = (qaws_scalar)0.1;
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, &d));
	TEST_ASSERT(fabs(fb_result_area(out[0]) - (12 - 1.55 * 0.12)) < TEST_BOUND(1e-9, 64) && !fb_result_inside(out[0], 0.5, 0.1), "turned over, with clearance and gap");
	qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);

	/* at 30 degrees a slit is wider */
	p[1] = fb_panel(&r[0], fb_v3(0, 0, 0), fb_v3(sqrt(0.75), 0.5, 0), fb_v3(0, 0, 1), 0.1);
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
	TEST_ASSERT(fabs(fb_result_area(out[0]) - (12 - 1.5 * (0.1 + 0.2 * sqrt(0.75)) / 0.5)) < TEST_BOUND(1e-8, 128), "a slanted crossing's width");
	qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);

	/* side by side, or out of reach: nothing cut */
	p[1] = p[0], p[1].origin.y = 1;
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
	TEST_ASSERT(rep.joints == 0 && fabs(fb_result_area(out[0]) - 12) < TEST_BOUND(1e-9, 64), "parallel panels left whole");
	qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
	p[1].y_axis = p[1].x_axis, out[0] = out[1] = (qaws_clip_result*)&d;
	TEST_ASSERT(qaws_panels_cut_slits(out, &rep, p, 2, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !out[0] && !out[1], "parallel axes refused");
	fb_drop(&r[0]), fb_drop(&r[1]);

	/* a board through one arm of a U */
	{
		double const u[16] = { -2, 0, 2, 0, 2, 3, 1, 3, 1, 1, -1, 1, -1, 3, -2, 3 }, c[16] = { 0, 0, 3, 0, 3, 1, 1, 1, 1, 2, 3, 2, 3, 3, 0, 3 };
		fb_polygon(&r[0], u, 8), fb_polygon(&r[1], c, 8), fb_box(&r[2], -1, -1, 1, 4);
		p[0] = fb_panel(&r[0], fb_v3(0, 0, 0), fb_v3(1, 0, 0), fb_v3(0, 0, 1), 0.2), p[1] = fb_panel(&r[2], fb_v3(1.5, 0, 0), fb_v3(0, 1, 0), fb_v3(0, 0, 1), 0.2);
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
		TEST_ASSERT(rep.joints == 1 && rep.blocked == 0 && fabs(fb_result_area(out[0]) - (8 - 0.2 * 1.5)) < TEST_BOUND(1e-9, 64), "a U's arm");
		qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
		/* a C lying open to the side, its two arms on one line: the board, second, is cut to the upper's middle and both arms meet it */
		p[0] = fb_panel(&r[1], fb_v3(0, 0, 0), fb_v3(1, 0, 0), fb_v3(0, 0, 1), 0.2), p[1].origin.x = 2;
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
		TEST_ASSERT(rep.joints == 2 && rep.blocked == 0, "two arms, one slit");
		TEST_ASSERT(fabs(fb_result_area(out[0]) - (7 - 0.2 * 0.5)) < TEST_BOUND(1e-9, 64) && fabs(fb_result_area(out[1]) - (10 - 0.2 * 3.5)) < TEST_BOUND(1e-9, 64), "cut up to the upper arm's middle");
		qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
		/* two such C: each arm holds the other */
		p[1] = p[0], p[1].x_axis = fb_v3(0, 1, 0), p[1].origin = fb_v3(2, -2, 0);
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
		TEST_ASSERT(rep.joints == 2 && rep.blocked == 1, "two C cannot slide together");
		TEST_ASSERT(fabs(fb_result_area(out[0]) - (7 - 0.2)) < TEST_BOUND(1e-9, 64) && qaws_clip_result_get_path_count(out[0]) == 1, "nor are they cut apart");
		qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
		fb_drop(&r[0]), fb_drop(&r[1]), fb_drop(&r[2]);
	}

	/* a panel with a waist in the slit's way, a head wide to the right over it: half way up its slit would cut the head's right side off */
	{
		double const w[16] = { -1, 0, 1, 0, 1, 1.9, 0, 1.9, 0, 2.1, 2, 2.1, 2, 3, -1, 3 };
		fb_polygon(&r[0], w, 8), fb_box(&r[1], -1, 0, 1, 3);
		p[0] = fb_panel(&r[0], fb_v3(0, 0, 0), fb_v3(1, 0, 0), fb_v3(0, 0, 1), 0.2), p[1] = fb_panel(&r[1], fb_v3(0, 0, 0), fb_v3(0, 1, 0), fb_v3(0, 0, 1), 0.2);
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
		TEST_ASSERT(rep.joints == 1 && rep.blocked == 0 && rep.cut_apart == 0 && fabs(fb_result_area(out[1]) - (6 - 0.2 * 2.55)) < TEST_BOUND(1e-9, 64), "cut past a waist");
		qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
		/* both with one: one stays whole, nothing in the same place */
		p[1].paths = r[0].p;
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 2, NULL));
		TEST_ASSERT(rep.cut_apart == 1 && rep.blocked == 0, "two waists: one cut apart");
		for (k = both = 0; k < 4000; k++)
		{
			double x = 0.199 * (fb_random(&seed) - 0.5), y = 0.199 * (fb_random(&seed) - 0.5), z = 3 * fb_random(&seed);
			both += fb_result_inside(out[0], x, z) && fb_result_inside(out[1], y, z);
		}
		TEST_ASSERT(both == 0, "and no place taken twice");
		qaws_clip_result_destroy(out[0]), qaws_clip_result_destroy(out[1]);
		fb_drop(&r[0]), fb_drop(&r[1]);
	}

	/* a torus: a ring and eight discs about its axis, half of them in a call, so that all go in from outside */
	fb_circle(&r[0], 0, 0, 1.4), fb_circle(&r[0], 0, 0, 0.6), fb_circle(&r[1], 1, 0, 0.4);
	p[0] = fb_panel(&r[0], fb_v3(0, 0, 0), fb_v3(1, 0, 0), fb_v3(0, 1, 0), 0.05), p[0].fill_rule = QAWS_FILL_EVEN_ODD;
	for (i = 0; i < 8; i++)
		p[1 + i] = fb_panel(&r[1], fb_v3(0, 0, 0), fb_v3(cos((i + 0.5) * M_PI / 4), sin((i + 0.5) * M_PI / 4), 0), fb_v3(0, 0, 1), 0.05);
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 9, NULL));
	TEST_ASSERT(rep.joints == 8 && rep.blocked == 4, "one direction leads outward for half of them");
	for (i = 0; i < 9; i++)
		qaws_clip_result_destroy(out[i]);
	{
		qaws_clip_result* last[5];
		qaws_path_2d ring[2];
		double x = 0.025, half = x * sqrt(1.96 - x * x) + 1.96 * asin(x / 1.4) - 0.05;
		memset(&d, 0, sizeof d), d.direction = fb_v3(0, 1, 0);
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 5, &d));
		TEST_ASSERT(rep.joints == 4 && rep.blocked == 0 && qaws_clip_result_get_path_count(out[0]) == 2, "the upper half of them");
		for (i = 0; i < 2; i++)
			qaws_clip_result_get_path(&ring[i], out[0], i);
		p[4] = p[0], p[4].paths = ring, p[4].fill_rule = QAWS_FILL_NON_ZERO, d.direction.y = -1;
		TEST_ASSERT_STATUS(qaws_panels_cut_slits(last, &rep, p + 4, 5, &d));
		TEST_ASSERT(rep.joints == 4 && rep.blocked == 0 && rep.cut_apart == 0, "then the lower");
		TEST_ASSERT(fabs(fb_result_area(last[0]) - (M_PI * 1.6 - 8 * half)) < TEST_BOUND(1e-6, 512), "the ring less eight slits from its middle out");
		for (i = 0; i < 5; i++)
			qaws_clip_result_destroy(out[i]), qaws_clip_result_destroy(last[i]);
	}
	fb_drop(&r[0]), fb_drop(&r[1]);

	/* a ball of discs both ways: put together, no two take the same place */
	for (i = 0; i < 10; i++)
	{
		double at = ((double)(i % 5) - 2) * 0.35, b = sqrt(1 - at * at);
		fb_circle(&r[i], 0, 0, b);
		p[i] = i < 5 ? fb_panel(&r[i], fb_v3(at, 0, 0), fb_v3(0, 1, 0), fb_v3(0, 0, 1), 0.05) : fb_panel(&r[i], fb_v3(0, at, 0), fb_v3(1, 0, 0), fb_v3(0, 0, 1), 0.05);
	}
	TEST_ASSERT_STATUS(qaws_panels_cut_slits(out, &rep, p, 10, NULL));
	TEST_ASSERT(rep.joints == 25, "all crossings");
	for (i = 0, worst = 0; i < 10; i++)
	{
		double at = ((double)(i % 5) - 2) * 0.35, want = M_PI * (1 - at * at), cut = 0;
		whole &= qaws_clip_result_get_path_count(out[i]) == 1;
		for (j = 0; j < 5; j++)
		{
			/* the area of a strip from the middle to the circle */
			double b = ((double)j - 2) * 0.35, R2 = 1 - at * at, x0 = b - 0.025, x1 = b + 0.025, R = sqrt(R2);
			if (R2 - b * b > 0)
				cut += 0.5 * (x1 * sqrt(R2 - x1 * x1) + R2 * asin(x1 / R) - x0 * sqrt(R2 - x0 * x0) - R2 * asin(x0 / R));
		}
		worst = fmax(worst, fabs(fb_result_area(out[i]) - (want - cut)));
	}
	printf("  discs: areas off by at most %.2g\n", worst);
	TEST_ASSERT(whole, "every disc in one piece");
	TEST_ASSERT(worst < TEST_BOUND(1e-6, 512), "each less its slits");
	for (k = 0; k < 20000; k++)
	{
		i = (unsigned int)(5 * fb_random(&seed)), j = (unsigned int)(5 * fb_random(&seed));
		{
			double x = ((double)i - 2) * 0.35 + 0.0499 * (fb_random(&seed) - 0.5), y = ((double)j - 2) * 0.35 + 0.0499 * (fb_random(&seed) - 0.5), z = 2 * fb_random(&seed) - 1;
			int a = fb_result_inside(out[i], y, z), b = fb_result_inside(out[5 + j], x, z);
			both += a && b, met += a || b;
		}
	}
	TEST_ASSERT(both == 0 && met > 10000, "no place taken twice");
	for (i = 0; i < 10; i++)
		qaws_clip_result_destroy(out[i]), fb_drop(&r[i]);
}

typedef struct fb_check
{
	double overlap, outside;        /* the largest area two parts share; the largest a part has outside its sheet */
	double nearest;                 /* the least distance when spread by that: 0 overlap after offsetting */
} fb_check;

/* each part placed, by curves; its area in others and out of its sheet */
static fb_check fb_verify(qaws_nest_placement const* at, unsigned int n, qaws_nest_shape const* parts, qaws_nest_shape const* sheets, unsigned int const* kind, double spread)
{
	static qaws_curve* c[FB_MAX][2];
	static qaws_path_2d p[FB_MAX][2];
	fb_check f = { 0, 0, 0 };
	unsigned int i, j, k;
	for (i = 0; i < n; i++)
		for (k = 0; k < parts[at[i].part].path_count; k++)
		{
			double co = cos((double)at[i].angle), si = sin((double)at[i].angle);
			qaws_scalar m[6];
			m[0] = (qaws_scalar)co, m[1] = (qaws_scalar)-si, m[2] = at[i].offset.x, m[3] = (qaws_scalar)si, m[4] = (qaws_scalar)co, m[5] = at[i].offset.y;
			TEST_ASSERT_STATUS(qaws_curve_transform_2d(&c[i][k], parts[at[i].part].paths[k].curves[0], m));
			p[i][k].curves = (qaws_curve const* const*)&c[i][k], p[i][k].curve_count = 1, p[i][k].closed = 1;
		}
	for (i = 0; i < n; i++)
	{
		qaws_clip_desc d;
		qaws_clip_result *r = NULL, *grown = NULL;
		qaws_path_2d q[16];
		unsigned int nq = parts[at[i].part].path_count;
		if (at[i].sheet == QAWS_NEST_NONE)
			continue;
		memset(&d, 0, sizeof d), d.subjects = p[i], d.subject_count = nq, d.clip_type = QAWS_CLIP_DIFFERENCE, d.fill_rule = QAWS_FILL_EVEN_ODD;
		d.clips = sheets[kind[at[i].sheet]].paths, d.clip_count = sheets[kind[at[i].sheet]].path_count;
		TEST_ASSERT_STATUS(qaws_clip_execute(&r, &d));
		f.outside = fmax(f.outside, fabs(fb_result_area(r))), qaws_clip_result_destroy(r), r = NULL;
		if (spread > 0)
		{
			TEST_ASSERT_STATUS(qaws_offset_paths(&grown, p[i], nq, (qaws_scalar)spread, QAWS_JOIN_ROUND, QAWS_END_POLYGON));
			nq = qaws_clip_result_get_path_count(grown), nq = nq < 16 ? nq : 16;
			for (k = 0; k < nq; k++)
				qaws_clip_result_get_path(&q[k], grown, k);
			d.subjects = q, d.subject_count = nq;
		}
		d.clip_type = QAWS_CLIP_INTERSECTION;
		for (j = 0; j < n; j++)
			if (j != i && at[j].sheet == at[i].sheet && (spread > 0 || j > i))
			{
				d.clips = p[j], d.clip_count = parts[at[j].part].path_count;
				TEST_ASSERT_STATUS(qaws_clip_execute(&r, &d));
				f.overlap = fmax(f.overlap, fabs(fb_result_area(r))), qaws_clip_result_destroy(r), r = NULL;
			}
		qaws_clip_result_destroy(grown);
	}
	for (i = 0; i < n; i++)
		for (k = 0; k < parts[at[i].part].path_count; k++)
			qaws_curve_destroy(c[i][k]);
	return f;
}

static qaws_nest_shape fb_shape(fb_region const* r, unsigned int count)
{
	qaws_nest_shape s;
	memset(&s, 0, sizeof s), s.paths = r->p, s.path_count = r->n, s.count = count;
	return s;
}

static int fb_cancel(void* user)
{
	return ++*(unsigned int*)user > 5;
}

static void test_nest(void)
{
	static double const ell[12] = { 0, 0, 3, 0, 3, 1, 1, 1, 1, 3, 0, 3 };
	static double const star[20] = { 1, 0, 0.36, 0.26, 0.31, 0.95, -0.14, 0.43, -0.81, 0.59, -0.45, 0, -0.81, -0.59, -0.14, -0.43, 0.31, -0.95, 0.36, -0.26 };
	fb_region r[4] = { 0 }, s[2] = { 0 };
	qaws_nest_shape part[4], sheet[2];
	qaws_nest_desc d;
	qaws_nest_report rep, first;
	qaws_nest_placement at[FB_MAX], again[FB_MAX];
	unsigned int const kind[4] = { 0, 0, 0, 0 };
	unsigned int i, polls = 0;
	double tol = sizeof(qaws_scalar) == 8 ? 1e-5 : 2e-4;
	fb_check f;

	printf("test_nest\n");

	/* four squares fill a sheet with nothing to spare; a fifth has no room */
	fb_box(&r[0], 5, 5, 6, 6), fb_box(&s[0], 1, 1, 3, 3);
	part[0] = fb_shape(&r[0], 5), sheet[0] = fb_shape(&s[0], 0);
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 1, 1, NULL));
	f = fb_verify(at, 5, part, sheet, kind, 0);
	TEST_ASSERT(rep.placed == 4 && rep.unplaced == 1 && rep.sheets_used == 1 && at[4].sheet == QAWS_NEST_NONE, "four of five squares");
	TEST_ASSERT(fabs((double)rep.used - 1) < 1e-6 && fabs((double)rep.height - 2) < tol, "the sheet full");
	TEST_ASSERT(f.overlap < tol && f.outside < tol, "none over another or the border");
	/* with spacing two sheets are not enough for more than one each */
	memset(&d, 0, sizeof d), d.spacing = (qaws_scalar)0.1, sheet[0].count = 2;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 1, 1, &d));
	TEST_ASSERT(rep.placed == 2 && rep.sheets_used == 2 && at[0].sheet != at[1].sheet, "one a sheet when kept apart");
	fb_drop(&r[0]), fb_drop(&s[0]);

	/* two L of area 5 into 3 x 4, one turned half round */
	fb_polygon(&r[0], ell, 6), fb_box(&s[0], 0, 0, 4, 3);
	part[0] = fb_shape(&r[0], 2), sheet[0] = fb_shape(&s[0], 0), memset(&d, 0, sizeof d), d.turns = 4;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 1, 1, &d));
	f = fb_verify(at, 2, part, sheet, kind, 0);
	TEST_ASSERT(rep.placed == 2 && f.overlap < tol && f.outside < tol, "two L one in the other");
	d.turns = 1;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 1, 1, &d));
	TEST_ASSERT(rep.placed == 1, "not without turning");
	fb_drop(&r[0]), fb_drop(&s[0]);

	/* a ring just fits its sheet, a disc the ring's hole; with a hole in the sheet's middle nothing goes there */
	fb_circle(&r[0], 0, 0, 1), fb_circle(&r[0], 0, 0, 0.6), fb_circle(&r[1], 3, 0, 0.5), fb_box(&s[0], 0, 0, 2.01, 2.01);
	part[0] = fb_shape(&r[0], 1), part[1] = fb_shape(&r[1], 1), sheet[0] = fb_shape(&s[0], 1), memset(&d, 0, sizeof d);
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 2, 1, &d));
	f = fb_verify(at, 2, part, sheet, kind, 0);
	TEST_ASSERT(rep.placed == 2 && f.overlap < tol && f.outside < tol, "a disc in a ring's hole");
	d.spacing = (qaws_scalar)0.2;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 2, 1, &d));
	TEST_ASSERT(rep.placed == 1 && at[1].sheet == QAWS_NEST_NONE, "unless it must keep away");
	fb_circle(&s[0], 1, 1, 0.5), sheet[0] = fb_shape(&s[0], 1), d.spacing = 0;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &rep, part, sheet, 2, 1, &d));
	f = fb_verify(at, 2, part, sheet, kind, 0);
	TEST_ASSERT(rep.placed == 1 && at[0].sheet == 0 && f.outside < tol, "a ring round a sheet's hole");
	fb_drop(&r[0]), fb_drop(&r[1]), fb_drop(&s[0]);

	/* a mixed lot on several sheets, kept apart */
	fb_polygon(&r[0], ell, 6), fb_polygon(&r[1], star, 10), fb_circle(&r[2], 0, 0, 0.5), fb_box(&r[3], 0, 0, 2, 0.4);
	for (i = 0; i < 4; i++)
		part[i] = fb_shape(&r[i], 4 + 2 * i);
	fb_box(&s[0], 0, 0, 6, 5), sheet[0] = fb_shape(&s[0], 4);
	memset(&d, 0, sizeof d), d.turns = 8, d.spacing = (qaws_scalar)0.05, d.margin = (qaws_scalar)0.1, d.tolerance = (qaws_scalar)5e-3;
	TEST_ASSERT_STATUS(qaws_nest_2d(at, &first, part, sheet, 4, 1, &d));
	f = fb_verify(at, 28, part, sheet, kind, 0.0499);
	printf("  28 parts: %u placed on %u sheets, %.3f high, %.1f%% used; overlap %.2g, outside %.2g\n", first.placed, first.sheets_used, (double)first.height, 100 * (double)first.used, f.overlap, f.outside);
	TEST_ASSERT(first.placed == 28 && f.overlap < tol && f.outside == 0, "a mixed lot, spaced");
	for (i = 0; i < 28; i++)
		TEST_ASSERT(at[i].part == (i < 4 ? 0u : i < 10 ? 1u : i < 18 ? 2u : 3u), "placements in the parts' order");
	TEST_ASSERT_STATUS(qaws_nest_2d(again, &rep, part, sheet, 4, 1, &d));
	TEST_ASSERT(!memcmp(at, again, 28 * sizeof *at), "the same again");
	d.iterations = 8;
	TEST_ASSERT_STATUS(qaws_nest_2d(again, &rep, part, sheet, 4, 1, &d));
	printf("  8 more orders: %u sheets, %.3f high\n", rep.sheets_used, (double)rep.height);
	TEST_ASSERT(rep.sheets_used < first.sheets_used || (rep.sheets_used == first.sheets_used && rep.height <= first.height), "more orders never worse");
	f = fb_verify(again, 28, part, sheet, kind, 0.0499);
	TEST_ASSERT(f.overlap < tol && f.outside == 0, "nor over each other");
	d.progress.cancel = fb_cancel, d.progress.user_data = &polls;
	TEST_ASSERT(qaws_nest_2d(again, &rep, part, sheet, 4, 1, &d) == QAWS_STATUS_CANCELLED, "cancelled");
	memset(&d, 0, sizeof d), d.spacing = -1;
	TEST_ASSERT(qaws_nest_2d(again, &rep, part, sheet, 4, 1, &d) == QAWS_STATUS_INVALID_ARGUMENT, "negative spacing refused");
	TEST_ASSERT(qaws_nest_2d(again, &rep, part, sheet, 4, 0, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "no sheet refused");
	for (i = 0; i < 4; i++)
		fb_drop(&r[i]);
	fb_drop(&s[0]);
}

int test_184_fabricate_main(void)
{
	g_pass = 0;
	g_fail = 0;
	test_slits();
	test_nest();
	printf("184_fabricate: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail > 0 ? 1 : 0;
}
