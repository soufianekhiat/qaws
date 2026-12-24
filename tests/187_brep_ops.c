/*
 * Test 187: operations on B-rep shells (qaws_brep_ops.h)
 *
 *   - sewing: a box, a capped tube (a face closing on itself), a sphere (its
 *     poles), a torus; their counts, closed, their volumes; an open box; faces
 *     turned the wrong way refused;
 *   - Booleans whose volumes are known: boxes meeting at a corner, a box and
 *     a tube through it or into it, a sphere and a box, two spheres, two
 *     tubes crossing, a tube through a torus's hole; for each pair the union,
 *     the intersection and both differences are closed and their volumes add
 *     up;
 *   - faces on faces: boxes side by side, one standing on another, one inside
 *     another sharing a face, equal boxes; operands apart, one inside the
 *     other;
 *   - operations on results; the inputs destroyed before the result;
 *   - a ball cut to a cube and bored along the three axes;
 *   - a solid cut by an open sheet;
 *   - faces merged: boxes joined, a solid cut in two and put together again
 *     back to the faces, edges and vertices it had;
 *   - edges rounded: boxes, a step, an L, a boss, a hole and a tube's rims,
 *     whose volumes are known, one edge at a time and round corners, inner
 *     and outer, overlapping rounds, a ball too large refused; the greatest
 *     ball that fits under a rim and beside a border accepted, a little more
 *     refused; thin plates, slots and cups; no rounded solid reaches out of
 *     its box;
 *   - faces trimmed again by their edges: a box of planes larger than it, and
 *     shells stripped of their trims, back to what they were; an edge off its
 *     face refused; an atlas of trimmed faces;
 *   - refusals.
 */

#include "test_common.h"
#include "qaws_arc.h"
#include "qaws_brep_ops.h"
#include "qaws_shell_region.h"
#include "internal/qaws_internal_brep.h"
#include "internal/qaws_internal_surface.h"
#include <math.h>
#include <string.h>

#if QAWS_SCALAR_IS_FLOAT
#define BT(d, f) (f)
#else
#define BT(d, f) (d)
#endif

#define BT_PI 3.14159265358979323846

/* surfaces and curves the shells borrow, freed at the end of a case */
static qaws_surface* bt_s[256];
static qaws_curve* bt_c[256];
static unsigned int bt_ns, bt_nc;

static void bt_done(void)
{
	while (bt_ns)
		qaws_surface_destroy(bt_s[--bt_ns]);
	while (bt_nc)
		qaws_curve_destroy(bt_c[--bt_nc]);
}

typedef struct bt_frame
{
	double o[3], x[3], y[3], z[3];
} bt_frame;

/* a frame at (ox, oy, oz) turned by a about z, then by b about x */
static bt_frame bt_turn(double ox, double oy, double oz, double a, double b)
{
	bt_frame f;
	double const ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b);
	f.o[0] = ox, f.o[1] = oy, f.o[2] = oz;
	f.x[0] = ca, f.x[1] = sa * cb, f.x[2] = sa * sb;
	f.y[0] = -sa, f.y[1] = ca * cb, f.y[2] = ca * sb;
	f.z[0] = 0, f.z[1] = -sb, f.z[2] = cb;
	return f;
}

static qaws_vec3 bt_v(bt_frame const* f, double x, double y, double z)
{
	qaws_vec3 v;
	v.x = (qaws_scalar)(f->o[0] + x * f->x[0] + y * f->y[0] + z * f->z[0]);
	v.y = (qaws_scalar)(f->o[1] + x * f->x[1] + y * f->y[1] + z * f->z[1]);
	v.z = (qaws_scalar)(f->o[2] + x * f->x[2] + y * f->y[2] + z * f->z[2]);
	return v;
}

static qaws_surface* bt_quad(bt_frame const* f, double const* a, double const* b, double const* c)
{
	qaws_surface_bilinear_desc d;
	d.p00 = bt_v(f, a[0], a[1], a[2]);
	d.p10 = bt_v(f, b[0], b[1], b[2]);
	d.p01 = bt_v(f, c[0], c[1], c[2]);
	d.p11 = bt_v(f, b[0] + c[0] - a[0], b[1] + c[1] - a[1], b[2] + c[2] - a[2]);
	qaws_surface_create_bilinear(&bt_s[bt_ns], &d);
	return bt_s[bt_ns++];
}

/* the box [0, w] x [0, d] x [0, h] of the frame: six flat faces, normals outward; n of them sewn */
static qaws_brep_shell* bt_box_n(bt_frame f, double w, double d, double h, unsigned int n)
{
	double const p[6][3][3] = { { { 0, 0, 0 }, { 0, d, 0 }, { w, 0, 0 } }, { { 0, 0, h }, { w, 0, h }, { 0, d, h } }, { { 0, 0, 0 }, { w, 0, 0 }, { 0, 0, h } },
		{ { 0, d, 0 }, { 0, d, h }, { w, d, 0 } }, { { 0, 0, 0 }, { 0, 0, h }, { 0, d, 0 } }, { { w, 0, 0 }, { w, d, 0 }, { w, 0, h } } };
	qaws_surface const* s[6];
	qaws_brep_shell* R = NULL;
	unsigned int i;
	for (i = 0; i < n; i++)
		s[i] = bt_quad(&f, p[i][0], p[i][1], p[i][2]);
	TEST_ASSERT_STATUS(qaws_brep_sew(&R, NULL, s, NULL, n, NULL));
	return R;
}

static qaws_brep_shell* bt_box(bt_frame f, double w, double d, double h)
{
	return bt_box_n(f, w, d, h, 6);
}

static qaws_surface* bt_revolve(bt_frame const* f, qaws_curve* profile)
{
	qaws_surface_revolution_desc d;
	memset(&d, 0, sizeof d);
	bt_c[bt_nc++] = profile;
	d.profile = profile;
	d.axis_origin = bt_v(f, 0, 0, 0);
	d.axis_direction.x = (qaws_scalar)f->z[0], d.axis_direction.y = (qaws_scalar)f->z[1], d.axis_direction.z = (qaws_scalar)f->z[2];
	qaws_surface_create_revolution(&bt_s[bt_ns], &d);
	return bt_s[bt_ns++];
}

static qaws_curve* bt_line(double x0, double y0, double x1, double y1)
{
	qaws_scalar p[4];
	qaws_curve* c = NULL;
	p[0] = (qaws_scalar)x0, p[1] = (qaws_scalar)y0, p[2] = (qaws_scalar)x1, p[3] = (qaws_scalar)y1;
	qaws_curve_create_polyline_2d(&c, p, 2, 0);
	return c;
}

/* faces sewn, those whose normal at their middle points towards the point c turned over */
static qaws_brep_shell* bt_sew_out(qaws_surface const* const* s, unsigned int n, double const* c)
{
	int rev[8];
	unsigned int i;
	qaws_brep_shell* R = NULL;
	for (i = 0; i < n; i++)
	{
		qaws_surface_eval_result r;
		qaws_range const u = qaws_surface_get_u_range(s[i]), v = qaws_surface_get_v_range(s[i]);
		memset(&r, 0, sizeof r);
		qaws_surface_evaluate(&r, s[i], (u.min_value + u.max_value) / 2, (v.min_value + v.max_value) / 2, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_NORMAL);
		rev[i] = ((double)r.position.x - c[0]) * r.normal.x + ((double)r.position.y - c[1]) * r.normal.y + ((double)r.position.z - c[2]) * r.normal.z < 0;
	}
	TEST_ASSERT_STATUS(qaws_brep_sew(&R, NULL, s, rev, n, NULL));
	return R;
}

/* the tube of radius r from z = 0 to h: its side, two disks (lines turned about the axis, a pole each) */
static qaws_brep_shell* bt_tube(bt_frame f, double r, double h)
{
	qaws_surface const* s[3];
	double c[3];
	unsigned int k;
	s[0] = bt_revolve(&f, bt_line(r, 0, r, h));
	s[1] = bt_revolve(&f, bt_line(0, 0, r, 0));
	s[2] = bt_revolve(&f, bt_line(0, h, r, h));
	for (k = 0; k < 3; k++)
		c[k] = f.o[k] + 0.5 * h * f.z[k];
	return bt_sew_out(s, 3, c);
}

static qaws_curve* bt_arc(double cx, double r, double a, double b)
{
	qaws_curve* c = NULL;
	qaws_arc_segment g;
	qaws_arc_desc d;
	memset(&g, 0, sizeof g);
	memset(&d, 0, sizeof d);
	g.center[0] = (qaws_scalar)cx;
	g.radius = (qaws_scalar)r;
	g.angle_start = (qaws_scalar)a;
	g.angle_end = (qaws_scalar)b;
	d.dimension = QAWS_DIMENSION_2D;
	d.segments = &g;
	d.segment_count = 1;
	qaws_curve_create_arc(&c, &d);
	return c;
}

static qaws_brep_shell* bt_ball(bt_frame f, double r)
{
	qaws_surface const* s = bt_revolve(&f, bt_arc(0, r, -0.5 * BT_PI, 0.5 * BT_PI));
	return bt_sew_out(&s, 1, f.o);
}

static double bt_volume(qaws_brep_shell const* s)
{
	qaws_scalar v = 0;
	if (!s)
		return -1;
	qaws_brep_compute_volume(&v, s);
	return (double)v;
}

static int bt_is_closed(qaws_brep_shell const* s)
{
	unsigned int flags = 0;
	qaws_brep_validate(&flags, s);
	return !(flags & (QAWS_BREP_NOT_CLOSED | QAWS_BREP_NOT_ORIENTABLE));
}

/* the union, intersection and differences of a pair: closed, their volumes adding up, the intersection's near `common`
   (negative: not known) */
static void bt_pair(char const* name, qaws_brep_shell const* a, qaws_brep_shell const* b, double common, double tol)
{
	static char const* const word[4] = { "union", "intersection", "a - b", "b - a" };
	double const va = bt_volume(a), vb = bt_volume(b);
	double v[4] = { 0, 0, 0, 0 };
	unsigned int k, bad = 0;
	char msg[256];
	for (k = 0; k < 4; k++)
	{
		qaws_brep_shell* r = NULL;
		qaws_brep_ops_report rep;
		int const swap = k == 3;
		qaws_status const st = qaws_brep_boolean(&r, &rep, swap ? b : a, swap ? a : b, k == 0 ? QAWS_BREP_UNION : k == 1 ? QAWS_BREP_INTERSECTION : QAWS_BREP_DIFFERENCE,
			NULL);
		sprintf(msg, "%s, %s: status %d", name, word[k], (int)st);
		TEST_ASSERT(st == QAWS_STATUS_OK, msg);
		if (st != QAWS_STATUS_OK)
		{
			bad = 1;
			continue;
		}
		sprintf(msg, "%s, %s: closed", name, word[k]);
		TEST_ASSERT(bt_is_closed(r), msg);
		sprintf(msg, "%s, %s: gap %.2g within %.2g", name, word[k], (double)rep.gap, (double)rep.tolerance);
		TEST_ASSERT(rep.gap <= 2 * rep.tolerance, msg);
		v[k] = bt_volume(r);
		printf("  %-28s %-12s volume %.10f, %2u faces %2u edges %2u vertices, %u cuts, %u overlaps, gap %.1e\n", name, word[k], v[k],
			qaws_brep_get_face_count(r), qaws_brep_get_edge_count(r), qaws_brep_get_vertex_count(r), rep.cut_count, rep.overlap_count, (double)rep.gap);
		qaws_brep_destroy(r);
	}
	if (bad)
		return;
	sprintf(msg, "%s: volumes add up: union %.3g, a - b %.3g, b - a %.3g off", name, v[0] + v[1] - va - vb, v[2] + v[1] - va, v[3] + v[1] - vb);
	TEST_ASSERT(fabs(v[0] + v[1] - va - vb) <= tol && fabs(v[2] + v[1] - va) <= tol && fabs(v[3] + v[1] - vb) <= tol, msg);
	if (common >= 0)
	{
		sprintf(msg, "%s: intersection %.12f, expected %.12f", name, v[1], common);
		TEST_ASSERT(fabs(v[1] - common) <= tol, msg);
	}
}

static void bt_shell(char const* name, qaws_brep_shell* s, unsigned int faces, unsigned int edges, unsigned int vertices, double volume)
{
	char msg[256];
	if (!s)
		return;
	sprintf(msg, "%s: %u faces, %u edges, %u vertices, closed %d, volume %.12f (%.12f)", name, qaws_brep_get_face_count(s), qaws_brep_get_edge_count(s),
		qaws_brep_get_vertex_count(s), bt_is_closed(s), bt_volume(s), volume);
	TEST_ASSERT(qaws_brep_get_face_count(s) == faces && qaws_brep_get_edge_count(s) == edges && qaws_brep_get_vertex_count(s) == vertices && bt_is_closed(s)
		&& fabs(bt_volume(s) - volume) < BT(1e-9, 1e-4), msg);
	qaws_brep_destroy(s);
}

static void test_sew(void)
{
	bt_frame const f = bt_turn(0.3, -0.2, 0.1, 0.4, 0.3), id = bt_turn(0, 0, 0, 0, 0);
	qaws_brep_shell* s;
	qaws_surface const* t;
	unsigned int flags = 0;
	bt_shell("box", bt_box(f, 1, 2, 3), 6, 12, 8, 6);
	bt_shell("tube", bt_tube(f, 0.5, 2), 3, 5, 4, BT_PI * 0.5);
	bt_shell("ball", bt_ball(f, 1.2), 1, 1, 2, 4 * BT_PI / 3 * 1.728);
	t = bt_revolve(&f, bt_arc(1, 0.3, 0, 2 * BT_PI));
	s = NULL;
	{
		int turned;
		for (turned = 0; turned < 2 && !s; turned++)
			TEST_ASSERT_STATUS(qaws_brep_sew(&s, NULL, &t, &turned, 1, NULL));
	}
	bt_shell("torus", s, 1, 2, 1, 2 * BT_PI * BT_PI * 0.09);
	s = bt_box_n(id, 1, 1, 1, 5);
	TEST_ASSERT(s && qaws_brep_get_edge_count(s) == 12 && !bt_is_closed(s), "open box: 12 edges, not closed");
	qaws_brep_destroy(s);
	{
		/* one face of a box turned: two faces run the same way along its edges */
		qaws_surface const* q[2];
		int const rev[2] = { 0, 1 };
		q[0] = bt_s[bt_ns - 1], q[1] = bt_s[bt_ns - 2];
		TEST_ASSERT(qaws_brep_sew(&s, NULL, q, rev, 2, NULL) == QAWS_STATUS_INVALID_TOPOLOGY || (qaws_brep_validate(&flags, s), flags), "faces turned opposite ways");
		qaws_brep_destroy(s);
	}
	bt_done();
}

static void test_boxes(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	qaws_brep_shell* a = bt_box(id, 1, 1, 1);
	struct { char const* name; bt_frame f; double w, d, h, common; } const c[] = {
		{ "boxes at a corner", { { 0.5, 0.6, 0.7 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 1, 1, 1, 0.5 * 0.4 * 0.3 },
		{ "box through a box", { { 0.25, 0.25, -0.5 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 0.5, 2, 0.25 },
		{ "box into a box", { { 0.25, 0.25, 0.5 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 0.5, 2, 0.125 },
		{ "box inside a box", { { 0.25, 0.25, 0.25 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 0.5, 0.5, 0.125 },
		{ "boxes apart", { { 1.5, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 1, 1, 1, 0 },
		{ "boxes side by side", { { 1, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 1, 1, 1, 0 },
		{ "a box on a box", { { 0.25, 0.25, 1 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 0.5, 1, 0 },
		{ "boxes sharing half a side", { { 1, 0.5, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 1, 1, 1, 0 },
		{ "a box in a box's corner", { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 0.5, 0.5, 0.125 },
		{ "a slot flush at both ends", { { 0.25, -0.5, 0.5 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 0.5, 2, 0.5, 0.25 },
		{ "equal boxes", { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } }, 1, 1, 1, 1 },
	};
	unsigned int i;
	for (i = 0; i < sizeof c / sizeof c[0]; i++)
	{
		qaws_brep_shell* b = bt_box(c[i].f, c[i].w, c[i].d, c[i].h);
		bt_pair(c[i].name, a, b, c[i].common, BT(1e-10, 1e-5));
		qaws_brep_destroy(b);
	}
	{
		qaws_brep_shell* b = bt_box(bt_turn(0.4, 0.3, -0.2, 0.7, 0.5), 1.1, 0.8, 0.9);
		bt_pair("a turned box", a, b, -1, BT(1e-10, 1e-5));
		qaws_brep_destroy(b);
	}
	qaws_brep_destroy(a);
	bt_done();
}

static void test_round(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	qaws_brep_shell *a, *b;
	double const r = 0.3;
	a = bt_box(id, 1, 1, 1);
	b = bt_tube(bt_turn(0.5, 0.5, -0.5, 0.3, 0), r, 2);
	bt_pair("tube through a box", a, b, BT_PI * r * r, BT(1e-8, 1e-4));
	qaws_brep_destroy(b);
	b = bt_tube(bt_turn(0.5, 0.5, 0.5, 0.3, 0), r, 2);
	bt_pair("tube into a box", a, b, BT_PI * r * r * 0.5, BT(1e-8, 1e-4));
	qaws_brep_destroy(b);
	b = bt_tube(bt_turn(0.5, 0.5, 1, 0.3, 0), r, 1);
	bt_pair("tube on a box", a, b, 0, BT(1e-8, 1e-4));
	qaws_brep_destroy(b);
	b = bt_tube(bt_turn(0.5, 0.5, 0.2, 0.3, 0.6), r, 2);
	bt_pair("slanted tube", a, b, -1, BT(1e-7, 1e-4));
	qaws_brep_destroy(b);
	b = bt_tube(bt_turn(1, 0.5, -0.5, 0, 0), r, 2);
	bt_pair("half a tube in a box", a, b, 0.5 * BT_PI * r * r, BT(1e-8, 1e-4));
	qaws_brep_destroy(b);
	b = bt_ball(bt_turn(1, 1, 1, 0.2, 0.3), 0.6);
	bt_pair("ball at a box's corner", a, b, 4 * BT_PI / 3 * 0.216 / 8, BT(1e-7, 1e-4));
	qaws_brep_destroy(b);
	b = bt_ball(bt_turn(0.5, 0.5, 0.5, 0.2, 0.3), 0.6);
	bt_pair("ball out of a box's sides", a, b, 4 * BT_PI / 3 * 0.216 - 6 * BT_PI * 0.01 * (3 * 0.6 - 0.1) / 3, BT(1e-7, 1e-4));
	qaws_brep_destroy(b);
	qaws_brep_destroy(a);
	a = bt_ball(bt_turn(0, 0, 0, 0, 0), 1);
	b = bt_ball(bt_turn(0.8, 0.1, 0.2, 0.5, 0.7), 0.7);
	{
		double const d = sqrt(0.69), R = 1, s = 0.7;
		bt_pair("two balls", a, b, BT_PI * (R + s - d) * (R + s - d) * (d * d + 2 * d * s - 3 * s * s + 2 * d * R + 6 * s * R - 3 * R * R) / (12 * d), BT(1e-7, 1e-4));
	}
	qaws_brep_destroy(b);
	b = bt_box(bt_turn(0, -2, -2, 0, 0), 4, 4, 4);
	bt_pair("ball halved through its poles", a, b, 2 * BT_PI / 3, BT(1e-7, 1e-4));
	qaws_brep_destroy(b);
	qaws_brep_destroy(a);
	a = bt_tube(bt_turn(0, 0, -1, 0.3, 0), 0.4, 2);
	b = bt_tube(bt_turn(0, 1, 0, 0.2, 0.5 * BT_PI), 0.3, 2);
	bt_pair("two tubes across", a, b, -1, BT(1e-7, 1e-4));
	qaws_brep_destroy(b);
	qaws_brep_destroy(a);
	bt_done();
}

static void test_chain(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	qaws_brep_shell* s = bt_box(id, 3, 3, 1);
	double want = 9;
	unsigned int i, j, bad = 0;
	char msg[128];
	/* a plate drilled nine times: each result the next operand, the operands gone */
	for (i = 0; i < 3; i++)
		for (j = 0; j < 3; j++)
		{
			qaws_brep_shell *b = bt_tube(bt_turn(0.5 + i, 0.5 + j, -0.5, 0.1 * i, 0), 0.3, 2), *r = NULL;
			bad += qaws_brep_boolean(&r, NULL, s, b, QAWS_BREP_DIFFERENCE, NULL) != QAWS_STATUS_OK;
			qaws_brep_destroy(b);
			qaws_brep_destroy(s);
			s = r;
			if (!s)
				break;
			want -= BT_PI * 0.09;
		}
	sprintf(msg, "drilled plate: %u refused, volume %.10f, expected %.10f", bad, bt_volume(s), want);
	printf("  %s\n", msg);
	TEST_ASSERT(!bad && fabs(bt_volume(s) - want) < BT(1e-7, 1e-3), msg);
	qaws_brep_destroy(s);
	bt_done();
}

static void test_sheet(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0), t = bt_turn(-1, -1, 0.5, 0, 0.2);
	double const p[3][3] = { { 0, 0, 0 }, { 3, 0, 0 }, { 0, 3, 0 } };
	qaws_surface const* q = bt_quad(&t, p[0], p[1], p[2]);
	qaws_brep_shell *a = bt_box(id, 1, 1, 1), *b = NULL, *front = NULL, *back = NULL;
	char msg[128];
	TEST_ASSERT_STATUS(qaws_brep_sew(&b, NULL, &q, NULL, 1, NULL));
	TEST_ASSERT_STATUS(qaws_brep_boolean(&front, NULL, a, b, QAWS_BREP_DIFFERENCE, NULL));
	TEST_ASSERT_STATUS(qaws_brep_boolean(&back, NULL, a, b, QAWS_BREP_INTERSECTION, NULL));
	/* the sheet is z = 0.5 + tan(0.2) (y + 1): its height over the box's middle */
	{
		double const h = 0.5 + tan(0.2) * 1.5;
		sprintf(msg, "box cut by a sheet: %.12f above, %.12f below (%.12f)", bt_volume(front), bt_volume(back), h);
		printf("  %s\n", msg);
		TEST_ASSERT(front && back && fabs(bt_volume(back) - h) < BT(1e-10, 1e-5) && fabs(bt_volume(front) - (1 - h)) < BT(1e-10, 1e-5) && bt_is_closed(front) && bt_is_closed(back), msg);
	}
	qaws_brep_destroy(front);
	TEST_ASSERT(qaws_brep_boolean(&front, NULL, a, b, QAWS_BREP_UNION, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !front, "union with a sheet refused");
	TEST_ASSERT(qaws_brep_boolean(&front, NULL, b, a, QAWS_BREP_DIFFERENCE, NULL) == QAWS_STATUS_INVALID_TOPOLOGY && !front, "a sheet as the first operand refused");
	TEST_ASSERT(qaws_brep_boolean(&front, NULL, a, NULL, QAWS_BREP_DIFFERENCE, NULL) == QAWS_STATUS_INVALID_ARGUMENT, "no second operand refused");
	qaws_brep_destroy(b);
	/* a sheet too small to go through */
	{
		bt_frame const g = bt_turn(0.2, 0.2, 0.5, 0, 0);
		double const w[3][3] = { { 0, 0, 0 }, { 3, 0, 0 }, { 0, 0.3, 0 } };
		q = bt_quad(&g, w[0], w[1], w[2]);
		TEST_ASSERT_STATUS(qaws_brep_sew(&b, NULL, &q, NULL, 1, NULL));
		TEST_ASSERT(qaws_brep_boolean(&front, NULL, a, b, QAWS_BREP_DIFFERENCE, NULL) == QAWS_STATUS_INVALID_TOPOLOGY && !front, "a sheet ending inside refused");
	}
	qaws_brep_destroy(b);
	qaws_brep_destroy(back);
	qaws_brep_destroy(a);
	bt_done();
}

/* a ball cut to a cube, bored through along the three axes: the bores' circles start on the tubes' own seams */
static void test_bored(void)
{
	double const r = 0.55, h = 0.32, cube = 4 * BT_PI / 3 * 1.32 * 1.32 * 1.32 - 6 * BT_PI * h * h * (3 * 1.32 - h) / 3;
	/* three tubes of length 2 less what they share: each pair 16 r^3 / 3, all three 8 (2 - sqrt 2) r^3 */
	double const bores = 3 * 2 * BT_PI * r * r - 3 * 16 * r * r * r / 3 + 8 * (2 - sqrt(2.0)) * r * r * r;
	qaws_brep_shell* s = NULL;
	unsigned int k;
	char msg[160];
	{
		qaws_brep_shell *a = bt_box(bt_turn(-1, -1, -1, 0, 0), 2, 2, 2), *b = bt_ball(bt_turn(0, 0, 0, 0.3, 0), 1.32);
		TEST_ASSERT_STATUS(qaws_brep_boolean(&s, NULL, a, b, QAWS_BREP_INTERSECTION, NULL));
		qaws_brep_destroy(a);
		qaws_brep_destroy(b);
	}
	for (k = 0; k < 3 && s; k++)
	{
		bt_frame f;
		qaws_brep_shell *b, *d = NULL;
		memset(&f, 0, sizeof f);
		f.x[(k + 1) % 3] = f.y[(k + 2) % 3] = f.z[k] = 1, f.o[k] = -2;
		b = bt_tube(f, r, 4);
		TEST_ASSERT_STATUS(qaws_brep_boolean(&d, NULL, s, b, QAWS_BREP_DIFFERENCE, NULL));
		qaws_brep_destroy(s);
		qaws_brep_destroy(b);
		s = d;
	}
	sprintf(msg, "bored ball in a cube: volume %.10f, expected %.10f", s ? bt_volume(s) : -1, cube - bores);
	printf("  %s\n", msg);
	TEST_ASSERT(s && bt_is_closed(s) && fabs(bt_volume(s) - (cube - bores)) < BT(1e-7, 1e-3), msg);
	qaws_brep_destroy(s);
	bt_done();
}

static void bt_merged(char const* name, qaws_brep_shell* s, unsigned int faces, unsigned int edges, unsigned int vertices)
{
	qaws_brep_shell* m = NULL;
	double const v = bt_volume(s);
	char msg[256];
	qaws_status const st = qaws_brep_merge_faces(&m, NULL, s, NULL);
	sprintf(msg, "%s merged: status %d", name, (int)st);
	TEST_ASSERT(st == QAWS_STATUS_OK, msg);
	if (m)
	{
		sprintf(msg, "%s merged: %u -> %u faces, %u -> %u edges, %u -> %u vertices, volume %.3g off", name, qaws_brep_get_face_count(s),
			qaws_brep_get_face_count(m), qaws_brep_get_edge_count(s), qaws_brep_get_edge_count(m), qaws_brep_get_vertex_count(s), qaws_brep_get_vertex_count(m),
			bt_volume(m) - v);
		printf("  %s\n", msg);
		TEST_ASSERT(qaws_brep_get_face_count(m) == faces && qaws_brep_get_edge_count(m) == edges && qaws_brep_get_vertex_count(m) == vertices
			&& bt_is_closed(m) && fabs(bt_volume(m) - v) < BT(1e-9, 1e-4), msg);
	}
	qaws_brep_destroy(s);
	qaws_brep_destroy(m);
}

static qaws_brep_shell* bt_bool(qaws_brep_shell* a, qaws_brep_shell* b, qaws_brep_boolean_type type)
{
	qaws_brep_shell* r = NULL;
	TEST_ASSERT_STATUS(qaws_brep_boolean(&r, NULL, a, b, type, NULL));
	qaws_brep_destroy(a);
	qaws_brep_destroy(b);
	return r;
}

static void test_merge(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0), t = bt_turn(0.2, 0.3, 0.4, 0.5, 0.6);
	bt_frame g = t;
	unsigned int k;
	bt_merged("a box alone", bt_box(t, 1, 2, 3), 6, 12, 8);
	/* a bar of two boxes; an L of two */
	for (k = 0; k < 3; k++)
		g.o[k] += t.x[k];
	bt_merged("a bar of two boxes", bt_bool(bt_box(t, 1, 1, 1), bt_box(g, 1, 1, 1), QAWS_BREP_UNION), 6, 12, 8);
	bt_merged("an L of two boxes", bt_bool(bt_box(id, 1, 1, 1), bt_box(bt_turn(1, 0, 0, 0, 0), 1, 1, 0.5), QAWS_BREP_UNION), 8, 18, 12);
	/* a box cut in two and put together again; with a tube through the cut */
	{
		qaws_brep_shell *a = bt_box(id, 1, 1, 1), *b = bt_box(bt_turn(0.4, -1, -1, 0, 0), 3, 3, 3), *l = NULL, *r = NULL;
		TEST_ASSERT_STATUS(qaws_brep_boolean(&l, NULL, a, b, QAWS_BREP_DIFFERENCE, NULL));
		TEST_ASSERT_STATUS(qaws_brep_boolean(&r, NULL, a, b, QAWS_BREP_INTERSECTION, NULL));
		qaws_brep_destroy(a);
		qaws_brep_destroy(b);
		bt_merged("halves put together", bt_bool(l, r, QAWS_BREP_UNION), 6, 12, 8);
	}
	{
		qaws_brep_shell *a = bt_bool(bt_box(id, 1, 1, 1), bt_tube(bt_turn(0.5, 0.5, -1, 0.4, 0), 0.3, 3), QAWS_BREP_DIFFERENCE);
		qaws_brep_shell *b = bt_box(bt_turn(0.4, -1, -1, 0, 0), 3, 3, 3), *l = NULL, *r = NULL;
		TEST_ASSERT_STATUS(qaws_brep_boolean(&l, NULL, a, b, QAWS_BREP_DIFFERENCE, NULL));
		TEST_ASSERT_STATUS(qaws_brep_boolean(&r, NULL, a, b, QAWS_BREP_INTERSECTION, NULL));
		qaws_brep_destroy(a);
		qaws_brep_destroy(b);
		bt_merged("a holed box's halves", bt_bool(l, r, QAWS_BREP_UNION), 7, 15, 10);
	}
	bt_done();
}

/* what a disc of radius r has farther than d from its centre one way; what two discs at distance d share */
static double bt_segment(double r, double d)
{
	return r * r * acos(d / r) - d * sqrt(r * r - d * d);
}
static double bt_lens(double r, double q, double d)
{
	double const at = (d * d + r * r - q * q) / (2 * d);
	return bt_segment(r, at) + bt_segment(q, d - at);
}

/* solids lined up with each other: walls and rims through the poles of the caps and balls of the other, seams on its
   faces, sides touching it at their ends */
static void test_aligned(void)
{
	static double const at[9][2][5] = {
		{ { -0.5, 0.5, 0.5, 0.375, 0.65 }, { -0.5, 0.25, -0.25, 0.25, 1.3 } }, { { 0.5, 0.25, 0.5, 0.625, 1.3 }, { 0.25, -0.25, 0.5, 0.375, 1.3 } },
		{ { -0.5, -0.25, -0.5, 0.5, 0.975 }, { -0.25, 0.25, -0.5, 0.625, 1.3 } }, { { 0.5, -0.25, 0.25, 0.625, 1.3 }, { 0.25, -0.25, 0.25, 0.25, 0.975 } },
		{ { 0.5, 0, 0, 0.75, 0 }, { 0, -0.5, 0.25, 0.625, 1.625 } }, { { 0.5, -0.5, 0.5, 0.45, 0 }, { 0.5, 0, -0.25, 0.5, 1.3 } },
		{ { -0.25, -0.25, 0, 0.6, 0 }, { 0.25, -0.25, 0, 0.5, 1.625 } }, { { -0.5, 0, -0.5, 0, 0.75 }, { -0.5, 0.5, -0.5, 0.5, 0.65 } },
		{ { 0.25, -0.5, -0.25, 0, 1 }, { 0.5, -0.5, -0.25, 0.375, 1.3 } } };
	static char const* const name[9] = { "a rim through a cap's pole", "a wall by a cap's pole", "two tubes on one floor", "a tube in a tube, on its pole",
		"a ball by a tube's rim", "a ball's poles on a wall", "a ball half in a tube", "a box's corner on a wall", "a cap's pole on a side" };
	double common[9];
	unsigned int i;
	common[0] = 0.55 * bt_lens(0.375, 0.25, 0.25);
	common[1] = 1.3 * bt_lens(0.625, 0.375, sqrt(0.3125));
	common[2] = 0.975 * bt_lens(0.5, 0.625, sqrt(0.3125));
	common[3] = 0.975 * BT_PI * 0.0625;
	common[4] = common[5] = common[6] = -1;
	common[7] = 0.65 * 0.5 * (BT_PI * 0.25 - bt_segment(0.5, 0.25));
	common[8] = 0.75 * 0.5 * (BT_PI * 0.140625 - bt_segment(0.375, 0.25));
	for (i = 0; i < 9; i++)
	{
		double const *p = at[i][0], *q = at[i][1];
		bt_frame const f = bt_turn(p[0], p[1], p[2], 0, 0), g = bt_turn(q[0], q[1], q[2], 0, 0);
		qaws_brep_shell* a = i < 4 ? bt_tube(f, p[3], p[4]) : i < 7 ? bt_ball(f, p[3]) : i == 7 ? bt_box(f, 0.75, 0.75, 0.75) : bt_box(f, 0.75, 1, 0.75);
		qaws_brep_shell* b = bt_tube(g, q[3], q[4]);
		bt_pair(name[i], a, b, common[i], BT(1e-7, 1e-3));
		qaws_brep_destroy(a);
		qaws_brep_destroy(b);
		bt_done();
	}
	/* touching along a line that is no side of either: refused where it is seen, else both as they are */
	{
		qaws_brep_shell *a = bt_box(bt_turn(0, 0, 0, 0, 0), 1, 1, 1), *b = bt_tube(bt_turn(1.25, 0.5, 0, 0, 0), 0.25, 1), *r = NULL;
		qaws_status const st = qaws_brep_boolean(&r, NULL, a, b, QAWS_BREP_UNION, NULL);
		TEST_ASSERT(r ? st == QAWS_STATUS_OK && fabs(bt_volume(r) - 1 - BT_PI * 0.0625) <= BT(1e-7, 1e-4) : st == QAWS_STATUS_INVALID_TOPOLOGY,
			"a tube touching a box: both or refused");
		qaws_brep_destroy(r);
		r = NULL;
		TEST_ASSERT_STATUS(qaws_brep_boolean(&r, NULL, a, b, QAWS_BREP_DIFFERENCE, NULL));
		TEST_ASSERT(fabs(bt_volume(r) - 1) <= BT(1e-7, 1e-4), "a tube touching a box: the box is left");
		qaws_brep_destroy(r);
		qaws_brep_destroy(a);
		qaws_brep_destroy(b);
		bt_done();
	}
}

/* the edges between two faces with both ends in the box from p to q */
static unsigned int bt_pick(unsigned int* out, qaws_brep_shell const* s, double const* p, double const* q)
{
	unsigned int i, k, n = 0;
	for (i = 0; i < qaws_brep_get_edge_count(s); i++)
	{
		unsigned int v[2], f[2];
		int in = 1;
		qaws_brep_get_edge_vertices(&v[0], &v[1], s, i);
		qaws_brep_get_edge_faces(&f[0], &f[1], s, i);
		for (k = 0; k < 2; k++)
		{
			qaws_vec3 x;
			double const e = 1e-4;
			qaws_brep_get_vertex_position(&x, s, v[k]);
			in = in && x.x > p[0] - e && x.x < q[0] + e && x.y > p[1] - e && x.y < q[1] + e && x.z > p[2] - e && x.z < q[2] + e;
		}
		if (in && f[0] != f[1])
			out[n++] = i;
	}
	return n;
}

/* the shell with its trims dropped: whole surfaces, and its edges in space */
static qaws_brep_shell* bt_stripped(qaws_brep_shell const* s)
{
	qaws_brep_shell* o = NULL;
	unsigned int i, k, n, id;
	TEST_ASSERT_STATUS(qaws_brep_create(&o));
	for (i = 0; i < qaws_brep_get_vertex_count(s); i++)
	{
		qaws_vec3 x;
		qaws_brep_get_vertex_position(&x, s, i);
		qaws_brep_add_vertex(&id, o, x);
	}
	for (i = 0; i < qaws_brep_get_edge_count(s); i++)
	{
		qaws_brep_edge_desc d;
		qaws_brep_get_edge_vertices(&d.v_start, &d.v_end, s, i);
		d.curve_3d = qaws_internal_brep_edge_curve(s, i);
		qaws_brep_add_edge(&id, o, &d);
	}
	for (i = 0; i < qaws_brep_get_face_count(s); i++)
	{
		unsigned int e[64];
		int turn[64];
		qaws_brep_face_desc d;
		qaws_surface const* base;
		qaws_brep_get_face_surface(&d.surface, s, i);
		base = qaws_internal_trim_base(d.surface);
		d.surface = base ? base : d.surface;
		d.is_reversed = qaws_internal_brep_face_reversed(s, i);
		qaws_brep_get_face_edges(e, &n, s, 64, i);
		for (k = 0; k < n; k++)
		{
			unsigned int f[2], j;
			qaws_brep_get_edge_faces(&f[0], &f[1], s, e[k]);
			turn[k] = f[0] == i ? 1 : -1;
			for (j = 0; j < k; j++)
				turn[k] = e[j] == e[k] ? -turn[j] : turn[k];
		}
		TEST_ASSERT_STATUS(qaws_brep_add_face(&id, o, e, turn, n, &d));
	}
	return o;
}

/* its trims made again from its edges alone: the same shell */
static void bt_rebuilt(char const* name, qaws_brep_shell const* s)
{
	qaws_brep_shell *bare = bt_stripped(s), *o = NULL;
	qaws_status const st = qaws_brep_rebuild_trims(&o, NULL, bare, NULL);
	double const off = o ? bt_volume(o) - bt_volume(s) : HUGE_VAL;
	printf("  %s, trims rebuilt: status %d, %u of %u faces, %u of %u edges, volume %.3g off\n", name, (int)st, o ? qaws_brep_get_face_count(o) : 0,
		qaws_brep_get_face_count(s), o ? qaws_brep_get_edge_count(o) : 0, qaws_brep_get_edge_count(s), off);
	TEST_ASSERT(o && bt_is_closed(o) && qaws_brep_get_face_count(o) == qaws_brep_get_face_count(s)
		&& (QAWS_SCALAR_IS_FLOAT || qaws_brep_get_edge_count(o) == qaws_brep_get_edge_count(s)) && fabs(off) <= BT(1e-7, 1e-3), "trims rebuilt");
	qaws_brep_destroy(o);
	qaws_brep_destroy(bare);
}

/* the box of the shell's faces, by samples of their sides and inside them */
static void bt_extent(double* lo, double* hi, qaws_brep_shell const* s)
{
	static double q[4 * 33 * 256 + 33 * 33][2], to[4 * 33 * 256][2];
	unsigned int f, l, c, i, j, k;
	for (k = 0; k < 3; k++)
		lo[k] = 1e30, hi[k] = -1e30;
	for (f = 0; f < qaws_brep_get_face_count(s); f++)
	{
		qaws_surface const *g = NULL, *b;
		qaws_range u, v;
		unsigned int n = 0, sides;
		qaws_brep_get_face_surface(&g, s, f);
		b = qaws_internal_trim_base(g);
		b = b ? b : g;
		u = qaws_surface_get_u_range(b), v = qaws_surface_get_v_range(b);
		for (l = 0; l < qaws_internal_trim_loop_count(g); l++)
		{
			unsigned int m = 0;
			int out = 0;
			qaws_curve const* const* cv = qaws_internal_trim_loop(&m, &out, g, l);
			for (c = 0; c < m && n + 256 <= 4 * 33 * 256; c++)
				for (i = 0; i < 256; i++, n++)
				{
					qaws_range const t = qaws_curve_get_parameter_range(cv[c]);
					double p[2][2];
					for (k = 0; k < 2; k++)
					{
						qaws_eval_result_2d e;
						memset(&e, 0, sizeof e);
						qaws_curve_evaluate_2d(&e, cv[c], t.min_value + (t.max_value - t.min_value) * (qaws_scalar)(i + k) / 256, QAWS_EVAL_FLAG_POSITION);
						p[k][0] = e.position.x, p[k][1] = e.position.y;
					}
					q[n][0] = p[0][0], q[n][1] = p[0][1];
					to[n][0] = p[1][0], to[n][1] = p[1][1];
				}
		}
		sides = n;
		for (i = 0; i < 33; i++)
			for (j = 0; j < 33; j++)
			{
				double const x = u.min_value + (u.max_value - u.min_value) * i / 32.0, y = v.min_value + (v.max_value - v.min_value) * j / 32.0;
				int in = !sides;
				for (k = 0; k < sides; k++)
					if ((q[k][1] <= y) != (to[k][1] <= y) && q[k][0] + (y - q[k][1]) / (to[k][1] - q[k][1]) * (to[k][0] - q[k][0]) < x)
						in = !in;
				if (in)
					q[n][0] = x, q[n][1] = y, n++;
			}
		for (i = 0; i < n; i++)
		{
			qaws_surface_eval_result x;
			memset(&x, 0, sizeof x);
			qaws_surface_evaluate(&x, b, (qaws_scalar)q[i][0], (qaws_scalar)q[i][1], QAWS_SURFACE_EVAL_POSITION);
			for (j = 0; j < 3; j++)
			{
				double const y = j == 0 ? x.position.x : j == 1 ? x.position.y : x.position.z;
				lo[j] = y < lo[j] ? y : lo[j], hi[j] = y > hi[j] ? y : hi[j];
			}
		}
	}
}

/* rounding takes off outside and fills inside: nothing of o reaches out of the box of s */
static int bt_within(qaws_brep_shell const* o, qaws_brep_shell const* s)
{
	double a[2][3], b[2][3];
	unsigned int k;
	int in = 1;
	bt_extent(a[0], a[1], o), bt_extent(b[0], b[1], s);
	for (k = 0; k < 3; k++)
		in = in && a[0][k] >= b[0][k] - BT(1e-4, 1e-3) && a[1][k] <= b[1][k] + BT(1e-4, 1e-3);
	return in;
}

static qaws_brep_shell* bt_round(char const* name, qaws_brep_shell const* s, double const* p, double const* q, double radius, unsigned int faces, double volume)
{
	unsigned int e[64];
	unsigned int const n = bt_pick(e, s, p, q);
	qaws_brep_shell* o = NULL;
	qaws_status const st = qaws_brep_fillet(&o, NULL, s, e, n, (qaws_scalar)radius, NULL);
	double const off = o ? bt_volume(o) - volume : HUGE_VAL;
	printf("  %s: %u edges, status %d, %u faces, volume %.3g off\n", name, n, (int)st, o ? qaws_brep_get_face_count(o) : 0, off);
	TEST_ASSERT(o && bt_is_closed(o) && qaws_brep_get_face_count(o) == faces && fabs(off) <= BT(1e-7, 1e-4), "edges rounded");
	TEST_ASSERT(o && bt_within(o, s), "a rounded solid stays in its box");
	return o;
}

static void test_fillet(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	double const r = 0.1, a = (1 - BT_PI / 4) * r * r;                 /* what a round takes off a right angle's section */
	double const g = r * r * r * (5.0 / 3 - BT_PI / 2);                /* what two rounds share at a corner */
	double const out = (r * r * (0.3 - r / 2) - BT_PI / 4 * r * r * (0.3 - r + 4 * r / (3 * BT_PI))) / a;    /* that section's middle from the */
	double const in = (r * r * (0.3 + r / 2) - BT_PI / 4 * r * r * (0.3 + r - 4 * r / (3 * BT_PI))) / a;     /* axis of a tube of radius 0.3 */
	double const c = 1 - 2 * r;
	double const top[2][3] = { { 0, 0, 1 }, { 1, 1, 1 } }, all[2][3] = { { 0, 0, 0 }, { 1, 1, 1 } }, foot[2][3] = { { 0.1, 0.1, 1 }, { 0.9, 0.9, 1 } },
		rim[2][3] = { { 0.1, 0.1, 1.5 }, { 0.9, 0.9, 1.5 } }, bend[2][3] = { { 0.5, 0, 0.5 }, { 0.5, 1, 0.5 } };
	qaws_brep_shell *b = bt_box(id, 1, 1, 1), *s, *o;
	unsigned int e[64], n;
	o = bt_round("a box's top", b, top[0], top[1], r, 10, 1 - 4 * a + 4 * g);
	bt_rebuilt("a box's rounded top", o);
	qaws_brep_destroy(o);
	o = bt_round("a box's top, rounds overlapping", b, top[0], top[1], 0.6, 9, 0.7737496179);
	qaws_brep_destroy(o);
	o = bt_round("all of a box", b, all[0], all[1], r, 26, c * c * c + 6 * c * c * r + 3 * BT_PI * r * r * c + 4 * BT_PI / 3 * r * r * r);
	bt_rebuilt("a rounded box", o);
	qaws_brep_destroy(o);
	n = bt_pick(e, b, top[0], top[1]);
	TEST_ASSERT(qaws_brep_fillet(&o, NULL, b, e, n, (qaws_scalar)1.1, NULL) == QAWS_STATUS_OUT_OF_RANGE && !o, "a ball too large");
	TEST_ASSERT(qaws_brep_fillet(&o, NULL, b, e, n, 0, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !o, "no radius");
	s = bt_box(bt_turn(0.5, -1, 0.5, 0, 0), 2, 3, 2);
	s = bt_bool(bt_box(id, 1, 1, 1), s, QAWS_BREP_DIFFERENCE);
	o = bt_round("an L's inner edge", s, bend[0], bend[1], r, 9, 0.75 + a);
	bt_rebuilt("an L", o);
	qaws_brep_destroy(o);
	qaws_brep_destroy(s);
#if !QAWS_SCALAR_IS_FLOAT
	/* (refused in single precision: where two rounds meet, their ends and those of the walls behind are one edge there) */
	s = bt_bool(bt_box(id, 1, 1, 1), bt_box(bt_turn(0.25, 0.25, 0.5, 0, 0), 0.5, 0.5, 1), QAWS_BREP_UNION);
	o = bt_round("a step's foot", s, foot[0], foot[1], r, 15, 1.125 + 2 * a + 4 * g);
	qaws_brep_destroy(o);
	qaws_brep_destroy(s);
#endif
	s = bt_bool(bt_box(id, 1, 1, 1), bt_tube(bt_turn(0.5, 0.5, 0.5, 0, 0), 0.3, 1), QAWS_BREP_UNION);
	o = bt_round("a boss's foot", s, foot[0], foot[1], r, 9, 1 + BT_PI * 0.045 + 2 * BT_PI * in * a);
	bt_rebuilt("a boss", o);
	qaws_brep_destroy(o);
	o = bt_round("a boss's rim", s, rim[0], rim[1], r, 9, 1 + BT_PI * 0.045 - 2 * BT_PI * out * a);
	qaws_brep_destroy(o);
	qaws_brep_destroy(s);
	s = bt_bool(bt_box(id, 1, 1, 1), bt_tube(bt_turn(0.5, 0.5, -1, 0, 0), 0.3, 3), QAWS_BREP_DIFFERENCE);
	o = bt_round("a hole's rim", s, foot[0], foot[1], r, 8, 1 - BT_PI * 0.09 - 2 * BT_PI * in * a);
	bt_rebuilt("a hole", o);
	qaws_brep_destroy(o);
	qaws_brep_destroy(s);
	qaws_brep_destroy(b);
	bt_done();
}

/* the greatest ball that fits: accepted just below that radius, refused just above */
static void bt_fits(char const* name, qaws_brep_shell* s, double const* p, double const* q, double radius)
{
	unsigned int e[64], k;
	unsigned int const n = bt_pick(e, s, p, q);
	for (k = 0; k < 2; k++)
	{
		qaws_brep_shell* o = NULL;
		double const r = radius * (k ? 1.005 : 0.995);
		qaws_status const st = qaws_brep_fillet(&o, NULL, s, e, n, (qaws_scalar)r, NULL);
		printf("  %s, radius %.6f of %.6f: status %d\n", name, r, radius, (int)st);
		if (k)
			TEST_ASSERT(st == QAWS_STATUS_OUT_OF_RANGE && !o, "a ball past a side of its face is refused");
		else
			TEST_ASSERT(o && bt_is_closed(o) && bt_within(o, s), "a ball that just fits");
		qaws_brep_destroy(o);
	}
	qaws_brep_destroy(s);
	bt_done();
}

static void test_fillet_limits(void)
{
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	double const lean[2][3] = { { -0.7, -0.7, -0.9 }, { 0.7, 0.7, 0.9 } }, foot[2][3] = { { 0.1, 0.1, 1 }, { 0.9, 0.9, 1 } };
	double const tall[3] = { 0.7, 0.7, 1.5 };
	/* where the leaning tube's upper line meets the wall, in the plane of both axes; the ball touches the wall that angle's
	   half's cotangent higher: at the rim */
	double const z = (0.5 + 0.3 * cos(0.9)) / tan(0.9) + 0.3 * sin(0.9);
	bt_fits("a leaning tube under a rim", bt_bool(bt_tube(bt_turn(0, 0, -1, 0, 0), 0.5, 2), bt_tube(bt_turn(0, 0, 0, 0.3, 0.9), 0.3, 1.4), QAWS_BREP_UNION),
		lean[0], lean[1], (1 - z) * tan(0.45));
	/* (its seam turned, so that it comes nearest to the box's sides at no even part of the way round) */
	bt_fits("a tube leaning less", bt_bool(bt_tube(bt_turn(0, 0, -1, 0, 0), 0.5, 2.6), bt_tube(bt_turn(0, 0, 0, 0.7, 0.6), 0.25, 1.9), QAWS_BREP_UNION),
		lean[0], tall, (1.6 - (0.5 + 0.25 * cos(0.6)) / tan(0.6) - 0.25 * sin(0.6)) * tan(0.3));
	bt_fits("a boss's foot by the box's sides", bt_bool(bt_box(id, 1, 1, 1), bt_tube(bt_turn(0.5, 0.5, 0.5, 0.4, 0), 0.3, 1), QAWS_BREP_UNION),
		foot[0], foot[1], 0.2);
	/* rounds much thinner than the solid, and a foot not along the axes */
	{
		double const t = 0.03, a = (1 - BT_PI / 4) * t * t, m = (t * t * (0.3 - t / 2) - BT_PI / 4 * t * t * (0.3 - t + 4 * t / (3 * BT_PI))) / a;
		double const top[2][3] = { { -0.4, -0.4, 1 }, { 0.4, 0.4, 1 } }, x = cos(0.6), y = sin(0.6), u[3] = { 0.5, 0.2, 1 }, v[3] = { 0.5 + 0.4 * x, 0.2 + 0.4 * y, 1 };
		qaws_brep_shell* s = bt_tube(id, 0.3, 1);
		qaws_brep_destroy(bt_round("a tube's thin rim", s, top[0], top[1], t, 4, BT_PI * 0.09 - 2 * BT_PI * m * a));
		qaws_brep_destroy(s);
		s = bt_bool(bt_box(id, 1, 1, 1), bt_box(bt_turn(0.5, 0.2, 0.5, 0.6, 0), 0.4, 0.35, 1), QAWS_BREP_UNION);
		qaws_brep_destroy(bt_round("a turned step's foot", s, u, v, t, 12, 1 + 0.4 * 0.35 * 0.5 + 0.4 * a));
		qaws_brep_destroy(bt_round("a turned step's foot", s, u, v, 0.1, 12, 1 + 0.4 * 0.35 * 0.5 + 0.4 * (1 - BT_PI / 4) * 0.01));
		qaws_brep_destroy(s);
		bt_done();
	}
	/* material and gaps much thinner than the ball: nothing of the rounding comes out behind */
	{
		double const r = 0.1, a = (1 - BT_PI / 4) * r * r;
		double const in = (r * r * (0.3 + r / 2) - BT_PI / 4 * r * r * (0.3 + r - 4 * r / (3 * BT_PI))) / a;
		double const cup = (r * r * (0.4 - r / 2) - BT_PI / 4 * r * r * (0.4 - r + 4 * r / (3 * BT_PI))) / a;
		double const slot[2][3] = { { 0.4, 0, 1 }, { 0.4, 1, 1 } }, base[2][3] = { { -0.5, -0.5, 0.2 }, { 0.5, 0.5, 0.2 } };
		unsigned int k;
		for (k = 0; k < 2; k++)
		{
			double const h = k ? 0.005 : 0.02;
			qaws_brep_shell* s = bt_bool(bt_box(bt_turn(0, 0, 1 - h, 0, 0), 1, 1, h), bt_tube(bt_turn(0.5, 0.5, 1 - h, 0, 0), 0.3, h + 0.5), QAWS_BREP_UNION);
			qaws_brep_destroy(bt_round("a boss on a thin plate", s, foot[0], foot[1], r, 9, h + BT_PI * 0.045 + 2 * BT_PI * in * a));
			qaws_brep_destroy(s);
			s = bt_bool(bt_box(id, 1, 1, 1), bt_box(bt_turn(0.4, -1, 0.5, 0, 0), h, 3, 2), QAWS_BREP_DIFFERENCE);
			qaws_brep_destroy(bt_round("an edge of a narrow slot", s, slot[0], slot[1], r, 11, 1 - 0.5 * h - a));
			qaws_brep_destroy(s);
			s = bt_bool(bt_tube(id, 0.4 + h, 1), bt_tube(bt_turn(0, 0, 0.2, 0, 0), 0.4, 1), QAWS_BREP_DIFFERENCE);
			qaws_brep_destroy(bt_round("a thin cup's floor", s, base[0], base[1], r, 6, BT_PI * (0.4 + h) * (0.4 + h) - BT_PI * 0.128 + 2 * BT_PI * cup * a));
			qaws_brep_destroy(s);
			bt_done();
		}
	}
}

static void test_rebuild(void)
{
	static double const at[8][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
	static unsigned int const ends[12][2] = { { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 }, { 4, 5 }, { 5, 6 }, { 6, 7 }, { 7, 4 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
	static unsigned int const face[6][4] = { { 3, 2, 1, 0 }, { 4, 5, 6, 7 }, { 0, 9, 4, 8 }, { 1, 10, 5, 9 }, { 2, 11, 6, 10 }, { 3, 8, 7, 11 } };
	static int const turn[6][4] = { { -1, -1, -1, -1 }, { 1, 1, 1, 1 }, { 1, 1, -1, -1 }, { 1, 1, -1, -1 }, { 1, 1, -1, -1 }, { 1, 1, -1, -1 } };
	static double const quad[6][3][3] = { { { -1, -1, 0 }, { -1, 2, 0 }, { 2, -1, 0 } }, { { -1, -1, 1 }, { 2, -1, 1 }, { -1, 2, 1 } },
		{ { -1, 0, -1 }, { 2, 0, -1 }, { -1, 0, 2 } }, { { 1, -1, -1 }, { 1, 2, -1 }, { 1, -1, 2 } }, { { -1, 1, -1 }, { -1, 1, 2 }, { 2, 1, -1 } },
		{ { 0, -1, -1 }, { 0, -1, 2 }, { 0, 2, -1 } } };
	bt_frame const id = bt_turn(0, 0, 0, 0, 0);
	unsigned int i, id_out, bad;
	/* a box of its corners, straight edges and planes three times as wide; then with a corner off its planes */
	for (bad = 0; bad < 2; bad++)
	{
		qaws_brep_shell *s = NULL, *o = NULL;
		TEST_ASSERT_STATUS(qaws_brep_create(&s));
		for (i = 0; i < 8; i++)
			qaws_brep_add_vertex(&id_out, s, bt_v(&id, at[i][0] - (bad && i == 6 ? 0.01 : 0), at[i][1], at[i][2]));
		for (i = 0; i < 12; i++)
		{
			qaws_brep_edge_desc d;
			d.v_start = ends[i][0], d.v_end = ends[i][1], d.curve_3d = NULL;
			qaws_brep_add_edge(&id_out, s, &d);
		}
		for (i = 0; i < 6; i++)
		{
			qaws_brep_face_desc d;
			d.surface = bt_quad(&id, quad[i][0], quad[i][1], quad[i][2]), d.is_reversed = 0;
			TEST_ASSERT_STATUS(qaws_brep_add_face(&id_out, s, face[i], turn[i], 4, &d));
		}
		if (bad)
			TEST_ASSERT(qaws_brep_rebuild_trims(&o, NULL, s, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !o, "an edge off its face");
		else
		{
			TEST_ASSERT_STATUS(qaws_brep_rebuild_trims(&o, NULL, s, NULL));
			bt_shell("a box of wide planes", o, 6, 12, 8, 1);
		}
		qaws_brep_destroy(s);
		bt_done();
	}
	{
		/* two boxes made one: an atlas of its trimmed faces shares every edge of it */
		qaws_brep_shell* s = bt_bool(bt_box(id, 1, 1, 1), bt_box(bt_turn(0.5, 0, 0.5, 0, 0), 0.5, 1, 1), QAWS_BREP_UNION);
		qaws_shell_atlas* a = NULL;
		TEST_ASSERT_STATUS(qaws_shell_atlas_create_from_brep(&a, s, 0));
		TEST_ASSERT(a && qaws_shell_atlas_get_face_count(a) == qaws_brep_get_face_count(s)
			&& qaws_shell_atlas_get_edge_count(a) == qaws_brep_get_edge_count(s), "an atlas of trimmed faces shares the shell's edges");
		qaws_shell_atlas_destroy(a);
		qaws_brep_destroy(s);
		bt_done();
	}
	{
		/* a cube cut by a ball and bored: faces on balls and tubes, with holes */
		bt_frame const c = bt_turn(-1, -1, -1, 0, 0), t = bt_turn(0, 0, -2, 0.5, 0);
		qaws_brep_shell* s = bt_bool(bt_box(c, 2, 2, 2), bt_ball(bt_turn(0, 0, 0, 0.3, 0.2), 1.32), QAWS_BREP_INTERSECTION);
		s = bt_bool(s, bt_tube(t, 0.55, 4), QAWS_BREP_DIFFERENCE);
		bt_rebuilt("a bored ball and cube", s);
		qaws_brep_destroy(s);
		bt_done();
	}
}

int test_187_brep_ops_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("=== Test 187: B-rep operations ===\n");
	test_sew();
	test_boxes();
	test_round();
	test_chain();
	test_sheet();
	test_bored();
	test_aligned();
	test_merge();
	test_fillet();
	test_fillet_limits();
	test_rebuild();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
