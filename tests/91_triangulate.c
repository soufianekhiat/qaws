/*
 * Test 91: triangulating regions of curves (qaws_triangulate)
 *
 *   - a square: 2 triangles, the area exact
 *   - a NURBS disc: boundary vertices on the circle, every free edge
 *     locally Delaunay, all triangles counter-clockwise, the area the
 *     inscribed polygon's
 *   - an annulus: no triangle in the hole, Euler characteristic 0
 *   - collinear and repeated input points, a bow-tie under even-odd and
 *     non-zero, two touching squares
 *   - refinement: minimum angle 30 degrees reached, maximum area kept, a
 *     size field kept; refined boundary vertices still on the curves
 */

#include "test_common.h"
#include "test_progress.h"
#include <math.h>
#include <string.h>

#define TRT_PI 3.14159265358979323846
#define TRT_F32 (sizeof(qaws_scalar) == 4)

typedef struct trt_stats
{
	unsigned int nv, nt, nb, cw, edges;
	double area, min_angle, max_area, max_edge, on_curve;
	unsigned int not_delaunay;
} trt_stats;

static double trt_cross(qaws_vec2 a, qaws_vec2 b, qaws_vec2 c)
{
	return ((double)b.x - a.x) * ((double)c.y - a.y) - ((double)b.y - a.y) * ((double)c.x - a.x);
}

/* in-circle in double (the test's inputs are tame) */
static double trt_incircle(qaws_vec2 a, qaws_vec2 b, qaws_vec2 c, qaws_vec2 d)
{
	double adx = (double)a.x - d.x, ady = (double)a.y - d.y, bdx = (double)b.x - d.x, bdy = (double)b.y - d.y, cdx = (double)c.x - d.x, cdy = (double)c.y - d.y;
	return (adx * adx + ady * ady) * (bdx * cdy - cdx * bdy) + (bdx * bdx + bdy * bdy) * (cdx * ady - adx * cdy) + (cdx * cdx + cdy * cdy) * (adx * bdy - bdx * ady);
}

static void trt_measure(qaws_mesh_2d const* m, trt_stats* s)
{
	unsigned int i, k, j, nt = qaws_mesh_2d_get_triangle_count(m), nb = qaws_mesh_2d_get_boundary_edge_count(m);
	unsigned int* tri = (unsigned int*)malloc(sizeof(unsigned int) * 3 * (nt + 1));
	memset(s, 0, sizeof(*s));
	s->nv = qaws_mesh_2d_get_vertex_count(m);
	s->nt = nt;
	s->nb = nb;
	s->min_angle = 180;
	for (i = 0; i < nt; i++)
	{
		qaws_vec2 p[3];
		double a, l[3];
		qaws_mesh_2d_get_triangle(&tri[3 * i], m, i);
		for (k = 0; k < 3; k++) p[k] = qaws_mesh_2d_get_vertex(m, tri[3 * i + k]);
		a = 0.5 * trt_cross(p[0], p[1], p[2]);
		if (a <= 0) s->cw++;
		s->area += a;
		if (a > s->max_area) s->max_area = a;
		for (k = 0; k < 3; k++)
		{
			qaws_vec2 u = p[(k + 1) % 3], w = p[(k + 2) % 3];
			l[k] = hypot((double)w.x - u.x, (double)w.y - u.y);
			if (l[k] > s->max_edge) s->max_edge = l[k];
		}
		for (k = 0; k < 3; k++)
		{
			/* the angle at p[k] by the law of cosines */
			double b = l[(k + 1) % 3], c = l[(k + 2) % 3], cosv = (b * b + c * c - l[k] * l[k]) / (2 * b * c), ang;
			if (cosv > 1) cosv = 1;
			if (cosv < -1) cosv = -1;
			ang = acos(cosv) * 180 / TRT_PI;
			if (ang < s->min_angle) s->min_angle = ang;
		}
	}
	/* free edges locally Delaunay: the opposite vertex of the neighbour
	   outside the circumcircle (quadratic search: test meshes are small) */
	if (nt < 4000)
		for (i = 0; i < nt; i++)
			for (k = 0; k < 3; k++)
			{
				unsigned int a = tri[3 * i + (k + 1) % 3], b = tri[3 * i + (k + 2) % 3], boundary = 0;
				for (j = 0; j < nb && !boundary; j++)
				{
					unsigned int e[2];
					qaws_mesh_2d_get_boundary_edge(e, m, j);
					boundary = (e[0] == a && e[1] == b) || (e[0] == b && e[1] == a);
				}
				if (boundary) continue;
				for (j = 0; j < nt; j++)
				{
					unsigned int q;
					for (q = 0; q < 3; q++)
						if (tri[3 * j + (q + 1) % 3] == b && tri[3 * j + (q + 2) % 3] == a)
						{
							qaws_vec2 P0 = qaws_mesh_2d_get_vertex(m, tri[3 * i]), P1 = qaws_mesh_2d_get_vertex(m, tri[3 * i + 1]), P2 = qaws_mesh_2d_get_vertex(m, tri[3 * i + 2]);
							qaws_vec2 D = qaws_mesh_2d_get_vertex(m, tri[3 * j + q]);
							double scale = 0;
							{
								double ex = fabs((double)P0.x) + fabs((double)P1.x) + fabs((double)P2.x) + fabs((double)P0.y) + fabs((double)P1.y) + fabs((double)P2.y) + 1;
								scale = ex * ex * ex * ex;
							}
							if (trt_incircle(P0, P1, P2, D) > (TRT_F32 ? 1e-5 : 1e-11) * scale) s->not_delaunay++;
						}
				}
				s->edges++;
			}
	/* boundary vertices on their curves */
	for (i = 0; i < s->nv; i++)
	{
		unsigned int c;
		qaws_scalar t;
		if (qaws_mesh_2d_get_vertex_source(&c, &t, m, i))
		{
			qaws_eval_result_2d e;
			qaws_vec2 p = qaws_mesh_2d_get_vertex(m, i);
			double d;
			qaws_curve_evaluate_2d(&e, qaws_mesh_2d_get_boundary_curve(m, c), t, QAWS_EVAL_FLAG_POSITION);
			d = hypot((double)e.position.x - p.x, (double)e.position.y - p.y);
			if (d > s->on_curve) s->on_curve = d;
		}
	}
	free(tri);
}

static qaws_mesh_2d* trt_run(qaws_curve const** cs, unsigned int n, qaws_fill_rule fr, double tol, double min_angle, double max_area,
	qaws_size_fn size_fn)
{
	qaws_path_2d p[8];
	qaws_triangulate_desc d;
	qaws_mesh_2d* m = NULL;
	unsigned int i;
	for (i = 0; i < n; i++) { p[i].curves = &cs[i]; p[i].curve_count = 1; p[i].closed = 1; }
	memset(&d, 0, sizeof(d));
	d.paths = p; d.path_count = n; d.fill_rule = fr;
	d.tolerance = (qaws_scalar)tol; d.min_angle = (qaws_scalar)min_angle; d.max_area = (qaws_scalar)max_area;
	d.size_fn = size_fn;
	qaws_triangulate_region_2d(&m, &d);
	return m;
}

static qaws_curve* trt_poly(double const* xy, unsigned int n)
{
	qaws_scalar p[64];
	qaws_curve* c = NULL;
	unsigned int i;
	for (i = 0; i < 2 * n; i++) p[i] = (qaws_scalar)xy[i];
	qaws_curve_create_polyline_2d(&c, p, n, 1);
	return c;
}

static void test_square(void)
{
	static double const sq[8] = { 0, 0, 2, 0, 2, 2, 0, 2 };
	qaws_curve* c = trt_poly(sq, 4);
	qaws_curve const* cc = c;
	qaws_mesh_2d* m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 0, 0, 0, NULL);
	trt_stats s;
	char msg[200];
	TEST_ASSERT(m != NULL, "square: triangulated");
	if (m)
	{
		trt_measure(m, &s);
		sprintf(msg, "square: %u vertices, %u triangles, area %.12g, %u boundary edges", s.nv, s.nt, s.area, s.nb);
		TEST_ASSERT(s.nv == 4 && s.nt == 2 && fabs(s.area - 4) < 1e-12 && s.nb == 4 && s.cw == 0, msg);
	}
	qaws_mesh_2d_destroy(m);
	qaws_curve_destroy(c);
}

static void test_disc(void)
{
	qaws_curve* c = NULL;
	qaws_curve const* cc;
	qaws_mesh_2d* m;
	trt_stats s;
	char msg[300];
	qaws_curve_create_ellipse_2d(&c, 0, 0, 1, 1, 0);
	cc = c;
	m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
	TEST_ASSERT(m != NULL, "disc: triangulated");
	if (m)
	{
		double r = 0;
		unsigned int i;
		trt_measure(m, &s);
		for (i = 0; i < s.nv; i++)
		{
			qaws_vec2 p = qaws_mesh_2d_get_vertex(m, i);
			double d = fabs(hypot((double)p.x, (double)p.y) - 1);
			if (d > r) r = d;
		}
		/* the inscribed polygon's area: chord sag 1e-3 gives about pi - n sin(2pi/n)/2 */
		sprintf(msg, "disc: %u boundary vertices on the circle (%.2e), %u of %u free edges not Delaunay, %u clockwise, area %.6f (pi - %.2e)",
			s.nb, r, s.not_delaunay, s.edges, s.cw, s.area, TRT_PI - s.area);
		TEST_ASSERT(s.nb == s.nv && r < (TRT_F32 ? 1e-6 : 1e-12) && s.not_delaunay == 0 && s.cw == 0
			&& TRT_PI - s.area > 0 && TRT_PI - s.area < 2 * TRT_PI * 1e-3, msg);
		sprintf(msg, "disc: boundary vertices on their curves at their parameters (%.2e)", s.on_curve);
		TEST_ASSERT(s.on_curve < (TRT_F32 ? 1e-6 : 1e-12), msg);
	}
	qaws_mesh_2d_destroy(m);
	qaws_curve_destroy(c);
}

static void test_annulus(void)
{
	qaws_curve *o = NULL, *h = NULL, *hr = NULL;
	qaws_curve const* cs[2];
	qaws_mesh_2d* m;
	trt_stats s;
	char msg[300];
	qaws_curve_create_ellipse_2d(&o, 0, 0, 2, 2, 0);
	qaws_curve_create_ellipse_2d(&h, (qaws_scalar)0.3, 0, 1, 1, 0);
	qaws_curve_reverse(&hr, h);
	cs[0] = o; cs[1] = hr;
	m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 2e-3, 0, 0, NULL);
	TEST_ASSERT(m != NULL, "annulus: triangulated");
	if (m)
	{
		unsigned int i, inside = 0, nt;
		trt_measure(m, &s);
		nt = s.nt;
		for (i = 0; i < nt; i++)
		{
			unsigned int v[3];
			qaws_vec2 a, b, c;
			double cx, cy;
			qaws_mesh_2d_get_triangle(v, m, i);
			a = qaws_mesh_2d_get_vertex(m, v[0]); b = qaws_mesh_2d_get_vertex(m, v[1]); c = qaws_mesh_2d_get_vertex(m, v[2]);
			cx = ((double)a.x + b.x + c.x) / 3 - 0.3; cy = ((double)a.y + b.y + c.y) / 3;
			if (hypot(cx, cy) < 0.99) inside++;
		}
		/* V - E + F = 0 for one hole: E = (3F + boundary) / 2 */
		sprintf(msg, "annulus: %u triangles in the hole, Euler characteristic %d, area %.5f (3 pi = %.5f), %u not Delaunay",
			inside, (int)s.nv - (int)((3 * s.nt + s.nb) / 2) + (int)s.nt, s.area, 3 * TRT_PI, s.not_delaunay);
		TEST_ASSERT(inside == 0 && (int)s.nv - (int)((3 * s.nt + s.nb) / 2) + (int)s.nt == 0 && fabs(s.area - 3 * TRT_PI) < 0.02 && s.not_delaunay == 0, msg);
	}
	qaws_mesh_2d_destroy(m);
	qaws_curve_destroy(o); qaws_curve_destroy(h); qaws_curve_destroy(hr);
}

static void test_degenerate(void)
{
	char msg[300];
	/* collinear and repeated points on the boundary */
	{
		static double const q[18] = { 0, 0, 1, 0, 2, 0, 2, 0, 3, 0, 3, 3, 1.5, 3, 0, 3, 0, 1.5 };
		qaws_curve* c = trt_poly(q, 9);
		qaws_curve const* cc = c;
		qaws_mesh_2d* m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 0, 0, 0, NULL);
		trt_stats s = { 0 };
		if (m) trt_measure(m, &s);
		sprintf(msg, "collinear and repeated points: area %.12g of 9, %u clockwise", m ? s.area : 0, m ? s.cw : 0);
		TEST_ASSERT(m && fabs(s.area - 9) < 1e-9 && s.cw == 0, msg);
		qaws_mesh_2d_destroy(m);
		qaws_curve_destroy(c);
	}
	/* a bow-tie: two triangles of area 1 each under both rules */
	{
		static double const b[8] = { 0, 0, 2, 2, 2, 0, 0, 2 };
		qaws_curve* c = trt_poly(b, 4);
		qaws_curve const* cc = c;
		unsigned int r;
		for (r = 0; r < 2; r++)
		{
			qaws_mesh_2d* m = trt_run(&cc, 1, r ? QAWS_FILL_NON_ZERO : QAWS_FILL_EVEN_ODD, 0, 0, 0, NULL);
			trt_stats s = { 0 };
			if (m) trt_measure(m, &s);
			sprintf(msg, "bow-tie (%s): area %.12g of 2, %u triangles", r ? "non-zero" : "even-odd", m ? s.area : 0, m ? s.nt : 0);
			TEST_ASSERT(m && fabs(s.area - 2) < 1e-9 && s.cw == 0, msg);
			qaws_mesh_2d_destroy(m);
		}
		qaws_curve_destroy(c);
	}
	/* two squares touching at a corner */
	{
		static double const a[8] = { 0, 0, 1, 0, 1, 1, 0, 1 }, b2[8] = { 1, 1, 2, 1, 2, 2, 1, 2 };
		qaws_curve *c1 = trt_poly(a, 4), *c2 = trt_poly(b2, 4);
		qaws_curve const* cs[2];
		qaws_mesh_2d* m;
		trt_stats s = { 0 };
		cs[0] = c1; cs[1] = c2;
		m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 0, 0, 0, NULL);
		if (m) trt_measure(m, &s);
		sprintf(msg, "two squares touching at a corner: area %.12g of 2, %u triangles", m ? s.area : 0, m ? s.nt : 0);
		TEST_ASSERT(m && fabs(s.area - 2) < 1e-9 && s.nt == 4 && s.cw == 0, msg);
		qaws_mesh_2d_destroy(m);
		qaws_curve_destroy(c1); qaws_curve_destroy(c2);
	}
}

static qaws_scalar trt_size(void* user, qaws_vec2 p)
{
	(void)user;
	/* fine near the left, coarse to the right */
	return (qaws_scalar)(0.05 + 0.1 * ((double)p.x + 1));
}

static void test_refine(void)
{
	qaws_curve *o = NULL, *h = NULL, *hr = NULL;
	qaws_curve const* cs[2];
	char msg[300];
	qaws_curve_create_ellipse_2d(&o, 0, 0, 1, (qaws_scalar)0.7, 0);
	qaws_curve_create_ellipse_2d(&h, (qaws_scalar)0.2, 0, (qaws_scalar)0.3, (qaws_scalar)0.2, 0);
	qaws_curve_reverse(&hr, h);
	cs[0] = o; cs[1] = hr;
	{
		qaws_mesh_2d* m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 2e-3, 30, 0, NULL);
		trt_stats s = { 0 };
		if (m) trt_measure(m, &s);
		sprintf(msg, "refined to 30 degrees: smallest angle %.3f, %u vertices, %u triangles, boundary on the curves (%.2e), %u not Delaunay",
			m ? s.min_angle : 0, m ? s.nv : 0, m ? s.nt : 0, m ? s.on_curve : 0, m ? s.not_delaunay : 0);
		TEST_ASSERT(m && s.nt > 0 && s.min_angle >= 30 - 1e-6 && s.cw == 0 && s.on_curve < (TRT_F32 ? 1e-6 : 1e-12) && s.not_delaunay == 0, msg);
		qaws_mesh_2d_destroy(m);
	}
	{
		qaws_mesh_2d* m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 2e-3, 20, 0.002, NULL);
		trt_stats s = { 0 };
		if (m) trt_measure(m, &s);
		sprintf(msg, "maximum area 0.002: largest %.5f, smallest angle %.2f, %u triangles", m ? s.max_area : 0, m ? s.min_angle : 0, m ? s.nt : 0);
		TEST_ASSERT(m && s.nt > 0 && s.max_area <= 0.002 * (1 + 1e-9) && s.min_angle >= 20 - 1e-6 && s.cw == 0, msg);
		qaws_mesh_2d_destroy(m);
	}
	{
		qaws_mesh_2d* m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 2e-3, 0, 0, trt_size);
		trt_stats s = { 0 };
		unsigned int i, over = 0;
		if (m)
		{
			trt_measure(m, &s);
			for (i = 0; i < s.nt; i++)
			{
				unsigned int v[3], k;
				qaws_vec2 p[3], c;
				double lmax = 0;
				qaws_mesh_2d_get_triangle(v, m, i);
				for (k = 0; k < 3; k++) p[k] = qaws_mesh_2d_get_vertex(m, v[k]);
				for (k = 0; k < 3; k++)
				{
					double l = hypot((double)p[(k + 1) % 3].x - p[k].x, (double)p[(k + 1) % 3].y - p[k].y);
					if (l > lmax) lmax = l;
				}
				c.x = (qaws_scalar)(((double)p[0].x + p[1].x + p[2].x) / 3);
				c.y = (qaws_scalar)(((double)p[0].y + p[1].y + p[2].y) / 3);
				if (lmax > (double)trt_size(NULL, c) * (1 + 1e-9)) over++;
			}
		}
		sprintf(msg, "size field: %u of %u triangles with an edge over the field", over, m ? s.nt : 0);
		TEST_ASSERT(m && s.nt > 0 && over == 0 && s.cw == 0, msg);
		qaws_mesh_2d_destroy(m);
	}
	qaws_curve_destroy(o); qaws_curve_destroy(h); qaws_curve_destroy(hr);
}

/* mean and largest edge length (each interior edge counted twice: the mean
   is what matters) */
static void trt_edges(qaws_mesh_2d const* m, double* mean, double* lmax)
{
	unsigned int i, k, nt = qaws_mesh_2d_get_triangle_count(m), n = 0;
	double s = 0;
	*lmax = 0;
	for (i = 0; i < nt; i++)
	{
		unsigned int v[3];
		qaws_mesh_2d_get_triangle(v, m, i);
		for (k = 0; k < 3; k++)
		{
			qaws_vec2 a = qaws_mesh_2d_get_vertex(m, v[k]), b = qaws_mesh_2d_get_vertex(m, v[(k + 1) % 3]);
			double l = hypot((double)b.x - a.x, (double)b.y - a.y);
			s += l;
			n++;
			if (l > *lmax) *lmax = l;
		}
	}
	*mean = n ? s / n : 0;
}

/* fine on the left of the ring, coarse on the right (positive on it) */
static qaws_scalar trt_ring_size(void* user, qaws_vec2 p)
{
	(void)user;
	return (qaws_scalar)(0.06 + 0.05 * ((double)p.x + 2));
}

static void test_remesh(void)
{
	char msg[300];
	/* a disc remeshed to edges of 0.1 */
	{
		qaws_curve* c = NULL;
		qaws_curve const* cc;
		qaws_mesh_2d* m;
		qaws_curve_create_ellipse_2d(&c, 0, 0, 1, 1, 0);
		cc = c;
		m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
		if (m && qaws_mesh_2d_remesh(m, (qaws_scalar)0.1, NULL, NULL, 6, NULL) == QAWS_STATUS_OK)
		{
			trt_stats s;
			double mean, lmax;
			trt_measure(m, &s);
			trt_edges(m, &mean, &lmax);
			sprintf(msg, "disc remeshed to 0.1: mean edge %.4f, longest %.4f, smallest angle %.1f, %u triangles, %u clockwise, area pi - %.2e, boundary on the circle (%.2e)",
				mean, lmax, s.min_angle, s.nt, s.cw, TRT_PI - s.area, s.on_curve);
			TEST_ASSERT(s.nt > 100 && mean > 0.08 && mean < 0.12 && lmax < 0.1 * 4.0 / 3.0 * 1.05 && s.min_angle > 25 && s.cw == 0
				&& fabs(TRT_PI - s.area) < 0.02 && s.on_curve < (TRT_F32 ? 1e-6 : 1e-12), msg);
		}
		else
			TEST_ASSERT(0, "disc remeshed");
		qaws_mesh_2d_destroy(m);
		qaws_curve_destroy(c);
	}
	/* an annulus under a size field: one hole kept */
	{
		qaws_curve *o = NULL, *h = NULL, *hr = NULL;
		qaws_curve const* cs[2];
		qaws_mesh_2d* m;
		qaws_curve_create_ellipse_2d(&o, 0, 0, 2, 2, 0);
		qaws_curve_create_ellipse_2d(&h, (qaws_scalar)0.3, 0, 1, 1, 0);
		qaws_curve_reverse(&hr, h);
		cs[0] = o; cs[1] = hr;
		m = trt_run(cs, 2, QAWS_FILL_NON_ZERO, 2e-3, 0, 0, NULL);
		if (m && qaws_mesh_2d_remesh(m, 0, trt_ring_size, NULL, 6, NULL) == QAWS_STATUS_OK)
		{
			trt_stats s;
			trt_measure(m, &s);
			sprintf(msg, "annulus remeshed under a size field: Euler characteristic %d, %u triangles, smallest angle %.1f, %u clockwise, area %.4f (3 pi %.4f), boundary on the curves (%.2e)",
				(int)s.nv - (int)((3 * s.nt + s.nb) / 2) + (int)s.nt, s.nt, s.min_angle, s.cw, s.area, 3 * TRT_PI, s.on_curve);
			TEST_ASSERT((int)s.nv - (int)((3 * s.nt + s.nb) / 2) + (int)s.nt == 0 && s.min_angle > 20 && s.cw == 0
				&& fabs(s.area - 3 * TRT_PI) < 0.05 && s.on_curve < (TRT_F32 ? 1e-6 : 1e-12), msg);
		}
		else
			TEST_ASSERT(0, "annulus remeshed");
		qaws_mesh_2d_destroy(m);
		qaws_curve_destroy(o); qaws_curve_destroy(h); qaws_curve_destroy(hr);
	}
}

/* faces straddling y = 1 (a vertex strictly above and one strictly below),
   over triangles and quads */
static unsigned int trt_straddle(qaws_mesh_2d const* m)
{
	unsigned int i, k, bad = 0;
	double const e = TRT_F32 ? 1e-5 : 1e-12;
	for (i = 0; i < qaws_mesh_2d_get_triangle_count(m); i++)
	{
		unsigned int v[3], up = 0, dn = 0;
		qaws_mesh_2d_get_triangle(v, m, i);
		for (k = 0; k < 3; k++)
		{
			double y = (double)qaws_mesh_2d_get_vertex(m, v[k]).y;
			up += y > 1 + e; dn += y < 1 - e;
		}
		bad += up && dn;
	}
	for (i = 0; i < qaws_mesh_2d_get_quad_count(m); i++)
	{
		unsigned int v[4], up = 0, dn = 0;
		qaws_mesh_2d_get_quad(v, m, i);
		for (k = 0; k < 4; k++)
		{
			double y = (double)qaws_mesh_2d_get_vertex(m, v[k]).y;
			up += y > 1 + e; dn += y < 1 - e;
		}
		bad += up && dn;
	}
	return bad;
}

/* the constraint edges on y = 1: their total length, and the worst vertex off the line */
static void trt_line(qaws_mesh_2d const* m, double* len, double* off)
{
	unsigned int i;
	*len = 0;
	*off = 0;
	for (i = 0; i < qaws_mesh_2d_get_constraint_edge_count(m); i++)
	{
		unsigned int e[2];
		qaws_vec2 a, b;
		qaws_mesh_2d_get_constraint_edge(e, m, i);
		a = qaws_mesh_2d_get_vertex(m, e[0]);
		b = qaws_mesh_2d_get_vertex(m, e[1]);
		if (fabs((double)a.y - 1) < 0.25 && fabs((double)b.y - 1) < 0.25)
		{
			*len += hypot((double)b.x - a.x, (double)b.y - a.y);
			if (fabs((double)a.y - 1) > *off) *off = fabs((double)a.y - 1);
			if (fabs((double)b.y - 1) > *off) *off = fabs((double)b.y - 1);
		}
	}
}

/* quads: convex and counter-clockwise, their total area */
static unsigned int trt_quads(qaws_mesh_2d const* m, double* area)
{
	unsigned int i, k, bad = 0;
	*area = 0;
	for (i = 0; i < qaws_mesh_2d_get_quad_count(m); i++)
	{
		unsigned int v[4];
		qaws_vec2 p[4];
		qaws_mesh_2d_get_quad(v, m, i);
		for (k = 0; k < 4; k++) p[k] = qaws_mesh_2d_get_vertex(m, v[k]);
		for (k = 0; k < 4; k++)
			if (!(trt_cross(p[k], p[(k + 1) % 4], p[(k + 2) % 4]) > 0)) { bad++; break; }
		*area += 0.5 * (trt_cross(p[0], p[1], p[2]) + trt_cross(p[0], p[2], p[3]));
	}
	return bad;
}

static void test_constraints_and_quads(void)
{
	static double const sq[8] = { 0, 0, 4, 0, 4, 4, 0, 4 };
	qaws_curve *box = trt_poly(sq, 4), *line = NULL, *circ = NULL;
	qaws_curve const *cb = box, *cl[2];
	qaws_path_2d p, cp[2];
	qaws_triangulate_desc d;
	char msg[400];
	unsigned int pass;
	{
		qaws_scalar l[4] = { 0, 1, 4, 1 };
		qaws_curve_create_polyline_2d(&line, l, 2, 0);
	}
	qaws_curve_create_ellipse_2d(&circ, 2, (qaws_scalar)2.6, (qaws_scalar)0.8, (qaws_scalar)0.8, 0);
	cl[0] = line; cl[1] = circ;
	p.curves = &cb; p.curve_count = 1; p.closed = 1;
	cp[0].curves = &cl[0]; cp[0].curve_count = 1; cp[0].closed = 0;
	cp[1].curves = &cl[1]; cp[1].curve_count = 1; cp[1].closed = 1;
	for (pass = 0; pass < 3; pass++)
	{
		qaws_mesh_2d* m = NULL;
		trt_stats s;
		double len = 0, off = 0;
		unsigned int cross;
		memset(&d, 0, sizeof(d));
		d.paths = &p; d.path_count = 1; d.fill_rule = QAWS_FILL_NON_ZERO;
		d.constraints = cp; d.constraint_count = 2;
		d.tolerance = (qaws_scalar)2e-3;
		if (pass >= 1) d.min_angle = 28;
		if (qaws_triangulate_region_2d(&m, &d) != QAWS_STATUS_OK || !m) { TEST_ASSERT(0, "constrained square triangulated"); continue; }
		if (pass == 2 && qaws_mesh_2d_remesh(m, (qaws_scalar)0.2, NULL, NULL, 5, NULL) != QAWS_STATUS_OK) { TEST_ASSERT(0, "constrained square remeshed"); qaws_mesh_2d_destroy(m); continue; }
		trt_measure(m, &s);
		trt_line(m, &len, &off);
		cross = trt_straddle(m);
		sprintf(msg, "constrained square (%s): area %.10f of 16, %u triangles across the line y = 1, its constraint edges %.10f long (4), vertices on it within %.1e, %u constraint edges in all, smallest angle %.1f, %u clockwise",
			pass == 0 ? "plain" : (pass == 1 ? "refined to 28 degrees" : "remeshed to 0.2"), s.area, cross, len, off, qaws_mesh_2d_get_constraint_edge_count(m), s.min_angle, s.cw);
		TEST_ASSERT(fabs(s.area - 16) < 1e-9 && cross == 0 && fabs(len - 4) < 1e-9 && off < (TRT_F32 ? 1e-5 : 1e-12) && s.cw == 0
			&& qaws_mesh_2d_get_constraint_edge_count(m) > 20 && (pass == 0 || s.min_angle > 20), msg);
		if (pass == 2)
		{
			double qa = 0;
			unsigned int bad;
			if (qaws_mesh_2d_quadrangulate(m, 1, 4, NULL) != QAWS_STATUS_OK) TEST_ASSERT(0, "constrained square quadrangulated");
			bad = trt_quads(m, &qa);
			cross = trt_straddle(m);
			trt_line(m, &len, &off);
			sprintf(msg, "constrained square, all quads: %u quads, %u triangles, %u not convex, area %.10f of 16, %u across the line, its edges %.10f long",
				qaws_mesh_2d_get_quad_count(m), qaws_mesh_2d_get_triangle_count(m), bad, qa, cross, len);
			TEST_ASSERT(qaws_mesh_2d_get_quad_count(m) > 100 && qaws_mesh_2d_get_triangle_count(m) == 0 && bad == 0 && fabs(qa - 16) < 1e-9
				&& cross == 0 && fabs(len - 4) < 1e-9, msg);
		}
		qaws_mesh_2d_destroy(m);
	}
	/* crossing constraints: both diagonals of the square, refined */
	{
		qaws_scalar d1[4] = { 0, 0, 4, 4 }, d2[4] = { 0, 4, 4, 0 };
		qaws_curve *a = NULL, *b = NULL;
		qaws_curve const* cx[2];
		qaws_path_2d xp[2];
		qaws_mesh_2d* m = NULL;
		qaws_curve_create_polyline_2d(&a, d1, 2, 0);
		qaws_curve_create_polyline_2d(&b, d2, 2, 0);
		cx[0] = a; cx[1] = b;
		xp[0].curves = &cx[0]; xp[0].curve_count = 1; xp[0].closed = 0;
		xp[1].curves = &cx[1]; xp[1].curve_count = 1; xp[1].closed = 0;
		memset(&d, 0, sizeof(d));
		d.paths = &p; d.path_count = 1; d.fill_rule = QAWS_FILL_NON_ZERO;
		d.constraints = xp; d.constraint_count = 2; d.min_angle = 25;
		if (qaws_triangulate_region_2d(&m, &d) == QAWS_STATUS_OK && m)
		{
			unsigned int i, k, across = 0;
			double len = 0;
			trt_stats s;
			trt_measure(m, &s);
			for (i = 0; i < qaws_mesh_2d_get_triangle_count(m); i++)
			{
				unsigned int v[3], l1 = 0, r1 = 0, l2 = 0, r2 = 0;
				qaws_mesh_2d_get_triangle(v, m, i);
				for (k = 0; k < 3; k++)
				{
					qaws_vec2 q = qaws_mesh_2d_get_vertex(m, v[k]);
					double s1 = (double)q.y - q.x, s2 = (double)q.y + q.x - 4, e = TRT_F32 ? 1e-5 : 1e-12;
					l1 += s1 > e; r1 += s1 < -e; l2 += s2 > e; r2 += s2 < -e;
				}
				across += (l1 && r1) || (l2 && r2);
			}
			for (i = 0; i < qaws_mesh_2d_get_constraint_edge_count(m); i++)
			{
				unsigned int e[2];
				qaws_vec2 u, w;
				qaws_mesh_2d_get_constraint_edge(e, m, i);
				u = qaws_mesh_2d_get_vertex(m, e[0]); w = qaws_mesh_2d_get_vertex(m, e[1]);
				len += hypot((double)w.x - u.x, (double)w.y - u.y);
			}
			sprintf(msg, "crossing constraints (both diagonals), 25 degrees: %u triangles across a diagonal, constraint edges %.10f long (8 sqrt 2 = %.10f), area %.10f, smallest angle %.1f",
				across, len, 8 * sqrt(2.0), s.area, s.min_angle);
			TEST_ASSERT(across == 0 && fabs(len - 8 * sqrt(2.0)) < 1e-9 && fabs(s.area - 16) < 1e-9 && s.cw == 0, msg);
		}
		else
			TEST_ASSERT(0, "crossing constraints triangulated");
		qaws_mesh_2d_destroy(m);
		qaws_curve_destroy(a); qaws_curve_destroy(b);
	}
	/* a disc: quad-dominant, then all quads */
	{
		qaws_curve* c = NULL;
		qaws_curve const* cc;
		unsigned int all;
		qaws_curve_create_ellipse_2d(&c, 0, 0, 1, 1, 0);
		cc = c;
		for (all = 0; all < 2; all++)
		{
			qaws_mesh_2d* m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
			double qa = 0, ta = 0;
			unsigned int bad, nq, nt;
			trt_stats s;
			if (!m || qaws_mesh_2d_remesh(m, (qaws_scalar)0.12, NULL, NULL, 5, NULL) != QAWS_STATUS_OK || qaws_mesh_2d_quadrangulate(m, (int)all, 4, NULL) != QAWS_STATUS_OK)
			{
				TEST_ASSERT(0, "disc quadrangulated");
				qaws_mesh_2d_destroy(m);
				continue;
			}
			bad = trt_quads(m, &qa);
			trt_measure(m, &s);
			ta = s.area;
			nq = qaws_mesh_2d_get_quad_count(m);
			nt = qaws_mesh_2d_get_triangle_count(m);
			sprintf(msg, "disc, %s: %u quads, %u triangles left, %u quads not convex, area pi - %.2e, boundary on the circle (%.2e)",
				all ? "all quads" : "quad-dominant", nq, nt, bad, TRT_PI - (qa + ta), s.on_curve);
			TEST_ASSERT(nq > 50 && bad == 0 && s.cw == 0 && fabs(TRT_PI - (qa + ta)) < 0.01 && s.on_curve < (TRT_F32 ? 1e-6 : 1e-12)
				&& (all ? nt == 0 : nt * 5 < nq), msg);
			qaws_mesh_2d_destroy(m);
		}
		qaws_curve_destroy(c);
	}
	qaws_curve_destroy(box); qaws_curve_destroy(line); qaws_curve_destroy(circ);
}

/* progress (qaws_progress): a disc refined to 25 degrees and 0.002 in area reports its stages in order and makes the same
   mesh as without; cancelled at the first poll, a quarter, half and the last of its polls: QAWS_STATUS_CANCELLED and no mesh */
static void test_progress(void)
{
	qaws_curve* c = NULL;
	qaws_curve const* cc;
	qaws_path_2d p;
	qaws_triangulate_desc d;
	qaws_mesh_2d *m = NULL, *mp = NULL;
	tp_log log;
	qaws_status st, sp;
	unsigned int k, cancelled = 0, polls, same = 0;
	int at[4];
	char msg[300];
	qaws_curve_create_ellipse_2d(&c, 0, 0, 1, 1, 0);
	cc = c;
	p.curves = &cc; p.curve_count = 1; p.closed = 1;
	memset(&d, 0, sizeof(d));
	d.paths = &p; d.path_count = 1; d.fill_rule = QAWS_FILL_NON_ZERO;
	d.min_angle = 25; d.max_area = (qaws_scalar)0.002;
	sp = qaws_triangulate_region_2d(&mp, &d);
	tp_attach(&d.progress, &log, 0);
	st = qaws_triangulate_region_2d(&m, &d);
	if (m && mp && qaws_mesh_2d_get_vertex_count(m) == qaws_mesh_2d_get_vertex_count(mp)
		&& qaws_mesh_2d_get_triangle_count(m) == qaws_mesh_2d_get_triangle_count(mp))
	{
		same = 1;
		for (k = 0; k < qaws_mesh_2d_get_vertex_count(m); k++)
		{
			qaws_vec2 a = qaws_mesh_2d_get_vertex(m, k), b = qaws_mesh_2d_get_vertex(mp, k);
			same &= a.x == b.x && a.y == b.y;
		}
	}
	polls = (unsigned int)log.polls;
	sprintf(msg, "triangulate progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; %u vertices, as without: %u (%s, %s)",
		log.reports, log.bad, log.open, log.stage, polls, m ? qaws_mesh_2d_get_vertex_count(m) : 0, same, qaws_status_to_string(st), qaws_status_to_string(sp));
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && sp == QAWS_STATUS_OK && same && log.bad == 0 && !log.open && log.stage == 3 && polls >= 8, msg);
	qaws_mesh_2d_destroy(m);
	qaws_mesh_2d_destroy(mp);
	at[0] = 1; at[1] = (int)polls / 4; at[2] = (int)polls / 2; at[3] = (int)polls;
	for (k = 0; k < 4; k++)
	{
		m = NULL;
		tp_attach(&d.progress, &log, at[k]);
		st = qaws_triangulate_region_2d(&m, &d);
		cancelled += st == QAWS_STATUS_CANCELLED && !m;
		qaws_mesh_2d_destroy(m);
	}
	sprintf(msg, "triangulate cancelled at polls 1, %d, %d, %d of %u: %u of 4 with no mesh", at[1], at[2], at[3], polls, cancelled);
	printf("  %s\n", msg);
	TEST_ASSERT(cancelled == 4, msg);
	qaws_curve_destroy(c);
}

/* two planar meshes the same: their vertices, triangles and quads */
static int trt_same(qaws_mesh_2d const* a, qaws_mesh_2d const* b)
{
	unsigned int n, k;
	if (!a || !b || (n = qaws_mesh_2d_get_vertex_count(a)) != qaws_mesh_2d_get_vertex_count(b) ||
		qaws_mesh_2d_get_triangle_count(a) != qaws_mesh_2d_get_triangle_count(b) || qaws_mesh_2d_get_quad_count(a) != qaws_mesh_2d_get_quad_count(b))
		return 0;
	for (k = 0; k < n; k++)
	{
		qaws_vec2 p = qaws_mesh_2d_get_vertex(a, k), q = qaws_mesh_2d_get_vertex(b, k);
		if (p.x != q.x || p.y != q.y)
			return 0;
	}
	return 1;
}

/* the in-place calls' progress: a disc remeshed to 0.1 (four rounds) and quadrangulated (all quads, four smoothings)
   report their stages in order and give the same mesh as without; cancelled at the first poll, a quarter, half and the
   last of their polls: QAWS_STATUS_CANCELLED and the mesh untouched */
static void test_progress_in_place(void)
{
	qaws_curve* c = NULL;
	qaws_curve const* cc;
	unsigned int which, k;
	char msg[300];
	qaws_curve_create_ellipse_2d(&c, 0, 0, 1, 1, 0);
	cc = c;
	for (which = 0; which < 2; which++)
	{
		qaws_mesh_2d *m = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL), *mp = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
		qaws_mesh_2d* fresh = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
		qaws_progress pr;
		tp_log log;
		qaws_status st, sp;
		unsigned int cancelled = 0, polls, same;
		int at[4];
		sp = which ? qaws_mesh_2d_quadrangulate(mp, 1, 4, NULL) : qaws_mesh_2d_remesh(mp, (qaws_scalar)0.1, NULL, NULL, 4, NULL);
		tp_attach(&pr, &log, 0);
		st = which ? qaws_mesh_2d_quadrangulate(m, 1, 4, &pr) : qaws_mesh_2d_remesh(m, (qaws_scalar)0.1, NULL, NULL, 4, &pr);
		same = (unsigned int)trt_same(m, mp);
		polls = (unsigned int)log.polls;
		sprintf(msg, "%s progress: %u reports, %u out of order, last stage open %d, last stage %u, %u polls; as without: %u (%s, %s)", which ? "quadrangulate" : "remesh",
			log.reports, log.bad, log.open, log.stage, polls, same, qaws_status_to_string(st), qaws_status_to_string(sp));
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && sp == QAWS_STATUS_OK && same && log.bad == 0 && !log.open && log.stage == 3 && polls >= 4, msg);
		at[0] = 1; at[1] = polls >= 4 ? (int)polls / 4 : 1; at[2] = polls >= 2 ? (int)polls / 2 : 1; at[3] = (int)polls;
		for (k = 0; k < 4; k++)
		{
			qaws_mesh_2d* t = trt_run(&cc, 1, QAWS_FILL_NON_ZERO, 1e-3, 0, 0, NULL);
			tp_attach(&pr, &log, at[k]);
			st = which ? qaws_mesh_2d_quadrangulate(t, 1, 4, &pr) : qaws_mesh_2d_remesh(t, (qaws_scalar)0.1, NULL, NULL, 4, &pr);
			cancelled += st == QAWS_STATUS_CANCELLED && trt_same(t, fresh);
			qaws_mesh_2d_destroy(t);
		}
		sprintf(msg, "%s cancelled at polls 1, %d, %d, %d of %u: %u of 4 with the mesh untouched", which ? "quadrangulate" : "remesh", at[1], at[2], at[3], polls,
			cancelled);
		printf("  %s\n", msg);
		TEST_ASSERT(cancelled == 4, msg);
		qaws_mesh_2d_destroy(m);
		qaws_mesh_2d_destroy(mp);
		qaws_mesh_2d_destroy(fresh);
	}
	qaws_curve_destroy(c);
}

/* the invariants edits keep: triangles counter-clockwise, every directed edge at most once, the boundary edges
   exactly the edges with no triangle across (the triangle on their left), every vertex used; the number of faults */
static unsigned int trt_check(qaws_mesh_2d const* m)
{
	unsigned int nt = qaws_mesh_2d_get_triangle_count(m), nv = qaws_mesh_2d_get_vertex_count(m), nb = qaws_mesh_2d_get_boundary_edge_count(m);
	unsigned int* tri = (unsigned int*)malloc(sizeof(unsigned int) * 3 * (nt + 1));
	unsigned char* used = (unsigned char*)calloc(nv + 1, 1);
	unsigned int i, j, k, q, bad = 0, open = 0;
	for (i = 0; i < nt; i++)
	{
		qaws_mesh_2d_get_triangle(&tri[3 * i], m, i);
		for (k = 0; k < 3; k++) used[tri[3 * i + k]] = 1;
		if (!(trt_cross(qaws_mesh_2d_get_vertex(m, tri[3 * i]), qaws_mesh_2d_get_vertex(m, tri[3 * i + 1]), qaws_mesh_2d_get_vertex(m, tri[3 * i + 2])) > 0)) bad++;
	}
	for (i = 0; i < nt; i++)
		for (k = 0; k < 3; k++)
		{
			unsigned int a = tri[3 * i + k], b = tri[3 * i + (k + 1) % 3], twin = 0, on = 0;
			for (j = 0; j < nt; j++)
				for (q = 0; q < 3; q++)
				{
					unsigned int u = tri[3 * j + q], w = tri[3 * j + (q + 1) % 3];
					if (j != i && u == a && w == b) bad++;
					twin |= u == b && w == a;
				}
			if (twin) continue;
			open++;
			for (j = 0; j < nb && !on; j++)
			{
				unsigned int e[2];
				qaws_mesh_2d_get_boundary_edge(e, m, j);
				on = e[0] == a && e[1] == b;
			}
			if (!on) bad++;
		}
	if (open != nb) bad++;
	for (i = 0; i < nv; i++) bad += !used[i];
	free(tri);
	free(used);
	return bad;
}

static unsigned long long trt_mix(unsigned long long h, void const* p, size_t n)
{
	unsigned char const* b = (unsigned char const*)p;
	while (n--) { h ^= *b++; h *= 1099511628211ull; }
	return h;
}

/* everything the getters show, hashed: a refused edit leaves it the same */
static unsigned long long trt_hash(qaws_mesh_2d const* m)
{
	unsigned long long h = 14695981039346656037ull;
	unsigned int i, n, v[4], c;
	qaws_scalar t;
	n = qaws_mesh_2d_get_vertex_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++)
	{
		qaws_vec2 p = qaws_mesh_2d_get_vertex(m, i);
		int s = qaws_mesh_2d_get_vertex_source(&c, &t, m, i);
		h = trt_mix(h, &p, sizeof p);
		h = trt_mix(h, &s, sizeof s);
		if (s) { h = trt_mix(h, &c, sizeof c); h = trt_mix(h, &t, sizeof t); }
	}
	n = qaws_mesh_2d_get_triangle_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++) { qaws_mesh_2d_get_triangle(v, m, i); h = trt_mix(h, v, 3 * sizeof(unsigned int)); }
	n = qaws_mesh_2d_get_quad_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++) { qaws_mesh_2d_get_quad(v, m, i); h = trt_mix(h, v, 4 * sizeof(unsigned int)); }
	n = qaws_mesh_2d_get_boundary_edge_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++) { qaws_mesh_2d_get_boundary_edge(v, m, i); h = trt_mix(h, v, 2 * sizeof(unsigned int)); }
	n = qaws_mesh_2d_get_constraint_edge_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++) { qaws_mesh_2d_get_constraint_edge(v, m, i); h = trt_mix(h, v, 2 * sizeof(unsigned int)); }
	n = qaws_mesh_2d_get_attribute_count(m); h = trt_mix(h, &n, sizeof n);
	for (i = 0; i < n; i++)
	{
		qaws_scalar const* a = NULL;
		qaws_mesh_2d_attribute_desc ad;
		qaws_mesh_2d_get_attribute(&a, &ad, m, i);
		h = trt_mix(h, &ad, sizeof ad);
		h = trt_mix(h, a, sizeof(qaws_scalar) * ad.components * qaws_mesh_2d_get_vertex_count(m));
	}
	return h;
}

/* attribute att (2 components) against the vertex positions: the largest difference */
static double trt_attr_off(qaws_mesh_2d const* m, unsigned int att)
{
	qaws_scalar const* a = NULL;
	unsigned int i;
	double off = 0;
	if (qaws_mesh_2d_get_attribute(&a, NULL, m, att) != QAWS_STATUS_OK) return 1e300;
	for (i = 0; i < qaws_mesh_2d_get_vertex_count(m); i++)
	{
		qaws_vec2 p = qaws_mesh_2d_get_vertex(m, i);
		double d = hypot((double)a[2 * i] - p.x, (double)a[2 * i + 1] - p.y);
		if (d > off) off = d;
	}
	return off;
}

/* attributes carried through a remesh or quadrangulation: att the positions (LINEAR, 2 components) within tol of
   the vertices, att + 1 a constant 7 (LINEAR) within tol, att + 2 ids (NEAREST) among the integers below ids; the
   faults */
static unsigned int trt_carried(qaws_mesh_2d const* m, unsigned int att, unsigned int ids, double tol)
{
	qaws_scalar const *c = NULL, *id = NULL;
	qaws_mesh_2d_attribute_desc d0, d1, d2;
	unsigned int i, bad = 0;
	if (qaws_mesh_2d_get_attribute_count(m) != 3 || qaws_mesh_2d_get_attribute(NULL, &d0, m, att) != QAWS_STATUS_OK
		|| qaws_mesh_2d_get_attribute(&c, &d1, m, att + 1) != QAWS_STATUS_OK || qaws_mesh_2d_get_attribute(&id, &d2, m, att + 2) != QAWS_STATUS_OK)
		return 1000000;
	bad += d0.components != 2 || d0.rule != QAWS_MESH_2D_ATTRIBUTE_LINEAR;
	bad += d1.components != 1 || d1.rule != QAWS_MESH_2D_ATTRIBUTE_LINEAR;
	bad += d2.components != 1 || d2.rule != QAWS_MESH_2D_ATTRIBUTE_NEAREST;
	bad += !(trt_attr_off(m, att) <= tol);
	for (i = 0; i < qaws_mesh_2d_get_vertex_count(m); i++)
	{
		bad += !(fabs((double)c[i] - 7) <= tol);
		bad += id[i] != floor(id[i]) || id[i] < 0 || id[i] >= (qaws_scalar)ids;
	}
	return bad;
}

static double trt_area(qaws_mesh_2d const* m)
{
	trt_stats s;
	trt_measure(m, &s);
	return s.area;
}

/* edits on a unit square from arrays: the diagonal split at its midpoint, a face split at its centroid, a border flip
   refused, a collapse; refusals leave the mesh the same; attributes of each rule mixed at the new vertices */
static void test_edits(void)
{
	static qaws_scalar const p[8] = { 0, 0, 1, 0, 1, 1, 0, 1 };
	static unsigned int const f[6] = { 0, 1, 2, 0, 2, 3 };
	qaws_scalar ang[4] = { 3, 0, -3, 0 }, dir[8] = { 1, 0, 0, 1, 0, 1, 0, 1 }, id[4] = { 10, 11, 12, 13 };
	qaws_scalar outside[2] = { 2, 2 }, on[2] = { 1, (qaws_scalar)0.25 };
	qaws_mesh_2d_desc d;
	qaws_mesh_2d_attribute_desc ad;
	qaws_mesh_2d* m = NULL;
	qaws_status s1, s2, s3, s4, s5, s6, r[8];
	unsigned int nv = 0, nf = 0, nt1, nt2, nt3, nb1, at[4], nrefused = 0, k;
	unsigned long long h;
	qaws_scalar const *va = NULL, *vd = NULL, *vi = NULL;
	double aoff;
	char msg[600];
	memset(&d, 0, sizeof d);
	d.positions = p; d.vertex_count = 4; d.face_vertices = f; d.face_count = 2;
	if (qaws_mesh_2d_create(&m, &d) != QAWS_STATUS_OK || !m) { TEST_ASSERT(0, "square from arrays: created"); return; }
	memset(&ad, 0, sizeof ad);
	ad.components = 2; ad.rule = QAWS_MESH_2D_ATTRIBUTE_LINEAR;
	s1 = qaws_mesh_2d_add_attribute(&at[0], m, p, &ad);
	ad.components = 1; ad.rule = QAWS_MESH_2D_ATTRIBUTE_ANGLE;
	s1 = s1 ? s1 : qaws_mesh_2d_add_attribute(&at[1], m, ang, &ad);
	ad.components = 2; ad.rule = QAWS_MESH_2D_ATTRIBUTE_NORMALIZED;
	s1 = s1 ? s1 : qaws_mesh_2d_add_attribute(&at[2], m, dir, &ad);
	ad.components = 1; ad.rule = QAWS_MESH_2D_ATTRIBUTE_NEAREST;
	s1 = s1 ? s1 : qaws_mesh_2d_add_attribute(&at[3], m, id, &ad);
	/* a flip there and back */
	s4 = qaws_mesh_2d_flip_edge(m, 0, 2);
	s4 = s4 ? s4 : qaws_mesh_2d_flip_edge(m, 1, 3);
	s2 = qaws_mesh_2d_split_edge(&nv, m, NULL, 0, 2);
	nt1 = qaws_mesh_2d_get_triangle_count(m);
	qaws_mesh_2d_get_attribute(&va, NULL, m, at[1]);
	qaws_mesh_2d_get_attribute(&vd, NULL, m, at[2]);
	qaws_mesh_2d_get_attribute(&vi, NULL, m, at[3]);
	aoff = fabs(fabs((double)va[4]) - TRT_PI) + fabs((double)vd[8] - sqrt(0.5)) + fabs((double)vd[9] - sqrt(0.5)) + fabs((double)vi[4] - 10);
	s3 = qaws_mesh_2d_split_face(&nf, m, NULL, 0);
	nt2 = qaws_mesh_2d_get_triangle_count(m);
	/* refusals: the mesh the same after each */
	h = trt_hash(m);
	r[0] = qaws_mesh_2d_flip_edge(m, 0, 1);                       /* a boundary edge */
	r[1] = qaws_mesh_2d_split_face(NULL, m, outside, 0);          /* outside the face */
	r[2] = qaws_mesh_2d_collapse_edge(m, 0, 4, NULL);             /* a boundary vertex across an inner edge */
	r[3] = qaws_mesh_2d_collapse_edge(m, 1, 0, NULL);             /* along the boundary: (1, 2, 5) would turn over */
	r[4] = qaws_mesh_2d_split_edge(NULL, m, outside, 0, 4);       /* past the edge's triangles */
	r[5] = qaws_mesh_2d_split_edge(NULL, m, NULL, 1, 3);          /* no such edge */
	r[6] = qaws_mesh_2d_split_face(NULL, m, NULL, 99);            /* no such face */
	r[7] = qaws_mesh_2d_collapse_edge(m, 0, 77, NULL);            /* no such vertex */
	for (k = 0; k < 5; k++) nrefused += r[k] == QAWS_STATUS_INVALID_TOPOLOGY;
	for (k = 5; k < 8; k++) nrefused += r[k] == QAWS_STATUS_INVALID_ARGUMENT;
	nrefused += trt_hash(m) == h;
	s5 = qaws_mesh_2d_collapse_edge(m, nf, nv, NULL);
	nt3 = qaws_mesh_2d_get_triangle_count(m);
	nb1 = qaws_mesh_2d_get_boundary_edge_count(m);
	/* boundary splits at a given point and at the midpoint */
	s6 = qaws_mesh_2d_split_edge(NULL, m, on, 1, 2) == QAWS_STATUS_OK ? qaws_mesh_2d_split_edge(NULL, m, NULL, 0, 1) : QAWS_STATUS_INTERNAL_ERROR;
	sprintf(msg, "square edited: attributes %s; split edge %s (vertex %u, %u triangles; angle %.6f, direction %.6f %.6f, id %.0f), split face %s (vertex %u, %u triangles), "
		"%u of 9 refusals right and unchanged, collapse %s (%u triangles, %u boundary edges), flips %s, boundary splits %s: %u vertices, %u boundary edges, area %.15f, "
		"%u faults, positions attribute off by %.2e",
		qaws_status_to_string(s1), qaws_status_to_string(s2), nv, nt1, va ? (double)va[4] : 0.0, vd ? (double)vd[8] : 0.0, vd ? (double)vd[9] : 0.0, vi ? (double)vi[4] : 0.0,
		qaws_status_to_string(s3), nf, nt2, nrefused, qaws_status_to_string(s5), nt3, nb1, qaws_status_to_string(s4), qaws_status_to_string(s6),
		qaws_mesh_2d_get_vertex_count(m), qaws_mesh_2d_get_boundary_edge_count(m), trt_area(m), trt_check(m), trt_attr_off(m, at[0]));
	printf("  %s\n", msg);
	TEST_ASSERT(s1 == QAWS_STATUS_OK && s2 == QAWS_STATUS_OK && nv == 4 && nt1 == 4 && aoff < 1e-6 && s3 == QAWS_STATUS_OK && nf == 5 && nt2 == 6
		&& nrefused == 9 && s5 == QAWS_STATUS_OK && nt3 == 4 && nb1 == 4 && s4 == QAWS_STATUS_OK && s6 == QAWS_STATUS_OK
		&& qaws_mesh_2d_get_vertex_count(m) == 7 && qaws_mesh_2d_get_boundary_edge_count(m) == 6 && fabs(trt_area(m) - 1) < 1e-12 && trt_check(m) == 0
		&& trt_attr_off(m, at[0]) < 1e-6, msg);
	/* the attribute calls themselves */
	{
		qaws_scalar zero[16];
		qaws_mesh_2d_attribute_desc got;
		unsigned int a = 0;
		qaws_status e0, e1, e2, e3;
		memset(zero, 0, sizeof zero);
		ad.components = 17;
		e0 = qaws_mesh_2d_add_attribute(&a, m, NULL, &ad);
		ad.components = 0;
		e1 = qaws_mesh_2d_add_attribute(&a, m, NULL, &ad);
		e2 = qaws_mesh_2d_remove_attribute(m, at[0]);
		e3 = qaws_mesh_2d_get_attribute(NULL, &got, m, 0);
		sprintf(msg, "attribute calls: 17 and 0 components %s, %s; after removing the first, %u left, the first now %u components rule %d (%s); remesh of a mesh from arrays %s",
			qaws_status_to_string(e0), qaws_status_to_string(e1), qaws_mesh_2d_get_attribute_count(m), got.components, (int)got.rule, qaws_status_to_string(e3),
			qaws_status_to_string(qaws_mesh_2d_remesh(m, (qaws_scalar)0.1, NULL, NULL, 2, NULL)));
		TEST_ASSERT(e0 == QAWS_STATUS_INVALID_ARGUMENT && e1 == QAWS_STATUS_INVALID_ARGUMENT && e2 == QAWS_STATUS_OK && qaws_mesh_2d_get_attribute_count(m) == 3
			&& e3 == QAWS_STATUS_OK && got.components == 1 && got.rule == QAWS_MESH_2D_ATTRIBUTE_ANGLE
			&& qaws_mesh_2d_set_attribute(m, 0, zero) == QAWS_STATUS_OK && qaws_mesh_2d_remove_attribute(m, 3) == QAWS_STATUS_INVALID_ARGUMENT, msg);
	}
	qaws_mesh_2d_destroy(m);
	/* a quadrilateral beside a triangle: edits that touch the quadrilateral are unsupported */
	{
		static qaws_scalar const qp[10] = { 0, 0, 1, 0, 1, 1, 0, 1, 2, 0 };
		static unsigned int const qf[7] = { 0, 1, 2, 3, 1, 4, 2 }, qs[2] = { 4, 3 };
		qaws_status u0 = QAWS_STATUS_OK, u1 = QAWS_STATUS_OK, u2 = QAWS_STATUS_OK, u3 = QAWS_STATUS_OK;
		memset(&d, 0, sizeof d);
		d.positions = qp; d.vertex_count = 5; d.face_vertices = qf; d.face_sizes = qs; d.face_count = 2;
		m = NULL;
		if (qaws_mesh_2d_create(&m, &d) == QAWS_STATUS_OK && m)
		{
			u0 = qaws_mesh_2d_split_edge(NULL, m, NULL, 1, 2);
			u1 = qaws_mesh_2d_split_edge(NULL, m, NULL, 0, 1);
			u2 = qaws_mesh_2d_collapse_edge(m, 4, 1, NULL);
			u3 = qaws_mesh_2d_split_face(NULL, m, NULL, 0);
		}
		sprintf(msg, "quad beside a triangle: split shared edge %s, split quad edge %s, collapse onto a quad corner %s, split the triangle %s",
			qaws_status_to_string(u0), qaws_status_to_string(u1), qaws_status_to_string(u2), qaws_status_to_string(u3));
		TEST_ASSERT(m && u0 == QAWS_STATUS_UNSUPPORTED_OPERATION && u1 == QAWS_STATUS_UNSUPPORTED_OPERATION && u2 == QAWS_STATUS_UNSUPPORTED_OPERATION
			&& u3 == QAWS_STATUS_OK && qaws_mesh_2d_get_triangle_count(m) == 3, msg);
		qaws_mesh_2d_destroy(m);
	}
}

/* edits on a triangulated square with a constraint along y = 1: boundary and constraint splits stay on their curves
   and split the feature edges, a constraint flip and corner collapses refused, free flips and collapses keep the area;
   remeshing and quadrangulation after carry the attributes (positions, a constant, ids) onto the new vertices */
static void test_edits_on_curves(void)
{
	static double const sq[8] = { 0, 0, 4, 0, 4, 4, 0, 4 };
	qaws_curve *box = trt_poly(sq, 4), *line = NULL;
	qaws_curve const *cb = box, *cl;
	qaws_path_2d pp, cp;
	qaws_triangulate_desc d;
	qaws_mesh_2d* m = NULL;
	qaws_mesh_2d_attribute_desc ad;
	qaws_scalar* pos;
	trt_stats s;
	unsigned int nb0, nc0, nv0, i, k, e[2], att = 0, nv = 0, nc = 0, flipped = 0, collapsed = 0, slid = 0, refused, src = 0, csrc = 0;
	unsigned int r_flip, r_corner = 0, r_across = 0;
	qaws_status sb = QAWS_STATUS_INTERNAL_ERROR, sc = QAWS_STATUS_INTERNAL_ERROR, rm;
	unsigned long long h;
	char msg[600];
	{
		qaws_scalar l[4] = { 0, 1, 4, 1 };
		qaws_curve_create_polyline_2d(&line, l, 2, 0);
	}
	cl = line;
	pp.curves = &cb; pp.curve_count = 1; pp.closed = 1;
	cp.curves = &cl; cp.curve_count = 1; cp.closed = 0;
	memset(&d, 0, sizeof(d));
	d.paths = &pp; d.path_count = 1; d.fill_rule = QAWS_FILL_NON_ZERO;
	d.constraints = &cp; d.constraint_count = 1;
	d.max_area = (qaws_scalar)0.3;
	if (qaws_triangulate_region_2d(&m, &d) != QAWS_STATUS_OK || !m)
	{
		TEST_ASSERT(0, "constrained square for edits: triangulated");
		qaws_curve_destroy(box); qaws_curve_destroy(line);
		return;
	}
	nv0 = qaws_mesh_2d_get_vertex_count(m);
	nb0 = qaws_mesh_2d_get_boundary_edge_count(m);
	nc0 = qaws_mesh_2d_get_constraint_edge_count(m);
	pos = (qaws_scalar*)malloc(sizeof(qaws_scalar) * 2 * nv0);
	for (i = 0; i < nv0; i++) { qaws_vec2 q = qaws_mesh_2d_get_vertex(m, i); pos[2 * i] = q.x; pos[2 * i + 1] = q.y; }
	memset(&ad, 0, sizeof ad);
	ad.components = 2; ad.rule = QAWS_MESH_2D_ATTRIBUTE_LINEAR;
	qaws_mesh_2d_add_attribute(&att, m, pos, &ad);
	ad.components = 1;
	for (i = 0; i < nv0; i++) pos[i] = 7;
	qaws_mesh_2d_add_attribute(&k, m, pos, &ad);
	ad.rule = QAWS_MESH_2D_ATTRIBUTE_NEAREST;
	for (i = 0; i < nv0; i++) pos[i] = (qaws_scalar)i;
	qaws_mesh_2d_add_attribute(&k, m, pos, &ad);
	free(pos);
	/* a boundary edge and a constraint edge split at their midpoints */
	qaws_mesh_2d_get_boundary_edge(e, m, 0);
	sb = qaws_mesh_2d_split_edge(&nv, m, NULL, e[0], e[1]);
	src = qaws_mesh_2d_get_vertex_source(NULL, NULL, m, nv) != 0;
	qaws_mesh_2d_get_constraint_edge(e, m, 0);
	sc = qaws_mesh_2d_split_edge(&nc, m, NULL, e[0], e[1]);
	csrc = qaws_mesh_2d_get_vertex_source(NULL, NULL, m, nc) != 0;
	/* refusals: the constraint edge's flip, collapsing a corner of the box (along the boundary), a boundary vertex
	   across an inner edge */
	h = trt_hash(m);
	r_flip = qaws_mesh_2d_flip_edge(m, e[0], nc) == QAWS_STATUS_INVALID_TOPOLOGY;
	for (i = 0; i < qaws_mesh_2d_get_boundary_edge_count(m) && !r_corner; i++)
	{
		qaws_vec2 q;
		qaws_mesh_2d_get_boundary_edge(e, m, i);
		q = qaws_mesh_2d_get_vertex(m, e[0]);
		if (fabs((double)q.x - 4) < 1e-9 && fabs((double)q.y - 4) < 1e-9) r_corner = qaws_mesh_2d_collapse_edge(m, e[0], e[1], NULL) == QAWS_STATUS_INVALID_TOPOLOGY;
	}
	for (i = 0; i < qaws_mesh_2d_get_triangle_count(m) && !r_across; i++)
	{
		unsigned int v[3];
		qaws_mesh_2d_get_triangle(v, m, i);
		for (k = 0; k < 3 && !r_across; k++)
		{
			unsigned int a = v[k], b = v[(k + 1) % 3], j, feat = 0;
			for (j = 0; j < qaws_mesh_2d_get_boundary_edge_count(m) + qaws_mesh_2d_get_constraint_edge_count(m); j++)
			{
				if (j < qaws_mesh_2d_get_boundary_edge_count(m)) qaws_mesh_2d_get_boundary_edge(e, m, j);
				else qaws_mesh_2d_get_constraint_edge(e, m, j - qaws_mesh_2d_get_boundary_edge_count(m));
				feat |= (e[0] == a && e[1] == b) || (e[0] == b && e[1] == a);
			}
			if (!feat && qaws_mesh_2d_get_vertex_source(NULL, NULL, m, a))
				r_across = qaws_mesh_2d_collapse_edge(m, a, b, NULL) == QAWS_STATUS_INVALID_TOPOLOGY;
		}
	}
	refused = r_flip + r_corner + r_across + (trt_hash(m) == h);
	/* the first free flip, the first collapse of a free vertex, the first slide of a boundary vertex along the boundary */
	for (i = 0; i < qaws_mesh_2d_get_triangle_count(m) && !flipped; i++)
	{
		unsigned int v[3];
		qaws_mesh_2d_get_triangle(v, m, i);
		for (k = 0; k < 3 && !flipped; k++) flipped = qaws_mesh_2d_flip_edge(m, v[k], v[(k + 1) % 3]) == QAWS_STATUS_OK;
	}
	for (i = 0; i < qaws_mesh_2d_get_triangle_count(m) && !collapsed; i++)
	{
		unsigned int v[3];
		qaws_mesh_2d_get_triangle(v, m, i);
		for (k = 0; k < 3 && !collapsed; k++)
			if (!qaws_mesh_2d_get_vertex_source(NULL, NULL, m, v[k])) collapsed = qaws_mesh_2d_collapse_edge(m, v[k], v[(k + 1) % 3], NULL) == QAWS_STATUS_OK;
	}
	for (i = 0; i < qaws_mesh_2d_get_boundary_edge_count(m) && !slid; i++)
	{
		qaws_mesh_2d_get_boundary_edge(e, m, i);
		slid = qaws_mesh_2d_collapse_edge(m, e[0], e[1], NULL) == QAWS_STATUS_OK;
	}
	trt_measure(m, &s);
	sprintf(msg, "constrained square edited: boundary split %s (source %u), constraint split %s (source %u); boundary edges %u (%u before), constraint edges %u (%u before), "
		"%u of 4 refusals right and unchanged; flip %u, free collapse %u, boundary slide %u; area %.12f of 16, vertices on their curves within %.1e, %u faults, "
		"positions attribute off by %.2e",
		qaws_status_to_string(sb), src, qaws_status_to_string(sc), csrc, qaws_mesh_2d_get_boundary_edge_count(m), nb0, qaws_mesh_2d_get_constraint_edge_count(m), nc0,
		refused, flipped, collapsed, slid, s.area, s.on_curve, trt_check(m), trt_attr_off(m, att));
	printf("  %s\n", msg);
	TEST_ASSERT(sb == QAWS_STATUS_OK && src && sc == QAWS_STATUS_OK && csrc && qaws_mesh_2d_get_boundary_edge_count(m) == nb0 && qaws_mesh_2d_get_constraint_edge_count(m) == nc0 + 1
		&& refused == 4 && flipped && collapsed && slid && fabs(s.area - 16) < 1e-9 && s.on_curve < (TRT_F32 ? 1e-5 : 1e-12) && trt_check(m) == 0
		&& trt_attr_off(m, att) < (TRT_F32 ? 1e-5 : 1e-12), msg);
	rm = qaws_mesh_2d_remesh(m, (qaws_scalar)0.5, NULL, NULL, 2, NULL);
	trt_measure(m, &s);
	k = trt_carried(m, att, nv0, (TRT_F32 ? 1e-4 : 1e-9) * 4);
	sprintf(msg, "edited constrained square remeshed: %s, %u vertices, %u attributes, positions attribute off by %.2e, %u attribute faults, area %.12f, %u faults",
		qaws_status_to_string(rm), qaws_mesh_2d_get_vertex_count(m), qaws_mesh_2d_get_attribute_count(m), trt_attr_off(m, att), k, s.area, trt_check(m));
	printf("  %s\n", msg);
	TEST_ASSERT(rm == QAWS_STATUS_OK && k == 0 && fabs(s.area - 16) < 1e-9 && trt_check(m) == 0, msg);
	rm = qaws_mesh_2d_quadrangulate(m, 1, 4, NULL);
	k = trt_carried(m, att, nv0, (TRT_F32 ? 1e-4 : 1e-9) * 4);
	sprintf(msg, "then quadrangulated (all quads, 4 smoothings): %s, %u vertices, %u attributes, positions attribute off by %.2e, %u attribute faults",
		qaws_status_to_string(rm), qaws_mesh_2d_get_vertex_count(m), qaws_mesh_2d_get_attribute_count(m), trt_attr_off(m, att), k);
	printf("  %s\n", msg);
	TEST_ASSERT(rm == QAWS_STATUS_OK && k == 0, msg);
	qaws_mesh_2d_destroy(m);
	qaws_curve_destroy(box);
	qaws_curve_destroy(line);
}

int test_91_triangulate_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 91: triangulating regions of curves\n");
	test_square();
	test_disc();
	test_annulus();
	test_degenerate();
	test_refine();
	test_remesh();
	test_constraints_and_quads();
	test_progress();
	test_progress_in_place();
	test_edits();
	test_edits_on_curves();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
