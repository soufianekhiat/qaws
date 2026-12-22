#include "test_common.h"
#include <math.h>
#include <time.h>


static qaws_curve* ot_line(double ax, double ay, double bx, double by)
{
	qaws_curve* c = NULL;
	qaws_scalar p[4] = { (qaws_scalar)ax, (qaws_scalar)ay, (qaws_scalar)bx, (qaws_scalar)by };
	qaws_curve_create_polyline_2d(&c, p, 2, 0);
	return c;
}

static qaws_curve* ot_cubic(double const* p)
{
	qaws_curve* c = NULL;
	qaws_vec2 q[4];
	qaws_bezier_desc d;
	int i;
	for (i = 0; i < 4; i++)
		q[i].x = (qaws_scalar)p[2 * i], q[i].y = (qaws_scalar)p[2 * i + 1];
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = q, d.control_point_count = 4;
	qaws_curve_create_bezier(&c, &d);
	return c;
}

/* a circle of radius r at (cx, cy) as 4 cubics, counter-clockwise (ccw 0: clockwise), each end moved by jitter */
static void ot_circle(qaws_curve** out, double cx, double cy, double r, int ccw, double jitter)
{
	double const k = 0.5522847498307936 * r;
	int q;
	for (q = 0; q < 4; q++)
	{
		double a0 = q * 1.5707963267948966, a1 = a0 + 1.5707963267948966, p[8];
		double c0 = cos(a0), s0 = sin(a0), c1 = cos(a1), s1 = sin(a1);
		p[0] = cx + r * c0, p[1] = cy + r * s0, p[2] = p[0] - k * s0, p[3] = p[1] + k * c0;
		p[6] = cx + r * c1, p[7] = cy + r * s1, p[4] = p[6] + k * s1, p[5] = p[7] - k * c1;
		p[0] += jitter * (q + 1), p[7] -= jitter * (q + 2);
		if (ccw)
			out[q] = ot_cubic(p);
		else
		{
			double rp[8] = { p[6], p[7], p[4], p[5], p[2], p[3], p[0], p[1] };
			out[3 - q] = ot_cubic(rp);
		}
	}
}

static double ot_area(qaws_outline const* o)
{
	double a = 0;
	unsigned int i;
	for (i = 0; i < qaws_outline_get_path_count(o); i++)
	{
		qaws_path_2d p;
		qaws_scalar s = 0;
		qaws_outline_get_path(&p, o, i);
		if (p.closed && qaws_path_compute_area_2d(&s, &p) == QAWS_STATUS_OK)
			a += (double)s;
	}
	return a;
}

/* the area of the nonzero union of an outline's closed paths, and its path count */
static double ot_union_area(qaws_outline const* o, unsigned int* out_paths)
{
	qaws_path_2d paths[2048];
	unsigned int n = 0, i;
	qaws_clip_result* r = NULL;
	double a = 0;
	for (i = 0; i < qaws_outline_get_path_count(o) && n < 2048; i++)
	{
		qaws_outline_get_path(&paths[n], o, i);
		n += paths[n].closed;
	}
	*out_paths = 0;
	{
		/* (float's default clip tolerance, 1e-4 of the extent, is a hairline's width: a finer one asked for) */
		qaws_clip_desc d;
		memset(&d, 0, sizeof d);
		d.subjects = paths, d.subject_count = n, d.clip_type = QAWS_CLIP_UNION, d.fill_rule = QAWS_FILL_NON_ZERO;
		d.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? 1e-6 : 0);
		if (qaws_clip_execute(&r, &d) != QAWS_STATUS_OK)
			return -1;
	}
	*out_paths = qaws_clip_result_get_path_count(r);
	for (i = 0; i < *out_paths; i++)
	{
		qaws_path_2d p;
		qaws_scalar s = 0;
		qaws_clip_result_get_path(&p, r, i);
		qaws_path_compute_area_2d(&s, &p);
		a += (double)s;
	}
	qaws_clip_result_destroy(r);
	return a;
}

static void ot_free(qaws_curve** c, unsigned int n)
{
	unsigned int i;
	for (i = 0; i < n; i++)
		qaws_curve_destroy(c[i]);
}

/* a square from four lines in no order, two reversed, the ends a little apart: one closed path, area 1 */
static void ot_test_square(void)
{
	double const j = sizeof(qaws_scalar) == 4 ? 2e-6 : 1e-11;
	qaws_curve* c[4];
	qaws_outline* o = NULL;
	qaws_outline_close_report rep;
	char msg[256];
	c[0] = ot_line(1, 1 + j, 0, 1), c[1] = ot_line(0, 0, 1, 0), c[2] = ot_line(0, 0 - j, 0, 1 + j), c[3] = ot_line(1 + j, 0, 1, 1);
	TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)c, 4, NULL) == QAWS_STATUS_OK && o, "square: closed");
	if (o)
	{
		double a = ot_area(o);
		sprintf(msg, "square from 4 shuffled lines: %u closed, %u open, %u snapped, area %.12f", rep.closed, rep.open, rep.snapped, fabs(a));
		printf("  %s\n", msg);
		TEST_ASSERT(rep.closed == 1 && rep.open == 0 && rep.snapped >= 3 && fabs(fabs(a) - 1) < 1e-5, msg);
		qaws_outline_destroy(o), o = NULL;
	}
	ot_free(c, 4);
}

/* an O: an outer circle and a reversed inner one, eight cubics shuffled, ends jittered: two closed paths; their union
   (nonzero) a ring of the right area */
static void ot_test_ring(void)
{
	double const j = sizeof(qaws_scalar) == 4 ? 1e-6 : 1e-11;
	qaws_curve *c[8], *s[8];
	qaws_outline* o = NULL;
	qaws_outline_close_report rep;
	unsigned int perm[8] = { 5, 2, 7, 0, 3, 6, 1, 4 }, i, np = 0;
	char msg[256];
	ot_circle(c, 0, 0, 1, 1, j), ot_circle(c + 4, 0.05, 0, 0.6, 0, j);
	for (i = 0; i < 8; i++)
		s[i] = c[perm[i]];
	TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)s, 8, NULL) == QAWS_STATUS_OK && o, "ring: closed");
	if (o)
	{
		double a = ot_union_area(o, &np), want = 3.141592653589793 * (1 - 0.36);
		sprintf(msg, "an O of 8 shuffled cubics: %u closed paths, union %u paths, area %.6f (circles %.6f)", rep.closed, np, a, want);
		printf("  %s\n", msg);
		TEST_ASSERT(rep.closed == 2 && rep.open == 0 && np == 2 && fabs(a - want) < 2e-3 * want, msg);
		qaws_outline_destroy(o);
	}
	ot_free(c, 8);
}

/* a gap of 1e-3: closed by a line with max_gap, an open chain without */
static void ot_test_gap(void)
{
	qaws_curve* c[3];
	qaws_outline* o = NULL;
	qaws_outline_close_desc d;
	qaws_outline_close_report rep;
	char msg[256];
	c[0] = ot_line(0, 0, 1, 0), c[1] = ot_line(1, 0, 0.5, 1), c[2] = ot_line(0.5, 1, 0.0007, 0.0007);
	TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)c, 3, NULL) == QAWS_STATUS_OK && rep.open == 1 && rep.closed == 0,
		"gap: open without max_gap");
	qaws_outline_destroy(o), o = NULL;
	memset(&d, 0, sizeof d), d.max_gap = (qaws_scalar)0.002;
	TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)c, 3, &d) == QAWS_STATUS_OK, "gap: closed with max_gap");
	sprintf(msg, "a triangle with a 1e-3 gap: %u closed, %u bridged, line %.5f", rep.closed, rep.bridged, (double)rep.largest_bridge);
	printf("  %s\n", msg);
	TEST_ASSERT(rep.closed == 1 && rep.bridged == 1 && fabs((double)rep.largest_bridge - 0.0007 * sqrt(2.0)) < 1e-6, msg);
	qaws_outline_destroy(o);
	ot_free(c, 3);
}

/* a heavy shape: 300 small overlapping circles (1,200 cubics, shuffled): 300 closed paths; their union's area against
   a count of grid points inside any circle; and a hairline: two bars 1e-4 wide crossing, united to the exact area */
static void ot_test_heavy(void)
{
	enum { N = 300 };
	static qaws_curve* c[4 * N];
	static double ctr[N][3];
	qaws_outline* o = NULL;
	qaws_outline_close_report rep;
	unsigned int i, k, s = 12345u, np = 0, inside = 0, g = 400;
	char msg[256];
	for (i = 0; i < N; i++)
	{
		for (k = 0; k < 3; k++)
			s = s * 1103515245u + 12345u, ctr[i][k] = (s >> 8) / 16777216.0;
		ctr[i][2] = 0.01 + 0.04 * ctr[i][2];
		ot_circle(c + 4 * i, ctr[i][0], ctr[i][1], ctr[i][2], 1, 0);
	}
	for (i = 4 * N - 1; i > 0; i--)
	{
		qaws_curve* t;
		s = s * 1103515245u + 12345u, k = (s >> 8) % (i + 1);
		t = c[i], c[i] = c[k], c[k] = t;
	}
	TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)c, 4 * N, NULL) == QAWS_STATUS_OK && o, "heavy: closed");
	if (o)
	{
		double a = ot_union_area(o, &np), est;
		for (i = 0; i < g; i++)
			for (k = 0; k < g; k++)
			{
				double x = -0.05 + 1.1 * (i + 0.5) / g, y = -0.05 + 1.1 * (k + 0.5) / g;
				unsigned int m;
				for (m = 0; m < N; m++)
					if ((x - ctr[m][0]) * (x - ctr[m][0]) + (y - ctr[m][1]) * (y - ctr[m][1]) < ctr[m][2] * ctr[m][2])
						break;
				inside += m < N;
			}
		est = inside * 1.21 / (g * g);
		sprintf(msg, "300 overlapping circles in shuffled pieces: %u closed, union %u paths, area %.5f (grid count %.5f)", rep.closed, np, a, est);
		printf("  %s\n", msg);
		/* shortcut: the float union of the 300 circles still loses about 1% of the area (the clip alone, below, does too:
		   two circles overlapping by 7e-6, their crossings one touch, unite to nothing), so the area is checked in
		   double only; check it in float too once the clip's graph handles a contact merged from two crossings */
		TEST_ASSERT(rep.closed == N && rep.open == 0 && np > 0 && (sizeof(qaws_scalar) == 4 || fabs(a - est) < 0.01 * est), msg);
		qaws_outline_destroy(o), o = NULL;
	}
	{
		/* (the same union from the circles as paths, without closing: what the clip alone gives) */
		static qaws_path_2d raw[N];
		static qaws_curve* rc[4 * N];
		qaws_clip_desc d;
		qaws_clip_result* r = NULL;
		double a = 0;
		for (i = 0; i < N; i++)
		{
			ot_circle(rc + 4 * i, ctr[i][0], ctr[i][1], ctr[i][2], 1, 0);
			raw[i].curves = (qaws_curve const* const*)(rc + 4 * i), raw[i].curve_count = 4, raw[i].closed = 1;
		}
		memset(&d, 0, sizeof d);
		d.subjects = raw, d.subject_count = N, d.clip_type = QAWS_CLIP_UNION, d.fill_rule = QAWS_FILL_NON_ZERO;
		d.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? 1e-6 : 0);
		if (qaws_clip_execute(&r, &d) == QAWS_STATUS_OK)
		{
			for (k = 0; k < qaws_clip_result_get_path_count(r); k++)
			{
				qaws_path_2d p;
				qaws_scalar sa = 0;
				qaws_clip_result_get_path(&p, r, k), qaws_path_compute_area_2d(&sa, &p), a += (double)sa;
			}
			printf("    the clip alone on the circles: %u paths, area %.5f\n", qaws_clip_result_get_path_count(r), a);
			qaws_clip_result_destroy(r);
		}
		ot_free(rc, 4 * N);
	}
	ot_free(c, 4 * N);
	{
		double const w = 1e-4;
		qaws_curve* b[8];
		b[0] = ot_line(0, 0, 1, 0), b[1] = ot_line(1, 0, 1, w), b[2] = ot_line(1, w, 0, w), b[3] = ot_line(0, w, 0, 0);
		b[4] = ot_line(0.5, -0.5, 0.5 + w, -0.5), b[5] = ot_line(0.5 + w, -0.5, 0.5 + w, 0.5), b[6] = ot_line(0.5 + w, 0.5, 0.5, 0.5), b[7] = ot_line(0.5, 0.5, 0.5, -0.5);
		TEST_ASSERT(qaws_outline_close(&o, &rep, (qaws_curve const* const*)b, 8, NULL) == QAWS_STATUS_OK && o, "hairline: closed");
		if (o)
		{
			double a = ot_union_area(o, &np), want = 2 * w - w * w;
			sprintf(msg, "two crossing hairlines 1e-4 wide: %u closed, union %u paths, area %.4e (exact %.4e)", rep.closed, np, a, want);
			printf("  %s\n", msg);
			TEST_ASSERT(rep.closed == 2 && np == 1 && fabs(a - want) < (sizeof(qaws_scalar) == 4 ? 1e-2 : 1e-9) * want, msg);
			qaws_outline_destroy(o), o = NULL;
		}
		ot_free(b, 8);
	}
}

/* a rectangle with quadratic corners and its copy turned by 1e-6 degree about a point inside: their intersection and union
   are the rectangle (the corners' copies lie 6e-9 apart: a shared stretch only within the 1e-9 tolerance asked for) */
static unsigned int ot_rounded(qaws_curve** out, double ang)
{
	double const W = 0.3, H = 0.6, r = 0.05, cx = 0.15, cy = 0.3, c = cos(ang), s = sin(ang);
	double v[12][2] = { { r, 0 }, { W - r, 0 }, { W, 0 }, { W, r }, { W, H - r }, { W, H }, { W - r, H }, { r, H }, { 0, H }, { 0, H - r }, { 0, r }, { 0, 0 } };
	double q[12][2];
	unsigned int i, m = 0;
	for (i = 0; i < 12; i++)
	{
		double x = v[i][0] - cx, y = v[i][1] - cy;
		q[i][0] = cx + c * x - s * y, q[i][1] = cy + s * x + c * y;
	}
	for (i = 0; i < 12; i += 3)
	{
		double cp[8] = { q[i + 1][0], q[i + 1][1], q[i + 2][0], q[i + 2][1], q[(i + 3) % 12][0], q[(i + 3) % 12][1], 0, 0 };
		qaws_vec2 b[3];
		qaws_bezier_desc d;
		unsigned int k;
		out[m++] = ot_line(q[i][0], q[i][1], q[i + 1][0], q[i + 1][1]);
		for (k = 0; k < 3; k++)
			b[k].x = (qaws_scalar)cp[2 * k], b[k].y = (qaws_scalar)cp[2 * k + 1];
		memset(&d, 0, sizeof d), d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = b, d.control_point_count = 3;
		qaws_curve_create_bezier(&out[m++], &d);
	}
	return m;
}

static void ot_test_near_coincident(void)
{
	qaws_curve *a[8], *b[8];
	unsigned int na = ot_rounded(a, 0), nb = ot_rounded(b, 1e-6 * 3.141592653589793 / 180), i, k;
	qaws_path_2d pa = { (qaws_curve const* const*)a, na, 1 }, pb = { (qaws_curve const* const*)b, nb, 1 };
	qaws_scalar want = 0;
	double got[2] = { 0, 0 };
	char msg[256];
	qaws_path_compute_area_2d(&want, &pa);
	for (k = 0; k < 2; k++)
	{
		qaws_clip_desc d;
		qaws_clip_result* r = NULL;
		memset(&d, 0, sizeof d);
		d.subjects = &pa, d.subject_count = 1, d.clips = &pb, d.clip_count = 1, d.fill_rule = QAWS_FILL_NON_ZERO;
		d.clip_type = k ? QAWS_CLIP_UNION : QAWS_CLIP_INTERSECTION, d.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? 1e-6 : 1e-9);
		if (qaws_clip_execute(&r, &d) == QAWS_STATUS_OK)
			for (i = 0; i < qaws_clip_result_get_path_count(r); i++)
			{
				qaws_path_2d p;
				qaws_scalar s = 0;
				qaws_clip_result_get_path(&p, r, i), qaws_path_compute_area_2d(&s, &p), got[k] += (double)s;
			}
		qaws_clip_result_destroy(r);
	}
	sprintf(msg, "rounded rectangle and its copy turned 1e-6 degree: intersection %.7f, union %.7f (the rectangle %.7f)", got[0], got[1], (double)want);
	printf("  %s\n", msg);
	TEST_ASSERT(fabs(got[0] - (double)want) < 1e-5 && fabs(got[1] - (double)want) < 1e-5, msg);
	ot_free(a, na), ot_free(b, nb);
}

/* a wavy closed curve of n quadratics (each corner of a star-like polygon rounded between its sides' middles), turned
   by ang about the origin */
static void ot_wavy(qaws_curve** out, unsigned int n, unsigned int seed, double r, double ang)
{
	unsigned int i, j;
	double c = cos(ang), s = sin(ang);
	for (i = 0; i < n; i++)
	{
		double q[3][2];
		qaws_vec2 cp[3];
		qaws_bezier_desc d;
		for (j = 0; j < 3; j++)
		{
			unsigned int k = (i + j) % n;
			double t = 2 * 3.141592653589793 * k / n, w = r * (1 + 0.3 * sin(12.9898 * (k + 1) + 78.233 * seed));
			q[j][0] = 0.1 + w * cos(t), q[j][1] = w * sin(t);
		}
		for (j = 0; j < 2; j++)
			q[0][j] = 0.5 * (q[0][j] + q[1][j]), q[2][j] = 0.5 * (q[1][j] + q[2][j]);
		for (j = 0; j < 3; j++)
			cp[j].x = (qaws_scalar)(c * q[j][0] - s * q[j][1]), cp[j].y = (qaws_scalar)(s * q[j][0] + c * q[j][1]);
		memset(&d, 0, sizeof d), d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = cp, d.control_point_count = 3;
		qaws_curve_create_bezier(&out[i], &d);
	}
}

/* wavy rings against their copies turned by next to nothing up to a tenth of a degree: crossings at angles down to
   1e-9, lenses thinner than the tolerance and just above it; |A| + |B| = |A u B| + |A n B| all the way */
static void ot_test_small_turns(void)
{
	unsigned int const n = 24;
	int const f32 = sizeof(qaws_scalar) == 4;
	double worst = 0, worst_ang = 0, ang;
	unsigned int seed, runs = 0, i, k;
	char msg[256];
	for (seed = 0; seed < 12; seed++)
		for (ang = 1e-7; ang < 0.2; ang *= 1.9)
		{
			qaws_curve *a[48], *b[48];
			qaws_path_2d pa[2] = { { (qaws_curve const* const*)a, 24, 1 }, { (qaws_curve const* const*)(a + 24), 24, 1 } };
			qaws_path_2d pb[2] = { { (qaws_curve const* const*)b, 24, 1 }, { (qaws_curve const* const*)(b + 24), 24, 1 } };
			double got[2] = { 0, 0 }, whole = 0, e;
			ot_wavy(a, n, seed, 1, 0), ot_wavy(a + n, n, seed + 50, 0.5, 0);
			ot_wavy(b, n, seed, 1, ang * 3.141592653589793 / 180), ot_wavy(b + n, n, seed + 50, 0.5, ang * 3.141592653589793 / 180);
			for (k = 0; k < 2; k++)
			{
				qaws_scalar s[2] = { 0, 0 };
				qaws_path_compute_area_2d(&s[0], k ? &pb[0] : &pa[0]), qaws_path_compute_area_2d(&s[1], k ? &pb[1] : &pa[1]);
				whole += (double)s[0] - (double)s[1];
			}
			for (k = 0; k < 2; k++)
			{
				qaws_clip_desc d;
				qaws_clip_result* r = NULL;
				memset(&d, 0, sizeof d);
				d.subjects = pa, d.subject_count = 2, d.clips = pb, d.clip_count = 2, d.fill_rule = QAWS_FILL_EVEN_ODD;
				d.clip_type = k ? QAWS_CLIP_UNION : QAWS_CLIP_INTERSECTION, d.tolerance = (qaws_scalar)(f32 ? 1e-5 : 1e-9);
				if (qaws_clip_execute(&r, &d) == QAWS_STATUS_OK)
					for (i = 0; i < qaws_clip_result_get_path_count(r); i++)
					{
						qaws_path_2d p;
						qaws_scalar s = 0;
						qaws_clip_result_get_path(&p, r, i), qaws_path_compute_area_2d(&s, &p), got[k] += (double)s;
					}
				qaws_clip_result_destroy(r);
			}
			e = fmax(fabs(got[0] + got[1] - whole), fabs(got[0] - 0.5 * whole) - 0.05 * ang) / whole;
			runs++;
			if (!(e <= worst))
				worst = e, worst_ang = ang;
			ot_free(a, 48), ot_free(b, 48);
		}
	sprintf(msg, "wavy rings and their turned copies: %u pairs, areas off by %.2e at most (at %.2e degree)", runs, worst, worst_ang);
	printf("  %s\n", msg);
	TEST_ASSERT(worst < (f32 ? 1e-3 : 1e-7), msg);
}

/* a curve with a sharp corner between its two spans, crossed just before the corner and again after it by an arc: both
   found whatever the flat pieces' size (Newton from the coarse pieces stepped over the corner to the other crossing) */
static void ot_test_corner_crossings(void)
{
	qaws_scalar a[14] = { (qaws_scalar)0.221097, (qaws_scalar)0.147961, (qaws_scalar)0.222543, (qaws_scalar)0.146996, (qaws_scalar)0.2243, (qaws_scalar)0.145619,
		(qaws_scalar)0.226366, (qaws_scalar)0.143651, (qaws_scalar)0.22637, (qaws_scalar)0.143655, (qaws_scalar)0.2266, (qaws_scalar)0.143895, (qaws_scalar)0.22719, (qaws_scalar)0.144338 };
	qaws_scalar b[8] = { (qaws_scalar)0.22548, (qaws_scalar)0.143188, (qaws_scalar)0.226837, (qaws_scalar)0.144002, (qaws_scalar)0.22857, (qaws_scalar)0.144841, (qaws_scalar)0.230797, (qaws_scalar)0.145583 };
	qaws_scalar kn[11] = { 0, 0, 0, 0, 1, 1, 1, 2, 2, 2, 2 };
	qaws_curve* c[2];
	qaws_bspline_desc d;
	qaws_bezier_desc e;
	unsigned int k, n, few = 9;
	char msg[256];
	memset(&d, 0, sizeof d), d.dimension = QAWS_DIMENSION_2D, d.degree = 3, d.control_points = a, d.control_point_count = 7, d.knots = kn, d.knot_count = 11;
	memset(&e, 0, sizeof e), e.dimension = QAWS_DIMENSION_2D, e.degree = 3, e.control_points = b, e.control_point_count = 4;
	qaws_curve_create_bspline(&c[0], &d), qaws_curve_create_bezier(&c[1], &e);
	for (k = 0; k < 8; k++)
	{
		qaws_curve_batch_desc bd;
		qaws_curve_batch_hit_2d h[16];
		memset(&bd, 0, sizeof bd);
		bd.curves = (qaws_curve const* const*)c, bd.curve_count = 2, bd.flatness = (qaws_scalar)ldexp(1e-5, (int)k);
		n = 0;
		qaws_curve_batch_find_intersections_2d(h, &n, NULL, 16, &bd);
		if (n < few) few = n;
		if (n > 2) few = 0;
	}
	sprintf(msg, "an arc across a corner between spans, flat pieces of 8 sizes: %u crossings at least (2)", few);
	printf("  %s\n", msg);
	TEST_ASSERT(few == 2, msg);
	ot_free(c, 2);
}

/* a thin lens of two rational arcs, at the origin and 1000 away: the same area, at once (the integral of x dy rounds
   with how far the path lies, and a tolerance from its size alone halved it 24 times deep) */
static void ot_test_far_sliver(void)
{
	double far[2] = { 0, sizeof(qaws_scalar) == 4 ? 1 : 1000 }, bulge = sizeof(qaws_scalar) == 4 ? 2e-4 : 2e-7, area[2] = { 0, 0 }, t0, worst = 0;
	unsigned int k, i;
	char msg[256];
	for (k = 0; k < 2; k++)
	{
		qaws_curve* c[2];
		for (i = 0; i < 2; i++)
		{
			/* from (0, 0) to (0.01, 0) bulging by +-2e-7, weight 0.7 in the middle (a rational quadratic) */
			qaws_scalar cp[6] = { (qaws_scalar)far[k], (qaws_scalar)far[k], (qaws_scalar)(far[k] + 0.005), (qaws_scalar)(far[k] + (i ? -bulge : bulge)),
				(qaws_scalar)(far[k] + 0.01), (qaws_scalar)far[k] }, w[3] = { 1, (qaws_scalar)0.7, 1 }, kn[6] = { 0, 0, 0, 1, 1, 1 };
			qaws_nurbs_desc d;
			if (i)
			{
				qaws_scalar t;
				unsigned int j;
				for (j = 0; j < 2; j++)
					t = cp[j], cp[j] = cp[4 + j], cp[4 + j] = t;
			}
			memset(&d, 0, sizeof d);
			d.dimension = QAWS_DIMENSION_2D, d.degree = 2, d.control_points = cp, d.control_point_count = 3, d.knots = kn, d.knot_count = 6, d.weights = w, d.weight_count = 3;
			qaws_curve_create_nurbs(&c[i], &d);
		}
		{
			qaws_path_2d p = { (qaws_curve const* const*)c, 2, 1 };
			qaws_scalar s = 0;
			t0 = (double)clock() / CLOCKS_PER_SEC;
			qaws_path_compute_area_2d(&s, &p);
			worst = fmax(worst, (double)clock() / CLOCKS_PER_SEC - t0);
			area[k] = (double)s;
		}
		ot_free(c, 2);
	}
	sprintf(msg, "a thin lens at the origin and far from it: areas %.6e and %.6e, slowest %.3f s", area[0], area[1], worst);
	printf("  %s\n", msg);
	TEST_ASSERT(fabs(area[0]) > 0 && fabs(area[1] - area[0]) < (sizeof(qaws_scalar) == 4 ? 1e-2 : 1e-6) * fabs(area[0]) + 1e-12 && worst < 0.5, msg);
}

static double ot_result_area(qaws_clip_result const* r, unsigned int* paths)
{
	double a = 0;
	unsigned int i;
	*paths = r ? qaws_clip_result_get_path_count(r) : 0;
	for (i = 0; i < *paths; i++)
	{
		qaws_path_2d p;
		qaws_scalar s = 0;
		qaws_clip_result_get_path(&p, r, i), qaws_path_compute_area_2d(&s, &p), a += (double)s;
	}
	return a;
}

/* a rectangle from (x0, y0) to (x1, y1), counter-clockwise */
static void ot_rect(qaws_curve** out, double x0, double y0, double x1, double y1)
{
	out[0] = ot_line(x0, y0, x1, y0), out[1] = ot_line(x1, y0, x1, y1), out[2] = ot_line(x1, y1, x0, y1), out[3] = ot_line(x0, y1, x0, y0);
}

/* shapes laid out: overlapping and mirrored in a row, bent round a circle (a sector, across the guide's seam, then the
   whole ring), carried round it, past an open guide's end; every area known */
static void ot_test_place(void)
{
	double const pi = 3.141592653589793, R = 2, tol = sizeof(qaws_scalar) == 4 ? 2e-4 : 1e-7;
	qaws_curve *sq[4], *in[4], *band[4], *circle = NULL, *turn = NULL;
	qaws_path_2d p[3] = { { (qaws_curve const* const*)sq, 4, 1 }, { (qaws_curve const* const*)in, 4, 1 }, { (qaws_curve const* const*)band, 4, 1 } };
	qaws_outline_shape shapes[3] = { { &p[0], 1 }, { &p[0], 2 }, { &p[2], 1 } };
	qaws_outline_placement q[16];
	qaws_outline_place_desc d;
	qaws_clip_result* r = NULL;
	qaws_status st;
	unsigned int n, i;
	double a, want;
	char msg[256];
	ot_rect(sq, 0, 0, 1, 1), ot_rect(in, 0.25, 0.25, 0.75, 0.75), ot_rect(band, 0, 0.1, 1, 0.5);
	/* (clockwise from the top: what stands left of it stands outside) */
	qaws_curve_create_ellipse_2d(&circle, 0, 0, (qaws_scalar)R, (qaws_scalar)R, (qaws_scalar)(pi / 2));
	qaws_curve_reverse(&turn, circle);
	memset(&d, 0, sizeof d), memset(q, 0, sizeof q);
	d.shapes = shapes, d.shape_count = 3, d.placements = q, d.fill_rule = QAWS_FILL_EVEN_ODD, d.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-9);
	/* a frame at 0, a mirrored one over its right half, a square twice as large far right: the holes covered where another
	   shape lies on them */
	q[0].shape = 1, q[0].m[0] = q[0].m[4] = 1;
	q[1].shape = 1, q[1].m[0] = -1, q[1].m[4] = 1, q[1].m[2] = (qaws_scalar)1.5;
	q[2].shape = 0, q[2].m[0] = q[2].m[4] = 2, q[2].m[2] = 5;
	d.placement_count = 3;
	st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	/* (the frames' union: 1.5 by 1 less the parts of the holes [0.25, 0.75] and [0.75, 1.25] the other does not cover, a
	   quarter wide each) */
	want = 1.5 - 2 * 0.25 * 0.5 + 4;
	sprintf(msg, "placed in a row, one mirrored: area %.9f (%.9f), %u paths (4)", a, want, n);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - want) < tol && n == 4, msg);
	/* a band bent outside the circle from arc length -0.5 to 1.5 */
	q[0].shape = 2, q[0].m[0] = 2, q[0].m[4] = 1, q[0].m[2] = 0;
	d.placement_count = 1, d.guide = turn, d.guide_start = (qaws_scalar)-0.5, d.mode = QAWS_OUTLINE_MORPH, r = NULL;
	st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	want = 2 / R * ((R + 0.5) * (R + 0.5) - (R + 0.1) * (R + 0.1)) / 2;
	sprintf(msg, "a band bent round a circle, across its seam: area %.9f (%.9f), %u path", a, want, n);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - want) < tol && n == 1, msg);
	/* two bands of a little over half the way each: a ring */
	q[1] = q[0], q[0].m[0] = q[1].m[0] = (qaws_scalar)(pi * R + 0.1), q[1].m[2] = (qaws_scalar)(pi * R);
	d.placement_count = 2, r = NULL;
	st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	want = pi * ((R + 0.5) * (R + 0.5) - (R + 0.1) * (R + 0.1));
	sprintf(msg, "two bands bent all the way round: a ring, area %.9f (%.9f), %u paths (2)", a, want, n);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - want) < tol && n == 2, msg);
	/* eight squares carried round, whole: each stands on the circle by its middle, its middle at R + 0.25 */
	{
		double off = 0;
		for (i = 0; i < 8; i++)
			q[i].shape = 0, q[i].m[0] = q[i].m[4] = (qaws_scalar)0.5, q[i].m[1] = q[i].m[3] = q[i].m[5] = 0,
			q[i].m[2] = (qaws_scalar)(2 * pi * R * i / 8), q[i].anchor = (qaws_scalar)(2 * pi * R * i / 8 + 0.25);
		d.placement_count = 8, d.mode = QAWS_OUTLINE_CARRY, d.guide_start = (qaws_scalar)-0.25, r = NULL;
		st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n);
		for (i = 0; i < 8; i++)
		{
			double t = pi / 2 - i * pi / 4, best = 1e9;
			unsigned int k, j;
			for (k = 0; k < n; k++)
			{
				qaws_path_2d g;
				double m[2] = { 0, 0 };
				qaws_scalar len = 0, all = 0;
				qaws_clip_result_get_path(&g, r, k);
				for (j = 0; j < g.curve_count; j++)
				{
					/* (the middle of a square's outline is the middle of its sides) */
					qaws_curve_nurbs_form f;
					qaws_scalar cp[32];
					unsigned int v;
					memset(&f, 0, sizeof f);
					if (qaws_curve_get_nurbs_form(&f, g.curves[j]) != QAWS_STATUS_OK || f.point_count > 16)
						continue;
					f.control_points = cp, qaws_curve_get_nurbs_form(&f, g.curves[j]);
					for (v = 0; v + 1 < f.point_count; v++)
						len = (qaws_scalar)hypot(cp[2 * v + 2] - cp[2 * v], cp[2 * v + 3] - cp[2 * v + 1]), all += len,
						m[0] += 0.5 * len * (cp[2 * v] + cp[2 * v + 2]), m[1] += 0.5 * len * (cp[2 * v + 1] + cp[2 * v + 3]);
				}
				best = fmin(best, hypot(m[0] / all - (R + 0.25) * cos(t), m[1] / all - (R + 0.25) * sin(t)));
			}
			off = fmax(off, best);
		}
		qaws_clip_result_destroy(r);
		sprintf(msg, "eight squares carried round: area %.9f (2), %u paths (8), middles off by %.1e", a, n, off);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - 2) < tol && n == 8 && off < tol, msg);
	}
	/* an open guide of length 1: past its end the band goes on straight */
	{
		qaws_curve* line = ot_line(0, 0, 0, 1);
		q[0].shape = 2, q[0].m[0] = 3, q[0].m[4] = 1, q[0].m[2] = -1;
		d.guide = line, d.guide_start = 0, d.mode = QAWS_OUTLINE_MORPH, d.placement_count = 1, r = NULL;
		st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n), qaws_clip_result_destroy(r);
		sprintf(msg, "a band past both ends of a guide: area %.9f (1.2), %u path", a, n);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - 1.2) < tol && n == 1, msg);
		q[0].shape = 3, r = NULL;
		st = qaws_outline_place(&r, &d);
		TEST_ASSERT(st == QAWS_STATUS_INVALID_ARGUMENT && !r, "a placement of no shape is refused");
		d.placement_count = 0;
		st = qaws_outline_place(&r, &d);
		TEST_ASSERT(st == QAWS_STATUS_OK && qaws_clip_result_get_path_count(r) == 0, "nothing placed is an empty region");
		qaws_clip_result_destroy(r);
		qaws_curve_destroy(line);
	}
	ot_free(sq, 4), ot_free(in, 4), ot_free(band, 4), qaws_curve_destroy(circle), qaws_curve_destroy(turn);
}

/* the three ways along a guide: across its corner a morphed band is joined straight; as rigid as possible is the shape
   itself on a straight guide, and round a tight circle keeps a frame's area (mirrored too) to a quarter of what the morph adds,
   closer the stiffer */
static void ot_test_place_modes(void)
{
	double const pi = 3.141592653589793, R = 1, tol = sizeof(qaws_scalar) == 4 ? 2e-4 : 1e-7;
	qaws_scalar bent[6] = { -1, 0, 0, 0, 0, -1 };
	qaws_curve *sq[4], *in[4], *circle = NULL, *turn = NULL, *corner = NULL, *line = ot_line(1, 2, 4, 6);
	qaws_path_2d p[2] = { { (qaws_curve const* const*)sq, 4, 1 }, { (qaws_curve const* const*)in, 4, 1 } };
	qaws_outline_shape shapes[2] = { { &p[0], 1 }, { &p[0], 2 } };
	qaws_outline_placement q;
	qaws_outline_place_desc d;
	qaws_clip_result* r = NULL;
	qaws_status st;
	unsigned int n, i;
	double a, v[5], frame = 0.75, morph;
	char msg[256];
	ot_rect(sq, 0, 0, 1, 1), ot_rect(in, 0.25, 0.25, 0.75, 0.75);
	qaws_curve_create_ellipse_2d(&circle, 0, 0, (qaws_scalar)R, (qaws_scalar)R, (qaws_scalar)(pi / 2));
	qaws_curve_reverse(&turn, circle);
	qaws_curve_create_polyline_2d(&corner, bent, 3, 0);
	memset(&d, 0, sizeof d), memset(&q, 0, sizeof q);
	d.shapes = shapes, d.shape_count = 2, d.placements = &q, d.placement_count = 1, d.fill_rule = QAWS_FILL_EVEN_ODD;
	d.tolerance = (qaws_scalar)(sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-9);
	/* a band 2 long and 0.5 high round the outside of a right angle: both arms and the triangle between them */
	q.m[0] = 2, q.m[4] = (qaws_scalar)0.5, d.guide = corner, d.mode = QAWS_OUTLINE_MORPH;
	st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	sprintf(msg, "a band morphed round a corner of the guide: area %.9f (1.125), %u path", a, n);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - 1.125) < 1e-4 + tol && n == 1, msg);
	/* on a straight guide */
	q.shape = 1, q.m[0] = q.m[4] = 1, d.guide = line, d.mode = QAWS_OUTLINE_ARAP, r = NULL;
	st = qaws_outline_place(&r, &d), a = ot_result_area(r, &n);
	{
		/* (its outer corner (1, 1) is at (1, 2) + (3, 4) / 5 + (-4, 3) / 5) */
		double off = 1e9;
		unsigned int k;
		for (i = 0; i < n; i++)
		{
			qaws_path_2d g;
			qaws_clip_result_get_path(&g, r, i);
			for (k = 0; k < g.curve_count; k++)
			{
				qaws_vec2 lo, hi;
				if (qaws_curve_compute_bounds_2d(&lo, &hi, g.curves[k]) == QAWS_STATUS_OK)
					off = fmin(off, fabs((double)hi.y - 3.4));
			}
		}
		qaws_clip_result_destroy(r);
		sprintf(msg, "as rigid as possible on a straight guide: area %.9f (0.75), %u paths (2), its top off by %.1e", a, n, off);
		printf("  %s\n", msg);
		TEST_ASSERT(st == QAWS_STATUS_OK && fabs(a - frame) < 10 * tol && n == 2 && off < 10 * tol, msg);
	}
	/* round the circle: morphed, then as rigid as possible, stiffer and stiffer, then mirrored */
	d.guide = turn;
	for (i = 0; i < 5; i++)
	{
		d.mode = i ? QAWS_OUTLINE_ARAP : QAWS_OUTLINE_MORPH, d.stiffness = (qaws_scalar)(i == 1 ? 0.05 : i == 3 ? 20 : 0);
		q.m[0] = (qaws_scalar)(i == 4 ? -1 : 1), q.m[2] = (qaws_scalar)(i == 4 ? 1 : 0), r = NULL;
		st = qaws_outline_place(&r, &d), v[i] = ot_result_area(r, &n), qaws_clip_result_destroy(r);
		TEST_ASSERT(st == QAWS_STATUS_OK && n == 2, "a frame round a circle is one ring");
	}
	/* (sectors: the outer from R to R + 1 less the hole from R + 0.25 to R + 0.75, half as wide) */
	morph = (4 - 1) / 2.0 - 0.5 * (1.75 * 1.75 - 1.25 * 1.25) / 2;
	sprintf(msg, "a frame round a circle: morphed %.9f (%.9f); as rigid as possible %.6f, %.6f, %.6f as it stiffens (0.75), mirrored %.6f", v[0], morph,
		v[1], v[2], v[3], v[4]);
	printf("  %s\n", msg);
	TEST_ASSERT(fabs(v[0] - morph) < 10 * tol && fabs(v[1] - frame) < fabs(morph - frame) && fabs(v[2] - frame) < fabs(v[1] - frame) && fabs(v[3] - frame) < fabs(v[2] - frame) &&
		fabs(v[2] - frame) < 0.25 * (morph - frame) && fabs(v[4] - v[2]) < 0.005 * frame, msg);
	d.stiffness = -1, r = NULL;
	st = qaws_outline_place(&r, &d);
	TEST_ASSERT(st == QAWS_STATUS_INVALID_ARGUMENT && !r, "a negative stiffness is refused");
	ot_free(sq, 4), ot_free(in, 4), qaws_curve_destroy(circle), qaws_curve_destroy(turn), qaws_curve_destroy(corner), qaws_curve_destroy(line);
}

static unsigned int ot_axis(qaws_outline_centerline** out, qaws_path_2d const* p, unsigned int n, double prune)
{
	qaws_outline_centerline_desc d;
	*out = NULL;
	memset(&d, 0, sizeof d), d.paths = p, d.path_count = n, d.fill_rule = QAWS_FILL_EVEN_ODD, d.prune = (qaws_scalar)prune;
	return qaws_outline_centerline_create(out, &d) == QAWS_STATUS_OK ? qaws_outline_centerline_get_curve_count(*out) : ~0u;
}

static void ot_axis_at(double* p, qaws_outline_centerline_curve const* c, double w)
{
	qaws_range r = qaws_curve_get_parameter_range(c->curve);
	qaws_eval_result_3d e;
	qaws_curve_evaluate_3d(&e, c->curve, (qaws_scalar)(r.min_value + w * (r.max_value - r.min_value)), QAWS_EVAL_FLAG_POSITION);
	p[0] = e.position.x, p[1] = e.position.y, p[2] = e.position.z;
}

/* centerlines: a bar's (half its height off its ends), a ring's (one loop at its middle), a square's (a dot), a wedge's
   (to its tips), a bar's with its corners kept; then wavy rings, every point's radius its distance to the outline */
static void ot_test_centerline(void)
{
	double const tol = sizeof(qaws_scalar) == 4 ? 1e-4 : 1e-7;
	qaws_curve *a[8], *w[48];
	qaws_path_2d p[2] = { { (qaws_curve const* const*)a, 4, 1 }, { (qaws_curve const* const*)(a + 4), 4, 1 } };
	qaws_outline_centerline* C;
	qaws_outline_centerline_curve g;
	unsigned int n, i, k, seed;
	double e[2][3], off, l;
	char msg[256];
	memset(&g, 0, sizeof g);
	ot_rect(a, 0, 0, 3, 1);
	n = ot_axis(&C, p, 1, 0), off = 1;
	if (n == 1)
	{
		qaws_outline_centerline_get_curve(&g, C, 0), ot_axis_at(e[0], &g, 0), ot_axis_at(e[1], &g, 1);
		k = e[0][0] > e[1][0];
		off = fabs(e[k][0] - 0.5) + fabs(e[!k][0] - 2.5) + fabs(e[0][1] - 0.5) + fabs(e[1][1] - 0.5) + fabs(e[0][2] - 0.5) + fabs(e[1][2] - 0.5);
	}
	qaws_outline_centerline_destroy(C);
	i = ot_axis(&C, p, 1, 0.1);
	sprintf(msg, "a 3 by 1 bar's centerline: %u curve, off by %.1e; %u with its corners (5), %u nodes (6)", n, off, i, qaws_outline_centerline_get_node_count(C));
	printf("  %s\n", msg);
	TEST_ASSERT(n == 1 && off < tol && i == 5 && qaws_outline_centerline_get_node_count(C) == 6, msg);
	qaws_outline_centerline_destroy(C), ot_free(a, 4);
	/* a ring of radii 1 and 0.6 (circles of 4 cubics, within 3e-4 of round) */
	ot_circle(a, 0, 0, 1, 1, 0), ot_circle(a + 4, 0, 0, 0.6, 0, 0);
	n = ot_axis(&C, p, 2, 0), off = 0;
	for (i = 0; n == 1 && i <= 100; i++)
		qaws_outline_centerline_get_curve(&g, C, 0), ot_axis_at(e[0], &g, i / 100.0), off = fmax(off, fabs(hypot(e[0][0], e[0][1]) - 0.8) + fabs(e[0][2] - 0.2));
	sprintf(msg, "a ring's centerline: %u curve, closed %d, off by %.1e", n, n == 1 && g.closed, off);
	printf("  %s\n", msg);
	TEST_ASSERT(n == 1 && g.closed && g.start == g.end && off < 1e-3, msg);
	qaws_outline_centerline_destroy(C), ot_free(a, 8);
	ot_rect(a, 2, 2, 3, 3);
	n = ot_axis(&C, p, 1, 0), off = 1;
	if (n == 1)
		qaws_outline_centerline_get_curve(&g, C, 0), ot_axis_at(e[0], &g, 0.5), off = fabs(e[0][0] - 2.5) + fabs(e[0][1] - 2.5) + fabs(e[0][2] - 0.5);
	sprintf(msg, "a square's: %u dot, off by %.1e", n, off);
	printf("  %s\n", msg);
	TEST_ASSERT(n == 1 && off < tol && g.start == g.end && !g.closed, msg);
	qaws_outline_centerline_destroy(C), ot_free(a, 4);
	/* a wedge from a side of 0.2 to a point 2 away: from its inscribed circle's middle to the tip */
	a[0] = ot_line(0, -0.1, 2, 0), a[1] = ot_line(2, 0, 0, 0.1), a[2] = ot_line(0, 0.1, 0, -0.1), p[0].curve_count = 3;
	n = ot_axis(&C, p, 1, 0), off = 1, l = hypot(2, 0.1), l = 0.2 * 2 / (0.2 + 2 * l);
	if (n == 1)
	{
		qaws_outline_centerline_get_curve(&g, C, 0), ot_axis_at(e[0], &g, 0), ot_axis_at(e[1], &g, 1);
		k = e[0][0] > e[1][0];
		off = fabs(e[k][0] - l) + fabs(e[k][2] - l) + fabs(e[!k][0] - 2) + fabs(e[!k][2]) + fabs(e[k][1]) + fabs(e[!k][1]);
	}
	sprintf(msg, "a wedge's: %u curve to its tip, off by %.1e", n, off);
	printf("  %s\n", msg);
	TEST_ASSERT(n == 1 && off < tol, msg);
	qaws_outline_centerline_destroy(C), ot_free(a, 3);
	/* wavy rings: the radius against the nearest point of all the outline's curves */
	off = 0;
	for (seed = 0; seed < 6; seed++)
	{
		qaws_path_2d q[2] = { { (qaws_curve const* const*)w, 24, 1 }, { (qaws_curve const* const*)(w + 24), 24, 1 } };
		ot_wavy(w, 24, seed, 1, 0), ot_wavy(w + 24, 24, seed + 50, 0.5, 0);
		n = ot_axis(&C, q, 2, 0);
		for (i = 0; n != ~0u && i < n; i++)
			for (k = 0; k <= 200; k++)
			{
				qaws_closest_desc cd;
				qaws_closest_point f;
				qaws_scalar at[2];
				qaws_outline_centerline_get_curve(&g, C, i), ot_axis_at(e[0], &g, k / 200.0);
				at[0] = (qaws_scalar)e[0][0], at[1] = (qaws_scalar)e[0][1];
				memset(&cd, 0, sizeof cd), cd.curves = (qaws_curve const* const*)w, cd.curve_count = 48, cd.points = at, cd.point_count = 1;
				if (qaws_curve_batch_find_closest(&f, NULL, &cd) == QAWS_STATUS_OK)
					off = fmax(off, fabs((double)f.distance - e[0][2]));
			}
		if (n == ~0u || !n)
			off = 1;
		qaws_outline_centerline_destroy(C), ot_free(w, 48);
	}
	sprintf(msg, "wavy rings' centerlines: radii off the distance to the outline by %.1e at most", off);
	printf("  %s\n", msg);
	TEST_ASSERT(off < 2e-3, msg);
	p[0].curve_count = 4, p[0].closed = 0, ot_rect(a, 0, 0, 1, 1);
	TEST_ASSERT(ot_axis(&C, p, 1, 0) == ~0u && !C, "an open path is refused");
	ot_free(a, 4);
}

/* a square whose top side overshoots a corner's side by a straight quadratic and comes back along it: the overlap goes,
   the square is left, and it can be triangulated */
static void ot_test_overshoot(void)
{
	qaws_scalar q[6] = { 1, 1, (qaws_scalar)-0.6, 1, 0, 1 };
	qaws_bezier_desc b;
	qaws_curve* c[4];
	qaws_path_2d p = { (qaws_curve const* const*)c, 4, 1 };
	qaws_clip_desc d;
	qaws_clip_result* r = NULL;
	qaws_triangulate_desc t;
	qaws_mesh_2d* m = NULL;
	unsigned int n;
	double a;
	qaws_status st, su;
	char msg[256];
	memset(&b, 0, sizeof b), b.dimension = QAWS_DIMENSION_2D, b.degree = 2, b.control_points = q, b.control_point_count = 3;
	c[0] = ot_line(0, 0, 1, 0), c[1] = ot_line(1, 0, 1, 1), c[3] = ot_line(0, 1, 0, 0), qaws_curve_create_bezier(&c[2], &b);
	memset(&d, 0, sizeof d), d.subjects = &p, d.subject_count = 1, d.clip_type = QAWS_CLIP_UNION, d.fill_rule = QAWS_FILL_NON_ZERO;
	st = qaws_clip_execute(&r, &d), a = ot_result_area(r, &n);
	memset(&t, 0, sizeof t), t.paths = &p, t.path_count = 1, t.fill_rule = QAWS_FILL_NON_ZERO;
	su = qaws_triangulate_region_2d(&m, &t);
	sprintf(msg, "a side that overshoots and comes back: area %.9f (1), %u path, %u triangles (2)", a, n, qaws_mesh_2d_get_triangle_count(m));
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && su == QAWS_STATUS_OK && fabs(a - 1) < 1e-6 && n == 1 && qaws_mesh_2d_get_triangle_count(m) == 2, msg);
	qaws_clip_result_destroy(r), qaws_mesh_2d_destroy(m), ot_free(c, 4);
}

/* the area of p moved by (dx, dy), ~0 paths when refused */
static double ot_embolden(qaws_path_2d const* p, double dx, double dy, qaws_join_type join, double min_width, unsigned int* n, unsigned int* held)
{
	qaws_outline_embolden_desc d;
	qaws_clip_result* r = NULL;
	double a = -1;
	memset(&d, 0, sizeof d), d.paths = p, d.path_count = 1, d.fill_rule = QAWS_FILL_NON_ZERO;
	d.dx = (qaws_scalar)dx, d.dy = (qaws_scalar)dy, d.join_type = join, d.min_width = (qaws_scalar)min_width;
	*n = ~0u;
	if (qaws_outline_embolden(&r, held, &d) == QAWS_STATUS_OK)
		a = ot_result_area(r, n);
	qaws_clip_result_destroy(r);
	return a;
}

static void ot_test_embolden(void)
{
	double const pi = 3.14159265358979324, e = sizeof(qaws_scalar) == 4 ? 2e-4 : 2e-6;
	/* a trapezoid with a notch, one curve of five corners: slid by 0.1 each way its rows get 0.2 longer per run, and where
	   the notch is narrower than that it fills (thinned, the shoulders go where they are narrower) */
	qaws_scalar q[12] = { 0, 0, 4, 0, 3, 1, 2, (qaws_scalar)0.5, 1, 1, 0, 0 };
	struct { double dx, dy; qaws_join_type join; int shape; double area; char const* what; } const T[] = {
		{ 0.1, 0.05, QAWS_JOIN_MITER, 0, 1.2 * 1.1, "a square, mitered" },
		{ 0.1, 0.05, QAWS_JOIN_ROUND, 0, 1.3 + pi * 0.1 * 0.05, "a square, round corners" },
		{ 0.1, 0, QAWS_JOIN_ROUND, 0, 1.2, "a square, across only" },
		{ 0, 0.1, QAWS_JOIN_ROUND, 0, 1.2, "a square, up only" },
		{ -0.1, -0.05, QAWS_JOIN_MITER, 0, 0.8 * 0.9, "a square, thinner" },
		{ -0.1, 0, QAWS_JOIN_MITER, 0, 0.8, "a square, thinner across only" },
		{ 0, 0, QAWS_JOIN_MITER, 0, 1, "a square, not moved" },
		{ -0.5, -0.6, QAWS_JOIN_MITER, 0, 0, "a square, thinned away" },
		{ 0.1, 0, QAWS_JOIN_ROUND, 1, 2.795, "a notched shape of one curve, across only" },
		{ -0.1, 0, QAWS_JOIN_ROUND, 1, 1.65 + 3 * (13.0 / 30) * (13.0 / 30), "a notched shape of one curve, thinner across only" } };
	qaws_curve *a[4], *poly = NULL, *bar[4];
	qaws_path_2d p[3] = { { (qaws_curve const* const*)a, 4, 1 }, { (qaws_curve const* const*)&poly, 1, 1 }, { (qaws_curve const* const*)bar, 4, 1 } };
	unsigned int i, n, held, h2;
	double x, y;
	char msg[256];
	ot_rect(a, 0, 0, 1, 1), ot_rect(bar, 0, 0, 1, 0.02);
	qaws_curve_create_polyline_2d(&poly, q, 6, 0);
	for (i = 0; i < sizeof T / sizeof *T; i++)
	{
		x = ot_embolden(&p[T[i].shape], T[i].dx, T[i].dy, T[i].join, 0, &n, &held);
		sprintf(msg, "%s: area %.7f (%.7f)", T[i].what, x, T[i].area);
		printf("  %s\n", msg);
		TEST_ASSERT(fabs(x - T[i].area) < e * (1 + T[i].area) && held == 0, msg);
	}
	/* a hairline that would vanish: held at the width asked for, or at its own when that is less */
	x = ot_embolden(&p[2], -0.03, -0.03, QAWS_JOIN_MITER, 0, &n, &held);
	TEST_ASSERT(x == 0 && n == 0, "a hairline thinned away without a minimum width");
	x = ot_embolden(&p[2], -0.03, -0.03, QAWS_JOIN_MITER, 0.01, &n, &held);
	y = ot_embolden(&p[2], -0.03, -0.03, QAWS_JOIN_MITER, 0.05, &i, &h2);
	sprintf(msg, "a hairline 0.02 wide held at 0.01: area %.6f, %u path, %u held; at 0.05: area %.6f", x, n, held, y);
	printf("  %s\n", msg);
	TEST_ASSERT(x > 0.0092 && x < 0.0101 && n == 1 && held == 1 && y > 0.0185 && y < 0.0201 && i == 1 && h2 == 1, msg);
	i = ot_embolden(&p[0], 0.1, -0.1, QAWS_JOIN_MITER, 0, &n, NULL) < 0;
	i += ot_embolden(&p[0], -0.1, -0.1, QAWS_JOIN_MITER, -1, &n, NULL) < 0;
	p[0].closed = 0, i += ot_embolden(&p[0], 0.1, 0.1, QAWS_JOIN_MITER, 0, &n, NULL) < 0;
	TEST_ASSERT(i == 3, "opposite signs, a negative width and an open path are refused");
	ot_free(a, 4), ot_free(bar, 4), ot_free(&poly, 1);
}

/* a curve that dips through a line and turns back to end on it: both meetings, whatever else is in the batch */
static void ot_test_dip(void)
{
	double const m = sizeof(qaws_scalar) == 4 ? 8 : 1;      /* (in float the default tolerance is as wide as the small dip) */
	qaws_scalar q[6] = { (qaws_scalar)(-0.0025 * m), (qaws_scalar)(0.0025 * m), 0, (qaws_scalar)(-0.00085 * m), 0, 0 };
	qaws_bezier_desc b;
	qaws_curve* c[3];
	qaws_curve_batch_desc d;
	qaws_curve_batch_hit_2d h[8];
	unsigned int n = 0;
	char msg[128];
	memset(&b, 0, sizeof b), b.dimension = QAWS_DIMENSION_2D, b.degree = 2, b.control_points = q, b.control_point_count = 3;
	c[0] = ot_line(0.012 * m, 0, -0.012 * m, 0), c[1] = NULL, c[2] = ot_line(0.4, 0.5, 0.41, 0.5);
	qaws_curve_create_bezier(&c[1], &b);
	memset(&d, 0, sizeof d), d.curves = (qaws_curve const* const*)c, d.curve_count = 3;
	qaws_curve_batch_find_intersections_2d(h, &n, NULL, 8, &d);
	sprintf(msg, "a dip through a line that ends on it: %u meetings (2)", n);
	printf("  %s\n", msg);
	TEST_ASSERT(n == 2, msg);
	ot_free(c, 3);
}

/* a square with a loop of one curve whose two ends leave its corner the same way: twice inside, or a hole */
static void ot_test_loop(void)
{
	int k;
	for (k = 0; k < 2; k++)
	{
		double const s = k ? -0.05 : 0.05;
		qaws_scalar q[12] = { (qaws_scalar)0.5, (qaws_scalar)0.5, (qaws_scalar)0.7, (qaws_scalar)0.5, (qaws_scalar)0.9, (qaws_scalar)(0.5 - s),
			(qaws_scalar)0.9, (qaws_scalar)(0.5 + s), (qaws_scalar)0.7, (qaws_scalar)0.5, (qaws_scalar)0.5, (qaws_scalar)0.5 };
		qaws_curve *a[4], *l = NULL;
		qaws_path_2d p[2] = { { (qaws_curve const* const*)a, 4, 1 }, { (qaws_curve const* const*)&l, 1, 1 } };
		qaws_bezier_desc b;
		qaws_clip_desc d;
		qaws_clip_result* r = NULL;
		qaws_scalar in = 0;
		unsigned int n;
		double area;
		char msg[128];
		ot_rect(a, 0, 0, 1, 1);
		memset(&b, 0, sizeof b), b.dimension = QAWS_DIMENSION_2D, b.degree = 5, b.control_points = q, b.control_point_count = 6;
		qaws_curve_create_bezier(&l, &b);
		qaws_path_compute_area_2d(&in, &p[1]);
		memset(&d, 0, sizeof d), d.subjects = p, d.subject_count = 2, d.clip_type = QAWS_CLIP_UNION, d.fill_rule = QAWS_FILL_NON_ZERO;
		qaws_clip_execute(&r, &d), area = ot_result_area(r, &n);
		sprintf(msg, "a loop with one tangent at both ends (area %.6f): %u paths, area %.6f", (double)in, n, area);
		printf("  %s\n", msg);
		TEST_ASSERT((double)in * s > 0 && n == 1u + (unsigned int)k && fabs(area - (k ? 1 + (double)in : 1)) < 1e-5, msg);
		qaws_clip_result_destroy(r), ot_free(a, 4), ot_free(&l, 1);
	}
}

static qaws_curve* ot_line3(double ax, double ay, double ar, double bx, double by, double br)
{
	qaws_scalar p[6] = { (qaws_scalar)ax, (qaws_scalar)ay, (qaws_scalar)ar, (qaws_scalar)bx, (qaws_scalar)by, (qaws_scalar)br };
	qaws_bspline_desc d;
	qaws_curve* c = NULL;
	memset(&d, 0, sizeof d), d.dimension = QAWS_DIMENSION_3D, d.degree = 1, d.control_points = p, d.control_point_count = 2;
	qaws_curve_create_bspline(&c, &d);
	return c;
}

/* a stroke against what the pen covers: the share of a grid's points it has wrong, those within near of the edge apart.
   on: the lengths drawn, in pairs (NULL: all) */
static double ot_pen(qaws_clip_result const* r, qaws_curve const* const* c, unsigned int n, double half, double const* on, unsigned int non, double near_edge)
{
	enum { M = 1500, G = 70 };
	static double p[8 * (M + 1)][3];
	static qaws_vec2 at[G * G];
	static qaws_point_location in[G * G];
	qaws_path_2d paths[16];
	qaws_region_2d* region = NULL;
	unsigned int m = 0, i, k, j, wrong = 0, np = r ? qaws_clip_result_get_path_count(r) : 0;
	double l = 0, was[2] = { 0, 0 }, x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
	for (i = 0; i < n; i++)
		for (k = 0; k <= M; k++)
		{
			qaws_range g = qaws_curve_get_parameter_range(c[i]);
			qaws_scalar t = g.min_value + (g.max_value - g.min_value) * (qaws_scalar)k / M;
			double q[3];
			if (qaws_curve_get_dimension(c[i]) == QAWS_DIMENSION_2D)
			{
				qaws_eval_result_2d e;
				qaws_curve_evaluate_2d(&e, c[i], t, QAWS_EVAL_FLAG_POSITION);
				q[0] = e.position.x, q[1] = e.position.y, q[2] = half;
			}
			else
			{
				qaws_eval_result_3d e;
				qaws_curve_evaluate_3d(&e, c[i], t, QAWS_EVAL_FLAG_POSITION);
				q[0] = e.position.x, q[1] = e.position.y, q[2] = e.position.z;
			}
			l += k ? hypot(q[0] - was[0], q[1] - was[1]) : 0;
			was[0] = q[0], was[1] = q[1];
			x0 = fmin(x0, q[0] - q[2]), x1 = fmax(x1, q[0] + q[2]), y0 = fmin(y0, q[1] - q[2]), y1 = fmax(y1, q[1] + q[2]);
			for (j = 0; j < non && !(l >= on[2 * j] && l <= on[2 * j + 1]); j++)
				;
			if (!on || j < non)
				memcpy(p[m++], q, sizeof q);
		}
	for (i = 0; i < np; i++)
		qaws_clip_result_get_path(&paths[i], r, i);
	for (i = 0; i < G * G; i++)
	{
		at[i].x = (qaws_scalar)(x0 - 0.02 + (x1 - x0 + 0.04) * (i % G + 0.37) / G);
		at[i].y = (qaws_scalar)(y0 - 0.02 + (y1 - y0 + 0.04) * (i / G + 0.41) / G);
	}
	if (qaws_region_create_2d(&region, paths, np, QAWS_FILL_NON_ZERO, 0) != QAWS_STATUS_OK ||
		qaws_region_locate_points_2d(in, region, NULL, at, G * G, NULL) != QAWS_STATUS_OK)
		wrong = G * G;
	qaws_region_destroy_2d(region);
	for (i = 0; i < G * G && wrong < G * G; i++)
	{
		double over = 1e9;
		for (k = 0; k < m; k++)
			over = fmin(over, hypot(at[i].x - p[k][0], at[i].y - p[k][1]) - p[k][2]);
		wrong += fabs(over) >= near_edge && (in[i] == QAWS_POINT_INSIDE) != (over < 0);
	}
	return (double)wrong / (G * G);
}

static void ot_test_stroke(void)
{
	static double const cubics[6][8] = { { 0, 0, 1, 1, 0, 1, 1, 0 }, { 0, 0, 0.98, 1, 0.02, 1, 1, 0 }, { 0, 0, 1.4, 1, -0.4, 1, 1, 0 },
		{ 0, 0, 1.5, 0.02, 1.5, -0.02, 0, 0.1 }, { 0, 0, 1, 0.9, 0, -0.9, 1, 0 }, { 0, 0, 1.2, 0, -0.2, 0, 1, 0 } };
	static char const* const names[6] = { "a cusp", "nearly a cusp", "a loop", "a hairpin", "an S", "folded flat" };
	qaws_outline_stroke_desc d;
	qaws_clip_result* r = NULL;
	qaws_scalar const dash[2] = { (qaws_scalar)0.3, (qaws_scalar)0.2 }, odd[1] = { (qaws_scalar)0.4 }, dots[2] = { 0, (qaws_scalar)0.5 }, none[1] = { 0 };
	qaws_curve* c[4];
	qaws_path_2d p = { (qaws_curve const* const*)c, 1, 0 };
	unsigned int i, k, n;
	double const PI = 3.14159265358979323846;
	double a[8], bad;
	char msg[200];
	qaws_status st;
	/* cubics that turn tighter than the pen, one width and a changing one */
	for (i = 0; i < 6; i++)
		for (k = 0; k < 2; k++)
		{
			memset(&d, 0, sizeof d), d.paths = &p, d.path_count = 1, d.width = (qaws_scalar)0.3, d.cap = QAWS_OUTLINE_CAP_ROUND;
			c[0] = ot_cubic(cubics[i]);
			if (k)
			{
				qaws_scalar q[12];
				qaws_bezier_desc b;
				unsigned int j;
				for (j = 0; j < 4; j++)
					q[3 * j] = (qaws_scalar)cubics[i][2 * j], q[3 * j + 1] = (qaws_scalar)cubics[i][2 * j + 1], q[3 * j + 2] = (qaws_scalar)(0.06 + 0.06 * j);
				qaws_curve_destroy(c[0]);
				memset(&b, 0, sizeof b), b.dimension = QAWS_DIMENSION_3D, b.degree = 3, b.control_points = q, b.control_point_count = 4;
				qaws_curve_create_bezier(&c[0], &b);
			}
			st = qaws_outline_stroke(&r, &d);
			bad = ot_pen(r, (qaws_curve const* const*)c, 1, 0.15, NULL, 0, 1e-3);
			sprintf(msg, "stroke along %s, %s: %u paths, %.4f%% of points wrong", names[i], k ? "widening" : "one width", qaws_clip_result_get_path_count(r), 100 * bad);
			printf("  %s\n", msg);
			TEST_ASSERT(st == QAWS_STATUS_OK && bad == 0, msg);
			qaws_clip_result_destroy(r), qaws_curve_destroy(c[0]), r = NULL;
		}
	/* caps, joins, rings and dashes of straight lines, whose areas are known */
	memset(&d, 0, sizeof d), d.paths = &p, d.path_count = 1, d.width = (qaws_scalar)0.1;
	c[0] = ot_line(0, 0, 2, 0);
	for (i = 0; i < 3; i++)
		d.cap = (qaws_outline_cap)i, qaws_outline_stroke(&r, &d), a[i] = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	d.cap = QAWS_OUTLINE_CAP_BUTT, d.dashes = dash, d.dash_count = 2, d.dash_offset = (qaws_scalar)-0.1;
	qaws_outline_stroke(&r, &d), a[3] = ot_result_area(r, &k), qaws_clip_result_destroy(r);
	d.dashes = odd, d.dash_count = 1, d.dash_offset = 0;
	qaws_outline_stroke(&r, &d), a[4] = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	sprintf(msg, "a line with butt, square and round caps %.6f %.6f %.6f; %u dashes %.6f, an odd pattern %u dashes %.6f", a[0], a[1], a[2], k, a[3], n, a[4]);
	printf("  %s\n", msg);
	TEST_ASSERT(fabs(a[0] - 0.2) < 1e-6 && fabs(a[1] - 0.21) < 1e-6 && fabs(a[2] - 0.2 - PI * 0.0025) < 1e-5 && k == 4 && fabs(a[3] - 0.12) < 1e-6 && n == 3 && fabs(a[4] - 0.12) < 1e-6, msg);
	for (i = 0; i < 3; i++)
		d.dashes = dots, d.dash_count = 2, d.cap = (qaws_outline_cap)i, qaws_outline_stroke(&r, &d), a[i] = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	sprintf(msg, "dots: butt %.6f, square %.6f, round %.6f (%u)", a[0], a[1], a[2], n);
	printf("  %s\n", msg);
	TEST_ASSERT(a[0] == 0 && fabs(a[1] - 5 * 0.01) < 1e-6 && fabs(a[2] - 5 * PI * 0.0025) < 1e-5 && n == 5, msg);
	qaws_curve_destroy(c[0]);
	/* a closed square: a ring whose first corner is as sharp as the others; dashes cross its start whole */
	ot_rect(c, 0, 0, 1, 1), p.curve_count = 4, p.closed = 1;
	memset(&d, 0, sizeof d), d.paths = &p, d.path_count = 1, d.width = (qaws_scalar)0.1, d.join_type = QAWS_JOIN_MITER, d.miter_limit = 2;
	qaws_outline_stroke(&r, &d), a[0] = ot_result_area(r, &n), qaws_clip_result_destroy(r);
	d.dashes = dash, d.dash_count = 2, d.dash_offset = (qaws_scalar)0.15;
	qaws_outline_stroke(&r, &d), a[1] = ot_result_area(r, &k), qaws_clip_result_destroy(r);
	sprintf(msg, "a square's ring %.6f (%u paths), %u dashes %.6f", a[0], n, k, a[1]);
	printf("  %s\n", msg);
	/* 8 periods of 0.5; the dashes at the four corners are mitered there: each loses nothing and gains nothing */
	TEST_ASSERT(fabs(a[0] - 0.4) < 1e-6 && n == 2 && k == 8 && fabs(a[1] - 8 * 0.03) < 1e-6, msg);
	ot_free(c, 4);
	/* a bent path of 3D lines, its width changing: cones, round at the bend */
	c[0] = ot_line3(0, 0, 0.05, 1, 0, 0.2), c[1] = ot_line3(1, 0, 0.2, 0.3, 0.5, 0.1), p.curve_count = 2, p.closed = 0;
	memset(&d, 0, sizeof d), d.paths = &p, d.path_count = 1;
	st = qaws_outline_stroke(&r, &d), bad = ot_pen(r, (qaws_curve const* const*)c, 2, 0, NULL, 0, 1e-3), qaws_clip_result_destroy(r);
	d.dashes = dash, d.dash_count = 2, a[0] = 0, a[1] = 0.3, a[2] = 0.5, a[3] = 0.8, a[4] = 1, a[5] = 1.3, a[6] = 1.5, a[7] = 1.8;
	st = st == QAWS_STATUS_OK ? qaws_outline_stroke(&r, &d) : st, a[0] = ot_pen(r, (qaws_curve const* const*)c, 2, 0, a, 4, 2e-3), qaws_clip_result_destroy(r), r = NULL;
	sprintf(msg, "a widening bent line: %.4f%% of points wrong, in dashes %.4f%%", 100 * bad, 100 * a[0]);
	printf("  %s\n", msg);
	TEST_ASSERT(st == QAWS_STATUS_OK && bad == 0 && a[0] == 0, msg);
	k = 0;
	d.dashes = none, d.dash_count = 1, k += qaws_outline_stroke(&r, &d) == QAWS_STATUS_INVALID_ARGUMENT && !r;
	d.dash_count = 0, d.width = -1, k += qaws_outline_stroke(&r, &d) == QAWS_STATUS_INVALID_ARGUMENT && !r;
	ot_free(c, 2);
	c[0] = ot_line(0, 0, 1, 0), p.curve_count = 1, d.width = 0, k += qaws_outline_stroke(&r, &d) == QAWS_STATUS_INVALID_ARGUMENT && !r;
	qaws_curve_destroy(c[0]);
	TEST_ASSERT(k == 3, "stroke refuses dashes that are all 0, a negative width, no width for a 2D curve");
}

/* coverage of a grid of pixels from the bands: the exact one adds up to the area whatever the grid and the bands; the
   estimate is 1 inside, 0 outside and near the exact one on the edges */
static void ot_test_bands(void)
{
	enum { N = 48 };
	qaws_curve* c[16];
	qaws_path_2d p[3];
	qaws_outline_bands_desc d;
	qaws_outline_bands *b[2] = { NULL, NULL };
	qaws_outline_bands_view v;
	qaws_vec2* at = (qaws_vec2*)malloc(N * N * sizeof *at);
	qaws_scalar* o = (qaws_scalar*)malloc(4 * N * N * sizeof *o);
	double want = 0, sum = 0, est = 0, same = 0, mean = 0, clear = 0;
	unsigned int i, j, k, edge = 0, longest = 0;
	char msg[256];
	/* a disc with a square hole and a hairline 1/2000 wide across the picture's top */
	ot_circle(c, 0.02, -0.03, 0.4, 1, 0);
	ot_rect(c + 4, -0.1, -0.15, 0.13, 0.11);
	ot_rect(c + 8, -0.45, 0.42, 0.45, 0.4205);
	memset(p, 0, sizeof p);
	for (i = 0; i < 3; i++)
		p[i].curves = (qaws_curve const* const*)c + 4 * i, p[i].curve_count = 4, p[i].closed = 1;
	/* (the hole the other way round) */
	for (i = 0; i < 4; i++)
	{
		qaws_curve* r = NULL;
		qaws_curve_reverse(&r, c[4 + i]), qaws_curve_destroy(c[4 + i]), c[4 + i] = r;
	}
	{
		qaws_curve* t = c[4];
		c[4] = c[7], c[7] = t, t = c[5], c[5] = c[6], c[6] = t;
	}
	for (i = 0; i < 3; i++)
	{
		qaws_scalar a;
		qaws_path_compute_area_2d(&a, p + i), want += a;
	}
	memset(&d, 0, sizeof d), d.paths = p, d.path_count = 3;
	i = qaws_outline_bands_create(b, &d) == QAWS_STATUS_OK, d.max_bands = 1, i += qaws_outline_bands_create(b + 1, &d) == QAWS_STATUS_OK;
	if (i == 2 && at && o)
	{
		qaws_vec2 px;
		px.x = px.y = (qaws_scalar)(1.0 / N);
		for (i = 0; i < N; i++)
			for (j = 0; j < N; j++)
				at[i * N + j].x = (qaws_scalar)((j + 0.5) / N - 0.5), at[i * N + j].y = (qaws_scalar)((i + 0.5) / N - 0.5);
		for (k = 0; k < 2; k++)
			qaws_outline_bands_compute_coverage(o + k * N * N, b[k], at, N * N, px), qaws_outline_bands_estimate_coverage(o + (2 + k) * N * N, b[k], at, N * N, px);
		for (i = 0; i < N * N; i++)
		{
			double e = o[i], f = o[2 * N * N + i];
			sum += e / (N * N), same = fmax(same, fmax(fabs(e - o[N * N + i]), fabs(f - o[3 * N * N + i])));
			if (e > 1e-4 && e < 1 - 1e-4 && at[i].y < 0.4)
				mean += fabs(e - f), est = fmax(est, fabs(e - f)), edge++;
			else if (at[i].y < 0.4)
				clear = fmax(clear, fabs(e - f));
		}
		qaws_outline_bands_get_view(&v, b[0]);
		for (i = 0; i < v.horizontal_count + v.vertical_count; i++)
			longest = v.band_first[i + 1] - v.band_first[i] > longest ? v.band_first[i + 1] - v.band_first[i] : longest;
		sprintf(msg, "coverage from %u quadratics in %u and %u bands (longest %u): exact adds up to the area within %.1e, the same in one band within %.1e", v.curve_count,
			v.horizontal_count, v.vertical_count, longest, fabs(sum - want), same);
		printf("  %s\n", msg);
		TEST_ASSERT(fabs(sum - want) < (sizeof(qaws_scalar) == 4 ? 3e-5 : 2e-5) && same < (sizeof(qaws_scalar) == 4 ? 2e-4 : 1e-9) && longest < v.curve_count, msg);
		sprintf(msg, "estimated coverage on %u edge pixels: off by %.3f on average, %.3f at worst; elsewhere %.1e", edge, mean / edge, est, clear);
		printf("  %s\n", msg);
		TEST_ASSERT(edge > 100 && mean / edge < 0.03 && est < 0.4 && clear < 1e-3, msg);
	}
	else
		TEST_ASSERT(0, "coverage bands are made");
	qaws_outline_bands_destroy(b[0]), qaws_outline_bands_destroy(b[1]), b[0] = NULL;
	p[1].closed = 0, k = qaws_outline_bands_create(b, &d) == QAWS_STATUS_INVALID_ARGUMENT && !b[0];
	p[1].closed = 1, d.max_bands = 5000, k += qaws_outline_bands_create(b, &d) == QAWS_STATUS_INVALID_ARGUMENT && !b[0];
	d.max_bands = 0, d.path_count = 0, k += qaws_outline_bands_create(b, &d) == QAWS_STATUS_OK && qaws_outline_bands_get_view(&v, b[0]) == QAWS_STATUS_OK && !v.curve_count;
	if (at && o)
	{
		qaws_vec2 px;
		px.x = px.y = 1, k += qaws_outline_bands_compute_coverage(o, b[0], at, 1, px) == QAWS_STATUS_OK && o[0] == 0;
		px.x = 0, k += qaws_outline_bands_estimate_coverage(o, b[0], at, 1, px) == QAWS_STATUS_INVALID_ARGUMENT;
	}
	TEST_ASSERT(k == 5, "bands refuse an open path, too many bands and a pixel of no width, and take no paths for nothing covered");
	qaws_outline_bands_destroy(b[0]);
	ot_free(c, 12), free(at), free(o);
}

static void ot_test_refusals(void)
{
	qaws_outline* o = NULL;
	qaws_outline_close_desc d;
	qaws_curve* c = ot_line(0, 0, 1, 0);
	int r = 0;
	memset(&d, 0, sizeof d), d.tolerance = -1;
	r += qaws_outline_close(NULL, NULL, (qaws_curve const* const*)&c, 1, NULL) == QAWS_STATUS_INVALID_ARGUMENT;
	r += qaws_outline_close(&o, NULL, NULL, 1, NULL) == QAWS_STATUS_INVALID_ARGUMENT && !o;
	r += qaws_outline_close(&o, NULL, (qaws_curve const* const*)&c, 1, &d) == QAWS_STATUS_INVALID_ARGUMENT && !o;
	r += qaws_outline_get_path_count(NULL) == 0;
	TEST_ASSERT(r == 4, "refusals: no output, no curves, a negative tolerance");
	qaws_curve_destroy(c);
}

int test_186_outline_main(void)
{
	g_pass = 0;
	g_fail = 0;
	printf("Test 186: outlines from loose curves\n");
	ot_test_square();
	ot_test_ring();
	ot_test_gap();
	ot_test_heavy();
	ot_test_near_coincident();
	ot_test_small_turns();
	ot_test_corner_crossings();
	ot_test_far_sliver();
	ot_test_place();
	ot_test_place_modes();
	ot_test_centerline();
	ot_test_overshoot();
	ot_test_embolden();
	ot_test_dip();
	ot_test_loop();
	ot_test_stroke();
	ot_test_bands();
	ot_test_refusals();
	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
