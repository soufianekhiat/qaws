/*
 * Validated enclosures of geodesics on polynomial and rational surfaces
 * (qaws_surface_geodesic_enclose, qaws_surface_region.h).
 *
 * Intervals with outward rounding (each bound stepped one ulp out after
 * every operation). The surface is a set of Bezier patches, each with its
 * derivative nets up to the third order, in intervals; a derivative over a
 * box is the patch's Bernstein form over the box, tightened by the mean
 * value form from the next order. A rational patch keeps its homogeneous
 * nets (w P, w), its derivatives by the quotient rule. On a closed
 * direction a box is evaluated a period at a time and the seam is a C1
 * line, so the set's coordinate runs on past the domain. A surface of
 * revolution takes its profile as a surface of one row (the same nets, or
 * arcs by cos and sin) and its circle by interval cos and sin. Near a pole
 * (a profile's end on the axis, or a spline's collapsed edge) the set moves
 * to the surface's cap over its tangent plane, a chart where the surface is
 * regular, and back: a sphere's or quadric's in closed form, or the
 * surface's own graph from its nets divided by the distance to the pole
 * (ge_pole_general; ge_pole_rev for a spline profile). The geodesic
 * y = (u, v, u', v') solves
 * y' = f(y), f = (u', v', a), a^k = -G^k_ij w^i w^j; its second derivative
 * y'' = (a, Da) takes the gradient of a in (u, v) (interval duals, through
 * the third derivatives) and in w.
 *
 * A step of length h from the box Y:
 *   - the a priori box B: Y + [0, h] f(B) within B (Picard), found by
 *     inflating Y + [0, h] f(Y); the geodesic over the step lies in B;
 *   - the end: Y + h f(Y) + h^2/2 y''(B), met with Y + h f(B);
 *   - a B across a line where the second derivatives may jump (a joint
 *     only C1: a quadratic's inner knot, a cubic's double one): f is not
 *     smooth over B, the Taylor and mean value forms do not hold there.
 *     The step stops short of the line, then crosses it in one step for
 *     the whole set: the flow's derivative through the line is the
 *     variational flow on either side around the saltation matrix
 *     I + (f_after - f_before) e^T / w (w the speed across the line), the
 *     path from the set's centre split where it crosses (ge_cross).
 */

#include "qaws_platform.h"
#include "qaws_surface_region.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_kinds.h"
#include "qaws_arc.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "internal/qaws_internal_progress.h"

/* ------------------------------------------------------------------------ */
/*  Intervals                                                               */
/* ------------------------------------------------------------------------ */

typedef struct ge_iv
{
	double lo, hi;
} ge_iv;

/* one rounding (half an ulp, at most |x| 2^-53) stepped over outward; bounds
   under 1e-290 put at it (denormal arithmetic is very slow, and a bound
   moved out stays a bound) */
static double ge_dn(double x) { return fabs(x) < 1e-290 ? -1e-290 : x - fabs(x) * 2.220446049250313e-16; }
static double ge_up(double x) { return fabs(x) < 1e-290 ? 1e-290 : x + fabs(x) * 2.220446049250313e-16; }

static ge_iv ge_pt(double x)
{
	ge_iv r;
	r.lo = r.hi = x;
	return r;
}

static ge_iv ge_mk(double lo, double hi)
{
	ge_iv r;
	r.lo = lo; r.hi = hi;
	return r;
}

static ge_iv ge_add(ge_iv a, ge_iv b) { return ge_mk(ge_dn(a.lo + b.lo), ge_up(a.hi + b.hi)); }
static ge_iv ge_sub(ge_iv a, ge_iv b) { return ge_mk(ge_dn(a.lo - b.hi), ge_up(a.hi - b.lo)); }
static ge_iv ge_neg(ge_iv a) { return ge_mk(-a.hi, -a.lo); }

static ge_iv ge_mul(ge_iv a, ge_iv b)
{
	double p[4], lo, hi;
	unsigned int i;
	p[0] = a.lo * b.lo; p[1] = a.lo * b.hi; p[2] = a.hi * b.lo; p[3] = a.hi * b.hi;
	lo = hi = p[0];
	for (i = 1; i < 4; i++)
	{
		if (p[i] < lo) lo = p[i];
		if (p[i] > hi) hi = p[i];
	}
	return ge_mk(ge_dn(lo), ge_up(hi));
}

static ge_iv ge_scl(ge_iv a, double k) { return ge_mul(a, ge_pt(k)); }

/* a / b; 0 when b holds 0 (r then the whole line, still an enclosure) */
static int ge_div(ge_iv a, ge_iv b, ge_iv* r)
{
	if (!(b.lo > 0 || b.hi < 0))
	{
		r->lo = -HUGE_VAL; r->hi = HUGE_VAL;
		return 0;
	}
	*r = ge_mul(a, ge_mk(ge_dn(1 / b.hi), ge_up(1 / b.lo)));
	return 1;
}

static ge_iv ge_hull(ge_iv a, ge_iv b) { return ge_mk(a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi); }

/* a met with b (a when they do not meet: both hold the value, so they do) */
static ge_iv ge_meet(ge_iv a, ge_iv b)
{
	ge_iv r = ge_mk(a.lo > b.lo ? a.lo : b.lo, a.hi < b.hi ? a.hi : b.hi);
	return r.lo <= r.hi ? r : a;
}

static double ge_w(ge_iv a) { return a.hi - a.lo; }
static double ge_mid(ge_iv a) { return 0.5 * (a.lo + a.hi); }
static double ge_mag(ge_iv a) { return fabs(a.lo) > fabs(a.hi) ? fabs(a.lo) : fabs(a.hi); }
static int ge_in(ge_iv a, ge_iv b) { return a.lo >= b.lo && a.hi <= b.hi; }

/* t^k for t >= 0 */
static ge_iv ge_powp(ge_iv t, unsigned int k)
{
	ge_iv r = ge_pt(1);
	while (k--)
		r = ge_mul(r, t);
	return r;
}

/* interval duals: a value and its gradient in (u, v) */
typedef struct ge_d
{
	ge_iv v, du, dv;
} ge_d;

static ge_d ge_dadd(ge_d a, ge_d b) { ge_d r; r.v = ge_add(a.v, b.v); r.du = ge_add(a.du, b.du); r.dv = ge_add(a.dv, b.dv); return r; }
static ge_d ge_dsub(ge_d a, ge_d b) { ge_d r; r.v = ge_sub(a.v, b.v); r.du = ge_sub(a.du, b.du); r.dv = ge_sub(a.dv, b.dv); return r; }

static ge_d ge_dmul(ge_d a, ge_d b)
{
	ge_d r;
	r.v = ge_mul(a.v, b.v);
	r.du = ge_add(ge_mul(a.du, b.v), ge_mul(a.v, b.du));
	r.dv = ge_add(ge_mul(a.dv, b.v), ge_mul(a.v, b.dv));
	return r;
}

static int ge_ddiv(ge_d a, ge_d b, ge_d* r)
{
	if (!ge_div(a.v, b.v, &r->v) || !ge_div(ge_sub(a.du, ge_mul(r->v, b.du)), b.v, &r->du) ||
		!ge_div(ge_sub(a.dv, ge_mul(r->v, b.dv)), b.v, &r->dv))
		return 0;
	return 1;
}

static ge_d ge_ddot(ge_d const* a, ge_d const* b)
{
	return ge_dadd(ge_dadd(ge_dmul(a[0], b[0]), ge_dmul(a[1], b[1])), ge_dmul(a[2], b[2]));
}

/* ------------------------------------------------------------------------ */
/*  The surface as Bezier patches                                           */
/* ------------------------------------------------------------------------ */

#define GE_NETS 10     /* derivative orders (a, b), a + b <= 3 */
#define GE_C 4         /* a point's intervals: x, y, z and the weight (1 on a polynomial patch) */

static unsigned int ge_net_index(unsigned int a, unsigned int b)
{
	static unsigned int const idx[4][4] = { { 0, 2, 5, 9 }, { 1, 4, 8, 99 }, { 3, 7, 99, 99 }, { 6, 99, 99, 99 } };
	return idx[a][b];
}

typedef struct ge_patch
{
	double u0, u1, v0, v1;
	unsigned int m, n;              /* degrees */
	unsigned int nc;                /* components in use: 3, or 4 on a rational patch (w P and w) */
	ge_iv* net[GE_NETS];            /* (m - a + 1) x (n - b + 1) points of GE_C intervals, u index major */
} ge_patch;

/* a pole of a surface of revolution of arcs (ge_poles): the profile's first (e = 0) or last arc ends on the axis, a
   quarter turn from it, and the turn is whole; near it the surface is that sphere's cap, taken over the plane across the
   axis (a chart of its own, ge_cap_chart). At v = vp, tau = |v - vp| ts along the arc, rho = R sin(kr tau); the cap
   chart's sign sg (h = c + sg sqrt(R^2 - rho^2), c the centre's height); off the end's distance from the axis (rounding); over to the cap
   within vin of vp in v (rho < rin), back past rout, the chart to rchart */
typedef struct ge_pole
{
	int on;
	double vp, R, sg, kr, off, rin, rout, rchart, vin;
	double vthr;                    /* a step in (u, v) within vthr of vp also gets its box in the cap chart */
	/* the cap as the quadric qa x^2 + qb y^2 + qg z^2 = 2 z through the pole in its frame (z out along the axis; a
	   sphere of radius R: all -sg / R) */
	double qa, qb, qg;
	/* a spline surface's pole (spline set): an edge v = vp collapsed to a point P0, the surface about it a quadric's
	   cap, its frame (X, Y across the axis along the cap's principal directions, Z out along it); the cap's parameters
	   within v in [vcap, vp] */
	int spline;
	double P0[3], X[3], Y[3], Z[3], vcap;
	/* a spline pole on no such quadric (gen set; ge_pole_general): the cap chart the surface's own graph over the
	   tangent plane, its derivatives from dv, the band's patches as (a, b, e) = L / nu (L = S - P0 in the frame, nu =
	   |v - vp|), owned; rho >= mr nu over the band; jseam set when S_uu jumps across the seam (a C1 line there too) */
	int gen;
	struct ge_surf* dv;
	double mr;
	int jseam;
	/* a revolution's pole of a spline profile (gen 2; ge_pole_rev): at the profile's t = tp, height hp; dv the band's
	   profile patches as (alpha, beta) = (r, h - hp) / tau, tau = |t - tp|; rho = tau alpha with rho_tau >= rt > 0 */
	double tp, hp, rt;
} ge_pole;

#define GE_LINES 64
typedef struct ge_surf
{
	/* a surface of revolution: its profile (r, h) as a surface of one row over [t0, t1] x [0, 1] (prof, owned), the
	   frame (fx, fy, fz; its origin unneeded, the position never asked of it), the angle and the profile's span (t = t0 + v ts); no patches of its own */
	struct ge_surf* prof;
	double fx[3], fy[3], fz[3], ang, t0, ts;
	int need0;                      /* the position evaluated too (a profile's) */
	/* a profile of arcs instead of patches: per arc cx, cy, R, a0, sweep, t0, t1 (r, h = c + R (cos, sin) theta,
	   theta = a0 + sweep (t - t0) / (t1 - t0) over its span [t0, t1], as the curve evaluates it) */
	double* arc;
	unsigned int narc;
	int natural;                    /* the profile of a cylinder, cone, sphere or torus: an arc's theta is its t itself */
	ge_pole pole[2];                /* a revolution's poles at v0 and v1 */
	/* a pole's cap chart: S = O + x fx + y fy + F fz over (x, y) (O constant), F the graph through the pole of the
	   quadric qa x^2 + qb y^2 + qg z^2 = 2 z (ge_eval_cap), its domain the disc of radius u1 */
	int cap;
	double qa, qb, qg;
	/* cap 2: a general pole's chart (ge_eval_gcap): the surface base's pole bpole, its parameters' last solution in
	   guess (updated by each evaluation) */
	struct ge_surf const* base;
	unsigned int bpole;
	double* guess;
	ge_patch* p;
	unsigned int np;
	double u0, u1, v0, v1, diag;
	/* per direction the inner lines where the surface is only C1 (shortcut: the first GE_LINES; past them a step across
	   one is taken as smooth) */
	double lines[2][GE_LINES];
	unsigned int nlines[2];
	/* a line of a knot of full multiplicity: C1 only where its sides' tangents agree (ge_c1_holds) */
	unsigned char full[2][GE_LINES];
	/* per direction its period when closed (ge_closed), else 0: a box there is taken a period at a time, its lines
	   repeat each period, and the seam is one of them */
	double per[2];
	/* per edge v = v0, v1: collapsed to a point with no pole's chart there (a cone's apex; ge_apexes) */
	unsigned char apex[2];
	/* the patches meeting (side_lo, side_hi) in direction side_dir only: one side of a line (ge_one_side) */
	unsigned int side_dir;
	double side_lo, side_hi;
} ge_surf;

static void ge_surf_free(ge_surf* s)
{
	unsigned int i, k;
	if (s->prof)
	{
		ge_surf_free(s->prof);
		qaws_internal_free(s->prof);
	}
	qaws_internal_free(s->arc);
	for (i = 0; i < 2; i++)
		if (s->pole[i].dv)
		{
			ge_surf_free(s->pole[i].dv);
			qaws_internal_free(s->pole[i].dv);
		}
	for (i = 0; i < s->np; i++)
		for (k = 0; k < GE_NETS; k++)
			qaws_internal_free(s->p[i].net[k]);
	qaws_internal_free(s->p);
	memset(s, 0, sizeof(*s));
}

/* a patch from its control net (intervals, (m + 1) x (n + 1) of GE_C, u major) over
   [u0, u1] x [v0, v1]: its derivative nets (the weight's too) */
static qaws_status ge_patch_make(ge_patch* pt, ge_iv const* cp, unsigned int m, unsigned int n, unsigned int nc, double u0, double u1,
	double v0, double v1)
{
	unsigned int a, b, i, j, c;
	ge_iv du = ge_sub(ge_pt(u1), ge_pt(u0)), dv = ge_sub(ge_pt(v1), ge_pt(v0));
	memset(pt, 0, sizeof(*pt));
	pt->u0 = u0; pt->u1 = u1; pt->v0 = v0; pt->v1 = v1; pt->m = m; pt->n = n; pt->nc = nc;
	for (a = 0; a <= 3; a++)
		for (b = 0; a + b <= 3; b++)
		{
			unsigned int k = ge_net_index(a, b), rm = m >= a ? m - a + 1 : 0, rn = n >= b ? n - b + 1 : 0;
			ge_iv* q;
			if (!rm || !rn)
			{
				/* a derivative of an order past the degree: zero */
				pt->net[k] = (ge_iv*)qaws_internal_zalloc(GE_C, sizeof(ge_iv));
				if (!pt->net[k])
					return QAWS_STATUS_ALLOCATION_FAILURE;
				continue;
			}
			q = (ge_iv*)qaws_internal_malloc(qaws_internal_mul4(sizeof(ge_iv), GE_C, rm, rn));
			if (!q)
				return QAWS_STATUS_ALLOCATION_FAILURE;
			pt->net[k] = q;
			if (a == 0 && b == 0)
			{
				memcpy(q, cp, sizeof(ge_iv) * GE_C * rm * rn);
				continue;
			}
			{
				/* from the net one order lower: differences times degree over the span */
				int along_u = a > 0;
				unsigned int pa = along_u ? a - 1 : a, pb = along_u ? b : b - 1;
				ge_iv const* s = pt->net[ge_net_index(pa, pb)];
				unsigned int sn = n - pb + 1;
				ge_iv k2;
				if (along_u)
					ge_div(ge_pt((double)(m - pa)), du, &k2);
				else
					ge_div(ge_pt((double)(n - pb)), dv, &k2);
				for (i = 0; i < rm; i++)
					for (j = 0; j < rn; j++)
						for (c = 0; c < GE_C; c++)
						{
							ge_iv x0 = s[GE_C * (i * sn + j) + c], x1 = along_u ? s[GE_C * ((i + 1) * sn + j) + c] : s[GE_C * (i * sn + j + 1) + c];
							q[GE_C * (i * rn + j) + c] = ge_mul(ge_sub(x1, x0), k2);
						}
			}
		}
	return QAWS_STATUS_OK;
}

static qaws_status ge_surf_add(ge_surf* s, ge_iv const* cp, unsigned int m, unsigned int n, unsigned int nc, double u0, double u1, double v0,
	double v1)
{
	ge_patch* g = (ge_patch*)qaws_internal_realloc(s->p, qaws_internal_mul2(sizeof(ge_patch), (s->np + 1)));
	qaws_status st;
	if (!g)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	s->p = g;
	st = ge_patch_make(&s->p[s->np], cp, m, n, nc, u0, u1, v0, v1);
	s->np++;
	return st;
}

/* knot insertion (Boehm) on rows of GE_C-interval points: t inserted once
   into the knot vector kn (nk knots, degree d) of cnt points per row,
   for rows rows of stride points; kn and the points grow by one */
static qaws_status ge_insert(ge_iv** pts, unsigned int rows, unsigned int* cnt, double** kn, unsigned int* nk, unsigned int d, double t)
{
	unsigned int c = *cnt, r, i, k, sp = 0;
	ge_iv* q = (ge_iv*)qaws_internal_malloc(qaws_internal_mul4(sizeof(ge_iv), GE_C, rows, (c + 1)));
	double* kk = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (*nk + 1)));
	if (!q || !kk)
	{
		qaws_internal_free(q); qaws_internal_free(kk);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* the span: kn[sp] <= t < kn[sp + 1] */
	for (i = 0; i + 1 < *nk; i++)
		if ((*kn)[i] <= t && t < (*kn)[i + 1])
			sp = i;
	if (sp < d)
	{
		qaws_internal_free(q); qaws_internal_free(kk);
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	}
	for (r = 0; r < rows; r++)
	{
		ge_iv const* p = *pts + GE_C * r * c;
		ge_iv* o = q + GE_C * r * (c + 1);
		for (i = 0; i <= c; i++)
			for (k = 0; k < GE_C; k++)
			{
				if (i + d <= sp)
					o[GE_C * i + k] = p[GE_C * i + k];
				else if (i > sp)
					o[GE_C * i + k] = p[GE_C * (i - 1) + k];
				else
				{
					/* alpha = (t - kn[i]) / (kn[i + d] - kn[i]) */
					ge_iv al;
					ge_div(ge_sub(ge_pt(t), ge_pt((*kn)[i])), ge_sub(ge_pt((*kn)[i + d]), ge_pt((*kn)[i])), &al);
					o[GE_C * i + k] = ge_add(ge_mul(ge_sub(ge_pt(1), al), p[GE_C * (i - 1) + k]), ge_mul(al, p[GE_C * i + k]));
				}
			}
	}
	for (i = 0; i <= sp; i++) kk[i] = (*kn)[i];
	kk[sp + 1] = t;
	for (i = sp + 1; i < *nk; i++) kk[i + 1] = (*kn)[i];
	qaws_internal_free(*pts); qaws_internal_free(*kn);
	*pts = q; *kn = kk;
	(*cnt)++;
	(*nk)++;
	return QAWS_STATUS_OK;
}

/* points (rows x cols, u major) transposed */
static ge_iv* ge_transpose(ge_iv const* p, unsigned int rows, unsigned int cols)
{
	ge_iv* q = (ge_iv*)qaws_internal_malloc(qaws_internal_mul4(sizeof(ge_iv), GE_C, rows, cols));
	unsigned int i, j;
	if (q)
		for (i = 0; i < rows; i++)
			for (j = 0; j < cols; j++)
				memcpy(&q[GE_C * (j * rows + i)], &p[GE_C * (i * cols + j)], sizeof(ge_iv) * GE_C);
	return q;
}

/* a B-spline surface (a NURBS with weights wt, positive: its points w P, w) as
   Bezier patches: every interior knot inserted to the degree's multiplicity,
   in v along the rows, then in u */
static qaws_status ge_from_bspline(ge_surf* s, qaws_scalar const* cpts, qaws_scalar const* wt, unsigned int cu, unsigned int cv,
	qaws_scalar const* uk, unsigned int nku, qaws_scalar const* vk, unsigned int nkv, unsigned int m, unsigned int n)
{
	unsigned int i, j, k, mult, c;
	ge_iv* pts = (ge_iv*)qaws_internal_malloc(qaws_internal_mul4(sizeof(ge_iv), GE_C, cu, cv));
	double *ku = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), nku)), *kv = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), nkv));
	qaws_status st = QAWS_STATUS_OK;
	if (!pts || !ku || !kv)
	{
		qaws_internal_free(pts); qaws_internal_free(ku); qaws_internal_free(kv);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < cu * cv; i++)
	{
		double const w = wt ? (double)wt[i] : 1;
		if (!(w > 0))
		{
			qaws_internal_free(pts); qaws_internal_free(ku); qaws_internal_free(kv);
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		}
		for (c = 0; c < 3; c++) pts[GE_C * i + c] = wt ? ge_mul(ge_pt(w), ge_pt((double)cpts[3 * i + c])) : ge_pt((double)cpts[3 * i + c]);
		pts[GE_C * i + 3] = ge_pt(w);
	}
	for (i = 0; i < nku; i++) ku[i] = (double)uk[i];
	for (i = 0; i < nkv; i++) kv[i] = (double)vk[i];
	/* the C1 lines: an inner knot of multiplicity at least the degree less one (continuity C^(p - mult) <= C1) */
	for (k = 0; k < 2; k++)
	{
		double const* kk = k ? kv : ku;
		unsigned int const nk = k ? nkv : nku, p = k ? n : m;
		double const lo = k ? s->v0 : s->u0, hi = k ? s->v1 : s->u1;
		for (i = 0; i < nk; i++)
		{
			if (!(kk[i] > lo && kk[i] < hi) || (i > 0 && kk[i - 1] == kk[i]))
				continue;
			for (mult = 0, j = i; j < nk && kk[j] == kk[i]; j++)
				mult++;
			if (mult + 1 >= p && s->nlines[k] < GE_LINES)
			{
				s->full[k][s->nlines[k]] = mult >= p;
				s->lines[k][s->nlines[k]++] = kk[i];
			}
		}
	}
	/* v: rows are u, points along a row v */
	for (k = n; k + n + 1 <= nkv && st == QAWS_STATUS_OK; k++)
	{
		double t = kv[k];
		for (mult = 0, j = 0; j < nkv; j++) if (kv[j] == t) mult++;
		while (mult < n && st == QAWS_STATUS_OK)
		{
			st = ge_insert(&pts, cu, &cv, &kv, &nkv, n, t);
			mult++;
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		ge_iv* tp = ge_transpose(pts, cu, cv);
		qaws_internal_free(pts);
		pts = tp;
		if (!pts)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = m; k + m + 1 <= nku && st == QAWS_STATUS_OK; k++)
	{
		double t = ku[k];
		for (mult = 0, j = 0; j < nku; j++) if (ku[j] == t) mult++;
		while (mult < m && st == QAWS_STATUS_OK)
		{
			st = ge_insert(&pts, cv, &cu, &ku, &nku, m, t);
			mult++;
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		/* pts is now cv rows of cu: back to u major */
		ge_iv* tp = ge_transpose(pts, cv, cu);
		qaws_internal_free(pts);
		pts = tp;
		if (!pts)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* the patches: the domain's spans of positive length, every knot of
	   multiplicity m (n) now, their points P[i - m .. i] x P[j - n .. j] */
	for (i = m; i < cu && st == QAWS_STATUS_OK; i++)
	{
		if (!(ku[i] < ku[i + 1]) || ku[i] < s->u0 || ku[i + 1] > s->u1)
			continue;
		for (j = n; j < cv && st == QAWS_STATUS_OK; j++)
		{
			ge_iv* cp;
			unsigned int a, c2, iu = i - m, iv0 = j - n;
			if (!(kv[j] < kv[j + 1]) || kv[j] < s->v0 || kv[j + 1] > s->v1)
				continue;
			cp = (ge_iv*)qaws_internal_malloc(qaws_internal_mul4(sizeof(ge_iv), GE_C, (m + 1), (n + 1)));
			if (!cp)
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			for (a = 0; a <= m; a++)
				for (c2 = 0; c2 <= n; c2++)
					memcpy(&cp[GE_C * (a * (n + 1) + c2)], &pts[GE_C * ((iu + a) * cv + iv0 + c2)], sizeof(ge_iv) * GE_C);
			st = ge_surf_add(s, cp, m, n, wt ? 4 : 3, ku[i], ku[i + 1], kv[j], kv[j + 1]);
			qaws_internal_free(cp);
		}
	}
	qaws_internal_free(pts); qaws_internal_free(ku); qaws_internal_free(kv);
	return st;
}

static int ge_c1_holds(ge_surf const* s);
static void ge_closed(ge_surf* s, qaws_surface const* surf);
static void ge_poles(ge_surf* s);
static void ge_poles_spline(ge_surf* s, qaws_surface const* surf);
static void ge_apexes(ge_surf* s, qaws_surface const* surf);

/* a 2D profile curve (r, h) as a surface of one row: patches of degree (m, 0) over its spans x [0, 1], its points
   (r, h, 0) (w r, w h, 0, w when rational), the position evaluated too; Bezier, rational Bezier, B-spline and NURBS
   (positive weights) of degree at most 7, or arcs (by cos and sin, ge_eval_in) */
static qaws_status ge_profile(ge_surf* p, qaws_curve const* cv)
{
	static qaws_scalar const vk[2] = { 0, 1 };
	qaws_range const rg = qaws_curve_get_parameter_range(cv);
	unsigned int const m = cv->kind == QAWS_CURVE_KIND_ARC ? 0 : cv->degree;
	unsigned int i, c;
	qaws_status st = QAWS_STATUS_OK;
	memset(p, 0, sizeof(*p));
	p->side_lo = -HUGE_VAL; p->side_hi = HUGE_VAL; p->need0 = 1;
	p->u0 = (double)rg.min_value; p->u1 = (double)rg.max_value; p->v0 = 0; p->v1 = 1;
	p->diag = hypot(p->u1 - p->u0, 1);
	if (cv->dimension != QAWS_DIMENSION_2D || m > 7 || !(p->u1 > p->u0))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (cv->kind == QAWS_CURVE_KIND_BEZIER || cv->kind == QAWS_CURVE_KIND_RATIONAL_BEZIER)
	{
		int const rat = cv->kind == QAWS_CURVE_KIND_RATIONAL_BEZIER;
		qaws_scalar const* pts = rat ? ((qaws_rational_bezier_impl const*)cv->impl)->control_points : ((qaws_bezier_impl const*)cv->impl)->control_points;
		qaws_scalar const* wt = rat ? ((qaws_rational_bezier_impl const*)cv->impl)->weights : NULL;
		unsigned int const n = rat ? ((qaws_rational_bezier_impl const*)cv->impl)->control_point_count : ((qaws_bezier_impl const*)cv->impl)->control_point_count;
		ge_iv* cp = (ge_iv*)qaws_internal_malloc(qaws_internal_mul3(sizeof(ge_iv), GE_C, n));
		if (!cp)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		{
			double const w = wt ? (double)wt[i] : 1;
			if (!(w > 0))
				st = QAWS_STATUS_UNSUPPORTED_OPERATION;
			for (c = 0; c < 2; c++) cp[GE_C * i + c] = wt ? ge_mul(ge_pt(w), ge_pt((double)pts[2 * i + c])) : ge_pt((double)pts[2 * i + c]);
			cp[GE_C * i + 2] = ge_pt(0);
			cp[GE_C * i + 3] = ge_pt(w);
		}
		if (st == QAWS_STATUS_OK)
			st = n == m + 1 ? ge_surf_add(p, cp, m, 0, rat ? 4 : 3, p->u0, p->u1, 0, 1) : QAWS_STATUS_UNSUPPORTED_OPERATION;
		qaws_internal_free(cp);
	}
	else if (cv->kind == QAWS_CURVE_KIND_BSPLINE || cv->kind == QAWS_CURVE_KIND_NURBS)
	{
		int const rat = cv->kind == QAWS_CURVE_KIND_NURBS;
		qaws_scalar const* pts = rat ? ((qaws_nurbs_impl const*)cv->impl)->control_points : ((qaws_bspline_impl const*)cv->impl)->control_points;
		qaws_scalar const* kn = rat ? ((qaws_nurbs_impl const*)cv->impl)->knots : ((qaws_bspline_impl const*)cv->impl)->knots;
		unsigned int const n = rat ? ((qaws_nurbs_impl const*)cv->impl)->control_point_count : ((qaws_bspline_impl const*)cv->impl)->control_point_count;
		unsigned int const nk = rat ? ((qaws_nurbs_impl const*)cv->impl)->knot_count : ((qaws_bspline_impl const*)cv->impl)->knot_count;
		qaws_scalar* p3 = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 3, n));
		if (!p3)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < n; i++)
		{
			p3[3 * i] = pts[2 * i]; p3[3 * i + 1] = pts[2 * i + 1]; p3[3 * i + 2] = 0;
		}
		st = ge_from_bspline(p, p3, rat ? ((qaws_nurbs_impl const*)cv->impl)->weights : NULL, n, 1, kn, nk, vk, 2, m, 0);
		qaws_internal_free(p3);
	}
	else if (cv->kind == QAWS_CURVE_KIND_ARC)
	{
		/* each arc a span; their joints lines (the curvature jumps), to be met with one tangent */
		qaws_arc_impl const* ai = (qaws_arc_impl const*)cv->impl;
		unsigned int const n = ai->segment_count;
		if (n < 1 || n != cv->span_count)
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		p->arc = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 7, n));
		if (!p->arc)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		p->narc = n;
		for (i = 0; i < n; i++)
		{
			qaws_arc_segment const* g = &ai->segments[i];
			double* a = p->arc + 7 * i;
			a[0] = (double)g->center[0]; a[1] = (double)g->center[1]; a[2] = (double)g->radius; a[3] = (double)g->angle_start;
			a[4] = (double)(qaws_scalar)(g->angle_end - g->angle_start);
			a[5] = (double)cv->span_boundaries[i]; a[6] = (double)cv->span_boundaries[i + 1];
			if (!(a[2] > 0 && a[4] != 0 && a[6] > a[5]))
				return QAWS_STATUS_UNSUPPORTED_OPERATION;
			if (i > 0)
			{
				/* (joined: the arc before ends where this one starts, to the data's rounding) */
				double const* z = a - 7;
				double const ex = z[0] + z[2] * cos(z[3] + z[4]), ey = z[1] + z[2] * sin(z[3] + z[4]);
				double const sx = a[0] + a[2] * cos(a[3]), sy = a[1] + a[2] * sin(a[3]);
				double const sz = fmax(fmax(fabs(a[0]), fabs(a[1])) + a[2], fmax(fabs(z[0]), fabs(z[1])) + z[2]);
				if (hypot(ex - sx, ey - sy) > (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9) * sz)
					return QAWS_STATUS_UNSUPPORTED_OPERATION;
			}
			if (i > 0 && p->nlines[0] < GE_LINES)
			{
				p->full[0][p->nlines[0]] = 1;
				p->lines[0][p->nlines[0]++] = a[5];
			}
		}
	}
	else
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK && p->np == 0 && !p->arc)
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK && !ge_c1_holds(p))
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
	return st;
}

/* the profile (r, h) of a cylinder, a cone, a sphere or a torus over v itself: a straight patch, or an arc whose angle is v */
static qaws_status ge_profile_primitive(ge_surf* p, qaws_surface const* surf)
{
	qaws_surface_primitive_impl const* q = (qaws_surface_primitive_impl const*)surf->impl;
	double const v0 = (double)surf->v_range.min_value, v1 = (double)surf->v_range.max_value;
	int const torus = qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_TORUS;
	memset(p, 0, sizeof(*p));
	p->side_lo = -HUGE_VAL; p->side_hi = HUGE_VAL; p->need0 = 1;
	p->u0 = v0; p->u1 = v1; p->v0 = 0; p->v1 = 1;
	p->diag = hypot(v1 - v0, 1);
	p->natural = 1;
	if (torus || qaws_surface_get_kind(surf) == QAWS_SURFACE_KIND_SPHERE)
	{
		p->arc = (double*)qaws_internal_malloc(sizeof(double) * 7);
		if (!p->arc)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		p->narc = 1;
		p->arc[0] = torus ? (double)q->radius : 0; p->arc[1] = 0; p->arc[2] = torus ? (double)q->second : (double)q->radius;
		p->arc[3] = v0; p->arc[4] = v1 - v0; p->arc[5] = v0; p->arc[6] = v1;
		return QAWS_STATUS_OK;
	}
	else
	{
		ge_iv cp[GE_C * 2];
		unsigned int i;
		for (i = 0; i < 2; i++)
		{
			ge_iv const v = ge_pt(i ? v1 : v0);
			cp[GE_C * i] = ge_add(ge_pt((double)q->radius), ge_mul(ge_pt((double)q->second), v));
			cp[GE_C * i + 1] = v;
			cp[GE_C * i + 2] = ge_pt(0);
			cp[GE_C * i + 3] = ge_pt(1);
		}
		return ge_surf_add(p, cp, 1, 0, 3, v0, v1, 0, 1);
	}
}

static qaws_status ge_surf_init(ge_surf* s, qaws_surface const* surf)
{
	qaws_surface_kind kind = qaws_surface_get_kind(surf);
	unsigned int m = surf->u_degree, n = surf->v_degree, i, j, c;
	qaws_status st = QAWS_STATUS_OK;
	memset(s, 0, sizeof(*s));
	s->side_lo = -HUGE_VAL; s->side_hi = HUGE_VAL;
	s->u0 = (double)surf->u_range.min_value; s->u1 = (double)surf->u_range.max_value;
	s->v0 = (double)surf->v_range.min_value; s->v1 = (double)surf->v_range.max_value;
	s->diag = hypot(s->u1 - s->u0, s->v1 - s->v0);
	if (kind == QAWS_SURFACE_KIND_BEZIER || kind == QAWS_SURFACE_KIND_BILINEAR || kind == QAWS_SURFACE_KIND_BIQUADRATIC)
	{
		ge_iv* cp;
		if (kind == QAWS_SURFACE_KIND_BEZIER)
		{
			qaws_surface_bezier_impl const* b = (qaws_surface_bezier_impl const*)surf->impl;
			m = b->u_count - 1; n = b->v_count - 1;
			if (b->u_count > 8 || b->v_count > 8)
				return QAWS_STATUS_UNSUPPORTED_OPERATION;   /* (binomials to degree 7) */
		}
		cp = (ge_iv*)qaws_internal_malloc(qaws_internal_add2(qaws_internal_mul4(sizeof(ge_iv), GE_C, (size_t)m + 1, (size_t)n + 1), sizeof(ge_iv) * GE_C * 4));
		if (!cp)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		if (kind == QAWS_SURFACE_KIND_BEZIER)
		{
			qaws_surface_bezier_impl const* b = (qaws_surface_bezier_impl const*)surf->impl;
			for (i = 0; i < b->u_count * b->v_count; i++)
			{
				for (c = 0; c < 3; c++) cp[GE_C * i + c] = ge_pt((double)b->control_points[3 * i + c]);
				cp[GE_C * i + 3] = ge_pt(1);
			}
		}
		else if (kind == QAWS_SURFACE_KIND_BILINEAR)
		{
			/* the impl's four corners, as qaws_surface_bilinear_desc lays them out */
			qaws_vec3 const* q = (qaws_vec3 const*)surf->impl;
			qaws_vec3 const* order[4];
			m = n = 1;
			order[0] = &q[0]; order[1] = &q[2]; order[2] = &q[1]; order[3] = &q[3];   /* P00, P01, P10, P11 (u major) */
			for (i = 0; i < 4; i++)
			{
				cp[GE_C * i] = ge_pt((double)order[i]->x); cp[GE_C * i + 1] = ge_pt((double)order[i]->y); cp[GE_C * i + 2] = ge_pt((double)order[i]->z);
				cp[GE_C * i + 3] = ge_pt(1);
			}
		}
		else
		{
			/* q[j * 3 + i]: i along u, j along v */
			qaws_vec3 const* q = (qaws_vec3 const*)surf->impl;
			m = n = 2;
			for (i = 0; i < 3; i++)
				for (j = 0; j < 3; j++)
				{
					qaws_vec3 const* x = &q[j * 3 + i];
					c = GE_C * (i * 3 + j);
					cp[c] = ge_pt((double)x->x); cp[c + 1] = ge_pt((double)x->y); cp[c + 2] = ge_pt((double)x->z); cp[c + 3] = ge_pt(1);
				}
		}
		st = ge_surf_add(s, cp, m, n, 3, s->u0, s->u1, s->v0, s->v1);
		qaws_internal_free(cp);
	}
	else if ((kind == QAWS_SURFACE_KIND_BSPLINE || kind == QAWS_SURFACE_KIND_NURBS) && (m > 7 || n > 7))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;   /* (binomials to degree 7) */
	else if (kind == QAWS_SURFACE_KIND_BSPLINE)
	{
		qaws_surface_bspline_impl const* b = (qaws_surface_bspline_impl const*)surf->impl;
		st = ge_from_bspline(s, b->control_points, NULL, b->u_count, b->v_count, b->u_knots, b->u_knot_count, b->v_knots, b->v_knot_count, m, n);
	}
	else if (kind == QAWS_SURFACE_KIND_NURBS)
	{
		qaws_surface_nurbs_impl const* b = (qaws_surface_nurbs_impl const*)surf->impl;
		st = ge_from_bspline(s, b->control_points, b->weights, b->u_count, b->v_count, b->u_knots, b->u_knot_count, b->v_knots, b->v_knot_count, m,
			n);
	}
	else if (kind == QAWS_SURFACE_KIND_REVOLUTION)
	{
		qaws_surface_revolution_impl const* r = (qaws_surface_revolution_impl const*)surf->impl;
		s->prof = (ge_surf*)qaws_internal_zalloc(1, sizeof(ge_surf));
		if (!s->prof)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		if ((st = ge_profile(s->prof, r->profile)) != QAWS_STATUS_OK)
			return st;
		s->fx[0] = (double)r->X_axis.x; s->fx[1] = (double)r->X_axis.y; s->fx[2] = (double)r->X_axis.z;
		s->fy[0] = (double)r->Y_axis.x; s->fy[1] = (double)r->Y_axis.y; s->fy[2] = (double)r->Y_axis.z;
		s->fz[0] = (double)r->Z_axis.x; s->fz[1] = (double)r->Z_axis.y; s->fz[2] = (double)r->Z_axis.z;
		s->ang = (double)r->angle;
		s->t0 = (double)r->prof_range.min_value;
		s->ts = (double)r->prof_range.max_value - (double)r->prof_range.min_value;
		/* the profile's lines (already checked for a common tangent) in v */
		for (i = 0; i < s->prof->nlines[0] && s->nlines[1] < GE_LINES; i++)
			s->lines[1][s->nlines[1]++] = (s->prof->lines[0][i] - s->t0) / s->ts;
	}
	else if (kind == QAWS_SURFACE_KIND_PLANE)
	{
		qaws_surface_primitive_impl const* q = (qaws_surface_primitive_impl const*)surf->impl;
		ge_iv cp[GE_C * 4];
		for (i = 0; i < 4; i++)
		{
			ge_iv const u = ge_pt(i / 2 ? s->u1 : s->u0), v = ge_pt(i % 2 ? s->v1 : s->v0);
			for (c = 0; c < 3; c++)
				cp[GE_C * i + c] = ge_add(ge_pt((double)(&q->origin.x)[c]), ge_add(ge_mul(u, ge_pt((double)(&q->x.x)[c])), ge_mul(v, ge_pt((double)(&q->y.x)[c]))));
			cp[GE_C * i + 3] = ge_pt(1);
		}
		st = ge_surf_add(s, cp, 1, 1, 3, s->u0, s->u1, s->v0, s->v1);
	}
	else if (qaws_internal_surface_is_primitive(surf))
	{
		qaws_surface_primitive_impl const* q = (qaws_surface_primitive_impl const*)surf->impl;
		s->prof = (ge_surf*)qaws_internal_zalloc(1, sizeof(ge_surf));
		if (!s->prof)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		if ((st = ge_profile_primitive(s->prof, surf)) != QAWS_STATUS_OK)
			return st;
		for (c = 0; c < 3; c++)
		{
			s->fx[c] = (double)(&q->x.x)[c]; s->fy[c] = (double)(&q->y.x)[c]; s->fz[c] = (double)(&q->z.x)[c];
		}
		s->ang = 1; s->t0 = 0; s->ts = 1;
	}
	else
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK && s->np == 0 && !s->prof)
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK && !ge_c1_holds(s))
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (st == QAWS_STATUS_OK)
		ge_closed(s, surf);
	/* (a closed profile: its t a period at a time too) */
	if (st == QAWS_STATUS_OK && s->prof && s->per[1] > 0)
		s->prof->per[0] = s->per[1] * s->ts;
	if (st == QAWS_STATUS_OK && s->prof)
		ge_poles(s);
	else if (st == QAWS_STATUS_OK)
		ge_poles_spline(s, surf);
	if (st == QAWS_STATUS_OK)
		ge_apexes(s, surf);
	return st;
}

/* the Bernstein basis of degree p (< 64) at t within [0, 1]: C(p, i) t^i (1 - t)^(p - i), the powers by repeated products
   from 1 */
static void ge_basis(ge_iv t, unsigned int p, ge_iv* bt)
{
	static double const bin[8][8] = { { 1 }, { 1, 1 }, { 1, 2, 1 }, { 1, 3, 3, 1 }, { 1, 4, 6, 4, 1 }, { 1, 5, 10, 10, 5, 1 },
		{ 1, 6, 15, 20, 15, 6, 1 }, { 1, 7, 21, 35, 35, 21, 7, 1 } };
	ge_iv pw[64], qw[64], one = ge_pt(1), t1 = ge_sub(one, t);
	unsigned int i;
	pw[0] = qw[0] = one;
	for (i = 1; i <= p; i++)
		pw[i] = ge_mul(pw[i - 1], t), qw[i] = ge_mul(qw[i - 1], t1);
	for (i = 0; i <= p; i++)
		bt[i] = ge_mul(ge_mul(ge_pt(p < 8 ? bin[p][i] : 1), pw[i]), qw[p - i]);
}

/* a net's Bernstein form over the parameter box (bt and bs its bases at the box: degrees p and r), its first nc
   components */
static void ge_bern(ge_iv const* q, unsigned int p, unsigned int r, unsigned int nc, ge_iv const* bt, ge_iv const* bs, ge_iv* out)
{
	unsigned int i, j, c;
	for (c = 0; c < nc; c++) out[c] = ge_pt(0);
	for (i = 0; i <= p; i++)
		for (j = 0; j <= r; j++)
		{
			ge_iv w = ge_mul(bt[i], bs[j]);
			for (c = 0; c < nc; c++)
				out[c] = ge_add(out[c], ge_mul(w, q[GE_C * (i * (r + 1) + j) + c]));
		}
	/* within the net's hull too (the basis sums to one) */
	for (c = 0; c < nc; c++)
	{
		ge_iv h = q[c];
		for (i = 0; i < (p + 1) * (r + 1); i++)
			h = ge_hull(h, q[GE_C * i + c]);
		out[c] = ge_meet(out[c], h);
	}
}

/* the derivatives of orders 1 to 3 over the box (within the patch): d[k][c]
   for the nets in ge_net_index order. A rational patch's are the quotient
   rule's from its homogeneous ones (X = w P, W = w; S = X / W): by Leibniz,
   S_ab = (X_ab - sum over (i, j) < (a, b) of C(a, i) C(b, j) S_ij W_(a-i)(b-j)) / W,
   from the lower orders up (the position too); 0 when W's range reaches 0 */
static int ge_patch_eval(ge_patch const* pt, ge_iv bu, ge_iv bv, ge_iv (*d)[3], int need0)
{
	static unsigned int const ord[GE_NETS][2] = { { 0, 0 }, { 1, 0 }, { 0, 1 }, { 2, 0 }, { 1, 1 }, { 0, 2 }, { 3, 0 }, { 2, 1 }, { 1, 2 }, { 0, 3 } };
	static double const bin[4][4] = { { 1 }, { 1, 1 }, { 1, 2, 1 }, { 1, 3, 3, 1 } };
	ge_iv lu, lv, t, s, tc, sc, hu, hv, h[GE_NETS][GE_C];
	/* (the bases over the box and at its middle, per degree m - a in u and n - e in v: shared by the nets) */
	ge_iv but[4][64], buc[4][64], bvs[4][64], bvc[4][64];
	double cu = ge_mid(bu), cv = ge_mid(bv);
	unsigned int a, b, c, k, nc = pt->nc, low = nc == 4 || need0 ? 0 : 1;
	lu = ge_sub(ge_pt(pt->u1), ge_pt(pt->u0));
	lv = ge_sub(ge_pt(pt->v1), ge_pt(pt->v0));
	ge_div(ge_sub(bu, ge_pt(pt->u0)), lu, &t);
	ge_div(ge_sub(bv, ge_pt(pt->v0)), lv, &s);
	ge_div(ge_sub(ge_pt(cu), ge_pt(pt->u0)), lu, &tc);
	ge_div(ge_sub(ge_pt(cv), ge_pt(pt->v0)), lv, &sc);
	t = ge_meet(t, ge_mk(0, 1)); s = ge_meet(s, ge_mk(0, 1));
	tc = ge_meet(tc, ge_mk(0, 1)); sc = ge_meet(sc, ge_mk(0, 1));
	hu = ge_sub(bu, ge_pt(cu)); hv = ge_sub(bv, ge_pt(cv));
	for (a = 0; a <= 3; a++)
	{
		if (pt->m >= a)
			ge_basis(t, pt->m - a, but[a]), ge_basis(tc, pt->m - a, buc[a]);
		if (pt->n >= a)
			ge_basis(s, pt->n - a, bvs[a]), ge_basis(sc, pt->n - a, bvc[a]);
	}
	/* the third order over the box; lower ones by the mean value form from the next */
	for (a = 0; a <= 3; a++)
	{
		k = ge_net_index(a, 3 - a);
		if (pt->m < a || pt->n < 3 - a)
			for (c = 0; c < nc; c++) h[k][c] = ge_pt(0);
		else
			ge_bern(pt->net[k], pt->m - a, pt->n - (3 - a), nc, but[a], bvs[3 - a], h[k]);
	}
	for (b = 3; b-- > low;)
		for (a = 0; a <= b; a++)
		{
			unsigned int ku = ge_net_index(a + 1, b - a), kv = ge_net_index(a, b - a + 1);
			ge_iv at[GE_C], box[GE_C];
			k = ge_net_index(a, b - a);
			if (pt->m < a || pt->n < b - a)
			{
				for (c = 0; c < nc; c++) h[k][c] = ge_pt(0);
				continue;
			}
			ge_bern(pt->net[k], pt->m - a, pt->n - (b - a), nc, buc[a], bvc[b - a], at);
			ge_bern(pt->net[k], pt->m - a, pt->n - (b - a), nc, but[a], bvs[b - a], box);
			for (c = 0; c < nc; c++)
				h[k][c] = ge_meet(ge_add(at[c], ge_add(ge_mul(h[ku][c], hu), ge_mul(h[kv][c], hv))), box[c]);
		}
	if (nc == 3)
	{
		for (k = need0 ? 0 : 1; k < GE_NETS; k++)
			for (c = 0; c < 3; c++) d[k][c] = h[k][c];
		return 1;
	}
	{
		ge_iv S[GE_NETS][3];
		for (k = 0; k < GE_NETS; k++)
		{
			unsigned int const ka = ord[k][0], kb = ord[k][1];
			for (c = 0; c < 3; c++)
			{
				ge_iv x = h[k][c];
				unsigned int i, j;
				for (i = 0; i <= ka; i++)
					for (j = 0; j <= kb; j++)
						if (i != ka || j != kb)
							x = ge_sub(x, ge_mul(ge_pt(bin[ka][i] * bin[kb][j]), ge_mul(S[ge_net_index(i, j)][c], h[ge_net_index(ka - i, kb - j)][3])));
				if (!ge_div(x, h[0][3], &S[k][c]))
					return 0;
			}
		}
		for (k = need0 ? 0 : 1; k < GE_NETS; k++)
			for (c = 0; c < 3; c++) d[k][c] = S[k][c];
	}
	return 1;
}

static void ge_cossin(ge_iv x, ge_iv* c, ge_iv* s);

/* the derivatives over the box, within the domain: the hull over the patches it meets (on one side of a line those
   there, the side's limits moved by (shu, shv) to the box's period, or all when noside); found set by any. A profile
   of arcs: each arc the box's u meets, r, h and their t-derivatives from cos and sin of theta, times theta's slope
   k = sweep / (t1 - t0) to the order */
static int ge_eval_in(ge_surf const* s, ge_iv bu, ge_iv bv, double shu, double shv, int noside, ge_iv (*d)[3], int* found)
{
	double const sl = noside ? -HUGE_VAL : s->side_lo - (s->side_dir ? shv : shu), sh = noside ? HUGE_VAL : s->side_hi - (s->side_dir ? shv : shu);
	unsigned int i, k, c;
	if (s->arc)
	{
		for (i = 0; i < s->narc; i++)
		{
			double const* a = s->arc + 7 * i;
			ge_iv part, kk, th, cs, sn, kp = ge_pt(1), e[GE_NETS][3];
			unsigned int b;
			if (bu.hi < a[5] || bu.lo > a[6] || a[6] <= sl || a[5] >= sh)
				continue;
			part = ge_mk(fmax(bu.lo, a[5]), fmin(bu.hi, a[6]));
			if (s->natural)
				kk = ge_pt(1), th = part;
			else
			{
				if (!ge_div(ge_pt(a[4]), ge_sub(ge_pt(a[6]), ge_pt(a[5])), &kk))
					return 0;
				th = ge_add(ge_pt(a[3]), ge_mul(ge_sub(part, ge_pt(a[5])), kk));
			}
			ge_cossin(th, &cs, &sn);
			for (k = 0; k < GE_NETS; k++)
				for (c = 0; c < 3; c++) e[k][c] = ge_pt(0);
			for (b = 0; b <= 3; b++)
			{
				/* d^b/dtheta^b of (cos, sin): (cos, sin), (-sin, cos), (-cos, -sin), (sin, -cos) */
				ge_iv const cb = b == 0 ? cs : b == 1 ? ge_neg(sn) : b == 2 ? ge_neg(cs) : sn;
				ge_iv const sb = b == 0 ? sn : b == 1 ? cs : b == 2 ? ge_neg(sn) : ge_neg(cs);
				ge_iv const rk = ge_mul(ge_pt(a[2]), kp);
				k = ge_net_index(b, 0);
				e[k][0] = ge_mul(rk, cb);
				e[k][1] = ge_mul(rk, sb);
				if (b == 0)
				{
					e[k][0] = ge_add(e[k][0], ge_pt(a[0]));
					e[k][1] = ge_add(e[k][1], ge_pt(a[1]));
				}
				kp = ge_mul(kp, kk);
			}
			for (k = s->need0 ? 0 : 1; k < GE_NETS; k++)
				for (c = 0; c < 3; c++)
					d[k][c] = *found ? ge_hull(d[k][c], e[k][c]) : e[k][c];
			*found = 1;
		}
		return 1;
	}
	for (i = 0; i < s->np; i++)
	{
		ge_patch const* pt = &s->p[i];
		ge_iv pu, pv, e[GE_NETS][3];
		if (bu.hi < pt->u0 || bu.lo > pt->u1 || bv.hi < pt->v0 || bv.lo > pt->v1)
			continue;
		if (s->side_dir ? pt->v1 <= sl || pt->v0 >= sh : pt->u1 <= sl || pt->u0 >= sh)
			continue;
		pu = ge_mk(bu.lo > pt->u0 ? bu.lo : pt->u0, bu.hi < pt->u1 ? bu.hi : pt->u1);
		pv = ge_mk(bv.lo > pt->v0 ? bv.lo : pt->v0, bv.hi < pt->v1 ? bv.hi : pt->v1);
		if (!ge_patch_eval(pt, pu, pv, e, s->need0))
			return 0;
		for (k = s->need0 ? 0 : 1; k < GE_NETS; k++)
			for (c = 0; c < 3; c++)
				d[k][c] = *found ? ge_hull(d[k][c], e[k][c]) : e[k][c];
		*found = 1;
	}
	return 1;
}

/* cos and sin over x: their ranges, the ends' values a few roundings out (libm's cos and sin within an ulp at these
   arguments) and an extremum k pi / 2 within a hair of x taken */
static void ge_cossin(ge_iv x, ge_iv* c, ge_iv* s)
{
	double const hp = 1.57079632679489661923, e = 4 * 2.220446049250313e-16;
	double const ca = cos(x.lo), cb = cos(x.hi), sa = sin(x.lo), sb = sin(x.hi);
	double clo = fmin(ca, cb) - e, chi = fmax(ca, cb) + e, slo = fmin(sa, sb) - e, shi = fmax(sa, sb) + e;
	long k, k0, k1;
	if (!(x.hi - x.lo < 4 * hp && fabs(x.lo) < 1e12 && fabs(x.hi) < 1e12))
	{
		*c = *s = ge_mk(-1, 1);
		return;
	}
	k0 = (long)ceil(x.lo / hp - 1e-9);
	k1 = (long)floor(x.hi / hp + 1e-9);
	for (k = k0; k <= k1; k++)
	{
		long const m = ((k % 4) + 4) % 4;
		if (m == 0) chi = 1;
		if (m == 1) shi = 1;
		if (m == 2) clo = -1;
		if (m == 3) slo = -1;
	}
	*c = ge_mk(fmax(clo, -1), fmin(chi, 1));
	*s = ge_mk(fmax(slo, -1), fmin(shi, 1));
}

/* x^2, 0 at least */
static ge_iv ge_sqr(ge_iv x)
{
	double const a = fabs(x.lo), b = fabs(x.hi), lo = x.lo <= 0 && x.hi >= 0 ? 0 : fmin(a, b) * fmin(a, b), hi = fmax(a, b) * fmax(a, b);
	return ge_mk(lo > 0 ? ge_dn(lo) : 0, ge_up(hi));
}

static ge_iv ge_sqrt(ge_iv x)
{
	return ge_mk(x.lo > 0 ? ge_dn(sqrt(x.lo)) : 0, ge_up(sqrt(x.hi > 0 ? x.hi : 0)));
}

/* asin over x met with [-1, 1] (increasing; the ends a few roundings out) */
static ge_iv ge_asin(ge_iv x)
{
	double const e = 4 * 2.220446049250313e-16;
	double const a = asin(x.lo < -1 ? -1 : x.lo > 1 ? 1 : x.lo), b = asin(x.hi > 1 ? 1 : x.hi < -1 ? -1 : x.hi);
	return ge_mk(a - e * (1 + fabs(a)), b + e * (1 + fabs(b)));
}

/* the angles of the points of the box (x, y), when it is clear of the origin (it then subtends less than pi): its
   corners' about its centre's, a few roundings out; 0 when it holds the origin */
static int ge_atan2(ge_iv y, ge_iv x, ge_iv* out)
{
	double const pi = 3.14159265358979323846, c = atan2(ge_mid(y), ge_mid(x));
	double lo = HUGE_VAL, hi = -HUGE_VAL;
	unsigned int i;
	if (x.lo <= 0 && x.hi >= 0 && y.lo <= 0 && y.hi >= 0)
		return 0;
	for (i = 0; i < 4; i++)
	{
		double a = atan2(i & 2 ? y.hi : y.lo, i & 1 ? x.hi : x.lo) - c;
		if (a > pi) a -= 2 * pi;
		else if (a <= -pi) a += 2 * pi;
		lo = fmin(lo, a);
		hi = fmax(hi, a);
	}
	*out = ge_mk(c + lo - 1e-15 * (1 + fabs(c)), c + hi + 1e-15 * (1 + fabs(c)));
	return 1;
}

static int ge_eval(ge_surf const* s, ge_iv bu, ge_iv bv, ge_iv (*d)[3]);

/* a surface of revolution over the box: the profile's r, h and their t-derivatives over the box's t (on one side of a v
   line, the profile on that side), with the circle e = cos X + sin Y and its derivatives:
   d^a_u d^b_v S = angle^a ts^b (r^(b) e^(a) + [a = 0] h^(b) Z) */
static int ge_eval_rev(ge_surf const* s, ge_iv bu, ge_iv bv, ge_iv (*d)[3])
{
	ge_surf side;
	ge_surf const* pr = s->prof;
	ge_iv dp[GE_NETS][3], cs, sn, e[4][3], ap[4], tp[4];
	unsigned int a, b, c;
	if ((s->per[0] <= 0 && (bu.lo < s->u0 || bu.hi > s->u1)) || (s->per[1] <= 0 && (bv.lo < s->v0 || bv.hi > s->v1)))
		return 0;
	if (s->side_dir == 1 && (s->side_lo > -HUGE_VAL || s->side_hi < HUGE_VAL))
	{
		side = *pr;
		side.side_dir = 0;
		side.side_lo = s->side_lo > -HUGE_VAL ? s->t0 + s->side_lo * s->ts : -HUGE_VAL;
		side.side_hi = s->side_hi < HUGE_VAL ? s->t0 + s->side_hi * s->ts : HUGE_VAL;
		pr = &side;
	}
	{
		/* (t = t0 + v ts, rounded outward: met with the profile's span when open, v being in the domain) */
		ge_iv bt = ge_add(ge_pt(s->t0), ge_mul(bv, ge_pt(s->ts)));
		if (pr->per[0] <= 0)
			bt = ge_mk(fmax(bt.lo, pr->u0), fmin(bt.hi, pr->u1));
		if (!ge_eval(pr, bt, ge_pt(0), dp))
			return 0;
	}
	ge_cossin(ge_mul(bu, ge_pt(s->ang)), &cs, &sn);
	for (c = 0; c < 3; c++)
	{
		e[0][c] = ge_add(ge_mul(cs, ge_pt(s->fx[c])), ge_mul(sn, ge_pt(s->fy[c])));
		e[1][c] = ge_sub(ge_mul(cs, ge_pt(s->fy[c])), ge_mul(sn, ge_pt(s->fx[c])));
		e[2][c] = ge_neg(e[0][c]);
		e[3][c] = ge_neg(e[1][c]);
	}
	ap[0] = tp[0] = ge_pt(1);
	for (a = 1; a < 4; a++)
	{
		ap[a] = ge_mul(ap[a - 1], ge_pt(s->ang));
		tp[a] = ge_mul(tp[a - 1], ge_pt(s->ts));
	}
	for (a = 0; a <= 3; a++)
		for (b = 0; a + b <= 3; b++)
		{
			unsigned int const k = ge_net_index(a, b), kp = ge_net_index(b, 0);
			ge_iv const f = ge_mul(ap[a], tp[b]);
			if (k == 0)
				continue;
			for (c = 0; c < 3; c++)
			{
				ge_iv x = ge_mul(dp[kp][0], e[a][c]);
				if (a == 0)
					x = ge_add(x, ge_mul(dp[kp][1], ge_pt(s->fz[c])));
				d[k][c] = ge_mul(f, x);
			}
		}
	return 1;
}

static int ge_eval_gcap(ge_surf const* s, ge_iv x, ge_iv y, ge_iv (*d)[3]);
static int ge_eval_rcap(ge_surf const* s, ge_iv x, ge_iv y, ge_iv (*d)[3]);

/* a pole's cap chart over the box (x, y): S = O + x X + y Y + F Z, F the graph through the pole of the quadric
   qa x^2 + qb y^2 + qg z^2 = 2 z: F = Psi(q), q = qa x^2 + qb y^2, Psi(q) = (1 - sqrt(1 - qg q)) / qg (q / 2 at qg = 0).
   With w = sqrt(1 - qg q): Psi1 = 1 / (2 w), Psi2 = qg / (4 w^3), Psi3 = 3 qg^2 / (8 w^5), and q_x = 2 qa x,
   q_xx = 2 qa (alike in y, no cross term): F_x = q_x Psi1, F_xx = q_x^2 Psi2 + q_xx Psi1, F_xy = q_x q_y Psi2,
   F_xxx = q_x^3 Psi3 + 3 q_x q_xx Psi2, F_xxy = q_x^2 q_y Psi3 + q_xx q_y Psi2 (alike in y); 0 off the chart's
   disc or the graph; a general pole's chart by ge_eval_gcap, a revolution's by ge_eval_rcap */
static int ge_eval_cap(ge_surf const* s, ge_iv x, ge_iv y, ge_iv (*d)[3])
{
	ge_iv const xx = ge_sqr(x), yy = ge_sqr(y), q = ge_add(ge_mul(ge_pt(s->qa), xx), ge_mul(ge_pt(s->qb), yy));
	ge_iv const qxx = ge_scl(ge_pt(s->qa), 2), qyy = ge_scl(ge_pt(s->qb), 2), qx = ge_mul(qxx, x), qy = ge_mul(qyy, y);
	ge_iv w = ge_sub(ge_pt(1), ge_mul(ge_pt(s->qg), q)), w3, w5, p1, p2, p3, F[GE_NETS];
	unsigned int k, c;
	if (s->cap == 2)
		return ge_eval_gcap(s, x, y, d);
	if (s->cap == 3)
		return ge_eval_rcap(s, x, y, d);
	if (x.lo < s->u0 || x.hi > s->u1 || y.lo < s->v0 || y.hi > s->v1 || !(ge_add(xx, yy).hi < s->u1 * s->u1) || !(w.lo > 0))
		return 0;
	w = ge_sqrt(w);
	w3 = ge_mul(ge_mul(w, w), w);
	w5 = ge_mul(ge_mul(w3, w), w);
	if (!ge_div(ge_pt(0.5), w, &p1) || !ge_div(ge_scl(ge_pt(s->qg), 0.25), w3, &p2) ||
		!ge_div(ge_scl(ge_mul(ge_pt(s->qg), ge_pt(s->qg)), 0.375), w5, &p3))
		return 0;
	F[1] = ge_mul(qx, p1);
	F[2] = ge_mul(qy, p1);
	F[3] = ge_add(ge_mul(ge_sqr(qx), p2), ge_mul(qxx, p1));
	F[4] = ge_mul(ge_mul(qx, qy), p2);
	F[5] = ge_add(ge_mul(ge_sqr(qy), p2), ge_mul(qyy, p1));
	F[6] = ge_add(ge_mul(ge_mul(ge_sqr(qx), qx), p3), ge_scl(ge_mul(ge_mul(qx, qxx), p2), 3));
	F[7] = ge_add(ge_mul(ge_mul(ge_sqr(qx), qy), p3), ge_mul(ge_mul(qxx, qy), p2));
	F[8] = ge_add(ge_mul(ge_mul(qx, ge_sqr(qy)), p3), ge_mul(ge_mul(qyy, qx), p2));
	F[9] = ge_add(ge_mul(ge_mul(ge_sqr(qy), qy), p3), ge_scl(ge_mul(ge_mul(qy, qyy), p2), 3));
	for (k = 1; k < GE_NETS; k++)
		for (c = 0; c < 3; c++)
		{
			d[k][c] = ge_mul(F[k], ge_pt(s->fz[c]));
			if (k == 1) d[k][c] = ge_add(d[k][c], ge_pt(s->fx[c]));
			if (k == 2) d[k][c] = ge_add(d[k][c], ge_pt(s->fy[c]));
		}
	return 1;
}

/* the derivatives over the box: the hull over the patches it meets; 0 when
   it leaves the domain. On a closed direction the box is cut at the seam's
   copies, each part moved into the domain by whole periods (a box a period
   wide or more takes the whole direction) */
static int ge_eval(ge_surf const* s, ge_iv bu, ge_iv bv, ge_iv (*d)[3])
{
	ge_iv const b[2] = { bu, bv };
	double const lo[2] = { s->u0, s->v0 }, hi[2] = { s->u1, s->v1 };
	int j0[2], j1[2], ju, jv, found = 0, whole[2] = { 0, 0 };
	unsigned int k;
	if (s->cap)
		return ge_eval_cap(s, bu, bv, d);
	if (s->prof)
		return ge_eval_rev(s, bu, bv, d);
	for (k = 0; k < 2; k++)
	{
		double const P = s->per[k];
		if (P > 0 && b[k].hi - b[k].lo >= P)
			whole[k] = 1, j0[k] = j1[k] = 0;
		else if (P > 0)
		{
			if (!(fabs(b[k].lo - lo[k]) < 1e9 * P && fabs(b[k].hi - lo[k]) < 1e9 * P))
				return 0;
			j0[k] = (int)floor((b[k].lo - lo[k]) / P);
			j1[k] = (int)floor((b[k].hi - lo[k]) / P);
		}
		else if (b[k].lo < lo[k] || b[k].hi > hi[k])
			return 0;
		else
			j0[k] = j1[k] = 0;
	}
	for (ju = j0[0]; ju <= j1[0]; ju++)
		for (jv = j0[1]; jv <= j1[1]; jv++)
		{
			int const js[2] = { ju, jv };
			ge_iv part[2];
			int ok = 1;
			for (k = 0; k < 2; k++)
			{
				double const sh = js[k] * s->per[k];
				part[k] = whole[k] ? ge_mk(lo[k], hi[k]) : sh != 0 ? ge_mk(ge_dn(b[k].lo - sh), ge_up(b[k].hi - sh)) : b[k];
				part[k] = ge_mk(part[k].lo > lo[k] ? part[k].lo : lo[k], part[k].hi < hi[k] ? part[k].hi : hi[k]);
				if (part[k].lo > part[k].hi)
					ok = 0;
			}
			if (ok && !ge_eval_in(s, part[0], part[1], ju * s->per[0], jv * s->per[1], whole[s->side_dir], d, &found))
				return 0;
		}
	return found;
}

/* ------------------------------------------------------------------------ */
/*  The geodesic equation                                                   */
/* ------------------------------------------------------------------------ */

/* over the box y (u, v, u', v'): the acceleration a (with its gradient in
   (u, v)) and the Christoffel symbols G[k][0..2] = G^k_11, G^k_12, G^k_22;
   drop's bits 1 and 2 leave the G^k_11 and the G^k_22 terms out of a. 2 when the gradient is unknown (ge_eval_gcap
   at a pole) */
static int ge_accel(ge_surf const* s, ge_iv const* y, unsigned int drop, ge_d* acc, ge_iv (*G)[3])
{
	ge_iv d[GE_NETS][3];
	ge_d Su[3], Sv[3], Suu[3], Suv[3], Svv[3], E, F, Gm, det, c[3][2], Gk[2][3];
	unsigned int i, k;
	int const got = ge_eval(s, y[0], y[1], d);
	if (!got)
		return 0;
	for (i = 0; i < 3; i++)
	{
		Su[i].v = d[1][i]; Su[i].du = d[3][i]; Su[i].dv = d[4][i];
		Sv[i].v = d[2][i]; Sv[i].du = d[4][i]; Sv[i].dv = d[5][i];
		Suu[i].v = d[3][i]; Suu[i].du = d[6][i]; Suu[i].dv = d[7][i];
		Suv[i].v = d[4][i]; Suv[i].du = d[7][i]; Suv[i].dv = d[8][i];
		Svv[i].v = d[5][i]; Svv[i].du = d[8][i]; Svv[i].dv = d[9][i];
	}
	E = ge_ddot(Su, Su); F = ge_ddot(Su, Sv); Gm = ge_ddot(Sv, Sv);
	det = ge_dsub(ge_dmul(E, Gm), ge_dmul(F, F));
	c[0][0] = ge_ddot(Suu, Su); c[0][1] = ge_ddot(Suu, Sv);
	c[1][0] = ge_ddot(Suv, Su); c[1][1] = ge_ddot(Suv, Sv);
	c[2][0] = ge_ddot(Svv, Su); c[2][1] = ge_ddot(Svv, Sv);
	for (i = 0; i < 3; i++)
	{
		if (!ge_ddiv(ge_dsub(ge_dmul(Gm, c[i][0]), ge_dmul(F, c[i][1])), det, &Gk[0][i]) ||
			!ge_ddiv(ge_dsub(ge_dmul(E, c[i][1]), ge_dmul(F, c[i][0])), det, &Gk[1][i]))
			return 0;
	}
	for (k = 0; k < 2; k++)
	{
		/* a^k = -(G^k_11 w1^2 + 2 G^k_12 w1 w2 + G^k_22 w2^2), w plain */
		ge_iv w11 = drop & 1 ? ge_pt(0) : ge_mul(y[2], y[2]), w12 = ge_scl(ge_mul(y[2], y[3]), 2), w22 = drop & 2 ? ge_pt(0) : ge_mul(y[3], y[3]);
		ge_d r;
		r.v = ge_neg(ge_add(ge_add(ge_mul(Gk[k][0].v, w11), ge_mul(Gk[k][1].v, w12)), ge_mul(Gk[k][2].v, w22)));
		r.du = ge_neg(ge_add(ge_add(ge_mul(Gk[k][0].du, w11), ge_mul(Gk[k][1].du, w12)), ge_mul(Gk[k][2].du, w22)));
		r.dv = ge_neg(ge_add(ge_add(ge_mul(Gk[k][0].dv, w11), ge_mul(Gk[k][1].dv, w12)), ge_mul(Gk[k][2].dv, w22)));
		acc[k] = r;
		for (i = 0; i < 3; i++) G[k][i] = Gk[k][i].v;
	}
	return got;
}

/* f(y) over the box (drop: ge_accel) */
static int ge_f(ge_surf const* s, ge_iv const* y, unsigned int drop, ge_iv* out)
{
	ge_d acc[2];
	ge_iv G[2][3];
	if (!ge_accel(s, y, drop, acc, G))
		return 0;
	out[0] = y[2]; out[1] = y[3]; out[2] = acc[0].v; out[3] = acc[1].v;
	return 1;
}

/* the C1 lines the box y (u, v, u', v') reaches across (strictly: a box up to one is smooth on its side): how many, the
   first's direction and value (a line of the direction whose speed is away from 0, crossed, before one run along),
   their directions' bits (1 << direction) in *out_mask (may be NULL). On a closed direction each line's copies a
   period apart, the first past the box's start; a copy within a few roundings of the box's end taken as reached (its
   value is rounded) */
static unsigned int ge_straddles(ge_surf const* s, ge_iv const* y, unsigned int* out_dir, double* out_line, unsigned int* out_mask)
{
	unsigned int const first = !(y[2].lo > 0 || y[2].hi < 0) && (y[3].lo > 0 || y[3].hi < 0) ? 1 : 0;
	unsigned int q, k, i, n = 0;
	if (out_mask) *out_mask = 0;
	for (q = 0; q < 2; q++)
		for (k = q ^ first, i = 0; i < s->nlines[k]; i++)
		{
			double const P = s->per[k], base = s->lines[k][i];
			double L = P > 0 ? base + P * (floor((y[k].lo - base) / P) + 1) : base;
			double const tol = P > 0 ? 8 * 2.220446049250313e-16 * (fabs(L) + P) : 0;
			unsigned int guard = 0;
			if (P > 0 && L - P > y[k].lo - tol && L - P < y[k].hi + tol)
				L -= P;
			while (y[k].lo < L + tol && L - tol < y[k].hi && guard++ < 64)
			{
				if (n++ == 0)
					*out_dir = k, *out_line = L;
				if (out_mask) *out_mask |= 1u << k;
				if (!(P > 0))
					break;
				L += P;
			}
		}
	return n;
}

/* the surface on one side of the line u_d = c alone (its patches there) */
static ge_surf ge_one_side(ge_surf const* s, unsigned int d, double c, int above)
{
	ge_surf r = *s;
	r.side_dir = d;
	if (above) r.side_lo = c; else r.side_hi = c;
	return r;
}

static double ge_binom(unsigned int n, unsigned int k)
{
	double b = 1;
	unsigned int i;
	for (i = 1; i <= k; i++) b = b * (n - k + i) / i;
	return b;
}

/* coefficient k of the product, in the Bernstein basis of degree 2 p, of two of degree p (coefficients f, g):
   sum over i + j = k of C(p, i) C(p, j) / C(2 p, k) f_i g_j */
static ge_iv ge_bprod(ge_iv const* f, ge_iv const* g, unsigned int p, unsigned int k)
{
	ge_iv acc = ge_pt(0);
	unsigned int i;
	for (i = k > p ? k - p : 0; i <= k && i <= p; i++)
	{
		ge_iv w;
		ge_div(ge_pt(ge_binom(p, i) * ge_binom(p, k - i)), ge_pt(ge_binom(2 * p, k)), &w);
		acc = ge_add(acc, ge_mul(w, ge_mul(f[i], g[k - i])));
	}
	return acc;
}

/* each line of a knot of full multiplicity joins its sides with the same tangent across (to the data's rounding, as a
   NURBS circle's weights make it), proven on the nets along the whole line: for each two patches meeting there, the
   edge's points alike and, across it, the derivative nets' edge rows alike (polynomial), or (rational: S_u = (X_u -
   S W_u) / W) the edge polynomial (X_u+ - X_u-) W - (W_u+ - W_u-) X vanishing, every Bernstein coefficient of it. A
   profile of arcs: each joint's two tangents alike. A kink refused */
static int ge_c1_holds(ge_surf const* s)
{
	double const tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9;
	unsigned int k, i, a, b, j, c, q;
	if (s->arc)
	{
		for (i = 1; i < s->narc; i++)
		{
			double const* z = s->arc + 7 * (i - 1);
			double const* y = s->arc + 7 * i;
			double const kz = z[2] * z[4] / (z[6] - z[5]), ky = y[2] * y[4] / (y[6] - y[5]), te = z[3] + z[4];
			double const t1[2] = { -kz * sin(te), kz * cos(te) }, t2[2] = { -ky * sin(y[3]), ky * cos(y[3]) };
			if (hypot(t1[0] - t2[0], t1[1] - t2[1]) > tol * fmax(fabs(kz), fabs(ky)))
				return 0;
		}
		return 1;
	}
	for (k = 0; k < 2; k++)
		for (i = 0; i < s->nlines[k]; i++)
		{
			double const ln = s->lines[k][i];
			if (!s->full[k][i])
				continue;
			for (a = 0; a < s->np; a++)
			{
				ge_patch const* L = &s->p[a];
				ge_patch const* R = NULL;
				unsigned int m, n, pe;
				ge_iv P[8][GE_C], Dl[8][GE_C], Dr[8][GE_C], Pr[8][GE_C];
				double mag = 0, wm = 0;
				if ((k ? L->v1 : L->u1) != ln)
					continue;
				for (b = 0; b < s->np && !R; b++)
				{
					ge_patch const* t = &s->p[b];
					if ((k ? t->v0 : t->u0) == ln && (k ? t->u0 == L->u0 && t->u1 == L->u1 : t->v0 == L->v0 && t->v1 == L->v1))
						R = t;
				}
				if (!R || R->m != L->m || R->n != L->n || R->nc != L->nc)
					return 0;
				m = L->m; n = L->n; pe = k ? m : n;
				if (pe > 7 || (k ? n : m) < 1)
					return 0;
				/* the edge's points and the derivative rows across it, either side */
				for (j = 0; j <= pe; j++)
					for (c = 0; c < GE_C; c++)
					{
						P[j][c] = k ? L->net[0][GE_C * (j * (n + 1) + n) + c] : L->net[0][GE_C * (m * (n + 1) + j) + c];
						Pr[j][c] = k ? R->net[0][GE_C * (j * (n + 1)) + c] : R->net[0][GE_C * j + c];
						Dl[j][c] = k ? L->net[2][GE_C * (j * n + n - 1) + c] : L->net[1][GE_C * ((m - 1) * (n + 1) + j) + c];
						Dr[j][c] = k ? R->net[2][GE_C * (j * n) + c] : R->net[1][GE_C * j + c];
						if (c < 3)
						{
							mag = fmax(mag, fmax(ge_mag(Dl[j][c]), ge_mag(Dr[j][c])));
							wm = fmax(wm, fmax(ge_mag(P[j][c]), ge_mag(Pr[j][c])));
						}
					}
				for (j = 0; j <= pe; j++)
					for (c = 0; c < 3; c++)
						if (fabs(ge_mid(P[j][c]) - ge_mid(Pr[j][c])) > tol * fmax(wm, 1e-300))
							return 0;
				if (L->nc == 3)
				{
					for (j = 0; j <= pe; j++)
						for (c = 0; c < 3; c++)
							if (fabs(ge_mid(Dl[j][c]) - ge_mid(Dr[j][c])) > tol * fmax(mag, 1e-300))
								return 0;
				}
				else
				{
					ge_iv dX[8], dW[8], X[8], W[8];
					double ws = 0, wu = 0;
					for (j = 0; j <= pe; j++)
					{
						dW[j] = ge_sub(Dl[j][3], Dr[j][3]);
						W[j] = P[j][3];
						ws = fmax(ws, ge_mag(W[j]));
						wu = fmax(wu, fmax(ge_mag(Dl[j][3]), ge_mag(Dr[j][3])));
					}
					for (c = 0; c < 3; c++)
					{
						for (j = 0; j <= pe; j++)
						{
							dX[j] = ge_sub(Dl[j][c], Dr[j][c]);
							X[j] = P[j][c];
						}
						for (q = 0; q <= 2 * pe; q++)
							if (fabs(ge_mid(ge_sub(ge_bprod(dX, W, pe, q), ge_bprod(dW, X, pe, q)))) > tol * fmax(mag * ws + wu * wm, 1e-300))
								return 0;
					}
				}
			}
		}
	return 1;
}

static int ge_pole_rev(ge_surf* s, unsigned int e);

/* a whole turn of arcs: each end of the profile on the axis (its arc's centre on it, the end a quarter turn from it, r
   growing away) a pole (ge_pole); its cap the arc's part up to a quarter turn from the end. Of a spline profile:
   ge_pole_rev */
static void ge_poles(ge_surf* s)
{
	ge_surf const* pr = s->prof;
	double const hp = 1.57079632679489661923;
	unsigned int e;
	if (!pr || !(s->per[0] > 0) || s->per[1] > 0)
		return;
	if (!pr->arc && pr->natural)
		return;   /* (a straight line meets the axis in an apex, never a pole) */
	if (!pr->arc)
	{
		/* (a spline profile: ge_pole_rev) */
		for (e = 0; e < 2; e++)
			if (!ge_pole_rev(s, e))
			{
				if (s->pole[e].dv)
				{
					ge_surf_free(s->pole[e].dv);
					qaws_internal_free(s->pole[e].dv);
				}
				memset(&s->pole[e], 0, sizeof(s->pole[e]));
			}
		return;
	}
	for (e = 0; e < 2; e++)
	{
		double const* a = pr->arc + 7 * (e ? pr->narc - 1 : 0);
		double const k = a[4] / (a[6] - a[5]), kr = fabs(k), phi = e ? a[3] + a[4] : a[3], sg = sin(phi);
		double const tol = (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9) * (fabs(a[0]) + fabs(a[1]) + a[2]);
		double const off = fabs(a[0]) + a[2] * fabs(cos(phi));
		double tm, rc;
		ge_pole* p = &s->pole[e];
		if (!(off <= tol && (e ? sg * k > 0 : -sg * k > 0)))
			continue;
		tm = fmin(a[6] - a[5], hp / kr);
		rc = a[2] * sin(kr * tm);
		p->on = 1;
		p->vp = e ? s->v1 : s->v0;
		p->R = a[2]; p->sg = sg > 0 ? 1 : -1; p->kr = kr;
		p->qa = p->qb = p->qg = -p->sg / a[2];
		p->off = off + 1e-15 * a[2];
		p->rin = 0.3 * rc; p->rout = 0.5 * rc; p->rchart = 0.8 * rc;
		p->vin = asin(0.3 * rc / a[2]) / (kr * s->ts);
		p->vthr = asin(fmin(0.8 * rc / a[2], 1)) / (kr * s->ts);
	}
}

/* the point and v-derivative of the patches at (u, v), in doubles from the nets (not the scalar evaluator's) */
static int ge_sample(ge_surf const* s, double u, double v, double* x, double* dv)
{
	ge_surf ws = *s;
	ge_iv d[GE_NETS][3];
	unsigned int c;
	ws.need0 = 1;
	if (!ge_eval(&ws, ge_pt(u), ge_pt(v), d))
		return 0;
	for (c = 0; c < 3; c++)
	{
		x[c] = ge_mid(d[0][c]);
		if (dv) dv[c] = ge_mid(d[2][c]);
	}
	return 1;
}

/* coefficients c[0..n] (stride st, GE_C intervals each) of a polynomial in the Bernstein basis over [0, 1] made those
   over [t0, t1]: de Casteljau, the left part at t1, then its right part at t0 / t1 (an interval: the coefficients enclose
   those at the true ratio) */
static void ge_restrict(ge_iv* c, unsigned int n, unsigned int st, double t0, double t1)
{
	ge_iv b[8][GE_C], L[8][GE_C], t = ge_pt(t1), u = ge_sub(ge_pt(1), ge_pt(t1));
	unsigned int r, i, k;
	for (i = 0; i <= n; i++)
		for (k = 0; k < GE_C; k++) b[i][k] = c[st * i + k];
	for (k = 0; k < GE_C; k++) L[0][k] = b[0][k];
	for (r = 1; r <= n; r++)
	{
		for (i = 0; i + r <= n; i++)
			for (k = 0; k < GE_C; k++) b[i][k] = ge_add(ge_mul(u, b[i][k]), ge_mul(t, b[i + 1][k]));
		for (k = 0; k < GE_C; k++) L[r][k] = b[0][k];
	}
	if (!(t1 > 0) || !ge_div(ge_pt(t0), ge_pt(t1), &t))
		t = ge_pt(0);
	u = ge_sub(ge_pt(1), t);
	for (k = 0; k < GE_C; k++) c[st * n + k] = L[n][k];
	for (r = 1; r <= n; r++)
	{
		for (i = 0; i + r <= n; i++)
			for (k = 0; k < GE_C; k++) L[i][k] = ge_add(ge_mul(u, L[i][k]), ge_mul(t, L[i + 1][k]));
		for (k = 0; k < GE_C; k++) c[st * (n - r) + k] = L[n - r][k];
	}
}

/* coefficient (i, j), in the Bernstein basis of degree (2 m, 2 n), of the product of f and g of degree (m, n) (u
   major, n + 1 a row) */
static ge_iv ge_bprod2(ge_iv const* f, ge_iv const* g, unsigned int m, unsigned int n, unsigned int i, unsigned int j)
{
	ge_iv acc = ge_pt(0);
	unsigned int a, b;
	for (a = i > m ? i - m : 0; a <= i && a <= m; a++)
		for (b = j > n ? j - n : 0; b <= j && b <= n; b++)
		{
			ge_iv w;
			ge_div(ge_pt(ge_binom(m, a) * ge_binom(m, i - a) * ge_binom(n, b) * ge_binom(n, j - b)), ge_pt(ge_binom(2 * m, i) * ge_binom(2 * n, j)), &w);
			acc = ge_add(acc, ge_mul(w, ge_mul(f[a * (n + 1) + b], g[(i - a) * (n + 1) + j - b])));
		}
	return acc;
}

/* the patches' part with v in [vlo, vhi] proven on the graph through the pole of p's quadric: in the pole's frame, from
   the homogeneous points (X = w P, W = w; x W = (X - P0 W) . X ...), over each part the Bernstein coefficients of
   qa x^2 + qb y^2 + qg z^2 - 2 z (times W^2, zero on the quadric) bound it, those of W - qg z W (times W), all
   positive, keep it on the graph's side (b = 1 - qg z > 0). The graph is there when w^2 = 1 - qg (qa x^2 + qb y^2)
   = b^2 - qg Q > 0, and Q being quadratic in z, expanded about z or about F (whichever slope, 2 b or 2 w, is the
   larger), |z - F(x, y)| <= |Q| / b: max |coefficient| / (min W^2 min(W - qg z W) / max W) in *dev. 0 when not proven */
static int ge_band_on_quadric(ge_surf const* s, double vlo, double vhi, ge_pole const* p, double* dev)
{
	unsigned int q, i, j, c;
	*dev = 0;
	for (q = 0; q < s->np; q++)
	{
		ge_patch const* pt = &s->p[q];
		unsigned int const m = pt->m, n = pt->n;
		ge_iv net[64 * GE_C], L[3][64], W[64];
		double t0, t1, wmin = HUGE_VAL, wmax = 0, bmin = HUGE_VAL, pmax = 0;
		if (!(pt->v1 > vlo && pt->v0 < vhi))
			continue;
		if (m > 7 || n > 7)
			return 0;
		memcpy(net, pt->net[0], sizeof(ge_iv) * GE_C * (m + 1) * (n + 1));
		/* (the part's ends in the patch's [0, 1], outward) */
		t0 = fmax(0, ge_dn((fmax(pt->v0, vlo) - pt->v0) / (pt->v1 - pt->v0)));
		t1 = fmin(1, ge_up((fmin(pt->v1, vhi) - pt->v0) / (pt->v1 - pt->v0)));
		for (i = 0; i <= m; i++)
			ge_restrict(net + GE_C * i * (n + 1), n, GE_C, t0, t1);
		for (i = 0; i < (m + 1) * (n + 1); i++)
		{
			ge_iv b;
			W[i] = pt->nc == 4 ? net[GE_C * i + 3] : ge_pt(1);
			for (j = 0; j < 3; j++)
			{
				double const* ax = j == 0 ? p->X : j == 1 ? p->Y : p->Z;
				L[j][i] = ge_pt(0);
				for (c = 0; c < 3; c++)
					L[j][i] = ge_add(L[j][i], ge_mul(ge_sub(net[GE_C * i + c], ge_mul(ge_pt(p->P0[c]), W[i])), ge_pt(ax[c])));
			}
			b = ge_sub(W[i], ge_mul(ge_pt(p->qg), L[2][i]));
			if (!(b.lo > 0) || !(W[i].lo > 0))
				return 0;
			bmin = fmin(bmin, b.lo);
			wmin = fmin(wmin, W[i].lo);
			wmax = fmax(wmax, W[i].hi);
		}
		for (i = 0; i <= 2 * m; i++)
			for (j = 0; j <= 2 * n; j++)
			{
				ge_iv x = ge_add(ge_mul(ge_pt(p->qa), ge_bprod2(L[0], L[0], m, n, i, j)), ge_mul(ge_pt(p->qb), ge_bprod2(L[1], L[1], m, n, i, j)));
				x = ge_add(x, ge_mul(ge_pt(p->qg), ge_bprod2(L[2], L[2], m, n, i, j)));
				x = ge_sub(x, ge_scl(ge_bprod2(L[2], W, m, n, i, j), 2));
				pmax = fmax(pmax, ge_mag(x));
			}
		if (!(ge_dn(ge_dn(bmin / wmax) * ge_dn(bmin / wmax)) > ge_up(fabs(p->qg) * ge_up(pmax / ge_dn(wmin * wmin)))))
			return 0;
		*dev = fmax(*dev, ge_up(pmax / (wmin * wmin * bmin / wmax)));
	}
	return 1;
}

/* the solution of the 4 x 4 system A x = b (row major), by elimination with partial pivots; 0 when singular */
static int ge_solve4(double* A, double* b)
{
	unsigned int i, j, k, piv;
	for (k = 0; k < 4; k++)
	{
		for (piv = k, i = k + 1; i < 4; i++)
			if (fabs(A[4 * i + k]) > fabs(A[4 * piv + k])) piv = i;
		if (!(fabs(A[4 * piv + k]) > 0))
			return 0;
		for (j = 0; j < 4; j++) { double const t = A[4 * k + j]; A[4 * k + j] = A[4 * piv + j]; A[4 * piv + j] = t; }
		{ double const t = b[k]; b[k] = b[piv]; b[piv] = t; }
		for (i = k + 1; i < 4; i++)
		{
			double const f = A[4 * i + k] / A[4 * k + k];
			for (j = k; j < 4; j++) A[4 * i + j] -= f * A[4 * k + j];
			b[i] -= f * b[k];
		}
	}
	for (k = 4; k-- > 0;)
	{
		for (j = k + 1; j < 4; j++) b[k] -= A[4 * k + j] * b[j];
		b[k] /= A[4 * k + k];
	}
	return 1;
}

static ge_iv ge_frac(double a, double b)
{
	ge_iv r;
	ge_div(ge_pt(a), ge_pt(b), &r);
	return r;
}

/* n + 1 points of GE_C intervals (stride ist) in the Bernstein basis over [0, 1], (L, W): L divided by nu = t dl (hi 0)
   or (1 - t) dl (hi 1), its end at nu = 0 dropped (B_j^n / t = n / j B_(j-1)^(n-1), B_j^n / (1 - t) = n / (n - j)
   B_j^(n-1)), raised back to degree n, W kept: into out (stride ost) */
static void ge_seq_divide(ge_iv const* in, unsigned int n, unsigned int ist, int hi, ge_iv dl, ge_iv* out, unsigned int ost)
{
	ge_iv D[8][3];
	unsigned int j, k, c;
	for (k = 0; k < n; k++)
		for (c = 0; c < 3; c++)
			ge_div(ge_scl(in[ist * (hi ? k : k + 1) + c], n), ge_mul(ge_pt(hi ? n - k : k + 1), dl), &D[k][c]);
	for (j = 0; j <= n; j++)
	{
		ge_iv* o = out + ost * j;
		for (c = 0; c < 3; c++)
		{
			o[c] = j < n ? ge_mul(ge_frac(n - j, n), D[j][c]) : ge_pt(0);
			if (j > 0)
				o[c] = ge_add(o[c], ge_mul(ge_frac(j, n), D[j - 1][c]));
		}
		o[3] = in[ist * j + 3];
	}
}

/* (L, W) of degree n (as ge_seq_divide) made (L, nu W) of degree n + 1, nu = n0 (1 - t) + n1 t */
static void ge_seq_weigh(ge_iv const* in, unsigned int n, unsigned int ist, ge_iv n0, ge_iv n1, ge_iv* out, unsigned int ost)
{
	unsigned int j, c;
	for (j = 0; j <= n + 1; j++)
		for (c = 0; c < GE_C; c++)
		{
			ge_iv const a = j <= n ? ge_mul(ge_frac(n + 1 - j, n + 1), c == 3 ? ge_mul(n0, in[ist * j + 3]) : in[ist * j + c]) : ge_pt(0);
			ge_iv const b = j > 0 ? ge_mul(ge_frac(j, n + 1), c == 3 ? ge_mul(n1, in[ist * (j - 1) + 3]) : in[ist * (j - 1) + c]) : ge_pt(0);
			out[ost * j + c] = ge_add(a, b);
		}
}

/* over the parameters' box (U, V) of a general pole's dv: Jt = a_u Bt - b_u At of one sign, *sgn's once set, and
   |(a, b)|'s least in *mr; the box halved both ways where that is not proven, depth times at most */
static int ge_jt_holds(ge_surf const* dv, double vp, double dirn, ge_iv U, ge_iv V, unsigned int depth, double* sgn, double* mr)
{
	ge_iv const n = ge_meet(ge_scl(ge_sub(V, ge_pt(vp)), dirn), ge_mk(0, HUGE_VAL));
	ge_iv dd[GE_NETS][3], At, Bt, Jt;
	double um, vm;
	if (!ge_eval(dv, U, V, dd))
		return 0;
	At = ge_add(ge_scl(dd[0][0], dirn), ge_mul(n, dd[2][0]));
	Bt = ge_add(ge_scl(dd[0][1], dirn), ge_mul(n, dd[2][1]));
	Jt = ge_sub(ge_mul(dd[1][0], Bt), ge_mul(dd[1][1], At));
	if ((Jt.lo > 0 || Jt.hi < 0) && (*sgn == 0 || (Jt.lo > 0) == (*sgn > 0)))
	{
		*sgn = Jt.lo > 0 ? 1 : -1;
		*mr = fmin(*mr, ge_sqrt(ge_add(ge_sqr(dd[0][0]), ge_sqr(dd[0][1]))).lo);
		return 1;
	}
	if (!depth)
		return 0;
	um = ge_mid(U); vm = ge_mid(V);
	return ge_jt_holds(dv, vp, dirn, ge_mk(U.lo, um), ge_mk(V.lo, vm), depth - 1, sgn, mr) &&
		ge_jt_holds(dv, vp, dirn, ge_mk(um, U.hi), ge_mk(V.lo, vm), depth - 1, sgn, mr) &&
		ge_jt_holds(dv, vp, dirn, ge_mk(U.lo, um), ge_mk(vm, V.hi), depth - 1, sgn, mr) &&
		ge_jt_holds(dv, vp, dirn, ge_mk(um, U.hi), ge_mk(vm, V.hi), depth - 1, sgn, mr);
}

/* pole e of a spline surface on no such quadric (p's frame set: P0, X and Y across, Z the normal): the cap chart the
   surface's own graph over the tangent plane (ge_eval_gcap). Taken when the band (half the range in v, short of a C1
   line in v) is C1 at least across its lines in u: those C1 (S_uu jumping, F's second derivatives then jumping across
   their images, curves through the pole, which ge_eval_gcap reports), none only C0; the seam one of them when S_uu
   differs on either side of it (p->jseam; as ge_closed). The band's patches made (a, b, e) = L / nu (L the nets in the frame, nu = |v - vp|)
   in dv: at the pole the nets divided by nu (Bernstein: the edge row, on P0 to the data's rounding, dropped), the next
   row's heights first put on the tangent plane (so e and F's gradient vanish along the pole), then raised back to the
   weight's degree; away from it (L, nu W). Over 32 x 16 pieces of the band Jt = a_u (dirn b + nu b_v) - b_u (dirn a +
   nu a_v) (the Jacobian of (x, y) over nu) keeps one sign and rho / nu = |(a, b)| >= mr > 0. The rows' changes bound
   in *dev (within tol of the size), the band in *vb, the least rho at its end in *rmin; 0 when not taken.
   shortcut: a line only C0 in u (G1 across it) refuses the pole; to take it as the C1 ones if such poles are met */
static int ge_pole_general(ge_surf* s, unsigned int e, ge_pole* p, double size, double tol, double* dev, double* vb, double* rmin)
{
	double const vp = e ? s->v1 : s->v0, dirn = e ? -1 : 1, du = s->u1 - s->u0;
	double vlo, vhi, sgn = 0, mr = HUGE_VAL;
	ge_surf* dv;
	unsigned int i, j, q, k, c;
	*dev = 0;
	*vb = 0.5 * (s->v1 - s->v0);
	*rmin = HUGE_VAL;
	for (i = 0; i < s->nlines[0]; i++)
		if (s->full[0][i])
			return 0;
	for (i = 0; i < s->nlines[1]; i++)
		*vb = fmin(*vb, fabs(s->lines[1][i] - vp));
	vlo = e ? vp - *vb : vp;
	vhi = e ? vp : vp + *vb;
	/* (the seam: S and S_u go on across it, so S_uv and S_vv; S_uu compared) */
	for (j = 0; j <= 8; j++)
	{
		double const v = vlo + (vhi - vlo) * (0.05 + 0.9 * j / 8);
		ge_iv da[GE_NETS][3], db[GE_NETS][3];
		int fa = 0, fb = 0;
		double dif = 0, mag = 0;
		for (q = 0; q < s->np; q++)
		{
			ge_patch const* pt = &s->p[q];
			if (!(v >= pt->v0 && v <= pt->v1))
				continue;
			if (pt->u0 == s->u0 && !fa)
				fa = ge_patch_eval(pt, ge_pt(s->u0), ge_pt(v), da, 0);
			if (pt->u1 == s->u1 && !fb)
				fb = ge_patch_eval(pt, ge_pt(s->u1), ge_pt(v), db, 0);
		}
		if (!fa || !fb)
			return 0;
		for (c = 0; c < 3; c++)
		{
			dif = fmax(dif, fabs(ge_mid(da[3][c]) - ge_mid(db[3][c])));
			mag = fmax(mag, fmax(fabs(ge_mid(da[3][c])), fabs(ge_mid(db[3][c]))));
		}
		if (dif > tol * fmax(mag, size))
			p->jseam = 1;
	}
	dv = (ge_surf*)qaws_internal_zalloc(1, sizeof(ge_surf));
	if (!dv)
		return 0;
	p->dv = dv;
	dv->side_lo = -HUGE_VAL; dv->side_hi = HUGE_VAL; dv->need0 = 1;
	dv->u0 = s->u0; dv->u1 = s->u1; dv->v0 = HUGE_VAL; dv->v1 = -HUGE_VAL;
	dv->per[0] = s->per[0]; dv->diag = s->diag;
	for (q = 0; q < s->np; q++)
	{
		ge_patch const* pt = &s->p[q];
		unsigned int const m = pt->m, n = pt->n, at = e ? pt->v1 == vp : pt->v0 == vp, n2 = at ? n : n + 1;
		ge_iv L[8][8][GE_C], net[8 * 8 * GE_C];
		ge_iv const dl = ge_sub(ge_pt(pt->v1), ge_pt(pt->v0));
		if (!(pt->v1 > vlo && pt->v0 < vhi))
			continue;
		if (m > 7 || n2 > 7 || n < 1)
			return 0;
		/* (L in the frame, W in L[..][3]) */
		for (i = 0; i <= m; i++)
			for (j = 0; j <= n; j++)
			{
				ge_iv const* x = pt->net[0] + GE_C * (i * (n + 1) + j);
				ge_iv const W = pt->nc == 4 ? x[3] : ge_pt(1);
				for (k = 0; k < 3; k++)
				{
					double const* ax = k == 0 ? p->X : k == 1 ? p->Y : p->Z;
					L[i][j][k] = ge_pt(0);
					for (c = 0; c < 3; c++)
						L[i][j][k] = ge_add(L[i][j][k], ge_mul(ge_sub(x[c], ge_mul(ge_pt(p->P0[c]), W)), ge_pt(ax[c])));
				}
				L[i][j][3] = W;
			}
		if (at)
		{
			unsigned int const jp = e ? n : 0, jn = e ? n - 1 : 1;
			double wmin = HUGE_VAL, sn = 0;
			for (i = 0; i <= m; i++)
			{
				wmin = fmin(wmin, fmin(L[i][jp][3].lo, L[i][jn][3].lo));
				sn = fmax(sn, ge_mag(L[i][jn][2]));
				for (k = 0; k < 3; k++) sn = fmax(sn, ge_mag(L[i][jp][k]));
			}
			if (!(wmin > 0) || (*dev = fmax(*dev, ge_up(sn / wmin))) > tol * size)
				return 0;
			for (i = 0; i <= m; i++)
			{
				L[i][jn][2] = ge_pt(0);
				ge_seq_divide(L[i][0], n, GE_C, e, dl, net + GE_C * i * (n + 1), GE_C);
			}
		}
		else
		{
			ge_iv const n0 = ge_scl(ge_sub(ge_pt(pt->v0), ge_pt(vp)), dirn), n1 = ge_scl(ge_sub(ge_pt(pt->v1), ge_pt(vp)), dirn);
			if (!(n0.lo > 0 && n1.lo > 0))
				return 0;
			for (i = 0; i <= m; i++)
				ge_seq_weigh(L[i][0], n, GE_C, n0, n1, net + GE_C * i * (n + 2), GE_C);
		}
		if (ge_surf_add(dv, net, m, n2, 4, pt->u0, pt->u1, pt->v0, pt->v1) != QAWS_STATUS_OK)
			return 0;
		dv->v0 = fmin(dv->v0, pt->v0);
		dv->v1 = fmax(dv->v1, pt->v1);
	}
	/* (Jt's sign, mr, over the band's pieces) */
	for (i = 0; i < 32; i++)
		for (j = 0; j < 16; j++)
		{
			double const a0 = vp + dirn * *vb * j / 16, a1 = vp + dirn * *vb * (j + 1) / 16;
			if (!ge_jt_holds(dv, vp, dirn, ge_mk(s->u0 + du * i / 32, s->u0 + du * (i + 1) / 32), ge_mk(fmin(a0, a1), fmax(a0, a1)), 4, &sgn, &mr))
				return 0;
		}
	if (!(mr > 0))
		return 0;
	p->mr = mr;
	for (i = 0; i <= 16; i++)
	{
		double x[3], l0 = 0, l1 = 0;
		if (!ge_sample(s, s->u0 + du * i / 16, vp + dirn * *vb, x, NULL))
			return 0;
		for (c = 0; c < 3; c++) l0 += (x[c] - p->P0[c]) * p->X[c], l1 += (x[c] - p->P0[c]) * p->Y[c];
		*rmin = fmin(*rmin, hypot(l0, l1));
	}
	return 1;
}

/* over the box T of a revolution's general pole's profile parameter (gen 2): rho_tau = alpha + dirn tau alpha_t (rho =
   tau alpha, tau = dirn (t - tp)) positive, its least in *rt; the box halved where not proven, depth times at most */
static int ge_rt_holds(ge_pole const* p, double dirn, ge_iv T, unsigned int depth, double* rt)
{
	ge_iv dd[GE_NETS][3], r;
	ge_iv const tau = ge_meet(ge_scl(ge_sub(T, ge_pt(p->tp)), dirn), ge_mk(0, HUGE_VAL));
	double m;
	if (!ge_eval(p->dv, T, ge_pt(0), dd))
		return 0;
	r = ge_add(dd[0][0], ge_mul(ge_scl(tau, dirn), dd[1][0]));
	if (r.lo > 0)
	{
		*rt = fmin(*rt, r.lo);
		return 1;
	}
	if (!depth)
		return 0;
	m = ge_mid(T);
	return ge_rt_holds(p, dirn, ge_mk(T.lo, m), depth - 1, rt) && ge_rt_holds(p, dirn, ge_mk(m, T.hi), depth - 1, rt);
}

/* rho at the profile parameter tp + dirn tau (rounded: tau taken back from it), and its float rate in tau; 0 off dv */
static int ge_rcap_rho(ge_pole const* p, double dirn, double tau, ge_iv* rho, double* rate)
{
	double const t = p->tp + dirn * tau;
	ge_iv dd[GE_NETS][3];
	if (!ge_eval(p->dv, ge_pt(t), ge_pt(0), dd))
		return 0;
	*rho = ge_mul(ge_scl(ge_sub(ge_pt(t), ge_pt(p->tp)), dirn), dd[0][0]);
	if (rate)
		*rate = ge_mid(dd[0][0]) + dirn * (t - p->tp) * ge_mid(dd[1][0]);
	return 1;
}

/* the tau of the radii rho on a revolution's general pole, in *T: rho increasing in tau over the band (ge_pole_rev), so
   the points by Newton, moved out until rho there is proven short of rho.lo (or tau 0) and past rho.hi; 0 when that end
   is past the band */
static int ge_rcap_tau(ge_pole const* p, double dirn, double tb, ge_iv rho, ge_iv* T)
{
	double ends[2];
	unsigned int k, it;
	for (k = 0; k < 2; k++)
	{
		double const target = k ? rho.hi : rho.lo;
		double tau = target / p->mr, rt, mg;
		ge_iv r;
		if (!k && !(target > 0))
		{
			ends[0] = 0;
			continue;
		}
		tau = fmin(tau, tb);
		for (it = 0; it < 30; it++)
		{
			double const prev = tau;
			if (!ge_rcap_rho(p, dirn, tau, &r, &rt) || !(rt > 0))
				return 0;
			tau = fmin(fmax(tau - (ge_mid(r) - target) / rt, 0), tb);
			if (fabs(tau - prev) <= 1e-16 * tb)
				break;
		}
		for (mg = 1e-14 * tb + 4e-16 * tau, it = 0; it < 40; it++, mg *= 4)
		{
			double const c = k ? tau + mg : tau - mg;
			if (!k && c <= 0)
			{
				ends[0] = 0;
				break;
			}
			if (k && c > tb)
				return 0;
			if (!ge_rcap_rho(p, dirn, c, &r, NULL))
				return 0;
			if (k ? r.lo > target : r.hi < target)
			{
				ends[k] = c;
				break;
			}
		}
		if (it == 40)
			return 0;
	}
	*T = ge_mk(ends[0], ends[1]);
	return 1;
}

/* pole e of a whole turn of a spline profile: the profile's end there on the axis (r = 0 to the data's rounding) and
   across it (h_t = 0 alike); its cap chart S = O + x X + y Y + F Z, F(x, y) = f(rho) = h - hp over rho = r near it
   (ge_eval_rcap). dv the band's profile patches (half the profile's range, short of its C1 lines) as (alpha, beta) =
   (r, h - hp) / tau as ge_pole_general's (the end row dropped, the next row's h put on hp, their change bounding the
   deviation, so beta and f' vanish at the pole), (L, tau W) away from it. Taken when the pole is at a patch's end and
   rho_tau > 0 over the band (ge_rt_holds, 64 pieces), rho = tau alpha, so rho >= mr tau and rho increases with tau */
static int ge_pole_rev(ge_surf* s, unsigned int e)
{
	ge_surf const* pr = s->prof;
	ge_pole* p = &s->pole[e];
	double const tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9, dirn = e ? -1 : 1, tp = e ? s->t0 + s->ts : s->t0;
	double tb = 0.5 * s->ts, size = 0, dev = 0, rt = HUGE_VAL, rmin, lo, hi, a0, a1;
	ge_iv d[GE_NETS][3];
	ge_surf* dv;
	unsigned int q, i, k;
	for (i = 0; i < pr->nlines[0]; i++)
		tb = fmin(tb, fabs(pr->lines[0][i] - tp));
	lo = e ? tp - tb : tp;
	hi = e ? tp : tp + tb;
	for (i = 0; i <= 16; i++)
	{
		if (!ge_eval(pr, ge_pt(s->t0 + s->ts * i / 16), ge_pt(0), d))
			return 0;
		size = fmax(size, fmax(ge_mag(d[0][0]), ge_mag(d[0][1])));
	}
	if (!(tb > 0) || !ge_eval(pr, ge_pt(tp), ge_pt(0), d) || !(ge_mag(d[0][0]) <= tol * size))
		return 0;
	memset(p, 0, sizeof(*p));
	p->tp = tp;
	p->hp = ge_mid(d[0][1]);
	dv = (ge_surf*)qaws_internal_zalloc(1, sizeof(ge_surf));
	if (!dv)
		return 0;
	p->dv = dv;
	dv->side_lo = -HUGE_VAL; dv->side_hi = HUGE_VAL; dv->need0 = 1;
	dv->u0 = HUGE_VAL; dv->u1 = -HUGE_VAL; dv->v0 = 0; dv->v1 = 1; dv->diag = pr->diag;
	for (q = 0; q < pr->np; q++)
	{
		ge_patch const* pt = &pr->p[q];
		unsigned int const m = pt->m, at = e ? pt->u1 == tp : pt->u0 == tp, m2 = at ? m : m + 1;
		ge_iv L[8][GE_C], net[9 * GE_C];
		if (!(pt->u1 > lo && pt->u0 < hi))
			continue;
		if (m < 1 || m2 > 7)
			return 0;
		for (i = 0; i <= m; i++)
		{
			ge_iv const* x = pt->net[0] + GE_C * i;
			ge_iv const W = pt->nc == 4 ? x[3] : ge_pt(1);
			L[i][0] = x[0];
			L[i][1] = ge_sub(x[1], ge_mul(ge_pt(p->hp), W));
			L[i][2] = ge_pt(0);
			L[i][3] = W;
		}
		if (at)
		{
			unsigned int const jp = e ? m : 0, jn = e ? m - 1 : 1;
			double const wmin = fmin(L[jp][3].lo, L[jn][3].lo);
			double const sn = fmax(fmax(ge_mag(L[jp][0]), ge_mag(L[jp][1])), ge_mag(L[jn][1]));
			if (!(wmin > 0) || (dev = fmax(dev, ge_up(sn / wmin))) > tol * size)
				return 0;
			L[jn][1] = ge_pt(0);
			ge_seq_divide(L[0], m, GE_C, e, ge_sub(ge_pt(pt->u1), ge_pt(pt->u0)), net, GE_C);
		}
		else
		{
			ge_iv const n0 = ge_scl(ge_sub(ge_pt(pt->u0), ge_pt(tp)), dirn), n1 = ge_scl(ge_sub(ge_pt(pt->u1), ge_pt(tp)), dirn);
			if (!(n0.lo > 0 && n1.lo > 0))
				return 0;
			ge_seq_weigh(L[0], m, GE_C, n0, n1, net, GE_C);
		}
		if (ge_surf_add(dv, net, m2, 0, 4, pt->u0, pt->u1, 0, 1) != QAWS_STATUS_OK)
			return 0;
		dv->u0 = fmin(dv->u0, pt->u0);
		dv->u1 = fmax(dv->u1, pt->u1);
	}
	/* (the pole at a patch's end: dv reaches it) */
	if (!(dv->u0 <= tp && dv->u1 >= tp) || !(dv->u0 <= lo && dv->u1 >= hi))
		return 0;
	for (k = 0; k < 64; k++)
	{
		a0 = tp + dirn * tb * k / 64;
		a1 = tp + dirn * tb * (k + 1) / 64;
		if (!ge_rt_holds(p, dirn, ge_mk(fmin(a0, a1), fmax(a0, a1)), 4, &rt))
			return 0;
	}
	/* (rho >= mr tau: alpha's least over the band) */
	if (!ge_eval(dv, ge_mk(lo, hi), ge_pt(0), d) || !(d[0][0].lo > 0))
		return 0;
	p->mr = d[0][0].lo;
	p->rt = rt;
	{
		ge_iv r;
		if (!ge_rcap_rho(p, dirn, tb, &r, NULL) || !(r.lo > 0))
			return 0;
		rmin = r.lo;
	}
	p->on = 1;
	p->gen = 2;
	p->vp = e ? s->v1 : s->v0;
	p->off = dev + 1e-15 * size;
	p->rin = 0.3 * rmin; p->rout = 0.5 * rmin; p->rchart = 0.8 * rmin;
	p->vcap = p->vp + dirn * tb / s->ts;
	/* (vin, vthr: the tau where rho reaches rin, rchart, in v) */
	for (k = 0; k < 2; k++)
	{
		ge_iv T;
		double const rr = k ? p->rchart : p->rin;
		if (!ge_rcap_tau(p, dirn, tb, ge_mk(rr, rr), &T))
			return 0;
		if (k) p->vthr = T.lo / s->ts;
		else p->vin = T.lo / s->ts;
	}
	return 1;
}

/* a spline surface closed in u: each edge v = vp collapsed to a point P (its patches' edge rows one point, within 1e-9 of
   the size, 1e-5 in floats) is a pole. The normal N from the edge's v-derivatives (the tangent plane), turned away from
   a near point. When the surface about it is a quadric's cap (a sphere's, an ellipsoid's, a paraboloid's: its axes along
   the pole's normal and principal directions): the quadric a x^2 + 2 e x y + b y^2 + g z^2 = 2 z fitted to the band's
   samples in that frame (least squares), the frame then turned onto its principal directions (e gone); the cap the
   widest band in v (half the range, 0.3, 0.15) proven on it (ge_band_on_quadric), the boxes grown by that bound. Else
   the surface's own graph over the tangent plane when ge_pole_general takes it */
static void ge_poles_spline(ge_surf* s, qaws_surface const* surf)
{
	(void)surf;
	double const tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9, du = s->u1 - s->u0, vr = s->v1 - s->v0;
	static double const bands[3] = { 0.5, 0.3, 0.15 };
	unsigned int e, i, j, c, b;
	if (s->prof || !(s->per[0] > 0) || s->per[1] > 0)
		return;
	for (e = 0; e < 2; e++)
	{
		double const vp = e ? s->v1 : s->v0, dirn = e ? -1 : 1;
		double P[3], Q[3], D[4][3], N[3] = { 0, 0, 0 }, X[3], Y[3], w[3], x[3], nn = 0, nq = 0, dev = 0, rmin = HUGE_VAL, dvb = 0, size = 0;
		ge_pole* p = &s->pole[e];
		int ok = ge_sample(s, s->u0, vp, P, NULL);
		for (i = 0; i < 4 && ok; i++)
			ok = ge_sample(s, s->u0 + du * i / 4, vp, x, D[i]);
		for (i = 0; i <= 16 && ok; i++)
			if (ge_sample(s, s->u0 + du * i / 16, vp + dirn * 0.5 * vr, Q, NULL))
				size = fmax(size, hypot(hypot(Q[0] - P[0], Q[1] - P[1]), Q[2] - P[2]));
		/* (the edge one point: every patch's edge row on P) */
		for (i = 0; i < s->np && ok; i++)
		{
			ge_patch const* pt = &s->p[i];
			unsigned int q;
			if (!(e ? pt->v1 == vp : pt->v0 == vp))
				continue;
			for (q = 0; q <= pt->m && ok; q++)
			{
				ge_iv const* y = pt->net[0] + GE_C * (q * (pt->n + 1) + (e ? pt->n : 0));
				double const w0 = pt->nc == 4 ? ge_mid(y[3]) : 1;
				ok = w0 > 0 && hypot(hypot(ge_mid(y[0]) / w0 - P[0], ge_mid(y[1]) / w0 - P[1]), ge_mid(y[2]) / w0 - P[2]) <= tol * size;
			}
		}
		if (!ok || !(size > 0))
			continue;
		for (i = 0; i < 4; i++)
		{
			double const* a = D[i];
			double const* b2 = D[(i + 1) % 4];
			N[0] += a[1] * b2[2] - a[2] * b2[1]; N[1] += a[2] * b2[0] - a[0] * b2[2]; N[2] += a[0] * b2[1] - a[1] * b2[0];
		}
		for (c = 0; c < 3; c++) nn += N[c] * N[c];
		if (!(nn > 0) || !ge_sample(s, s->u0 + du / 8, vp + dirn * 0.1 * vr, Q, NULL))
			continue;
		for (c = 0; c < 3; c++) N[c] /= sqrt(nn), w[c] = Q[c] - P[c], nq += N[c] * w[c];
		if (nq > 0)
			for (c = 0, nq = -nq; c < 3; c++) N[c] = -N[c];
		if (!(nq < 0))
			continue;
		/* the frame across: X0 along the edge's first v-derivative, Y0 = N x X0 */
		{
			double d2 = 0, t[3];
			for (c = 0; c < 3; c++) d2 += D[0][c] * N[c];
			for (c = 0, nn = 0; c < 3; c++) t[c] = D[0][c] - d2 * N[c], nn += t[c] * t[c];
			if (!(nn > 0))
				continue;
			for (c = 0; c < 3; c++) X[c] = t[c] / sqrt(nn);
			Y[0] = N[1] * X[2] - N[2] * X[1]; Y[1] = N[2] * X[0] - N[0] * X[2]; Y[2] = N[0] * X[1] - N[1] * X[0];
		}
		/* the widest band whose quadric (fitted to its samples) is proven */
		for (b = 0; b < 3 && dvb == 0; b++)
		{
			double A[16], r[4], rm = HUGE_VAL, th, cs, sn, X1[3], Y1[3], qa, qb;
			int on = 1;
			memset(A, 0, sizeof(A));
			memset(r, 0, sizeof(r));
			for (i = 0; i <= 16 && on; i++)
				for (j = 1; j <= 5 && on; j++)
				{
					double l[3], f[4];
					unsigned int k1, k2;
					if (!ge_sample(s, s->u0 + du * i / 16, vp + dirn * bands[b] * vr * j / 5, x, NULL)) { on = 0; break; }
					for (k1 = 0; k1 < 3; k1++)
					{
						double const* ax = k1 == 0 ? X : k1 == 1 ? Y : N;
						l[k1] = 0;
						for (c = 0; c < 3; c++) l[k1] += (x[c] - P[c]) * ax[c];
					}
					if (j == 5) rm = fmin(rm, hypot(l[0], l[1]));
					f[0] = l[0] * l[0]; f[1] = 2 * l[0] * l[1]; f[2] = l[1] * l[1]; f[3] = l[2] * l[2];
					for (k1 = 0; k1 < 4; k1++)
					{
						for (k2 = 0; k2 < 4; k2++) A[4 * k1 + k2] += f[k1] * f[k2];
						r[k1] += f[k1] * 2 * l[2];
					}
				}
			if (!on || !(rm > 0) || !ge_solve4(A, r))
				continue;
			/* (onto the principal directions: the turn by th that clears the cross term) */
			th = 0.5 * atan2(2 * r[1], r[0] - r[2]);
			cs = cos(th); sn = sin(th);
			qa = r[0] * cs * cs + 2 * r[1] * cs * sn + r[2] * sn * sn;
			qb = r[0] * sn * sn - 2 * r[1] * cs * sn + r[2] * cs * cs;
			for (c = 0; c < 3; c++) X1[c] = cs * X[c] + sn * Y[c], Y1[c] = -sn * X[c] + cs * Y[c];
			memset(p, 0, sizeof(*p));
			memcpy(p->P0, P, sizeof(P)); memcpy(p->X, X1, sizeof(X1)); memcpy(p->Y, Y1, sizeof(Y1)); memcpy(p->Z, N, sizeof(N));
			p->qa = qa; p->qb = qb; p->qg = r[3];
			if (ge_band_on_quadric(s, fmin(vp, vp + dirn * bands[b] * vr), fmax(vp, vp + dirn * bands[b] * vr), p, &dev) && dev <= tol * size)
			{
				dvb = bands[b] * vr;
				rmin = rm;
			}
		}
		if (dvb == 0)
		{
			/* (on no such quadric: the surface's own graph, in the frame at the edge) */
			memset(p, 0, sizeof(*p));
			memcpy(p->P0, P, sizeof(P)); memcpy(p->X, X, sizeof(X)); memcpy(p->Y, Y, sizeof(Y)); memcpy(p->Z, N, sizeof(N));
			p->vp = vp;
			if (!ge_pole_general(s, e, p, size, tol, &dev, &dvb, &rmin) || !(rmin > 0))
			{
				if (p->dv)
				{
					ge_surf_free(p->dv);
					qaws_internal_free(p->dv);
				}
				memset(p, 0, sizeof(*p));
				continue;
			}
			p->gen = 1;
		}
		p->on = p->spline = 1;
		p->vp = vp; p->sg = 1;
		p->off = dev + 1e-15 * size;
		p->rin = 0.3 * rmin; p->rout = 0.5 * rmin; p->rchart = 0.8 * rmin;
		p->vcap = vp + dirn * dvb;
		/* (over to the cap within vin of the edge, the band's part whose samples are all within rin of the axis; cap boxes
		   for steps within vthr, within rchart) */
		for (b = 0; b < 2; b++)
		{
			double vi = dvb;
			unsigned int h;
			for (h = 0; h < 40; h++, vi *= 0.5)
			{
				double rmax = 0;
				for (i = 0; i < 16; i++)
				{
					double rr = 0, ax = 0;
					if (!ge_sample(s, s->u0 + du * i / 16, vp + dirn * vi, x, NULL))
						break;
					for (c = 0; c < 3; c++) rr += (x[c] - P[c]) * (x[c] - P[c]), ax += (x[c] - P[c]) * N[c];
					rmax = fmax(rmax, sqrt(fmax(rr - ax * ax, 0)));
				}
				if (rmax <= (b ? p->rchart : p->rin))
					break;
			}
			if (b) p->vthr = vi;
			else p->vin = vi;
		}
	}
}

/* each edge in v of an open v with no pole: an apex when it is one point (9 points along it within 1e-9 of the surface's
   size, 1e-5 in floats, as ge_closed's), a cone's: geodesics into it do not go on */
static void ge_apexes(ge_surf* s, qaws_surface const* surf)
{
	double const tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9;
	double lo3[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi3[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL }, size = 0;
	unsigned int e, i, j, c;
	if (s->per[1] > 0)
		return;
	for (i = 0; i <= 8; i++)
		for (j = 0; j <= 8; j++)
		{
			qaws_surface_eval_result r;
			if (qaws_surface_evaluate(&r, surf, (qaws_scalar)(s->u0 + (s->u1 - s->u0) * i / 8), (qaws_scalar)(s->v0 + (s->v1 - s->v0) * j / 8),
				QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
				return;
			lo3[0] = fmin(lo3[0], (double)r.position.x); hi3[0] = fmax(hi3[0], (double)r.position.x);
			lo3[1] = fmin(lo3[1], (double)r.position.y); hi3[1] = fmax(hi3[1], (double)r.position.y);
			lo3[2] = fmin(lo3[2], (double)r.position.z); hi3[2] = fmax(hi3[2], (double)r.position.z);
		}
	for (c = 0; c < 3; c++) size += (hi3[c] - lo3[c]) * (hi3[c] - lo3[c]);
	size = sqrt(size);
	for (e = 0; e < 2; e++)
	{
		double const v = e ? s->v1 : s->v0;
		double p0[3] = { 0, 0, 0 }, spread = 0;
		if (s->pole[e].on || !(size > 0))
			continue;
		for (i = 0; i <= 8; i++)
		{
			qaws_surface_eval_result r;
			if (qaws_surface_evaluate(&r, surf, (qaws_scalar)(s->u0 + (s->u1 - s->u0) * i / 8), (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
				break;
			if (i == 0)
			{
				p0[0] = (double)r.position.x; p0[1] = (double)r.position.y; p0[2] = (double)r.position.z;
			}
			spread = fmax(spread, hypot(hypot((double)r.position.x - p0[0], (double)r.position.y - p0[1]), (double)r.position.z - p0[2]));
		}
		if (i > 8 && spread <= tol * size)
			s->apex[e] = 1;
	}
}

/* the closed directions: opposite edges one curve (65 points along them within 1e-9 of the surface's size, 1e-5 in
   floats) and the tangents across them alike (as ge_c1_holds); such a direction's period set, its seam a line */
static void ge_closed(ge_surf* s, qaws_surface const* surf)
{
	double const tol = QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9;
	double lo3[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi3[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL }, size = 0;
	unsigned int i, j, k, c, q;
	for (i = 0; i <= 8; i++)
		for (j = 0; j <= 8; j++)
		{
			qaws_surface_eval_result r;
			double x[3];
			if (qaws_surface_evaluate(&r, surf, (qaws_scalar)(s->u0 + (s->u1 - s->u0) * i / 8), (qaws_scalar)(s->v0 + (s->v1 - s->v0) * j / 8),
				QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
				continue;
			x[0] = (double)r.position.x; x[1] = (double)r.position.y; x[2] = (double)r.position.z;
			for (c = 0; c < 3; c++) lo3[c] = fmin(lo3[c], x[c]), hi3[c] = fmax(hi3[c], x[c]);
		}
	for (c = 0; c < 3; c++) size += hi3[c] > lo3[c] ? (hi3[c] - lo3[c]) * (hi3[c] - lo3[c]) : 0;
	size = sqrt(size);
	for (k = 0; k < 2; k++)
	{
		double const lo = k ? s->v0 : s->u0, hi = k ? s->v1 : s->u1, olo = k ? s->u0 : s->v0, ohi = k ? s->u1 : s->v1;
		int closed = size > 0 && s->nlines[k] < GE_LINES;
		for (q = 0; q <= 64 && closed; q++)
		{
			double const t = olo + (ohi - olo) * q / 64;
			qaws_surface_eval_result ra, rb;
			ge_iv da[GE_NETS][3], db[GE_NETS][3];
			double dif = 0, mag = 0, dd = 0;
			ge_iv const at = ge_pt(t), e0 = ge_pt(lo), e1 = ge_pt(hi);
			if (qaws_surface_evaluate(&ra, surf, (qaws_scalar)(k ? t : lo), (qaws_scalar)(k ? lo : t), QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK ||
				qaws_surface_evaluate(&rb, surf, (qaws_scalar)(k ? t : hi), (qaws_scalar)(k ? hi : t), QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK ||
				!ge_eval(s, k ? at : e0, k ? e0 : at, da) || !ge_eval(s, k ? at : e1, k ? e1 : at, db))
			{
				closed = 0;
				break;
			}
			dd = hypot(hypot((double)ra.position.x - (double)rb.position.x, (double)ra.position.y - (double)rb.position.y),
				(double)ra.position.z - (double)rb.position.z);
			for (c = 0; c < 3; c++)
			{
				dif = fmax(dif, fabs(ge_mid(da[1 + k][c]) - ge_mid(db[1 + k][c])));
				mag = fmax(mag, fmax(fabs(ge_mid(da[1 + k][c])), fabs(ge_mid(db[1 + k][c]))));
			}
			/* (the tangents relative to the surface's size at least: at a pole both vanish to rounding) */
			if (dd > tol * size || dif > tol * fmax(mag, size))
				closed = 0;
		}
		if (closed)
		{
			s->per[k] = hi - lo;
			/* (a revolution's circle is smooth across its seam) */
			if (!(s->prof && k == 0))
			{
				s->full[k][s->nlines[k]] = 0;
				s->lines[k][s->nlines[k]++] = lo;
			}
		}
	}
}

/* y'' over the box: (a, Da), Da^k = a^k_u w1 + a^k_v w2 + a^k_w1 a1 + a^k_w2 a2 */
/* y'' over the box: a whole in out[0..1], the derivative along the paths of a's part kept by drop (ge_accel) in
   out[2..3], the range of the part left out in out[4..5] */
static int ge_f2(ge_surf const* s, ge_iv const* y, unsigned int drop, ge_iv* out)
{
	ge_d acc[2];
	ge_iv G[2][3];
	unsigned int k;
	if (ge_accel(s, y, drop, acc, G) != 1)
		return 0;
	for (k = 0; k < 2; k++)
	{
		out[4 + k] = ge_pt(0);
		if (drop & 1) out[4 + k] = ge_sub(out[4 + k], ge_mul(G[k][0], ge_sqr(y[2]))), G[k][0] = ge_pt(0);
		if (drop & 2) out[4 + k] = ge_sub(out[4 + k], ge_mul(G[k][2], ge_sqr(y[3]))), G[k][2] = ge_pt(0);
		out[k] = ge_add(acc[k].v, out[4 + k]);
	}
	for (k = 0; k < 2; k++)
	{
		ge_iv aw1 = ge_neg(ge_scl(ge_add(ge_mul(G[k][0], y[2]), ge_mul(G[k][1], y[3])), 2));
		ge_iv aw2 = ge_neg(ge_scl(ge_add(ge_mul(G[k][1], y[2]), ge_mul(G[k][2], y[3])), 2));
		out[2 + k] = ge_add(ge_add(ge_mul(acc[k].du, y[2]), ge_mul(acc[k].dv, y[3])), ge_add(ge_mul(aw1, out[0]), ge_mul(aw2, out[1])));
	}
	return 1;
}

/* Df over the box: rows u', v', a^1, a^2 against (u, v, w1, w2) (drop: ge_accel) */
static int ge_jac(ge_surf const* s, ge_iv const* y, unsigned int drop, ge_iv* J)
{
	ge_d acc[2];
	ge_iv G[2][3];
	unsigned int k, i;
	if (ge_accel(s, y, drop, acc, G) != 1)
		return 0;
	for (k = 0; k < 2; k++)
	{
		if (drop & 1) G[k][0] = ge_pt(0);
		if (drop & 2) G[k][2] = ge_pt(0);
	}
	for (i = 0; i < 16; i++) J[i] = ge_pt(0);
	J[2] = ge_pt(1); J[7] = ge_pt(1);
	for (k = 0; k < 2; k++)
	{
		ge_iv* row = J + 4 * (2 + k);
		row[0] = acc[k].du;
		row[1] = acc[k].dv;
		row[2] = ge_neg(ge_scl(ge_add(ge_mul(G[k][0], y[2]), ge_mul(G[k][1], y[3])), 2));
		row[3] = ge_neg(ge_scl(ge_add(ge_mul(G[k][1], y[2]), ge_mul(G[k][2], y[3])), 2));
	}
	return 1;
}

/* ------------------------------------------------------------------------ */
/*  Steps                                                                   */
/* ------------------------------------------------------------------------ */

/* the set y^ + A r (A a point matrix, r intervals) as a box */
static void ge_box(double const* yh, double const* A, ge_iv const* r, ge_iv* Y)
{
	unsigned int i, j;
	for (i = 0; i < 4; i++)
	{
		ge_iv x = ge_pt(yh[i]);
		for (j = 0; j < 4; j++)
			x = ge_add(x, ge_mul(ge_pt(A[4 * i + j]), r[j]));
		Y[i] = x;
	}
}

/* Q of the point matrix M (columns by Gram-Schmidt, the widest of M r
   first, as Lohner orders them) */
static void ge_qr(ge_iv const* M, ge_iv const* r, double* Q)
{
	double c[4][4], key[4];
	unsigned int ord[4] = { 0, 1, 2, 3 }, i, j, k;
	for (j = 0; j < 4; j++)
	{
		double n2 = 0;
		for (i = 0; i < 4; i++)
		{
			c[j][i] = ge_mid(M[4 * i + j]);
			n2 += c[j][i] * c[j][i];
		}
		key[j] = sqrt(n2) * ge_w(r[j]);
	}
	for (i = 0; i < 4; i++)
		for (j = i + 1; j < 4; j++)
			if (key[ord[j]] > key[ord[i]]) { unsigned int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
	for (k = 0; k < 4; k++)
	{
		double v[4], n = 0;
		for (i = 0; i < 4; i++) v[i] = c[ord[k]][i];
		for (j = 0; j < k; j++)
		{
			double d = 0;
			for (i = 0; i < 4; i++) d += v[i] * Q[4 * i + j];
			for (i = 0; i < 4; i++) v[i] -= d * Q[4 * i + j];
		}
		for (i = 0; i < 4; i++) n += v[i] * v[i];
		n = sqrt(n);
		if (!(n > 1e-300))
		{
			/* a column lost: the unit vector most apart from those before */
			for (i = 0; i < 4; i++) v[i] = i == k ? 1 : 0;
			n = 1;
		}
		for (i = 0; i < 4; i++) Q[4 * i + k] = v[i] / n;
	}
}

/* an enclosure of Q^-1 from C = Q^T: |Q^-1 - C| <= |C| d / (1 - d), d = |I - C Q|
   (row sums); 0 when d >= 1/2 */
static int ge_inv(double const* Q, ge_iv* Inv)
{
	ge_iv E[16];
	double d = 0, cn = 0, eps;
	unsigned int i, j, k;
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
		{
			ge_iv x = ge_pt(i == j ? 1 : 0);
			for (k = 0; k < 4; k++)
				x = ge_sub(x, ge_mul(ge_pt(Q[4 * k + i]), ge_pt(Q[4 * k + j])));
			E[4 * i + j] = x;
		}
	for (i = 0; i < 4; i++)
	{
		double rs = 0, rc = 0;
		for (j = 0; j < 4; j++)
		{
			rs = ge_up(rs + ge_mag(E[4 * i + j]));
			rc = ge_up(rc + fabs(Q[4 * j + i]));
		}
		if (rs > d) d = rs;
		if (rc > cn) cn = rc;
	}
	if (!(d < 0.5))
		return 0;
	eps = ge_up(ge_up(cn * d) / ge_dn(1 - d));
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
			Inv[4 * i + j] = ge_add(ge_pt(Q[4 * j + i]), ge_mk(-eps, eps));
	return 1;
}

#define GE_STRIDE 19
struct qaws_geodesic_enclosure
{
	double* steps;          /* GE_STRIDE per step: t0, t1, u lo, hi, v lo, hi, u' lo, hi, v' lo, hi; then its pole's tag (0:
	                           none, e + 1: its box in pole e's cap chart) and that box: x, y, x', y' lo, hi each */
	unsigned int n, cap;
	ge_iv end[4];
	double per[2];          /* the surface's periods (0: open): the boxes follow the geodesic across a seam */
};

static int ge_push(qaws_geodesic_enclosure* e, double t0, double t1, ge_iv const* b, ge_iv const* cb, unsigned int tag)
{
	unsigned int k;
	if (e->n == e->cap)
	{
		unsigned int nc = qaws_internal_grow(e->cap, (size_t)e->n + 1, 256);
		double* g = nc ? (double*)qaws_internal_realloc(e->steps, qaws_internal_mul3(sizeof(double), GE_STRIDE, nc)) : NULL;
		if (!g)
			return 0;
		e->steps = g;
		e->cap = nc;
	}
	e->steps[GE_STRIDE * e->n] = t0; e->steps[GE_STRIDE * e->n + 1] = t1;
	e->steps[GE_STRIDE * e->n + 2] = b[0].lo; e->steps[GE_STRIDE * e->n + 3] = b[0].hi;
	e->steps[GE_STRIDE * e->n + 4] = b[1].lo; e->steps[GE_STRIDE * e->n + 5] = b[1].hi;
	e->steps[GE_STRIDE * e->n + 6] = b[2].lo; e->steps[GE_STRIDE * e->n + 7] = b[2].hi;
	e->steps[GE_STRIDE * e->n + 8] = b[3].lo; e->steps[GE_STRIDE * e->n + 9] = b[3].hi;
	e->steps[GE_STRIDE * e->n + 10] = tag;
	for (k = 0; k < 4; k++)
	{
		e->steps[GE_STRIDE * e->n + 11 + 2 * k] = tag ? cb[k].lo : 0;
		e->steps[GE_STRIDE * e->n + 12 + 2 * k] = tag ? cb[k].hi : 0;
	}
	e->n++;
	return 1;
}

/* the a priori box over [0, h] from Y: Y + [0, h] f(B) within B; 0 when
   the iteration does not close (or leaves the domain) */
static int ge_apriori(ge_surf const* s, ge_iv const* Y, double h, ge_iv* B)
{
	ge_iv f[4], H = ge_mk(0, h), C[4];
	unsigned int i, it;
	if (!ge_f(s, Y, 0, f))
		return 0;
	for (i = 0; i < 4; i++)
	{
		ge_iv x = ge_add(Y[i], ge_mul(H, f[i]));
		double r = 0.2 * ge_w(x) + 1e-15 * (1 + ge_mag(x));
		B[i] = ge_mk(ge_dn(x.lo - r), ge_up(x.hi + r));
	}
	for (it = 0; it < 8; it++)
	{
		int inside = 1;
		if (!ge_f(s, B, 0, f))
			return 0;
		for (i = 0; i < 4; i++)
		{
			C[i] = ge_add(Y[i], ge_mul(H, f[i]));
			if (!ge_in(C[i], B[i]))
				inside = 0;
		}
		if (inside)
		{
			memcpy(B, C, sizeof(C));
			return 1;
		}
		for (i = 0; i < 4; i++)
		{
			ge_iv x = ge_hull(B[i], C[i]);
			double r = 0.5 * ge_w(x) + 1e-15 * (1 + ge_mag(x));
			B[i] = ge_mk(ge_dn(x.lo - r), ge_up(x.hi + r));
		}
	}
	return 0;
}

/* a step of length h over the C1 line u_d = c from the box Y (holding y^), its paths within B (across no other line,
   w_d away from 0 there): the end of the path from y^ in z, the step's derivative over Y in D.
   f jumps at the line by g = f_after - f_before (in a alone); a path crossing at tau has the derivative
   V(h, tau) S V(tau, 0), S = I + g e_d^T / w_d (the saltation matrix), V the variational flow on either side, within
   I + [0, h] Df(B) (I + [-eta, eta]), eta = e / (1 - e) >= exp(e) - 1, e = h |Df(B)| (row sums); a path not crossing
   within the step has V(h, 0), held by S = I + [0, 1] g e_d^T / w_d. The step's map is Lipschitz, so the mean value
   form holds with the hull of these. The path from y^ crosses at tau in (c - y^_d) / w_d(B) (clamped to the step),
   so it ends in y^ + h f_after(B+) + tau (f_before(B-) - f_after(B+)), B-, B+ its box on either side */
static int ge_cross(ge_surf const* s, unsigned int d, double c, double h, ge_iv const* Y, ge_iv const* B, double const* yh,
	ge_iv* z, ge_iv* D)
{
	int const up = B[2 + d].lo > 0;
	ge_surf const before = ge_one_side(s, d, c, !up), after = ge_one_side(s, d, c, up);
	ge_iv J[16], V[16], T[16], S[16], P[4], Bq[4], Bb[4], Ba[4], fb[4], fa[4], tau, row, th, end, Hs = ge_mk(0, h);
	double e = 0, eta;
	unsigned int i, j, q;
	int all;
	if (!ge_jac(s, B, 0, J))
		return 0;
	for (i = 0; i < 4; i++)
	{
		row = ge_pt(0);
		for (j = 0; j < 4; j++) row = ge_add(row, ge_pt(ge_mag(J[4 * i + j])));
		row = ge_mul(row, ge_pt(h));
		if (row.hi > e) e = row.hi;
	}
	if (!(e < 0.5))
		return 0;
	eta = ge_up(e / ge_dn(1 - e));
	for (i = 0; i < 16; i++) T[i] = ge_add(ge_pt(i % 5 == 0 ? 1 : 0), ge_mk(-eta, eta));
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
		{
			ge_iv m = ge_pt(0);
			for (q = 0; q < 4; q++) m = ge_add(m, ge_mul(J[4 * i + q], T[4 * q + j]));
			V[4 * i + j] = ge_add(ge_pt(i == j ? 1 : 0), ge_mul(Hs, m));
		}
	/* the jump where the paths cross: B on the line */
	memcpy(Bq, B, sizeof(Bq));
	Bq[d] = ge_pt(c);
	if (!ge_f(&before, Bq, 0, fb) || !ge_f(&after, Bq, 0, fa))
		return 0;
	end = ge_add(Y[d], ge_mul(ge_pt(h), B[2 + d]));
	all = up ? Y[d].hi < c && end.lo > c : Y[d].lo > c && end.hi < c;
	th = all ? ge_pt(1) : ge_mk(0, 1);
	for (i = 0; i < 16; i++) S[i] = ge_pt(i % 5 == 0 ? 1 : 0);
	for (i = 2; i < 4; i++)
	{
		ge_iv g;
		if (!ge_div(ge_sub(fa[i], fb[i]), B[2 + d], &g))
			return 0;
		S[4 * i + d] = ge_add(S[4 * i + d], ge_mul(th, g));
	}
	/* D = V S V */
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
		{
			ge_iv m = ge_pt(0);
			for (q = 0; q < 4; q++) m = ge_add(m, ge_mul(V[4 * i + q], S[4 * q + j]));
			T[4 * i + j] = m;
		}
	for (i = 0; i < 4; i++)
		for (j = 0; j < 4; j++)
		{
			ge_iv m = ge_pt(0);
			for (q = 0; q < 4; q++) m = ge_add(m, ge_mul(T[4 * i + q], V[4 * q + j]));
			D[4 * i + j] = m;
		}
	/* the path from y^: its own box (within B), its crossing, its end */
	for (i = 0; i < 4; i++) P[i] = ge_pt(yh[i]);
	memcpy(Bq, P, sizeof(Bq));
	if (ge_apriori(s, P, h, Bq))
		for (i = 0; i < 4; i++) Bq[i] = ge_meet(Bq[i], B[i]);
	else
		memcpy(Bq, B, sizeof(Bq));
	if (!ge_div(ge_sub(ge_pt(c), P[d]), Bq[2 + d], &tau))
		return 0;
	tau = ge_mk(fmax(0, fmin(h, tau.lo)), fmax(0, fmin(h, tau.hi)));
	memcpy(Bb, Bq, sizeof(Bb));
	memcpy(Ba, Bq, sizeof(Ba));
	{
		/* (the side's part of the box; empty when the path is not there, its share then 0) */
		ge_iv const lo = ge_mk(Bq[d].lo, Bq[d].hi < c ? Bq[d].hi : c), hi = ge_mk(Bq[d].lo > c ? Bq[d].lo : c, Bq[d].hi);
		ge_iv const* bl = up ? &lo : &hi;
		ge_iv const* al = up ? &hi : &lo;
		Bb[d] = bl->lo <= bl->hi ? *bl : ge_pt(c);
		Ba[d] = al->lo <= al->hi ? *al : ge_pt(c);
	}
	if (!ge_f(&before, Bb, 0, fb) || !ge_f(&after, Ba, 0, fa))
		return 0;
	for (i = 0; i < 4; i++)
		z[i] = ge_add(ge_add(P[i], ge_mul(ge_pt(h), fa[i])), ge_mul(tau, ge_sub(fb[i], fa[i])));
	return 1;
}

/* pole e's cap chart (a ge_surf of its own) */
static void ge_cap_chart(ge_surf* c, ge_surf const* s, unsigned int e)
{
	ge_pole const* p = &s->pole[e];
	memset(c, 0, sizeof(*c));
	c->side_lo = -HUGE_VAL; c->side_hi = HUGE_VAL;
	c->cap = p->gen == 2 ? 3 : p->gen ? 2 : 1; c->qa = p->qa; c->qb = p->qb; c->qg = p->qg;
	c->base = s; c->bpole = e;
	if (p->spline)
	{
		memcpy(c->fx, p->X, sizeof(c->fx)); memcpy(c->fy, p->Y, sizeof(c->fy)); memcpy(c->fz, p->Z, sizeof(c->fz));
	}
	else
	{
		memcpy(c->fx, s->fx, sizeof(c->fx)); memcpy(c->fy, s->fy, sizeof(c->fy)); memcpy(c->fz, s->fz, sizeof(c->fz));
	}
	c->u0 = c->v0 = -p->rchart; c->u1 = c->v1 = p->rchart;
	c->diag = 2.8284271247461903 * p->rchart;
}

/* a spline pole's map g(u, v) = ((S - C) . X, (S - C) . Y) over the box (u, v), its Jacobian [[S_u . X, S_v . X],
   [S_u . Y, S_v . Y]], and the speeds' images (S_u w1 + S_v w2) . (X, Y) when w is given; 0 off the domain */
static int ge_cap_g(ge_surf const* s, ge_pole const* p, ge_iv bu, ge_iv bv, ge_iv* g, ge_iv* J, ge_iv const* w, ge_iv* gw)
{
	ge_surf ws = *s;
	ge_iv d[GE_NETS][3];
	unsigned int c, k;
	ws.need0 = 1;
	if (!ge_eval(&ws, bu, bv, d))
		return 0;
	for (k = 0; k < 2; k++)
	{
		double const* ax = k ? p->Y : p->X;
		ge_iv a = ge_pt(0), ju = ge_pt(0), jv = ge_pt(0);
		for (c = 0; c < 3; c++)
		{
			a = ge_add(a, ge_mul(ge_sub(d[0][c], ge_pt(p->P0[c])), ge_pt(ax[c])));
			ju = ge_add(ju, ge_mul(d[1][c], ge_pt(ax[c])));
			jv = ge_add(jv, ge_mul(d[2][c], ge_pt(ax[c])));
		}
		g[k] = a;
		J[2 * k] = ju; J[2 * k + 1] = jv;
		if (w)
			gw[k] = ge_add(ge_mul(ju, w[0]), ge_mul(jv, w[1]));
	}
	return 1;
}

/* the inverse of the interval 2 x 2 matrix J (row major) times x; 0 when its determinant may vanish */
static int ge_solve2(ge_iv const* J, ge_iv const* x, ge_iv* out)
{
	ge_iv const det = ge_sub(ge_mul(J[0], J[3]), ge_mul(J[1], J[2]));
	if (!(det.lo > 0 || det.hi < 0))
		return 0;
	return ge_div(ge_sub(ge_mul(J[3], x[0]), ge_mul(J[1], x[1])), det, &out[0]) &&
		ge_div(ge_sub(ge_mul(J[0], x[1]), ge_mul(J[2], x[0])), det, &out[1]);
}

/* ge_cap_param from the Newton start (u, v) */
static int ge_cap_param_from(ge_surf const* s, ge_pole const* p, ge_iv const* X, double u, double v, double* gu, double* gv, ge_iv* U)
{
	double const P = s->per[0], vr = s->v1 - s->v0, tx = ge_mid(X[0]), ty = ge_mid(X[1]);
	double Cm[4];
	ge_iv g[2], J[4], K[2];
	unsigned int it, k;
	int ok = 0;
	for (it = 0; it < 40; it++)
	{
		double r0, r1, det, du, dv, m;
		if (!ge_cap_g(s, p, ge_pt(u), ge_pt(v), g, J, NULL, NULL))
			break;
		r0 = tx - ge_mid(g[0]); r1 = ty - ge_mid(g[1]);
		det = ge_mid(J[0]) * ge_mid(J[3]) - ge_mid(J[1]) * ge_mid(J[2]);
		if (!(fabs(det) > 0))
			break;
		du = (ge_mid(J[3]) * r0 - ge_mid(J[1]) * r1) / det;
		dv = (ge_mid(J[0]) * r1 - ge_mid(J[2]) * r0) / det;
		m = fmax(fabs(du) / P, fabs(dv) / vr);
		if (m > 0.2) { du *= 0.2 / m; dv *= 0.2 / m; }
		u += du;
		v = fmin(fmax(v + dv, s->v0), s->v1);
		if (fabs(du) + fabs(dv) < 1e-15 * (P + vr))
			break;
	}
	if (ge_cap_g(s, p, ge_pt(u), ge_pt(v), g, J, NULL, NULL))
	{
		double const det = ge_mid(J[0]) * ge_mid(J[3]) - ge_mid(J[1]) * ge_mid(J[2]);
		double rad[2];
		if (fabs(det) > 0)
		{
			/* (each parameter's radius from its row of the inverse, twice the box's image: near the pole u's is the
			   larger by 1 / rho, and the box's terms across, (I - C J(U)) (U - u~), grow as the product of the radii) */
			Cm[0] = ge_mid(J[3]) / det; Cm[1] = -ge_mid(J[1]) / det; Cm[2] = -ge_mid(J[2]) / det; Cm[3] = ge_mid(J[0]) / det;
			for (k = 0; k < 2; k++)
				rad[k] = fabs(Cm[2 * k]) * (ge_w(X[0]) + 2 * fabs(ge_mid(g[0]) - tx)) + fabs(Cm[2 * k + 1]) * (ge_w(X[1]) + 2 * fabs(ge_mid(g[1]) - ty)) +
					1e-13 * (P + vr);
			U[0] = ge_mk(u - rad[0], u + rad[0]); U[1] = ge_mk(v - rad[1], v + rad[1]);
			for (it = 0; it < 12 && !ok; it++)
			{
				/* K = u~ - C (g(u~) - X) + (I - C J(U)) (U - u~) */
				ge_iv gp[2], Jp[4], JU[4], gu2[2];
				if (!ge_cap_g(s, p, ge_pt(u), ge_pt(v), gp, Jp, NULL, NULL) || !ge_cap_g(s, p, U[0], U[1], gu2, JU, NULL, NULL))
					break;
				for (k = 0; k < 2; k++)
				{
					ge_iv const r0 = ge_sub(gp[0], X[0]), r1 = ge_sub(gp[1], X[1]);
					ge_iv const m0 = ge_sub(ge_pt(k == 0 ? 1 : 0), ge_add(ge_mul(ge_pt(Cm[2 * k]), JU[0]), ge_mul(ge_pt(Cm[2 * k + 1]), JU[2])));
					ge_iv const m1 = ge_sub(ge_pt(k == 1 ? 1 : 0), ge_add(ge_mul(ge_pt(Cm[2 * k]), JU[1]), ge_mul(ge_pt(Cm[2 * k + 1]), JU[3])));
					ge_iv x = ge_sub(ge_pt(k ? v : u), ge_add(ge_mul(ge_pt(Cm[2 * k]), r0), ge_mul(ge_pt(Cm[2 * k + 1]), r1)));
					x = ge_add(x, ge_add(ge_mul(m0, ge_sub(U[0], ge_pt(u))), ge_mul(m1, ge_sub(U[1], ge_pt(v)))));
					K[k] = x;
				}
				if (K[0].lo > U[0].lo && K[0].hi < U[0].hi && K[1].lo > U[1].lo && K[1].hi < U[1].hi)
				{
					U[0] = K[0]; U[1] = K[1];
					ok = 1;
				}
				else
					for (k = 0; k < 2; k++)
					{
						ge_iv const h = ge_hull(U[k], K[k]);
						double const c0 = k ? v : u, r2 = 1.5 * fmax(c0 - h.lo, h.hi - c0);
						U[k] = ge_mk(c0 - r2, c0 + r2);
					}
			}
		}
	}
	/* (the parameters within the cap's band: the projection is one to one there only) */
	if (!ok || !(U[1].lo >= fmin(p->vcap, p->vp) && U[1].hi <= fmax(p->vcap, p->vp)))
		return 0;
	*gu = u; *gv = v;
	return 1;
}

/* the parameters U of the box (x, y) = X[0..1] on a spline pole's cap, within its band: Krawczyk on g from the float
   solution at its centre (Newton from (*gu, *gv), which then follow it; failing that, from the u whose point lies the
   most nearly in the centre's direction, the copy nearest *gu: the guess may be across the pole); 0 when it does not
   close there (a box holding the pole has no such box) */
static int ge_cap_param(ge_surf const* s, ge_pole const* p, ge_iv const* X, double* gu, double* gv, ge_iv* U)
{
	double const tx = ge_mid(X[0]), ty = ge_mid(X[1]), P = s->per[0];
	double const vs = fabs(*gv - p->vp) > 1e-3 * fabs(p->vcap - p->vp) ? *gv : 0.5 * (p->vp + p->vcap);
	double best = HUGE_VAL, ub = *gu;
	unsigned int i;
	if (ge_cap_param_from(s, p, X, *gu, *gv, gu, gv, U))
		return 1;
	if (!(X[0].lo > 0 || X[0].hi < 0 || X[1].lo > 0 || X[1].hi < 0))
		return 0;
	for (i = 0; i < 32; i++)
	{
		double const u = s->u0 + (s->u1 - s->u0) * i / 32;
		ge_iv g[2], J[4];
		if (ge_cap_g(s, p, ge_pt(u), ge_pt(vs), g, J, NULL, NULL))
		{
			double const gx = ge_mid(g[0]), gy = ge_mid(g[1]), d = (gx * tx + gy * ty) / (hypot(gx, gy) * hypot(tx, ty) + 1e-300);
			if (-d < best)
				best = -d, ub = u;
		}
	}
	ub += P * floor((*gu - ub) / P + 0.5);
	return ge_cap_param_from(s, p, X, ub, vs, gu, gv, U);
}

/* (x, y, x', y') back to (u, v, u', v') on a spline pole's cap: the parameters of the box's points by ge_cap_param, the
   speeds by the inverse of g's Jacobian over them; a box round the pole, or one Krawczyk does not close for, takes
   every u and v in [vcap, vp], its speeds unbounded (refused, 0, when exact) */
static int ge_from_cap_spline(ge_surf const* s, ge_pole const* p, ge_iv const* X, double* gu, double* gv, int exact, ge_iv* Y)
{
	double const P = s->per[0], big = 1e30;
	ge_iv g[2], J[4], U[2];
	unsigned int k;
	if (ge_cap_param(s, p, X, gu, gv, U) && ge_cap_g(s, p, U[0], U[1], g, J, NULL, NULL) && ge_solve2(J, X + 2, Y + 2))
	{
		Y[0] = U[0]; Y[1] = U[1];
	}
	else
	{
		/* v: the cap's band cut to where the box's rho can be, the rest of it proven farther out (16 x 8 pieces, bisected) */
		double const rmax = ge_sqrt(ge_add(ge_sqr(X[0]), ge_sqr(X[1]))).hi, du = s->u1 - s->u0;
		double far = p->vcap, near = p->vp;
		unsigned int h, i, j;
		if (exact)
			return 0;
		for (h = 0; h < 14; h++)
		{
			double const mid = 0.5 * (far + near);
			int out = 1;
			for (i = 0; i < 16 && out; i++)
				for (j = 0; j < 8 && out; j++)
				{
					ge_iv gg[2], JJ[4];
					double const a0 = p->vcap + (mid - p->vcap) * j / 8, a1 = p->vcap + (mid - p->vcap) * (j + 1) / 8;
					if (!ge_cap_g(s, p, ge_mk(s->u0 + du * i / 16, s->u0 + du * (i + 1) / 16), ge_mk(fmin(a0, a1), fmax(a0, a1)), gg, JJ, NULL, NULL) ||
						!(ge_sqrt(ge_add(ge_sqr(gg[0]), ge_sqr(gg[1]))).lo > rmax))
						out = 0;
				}
			if (out) far = mid;
			else near = mid;
		}
		Y[0] = ge_mk(*gu - 0.5 * P, *gu + 0.5 * P);
		Y[1] = ge_mk(fmin(far, p->vp), fmax(far, p->vp));
		Y[2] = Y[3] = ge_mk(-big, big);
	}
	for (k = 0; k < 4; k++)
	{
		double const gr = 4 * p->off / p->rin;
		Y[k] = ge_mk(ge_dn(Y[k].lo - gr), ge_up(Y[k].hi + gr));
	}
	return 1;
}

/* a value with its derivatives in (u, v) to the second order (w: in v) */
typedef struct ge_h
{
	ge_iv v, u, w, uu, uw, ww;
} ge_h;

static ge_h ge_hadd(ge_h a, ge_h b)
{
	ge_h r;
	r.v = ge_add(a.v, b.v); r.u = ge_add(a.u, b.u); r.w = ge_add(a.w, b.w);
	r.uu = ge_add(a.uu, b.uu); r.uw = ge_add(a.uw, b.uw); r.ww = ge_add(a.ww, b.ww);
	return r;
}

static ge_h ge_hsub(ge_h a, ge_h b)
{
	ge_h r;
	r.v = ge_sub(a.v, b.v); r.u = ge_sub(a.u, b.u); r.w = ge_sub(a.w, b.w);
	r.uu = ge_sub(a.uu, b.uu); r.uw = ge_sub(a.uw, b.uw); r.ww = ge_sub(a.ww, b.ww);
	return r;
}

static ge_h ge_hscl(ge_h a, double k)
{
	ge_h r;
	r.v = ge_scl(a.v, k); r.u = ge_scl(a.u, k); r.w = ge_scl(a.w, k);
	r.uu = ge_scl(a.uu, k); r.uw = ge_scl(a.uw, k); r.ww = ge_scl(a.ww, k);
	return r;
}

static ge_h ge_hmul(ge_h a, ge_h b)
{
	ge_h r;
	r.v = ge_mul(a.v, b.v);
	r.u = ge_add(ge_mul(a.u, b.v), ge_mul(a.v, b.u));
	r.w = ge_add(ge_mul(a.w, b.v), ge_mul(a.v, b.w));
	r.uu = ge_add(ge_add(ge_mul(a.uu, b.v), ge_scl(ge_mul(a.u, b.u), 2)), ge_mul(a.v, b.uu));
	r.uw = ge_add(ge_add(ge_mul(a.uw, b.v), ge_mul(a.u, b.w)), ge_add(ge_mul(a.w, b.u), ge_mul(a.v, b.uw)));
	r.ww = ge_add(ge_add(ge_mul(a.ww, b.v), ge_scl(ge_mul(a.w, b.w), 2)), ge_mul(a.v, b.ww));
	return r;
}

/* a / b, from a = q b differentiated; 0 when b may vanish */
static int ge_hdiv(ge_h a, ge_h b, ge_h* q)
{
	ge_h r;
	if (!ge_div(a.v, b.v, &r.v) || !ge_div(ge_sub(a.u, ge_mul(r.v, b.u)), b.v, &r.u) || !ge_div(ge_sub(a.w, ge_mul(r.v, b.w)), b.v, &r.w) ||
		!ge_div(ge_sub(ge_sub(a.uu, ge_scl(ge_mul(r.u, b.u), 2)), ge_mul(r.v, b.uu)), b.v, &r.uu) ||
		!ge_div(ge_sub(ge_sub(a.uw, ge_add(ge_mul(r.u, b.w), ge_mul(r.w, b.u))), ge_mul(r.v, b.uw)), b.v, &r.uw) ||
		!ge_div(ge_sub(ge_sub(a.ww, ge_scl(ge_mul(r.w, b.w), 2)), ge_mul(r.v, b.ww)), b.v, &r.ww))
		return 0;
	*q = r;
	return 1;
}

/* component c's derivative (a, b) from the nets' derivatives d, with its own to the second order (a + b <= 1) */
static ge_h ge_hnet(ge_iv (*d)[3], unsigned int c, unsigned int a, unsigned int b)
{
	ge_h r;
	r.v = d[ge_net_index(a, b)][c]; r.u = d[ge_net_index(a + 1, b)][c]; r.w = d[ge_net_index(a, b + 1)][c];
	r.uu = d[ge_net_index(a + 2, b)][c]; r.uw = d[ge_net_index(a + 1, b + 1)][c]; r.ww = d[ge_net_index(a, b + 2)][c];
	return r;
}

/* a general pole's graph F over the parameters' box (U, V) of its band (p->dv: x = nu a, y = nu b, z = nu e, nu =
   dirn (v - vp)): F[1..9] its derivatives in ge_net_index order (F[0] unset). The chart's derivatives of a function G
   of (u, v): x_u = nu a_u, x_v = At = dirn a + nu a_v (y alike, Bt), Jacobian nu Jt, Jt = a_u Bt - b_u At, so with
   Q = G_u / nu: G_x = (Q Bt - G_v b_u) / Jt, G_y = (G_v a_u - Q At) / Jt, no nu left over. F_x, F_y from G = z (Q = e_u),
   to the second order in (u, v); the second derivatives from G = F_x, F_y, their Q the quotient (to the first order)
   off the pole, and on a box reaching it dirn G_uv over the box (the mean value form, from the pole: G is 0 all along
   it, e being 0 there); the third from those, Q the quotient, off the pole only (*full then; else F[6..9] zero) */
static int ge_gcap_piece(ge_pole const* p, double dirn, ge_iv U, ge_iv V, ge_iv* F, int* full)
{
	ge_iv dd[GE_NETS][3];
	ge_iv const n = ge_meet(ge_scl(ge_sub(V, ge_pt(p->vp)), dirn), ge_mk(0, HUGE_VAL));
	ge_h A, Au, Av, Bb, Bu, Bv, Eb, Eu, Ev, nu, At, Bt, Et, Jt, G[2], H[3];
	unsigned int k;
	if (!ge_eval(p->dv, U, V, dd))
		return 0;
	A = ge_hnet(dd, 0, 0, 0); Au = ge_hnet(dd, 0, 1, 0); Av = ge_hnet(dd, 0, 0, 1);
	Bb = ge_hnet(dd, 1, 0, 0); Bu = ge_hnet(dd, 1, 1, 0); Bv = ge_hnet(dd, 1, 0, 1);
	Eb = ge_hnet(dd, 2, 0, 0); Eu = ge_hnet(dd, 2, 1, 0); Ev = ge_hnet(dd, 2, 0, 1);
	memset(&nu, 0, sizeof(nu));
	nu.v = n; nu.w = ge_pt(dirn);
	At = ge_hadd(ge_hscl(A, dirn), ge_hmul(nu, Av));
	Bt = ge_hadd(ge_hscl(Bb, dirn), ge_hmul(nu, Bv));
	Et = ge_hadd(ge_hscl(Eb, dirn), ge_hmul(nu, Ev));
	Jt = ge_hsub(ge_hmul(Au, Bt), ge_hmul(Bu, At));
	if (!ge_hdiv(ge_hsub(ge_hmul(Eu, Bt), ge_hmul(Et, Bu)), Jt, &G[0]) || !ge_hdiv(ge_hsub(ge_hmul(Et, Au), ge_hmul(Eu, At)), Jt, &G[1]))
		return 0;
	F[1] = G[0].v; F[2] = G[1].v;
	*full = n.lo > 0;
	for (k = 0; k < 2; k++)
	{
		ge_h Q, Gv, X1, Y1;
		memset(&Q, 0, sizeof(Q));
		memset(&Gv, 0, sizeof(Gv));
		if (!*full)
			Q.v = ge_scl(G[k].uw, dirn);
		else if (!ge_div(G[k].u, n, &Q.v) || !ge_div(G[k].uu, n, &Q.u) || !ge_div(ge_sub(G[k].uw, ge_scl(Q.v, dirn)), n, &Q.w))
			return 0;
		Gv.v = G[k].w; Gv.u = G[k].uw; Gv.w = G[k].ww;
		if (!ge_hdiv(ge_hsub(ge_hmul(Q, Bt), ge_hmul(Gv, Bu)), Jt, &X1) || !ge_hdiv(ge_hsub(ge_hmul(Gv, Au), ge_hmul(Q, At)), Jt, &Y1))
			return 0;
		if (k == 0)
			H[0] = X1, H[1] = Y1;
		else
			H[1].v = ge_meet(H[1].v, X1.v), H[2] = Y1;
	}
	F[3] = H[0].v; F[4] = H[1].v; F[5] = H[2].v;
	for (k = 6; k < GE_NETS; k++) F[k] = ge_pt(0);
	for (k = 0; k < 3 && *full; k++)
	{
		ge_iv q, dx, dy;
		if (!ge_div(H[k].u, n, &q) || !ge_div(ge_sub(ge_mul(q, Bt.v), ge_mul(H[k].w, Bu.v)), Jt.v, &dx) ||
			!ge_div(ge_sub(ge_mul(H[k].w, Au.v), ge_mul(q, At.v)), Jt.v, &dy))
			return 0;
		F[6 + k] = k ? ge_meet(F[6 + k], dx) : dx;
		F[7 + k] = dy;
	}
	return 1;
}

/* a general pole's cap chart over the box (x, y): S = O + x X + y Y + F Z, F the surface's graph over the tangent plane
   (ge_gcap_piece). The box's parameters by ge_cap_param; else (round the pole, or not closing) every u, in 32 pieces
   (J~ keeps its sign over each), and nu up to rho / mr. 2 when they reach the pole or a C1 line in u (the third
   derivatives unknown, zero); 0 off the chart's disc */
static int ge_eval_gcap(ge_surf const* s, ge_iv x, ge_iv y, ge_iv (*d)[3])
{
	ge_surf const* b = s->base;
	ge_pole const* p = &b->pole[s->bpole];
	double const dirn = s->bpole ? -1 : 1;
	ge_iv X[2], U[2], F[GE_NETS], Fk[GE_NETS];
	unsigned int k, c, i;
	int full = 1, fk;
	if (x.lo < s->u0 || x.hi > s->u1 || y.lo < s->v0 || y.hi > s->v1 || !(ge_add(ge_sqr(x), ge_sqr(y)).hi < s->u1 * s->u1))
		return 0;
	X[0] = x; X[1] = y;
	if (ge_cap_param(b, p, X, &s->guess[0], &s->guess[1], U))
	{
		if (!ge_gcap_piece(p, dirn, U[0], U[1], F, &full))
			return 0;
		/* (across a C1 line in u F's second derivatives jump, their hull over both sides then bounding them but no
		   third derivative: as at the pole; a copy within a few roundings of the box taken as reached).
		   shortcut: the steps across such a line are first order with f hulled over both sides, so a meridian over
		   a quadratic dome's pole ends near 3e-3 wide from widths 1e-5 and less; to split f's jump off as ge_accel's
		   drop does for lines in (u, v) if such widths matter */
		for (i = 0; i < b->nlines[0] && full; i++)
		{
			double const P = b->per[0], L0 = b->lines[0][i], tl = 8 * 2.220446049250313e-16 * (fabs(L0) + P + 1);
			double Lc = P > 0 ? L0 + P * floor((U[0].lo - L0) / P) : L0;
			unsigned int guard = 0;
			if (L0 == b->u0 && !p->jseam)
				continue;
			for (; Lc < U[0].hi + tl && guard++ < 64; Lc += P)
			{
				if (Lc > U[0].lo - tl)
					full = 0;
				if (!(P > 0))
					break;
			}
		}
	}
	else
	{
		double const du = b->u1 - b->u0;
		ge_iv V;
		if (!ge_div(ge_sqrt(ge_add(ge_sqr(x), ge_sqr(y))), ge_pt(p->mr), &V))
			return 0;
		V.hi = fmin(V.hi, fabs(p->vcap - p->vp));
		V = dirn > 0 ? ge_mk(p->vp, ge_up(p->vp + V.hi)) : ge_mk(ge_dn(p->vp - V.hi), p->vp);
		for (i = 0; i < 32; i++)
		{
			if (!ge_gcap_piece(p, dirn, ge_mk(b->u0 + du * i / 32, b->u0 + du * (i + 1) / 32), V, Fk, &fk))
				return 0;
			for (k = 1; k < GE_NETS; k++) F[k] = i ? ge_hull(F[k], Fk[k]) : Fk[k];
			full = full && fk;
		}
	}
	for (k = 1; k < GE_NETS; k++)
		for (c = 0; c < 3; c++)
		{
			d[k][c] = ge_mul(F[k], ge_pt(s->fz[c]));
			if (k == 1) d[k][c] = ge_add(d[k][c], ge_pt(s->fx[c]));
			if (k == 2) d[k][c] = ge_add(d[k][c], ge_pt(s->fy[c]));
		}
	return full ? 1 : 2;
}

/* the profile parameters tp + dirn tau of tau >= 0, on the pole's side (its bound at tp not rounded past it) */
static ge_iv ge_rcap_t(ge_pole const* p, double dirn, ge_iv tau)
{
	ge_iv const t = dirn > 0 ? ge_add(ge_pt(p->tp), tau) : ge_sub(ge_pt(p->tp), tau);
	return ge_meet(t, dirn > 0 ? ge_mk(p->tp, HUGE_VAL) : ge_mk(-HUGE_VAL, p->tp));
}

/* a revolution's general pole over tau: rho = tau alpha and rho_v = (dirn alpha + tau alpha_t) ts */
static int ge_rcap_rv(ge_pole const* p, double dirn, ge_iv tau, double ts, ge_iv* rho, ge_iv* rv)
{
	ge_iv dd[GE_NETS][3];
	if (!ge_eval(p->dv, ge_rcap_t(p, dirn, tau), ge_pt(0), dd))
		return 0;
	*rho = ge_mul(tau, dd[0][0]);
	*rv = ge_scl(ge_add(ge_scl(dd[0][0], dirn), ge_mul(tau, dd[1][0])), ts);
	return 1;
}

/* a revolution's general pole over the profile's box T (its tau there): f', f'', f''' of f(rho) = h - hp, by the
   chain rule from rho = tau alpha, F = tau beta in t (rho_t = dirn alpha + tau alpha_t, rho_tt = 2 dirn alpha_t + tau
   alpha_tt, ...): f' = F_t / rho_t, f'' = (F_tt rho_t - F_t rho_tt) / rho_t^3, f''' = ((F_ttt rho_t - F_t rho_ttt)
   rho_t - 3 rho_tt (F_tt rho_t - F_t rho_tt)) / rho_t^5 */
static int ge_rcap_f(ge_pole const* p, double dirn, ge_iv tau, ge_iv* f)
{
	ge_iv const tb = ge_rcap_t(p, dirn, tau);
	ge_iv dd[GE_NETS][3], r[4], q[4], a, b;
	unsigned int c;
	if (!ge_eval(p->dv, tb, ge_pt(0), dd))
		return 0;
	for (c = 0; c < 2; c++)
	{
		ge_iv* o = c ? q : r;
		o[1] = ge_add(ge_scl(dd[0][c], dirn), ge_mul(tau, dd[1][c]));
		o[2] = ge_add(ge_scl(dd[1][c], 2 * dirn), ge_mul(tau, dd[3][c]));
		o[3] = ge_add(ge_scl(dd[3][c], 3 * dirn), ge_mul(tau, dd[6][c]));
	}
	a = ge_sub(ge_mul(q[2], r[1]), ge_mul(q[1], r[2]));
	b = ge_sub(ge_mul(ge_sub(ge_mul(q[3], r[1]), ge_mul(q[1], r[3])), r[1]), ge_scl(ge_mul(r[2], a), 3));
	return ge_div(q[1], r[1], &f[0]) && ge_div(a, ge_powp(r[1], 3), &f[1]) && ge_div(b, ge_powp(r[1], 5), &f[2]);
}

/* a revolution's general pole's cap chart over the box (x, y): F = f(rho), rho = |(x, y)|, c, s = (x, y) / rho. With
   g = f' / rho and d = f'' - g: F_x = g x, F_xx = g + c^2 d, F_xy = c s d, F_xxx = c^3 f''' + 3 c s^2 D,
   F_xxy = c^2 s f''' + s (1 - 3 c^2) D (alike in y), D = d / rho. f' vanishing at the pole, g = int_0^1 f''(s rho) ds
   and D = int_0^1 (1 - s) f'''(xi_s) ds (xi_s in [s rho, rho]): within f''([0, rho]) and f'''([0, rho]) / 2, met off
   the pole with the quotients; c, s within [-1, 1] round it. Bounded to the third order at the pole too (F is C2
   there, its third derivatives bounded, depending on the way in when f''' does not vanish) */
static int ge_eval_rcap(ge_surf const* s, ge_iv x, ge_iv y, ge_iv (*d)[3])
{
	ge_surf const* b = s->base;
	ge_pole const* p = &b->pole[s->bpole];
	double const dirn = s->bpole ? -1 : 1, tb = fabs(p->vcap - p->vp) * b->ts;
	ge_iv const rho = ge_sqrt(ge_add(ge_sqr(x), ge_sqr(y))), one = ge_mk(-1, 1);
	ge_iv T, f[3], f0[3], g, D, dd, c = one, sn = one, c2, s2, F[GE_NETS];
	unsigned int k, i;
	if (x.lo < s->u0 || x.hi > s->u1 || y.lo < s->v0 || y.hi > s->v1 || !(rho.hi < s->u1))
		return 0;
	if (!ge_rcap_tau(p, dirn, tb, rho, &T) || !ge_rcap_f(p, dirn, T, f) || !ge_rcap_f(p, dirn, ge_mk(0, T.hi), f0))
		return 0;
	g = f0[1];
	D = ge_scl(f0[2], 0.5);
	if (rho.lo > 0)
	{
		ge_iv t;
		if (ge_div(f[0], rho, &t)) g = ge_meet(g, t);
		if (ge_div(ge_sub(f[1], g), rho, &t)) D = ge_meet(D, t);
		if (ge_div(x, rho, &t)) c = ge_meet(t, one);
		if (ge_div(y, rho, &t)) sn = ge_meet(t, one);
	}
	dd = ge_meet(ge_sub(f[1], g), ge_mul(rho, D));
	c2 = ge_meet(ge_meet(ge_sqr(c), ge_sub(ge_pt(1), ge_sqr(sn))), ge_mk(0, 1));
	s2 = ge_meet(ge_meet(ge_sqr(sn), ge_sub(ge_pt(1), ge_sqr(c))), ge_mk(0, 1));
	F[1] = ge_mul(g, x);
	F[2] = ge_mul(g, y);
	F[3] = ge_add(g, ge_mul(c2, dd));
	F[4] = ge_mul(ge_mul(c, sn), dd);
	F[5] = ge_add(g, ge_mul(s2, dd));
	F[6] = ge_add(ge_mul(ge_mul(c, c2), f[2]), ge_scl(ge_mul(ge_mul(c, s2), D), 3));
	F[7] = ge_add(ge_mul(ge_mul(c2, sn), f[2]), ge_mul(ge_mul(sn, ge_sub(ge_pt(1), ge_scl(c2, 3))), D));
	F[8] = ge_add(ge_mul(ge_mul(c, s2), f[2]), ge_mul(ge_mul(c, ge_sub(ge_pt(1), ge_scl(s2, 3))), D));
	F[9] = ge_add(ge_mul(ge_mul(sn, s2), f[2]), ge_scl(ge_mul(ge_mul(sn, c2), D), 3));
	for (k = 1; k < GE_NETS; k++)
		for (i = 0; i < 3; i++)
		{
			d[k][i] = ge_mul(F[k], ge_pt(s->fz[i]));
			if (k == 1) d[k][i] = ge_add(d[k][i], ge_pt(s->fx[i]));
			if (k == 2) d[k][i] = ge_add(d[k][i], ge_pt(s->fy[i]));
		}
	return 1;
}

/* the state (u, v, u', v') over to pole e's cap chart (x, y, x', y'): tau = dirn (v - vp) ts, rho = R sin(kr tau),
   theta = angle u, (x, y) = rho (cos theta, sin theta), with rho' = R kr cos(kr tau) dirn ts v' and theta' = angle u'
   (of a spline profile, rho = tau alpha, rho' = (dirn alpha + tau alpha_t) ts v'); grown by the end's distance from
   the axis (the cap is the sphere's) */
static int ge_to_cap(ge_surf const* s, unsigned int e, ge_iv const* Y, ge_iv* X)
{
	ge_pole const* p = &s->pole[e];
	double const dirn = e ? -1 : 1;
	ge_iv tau = ge_mul(ge_sub(Y[1], ge_pt(p->vp)), ge_pt(dirn * s->ts)), cf, sf, ct, st, rho, rv, rd, td;
	unsigned int k;
	if (p->spline)
	{
		/* (x, y) = g(u, v), (x', y') = its Jacobian times (u', v') */
		ge_iv J[4];
		if (!ge_cap_g(s, p, Y[0], Y[1], X, J, Y + 2, X + 2))
			return 0;
		for (k = 0; k < 4; k++)
		{
			double const g = k < 2 ? p->off : 4 * p->off / p->rin;
			X[k] = ge_mk(ge_dn(X[k].lo - g), ge_up(X[k].hi + g));
		}
		return 1;
	}
	if (tau.lo < 0) tau.lo = 0;
	if (p->gen == 2)
	{
		/* (a spline profile's: rho = tau alpha, rho_v = (dirn alpha + tau alpha_t) ts) */
		if (!ge_rcap_rv(p, dirn, tau, s->ts, &rho, &rv))
			return 0;
	}
	else
	{
		ge_cossin(ge_mul(tau, ge_pt(p->kr)), &cf, &sf);
		rho = ge_mul(ge_pt(p->R), sf);
		rv = ge_mul(ge_mul(ge_mul(ge_pt(p->R), ge_pt(p->kr)), ge_pt(dirn * s->ts)), cf);
	}
	ge_cossin(ge_mul(Y[0], ge_pt(s->ang)), &ct, &st);
	rd = ge_mul(rv, Y[3]);
	td = ge_mul(ge_mul(rho, ge_pt(s->ang)), Y[2]);
	X[0] = ge_mul(rho, ct);
	X[1] = ge_mul(rho, st);
	X[2] = ge_sub(ge_mul(rd, ct), ge_mul(td, st));
	X[3] = ge_add(ge_mul(rd, st), ge_mul(td, ct));
	for (k = 0; k < 4; k++)
	{
		double const g = k < 2 ? p->off : 4 * p->off / p->rin;
		X[k] = ge_mk(ge_dn(X[k].lo - g), ge_up(X[k].hi + g));
	}
	return 1;
}

/* back from pole e's cap chart: the state or a step's box (x, y, x', y') as (u, v, u', v'): rho = |(x, y)|, theta its
   angle (u the copy nearest *ulift, which then follows it), tau = asin(rho / R) / kr (of a spline profile by
   ge_rcap_tau), v = vp + dirn tau / ts,
   v' = (x x' + y y') / (rho rho_v), u' = (x y' - y x') / (angle rho^2). A box round the pole takes every u, u' unbounded
   and v' within |(x', y')| / rho_v; refused (0) then when exact */
static int ge_from_cap(ge_surf const* s, unsigned int e, ge_iv const* X, double* ulift, double* vg, int exact, ge_iv* Y)
{
	ge_pole const* p = &s->pole[e];
	if (p->spline)
		return ge_from_cap_spline(s, p, X, ulift, vg, exact, Y);
	double const dirn = e ? -1 : 1, P = s->per[0], big = 1e30;
	ge_iv const q = ge_add(ge_sqr(X[0]), ge_sqr(X[1])), rho = ge_sqrt(q);
	ge_iv th = ge_pt(0), ra, tau, cf, sf, rv, sp;
	unsigned int k;
	int const round = !(rho.lo > 0) || !ge_atan2(X[1], X[0], &th);
	(void)vg;
	if (round && exact)
		return 0;
	if (!round)
	{
		ge_iv u;
		double sh;
		ge_div(th, ge_pt(s->ang), &u);
		sh = P * floor((*ulift - ge_mid(u)) / P + 0.5);
		Y[0] = sh != 0 ? ge_mk(ge_dn(u.lo + sh), ge_up(u.hi + sh)) : u;
		*ulift = ge_mid(Y[0]);
	}
	else
		Y[0] = ge_mk(*ulift - 0.5 * P, *ulift + 0.5 * P);
	if (p->gen == 2)
	{
		/* (a spline profile's: tau from rho by ge_rcap_tau) */
		ge_iv r2;
		if (!ge_rcap_tau(p, dirn, fabs(p->vcap - p->vp) * s->ts, rho, &tau) || !ge_rcap_rv(p, dirn, tau, s->ts, &r2, &rv))
			return 0;
	}
	else
	{
		if (!ge_div(rho, ge_pt(p->R), &ra) || !ge_div(ge_asin(ra), ge_pt(p->kr), &tau))
			return 0;
		if (tau.lo < 0) tau.lo = 0;
		ge_cossin(ge_mul(tau, ge_pt(p->kr)), &cf, &sf);
		rv = ge_mul(ge_mul(ge_mul(ge_pt(p->R), ge_pt(p->kr)), ge_pt(dirn * s->ts)), cf);
	}
	Y[1] = ge_add(ge_pt(p->vp), ge_mul(tau, ge_pt(dirn / s->ts)));
	sp = ge_sqrt(ge_add(ge_sqr(X[2]), ge_sqr(X[3])));
	if (!round)
	{
		if (!ge_div(ge_add(ge_mul(X[0], X[2]), ge_mul(X[1], X[3])), ge_mul(rho, rv), &Y[3]))
			return 0;
	}
	else
	{
		ge_iv b;
		if (!ge_div(sp, ge_mk(fmin(fabs(rv.lo), fabs(rv.hi)), fmax(fabs(rv.lo), fabs(rv.hi))), &b))
			return 0;
		Y[3] = ge_mk(-b.hi, b.hi);
	}
	if (!(q.lo > 0) || !ge_div(ge_sub(ge_mul(X[0], X[3]), ge_mul(X[1], X[2])), ge_mul(ge_pt(s->ang), q), &Y[2]))
	{
		if (exact)
			return 0;
		Y[2] = ge_mk(-big, big);
	}
	for (k = 1; k < 4; k++)
	{
		double const g = k == 1 ? p->off / ((p->gen == 2 ? p->rt : p->R * p->kr) * s->ts) : 4 * p->off / p->rin;
		Y[k] = ge_mk(ge_dn(Y[k].lo - g), ge_up(Y[k].hi + g));
	}
	return 1;
}

/* the qaws_scalar on the outer side of x */
static double ge_out(double x, int down)
{
	qaws_scalar f = (qaws_scalar)x;
#if QAWS_SCALAR_IS_FLOAT
	if (down && (double)f > x) f = nextafterf(f, -HUGE_VALF);
	if (!down && (double)f < x) f = nextafterf(f, HUGE_VALF);
#else
	(void)down;
#endif
	return (double)f;
}

/* the enclosure, its steps polling pg: done d0 + span t / length */
static qaws_status ge_enclose(qaws_geodesic_enclosure** out_enclosure, qaws_surface const* surface, qaws_scalar width, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_pg* pg, unsigned long long d0, double span)
{
	ge_surf s;
	qaws_geodesic_enclosure* e;
	ge_iv Y[4], d[GE_NETS][3], E, F, G, n2, nrm;
	double L = (double)length, t = 0, h, target, rate;
	qaws_status st;
	unsigned int k;
	if (!surface || !out_enclosure || !(length >= 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_enclosure = NULL;
	if ((st = ge_surf_init(&s, surface)) != QAWS_STATUS_OK)
	{
		ge_surf_free(&s);
		return st;
	}
	e = (qaws_geodesic_enclosure*)qaws_internal_zalloc(1, sizeof(*e));
	if (!e)
	{
		ge_surf_free(&s);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* the start: the point, the direction at unit speed in the metric */
	Y[0] = ge_pt((double)p.x); Y[1] = ge_pt((double)p.y);
	if (!ge_eval(&s, Y[0], Y[1], d))
	{
		st = QAWS_STATUS_OUT_OF_RANGE;
		goto done;
	}
	E = ge_add(ge_add(ge_mul(d[1][0], d[1][0]), ge_mul(d[1][1], d[1][1])), ge_mul(d[1][2], d[1][2]));
	F = ge_add(ge_add(ge_mul(d[1][0], d[2][0]), ge_mul(d[1][1], d[2][1])), ge_mul(d[1][2], d[2][2]));
	G = ge_add(ge_add(ge_mul(d[2][0], d[2][0]), ge_mul(d[2][1], d[2][1])), ge_mul(d[2][2], d[2][2]));
	{
		ge_iv dx = ge_pt((double)direction.x), dy = ge_pt((double)direction.y);
		n2 = ge_add(ge_add(ge_mul(E, ge_mul(dx, dx)), ge_scl(ge_mul(F, ge_mul(dx, dy)), 2)), ge_mul(G, ge_mul(dy, dy)));
		if (!(n2.lo > 0))
		{
			st = QAWS_STATUS_INVALID_ARGUMENT;
			goto done;
		}
		nrm = ge_mk(ge_dn(sqrt(n2.lo)), ge_up(sqrt(n2.hi)));
		ge_div(dx, nrm, &Y[2]);
		ge_div(dy, nrm, &Y[3]);
	}
	target = (width > 0 ? (double)width : 1e-6) * s.diag;
	rate = L > 0 ? target / L : target;
	h = L > 0 ? (L < 0.01 * s.diag ? L : 0.01 * s.diag) : 0;
	/* the set as y^ + A r (Lohner): A orthonormal, turned with the flow, so
	   the boxes do not wrap the sliver the set becomes; met with the box Yk
	   the step's map puts it in (each holds the geodesics, and y^ lies in
	   both, so the mean value form over their meet still holds) */
	{
		double yh[4], A[16], ulift = 0, vguess = 0, cg[2] = { 0, 0 };
		ge_iv r[4], Yk[4];
		ge_surf capc[2];
		ge_surf const* cs = &s;
		unsigned int cp = 0;
		int chart = 0;
		for (k = 0; k < 2; k++)
			if (s.pole[k].on)
			{
				ge_cap_chart(&capc[k], &s, k);
				capc[k].guess = cg;
			}
		memcpy(Yk, Y, sizeof(Yk));
		for (k = 0; k < 4; k++)
		{
			yh[k] = ge_mid(Y[k]);
			r[k] = ge_sub(Y[k], ge_pt(yh[k]));
		}
		for (k = 0; k < 16; k++) A[k] = k % 5 == 0 ? 1 : 0;
		while (t < L)
		{
			ge_iv B[4], f2[6], J[16], D[16], M[16], Inv[16], P[16], z[4], R[4], Tp[4], yp[4], HH, H2, rn[4];
			double Q[16], yn[4], rem = 0, fac = 1, cline = 0, hkeep = 0;
			unsigned int i, j, q, dl = 0, nl, mask = 0;
			int ok, edge, brink, picard = 0, along = 0, fo = 0;
			if (QAWS_PG_STEP(pg, d0 + (unsigned long long)(span * t / L)))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			if (h > L - t) h = L - t;
			ge_box(yh, A, r, Y);
			for (k = 0; k < 4; k++) Y[k] = ge_meet(Y[k], Yk[k]);
			/* near a pole of a revolution: over to its cap's chart, back past rout (the set re-wrapped in a box each time) */
			if (s.pole[0].on || s.pole[1].on)
			{
				ge_iv X[4];
				int sw = 0;
				if (!chart)
				{
					for (cp = 0; cp < 2 && !sw; cp += sw ? 0 : 1)
						if (s.pole[cp].on && ge_mul(ge_sub(Y[1], ge_pt(s.pole[cp].vp)), ge_pt(cp ? -1 : 1)).hi < s.pole[cp].vin)
						{
							/* (taken only when it would not come straight back out) */
							ulift = ge_mid(Y[0]);
							vguess = ge_mid(Y[1]);
							if (ge_to_cap(&s, cp, Y, X) && !(ge_sqrt(ge_add(ge_sqr(X[0]), ge_sqr(X[1]))).lo > s.pole[cp].rout))
							{
								cs = &capc[cp];
								chart = sw = 1;
								cg[0] = ulift; cg[1] = vguess;
							}
						}
				}
				else if (ge_sqrt(ge_add(ge_sqr(Y[0]), ge_sqr(Y[1]))).lo > s.pole[cp].rout)
				{
					double ul = ulift, vl = vguess;
					if (ge_from_cap(&s, cp, Y, &ul, &vl, 1, X) && !(ge_mul(ge_sub(X[1], ge_pt(s.pole[cp].vp)), ge_pt(cp ? -1 : 1)).hi < s.pole[cp].vin))
					{
						ulift = ul; vguess = vl;
						cs = &s;
						chart = 0;
						sw = 1;
					}
				}
				if (sw)
				{
					memcpy(Yk, X, sizeof(Yk));
					for (k = 0; k < 4; k++)
					{
						yh[k] = ge_mid(X[k]);
						r[k] = ge_sub(X[k], ge_pt(yh[k]));
					}
					for (k = 0; k < 16; k++) A[k] = k % 5 == 0 ? 1 : 0;
					continue;
				}
			}
			/* (by a cone's apex the metric degenerates: a geodesic into it does not go on, and the steps shrink with
			   the distance, without end. Refused within 1e-4 of the range in v, or within 1e-2 once a step is under
			   1e-3 of the distance (a path winding round it).
			   shortcut: an apex has no chart, so paths passing it that close are given up; to unroll a cone of
			   revolution, flat about its apex, if they are wanted) */
			if (!chart)
			{
				double const rg = s.v1 - s.v0, dv = s.apex[0] ? Y[1].lo - s.v0 : s.apex[1] ? s.v1 - Y[1].hi : HUGE_VAL;
				double const dw = s.apex[0] && s.apex[1] ? fmin(dv, s.v1 - Y[1].hi) : dv;
				if (dw < 1e-4 * rg || (dw < 1e-2 * rg && h < 1e-3 * dw))
				{
					st = QAWS_STATUS_NUMERICAL_FAILURE;
					break;
				}
			}
			/* (at the domain's edge: the geodesic leaves it; within twice the set's width of it a step that cannot be
			   validated leaves it too, the a priori box's margin reaching past the edge) */
			edge = (cs->per[0] <= 0 && (Y[0].lo - cs->u0 < 1e-7 * cs->diag || cs->u1 - Y[0].hi < 1e-7 * cs->diag)) ||
				(cs->per[1] <= 0 && (Y[1].lo - cs->v0 < 1e-7 * cs->diag || cs->v1 - Y[1].hi < 1e-7 * cs->diag));
			{
				double const mu = 1e-7 * cs->diag + 2 * ge_w(Y[0]), mv = 1e-7 * cs->diag + 2 * ge_w(Y[1]);
				brink = (cs->per[0] <= 0 && (Y[0].lo - cs->u0 < mu || cs->u1 - Y[0].hi < mu)) || (cs->per[1] <= 0 && (Y[1].lo - cs->v0 < mv || cs->v1 - Y[1].hi < mv));
			}
			if (!(h > 1e-14 * (L + cs->diag)))
			{
				st = brink ? QAWS_STATUS_OUT_OF_RANGE : QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			for (k = 0; k < 4; k++) yp[k] = ge_pt(yh[k]);
			memcpy(B, Y, sizeof(B));
			ok = ge_apriori(cs, Y, h, B) && ge_f2(cs, B, 0, f2) && ge_jac(cs, Y, 0, J) && ge_f(cs, yp, 0, Tp);
			if (cs->cap == 2)
			{
				/* a general pole's chart: the Taylor forms want the third derivatives, unknown at the pole
				   (ge_eval_gcap), and near it the steps they allow shrink (F's third derivatives grow there as 1 / rho
				   on a pole only G1, its second's limits depending on the way in, and their enclosures through the
				   polar parameters more). So a step of twice the set's width by y(t + h) in y + h f(B) (f bounded
				   there, as F's second derivatives are) when the Taylor step is shorter or fails: its growth, h |Df| (w
				   + h), then near the Taylor steps' own; the next Taylor step tried twice as long (halved when it
				   failed, to 1e-3 of this step at least: across a C1 line's image every Taylor step fails, and one
				   running along it would otherwise halve it to nothing) */
				ge_iv const sp = ge_sqrt(ge_add(ge_sqr(Y[2]), ge_sqr(Y[3])));
				double const hp = sp.lo > 0 ? fmin(2 * (fmax(ge_w(Y[0]), ge_w(Y[1])) + 1e-12 * cs->diag) / sp.lo, L - t) : 0;
				ge_iv Bp[4], Tq[4];
				memcpy(Bp, Y, sizeof(Bp));
				if ((!ok || h < hp) && hp > 0 && ge_apriori(cs, Y, hp, Bp) && ge_f(cs, Bp, 0, Tq))
				{
					hkeep = ok ? 2 * h : fmax(0.5 * h, 1e-3 * hp);
					h = hp;
					picard = ok = fo = 1;
					memcpy(B, Bp, sizeof(B));
					for (i = 0; i < 4; i++)
					{
						z[i] = ge_add(yp[i], ge_mul(ge_pt(h), Tq[i]));
						for (j = 0; j < 4; j++) D[4 * i + j] = ge_pt(i == j ? 1 : 0);
					}
				}
			}
			if (!ok)
			{
				/* the box did not close or left the domain: out at the edge,
				   else a shorter step */
				if (!edge && h > 1e-9 * cs->diag)
				{
					h *= 0.5;
					continue;
				}
				st = brink ? QAWS_STATUS_OUT_OF_RANGE : QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			if ((nl = ge_straddles(cs, B, &dl, &cline, &mask)) != 0)
			{
				/* across a C1 line f jumps, so the Taylor and mean value forms do not hold: short of it, up to it by a
				   shorter step; at it, over it in one step long enough for the whole set to pass when that box closes
				   (ge_cross). Else (running along it, or ge_cross failing), lines in one direction alone: at a line
				   u = c only S_uu jumps (S, S_u go on), so only the G^k_11 u'^2 term of a, and f = f_c + f_j with
				   f_c (that term left out) continuous and smooth on either side; y(t + h) in T_c(y) + h^2/2 y''(B) +
				   h f_j(B), T_c(y) = y + h f_c(y), the Taylor form's derivative of f_c and the mean value form's Df_c
				   their hulls over both sides (ge_f2, ge_jac with the term dropped). f_j is small while u' is (a
				   path along the line). Lines in both directions (one run along, one crossed): the one crossed is dl
				   (ge_straddles), reached by shorter steps as a lone one, and passed in one step by y(t + h) in
				   y + h f(B), short since the whole set passes in it.
				   shortcut: that step is first order (D = I), to give ge_cross the run-along term dropped if the
				   widths after such crossings are seen to matter */
				double const crit = 0.5 * (Y[dl].hi - Y[dl].lo) + 1e-12 * cs->diag;
				int const up = Y[2 + dl].lo > 0, down = Y[2 + dl].hi < 0;
				double const gap = up ? cline - Y[dl].hi : down ? Y[dl].lo - cline : 0;
				double const vmax = fmax(fabs(Y[2 + dl].lo), fabs(Y[2 + dl].hi)), vmin = up ? Y[2 + dl].lo : down ? -Y[2 + dl].hi : 0;
				if ((up || down) && gap > crit && vmax > 0)
				{
					h = fmin(0.5 * h, 0.5 * gap / vmax);
					continue;
				}
				if ((up || down) && vmin > 0)
				{
					double const hp = (1.1 * (up ? cline - Y[dl].lo : Y[dl].hi - cline) + 1e-12 * cs->diag) / vmin;
					ge_iv Bp[4];
					unsigned int d2 = 0, nb = 0, mb = 0;
					double c2 = 0;
					memcpy(Bp, Y, sizeof(Bp));
					/* (that line alone, or with one of the other direction run along) */
					if (hp != h && hp <= L - t && ge_apriori(cs, Y, hp, Bp) && ((nb = ge_straddles(cs, Bp, &d2, &c2, &mb)) == 1 || (nb == 2 && mb == 3)) &&
						d2 == dl && c2 == cline)
					{
						h = hp;
						nl = nb;
						mask = mb;
						memcpy(B, Bp, sizeof(B));
					}
				}
				picard = 1;
				if (!(nl == 1 && (B[2 + dl].lo > 0 || B[2 + dl].hi < 0) && ge_cross(cs, dl, cline, h, Y, B, yh, z, D)))
				{
					if (mask != 3 && ge_f2(cs, B, mask, f2) && ge_jac(cs, Y, mask, J) && ge_f(cs, yp, mask, Tp))
						picard = 0, along = 1;
					else if (!ge_f(cs, B, 0, Tp))
					{
						st = QAWS_STATUS_NUMERICAL_FAILURE;
						break;
					}
					else
						for (i = 0; i < 4; i++)
						{
							z[i] = ge_add(yp[i], ge_mul(ge_pt(h), Tp[i]));
							for (j = 0; j < 4; j++) D[4 * i + j] = ge_pt(i == j ? 1 : 0);
						}
				}
			}
			HH = ge_pt(h);
			H2 = ge_mul(ge_mul(HH, HH), ge_pt(0.5));
			for (k = 0; k < 4; k++)
			{
				/* (a velocity's width moves the point by as much per length left) */
				double wk = ge_w(R[k] = picard ? ge_pt(0) : ge_mul(H2, f2[k])) * (k < 2 ? 1 : L - t);
				if (wk > rem) rem = wk;
			}
			/* the step's growth against the rate the end's width allows */
			{
				/* the remainder goes as h^3, the allowance as h: the step scaled by
				   the square root of their ratio (rejected when well past it) */
				double g = rem > 0 ? 0.9 * sqrt(rate * h / rem) : 2;
				fac = picard ? 1 : g < 0.3 ? 0.3 : g > 2 ? 2 : g;
				if (!picard && rem > 2 * rate * h && h > 1e-6 * cs->diag)
				{
					h *= fac;
					continue;
				}
			}
			/* y(t + h) = T(y) + h^2/2 y''(B), T(y) = y + h f(y); T(y) - T(y^) in
			   D (y - y^), D = I + h Df(Y); y - y^ = A r */
			for (i = 0; i < 4 && !picard; i++)
			{
				z[i] = ge_add(ge_add(yp[i], ge_mul(HH, Tp[i])), R[i]);
				if (along && i >= 2)
					z[i] = ge_add(z[i], ge_mul(HH, f2[2 + i]));
				for (q = 0; q < 4; q++)
				{
					D[4 * i + q] = ge_mul(HH, J[4 * i + q]);
					if (i == q) D[4 * i + q] = ge_add(D[4 * i + q], ge_pt(1));
				}
			}
			for (i = 0; i < 4; i++)
				for (j = 0; j < 4; j++)
				{
					ge_iv m = ge_pt(0);
					for (q = 0; q < 4; q++) m = ge_add(m, ge_mul(D[4 * i + q], ge_pt(A[4 * q + j])));
					M[4 * i + j] = m;
				}
			for (i = 0; i < 4; i++)
			{
				yn[i] = ge_mid(z[i]);
				z[i] = ge_sub(z[i], ge_pt(yn[i]));
			}
			ge_qr(M, r, Q);
			if (!ge_inv(Q, Inv))
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			/* r' = (Q^-1 M) r + Q^-1 z */
			for (i = 0; i < 4; i++)
				for (j = 0; j < 4; j++)
				{
					ge_iv m = ge_pt(0);
					for (q = 0; q < 4; q++)
						m = ge_add(m, ge_mul(Inv[4 * i + q], M[4 * q + j]));
					P[4 * i + j] = m;
				}
			for (i = 0; i < 4; i++)
			{
				ge_iv x = ge_pt(0);
				for (j = 0; j < 4; j++)
					x = ge_add(x, ge_add(ge_mul(P[4 * i + j], r[j]), ge_mul(Inv[4 * i + j], z[j])));
				rn[i] = x;
			}
			/* (the end's box directly: z + M r, z + D (Y - y^)) */
			for (i = 0; i < 4; i++)
			{
				ge_iv x = ge_add(ge_pt(yn[i]), z[i]), w = x;
				for (j = 0; j < 4; j++)
				{
					x = ge_add(x, ge_mul(M[4 * i + j], r[j]));
					w = ge_add(w, ge_mul(D[4 * i + j], ge_sub(Y[j], ge_pt(yh[j]))));
				}
				Yk[i] = ge_meet(x, w);
			}
			{
				/* (in a cap's chart the step's box back in (u, v), its cap box kept; near a pole in (u, v), its cap box too) */
				ge_iv ub[4], cb[4];
				unsigned int tag = 0;
				if (chart)
				{
					ge_from_cap(&s, cp, B, &ulift, &vguess, 0, ub);
					memcpy(cb, B, sizeof(cb));
					tag = cp + 1;
				}
				else
				{
					memcpy(ub, B, sizeof(ub));
					for (k = 0; k < 2 && !tag; k++)
						if (s.pole[k].on && ge_mul(ge_sub(B[1], ge_pt(s.pole[k].vp)), ge_pt(k ? -1 : 1)).lo < s.pole[k].vthr && ge_to_cap(&s, k, B, cb))
							tag = k + 1;
				}
				if (!ge_push(e, t, t + h, ub, cb, tag))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
			}
			memcpy(yh, yn, sizeof(yn));
			memcpy(A, Q, sizeof(Q));
			memcpy(r, rn, sizeof(rn));
			t += h;
			h = fo ? hkeep : h * fac;
		}
		ge_box(yh, A, r, Y);
		for (k = 0; k < 4; k++) Y[k] = ge_meet(Y[k], Yk[k]);
		/* (ended in a cap's chart: back in (u, v); an end whose box holds the pole takes every u, its speeds unbounded) */
		if (st == QAWS_STATUS_OK && chart)
		{
			ge_iv X[4];
			memcpy(X, Y, sizeof(X));
			ge_from_cap(&s, cp, X, &ulift, &vguess, 0, Y);
		}
	}
	if (st == QAWS_STATUS_OK && L == 0 && !ge_push(e, 0, 0, Y, Y, 0))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	memcpy(e->end, Y, sizeof(Y));
	e->per[0] = s.per[0]; e->per[1] = s.per[1];
done:
	ge_surf_free(&s);
	if (st != QAWS_STATUS_OK)
	{
		qaws_geodesic_enclosure_destroy(e);
		return st;
	}
	*out_enclosure = e;
	return QAWS_STATUS_OK;
}

void qaws_geodesic_enclosure_destroy(qaws_geodesic_enclosure* enclosure)
{
	if (!enclosure)
		return;
	qaws_internal_free(enclosure->steps);
	qaws_internal_free(enclosure);
}

unsigned int qaws_geodesic_enclosure_get_step_count(qaws_geodesic_enclosure const* enclosure)
{
	return enclosure ? enclosure->n : 0;
}

qaws_status qaws_surface_geodesic_enclose(qaws_geodesic_enclosure** out_enclosure, qaws_surface const* surface, qaws_scalar width, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_progress const* progress)
{
	static char const* const names[1] = { "steps" };
	qaws_pg pg;
	qaws_status st;
	qaws_pg_init(&pg, progress, names, 1);
	if (qaws_pg_stage(&pg, 0, 1000000))
	{
		if (out_enclosure)
			*out_enclosure = NULL;
		return QAWS_STATUS_CANCELLED;
	}
	st = ge_enclose(out_enclosure, surface, width, p, direction, length, &pg, 0, 1000000);
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	return st;
}

qaws_status qaws_geodesic_enclosure_get_step(qaws_scalar* out_t0, qaws_scalar* out_t1, qaws_vec2* out_lo,
	qaws_vec2* out_hi, qaws_geodesic_enclosure const* enclosure, unsigned int index)
{
	double const* q;
	if (!enclosure || index >= enclosure->n)
		return QAWS_STATUS_INVALID_ARGUMENT;
	q = enclosure->steps + GE_STRIDE * index;
	if (out_t0) *out_t0 = (qaws_scalar)ge_out(q[0], 1);
	if (out_t1) *out_t1 = (qaws_scalar)ge_out(q[1], 0);
	if (out_lo) { out_lo->x = (qaws_scalar)ge_out(q[2], 1); out_lo->y = (qaws_scalar)ge_out(q[4], 1); }
	if (out_hi) { out_hi->x = (qaws_scalar)ge_out(q[3], 0); out_hi->y = (qaws_scalar)ge_out(q[5], 0); }
	return QAWS_STATUS_OK;
}

qaws_status qaws_geodesic_enclosure_get_end(qaws_vec2* out_point_lo, qaws_vec2* out_point_hi, qaws_vec2* out_velocity_lo,
	qaws_vec2* out_velocity_hi, qaws_geodesic_enclosure const* enclosure)
{
	ge_iv const* y;
	if (!enclosure)
		return QAWS_STATUS_INVALID_ARGUMENT;
	y = enclosure->end;
	if (out_point_lo) { out_point_lo->x = (qaws_scalar)ge_out(y[0].lo, 1); out_point_lo->y = (qaws_scalar)ge_out(y[1].lo, 1); }
	if (out_point_hi) { out_point_hi->x = (qaws_scalar)ge_out(y[0].hi, 0); out_point_hi->y = (qaws_scalar)ge_out(y[1].hi, 0); }
	if (out_velocity_lo) { out_velocity_lo->x = (qaws_scalar)ge_out(y[2].lo, 1); out_velocity_lo->y = (qaws_scalar)ge_out(y[3].lo, 1); }
	if (out_velocity_hi) { out_velocity_hi->x = (qaws_scalar)ge_out(y[2].hi, 0); out_velocity_hi->y = (qaws_scalar)ge_out(y[3].hi, 0); }
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Crossings                                                               */
/* ------------------------------------------------------------------------ */

static void ge_step_box(qaws_geodesic_enclosure const* e, unsigned int i, ge_iv* x, ge_iv* w)
{
	double const* q = e->steps + GE_STRIDE * i;
	x[0] = ge_mk(q[2], q[3]); x[1] = ge_mk(q[4], q[5]);
	if (w) { w[0] = ge_mk(q[6], q[7]); w[1] = ge_mk(q[8], q[9]); }
}

static int ge_meets(ge_iv const* a, ge_iv const* b)
{
	return a[0].lo <= b[0].hi && b[0].lo <= a[0].hi && a[1].lo <= b[1].hi && b[1].lo <= a[1].hi;
}

/* cross(f, a - b): its sign when certain (else 0) */
static int ge_side(double const* f, ge_iv const* a, ge_iv const* b)
{
	ge_iv dx = ge_sub(a[0], b[0]), dy = ge_sub(a[1], b[1]);
	ge_iv c = ge_sub(ge_mul(ge_pt(f[0]), dy), ge_mul(ge_pt(f[1]), dx));
	return c.lo > 0 ? 1 : c.hi < 0 ? -1 : 0;
}

/* one stretch where the boxes meet: A's steps [i0, i1], B's [j0, j1], those
   ranges a step or two past the meeting; 1 when exactly one crossing is
   proven there */
static int ge_cross_one(qaws_geodesic_enclosure const* a, qaws_geodesic_enclosure const* b, unsigned int i0, unsigned int i1,
	unsigned int j0, unsigned int j1, int transversal_only)
{
	ge_iv WA[2] = { { 0, 0 }, { 0, 0 } }, WB[2] = { { 0, 0 }, { 0, 0 } }, x[2], w[2], y[2], c;
	double e[2], f[2];
	unsigned int i, j, k;
	int s0 = 0, s1 = 0, t0 = 0, t1 = 0;
	/* transversal throughout: no direction of one along any of the other,
	   so no second crossing (the chord between two would lie in both cones) */
	for (i = i0; i <= i1; i++)
	{
		ge_step_box(a, i, x, w);
		for (k = 0; k < 2; k++) WA[k] = i == i0 ? w[k] : ge_hull(WA[k], w[k]);
	}
	for (j = j0; j <= j1; j++)
	{
		ge_step_box(b, j, x, w);
		for (k = 0; k < 2; k++) WB[k] = j == j0 ? w[k] : ge_hull(WB[k], w[k]);
	}
	c = ge_sub(ge_mul(WA[0], WB[1]), ge_mul(WA[1], WB[0]));
	if (!(c.lo > 0 || c.hi < 0))
		return 0;
	if (transversal_only)
		return 1;
	/* Miranda on F(s, t) = A(s) - B(t) seen across B (along f) and across A
	   (along e): opposite signs on opposite faces, a zero in between */
	e[0] = ge_mid(WA[0]); e[1] = ge_mid(WA[1]);
	f[0] = ge_mid(WB[0]); f[1] = ge_mid(WB[1]);
	for (j = j0; j <= j1; j++)
	{
		int p, q;
		ge_step_box(b, j, y, NULL);
		ge_step_box(a, i0, x, NULL);
		p = ge_side(f, x, y);
		ge_step_box(a, i1, x, NULL);
		q = ge_side(f, x, y);
		if (!p || !q || (s0 && p != s0) || (s1 && q != s1))
			return 0;
		s0 = p; s1 = q;
	}
	for (i = i0; i <= i1; i++)
	{
		int p, q;
		ge_step_box(a, i, x, NULL);
		ge_step_box(b, j0, y, NULL);
		p = ge_side(e, x, y);
		ge_step_box(b, j1, y, NULL);
		q = ge_side(e, x, y);
		if (!p || !q || (t0 && p != t0) || (t1 && q != t1))
			return 0;
		t0 = p; t1 = q;
	}
	return s0 == -s1 && t0 == -t1;
}

/* the crossings of a and b, as qaws_geodesic_enclosure_cross; shared[k]
   (k < nshared) an end of a (bit 0: its end, else its start) the same point
   as an end of b (bit 1): a stretch reaching both is that meeting, proven
   the only one there by transversality alone, and not counted; reached[k] set
   and cbox[2k..2k+1] the hull of its meeting boxes */
static qaws_status ge_cross_core(qaws_geodesic_enclosure const* a, qaws_geodesic_enclosure const* b, int const* shared, unsigned int nshared,
	int* reached, ge_iv* cbox, unsigned int capacity, qaws_vec2* out_lo, qaws_vec2* out_hi, unsigned int* out_count, int excl, unsigned int* rng,
	unsigned int* nrng)
{
	enum { CH = 32, EXT = 2, GAP = 2 * EXT + 1 };
	unsigned int nc, i, j, k, count = 0, ci0 = 0, ci1 = 0, cj0 = 0, cj1 = 0, open = 0;
	unsigned int *jlo, *jhi;
	ge_iv *cb, *mh, hx[2] = { { 0, 0 }, { 0, 0 } };
	qaws_status st = QAWS_STATUS_OK;
	if (!a || !b || !out_count || (capacity && (!out_lo || !out_hi)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_count = 0;
	nc = (b->n + CH - 1) / CH;
	cb = (ge_iv*)qaws_internal_malloc(qaws_internal_mul3(sizeof(ge_iv), 2, (nc + 1)));
	jlo = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (a->n + 1)));
	jhi = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (a->n + 1)));
	mh = (ge_iv*)qaws_internal_malloc(qaws_internal_mul3(sizeof(ge_iv), 2, (a->n + 1)));
	if (!cb || !jlo || !jhi || !mh)
	{
		qaws_internal_free(cb); qaws_internal_free(jlo); qaws_internal_free(jhi); qaws_internal_free(mh);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* B's steps by chunks, their bounds */
	for (k = 0; k < nc; k++)
		for (j = k * CH; j < b->n && j < (k + 1) * CH; j++)
		{
			ge_iv y[2];
			ge_step_box(b, j, y, NULL);
			cb[2 * k] = j == k * CH ? y[0] : ge_hull(cb[2 * k], y[0]);
			cb[2 * k + 1] = j == k * CH ? y[1] : ge_hull(cb[2 * k + 1], y[1]);
		}
	/* each of A's steps: the range of B's steps its box meets (jlo > jhi:
	   none) and the hull of the common parts */
	for (i = 0; i < a->n; i++)
	{
		ge_iv x[2];
		jlo[i] = b->n; jhi[i] = 0;
		ge_step_box(a, i, x, NULL);
		for (k = 0; k < nc; k++)
		{
			if (!ge_meets(x, &cb[2 * k]))
				continue;
			for (j = k * CH; j < b->n && j < (k + 1) * CH; j++)
			{
				ge_iv y[2], m0, m1;
				double const ta = a->steps[GE_STRIDE * i + 10], tb = b->steps[GE_STRIDE * j + 10];
				/* (excl: a pair both near one pole is the cap chart's) */
				if (excl && ta != 0 && ta == tb)
					continue;
				ge_step_box(b, j, y, NULL);
				if (!ge_meets(x, y))
					continue;
				m0 = ge_mk(x[0].lo > y[0].lo ? x[0].lo : y[0].lo, x[0].hi < y[0].hi ? x[0].hi : y[0].hi);
				m1 = ge_mk(x[1].lo > y[1].lo ? x[1].lo : y[1].lo, x[1].hi < y[1].hi ? x[1].hi : y[1].hi);
				if (jlo[i] > jhi[i] && jlo[i] == b->n) { mh[2 * i] = m0; mh[2 * i + 1] = m1; }
				else { mh[2 * i] = ge_hull(mh[2 * i], m0); mh[2 * i + 1] = ge_hull(mh[2 * i + 1], m1); }
				if (j < jlo[i]) jlo[i] = j;
				if (j > jhi[i]) jhi[i] = j;
			}
		}
	}
	/* stretches of meeting steps (near in both curves' steps), each certified */
	for (i = 0; i <= a->n && st == QAWS_STATUS_OK; i++)
	{
		int met = i < a->n && jlo[i] <= jhi[i];
		if (met && open && i <= ci1 + GAP && jlo[i] + GAP >= cj0 && jhi[i] <= cj1 + GAP)
		{
			ci1 = i;
			if (jlo[i] < cj0) cj0 = jlo[i];
			if (jhi[i] > cj1) cj1 = jhi[i];
			hx[0] = ge_hull(hx[0], mh[2 * i]); hx[1] = ge_hull(hx[1], mh[2 * i + 1]);
			continue;
		}
		if (open && (i == a->n || met || i > ci1 + GAP))
		{
			unsigned int i0 = ci0 > EXT ? ci0 - EXT : 0, i1 = ci1 + EXT < a->n ? ci1 + EXT : a->n - 1;
			unsigned int j0 = cj0 > EXT ? cj0 - EXT : 0, j1 = cj1 + EXT < b->n ? cj1 + EXT : b->n - 1;
			unsigned int q;
			int at_end = 0;
			for (q = 0; q < nshared; q++)
				if (((shared[q] & 1) ? i1 == a->n - 1 : i0 == 0) && ((shared[q] & 2) ? j1 == b->n - 1 : j0 == 0))
				{
					at_end = 1;
					if (reached)
					{
						/* the corner: the meeting, and both ends' step boxes there
						   (they hold the true end and the declared point) */
						ge_iv ea[2], eb[2];
						ge_step_box(a, (shared[q] & 1) ? a->n - 1 : 0, ea, NULL);
						ge_step_box(b, (shared[q] & 2) ? b->n - 1 : 0, eb, NULL);
						ea[0] = ge_hull(ge_hull(ea[0], eb[0]), hx[0]); ea[1] = ge_hull(ge_hull(ea[1], eb[1]), hx[1]);
						if (!reached[q]) { cbox[2 * q] = ea[0]; cbox[2 * q + 1] = ea[1]; }
						else { cbox[2 * q] = ge_hull(cbox[2 * q], ea[0]); cbox[2 * q + 1] = ge_hull(cbox[2 * q + 1], ea[1]); }
						reached[q] = 1;
					}
				}
			if (rng && *nrng < 64)
			{
				rng[5 * *nrng] = i0; rng[5 * *nrng + 1] = i1; rng[5 * *nrng + 2] = j0; rng[5 * *nrng + 3] = j1; rng[5 * *nrng + 4] = !at_end;
				(*nrng)++;
			}
			else if (rng)
				st = QAWS_STATUS_CERTIFICATION_FAILED;
			if (!ge_cross_one(a, b, i0, i1, j0, j1, at_end))
				st = QAWS_STATUS_CERTIFICATION_FAILED;
			else if (!at_end)
			{
				if (count < capacity)
				{
					out_lo[count].x = (qaws_scalar)ge_out(hx[0].lo, 1); out_lo[count].y = (qaws_scalar)ge_out(hx[1].lo, 1);
					out_hi[count].x = (qaws_scalar)ge_out(hx[0].hi, 0); out_hi[count].y = (qaws_scalar)ge_out(hx[1].hi, 0);
				}
				count++;
			}
			open = 0;
		}
		if (met && !open)
		{
			open = 1;
			ci0 = ci1 = i;
			cj0 = jlo[i]; cj1 = jhi[i];
			hx[0] = mh[2 * i]; hx[1] = mh[2 * i + 1];
		}
	}
	qaws_internal_free(cb); qaws_internal_free(jlo); qaws_internal_free(jhi); qaws_internal_free(mh);
	*out_count = count;
	return st;
}

/* the steps' hull in u and v */
static void ge_hull_steps(qaws_geodesic_enclosure const* e, ge_iv* x)
{
	unsigned int i;
	for (i = 0; i < e->n; i++)
	{
		ge_iv y[2];
		ge_step_box(e, i, y, NULL);
		x[0] = i ? ge_hull(x[0], y[0]) : y[0];
		x[1] = i ? ge_hull(x[1], y[1]) : y[1];
	}
}

/* e's steps as seen in pole m's cap chart: the cap boxes in the boxes' place, the other steps empty (meeting none) */
static int ge_cap_view(qaws_geodesic_enclosure const* e, unsigned int m, qaws_geodesic_enclosure* out)
{
	unsigned int i, k, any = 0;
	*out = *e;
	out->steps = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), GE_STRIDE, e->n ? e->n : 1));
	if (!out->steps)
		return -1;
	for (i = 0; i < e->n; i++)
	{
		double const* q = e->steps + GE_STRIDE * i;
		double* o = out->steps + GE_STRIDE * i;
		memcpy(o, q, sizeof(double) * GE_STRIDE);
		for (k = 0; k < 8; k++)
			o[2 + k] = q[10] == m ? q[11 + k] : (k % 2 ? -HUGE_VAL : HUGE_VAL);
		if (q[10] == m) any = 1;
	}
	return (int)any;
}

/* the crossings of a and b (ge_cross_core), each pair of steps in one chart. In (u, v), on a closed surface B against A
   at every period copy that can meet it (each crossing at one copy), pairs both near one pole left to that pole's cap
   chart; there, the steps' cap boxes. Each stretch proves at most one crossing over its steps, so one of either kind
   overlapping another of the other in both curves' steps is refused (a crossing counted once at most). A crossing found
   in a cap comes back as its stretch's (u, v) boxes met (every u at the pole), a shared end met there as its two end
   steps' (u, v) boxes */
static qaws_status ge_cross_all(qaws_geodesic_enclosure const* a, qaws_geodesic_enclosure const* b, int const* shared, unsigned int nshared,
	int* reached, ge_iv* cbox, unsigned int capacity, qaws_vec2* out_lo, qaws_vec2* out_hi, unsigned int* out_count)
{
	ge_iv ha[2], hb[2];
	int k0[2] = { 0, 0 }, k1[2] = { 0, 0 }, ku, kv, periodic;
	unsigned int k, m, total = 0, ruv[5 * 64], rcap[5 * 64], nuv = 0, ncap = 0, i, j;
	qaws_status st = QAWS_STATUS_OK;
	qaws_geodesic_enclosure c;
	if (!a || !b || !out_count || (capacity && (!out_lo || !out_hi)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_count = 0;
	if (!a->n || !b->n)
		return ge_cross_core(a, b, shared, nshared, reached, cbox, capacity, out_lo, out_hi, out_count, 1, NULL, NULL);
	periodic = a->per[0] > 0 || a->per[1] > 0;
	ge_hull_steps(a, ha);
	ge_hull_steps(b, hb);
	for (k = 0; k < 2 && periodic; k++)
		if (a->per[k] > 0)
		{
			k0[k] = (int)ceil((ha[k].lo - hb[k].hi) / a->per[k]) - 1;
			k1[k] = (int)floor((ha[k].hi - hb[k].lo) / a->per[k]) + 1;
		}
	c = *b;
	c.steps = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), GE_STRIDE, b->n));
	if (!c.steps)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (ku = k0[0]; ku <= k1[0] && st == QAWS_STATUS_OK; ku++)
		for (kv = k0[1]; kv <= k1[1] && st == QAWS_STATUS_OK; kv++)
		{
			double const su = ku * a->per[0], sv = kv * a->per[1];
			unsigned int n = 0;
			for (i = 0; i < b->n; i++)
			{
				double const* q = b->steps + GE_STRIDE * i;
				double* o = c.steps + GE_STRIDE * i;
				memcpy(o, q, sizeof(double) * GE_STRIDE);
				if (su != 0) { o[2] = ge_dn(q[2] + su); o[3] = ge_up(q[3] + su); }
				if (sv != 0) { o[4] = ge_dn(q[4] + sv); o[5] = ge_up(q[5] + sv); }
			}
			st = ge_cross_core(a, &c, shared, nshared, reached, cbox, capacity > total ? capacity - total : 0,
				out_lo ? out_lo + (capacity > total ? total : 0) : NULL, out_hi ? out_hi + (capacity > total ? total : 0) : NULL, &n, 1, ruv, &nuv);
			total += n;
		}
	qaws_internal_free(c.steps);
	/* the caps */
	for (m = 1; m <= 2 && st == QAWS_STATUS_OK; m++)
	{
		qaws_geodesic_enclosure va, vb;
		int const ia = ge_cap_view(a, m, &va), ib = ge_cap_view(b, m, &vb);
		unsigned int n = 0, r0 = ncap, q;
		int rc[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
		ge_iv cc[16];
		if (ia < 0 || ib < 0 || nshared > 8)
			st = ia < 0 || ib < 0 ? QAWS_STATUS_ALLOCATION_FAILURE : QAWS_STATUS_INVALID_ARGUMENT;
		else if (ia && ib)
		{
			st = ge_cross_core(&va, &vb, shared, nshared, rc, cc, capacity > total ? capacity - total : 0,
				out_lo ? out_lo + (capacity > total ? total : 0) : NULL, out_hi ? out_hi + (capacity > total ? total : 0) : NULL, &n, 0, rcap, &ncap);
			/* (a shared end met in the cap: its box in (u, v), the two end steps' boxes, B moved to A's copy) */
			for (q = 0; q < nshared && reached; q++)
				if (rc[q])
				{
					ge_iv ea[2], eb[2];
					unsigned int t;
					ge_step_box(a, (shared[q] & 1) ? a->n - 1 : 0, ea, NULL);
					ge_step_box(b, (shared[q] & 2) ? b->n - 1 : 0, eb, NULL);
					for (t = 0; t < 2; t++)
					{
						if (a->per[t] > 0)
						{
							double const sh = a->per[t] * floor((ge_mid(ea[t]) - ge_mid(eb[t])) / a->per[t] + 0.5);
							if (sh != 0) eb[t] = ge_mk(ge_dn(eb[t].lo + sh), ge_up(eb[t].hi + sh));
						}
						ea[t] = ge_hull(ea[t], eb[t]);
					}
					if (!reached[q]) { cbox[2 * q] = ea[0]; cbox[2 * q + 1] = ea[1]; }
					else { cbox[2 * q] = ge_hull(cbox[2 * q], ea[0]); cbox[2 * q + 1] = ge_hull(cbox[2 * q + 1], ea[1]); }
					reached[q] = 1;
				}
			/* (the counted ones' boxes in (u, v): A's steps' hull met with B's, B moved to A's copy) */
			for (q = r0, j = 0; q < ncap && st == QAWS_STATUS_OK; q++)
				if (rcap[5 * q + 4])
				{
					ge_iv xa[2], xb[2], ya[2], yb[2];
					unsigned int t;
					for (t = rcap[5 * q]; t <= rcap[5 * q + 1]; t++)
					{
						ge_step_box(a, t, ya, NULL);
						xa[0] = t == rcap[5 * q] ? ya[0] : ge_hull(xa[0], ya[0]);
						xa[1] = t == rcap[5 * q] ? ya[1] : ge_hull(xa[1], ya[1]);
					}
					for (t = rcap[5 * q + 2]; t <= rcap[5 * q + 3]; t++)
					{
						ge_step_box(b, t, yb, NULL);
						xb[0] = t == rcap[5 * q + 2] ? yb[0] : ge_hull(xb[0], yb[0]);
						xb[1] = t == rcap[5 * q + 2] ? yb[1] : ge_hull(xb[1], yb[1]);
					}
					for (t = 0; t < 2; t++)
						if (a->per[t] > 0)
						{
							double const sh = a->per[t] * floor((ge_mid(xa[t]) - ge_mid(xb[t])) / a->per[t] + 0.5);
							if (sh != 0) xb[t] = ge_mk(ge_dn(xb[t].lo + sh), ge_up(xb[t].hi + sh));
						}
					if (total + j < capacity)
					{
						out_lo[total + j].x = (qaws_scalar)ge_out(fmax(xa[0].lo, xb[0].lo), 1); out_lo[total + j].y = (qaws_scalar)ge_out(fmax(xa[1].lo, xb[1].lo), 1);
						out_hi[total + j].x = (qaws_scalar)ge_out(fmin(xa[0].hi, xb[0].hi), 0); out_hi[total + j].y = (qaws_scalar)ge_out(fmin(xa[1].hi, xb[1].hi), 0);
					}
					j++;
				}
			total += n;
		}
		qaws_internal_free(va.steps);
		qaws_internal_free(vb.steps);
	}
	/* (stretches of the two kinds over common steps of both curves: refused) */
	for (i = 0; i < ncap && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < nuv; j++)
			if (rcap[5 * i] <= ruv[5 * j + 1] && ruv[5 * j] <= rcap[5 * i + 1] && rcap[5 * i + 2] <= ruv[5 * j + 3] && ruv[5 * j + 2] <= rcap[5 * i + 3])
			{
				st = QAWS_STATUS_CERTIFICATION_FAILED;
				break;
			}
	*out_count = total;
	return st;
}

qaws_status qaws_geodesic_enclosure_cross(qaws_vec2* out_lo, qaws_vec2* out_hi, unsigned int* out_count,
	qaws_geodesic_enclosure const* a, qaws_geodesic_enclosure const* b, unsigned int capacity)
{
	return ge_cross_all(a, b, NULL, 0, NULL, NULL, capacity, out_lo, out_hi, out_count);
}

/* ------------------------------------------------------------------------ */
/*  Certified arrangements of geodesic segments                             */
/* ------------------------------------------------------------------------ */

qaws_status qaws_surface_geodesics_certify(unsigned int* out_crossings, qaws_surface const* surface, qaws_geodesic_segment const* segments,
	unsigned int const* next, unsigned int count, qaws_scalar width, qaws_progress const* progress)
{
	qaws_geodesic_enclosure** e;
	qaws_surface_curve** img;
	unsigned int i, j, total = 0;
	unsigned long long pair = 0;
	qaws_status st = QAWS_STATUS_OK;
	static char const* const names[2] = { "enclose", "cross" };
	qaws_pg pg;
	/* the images' tolerance (qaws_surface_curve_create_geodesic_ray's default): a corner's box
	   grown by it holds the images' meeting there */
	double grow;
	if (!surface || (count && !segments))
		return QAWS_STATUS_INVALID_ARGUMENT;
	grow = 10 * (sizeof(qaws_scalar) == 4 ? 1e-5 : 1e-10) * hypot((double)surface->u_range.max_value - surface->u_range.min_value,
		(double)surface->v_range.max_value - surface->v_range.min_value);
	for (i = 0; next && i < count; i++)
		if (next[i] != QAWS_GEODESIC_NO_CORNER && (next[i] >= count || next[i] == i))
			return QAWS_STATUS_INVALID_ARGUMENT;
	e = (qaws_geodesic_enclosure**)qaws_internal_zalloc(count + 1, sizeof(*e));
	img = (qaws_surface_curve**)qaws_internal_zalloc(count + 1, sizeof(*img));
	if (!e || !img)
	{
		qaws_internal_free(e); qaws_internal_free(img);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* each segment enclosed, and as the float geodesic its (u, v) image */
	qaws_pg_init(&pg, progress, names, 2);
	if (qaws_pg_stage(&pg, 0, 1000 * (unsigned long long)count))
		st = QAWS_STATUS_CANCELLED;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		if ((st = ge_enclose(&e[i], surface, width, segments[i].start, segments[i].direction, segments[i].length, &pg, 1000 * (unsigned long long)i,
			1000)) != QAWS_STATUS_OK)
			break;
		st = qaws_surface_curve_create_geodesic_ray(&img[i], surface, segments[i].start, segments[i].direction, segments[i].length, 0);
	}
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, (unsigned long long)count * (count ? count - 1 : 0) / 2))
		st = QAWS_STATUS_CANCELLED;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		for (j = i + 1; j < count && st == QAWS_STATUS_OK; j++)
		{
			int shared[3], met[3] = { 0, 0, 0 };
			ge_iv cbox[6];
			unsigned int ns = 0, nc = 0, ni = 0, k, q, m;
			qaws_vec2 lo[64], hi[64];
			qaws_surface_crossing x[64];
			if (qaws_pg_chunk(&pg, pair++))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			/* the ends they share: declared corners (one's end the other's
			   start), or starts that are the same point exactly; nearness
			   alone is never taken for a shared end */
			if (next && next[i] == j) shared[ns++] = 1;
			if (next && next[j] == i) shared[ns++] = 2;
			if (segments[i].start.x == segments[j].start.x && segments[i].start.y == segments[j].start.y) shared[ns++] = 0;
			/* (across a seam both the boxes and the images run on in the lifted coordinate; the images' crossings are
			   found a period either way too, in i's coordinates as the boxes') */
			if ((st = ge_cross_all(e[i], e[j], shared, ns, met, cbox, 64, lo, hi, &nc)) != QAWS_STATUS_OK)
				break;
			/* a declared corner the tubes do not reach: not closed there */
			for (q = 0; q < ns; q++)
				if (!met[q])
					st = QAWS_STATUS_CERTIFICATION_FAILED;
			/* the images: as many crossings outside the corners' meeting boxes,
			   each in a certified box */
			if (st != QAWS_STATUS_OK || (st = qaws_surface_curve_intersect(x, &ni, img[i], img[j], 64)) != QAWS_STATUS_OK)
				break;
			for (k = 0, m = 0; k < ni && k < 64; k++)
			{
				int at_corner = 0, in = 0;
				double px = (double)x[k].point.x, py = (double)x[k].point.y;
				for (q = 0; q < ns; q++)
					at_corner |= px >= cbox[2 * q].lo - grow && px <= cbox[2 * q].hi + grow && py >= cbox[2 * q + 1].lo - grow && py <= cbox[2 * q + 1].hi + grow;
				if (at_corner)
					continue;
				for (q = 0; q < nc && q < 64; q++)
					in |= x[k].point.x >= lo[q].x && x[k].point.x <= hi[q].x && x[k].point.y >= lo[q].y && x[k].point.y <= hi[q].y;
				if (!in)
					st = QAWS_STATUS_CERTIFICATION_FAILED;
				m++;
			}
			if (st == QAWS_STATUS_OK && (m != nc || ni > 64))
				st = QAWS_STATUS_CERTIFICATION_FAILED;
			total += nc;
		}
	for (i = 0; i < count; i++)
	{
		qaws_geodesic_enclosure_destroy(e[i]);
		qaws_surface_curve_destroy(img[i]);
	}
	qaws_internal_free(e); qaws_internal_free(img);
	if (st == QAWS_STATUS_CANCELLED)
		return st;
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	if (out_crossings) *out_crossings = total;
	return st;
}

/* ------------------------------------------------------------------------ */
/*  Certified areas                                                         */
/* ------------------------------------------------------------------------ */

/* |Su x Sv| over a box of the domain (clamped to it in an open direction): its enclosure */
static int ge_area_elem(ge_surf const* s, ge_iv bu, ge_iv bv, ge_iv* out)
{
	ge_iv d[GE_NETS][3], n[3], q;
	if (s->per[0] <= 0 && bu.lo < s->u0) bu.lo = s->u0;
	if (s->per[0] <= 0 && bu.hi > s->u1) bu.hi = s->u1;
	if (s->per[1] <= 0 && bv.lo < s->v0) bv.lo = s->v0;
	if (s->per[1] <= 0 && bv.hi > s->v1) bv.hi = s->v1;
	if (!(bu.lo <= bu.hi && bv.lo <= bv.hi) || !ge_eval(s, bu, bv, d))
		return 0;
	n[0] = ge_sub(ge_mul(d[1][1], d[2][2]), ge_mul(d[1][2], d[2][1]));
	n[1] = ge_sub(ge_mul(d[1][2], d[2][0]), ge_mul(d[1][0], d[2][2]));
	n[2] = ge_sub(ge_mul(d[1][0], d[2][1]), ge_mul(d[1][1], d[2][0]));
	q = ge_add(ge_add(ge_mul(n[0], n[0]), ge_mul(n[1], n[1])), ge_mul(n[2], n[2]));
	*out = ge_mk(q.lo > 0 ? ge_dn(sqrt(q.lo)) : 0, ge_up(sqrt(q.hi > 0 ? q.hi : 0)));
	if (out->lo < 0) out->lo = 0;
	return 1;
}

/* the winding number of the closed polyline q (n points) round p, with each
   side test proven (intervals); 0 with *ok = 0 when one cannot be told */
static int ge_winding(double const* q, unsigned int n, double const* p, int* ok)
{
	unsigned int k;
	int w = 0;
	*ok = 1;
	for (k = 0; k < n; k++)
	{
		double const* a = q + 2 * k;
		double const* b = q + 2 * ((k + 1) % n);
		ge_iv o;
		if ((a[1] <= p[1]) == (b[1] <= p[1]))
			continue;
		/* which side of a -> b p lies on */
		o = ge_sub(ge_mul(ge_sub(ge_pt(b[0]), ge_pt(a[0])), ge_sub(ge_pt(p[1]), ge_pt(a[1]))),
			ge_mul(ge_sub(ge_pt(p[0]), ge_pt(a[0])), ge_sub(ge_pt(b[1]), ge_pt(a[1]))));
		if (!(o.lo > 0 || o.hi < 0))
		{
			*ok = 0;
			return 0;
		}
		if (a[1] <= p[1] && o.lo > 0) w++;
		else if (a[1] > p[1] && o.hi < 0) w--;
	}
	return w;
}

qaws_status qaws_surface_geodesic_polygon_area(qaws_scalar* out_lo, qaws_scalar* out_hi, qaws_surface const* surface,
	qaws_geodesic_segment const* segments, unsigned int count, qaws_scalar width, unsigned int resolution, qaws_progress const* progress)
{
	ge_surf s;
	qaws_geodesic_enclosure** e;
	double* box = NULL;                 /* the chain: u lo, hi, v lo, hi each */
	double* q = NULL;                   /* the polyline through the chain's joins */
	double* sh = NULL;                  /* each segment's move by whole periods, u and v */
	unsigned char* cell = NULL;         /* 0 free, 1 met by the chain, 2 outside, 3 inside */
	unsigned int* stack = NULL;
	unsigned int i, j, k, N = resolution ? resolution : 256, nu, nv, nb = 0, top;
	double bu0 = 1e300, bu1 = -1e300, bv0 = 1e300, bv1 = -1e300, hu, hv;
	ge_iv lo = ge_pt(0), hi = ge_pt(0);
	qaws_status st;
	static char const* const names[2] = { "enclose", "cells" };
	qaws_pg pg;
	if (!surface || !segments || count < 3 || !out_lo || !out_hi)
		return QAWS_STATUS_INVALID_ARGUMENT;
	qaws_pg_init(&pg, progress, names, 2);
	if (qaws_pg_stage(&pg, 0, 1000 * (unsigned long long)count))
		return QAWS_STATUS_CANCELLED;
	if ((st = ge_surf_init(&s, surface)) != QAWS_STATUS_OK)
	{
		ge_surf_free(&s);
		return st;
	}
	e = (qaws_geodesic_enclosure**)qaws_internal_zalloc(count, sizeof(*e));
	if (!e)
	{
		ge_surf_free(&s);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		st = ge_enclose(&e[i], surface, width, segments[i].start, segments[i].direction, segments[i].length, &pg, 1000 * (unsigned long long)i, 1000);
		if (st == QAWS_STATUS_OK && e[i]->n == 0)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		if (st == QAWS_STATUS_OK)
			nb += e[i]->n + 1;
	}
	if (st != QAWS_STATUS_OK)
		goto done;
	/* the chain of boxes round the curve: each segment's step boxes, then the
	   box from its last one to the next segment's start (the gap between the
	   true end and that start, closed by a straight (u, v) segment) */
	box = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 4, nb));
	q = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, nb));
	if (!box || !q)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* on a closed surface each segment moved by whole periods to start next to where the one before ends (the boxes
	   run on in the lifted coordinate across a seam); a chain not closing so winds round the surface, no region's
	   boundary */
	sh = (double*)qaws_internal_zalloc(qaws_internal_mul2(sizeof(double), 2 * ((size_t)count + 1)), 1);
	if (!sh)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < count; i++)
	{
		ge_iv x[2];
		qaws_vec2 const nx = segments[(i + 1) % count].start;
		ge_step_box(e[i], e[i]->n - 1, x, NULL);
		for (k = 0; k < 2; k++)
		{
			double const P = s.per[k], end = ge_mid(x[k]) + sh[2 * i + k], at = (double)(k ? nx.y : nx.x);
			sh[2 * (i + 1) + k] = P > 0 ? P * floor((end - at) / P + 0.5) : 0;
		}
	}
	if (sh[2 * count] != 0 || sh[2 * count + 1] != 0)
	{
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		goto done;
	}
	for (i = 0, j = 0; i < count; i++)
	{
		qaws_vec2 const nx = segments[(i + 1) % count].start;
		double const su = sh[2 * i], sv = sh[2 * i + 1], nu2 = (double)nx.x + sh[2 * ((i + 1) % count)], nv2 = (double)nx.y + sh[2 * ((i + 1) % count) + 1];
		for (k = 0; k < e[i]->n; k++, j++)
		{
			ge_iv x[2];
			ge_step_box(e[i], k, x, NULL);
			box[4 * j] = su != 0 ? ge_dn(x[0].lo + su) : x[0].lo; box[4 * j + 1] = su != 0 ? ge_up(x[0].hi + su) : x[0].hi;
			box[4 * j + 2] = sv != 0 ? ge_dn(x[1].lo + sv) : x[1].lo; box[4 * j + 3] = sv != 0 ? ge_up(x[1].hi + sv) : x[1].hi;
		}
		box[4 * j] = fmin(box[4 * j - 4], nu2); box[4 * j + 1] = fmax(box[4 * j - 3], nu2);
		box[4 * j + 2] = fmin(box[4 * j - 2], nv2); box[4 * j + 3] = fmax(box[4 * j - 1], nv2);
		j++;
	}
	/* a point in each two consecutive boxes' common part (it holds the
	   curve's point where one hands over to the next): the polyline through
	   them runs in the boxes, as the curve does, so it winds round any point
	   outside them as often as the curve (straight-line homotopy in each
	   convex box) */
	for (j = 0; j < nb; j++)
	{
		double const* a = box + 4 * ((j + nb - 1) % nb);
		double const* b = box + 4 * j;
		double ulo = fmax(a[0], b[0]), uhi = fmin(a[1], b[1]), vlo = fmax(a[2], b[2]), vhi = fmin(a[3], b[3]);
		if (!(ulo <= uhi && vlo <= vhi))
		{
			st = QAWS_STATUS_CERTIFICATION_FAILED;
			goto done;
		}
		q[2 * j] = fmin(fmax(0.5 * (ulo + uhi), ulo), uhi);
		q[2 * j + 1] = fmin(fmax(0.5 * (vlo + vhi), vlo), vhi);
		bu0 = fmin(bu0, b[0]); bu1 = fmax(bu1, b[1]); bv0 = fmin(bv0, b[2]); bv1 = fmax(bv1, b[3]);
	}
	/* (a chain a period wide or more could hold a point of the surface twice) */
	if ((s.per[0] > 0 && bu1 - bu0 >= s.per[0]) || (s.per[1] > 0 && bv1 - bv0 >= s.per[1]))
	{
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		goto done;
	}
	/* a grid over them, a cell wider on each side */
	hu = hv = (bu1 - bu0 > bv1 - bv0 ? bu1 - bu0 : bv1 - bv0) / N;
	nu = (unsigned int)ceil((bu1 - bu0) / hu) + 2; nv = (unsigned int)ceil((bv1 - bv0) / hv) + 2;
	bu0 -= hu; bv0 -= hv;
	cell = (unsigned char*)qaws_internal_zalloc(qaws_internal_mul2((size_t)nu, nv), 1);
	stack = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), nu, nv));
	if (!cell || !stack)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* the cells the boxes meet (a cell more each way: the index's rounding) */
	for (j = 0; j < nb; j++)
	{
		double const* b = box + 4 * j;
		int a0 = (int)floor((b[0] - bu0) / hu) - 1, a1 = (int)floor((b[1] - bu0) / hu) + 1;
		int b0 = (int)floor((b[2] - bv0) / hv) - 1, b1 = (int)floor((b[3] - bv0) / hv) + 1, a, c;
		for (a = a0 < 0 ? 0 : a0; a <= a1 && a < (int)nu; a++)
			for (c = b0 < 0 ? 0 : b0; c <= b1 && c < (int)nv; c++)
				cell[(unsigned int)a * nv + (unsigned int)c] = 1;
	}
	/* each free component: its winding number, proven at one cell's centre
	   (no box meets the component, so the curve's winding is the same over it) */
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, (unsigned long long)nu * nv + nu))
		st = QAWS_STATUS_CANCELLED;
	for (i = 0; i < nu * nv && st == QAWS_STATUS_OK; i++)
	{
		double p[2];
		int ok, w;
		unsigned char mark;
		if (QAWS_PG_STEP(&pg, i))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		if (cell[i])
			continue;
		p[0] = bu0 + hu * (i / nv + 0.5); p[1] = bv0 + hv * (i % nv + 0.5);
		w = ge_winding(q, nb, p, &ok);
		if (!ok)
		{
			st = QAWS_STATUS_CERTIFICATION_FAILED;
			break;
		}
		mark = w ? 3 : 2;
		cell[i] = mark;
		top = 0;
		stack[top++] = i;
		while (top)
		{
			unsigned int c = stack[--top], ci = c / nv, cj = c % nv, nbr[4], m;
			nbr[0] = ci > 0 ? c - nv : c; nbr[1] = ci + 1 < nu ? c + nv : c;
			nbr[2] = cj > 0 ? c - 1 : c; nbr[3] = cj + 1 < nv ? c + 1 : c;
			for (m = 0; m < 4; m++)
				if (!cell[nbr[m]])
				{
					cell[nbr[m]] = mark;
					stack[top++] = nbr[m];
				}
		}
	}
	/* inside cells count in both bounds, the boxes' cells in the upper */
	for (i = 0; i < nu && st == QAWS_STATUS_OK; i++)
	{
		if (qaws_pg_chunk(&pg, (unsigned long long)nu * nv + i))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		for (j = 0; j < nv; j++)
		{
			ge_iv cu, cv, a, du, dv, ar;
			if (cell[i * nv + j] == 2)
				continue;
			cu = ge_mk(bu0 + hu * i, bu0 + hu * (i + 1));
			cv = ge_mk(bv0 + hv * j, bv0 + hv * (j + 1));
			if (!ge_area_elem(&s, cu, cv, &a))
				continue;   /* (a box's cell off the domain: the region is inside it) */
			du = ge_sub(ge_pt(cu.hi), ge_pt(cu.lo)); dv = ge_sub(ge_pt(cv.hi), ge_pt(cv.lo));
			ar = ge_mul(a, ge_mul(du, dv));
			hi = ge_add(hi, ge_pt(ar.hi));
			if (cell[i * nv + j] == 3)
				lo = ge_add(lo, ge_pt(ar.lo));
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		*out_lo = (qaws_scalar)ge_out(lo.lo, 1);
		*out_hi = (qaws_scalar)ge_out(hi.hi, 0);
		qaws_pg_end(&pg);
	}
done:
	for (i = 0; i < count; i++)
		qaws_geodesic_enclosure_destroy(e[i]);
	qaws_internal_free(e); qaws_internal_free(box); qaws_internal_free(q); qaws_internal_free(cell); qaws_internal_free(stack); qaws_internal_free(sh);
	ge_surf_free(&s);
	return st;
}
