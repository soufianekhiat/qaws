/*
 * Guaranteed ranges of a surface or a curve and its derivatives over a parameter box (qaws_surface_enclose,
 * qaws_curve_enclose): per knot span the B-spline window - its derivatives' windows for the derivatives - blossomed over
 * the span's part of the box into a Bezier net, in interval arithmetic rounded outward; the nets' hulls bound the
 * homogeneous values, the quotient rule in intervals the rational ones. Arcs and the surfaces made from curves
 * (revolution, extrusion, ruled), corners (bilinear) and radii (plane to torus) by their own formulas in the same arithmetic, sines and cosines
 * by their series.
 */

#include "internal/qaws_internal_closest.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_kinds.h"
#include "qaws_inspect.h"
#include "qaws_surface.h"
#include "qaws_platform.h"
#include <float.h>
#include <math.h>
#include <string.h>

#define EN_MAX QAWS_INTERNAL_NET_MAX

typedef struct en_iv
{
	double lo, hi;
} en_iv;

/* outward by at least an ulp without nextafter (a library call, the cost of every operation here): |x| 2^-51 is two ulps
   or more, so the rounded sum still passes x's neighbour when it crosses into the next binade; 2^-1021 past any
   subnormal's rounding, itself normal (subnormal operands take microcode, a hundred times slower); infinities and NaN
   kept (|x| <= DBL_MAX false: one compare, cheaper than isfinite here) */
static double en_down(double x) { return fabs(x) <= DBL_MAX ? x - (fabs(x) * 0x1p-51 + 0x1p-1021) : x; }
static double en_up(double x) { return fabs(x) <= DBL_MAX ? x + (fabs(x) * 0x1p-51 + 0x1p-1021) : x; }
/* (fmin and fmax are library calls under /fp:precise: the comparisons inline) */
static double en_min(double a, double b) { return a < b ? a : b; }
static double en_max(double a, double b) { return a > b ? a : b; }
static en_iv en_out(double lo, double hi)
{
	en_iv r;
	r.lo = en_down(lo);
	r.hi = en_up(hi);
	return r;
}
static en_iv en_exact(double v)
{
	en_iv r;
	r.lo = r.hi = v;
	return r;
}
/* a point 0 kept exact (a net's zero coordinates would otherwise carry a floor's noise through every product) */
static int en_zero(en_iv a) { return a.lo == 0 && a.hi == 0; }
static en_iv en_add(en_iv a, en_iv b) { return en_zero(a) ? b : en_zero(b) ? a : en_out(a.lo + b.lo, a.hi + b.hi); }
static en_iv en_sub(en_iv a, en_iv b)
{
	en_iv r;
	if (en_zero(b))
		return a;
	if (a.lo == a.hi && b.lo == b.hi && a.lo == b.lo)
	{
		r.lo = r.hi = 0;   /* (x - x, exact: a constant weight's derivative) */
		return r;
	}
	if (en_zero(a))
	{
		r.lo = -b.hi, r.hi = -b.lo;   /* (exact) */
		return r;
	}
	return en_out(a.lo - b.hi, a.hi - b.lo);
}
static en_iv en_mul(en_iv a, en_iv b)
{
	if (en_zero(a) || en_zero(b))
		return en_zero(a) ? a : b;
	double const p0 = a.lo * b.lo, p1 = a.lo * b.hi, p2 = a.hi * b.lo, p3 = a.hi * b.hi;
	return en_out(en_min(en_min(p0, p1), en_min(p2, p3)), en_max(en_max(p0, p1), en_max(p2, p3)));
}
/* b not holding 0 */
static en_iv en_div(en_iv a, en_iv b)
{
	double const p0 = a.lo / b.lo, p1 = a.lo / b.hi, p2 = a.hi / b.lo, p3 = a.hi / b.hi;
	return en_out(en_min(en_min(p0, p1), en_min(p2, p3)), en_max(en_max(p0, p1), en_max(p2, p3)));
}
static en_iv en_hull(en_iv a, en_iv b)
{
	en_iv r;
	r.lo = en_min(a.lo, b.lo);
	r.hi = en_max(a.hi, b.hi);
	return r;
}

/* de Boor's weights for blossoming a window of degree p with its 2p local knots at a or b: per argument (a, b), step r and
   point j, al = (x - k_(j-1)) / (k_(j+p-r) - k_(j-1)) and 1 - al - the same for every row or column of a net */
typedef struct en_weights
{
	unsigned int p;
	int point;   /* a == b: both arguments' weights the same */
	en_iv al[2][EN_MAX][EN_MAX], be[2][EN_MAX][EN_MAX];
} en_weights;

static void en_weigh(en_weights* w, double const* uk, unsigned int p, double a, double b)
{
	unsigned int x, r, j;
	w->p = p;
	w->point = a == b;
	for (x = 0; x < (w->point ? 1u : 2u); x++)
		for (r = 1; r <= p; r++)
			for (j = r; j <= p; j++)
			{
				w->al[x][r][j] = en_div(en_sub(en_exact(x ? b : a), en_exact(uk[j - 1])), en_sub(en_exact(uk[j + p - r]), en_exact(uk[j - 1])));
				w->be[x][r][j] = en_sub(en_exact(1), w->al[x][r][j]);
			}
}

/* de Boor step r of a window (p + 1 points of 4 intervals, the first nc worked) with argument x's weights */
static void en_step(en_iv* t, en_weights const* w, unsigned int x, unsigned int r, unsigned int nc)
{
	unsigned int j, c;
	for (j = w->p; j >= r; j--)
	{
		en_iv const al = w->al[x][r][j], be = w->be[x][r][j];
		for (c = 0; c < nc; c++)
			t[j * 4 + c] = en_add(en_mul(be, t[(j - 1) * 4 + c]), en_mul(al, t[j * 4 + c]));
	}
}

/* a window of p + 1 homogeneous points (4 intervals each, `stride` between points; the first nc of them worked)
   blossomed over [a, b] (its weights w): Bezier point i the blossom at (a ^ (p - i), b ^ i), de Boor with those
   arguments - steps 1 .. p - i at a, the rest at b, so the steps at a are shared: point p - k from the window after k
   of them. Over a point (a == b, the same weights) every Bezier point is the one value: computed once */
static void en_blossom(en_iv* pts, unsigned int stride, en_weights const* w, unsigned int nc)
{
	en_iv at_a[EN_MAX * 4], tmp[EN_MAX * 4], out[EN_MAX * 4];
	unsigned int const p = w->p;
	unsigned int i, k, r;
	for (i = 0; i <= p; i++)
		memcpy(at_a + i * 4, pts + i * stride, sizeof(en_iv) * 4);
	if (w->point)
	{
		for (r = 1; r <= p; r++)
			en_step(at_a, w, 0, r, nc);
		for (i = 0; i <= p; i++)
			memcpy(pts + i * stride, at_a + p * 4, sizeof(en_iv) * 4);
		return;
	}
	for (k = 0; k <= p; k++)
	{
		memcpy(tmp, at_a, sizeof(en_iv) * 4 * (p + 1));
		for (r = k + 1; r <= p; r++)
			en_step(tmp, w, 1, r, nc);
		memcpy(out + (p - k) * 4, tmp + p * 4, sizeof(en_iv) * 4);
		if (k < p)
			en_step(at_a, w, 0, k + 1, nc);
	}
	for (i = 0; i <= p; i++)
		memcpy(pts + i * stride, out + i * 4, sizeof(en_iv) * 4);
}

/* a window's derivative window: p points p (P_(j+1) - P_j) / (k_(j+p) - k_j), its knots the window's but the ends */
static void en_derive(en_iv* pts, unsigned int stride, double const* uk, unsigned int p, unsigned int nc)
{
	unsigned int j, c;
	for (j = 0; j < p; j++)
	{
		en_iv const f = en_div(en_exact((double)p), en_sub(en_exact(uk[j + p]), en_exact(uk[j])));
		for (c = 0; c < nc; c++)
			pts[j * stride + c] = en_mul(f, en_sub(pts[(j + 1) * stride + c], pts[j * stride + c]));
	}
}

/* the box [a0, a1] x [b0, b1] (inside span (ku, kv)): the hulls of the derivative nets' homogeneous values, d/du^du d/dv^dv,
   into hull (4 intervals); with du = dv = 0 the projected points' hull too. A polynomial net's weights are 1 exactly (its
   derivatives' 0): not worked, so no rounding's noise reaches the quotient rule. about (may be NULL): the surface's place all of it is
   taken from, a derivative's hull then as wide as the box is large and not as it is far from the origin */
static void en_net(qaws_internal_surface_net const* m, int poly, unsigned int ku, unsigned int kv, double a0, double a1, double b0,
	double b1, unsigned int du, unsigned int dv, double const* about, en_iv* hull, en_iv* proj, int* weight_ok)
{
	en_iv win[EN_MAX * EN_MAX * 4];
	en_weights w;
	double uk[2 * EN_MAX], vk[2 * EN_MAX];
	unsigned int const pu = m->p[0], pv = m->p[1], s = (pv + 1) * 4, nc = poly ? 3u : 4u;
	unsigned int a, b, c, d, qu, qv;
	if (du > pu || dv > pv)
	{
		/* (past the degree: the derivative is 0) */
		for (c = 0; c < 4; c++)
			hull[c] = en_exact(0);
		return;
	}
	for (a = 0; a <= pu; a++)
		for (b = 0; b <= pv; b++)
		{
			double h[4];
			qaws_internal_surface_net_point(m, ku - pu + a, kv - pv + b, h);
			for (c = 0; c < 4; c++)
				win[a * s + b * 4 + c] = en_exact(h[c]);
		}
	for (a = 0; a < 2 * pu; a++)
		uk[a] = (double)m->k[0][ku - pu + 1 + a];
	for (b = 0; b < 2 * pv; b++)
		vk[b] = (double)m->k[1][kv - pv + 1 + b];
	/* the derivative windows: in u along each column, in v along each row; each time the knots lose their ends */
	qu = pu, qv = pv;
	for (d = 0; d < du; d++, qu--)
		for (b = 0; b <= qv; b++)
			en_derive(win + b * 4, s, uk + d, qu, nc);
	for (d = 0; d < dv; d++, qv--)
		for (a = 0; a <= qu; a++)
			en_derive(win + a * s, 4, vk + d, qv, nc);
	/* blossomed over the box: rows (v) then columns (u) */
	en_weigh(&w, vk + dv, qv, b0, b1);
	for (a = 0; a <= qu; a++)
		en_blossom(win + a * s, 4, &w, nc);
	en_weigh(&w, uk + du, qu, a0, a1);
	for (b = 0; b <= qv; b++)
		en_blossom(win + b * 4, s, &w, nc);
	for (a = 0; a <= qu; a++)
		for (b = 0; b <= qv; b++)
		{
			en_iv* h = win + a * s + b * 4;
			if (poly)
				h[3] = en_exact(du || dv ? 0.0 : 1.0);
			for (c = 0; c < 3 && about && !poly; c++)
				h[c] = en_sub(h[c], en_mul(en_exact(about[c]), h[3]));
			for (c = 0; c < 4; c++)
				hull[c] = a == 0 && b == 0 ? h[c] : en_hull(hull[c], h[c]);
			if (proj)
			{
				if (!(h[3].lo > 0))
				{
					*weight_ok = 0;
					continue;
				}
				for (c = 0; c < 3; c++)
				{
					en_iv const x = poly ? h[c] : en_div(h[c], h[3]);
					proj[c] = a == 0 && b == 0 ? x : en_hull(proj[c], x);
				}
			}
		}
}

/* ---- sines and cosines ---- */

/* cos x and sin x of a double: x less the nearest multiple of pi / 2 (pi / 2 a double and what is left of it), then their
   series, whose tail after the terms kept lies in [1/2, 1] of its first one */
static void en_trig_at(double x, en_iv* c, en_iv* s)
{
	double const k = floor(x / 1.5707963267948966 + 0.5), d = fma(-k, 1.5707963267948966, x);
	en_iv rest, r, r2, p, q;
	int i;
	if (!(fabs(k) <= 1e6))
	{
		c->lo = s->lo = -1, c->hi = s->hi = 1;
		return;
	}
	rest.lo = 6.1232339957367e-17, rest.hi = 6.1232339957368e-17;
	r = en_sub(k == 0 ? en_exact(d) : en_out(d, d), en_mul(en_exact(k), rest));
	r2 = en_mul(r, r);
	r2.lo = en_max(r2.lo, 0);
	p.lo = q.lo = 0.5, p.hi = q.hi = 1;
	for (i = 10; i >= 1; i--)
	{
		p = en_sub(en_exact(1), en_div(en_mul(r2, p), en_exact((2.0 * i - 1) * (2 * i))));
		q = en_sub(en_exact(1), en_div(en_mul(r2, q), en_exact((2.0 * i) * (2 * i + 1))));
	}
	q = en_mul(r, q);
	switch ((int)(k - 4 * floor(k / 4)))
	{
	case 0: *c = p, *s = q; break;
	case 1: *c = en_sub(en_exact(0), q), *s = p; break;
	case 2: *c = en_sub(en_exact(0), p), *s = en_sub(en_exact(0), q); break;
	default: *c = q, *s = en_sub(en_exact(0), p); break;
	}
}
/* over an interval: its ends' and, where it holds a multiple of pi / 2 (or passes within rounding of one), 1 or -1 there */
static void en_trig(en_iv x, en_iv* c, en_iv* s)
{
	en_iv c1, s1;
	double k;
	en_trig_at(x.lo, c, s);
	if (x.hi > x.lo)
	{
		en_trig_at(x.hi, &c1, &s1);
		*c = en_hull(*c, c1), *s = en_hull(*s, s1);
	}
	if (!(x.hi - x.lo < 7) || !(fabs(x.lo) < 1e6))
	{
		c->lo = s->lo = -1, c->hi = s->hi = 1;
		return;
	}
	for (k = ceil(x.lo / 1.5707963267948966 - 1e-9); k <= x.hi / 1.5707963267948966 + 1e-9; k++)
	{
		int const m = (int)(k - 4 * floor(k / 4));
		en_iv* const w = m % 2 ? s : c;
		if (m < 2)
			w->hi = 1;
		else
			w->lo = -1;
	}
	c->lo = en_max(c->lo, -1), c->hi = en_min(c->hi, 1);
	s->lo = en_max(s->lo, -1), s->hi = en_min(s->hi, 1);
}

/* ---- surfaces from curves and corners ---- */

static qaws_status en_curve(en_iv* C, int* cut, qaws_curve const* curve, double t0, double t1, unsigned int order);

/* a + x len, a point where the doubles hold it (a box that ends on a joint of the curve does not reach past it) */
static en_iv en_place(double a, double x, en_iv len)
{
	double const p = x * len.lo, t = a + p, q = t - a;
	if (len.lo == len.hi && (x == 0 || fabs(p) > 1e-250) && fma(x, len.lo, -p) == 0 && (a - (t - q)) + (p - q) == 0)
		return en_exact(t);
	return en_add(en_exact(a), en_mul(en_exact(x), len));
}

/* the curve's place and derivatives by a surface's parameter x in [a, b] of [0, 1] running over all its range: slots of its
   dimension, the third derivative with order 3 */
static qaws_status en_along(en_iv* C, int* cut, qaws_curve const* curve, qaws_range r, double a, double b, unsigned int order)
{
	double const lo = (double)r.min_value, hi = (double)r.max_value, l = hi - lo, e = l - hi;
	/* (the range's length a point when the difference is exact) */
	en_iv const len = (hi - (l - e)) + (-lo - e) == 0 ? en_exact(l) : en_sub(en_exact(hi), en_exact(lo));
	en_iv const t0 = en_place(lo, a, len), t1 = en_place(lo, b, len);
	unsigned int const dim = (unsigned int)curve->dimension;
	unsigned int d, i, k;
	qaws_status const st = en_curve(C, cut, curve, a == 0 ? lo : en_min(en_max(t0.lo, lo), hi), b == 1 ? hi : en_max(en_min(t1.hi, hi), lo),
		order);
	for (d = 1; st == QAWS_STATUS_OK && d <= order; d++)
		for (i = 0; i < d; i++)
			for (k = 0; k < dim; k++)
				C[d * dim + k] = en_mul(C[d * dim + k], len);
	return st;
}

/* S and its partials by the surface's formula; the slots' orders in u and v: S, u, v, uu, uv, vv, uuu, uuv, uvv, vvv.
   UNSUPPORTED_OPERATION for a surface without one here */
static qaws_status en_formula(en_iv* S, int* cut, qaws_surface const* surface, double u0, double u1, double v0, double v1, unsigned int order)
{
	static unsigned char const du[10] = { 0, 1, 0, 2, 1, 0, 3, 2, 1, 0 }, dv[10] = { 0, 0, 1, 0, 1, 2, 0, 1, 2, 3 };
	unsigned int const slots = order == 0 ? 1u : order == 1 ? 3u : order == 2 ? 6u : 10u;
	en_iv const one = en_exact(1);
	en_iv u, v;
	unsigned int i, k;
	qaws_status st;
	u.lo = u0, u.hi = u1, v.lo = v0, v.hi = v1;
	*cut = 0;
	if (surface->kind == QAWS_SURFACE_KIND_BILINEAR)
	{
		qaws_surface_bilinear_impl const* m = (qaws_surface_bilinear_impl const*)surface->impl;
		for (k = 0; k < 3; k++)
		{
			en_iv const a = en_exact((double)(&m->p00.x)[k]), b = en_exact((double)(&m->p10.x)[k]);
			en_iv const c = en_exact((double)(&m->p01.x)[k]), d = en_exact((double)(&m->p11.x)[k]);
			en_iv const p = en_sub(b, a), q = en_sub(c, a), w = en_sub(en_sub(d, c), p);
			for (i = 0; i < slots; i++)
				S[3 * i + k] = i == 0 ? en_add(a, en_add(en_mul(u, p), en_mul(v, en_add(q, en_mul(u, w))))) : i == 1 ? en_add(p, en_mul(v, w))
					: i == 2 ? en_add(q, en_mul(u, w)) : i == 4 ? w : en_exact(0);
		}
		return QAWS_STATUS_OK;
	}
	if (surface->kind == QAWS_SURFACE_KIND_EXTRUSION)
	{
		qaws_surface_extrusion_impl const* m = (qaws_surface_extrusion_impl const*)surface->impl;
		unsigned int const dim = m->profile_is_2d ? 2 : 3;
		en_iv C[12];
		st = en_along(C, cut, m->profile, m->prof_range, u0, u1, order);
		if (st != QAWS_STATUS_OK)
			return st;
		for (k = 0; k < 3; k++)
		{
			en_iv const e = en_mul(en_exact((double)(&m->dir.x)[k]), en_exact((double)m->length));
			for (i = 0; i < slots; i++)
				S[3 * i + k] = dv[i] == 0 && k < dim ? C[du[i] * dim + k] : i == 2 ? e : en_exact(0);
			S[k] = en_add(S[k], en_mul(v, e));
		}
		return QAWS_STATUS_OK;
	}
	if (surface->kind == QAWS_SURFACE_KIND_RULED)
	{
		qaws_surface_ruled_impl const* m = (qaws_surface_ruled_impl const*)surface->impl;
		en_iv A[12], B[12];
		int more = 0;
		if (qaws_curve_get_dimension(m->curve_a) != QAWS_DIMENSION_3D || qaws_curve_get_dimension(m->curve_b) != QAWS_DIMENSION_3D)
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		st = en_along(A, cut, m->curve_a, m->range_a, u0, u1, order);
		if (st == QAWS_STATUS_OK)
			st = en_along(B, &more, m->curve_b, m->range_b, u0, u1, order);
		if (st != QAWS_STATUS_OK)
			return st;
		*cut |= more;
		for (i = 0; i < slots; i++)
			for (k = 0; k < 3; k++)
			{
				en_iv const a = A[3 * du[i] + k], b = B[3 * du[i] + k];
				S[3 * i + k] = dv[i] == 0 ? en_add(en_mul(en_sub(one, v), a), en_mul(v, b)) : dv[i] == 1 ? en_sub(b, a) : en_exact(0);
			}
		return QAWS_STATUS_OK;
	}
	if (surface->kind == QAWS_SURFACE_KIND_REVOLUTION)
	{
		qaws_surface_revolution_impl const* m = (qaws_surface_revolution_impl const*)surface->impl;
		en_iv const w = en_exact((double)m->angle);
		en_iv C[8], c, s, e[4][3], f = one;
		st = en_along(C, cut, m->profile, m->prof_range, v0, v1, order);
		if (st != QAWS_STATUS_OK)
			return st;
		en_trig(en_mul(u, w), &c, &s);
		for (i = 0; i < 4; i++, f = en_mul(f, w))
			for (k = 0; k < 3; k++)
			{
				/* (the turn's derivatives: e, then a quarter further each time) */
				en_iv const x = en_exact((double)(&m->X_axis.x)[k]), y = en_exact((double)(&m->Y_axis.x)[k]);
				en_iv const g = i % 2 ? en_sub(en_mul(c, y), en_mul(s, x)) : en_add(en_mul(c, x), en_mul(s, y));
				e[i][k] = en_mul(f, i < 2 ? g : en_sub(en_exact(0), g));
			}
		for (i = 0; i < slots; i++)
			for (k = 0; k < 3; k++)
			{
				S[3 * i + k] = en_mul(C[2 * dv[i]], e[du[i]][k]);
				if (du[i] == 0)
					S[3 * i + k] = en_add(S[3 * i + k], en_mul(C[2 * dv[i] + 1], en_exact((double)(&m->Z_axis.x)[k])));
				if (i == 0)
					S[k] = en_add(S[k], en_exact((double)(&m->origin.x)[k]));
			}
		return QAWS_STATUS_OK;
	}
	if (surface->kind == QAWS_SURFACE_KIND_TRANSFORMED)
	{
		qaws_surface_transformed_impl const* m = (qaws_surface_transformed_impl const*)surface->impl;
		double lo[30], hi[30];
		unsigned int j;
		st = qaws_surface_enclose(lo, hi, m->base, u0, u1, v0, v1, order);
		if (st != QAWS_STATUS_OK)
			return st;
		*cut = order == 3 && !isfinite(lo[18]);
		for (i = 0; i < slots; i++)
			for (k = 0; k < 3; k++)
			{
				en_iv a = i ? en_exact(0) : en_exact(m->t[k]);
				for (j = 0; j < 3 && !(i >= 6 && *cut); j++)
				{
					en_iv x;
					x.lo = lo[3 * i + j], x.hi = hi[3 * i + j];
					a = en_add(a, en_mul(en_exact(m->m[3 * k + j]), x));
				}
				S[3 * i + k] = a;
			}
		return QAWS_STATUS_OK;
	}
	if (qaws_internal_surface_is_primitive(surface))
	{
		qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
		en_iv const zero = en_exact(0), R = en_exact((double)m->radius), q = en_exact((double)m->second);
		en_iv r[4], h[4], c, s;
		if (surface->kind == QAWS_SURFACE_KIND_PLANE)
		{
			for (k = 0; k < 3; k++)
			{
				en_iv const x = en_exact((double)(&m->x.x)[k]), y = en_exact((double)(&m->y.x)[k]);
				for (i = 0; i < slots; i++)
					S[3 * i + k] = i == 0 ? en_add(en_exact((double)(&m->origin.x)[k]), en_add(en_mul(u, x), en_mul(v, y))) : i == 1 ? x : i == 2 ? y : zero;
			}
			return QAWS_STATUS_OK;
		}
		/* the profile (r, h) and its derivatives by v: a line, or an arc round (the ring's radius, 0) */
		if (surface->kind == QAWS_SURFACE_KIND_SPHERE || surface->kind == QAWS_SURFACE_KIND_TORUS)
		{
			int const torus = surface->kind == QAWS_SURFACE_KIND_TORUS;
			en_trig(v, &c, &s);
			h[1] = en_mul(torus ? q : R, c), h[0] = en_mul(torus ? q : R, s);
			h[2] = en_sub(zero, h[0]), h[3] = en_sub(zero, h[1]);
			r[0] = torus ? en_add(R, h[1]) : h[1];
			r[1] = h[2], r[2] = h[3], r[3] = h[0];
		}
		else
		{
			r[0] = en_add(R, en_mul(q, v)), r[1] = q, r[2] = r[3] = zero;
			h[0] = v, h[1] = one, h[2] = h[3] = zero;
		}
		en_trig(u, &c, &s);
		for (k = 0; k < 3; k++)
		{
			en_iv const x = en_exact((double)(&m->x.x)[k]), y = en_exact((double)(&m->y.x)[k]), z = en_exact((double)(&m->z.x)[k]);
			en_iv const e0 = en_add(en_mul(c, x), en_mul(s, y)), e1 = en_sub(en_mul(c, y), en_mul(s, x));
			for (i = 0; i < slots; i++)
			{
				en_iv const g = en_mul(r[dv[i]], du[i] % 2 ? e1 : e0);
				S[3 * i + k] = du[i] < 2 ? g : en_sub(zero, g);
				if (du[i] == 0)
					S[3 * i + k] = en_add(S[3 * i + k], en_mul(h[dv[i]], z));
			}
			S[k] = en_add(S[k], en_exact((double)(&m->origin.x)[k]));
		}
		return QAWS_STATUS_OK;
	}
	return QAWS_STATUS_UNSUPPORTED_OPERATION;
}

qaws_status qaws_surface_enclose(double* out_lo, double* out_hi, qaws_surface const* surface, double u0, double u1, double v0, double v1,
	unsigned int order)
{
	qaws_internal_surface_net m;
	qaws_range ur, vr;
	unsigned int ku, kv, c, q, any = 0;
	int poly;
	en_iv acc[30];
	int weight_ok = 1;
	unsigned int const count = order == 0 ? 3u : order == 1 ? 9u : order == 2 ? 18u : 30u;
	if (!out_lo || !out_hi || !surface || order > 3 || !(u0 <= u1) || !(v0 <= v1) || !isfinite(u0) || !isfinite(u1) || !isfinite(v0)
		|| !isfinite(v1))
		return QAWS_STATUS_INVALID_ARGUMENT;
	ur = qaws_surface_get_u_range(surface);
	vr = qaws_surface_get_v_range(surface);
	if (u0 < (double)ur.min_value || u1 > (double)ur.max_value || v0 < (double)vr.min_value || v1 > (double)vr.max_value)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!qaws_internal_surface_net_init(surface, &m))
	{
		int cut;
		qaws_status const st = en_formula(acc, &cut, surface, u0, u1, v0, v1, order);
		for (q = 0; q < count && st == QAWS_STATUS_OK; q++)
			out_lo[q] = q >= 18 && cut ? -INFINITY : acc[q].lo, out_hi[q] = q >= 18 && cut ? INFINITY : acc[q].hi;
		return st;
	}
	poly = m.cp && !m.w;
	for (ku = m.p[0]; ku < m.n[0]; ku++)
	{
		double const ka = (double)m.k[0][ku], kb = (double)m.k[0][ku + 1], a0 = en_max(u0, ka), a1 = en_min(u1, kb);
		if (!(kb > ka) || a0 > a1)
			continue;
		for (kv = m.p[1]; kv < m.n[1]; kv++)
		{
			double const la = (double)m.k[1][kv], lb = (double)m.k[1][kv + 1], b0 = en_max(v0, la), b1 = en_min(v1, lb);
			en_iv base[4], proj[3], X[9][4], S[30], P[3], W;
			double about[3];
			if (!(lb > la) || b0 > b1)
				continue;
			en_net(&m, poly, ku, kv, a0, a1, b0, b1, 0, 0, NULL, base, proj, &weight_ok);
			if (!weight_ok || !(base[3].lo > 0))
				return QAWS_STATUS_NUMERICAL_FAILURE;
			W = base[3];
			for (c = 0; c < 3; c++)
			{
				/* (P: the surface less a place of its own) */
				S[c] = P[c] = proj[c];
				about[c] = 0.5 * proj[c].lo + 0.5 * proj[c].hi;
				if (!poly)
					P[c] = en_sub(proj[c], en_exact(about[c]));
			}
			if (order >= 1)
			{
				/* X = P W: S_u = (X_u - P W_u) / W, S_v likewise */
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 1, 0, about, X[0], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 0, 1, about, X[1], NULL, NULL);
				for (c = 0; c < 3; c++)
				{
					S[3 + c] = en_div(en_sub(X[0][c], en_mul(P[c], X[0][3])), W);
					S[6 + c] = en_div(en_sub(X[1][c], en_mul(P[c], X[1][3])), W);
				}
			}
			if (order >= 2)
			{
				/* X_uu = S_uu W + 2 S_u W_u + S W_uu; X_uv = S_uv W + S_u W_v + S_v W_u + S W_uv */
				en_iv const two = en_exact(2);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 2, 0, about, X[2], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 1, 1, about, X[3], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 0, 2, about, X[4], NULL, NULL);
				for (c = 0; c < 3; c++)
				{
					en_iv const su = S[3 + c], sv = S[6 + c], s0 = P[c];
					S[9 + c] = en_div(en_sub(en_sub(X[2][c], en_mul(two, en_mul(su, X[0][3]))), en_mul(s0, X[2][3])), W);
					S[12 + c] = en_div(en_sub(en_sub(en_sub(X[3][c], en_mul(su, X[1][3])), en_mul(sv, X[0][3])), en_mul(s0, X[3][3])), W);
					S[15 + c] = en_div(en_sub(en_sub(X[4][c], en_mul(two, en_mul(sv, X[1][3]))), en_mul(s0, X[4][3])), W);
				}
			}
			if (order >= 3)
			{
				/* X_uuu = S_uuu W + 3 S_uu W_u + 3 S_u W_uu + S W_uuu;
				   X_uuv = S_uuv W + S_uu W_v + 2 S_uv W_u + 2 S_u W_uv + S_v W_uu + S W_uuv; X_uvv and X_vvv alike */
				en_iv const two = en_exact(2), three = en_exact(3);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 3, 0, about, X[5], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 2, 1, about, X[6], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 1, 2, about, X[7], NULL, NULL);
				en_net(&m, poly, ku, kv, a0, a1, b0, b1, 0, 3, about, X[8], NULL, NULL);
				for (c = 0; c < 3; c++)
				{
					en_iv const s0 = P[c], su = S[3 + c], sv = S[6 + c], suu = S[9 + c], suv = S[12 + c], svv = S[15 + c];
					en_iv const Wu = X[0][3], Wv = X[1][3], Wuu = X[2][3], Wuv = X[3][3], Wvv = X[4][3];
					en_iv r;
					r = en_sub(en_sub(X[5][c], en_mul(three, en_mul(suu, Wu))), en_mul(three, en_mul(su, Wuu)));
					S[18 + c] = en_div(en_sub(r, en_mul(s0, X[5][3])), W);
					r = en_sub(en_sub(en_sub(X[6][c], en_mul(suu, Wv)), en_mul(two, en_mul(suv, Wu))), en_mul(two, en_mul(su, Wuv)));
					S[21 + c] = en_div(en_sub(en_sub(r, en_mul(sv, Wuu)), en_mul(s0, X[6][3])), W);
					r = en_sub(en_sub(en_sub(X[7][c], en_mul(svv, Wu)), en_mul(two, en_mul(suv, Wv))), en_mul(two, en_mul(sv, Wuv)));
					S[24 + c] = en_div(en_sub(en_sub(r, en_mul(su, Wvv)), en_mul(s0, X[7][3])), W);
					r = en_sub(en_sub(X[8][c], en_mul(three, en_mul(svv, Wv))), en_mul(three, en_mul(sv, Wvv)));
					S[27 + c] = en_div(en_sub(r, en_mul(s0, X[8][3])), W);
				}
			}
			for (q = 0; q < count; q++)
				acc[q] = any ? en_hull(acc[q], S[q]) : S[q];
			any = 1;
		}
	}
	if (!any)
		return QAWS_STATUS_INVALID_ARGUMENT;
	/* the third derivatives over a knot line inside the box across which S is not C2 (multiplicity past the degree less 2):
	   the second derivatives jump there, so no bound holds them over the box - unbounded */
	if (order >= 3)
	{
		unsigned int d, j, i, cut = 0;
		for (d = 0; d < 2 && !cut; d++)
		{
			double const a = d ? v0 : u0, b = d ? v1 : u1;
			for (j = m.p[d] + 1; j < m.n[d] && !cut; j++)
			{
				double const kk = (double)m.k[d][j];
				int mult = 0;
				if (!(kk > a && kk < b))
					continue;
				for (i = 0; i < m.n[d] + m.p[d] + 1; i++)
					mult += (double)m.k[d][i] == kk;
				cut = mult > (int)m.p[d] - 2;
			}
		}
		for (q = 18; cut && q < 30; q++)
			acc[q].lo = -INFINITY, acc[q].hi = INFINITY;
	}
	for (q = 0; q < count; q++)
	{
		out_lo[q] = acc[q].lo;
		out_hi[q] = acc[q].hi;
	}
	return QAWS_STATUS_OK;
}

/* ---- curves ---- */

/* span s of a curve as a window of homogeneous points (4 intervals each, dim + 1 of them used, the weight last) and its
   2p knots: the Bezier and spline families through their B-spline windows; a Hermite span its Bezier points (3 p0,
   3 p0 + m0, 3 p1 - m1, 3 p1) / 3 and a uniform Catmull-Rom span's (6 q1, 6 q1 + q2 - q0, 6 q2 - q3 + q1, 6 q2) / 6, in
   intervals, over the span */
static int en_curve_window(qaws_curve const* c, unsigned int s, unsigned int* p, en_iv* win, double* uk)
{
	unsigned int const dim = (unsigned int)c->dimension, h = dim + 1;
	unsigned int i, j, k;
	if (c->kind == QAWS_CURVE_KIND_HERMITE || c->kind == QAWS_CURVE_KIND_CATMULL_ROM)
	{
		double const ta = (double)c->span_boundaries[s], tb = (double)c->span_boundaries[s + 1];
		en_iv const three = en_exact(3), six = en_exact(6);
		for (k = 0; k < dim; k++)
		{
			en_iv b[4];
			if (c->kind == QAWS_CURVE_KIND_HERMITE)
			{
				qaws_hermite_impl const* m = (qaws_hermite_impl const*)c->impl;
				en_iv const p0 = en_exact((double)m->points[s * dim + k]), p1 = en_exact((double)m->points[(s + 1) * dim + k]);
				en_iv const m0 = en_exact((double)m->tangents[s * dim + k]), m1 = en_exact((double)m->tangents[(s + 1) * dim + k]);
				b[0] = p0, b[3] = p1;
				b[1] = en_div(en_add(en_mul(three, p0), m0), three);
				b[2] = en_div(en_sub(en_mul(three, p1), m1), three);
			}
			else
			{
				qaws_catmull_rom_impl const* m = (qaws_catmull_rom_impl const*)c->impl;
				unsigned int const n = m->control_point_count, b0 = m->closed ? s + n - 1 : s;
				en_iv q[4];
				if (m->parameterization != QAWS_PARAMETERIZATION_UNIFORM || n < 2)
					return 0;
				for (j = 0; j < 4; j++)
					q[j] = en_exact((double)m->control_points[((b0 + j) % n) * dim + k]);
				b[0] = q[1], b[3] = q[2];
				b[1] = en_div(en_sub(en_add(en_mul(six, q[1]), q[2]), q[0]), six);
				b[2] = en_div(en_add(en_sub(en_mul(six, q[2]), q[3]), q[1]), six);
			}
			for (j = 0; j < 4; j++)
				win[j * 4 + k] = b[j];
		}
		for (j = 0; j < 4; j++)
			win[j * 4 + dim] = en_exact(1);
		for (j = 0; j < 6; j++)
			uk[j] = j < 3 ? ta : tb;
		*p = 3;
		return 1;
	}
	{
		double w[EN_MAX * 4], kn[2 * EN_MAX];
		if (c->degree >= EN_MAX || !qaws_internal_curve_window(c, s, p, w, kn))
			return 0;
		for (j = 0; j <= *p; j++)
			for (i = 0; i < h; i++)
				win[j * 4 + i] = en_exact(w[j * h + i]);
		for (j = 0; j < 2 * *p; j++)
			uk[j] = kn[j];
		return 1;
	}
}

/* arc span s: centre + radius (cos a X + sin a Y), a from the span's first angle to its last evenly in t */
static void en_arc(en_iv* C, qaws_curve const* curve, unsigned int s, double t0, double t1, unsigned int order)
{
	qaws_arc_segment const* g = ((qaws_arc_impl const*)curve->impl)->segments + s;
	unsigned int const dim = (unsigned int)curve->dimension;
	double const ta = (double)curve->span_boundaries[s], tb = (double)curve->span_boundaries[s + 1];
	en_iv const a0 = en_exact((double)g->angle_start), r = en_exact((double)g->radius);
	en_iv const w = en_div(en_sub(en_exact((double)g->angle_end), a0), en_sub(en_exact(tb), en_exact(ta)));
	en_iv t, c, n, f = r;
	unsigned int d, k;
	t.lo = t0, t.hi = t1;
	en_trig(en_add(a0, en_mul(en_sub(t, en_exact(ta)), w)), &c, &n);
	for (d = 0; d <= order; d++, f = en_mul(f, w))
		for (k = 0; k < dim; k++)
		{
			en_iv const x = en_exact(dim == 2 ? (double)(k == 0) : (double)g->axis_u[k]), y = en_exact(dim == 2 ? (double)(k == 1) : (double)g->axis_v[k]);
			en_iv const e = en_mul(f, d % 2 ? en_sub(en_mul(c, y), en_mul(n, x)) : en_add(en_mul(c, x), en_mul(n, y)));
			C[d * dim + k] = d == 0 ? en_add(en_exact((double)g->center[k]), e) : d == 1 ? e : en_sub(en_exact(0), e);
		}
}

/* a composite's segment, its own range run over [ta, tb] evenly, over [a0, a1] */
static qaws_status en_segment(en_iv* C, int* cut, qaws_curve const* g, double ta, double tb, double a0, double a1, unsigned int order)
{
	qaws_range const r = qaws_curve_get_parameter_range(g);
	double const lo = (double)r.min_value, hi = (double)r.max_value;
	en_iv const w = en_div(en_sub(en_exact(hi), en_exact(lo)), en_sub(en_exact(tb), en_exact(ta)));
	int const same = lo == ta && hi == tb;
	en_iv const x0 = same ? en_exact(a0) : a0 == ta ? en_exact(lo) : en_add(en_exact(lo), en_mul(en_sub(en_exact(a0), en_exact(ta)), w));
	en_iv const x1 = same ? en_exact(a1) : a1 == tb ? en_exact(hi) : en_add(en_exact(lo), en_mul(en_sub(en_exact(a1), en_exact(ta)), w));
	qaws_status const st = en_curve(C, cut, g, en_min(en_max(x0.lo, lo), hi), en_max(en_min(x1.hi, hi), lo), order);
	unsigned int d, i, k;
	for (d = 1; st == QAWS_STATUS_OK && !same && d <= order; d++)
		for (i = 0; i < d; i++)
			for (k = 0; k < (unsigned int)g->dimension; k++)
				C[d * (unsigned int)g->dimension + k] = en_mul(C[d * (unsigned int)g->dimension + k], w);
	return st;
}

/* C and its derivatives up to the third over [t0, t1], in slots of its dimension; *cut (may be NULL): a joint of spans
   inside, across which C may not be C2 */
static qaws_status en_curve(en_iv* out, int* cut, qaws_curve const* curve, double t0, double t1, unsigned int order)
{
	qaws_range r;
	unsigned int dim, s, any = 0, q, c, d;
	en_iv* const acc = out;
	if (cut)
		*cut = 0;
	if (!curve || !(t0 <= t1) || !isfinite(t0) || !isfinite(t1))
		return QAWS_STATUS_INVALID_ARGUMENT;
	r = qaws_curve_get_parameter_range(curve);
	if (t0 < (double)r.min_value || t1 > (double)r.max_value)
		return QAWS_STATUS_INVALID_ARGUMENT;
	dim = (unsigned int)curve->dimension;
	if (dim < 1 || dim > 3)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	/* from the first span that reaches t0 */
	for (s = 0, d = curve->span_count; s < d;)
	{
		unsigned int const m = s + (d - s) / 2;
		if ((double)curve->span_boundaries[m + 1] < t0)
			s = m + 1;
		else
			d = m;
	}
	for (; s < curve->span_count && (double)curve->span_boundaries[s] <= t1; s++)
	{
		double const ta = (double)curve->span_boundaries[s], tb = (double)curve->span_boundaries[s + 1], a0 = fmax(t0, ta), a1 = fmin(t1, tb);
		en_iv win[EN_MAX * 4], X[4][4], C[12], P[3], W;
		double about[3] = { 0, 0, 0 };
		double uk[2 * EN_MAX];
		unsigned int p, nc;
		int poly = 1;
		if (!(tb > ta) || a0 > a1)
			continue;
		if (curve->kind == QAWS_CURVE_KIND_ARC || curve->kind == QAWS_CURVE_KIND_COMPOSITE)
		{
			int inner = 0;
			qaws_status st = QAWS_STATUS_OK;
			if (curve->kind == QAWS_CURVE_KIND_ARC)
				en_arc(C, curve, s, a0, a1, order);
			else
				st = en_segment(C, &inner, ((qaws_composite_impl const*)curve->impl)->segments[s], ta, tb, a0, a1, order);
			if (st != QAWS_STATUS_OK)
				return st;
			if (cut)
				*cut |= inner || (ta > t0 && ta < t1);
			for (q = 0; q < (order + 1) * dim; q++)
				acc[q] = any ? en_hull(acc[q], C[q]) : C[q];
			any = 1;
			continue;
		}
		if (!en_curve_window(curve, s, &p, win, uk))
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		if (cut && ta > t0 && ta < t1)
		{
			for (q = 0, c = 0; q < p; q++)
				c += uk[q] == ta;
			*cut |= c + 2 > p;
		}
		for (q = 0; q <= p; q++)
			poly = poly && win[q * 4 + dim].lo == 1 && win[q * 4 + dim].hi == 1;
		nc = poly ? dim : dim + 1;
		for (d = 0; d <= order; d++)
		{
			en_iv w2[EN_MAX * 4];
			en_weights wt;
			unsigned int qd = p, i;
			if (d > p)
			{
				for (c = 0; c < 4; c++)
					X[d][c] = en_exact(0);
				continue;
			}
			memcpy(w2, win, sizeof(en_iv) * 4 * (p + 1));
			for (i = 0; i < d; i++, qd--)
				en_derive(w2, 4, uk + i, qd, nc);
			en_weigh(&wt, uk + d, qd, a0, a1);
			en_blossom(w2, 4, &wt, nc);
			if (poly)
				for (i = 0; i <= qd; i++)
					w2[i * 4 + dim] = en_exact(d ? 0.0 : 1.0);
			for (i = 0; i <= qd && d && !poly; i++)
				for (c = 0; c < dim; c++)
					w2[i * 4 + c] = en_sub(w2[i * 4 + c], en_mul(en_exact(about[c]), w2[i * 4 + dim]));
			for (i = 0; i <= qd; i++)
				for (c = 0; c <= dim; c++)
					X[d][c] = i == 0 ? w2[c] : en_hull(X[d][c], w2[i * 4 + c]);
			if (d == 0)
				for (i = 0; i <= qd; i++)
				{
					if (!poly && !(w2[i * 4 + dim].lo > 0))
						return QAWS_STATUS_NUMERICAL_FAILURE;
					for (c = 0; c < dim; c++)
					{
						en_iv const x = poly ? w2[i * 4 + c] : en_div(w2[i * 4 + c], w2[i * 4 + dim]);
						C[c] = i == 0 ? x : en_hull(C[c], x);
					}
				}
			/* (P: the curve less a place of its own, which its derivatives are worked from) */
			for (c = 0; d == 0 && c < dim; c++)
				about[c] = 0.5 * C[c].lo + 0.5 * C[c].hi, P[c] = poly ? C[c] : en_sub(C[c], en_exact(about[c]));
		}
		W = X[0][dim];
		if (!(W.lo > 0))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		/* X = P W: C' = (X' - P W') / W, C'' = (X'' - 2 C' W' - P W'') / W, C''' = (X''' - 3 C'' W' - 3 C' W'' - P W''') / W */
		for (c = 0; order >= 1 && c < dim; c++)
			C[dim + c] = poly ? X[1][c] : en_div(en_sub(X[1][c], en_mul(P[c], X[1][dim])), W);
		for (c = 0; order >= 2 && c < dim; c++)
			C[2 * dim + c] = poly ? X[2][c]
				: en_div(en_sub(en_sub(X[2][c], en_mul(en_exact(2), en_mul(C[dim + c], X[1][dim]))), en_mul(P[c], X[2][dim])), W);
		for (c = 0; order >= 3 && c < dim; c++)
		{
			en_iv const e = en_add(en_mul(C[2 * dim + c], X[1][dim]), en_mul(C[dim + c], X[2][dim]));
			C[3 * dim + c] = poly ? X[3][c] : en_div(en_sub(en_sub(X[3][c], en_mul(en_exact(3), e)), en_mul(P[c], X[3][dim])), W);
		}
		for (q = 0; q < (order + 1) * dim; q++)
			acc[q] = any ? en_hull(acc[q], C[q]) : C[q];
		any = 1;
	}
	return any ? QAWS_STATUS_OK : QAWS_STATUS_INVALID_ARGUMENT;
}

qaws_status qaws_curve_enclose(double* out_lo, double* out_hi, qaws_curve const* curve, double t0, double t1, unsigned int order)
{
	en_iv C[12];
	unsigned int q;
	int cut;
	qaws_status st;
	if (!out_lo || !out_hi || !curve || order > 3)
		return QAWS_STATUS_INVALID_ARGUMENT;
	st = en_curve(C, &cut, curve, t0, t1, order);
	for (q = 0; st == QAWS_STATUS_OK && q < (order + 1) * (unsigned int)curve->dimension; q++)
	{
		int const wild = cut && q >= 3 * (unsigned int)curve->dimension;
		out_lo[q] = wild ? -INFINITY : C[q].lo, out_hi[q] = wild ? INFINITY : C[q].hi;
	}
	return st;
}
