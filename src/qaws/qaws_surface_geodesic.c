/*
 * Geodesics and curves on surfaces (qaws_surface_region.h).
 *
 * The geodesic equation, by arc length s, in the state y = (u, v, u', v'):
 *     u'' = -(G1_11 u'^2 + 2 G1_12 u' v' + G1_22 v'^2),
 *     v'' = -(G2_11 u'^2 + 2 G2_12 u' v' + G2_22 v'^2),
 * with G^k_ij from g^-1 (S_u . S_ij, S_v . S_ij). Integrated by the
 * Dormand-Prince 5(4) pair with error control. A path is kept as a cubic
 * Hermite spline in (u, v) through equal arc-length steps (positions and
 * velocities, exact at the nodes), the steps halved until the spline's
 * midpoints are within the tolerance of the solution.
 */
#include "qaws_platform.h"
#include "qaws_surface_region.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface.h"
#include "qaws_diff.h"
#include "qaws_curve.h"
#include "qaws_hermite.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_operations.h"
#include "internal/qaws_internal_surface_region.h"
#include "internal/qaws_internal_parallel.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define SG_PI 3.14159265358979323846

/* ------------------------------------------------------------------------ */
/*  The surface's metric                                                    */
/* ------------------------------------------------------------------------ */

typedef qaws_internal_sg_ctx sg_ctx;

struct qaws_surface_curve
{
	qaws_surface const* s;
	qaws_surface_curve_kind kind;
	qaws_curve* uv;
	double length;
	double a[2], b[2];          /* geodesic: its ends */
	double centre[2], radius, angle0, angle1;   /* arc */
	sg_ctx ctx;                 /* the surface's domain and closed directions */
};

static double sg_wrap(double x, double x0, double p)
{
	double t;
	if (p <= 0)
		return x;
	t = fmod(x - x0, p);
	if (t < 0) t += p;
	return x0 + t;
}

static qaws_status sg_eval(sg_ctx const* c, double u, double v, unsigned int flags, qaws_surface_eval_result* r)
{
	return qaws_surface_evaluate(r, c->s, (qaws_scalar)sg_wrap(u, c->u0, c->pu), (qaws_scalar)sg_wrap(v, c->v0, c->pv), flags);
}

static double sg_dot(qaws_vec3 a, qaws_vec3 b)
{
	return (double)a.x * b.x + (double)a.y * b.y + (double)a.z * b.z;
}

/* g = {E, F, G}, gam = {G1_11, G1_12, G1_22, G2_11, G2_12, G2_22} */
static qaws_status sg_metric(sg_ctx const* c, double u, double v, double* g, double* gam)
{
	qaws_surface_eval_result r;
	double E, F, G, det;
	qaws_status st;
	if (c->pu <= 0 && (u < c->u0 - 1e-9 * (c->u1 - c->u0) || u > c->u1 + 1e-9 * (c->u1 - c->u0)))
		return QAWS_STATUS_OUT_OF_RANGE;
	if (c->pv <= 0 && (v < c->v0 - 1e-9 * (c->v1 - c->v0) || v > c->v1 + 1e-9 * (c->v1 - c->v0)))
		return QAWS_STATUS_OUT_OF_RANGE;
	st = sg_eval(c, u, v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | (gam ? QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV : 0), &r);
	if (st != QAWS_STATUS_OK)
		return st;
	E = sg_dot(r.du, r.du); F = sg_dot(r.du, r.dv); G = sg_dot(r.dv, r.dv);
	det = E * G - F * F;
	if (!(det > 1e-24 * (E + G) * (E + G)) || !(E > 0) || !(G > 0))
		return QAWS_STATUS_NUMERICAL_FAILURE;
	if (g) { g[0] = E; g[1] = F; g[2] = G; }
	if (gam)
	{
		qaws_vec3 const* sij[3];
		unsigned int k;
		sij[0] = &r.duu; sij[1] = &r.duv; sij[2] = &r.dvv;
		for (k = 0; k < 3; k++)
		{
			double a = sg_dot(r.du, *sij[k]), b = sg_dot(r.dv, *sij[k]);
			gam[k] = (G * a - F * b) / det;
			gam[3 + k] = (E * b - F * a) / det;
		}
	}
	return QAWS_STATUS_OK;
}

static qaws_status sg_init(sg_ctx* c, qaws_surface const* s, double tol)
{
	qaws_range ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
	double size = 0, lo[3] = { 1e300, 1e300, 1e300 }, hi[3] = { -1e300, -1e300, -1e300 };
	unsigned int i, j, k, cu = 1, cv = 1;
	memset(c, 0, sizeof(*c));
	c->s = s;
	c->u0 = (double)ru.min_value; c->u1 = (double)ru.max_value;
	c->v0 = (double)rv.min_value; c->v1 = (double)rv.max_value;
	if (!(c->u1 > c->u0) || !(c->v1 > c->v0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	c->diag = hypot(c->u1 - c->u0, c->v1 - c->v0);
#if QAWS_SCALAR_IS_FLOAT
	c->tol = (tol > 0 ? tol : 1e-5) * c->diag;
#else
	c->tol = (tol > 0 ? tol : 1e-10) * c->diag;
#endif
	/* the size, then closed directions: opposite edges on one another */
	for (i = 0; i <= 6; i++)
		for (j = 0; j <= 6; j++)
		{
			qaws_surface_eval_result r;
			if (qaws_surface_evaluate(&r, s, (qaws_scalar)(c->u0 + (c->u1 - c->u0) * i / 6),
				(qaws_scalar)(c->v0 + (c->v1 - c->v0) * j / 6), QAWS_SURFACE_EVAL_POSITION) != QAWS_STATUS_OK)
				continue;
			if (r.position.x < lo[0]) lo[0] = r.position.x;
			if (r.position.y < lo[1]) lo[1] = r.position.y;
			if (r.position.z < lo[2]) lo[2] = r.position.z;
			if (r.position.x > hi[0]) hi[0] = r.position.x;
			if (r.position.y > hi[1]) hi[1] = r.position.y;
			if (r.position.z > hi[2]) hi[2] = r.position.z;
		}
	for (k = 0; k < 3; k++) size += (hi[k] - lo[k]) * (hi[k] - lo[k]);
	size = sqrt(size);
	for (i = 1; i < 8; i++)
	{
		qaws_surface_eval_result a, b;
		double t = (double)i / 8;
#if QAWS_SCALAR_IS_FLOAT
		double close = 1e-5 * size;
#else
		double close = 1e-9 * size;
#endif
		qaws_surface_evaluate(&a, s, ru.min_value, (qaws_scalar)(c->v0 + (c->v1 - c->v0) * t), QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&b, s, ru.max_value, (qaws_scalar)(c->v0 + (c->v1 - c->v0) * t), QAWS_SURFACE_EVAL_POSITION);
		if (sqrt((a.position.x - b.position.x) * (a.position.x - b.position.x) + (a.position.y - b.position.y) * (a.position.y - b.position.y) +
			(a.position.z - b.position.z) * (a.position.z - b.position.z)) > close)
			cu = 0;
		qaws_surface_evaluate(&a, s, (qaws_scalar)(c->u0 + (c->u1 - c->u0) * t), rv.min_value, QAWS_SURFACE_EVAL_POSITION);
		qaws_surface_evaluate(&b, s, (qaws_scalar)(c->u0 + (c->u1 - c->u0) * t), rv.max_value, QAWS_SURFACE_EVAL_POSITION);
		if (sqrt((a.position.x - b.position.x) * (a.position.x - b.position.x) + (a.position.y - b.position.y) * (a.position.y - b.position.y) +
			(a.position.z - b.position.z) * (a.position.z - b.position.z)) > close)
			cv = 0;
	}
	if (cu) c->pu = c->u1 - c->u0;
	if (cv) c->pv = c->v1 - c->v0;
	/* the knot lines (none read: a Bezier patch, or a family without knots) */
	for (k = 0; k < 2; k++)
	{
		qaws_scalar kn[512];
		unsigned int n = 0, q;
		double const lo2 = k ? c->v0 : c->u0, hi2 = k ? c->v1 : c->u1;
		if ((k ? c->pv : c->pu) > 0)
			c->lines[k][c->nlines[k]++] = lo2;
		if (qaws_surface_read_field(kn, &n, s, 512, k ? QAWS_FIELD_V_KNOTS : QAWS_FIELD_U_KNOTS) != QAWS_STATUS_OK)
			n = 0;
		for (q = 0; q < n && c->nlines[k] < QAWS_INTERNAL_SG_KNOTS; q++)
		{
			double const x = (double)kn[q];
			if (x > lo2 && x < hi2 && (c->nlines[k] == 0 || x > c->lines[k][c->nlines[k] - 1]))
				c->lines[k][c->nlines[k]++] = x;
		}
	}
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  The geodesic equation                                                   */
/* ------------------------------------------------------------------------ */

static qaws_status sg_rhs(sg_ctx const* c, double const* y, double* dy)
{
	double gam[6];
	qaws_status st = sg_metric(c, y[0], y[1], NULL, gam);
	if (st != QAWS_STATUS_OK)
		return st;
	dy[0] = y[2];
	dy[1] = y[3];
	dy[2] = -(gam[0] * y[2] * y[2] + 2 * gam[1] * y[2] * y[3] + gam[2] * y[3] * y[3]);
	dy[3] = -(gam[3] * y[2] * y[2] + 2 * gam[4] * y[2] * y[3] + gam[5] * y[3] * y[3]);
	return QAWS_STATUS_OK;
}

/* the arc length from x along direction d (0: u, 1: v) at the rate vel (d x / d s) to the next knot line past it, if any
   (a closed direction's lines repeat each period) */
static int sg_line_ahead(sg_ctx const* c, unsigned int d, double x, double vel, double* out, double* out_line)
{
	double const P = d ? c->pv : c->pu, lo = d ? c->v0 : c->u0, eps = 1e-12 * ((d ? c->v1 - c->v0 : c->u1 - c->u0));
	double best = HUGE_VAL;
	unsigned int i;
	int m, m0;
	if (!(fabs(vel) > 0) || c->nlines[d] == 0)
		return 0;
	m0 = P > 0 ? (int)floor((x - lo) / P) : 0;
	for (m = P > 0 ? m0 - 1 : 0; m <= (P > 0 ? m0 + 1 : 0); m++)
		for (i = 0; i < c->nlines[d]; i++)
		{
			double const line = c->lines[d][i] + m * P, s = (line - x) / vel;
			if (s > 0 && fabs(line - x) > eps && s < best)
				best = s, *out_line = line;
		}
	if (!(best < HUGE_VAL))
		return 0;
	*out = best;
	return 1;
}

/* the knot span a step from x moving along sig (+1, -1) runs in, direction d: between the line at or behind x and the next
   ahead, narrowed by a few roundings of the evaluation (so neither end is evaluated on, or past, its line) */
static void sg_span(sg_ctx const* c, unsigned int d, double x, double sig, double* lo, double* hi)
{
	double const P = d ? c->pv : c->pu, base = d ? c->v0 : c->u0, range = d ? c->v1 - c->v0 : c->u1 - c->u0;
	double const eps = 1e-12 * range, del = (QAWS_SCALAR_IS_FLOAT ? 2e-7 : 1e-12) * range;
	double behind = -HUGE_VAL * sig, ahead = HUGE_VAL * sig;
	unsigned int i;
	int m, m0 = P > 0 ? (int)floor((x - base) / P) : 0;
	for (m = P > 0 ? m0 - 1 : 0; m <= (P > 0 ? m0 + 1 : 0); m++)
		for (i = 0; i < c->nlines[d]; i++)
		{
			double const line = c->lines[d][i] + m * P, ds = (line - x) * sig;
			if (ds > eps && ds < (ahead - x) * sig)
				ahead = line;
			else if (ds <= eps && ds > (behind - x) * sig)
				behind = line;
		}
	*lo = (sig > 0 ? behind : ahead) + del;
	*hi = (sig > 0 ? ahead : behind) - del;
}

/* the geodesic's derivative at y, its metric evaluated within the step's span (one-sided at a knot line) */
static qaws_status sg_rhs_in(sg_ctx const* c, double const* y, double const* span, double* dy)
{
	double z[4];
	z[0] = y[0] < span[0] ? span[0] : y[0] > span[1] ? span[1] : y[0];
	z[1] = y[1] < span[2] ? span[2] : y[1] > span[3] ? span[3] : y[1];
	z[2] = y[2], z[3] = y[3];
	return sg_rhs(c, z, dy);
}

/* y advanced by the arc length len (may be negative), Dormand-Prince 5(4); each step landing a hair past the next knot
   line it would cross rather than across it, its stages evaluated within its knot span (there the second derivatives
   may jump, the Christoffel symbols with them: a step over a jump, or a stage on its far side, makes an error of order
   the step's square, the controller's estimate blind to it) */
static qaws_status sg_integrate(sg_ctx const* c, double* y, double len)
{
	static double const a21 = 1.0 / 5;
	static double const a31 = 3.0 / 40, a32 = 9.0 / 40;
	static double const a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9;
	static double const a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729;
	static double const a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176, a65 = -5103.0 / 18656;
	static double const b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784, b6 = 11.0 / 84;
	static double const e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200, e6 = 22.0 / 525, e7 = -1.0 / 40;
	double done = 0, total = fabs(len), sgn = len < 0 ? -1 : 1, h, tol = 1e-3 * c->tol;
	unsigned int steps = 0;
	double scale, hkeep = 0, lline = 0;
	int landed = 0;
	unsigned int retry = 0, ld = 0;
	/* (the derivative's last two evaluations kept, each with its point and span: a step's first stage is the last one's
	   seventh after an accepted step - first same as last - or its own first again after a refused one) */
	double memo[2][12];
	int have[2] = { 0, 0 };
	if (total == 0)
		return QAWS_STATUS_OK;
	/* a first step: a few hundredths of the length, scaled by the speed in (u, v) */
	scale = fabs(y[2]) + fabs(y[3]);
	h = total / 16;
	if (scale > 0 && 0.05 * c->diag / scale < h)
		h = 0.05 * c->diag / scale;
	while (done < total)
	{
		double k1[4], k2[4], k3[4], k4[4], k5[4], k6[4], k7[4], t[4], y5[4], err = 0, hs, span[4];
		unsigned int i;
		qaws_status st;
		if (++steps > 2000000)
			return QAWS_STATUS_NUMERICAL_FAILURE;
		if (h > total - done) h = total - done;
		if (!retry)
		{
			hkeep = h;
			{
				double s, line;
				unsigned int dd;
				for (dd = 0; dd < 2; dd++)
					if (sg_line_ahead(c, dd, y[dd], sgn * y[2 + dd], &s, &line) && s < h)
						h = s * (1 + 1e-7) + 1e-12 * total, ld = dd, lline = line;
				if (h > total - done) h = total - done;
			}
			landed = h < hkeep;
		}
		hs = sgn * h;
		sg_span(c, 0, y[0], sgn * y[2] < 0 ? -1 : 1, &span[0], &span[1]);
		sg_span(c, 1, y[1], sgn * y[3] < 0 ? -1 : 1, &span[2], &span[3]);
		for (i = 0; i < 2; i++)
			if (have[i] && !memcmp(memo[i], y, sizeof(double) * 4) && !memcmp(memo[i] + 4, span, sizeof(double) * 4))
				break;
		if (i < 2)
			memcpy(k1, memo[i] + 8, sizeof k1);
		else if ((st = sg_rhs_in(c, y, span, k1)) != QAWS_STATUS_OK)
			return st;
		memcpy(memo[0], y, sizeof(double) * 4), memcpy(memo[0] + 4, span, sizeof(double) * 4), memcpy(memo[0] + 8, k1, sizeof k1);
		have[0] = 1;
		for (i = 0; i < 4; i++) t[i] = y[i] + hs * a21 * k1[i];
		if ((st = sg_rhs_in(c, t, span, k2)) != QAWS_STATUS_OK) return st;
		for (i = 0; i < 4; i++) t[i] = y[i] + hs * (a31 * k1[i] + a32 * k2[i]);
		if ((st = sg_rhs_in(c, t, span, k3)) != QAWS_STATUS_OK) return st;
		for (i = 0; i < 4; i++) t[i] = y[i] + hs * (a41 * k1[i] + a42 * k2[i] + a43 * k3[i]);
		if ((st = sg_rhs_in(c, t, span, k4)) != QAWS_STATUS_OK) return st;
		for (i = 0; i < 4; i++) t[i] = y[i] + hs * (a51 * k1[i] + a52 * k2[i] + a53 * k3[i] + a54 * k4[i]);
		if ((st = sg_rhs_in(c, t, span, k5)) != QAWS_STATUS_OK) return st;
		for (i = 0; i < 4; i++) t[i] = y[i] + hs * (a61 * k1[i] + a62 * k2[i] + a63 * k3[i] + a64 * k4[i] + a65 * k5[i]);
		if ((st = sg_rhs_in(c, t, span, k6)) != QAWS_STATUS_OK) return st;
		for (i = 0; i < 4; i++) y5[i] = y[i] + hs * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
		if ((st = sg_rhs_in(c, y5, span, k7)) != QAWS_STATUS_OK) return st;
		memcpy(memo[1], y5, sizeof(double) * 4), memcpy(memo[1] + 4, span, sizeof(double) * 4), memcpy(memo[1] + 8, k7, sizeof k7);
		have[1] = 1;
		for (i = 0; i < 4; i++)
		{
			double e = hs * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
			/* positions in (u, v); velocities weighted by the step (their effect on the position) */
			if (i >= 2) e *= h;
			if (fabs(e) > err) err = fabs(e);
		}
		if (landed && retry < 3 && fabs(y5[ld] - lline) > 1e-12 * (ld ? c->v1 - c->v0 : c->u1 - c->u0) && y5[ld] != y[ld])
		{
			/* (the landing off its line by the path's bend: the length corrected by the secant, the step again) */
			double const f = (lline - y[ld]) / (y5[ld] - y[ld]);
			if (f > 0 && f < 2)
			{
				h = h * f * (1 + 1e-9) + 1e-13 * total;
				if (h > total - done) h = total - done;
				retry++;
				continue;
			}
		}
		retry = 0;
		if (err <= tol || h <= 1e-14 * total)
		{
			for (i = 0; i < 4; i++) y[i] = y5[i];
			done += h;
			if (landed)
			{
				/* (past the line: on at the step the controller had, not one grown from the short landing) */
				h = hkeep;
				continue;
			}
		}
		{
			double f = err > 0 ? 0.9 * pow(tol / err, 0.2) : 5;
			if (f < 0.2) f = 0.2;
			if (f > 5) f = 5;
			h *= f;
		}
	}
	return QAWS_STATUS_OK;
}

/* the unit (u, v) velocity along the direction d at (u, v) */
static qaws_status sg_unit(sg_ctx const* c, double u, double v, double const* d, double* out)
{
	double g[3], n;
	qaws_status st = sg_metric(c, u, v, g, NULL);
	if (st != QAWS_STATUS_OK)
		return st;
	n = sqrt(g[0] * d[0] * d[0] + 2 * g[1] * d[0] * d[1] + g[2] * d[1] * d[1]);
	if (!(n > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	out[0] = d[0] / n;
	out[1] = d[1] / n;
	return QAWS_STATUS_OK;
}

/* the unit tangent at angle a from S_u, counter-clockwise about S_u x S_v */
static qaws_status sg_dir(sg_ctx const* c, double u, double v, double a, double* out)
{
	double g[3], det, e1[2], e2[2];
	qaws_status st = sg_metric(c, u, v, g, NULL);
	if (st != QAWS_STATUS_OK)
		return st;
	det = g[0] * g[2] - g[1] * g[1];
	e1[0] = 1 / sqrt(g[0]); e1[1] = 0;
	e2[0] = -g[1] / sqrt(g[0] * det); e2[1] = g[0] / sqrt(g[0] * det);
	out[0] = cos(a) * e1[0] + sin(a) * e2[0];
	out[1] = cos(a) * e1[1] + sin(a) * e2[1];
	return QAWS_STATUS_OK;
}

/* the angle of the (u, v) direction d at (u, v), as sg_dir measures it */
static qaws_status sg_angle(sg_ctx const* c, double u, double v, double const* d, double* out)
{
	double g[3], det, al, be;
	qaws_status st = sg_metric(c, u, v, g, NULL);
	if (st != QAWS_STATUS_OK)
		return st;
	det = g[0] * g[2] - g[1] * g[1];
	/* d = al e1 + be e2: be from the v part, al from the u part */
	be = d[1] * sqrt(g[0] * det) / g[0];
	al = (d[0] + be * g[1] / sqrt(g[0] * det)) * sqrt(g[0]);
	*out = atan2(be, al);
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Paths                                                                   */
/* ------------------------------------------------------------------------ */

static qaws_status sg_hermite(double const* pts, double const* der, unsigned int n, qaws_curve** out)
{
	qaws_hermite_desc d;
	qaws_scalar* buf = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 4, n));
	unsigned int i;
	qaws_status st;
	if (!buf)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < 2 * n; i++)
	{
		buf[i] = (qaws_scalar)pts[i];
		buf[2 * n + i] = (qaws_scalar)der[i];
	}
	memset(&d, 0, sizeof(d));
	d.dimension = QAWS_DIMENSION_2D; d.degree = 3;
	d.points = buf; d.point_count = n;
	d.derivatives = buf + 2 * n; d.derivative_count = n;
	st = qaws_curve_create_hermite(out, &d);
	qaws_internal_free(buf);
	return st;
}

/* a fit refined by doubling has stopped improving: its error no longer
   falls (a cubic's would by 16) but sits on the integration's own accuracy,
   which more points cannot beat */
static int sg_stalled(double worst, double prev, unsigned int n)
{
	return n >= 64 && worst > 0.5 * prev;
}

/* the geodesic from the state y0 over the length L as a Hermite spline in
   (u, v) through equal arc-length steps */
/* end (may be NULL): where the path must end - the integrated end, when within a hair of it, replaced by it, so that
   geodesics joined end to start meet exactly */
static qaws_status sg_path(sg_ctx const* c, double const* y0, double L, qaws_curve** out, double const* end)
{
	unsigned int n = 8;
	double prev = 1e300;
	*out = NULL;
	while (n <= 1u << 18)
	{
		double* pts = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 4, (n + 1)));
		double *der = pts + 2 * (n + 1), y[4], h = L / n, worst = 0;
		unsigned int k;
		qaws_status st = QAWS_STATUS_OK;
		qaws_curve* cv = NULL;
		if (!pts)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		memcpy(y, y0, sizeof(y));
		for (k = 0; k <= n && st == QAWS_STATUS_OK; k++)
		{
			if (k)
				st = sg_integrate(c, y, h);
			pts[2 * k] = y[0]; pts[2 * k + 1] = y[1];
			der[2 * k] = y[2] * h; der[2 * k + 1] = y[3] * h;
		}
		if (end && st == QAWS_STATUS_OK && hypot(pts[2 * n] - end[0], pts[2 * n + 1] - end[1]) <= 1e-6 * (fabs(end[0]) + fabs(end[1]) + 1))
		{
			pts[2 * n] = end[0];
			pts[2 * n + 1] = end[1];
		}
		if (st == QAWS_STATUS_OK)
			st = sg_hermite(pts, der, n + 1, &cv);
		/* the midpoints against the solution */
		for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			double ym[4];
			qaws_eval_result_2d e;
			ym[0] = pts[2 * k]; ym[1] = pts[2 * k + 1]; ym[2] = der[2 * k] / h; ym[3] = der[2 * k + 1] / h;
			st = sg_integrate(c, ym, 0.5 * h);
			if (st == QAWS_STATUS_OK && qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(k + 0.5), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
			{
				double d = hypot((double)e.position.x - ym[0], (double)e.position.y - ym[1]);
				if (d > worst) worst = d;
			}
		}
		qaws_internal_free(pts);
		if (st != QAWS_STATUS_OK)
		{
			qaws_curve_destroy(cv);
			return st;
		}
		if (worst <= c->tol || n >= 1u << 18 || sg_stalled(worst, prev, n))
		{
			*out = cv;
			return QAWS_STATUS_OK;
		}
		qaws_curve_destroy(cv);
		prev = worst;
		n *= 2;
	}
	return QAWS_STATUS_NUMERICAL_FAILURE;
}

static qaws_surface_curve* sg_new(qaws_surface const* s, qaws_surface_curve_kind kind)
{
	qaws_surface_curve* c = (qaws_surface_curve*)qaws_internal_zalloc(1, sizeof(qaws_surface_curve));
	if (c)
	{
		c->s = s;
		c->kind = kind;
	}
	return c;
}

/* ------------------------------------------------------------------------ */
/*  Shooting                                                                */
/* ------------------------------------------------------------------------ */

static int sg_pole(sg_ctx const* c, double const* p);
static qaws_status sg_pole_start(sg_ctx const* c, int pole, double a, double* y, double* len);

/* the end of the geodesic from a at angle th over length L, and its velocity; from a pole along the meridian at th, from
   a hair away (the coordinates are singular at the pole itself: a hair short of L) */
static qaws_status sg_shoot(sg_ctx const* c, double const* a, double th, double L, double* end, double* vel)
{
	double y[4], d[2];
	int const pole = sg_pole(c, a);
	qaws_status st;
	if (pole)
	{
		double len;
		st = sg_pole_start(c, pole, th, y, &len);
		if (st == QAWS_STATUS_OK && L > len)
			st = sg_integrate(c, y, L - len);
	}
	else
	{
		st = sg_dir(c, a[0], a[1], th, d);
		if (st != QAWS_STATUS_OK)
			return st;
		y[0] = a[0]; y[1] = a[1]; y[2] = d[0]; y[3] = d[1];
		st = sg_integrate(c, y, L);
	}
	if (st != QAWS_STATUS_OK)
		return st;
	end[0] = y[0]; end[1] = y[1];
	if (vel) { vel[0] = y[2]; vel[1] = y[3]; }
	return QAWS_STATUS_OK;
}

/* Newton on (angle, length) from (th, L) towards b, the angle's difference step dth, a miss up to want accepted */
static int sg_newton_at(sg_ctx const* c, double const* a, double const* b, double* th, double* L, double dth, double want)
{
	unsigned int it;
	double end[2], vel[2], r;
	if (sg_shoot(c, a, *th, *L, end, vel) != QAWS_STATUS_OK)
		return 0;
	r = hypot(end[0] - b[0], end[1] - b[1]);
	for (it = 0; it < 40; it++)
	{
		double ep[2], em[2], J[4], det, step[2], fx = end[0] - b[0], fy = end[1] - b[1];
		unsigned int k;
		int ok = 0;
		if (r <= want)
			return 1;
		if (sg_shoot(c, a, *th + dth, *L, ep, NULL) != QAWS_STATUS_OK || sg_shoot(c, a, *th - dth, *L, em, NULL) != QAWS_STATUS_OK)
			return 0;
		J[0] = (ep[0] - em[0]) / (2 * dth); J[1] = vel[0];
		J[2] = (ep[1] - em[1]) / (2 * dth); J[3] = vel[1];
		det = J[0] * J[3] - J[1] * J[2];
		if (!(fabs(det) > 0))
			return 0;
		step[0] = (J[3] * fx - J[1] * fy) / det;
		step[1] = (J[0] * fy - J[2] * fx) / det;
		for (k = 0; k < 10; k++)
		{
			double nth = *th - step[0], nL = *L - step[1], ne[2], nv[2], nr;
			if (nL > 0 && sg_shoot(c, a, nth, nL, ne, nv) == QAWS_STATUS_OK && (nr = hypot(ne[0] - b[0], ne[1] - b[1])) < r)
			{
				*th = nth; *L = nL;
				end[0] = ne[0]; end[1] = ne[1]; vel[0] = nv[0]; vel[1] = nv[1];
				r = nr;
				ok = 1;
				break;
			}
			step[0] *= 0.5; step[1] *= 0.5;
		}
		if (!ok)
			return r <= want;
	}
	return r <= want;
}

/* Newton on (angle, length) from (th, L) towards b; in floats, failing, again with the angle's difference step past the
   shots' rounding (their ends carry 1e-7 of noise) and the miss accepted no finer than they resolve (2e-6 of the domain) */
static int sg_newton(sg_ctx const* c, double const* a, double const* b, double* th, double* L)
{
#if QAWS_SCALAR_IS_FLOAT
	double const th0 = *th, L0 = *L;
	if (sg_newton_at(c, a, b, th, L, 1e-6, 0.05 * c->tol))
		return 1;
	*th = th0, *L = L0;
	return sg_newton_at(c, a, b, th, L, 1e-3, fmax(0.05 * c->tol, 2e-6 * ((c->u1 - c->u0) + (c->v1 - c->v0))));
#else
	return sg_newton_at(c, a, b, th, L, 1e-6, 0.05 * c->tol);
#endif
}

/* the metric length of the (u, v) segment a b (Gauss-Legendre, 16 points) */
static double sg_chord_length(sg_ctx const* c, double const* a, double const* b)
{
	static double const x[8] = { 0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438,
		0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499 };
	static double const w[8] = { 0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
		0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541 };
	double d[2] = { b[0] - a[0], b[1] - a[1] }, s = 0;
	unsigned int i, k;
	for (i = 0; i < 8; i++)
		for (k = 0; k < 2; k++)
		{
			double t = 0.5 + (k ? 0.5 : -0.5) * x[i], g[3];
			if (sg_metric(c, a[0] + t * d[0], a[1] + t * d[1], g, NULL) == QAWS_STATUS_OK)
				s += 0.5 * w[i] * sqrt(g[0] * d[0] * d[0] + 2 * g[1] * d[0] * d[1] + g[2] * d[1] * d[1]);
		}
	return s;
}

/* ------------------------------------------------------------------------ */
/*  The API                                                                 */
/* ------------------------------------------------------------------------ */

qaws_status qaws_surface_get_metric(qaws_scalar* out_g, qaws_scalar* out_christoffel, qaws_surface const* surface,
	qaws_scalar u, qaws_scalar v)
{
	sg_ctx c;
	double g[3], gam[6];
	unsigned int i;
	qaws_status st;
	if (!surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = sg_init(&c, surface, 0)) != QAWS_STATUS_OK)
		return st;
	st = sg_metric(&c, (double)u, (double)v, g, gam);
	if (st != QAWS_STATUS_OK)
		return st;
	if (out_g) for (i = 0; i < 3; i++) out_g[i] = (qaws_scalar)g[i];
	if (out_christoffel) for (i = 0; i < 6; i++) out_christoffel[i] = (qaws_scalar)gam[i];
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_exp(qaws_vec2* out_point, qaws_vec2* out_velocity, qaws_surface const* surface, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance)
{
	sg_ctx c;
	double y[4], d[2], un[2];
	qaws_status st;
	if (!surface || !out_point)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = sg_init(&c, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	d[0] = (double)direction.x; d[1] = (double)direction.y;
	if ((st = sg_unit(&c, (double)p.x, (double)p.y, d, un)) != QAWS_STATUS_OK)
		return st;
	y[0] = (double)p.x; y[1] = (double)p.y; y[2] = un[0]; y[3] = un[1];
	if ((st = sg_integrate(&c, y, (double)length)) != QAWS_STATUS_OK)
		return st;
	/* (on a closed direction the point in the domain, not a period over: evaluated there it would be clamped) */
	out_point->x = (qaws_scalar)sg_wrap(y[0], c.u0, c.pu); out_point->y = (qaws_scalar)sg_wrap(y[1], c.v0, c.pv);
	if (out_velocity) { out_velocity->x = (qaws_scalar)y[2]; out_velocity->y = (qaws_scalar)y[3]; }
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_curve_create_uv(qaws_surface_curve** out_curve, qaws_surface const* surface,
	qaws_curve const* uv_curve)
{
	qaws_surface_curve* c;
	qaws_range rg;
	qaws_status st;
	if (!surface || !uv_curve || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if (qaws_curve_get_dimension(uv_curve) != QAWS_DIMENSION_2D)
		return QAWS_STATUS_INVALID_DIMENSION;
	c = sg_new(surface, QAWS_SURFACE_CURVE_UV);
	if (!c)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if ((st = sg_init(&c->ctx, surface, 0)) != QAWS_STATUS_OK)
	{
		qaws_internal_free(c);
		return st;
	}
	rg = qaws_curve_get_parameter_range(uv_curve);
	st = qaws_curve_extract(&c->uv, uv_curve, rg.min_value, rg.max_value);
	c->length = -1;
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_curve_destroy(c);
		return st;
	}
	*out_curve = c;
	return QAWS_STATUS_OK;
}

/* the geodesic ray, ending exactly on end when given (and reached) */
static qaws_status sg_ray_to(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 p, qaws_vec2 direction, qaws_scalar length,
	qaws_scalar tolerance, double const* end)
{
	sg_ctx ctx;
	qaws_surface_curve* c;
	double y[4], d[2], un[2], L = (double)length;
	qaws_status st;
	if (!surface || !out_curve || !(L > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if ((st = sg_init(&ctx, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	d[0] = (double)direction.x; d[1] = (double)direction.y;
	if ((st = sg_unit(&ctx, (double)p.x, (double)p.y, d, un)) != QAWS_STATUS_OK)
		return st;
	c = sg_new(surface, QAWS_SURFACE_CURVE_GEODESIC);
	if (!c)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	c->ctx = ctx;
	y[0] = (double)p.x; y[1] = (double)p.y; y[2] = un[0]; y[3] = un[1];
	st = sg_path(&ctx, y, L, &c->uv, end);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_curve_destroy(c);
		return st;
	}
	c->length = L;
	c->a[0] = y[0]; c->a[1] = y[1];
	{
		qaws_eval_result_2d e;
		qaws_range rg = qaws_curve_get_parameter_range(c->uv);
		qaws_curve_evaluate_2d(&e, c->uv, rg.max_value, QAWS_EVAL_FLAG_POSITION);
		c->b[0] = (double)e.position.x; c->b[1] = (double)e.position.y;
	}
	*out_curve = c;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_curve_create_geodesic_ray(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance)
{
	return sg_ray_to(out_curve, surface, p, direction, length, tolerance, NULL);
}

/* the geodesic from a to b: its angle and length, from the chord, or by continuation along it. NUMERICAL_FAILURE when none is found */
static qaws_status sg_between(sg_ctx const* c, double const* a, double const* b, double* th, double* L)
{
	double const d[2] = { b[0] - a[0], b[1] - a[1] };
	unsigned int m, j;
	int ok;
	qaws_status st = sg_angle(c, a[0], a[1], d, th);
	if (st != QAWS_STATUS_OK)
		return st;
	*L = sg_chord_length(c, a, b);
	ok = sg_newton(c, a, b, th, L);
	for (m = 8; m <= 256 && !ok; m *= 4)
	{
		/* the targets a + l (b - a) */
		double t2 = *th, L2;
		if (sg_angle(c, a[0], a[1], d, &t2) != QAWS_STATUS_OK)
			break;
		ok = 1;
		for (j = 1; j <= m && ok; j++)
		{
			double tg[2], lam = (double)j / m;
			tg[0] = a[0] + lam * d[0]; tg[1] = a[1] + lam * d[1];
			L2 = j == 1 ? sg_chord_length(c, a, tg) : *L * lam / ((double)(j - 1) / m);
			ok = sg_newton(c, a, tg, &t2, &L2);
			*th = t2;
			*L = L2;
		}
	}
	return ok ? QAWS_STATUS_OK : QAWS_STATUS_NUMERICAL_FAILURE;
}

qaws_status qaws_surface_curve_create_geodesic(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 a,
	qaws_vec2 b, qaws_scalar tolerance)
{
	sg_ctx ctx;
	double pa[2], pb[2], th, L;
	qaws_status st;
	if (!surface || !out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if ((st = sg_init(&ctx, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	pa[0] = (double)a.x; pa[1] = (double)a.y; pb[0] = (double)b.x; pb[1] = (double)b.y;
	if (!(hypot(pb[0] - pa[0], pb[1] - pa[1]) > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = sg_between(&ctx, pa, pb, &th, &L)) != QAWS_STATUS_OK)
		return st;
	{
		qaws_vec2 dir;
		double dd[2];
		qaws_surface_curve* c = NULL;
		sg_dir(&ctx, pa[0], pa[1], th, dd);
		dir.x = (qaws_scalar)dd[0]; dir.y = (qaws_scalar)dd[1];
		/* the end exactly on b (its (u, v) image too: segments joined end to start meet exactly) */
		st = sg_ray_to(&c, surface, a, dir, (qaws_scalar)L, tolerance, pb);
		if (st != QAWS_STATUS_OK)
			return st;
		c->b[0] = pb[0]; c->b[1] = pb[1];
		*out_curve = c;
	}
	return QAWS_STATUS_OK;
}

/* de Casteljau's construction at t with geodesics for its lines. x: the n controls, used up; th, L: per geodesic, row by row, the one
   found for the parameter before (L below 0: none), then this one's */
static qaws_status sg_casteljau(sg_ctx const* c, double* x, unsigned int n, double t, double* th, double* L)
{
	unsigned int r, i;
	for (r = n - 1; r > 0; r--)
		for (i = 0; i < r; i++, th++, L++)
		{
			double *a = x + 2 * i, *b = a + 2;
			double const th0 = *th, L0 = *L;
			qaws_status st;
			if (hypot(b[0] - a[0], b[1] - a[1]) <= 0.05 * c->tol)
			{
				*L = -1;
				continue;
			}
			if (!(L0 > 0 && sg_newton(c, a, b, th, L)))
			{
				*th = th0;
				if ((st = sg_between(c, a, b, th, L)) != QAWS_STATUS_OK)
					return st;
			}
			if ((st = t > 0 ? sg_shoot(c, a, *th, t * *L, a, NULL) : QAWS_STATUS_OK) != QAWS_STATUS_OK)
				return st;
		}
	return QAWS_STATUS_OK;
}

#define SG_CHEB 16              /* degree of a part's polynomials */
#define SG_PARTS 14             /* a part is halved this often at most */

/* a part [a, b] of a Bezier curve: per coordinate the coefficients of T_0 to T_SG_CHEB over it */
typedef struct sg_part
{
	double a, b, k[2][SG_CHEB + 1];
} sg_part;

typedef struct sg_bezier
{
	sg_ctx const* c;
	qaws_vec2 const* control;
	unsigned int n;
	size_t rows;
	double *x, *th, *L;         /* sg_casteljau's */
	sg_part* part;
	unsigned int parts, cap;
} sg_bezier;

static qaws_status sg_bezier_at(sg_bezier* B, double t, double* p)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < B->n; i++) B->x[2 * i] = (double)B->control[i].x, B->x[2 * i + 1] = (double)B->control[i].y;
	if (t >= 1)
		memcpy(p, B->x + 2 * (B->n - 1), 2 * sizeof(double));
	else if ((st = sg_casteljau(B->c, B->x, B->n, t, B->th, B->L)) == QAWS_STATUS_OK)
		memcpy(p, B->x, 2 * sizeof(double));
	return st;
}

/* a part's point, and its derivative by t */
static void sg_part_at(sg_part const* q, double t, double* p, double* d)
{
	double const x = (2 * t - q->a - q->b) / (q->b - q->a);
	unsigned int i, k;
	for (i = 0; i < 2; i++)
	{
		/* T_k and U_(k - 1), T_k' = k U_(k - 1) */
		double t0 = 1, t1 = x, u0 = 0, u1 = 1, v = q->k[i][0], w = 0;
		for (k = 1; k <= SG_CHEB; k++)
		{
			double const t2 = 2 * x * t1 - t0, u2 = 2 * x * u1 - u0;
			v += q->k[i][k] * t1;
			w += q->k[i][k] * k * u1;
			t0 = t1, t1 = t2, u0 = u1, u1 = u2;
		}
		p[i] = v;
		if (d)
			d[i] = w * 2 / (q->b - q->a);
	}
}

/* the parts of [a, b], added: one when its polynomials' last terms are within the tolerance and a place between its points agrees, else
   its halves'. The curve is analytic where the surface is, so that a few points do */
static qaws_status sg_bezier_parts(sg_bezier* B, double a, double b, unsigned int depth)
{
	double p[SG_CHEB + 1][2], q[2], r[2], off;
	double* kept = (double*)qaws_internal_malloc(sizeof(double) * 2 * B->rows);
	unsigned int i, j, k;
	sg_part part;
	qaws_status st = QAWS_STATUS_OK;
	if (!kept)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (j = 0; j <= SG_CHEB && st == QAWS_STATUS_OK; j++)
	{
		st = sg_bezier_at(B, j == SG_CHEB ? b : a + (b - a) * 0.5 * (1 - cos(SG_PI * j / SG_CHEB)), p[j]);
		if (!j)
			memcpy(kept, B->th, sizeof(double) * 2 * B->rows);
	}
	part.a = a, part.b = b;
	for (i = 0; i < 2 && st == QAWS_STATUS_OK; i++)
		for (k = 0; k <= SG_CHEB; k++)
		{
			double s = 0;
			for (j = 0; j <= SG_CHEB; j++) s += (j == 0 || j == SG_CHEB ? 0.5 : 1) * p[j][i] * cos(SG_PI * k * (SG_CHEB - j) / SG_CHEB);
			part.k[i][k] = s * (k == 0 || k == SG_CHEB ? 1 : 2) / SG_CHEB;
		}
	if (st == QAWS_STATUS_OK)
	{
		off = 0;
		for (i = 0; i < 2; i++) off = fmax(off, fabs(part.k[i][SG_CHEB]) + fabs(part.k[i][SG_CHEB - 1]));
		if (off <= B->c->tol)
		{
			double const t = a + (b - a) * 0.5 * (1 - cos(SG_PI * (SG_CHEB / 2 + 0.5) / SG_CHEB));
			st = sg_bezier_at(B, t, r);
			sg_part_at(&part, t, q, NULL);
			off = hypot(q[0] - r[0], q[1] - r[1]);
		}
		if (st != QAWS_STATUS_OK) { }
		else if (off <= B->c->tol || depth == SG_PARTS)
		{
			if (B->parts == B->cap)
			{
				unsigned int const cap = B->cap ? 2 * B->cap : 8;
				sg_part* g = (sg_part*)qaws_internal_realloc(B->part, sizeof(sg_part) * cap);
				if (g)
					B->part = g, B->cap = cap;
				else
					st = QAWS_STATUS_ALLOCATION_FAILURE;
			}
			if (st == QAWS_STATUS_OK)
				B->part[B->parts++] = part;
		}
		else
		{
			/* (from the geodesics at a) */
			memcpy(B->th, kept, sizeof(double) * 2 * B->rows);
			st = sg_bezier_parts(B, a, 0.5 * (a + b), depth + 1);
			if (st == QAWS_STATUS_OK)
				st = sg_bezier_parts(B, 0.5 * (a + b), b, depth + 1);
		}
	}
	qaws_internal_free(kept);
	return st;
}

qaws_status qaws_surface_curve_create_bezier(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 const* controls,
	unsigned int control_count, qaws_scalar tolerance)
{
	sg_ctx ctx;
	sg_bezier B;
	double prev = 1e300;
	unsigned int n, i, k, m;
	qaws_curve* cv = NULL;
	qaws_status st;
	if (!surface || !out_curve || !controls || control_count < 2 || control_count > QAWS_SURFACE_CURVE_BEZIER_CONTROLS || !(tolerance >= 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	for (i = 0; i < control_count; i++)
		if (!isfinite((double)controls[i].x) || !isfinite((double)controls[i].y))
			return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 1; i < control_count && controls[i].x == controls[0].x && controls[i].y == controls[0].y; i++) { }
	if (i == control_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = sg_init(&ctx, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	memset(&B, 0, sizeof(B));
	B.c = &ctx, B.control = controls, B.n = control_count;
	B.rows = (size_t)control_count * (control_count - 1) / 2;
	B.x = (double*)qaws_internal_malloc(sizeof(double) * (2 * (size_t)control_count + 2 * B.rows));
	if (!B.x)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	B.th = B.x + 2 * (size_t)control_count, B.L = B.th + B.rows;
	for (i = 0; i < 2 * B.rows; i++) B.th[i] = -1;
	st = sg_bezier_parts(&B, 0, 1, 0);
	/* one cubic a step of t, held against the parts at its middle */
	for (n = 8; st == QAWS_STATUS_OK; n *= 2)
	{
		double* hp = (double*)qaws_internal_malloc(sizeof(double) * 4 * ((size_t)n + 1));
		double *hd = hp + 2 * ((size_t)n + 1), worst = 0;
		if (!hp)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		for (k = 0, m = 0; k <= n; k++)
		{
			double const t = (double)k / n;
			while (m + 1 < B.parts && t >= B.part[m].b) m++;
			sg_part_at(&B.part[m], t, hp + 2 * k, hd + 2 * k);
			hd[2 * k] /= n, hd[2 * k + 1] /= n;
		}
		for (i = 0; i < 2; i++)
		{
			qaws_vec2 const* e = &controls[i ? control_count - 1 : 0];
			hp[2 * (i ? n : 0)] = (double)e->x, hp[2 * (i ? n : 0) + 1] = (double)e->y;
		}
		st = sg_hermite(hp, hd, n + 1, &cv);
		qaws_internal_free(hp);
		for (k = 0, m = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			double const t = (k + 0.5) / n;
			double p[2];
			qaws_eval_result_2d e;
			while (m + 1 < B.parts && t >= B.part[m].b) m++;
			sg_part_at(&B.part[m], t, p, NULL);
			if (qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(k + 0.5), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
				worst = fmax(worst, hypot((double)e.position.x - p[0], (double)e.position.y - p[1]));
		}
		if (st != QAWS_STATUS_OK || worst <= ctx.tol || n >= 1u << 16 || sg_stalled(worst, prev, n))
			break;
		prev = worst;
		qaws_curve_destroy(cv);
		cv = NULL;
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_curve_create_uv(out_curve, surface, cv);
	qaws_curve_destroy(cv);
	qaws_internal_free(B.part);
	qaws_internal_free(B.x);
	return st;
}

/* polyline self-crossing (non-adjacent segments), closed or not */
static int sg_self_crossing(double const* p, unsigned int n, int closed)
{
	unsigned int i, j, m = closed ? n : n - 1;
	for (i = 0; i < m; i++)
	{
		double const* a = p + 2 * i;
		double const* b = p + 2 * ((i + 1) % n);
		for (j = i + 2; j < m; j++)
		{
			double const* c = p + 2 * j;
			double const* d = p + 2 * ((j + 1) % n);
			double d1, d2, d3, d4;
			if (closed && i == 0 && j == m - 1)
				continue;
			d1 = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
			d2 = (b[0] - a[0]) * (d[1] - a[1]) - (b[1] - a[1]) * (d[0] - a[0]);
			d3 = (d[0] - c[0]) * (a[1] - c[1]) - (d[1] - c[1]) * (a[0] - c[0]);
			d4 = (d[0] - c[0]) * (b[1] - c[1]) - (d[1] - c[1]) * (b[0] - c[0]);
			if (((d1 > 0 && d2 < 0) || (d1 < 0 && d2 > 0)) && ((d3 > 0 && d4 < 0) || (d3 < 0 && d4 > 0)))
				return 1;
		}
	}
	return 0;
}

/* a circle's centre on a pole (a domain edge where S_u x S_v = 0): 0 when
   not, else +1 at v1, -1 at v0 */
static int sg_pole(sg_ctx const* c, double const* p)
{
	double g[3];
#if QAWS_SCALAR_IS_FLOAT
	double const small = 1e-5;          /* cos(pi / 2) in float is 4e-8, not 0 */
#else
	double const small = 1e-10;
#endif
	if (c->pu <= 0)
		return 0;
	if (sg_metric(c, p[0], p[1], g, NULL) != QAWS_STATUS_NUMERICAL_FAILURE &&
		(qaws_internal_sg_first_form(g, p[0], p[1], c) != QAWS_STATUS_OK || !(g[0] <= small * small * g[2])))
		return 0;
	if (fabs(p[1] - c->v1) <= 1e-9 * (c->v1 - c->v0)) return 1;
	if (fabs(p[1] - c->v0) <= 1e-9 * (c->v1 - c->v0)) return -1;
	return 0;
}

/* the state a hair from a pole along the meridian u = u0 + P a / (2 pi) (where the metric is regular; meridians of
   revolutions are geodesics, and any meridian leaves the pole along its direction), and the hair's length */
static qaws_status sg_pole_start(sg_ctx const* c, int pole, double a, double* y, double* out_len)
{
	double d[2];
	qaws_status st;
	{
#if QAWS_SCALAR_IS_FLOAT
		double dv = 1e-3 * (c->v1 - c->v0), g[3], len, away[2];
#else
		double dv = 1e-8 * (c->v1 - c->v0), g[3], len, away[2];
#endif
		/* counter-clockwise seen from outside: at v0 the angle runs against u */
		y[0] = c->u0 + (pole > 0 ? 1 : -1) * c->pu * a / (2 * SG_PI);
		y[1] = pole > 0 ? c->v1 - dv : c->v0 + dv;
		/* the hair's length: |S_v| dv at its middle */
		st = sg_metric(c, y[0], pole > 0 ? c->v1 - 0.5 * dv : c->v0 + 0.5 * dv, g, NULL);
		if (st != QAWS_STATUS_OK)
		{
			double gg[3];
			qaws_surface_eval_result rr;
			st = sg_eval(c, y[0], y[1], QAWS_SURFACE_EVAL_DV, &rr);
			if (st != QAWS_STATUS_OK)
				return st;
			gg[2] = sg_dot(rr.dv, rr.dv);
			g[2] = gg[2];
		}
		len = sqrt(g[2]) * dv;
		away[0] = 0; away[1] = pole > 0 ? -1 : 1;
		st = sg_unit(c, y[0], y[1], away, d);
		if (st != QAWS_STATUS_OK)
			return st;
		y[2] = d[0]; y[3] = d[1];
		*out_len = len;
		return QAWS_STATUS_OK;
	}
}

/* the circle's point at angle a, radius r: from the centre, or from a pole along the meridian at a (sg_pole_start) */
static qaws_status sg_ray(sg_ctx const* c, double const* c0, int pole, double a, double r, double* y)
{
	double d[2], len;
	qaws_status st;
	if (!pole)
	{
		st = sg_dir(c, c0[0], c0[1], a, d);
		if (st != QAWS_STATUS_OK)
			return st;
		y[0] = c0[0]; y[1] = c0[1]; y[2] = d[0]; y[3] = d[1];
		return sg_integrate(c, y, r);
	}
	st = sg_pole_start(c, pole, a, y, &len);
	if (st != QAWS_STATUS_OK)
		return st;
	return sg_integrate(c, y, r - len);
}

int qaws_internal_sg_pole(double const* p, qaws_internal_sg_ctx const* c)
{
	return sg_pole(c, p);
}

qaws_status qaws_surface_curve_create_geodesic_arc(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 centre,
	qaws_scalar radius, qaws_scalar angle0, qaws_scalar angle1, qaws_scalar tolerance)
{
	sg_ctx ctx;
	double c0[2], r = (double)radius, a0 = (double)angle0, a1 = (double)angle1, sweep;
	int whole;
	int pole;
	unsigned int n;
	double prev = 1e300;
	qaws_status st;
	if (!surface || !out_curve || !(r > 0) || !(a1 != a0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if ((st = sg_init(&ctx, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	c0[0] = (double)centre.x; c0[1] = (double)centre.y;
	sweep = a1 - a0;
	pole = sg_pole(&ctx, c0);
	/* a full turn within the float rounding of 2 pi closes the circle */
	whole = fabs(fabs(sweep) - 2 * SG_PI) <= 1e-6 * 2 * SG_PI;
	if (whole)
		sweep = sweep > 0 ? 2 * SG_PI : -2 * SG_PI;
	else if (fabs(sweep) > 2 * SG_PI)
		return QAWS_STATUS_INVALID_ARGUMENT;
	n = (unsigned int)ceil(16 * fabs(sweep) / (2 * SG_PI));
	if (n < 4) n = 4;
	while (n <= 1u << 16)
	{
		/* points at n + 1 angles, two more each side for the derivatives */
		double* pts = (double*)qaws_internal_malloc(sizeof(double) * 2 * (n + 5) + sizeof(double) * 4 * (n + 1));
		double *P = pts + 4, *hp, *hd, dt = sweep / n, worst = 0;
		unsigned int k;
		qaws_curve* cv = NULL;
		if (!pts)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		hp = pts + 2 * (n + 5);
		hd = hp + 2 * (n + 1);
		st = QAWS_STATUS_OK;
		for (k = 0; k < n + 5 && st == QAWS_STATUS_OK; k++)
		{
			double y[4], ang = a0 + ((double)k - 2) * dt;
			st = sg_ray(&ctx, c0, pole, ang, r, y);
			pts[2 * k] = y[0]; pts[2 * k + 1] = y[1];
		}
		if (st == QAWS_STATUS_OK && whole)
		{
			/* a closed curve: its two ends one point (round a pole, one period apart in u) */
			P[2 * n] = P[0] + (pole ? (sweep > 0 ? 1 : -1) * pole * ctx.pu : 0); P[2 * n + 1] = P[1];
		}
		for (k = 0; k <= n && st == QAWS_STATUS_OK; k++)
		{
			double const* q = P + 2 * k;
			int j;                  /* (signed: q[-4 + j]) */
			hp[2 * k] = q[0]; hp[2 * k + 1] = q[1];
			/* d/dk by the five-point stencil (fourth order) */
			for (j = 0; j < 2; j++)
				hd[2 * k + j] = (-q[4 + j] + 8 * q[2 + j] - 8 * q[-2 + j] + q[-4 + j]) / 12;
		}
		if (st == QAWS_STATUS_OK && whole)
		{
			hd[2 * n] = hd[0]; hd[2 * n + 1] = hd[1];
		}
		if (st == QAWS_STATUS_OK)
			st = sg_hermite(hp, hd, n + 1, &cv);
		for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			double y[4];
			qaws_eval_result_2d e;
			st = sg_ray(&ctx, c0, pole, a0 + (k + 0.5) * dt, r, y);
			if (st == QAWS_STATUS_OK && qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(k + 0.5), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
			{
				double dd = hypot((double)e.position.x - y[0], (double)e.position.y - y[1]);
				if (dd > worst) worst = dd;
			}
		}
		if (st == QAWS_STATUS_OK && (worst <= ctx.tol || n >= 1u << 16 || sg_stalled(worst, prev, n)))
		{
			qaws_surface_curve* c;
			if (sg_self_crossing(P, whole && !pole ? n : n + 1, whole && !pole))
			{
				qaws_internal_free(pts);
				qaws_curve_destroy(cv);
				return QAWS_STATUS_INVALID_ARGUMENT;      /* past the injectivity radius */
			}
			c = sg_new(surface, QAWS_SURFACE_CURVE_GEODESIC_ARC);
			if (!c)
			{
				qaws_internal_free(pts);
				qaws_curve_destroy(cv);
				return QAWS_STATUS_ALLOCATION_FAILURE;
			}
			c->ctx = ctx;
			c->uv = cv;
			c->centre[0] = c0[0]; c->centre[1] = c0[1];
			c->radius = r; c->angle0 = a0; c->angle1 = a1;
			c->length = -1;
			c->a[0] = P[0]; c->a[1] = P[1];
			c->b[0] = P[2 * n]; c->b[1] = P[2 * n + 1];
			qaws_internal_free(pts);
			*out_curve = c;
			return QAWS_STATUS_OK;
		}
		qaws_internal_free(pts);
		qaws_curve_destroy(cv);
		if (st != QAWS_STATUS_OK)
			return st;
		prev = worst;
		n *= 2;
	}
	return QAWS_STATUS_NUMERICAL_FAILURE;
}

void qaws_surface_curve_destroy(qaws_surface_curve* curve)
{
	if (!curve)
		return;
	qaws_curve_destroy(curve->uv);
	qaws_internal_free(curve);
}

qaws_surface_curve_kind qaws_surface_curve_get_kind(qaws_surface_curve const* curve)
{
	return curve ? curve->kind : QAWS_SURFACE_CURVE_UV;
}

qaws_surface const* qaws_surface_curve_get_surface(qaws_surface_curve const* curve)
{
	return curve ? curve->s : NULL;
}

qaws_curve const* qaws_surface_curve_get_uv(qaws_surface_curve const* curve)
{
	return curve ? curve->uv : NULL;
}

qaws_status qaws_surface_curve_get_length(qaws_scalar* out_length, qaws_surface_curve const* curve)
{
	if (!curve || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (curve->kind == QAWS_SURFACE_CURVE_GEODESIC)
	{
		*out_length = (qaws_scalar)curve->length;
		return QAWS_STATUS_OK;
	}
	{
		/* Gauss-Legendre (8 points) on 64 panels per span of the (u, v) image */
		static double const x[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
		static double const w[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
		qaws_range rg = qaws_curve_get_parameter_range(curve->uv);
		unsigned int spans = qaws_curve_get_span_count(curve->uv), np, p, i, k;
		double s = 0, t0 = (double)rg.min_value, t1 = (double)rg.max_value;
		if (spans < 1) spans = 1;
		np = 16 * spans;
		for (p = 0; p < np; p++)
		{
			double a = t0 + (t1 - t0) * p / np, b = t0 + (t1 - t0) * (p + 1) / np;
			for (i = 0; i < 4; i++)
				for (k = 0; k < 2; k++)
				{
					double t = 0.5 * (a + b) + (k ? 0.5 : -0.5) * (b - a) * x[i], g[3];
					qaws_eval_result_2d e;
					qaws_curve_evaluate_2d(&e, curve->uv, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
					if (sg_metric(&curve->ctx, (double)e.position.x, (double)e.position.y, g, NULL) != QAWS_STATUS_OK)
						return QAWS_STATUS_NUMERICAL_FAILURE;
					s += 0.5 * (b - a) * w[i] * sqrt(g[0] * e.d1.x * e.d1.x + 2 * g[1] * e.d1.x * e.d1.y + g[2] * e.d1.y * e.d1.y);
				}
		}
		*out_length = (qaws_scalar)s;
		return QAWS_STATUS_OK;
	}
}

qaws_status qaws_surface_curve_evaluate(qaws_vec2* out_uv, qaws_vec3* out_point, qaws_surface_curve const* curve,
	qaws_scalar t)
{
	qaws_eval_result_2d e;
	qaws_status st;
	if (!curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	st = qaws_curve_evaluate_2d(&e, curve->uv, t, QAWS_EVAL_FLAG_POSITION);
	if (st != QAWS_STATUS_OK)
		return st;
	if (out_uv)
		*out_uv = e.position;
	if (out_point)
	{
		qaws_surface_eval_result r;
		if ((st = sg_eval(&curve->ctx, (double)e.position.x, (double)e.position.y, QAWS_SURFACE_EVAL_POSITION, &r)) != QAWS_STATUS_OK)
			return st;
		*out_point = r.position;
	}
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Shared with the region code                                             */
/* ------------------------------------------------------------------------ */

qaws_status qaws_internal_sg_init(qaws_surface const* s, double tol, qaws_internal_sg_ctx* c)
{
	return sg_init(c, s, tol);
}

qaws_status qaws_internal_sg_metric(double* g, double* gam, double u, double v, qaws_internal_sg_ctx const* c)
{
	return sg_metric(c, u, v, g, gam);
}

qaws_status qaws_internal_sg_eval(qaws_surface_eval_result* r, double u, double v, unsigned int flags,
	qaws_internal_sg_ctx const* c)
{
	return sg_eval(c, u, v, flags, r);
}

/* E, F, G without the singular check (a pole's edge has zero length) */
qaws_status qaws_internal_sg_first_form(double* g, double u, double v, qaws_internal_sg_ctx const* c)
{
	qaws_surface_eval_result r;
	qaws_status st = sg_eval(c, u, v, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r);
	if (st != QAWS_STATUS_OK)
		return st;
	g[0] = sg_dot(r.du, r.du);
	g[1] = sg_dot(r.du, r.dv);
	g[2] = sg_dot(r.dv, r.dv);
	return QAWS_STATUS_OK;
}

/* sqrt(E G - F^2), zero at a pole */
qaws_status qaws_internal_sg_area_element(double* out, double u, double v, qaws_internal_sg_ctx const* c)
{
	double g[3], det;
	qaws_status st = qaws_internal_sg_first_form(g, u, v, c);
	if (st != QAWS_STATUS_OK)
		return st;
	det = g[0] * g[2] - g[1] * g[1];
	*out = det > 0 ? sqrt(det) : 0;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Offsets: exp along the conormals                                        */
/* ------------------------------------------------------------------------ */

/* the base's point at t and the unit velocity a quarter turn left of its
   tangent (side > 0) or right of it */
static qaws_status sg_conormal(sg_ctx const* c, qaws_curve const* base, double t, double side, double* y)
{
	qaws_eval_result_2d e;
	double d[2], a;
	qaws_status st = qaws_curve_evaluate_2d(&e, base, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	if (st != QAWS_STATUS_OK)
		return st;
	d[0] = (double)e.d1.x; d[1] = (double)e.d1.y;
	y[0] = (double)e.position.x; y[1] = (double)e.position.y;
	if ((st = sg_angle(c, y[0], y[1], d, &a)) != QAWS_STATUS_OK)
		return st;
	return sg_dir(c, y[0], y[1], a + (side > 0 ? 0.5 : -0.5) * SG_PI, y + 2);
}

qaws_status qaws_internal_sg_conormal(double* y, qaws_curve const* base, double t, double side, qaws_internal_sg_ctx const* c)
{
	return sg_conormal(c, base, t, side, y);
}

qaws_status qaws_internal_sg_integrate(double* y, double len, qaws_internal_sg_ctx const* c)
{
	return sg_integrate(c, y, len);
}

qaws_status qaws_internal_sg_offset(qaws_curve** out_offset, qaws_curve** out_ray0, qaws_curve** out_ray1,
	qaws_curve const* base, double dist, qaws_internal_sg_ctx const* c)
{
	qaws_range rg = qaws_curve_get_parameter_range(base);
	double t0 = (double)rg.min_value, t1 = (double)rg.max_value, r = fabs(dist), y[4], q0[2], q1[2];
	unsigned int n = 4 * qaws_curve_get_span_count(base);
	qaws_curve *r0 = NULL, *r1 = NULL, *cv = NULL;
	qaws_status st;
	*out_offset = NULL;
	if (out_ray0) *out_ray0 = NULL;
	if (out_ray1) *out_ray1 = NULL;
	if (!(r > 0) || !(t1 > t0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_curve_get_span_count(base) > 0xFFFFFFFFu / 16)   /* n and its 4 (n + 1) sample values count in unsigned int */
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if (n < 16) n = 16;
	/* the conormal geodesics at the ends: the offset starts and ends exactly
	   where they do */
	st = sg_conormal(c, base, t0, dist, y);
	if (st == QAWS_STATUS_OK) st = sg_path(c, y, r, &r0, NULL);
	if (st == QAWS_STATUS_OK) st = sg_conormal(c, base, t1, dist, y);
	if (st == QAWS_STATUS_OK) st = sg_path(c, y, r, &r1, NULL);
	if (st == QAWS_STATUS_OK)
	{
		qaws_eval_result_2d e;
		qaws_range ra = qaws_curve_get_parameter_range(r0), rb = qaws_curve_get_parameter_range(r1);
		qaws_curve_evaluate_2d(&e, r0, ra.max_value, QAWS_EVAL_FLAG_POSITION);
		q0[0] = (double)e.position.x; q0[1] = (double)e.position.y;
		qaws_curve_evaluate_2d(&e, r1, rb.max_value, QAWS_EVAL_FLAG_POSITION);
		q1[0] = (double)e.position.x; q1[1] = (double)e.position.y;
	}
	while (st == QAWS_STATUS_OK)
	{
		double* pts = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 4, (n + 1)));
		double *der, worst = 0;
		unsigned int k;
		if (!pts)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		der = pts + 2 * (n + 1);
		for (k = 0; k <= n && st == QAWS_STATUS_OK; k++)
		{
			if (k == 0) { pts[0] = q0[0]; pts[1] = q0[1]; continue; }
			if (k == n) { pts[2 * n] = q1[0]; pts[2 * n + 1] = q1[1]; continue; }
			st = sg_conormal(c, base, t0 + (t1 - t0) * k / n, dist, y);
			if (st == QAWS_STATUS_OK) st = sg_integrate(c, y, r);
			pts[2 * k] = y[0]; pts[2 * k + 1] = y[1];
		}
		/* d/dk by five-point stencils, one-sided at the ends */
		for (k = 0; k <= n && st == QAWS_STATUS_OK; k++)
		{
			double const* p = pts;
			unsigned int j;
			for (j = 0; j < 2; j++)
			{
				double v;
				if (k >= 2 && k + 2 <= n)
					v = (-p[2 * (k + 2) + j] + 8 * p[2 * (k + 1) + j] - 8 * p[2 * (k - 1) + j] + p[2 * (k - 2) + j]) / 12;
				else if (k == 0)
					v = (-25 * p[j] + 48 * p[2 + j] - 36 * p[4 + j] + 16 * p[6 + j] - 3 * p[8 + j]) / 12;
				else if (k == 1)
					v = (-3 * p[j] - 10 * p[2 + j] + 18 * p[4 + j] - 6 * p[6 + j] + p[8 + j]) / 12;
				else if (k == n)
					v = (25 * p[2 * n + j] - 48 * p[2 * (n - 1) + j] + 36 * p[2 * (n - 2) + j] - 16 * p[2 * (n - 3) + j] + 3 * p[2 * (n - 4) + j]) / 12;
				else
					v = (3 * p[2 * n + j] + 10 * p[2 * (n - 1) + j] - 18 * p[2 * (n - 2) + j] + 6 * p[2 * (n - 3) + j] - p[2 * (n - 4) + j]) / 12;
				der[2 * k + j] = v;
			}
		}
		if (st == QAWS_STATUS_OK)
			st = sg_hermite(pts, der, n + 1, &cv);
		for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			qaws_eval_result_2d e;
			st = sg_conormal(c, base, t0 + (t1 - t0) * (k + 0.5) / n, dist, y);
			if (st == QAWS_STATUS_OK) st = sg_integrate(c, y, r);
			if (st == QAWS_STATUS_OK && qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(k + 0.5), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
			{
				double dd = hypot((double)e.position.x - y[0], (double)e.position.y - y[1]);
				if (dd > worst) worst = dd;
			}
		}
		qaws_internal_free(pts);
		/* (past a cusp of the offset, where the base curves more than 1/r, the
		   fit stops refining: that run lies inside the swept strip) */
		if (st != QAWS_STATUS_OK || worst <= c->tol || n >= 1u << 12)
			break;
		qaws_curve_destroy(cv);
		cv = NULL;
		n *= 2;
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(cv); qaws_curve_destroy(r0); qaws_curve_destroy(r1);
		return st;
	}
	*out_offset = cv;
	if (out_ray0) *out_ray0 = r0; else qaws_curve_destroy(r0);
	if (out_ray1) *out_ray1 = r1; else qaws_curve_destroy(r1);
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_curve_create_offset(qaws_surface_curve** out_curve, qaws_surface_curve const* base, qaws_scalar distance,
	qaws_scalar tolerance)
{
	qaws_surface_curve* c;
	qaws_status st;
	if (!base || !out_curve || !(distance != 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	c = sg_new(base->s, QAWS_SURFACE_CURVE_GEODESIC_OFFSET);
	if (!c)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if ((st = sg_init(&c->ctx, base->s, (double)tolerance)) == QAWS_STATUS_OK)
		st = qaws_internal_sg_offset(&c->uv, NULL, NULL, base->uv, (double)distance, &c->ctx);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_curve_destroy(c);
		return st;
	}
	c->length = -1;
	*out_curve = c;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Distances to the boundary                                               */
/* ------------------------------------------------------------------------ */

/* x moved by whole periods to the copy nearest e */
static void sg_near_copy(sg_ctx const* c, double const* e, double const* x, double* out)
{
	out[0] = x[0]; out[1] = x[1];
	if (c->pu > 0) out[0] += c->pu * floor((e[0] - x[0]) / c->pu + 0.5);
	if (c->pv > 0) out[1] += c->pv * floor((e[1] - x[1]) / c->pv + 0.5);
}

/* the conormal geodesic from base(s) on the side, run t: its end and velocity */
static qaws_status sg_foot_shot(sg_ctx const* c, qaws_curve const* base, double side, double s, double t, double* end, double* vel)
{
	double y[4];
	qaws_status st = sg_conormal(c, base, s, side, y);
	if (st == QAWS_STATUS_OK)
		st = sg_integrate(c, y, t);
	end[0] = y[0]; end[1] = y[1];
	if (vel) { vel[0] = y[2]; vel[1] = y[3]; }
	return st;
}

int qaws_internal_sg_foot(double* s, double* t, qaws_curve const* base, double const* x, double side,
	double lo, double hi, qaws_internal_sg_ctx const* c)
{
	unsigned int it;
	double end[2], vel[2], tx[2], r, ds = 1e-6 * (hi - lo);
	if (*s < lo) *s = lo;
	if (*s > hi) *s = hi;
	if (sg_foot_shot(c, base, side, *s, *t, end, vel) != QAWS_STATUS_OK)
		return 0;
	sg_near_copy(c, end, x, tx);
	r = hypot(end[0] - tx[0], end[1] - tx[1]);
	for (it = 0; it < 40; it++)
	{
		double ep[2], em[2], J[4], det, step[2], fx = end[0] - tx[0], fy = end[1] - tx[1], sp, sm;
		unsigned int k;
		int ok = 0;
		if (r <= 0.05 * c->tol)
			return 1;
		sp = *s + ds; sm = *s - ds;
		if (sp > hi) sp = hi;
		if (sm < lo) sm = lo;
		if (sg_foot_shot(c, base, side, sp, *t, ep, NULL) != QAWS_STATUS_OK || sg_foot_shot(c, base, side, sm, *t, em, NULL) != QAWS_STATUS_OK)
			return 0;
		J[0] = (ep[0] - em[0]) / (sp - sm); J[1] = vel[0];
		J[2] = (ep[1] - em[1]) / (sp - sm); J[3] = vel[1];
		det = J[0] * J[3] - J[1] * J[2];
		if (!(fabs(det) > 0))
			return 0;
		step[0] = (J[3] * fx - J[1] * fy) / det;
		step[1] = (J[0] * fy - J[2] * fx) / det;
		for (k = 0; k < 12; k++)
		{
			double ns = *s - step[0], nt = *t - step[1], ne[2], nv[2], nr, nx[2];
			if (ns < lo) ns = lo;
			if (ns > hi) ns = hi;
			if (nt > 0 && sg_foot_shot(c, base, side, ns, nt, ne, nv) == QAWS_STATUS_OK)
			{
				sg_near_copy(c, ne, x, nx);
				nr = hypot(ne[0] - nx[0], ne[1] - nx[1]);
				if (nr < r)
				{
					*s = ns; *t = nt;
					end[0] = ne[0]; end[1] = ne[1]; vel[0] = nv[0]; vel[1] = nv[1];
					tx[0] = nx[0]; tx[1] = nx[1];
					r = nr;
					ok = 1;
					break;
				}
			}
			step[0] *= 0.5; step[1] *= 0.5;
		}
		if (!ok)
			return r <= 0.05 * c->tol;
	}
	return r <= 0.05 * c->tol;
}

int qaws_internal_sg_reach(double* th, double* L, double const* a, double const* x, qaws_internal_sg_ctx const* c)
{
	double end[2], tx[2], d[2], th0 = *th, L0 = *L;
	unsigned int K;
	if (sg_shoot(c, a, *th, *L, end, NULL) == QAWS_STATUS_OK)
	{
		sg_near_copy(c, end, x, tx);
		if (sg_newton(c, a, tx, th, L))
			return 1;
	}
	/* the target walked in from a along the (u, v) chord (the nearest period copy), each solve warm-starting the next: a
	   first shot straight at a target near the border can leave the domain, or land too far off for Newton */
	d[0] = x[0] - a[0]; d[1] = x[1] - a[1];
	if (c->pu > 0) d[0] -= c->pu * floor(d[0] / c->pu + 0.5);
	if (c->pv > 0) d[1] -= c->pv * floor(d[1] / c->pv + 0.5);
	for (K = 4; K <= 64; K *= 4)
	{
		unsigned int k;
		int ok = 1;
		*th = th0; *L = L0 / K;
		for (k = 1; k <= K && ok; k++)
		{
			double b[2];
			b[0] = a[0] + d[0] * k / K; b[1] = a[1] + d[1] * k / K;
			if (k > 1)
				*L *= (double)k / (k - 1);
			ok = sg_newton(c, a, b, th, L);
		}
		if (ok)
			return 1;
	}
	*th = th0; *L = L0;
	return 0;
}

qaws_status qaws_internal_sg_angle(double* out, double const* d, double u, double v, qaws_internal_sg_ctx const* c)
{
	return sg_angle(c, u, v, d, out);
}

qaws_status qaws_internal_sg_shoot(double* end, double* vel, double const* a, double th, double L, qaws_internal_sg_ctx const* c)
{
	return sg_shoot(c, a, th, L, end, vel);
}

/* ------------------------------------------------------------------------ */
/*  The logarithmic map                                                     */
/* ------------------------------------------------------------------------ */

#define SG_RAYS 64
#define SG_STOPS 48

/* geodesics from p at even angles, their points every `step` of length: stop j of ray i at [i][j], the first at p */
typedef struct sg_fan
{
	double step;
	unsigned int n[SG_RAYS];            /* stops reached, p's included */
	double uv[SG_RAYS][SG_STOPS + 1][2];
	qaws_vec3 x[SG_RAYS][SG_STOPS + 1];
} sg_fan;

static double sg_apart(qaws_vec3 a, qaws_vec3 b)
{
	double const x = (double)a.x - b.x, y = (double)a.y - b.y, z = (double)a.z - b.z;
	return sqrt(x * x + y * y + z * z);
}

static void sg_fan_out(sg_ctx const* c, double const* p, int pole, qaws_vec3 at, double reach, sg_fan* f)
{
	unsigned int i, j;
	f->step = reach / SG_STOPS;
	for (i = 0; i < SG_RAYS; i++)
	{
		double y[4];
		qaws_status st = sg_ray(c, p, pole, 2 * SG_PI * i / SG_RAYS, f->step, y);
		f->uv[i][0][0] = p[0]; f->uv[i][0][1] = p[1];
		f->x[i][0] = at;
		for (j = 1; j <= SG_STOPS && st == QAWS_STATUS_OK; j++)
		{
			qaws_surface_eval_result r;
			if (j > 1 && (st = sg_integrate(c, y, f->step)) != QAWS_STATUS_OK)
				break;
			if ((st = sg_eval(c, y[0], y[1], QAWS_SURFACE_EVAL_POSITION, &r)) != QAWS_STATUS_OK)
				break;
			f->uv[i][j][0] = y[0]; f->uv[i][j][1] = y[1];
			f->x[i][j] = r.position;
		}
		f->n[i] = j;
	}
}

/* the angle and length of the fan's stop [i][j] moved to where the fan's lines about it, taken straight, pass nearest q */
static void sg_fan_guess(sg_fan const* f, unsigned int i, unsigned int j, qaws_vec3 at, double* th, double* L)
{
	unsigned int const a = (i + SG_RAYS - 1) % SG_RAYS, b = (i + 1) % SG_RAYS, lo = j < f->n[a] ? a : i, hi = j < f->n[b] ? b : i;
	unsigned int const last = j + 1 < f->n[i] ? j + 1 : j;
	double const dth = 2 * SG_PI / SG_RAYS * ((lo != i) + (hi != i)), ds = f->step * (last - (j - 1));
	qaws_vec3 const *x = &f->x[i][j], *t0 = &f->x[lo][j], *t1 = &f->x[hi][j], *s0 = &f->x[i][j - 1], *s1 = &f->x[i][last];
	qaws_vec3 t, s, d;
	double tt, ts, ss, td, sd, det, mt, ms;
	if (!(dth > 0))
		return;
	t.x = t1->x - t0->x; t.y = t1->y - t0->y; t.z = t1->z - t0->z;
	s.x = s1->x - s0->x; s.y = s1->y - s0->y; s.z = s1->z - s0->z;
	d.x = at.x - x->x; d.y = at.y - x->y; d.z = at.z - x->z;
	tt = sg_dot(t, t); ts = sg_dot(t, s); ss = sg_dot(s, s); td = sg_dot(t, d); sd = sg_dot(s, d);
	det = tt * ss - ts * ts;
	if (!(det > 1e-3 * tt * ss))
		return;
	/* (no farther than the next stops) */
	mt = (ss * td - ts * sd) / det * dth;
	ms = (tt * sd - ts * td) / det * ds;
	*th += fmax(-2 * SG_PI / SG_RAYS, fmin(2 * SG_PI / SG_RAYS, mt));
	*L += fmax(-0.9 * f->step, fmin(f->step, ms));
}

/* the shortest geodesic from p to q aimed from the fan's stops nearer q than those about them, the ones that look shortest first */
static int sg_fan_aim(sg_ctx const* c, sg_fan const* f, double const* p, double const* q, qaws_vec3 at, double* th, double* L)
{
	/* shortcut: the 32 that come first by length, more when a surface folds over itself more often than that within reach */
	struct { double th, L; unsigned int i, j; } aim[32];
	int found = 0;
	unsigned int i, j, k, n = 0;
	double const straight = sg_apart(f->x[0][0], at);
	/* (nearer than the first stops, or about there: straight at it) */
	if (straight < 2 * f->step)
	{
		int const pole = sg_pole(c, p);
		double d[2], to[2];
		sg_near_copy(c, p, q, to);
		d[0] = to[0] - p[0]; d[1] = to[1] - p[1];
		if (pole)
			aim[0].th = 2 * SG_PI * (q[0] - c->u0) / (c->pu * pole);
		if (pole || sg_angle(c, p[0], p[1], d, &aim[0].th) == QAWS_STATUS_OK)
		{
			aim[0].L = straight; aim[0].i = aim[0].j = 0;
			n = 1;
		}
	}
	for (j = 1; j <= SG_STOPS && n < 32; j++)
		for (i = 0; i < SG_RAYS && n < 32; i++)
		{
			double d, wide = 0;
			int least = j < f->n[i];
			if (!least)
				continue;
			d = sg_apart(f->x[i][j], at);
			for (k = 0; k < 4 && least; k++)
			{
				unsigned int const ni = k < 2 ? (i + (k ? 1 : SG_RAYS - 1)) % SG_RAYS : i, nj = k < 2 ? j : k == 2 ? j - 1 : j + 1;
				if (nj >= f->n[ni])
					continue;
				least = d <= sg_apart(f->x[ni][nj], at);
				wide = fmax(wide, sg_apart(f->x[ni][nj], f->x[i][j]));
			}
			if (!least || d > 2 * wide)
				continue;
			aim[n].th = 2 * SG_PI * i / SG_RAYS; aim[n].L = f->step * j; aim[n].i = i; aim[n].j = j;
			sg_fan_guess(f, i, j, at, &aim[n].th, &aim[n].L);
			n++;
		}
	while (n)
	{
		double t, l, to[2];
		for (k = 0, i = 1; i < n; i++)
			if (aim[i].L < aim[k].L)
				k = i;
		/* (a guess is within a stop of its geodesic's length) */
		if (found && aim[k].L > *L + f->step)
			break;
		t = aim[k].th; l = aim[k].L;
		sg_near_copy(c, f->uv[aim[k].i][aim[k].j], q, to);
		if (!aim[k].j && sg_pole(c, p))
			to[0] = q[0];
		if (sg_newton(c, p, to, &t, &l) && (!found || l < *L))
		{
			*th = t; *L = l;
			found = 1;
		}
		aim[k] = aim[--n];
	}
	return found;
}

/* a pole seen from a place: the place's angle about it (as a shot's from the pole) and distance, and the way from the place to it
   as an angle there */
typedef struct sg_leg { double th, L, back; } sg_leg;

static int sg_leg_to(sg_ctx const* c, double const* pole, double const* p, sg_leg* o)
{
	double end[2], v[2];
	qaws_surface_eval_result a, b;
	if (sg_eval(c, pole[0], pole[1], QAWS_SURFACE_EVAL_POSITION, &a) != QAWS_STATUS_OK || sg_eval(c, p[0], p[1], QAWS_SURFACE_EVAL_POSITION, &b) != QAWS_STATUS_OK)
		return 0;
	o->th = 2 * SG_PI * (p[0] - c->u0) / (c->pu * sg_pole(c, pole));
	o->L = sg_apart(a.position, b.position);
	if (qaws_internal_sg_reach(&o->th, &o->L, pole, p, c) && sg_shoot(c, pole, o->th, o->L, end, v) == QAWS_STATUS_OK)
	{
		v[0] = -v[0]; v[1] = -v[1];
	}
	else
	{
		/* (too close to the pole for a shot from it: along the meridian) */
		if (!(o->L <= 1e-3 * sg_chord_length(c, pole, p) + 1e-2 * c->tol) && !(fabs(p[1] - pole[1]) <= (QAWS_SCALAR_IS_FLOAT ? 2e-3 : 1e-5) * (c->v1 - c->v0)))
			return 0;
		v[0] = 0; v[1] = pole[1] - p[1];
	}
	return sg_angle(c, p[0], p[1], v, &o->back) == QAWS_STATUS_OK;
}

/* a shot's end in space, and its unit velocity there */
static int sg_land(sg_ctx const* c, double const* a, double th, double L, double* x, double* t)
{
	double end[2], v[2];
	qaws_surface_eval_result r;
	if (!(L > 0) || sg_shoot(c, a, th, L, end, v) != QAWS_STATUS_OK ||
		sg_eval(c, end[0], end[1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r) != QAWS_STATUS_OK)
		return 0;
	x[0] = (double)r.position.x; x[1] = (double)r.position.y; x[2] = (double)r.position.z;
	t[0] = v[0] * r.du.x + v[1] * r.dv.x; t[1] = v[0] * r.du.y + v[1] * r.dv.y; t[2] = v[0] * r.du.z + v[1] * r.dv.z;
	return 1;
}

/* Newton as sg_newton, the miss measured in space: near a pole a hair on the surface is a long way in u. t: the way it arrives */
static int sg_newton_space(sg_ctx const* c, double const* a, qaws_vec3 b, double* th, double* L, double* t)
{
	double const dth = QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-6, want = fmax(0.05 * c->tol, (QAWS_SCALAR_IS_FLOAT ? 5e-6 : 1e-14) * *L);
	double x[3], last = HUGE_VAL;
	unsigned int it, k;
	for (it = 0; it < 30; it++)
	{
		double xp[3], xm[3], tt[3], d[3], miss, along = 0, side = 0, ss = 0;
		if (!sg_land(c, a, *th, *L, x, t))
			return 0;
		d[0] = (double)b.x - x[0]; d[1] = (double)b.y - x[1]; d[2] = (double)b.z - x[2];
		miss = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
		if (miss <= want)
			return 1;
		if (!(miss < last) || !sg_land(c, a, *th + dth, *L, xp, tt) || !sg_land(c, a, *th - dth, *L, xm, tt))
			return 0;
		last = miss;
		/* (the shots about it land square to it) */
		for (k = 0; k < 3; k++)
		{
			double const e = (xp[k] - xm[k]) / (2 * dth);
			along += d[k] * t[k]; side += d[k] * e; ss += e * e;
		}
		if (!(ss > 0))
			return 0;
		*th += side / ss; *L += along;
	}
	return 0;
}

/* how far apart the shots from a pole land at the length L, per radian between them, and how fast that grows, against itself */
static int sg_spread(sg_ctx const* c, double const* pole, double th, double L, double* m, double* grow)
{
	double const dth = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-4, h = (QAWS_SCALAR_IS_FLOAT ? 2e-2 : 1e-3) * L;
	double wide[2];
	unsigned int i;
	for (i = 0; i < 2; i++)
	{
		double x[3], y[3], t[3];
		if (!sg_land(c, pole, th + dth, i ? L + h : L - h, x, t) || !sg_land(c, pole, th - dth, i ? L + h : L - h, y, t))
			return 0;
		wide[i] = sqrt((x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]) + (x[2] - y[2]) * (x[2] - y[2])) / (2 * dth);
	}
	*m = 0.5 * (wide[0] + wide[1]);
	if (!(*m > 0))
		return 0;
	*grow = (wide[1] - wide[0]) / (2 * h * *m);
	return 1;
}

/* from p to q round a pole, their legs to it known: aimed as if the surface were flat about the pole, from the end farther from it.
   th, L: as set off with from p. at, to: their points */
static int sg_round_pole(sg_ctx const* c, double const* pole, double const* p, double const* q, sg_leg const* lp, sg_leg const* lq, qaws_vec3 at, qaws_vec3 to, double* th, double* L)
{
	int const back = lq->L > lp->L;
	sg_leg const *f = back ? lq : lp, *n = back ? lp : lq;
	double const turn = remainder(n->th - f->th, 2 * SG_PI);
	double t[3], len = hypot(f->L - n->L * cos(turn), n->L * sin(turn)), a = f->back + atan2(-n->L * sin(turn), f->L - n->L * cos(turn));
	double const near = n->L / f->L;
	int const close = near <= (QAWS_SCALAR_IS_FLOAT ? 4e-3 : 1e-6);
	if (close || !sg_newton_space(c, back ? q : p, back ? at : to, &a, &len, t))
	{
		/* close by the pole no shot is needed: to second order, how the shots from the pole spread says it */
		double m, grow;
		if ((close || near <= (QAWS_SCALAR_IS_FLOAT ? 2e-2 : 1e-4)) && sg_spread(c, pole, f->th, f->L, &m, &grow))
		{
			*th = back ? n->back + SG_PI - turn - n->L * sin(turn) * grow : f->back - n->L * sin(turn) / m;
			*L = f->L - n->L * cos(turn) + 0.5 * n->L * n->L * sin(turn) * sin(turn) * grow;
			return 1;
		}
		/* (straight over the pole, where no shot passes: along the two legs) */
		if (!(fabs(fabs(turn) - SG_PI) <= 1e-4))
			return 0;
		*th = lp->back; *L = lp->L + lq->L;
		return 1;
	}
	if (back)
	{
		/* the way it arrives, turned round, in p's own frame */
		qaws_surface_eval_result r;
		double e, g, cx, cy, cz, cl, x, y;
		if (sg_eval(c, p[0], p[1], QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r) != QAWS_STATUS_OK)
			return 0;
		cx = (double)r.du.y * r.dv.z - (double)r.du.z * r.dv.y; cy = (double)r.du.z * r.dv.x - (double)r.du.x * r.dv.z;
		cz = (double)r.du.x * r.dv.y - (double)r.du.y * r.dv.x;
		e = sqrt(sg_dot(r.du, r.du)); cl = sqrt(cx * cx + cy * cy + cz * cz); g = e * cl;
		if (!(g > 0))
			return 0;
		x = -(t[0] * r.du.x + t[1] * r.du.y + t[2] * r.du.z) / e;
		y = -(t[0] * (cy * r.du.z - cz * r.du.y) + t[1] * (cz * r.du.x - cx * r.du.z) + t[2] * (cx * r.du.y - cy * r.du.x)) / g;
		a = atan2(y, x);
	}
	*th = a; *L = len;
	return 1;
}

/* a point the surface is seen from: its own place, the surface's poles and the way to them, and the geodesics run from it */
typedef struct sg_from
{
	sg_ctx c;
	double a[2], reach;
	qaws_vec3 at;
	int pole;
	unsigned int n;             /* poles besides itself */
	double poles[2][2], meridian;
	sg_leg from[2];
	sg_fan* fan;                /* (step 0: not run yet) */
} sg_from;

static qaws_status sg_from_init(sg_from* F, qaws_surface const* surface, qaws_vec2 p, qaws_scalar tolerance)
{
	sg_ctx* c = &F->c;
	qaws_surface_eval_result r;
	unsigned int k;
	qaws_status st;
	memset(F, 0, sizeof *F);
	if ((st = sg_init(c, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	F->a[0] = (double)p.x; F->a[1] = (double)p.y;
	F->pole = sg_pole(c, F->a);
	if (!F->pole && (st = sg_metric(c, F->a[0], F->a[1], NULL, NULL)) != QAWS_STATUS_OK)
		return st;
	if ((st = sg_eval(c, F->a[0], F->a[1], QAWS_SURFACE_EVAL_POSITION, &r)) != QAWS_STATUS_OK)
		return st;
	F->at = r.position;
	/* the surface's poles, and the way to them */
	for (k = 0; k < 2 && !F->pole; k++)
	{
		F->poles[F->n][0] = c->u0; F->poles[F->n][1] = k ? c->v1 : c->v0;
		F->n += sg_pole(c, F->poles[F->n]) && sg_leg_to(c, F->poles[F->n], F->a, &F->from[F->n]);
	}
	if (F->n)
	{
		double e0[2], e1[2];
		e0[0] = e1[0] = c->u0; e0[1] = c->v0; e1[1] = c->v1;
		F->meridian = sg_chord_length(c, e0, e1);
	}
	F->fan = (sg_fan*)qaws_internal_zalloc(1, sizeof(sg_fan));
	return F->fan ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
}

/* the reach grown to a point: no farther than the straight (u, v) way to it */
static void sg_from_reach(sg_from* F, double const* q)
{
	double to[2];
	sg_near_copy(&F->c, F->a, q, to);
	F->reach = fmax(F->reach, 1.02 * sg_chord_length(&F->c, F->a, to));
}

/* one point's logarithm; F is only read once its fan is run */
static qaws_status sg_from_log(qaws_vec2* out, sg_from* F, qaws_vec2 point)
{
	sg_ctx const* c = &F->c;
	qaws_surface_eval_result e;
	double q[2], th = 0, L = 0;
	int ok;
	unsigned int k;
	qaws_status st;
	q[0] = (double)point.x; q[1] = (double)point.y;
	if ((st = sg_eval(c, q[0], q[1], QAWS_SURFACE_EVAL_POSITION, &e)) != QAWS_STATUS_OK)
		return st;
	if (sg_apart(e.position, F->at) <= 1e-3 * c->tol)
	{
		out->x = out->y = 0;
		return QAWS_STATUS_OK;
	}
	if (sg_pole(c, q))
	{
		/* to a pole: from it along p's meridian (no shot can be aimed to end on one), the way back turned round */
		double end[2], v[2];
		int const side = sg_pole(c, q);
		th = 2 * SG_PI * (F->a[0] - c->u0) / (c->pu * side);
		L = sg_apart(e.position, F->at);
		ok = !F->pole && qaws_internal_sg_reach(&th, &L, q, F->a, c) && sg_shoot(c, q, th, L, end, v) == QAWS_STATUS_OK;
		if (ok)
		{
			v[0] = -v[0]; v[1] = -v[1];
			ok = sg_angle(c, F->a[0], F->a[1], v, &th) == QAWS_STATUS_OK;
		}
	}
	else
	{
		sg_leg leg[2];
		int have[2] = { 0, 0 };
		ok = 0;
		/* where one end is close to a pole, against the other: the coordinates turn too fast there to be aimed in */
		for (k = 0; k < F->n && !ok; k++)
		{
			have[k] = sg_leg_to(c, F->poles[k], q, &leg[k]);
			if (have[k] && (fmin(leg[k].L, F->from[k].L) < 0.1 * fmax(leg[k].L, F->from[k].L) || fmax(leg[k].L, F->from[k].L) < 0.05 * F->meridian))
				ok = sg_round_pole(c, F->poles[k], F->a, q, &F->from[k], &leg[k], F->at, e.position, &th, &L);
		}
		if (!ok)
		{
			if (!F->fan->step)
				sg_fan_out(c, F->a, F->pole, F->at, F->reach, F->fan);
			ok = sg_fan_aim(c, F->fan, F->a, q, e.position, &th, &L);
			/* straight over a pole, where no shot of the fan passes */
			for (k = 0; k < F->n; k++)
				if (have[k] && fabs(fabs(remainder(leg[k].th - F->from[k].th, 2 * SG_PI)) - SG_PI) <= 1e-4 && (!ok || leg[k].L + F->from[k].L < L))
				{
					th = F->from[k].back; L = leg[k].L + F->from[k].L; ok = 1;
				}
			/* none, or one longer than the way over a pole: round it */
			for (k = 0; k < F->n; k++)
			{
				double t, l;
				if (have[k] && (!ok || L > leg[k].L + F->from[k].L) &&
					sg_round_pole(c, F->poles[k], F->a, q, &F->from[k], &leg[k], F->at, e.position, &t, &l) && (!ok || l < L))
				{
					th = t; L = l; ok = 1;
				}
			}
		}
	}
	if (!ok && !F->pole && !sg_pole(c, q))
	{
		double d[2], to[2];
		sg_near_copy(c, F->a, q, to);
		d[0] = to[0] - F->a[0]; d[1] = to[1] - F->a[1];
		L = sg_chord_length(c, F->a, to);
		ok = sg_angle(c, F->a[0], F->a[1], d, &th) == QAWS_STATUS_OK && qaws_internal_sg_reach(&th, &L, F->a, q, c);
	}
	out->x = (qaws_scalar)(ok ? L * cos(th) : HUGE_VAL);
	out->y = (qaws_scalar)(ok ? L * sin(th) : HUGE_VAL);
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_log(qaws_vec2* out_coordinates, qaws_surface const* surface, qaws_vec2 p, qaws_vec2 const* points,
	unsigned int count, qaws_scalar tolerance)
{
	sg_from F;
	unsigned int i;
	qaws_status st;
	if (!surface || (count && (!out_coordinates || !points)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < count; i++)
		if (!isfinite((double)points[i].x) || !isfinite((double)points[i].y))
			return QAWS_STATUS_INVALID_ARGUMENT;
	st = sg_from_init(&F, surface, p, tolerance);
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		double q[2];
		q[0] = (double)points[i].x; q[1] = (double)points[i].y;
		sg_from_reach(&F, q);
	}
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		st = sg_from_log(&out_coordinates[i], &F, points[i]);
	qaws_internal_free(F.fan);
	return st;
}

struct qaws_tangent_map
{
	sg_from F;
};

void qaws_tangent_map_destroy(qaws_tangent_map* map)
{
	if (!map)
		return;
	qaws_internal_free(map->F.fan);
	qaws_internal_free(map);
}

qaws_status qaws_tangent_map_create(qaws_tangent_map** out_map, qaws_surface const* surface, qaws_vec2 p, qaws_scalar distance,
	qaws_scalar tolerance)
{
	qaws_tangent_map* map;
	qaws_status st;
	if (out_map)
		*out_map = NULL;
	if (!out_map || !surface || !(distance >= 0) || !isfinite((double)distance) || !isfinite((double)p.x) || !isfinite((double)p.y))
		return QAWS_STATUS_INVALID_ARGUMENT;
	map = (qaws_tangent_map*)qaws_internal_zalloc(1, sizeof *map);
	if (!map)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	st = sg_from_init(&map->F, surface, p, tolerance);
	if (st == QAWS_STATUS_OK)
	{
		sg_ctx const* c = &map->F.c;
		unsigned int i;
		map->F.reach = 1.02 * (double)distance;
		/* the whole surface: to the farthest of 9 x 9 places of it */
		for (i = 0; i < 81 && !(distance > 0); i++)
		{
			double q[2];
			q[0] = c->u0 + (c->u1 - c->u0) * (i % 9) / 8; q[1] = c->v0 + (c->v1 - c->v0) * (i / 9) / 8;
			sg_from_reach(&map->F, q);
		}
		if (map->F.reach > 0)
			sg_fan_out(c, map->F.a, map->F.pole, map->F.at, map->F.reach, map->F.fan);
		else
			st = QAWS_STATUS_NUMERICAL_FAILURE;
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_tangent_map_destroy(map);
		return st;
	}
	*out_map = map;
	return QAWS_STATUS_OK;
}

typedef struct sg_map_job
{
	sg_from* F;
	qaws_vec2 const* in;
	qaws_vec2* out;
} sg_map_job;

static qaws_status sg_log_chunk(void* user, unsigned int chunk, unsigned int begin, unsigned int end)
{
	sg_map_job const* j = (sg_map_job const*)user;
	qaws_status st = QAWS_STATUS_OK;
	unsigned int i;
	(void)chunk;
	for (i = begin; i < end && st == QAWS_STATUS_OK; i++)
		st = isfinite((double)j->in[i].x) && isfinite((double)j->in[i].y) ? sg_from_log(&j->out[i], j->F, j->in[i]) : QAWS_STATUS_INVALID_ARGUMENT;
	return st;
}

static qaws_status sg_exp_chunk(void* user, unsigned int chunk, unsigned int begin, unsigned int end)
{
	sg_map_job const* j = (sg_map_job const*)user;
	sg_ctx const* c = &j->F->c;
	unsigned int i;
	(void)chunk;
	for (i = begin; i < end; i++)
	{
		double const x = (double)j->in[i].x, y = (double)j->in[i].y, L = hypot(x, y);
		double end_at[2];
		end_at[0] = j->F->a[0]; end_at[1] = j->F->a[1];
		if (!isfinite(L))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (L > 0 && sg_shoot(c, j->F->a, atan2(y, x), L, end_at, NULL) != QAWS_STATUS_OK)
			j->out[i].x = j->out[i].y = (qaws_scalar)HUGE_VAL;
		else
		{
			j->out[i].x = (qaws_scalar)sg_wrap(end_at[0], c->u0, c->pu);
			j->out[i].y = (qaws_scalar)sg_wrap(end_at[1], c->v0, c->pv);
		}
	}
	return QAWS_STATUS_OK;
}

static qaws_status sg_map_run(qaws_vec2* out, qaws_tangent_map const* map, qaws_vec2 const* in, unsigned int count,
	qaws_status (*chunk)(void*, unsigned int, unsigned int, unsigned int), qaws_batch_executor const* executor)
{
	sg_map_job j;
	if (!map || (count && (!out || !in)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	j.F = (sg_from*)&map->F; j.in = in; j.out = out;
	return qaws_internal_parallel(count, 16, chunk, &j, executor);
}

qaws_status qaws_tangent_map_log(qaws_vec2* out_coordinates, qaws_tangent_map const* map, qaws_vec2 const* points, unsigned int count,
	qaws_batch_executor const* executor)
{
	return sg_map_run(out_coordinates, map, points, count, sg_log_chunk, executor);
}

qaws_status qaws_tangent_map_exp(qaws_vec2* out_points, qaws_tangent_map const* map, qaws_vec2 const* coordinates, unsigned int count,
	qaws_batch_executor const* executor)
{
	return sg_map_run(out_points, map, coordinates, count, sg_exp_chunk, executor);
}

/* ------------------------------------------------------------------------ */
/*  Averages of points                                                      */
/* ------------------------------------------------------------------------ */

typedef struct sg_center
{
	sg_ctx c;
	qaws_surface const* s;
	qaws_vec2 const* points;
	qaws_scalar const* weights;
	unsigned int count, power;
	qaws_scalar tol;
	qaws_vec2* xy;       /* the points seen from the place last summed at */
} sg_center;

static double sg_center_weight(sg_center const* a, unsigned int i) { return a->weights ? (double)a->weights[i] : 1; }

/* the sum at p, HUGE_VAL when a point is not reached */
static qaws_status sg_center_sum(sg_center* a, qaws_vec2 p, double* out)
{
	unsigned int i;
	qaws_status const st = qaws_surface_log(a->xy, a->s, p, a->points, a->count, a->tol);
	*out = 0;
	for (i = 0; i < a->count && st == QAWS_STATUS_OK; i++)
	{
		double const l = hypot((double)a->xy[i].x, (double)a->xy[i].y), w = sg_center_weight(a, i);
		if (w > 0)
			*out += w * (a->power == 1 ? l : l * l);
	}
	return st;
}

/* from the place last summed at to the average as if the surface were flat; 0: it is there. *far: the farthest point's distance */
static int sg_center_step(sg_center const* a, double* v, double* far)
{
	double gx = 0, gy = 0, xx = 0, xy = 0, yy = 0, held = 0, all = 0, pull, det;
	unsigned int i;
	*far = 0;
	for (i = 0; i < a->count; i++)
	{
		double const x = (double)a->xy[i].x, y = (double)a->xy[i].y, l = hypot(x, y), w = sg_center_weight(a, i);
		double const stiff = a->power == 1 ? w / l : w;
		if (!(w > 0))
			continue;
		*far = fmax(*far, l);
		if (a->power == 1 && l <= a->c.tol)
		{
			held += w; /* a point under the place holds it by its weight, whichever way it is pulled */
			continue;
		}
		gx += stiff * x; gy += stiff * y; all += stiff;
		if (l > 0)
		{
			xx += stiff * y * y / (l * l); xy -= stiff * x * y / (l * l); yy += stiff * x * x / (l * l);
		}
	}
	pull = hypot(gx, gy);
	if (!(all > 0) || pull <= held)
		return 0;
	v[0] = gx / all * (1 - held / pull); v[1] = gy / all * (1 - held / pull);
	/* the median by Newton's step, unless the points are in line with the place */
	det = xx * yy - xy * xy;
	if (a->power == 1 && held == 0 && det > 1e-6 * all * all)
	{
		v[0] = (yy * gx - xy * gy) / det; v[1] = (xx * gy - xy * gx) / det;
	}
	return 1;
}

/* the (at most 4) points the others are the nearest to in sum, straight through space, least first; of 1024 of them spread through the
   list where there are more */
static qaws_status sg_center_starts(sg_center const* a, unsigned int* start, unsigned int* out_n)
{
	unsigned int const tried = a->count < 1024 ? a->count : 1024;
	double sums[4] = { HUGE_VAL, HUGE_VAL, HUGE_VAL, HUGE_VAL };
	unsigned int i, j, k, n = 0;
	qaws_vec3* x = (qaws_vec3*)qaws_internal_zalloc(a->count, sizeof(qaws_vec3));
	if (!x)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < a->count; i++)
	{
		qaws_surface_eval_result r;
		qaws_status const st = sg_eval(&a->c, (double)a->points[i].x, (double)a->points[i].y, QAWS_SURFACE_EVAL_POSITION, &r);
		if (st != QAWS_STATUS_OK)
		{
			qaws_internal_free(x);
			return st;
		}
		x[i] = r.position;
	}
	for (k = 0; k < tried; k++)
	{
		unsigned int const at = (unsigned int)((unsigned long long)k * a->count / tried);
		double sum = 0;
		for (i = 0; i < a->count; i++)
		{
			double const l = sg_apart(x[i], x[at]);
			sum += sg_center_weight(a, i) * (a->power == 1 ? l : l * l);
		}
		for (j = n < 4 ? n : 4; j > 0 && sum < sums[j - 1]; j--)
			if (j < 4)
			{
				sums[j] = sums[j - 1]; start[j] = start[j - 1];
			}
		if (j < 4)
		{
			sums[j] = sum; start[j] = at;
			n += n < 4;
		}
	}
	qaws_internal_free(x);
	*out_n = n;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_find_center(qaws_vec2* out_center, qaws_scalar* out_sum, qaws_surface const* surface, qaws_vec2 const* points,
	qaws_scalar const* weights, unsigned int count, unsigned int power, qaws_scalar tolerance)
{
	double const noise = sizeof(qaws_scalar) == 4 ? 1e-6 : 1e-14;
	sg_center a;
	qaws_vec2 p = { 0, 0 };
	unsigned int start[4];
	double sum = HUGE_VAL, last = HUGE_VAL, all = 0, B[4] = { 1, 0, 0, 1 }, was[2] = { 0, 0 }, moved[2] = { 0, 0 };
	int learnt = 0;
	unsigned int i, k;
	qaws_status st;
	if (!surface || !points || !count || !out_center || (power != 1 && power != 2))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&a, 0, sizeof(a));
	for (i = 0; i < count; i++)
	{
		double const w = weights ? (double)weights[i] : 1;
		if (!(w >= 0) || !isfinite(w) || !isfinite((double)points[i].x) || !isfinite((double)points[i].y))
			return QAWS_STATUS_INVALID_ARGUMENT;
		all += w;
	}
	if (!(all > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if ((st = sg_init(&a.c, surface, (double)tolerance)) != QAWS_STATUS_OK)
		return st;
	a.s = surface; a.points = points; a.weights = weights; a.count = count; a.power = power; a.tol = tolerance;
	a.xy = (qaws_vec2*)qaws_internal_zalloc(count, sizeof(qaws_vec2));
	if (!a.xy)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	st = sg_center_starts(&a, start, &k);
	for (i = 0; i < k && st == QAWS_STATUS_OK; i++)
	{
		double there;
		if ((st = sg_center_sum(&a, points[start[i]], &there)) == QAWS_STATUS_OK && there < sum)
		{
			sum = there; p = points[start[i]];
		}
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_internal_free(a.xy);
		return st;
	}
	if (!isfinite(sum))
	{
		qaws_internal_free(a.xy);
		return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	for (k = 0; k < 200; k++)
	{
		double from[2], v[2], go[2], length, step, far, det, there = sum;
		int pole, taken = 0;
		/* (the points seen from p: a try that went no lower left them seen from elsewhere) */
		if ((st = sg_center_sum(&a, p, &sum)) != QAWS_STATUS_OK || !sg_center_step(&a, v, &far))
			break;
		length = hypot(v[0], v[1]);
		if (length <= a.c.tol)
			break;
		/* how the flat average falls short as the surface bends, learnt from one step to the next (Broyden's update) */
		if (learnt)
		{
			double const ss = moved[0] * moved[0] + moved[1] * moved[1];
			double const ex = was[0] - v[0] - B[0] * moved[0] - B[1] * moved[1], ey = was[1] - v[1] - B[2] * moved[0] - B[3] * moved[1];
			B[0] += ex * moved[0] / ss; B[1] += ex * moved[1] / ss; B[2] += ey * moved[0] / ss; B[3] += ey * moved[1] / ss;
		}
		det = B[0] * B[3] - B[1] * B[2];
		go[0] = (B[3] * v[0] - B[1] * v[1]) / det; go[1] = (B[0] * v[1] - B[2] * v[0]) / det;
		if (!(det > 0) || !(go[0] * v[0] + go[1] * v[1] > 0.1 * length * hypot(go[0], go[1])) || !(hypot(go[0], go[1]) < 10 * length))
		{
			B[0] = B[3] = 1; B[1] = B[2] = 0;
			go[0] = v[0]; go[1] = v[1];
		}
		was[0] = v[0]; was[1] = v[1];
		length = hypot(go[0], go[1]);
		learnt = 0;
		from[0] = (double)p.x; from[1] = (double)p.y;
		pole = sg_pole(&a.c, from);
		for (step = fmin(1, far / length), i = 0; i < 12 && !taken; step *= 0.5, i++)
		{
			double y[4];
			qaws_vec2 to;
			/* shortcut: a way that leaves the surface is only shortened, slide along the border when averages on it matter */
			if (sg_ray(&a.c, from, pole, atan2(go[1], go[0]), step * length, y) != QAWS_STATUS_OK)
				continue;
			to.x = (qaws_scalar)sg_wrap(y[0], a.c.u0, a.c.pu); to.y = (qaws_scalar)sg_wrap(y[1], a.c.v0, a.c.pv);
			if (sg_center_sum(&a, to, &there) == QAWS_STATUS_OK && there <= sum * (1 + noise))
			{
				p = to; taken = learnt = 1;
				moved[0] = step * go[0]; moved[1] = step * go[1];
				/* beside a pole the coordinates turn too fast to come closer: the pole itself, if no worse */
				for (pole = 0; pole < 2; pole++)
				{
					qaws_vec2 end;
					double e[2], at;
					e[0] = a.c.u0; e[1] = pole ? a.c.v1 : a.c.v0;
					if (!(fabs((double)to.y - e[1]) <= 1e-2 * (a.c.v1 - a.c.v0)) || !sg_pole(&a.c, e))
						continue;
					end.x = (qaws_scalar)e[0]; end.y = (qaws_scalar)e[1];
					if (sg_center_sum(&a, end, &at) == QAWS_STATUS_OK && at <= there * (1 + noise))
					{
						there = at; p = end;
						learnt = 0; /* (another frame) */
						B[0] = B[3] = 1; B[1] = B[2] = 0;
					}
				}
			}
		}
		/* (no lower, or down to rounding and the steps no longer shrinking) */
		if (!taken || (there >= sum * (1 - noise) && length > 0.5 * last))
			break;
		last = length;
	}
	/* a median coming close to a point it is held by: that point */
	if (st == QAWS_STATUS_OK && power == 1 && (st = sg_center_sum(&a, p, &sum)) == QAWS_STATUS_OK)
	{
		double least = HUGE_VAL, there;
		unsigned int near = 0;
		for (i = 0; i < count; i++)
		{
			double const l = hypot((double)a.xy[i].x, (double)a.xy[i].y);
			if (sg_center_weight(&a, i) > 0 && l < least)
			{
				least = l; near = i;
			}
		}
		if (sg_center_sum(&a, points[near], &there) == QAWS_STATUS_OK && there <= sum)
		{
			sum = there; p = points[near];
		}
	}
	if (st == QAWS_STATUS_OK)
	{
		*out_center = p;
		if (out_sum)
			*out_sum = (qaws_scalar)sum;
	}
	qaws_internal_free(a.xy);
	return st;
}
