/*
 * Operations on B-rep shells (qaws_brep_ops.h), all through one arrangement
 * of faces:
 *
 *   paths     curves in space, each on one or two faces by (u, v) curves of
 *             one parameter: the faces' sides, the curves faces of the two
 *             operands cross in, the sides of one operand lying on a face of
 *             the other;
 *   vertices  the sides' ends, the places cuts cross sides, the cuts' ends,
 *             one for all those within the tolerance;
 *   segments  every path split at every vertex on it; segments of the same
 *             ends and the same middle are one edge;
 *   pieces    each face walked along its sides and the cuts inside it;
 *   classes   a piece is inside or outside the other operand by the side of
 *             that operand's face it leaves a cut on; pieces no cut bounds
 *             take their neighbour's class, or a ray's.
 */

#include "qaws_platform.h"
#include "qaws_brep_ops.h"
#include "qaws_composite.h"
#include "internal/qaws_internal_bezier_chain.h"
#include "internal/qaws_internal_brep.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_types.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_hermite.h"
#include "qaws_inspect.h"
#include "qaws_operations.h"
#include "qaws_path.h"
#include "qaws_shatter.h"
#include "qaws_surface.h"
#include "qaws_surface_batch.h"
#include "qaws_surface_batch_intersect.h"
#include "qaws_surface_bilinear.h"
#include "qaws_surface_nurbs.h"
#include "qaws_surface_trim.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define BO_NONE 0xFFFFFFFFu
#define BO_GRID 16                     /* a face's samples a side, less one: where closest points start */
#define BO_FIT_MAX 1024                /* spans of a fitted curve at most */
#define BO_EPS (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9)   /* a parameter's rounding, of its range */

typedef struct bo_face
{
	qaws_surface const* s;
	qaws_surface const* base;          /* s itself when not trimmed */
	unsigned int solid;                /* 0, 1: the operand */
	unsigned int base_id;              /* among its operand's different bases */
	int rev;
	int whole;                         /* its sides are its domain's */
	int cut;                           /* a cut splits it */
	double lo[2], hi[2];               /* the base's domain */
	double per[2];                     /* its width where the base closes on itself that way, else 0 */
	int flat;                          /* its samples lie on a plane, evenly: an affine map of (u, v) */
	int pole[4];                       /* the sides u = lo, u = hi, v = lo, v = hi: one point in space */
	double blo[3], bhi[3];             /* the box of its samples, a little wider */
	double* grid;                      /* (BO_GRID + 1)^2 points, u running first */
	unsigned int ps, npth;             /* its sides: paths ps .. ps + npth */
} bo_face;

typedef struct bo_split
{
	double t;
	unsigned int v;
} bo_split;

typedef struct bo_path
{
	unsigned int face[2], nf;
	qaws_curve const* c[2];            /* its (u, v) on each face, the same parameter */
	qaws_curve const* guide;           /* a shell's edge as it is given, in space and on no face (nf 0) */
	double t0, t1;
	int side;                          /* a side of face[0] */
	int sense;                         /* side: 1 when the face is on its left along t */
	int point;                         /* one point in space (a pole's side) */
	unsigned int n;                    /* samples */
	double* t;                         /* n of them */
	double* x;                         /* 3 each, in space */
	double* uv[2];                     /* 2 each */
	double sag;                        /* the farthest a chord between samples is from the curve, a little more */
	double lo[3], hi[3];
	bo_split* sp;
	unsigned int nsp, capsp;
} bo_path;

typedef struct bo_use
{
	unsigned int face, path, slot;     /* the path's face slot */
	double ta, tb;
	unsigned int edge;                 /* BO_NONE: a pole's side */
	int along;                         /* 1: t runs as the edge does */
	int side, sense;
	int gone;                          /* a cut ending inside the face */
	unsigned int va, vb;
} bo_use;

typedef struct bo_edge
{
	unsigned int va, vb;               /* along its path's t */
	unsigned int path;
	double ta, tb;
	unsigned int next;                 /* in its lower vertex's list */
	int dropped;
} bo_edge;

typedef struct bo_half
{
	unsigned int use;
	int fwd;                           /* along the use's t */
} bo_half;

typedef struct bo_loop
{
	unsigned int first, count;         /* halves */
	unsigned int piece;
} bo_loop;

enum { BO_UNKNOWN = 0, BO_OUT, BO_IN, BO_ON_SAME, BO_ON_OPPOSITE };

typedef struct bo_piece
{
	unsigned int face;
	int cls;
	int keep;                          /* 0: left out, 1: kept, -1: kept turned over */
	int alien;                         /* outside its face's sides */
	double in[2];                      /* a point inside */
} bo_piece;

typedef struct bo
{
	double ext, tol, fit;              /* the size; one vertex within tol; curves fitted to fit */
	qaws_brep_ops_desc desc;
	bo_face* f; unsigned int nf, capf;
	bo_path* p; unsigned int np, capp;
	double* v; unsigned int nv, capv;  /* 3 each */
	unsigned int* vhead; unsigned int capvh;
	bo_edge* e; unsigned int ne, cape;
	bo_use* u; unsigned int nu, capu;
	bo_half* h; unsigned int nh, caph;
	bo_loop* l; unsigned int nl, capl;
	bo_piece* q; unsigned int nq, capq;
	qaws_curve** own; unsigned int nown, capown;
	unsigned int* efirst;              /* ne + 1: each edge's uses in euse */
	unsigned int* euse;
	unsigned int nbase[2];
	double gap;
	unsigned int ncut, nover;
	double pin[2];                     /* a loop's first point, while its area is summed */
	qaws_surface const* const* skip;   /* pairs of bases known to touch without crossing */
	unsigned int nskip;
} bo;

/* room for one more in a growing list */
#define BO_ROOM(B, a, n, cap) \
	((B)->n < (B)->cap || bo_grow((void**)&(B)->a, &(B)->cap, sizeof *(B)->a))

static int bo_grow(void** a, unsigned int* cap, size_t size)
{
	unsigned int const nc = qaws_internal_grow(*cap, (size_t)*cap + 1, 16);
	void* g = nc ? qaws_internal_realloc(*a, qaws_internal_mul2(size, nc)) : NULL;
	if (!g)
		return 0;
	*a = g, *cap = nc;
	return 1;
}

static double bo_dot(double const* a, double const* b)
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void bo_cross(double* o, double const* a, double const* b)
{
	double const x = a[1] * b[2] - a[2] * b[1], y = a[2] * b[0] - a[0] * b[2], z = a[0] * b[1] - a[1] * b[0];
	o[0] = x, o[1] = y, o[2] = z;
}

static double bo_dist(double const* a, double const* b)
{
	double const x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
	return sqrt(x * x + y * y + z * z);
}

static double bo_unit(double* a)
{
	double const l = sqrt(bo_dot(a, a));
	if (l > 0)
		a[0] /= l, a[1] /= l, a[2] /= l;
	return l;
}

static double bo_clamp(double x, double lo, double hi)
{
	return x < lo ? lo : x > hi ? hi : x;
}

static void bo_v3(double* o, qaws_vec3 v)
{
	o[0] = (double)v.x, o[1] = (double)v.y, o[2] = (double)v.z;
}

/* ---- faces and curves evaluated ---- */

/* the base at (u, v): past its domain by the second-order expansion at the nearest place in it, round a closed direction
   by whole periods. xu and xv may be NULL */
static void bo_at(bo_face const* f, double u, double v, double* x, double* xu, double* xv)
{
	qaws_surface_eval_result r;
	double w[2], c[2], d[2], a[3], b[3], uu[3], uvd[3], vv[3];
	unsigned int k, flags = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV;
	w[0] = u, w[1] = v;
	for (k = 0; k < 2; k++)
	{
		if (f->per[k] > 0 && (w[k] < f->lo[k] || w[k] > f->hi[k]))
			w[k] -= f->per[k] * floor((w[k] - f->lo[k]) / f->per[k]);
		c[k] = bo_clamp(w[k], f->lo[k], f->hi[k]);
		d[k] = w[k] - c[k];
	}
	if (d[0] != 0 || d[1] != 0)
		flags |= QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV;
	memset(&r, 0, sizeof r);
	qaws_surface_evaluate(&r, f->base, (qaws_scalar)c[0], (qaws_scalar)c[1], flags);
	bo_v3(x, r.position), bo_v3(a, r.du), bo_v3(b, r.dv);
	if (d[0] != 0 || d[1] != 0)
	{
		bo_v3(uu, r.duu), bo_v3(uvd, r.duv), bo_v3(vv, r.dvv);
		for (k = 0; k < 3; k++)
		{
			x[k] += d[0] * a[k] + d[1] * b[k] + 0.5 * d[0] * d[0] * uu[k] + d[0] * d[1] * uvd[k] + 0.5 * d[1] * d[1] * vv[k];
			a[k] += d[0] * uu[k] + d[1] * uvd[k];
			b[k] += d[0] * uvd[k] + d[1] * vv[k];
		}
	}
	if (xu)
		memcpy(xu, a, sizeof a);
	if (xv)
		memcpy(xv, b, sizeof b);
}

/* the unit normal S_u x S_v (a little inside the domain where it vanishes: at a pole) */
static void bo_normal(bo_face const* f, double const* uv, double* n)
{
	double const step = QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-6;
	double x[3], a[3], b[3], w[2];
	bo_at(f, uv[0], uv[1], x, a, b);
	bo_cross(n, a, b);
	if (bo_dot(n, n) <= 1e-24 * (bo_dot(a, a) + bo_dot(b, b)) * (bo_dot(a, a) + bo_dot(b, b)))
	{
		w[0] = uv[0] + step * (0.5 * (f->lo[0] + f->hi[0]) - uv[0]);
		w[1] = uv[1] + step * (0.5 * (f->lo[1] + f->hi[1]) - uv[1]);
		bo_at(f, w[0], w[1], x, a, b);
		bo_cross(n, a, b);
	}
	bo_unit(n);
}

/* the normal out of the solid */
static void bo_outward(bo_face const* f, double const* uv, double* n)
{
	bo_normal(f, uv, n);
	if (f->rev)
		n[0] = -n[0], n[1] = -n[1], n[2] = -n[2];
}

static void bo_uv(qaws_curve const* c, double t, double* uv, double* d)
{
	qaws_eval_result_2d r;
	memset(&r, 0, sizeof r);
	qaws_curve_evaluate_2d(&r, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | (d ? QAWS_EVAL_FLAG_D1 : 0));
	uv[0] = (double)r.position.x, uv[1] = (double)r.position.y;
	if (d)
		d[0] = (double)r.d1.x, d[1] = (double)r.d1.y;
}

/* the path in space by its face of the slot, and its derivative (dx may be NULL) */
static void bo_point(bo const* B, bo_path const* P, unsigned int slot, double t, double* x, double* dx)
{
	double uv[2], d[2], a[3], b[3];
	unsigned int k;
	if (P->guide)
	{
		qaws_eval_result_3d r;
		memset(&r, 0, sizeof r);
		qaws_curve_evaluate_3d(&r, P->guide, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		bo_v3(x, r.position);
		if (dx)
			bo_v3(dx, r.d1);
		return;
	}
	bo_uv(P->c[slot], t, uv, d);
	bo_at(&B->f[P->face[slot]], uv[0], uv[1], x, a, b);
	if (dx)
		for (k = 0; k < 3; k++)
			dx[k] = d[0] * a[k] + d[1] * b[k];
}

/* (a, b) with a xu + b xv the nearest to y */
static void bo_solve2(double const* xu, double const* xv, double const* y, double* o)
{
	double const e = bo_dot(xu, xu), g = bo_dot(xv, xv), m = bo_dot(xu, xv), p = bo_dot(xu, y), q = bo_dot(xv, y), det = e * g - m * m;
	/* (at a pole one of them is nothing but rounding) */
	double const none = QAWS_SCALAR_IS_FLOAT ? 1e-11 : 1e-18;
	if (det > 1e-14 * e * g && g > none * e && e > none * g)
		o[0] = (p * g - q * m) / det, o[1] = (q * e - p * m) / det;
	else if (e >= g)
		o[0] = e > 0 ? p / e : 0, o[1] = 0;
	else
		o[0] = 0, o[1] = q / g;
}

/* uv moved to the point of the base (carried past its domain) nearest to x; the distance */
static double bo_settle(bo_face const* f, double const* x, double* uv)
{
	double d = HUGE_VAL, y[3], a[3], b[3], r[3], s[2], w[2];
	unsigned int it, k;
	w[0] = uv[0], w[1] = uv[1];
	for (it = 0; it < 24; it++)
	{
		double e;
		bo_at(f, w[0], w[1], y, a, b);
		e = bo_dist(x, y);
		if (it && !(e < d))
			break;
		d = e;
		uv[0] = w[0], uv[1] = w[1];
		for (k = 0; k < 3; k++)
			r[k] = x[k] - y[k];
		bo_solve2(a, b, r, s);
		for (k = 0; k < 2; k++)
		{
			double const m = 0.25 * (f->hi[k] - f->lo[k]);
			w[k] = uv[k] + bo_clamp(s[k], -m, m);
			if (f->per[k] <= 0)
				w[k] = bo_clamp(w[k], f->lo[k] - m, f->hi[k] + m);
		}
		if (w[0] == uv[0] && w[1] == uv[1])
			break;
	}
	return d;
}

/* uv, at distance d from x, brought back into the domain where the base does not close on itself: its distance then (a
   plane goes on past its borders) */
static double bo_keep_in(bo_face const* f, double const* x, double* uv, double d)
{
	double w[2], y[3];
	unsigned int k;
	for (k = 0; k < 2; k++)
		w[k] = f->per[k] > 0 ? uv[k] : bo_clamp(uv[k], f->lo[k], f->hi[k]);
	if (w[0] == uv[0] && w[1] == uv[1])
		return d;
	uv[0] = w[0], uv[1] = w[1];
	bo_at(f, w[0], w[1], y, NULL, NULL);
	return bo_dist(x, y);
}

/* the other parameter where a curve coming along t to the pole of f at parameter k = c arrives: where the surface's
   own curve runs into it the same way */
static double bo_arrive(bo_face const* f, unsigned int k, double c, double const* t)
{
	unsigned int const o = 1 - k;
	double const lo = f->lo[o], w = f->hi[o] - lo, in = c > f->lo[k] ? -1 : 1;
	double best = -2, at = lo, step = w / 64;
	unsigned int i, e;
	for (i = 0; i < 64 + 80; i++)
	{
		double q[2], x[3], a[2][3], g;
		if (i >= 64 && i % 2 == 0)
			step *= 0.5;
		q[k] = c, q[o] = i < 64 ? lo + step * i : at + (i % 2 ? step : -step);
		bo_at(f, q[0], q[1], x, a[0], a[1]);
		bo_unit(a[k]);
		for (g = 0, e = 0; e < 3; e++)
			g -= (a[k][e] * in + t[e]) * (a[k][e] * in + t[e]);
		if (i == 0 || g > best)
			best = g, at = q[o];
	}
	return at;
}

/* the point of the base nearest to x, from the face's samples; `in`: within its domain; the distance */
static double bo_closest_in(bo_face const* f, double const* x, int in, double* uv)
{
	double best[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, d = HUGE_VAL;
	unsigned int at[3] = { 0, 0, 0 }, i, j, k, m;
	for (j = 0; j <= BO_GRID; j++)
		for (i = 0; i <= BO_GRID; i++)
		{
			unsigned int const c = j * (BO_GRID + 1) + i;
			double const e = bo_dist(x, f->grid + 3 * (size_t)c);
			for (k = 0; k < 3; k++)
				if (e < best[k])
				{
					for (m = 2; m > k; m--)
						best[m] = best[m - 1], at[m] = at[m - 1];
					best[k] = e, at[k] = c;
					break;
				}
		}
	for (k = 0; k < 3; k++)
	{
		double w[2], e;
		w[0] = f->lo[0] + (f->hi[0] - f->lo[0]) * (at[k] % (BO_GRID + 1)) / BO_GRID;
		w[1] = f->lo[1] + (f->hi[1] - f->lo[1]) * (at[k] / (BO_GRID + 1)) / BO_GRID;
		e = bo_settle(f, x, w);
		if (in)
			e = bo_keep_in(f, x, w, e);
		if (e < d)
			d = e, uv[0] = w[0], uv[1] = w[1];
	}
	/* next to a pole all of these are the pole itself, and which way x is from it is not told: from there towards x */
	for (k = 0; k < 4 && in; k++)
	{
		double w[2], y[3], t[3], e;
		if (!f->pole[k])
			continue;
		w[k / 2] = k % 2 ? f->hi[k / 2] : f->lo[k / 2], w[1 - k / 2] = f->lo[1 - k / 2];
		bo_at(f, w[0], w[1], y, NULL, NULL);
		e = bo_dist(x, y);
		if (e > 2 * best[0] || d <= 1e-6 * e)
			continue;
		for (m = 0; m < 3; m++)
			t[m] = y[m] - x[m];
		bo_unit(t);
		w[1 - k / 2] = bo_arrive(f, k / 2, w[k / 2], t);
		e = bo_keep_in(f, x, w, bo_settle(f, x, w));
		if (e < d)
			d = e, uv[0] = w[0], uv[1] = w[1];
	}
	return d;
}

static double bo_closest(bo_face const* f, double const* x, double* uv)
{
	return bo_closest_in(f, x, 0, uv);
}

/* the place of f within its domain at x, from *uv on when `near`: its distance */
static double bo_onto(bo const* B, bo_face const* f, double const* x, int near, double* uv)
{
	double d = near ? bo_keep_in(f, x, uv, bo_settle(f, x, uv)) : HUGE_VAL;
	return d <= B->tol ? d : bo_closest_in(f, x, 1, uv);
}

static int bo_boxes(double const* alo, double const* ahi, double const* blo, double const* bhi, double m)
{
	return alo[0] <= bhi[0] + m && blo[0] <= ahi[0] + m && alo[1] <= bhi[1] + m && blo[1] <= ahi[1] + m && alo[2] <= bhi[2] + m
		&& blo[2] <= ahi[2] + m;
}

/* ---- building the scene ---- */

static void bo_free(bo* B)
{
	unsigned int i;
	for (i = 0; i < B->nf; i++)
		qaws_internal_free(B->f[i].grid);
	for (i = 0; i < B->np; i++)
	{
		qaws_internal_free(B->p[i].t);
		qaws_internal_free(B->p[i].sp);
	}
	for (i = 0; i < B->nown; i++)
		qaws_curve_destroy(B->own[i]);
	qaws_internal_free(B->f);
	qaws_internal_free(B->p);
	qaws_internal_free(B->v);
	qaws_internal_free(B->vhead);
	qaws_internal_free(B->e);
	qaws_internal_free(B->u);
	qaws_internal_free(B->h);
	qaws_internal_free(B->l);
	qaws_internal_free(B->q);
	qaws_internal_free(B->own);
	qaws_internal_free(B->efirst);
	qaws_internal_free(B->euse);
}

/* a curve the arrangement owns */
static qaws_status bo_own(bo* B, qaws_curve* c)
{
	if (!BO_ROOM(B, own, nown, capown))
	{
		qaws_curve_destroy(c);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	B->own[B->nown++] = c;
	return QAWS_STATUS_OK;
}

static qaws_status bo_add_face(bo* B, qaws_surface const* s, unsigned int solid, int rev)
{
	bo_face* f;
	qaws_range r;
	unsigned int i, j, k, n = BO_GRID + 1;
	if (!s)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!BO_ROOM(B, f, nf, capf))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	f = &B->f[B->nf];
	memset(f, 0, sizeof *f);
	f->s = s;
	f->base = qaws_internal_trim_base(s);
	if (!f->base)
		f->base = s;
	f->solid = solid;
	f->rev = rev != 0;
	r = qaws_surface_get_u_range(f->base);
	f->lo[0] = (double)r.min_value, f->hi[0] = (double)r.max_value;
	r = qaws_surface_get_v_range(f->base);
	f->lo[1] = (double)r.min_value, f->hi[1] = (double)r.max_value;
	f->grid = (double*)qaws_internal_malloc(sizeof(double) * 3 * (BO_GRID + 1) * (BO_GRID + 1));
	if (!f->grid)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	B->nf++;
	f->base_id = BO_NONE;
	for (i = 0; i + 1 < B->nf; i++)
		if (B->f[i].solid == solid && B->f[i].base == f->base)
			f->base_id = B->f[i].base_id;
	if (f->base_id == BO_NONE)
		f->base_id = B->nbase[solid]++;
	for (k = 0; k < 3; k++)
		f->blo[k] = HUGE_VAL, f->bhi[k] = -HUGE_VAL;
	for (j = 0; j < n; j++)
		for (i = 0; i < n; i++)
		{
			double* x = f->grid + 3 * (size_t)(j * n + i);
			bo_at(f, f->lo[0] + (f->hi[0] - f->lo[0]) * i / BO_GRID, f->lo[1] + (f->hi[1] - f->lo[1]) * j / BO_GRID, x, NULL, NULL);
			for (k = 0; k < 3; k++)
				f->blo[k] = fmin(f->blo[k], x[k]), f->bhi[k] = fmax(f->bhi[k], x[k]);
		}
	return QAWS_STATUS_OK;
}

/* the size and the tolerances from the faces, their boxes widened, their closed directions and poles */
static void bo_scale(bo* B)
{
	double lo[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL };
	unsigned int i, j, k, n = BO_GRID + 1;
	for (i = 0; i < B->nf; i++)
		for (k = 0; k < 3; k++)
			lo[k] = fmin(lo[k], B->f[i].blo[k]), hi[k] = fmax(hi[k], B->f[i].bhi[k]);
	B->ext = fmax(fmax(hi[0] - lo[0], hi[1] - lo[1]), fmax(hi[2] - lo[2], 1e-300));
	B->tol = B->desc.tolerance > 0 ? (double)B->desc.tolerance : (QAWS_SCALAR_IS_FLOAT ? 1e-4 : 1e-7) * B->ext;
	B->fit = 0.02 * B->tol;
	for (i = 0; i < B->nf; i++)
	{
		bo_face* f = &B->f[i];
		double const w = 0.05 * fmax(fmax(f->bhi[0] - f->blo[0], f->bhi[1] - f->blo[1]), f->bhi[2] - f->blo[2]);
		double du = 0, dv = 0, side[4] = { 0, 0, 0, 0 };
		for (j = 0; j < n; j++)
		{
			double const *a = f->grid + 3 * (size_t)(j * n), *b = a + 3 * (size_t)BO_GRID;
			double const *c = f->grid + 3 * (size_t)j, *d = c + 3 * (size_t)(BO_GRID * n);
			du = fmax(du, bo_dist(a, b)), dv = fmax(dv, bo_dist(c, d));
			side[0] = fmax(side[0], bo_dist(a, f->grid));
			side[1] = fmax(side[1], bo_dist(b, f->grid + 3 * (size_t)BO_GRID));
			side[2] = fmax(side[2], bo_dist(c, f->grid));
			side[3] = fmax(side[3], bo_dist(d, f->grid + 3 * (size_t)(BO_GRID * n)));
		}
		for (k = 0; k < 4; k++)
			f->pole[k] = side[k] <= B->tol;
		f->per[0] = du <= B->tol && !(f->pole[2] && f->pole[3] && dv <= B->tol) ? f->hi[0] - f->lo[0] : 0;
		f->per[1] = dv <= B->tol && !(f->pole[0] && f->pole[1] && du <= B->tol) ? f->hi[1] - f->lo[1] : 0;
		f->flat = 1;
		for (j = 0; j < n * n; j++)
			for (k = 0; k < 3; k++)
			{
				double const *o = f->grid, *a = o + 3 * (size_t)BO_GRID, *b = o + 3 * (size_t)(BO_GRID * n);
				double const x = o[k] + (a[k] - o[k]) * (j % n) / BO_GRID + (b[k] - o[k]) * (j / n) / BO_GRID;
				if (fabs(x - o[3 * (size_t)j + k]) > 0.1 * B->fit)
					f->flat = 0;
			}
		for (k = 0; k < 3; k++)
			f->blo[k] -= w, f->bhi[k] += w;
	}
}

/* the path's samples: every span of its first curve in even steps, the spans' ends among them */
static qaws_status bo_sample(bo* B, bo_path* P)
{
	qaws_curve const* c = P->guide ? P->guide : P->c[0];
	unsigned int const spans = qaws_internal_curve_spans(NULL, c), least = c->degree == 1 && (P->guide || B->f[P->face[0]].flat) ? 1u : 2u;
	unsigned int per = 64 / (spans ? spans : 1), i, k;
	double* m;
	per = per < least ? least : per;
	P->n = spans * per + 1;
	m = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 8, P->n));
	if (!m)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	P->t = m, P->x = m + P->n, P->uv[0] = m + 4 * (size_t)P->n, P->uv[1] = m + 6 * (size_t)P->n;
	/* (the spans' ends, then spread from the last down) */
	qaws_internal_curve_spans(P->t, c);
	for (i = P->n; i-- > 0;)
	{
		unsigned int const s = i / per, j = i % per;
		P->t[i] = j ? P->t[s] + (P->t[s + 1] - P->t[s]) * j / per : P->t[s];
	}
	for (k = 0; k < 3; k++)
		P->lo[k] = HUGE_VAL, P->hi[k] = -HUGE_VAL;
	for (i = 0; i < P->n; i++)
	{
		for (k = 0; k < P->nf; k++)
			bo_uv(P->c[k], P->t[i], P->uv[k] + 2 * (size_t)i, NULL);
		if (P->guide)
			bo_point(B, P, 0, P->t[i], P->x + 3 * (size_t)i, NULL);
		else
			bo_at(&B->f[P->face[0]], P->uv[0][2 * (size_t)i], P->uv[0][2 * (size_t)i + 1], P->x + 3 * (size_t)i, NULL, NULL);
		for (k = 0; k < 3; k++)
			P->lo[k] = fmin(P->lo[k], P->x[3 * (size_t)i + k]), P->hi[k] = fmax(P->hi[k], P->x[3 * (size_t)i + k]);
	}
	P->sag = 0;
	for (i = 0; i + 1 < P->n; i++)
	{
		double x[3], y[3];
		bo_point(B, P, 0, 0.5 * (P->t[i] + P->t[i + 1]), x, NULL);
		for (k = 0; k < 3; k++)
			y[k] = 0.5 * (P->x[3 * (size_t)i + k] + P->x[3 * (size_t)i + 3 + k]);
		P->sag = fmax(P->sag, 1.5 * bo_dist(x, y));
	}
	P->point = fmax(fmax(P->hi[0] - P->lo[0], P->hi[1] - P->lo[1]), P->hi[2] - P->lo[2]) <= B->tol;
	return QAWS_STATUS_OK;
}

/* a path on faces f0 (and f1 when nf is 2); its samples taken */
static qaws_status bo_add_path(bo* B, unsigned int nf, unsigned int f0, qaws_curve const* c0, unsigned int f1, qaws_curve const* c1, int side, int sense)
{
	bo_path* P;
	qaws_status st;
	if (!BO_ROOM(B, p, np, capp))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	P = &B->p[B->np];
	memset(P, 0, sizeof *P);
	P->nf = nf;
	P->face[0] = f0, P->face[1] = f1;
	P->c[0] = c0, P->c[1] = c1;
	if (!nf)
		P->guide = c0;
	P->t0 = (double)c0->parameter_range.min_value, P->t1 = (double)c0->parameter_range.max_value;
	P->side = side, P->sense = sense;
	st = bo_sample(B, P);
	if (st == QAWS_STATUS_OK)
		B->np++;
	return st;
}

/* the sides of every face: its trim loops' curves and, without an outer loop, its domain's four sides */
static qaws_status bo_sides(bo* B)
{
	unsigned int i, l, k, j;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < B->nf && st == QAWS_STATUS_OK; i++)
	{
		bo_face* f = &B->f[i];
		unsigned int const nl = qaws_internal_trim_loop_count(f->s);
		int outer = 0;
		f->ps = B->np;
		for (l = 0; l < nl && st == QAWS_STATUS_OK; l++)
		{
			unsigned int nc = 0, const0 = B->np;
			int out = 0;
			double area = 0;
			qaws_curve const* const* c = qaws_internal_trim_loop(&nc, &out, f->s, l);
			outer |= out;
			for (k = 0; k < nc && st == QAWS_STATUS_OK; k++)
				st = bo_add_path(B, 1, i, c[k], 0, NULL, 1, 1);
			if (st != QAWS_STATUS_OK)
				break;
			for (k = const0; k < B->np; k++)
			{
				bo_path const* P = &B->p[k];
				double const* q = B->p[k + 1 < B->np ? k + 1 : const0].uv[0];
				for (j = 0; j < P->n; j++)
				{
					double const *a = P->uv[0] + 2 * (size_t)j, *b = j + 1 < P->n ? a + 2 : q;
					area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
				}
				/* (a loop must close, and stay in its base's domain) */
				if (hypot(P->uv[0][2 * (size_t)(P->n - 1)] - q[0], P->uv[0][2 * (size_t)(P->n - 1) + 1] - q[1])
					> 1e-3 * ((f->hi[0] - f->lo[0]) + (f->hi[1] - f->lo[1])))
					return QAWS_STATUS_INVALID_ARGUMENT;
			}
			for (k = const0; k < B->np; k++)
				B->p[k].sense = (area > 0) == (out != 0);
		}
		if (!outer && st == QAWS_STATUS_OK)
		{
			double const w[5][2] = { { f->lo[0], f->lo[1] }, { f->hi[0], f->lo[1] }, { f->hi[0], f->hi[1] }, { f->lo[0], f->hi[1] },
				{ f->lo[0], f->lo[1] } };
			for (k = 0; k < 4 && st == QAWS_STATUS_OK; k++)
			{
				qaws_curve* c = NULL;
				qaws_scalar pt[4];
				pt[0] = (qaws_scalar)w[k][0], pt[1] = (qaws_scalar)w[k][1], pt[2] = (qaws_scalar)w[k + 1][0], pt[3] = (qaws_scalar)w[k + 1][1];
				st = qaws_curve_create_polyline_2d(&c, pt, 2, 0);
				if (st == QAWS_STATUS_OK)
					st = bo_own(B, c);
				if (st == QAWS_STATUS_OK)
					st = bo_add_path(B, 1, i, c, 0, NULL, 1, 1);
			}
			f->whole = nl == 0;
		}
		f->npth = B->np - f->ps;
	}
	return st;
}

/* (u, v) in the face, by its sides' samples */
static int bo_inside(bo const* B, unsigned int face, double const* at)
{
	bo_face const* f = &B->f[face];
	double const w = f->hi[0] - f->lo[0], h = f->hi[1] - f->lo[1];
	double const off = QAWS_SCALAR_IS_FLOAT ? 1e-4 : 1e-7;
	double turn = 0, uv[2];
	unsigned int i, j;
	/* (where the base closes on itself its first and last parameter are no border: a little off it) */
	for (i = 0; i < 2; i++)
		uv[i] = f->per[i] > 0 ? bo_clamp(at[i], f->lo[i] + off * f->per[i], f->hi[i] - off * f->per[i]) : at[i];
	/* shortcut: a trim is its samples' polygon here, so a point nearer to it than their sag may be told wrong; refine the
	   nearest side by Newton when cuts run that close to trims they do not meet */
	if (f->whole)
		return uv[0] > f->lo[0] && uv[0] < f->hi[0] && uv[1] > f->lo[1] && uv[1] < f->hi[1];
	/* the angle the sides turn round the point, the face on their left: once inside, none outside. (The sides' ends meet
	   within rounding only: a count of crossings would miss one at the level of such a gap.) */
	for (i = f->ps; i < f->ps + f->npth; i++)
	{
		bo_path const* P = &B->p[i];
		double sum = 0;
		for (j = 0; j + 1 < P->n; j++)
		{
			double const *a = P->uv[0] + 2 * (size_t)j, *b = a + 2;
			double const ax = (a[0] - uv[0]) / w, ay = (a[1] - uv[1]) / h, bx = (b[0] - uv[0]) / w, by = (b[1] - uv[1]) / h;
			sum += atan2(ax * by - ay * bx, ax * bx + ay * by);
		}
		turn += P->sense ? sum : -sum;
	}
	return turn > 3.14159265358979323846;
}

/* ---- the curves two faces cross in ---- */

typedef struct bo_station
{
	double q[4];                       /* (u, v) on the first face, then on the second */
	double x[3];
	double d[3];                       /* the derivative a span */
} bo_station;

/* q moved onto fa(q0, q1) = fb(q2, q3) by Newton's method, the least change of the four but the one held (-1: none) */
static int bo_meet(bo_face const* fa, bo_face const* fb, double* q, int held, double* x, double tol)
{
	unsigned int it, r, c, k;
	double last = HUGE_VAL;
	for (it = 0; it < 20; it++)
	{
		double a[3], b[3], J[4][3], F[3], M[3][3], N[3][3], y[3], det, g;
		bo_at(fa, q[0], q[1], a, J[0], J[1]);
		bo_at(fb, q[2], q[3], b, J[2], J[3]);
		for (k = 0; k < 3; k++)
			F[k] = a[k] - b[k], x[k] = 0.5 * (a[k] + b[k]), J[2][k] = -J[2][k], J[3][k] = -J[3][k];
		g = sqrt(bo_dot(F, F));
		if (g <= tol && (g <= 1e-3 * tol || g >= 0.5 * last))
			return 1;
		last = g;
		if (held >= 0)
			J[held][0] = J[held][1] = J[held][2] = 0;
		for (r = 0; r < 3; r++)
			for (c = 0; c < 3; c++)
				M[r][c] = J[0][r] * J[0][c] + J[1][r] * J[1][c] + J[2][r] * J[2][c] + J[3][r] * J[3][c];
		bo_cross(N[0], M[1], M[2]), bo_cross(N[1], M[2], M[0]), bo_cross(N[2], M[0], M[1]);
		det = bo_dot(M[0], N[0]);
		if (!(fabs(det) > 1e-300))
			return g <= tol;
		for (k = 0; k < 3; k++)
			y[k] = (N[0][k] * F[0] + N[1][k] * F[1] + N[2][k] * F[2]) / det;
		for (k = 0; k < 4; k++)
			q[k] -= bo_dot(J[k], y);
	}
	return last <= tol;
}

/* the derivatives of the stations' points a span, by differences of the fourth order */
static void bo_speeds(bo_station* s, unsigned int n, int closed)
{
	unsigned int i, k, j;
	static double const w0[5] = { -25, 48, -36, 16, -3 }, w1[5] = { -3, -10, 18, -6, 1 }, w2[5] = { 1, -8, 0, 8, -1 };
	for (i = 0; i <= n; i++)
		for (k = 0; k < 3; k++)
		{
			double d = 0;
			for (j = 0; j < 5; j++)
			{
				if (closed)
					d += w2[j] * s[(i + n - 2 + j) % n].x[k];
				else if (i >= 2 && i + 2 <= n)
					d += w2[j] * s[i - 2 + j].x[k];
				else if (i < 2)
					d += (i ? w1 : w0)[j] * s[j].x[k];
				else
					d -= (i < n ? w1 : w0)[j] * s[n - j].x[k];
			}
			s[i].d[k] = d / 12;
		}
}

/* the parameter of f open at (u, v) q, on a pole: 0 or 1, 2 where q is on none */
static unsigned int bo_open(bo_face const* f, double const* q)
{
	unsigned int k;
	for (k = 0; k < 4; k++)
		if (f->pole[k] && fabs(q[k / 2] - (k % 2 ? f->hi[k / 2] : f->lo[k / 2])) <= 1e-9 * (f->hi[k / 2] - f->lo[k / 2]))
			return 1 - k / 2;
	return 2;
}

/* the rates of (u, v) from slot k at station i of 0 .. n, by its speed in space; on a pole the open one by the next station's */
static void bo_rates(bo_face const* f, bo_station const* s, unsigned int n, unsigned int i, unsigned int k, double* d)
{
	double x[3], a[3], b[3];
	unsigned int const o = bo_open(f, s[i].q + 2 * k);
	bo_at(f, s[i].q[2 * k], s[i].q[2 * k + 1], x, a, b);
	bo_solve2(a, b, s[i].d, d);
	if (o < 2 && (i == 0 || i == n))
	{
		bo_station const* z = &s[i ? n - 1 : 1];
		double e[2], h = z->q[2 * k + o] - s[i].q[2 * k + o];
		bo_at(f, z->q[2 * k], z->q[2 * k + 1], x, a, b);
		bo_solve2(a, b, z->d, e);
		if (f->per[o] > 0)
			h -= f->per[o] * floor(h / f->per[o] + 0.5);
		d[o] = 2 * (i ? -h : h) - e[o];
	}
}

/* the stations' (u, v) from slot k as one curve, a span between two, its derivatives by the face's */
static qaws_status bo_hermite(bo* B, qaws_curve** out, bo_face const* f, bo_station const* s, unsigned int n, unsigned int k)
{
	qaws_hermite_desc hd;
	qaws_scalar* m = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar) * 4, (size_t)n + 1));
	unsigned int i;
	qaws_status st;
	if (!m)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i <= n; i++)
	{
		double d[2];
		bo_rates(f, s, n, i, k, d);
		m[2 * i] = (qaws_scalar)s[i].q[2 * k], m[2 * i + 1] = (qaws_scalar)s[i].q[2 * k + 1];
		m[2 * (n + 1) + 2 * i] = (qaws_scalar)d[0], m[2 * (n + 1) + 2 * i + 1] = (qaws_scalar)d[1];
	}
	memset(&hd, 0, sizeof hd);
	hd.dimension = QAWS_DIMENSION_2D;
	hd.degree = 3;
	hd.points = m, hd.derivatives = m + 2 * (n + 1);
	hd.point_count = hd.derivative_count = n + 1;
	*out = NULL;
	st = qaws_curve_create_hermite(out, &hd);
	qaws_internal_free(m);
	return st == QAWS_STATUS_OK ? bo_own(B, *out) : st;
}

/* the run s[0 .. n) of points on both faces fitted by a curve on each: even steps along it, more until the two agree
   between them to the fit. Once close they are halved at the fitted curves' own middles: the run's chords would leave a
   bend in the parameter at each of its points */
static qaws_status bo_fit_seam(bo* B, qaws_curve** ca, qaws_curve** cb, unsigned int a, unsigned int b, bo_station const* s, unsigned int n, int closed)
{
	bo_face const *fa = &B->f[a], *fb = &B->f[b];
	double* len = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), n));
	bo_station* w = (bo_station*)qaws_internal_malloc(sizeof(bo_station) * 2 * (BO_FIT_MAX + 1));
	bo_station* mid = w + BO_FIT_MAX + 1;
	unsigned int i, j, k, m;
	int near = 0;
	double const meet = (QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-12) * B->ext;
	qaws_status st = QAWS_STATUS_OK;
	if (!len || !w)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	len[0] = 0;
	for (i = 1; i < n; i++)
		len[i] = len[i - 1] + bo_dist(s[i].x, s[i - 1].x);
	m = (unsigned int)bo_clamp(ceil(16 * len[n - 1] / B->ext), 4, 64);
	for (;; m *= 2)
	{
		double worst = 0;
		for (i = m + 1; i-- > 0 && near;)
		{
			w[i] = i % 2 ? mid[i / 2] : w[i / 2];
			if (i % 2)
				bo_meet(fa, fb, w[i].q, -1, w[i].x, meet);
		}
		for (i = 0, j = 0; i <= m && !near; i++)
		{
			double const at = len[n - 1] * i / m;
			double t;
			while (j + 2 < n && len[j + 1] < at)
				j++;
			t = len[j + 1] > len[j] ? bo_clamp((at - len[j]) / (len[j + 1] - len[j]), 0, 1) : 0;
			if (i == 0 || i == m)
			{
				w[i] = s[i ? n - 1 : 0];
				continue;
			}
			for (k = 0; k < 4; k++)
				w[i].q[k] = (1 - t) * s[j].q[k] + t * s[j + 1].q[k];
			if (!bo_meet(fa, fb, w[i].q, -1, w[i].x, meet))
				for (k = 0; k < 3; k++)
					w[i].x[k] = (1 - t) * s[j].x[k] + t * s[j + 1].x[k];
		}
		bo_speeds(w, m, closed);
		for (i = 0; i <= m; i++)
		{
			double na[3], nb[3], t[3], l;
			bo_normal(fa, w[i].q, na), bo_normal(fb, w[i].q + 2, nb);
			bo_cross(t, na, nb);
			if (bo_unit(t) > 1e-3)
			{
				l = bo_dot(t, w[i].d);
				for (k = 0; k < 3; k++)
					w[i].d[k] = l * t[k];
			}
		}
		/* the curves' middles, one face against the other */
		for (i = 0; i < m; i++)
		{
			double q[2][2], x[2][3], d0[2], d1[2];
			for (k = 0; k < 2; k++)
			{
				bo_face const* f = k ? fb : fa;
				bo_rates(f, w, m, i, k, d0), bo_rates(f, w, m, i + 1, k, d1);
				q[k][0] = 0.5 * (w[i].q[2 * k] + w[i + 1].q[2 * k]) + 0.125 * (d0[0] - d1[0]);
				q[k][1] = 0.5 * (w[i].q[2 * k + 1] + w[i + 1].q[2 * k + 1]) + 0.125 * (d0[1] - d1[1]);
				bo_at(f, q[k][0], q[k][1], x[k], NULL, NULL);
				mid[i].q[2 * k] = q[k][0], mid[i].q[2 * k + 1] = q[k][1];
			}
			memcpy(mid[i].x, x[0], sizeof x[0]);
			worst = fmax(worst, bo_dist(x[0], x[1]));
		}
		if (worst <= B->fit || 2 * m > BO_FIT_MAX)
			break;
		near = worst <= 1e-5 * B->ext;
	}
	st = bo_hermite(B, ca, fa, w, m, 0);
	if (st == QAWS_STATUS_OK)
		st = bo_hermite(B, cb, fb, w, m, 1);
done:
	qaws_internal_free(len);
	qaws_internal_free(w);
	return st;
}

/* the fitted run on every pair of faces over those two bases */
static qaws_status bo_emit_seam(bo* B, unsigned int a, unsigned int b, bo_station const* s, unsigned int n, int closed)
{
	qaws_curve *ca = NULL, *cb = NULL;
	qaws_status st;
	unsigned int i, j;
	double len = 0;
	for (i = 1; i < n; i++)
		len += bo_dist(s[i].x, s[i - 1].x);
	if (n < 2 || len <= 4 * B->tol)
		return QAWS_STATUS_OK;
	st = bo_fit_seam(B, &ca, &cb, a, b, s, n, closed);
	for (i = 0; i < B->nf && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < B->nf && st == QAWS_STATUS_OK; j++)
			if (B->f[i].solid == 0 && B->f[j].solid == 1 && B->f[i].base_id == B->f[a].base_id && B->f[j].base_id == B->f[b].base_id)
				st = bo_add_path(B, 2, i, ca, j, cb, 0, 0);
	return st;
}

/* the direction the two faces cross in at q: the cross product of their unit normals, its length */
static double bo_heading(bo_face const* fa, bo_face const* fb, double const* q, double* t)
{
	double na[3], nb[3];
	bo_normal(fa, q, na), bo_normal(fb, q + 2, nb);
	bo_cross(t, na, nb);
	return bo_unit(t);
}

/* q moved by h along t on both faces and back onto their crossing; 0 when it does not settle or a parameter runs away
   (near a pole) */
static int bo_step(bo const* B, bo_face const* fa, bo_face const* fb, double const* q, double const* t, double h, bo_station* to)
{
	unsigned int k, i;
	double const meet = (QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-12) * B->ext;
	memcpy(to->q, q, 4 * sizeof(double));
	for (k = 0; k < 2; k++)
	{
		bo_face const* f = k ? fb : fa;
		double x[3], a[3], b[3], d[2], y[3];
		bo_at(f, q[2 * k], q[2 * k + 1], x, a, b);
		for (i = 0; i < 3; i++)
			y[i] = h * t[i];
		bo_solve2(a, b, y, d);
		for (i = 0; i < 2; i++)
		{
			if (fabs(d[i]) > 0.1 * (f->hi[i] - f->lo[i]))
				return 0;
			to->q[2 * k + i] += d[i];
		}
	}
	return bo_meet(fa, fb, to->q, -1, to->x, meet);
}

/* a pole of one base lying on the other one: the crossing curves through it end there, as at a border */
typedef struct bo_pole
{
	unsigned int face, k;              /* 0: the first, 1: the second; the parameter fixed there */
	double c;                          /* its value */
	bo_station s;                      /* the place; its parameter along the pole is open */
} bo_pole;

static unsigned int bo_poles_on(bo const* B, bo_face const* fa, bo_face const* fb, bo_pole* o)
{
	unsigned int e, k, n = 0;
	for (e = 0; e < 2; e++)
	{
		bo_face const *f = e ? fb : fa, *g = e ? fa : fb;
		for (k = 0; k < 4; k++)
		{
			bo_pole* q = &o[n];
			if (!f->pole[k])
				continue;
			q->face = e, q->k = k / 2, q->c = k % 2 ? f->hi[k / 2] : f->lo[k / 2];
			q->s.q[2 * e + q->k] = q->c, q->s.q[2 * e + 1 - q->k] = 0.5 * (f->lo[1 - q->k] + f->hi[1 - q->k]);
			bo_at(f, q->s.q[2 * e], q->s.q[2 * e + 1], q->s.x, NULL, NULL);
			if (bo_closest_in(g, q->s.x, 1, q->s.q + 2 * (1 - e)) > B->fit)
				continue;
			n++;
		}
	}
	return n;
}

/* the station a curve coming to the pole along t ends at, its parameters next to those of `from` */
static void bo_reach(bo_face const* fa, bo_face const* fb, bo_pole const* P, bo_station const* from, double const* t, bo_station* to)
{
	unsigned int k;
	*to = P->s;
	to->q[2 * P->face + 1 - P->k] = bo_arrive(P->face ? fb : fa, P->k, P->c, t);
	for (k = 0; k < 4; k++)
	{
		double const p = (k < 2 ? fa : fb)->per[k % 2];
		if (p > 0)
			to->q[k] += p * floor((from->q[k] - to->q[k]) / p + 0.5);
	}
}

/* the crossing curve followed from w[0] along sign times its direction, a point a step: to a border of either domain (a
   pole's side is one), or back to w[0] (*closed). Closed directions are gone round by adding periods. Its points into w,
   *n of them, the first there already */
static qaws_status bo_follow(bo const* B, bo_face const* fa, bo_face const* fb, bo_pole const* poles, unsigned int npole, bo_station** w, unsigned int* n,
	unsigned int* cap, double sign, int* closed)
{
	double const most = B->ext / (B->desc.resolution ? B->desc.resolution : 64), meet = (QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-12) * B->ext;
	double t[3], h = most;
	bo_station const start = (*w)[0];
	unsigned int k, steps;
	double first[3];
	*closed = 0;
	if (bo_heading(fa, fb, start.q, t) < 1e-6)
		return QAWS_STATUS_OK;
	for (k = 0; k < 3; k++)
		first[k] = t[k] *= sign;
	for (steps = 0; steps < 100000; steps++)
	{
		bo_station const* at = &(*w)[*n - 1];
		bo_station to;
		double s[3], best = 2, len, d[3];
		int held = -1, ok;
		/* a pole ahead within a step ends it */
		for (k = 0; k < npole; k++)
		{
			double e[3], g;
			unsigned int c;
			for (c = 0; c < 3; c++)
				e[c] = poles[k].s.x[c] - at->x[c];
			g = bo_unit(e);
			if (g > 1.2 * most || bo_dot(e, t) < 0.95 || (g > 1e-3 * most && *n < 2 && bo_dot(e, t) < 0.99))
				continue;
			if (*n == *cap && !bo_grow((void**)w, cap, sizeof **w))
				return QAWS_STATUS_ALLOCATION_FAILURE;
			at = &(*w)[*n - 1];
			/* (its direction there: as far past the chord's as it is before it) */
			g = 2 * bo_dot(e, t);
			for (c = 0; c < 3; c++)
				e[c] = g * e[c] - t[c];
			bo_unit(e);
			/* (the surfaces' normals there tell it, where they cross at an angle) */
			{
				double u[3];
				if (bo_heading(fa, fb, poles[k].s.q, u) > 1e-3)
				{
					double const side = bo_dot(u, e) < 0 ? -1 : 1;
					for (c = 0; c < 3; c++)
						e[c] = side * u[c];
				}
			}
			bo_reach(fa, fb, &poles[k], at, e, &to);
			(*w)[(*n)++] = to;
			return QAWS_STATUS_OK;
		}
		memset(&to, 0, sizeof to);
		ok = bo_step(B, fa, fb, at->q, t, h, &to) && bo_heading(fa, fb, to.q, s) >= 1e-6;
		if (ok)
		{
			if (bo_dot(s, t) < 0)
				s[0] = -s[0], s[1] = -s[1], s[2] = -s[2];
			for (k = 0; k < 3; k++)
				d[k] = to.x[k] - at->x[k];
			len = sqrt(bo_dot(d, d));
			ok = bo_dot(s, t) > 0.95 && len > 0.5 * h && len < 1.5 * h && bo_dot(d, t) > 0.9 * len;
		}
		if (!ok)
		{
			h *= 0.5;
			if (h < most * 1e-5)
				return QAWS_STATUS_OK;
			continue;
		}
		if (*n == *cap && !bo_grow((void**)w, cap, sizeof **w))
			return QAWS_STATUS_ALLOCATION_FAILURE;
		at = &(*w)[*n - 1];
		/* the first border it steps over */
		for (k = 0; k < 4; k++)
		{
			bo_face const* f = k < 2 ? fa : fb;
			double const lo = f->lo[k % 2], hi = f->hi[k % 2], c = to.q[k] < lo ? lo : hi, eps = (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-8) * (hi - lo);
			double r;
			if (f->per[k % 2] > 0 || (to.q[k] >= lo && to.q[k] <= hi))
				continue;
			if (fabs(to.q[k] - c) <= eps)
			{
				to.q[k] = c;           /* along a border, not over it */
				continue;
			}
			r = bo_clamp((c - at->q[k]) / (to.q[k] - at->q[k]), 0, 1);
			if (r < best)
				best = r, held = (int)k;
		}
		if (held >= 0)
		{
			bo_face const* f = held < 2 ? fa : fb;
			bo_station e = to;
			double const c = to.q[held] < f->lo[held % 2] ? f->lo[held % 2] : f->hi[held % 2];
			int near;
			for (k = 0; k < 4; k++)
				e.q[k] = at->q[k] + best * (to.q[k] - at->q[k]);
			e.q[held] = c;
			near = best > 1e-9 && bo_meet(fa, fb, e.q, held, e.x, meet);
			for (k = 0; k < 4; k++)
				near = near && fabs(e.q[k] - at->q[k]) <= 1.5 * fabs(to.q[k] - at->q[k]) + 1e-6 * ((k < 2 ? fa : fb)->hi[k % 2] - (k < 2 ? fa : fb)->lo[k % 2]);
			/* (where the border itself touches the other face that place is told badly: there by the step's length) */
			if (!near && best > 1e-9)
			{
				double a = 0, b = h;
				near = 1;
				for (k = 0; k < 60 && near && b - a > 1e-15 * h; k++)
				{
					double const g = 0.5 * (a + b);
					near = bo_step(B, fa, fb, at->q, t, g, &e);
					if ((e.q[held] - c) * (to.q[held] - c) > 0)
						b = g;
					else
						a = g;
				}
				e.q[held] = c;
			}
			if (near)
				(*w)[(*n)++] = e;
			return QAWS_STATUS_OK;
		}
		/* back at the start: it lies between here and there */
		for (k = 0; k < 3; k++)
			d[k] = start.x[k] - at->x[k];
		if (*n > 2 && bo_dot(d, t) > 0 && bo_dist(start.x, at->x) <= 1.05 * bo_dist(to.x, at->x) && bo_dot(first, s) > 0.8)
		{
			bo_station e = start;
			for (k = 0; k < 4; k++)
			{
				double const p = (k < 2 ? fa : fb)->per[k % 2];
				if (p > 0)
					e.q[k] += p * floor((to.q[k] - start.q[k]) / p + 0.5);
			}
			if (bo_dist(e.x, at->x) < 0.1 * h && *n > 3)
				(*n)--;            /* (no short last step) */
			(*w)[(*n)++] = e;
			*closed = 1;
			return QAWS_STATUS_OK;
		}
		(*w)[(*n)++] = to;
		memcpy(t, s, sizeof t);
		h = fmin(most, 1.5 * h);
	}
	return QAWS_STATUS_OK;
}

/* the curve w[0 .. n) broken where a closed direction wraps, each run brought into the domains and fitted */
static qaws_status bo_emit_curve(bo* B, unsigned int a, unsigned int b, bo_station const* w, unsigned int n, int closed)
{
	bo_face const* F[2];
	double const meet = (QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-12) * B->ext;
	bo_station* r = (bo_station*)qaws_internal_malloc(qaws_internal_mul2(sizeof(bo_station), 2 * (size_t)n + 4));
	double cell[4] = { 0, 0, 0, 0 };
	unsigned int i, k, m = 0, breaks = 0, last = closed ? 2 * n - 1 : n;
	qaws_status st = QAWS_STATUS_OK;
	if (!r)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	F[0] = &B->f[a], F[1] = &B->f[b];
	for (k = 0; k < 4; k++)
	{
		bo_face const* f = F[k / 2];
		double const p = f->per[k % 2], lo = f->lo[k % 2];
		if (p <= 0)
			continue;
		/* (one starting on a border belongs to the side it goes to) */
		for (i = 0; i < n; i++)
		{
			double const c = (w[i].q[k] - lo) / p;
			if (fabs(c - floor(c + 0.5)) > 1e-6 || i + 1 == n)
			{
				cell[k] = floor(c);
				break;
			}
		}
	}
	/* a closed one is gone round twice when it wraps: from its first break to the same one again */
	for (i = 0; i < last && st == QAWS_STATUS_OK; i++)
	{
		bo_station cur = w[i < n ? i : i - n + 1];
		if (i >= n)
			for (k = 0; k < 4; k++)
				cur.q[k] += w[n - 1].q[k] - w[0].q[k];
		while (m && st == QAWS_STATUS_OK)
		{
			bo_station const prev = r[m - 1];
			double best = 2, c = 0;
			int held = -1;
			for (k = 0; k < 4; k++)
			{
				bo_face const* f = F[k / 2];
				double const p = f->per[k % 2], l = f->lo[k % 2] + cell[k] * p, eps = 1e-6 * p;
				double s;
				if (p <= 0 || (cur.q[k] >= l - eps && cur.q[k] <= l + p + eps))
					continue;
				c = cur.q[k] < l ? l : l + p;
				s = bo_clamp((c - prev.q[k]) / (cur.q[k] - prev.q[k]), 0, 1);
				if (s < best)
					best = s, held = (int)k;
			}
			if (held < 0)
				break;
			{
				bo_face const* f = F[held / 2];
				double const p = f->per[held % 2], l = f->lo[held % 2] + cell[held] * p;
				int const down = cur.q[held] < l;
				bo_station e = cur;
				for (k = 0; k < 4; k++)
					e.q[k] = prev.q[k] + best * (cur.q[k] - prev.q[k]);
				e.q[held] = down ? l : l + p;
				if (!bo_meet(F[0], F[1], e.q, held, e.x, meet))
					for (k = 0; k < 3; k++)
						e.x[k] = prev.x[k] + best * (cur.x[k] - prev.x[k]);
				if (m > 1 && bo_dist(prev.x, e.x) <= 0.01 * B->tol)
					m--;
				r[m++] = e;
				breaks++;
				if (!closed || breaks > 1)
				{
					for (k = 0; k < 4; k++)
					{
						bo_face const* g = F[k / 2];
						unsigned int j;
						if (g->per[k % 2] > 0)
							for (j = 0; j < m; j++)
								r[j].q[k] = bo_clamp(r[j].q[k] - cell[k] * g->per[k % 2], g->lo[k % 2], g->hi[k % 2]);
					}
					st = bo_emit_seam(B, a, b, r, m, 0);
				}
				if (breaks == 1)
					last = closed ? i + n : last;       /* once round from here */
				cell[held] += down ? -1 : 1;
				r[0] = e, m = 1;
			}
		}
		if (m && bo_dist(cur.x, r[m - 1].x) <= 0.01 * B->tol)
			continue;
		r[m++] = cur;
		if (closed && !breaks && i + 1 == n)
			break;
	}
	if (st == QAWS_STATUS_OK && !(closed && breaks))
	{
		unsigned int j;
		for (k = 0; k < 4; k++)
			if (F[k / 2]->per[k % 2] > 0)
				for (j = 0; j < m; j++)
					r[j].q[k] = bo_clamp(r[j].q[k] - cell[k] * F[k / 2]->per[k % 2], F[k / 2]->lo[k % 2], F[k / 2]->hi[k % 2]);
		/* (one starting on the line it wraps at runs from border to border: it ends on the other side) */
		for (k = 0; k < 4; k++)
			if (F[k / 2]->per[k % 2] > 0 && fabs(r[m - 1].q[k] - r[0].q[k]) > 0.5 * F[k / 2]->per[k % 2])
				closed = 0;
		if (closed)
			r[m - 1] = r[0];
		st = bo_emit_seam(B, a, b, r, m, closed);
	}
	qaws_internal_free(r);
	return st;
}

static double bo_near(bo const* B, bo_path const* P, double ta, double tb, double const* x, double* t);

/* where two faces touch at the end of their crossing its place is told by the square root of the rounding: the crossing of
   a side of one with a side of the other close by is meant */
static void bo_end_at_corner(bo const* B, unsigned int a, unsigned int b, bo_station* s)
{
	bo_face const *fa = &B->f[a], *fb = &B->f[b];
	bo_station to = *s;
	double best = 30 * B->tol, t[3];
	unsigned int i, j, k, c;
	if (bo_heading(fa, fb, s->q, t) > 0.05)
		return;
	for (i = fa->ps; i < fa->ps + fa->npth; i++)
		for (j = fb->ps; j < fb->ps + fb->npth; j++)
		{
			bo_path const *P = &B->p[i], *Q = &B->p[j];
			double x[3], y[3], ta = 0, tb = 0, d = HUGE_VAL;
			if (P->point || Q->point || bo_near(B, P, P->t0, P->t1, s->x, &ta) >= best
				|| bo_near(B, Q, Q->t0, Q->t1, s->x, &tb) >= best)
				continue;
			memcpy(x, s->x, sizeof x);
			for (k = 0; k < 20 && d > 1e-3 * B->tol; k++)
			{
				bo_near(B, P, P->t0, P->t1, x, &ta);
				bo_point(B, P, 0, ta, x, NULL);
				d = bo_near(B, Q, Q->t0, Q->t1, x, &tb);
				bo_point(B, Q, 0, tb, y, NULL);
				if (d > 1e-3 * B->tol)
					memcpy(x, y, sizeof x);
			}
			if (d > B->tol || bo_dist(x, s->x) >= best)
				continue;
			best = bo_dist(x, s->x);
			memcpy(to.x, x, sizeof x);
			bo_uv(P->c[0], ta, to.q, NULL), bo_uv(Q->c[0], tb, to.q + 2, NULL);
		}
	for (c = 0; c < 4; c++)
	{
		double const p = (c < 2 ? fa : fb)->per[c % 2];
		if (p > 0)
			to.q[c] += p * floor((s->q[c] - to.q[c]) / p + 0.5);
	}
	*s = to;
}

/* the crossing curves of two bases through the seeds s[0 .. n): each followed both ways from a seed, the seeds on it
   done with */
static qaws_status bo_trace(bo* B, unsigned int a, unsigned int b, bo_station* s, unsigned int n)
{
	bo_face const *fa = &B->f[a], *fb = &B->f[b];
	unsigned char* done = (unsigned char*)qaws_internal_zalloc((size_t)n + 1, 1);
	bo_station *w[2] = { NULL, NULL }, *all = NULL;
	unsigned int cap[2] = { 0, 0 }, m[2], i, j, k, e, npole;
	bo_pole poles[8];
	double const meet = (QAWS_SCALAR_IS_FLOAT ? 2e-6 : 1e-12) * B->ext;
	qaws_status st = done ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	npole = bo_poles_on(B, fa, fb, poles);
	for (i = 0; i < n && done; i++)
	{
		int held = -1;
		done[i] = !bo_meet(fa, fb, s[i].q, -1, s[i].x, meet);
		/* (one a hair over a border is on it; farther, it is on a base's continuation, no place of the two) */
		for (k = 0; k < 4 && !done[i]; k++)
		{
			bo_face const* f = k < 2 ? fa : fb;
			double const lo = f->lo[k % 2], hi = f->hi[k % 2], c = bo_clamp(s[i].q[k], lo, hi);
			if (f->per[k % 2] > 0 || s[i].q[k] == c)
				continue;
			done[i] = fabs(s[i].q[k] - c) > 1e-4 * (hi - lo);
			s[i].q[k] = c, held = (int)k;
		}
		if (!done[i] && held >= 0)
			done[i] = !bo_meet(fa, fb, s[i].q, held, s[i].x, meet);
		/* (nor at a pole: no direction is told there) */
		for (k = 0; k < npole && !done[i]; k++)
			done[i] = bo_dist(s[i].x, poles[k].s.x) <= 10 * B->tol;
	}
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		int closed = 0;
		unsigned int total;
		if (done[i])
			continue;
		m[0] = m[1] = 0;
		for (e = 0; e < 2 && !closed && st == QAWS_STATUS_OK; e++)
		{
			if (!cap[e] && !bo_grow((void**)&w[e], &cap[e], sizeof **w))
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			w[e][0] = s[i];
			m[e] = 1;
			st = bo_follow(B, fa, fb, poles, npole, &w[e], &m[e], &cap[e], e ? 1 : -1, &closed);
		}
		if (st != QAWS_STATUS_OK)
			break;
		if (closed && m[1])                    /* (closed only the second time: the second is the whole) */
			m[0] = 0;
		total = m[0] + m[1] - (m[0] && m[1] ? 1 : 0);
		if (total < 2)
			continue;
		qaws_internal_free(all);
		all = (bo_station*)qaws_internal_malloc(qaws_internal_mul2(sizeof(bo_station), total));
		if (!all)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		for (j = 0, k = 0; j < m[0]; j++)
			all[k++] = w[0][m[0] - 1 - j];
		for (j = m[0] ? 1 : 0; j < m[1]; j++)
			all[k++] = w[1][j];
		/* the other seeds on it, by the cubics through its points along its directions there */
		for (k = 0; k + 1 < total; k++)
		{
			double const *p = all[k].x, *q = all[k + 1].x, h = bo_dist(p, q);
			double d[3], t0[3], t1[3], s0, s1;
			unsigned int c, it;
			for (c = 0; c < 3; c++)
				d[c] = q[c] - p[c];
			s0 = bo_heading(fa, fb, all[k].q, t0), s1 = bo_heading(fa, fb, all[k + 1].q, t1);
			for (c = 0; c < 3; c++)
				t0[c] *= h, t1[c] *= h;
			if (bo_dot(t0, d) < 0)
				t0[0] = -t0[0], t0[1] = -t0[1], t0[2] = -t0[2];
			if (bo_dot(t1, d) < 0)
				t1[0] = -t1[0], t1[1] = -t1[1], t1[2] = -t1[2];
			/* (where the two touch neither tells a direction: the one a parabola from the other end has) */
			for (c = 0; c < 3; c++)
				if (s0 < 1e-3 && s1 >= 1e-3)
					t0[c] = 2 * d[c] - t1[c];
				else if (s1 < 1e-3 && s0 >= 1e-3)
					t1[c] = 2 * d[c] - t0[c];
			for (j = i + 1; j < n; j++)
			{
				double y[3], z[3], t;
				if (done[j] || (bo_dist(s[j].x, p) > 1.5 * h && bo_dist(s[j].x, q) > 1.5 * h))
					continue;
				for (c = 0; c < 3; c++)
					z[c] = s[j].x[c] - p[c];
				t = bo_clamp(bo_dot(d, z) / fmax(h * h, 1e-300), 0, 1);
				for (it = 0; it < 4; it++)
				{
					double const t2 = t * t, t3 = t2 * t, g = bo_dot(d, d);
					for (c = 0; c < 3; c++)
						y[c] = p[c] + (3 * t2 - 2 * t3) * d[c] + (t3 - 2 * t2 + t) * t0[c] + (t3 - t2) * t1[c], z[c] = s[j].x[c] - y[c];
					if (it < 3)
						t = bo_clamp(t + bo_dot(z, d) / fmax(g, 1e-300), 0, 1);
				}
				done[j] = bo_dist(y, s[j].x) <= 2e-3 * h + 10 * B->tol;
			}
		}
		if (!closed)
			bo_end_at_corner(B, a, b, &all[0]), bo_end_at_corner(B, a, b, &all[total - 1]);
		st = bo_emit_curve(B, a, b, all, total, closed);
	}
	qaws_internal_free(done);
	qaws_internal_free(w[0]);
	qaws_internal_free(w[1]);
	qaws_internal_free(all);
	return st;
}

/* a place two bases may cross at: the first faces of the two */
typedef struct bo_seed
{
	unsigned int a, b, at;
	bo_station s;
} bo_seed;

static int bo_seed_order(void const* p, void const* q)
{
	bo_seed const *a = (bo_seed const*)p, *b = (bo_seed const*)q;
	return a->a != b->a ? (a->a < b->a ? -1 : 1) : a->b != b->b ? (a->b < b->b ? -1 : 1) : a->at < b->at ? -1 : a->at > b->at;
}

/* the height of the path's point at t over face y along its normal at the nearest point; uv from the last one there */
static double bo_height(bo const* B, bo_path const* P, bo_face const* y, double t, int anew, double* uv)
{
	double x[3], z[3], n[3], r[3];
	unsigned int k;
	bo_point(B, P, 0, t, x, NULL);
	if (anew)
		bo_closest(y, x, uv);
	else
		bo_settle(y, x, uv);
	bo_at(y, uv[0], uv[1], z, NULL, NULL);
	bo_normal(y, uv, n);
	for (k = 0; k < 3; k++)
		r[k] = x[k] - z[k];
	return bo_dot(r, n);
}

/* seeds where the side pierces the base of y: a crossing curve ends on such a place however short it is. The height is
   followed along the side; where it changes sign, or comes nearest between samples and does there, it is bisected */
static qaws_status bo_pierce(bo* B, unsigned int side, unsigned int a, unsigned int y, bo_seed** seeds, unsigned int* n, unsigned int* cap)
{
	bo_path const* P = &B->p[side];
	bo_face const* f = &B->f[y];
	unsigned int const step = P->n > 129 ? (P->n - 1) / 128 : 1;
	double g[3] = { 0, 0, 0 }, t[3] = { 0, 0, 0 }, uv[3][2], w[2] = { 0, 0 };
	unsigned int i, k, have = 0;
	for (i = 0;; i = i + step < P->n ? i + step : P->n - 1)
	{
		double const* x = P->x + 3 * (size_t)i;
		if (!bo_boxes(x, x, f->blo, f->bhi, P->sag + B->tol))
			have = 0;
		else
		{
			double lo = 0, hi = 0, glo = 0;
			int found = 0;
			for (k = 0; k < 2; k++)
				g[k] = g[k + 1], t[k] = t[k + 1], uv[k][0] = uv[k + 1][0], uv[k][1] = uv[k + 1][1];
			t[2] = P->t[i];
			g[2] = bo_height(B, P, f, t[2], !have || i % (8 * step) == 0, w);
			uv[2][0] = w[0], uv[2][1] = w[1];
			have++;
			if (have >= 2 && (g[1] < 0) != (g[2] < 0) && fabs(g[1]) + fabs(g[2]) > B->tol)
				lo = t[1], hi = t[2], glo = g[1], w[0] = uv[1][0], w[1] = uv[1][1], found = 1;
			else if (have >= 3 && (g[0] < 0) == (g[1] < 0) && (g[1] < 0) == (g[2] < 0) && fabs(g[1]) > B->tol && fabs(g[1]) <= fabs(g[0]) && fabs(g[1]) <= fabs(g[2]))
			{
				/* nearest between: thirds until it is over the other side */
				double p = t[0], q = t[2];
				w[0] = uv[1][0], w[1] = uv[1][1];
				for (k = 0; k < 40 && !found; k++)
				{
					double const m0 = p + (q - p) / 3, m1 = q - (q - p) / 3;
					double const h0 = bo_height(B, P, f, m0, 0, w), h1 = bo_height(B, P, f, m1, 0, w);
					if ((h0 < 0) != (g[1] < 0) || (h1 < 0) != (g[1] < 0))
						lo = t[0], hi = (h0 < 0) != (g[1] < 0) ? m0 : m1, glo = g[0], found = 2;
					else if (fabs(h0) < fabs(h1))
						q = m1;
					else
						p = m0;
				}
			}
			for (; found; found--)
			{
				double const over = hi;
				double s[2];
				int in = 1;
				bo_seed* o;
				for (k = 0; k < 48 && hi - lo > 1e-12 * (P->t1 - P->t0); k++)
				{
					double const m = 0.5 * (lo + hi);
					if ((bo_height(B, P, f, m, 0, w) < 0) == (glo < 0))
						lo = m;
					else
						hi = m;
				}
				/* (past a border of y it is y's continuation that is pierced) */
				for (k = 0; k < 2; k++)
					in = in && (f->per[k] > 0 || (w[k] >= f->lo[k] - 1e-3 * (f->hi[k] - f->lo[k]) && w[k] <= f->hi[k] + 1e-3 * (f->hi[k] - f->lo[k])));
				lo = 0.5 * (lo + hi);
				if (*n == *cap && !bo_grow((void**)seeds, cap, sizeof **seeds))
					return QAWS_STATUS_ALLOCATION_FAILURE;
				o = &(*seeds)[*n];
				memset(o, 0, sizeof *o);
				bo_uv(P->c[0], lo, s, NULL);
				o->a = B->f[a].solid ? y : a, o->b = B->f[a].solid ? a : y, o->at = *n;
				memcpy(o->s.q + (B->f[a].solid ? 2 : 0), s, sizeof s);
				memcpy(o->s.q + (B->f[a].solid ? 0 : 2), w, sizeof w);
				*n += in != 0;
				/* (its other place, on the way back) */
				lo = over, hi = t[2], glo = -glo;
			}
			w[0] = uv[2][0], w[1] = uv[2][1];
		}
		if (i + 1 >= P->n)
			break;
	}
	return QAWS_STATUS_OK;
}

/* the bases lie on one another wherever they come near: each one's samples in the other's box are on it, along its
   normal. They cross nowhere (and a search for where would find everything) */
static int bo_coincide(bo const* B, bo_face const* fa, bo_face const* fb)
{
	unsigned int e, i, k, n;
	if (!bo_boxes(fa->blo, fa->bhi, fb->blo, fb->bhi, 0))
		return 0;
	for (e = 0; e < 2; e++)
	{
		bo_face const *f = e ? fb : fa, *g = e ? fa : fb;
		for (i = 0, n = 0; i < (BO_GRID + 1) * (BO_GRID + 1); i++)
		{
			double const* x = f->grid + 3 * (size_t)i;
			double w[2], q[2], na[3], nb[3];
			if (!bo_boxes(x, x, g->blo, g->bhi, 0))
				continue;
			w[0] = f->lo[0] + (f->hi[0] - f->lo[0]) * (i % (BO_GRID + 1)) / BO_GRID;
			w[1] = f->lo[1] + (f->hi[1] - f->lo[1]) * (i / (BO_GRID + 1)) / BO_GRID;
			for (k = 0; k < 4 && !(f->pole[k] && w[k / 2] == (k % 2 ? f->hi[k / 2] : f->lo[k / 2])); k++)
				;
			if (k < 4)
				continue;
			if (bo_closest(g, x, q) > B->tol)
				return 0;
			bo_normal(f, w, na), bo_normal(g, q, nb);
			if (fabs(bo_dot(na, nb)) < 1 - (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-10))
				return 0;
			n++;
		}
		if (!n)
			return 0;
	}
	return 1;
}

/* the curves the faces of the two operands cross in, found once for two bases however many faces lie on them */
static qaws_status bo_seams(bo* B)
{
	unsigned int const n0 = B->nbase[0], n1 = B->nbase[1], np = B->np;
	qaws_surface const** s = (qaws_surface const**)qaws_internal_zalloc((size_t)n0 + n1 + 1, sizeof(qaws_surface const*));
	unsigned int* first = (unsigned int*)qaws_internal_zalloc((size_t)n0 + n1 + 1, sizeof(unsigned int));
	qaws_surface_seams* S = NULL;
	qaws_surface_seam_desc d;
	bo_seed* seeds = NULL;
	qaws_seam_point* p = NULL;
	bo_station* w = NULL;
	qaws_surface const** pick = (qaws_surface const**)qaws_internal_zalloc((size_t)n0 + n1 + 1, sizeof(qaws_surface const*));
	unsigned int* from = (unsigned int*)qaws_internal_zalloc((size_t)n0 + n1 + 1, sizeof(unsigned int));
	unsigned char* same = (unsigned char*)qaws_internal_zalloc(qaws_internal_mul2(n0, n1) + 1, 1);
	unsigned int i, j, k, call, n = 0, cap = 0, most = 0;
	qaws_status st = QAWS_STATUS_OK;
	if (!s || !first || !pick || !from || !same)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = B->nf; i-- > 0;)
	{
		k = B->f[i].base_id + (B->f[i].solid ? n0 : 0);
		s[k] = B->f[i].base, first[k] = i;
	}
	for (i = 0; i < n0; i++)
		for (j = 0; j < n1; j++)
		{
			unsigned char* o = &same[(size_t)i * n1 + j];
			for (k = 0; k + 1 < B->nskip; k += 2)
				*o |= (B->skip[k] == s[i] && B->skip[k + 1] == s[n0 + j]) || (B->skip[k] == s[n0 + j] && B->skip[k + 1] == s[i]);
			if (!*o)
				*o = (unsigned char)bo_coincide(B, &B->f[first[i]], &B->f[first[n0 + j]]);
		}
	memset(&d, 0, sizeof d);
	d.kinds = QAWS_SEAM_A_B;
	d.resolution = B->desc.resolution;
	d.executor = B->desc.executor;
	d.progress = B->desc.progress;
	/* the first operand's surfaces lying on none of the other's in one call, each of the others in its own, against those
	   it does not lie on */
	for (call = 0; call <= n0 && st == QAWS_STATUS_OK; call++)
	{
		unsigned int na = 0, nb = 0;
		for (i = 0; i < n0; i++)
		{
			int const on = memchr(same + (size_t)i * n1, 1, n1) != NULL;
			if (call ? on && i == call - 1 : !on)
				pick[na] = s[i], from[na++] = first[i];
		}
		for (j = 0; j < n1 && na; j++)
			if (!call || !same[(size_t)(call - 1) * n1 + j])
				pick[na + nb] = s[n0 + j], from[na + nb++] = first[n0 + j];
		if (!na || !nb)
			continue;
		d.a = pick, d.a_count = na;
		d.b = pick + na, d.b_count = nb;
		qaws_surface_seams_destroy(S);
		S = NULL;
		st = qaws_surface_seams_create(&S, &d);
		for (i = 0; i < qaws_surface_seams_get_count(S) && st == QAWS_STATUS_OK; i++)
		{
			qaws_seam_info in;
			qaws_surface_seams_get(&in, NULL, S, i);
			qaws_internal_free(p);
			p = (qaws_seam_point*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_seam_point), (size_t)in.point_count + 1));
			if (!p)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
				qaws_surface_seams_get(&in, p, S, i);
			for (j = 0; j < in.point_count && st == QAWS_STATUS_OK; j++)
			{
				bo_seed* o;
				if (n == cap && !bo_grow((void**)&seeds, &cap, sizeof *seeds))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				o = &seeds[n];
				memset(o, 0, sizeof *o);
				o->a = from[in.surface1], o->b = from[na + in.surface2], o->at = n++;
				o->s.q[0] = (double)p[j].u1, o->s.q[1] = (double)p[j].v1, o->s.q[2] = (double)p[j].u2, o->s.q[3] = (double)p[j].v2;
			}
		}
	}
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		unsigned int const a = B->p[i].face[0], z = B->f[a].solid;
		for (j = 0; j < B->nbase[1 - z] && !B->p[i].point && st == QAWS_STATUS_OK; j++)
		{
			unsigned int const y = first[j + (z ? 0 : n0)], own = B->f[a].base_id;
			if (!same[z ? (size_t)j * n1 + own : (size_t)own * n1 + j] && bo_boxes(B->p[i].lo, B->p[i].hi, B->f[y].blo, B->f[y].bhi, B->p[i].sag + B->tol))
				st = bo_pierce(B, i, first[B->f[a].base_id + (z ? n0 : 0)], y, &seeds, &n, &cap);
		}
	}
	if (st != QAWS_STATUS_OK || !n)
		goto done;
	qsort(seeds, n, sizeof *seeds, bo_seed_order);
	for (i = 0; i < n; i = j)
	{
		for (j = i; j < n && seeds[j].a == seeds[i].a && seeds[j].b == seeds[i].b; j++)
			;
		most = j - i > most ? j - i : most;
	}
	w = (bo_station*)qaws_internal_malloc(qaws_internal_mul2(sizeof(bo_station), most));
	if (!w)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i = j)
	{
		for (j = i; j < n && seeds[j].a == seeds[i].a && seeds[j].b == seeds[i].b; j++)
			w[j - i] = seeds[j].s;
		st = bo_trace(B, seeds[i].a, seeds[i].b, w, j - i);
	}
done:
	qaws_surface_seams_destroy(S);
	qaws_internal_free((void*)s);
	qaws_internal_free(first);
	qaws_internal_free((void*)pick);
	qaws_internal_free(from);
	qaws_internal_free(same);
	qaws_internal_free(seeds);
	qaws_internal_free(p);
	qaws_internal_free(w);
	return st;
}

/* ---- sides of one operand lying on the other's faces ---- */

/* t moved to the path's nearest point to x within [ta, tb]; the distance */
static double bo_slide(bo const* B, bo_path const* P, double ta, double tb, double const* x, double* t)
{
	double d = HUGE_VAL, at = *t;
	unsigned int it, k;
	for (it = 0; it < 20; it++)
	{
		double y[3], dx[3], r[3], e, g;
		bo_point(B, P, 0, at, y, dx);
		e = bo_dist(x, y);
		if (it && !(e < d))
			break;
		d = e, *t = at;
		for (k = 0; k < 3; k++)
			r[k] = x[k] - y[k];
		g = bo_dot(dx, dx);
		if (!(g > 0))
			break;
		at = bo_clamp(at + bo_dot(r, dx) / g, ta, tb);
		if (at == *t)
			break;
	}
	return d;
}

/* the distance of x from the chord between the path's samples i and i + 1, its place along it in *s */
static double bo_chord(bo_path const* P, unsigned int i, double const* x, double* s)
{
	double const *a = P->x + 3 * (size_t)i, *b = a + 3;
	double e[3], r[3], y[3], g;
	unsigned int k;
	for (k = 0; k < 3; k++)
		e[k] = b[k] - a[k], r[k] = x[k] - a[k];
	g = bo_dot(e, e);
	*s = g > 0 ? bo_clamp(bo_dot(r, e) / g, 0, 1) : 0;
	for (k = 0; k < 3; k++)
		y[k] = a[k] + *s * e[k];
	return bo_dist(x, y);
}

/* the nearest point of the path's part [ta, tb] to x: its parameter, the distance */
static double bo_near(bo const* B, bo_path const* P, double ta, double tb, double const* x, double* t)
{
	double d = HUGE_VAL, s, best = 0.5 * (ta + tb);
	unsigned int i;
	for (i = 0; i + 1 < P->n; i++)
		if (P->t[i + 1] > ta && P->t[i] < tb)
		{
			double const e = bo_chord(P, i, x, &s);
			if (e < d)
				d = e, best = P->t[i] + s * (P->t[i + 1] - P->t[i]);
		}
	*t = bo_clamp(best, ta, tb);
	return bo_slide(B, P, ta, tb, x, t);
}

/* a place of a side on another face */
typedef struct bo_lie
{
	double t, q[2], d[2];              /* the side's parameter; (u, v) there; its derivative by t */
	double off;                        /* how far the side is from the face there */
	int ok;                            /* the span from here to the next is good */
} bo_lie;

/* f's pole within the tolerance of x, 4 when none is */
static unsigned int bo_at_pole(bo const* B, bo_face const* f, double const* x)
{
	unsigned int k;
	for (k = 0; k < 4; k++)
		if (f->pole[k])
		{
			double q[2], y[3];
			q[k / 2] = k % 2 ? f->hi[k / 2] : f->lo[k / 2], q[1 - k / 2] = f->lo[1 - k / 2];
			bo_at(f, q[0], q[1], y, NULL, NULL);
			if (bo_dist(x, y) <= B->tol)
				break;
		}
	return k;
}

/* the side's place at t on f, next to `near` (NULL: anywhere); end: 1 where a stretch starts, -1 where it ends, 0 inside */
static void bo_lie_at(bo const* B, unsigned int side, bo_face const* f, double t, bo_lie const* near, int end, bo_lie* o)
{
	double x[3], dx[3], y[3], a[2][3];
	unsigned int const p = (bo_point(B, &B->p[side], 0, t, x, dx), end ? bo_at_pole(B, f, x) : 4);
	unsigned int k;
	o->t = t, o->off = 0, o->ok = 0;
	if (p < 4)
	{
		double u[3];
		for (k = 0; k < 3; k++)
			u[k] = -end * dx[k];
		bo_unit(u);
		o->q[p / 2] = p % 2 ? f->hi[p / 2] : f->lo[p / 2];
		o->q[1 - p / 2] = bo_arrive(f, p / 2, o->q[p / 2], u);
		bo_at(f, o->q[0], o->q[1], y, a[0], a[1]);
		o->d[1 - p / 2] = 0;
		o->d[p / 2] = bo_dot(dx, a[p / 2]) / fmax(bo_dot(a[p / 2], a[p / 2]), 1e-300);
		return;
	}
	if (near)
		memcpy(o->q, near->q, sizeof o->q);
	bo_onto(B, f, x, near != NULL, o->q);
	bo_at(f, o->q[0], o->q[1], y, a[0], a[1]);
	o->off = bo_dist(x, y);
	bo_solve2(a[0], a[1], dx, o->d);
}

/* the chain w[0 .. m] as a path on y */
static qaws_status bo_lie_emit(bo* B, unsigned int y, bo_lie const* w, unsigned int m, double const* cell)
{
	bo_face const* f = &B->f[y];
	double* p = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 2, 3 * (size_t)m + 1));
	qaws_curve* c = NULL;
	unsigned int i, k;
	qaws_status st;
	if (!p)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i <= m; i++)
		for (k = 0; k < 2; k++)
		{
			double* o = p + 6 * (size_t)i + k;
			*o = bo_clamp(w[i].q[k] - cell[k] * f->per[k], f->lo[k], f->hi[k]);
			if (i)
				o[-2] = *o - w[i].d[k] * (w[i].t - w[i - 1].t) / 3;
			if (i < m)
				o[2] = *o + w[i].d[k] * (w[i + 1].t - w[i].t) / 3;
		}
	st = qaws_internal_bezier_chain(&c, p, 3, m, NULL);
	qaws_internal_free(p);
	if (st == QAWS_STATUS_OK)
		st = bo_own(B, c);
	return st == QAWS_STATUS_OK ? bo_add_path(B, 1, y, c, 0, NULL, 0, 0) : st;
}

/* the side's stretch [ta, tb], lying on y, as paths there: cubics whose middles lie on it, more where (u, v) turns fast
   (near a pole); broken where y wraps. No pole is inside, but at the ends one may be */
static qaws_status bo_fit_lying(bo* B, unsigned int side, unsigned int y, double ta, double tb)
{
	bo_face const* f = &B->f[y];
	bo_lie *w = NULL, *z = NULL;
	double cell[2] = { 0, 0 };
	unsigned int m = 4, i, k, n, more = 1;
	qaws_status st = QAWS_STATUS_OK;
	w = (bo_lie*)qaws_internal_malloc(sizeof(bo_lie) * (BO_FIT_MAX + 1));
	z = (bo_lie*)qaws_internal_malloc(sizeof(bo_lie) * (BO_FIT_MAX + 1));
	if (!w || !z)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i <= m; i++)
		bo_lie_at(B, side, f, i == m ? tb : ta + (tb - ta) * i / m, NULL, i == 0 ? 1 : i == m ? -1 : 0, &w[i]);
	while (more)
	{
		bo_lie* s;
		unsigned int c;
		more = 0;
		/* on a pole the open parameter's rate by the next place's */
		for (c = 0; c < 2; c++)
		{
			bo_lie *a = &w[c ? m : 0], *b = &w[c ? m - 1 : 1];
			unsigned int const o = bo_open(f, a->q);
			if (o < 2)
			{
				double g = b->q[o] - a->q[o];
				if (f->per[o] > 0)
					g -= f->per[o] * floor(g / f->per[o] + 0.5);
				a->d[o] = 2 * g / (b->t - a->t) - b->d[o];
			}
		}
		for (i = 0, n = 0; i < m; i++)
		{
			bo_lie const *a = &w[i], *b = &w[i + 1];
			double const h = b->t - a->t;
			double q[2], x[3], t = a->t + 0.5 * h;
			int ok = a->ok;
			if (!ok)
			{
				ok = 1;
				for (k = 0; k < 2; k++)
				{
					double e = b->q[k] - a->q[k];
					if (f->per[k] > 0)
						e -= f->per[k] * floor(e / f->per[k] + 0.5);
					ok = ok && fabs(e) <= (f->per[k] > 0 ? 0.1 : 0.5) * (f->hi[k] - f->lo[k]);
					q[k] = a->q[k] + 0.5 * e + 0.125 * h * (a->d[k] - b->d[k]);
				}
				if (ok)
				{
					bo_at(f, q[0], q[1], x, NULL, NULL);
					ok = bo_slide(B, &B->p[side], a->t, b->t, x, &t) <= B->fit + fmax(a->off, b->off);
				}
			}
			z[n] = *a, z[n].ok = 1, n++;
			/* (as many as fit: the rest stays as it is) */
			if (!ok && n + (m - i) < BO_FIT_MAX && h > 1e-10 * (tb - ta))
			{
				z[n - 1].ok = 0;
				bo_lie_at(B, side, f, a->t + 0.5 * h, a, 0, &z[n]);
				n++, more = 1;
			}
		}
		z[n] = w[m];
		s = w, w = z, z = s, m = n;
	}
	/* each next to the one before, by whole periods */
	for (i = 1; i <= m; i++)
		for (k = 0; k < 2; k++)
			if (f->per[k] > 0)
				w[i].q[k] -= f->per[k] * floor((w[i].q[k] - w[i - 1].q[k]) / f->per[k] + 0.5);
	/* the turn of the period each part runs in; along its border, the one starting there */
	for (i = 0, n = 0; i <= m && st == QAWS_STATUS_OK; i++)
	{
		if (n == 0)
			for (k = 0; k < 2; k++)
				if (f->per[k] > 0)
				{
					double const c = (0.5 * (w[i].q[k] + w[i + 1].q[k]) - f->lo[k]) / f->per[k];
					cell[k] = fabs(c - floor(c + 0.5)) <= 1e-6 ? floor(c + 0.5) : floor(c);
				}
		while (n && st == QAWS_STATUS_OK)
		{
			double lo = z[n - 1].t, hi = w[i].t, edge = 0;
			unsigned int at = 2, it;
			bo_lie r;
			memset(&r, 0, sizeof r);
			for (k = 0; k < 2; k++)
			{
				double const l = f->lo[k] + cell[k] * f->per[k], eps = 1e-6 * f->per[k], c = w[i].q[k] < l ? l : l + f->per[k];
				double p = z[n - 1].t, q = hi;
				if (f->per[k] <= 0 || (w[i].q[k] >= l - eps && w[i].q[k] <= l + f->per[k] + eps))
					continue;
				for (it = 0; it < 60 && q - p > 1e-13 * (tb - ta); it++)
				{
					double const tm = 0.5 * (p + q);
					bo_lie_at(B, side, f, tm, &w[i], 0, &r);
					r.q[k] -= f->per[k] * floor((r.q[k] - w[i].q[k]) / f->per[k] + 0.5);
					if ((r.q[k] - c) * (w[i].q[k] - c) > 0)
						q = tm;
					else
						p = tm;
				}
				if (at == 2 || q < hi)
					at = k, hi = q, edge = c;
			}
			if (at == 2)
				break;
			bo_lie_at(B, side, f, hi, &w[i], 0, &r);
			for (k = 0; k < 2; k++)
				if (f->per[k] > 0)
					r.q[k] -= f->per[k] * floor((r.q[k] - w[i].q[k]) / f->per[k] + 0.5);
			r.q[at] = edge;
			if (hi - lo > 1e-9 * (tb - ta))
				z[n++] = r;
			else if (n > 1)
				z[n - 1] = r;
			if (n > 1)
				st = bo_lie_emit(B, y, z, n - 1, cell);
			f = &B->f[y];
			z[0] = r, n = 1;
			cell[at] += w[i].q[at] < edge ? -1 : 1;
		}
		if (n && w[i].t - z[n - 1].t <= 1e-9 * (tb - ta))
			continue;
		z[n++] = w[i];
	}
	if (st == QAWS_STATUS_OK && n > 1)
		st = bo_lie_emit(B, y, z, n - 1, cell);
done:
	qaws_internal_free(w);
	qaws_internal_free(z);
	return st;
}

/* the side's stretch [ta, tb], lying on y and without corners inside, as paths there, broken at y's poles */
static qaws_status bo_lying_part(bo* B, unsigned int side, unsigned int y, double ta, double tb)
{
	bo_face const* f = &B->f[y];
	bo_path const* P = &B->p[side];
	double at[4], x[3][3];
	unsigned int na = 0, k, e;
	qaws_status st = QAWS_STATUS_OK;
	for (k = 0; k < 3; k++)
		bo_point(B, P, 0, ta + 0.5 * k * (tb - ta), x[k], NULL);
	if (bo_dist(x[0], x[1]) <= B->tol && bo_dist(x[0], x[2]) <= B->tol)
		return st;
	at[na++] = ta;
	for (k = 0; k < 4; k++)
		if (f->pole[k])
		{
			double q[2], z[3], t;
			q[k / 2] = k % 2 ? f->hi[k / 2] : f->lo[k / 2], q[1 - k / 2] = f->lo[1 - k / 2];
			bo_at(f, q[0], q[1], z, NULL, NULL);
			if (na < 3 && bo_near(B, P, ta, tb, z, &t) <= B->tol && t - ta > 1e-6 * (tb - ta) && tb - t > 1e-6 * (tb - ta))
				at[na++] = t;
		}
	if (na == 3 && at[2] < at[1])
	{
		double const t = at[1];
		at[1] = at[2], at[2] = t;
	}
	at[na] = tb;
	for (e = 0; e < na && st == QAWS_STATUS_OK; e++)
		st = bo_fit_lying(B, side, y, at[e], at[e + 1]);
	return st;
}

/* where the side leaves y between t, at (u, v) q and distance d from it, and the parameter `out`, off it */
static double bo_leaves(bo const* B, unsigned int side, bo_face const* f, double t, double const* q, double d, double out)
{
	/* (closer than the tolerance: the end is on the border) */
	double const most = bo_clamp(2 * d, 0.02 * B->tol, B->tol);
	double w[2];
	unsigned int it;
	w[0] = q[0], w[1] = q[1];
	for (it = 0; it < 48; it++)
	{
		double const m = 0.5 * (t + out);
		double x[3], c[2];
		c[0] = w[0], c[1] = w[1];
		bo_point(B, &B->p[side], 0, m, x, NULL);
		if (bo_onto(B, f, x, 1, c) <= most)
			t = m, w[0] = c[0], w[1] = c[1];
		else
			out = m;
	}
	return t;
}

/* sample b of a side made of straight parts is a corner */
static int bo_corner(bo_path const* P, unsigned int b)
{
	double const* p;
	double e0, e1, g0, g1;
	if (P->c[0]->degree != 1 || P->c[0]->span_count < 2 || b == 0 || b + 1 >= P->n)
		return 0;
	p = P->uv[0] + 2 * (size_t)(b - 1);
	e0 = p[2] - p[0], e1 = p[3] - p[1], g0 = p[4] - p[2], g1 = p[5] - p[3];
	return e0 * g0 + e1 * g1 < (1 - 1e-7) * hypot(e0, e1) * hypot(g0, g1);
}

/* the side's stretch [ta, tb] only touches y (its surface, or a border of it from outside): short, and as far again past
   one of its ends still next to y, where a side crossing a corner of y is well away */
static int bo_touches(bo const* B, unsigned int side, bo_face const* f, double ta, double tb)
{
	bo_path const* P = &B->p[side];
	double x[2][3], q[2];
	unsigned int e;
	bo_point(B, P, 0, ta, x[0], NULL), bo_point(B, P, 0, tb, x[1], NULL);
	if (bo_dist(x[0], x[1]) > 4 * sqrt(B->tol * B->ext) || (ta <= P->t0 && tb >= P->t1))
		return 0;
	for (e = 0; e < 2; e++)
	{
		double const t = e ? 2 * tb - ta : 2 * ta - tb;
		double y[3];
		if (t < P->t0 || t > P->t1)
			continue;
		bo_point(B, P, 0, t, y, NULL);
		if (bo_closest_in(f, y, 1, q) <= 16 * B->tol)
			return 1;
	}
	return 0;
}

/* the stretches of side path `side` lying on face y's base, as paths of y */
static qaws_status bo_lying_on(bo* B, unsigned int side, unsigned int y)
{
	bo_face const* f = &B->f[y];
	double const* X = B->p[side].x;
	unsigned int const n = B->p[side].n;
	double* uv = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 3, n));
	double* off = uv ? uv + 2 * (size_t)n : NULL;
	unsigned int i, j, k, b, any = 0;
	qaws_status st = QAWS_STATUS_OK;
	if (!uv)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n && !any; i += n > 9 ? n / 9 : 1)
		any = bo_boxes(X + 3 * (size_t)i, X + 3 * (size_t)i, f->blo, f->bhi, B->tol) && bo_closest(f, X + 3 * (size_t)i, uv) <= B->tol;
	if (!any)
		goto done;
	for (i = 0; i < n; i++)
	{
		double* w = uv + 2 * (size_t)i;
		double const *x = X + 3 * (size_t)i, near = B->tol + fmax(i ? bo_dist(x, x - 3) : 0, i + 1 < n ? bo_dist(x, x + 3) : 0);
		if (i)
			w[0] = w[-2], w[1] = w[-1];
		off[i] = bo_boxes(x, x, f->blo, f->bhi, near) ? bo_onto(B, f, x, i && off[i - 1] <= B->tol, w) : HUGE_VAL;
	}
	for (i = 0; i < n && st == QAWS_STATUS_OK; i = j)
	{
		bo_path const* P = &B->p[side];
		double ta, tb;
		if (off[i] > B->tol)
		{
			/* a corner of y crossed between two samples */
			j = i + 1;
			if (j < n && off[j] > B->tol && off[i] < HUGE_VAL && off[j] < HUGE_VAL)
			{
				double x[3], q[2], d, t, s0 = 0, s1 = 1, a[2], c[2];
				a[0] = uv[2 * (size_t)i], a[1] = uv[2 * (size_t)i + 1], c[0] = uv[2 * (size_t)j], c[1] = uv[2 * (size_t)j + 1];
				if (bo_settle(f, P->x + 3 * (size_t)i, a) > B->tol || bo_settle(f, P->x + 3 * (size_t)j, c) > B->tol)
					continue;
				for (k = 0; k < 2; k++)
					if (f->per[k] <= 0)
					{
						double const g = c[k] - a[k], l = f->lo[k] - a[k], h = f->hi[k] - a[k];
						if (fabs(g) <= 1e-12 * (f->hi[k] - f->lo[k]))
							s1 = l > 0 || h < 0 ? -1 : s1;
						else
							s0 = fmax(s0, fmin(l / g, h / g)), s1 = fmin(s1, fmax(l / g, h / g));
					}
				if (s1 <= s0)
					continue;
				t = P->t[i] + 0.5 * (s0 + s1) * (P->t[j] - P->t[i]);
				bo_point(B, P, 0, t, x, NULL);
				d = bo_onto(B, f, x, 0, q);
				if (d > B->tol)
					continue;
				ta = bo_leaves(B, side, f, t, q, d, P->t[i]), tb = bo_leaves(B, side, f, t, q, d, P->t[j]);
				if (!bo_touches(B, side, f, ta, tb))
					st = bo_lying_part(B, side, y, ta, tb);
				f = &B->f[y];
			}
			continue;
		}
		for (j = i + 1; j < n && off[j] <= B->tol; j++)
			;
		/* samples i .. j - 1 lie on y, and a little more on both sides; corners break it */
		ta = i ? bo_leaves(B, side, f, P->t[i], uv + 2 * (size_t)i, off[i], P->t[i - 1]) : P->t[0];
		tb = j < n ? bo_leaves(B, side, f, P->t[j - 1], uv + 2 * (size_t)(j - 1), off[j - 1], P->t[j]) : P->t[n - 1];
		if (bo_touches(B, side, f, ta, tb))
			continue;
		for (b = i; b < j && st == QAWS_STATUS_OK; b++)
			if (bo_corner(&B->p[side], b))
			{
				double const t = B->p[side].t[b];
				st = bo_lying_part(B, side, y, ta, t);
				ta = t;
			}
		if (st == QAWS_STATUS_OK)
			st = bo_lying_part(B, side, y, ta, tb);
		f = &B->f[y];
	}
done:
	qaws_internal_free(uv);
	return st;
}

static qaws_status bo_lying(bo* B)
{
	unsigned int const n = B->np;
	unsigned int i, j;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < B->nf && st == QAWS_STATUS_OK; j++)
			if (B->f[j].solid != B->f[B->p[i].face[0]].solid && !B->p[i].point
				&& bo_boxes(B->p[i].lo, B->p[i].hi, B->f[j].blo, B->f[j].bhi, B->tol))
				st = bo_lying_on(B, i, j);
	return st;
}

/* ---- vertices ---- */

static qaws_status bo_vertex(bo* B, double const* x, unsigned int* out)
{
	unsigned int i;
	/* shortcut: every vertex looked at, a sorted list or a grid when shells of thousands of faces come */
	for (i = 0; i < B->nv; i++)
		if (bo_dist(B->v + 3 * (size_t)i, x) <= B->tol)
		{
			if (out)
				*out = i;
			return QAWS_STATUS_OK;
		}
	if (B->nv == B->capv)
	{
		unsigned int const nc = qaws_internal_grow(B->capv, (size_t)B->capv + 1, 64);
		double* g = nc ? (double*)qaws_internal_realloc(B->v, qaws_internal_mul2(3 * sizeof(double), nc)) : NULL;
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		B->v = g, B->capv = nc;
	}
	memcpy(B->v + 3 * (size_t)B->nv, x, 3 * sizeof(double));
	if (out)
		*out = B->nv;
	B->nv++;
	return QAWS_STATUS_OK;
}

/* the places a cut crosses another path on a face it runs on (S, there its curve `other`; S may be P itself), on the
   face's (u, v): a vertex at each */
static qaws_status bo_crossings(bo* B, bo_path const* P, unsigned int slot, bo_path const* S, unsigned int other)
{
	bo_face const* f = &B->f[P->face[slot]];
	double const w = f->hi[0] - f->lo[0], h = f->hi[1] - f->lo[1];
	unsigned int const run = 32;
	double* box = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 4, S->n / run + 1));      /* of each run of chords of S */
	unsigned int i, j, k;
	qaws_status st = QAWS_STATUS_OK;
	if (!box)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (j = 0; j + 1 < S->n; j += run)
	{
		double* o = box + 4 * (size_t)(j / run);
		o[0] = o[2] = HUGE_VAL, o[1] = o[3] = -HUGE_VAL;
		for (k = j; k <= j + run && k < S->n; k++)
		{
			double const* c = S->uv[other] + 2 * (size_t)k;
			o[0] = fmin(o[0], c[0]), o[1] = fmax(o[1], c[0]), o[2] = fmin(o[2], c[1]), o[3] = fmax(o[3], c[1]);
		}
	}
	for (i = 0; i + 1 < P->n && st == QAWS_STATUS_OK; i++)
	{
		double const *a = P->uv[slot] + 2 * (size_t)i, *b = a + 2;
		double const lu = fmin(a[0], b[0]) - 1e-3 * w, hu = fmax(a[0], b[0]) + 1e-3 * w, lv = fmin(a[1], b[1]) - 1e-3 * h, hv = fmax(a[1], b[1]) + 1e-3 * h;
		for (j = S == P ? i + 2 : 0; j + 1 < S->n && st == QAWS_STATUS_OK; j++)
		{
			double const *c = S->uv[other] + 2 * (size_t)j, *d = c + 2;
			double e[2], g[2], det, s, r, tp, ts, x[3];
			double const* o = box + 4 * (size_t)(j / run);
			unsigned int it;
			int ok = 0;
			if (o[1] < lu || o[0] > hu || o[3] < lv || o[2] > hv)
			{
				j += run - 1 - j % run;
				continue;
			}
			if (fmax(c[0], d[0]) < lu || fmin(c[0], d[0]) > hu || fmax(c[1], d[1]) < lv || fmin(c[1], d[1]) > hv)
				continue;
			e[0] = (b[0] - a[0]) / w, e[1] = (b[1] - a[1]) / h, g[0] = (d[0] - c[0]) / w, g[1] = (d[1] - c[1]) / h;
			det = e[0] * g[1] - e[1] * g[0];
			if (fabs(det) <= 1e-4 * hypot(e[0], e[1]) * hypot(g[0], g[1]))
				continue;
			s = ((c[0] - a[0]) / w * g[1] - (c[1] - a[1]) / h * g[0]) / det;
			r = ((c[0] - a[0]) / w * e[1] - (c[1] - a[1]) / h * e[0]) / det;
			if (s < -0.1 || s > 1.1 || r < -0.1 || r > 1.1)
				continue;
			tp = P->t[i] + s * (P->t[i + 1] - P->t[i]), ts = S->t[j] + r * (S->t[j + 1] - S->t[j]);
			for (it = 0; it < 20; it++)
			{
				double p[2], q[2], dp[2], dq[2], fu, fv, dt, du;
				tp = bo_clamp(tp, P->t0, P->t1), ts = bo_clamp(ts, S->t0, S->t1);
				bo_uv(P->c[slot], tp, p, dp), bo_uv(S->c[other], ts, q, dq);
				fu = (p[0] - q[0]) / w, fv = (p[1] - q[1]) / h;
				if (fabs(fu) + fabs(fv) <= 0.1 * BO_EPS)
				{
					ok = 1;
					break;
				}
				det = -dp[0] / w * dq[1] / h + dp[1] / h * dq[0] / w;
				if (!(fabs(det) > 1e-300))
					break;
				dt = (-fu * -dq[1] / h - -fv * -dq[0] / w) / det;
				du = (dp[0] / w * -fv - dp[1] / h * -fu) / det;
				tp += dt, ts += du;
				ok = fabs(fu) + fabs(fv) <= 10 * BO_EPS;
			}
			if (!ok)
				continue;
			/* (two cuts running on from one another, or one closing on itself, meet along one direction) */
			if (!S->side)
			{
				double p[2], q[2];
				bo_uv(P->c[slot], tp, p, e), bo_uv(S->c[other], ts, q, g);
				e[0] /= w, e[1] /= h, g[0] /= w, g[1] /= h;
				if (fabs(e[0] * g[1] - e[1] * g[0]) <= 0.02 * hypot(e[0], e[1]) * hypot(g[0], g[1]))
					continue;
			}
			/* one lying along the other crosses it by rounding only */
			else if ((bo_near(B, S, S->t0, S->t1, P->x + 3 * (size_t)i, &r) <= B->tol && bo_near(B, S, S->t0, S->t1, P->x + 3 * (size_t)i + 3, &r) <= B->tol))
				continue;
			bo_point(B, S, other, ts, x, NULL);
			st = bo_vertex(B, x, NULL);
		}
	}
	qaws_internal_free(box);
	return st;
}

static qaws_status bo_vertices(bo* B)
{
	unsigned int i, j, k;
	double x[3];
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
	{
		if (!B->p[i].side)
			continue;
		bo_point(B, &B->p[i], 0, B->p[i].t0, x, NULL);
		st = bo_vertex(B, x, NULL);
		bo_point(B, &B->p[i], 0, B->p[i].t1, x, NULL);
		if (st == QAWS_STATUS_OK)
			st = bo_vertex(B, x, NULL);
	}
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
	{
		bo_path const* P = &B->p[i];
		if (P->side)
			continue;
		for (k = 0; k < P->nf && st == QAWS_STATUS_OK; k++)
		{
			bo_face const* f = &B->f[P->face[k]];
			for (j = f->ps; j < f->ps + f->npth && st == QAWS_STATUS_OK; j++)
				if (!B->p[j].point && bo_boxes(P->lo, P->hi, B->p[j].lo, B->p[j].hi, P->sag + B->p[j].sag + B->tol))
					st = bo_crossings(B, P, k, &B->p[j], 0);
		}
		/* where the two faces touch, their cuts cross one another, or one crosses itself */
		for (j = i; j < B->np && P->nf == 2 && st == QAWS_STATUS_OK; j++)
			if (!B->p[j].side && B->p[j].nf == 2 && B->p[j].face[0] == P->face[0] && B->p[j].face[1] == P->face[1])
				st = bo_crossings(B, P, 0, &B->p[j], 0);
	}
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
		for (k = 0; k < 2 && st == QAWS_STATUS_OK && !B->p[i].side; k++)
		{
			bo_point(B, &B->p[i], 0, k ? B->p[i].t1 : B->p[i].t0, x, NULL);
			st = bo_vertex(B, x, NULL);
		}
	return st;
}

static qaws_status bo_split_at(bo_path* P, double t, unsigned int v)
{
	double const eps = 1e-7 * (P->t1 - P->t0);
	unsigned int i;
	for (i = 0; i < P->nsp; i++)
		if (fabs(P->sp[i].t - t) <= eps)
			return QAWS_STATUS_OK;
	if (P->nsp == P->capsp && !bo_grow((void**)&P->sp, &P->capsp, sizeof *P->sp))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = P->nsp++; i > 0 && P->sp[i - 1].t > t; i--)
		P->sp[i] = P->sp[i - 1];
	P->sp[i].t = t, P->sp[i].v = v;
	return QAWS_STATUS_OK;
}

/* every vertex on the path splits it */
static qaws_status bo_split_path(bo* B, bo_path* P)
{
	unsigned int v, i, k;
	double x[3], d[2] = { HUGE_VAL, HUGE_VAL };
	unsigned int at[2] = { 0, 0 };
	qaws_status st;
	for (k = 0; k < 2; k++)
	{
		bo_point(B, P, 0, k ? P->t1 : P->t0, x, NULL);
		for (v = 0; v < B->nv; v++)
			if (bo_dist(B->v + 3 * (size_t)v, x) < d[k])
				d[k] = bo_dist(B->v + 3 * (size_t)v, x), at[k] = v;
	}
	st = bo_split_at(P, P->t0, at[0]);
	if (st == QAWS_STATUS_OK)
		st = bo_split_at(P, P->t1, at[1]);
	if (P->point)
		return st;
	for (v = 0; v < B->nv && st == QAWS_STATUS_OK; v++)
	{
		double const* q = B->v + 3 * (size_t)v;
		if (!bo_boxes(q, q, P->lo, P->hi, B->tol + P->sag))
			continue;
		for (i = 0; i + 1 < P->n && st == QAWS_STATUS_OK; i++)
		{
			double s, t, y[3];
			if (bo_chord(P, i, q, &s) > B->tol + P->sag)
				continue;
			t = P->t[i] + s * (P->t[i + 1] - P->t[i]);
			if (bo_slide(B, P, P->t0, P->t1, q, &t) > B->tol)
				continue;
			/* (within the tolerance of an end that is this vertex: the end) */
			for (k = 0; k < 2; k++)
				if (at[k] == v)
				{
					double const te = k ? P->t1 : P->t0;
					bo_point(B, P, 0, 0.5 * (t + te), y, NULL);
					if (bo_dist(y, q) <= 2 * B->tol)
						t = te;
				}
			/* (one place of the path, found from two of its chords) */
			for (k = 0; k < P->nsp; k++)
				if (P->sp[k].v == v)
				{
					bo_point(B, P, 0, 0.5 * (t + P->sp[k].t), y, NULL);
					if (bo_dist(y, q) <= 2 * B->tol)
						break;
				}
			if (k == P->nsp)
				st = bo_split_at(P, t, v);
		}
	}
	return st;
}

/* ---- edges and their uses ---- */

/* the edge the path's part [ta, tb] between va and vb is, or a new one; *along 1 when it runs as the part does */
static qaws_status bo_edge_of(bo* B, unsigned int path, double ta, double tb, unsigned int va, unsigned int vb, unsigned int* out, int* along)
{
	unsigned int const low = va < vb ? va : vb;
	bo_path const* P = &B->p[path];
	double x[3], d[3];
	unsigned int i;
	bo_edge* e;
	bo_point(B, P, 0, 0.5 * (ta + tb), x, d);
	for (i = B->vhead[low]; i != BO_NONE; i = B->e[i].next)
	{
		double t, y[3], g[3];
		e = &B->e[i];
		if (!((e->va == va && e->vb == vb) || (e->va == vb && e->vb == va)))
			continue;
		if (bo_near(B, &B->p[e->path], e->ta, e->tb, x, &t) > 2 * B->tol)
			continue;
		bo_point(B, &B->p[e->path], 0, t, y, g);
		*out = i;
		*along = bo_dot(d, g) > 0;
		return QAWS_STATUS_OK;
	}
	if (!BO_ROOM(B, e, ne, cape))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	e = &B->e[B->ne];
	e->va = va, e->vb = vb, e->path = path, e->ta = ta, e->tb = tb, e->dropped = 0;
	e->next = B->vhead[low];
	B->vhead[low] = B->ne;
	*out = B->ne++;
	*along = 1;
	return QAWS_STATUS_OK;
}

static qaws_status bo_add_use(bo* B, unsigned int path, unsigned int slot, bo_split const* s, unsigned int edge, int along)
{
	bo_path const* P = &B->p[path];
	bo_use* u;
	if (!BO_ROOM(B, u, nu, capu))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	u = &B->u[B->nu++];
	memset(u, 0, sizeof *u);
	u->face = P->face[slot], u->path = path, u->slot = slot;
	u->ta = s[0].t, u->tb = s[1].t, u->va = s[0].v, u->vb = s[1].v;
	u->edge = edge, u->along = along;
	u->side = P->side, u->sense = P->sense;
	if (!P->side)
		B->f[u->face].cut = 1;
	return QAWS_STATUS_OK;
}

/* a face's use of an edge: as a side, as a cut */
static int bo_used(bo const* B, unsigned int face, unsigned int edge, int* cut)
{
	unsigned int i;
	int side = 0;
	*cut = 0;
	for (i = 0; i < B->nu; i++)
		if (B->u[i].face == face && B->u[i].edge == edge)
		{
			if (B->u[i].side)
				side = 1;
			else
				*cut = 1;
		}
	return side;
}

static qaws_status bo_edges(bo* B)
{
	unsigned int i, j, k, e = 0;
	int along = 1, cut;
	qaws_status st = QAWS_STATUS_OK;
	B->vhead = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->nv + 1));
	if (!B->vhead)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memset(B->vhead, 0xFF, sizeof(unsigned int) * ((size_t)B->nv + 1));
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
		st = bo_split_path(B, &B->p[i]);
	/* the sides first: a cut along one is that side */
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
		for (j = 0; B->p[i].side && !B->p[i].point && j + 1 < B->p[i].nsp && st == QAWS_STATUS_OK; j++)
		{
			bo_split const s[2] = { B->p[i].sp[j], B->p[i].sp[j + 1] };
			st = bo_edge_of(B, i, s[0].t, s[1].t, s[0].v, s[1].v, &e, &along);
			if (st == QAWS_STATUS_OK)
				st = bo_add_use(B, i, 0, s, e, along);
		}
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
		for (j = 0; !B->p[i].side && j + 1 < B->p[i].nsp && st == QAWS_STATUS_OK; j++)
		{
			bo_path const* P = &B->p[i];
			bo_split const s[2] = { P->sp[j], P->sp[j + 1] };
			double const tm = 0.5 * (s[0].t + s[1].t);
			int side[2] = { 0, 0 }, had[2] = { 0, 0 }, in = 1;
			double x[3], y[3];
			bo_point(B, P, 0, tm, x, NULL);
			bo_point(B, P, 0, s[0].t + 0.25 * (s[1].t - s[0].t), y, NULL);
			if (s[0].v == s[1].v && bo_dist(x, B->v + 3 * (size_t)s[0].v) <= 4 * B->tol && bo_dist(y, B->v + 3 * (size_t)s[0].v) <= 4 * B->tol)
				continue;
			st = bo_edge_of(B, i, s[0].t, s[1].t, s[0].v, s[1].v, &e, &along);
			P = &B->p[i];
			for (k = 0; k < P->nf && st == QAWS_STATUS_OK; k++)
			{
				double uv[2];
				side[k] = bo_used(B, P->face[k], e, &cut);
				had[k] = cut;
				bo_uv(P->c[k], tm, uv, NULL);
				in = in && (side[k] || cut || bo_inside(B, P->face[k], uv));
			}
			for (k = 0; k < B->p[i].nf && in && st == QAWS_STATUS_OK; k++)
				if (!side[k] && !had[k])
					st = bo_add_use(B, i, k, s, e, along);
		}
	return st;
}

/* the poles' sides: split where the face's other uses end on them, on (u, v) */
static qaws_status bo_poles(bo* B)
{
	unsigned int i, j, k, nu = B->nu;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
	{
		bo_path* P = &B->p[i];
		if (!P->side || !P->point)
			continue;
		for (j = 0; j < nu && st == QAWS_STATUS_OK; j++)
		{
			bo_use const* u = &B->u[j];
			for (k = 0; k < 2 && u->face == P->face[0] && st == QAWS_STATUS_OK; k++)
			{
				double uv[2], a[2], b[2], e[2], s, l;
				if ((k ? u->vb : u->va) != P->sp[0].v)
					continue;
				bo_uv(B->p[u->path].c[u->slot], k ? u->tb : u->ta, uv, NULL);
				bo_uv(P->c[0], P->t0, a, NULL), bo_uv(P->c[0], P->t1, b, NULL);
				e[0] = b[0] - a[0], e[1] = b[1] - a[1];
				l = e[0] * e[0] + e[1] * e[1];
				s = ((uv[0] - a[0]) * e[0] + (uv[1] - a[1]) * e[1]) / l;
				if (fmin(s, 1 - s) > fmax(1e-6, BO_EPS) && fabs((uv[0] - a[0]) * e[1] - (uv[1] - a[1]) * e[0]) <= 1e-3 * l)
					st = bo_split_at(P, P->t0 + s * (P->t1 - P->t0), P->sp[0].v);
			}
		}
		for (j = 0; j + 1 < P->nsp && st == QAWS_STATUS_OK; j++)
			st = bo_add_use(B, i, 0, P->sp + j, BO_NONE, 1);
	}
	return st;
}

/* each edge's uses */
static qaws_status bo_index(bo* B)
{
	unsigned int i;
	qaws_internal_free(B->efirst);
	qaws_internal_free(B->euse);
	B->efirst = (unsigned int*)qaws_internal_zalloc((size_t)B->ne + 2, sizeof(unsigned int));
	B->euse = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->nu + 1));
	if (!B->efirst || !B->euse)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < B->nu; i++)
		if (B->u[i].edge != BO_NONE && !B->u[i].gone)
			B->efirst[B->u[i].edge + 2]++;
	for (i = 0; i < B->ne; i++)
		B->efirst[i + 2] += B->efirst[i + 1];
	for (i = 0; i < B->nu; i++)
		if (B->u[i].edge != BO_NONE && !B->u[i].gone)
			B->euse[B->efirst[B->u[i].edge + 1]++] = i;
	return QAWS_STATUS_OK;
}

/* every edge the operand's sides make has two of them, running opposite ways about the outward normals */
static int bo_closed(bo const* B, unsigned int solid)
{
	unsigned int i, j;
	for (i = 0; i < B->ne; i++)
	{
		unsigned int n = 0;
		int sum = 0;
		for (j = B->efirst[i]; j < B->efirst[i + 1]; j++)
		{
			bo_use const* u = &B->u[B->euse[j]];
			if (!u->side || B->f[u->face].solid != solid)
				continue;
			n++;
			sum += ((u->sense == u->along) != B->f[u->face].rev) ? 1 : -1;
		}
		if (n && (n != 2 || sum != 0))
			return 0;
	}
	return 1;
}

/* ---- the faces' pieces ---- */

typedef struct bo_tip                  /* a use's end at a node */
{
	unsigned int use, node;            /* the use's place in the face's list */
	int end;                           /* 0: at ta, 1: at tb */
	double angle;
} bo_tip;

typedef struct bo_walk
{
	unsigned int* list;                /* the face's uses */
	unsigned int m;
	unsigned int* off;                 /* m + 1: their samples in xy */
	double* xy;                        /* (u, v) over the domain's widths */
	bo_tip* tip;                       /* 2 m, by node, then angle */
	unsigned int* at;                  /* 2 m: where use i's end e stands in tip */
	double* nd;                        /* the nodes */
	unsigned int* nv;
	unsigned int nn;
} bo_walk;

static void bo_walk_free(bo_walk* W)
{
	qaws_internal_free(W->list);
	qaws_internal_free(W->off);
	qaws_internal_free(W->xy);
	qaws_internal_free(W->tip);
	qaws_internal_free(W->at);
	qaws_internal_free(W->nd);
	qaws_internal_free(W->nv);
}

/* the use's samples over the domain's widths */
static unsigned int bo_draw(bo const* B, bo_use const* u, double* o)
{
	bo_path const* P = &B->p[u->path];
	bo_face const* f = &B->f[u->face];
	unsigned int i, n = 0, k, in = 0;
	double const w = f->hi[0] - f->lo[0], h = f->hi[1] - f->lo[1], eps = 1e-6 * (u->tb - u->ta);
	double t = u->ta, uv[2];
	for (i = 0; i < P->n; i++)
		in += P->t[i] > u->ta + eps && P->t[i] < u->tb - eps;
	for (i = 0, k = 0;;)
	{
		bo_uv(P->c[u->slot], t, uv, NULL);
		if (o)
			o[2 * n] = (uv[0] - f->lo[0]) / w, o[2 * n + 1] = (uv[1] - f->lo[1]) / h;
		n++;
		if (t >= u->tb)
			break;
		if (in < 7)
			t = ++k >= 8 ? u->tb : u->ta + (u->tb - u->ta) * k / 8;
		else
		{
			while (i < P->n && P->t[i] <= u->ta + eps)
				i++;
			t = i < P->n && P->t[i] < u->tb - eps ? P->t[i] : u->tb;
			i++;
		}
	}
	return n;
}

static int bo_tip_less(bo_tip const* a, bo_tip const* b)
{
	return a->node != b->node ? a->node < b->node : a->angle < b->angle;
}

/* the face's uses drawn, their ends gathered into nodes and turned round them */
static qaws_status bo_walk_make(bo* B, unsigned int face, bo_walk* W)
{
	unsigned int i, j, k, m = 0, total = 0;
	double const eps = QAWS_SCALAR_IS_FLOAT ? 3e-3 : 1e-4;
	double* reach;
	memset(W, 0, sizeof *W);
	for (i = 0; i < B->nu; i++)
		if (B->u[i].face == face && !B->u[i].gone)
			m++, total += bo_draw(B, &B->u[i], NULL);
	W->list = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)m + 1));
	W->off = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)m + 1));
	W->xy = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 2, (size_t)total + 1));
	W->tip = (bo_tip*)qaws_internal_malloc(qaws_internal_mul2(sizeof(bo_tip), 2 * (size_t)m + 1));
	W->at = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), 2 * (size_t)m + 1));
	W->nd = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double) * 3, 2 * (size_t)m + 1));
	W->nv = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), 2 * (size_t)m + 1));
	if (!W->list || !W->off || !W->xy || !W->tip || !W->at || !W->nd || !W->nv)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	W->off[0] = 0;
	for (i = 0; i < B->nu; i++)
		if (B->u[i].face == face && !B->u[i].gone)
		{
			W->list[W->m] = i;
			W->off[W->m + 1] = W->off[W->m] + bo_draw(B, &B->u[i], W->xy + 2 * (size_t)W->off[W->m]);
			W->m++;
		}
	for (i = 0; i < m; i++)
		for (k = 0; k < 2; k++)
		{
			double const* q = W->xy + 2 * (size_t)(k ? W->off[i + 1] - 1 : W->off[i]);
			unsigned int const v = k ? B->u[W->list[i]].vb : B->u[W->list[i]].va;
			for (j = 0; j < W->nn; j++)
				if (W->nv[j] == v && fabs(W->nd[2 * j] - q[0]) <= eps && fabs(W->nd[2 * j + 1] - q[1]) <= eps)
					break;
			if (j == W->nn)
				W->nv[j] = v, W->nd[2 * j] = q[0], W->nd[2 * j + 1] = q[1], W->nn++;
			W->tip[2 * i + k].use = i, W->tip[2 * i + k].end = (int)k, W->tip[2 * i + k].node = j;
		}
	/* a tip's direction: where it leaves a circle about the node half as wide as the shortest use there reaches, so
	   that uses tangent there are told apart */
	reach = W->nd + 2 * (size_t)W->nn;
	for (j = 0; j < W->nn; j++)
		reach[j] = HUGE_VAL;
	for (i = 0; i < 2 * m; i++)
	{
		bo_tip* t = &W->tip[i];
		double const* q = W->xy + 2 * (size_t)W->off[t->use];
		unsigned int const n = W->off[t->use + 1] - W->off[t->use];
		double const* o = q + (t->end ? 2 * (size_t)(n - 1) : 0);
		double far = 0;
		for (j = 0; j < n; j++)
			far = fmax(far, hypot(q[2 * j] - o[0], q[2 * j + 1] - o[1]));
		reach[t->node] = fmin(reach[t->node], 0.5 * far);
	}
	for (i = 0; i < 2 * m; i++)
	{
		bo_tip* t = &W->tip[i];
		double const* q = W->xy + 2 * (size_t)W->off[t->use];
		unsigned int const n = W->off[t->use + 1] - W->off[t->use];
		double const* o = q + (t->end ? 2 * (size_t)(n - 1) : 0);
		double const r = reach[t->node];
		double px = o[0], py = o[1], pd = 0;
		for (j = 1; j < n; j++)
		{
			double const* c = q + 2 * (size_t)(t->end ? n - 1 - j : j);
			double const d = hypot(c[0] - o[0], c[1] - o[1]);
			if (d >= r || j + 1 == n)
			{
				double const s = d > pd ? bo_clamp((r - pd) / (d - pd), 0, 1) : 1;
				px += s * (c[0] - px), py += s * (c[1] - py);
				break;
			}
			px = c[0], py = c[1], pd = d;
		}
		t->angle = atan2(py - o[1], px - o[0]);
	}
	for (i = 1; i < 2 * m; i++)
	{
		bo_tip const t = W->tip[i];
		for (j = i; j > 0 && bo_tip_less(&t, &W->tip[j - 1]); j--)
			W->tip[j] = W->tip[j - 1];
		W->tip[j] = t;
	}
	for (i = 0; i < 2 * m; i++)
		W->at[2 * W->tip[i].use + (unsigned int)W->tip[i].end] = i;
	return QAWS_STATUS_OK;
}

/* cuts ending inside the face, where nothing else does, do not split it */
static int bo_prune(bo* B, bo_walk const* W)
{
	unsigned int i, j, any = 0;
	for (i = 0; i < 2 * W->m; i++)
	{
		bo_tip const* t = &W->tip[i];
		int const alone = (i == 0 || W->tip[i - 1].node != t->node) && (i + 1 == 2 * W->m || W->tip[i + 1].node != t->node);
		if (alone && !B->u[W->list[t->use]].side)
			B->u[W->list[t->use]].gone = 1, any = 1;
	}
	/* two sides leaving a corner in one direction are one edge for a while: nothing is between them */
	for (i = 0; i < W->m; i++)
		for (j = 0; j < i; j++)
		{
			bo_use *a = &B->u[W->list[i]], *b = &B->u[W->list[j]];
			if (a->side && b->side && !a->gone && !b->gone && a->edge != BO_NONE && a->edge == b->edge && (a->along == a->sense) != (b->along == b->sense)
				&& W->tip[W->at[2 * i]].node == W->tip[W->at[2 * j + (a->along == b->along ? 0 : 1)]].node
				&& W->tip[W->at[2 * i + 1]].node == W->tip[W->at[2 * j + (a->along == b->along ? 1 : 0)]].node)
				a->gone = b->gone = 1, any = 1;
		}
	return (int)any;
}

/* the area a loop's samples go round, counter-clockwise positive, or whether they hold q (even-odd) */
static double bo_loop_area(bo const* B, bo_walk const* W, bo_loop const* L, double const* q, int* in)
{
	double a = 0, px = 0, py = 0;
	unsigned int i, j, c = 0, turn;
	for (turn = 0; turn < 2; turn++)       /* (the second time only its first point, closing it) */
		for (i = 0; i < L->count; i++)
		{
			bo_half const* h = &B->h[L->first + i];
			double const* p = W->xy + 2 * (size_t)W->off[h->use];
			unsigned int const n = W->off[h->use + 1] - W->off[h->use];
			for (j = 0; j < n; j++)
			{
				double const* s = p + 2 * (size_t)(h->fwd ? j : n - 1 - j);
				if (c++)
				{
					a += 0.5 * (px * s[1] - py * s[0]);
					if (q && (py <= q[1]) != (s[1] <= q[1]) && q[0] < px + (q[1] - py) * (s[0] - px) / (s[1] - py))
						*in = !*in;
				}
				px = s[0], py = s[1];
				if (turn)
					return a;
			}
		}
	return a;
}

/* the least square distance from q to the loops l0 .. l1, or something below least */
static double bo_clear_of(bo const* B, bo_walk const* W, unsigned int l0, unsigned int l1, double const* q, double least)
{
	double d = HUGE_VAL;
	unsigned int i, j, l;
	for (l = l0; l < l1; l++)
		for (i = 0; i < B->l[l].count; i++)
		{
			unsigned int const u = B->h[B->l[l].first + i].use;
			for (j = W->off[u]; j + 1 < W->off[u + 1] && d > least; j++)
			{
				double const* a = W->xy + 2 * (size_t)j;
				double const e[2] = { a[2] - a[0], a[3] - a[1] }, w[2] = { q[0] - a[0], q[1] - a[1] }, n = e[0] * e[0] + e[1] * e[1];
				double const t = n > 0 ? bo_clamp((w[0] * e[0] + w[1] * e[1]) / n, 0, 1) : 0;
				d = fmin(d, (w[0] - t * e[0]) * (w[0] - t * e[0]) + (w[1] - t * e[1]) * (w[1] - t * e[1]));
			}
		}
	return d;
}

/* a point well inside the piece: of the middles of the stretches of a few lines across its loops l0 .. l1, the one
   farthest from them */
static qaws_status bo_inner(bo const* B, bo_walk const* W, unsigned int l0, unsigned int l1, double* out)
{
	double lo = HUGE_VAL, hi = -HUGE_VAL, best = -1, *xs;
	unsigned int i, j, l, r, m, total = 0;
	for (l = l0; l < l1; l++)
		for (i = 0; i < B->l[l].count; i++)
		{
			unsigned int const u = B->h[B->l[l].first + i].use;
			total += W->off[u + 1] - W->off[u];
			for (j = W->off[u]; j < W->off[u + 1]; j++)
				lo = fmin(lo, W->xy[2 * (size_t)j + 1]), hi = fmax(hi, W->xy[2 * (size_t)j + 1]);
		}
	xs = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)total + 1));
	if (!xs)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (r = 1; r < 8; r++)
	{
		double const y = lo + (hi - lo) * (r / 8.0 + 1e-5);
		m = 0;
		for (l = l0; l < l1; l++)
			for (i = 0; i < B->l[l].count; i++)
			{
				unsigned int const u = B->h[B->l[l].first + i].use;
				for (j = W->off[u]; j + 1 < W->off[u + 1]; j++)
				{
					double const *p = W->xy + 2 * (size_t)j, *q = p + 2;
					if ((p[1] <= y) != (q[1] <= y))
						xs[m++] = p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1]);
				}
			}
		for (i = 1; i < m; i++)
		{
			double const t = xs[i];
			for (j = i; j > 0 && xs[j - 1] > t; j--)
				xs[j] = xs[j - 1];
			xs[j] = t;
		}
		for (i = 0; i + 1 < m; i += 2)
		{
			double const q[2] = { 0.5 * (xs[i] + xs[i + 1]), y }, d = bo_clear_of(B, W, l0, l1, q, best);
			if (d > best)
				best = d, out[0] = q[0], out[1] = q[1];
		}
	}
	qaws_internal_free(xs);
	return QAWS_STATUS_OK;
}

/* the face walked: its loops, the holes with the loop they lie in, a piece each outer loop */
static qaws_status bo_pieces_of(bo* B, unsigned int face)
{
	bo_walk W;
	bo_face const* f = &B->f[face];
	unsigned char* done = NULL;
	unsigned int i, l, k, l0 = B->nl, nl;
	bo_loop* sorted = NULL;
	double* area = NULL;
	qaws_status st;
	for (;;)
	{
		st = bo_walk_make(B, face, &W);
		if (st != QAWS_STATUS_OK || !bo_prune(B, &W))
			break;
		bo_walk_free(&W);
	}
	if (st != QAWS_STATUS_OK)
		goto done;
	done = (unsigned char*)qaws_internal_zalloc(2 * (size_t)W.m + 1, 1);
	if (!done)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < 2 * W.m && st == QAWS_STATUS_OK; i++)
	{
		unsigned int u = i / 2;
		int fwd = !(i % 2);
		bo_use const* U = &B->u[W.list[u]];
		bo_loop* L;
		if (done[i] || (U->side && U->sense != fwd))
			continue;
		if (!BO_ROOM(B, l, nl, capl))
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		L = &B->l[B->nl++];
		L->first = B->nh, L->count = 0, L->piece = BO_NONE;
		for (;;)
		{
			unsigned int at, node, j;
			if (done[2 * u + (fwd ? 0 : 1)])
				break;
			done[2 * u + (fwd ? 0 : 1)] = 1;
			if (!BO_ROOM(B, h, nh, caph))
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			B->h[B->nh].use = u, B->h[B->nh].fwd = fwd;
			B->nh++;
			B->l[B->nl - 1].count++;
			/* at its far end, the next use clockwise from it: the face stays on the left */
			at = W.at[2 * u + (fwd ? 1 : 0)];
			node = W.tip[at].node;
			if (at > 0 && W.tip[at - 1].node == node)
				j = at - 1;
			else
				for (j = at; j + 1 < 2 * W.m && W.tip[j + 1].node == node; j++)
					;
			u = W.tip[j].use, fwd = W.tip[j].end == 0;
			U = &B->u[W.list[u]];
			if (U->side && U->sense != fwd)
			{
				st = QAWS_STATUS_INVALID_TOPOLOGY;
				break;
			}
		}
		if (st == QAWS_STATUS_OK && 2 * u + (fwd ? 0u : 1u) != i)
			st = QAWS_STATUS_INVALID_TOPOLOGY;
	}
	nl = B->nl - l0;
	area = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)nl + 1));
	sorted = (bo_loop*)qaws_internal_malloc(qaws_internal_mul2(sizeof(bo_loop), (size_t)nl + 1));
	if (st == QAWS_STATUS_OK && (!area || !sorted))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (l = 0; l < nl && st == QAWS_STATUS_OK; l++)
	{
		area[l] = bo_loop_area(B, &W, &B->l[l0 + l], NULL, NULL);
		if (area[l] > 0)
		{
			if (!BO_ROOM(B, q, nq, capq))
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
			{
				memset(&B->q[B->nq], 0, sizeof *B->q);
				B->q[B->nq].face = face;
				B->l[l0 + l].piece = B->nq++;
			}
		}
	}
	for (l = 0; l < nl && st == QAWS_STATUS_OK; l++)
		if (!(area[l] > 0))
		{
			/* the smallest outer loop round it, by a point a hair to the left of the middle of its first use: the piece
			   inside the hole, going round the same way back, does not hold it */
			bo_half const* h = &B->h[B->l[l0 + l].first];
			double const* p = W.xy + 2 * (size_t)((W.off[h->use] + W.off[h->use + 1]) / 2 - 1);
			double const g = (h->fwd ? 1 : -1) * (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-8) / fmax(hypot(p[2] - p[0], p[3] - p[1]), 1e-300);
			double const q[2] = { 0.5 * (p[0] + p[2]) - g * (p[3] - p[1]), 0.5 * (p[1] + p[3]) + g * (p[2] - p[0]) };
			double best = HUGE_VAL;
			for (k = 0; k < nl; k++)
			{
				int in = 0;
				if (!(area[k] > 0) || area[k] >= best)
					continue;
				bo_loop_area(B, &W, &B->l[l0 + k], q, &in);
				if (in)
					best = area[k], B->l[l0 + l].piece = B->l[l0 + k].piece;
			}
			if (B->l[l0 + l].piece == BO_NONE)
			{
				st = QAWS_STATUS_INVALID_TOPOLOGY;
			}
		}
	/* the loops by piece, the outer one first */
	if (st == QAWS_STATUS_OK && nl)
	{
		unsigned int n = 0, p, first = B->l[l0].piece;
		int out;
		for (l = 0; l < nl; l++)
			first = B->l[l0 + l].piece < first ? B->l[l0 + l].piece : first;
		for (p = first; p < B->nq; p++)
			for (out = 1; out >= 0; out--)
				for (l = 0; l < nl; l++)
					if (B->l[l0 + l].piece == p && (area[l] > 0) == out)
						sorted[n++] = B->l[l0 + l];
		memcpy(B->l + l0, sorted, sizeof(bo_loop) * nl);
		for (l = 0; l < nl && st == QAWS_STATUS_OK; l = k)
		{
			bo_piece* q = &B->q[B->l[l0 + l].piece];
			for (k = l; k < nl && B->l[l0 + k].piece == B->l[l0 + l].piece; k++)
				;
			st = bo_inner(B, &W, l0 + l, l0 + k, q->in);
			q->in[0] = f->lo[0] + q->in[0] * (f->hi[0] - f->lo[0]);
			q->in[1] = f->lo[1] + q->in[1] * (f->hi[1] - f->lo[1]);
		}
	}
	/* the halves by the arrangement's uses, not the face's list */
	if (st == QAWS_STATUS_OK && nl)
		for (l = 0; l < nl; l++)
			for (i = 0; i < B->l[l0 + l].count; i++)
				B->h[B->l[l0 + l].first + i].use = W.list[B->h[B->l[l0 + l].first + i].use];
done:
	bo_walk_free(&W);
	qaws_internal_free(done);
	qaws_internal_free(area);
	qaws_internal_free(sorted);
	return st;
}

/* ---- inside or outside the other operand ---- */

static unsigned int bo_root(unsigned int* g, unsigned int i)
{
	while (g[i] != i)
		i = g[i] = g[g[i]];
	return i;
}

/* the face of the operand x lies on, into *on: 0 none, else BO_ON_SAME or BO_ON_OPPOSITE by n and that face's outward normal */
static int bo_on(bo const* B, unsigned int solid, double const* x, double const* n, unsigned int* on)
{
	unsigned int i;
	for (i = 0; i < B->nf; i++)
	{
		bo_face const* f = &B->f[i];
		double uv[2], m[3];
		if (f->solid != solid || !bo_boxes(x, x, f->blo, f->bhi, B->tol) || bo_closest_in(f, x, 1, uv) > 4 * B->tol || !bo_inside(B, i, uv))
			continue;
		bo_outward(f, uv, m);
		*on = i;
		return bo_dot(m, n) > 0 ? BO_ON_SAME : BO_ON_OPPOSITE;
	}
	return 0;
}

/* f, at uv lying on y's base, only touches it there: some way from it they part. x: that point of f then */
static int bo_parts(bo const* B, bo_face const* f, double const* uv, bo_face const* y, double* x)
{
	double i;
	unsigned int j, k;
	/* (short steps first: they stay in thin pieces) */
	for (i = 0.25; i <= 8; i *= 2)
		for (j = 0; j < 4; j++)
		{
			double a[2][3], z[3], w[2], q[2];
			bo_at(f, uv[0], uv[1], z, a[0], a[1]);
			k = j / 2;
			w[0] = uv[0], w[1] = uv[1];
			w[k] += (j % 2 ? -1.0 : 1.0) * i * sqrt(B->tol * B->ext) / fmax(sqrt(bo_dot(a[k], a[k])), 1e-3 * B->ext);
			if (w[k] <= f->lo[k] || w[k] >= f->hi[k])
				continue;
			bo_at(f, w[0], w[1], z, NULL, NULL);
			if (bo_closest(y, z, q) > 4 * B->tol)
			{
				/* (past y's end: that is not leaving it) */
				if ((y->per[0] <= 0 && (q[0] <= y->lo[0] || q[0] >= y->hi[0])) || (y->per[1] <= 0 && (q[1] <= y->lo[1] || q[1] >= y->hi[1])))
					continue;
				memcpy(x, z, sizeof z);
				return 1;
			}
		}
	return 0;
}

/* the side of an open sheet x is on: by its nearest point */
static int bo_beside(bo const* B, unsigned int solid, double const* x)
{
	double best = HUGE_VAL, side = 1;
	unsigned int i, k;
	for (i = 0; i < B->nf; i++)
	{
		bo_face const* f = &B->f[i];
		double uv[2], m[3], y[3], r[3], d;
		if (f->solid != solid)
			continue;
		d = bo_closest_in(f, x, 1, uv);
		if (d >= best)
			continue;
		best = d;
		bo_at(f, uv[0], uv[1], y, NULL, NULL);
		bo_outward(f, uv, m);
		for (k = 0; k < 3; k++)
			r[k] = x[k] - y[k];
		side = bo_dot(m, r);
	}
	return side > 0 ? BO_OUT : BO_IN;
}

/* inside or outside a closed operand by the first face a ray from x meets, the most of a few rays */
static qaws_status bo_cast(bo const* B, qaws_surface_set** set, qaws_surface const*** bases, unsigned int solid, double const* x, int* cls)
{
	static double const dir[5][3] = { { 0.8017, 0.2673, 0.5345 }, { -0.3511, 0.8528, 0.3863 }, { 0.2182, -0.4364, 0.8729 }, { -0.6172, -0.7715, 0.1543 },
		{ 0.1690, 0.5071, -0.8452 } };
	unsigned int i, r, in = 0, out = 0;
	qaws_status st = QAWS_STATUS_OK;
	if (!*set)
	{
		qaws_surface_batch_desc d;
		*bases = (qaws_surface const**)qaws_internal_zalloc((size_t)B->nbase[solid] + 1, sizeof(qaws_surface const*));
		if (!*bases)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < B->nf; i++)
			if (B->f[i].solid == solid)
				(*bases)[B->f[i].base_id] = B->f[i].base;
		memset(&d, 0, sizeof d);
		d.surfaces = *bases, d.surface_count = B->nbase[solid];
		st = qaws_surface_set_create(set, &d);
		if (st != QAWS_STATUS_OK)
			return st;
	}
	for (r = 0; r < 5 && in < 2 && out < 2 && st == QAWS_STATUS_OK; r++)
	{
		double o[3];
		unsigned int step;
		int told = 0;
		memcpy(o, x, sizeof o);
		for (step = 0; step < 256 && !told; step++)
		{
			qaws_surface_ray_hit h;
			qaws_scalar po[3], pd[3];
			unsigned int k;
			for (k = 0; k < 3; k++)
				po[k] = (qaws_scalar)o[k], pd[k] = (qaws_scalar)dir[r][k];
			memset(&h, 0, sizeof h);
			st = qaws_surface_set_raycast(&h, NULL, *set, po, pd, 1, QAWS_ZERO);
			if (st != QAWS_STATUS_OK)
				break;
			if (h.surface == QAWS_CURVE_BATCH_NONE)
			{
				told = BO_OUT;
				break;
			}
			for (i = 0; i < B->nf && !told; i++)
			{
				double uv[2], m[3], c;
				if (B->f[i].solid != solid || B->f[i].base_id != h.surface)
					continue;
				uv[0] = (double)h.u, uv[1] = (double)h.v;
				if (!bo_inside(B, i, uv))
					continue;
				bo_outward(&B->f[i], uv, m);
				c = bo_dot(m, dir[r]);
				told = fabs(c) < 0.02 ? -1 : c > 0 ? BO_IN : BO_OUT;
			}
			for (k = 0; k < 3; k++)
				o[k] = (k == 0 ? (double)h.position.x : k == 1 ? (double)h.position.y : (double)h.position.z) + 10 * B->tol * dir[r][k];
		}
		in += told == BO_IN, out += told == BO_OUT;
	}
	*cls = in > out ? BO_IN : BO_OUT;
	return st;
}

/* every piece's class. sheet: the second operand is open */
static qaws_status bo_classify(bo* B, int sheet)
{
	unsigned int* g = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->nq + 1));
	unsigned int* first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->ne + 1));
	double* vote = (double*)qaws_internal_zalloc(2 * (size_t)B->nq + 1, sizeof(double));   /* the most in, the most out */
	qaws_surface_set* set[2] = { NULL, NULL };
	qaws_surface const** bases[2] = { NULL, NULL };
	unsigned int i, j, k, l;
	qaws_status st = QAWS_STATUS_OK;
	if (!g || !first || !vote)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < B->nq; i++)
		g[i] = i;
	for (i = 0; i < B->ne; i++)
		first[i] = BO_NONE;
	/* pieces of one operand meeting where nothing of the other is are one class */
	for (l = 0; l < B->nl; l++)
		for (i = 0; i < B->l[l].count; i++)
		{
			unsigned int const e = B->u[B->h[B->l[l].first + i].use].edge;
			int alone = 1;
			if (e == BO_NONE)
				continue;
			for (j = B->efirst[e]; j < B->efirst[e + 1]; j++)
				alone = alone && B->f[B->u[B->euse[j]].face].solid == B->f[B->q[B->l[l].piece].face].solid;
			if (!alone)
				continue;
			if (first[e] == BO_NONE)
				first[e] = B->l[l].piece;
			else
				g[bo_root(g, B->l[l].piece)] = bo_root(g, first[e]);
		}
	/* a piece leaves a cut on the outer or the inner side of the other operand's face there */
	for (l = 0; l < B->nl; l++)
		for (i = 0; i < B->l[l].count; i++)
		{
			bo_half const* h = &B->h[B->l[l].first + i];
			bo_use const* u = &B->u[h->use];
			bo_face const* f = &B->f[u->face];
			unsigned int const root = bo_root(g, B->l[l].piece);
			double tm = 0.5 * (u->ta + u->tb), x[3], d[3], uv[2], n[3], c[3];
			if (u->edge == BO_NONE)
				continue;
			bo_point(B, &B->p[u->path], u->slot, tm, x, d);
			bo_uv(B->p[u->path].c[u->slot], tm, uv, NULL);
			bo_normal(f, uv, n);
			bo_unit(d);
			bo_cross(c, n, d);
			if (!h->fwd)
				for (k = 0; k < 3; k++)
					c[k] = -c[k];
			for (j = B->efirst[u->edge]; j < B->efirst[u->edge + 1]; j++)
			{
				bo_use const* w = &B->u[B->euse[j]];
				double t = tm, m[3], s;
				if (w->side || B->f[w->face].solid == f->solid)
					continue;
				if (w->path != u->path)
					bo_near(B, &B->p[w->path], w->ta, w->tb, x, &t);
				bo_uv(B->p[w->path].c[w->slot], t, uv, NULL);
				bo_outward(&B->f[w->face], uv, m);
				s = bo_dot(c, m);
				if (s < 0)
					vote[2 * root] = fmax(vote[2 * root], -s);
				else
					vote[2 * root + 1] = fmax(vote[2 * root + 1], s);
			}
		}
	for (i = 0; i < B->nq; i++)
	{
		double const in = vote[2 * i], out = vote[2 * i + 1];
		if (bo_root(g, i) != i)
			continue;
		if (in > 0.05 && out > 0.05)
		{
			st = QAWS_STATUS_INVALID_TOPOLOGY;
			goto done;
		}
		if (fmax(in, out) > 1e-3)
			B->q[i].cls = in > out ? BO_IN : BO_OUT;
	}
	for (i = 0; i < B->nq && st == QAWS_STATUS_OK; i++)
	{
		unsigned int const root = bo_root(g, i), other = 1 - B->f[B->q[i].face].solid;
		bo_piece* q = &B->q[root];
		double x[3], n[3];
		if (q->cls == BO_UNKNOWN)
		{
			bo_at(&B->f[q->face], q->in[0], q->in[1], x, NULL, NULL);
			bo_outward(&B->f[q->face], q->in, n);
			q->cls = bo_on(B, other, x, n, &j);
			if (q->cls && bo_parts(B, &B->f[q->face], q->in, &B->f[j], x))
				q->cls = 0;
			if (!q->cls && other == 1 && sheet)
				q->cls = bo_beside(B, other, x);
			else if (!q->cls)
				st = bo_cast(B, &set[other], &bases[other], other, x, &q->cls);
		}
		B->q[i].cls = q->cls;
		B->nover += q->cls >= BO_ON_SAME;
	}
done:
	for (i = 0; i < 2; i++)
	{
		qaws_surface_set_destroy(set[i]);
		qaws_internal_free((void*)bases[i]);
	}
	qaws_internal_free(g);
	qaws_internal_free(first);
	qaws_internal_free(vote);
	return st;
}

/* ---- the result ---- */

/* an edge's curve in space: by its path's face, even steps of its parameter, more until its middles lie on it */
static qaws_status bo_edge_curve(bo* B, qaws_curve** out, bo_edge const* e)
{
	bo_path const* P = &B->p[e->path];
	qaws_hermite_desc hd;
	qaws_scalar* m = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 6 * (BO_FIT_MAX / 4 + 1));
	unsigned int n, i, k;
	qaws_status st;
	if (!m)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* shortcut: a side with corners along it (one polyline curve) is followed to the last refinement's step, split it at
	   its corners when edges must keep them exactly */
	for (n = 1;; n *= 2)
	{
		double const dt = (e->tb - e->ta) / n;
		double worst = 0, x[3], d[3], px[3] = { 0, 0, 0 }, pd[3] = { 0, 0, 0 };
		for (i = 0; i <= n; i++)
		{
			bo_point(B, P, 0, i == n ? e->tb : e->ta + dt * i, x, d);
			for (k = 0; k < 3; k++)
			{
				d[k] *= dt;
				m[3 * i + k] = (qaws_scalar)x[k], m[3 * (n + 1) + 3 * i + k] = (qaws_scalar)d[k];
			}
			if (i)
				for (k = 1; k < 4; k++)
				{
					double const s = 0.25 * k, h1 = s * s * (3 - 2 * s), g0 = s * (1 - s) * (1 - s), g1 = s * s * (s - 1);
					double y[3], z[3];
					unsigned int q;
					bo_point(B, P, 0, e->ta + dt * (i - 1 + s), y, NULL);
					for (q = 0; q < 3; q++)
						z[q] = (1 - h1) * px[q] + h1 * x[q] + g0 * pd[q] + g1 * d[q];
					worst = fmax(worst, bo_dist(y, z));
				}
			memcpy(px, x, sizeof px), memcpy(pd, d, sizeof pd);
		}
		if (worst <= B->fit || 2 * n > BO_FIT_MAX / 4)
			break;
	}
	memset(&hd, 0, sizeof hd);
	hd.dimension = QAWS_DIMENSION_3D;
	hd.degree = 3;
	hd.points = m, hd.derivatives = m + 3 * (n + 1);
	hd.point_count = hd.derivative_count = n + 1;
	st = qaws_curve_create_hermite(out, &hd);
	qaws_internal_free(m);
	return st;
}

/* the farthest its uses' trims are from an edge: once between every two samples of its path, off the middle (where the
   curves of a crossing were made to meet they are nearest one another), and at its ends */
static void bo_gap(bo* B, unsigned int e)
{
	bo_edge const* E = &B->e[e];
	bo_path const* const P = &B->p[E->path];
	double const ta = E->ta < E->tb ? E->ta : E->tb, tb = E->ta < E->tb ? E->tb : E->ta;
	unsigned int i, j;
	for (j = B->efirst[e]; j < B->efirst[e + 1]; j++)
	{
		bo_use const* u = &B->u[B->euse[j]];
		for (i = 0; i <= P->n && (u->path != E->path || u->slot); i++)
		{
			double const t = i == 0 ? ta : i == P->n ? tb : P->t[i - 1] + 0.382 * (P->t[i] - P->t[i - 1]);
			double x[3], y[3], s = t;
			if (t < ta || t > tb)
				continue;
			bo_point(B, P, 0, t, x, NULL);
			if (u->path != E->path)
				B->gap = fmax(B->gap, bo_near(B, &B->p[u->path], u->ta, u->tb, x, &s));
			else
			{
				bo_point(B, P, u->slot, t, y, NULL);
				B->gap = fmax(B->gap, bo_dist(x, y));
			}
		}
	}
}

/* the kept pieces as a shell; closed: refused unless every edge has its two faces */
static qaws_status bo_build(bo* B, qaws_brep_shell* R, int closed)
{
	unsigned int* em = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->ne + 1));
	unsigned int* vm = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->nv + 1));
	unsigned int l, l1, i, k;
	qaws_status st = QAWS_STATUS_OK;
	if (!em || !vm)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	memset(em, 0xFF, sizeof(unsigned int) * ((size_t)B->ne + 1));
	memset(vm, 0xFF, sizeof(unsigned int) * ((size_t)B->nv + 1));
	for (l = 0; l < B->nl && st == QAWS_STATUS_OK; l = l1)
	{
		bo_piece const* q = &B->q[B->l[l].piece];
		bo_face const* f = &B->f[q->face];
		int const rev = f->rev != (q->keep < 0);
		unsigned int total = 0, ne = 0, nc = 0;
		unsigned int* ids;
		int* turns;
		qaws_curve const** cv;
		qaws_trim_loop* tl;
		qaws_brep_face_desc fd;
		for (l1 = l; l1 < B->nl && B->l[l1].piece == B->l[l].piece; l1++)
			total += B->l[l1].count;
		if (!q->keep)
			continue;
		ids = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), total));
		turns = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), total));
		cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), total));
		tl = (qaws_trim_loop*)qaws_internal_zalloc((size_t)(l1 - l), sizeof(qaws_trim_loop));
		if (!ids || !turns || !cv || !tl)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = l; k < l1 && st == QAWS_STATUS_OK; k++)
		{
			tl[k - l].curves = cv + nc, tl[k - l].curve_count = B->l[k].count, tl[k - l].is_outer = k == l;
			for (i = 0; i < B->l[k].count && st == QAWS_STATUS_OK; i++)
			{
				/* a face turned over lists its loops the other way */
				bo_half const* h = &B->h[B->l[k].first + (rev ? B->l[k].count - 1 - i : i)];
				bo_use const* u = &B->u[h->use];
				int const fwd = h->fwd != rev;
				if (f->cut)
				{
					qaws_curve* c = NULL;
					st = qaws_curve_extract(&c, B->p[u->path].c[u->slot], (qaws_scalar)(fwd ? u->ta : u->tb), (qaws_scalar)(fwd ? u->tb : u->ta));
					if (st == QAWS_STATUS_OK)
						st = qaws_internal_brep_own_curve(R, c);
					cv[nc++] = c;
				}
				if (st != QAWS_STATUS_OK || u->edge == BO_NONE)
					continue;
				if (em[u->edge] == BO_NONE)
				{
					bo_edge const* e = &B->e[u->edge];
					qaws_brep_edge_desc ed;
					qaws_curve* c = NULL;
					unsigned int end;
					for (end = 0; end < 2 && st == QAWS_STATUS_OK; end++)
					{
						unsigned int const v = end ? e->vb : e->va;
						if (vm[v] == BO_NONE)
						{
							qaws_vec3 x;
							x.x = (qaws_scalar)B->v[3 * v], x.y = (qaws_scalar)B->v[3 * v + 1], x.z = (qaws_scalar)B->v[3 * v + 2];
							st = qaws_brep_add_vertex(&vm[v], R, x);
						}
					}
					if (st == QAWS_STATUS_OK)
						st = bo_edge_curve(B, &c, e);
					if (st == QAWS_STATUS_OK)
						st = qaws_internal_brep_own_curve(R, c);
					memset(&ed, 0, sizeof ed);
					ed.v_start = vm[e->va], ed.v_end = vm[e->vb], ed.curve_3d = c;
					if (st == QAWS_STATUS_OK)
						st = qaws_brep_add_edge(&em[u->edge], R, &ed);
					bo_gap(B, u->edge);
				}
				ids[ne] = em[u->edge], turns[ne++] = fwd == u->along ? 1 : -1;
			}
		}
		memset(&fd, 0, sizeof fd);
		fd.surface = f->s;
		fd.is_reversed = rev;
		if (f->cut && st == QAWS_STATUS_OK)
		{
			qaws_surface_trim_desc td;
			qaws_surface* s = NULL;
			memset(&td, 0, sizeof td);
			td.base = f->base, td.loops = tl, td.loop_count = l1 - l;
			st = qaws_surface_create_trimmed(&s, &td);
			if (st == QAWS_STATUS_OK)
				st = qaws_internal_brep_own_surface(R, s);
			fd.surface = s;
		}
		if (st == QAWS_STATUS_OK)
		{
			qaws_brep_face_id id;
			st = qaws_brep_add_face(&id, R, ids, turns, ne, &fd);
			if (st == QAWS_STATUS_INVALID_ARGUMENT)     /* a side of an edge taken twice */
				st = QAWS_STATUS_INVALID_TOPOLOGY;
		}
		qaws_internal_free(ids);
		qaws_internal_free(turns);
		qaws_internal_free((void*)cv);
		qaws_internal_free(tl);
	}
	for (i = 0; i < qaws_brep_get_edge_count(R) && closed && st == QAWS_STATUS_OK; i++)
	{
		qaws_brep_face_id a = BO_NONE, b = BO_NONE;
		qaws_brep_get_edge_faces(&a, &b, R, i);
		if (a == BO_NONE || b == BO_NONE)
		{
			st = QAWS_STATUS_INVALID_TOPOLOGY;
		}
	}
	for (i = 0; i < B->ne; i++)
		if (em[i] != BO_NONE)
		{
			int side = 0;
			for (k = B->efirst[i]; k < B->efirst[i + 1]; k++)
				side |= B->u[B->euse[k]].side;
			B->ncut += !side;
		}
done:
	qaws_internal_free(em);
	qaws_internal_free(vm);
	return st;
}

/* ---- pieces made one ---- */

/* the kept pieces meeting along dropped edges made one, all of a group over one base: their loops joined past those
   edges */
static qaws_status bo_fuse(bo* B)
{
	unsigned int const nq = B->nq, nl = B->nl, nh = B->nh;
	unsigned int* g = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nq + 1));
	unsigned int* next = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nh + 1));
	unsigned int* twin = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nh + 1));
	unsigned int* of = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nh + 1));
	unsigned int* seen = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->ne + 1));
	unsigned char* done = (unsigned char*)qaws_internal_zalloc((size_t)nh + 1, 1);
	unsigned int i, l, q, r;
	qaws_status st = QAWS_STATUS_OK;
	if (!g || !next || !twin || !of || !seen || !done)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < nq; i++)
		g[i] = i;
	memset(seen, 0xFF, sizeof(unsigned int) * ((size_t)B->ne + 1));
	memset(twin, 0xFF, sizeof(unsigned int) * ((size_t)nh + 1));
	for (l = 0; l < nl && st == QAWS_STATUS_OK; l++)
		for (i = 0; i < B->l[l].count; i++)
		{
			unsigned int const h = B->l[l].first + i, e = B->u[B->h[h].use].edge;
			next[h] = B->l[l].first + (i + 1) % B->l[l].count;
			of[h] = B->l[l].piece;
			if (!B->q[of[h]].keep || e == BO_NONE || !B->e[e].dropped)
				continue;
			if (seen[e] == BO_NONE)
				seen[e] = h;
			else if (twin[seen[e]] != BO_NONE)
				st = QAWS_STATUS_INVALID_TOPOLOGY;
			else
			{
				twin[seen[e]] = h, twin[h] = seen[e];
				g[bo_root(g, of[h])] = bo_root(g, of[seen[e]]);
			}
		}
	for (q = 0; q < nq && st == QAWS_STATUS_OK; q++)
	{
		unsigned int const l0 = B->nl;
		unsigned int outer = BO_NONE, any = 0;
		if (!B->q[q].keep || bo_root(g, q) != q)
			continue;
		for (l = 0; l < nl; l++)
			if (bo_root(g, B->l[l].piece) == q)
				for (i = B->l[l].first; i < B->l[l].first + B->l[l].count; i++)
					any |= twin[i] != BO_NONE;
		if (!any)
			continue;
		if (!BO_ROOM(B, q, nq, capq))
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		B->q[B->nq] = B->q[q];
		B->f[B->q[q].face].cut = 1;
		for (l = 0; l < nl && st == QAWS_STATUS_OK; l++)
		{
			if (bo_root(g, B->l[l].piece) != q)
				continue;
			for (i = B->l[l].first; i < B->l[l].first + B->l[l].count && st == QAWS_STATUS_OK; i++)
			{
				unsigned int h = i, guard = 0, k, c;
				double area = 0, px = 0, py = 0;
				if (done[h] || twin[h] != BO_NONE)
					continue;
				if (!BO_ROOM(B, l, nl, capl))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				B->l[B->nl].first = B->nh, B->l[B->nl].count = 0, B->l[B->nl].piece = B->nq;
				B->nl++;
				do
				{
					done[h] = 1;
					if (!BO_ROOM(B, h, nh, caph))
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					B->h[B->nh] = B->h[h];
					B->nh++, B->l[B->nl - 1].count++;
					h = next[h];
					while (twin[h] != BO_NONE && guard++ < nh)
						h = next[twin[h]];
					if (twin[h] != BO_NONE)
						st = QAWS_STATUS_INVALID_TOPOLOGY;
				} while (h != i && !done[h] && st == QAWS_STATUS_OK);
				if (st != QAWS_STATUS_OK)
					break;
				/* the way it goes round */
				for (k = 0, c = 0; k < B->l[B->nl - 1].count && st == QAWS_STATUS_OK; k++)
				{
					bo_half const* t = &B->h[B->l[B->nl - 1].first + k];
					unsigned int const n = bo_draw(B, &B->u[t->use], NULL);
					double* xy = (double*)qaws_internal_malloc(qaws_internal_mul2(2 * sizeof(double), n));
					unsigned int j;
					if (!xy)
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					bo_draw(B, &B->u[t->use], xy);
					for (j = 0; j < n; j++, c++)
					{
						double const* s = xy + 2 * (size_t)(t->fwd ? j : n - 1 - j);
						if (c)
							area += 0.5 * ((px - B->pin[0]) * (s[1] - B->pin[1]) - (py - B->pin[1]) * (s[0] - B->pin[0]));
						else
							B->pin[0] = s[0], B->pin[1] = s[1];
						px = s[0], py = s[1];
					}
					qaws_internal_free(xy);
				}
				if (area > 0)
				{
					if (outer != BO_NONE)
						st = QAWS_STATUS_INVALID_TOPOLOGY;
					outer = B->nl - 1;
				}
			}
		}
		if (st == QAWS_STATUS_OK && outer == BO_NONE)
			st = QAWS_STATUS_INVALID_TOPOLOGY;
		if (st == QAWS_STATUS_OK)
		{
			bo_loop const t = B->l[l0];
			B->l[l0] = B->l[outer], B->l[outer] = t;
		}
		B->nq++;
		for (r = 0; r < nq; r++)
			if (bo_root(g, r) == q)
				B->q[r].alien = 2;             /* gone into the new one */
	}
	for (r = 0; r < nq; r++)
		if (B->q[r].alien == 2)
			B->q[r].keep = 0;
done:
	qaws_internal_free(g);
	qaws_internal_free(next);
	qaws_internal_free(twin);
	qaws_internal_free(of);
	qaws_internal_free(seen);
	qaws_internal_free(done);
	return st;
}

/* an affine face: x = o + u a + v b */
static void bo_affine(bo_face const* f, double* o, double* a, double* b)
{
	double x[3];
	unsigned int k;
	bo_at(f, f->lo[0], f->lo[1], x, a, b);
	for (k = 0; k < 3; k++)
		o[k] = x[k] - f->lo[0] * a[k] - f->lo[1] * b[k];
}

/* a plane's quad in R: the affine face's plane over [lo, hi] of its (u, v), widened by `more` of its size; m the map
   from the face's (u, v) to the new [0, 1]^2 */
static qaws_status bo_plane(qaws_brep_shell* R, bo_face const* f, double const* lo, double const* hi, qaws_surface** out)
{
	qaws_surface_bilinear_desc d;
	double o[3], a[3], b[3], p[4][3];
	unsigned int i, k;
	qaws_status st;
	bo_affine(f, o, a, b);
	for (i = 0; i < 4; i++)
		for (k = 0; k < 3; k++)
			p[i][k] = o[k] + (i % 2 ? hi[0] : lo[0]) * a[k] + (i / 2 ? hi[1] : lo[1]) * b[k];
	d.p00.x = (qaws_scalar)p[0][0], d.p00.y = (qaws_scalar)p[0][1], d.p00.z = (qaws_scalar)p[0][2];
	d.p10.x = (qaws_scalar)p[1][0], d.p10.y = (qaws_scalar)p[1][1], d.p10.z = (qaws_scalar)p[1][2];
	d.p01.x = (qaws_scalar)p[2][0], d.p01.y = (qaws_scalar)p[2][1], d.p01.z = (qaws_scalar)p[2][2];
	d.p11.x = (qaws_scalar)p[3][0], d.p11.y = (qaws_scalar)p[3][1], d.p11.z = (qaws_scalar)p[3][2];
	st = qaws_surface_create_bilinear(out, &d);
	return st == QAWS_STATUS_OK ? qaws_internal_brep_own_surface(R, *out) : st;
}

/* the uses of the kept pieces of group q (g: bo_root's parents) carried onto one plane face made for them */
static qaws_status bo_onto_plane(bo* B, qaws_brep_shell* R, unsigned int* g, unsigned int q)
{
	bo_face const* f0 = &B->f[B->q[q].face];
	double o[3], a[3], b[3], lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL };
	unsigned int l, i, j, k, nf, nu = B->nu;
	int const rev = f0->rev;
	qaws_surface* s = NULL;
	unsigned int* moved;
	qaws_status st = QAWS_STATUS_OK;
	bo_affine(f0, o, a, b);
	for (l = 0; l < B->nl; l++)
		for (i = 0; bo_root(g, B->l[l].piece) == q && B->q[B->l[l].piece].keep && i < B->l[l].count; i++)
		{
			bo_path const* P = &B->p[B->u[B->h[B->l[l].first + i].use].path];
			for (j = 0; j < P->n; j++)
			{
				double r[3], w[2];
				for (k = 0; k < 3; k++)
					r[k] = P->x[3 * (size_t)j + k] - o[k];
				bo_solve2(a, b, r, w);
				for (k = 0; k < 2; k++)
					lo[k] = fmin(lo[k], w[k]), hi[k] = fmax(hi[k], w[k]);
			}
		}
	st = bo_plane(R, f0, lo, hi, &s);
	if (st == QAWS_STATUS_OK)
		st = bo_add_face(B, s, 0, rev);
	if (st != QAWS_STATUS_OK)
		return st;
	nf = B->nf - 1;
	B->f[nf].flat = 1;
	f0 = &B->f[B->q[q].face];
	/* (the new quad's normal is the first face's: the others are turned to it) */
	moved = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nu + 1));
	if (!moved)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memset(moved, 0xFF, sizeof(unsigned int) * ((size_t)nu + 1));
	for (l = 0; l < B->nl && st == QAWS_STATUS_OK; l++)
	{
		unsigned int const piece = B->l[l].piece;
		int flip;
		if (bo_root(g, piece) != q || !B->q[piece].keep)
			continue;
		flip = B->f[B->q[piece].face].rev != rev;      /* its (u, v) turns the other way: its loops do in the new plane */
		for (i = 0; i < B->l[l].count && st == QAWS_STATUS_OK; i++)
		{
			unsigned int const h = B->l[l].first + i, u = B->h[h].use;
			if (moved[u] == BO_NONE)
			{
				bo_use w = B->u[u];
				bo_face const* f = &B->f[w.face];
				double fo[3], fa[3], fb[3], r[3], c0[2], cu[2], cv[2];
				qaws_scalar m[6];
				qaws_curve *part = NULL, *c = NULL;
				bo_affine(f, fo, fa, fb);
				for (k = 0; k < 3; k++)
					r[k] = fo[k] - o[k];
				bo_solve2(a, b, r, c0), bo_solve2(a, b, fa, cu), bo_solve2(a, b, fb, cv);
				for (k = 0; k < 2; k++)
				{
					double const d = 1 / (hi[k] - lo[k]);
					m[3 * k] = (qaws_scalar)(d * cu[k]), m[3 * k + 1] = (qaws_scalar)(d * cv[k]), m[3 * k + 2] = (qaws_scalar)(d * (c0[k] - lo[k]));
				}
				st = qaws_curve_extract(&part, B->p[w.path].c[w.slot], (qaws_scalar)w.ta, (qaws_scalar)w.tb);
				if (st == QAWS_STATUS_OK)
					st = qaws_curve_transform_2d(&c, part, m);
				qaws_curve_destroy(part);
				if (st == QAWS_STATUS_OK)
					st = bo_own(B, c);
				if (st == QAWS_STATUS_OK)
					st = bo_add_path(B, 1, nf, c, 0, NULL, 1, 1);
				if (st == QAWS_STATUS_OK && !BO_ROOM(B, u, nu, capu))
					st = QAWS_STATUS_ALLOCATION_FAILURE;
				if (st != QAWS_STATUS_OK)
					break;
				w.face = nf, w.path = B->np - 1, w.slot = 0, w.ta = B->p[w.path].t0, w.tb = B->p[w.path].t1;
				moved[u] = B->nu;
				B->u[B->nu++] = w;
			}
			B->h[h].use = moved[u];
		}
		if (flip)
			for (i = 0; 2 * i < B->l[l].count; i++)
			{
				bo_half* p = &B->h[B->l[l].first + i];
				bo_half* r = &B->h[B->l[l].first + B->l[l].count - 1 - i];
				bo_half const t = *p;
				*p = *r, *r = t;
				p->fwd = !p->fwd;
				if (p != r)
					r->fwd = !r->fwd;
			}
		B->q[piece].face = nf;
	}
	qaws_internal_free(moved);
	return st;
}

/* two kept edges running straight on from one another at a vertex nothing else meets: made one edge, until none is left */
static qaws_status bo_join_edges(bo* B)
{
	unsigned int v, i, l, k;
	qaws_status st = QAWS_STATUS_OK;
	for (v = 0; v < B->nv && st == QAWS_STATUS_OK; v++)
	{
		unsigned int e[2] = { BO_NONE, BO_NONE }, at[2] = { 0, 0 }, inl[2] = { 0, 0 }, n = 0, more = 0;
		bo_use w[2];
		int ok = 1, same = 0, joined = 1;  /* same: both loops run the same way (one face reversed) */
		unsigned int va = 0, vb = 0;
		/* where a loop runs in along one edge and out along another at v: two loops' places at most */
		for (l = 0; l < B->nl && !more; l++)
			for (i = 0; B->q[B->l[l].piece].keep && i < B->l[l].count; i++)
			{
				bo_half const *h = &B->h[B->l[l].first + i], *g = &B->h[B->l[l].first + (i + 1) % B->l[l].count];
				bo_use const *a = &B->u[h->use], *b = &B->u[g->use];
				if ((h->fwd ? a->vb : a->va) != v)
					continue;
				if (n == 2 || a->edge == BO_NONE || b->edge == BO_NONE || a->edge == b->edge)
				{
					more = 1;
					break;
				}
				if (n == 0)
					e[0] = a->edge, e[1] = b->edge;
				else if (!((e[0] == a->edge && e[1] == b->edge) || (e[0] == b->edge && e[1] == a->edge)))
					more = 1;
				at[n] = i, inl[n++] = l;
			}
		if (more || n != 2)
			continue;
		for (k = 0; k < 2 && ok; k++)
		{
			bo_loop const* L = &B->l[inl[k]];
			bo_half const *h = &B->h[L->first + at[k]], *g = &B->h[L->first + (at[k] + 1) % L->count];
			bo_use const *a = &B->u[h->use], *b = &B->u[g->use];
			w[k] = *a;
			if (a->path == b->path && h->fwd == g->fwd && fabs(h->fwd ? a->tb - b->ta : a->ta - b->tb) <= 1e-7 * (B->p[a->path].t1 - B->p[a->path].t0))
				w[k].ta = fmin(a->ta, b->ta), w[k].tb = fmax(a->tb, b->tb);
			else
				w[k].path = BO_NONE;
			w[k].va = h->fwd ? a->va : a->vb, w[k].vb = g->fwd ? b->vb : b->va;
			if (k == 0)
				va = w[k].va, vb = w[k].vb;
			else
				same = w[k].va == va && w[k].vb == vb, ok = same || (w[k].va == vb && w[k].vb == va);
		}
		if (!ok || B->l[inl[0]].count < 2 || B->l[inl[1]].count < 2)
			continue;
		if (w[0].path == BO_NONE || w[1].path == BO_NONE)
		{
			/* two smooth faces cross in one smooth curve: running straight on at the vertex, the two are parts of it */
			int const flat = B->f[w[0].face].flat && B->f[w[1].face].flat;
			double const turn = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-4;
			for (k = 0; k < 2 && ok; k++)
			{
				bo_loop const* L = &B->l[inl[k]];
				double d[2][3], x[3], c[3];
				for (i = 0; i < 2; i++)
				{
					bo_half const* h = &B->h[L->first + (at[k] + i) % L->count];
					bo_use const* a = &B->u[h->use];
					bo_point(B, &B->p[a->path], a->slot, h->fwd != (int)i ? a->tb : a->ta, x, d[i]);
					ok = ok && bo_unit(d[i]) > 0;
					if (!h->fwd)
						d[i][0] = -d[i][0], d[i][1] = -d[i][1], d[i][2] = -d[i][2];
				}
				bo_cross(c, d[0], d[1]);
				ok = ok && bo_dot(d[0], d[1]) > 0 && sqrt(bo_dot(c, c)) <= turn;
			}
			if (ok && B->f[w[0].face].base != B->f[w[1].face].base)
			{
				/* (faces touching along it may do so in two different curves, unless it is one border of either) */
				double m[2][3], q[2], c[3];
				int border = 0;
				for (k = 0; k < 2; k++)
				{
					bo_half const* h = &B->h[B->l[inl[k]].first + at[k]];
					bo_use const* a = &B->u[h->use];
					bo_uv(B->p[a->path].c[a->slot], h->fwd ? a->tb : a->ta, q, NULL);
					bo_normal(&B->f[w[k].face], q, m[k]);
					for (i = 0; i < 4; i++)
					{
						bo_face const* f = &B->f[w[k].face];
						double const side = i % 2 ? f->hi[i / 2] : f->lo[i / 2];
						unsigned int j, on = 0;
						for (j = 0; j < 6; j++)
						{
							bo_use const* u = &B->u[B->h[B->l[inl[k]].first + (at[k] + j / 3) % B->l[inl[k]].count].use];
							bo_uv(B->p[u->path].c[u->slot], u->ta + (u->tb - u->ta) * (j % 3) / 2, q, NULL);
							on += fabs(q[i / 2] - side) <= (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-7) * (f->hi[i / 2] - f->lo[i / 2]);
						}
						border |= on == 6;
					}
				}
				bo_cross(c, m[0], m[1]);
				ok = border || sqrt(bo_dot(c, c)) > 0.01;
			}
			if (!ok || (flat && va == vb))
			{
				continue;
			}
			for (k = 0; k < 2; k++)
			{
				bo_loop const* L = &B->l[inl[k]];
				qaws_curve *part[2] = { NULL, NULL }, *c = NULL;
				double q[2][2];
				for (i = 0; i < 2 && st == QAWS_STATUS_OK; i++)
				{
					bo_half const* h = &B->h[L->first + (at[k] + i) % L->count];
					bo_use const* a = &B->u[h->use];
					if (i == 0)
						bo_uv(B->p[a->path].c[a->slot], h->fwd ? a->ta : a->tb, q[0], NULL);
					else
						bo_uv(B->p[a->path].c[a->slot], h->fwd ? a->tb : a->ta, q[1], NULL);
					if (!flat)
						st = qaws_curve_extract(&part[i], B->p[a->path].c[a->slot], (qaws_scalar)(h->fwd ? a->ta : a->tb), (qaws_scalar)(h->fwd ? a->tb : a->ta));
				}
				if (st == QAWS_STATUS_OK && flat)
				{
					qaws_scalar const pt[4] = { (qaws_scalar)q[0][0], (qaws_scalar)q[0][1], (qaws_scalar)q[1][0], (qaws_scalar)q[1][1] };
					st = qaws_curve_create_polyline_2d(&c, pt, 2, 0);
				}
				else if (st == QAWS_STATUS_OK)
				{
					qaws_composite_desc cd;
					memset(&cd, 0, sizeof cd);
					cd.dimension = QAWS_DIMENSION_2D, cd.segments = part, cd.segment_count = 2;
					st = qaws_curve_create_composite(&c, &cd);
					if (st == QAWS_STATUS_OK)
						part[0] = part[1] = NULL;
				}
				qaws_curve_destroy(part[0]);
				qaws_curve_destroy(part[1]);
				if (st == QAWS_STATUS_OK)
					st = bo_own(B, c);
				if (st == QAWS_STATUS_OK)
					st = bo_add_path(B, 1, w[k].face, c, 0, NULL, 1, 1);
				if (st != QAWS_STATUS_OK)
					return st;
				w[k].path = B->np - 1, w[k].slot = 0, w[k].ta = B->p[B->np - 1].t0, w[k].tb = B->p[B->np - 1].t1;
			}
		}
		/* the new edge along the first loop's use of it */
		if (!BO_ROOM(B, e, ne, cape))
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; k < 2; k++)
		{
			bo_loop* L = &B->l[inl[k]];
			unsigned int const i0 = at[k], i1 = (at[k] + 1) % L->count;
			int const fwd = w[k].path == B->u[B->h[L->first + i0].use].path ? B->h[L->first + i0].fwd : 1;
			if (!BO_ROOM(B, u, nu, capu))
				return QAWS_STATUS_ALLOCATION_FAILURE;
			if (!fwd)
			{
				unsigned int const t = w[k].va;
				w[k].va = w[k].vb, w[k].vb = t;
			}
			if (k == 0)
			{
				bo_edge* E = &B->e[B->ne];
				memset(E, 0, sizeof *E);
				E->va = w[0].va, E->vb = w[0].vb, E->path = w[0].path, E->ta = w[0].ta, E->tb = w[0].tb, E->next = BO_NONE;
				joined = fwd;
			}
			w[k].edge = B->ne;
			w[k].along = k == 0 ? 1 : (fwd == joined) == same;
			B->u[B->nu] = w[k];
			B->h[L->first + i0].use = B->nu, B->h[L->first + i0].fwd = fwd;
			B->nu++;
			for (i = i1; i + 1 < L->count; i++)
				B->h[L->first + i] = B->h[L->first + i + 1];
			L->count--;
			if (inl[0] == inl[1] && k == 0 && at[1] > i1)
				at[1]--;
			else if (inl[0] == inl[1] && k == 0 && i1 == 0)
				at[1]--;
		}
		B->ne++;
	}
	return st;
}

/* two faces are parts of one: over one base the same way, or on one plane */
static int bo_alike(bo const* B, unsigned int a, unsigned int b)
{
	bo_face const *f = &B->f[a], *g = &B->f[b];
	double const mid[2] = { 0.5 * (g->lo[0] + g->hi[0]), 0.5 * (g->lo[1] + g->hi[1]) };
	double m[3], n[3], o[3], u[3], v[3], r[3];
	unsigned int k, i;
	if (f->base == g->base && f->rev == g->rev)
		return 1;
	if (!f->flat || !g->flat)
		return 0;
	bo_outward(f, f->lo, m), bo_outward(g, mid, n);
	if (bo_dot(m, n) < 0)
		return 0;
	bo_affine(f, o, u, v);
	for (i = 0; i < 4; i++)
	{
		double const* x = g->grid + 3 * (size_t)((i % 2 ? BO_GRID : 0) + (i / 2 ? BO_GRID * (BO_GRID + 1) : 0));
		for (k = 0; k < 3; k++)
			r[k] = x[k] - o[k];
		if (fabs(bo_dot(r, m)) > 0.1 * B->tol)
			return 0;
	}
	return 1;
}

/* the edges between two kept pieces that are parts of one surface dropped, the pieces and then the edges joined */
static qaws_status bo_merge(bo* B, qaws_brep_shell* R)
{
	unsigned int* g = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->nq + 1));
	unsigned int* first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->ne + 1));
	unsigned int* count = (unsigned int*)qaws_internal_zalloc((size_t)B->ne + 1, sizeof(unsigned int));
	unsigned int i, l, q, nq = B->nq;
	qaws_status st = QAWS_STATUS_OK;
	if (!g || !first || !count)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < nq; i++)
		g[i] = i;
	for (l = 0; l < B->nl; l++)
		for (i = 0; B->q[B->l[l].piece].keep && i < B->l[l].count; i++)
			if (B->u[B->h[B->l[l].first + i].use].edge != BO_NONE)
				count[B->u[B->h[B->l[l].first + i].use].edge]++;
	memset(first, 0xFF, sizeof(unsigned int) * ((size_t)B->ne + 1));
	for (l = 0; l < B->nl; l++)
		for (i = 0; B->q[B->l[l].piece].keep && i < B->l[l].count; i++)
		{
			unsigned int const h = B->l[l].first + i, e = B->u[B->h[h].use].edge;
			bo_use const *a, *b;
			double ua[2], ub[2], x[3], t;
			if (e == BO_NONE || count[e] != 2)
				continue;
			if (first[e] == BO_NONE)
			{
				first[e] = h;
				continue;
			}
			a = &B->u[B->h[first[e]].use], b = &B->u[B->h[h].use];
			if (!bo_alike(B, a->face, b->face))
				continue;
			if (B->f[a->face].base == B->f[b->face].base)
			{
				/* (not across the line a base closes on itself at) */
				bo_face const* f = &B->f[a->face];
				bo_uv(B->p[a->path].c[a->slot], 0.5 * (a->ta + a->tb), ua, NULL);
				bo_at(f, ua[0], ua[1], x, NULL, NULL);
				bo_near(B, &B->p[b->path], b->ta, b->tb, x, &t);
				bo_uv(B->p[b->path].c[b->slot], t, ub, NULL);
				if (fabs(ua[0] - ub[0]) > 0.01 * (f->hi[0] - f->lo[0]) || fabs(ua[1] - ub[1]) > 0.01 * (f->hi[1] - f->lo[1]))
					continue;
			}
			B->e[e].dropped = 1;
			{
				unsigned int const p0 = bo_root(g, B->l[l].piece);
				unsigned int k, p1 = BO_NONE;
				for (k = 0; k < B->nl; k++)
					if (first[e] >= B->l[k].first && first[e] < B->l[k].first + B->l[k].count)
						p1 = bo_root(g, B->l[k].piece);
				g[p0] = p1;
			}
		}
	for (q = 0; q < nq && st == QAWS_STATUS_OK; q++)
	{
		unsigned int r;
		int other = 0;
		if (!B->q[q].keep || bo_root(g, q) != q)
			continue;
		for (r = 0; r < nq; r++)
			other |= B->q[r].keep && bo_root(g, r) == q && B->f[B->q[r].face].base != B->f[B->q[q].face].base;
		if (other)
			st = bo_onto_plane(B, R, g, q);
	}
	if (st == QAWS_STATUS_OK)
		st = bo_fuse(B);
	if (st == QAWS_STATUS_OK)
		st = bo_join_edges(B);
	if (st == QAWS_STATUS_OK)
		st = bo_index(B);
done:
	qaws_internal_free(g);
	qaws_internal_free(first);
	qaws_internal_free(count);
	return st;
}

/* ---- the calls ---- */

static void bo_start(bo* B, qaws_brep_ops_desc const* desc)
{
	memset(B, 0, sizeof *B);
	if (desc)
		B->desc = *desc;
}

static qaws_status bo_add_shell(bo* B, qaws_brep_shell const* s, unsigned int solid)
{
	unsigned int const n = qaws_brep_get_face_count(s);
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		qaws_surface const* f = NULL;
		qaws_brep_get_face_surface(&f, s, i);
		st = bo_add_face(B, f, solid, qaws_internal_brep_face_reversed(s, i));
	}
	return st;
}

/* the shell's edges as cuts of their faces: paths B->np .. the first guide, one an edge in the shell's order, and what lies
   of each on its faces after it */
static qaws_status bo_guides(bo* B, qaws_brep_shell const* shell)
{
	unsigned int const n = qaws_brep_get_edge_count(shell);
	unsigned int e, k, i, g, j;
	qaws_status st = QAWS_STATUS_OK;
	for (e = 0; e < n && st == QAWS_STATUS_OK; e++)
	{
		qaws_curve const* c = qaws_internal_brep_edge_curve(shell, e);
		qaws_brep_face_id f[2] = { BO_NONE, BO_NONE };
		if (!c)
		{
			qaws_brep_vertex_id v[2];
			qaws_vec3 x[2];
			qaws_scalar p[12];
			qaws_hermite_desc hd;
			qaws_curve* line = NULL;
			qaws_brep_get_edge_vertices(&v[0], &v[1], shell, e);
			for (k = 0; k < 2; k++)
			{
				qaws_brep_get_vertex_position(&x[k], shell, v[k]);
				p[3 * k] = x[k].x, p[3 * k + 1] = x[k].y, p[3 * k + 2] = x[k].z;
			}
			for (k = 0; k < 6; k++)
				p[6 + k] = p[3 + k % 3] - p[k % 3];
			memset(&hd, 0, sizeof hd);
			hd.dimension = QAWS_DIMENSION_3D, hd.degree = 3;
			hd.points = p, hd.derivatives = p + 6;
			hd.point_count = hd.derivative_count = 2;
			st = v[0] == v[1] ? QAWS_STATUS_INVALID_ARGUMENT : qaws_curve_create_hermite(&line, &hd);
			if (st == QAWS_STATUS_OK)
				st = bo_own(B, line);
			c = line;
		}
		if (st == QAWS_STATUS_OK)
			st = bo_add_path(B, 0, BO_NONE, c, BO_NONE, NULL, 0, 0);
		g = B->np - 1;
		qaws_brep_get_edge_faces(&f[0], &f[1], shell, e);
		for (k = 0; k < 2 && st == QAWS_STATUS_OK; k++)
		{
			if (f[k] == BO_NONE || (k && f[1] == f[0]))
				continue;
			i = B->np;
			st = bo_fit_lying(B, g, f[k], B->p[g].t0, B->p[g].t1);
			for (; i < B->np && st == QAWS_STATUS_OK; i++)
				for (j = 0; j < B->p[i].n && st == QAWS_STATUS_OK; j++)
				{
					double t;
					if (bo_near(B, &B->p[g], B->p[g].t0, B->p[g].t1, B->p[i].x + 3 * (size_t)j, &t) > B->tol)
						st = QAWS_STATUS_INVALID_ARGUMENT;
				}
		}
	}
	return st;
}

/* the pieces of each face its shell's edges go round: on their left, where they are listed so, seen from outside */
static qaws_status bo_keep_listed(bo* B, qaws_brep_shell const* shell)
{
	unsigned int* first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)B->ne + 1));   /* an edge's shell edge */
	int* same = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (size_t)B->ne + 1));                              /* it runs as that does */
	unsigned char* told = (unsigned char*)qaws_internal_zalloc((size_t)B->nf + 1, 1);                                        /* a face with such edges */
	unsigned char* vote = (unsigned char*)qaws_internal_zalloc((size_t)B->nq + 1, 1);
	unsigned int i, j, l, e = 0;
	qaws_status st = first && same && told && vote ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
		memset(first, 0xFF, sizeof(unsigned int) * ((size_t)B->ne + 1));
	for (i = 0; i < B->np && st == QAWS_STATUS_OK; i++)
	{
		bo_path const* P = &B->p[i];
		if (!P->guide)
			continue;
		for (j = 0; j + 1 < P->nsp && st == QAWS_STATUS_OK; j++)
		{
			unsigned int o = 0;
			int along = 1;
			st = bo_edge_of(B, i, P->sp[j].t, P->sp[j + 1].t, P->sp[j].v, P->sp[j + 1].v, &o, &along);
			P = &B->p[i];
			if (st == QAWS_STATUS_OK && first[o] == BO_NONE)
				first[o] = e, same[o] = along;
		}
		e++;
	}
	for (l = 0; l < B->nl && st == QAWS_STATUS_OK; l++)
		for (j = 0; j < B->l[l].count; j++)
		{
			bo_half const* h = &B->h[B->l[l].first + j];
			bo_use const* u = &B->u[h->use];
			qaws_brep_face_id f[2] = { BO_NONE, BO_NONE };
			int on;
			if (u->edge == BO_NONE || first[u->edge] == BO_NONE)
				continue;
			on = ((h->fwd == u->along) == same[u->edge]) != B->f[u->face].rev;
			qaws_brep_get_edge_faces(&f[0], &f[1], shell, first[u->edge]);
			if (f[0] == u->face || f[1] == u->face)
				told[u->face] = 1, vote[B->l[l].piece] |= f[on ? 0 : 1] == u->face ? 1 : 2;
		}
	for (i = 0; i < B->nq && st == QAWS_STATUS_OK; i++)
	{
		B->q[i].keep = told[B->q[i].face] ? vote[i] == 1 : 1;
		if (vote[i] == 3)
			st = QAWS_STATUS_INVALID_TOPOLOGY;
	}
	qaws_internal_free(first);
	qaws_internal_free(same);
	qaws_internal_free(told);
	qaws_internal_free(vote);
	return st;
}

/* the faces cut into pieces, from the sides and, of two operands, their crossings; or from a shell's edges */
static qaws_status bo_arrange(bo* B, int two, qaws_brep_shell const* edges)
{
	unsigned int i;
	qaws_status st;
	bo_scale(B);
	st = bo_sides(B);
	if (st == QAWS_STATUS_OK && edges)
		st = bo_guides(B, edges);
	if (st == QAWS_STATUS_OK && two)
		st = bo_lying(B);
	if (st == QAWS_STATUS_OK && two)
		st = bo_seams(B);
	if (st == QAWS_STATUS_OK)
		st = bo_vertices(B);
	if (st == QAWS_STATUS_OK)
		st = bo_edges(B);
	if (st == QAWS_STATUS_OK)
		st = bo_poles(B);
	for (i = 0; i < B->nf && st == QAWS_STATUS_OK; i++)
		st = bo_pieces_of(B, i);
	if (st == QAWS_STATUS_OK)
		st = bo_index(B);
	return st;
}

static qaws_status bo_finish(bo* B, qaws_brep_shell** out, qaws_brep_ops_report* report, qaws_brep_shell* R, qaws_status st)
{
	if (st == QAWS_STATUS_OK && report)
	{
		report->tolerance = (qaws_scalar)B->tol;
		report->gap = (qaws_scalar)B->gap;
		report->cut_count = B->ncut;
		report->overlap_count = B->nover;
	}
	bo_free(B);
	if (st != QAWS_STATUS_OK)
	{
		qaws_brep_destroy(R);
		return st;
	}
	*out = R;
	return QAWS_STATUS_OK;
}

static void bo_clear(qaws_brep_shell** out, qaws_brep_ops_report* report)
{
	if (out)
		*out = NULL;
	if (report)
		memset(report, 0, sizeof *report);
}

qaws_status qaws_brep_sew(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_surface const* const* surfaces,
	int const* reversed, unsigned int count, qaws_brep_ops_desc const* desc)
{
	bo B;
	qaws_brep_shell* R = NULL;
	unsigned int i;
	qaws_status st;
	bo_clear(out_shell, out_report);
	if (!out_shell || !surfaces || !count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	bo_start(&B, desc);
	st = qaws_brep_create(&R);
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		st = bo_add_face(&B, surfaces[i], 0, reversed && reversed[i]);
	if (st == QAWS_STATUS_OK)
		st = bo_arrange(&B, 0, NULL);
	for (i = 0; i < B.nq; i++)
		B.q[i].keep = 1;
	if (st == QAWS_STATUS_OK)
		st = bo_build(&B, R, 0);
	return bo_finish(&B, out_shell, out_report, R, st);
}

/* skip: pairs of surfaces known to touch without crossing */
qaws_status qaws_brep_rebuild_trims(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* shell,
	qaws_brep_ops_desc const* desc)
{
	bo B;
	qaws_brep_shell* R = NULL;
	unsigned int i;
	int closed = 1;
	qaws_status st;
	bo_clear(out_shell, out_report);
	if (!out_shell || !shell || !qaws_brep_get_face_count(shell))
		return QAWS_STATUS_INVALID_ARGUMENT;
	bo_start(&B, desc);
	st = qaws_brep_create(&R);
	if (st == QAWS_STATUS_OK)
		st = qaws_internal_brep_share(R, shell);
	for (i = 0; i < qaws_brep_get_face_count(shell) && st == QAWS_STATUS_OK; i++)
	{
		qaws_surface const *s = NULL, *base;
		qaws_brep_get_face_surface(&s, shell, i);
		base = s ? qaws_internal_trim_base(s) : NULL;
		st = bo_add_face(&B, base ? base : s, 0, qaws_internal_brep_face_reversed(shell, i));
	}
	if (st == QAWS_STATUS_OK)
		st = bo_arrange(&B, 0, shell);
	if (st == QAWS_STATUS_OK)
		st = bo_keep_listed(&B, shell);
	for (i = 0; i < qaws_brep_get_edge_count(shell); i++)
	{
		qaws_brep_face_id a = BO_NONE, b = BO_NONE;
		qaws_brep_get_edge_faces(&a, &b, shell, i);
		closed = closed && a != BO_NONE && b != BO_NONE;
	}
	if (st == QAWS_STATUS_OK)
		st = bo_build(&B, R, closed);
	return bo_finish(&B, out_shell, out_report, R, st);
}

static qaws_status bo_boolean(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* a,
	qaws_brep_shell const* b, qaws_brep_boolean_type type, qaws_brep_ops_desc const* desc, qaws_surface const* const* skip, unsigned int nskip)
{
	bo B;
	qaws_brep_shell* R = NULL;
	unsigned int i;
	int sheet = 0;
	qaws_status st;
	bo_clear(out_shell, out_report);
	if (!out_shell || !a || !b || (unsigned int)type > QAWS_BREP_DIFFERENCE || !qaws_brep_get_face_count(a) || !qaws_brep_get_face_count(b))
		return QAWS_STATUS_INVALID_ARGUMENT;
	bo_start(&B, desc);
	B.skip = skip, B.nskip = nskip;
	st = qaws_brep_create(&R);
	if (st == QAWS_STATUS_OK)
		st = qaws_internal_brep_share(R, a);
	if (st == QAWS_STATUS_OK)
		st = qaws_internal_brep_share(R, b);
	if (st == QAWS_STATUS_OK)
		st = bo_add_shell(&B, a, 0);
	if (st == QAWS_STATUS_OK)
		st = bo_add_shell(&B, b, 1);
	if (st == QAWS_STATUS_OK)
		st = bo_arrange(&B, 1, NULL);
	if (st == QAWS_STATUS_OK && !bo_closed(&B, 0))
		st = QAWS_STATUS_INVALID_TOPOLOGY;
	if (st == QAWS_STATUS_OK)
	{
		sheet = !bo_closed(&B, 1);
		if (sheet && type == QAWS_BREP_UNION)
			st = QAWS_STATUS_INVALID_ARGUMENT;
	}
	if (st == QAWS_STATUS_OK)
		st = bo_classify(&B, sheet);
	for (i = 0; i < B.nq && st == QAWS_STATUS_OK; i++)
	{
		bo_piece* q = &B.q[i];
		if (B.f[q->face].solid == 0)
			q->keep = type == QAWS_BREP_UNION ? q->cls == BO_OUT || q->cls == BO_ON_SAME
				: type == QAWS_BREP_INTERSECTION ? q->cls == BO_IN || q->cls == BO_ON_SAME : q->cls == BO_OUT || q->cls == BO_ON_OPPOSITE;
		else
			q->keep = type == QAWS_BREP_UNION ? q->cls == BO_OUT : type == QAWS_BREP_INTERSECTION ? q->cls == BO_IN : q->cls == BO_IN ? -1 : 0;
	}
	if (st == QAWS_STATUS_OK)
		st = bo_build(&B, R, 1);
	return bo_finish(&B, out_shell, out_report, R, st);
}

qaws_status qaws_brep_boolean(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* a,
	qaws_brep_shell const* b, qaws_brep_boolean_type type, qaws_brep_ops_desc const* desc)
{
	return bo_boolean(out_shell, out_report, a, b, type, desc, NULL, 0);
}

qaws_status qaws_brep_merge_faces(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* shell,
	qaws_brep_ops_desc const* desc)
{
	bo B;
	qaws_brep_shell* R = NULL;
	unsigned int i;
	int closed = 0;
	qaws_status st;
	bo_clear(out_shell, out_report);
	if (!out_shell || !shell || !qaws_brep_get_face_count(shell))
		return QAWS_STATUS_INVALID_ARGUMENT;
	bo_start(&B, desc);
	st = qaws_brep_create(&R);
	if (st == QAWS_STATUS_OK)
		st = qaws_internal_brep_share(R, shell);
	if (st == QAWS_STATUS_OK)
		st = bo_add_shell(&B, shell, 0);
	if (st == QAWS_STATUS_OK)
		st = bo_arrange(&B, 0, NULL);
	if (st == QAWS_STATUS_OK)
		closed = bo_closed(&B, 0);
	for (i = 0; i < B.nq; i++)
		B.q[i].keep = 1;
	if (st == QAWS_STATUS_OK)
		st = bo_merge(&B, R);
	if (st == QAWS_STATUS_OK)
		st = bo_build(&B, R, closed);
	return bo_finish(&B, out_shell, out_report, R, st);
}

/* ---- fillets ---- */

/* A filleted edge becomes a solid of its own: the ball's surface between its two contacts, a wall from each contact to a
   ridge past the edge, a flat end at both ends. It is taken away from the shell along a convex edge and added to it along
   a concave one. Where three such edges meet, a solid between the ball at rest there and the corner does the same. */

#define BO_ENDS 16                     /* faces an edge ends on, at most */

/* the ball at one place of its way */
typedef struct bo_ball
{
	double t;                          /* on the edge */
	double c[3];
	double x[2][3], q[2][2], m[2][3];  /* its contacts, their (u, v), the outward normals there */
} bo_ball;

typedef struct bo_round
{
	unsigned int f[2], v[2];           /* the faces; the vertices at its ends */
	double sign;                       /* 1: a convex edge, the ball inside; -1 a concave one */
	double r;
	double deep;                       /* how far the ridge is past the edge, of the way from the ball's centre to it */
	qaws_curve const* curve;           /* the edge, or the line x[0] x[1] */
	double x[2][3];
	double t[2];                       /* the edge's range */
	double to[2];                      /* how far the ball goes */
	int closed;
	int flush[2];                      /* another solid goes on from that end */
	unsigned int mate[2];              /* the round it meets past the corner there, else BO_NONE */
	unsigned int cut[2][BO_ENDS], ncut[2]; /* the end faces it stops at */
	double m[2][BO_ENDS][3];           /* their outward normals */
	double size;                       /* wider than its ends */
	qaws_surface const* s[3];          /* the ball's surface, the walls of f[0] and f[1] */
	qaws_brep_shell* solid;
} bo_round;

/* a solid of a corner: under the ball resting there, or what two rounds have in common past it */
typedef struct bo_corner_part
{
	qaws_brep_shell* solid;
	double sign;
	int ball;
} bo_corner_part;

typedef struct bo_rounds
{
	bo_round* a; unsigned int n, cap;
	bo_corner_part* more; unsigned int nmore, capmore;
	qaws_surface const** skip; unsigned int nskip, capskip;   /* pairs */
} bo_rounds;

/* the edge at t: its place and derivative; past its ends as it bends there */
static void bo_rail(bo_round const* R, double t, double* x, double* d)
{
	qaws_eval_result_3d r;
	double c = t, e, dd[3];
	unsigned int k;
	if (!R->curve)
	{
		for (k = 0; k < 3; k++)
			d[k] = R->x[1][k] - R->x[0][k], x[k] = R->x[0][k] + t * d[k];
		return;
	}
	if (R->closed)
		c -= (R->t[1] - R->t[0]) * floor((c - R->t[0]) / (R->t[1] - R->t[0]));
	c = bo_clamp(c, R->t[0], R->t[1]);
	e = R->closed ? 0 : t - c;
	memset(&r, 0, sizeof r);
	qaws_curve_evaluate_3d(&r, R->curve, (qaws_scalar)c, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 | QAWS_EVAL_FLAG_D2);
	bo_v3(x, r.position), bo_v3(d, r.d1), bo_v3(dd, r.d2);
	for (k = 0; k < 3; k++)
		x[k] += e * d[k] + 0.5 * e * e * dd[k], d[k] += e * dd[k];
}

/* the foot on f of the point c, from *uv on; 0 when it does not settle */
static int bo_foot(bo_face const* f, double const* c, double* uv)
{
	double const rel = QAWS_SCALAR_IS_FLOAT ? 1e-2 : 1e-4, end = QAWS_SCALAR_IS_FLOAT ? 1e-7 : 1e-14;
	unsigned int it, k;
	for (it = 0; it < 40; it++)
	{
		double x[3], a[2][3], b[2][2][3], r[3], g[2], H[3], s[2], det, h[2];
		bo_at(f, uv[0], uv[1], x, a[0], a[1]);
		for (k = 0; k < 2; k++)
		{
			double w[2], y[3];
			h[k] = rel * (f->hi[k] - f->lo[k]);
			w[0] = uv[0], w[1] = uv[1], w[k] += h[k];
			bo_at(f, w[0], w[1], y, b[k][0], b[k][1]);
		}
		for (k = 0; k < 3; k++)
		{
			r[k] = x[k] - c[k];
			b[0][0][k] = (b[0][0][k] - a[0][k]) / h[0];
			b[1][0][k] = (b[1][0][k] - a[0][k]) / h[1];
			b[1][1][k] = (b[1][1][k] - a[1][k]) / h[1];
		}
		g[0] = bo_dot(r, a[0]), g[1] = bo_dot(r, a[1]);
		H[0] = bo_dot(a[0], a[0]) + bo_dot(r, b[0][0]), H[1] = bo_dot(a[0], a[1]) + bo_dot(r, b[1][0]);
		H[2] = bo_dot(a[1], a[1]) + bo_dot(r, b[1][1]);
		det = H[0] * H[2] - H[1] * H[1];
		if (H[0] > 0 && det > 1e-10 * bo_dot(a[0], a[0]) * bo_dot(a[1], a[1]))
			s[0] = -(g[0] * H[2] - g[1] * H[1]) / det, s[1] = -(g[1] * H[0] - g[0] * H[1]) / det;
		else
		{
			for (k = 0; k < 3; k++)
				r[k] = -r[k];
			bo_solve2(a[0], a[1], r, s);
		}
		for (k = 0; k < 2; k++)
			uv[k] += bo_clamp(s[k], -0.25 * (f->hi[k] - f->lo[k]), 0.25 * (f->hi[k] - f->lo[k]));
		if (fabs(s[0]) <= end * (f->hi[0] - f->lo[0]) && fabs(s[1]) <= end * (f->hi[1] - f->lo[1]))
			return 1;
	}
	return QAWS_SCALAR_IS_FLOAT;       /* (single precision goes on by its last digit) */
}

/* c moved to where three planes' distances n[i] . (x - c) are d[i]; 0 when they do not meet in a point */
static int bo_planes(double* c, double const n[3][3], double const* d)
{
	double e[3][3], det;
	unsigned int k;
	bo_cross(e[0], n[1], n[2]), bo_cross(e[1], n[2], n[0]), bo_cross(e[2], n[0], n[1]);
	det = bo_dot(n[0], e[0]);
	if (fabs(det) < 1e-4)
		return 0;
	for (k = 0; k < 3; k++)
		c[k] += (d[0] * e[0][k] + d[1] * e[1][k] + d[2] * e[2][k]) / det;
	return 1;
}

/* face f touched by the ball at c: its foot, outward normal there, and how much farther the ball has to go along it */
static double bo_touch(bo_face const* f, double const* c, double sign, double r, double* x, double* q, double* m)
{
	double e[3];
	unsigned int k;
	bo_foot(f, c, q);
	for (k = 0; k < 2; k++)
		if (f->per[k] > 0)
			q[k] -= f->per[k] * floor((q[k] - f->lo[k]) / f->per[k]);
	bo_at(f, q[0], q[1], x, NULL, NULL);
	bo_outward(f, q, m);
	for (k = 0; k < 3; k++)
		e[k] = c[k] - x[k];
	return -sign * r - bo_dot(e, m);
}

/* the ball put in the plane across the edge at t, from its state in *b on (first: from nothing); 0 when it finds no place */
static int bo_put(bo const* B, bo_round const* R, double t, int first, bo_ball* b)
{
	double const end = (QAWS_SCALAR_IS_FLOAT ? 1e-7 : 1e-15) * B->ext;
	double x[3], n[3][3], d[3], c[3], last = HUGE_VAL;
	unsigned int it, k;
	bo_rail(R, t, x, n[2]);
	bo_unit(n[2]);
	if (first)
	{
		memcpy(b->c, x, sizeof x);
		for (k = 0; k < 2; k++)
			bo_closest_in(&B->f[R->f[k]], x, 1, b->q[k]);
	}
	for (it = 0; it < 40; it++)
	{
		double g;
		for (k = 0; k < 2; k++)
			d[k] = bo_touch(&B->f[R->f[k]], b->c, R->sign, R->r, b->x[k], b->q[k], b->m[k]), memcpy(n[k], b->m[k], sizeof n[k]);
		for (k = 0; k < 3; k++)
			c[k] = x[k] - b->c[k];
		d[2] = bo_dot(c, n[2]);
		memcpy(c, b->c, sizeof c);
		if (!bo_planes(b->c, (double const (*)[3])n, d))
			return 0;
		g = bo_dist(c, b->c);
		if (g <= end || (g <= B->fit && g >= last))
			break;
		last = g;
	}
	if (it == 40)
		return 0;
	for (k = 0; k < 2; k++)
		bo_touch(&B->f[R->f[k]], b->c, R->sign, R->r, b->x[k], b->q[k], b->m[k]);
	b->t = t;
	return 1;
}

/* the ball rolled to t, a sixteenth of the edge at most at a time */
static int bo_roll(bo const* B, bo_round const* R, double t, int first, bo_ball* b)
{
	bo_ball const from = *b;
	unsigned int n = first ? 1 : (unsigned int)bo_clamp(ceil(16 * fabs(t - from.t) / (R->t[1] - R->t[0])), 1, 256);
	unsigned int i;
	/* finer when it is lost: the ball goes fast where the faces are nearly along each other */
	for (;; n *= 4)
	{
		*b = from;
		for (i = 1; i <= n && bo_put(B, R, i == n ? t : from.t + (t - from.t) * i / n, first, b); i++)
			;
		if (i > n)
			return 1;
		if (first || n > 256)
			return 0;
	}
}

/* the arc between two contacts of the ball round c as a rational quadratic, and the ridge: a, the middle point times its
   weight, that weight, b, where the tangent planes there meet */
static int bo_arc(double const* c, double const* a, double const* b, double r, double* y)
{
	double u[3], v[3], cs;
	unsigned int k;
	for (k = 0; k < 3; k++)
		u[k] = a[k] - c[k], v[k] = b[k] - c[k];
	cs = bo_dot(u, v) / (r * r);
	if (cs < -0.999 || cs > 0.999999)
		return 0;
	y[6] = sqrt(0.5 * (1 + cs));
	for (k = 0; k < 3; k++)
	{
		double const m = (u[k] + v[k]) / (1 + cs);
		y[k] = a[k], y[3 + k] = y[6] * (c[k] + m), y[7 + k] = b[k], y[10 + k] = c[k] + m;
	}
	return 1;
}

/* the ridge moved past the edge itself, not the tangent planes' line: where the faces are round the edge is farther */
static int bo_ridge(bo_round const* R, double t, double const* c, double* y)
{
	double x[3], d[3];
	double const l = bo_dist(y + 10, c);
	unsigned int k;
	bo_rail(R, t, x, d);
	for (k = 0; k < 3; k++)
		d[k] = x[k] - c[k];
	if (bo_unit(d) < 1e-9 * R->r)
		return 0;
	for (k = 0; k < 3; k++)
		y[10 + k] = x[k] + R->deep * l * d[k];
	return 1;
}

#define BO_ROW 13

static int bo_row(bo const* B, bo_round const* R, double t, bo_ball* b, double* y)
{
	return bo_roll(B, R, t, 0, b) && bo_arc(b->c, b->x[0], b->x[1], R->r, y) && bo_ridge(R, t, b->c, y);
}

/* the rows and their derivatives at n + 1 even places over the ball's way, more until the cubics through them are right in
   their middles */
static qaws_status bo_rows(bo const* B, bo_round const* R, double** out, unsigned int* count)
{
	double* w = (double*)qaws_internal_malloc(sizeof(double) * 2 * BO_ROW * (BO_FIT_MAX / 4 + 1));
	unsigned int n, i, j, k;
	*out = NULL;
	if (!w)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (n = 2;; n *= 2)
	{
		double const dt = (R->to[1] - R->to[0]) / n;
		/* (no wider than the spans: the ball goes fast where the faces are nearly along each other) */
		double const h = fmin((QAWS_SCALAR_IS_FLOAT ? 2e-2 : 1e-3) * (R->t[1] - R->t[0]), 0.25 * dt);
		double worst = 0;
		bo_ball b;
		int ok = bo_roll(B, R, 0.5 * (R->t[0] + R->t[1]), 1, &b);
		for (i = 0; i <= n && ok; i++)
		{
			double const t = R->to[0] + dt * i;
			double z[4][BO_ROW], *y = w + 2 * BO_ROW * (size_t)i;
			for (j = 0; j < 4 && ok; j++)
				ok = bo_row(B, R, t + h * (j < 2 ? (double)j - 2 : (double)j - 1), &b, z[j]);
			ok = ok && bo_row(B, R, t, &b, y);
			for (k = 0; k < BO_ROW && ok; k++)
				y[BO_ROW + k] = (z[0][k] - 8 * z[1][k] + 8 * z[2][k] - z[3][k]) / (12 * h);
			if (i && ok)
			{
				double const* a = y - 2 * BO_ROW;
				double m[BO_ROW], q[BO_ROW];
				bo_ball c = b;
				ok = bo_row(B, R, t - 0.5 * dt, &c, m);
				for (k = 0; k < BO_ROW; k++)
					q[k] = 0.5 * (a[k] + y[k]) + 0.125 * dt * (a[BO_ROW + k] - y[BO_ROW + k]), worst = fmax(worst, ok ? fabs(q[k] - m[k]) * (k == 6 ? R->r : 1) : 0);
			}
		}
		if (!ok)
		{
			qaws_internal_free(w);
			return QAWS_STATUS_OUT_OF_RANGE;
		}
		if (worst <= B->fit || 2 * n > BO_FIT_MAX / 4)
			break;
	}
	*out = w, *count = n;
	return QAWS_STATUS_OK;
}

/* a surface owned by the solid it is made for, once there is one */
typedef struct bo_skin
{
	qaws_surface* s[10];
	int rev[10];
	unsigned int n;
} bo_skin;

/* s added, its normal in the middle turned along `out` */
static qaws_status bo_skin_add(bo_skin* K, qaws_surface* s, double const* out)
{
	qaws_range const u = qaws_surface_get_u_range(s), v = qaws_surface_get_v_range(s);
	qaws_surface_eval_result r;
	double a[3], b[3], n[3];
	memset(&r, 0, sizeof r);
	qaws_surface_evaluate(&r, s, (qaws_scalar)(0.5 * ((double)u.min_value + u.max_value)), (qaws_scalar)(0.5 * ((double)v.min_value + v.max_value)),
		QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
	bo_v3(a, r.du), bo_v3(b, r.dv);
	bo_cross(n, a, b);
	K->rev[K->n] = bo_dot(n, out) < 0;
	K->s[K->n++] = s;
	return QAWS_STATUS_OK;
}

/* the skins as one closed solid holding them; they are its or gone after it */
static qaws_status bo_skin_solid(bo const* B, bo_skin* K, qaws_brep_shell** out)
{
	qaws_brep_ops_desc d;
	qaws_scalar volume = 0;
	unsigned int i, flags = 0;
	qaws_status st;
	memset(&d, 0, sizeof d);
	d.tolerance = (qaws_scalar)B->tol;
	*out = NULL;
	st = qaws_brep_sew(out, NULL, (qaws_surface const* const*)K->s, K->rev, K->n, &d);
	for (i = 0; i < K->n; i++)
		if (st == QAWS_STATUS_OK)
			st = qaws_internal_brep_own_surface(*out, K->s[i]);
		else
			qaws_surface_destroy(K->s[i]);
	K->n = 0;
	if (st == QAWS_STATUS_OK)
		st = qaws_brep_validate(&flags, *out);
	if (st == QAWS_STATUS_OK)
		st = qaws_brep_compute_volume(&volume, *out);
	if (st == QAWS_STATUS_OK && ((flags & (QAWS_BREP_NOT_CLOSED | QAWS_BREP_NOT_ORIENTABLE)) || !(volume > 0)))
		st = QAWS_STATUS_INVALID_TOPOLOGY;
	if (st != QAWS_STATUS_OK)
		qaws_brep_destroy(*out), *out = NULL;
	return st;
}

/* a NURBS surface: rows points of degree rows - 1 across, columns along */
static qaws_status bo_net(qaws_surface** out, qaws_vec3 const* p, qaws_scalar const* w, unsigned int rows, unsigned int columns, unsigned int degree,
	qaws_scalar const* knots, unsigned int knot_count)
{
	qaws_surface_nurbs_desc d;
	memset(&d, 0, sizeof d);
	d.u_degree = rows - 1, d.v_degree = degree;
	d.control_points = p, d.weights = w;
	d.u_point_count = rows, d.v_point_count = columns;
	d.v_knots = knots, d.v_knot_count = knot_count;
	*out = NULL;
	return qaws_surface_create_nurbs(out, &d);
}

static qaws_vec3 bo_vec(double const* x)
{
	qaws_vec3 v;
	v.x = (qaws_scalar)x[0], v.y = (qaws_scalar)x[1], v.z = (qaws_scalar)x[2];
	return v;
}

/* the flat end over one row: from its arc to its ridge */
static qaws_status bo_end(bo_skin* K, double const* y, double const* out)
{
	qaws_vec3 p[6];
	qaws_scalar w[6];
	qaws_surface* s;
	double m[3];
	unsigned int k;
	qaws_status st;
	for (k = 0; k < 3; k++)
		m[k] = y[3 + k] / y[6];
	p[0] = bo_vec(y), p[2] = bo_vec(m), p[4] = bo_vec(y + 7);
	p[1] = p[3] = p[5] = bo_vec(y + 10);
	w[0] = w[1] = w[4] = w[5] = 1, w[2] = w[3] = (qaws_scalar)y[6];
	st = bo_net(&s, p, w, 3, 2, 1, NULL, 0);
	return st == QAWS_STATUS_OK ? bo_skin_add(K, s, out) : st;
}

/* the solid along one edge */
static qaws_status bo_round_solid(bo const* B, bo_round* R)
{
	double* y = NULL;
	qaws_vec3* p = NULL;
	qaws_scalar *w = NULL, *kn = NULL;
	bo_skin K;
	unsigned int n = 0, i, k, e, cols;
	qaws_status st = bo_rows(B, R, &y, &n);
	memset(&K, 0, sizeof K);
	if (st != QAWS_STATUS_OK)
		return st;
	cols = 2 * n + 2;
	p = (qaws_vec3*)qaws_internal_malloc(sizeof(qaws_vec3) * 3 * cols);
	w = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * cols);
	kn = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)cols + 4));
	if (!p || !w || !kn)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	else
	{
		double const dt = (R->to[1] - R->to[0]) / n;
		for (i = 0; i <= n; i++)
			kn[2 * i + 2] = kn[2 * i + 3] = (qaws_scalar)(R->to[0] + dt * i);
		kn[0] = kn[1] = kn[2], kn[cols + 2] = kn[cols + 3] = kn[cols + 1];
	}
	for (e = 0; e < 3 && st == QAWS_STATUS_OK; e++)
	{
		static unsigned int const row[3][3] = { { 0, 3, 7 }, { 0, 10, 0 }, { 7, 10, 0 } };
		unsigned int const rows = e ? 2 : 3;
		double const *mid = y + 2 * BO_ROW * (size_t)(n / 2);
		double out[3], a[3], b[3], g;
		qaws_surface* s;
		for (k = 0; k < rows; k++)
			for (i = 0; i < cols; i++)
			{
				/* (the first and the last place, else a third of a span before or after one) */
				double const* z = y + 2 * BO_ROW * (size_t)(i / 2);
				double const h = (i == 0 || i == cols - 1 ? 0 : i % 2 ? 1 : -1) * (R->to[1] - R->to[0]) / n / 3;
				double q[3], v = 1;
				unsigned int c;
				if (row[e][k] == 3)
					v = z[6] + h * z[BO_ROW + 6];
				for (c = 0; c < 3; c++)
					q[c] = (z[row[e][k] + c] + h * z[BO_ROW + row[e][k] + c]) / v;
				p[(size_t)k * cols + i] = bo_vec(q), w[(size_t)k * cols + i] = (qaws_scalar)v;
			}
		st = bo_net(&s, p, w, rows, cols, 3, kn, cols + 4);
		if (st != QAWS_STATUS_OK)
			break;
		R->s[e] = s;
		/* the ball's surface faces the ball's centre, away from the ridge; a wall faces away from the other contact */
		for (k = 0; k < 3; k++)
			a[k] = mid[10 + k] - mid[k], b[k] = mid[10 + k] - mid[7 + k];
		if (!e)
			for (k = 0; k < 3; k++)
				out[k] = -a[k] - b[k];
		else
		{
			double* s0 = e == 1 ? a : b;
			double* s1 = e == 1 ? b : a;
			g = bo_dot(s1, s0) / bo_dot(s0, s0);
			for (k = 0; k < 3; k++)
				out[k] = s1[k] - g * s0[k];
		}
		st = bo_skin_add(&K, s, out);
	}
	for (e = 0; e < 2 && !R->closed && st == QAWS_STATUS_OK; e++)
	{
		double x[3], d[3];
		bo_rail(R, R->to[e], x, d);
		if (!e)
			for (k = 0; k < 3; k++)
				d[k] = -d[k];
		st = bo_end(&K, y + (e ? 2 * BO_ROW * (size_t)n : 0), d);
	}
	if (st == QAWS_STATUS_OK)
		st = bo_skin_solid(B, &K, &R->solid);
	for (i = 0; i < K.n; i++)
		qaws_surface_destroy(K.s[i]);
	qaws_internal_free(y);
	qaws_internal_free(p);
	qaws_internal_free(w);
	qaws_internal_free(kn);
	return st;
}

static qaws_status bo_skip_pair(bo_rounds* L, qaws_surface const* a, qaws_surface const* b)
{
	if (L->nskip + 2 > L->capskip && !bo_grow((void**)&L->skip, &L->capskip, sizeof *L->skip))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	L->skip[L->nskip++] = a, L->skip[L->nskip++] = b;
	return QAWS_STATUS_OK;
}

/* the edge as a fillet's: its faces, whether it is convex; INVALID_ARGUMENT when it has not two faces meeting at an angle */
static qaws_status bo_round_make(bo const* B, qaws_brep_shell const* shell, unsigned int edge, double r, bo_round* R)
{
	double x[3], t[3], q[2], m[2][3], d[3];
	unsigned int k;
	qaws_vec3 p[2];
	memset(R, 0, sizeof *R);
	if (qaws_brep_get_edge_faces(&R->f[0], &R->f[1], shell, edge) != QAWS_STATUS_OK || R->f[0] == BO_NONE || R->f[1] == BO_NONE || R->f[0] == R->f[1])
		return QAWS_STATUS_INVALID_ARGUMENT;
	qaws_brep_get_edge_vertices(&R->v[0], &R->v[1], shell, edge);
	qaws_brep_get_vertex_position(&p[0], shell, R->v[0]), qaws_brep_get_vertex_position(&p[1], shell, R->v[1]);
	bo_v3(R->x[0], p[0]), bo_v3(R->x[1], p[1]);
	R->r = r;
	R->mate[0] = R->mate[1] = BO_NONE;
	R->curve = qaws_internal_brep_edge_curve(shell, edge);
	R->t[1] = 1;
	if (R->curve)
	{
		qaws_range const g = qaws_curve_get_parameter_range(R->curve);
		R->t[0] = (double)g.min_value, R->t[1] = (double)g.max_value;
	}
	if (R->v[0] == R->v[1])
	{
		double a[3], b[3];
		if (!R->curve)
			return QAWS_STATUS_INVALID_ARGUMENT;
		bo_rail(R, R->t[0], x, a), bo_rail(R, R->t[1], x, b);
		bo_unit(a), bo_unit(b);
		R->closed = bo_dot(a, b) > 0.9999;
	}
	R->to[0] = R->t[0], R->to[1] = R->t[1];
	bo_rail(R, 0.5 * (R->t[0] + R->t[1]), x, t);
	bo_unit(t);
	for (k = 0; k < 2; k++)
		bo_closest_in(&B->f[R->f[k]], x, 1, q), bo_outward(&B->f[R->f[k]], q, m[k]);
	/* the second face is on the edge's right: that way it goes from it */
	bo_cross(d, t, m[1]);
	R->sign = bo_dot(d, m[0]) < 0 ? 1 : -1;
	return fabs(bo_dot(d, m[0])) > 1e-3 ? QAWS_STATUS_OK : QAWS_STATUS_INVALID_ARGUMENT;
}

/* the way out of R at its end e, a unit vector, and the outward normals of its faces there */
static void bo_way_out(bo const* B, bo_round const* R, unsigned int e, double* d, double m[2][3])
{
	double x[3], q[2];
	unsigned int k;
	bo_rail(R, R->t[e], x, d);
	bo_unit(d);
	if (!e)
		d[0] = -d[0], d[1] = -d[1], d[2] = -d[2];
	for (k = 0; k < 2; k++)
		bo_closest_in(&B->f[R->f[k]], x, 1, q), bo_outward(&B->f[R->f[k]], q, m[k]);
}

/* the ball goes straight on from R's end e to Q's end g */
static int bo_goes_on(bo const* B, bo_round const* R, unsigned int e, bo_round const* Q, unsigned int g)
{
	double a[3], b[3], m[2][3], n[2][3];
	if (R->closed || Q->closed || R->v[e] != Q->v[g] || R->sign != Q->sign)
		return 0;
	bo_way_out(B, R, e, a, m), bo_way_out(B, Q, g, b, n);
	return bo_dot(a, b) < -0.99999 && ((bo_dot(m[0], n[0]) > 0.99999 && bo_dot(m[1], n[1]) > 0.99999)
		|| (bo_dot(m[0], n[1]) > 0.99999 && bo_dot(m[1], n[0]) > 0.99999));
}

/* the edges asked for, and those the ball rolls on to from them */
static qaws_status bo_rounds_gather(bo const* B, qaws_brep_shell const* shell, qaws_brep_edge_id const* edges, unsigned int count, double r, bo_rounds* L)
{
	unsigned int const ne = qaws_brep_get_edge_count(shell);
	unsigned char* taken = (unsigned char*)qaws_internal_zalloc((size_t)ne + 1, 1);
	unsigned int i, j, e, g;
	qaws_status st = taken ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		if (edges[i] >= ne)
			st = QAWS_STATUS_INVALID_ARGUMENT;
		else if (!taken[edges[i]])
		{
			taken[edges[i]] = 1;
			if (!BO_ROOM(L, a, n, cap))
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
				st = bo_round_make(B, shell, edges[i], r, &L->a[L->n]);
			L->n += st == QAWS_STATUS_OK;
		}
	}
	for (i = 0; i < L->n && st == QAWS_STATUS_OK; i++)
		for (j = 0; j < ne && st == QAWS_STATUS_OK; j++)
		{
			bo_round Q;
			unsigned int v[2];
			int on = 0;
			qaws_brep_get_edge_vertices(&v[0], &v[1], shell, j);
			if (taken[j] || (v[0] != L->a[i].v[0] && v[0] != L->a[i].v[1] && v[1] != L->a[i].v[0] && v[1] != L->a[i].v[1])
				|| bo_round_make(B, shell, j, r, &Q) != QAWS_STATUS_OK)
				continue;
			for (e = 0; e < 2; e++)
				for (g = 0; g < 2; g++)
					on = on || bo_goes_on(B, &L->a[i], e, &Q, g);
			if (!on)
				continue;
			taken[j] = 1;
			if (!BO_ROOM(L, a, n, cap))
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			else
				L->a[L->n++] = Q;
		}
	qaws_internal_free(taken);
	return st;
}

/* the ball at rest in the corner of three faces, from c on: its centre and contacts */
static int bo_rest(bo const* B, unsigned int const* f, double sign, double r, double* c, double x[3][3])
{
	double q[3][2], n[3][3], d[3], last = HUGE_VAL;
	unsigned int it, k;
	for (k = 0; k < 3; k++)
		bo_closest_in(&B->f[f[k]], c, 1, q[k]);
	for (it = 0; it < 40; it++)
	{
		double o[3], g;
		for (k = 0; k < 3; k++)
			d[k] = bo_touch(&B->f[f[k]], c, sign, r, x[k], q[k], n[k]);
		memcpy(o, c, sizeof o);
		if (!bo_planes(c, (double const (*)[3])n, d))
			return 0;
		g = bo_dist(o, c);
		if (g <= (QAWS_SCALAR_IS_FLOAT ? 1e-7 : 1e-15) * B->ext || (g <= B->fit && g >= last))
			break;
		last = g;
	}
	for (k = 0; k < 3; k++)
		bo_touch(&B->f[f[k]], c, sign, r, x[k], q[k], n[k]);
	return it < 40;
}

/* the ball's part between its contacts x[0], x[1], x[2]: a patch turned from the last one as its pole, cut along the arc
   from the first to the second */
static qaws_status bo_ball_patch(bo const* B, bo_skin* K, double const* c, double const x[3][3], double r, qaws_curve** cv, qaws_surface** base)
{
	double n[3][3], ex[3], ey[3], th[2], al, cl, sl, top, ct, st2, k2;
	qaws_vec3 p[9];
	qaws_scalar w[9];
	unsigned int i, j, k;
	qaws_status st;
	for (i = 0; i < 3; i++)
	{
		for (k = 0; k < 3; k++)
			n[i][k] = (x[i][k] - c[k]) / r;
		bo_unit(n[i]);
	}
	for (i = 0; i < 2; i++)
		th[i] = acos(bo_clamp(bo_dot(n[i], n[2]), -1, 1));
	for (k = 0; k < 3; k++)
		ex[k] = n[0][k] - cos(th[0]) * n[2][k], ey[k] = n[1][k] - cos(th[1]) * n[2][k];
	bo_unit(ex), bo_unit(ey);
	al = acos(bo_clamp(bo_dot(ex, ey), -1, 1));
	for (cl = bo_dot(ex, ey), k = 0; k < 3; k++)
		ey[k] -= cl * ex[k];
	bo_unit(ey);
	/* down to the lowest of the arc: it may hang under both its ends */
	for (top = fmax(th[0], th[1]), i = 1; i < 32; i++)
	{
		double y[3];
		for (k = 0; k < 3; k++)
			y[k] = n[0][k] * (32 - i) + n[1][k] * i;
		bo_unit(y);
		top = fmax(top, acos(bo_clamp(bo_dot(y, n[2]), -1, 1)));
	}
	top = th[0] == top && th[1] == top ? top : top + 0.02;
	if (al > 3.0 || top > 3.0)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	/* a rational quadratic each way: (sin, cos) of the angle from the pole, turned */
	cl = cos(0.5 * al), sl = sin(0.5 * al), ct = cos(0.5 * top), st2 = sin(0.5 * top), k2 = st2 / ct;
	for (i = 0; i < 3; i++)            /* the turn: 0, half, all */
		for (j = 0; j < 3; j++)        /* from the pole down */
		{
			double const rad = j == 0 ? 0 : j == 1 ? k2 : sin(top), up = j == 0 ? 1 : j == 1 ? 1 : cos(top);
			double const a = i == 0 ? 1 : i == 1 ? 1 : cos(al), b = i == 0 ? 0 : i == 1 ? sl / cl : sin(al);
			double y[3];
			for (k = 0; k < 3; k++)
				y[k] = c[k] + r * (rad * (a * ex[k] + b * ey[k]) + up * n[2][k]);
			p[3 * i + j] = bo_vec(y);
			w[3 * i + j] = (qaws_scalar)((i == 1 ? cl : 1) * (j == 1 ? ct : 1));
		}
	st = bo_net(base, p, w, 3, 3, 2, NULL, 0);
	if (st != QAWS_STATUS_OK)
		return st;
	/* an angle g of g1 is at tan(g / 2) / (sin(g1 / 2) + tan(g / 2) (1 - cos(g1 / 2))) of its rational quadratic */
	{
		enum { N = 64 };
		double const arc = acos(bo_clamp(bo_dot(n[0], n[1]), -1, 1));
		double uv[2 * (3 * N + 1)], e[2 * 2], line[2][2 * 4];
		qaws_trim_loop loop;
		qaws_surface_trim_desc td;
		qaws_surface* s = NULL;
		double pt[N + 1][2], d[N + 1][2], out[3];
		unsigned int nc = 0;
		for (i = 0; i <= N; i++)
			for (j = 0; j < 5; j++)
			{
				static double const wt[5] = { 1, -8, 0, 8, -1 };
				double const h = 1e-3, g = (double)i / N + h * ((double)j - 2);
				double y[3], a, b, ta, tb;
				for (k = 0; k < 3; k++)
					y[k] = (sin((1 - g) * arc) * n[0][k] + sin(g * arc) * n[1][k]) / sin(arc);
				b = atan2(sqrt(fmax(0, bo_dot(y, ex) * bo_dot(y, ex) + bo_dot(y, ey) * bo_dot(y, ey))), bo_dot(y, n[2]));
				a = atan2(bo_dot(y, ey), bo_dot(y, ex));
				ta = tan(0.5 * a), tb = tan(0.5 * b);
				e[0] = ta / (sl + ta * (1 - cl)), e[1] = tb / (st2 + tb * (1 - ct));
				if (j == 0)
					d[i][0] = d[i][1] = 0;
				if (j == 2)
					pt[i][0] = e[0], pt[i][1] = e[1];
				d[i][0] += wt[j] * e[0] / (12 * h) / N, d[i][1] += wt[j] * e[1] / (12 * h) / N;
			}
		pt[0][0] = 0, pt[N][0] = 1;
		for (i = 0; i <= N; i++)
			for (k = 0; k < 2; k++)
			{
				uv[6 * i + k] = bo_clamp(pt[i][k], 0, 1);
				if (i)
					uv[6 * i - 2 + k] = pt[i][k] - d[i][k] / 3;
				if (i < N)
					uv[6 * i + 2 + k] = pt[i][k] + d[i][k] / 3;
			}
		for (i = 0; i < 4; i++)
		{
			line[0][2 * i] = 0, line[0][2 * i + 1] = uv[1] * i / 3;
			line[1][2 * i] = 1, line[1][2 * i + 1] = uv[6 * N + 1] * (3 - i) / 3;
		}
		st = qaws_internal_bezier_chain(&cv[0], line[0], 3, 1, NULL);
		nc += st == QAWS_STATUS_OK;
		if (st == QAWS_STATUS_OK)
			st = qaws_internal_bezier_chain(&cv[1], uv, 3, N, NULL), nc += st == QAWS_STATUS_OK;
		if (st == QAWS_STATUS_OK)
			st = qaws_internal_bezier_chain(&cv[2], line[1], 3, 1, NULL), nc += st == QAWS_STATUS_OK;
		if (st == QAWS_STATUS_OK)
		{
			/* the pole's side closes it */
			double const top0[8] = { 1, 0, 2.0 / 3, 0, 1.0 / 3, 0, 0, 0 };
			st = qaws_internal_bezier_chain(&cv[3], top0, 3, 1, NULL);
		}
		if (st != QAWS_STATUS_OK)
			return st;
		loop.curves = (qaws_curve const* const*)cv, loop.curve_count = 4, loop.is_outer = 1;
		td.base = *base, td.loops = &loop, td.loop_count = 1;
		st = qaws_surface_create_trimmed(&s, &td);
		if (st != QAWS_STATUS_OK)
			return st;
		for (k = 0; k < 3; k++)
			out[k] = -(n[0][k] + n[1][k] + n[2][k]);
		(void)B;
		return bo_skin_add(K, s, out);
	}
}

/* the solid in the corner where three fillets meet: a[i] ends there with its end e[i] */
static qaws_status bo_corner_solid(bo const* B, bo_rounds* L, unsigned int const* a, unsigned int const* e)
{
	bo_round* R[3];
	unsigned int f[3], i, j, k, nf = 0;
	double c[3] = { 0, 0, 0 }, x[3][3], y[3][BO_ROW], z[3], n[3][3], d[3];
	bo_skin K;
	qaws_curve* cv[4] = { NULL, NULL, NULL, NULL };
	qaws_surface* base = NULL;
	qaws_brep_shell* S = NULL;
	qaws_status st = QAWS_STATUS_OK;
	memset(&K, 0, sizeof K);
	for (i = 0; i < 3; i++)
	{
		R[i] = &L->a[a[i]];
		for (j = 0; j < 2; j++)
		{
			for (k = 0; k < nf && f[k] != R[i]->f[j]; k++)
				;
			if (k == nf && nf == 3)
				return QAWS_STATUS_UNSUPPORTED_OPERATION;
			if (k == nf)
				f[nf++] = R[i]->f[j];
		}
	}
	if (nf != 3)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	for (i = 0; i < 3; i++)
	{
		bo_ball b;
		if (!bo_roll(B, R[i], R[i]->t[e[i]], 1, &b))
			return QAWS_STATUS_OUT_OF_RANGE;
		for (k = 0; k < 3; k++)
			c[k] += b.c[k] / 3;
	}
	if (!bo_rest(B, f, R[0]->sign, R[0]->r, c, x))
		return QAWS_STATUS_OUT_OF_RANGE;
	for (i = 0; i < 3; i++)
	{
		/* the edge's fillet ends where its plane goes through the ball's centre */
		double t = R[i]->t[e[i]], p[3], g[3], u, h, other = R[i]->to[1 - e[i]];
		unsigned int it, m[2];
		for (it = 0; it < 30; it++)
		{
			bo_rail(R[i], t, p, g);
			for (k = 0; k < 3; k++)
				p[k] = c[k] - p[k];
			u = bo_dot(p, g) / bo_dot(g, g);
			t += u;
			if (fabs(u) <= 1e-15 * (R[i]->t[1] - R[i]->t[0]))
				break;
		}
		h = e[i] ? t - other : other - t;
		if (!(h > 1e-6 * (R[i]->t[1] - R[i]->t[0])))
			return QAWS_STATUS_OUT_OF_RANGE;
		R[i]->to[e[i]] = t;
		R[i]->flush[e[i]] = 1;
		for (j = 0; j < 2; j++)
			for (m[j] = 0; f[m[j]] != R[i]->f[j]; m[j]++)
				;
		if (!bo_arc(c, x[m[0]], x[m[1]], R[i]->r, y[i]) || !bo_ridge(R[i], t, c, y[i]))
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		/* its flat end, facing away from the corner: along the edge */
		for (k = 0; k < 3; k++)
			g[k] = e[i] ? -g[k] : g[k];
		st = bo_end(&K, y[i], g);
		if (st != QAWS_STATUS_OK)
			goto done;
	}
	/* the corner's own ridge point: past where the tangent planes at the contacts meet */
	memcpy(z, c, sizeof z);
	for (i = 0; i < 3; i++)
	{
		for (k = 0; k < 3; k++)
			n[i][k] = (x[i][k] - c[k]) / R[0]->r;
		d[i] = (1 + R[0]->deep) * R[0]->r;
	}
	if (!bo_planes(z, (double const (*)[3])n, d))
	{
		st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		goto done;
	}
	/* two flat triangles a face: its contact, the ridge of one of its two edges, the corner's */
	for (i = 0; i < 3; i++)
		for (j = 0; j < 2 && st == QAWS_STATUS_OK; j++)
		{
			unsigned int const m = R[i]->f[j] == f[0] ? 0 : R[i]->f[j] == f[1] ? 1 : 2;
			qaws_vec3 p[4];
			qaws_scalar const w[4] = { 1, 1, 1, 1 };
			qaws_surface* s;
			double u[3], v[3], out[3], in[3];
			p[0] = p[1] = bo_vec(x[m]), p[2] = bo_vec(y[i] + 10), p[3] = bo_vec(z);
			for (k = 0; k < 3; k++)
				u[k] = y[i][10 + k] - x[m][k], v[k] = z[k] - x[m][k], in[k] = (x[0][k] + x[1][k] + x[2][k]) / 3 - x[m][k];
			bo_cross(out, u, v);
			if (bo_dot(out, in) > 0)
				out[0] = -out[0], out[1] = -out[1], out[2] = -out[2];
			st = bo_net(&s, p, w, 2, 2, 1, NULL, 0);
			if (st == QAWS_STATUS_OK)
				st = bo_skin_add(&K, s, out);
		}
	if (st == QAWS_STATUS_OK)
		st = bo_ball_patch(B, &K, c, (double const (*)[3])x, R[0]->r, cv, &base);
	if (st == QAWS_STATUS_OK)
		st = bo_skin_solid(B, &K, &S);
	if (st == QAWS_STATUS_OK && !BO_ROOM(L, more, nmore, capmore))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
	{
		L->more[L->nmore].solid = S, L->more[L->nmore].sign = R[0]->sign, L->more[L->nmore++].ball = 1;
		/* the ball touches the faces in a point each */
		for (i = 0; i < 3 && st == QAWS_STATUS_OK; i++)
			st = bo_skip_pair(L, base, B->f[f[i]].base);
		for (i = 0; i < 4; i++)
		{
			if (st == QAWS_STATUS_OK)
				st = qaws_internal_brep_own_curve(S, cv[i]), cv[i] = NULL;
		}
		if (st == QAWS_STATUS_OK)
			st = qaws_internal_brep_own_surface(S, base), base = NULL;
		S = NULL;
	}
done:
	for (i = 0; i < K.n; i++)
		qaws_surface_destroy(K.s[i]);
	qaws_brep_destroy(S);
	for (i = 0; i < 4; i++)
		qaws_curve_destroy(cv[i]);
	qaws_surface_destroy(base);
	return st;
}

/* R's solid cut off at face g, kept on the side the edge is on */
static qaws_status bo_cut_off(bo const* B, bo_round* R, unsigned int e, unsigned int g, double const* m, double size)
{
	bo_face const* f = &B->f[g];
	qaws_surface const* s = f->base;
	qaws_surface* own = NULL;
	qaws_brep_shell *sheet = NULL, *out = NULL;
	qaws_brep_ops_desc d;
	int rev = f->rev;
	qaws_status st = QAWS_STATUS_OK;
	if (f->flat)
	{
		qaws_surface_bilinear_desc b;
		double u[3] = { 0, 0, 0 }, v[3], p[4][3];
		unsigned int k;
		u[fabs(m[0]) < 0.6 ? 0 : fabs(m[1]) < 0.6 ? 1 : 2] = 1;
		bo_cross(v, m, u), bo_unit(v), bo_cross(u, v, m);
		for (k = 0; k < 3; k++)
		{
			p[0][k] = R->x[e][k] - size * (u[k] + v[k]), p[1][k] = R->x[e][k] + size * (u[k] - v[k]);
			p[2][k] = R->x[e][k] - size * (u[k] - v[k]), p[3][k] = R->x[e][k] + size * (u[k] + v[k]);
		}
		b.p00 = bo_vec(p[0]), b.p10 = bo_vec(p[1]), b.p01 = bo_vec(p[2]), b.p11 = bo_vec(p[3]);
		st = qaws_surface_create_bilinear(&own, &b);
		s = own, rev = 0;               /* (u x v is m) */
	}
	memset(&d, 0, sizeof d);
	d.tolerance = (qaws_scalar)B->tol;
	if (st == QAWS_STATUS_OK)
		st = qaws_brep_sew(&sheet, NULL, &s, &rev, 1, &d);
	if (st == QAWS_STATUS_OK && own)
		st = qaws_internal_brep_own_surface(sheet, own), own = NULL;
	if (st == QAWS_STATUS_OK)
		st = qaws_brep_boolean(&out, NULL, R->solid, sheet, R->sign > 0 ? QAWS_BREP_DIFFERENCE : QAWS_BREP_INTERSECTION, &d);
	if (st == QAWS_STATUS_OK)
	{
		qaws_brep_destroy(R->solid);
		R->solid = out;
	}
	qaws_surface_destroy(own);
	qaws_brep_destroy(sheet);
	return st;
}

/* the ball's row at R's end e moved out by far, and how wide it is about the vertex there */
static int bo_section(bo const* B, bo_round const* R, unsigned int e, double far, double* y, double* wide)
{
	double x[3], d[3];
	unsigned int k;
	bo_ball b;
	bo_rail(R, R->t[e], x, d);
	if (!bo_roll(B, R, 0.5 * (R->t[0] + R->t[1]), 1, &b) || !bo_roll(B, R, R->t[e], 0, &b)
		|| !bo_row(B, R, R->t[e] + (e ? 1 : -1) * far / sqrt(bo_dot(d, d)), &b, y))
		return 0;
	*wide = 0;
	for (k = 0; k < 3; k++)
		d[k] = y[3 + k] / y[6];
	*wide = fmax(fmax(bo_dist(y, R->x[e]), bo_dist(d, R->x[e])), fmax(bo_dist(y + 7, R->x[e]), bo_dist(y + 10, R->x[e])));
	return 1;
}

/* how R ends at its vertices: on into the next fillet, into a corner's ball, past the end faces, or at them, where it is
   to be cut off; its solid, not cut yet */
static qaws_status bo_round_ends(bo const* B, qaws_brep_shell const* shell, bo_rounds* L, unsigned int at)
{
	bo_round* R = &L->a[at];
	unsigned int e, i, j, k;
	qaws_status st = QAWS_STATUS_OK;
	for (e = 0; e < 2 && !R->closed; e++)
	{
		double d[3], m[2][3], y[BO_ROW], w, far = 0, past = 0.02 * R->r;
		unsigned int faces[64], nf = 64, ng = 0, tries;
		if (R->flush[e])
			continue;
		if (qaws_brep_get_vertex_faces(faces, &nf, shell, 64, R->v[e]) != QAWS_STATUS_OK)
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		bo_way_out(B, R, e, d, m);
		if (R->mate[e] != BO_NONE)
		{
			/* past all of the other */
			bo_round const* Q = &L->a[R->mate[e]];
			if (!bo_section(B, Q, Q->v[0] == R->v[e] ? 0 : 1, 0, y, &w))
				return QAWS_STATUS_OUT_OF_RANGE;
			past = 1.1 * w;
		}
		for (tries = 0; tries < 8; tries++)
		{
			double need = 0;
			if (!bo_section(B, R, e, far, y, &w))
				return QAWS_STATUS_OUT_OF_RANGE;
			R->size = fmax(R->size, w);
			for (i = 0, ng = 0; i < nf; i++)
			{
				double q[2], n[3], s;
				if (faces[i] == R->f[0] || faces[i] == R->f[1])
					continue;
				bo_closest_in(&B->f[faces[i]], R->x[e], 1, q);
				bo_outward(&B->f[faces[i]], q, n);
				s = bo_dot(n, d);
				if (fabs(s) < 0.05)
					return QAWS_STATUS_UNSUPPORTED_OPERATION;
				ng++;
				for (k = 0; k < 4; k++)
				{
					double const* p = y + (k == 0 ? 0 : k == 1 ? 7 : k == 2 ? 10 : 3);
					double g = 0;
					for (j = 0; j < 3; j++)
						g += ((k == 3 ? p[j] / y[6] : p[j]) - R->x[e][j]) * n[j];
					g = s > 0 ? g : -g;
					need = fmax(need, g < past ? (past + 0.08 * R->r - g) / fabs(s) : 0);
				}
				if (tries == 0 && (s > 0) != (R->sign > 0))
				{
					if (R->ncut[e] == BO_ENDS)
						return QAWS_STATUS_UNSUPPORTED_OPERATION;
					memcpy(R->m[e][R->ncut[e]], n, sizeof n), R->cut[e][R->ncut[e]++] = faces[i];
				}
			}
			if (need <= 0)
				break;
			far += need;
		}
		/* an edge ending where nothing else ends it: the ball has nowhere to stop */
		if (!ng || tries == 8)
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
		bo_rail(R, R->t[e], y, d);
		R->to[e] = R->t[e] + (e ? 1 : -1) * far / sqrt(bo_dot(d, d));
	}
	st = bo_round_solid(B, R);
	for (e = 0; e < 2 && st == QAWS_STATUS_OK; e++)
	{
		st = bo_skip_pair(L, R->s[0], B->f[R->f[e]].base);
		if (st == QAWS_STATUS_OK)
			st = bo_skip_pair(L, R->s[1 + e], B->f[R->f[e]].base);
	}
	return st;
}

/* where only two rounds meet, and each would stop at the face the other goes along, they go on past the corner until
   they meet: what both have in common there is a solid of its own */
static void bo_mates(bo const* B, qaws_brep_shell const* shell, bo_rounds* L)
{
	unsigned int i, j, e, g, k;
	for (i = 0; i < L->n; i++)
		for (e = 0; e < 2; e++)
		{
			unsigned int n = 0, ne = 64, edge[64], real = 0, at = 0, end = 0, stop = 0;
			bo_round *R = &L->a[i], *Q;
			for (j = 0; j < L->n; j++)
				for (g = 0; g < 2; g++)
					if (!R->closed && !L->a[j].closed && (j != i || g != e) && L->a[j].v[g] == R->v[e])
						at = j, end = g, n++;
			Q = &L->a[at];
			if (n != 1 || at <= i || Q->sign != R->sign || R->flush[e] || Q->flush[end]
				|| qaws_brep_get_vertex_edges(edge, &ne, shell, 64, R->v[e]) != QAWS_STATUS_OK)
				continue;
			for (j = 0; j < ne; j++)
			{
				qaws_brep_face_id fa = 0, fb = 0;
				qaws_brep_get_edge_faces(&fa, &fb, shell, edge[j]);
				real += fa != fb;
			}
			for (k = 0; k < 4 && real == 3; k++)
			{
				bo_round const *a = k / 2 ? Q : R, *b = k / 2 ? R : Q;
				unsigned int const f = b->f[k % 2];
				double d[3], m[2][3], q[2], o[3];
				if (f == a->f[0] || f == a->f[1])
					continue;
				bo_way_out(B, a, k / 2 ? end : e, d, m);
				bo_closest_in(&B->f[f], R->x[e], 1, q);
				bo_outward(&B->f[f], q, o);
				stop += bo_dot(o, d) * a->sign < 0;
			}
			if (stop == 2)
				R->mate[e] = at, Q->mate[end] = i;
		}
}

static void bo_rounds_free(bo_rounds* L)
{
	unsigned int i;
	for (i = 0; i < L->n; i++)
		qaws_brep_destroy(L->a[i].solid);
	for (i = 0; i < L->nmore; i++)
		qaws_brep_destroy(L->more[i].solid);
	qaws_internal_free(L->a);
	qaws_internal_free(L->more);
	qaws_internal_free((void*)L->skip);
}

/* x at q, a point of the face's surface, is in the shell there: in the face, or in one going on over the same surface; how
   far it is from the face's sides, and the nearest of them */
static int bo_held(bo const* B, unsigned int face, double const* x, double const* q, double* d, unsigned int* side)
{
	bo_face const* f = &B->f[face];
	unsigned int i;
	double t;
	*d = HUGE_VAL, *side = BO_NONE;
	for (i = f->ps; i < f->ps + f->npth; i++)
	{
		double const e = B->p[i].point ? bo_dist(B->p[i].x, x) : bo_near(B, &B->p[i], B->p[i].t0, B->p[i].t1, x, &t);
		if (e < *d)
			*d = e, *side = i;
	}
	if (*d <= B->tol)
		return 1;
	for (i = 0; i < B->nf; i++)
		if (B->f[i].base == f->base && bo_inside(B, i, q))
			return 1;
	return 0;
}

/* the ball rolled from a to t, its contacts all the way inside its faces' sides: a stretch longer than the way to the nearest
   side is halved. 1: they are; 0: the ball finds no place; -1: a contact leaves, over *side; the ball at t in *to */
static int bo_stays(bo const* B, bo_round const* R, bo_ball const* a, double t, unsigned int depth, bo_ball* to, unsigned int* side)
{
	unsigned int k, near = 0;
	*to = *a;
	if (!bo_roll(B, R, t, 0, to))
		return 0;
	for (k = 0; k < 2; k++)
	{
		double d0, d1;
		unsigned int s0;
		bo_held(B, R->f[k], a->x[k], a->q[k], &d0, &s0);
		if (!bo_held(B, R->f[k], to->x[k], to->q[k], &d1, side))
		{
			/* (the side it went over is the one next to the place it left at) */
			if (!depth)
			{
				*side = s0;
				return -1;
			}
			near = 1;
		}
		near |= fmin(d0, d1) <= 1.5 * bo_dist(a->x[k], to->x[k]);
	}
	if (near && depth)
	{
		bo_ball m;
		int const g = bo_stays(B, R, a, 0.5 * (a->t + t), depth - 1, &m, side);
		return g == 1 ? bo_stays(B, R, &m, t, depth - 1, to, side) : g;
	}
	return 1;
}

/* the ball touches both faces inside their sides all along the edge. Towards an open end a contact may leave over a side
   from the vertex there: the end face or the next round takes it up; not before the last quarter */
static int bo_fits(bo const* B, bo_round const* R)
{
	unsigned int const n = 32;
	double const h = (R->t[1] - R->t[0]) / (2 * n);
	unsigned int e, i, k, side;
	bo_ball mid, a, b;
	double d;
	if (!bo_roll(B, R, 0.5 * (R->t[0] + R->t[1]), 1, &mid))
		return 0;
	for (k = 0; k < 2; k++)
		if (!bo_held(B, R->f[k], mid.x[k], mid.q[k], &d, &side))
			return 0;
	for (e = 0; e < 2; e++)
		for (a = mid, i = 1; i <= n; i++, a = b)
		{
			int const g = bo_stays(B, R, &a, i == n ? R->t[e] : mid.t + (e ? h : -h) * i, 8, &b, &side);
			bo_path const* P;
			if (g == 1)
				continue;
			if (g == 0 && (R->closed || 2 * i <= n))
				return 0;
			if (g == 0)
				break;
			P = &B->p[side];
			if (R->closed || 2 * i <= n || (bo_dist(P->x, R->x[e]) > B->tol && bo_dist(P->x + 3 * (size_t)(P->n - 1), R->x[e]) > B->tol))
				return 0;
			break;
		}
	return 1;
}

/* the fillet with its solids' ridges that deep; *bare: a part of their walls was left in the result */
static qaws_status bo_fillet(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* shell,
	qaws_brep_edge_id const* edges, unsigned int count, double r, double deep, int* bare, qaws_brep_ops_desc const* desc)
{
	bo B;
	bo_rounds L;
	qaws_brep_ops_desc d;
	qaws_brep_shell* S = NULL;
	unsigned int i, j, e, g;
	qaws_status st;
	bo_clear(out_shell, out_report);
	*bare = 0;
	memset(&L, 0, sizeof L);
	bo_start(&B, desc);
	st = bo_add_shell(&B, shell, 0);
	if (st == QAWS_STATUS_OK)
	{
		bo_scale(&B);
		st = bo_sides(&B);
	}
	if (st == QAWS_STATUS_OK)
		st = bo_rounds_gather(&B, shell, edges, count, r, &L);
	for (i = 0; i < L.n && st == QAWS_STATUS_OK; i++)
	{
		bo_round* R = &L.a[i];
		R->deep = deep;
		if (!bo_fits(&B, R))
			st = QAWS_STATUS_OUT_OF_RANGE;
		for (j = 0; j < L.n; j++)
			for (e = 0; e < 2; e++)
				for (g = 0; g < 2 && (i != j || e != g); g++)
					R->flush[e] = R->flush[e] || bo_goes_on(&B, R, e, &L.a[j], g);
	}
	/* three alike at one vertex, and nothing else there: a ball rests in the corner */
	for (i = 0; i < 2 * L.n && st == QAWS_STATUS_OK; i++)
	{
		unsigned int a[3], end[3], n = 0, ne = 64, edge[64], real = 0;
		unsigned int const v = L.a[i / 2].v[i % 2];
		for (j = 0; j < 2 * L.n; j++)
			if (!L.a[j / 2].closed && L.a[j / 2].v[j % 2] == v)
			{
				if (n < 3)
					a[n] = j / 2, end[n] = j % 2;
				n++;
				if (L.a[j / 2].sign != L.a[i / 2].sign)
					st = QAWS_STATUS_UNSUPPORTED_OPERATION;
			}
		if (st != QAWS_STATUS_OK || n != 3 || a[0] != i / 2 || end[0] != i % 2 || L.a[a[0]].flush[end[0]] || L.a[a[1]].sign != L.a[a[0]].sign || L.a[a[2]].sign != L.a[a[0]].sign
			|| qaws_brep_get_vertex_edges(edge, &ne, shell, 64, v) != QAWS_STATUS_OK)
			continue;
		for (j = 0; j < ne; j++)
		{
			qaws_brep_face_id fa = 0, fb = 0;
			qaws_brep_get_edge_faces(&fa, &fb, shell, edge[j]);
			real += fa != fb;
		}
		if (real == 3)
			st = bo_corner_solid(&B, &L, a, end);
	}
	bo_mates(&B, shell, &L);
	for (i = 0; i < L.n && st == QAWS_STATUS_OK; i++)
		st = bo_round_ends(&B, shell, &L, i);
	memset(&d, 0, sizeof d);
	d.tolerance = (qaws_scalar)B.tol;
	for (i = 0; i < L.n && st == QAWS_STATUS_OK; i++)
		for (e = 0; e < 2 && st == QAWS_STATUS_OK; e++)
			if (L.a[i].mate[e] != BO_NONE && L.a[i].mate[e] > i)
			{
				if (!BO_ROOM(&L, more, nmore, capmore))
					st = QAWS_STATUS_ALLOCATION_FAILURE;
				else
				{
					memset(&L.more[L.nmore], 0, sizeof *L.more);
					L.more[L.nmore].sign = L.a[i].sign;
					st = qaws_brep_boolean(&L.more[L.nmore++].solid, NULL, L.a[i].solid, L.a[L.a[i].mate[e]].solid, QAWS_BREP_INTERSECTION, &d);
				}
			}
	for (i = 0; i < L.n && st == QAWS_STATUS_OK; i++)
		for (e = 0; e < 2; e++)
			for (j = 0; j < L.a[i].ncut[e] && st == QAWS_STATUS_OK; j++)
				st = bo_cut_off(&B, &L.a[i], e, L.a[i].cut[e][j], L.a[i].m[e][j], 3 * (L.a[i].size + r));
	/* neighbours' surfaces run into one another without an angle, or touch in a point */
	for (i = 0; i < L.n && st == QAWS_STATUS_OK; i++)
	{
		for (j = i + 1; j < L.n && st == QAWS_STATUS_OK; j++)
			for (e = 0; e < 4 && st == QAWS_STATUS_OK; e++)
				if (L.a[i].v[e / 2] == L.a[j].v[e % 2] && L.a[i].flush[e / 2] && L.a[j].flush[e % 2])
					st = bo_skip_pair(&L, L.a[i].s[0], L.a[j].s[0]);
		for (j = 0; j < L.nmore && st == QAWS_STATUS_OK; j++)
		{
			if (!L.more[j].ball)
				continue;
			qaws_surface const* s = NULL;
			qaws_brep_get_face_surface(&s, L.more[j].solid, qaws_brep_get_face_count(L.more[j].solid) - 1);
			st = bo_skip_pair(&L, L.a[i].s[0], qaws_internal_trim_base(s));
		}
	}
	memset(&d, 0, sizeof d);
	if (desc)
		d = *desc;
	d.tolerance = (qaws_scalar)B.tol;
	for (i = 0; i < L.n + L.nmore && st == QAWS_STATUS_OK; i++)
	{
		qaws_brep_ops_report rep;
		qaws_brep_shell* N = NULL;
		double const sign = i < L.n ? L.a[i].sign : L.more[i - L.n].sign;
		st = bo_boolean(&N, &rep, S ? S : shell, i < L.n ? L.a[i].solid : L.more[i - L.n].solid, sign > 0 ? QAWS_BREP_DIFFERENCE : QAWS_BREP_UNION, &d, L.skip, L.nskip);
		qaws_brep_destroy(S);
		S = N;
		if (out_report && st == QAWS_STATUS_OK)
		{
			out_report->tolerance = rep.tolerance;
			out_report->gap = rep.gap;
			out_report->cut_count += rep.cut_count, out_report->overlap_count += rep.overlap_count;
		}
	}
	/* the walls from the contacts to the ridge are inside what was added to, outside what was taken from: none is seen */
	for (g = 0; st == QAWS_STATUS_OK && g < qaws_brep_get_face_count(S); g++)
	{
		qaws_surface const *s = NULL, *base;
		qaws_brep_get_face_surface(&s, S, g);
		base = qaws_internal_trim_base(s);
		base = base ? base : s;
		for (i = 0; i < L.n; i++)
			*bare |= base == L.a[i].s[1] || base == L.a[i].s[2];
		for (i = 0; i < L.nmore; i++)
			for (j = 0; L.more[i].ball && j + 1 < qaws_brep_get_face_count(L.more[i].solid); j++)
			{
				qaws_surface const* w = NULL;
				qaws_brep_get_face_surface(&w, L.more[i].solid, j);
				*bare |= base == w || base == qaws_internal_trim_base(w);
			}
	}
	if (*bare)
		st = QAWS_STATUS_OUT_OF_RANGE;
	/* an added part's flat ends, and what is left where one was cut off, go on from the faces round them */
	for (i = 0; i < L.n && L.a[i].sign > 0 && !L.a[i].ncut[0] && !L.a[i].ncut[1]; i++)
		;
	if (i < L.n && st == QAWS_STATUS_OK)
	{
		qaws_brep_shell* N = NULL;
		qaws_brep_ops_report rep;
		st = qaws_brep_merge_faces(&N, &rep, S, &d);
		if (out_report && st == QAWS_STATUS_OK)
			out_report->gap = rep.gap;
		qaws_brep_destroy(S);
		S = N;
	}
	bo_rounds_free(&L);
	bo_free(&B);
	if (st != QAWS_STATUS_OK)
	{
		qaws_brep_destroy(S);
		bo_clear(NULL, out_report);
		return st;
	}
	*out_shell = S;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_fillet(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* shell,
	qaws_brep_edge_id const* edges, unsigned int count, qaws_scalar radius, qaws_brep_ops_desc const* desc)
{
	/* a shallow ridge stays in thin material, a deep one behind faces bending away */
	static double const deep[4] = { 0.25, 0.05, 0.6, 0.01 };
	unsigned int i;
	int bare = 0;
	qaws_status st = QAWS_STATUS_OUT_OF_RANGE;
	bo_clear(out_shell, out_report);
	if (!out_shell || !shell || !edges || !count || !(radius > 0) || !qaws_brep_get_face_count(shell))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < 4 && (!i || bare || st == QAWS_STATUS_INVALID_TOPOLOGY); i++)
		st = bo_fillet(out_shell, out_report, shell, edges, count, (double)radius, deep[i], &bare, desc);
	return st;
}
