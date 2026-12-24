/*
 * qaws_shell_region.c -- curves and regions across the faces of a shell:
 * the atlas of shared sides, straightest geodesics continued over edges,
 * geodesic circles across faces, regions face by face.
 */

#include "qaws_platform.h"
#include "qaws_shell_region.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface.h"
#include "qaws_curve.h"
#include "qaws_bezier.h"
#include "qaws_hermite.h"
#include "qaws_composite.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_triangulate.h"
#include "qaws_operations.h"
#include "qaws_path.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_surface_region.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>
#include "internal/qaws_internal_progress.h"

#define SH_PI 3.14159265358979323846
#define SH_NONE 0xffffffffu

#if QAWS_SCALAR_IS_FLOAT
#define SH_TOL 1e-4
#define SH_ON_SIDE 1e-5     /* a loop's stretch on a side within rounding */
#define SH_VERTEX_EPS 1e-4  /* the sectors stop this far (radians) either side of a vertex (in float, clear of the side: a ray grazing it meets the walk along it nearly tangent) */
#define SH_CORNER_S 1e-7    /* a side crossed this near its end hits the corner */
#define SH_TINY_RUN 1e-5
#define SH_EDGE_NEAR 1e-4   /* a point this near a side (of the domain) is on it */
#define SH_AREA_SLACK 1e-4  /* a Boolean this much (relative) out of its bounds has lost some */
#define SH_FIT_DL 1e-3      /* the angle step (of a run's span) of the fits' differences */
#define SH_JOIN_GAP 1e-6    /* a run and the trim it meets this far apart (relative) are joined as they are */
#define SH_GRAZE 1e-6       /* the least angle (radians) a crossing goes across */
#define SH_SEAM_OFF 1e-5    /* a centre this near a seam (of the period) is taken this far off it */
#define SH_AIM_H 1e-4     /* the aim's difference step */
#define SH_AIM_EPS 1e-6   /* the aim's miss (relative) taken as reaching */
#else
#define SH_TOL 1e-7
#define SH_ON_SIDE 1e-9
#define SH_VERTEX_EPS 1e-10
#define SH_CORNER_S 1e-13
#define SH_TINY_RUN 1e-13
#define SH_EDGE_NEAR 1e-7
#define SH_AREA_SLACK 1e-9
#define SH_FIT_DL 1e-6
#define SH_JOIN_GAP 1e-12
#define SH_GRAZE 1e-9
#define SH_SEAM_OFF 1e-10
#define SH_AIM_H 1e-7
#define SH_AIM_EPS 1e-10
#endif

#define SH_COPIES 32        /* copies of a point (by periods) near a closed face's trims, at most */

/* ------------------------------------------------------------------------ */
/*  The atlas                                                               */
/* ------------------------------------------------------------------------ */

/* A face's sides: 0 v = v0 (bottom), 1 u = u1 (right), 2 v = v1 (top),
   3 u = u0 (left), each parametrised by s in [0, 1] with u or v growing.
   A trimmed face does not use those four: its sides are its trim pieces,
   numbered from 4, each a (u, v) curve run with s in [0, 1] keeping the
   face on its left (counter-clockwise round the face, clockwise round a
   hole). */
typedef struct sh_trim
{
	unsigned int np, nl;
	qaws_curve const** cv;      /* the pieces (borrowed) */
	double* t0;                 /* per piece: it runs from t0 to t1 */
	double* t1;
	unsigned int* loop;         /* per piece: its loop */
	unsigned int* lfirst;       /* nl + 1: each loop's first piece */
	double* poly;               /* per piece, SH_TRIM_N + 1 (u, v) points: inside tests, nearest points */
	double* box;                /* per piece, SH_TRIM_B boxes u0, v0, u1, v1 of its polygon's runs of segments (NULL: none, every segment searched) */
	double diag;                /* the extent of the pieces in (u, v) */
	double sag;                 /* how far a piece strays from its polygon */
	qaws_curve** own;           /* curves made here (a domain turned into a trim) */
	unsigned int nown;
	double pu, pv;              /* the face's periods (0: open), the pieces given in one copy */
	double lo[2], hi[2];        /* the pieces' (u, v) box */
	double ref[2];              /* closed both ways: a point inside (just left of the first piece) */
} sh_trim;

#define SH_TRIM_N 128
#define SH_TRIM_C 16                         /* segments under one box */
#define SH_TRIM_B (SH_TRIM_N / SH_TRIM_C)    /* boxes per piece */

struct qaws_shell_atlas
{
	unsigned int nf;
	qaws_surface const** s;
	qaws_internal_sg_ctx* c;
	sh_trim* tr;                /* per face (no pieces: untrimmed) */
	unsigned int* off;          /* nf + 1: each face's first side in the tables below */
	unsigned int* nb;           /* per side: the neighbour face across it, or none */
	int* nbside;
	int* rev;                   /* the neighbour's side runs the other way */
	unsigned int ne;
	double tol;                 /* in space */
	qaws_region_boolean_fn exact_boolean;   /* the caller's, for the Booleans' safety net (NULL: none) */
	void* exact_user;
	/* the vertices: face corners (where two edges meet) at one point */
	unsigned int nv;
	double* vpos;               /* 3 per vertex */
	unsigned int* vface;        /* per side: the vertex at its counter-clockwise start, or none */
};

#define SH_NS(a, f) (4 + (a)->tr[f].np)
#define SH_TRIMMED(a, f) ((a)->tr[f].np > 0)
#define SH_NB(a, f, side) ((a)->nb[(a)->off[f] + (unsigned int)(side)])
#define SH_NBSIDE(a, f, side) ((a)->nbside[(a)->off[f] + (unsigned int)(side)])
#define SH_REV(a, f, side) ((a)->rev[(a)->off[f] + (unsigned int)(side)])
#define SH_VFACE(a, f, side) ((a)->vface[(a)->off[f] + (unsigned int)(side)])

/* (internal, for structured meshing) an untrimmed face's four sides (0 v = v0, 1 u = u1, 2 v = v1, 3 u = u0):
   the face across each (or none, past the faces) and its side there; 0 for a trimmed face */
int qaws_internal_shell_face_grid_sides(qaws_shell_atlas const* a, unsigned int f, unsigned int* nb, int* nbside)
{
	unsigned int s;
	if (!a || f >= a->nf || SH_TRIMMED(a, f))
		return 0;
	for (s = 0; s < 4; s++)
	{
		nb[s] = SH_NB(a, f, s);
		nbside[s] = SH_NBSIDE(a, f, s);
	}
	return 1;
}

static void sh_side_uv(qaws_shell_atlas const* a, unsigned int f, int side, double s, double* uv, double* duv);

/* (internal, for parametric meshing) face f's sides: untrimmed, the domain's four (first 0, one loop); trimmed, its
   pieces (first 4, loops lfirst[0 .. nl]); period: a trimmed face's periods in u and v (0: open; untrimmed: 0) */
unsigned int qaws_internal_shell_face_sides(qaws_shell_atlas const* a, unsigned int f, unsigned int* first, unsigned int* nl, unsigned int const** lfirst, double* period)
{
	if (!SH_TRIMMED(a, f))
	{
		*first = 0;
		*nl = 1;
		*lfirst = NULL;
		period[0] = period[1] = 0;
		return 4;
	}
	*first = 4;
	*nl = a->tr[f].nl;
	*lfirst = a->tr[f].lfirst;
	period[0] = a->tr[f].pu > 0 ? a->tr[f].pu : 0;
	period[1] = a->tr[f].pv > 0 ? a->tr[f].pv : 0;
	return a->tr[f].np;
}

/* side's (u, v) at s in [0, 1] */
void qaws_internal_shell_face_side_point(qaws_shell_atlas const* a, unsigned int f, unsigned int side, double s, double* uv)
{
	sh_side_uv(a, f, (int)side, s, uv, NULL);
}

/* the face across side (nb past the faces: none) and its side there */
void qaws_internal_shell_face_side_across(qaws_shell_atlas const* a, unsigned int f, unsigned int side, unsigned int* nb, int* nbside)
{
	*nb = SH_NB(a, f, side);
	*nbside = SH_NBSIDE(a, f, side);
}

static void sh_dom_uv(qaws_internal_sg_ctx const* c, int side, double s, double* uv)
{
	switch (side)
	{
	case 0: uv[0] = c->u0 + s * (c->u1 - c->u0); uv[1] = c->v0; break;
	case 1: uv[0] = c->u1; uv[1] = c->v0 + s * (c->v1 - c->v0); break;
	case 2: uv[0] = c->u0 + s * (c->u1 - c->u0); uv[1] = c->v1; break;
	default: uv[0] = c->u0; uv[1] = c->v0 + s * (c->v1 - c->v0); break;
	}
}

static void sh_trim_eval(sh_trim const* t, unsigned int p, double s, double* uv, double* duv)
{
	qaws_eval_result_2d e;
	double dt = t->t1[p] - t->t0[p];
	qaws_curve_evaluate_2d(&e, t->cv[p], (qaws_scalar)(t->t0[p] + s * dt), QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
	uv[0] = e.position.x; uv[1] = e.position.y;
	if (duv) { duv[0] = (double)e.d1.x * dt; duv[1] = (double)e.d1.y * dt; }
}

/* the side's point at s and (duv may be NULL) its (u, v) derivative in s */
static void sh_side_uv(qaws_shell_atlas const* a, unsigned int f, int side, double s, double* uv, double* duv)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	if (side >= 4)
	{
		sh_trim_eval(&a->tr[f], (unsigned int)(side - 4), s, uv, duv);
		return;
	}
	sh_dom_uv(c, side, s, uv);
	if (duv)
	{
		if (side == 0 || side == 2) { duv[0] = c->u1 - c->u0; duv[1] = 0; }
		else { duv[0] = 0; duv[1] = c->v1 - c->v0; }
	}
}

static qaws_status sh_point(qaws_internal_sg_ctx const* c, double const* uv, unsigned int flags, qaws_surface_eval_result* r)
{
	return qaws_internal_sg_eval(r, uv[0], uv[1], flags, c);
}

static double sh_dist(qaws_vec3 a, qaws_vec3 b)
{
	return sqrt(((double)a.x - b.x) * ((double)a.x - b.x) + ((double)a.y - b.y) * ((double)a.y - b.y) + ((double)a.z - b.z) * ((double)a.z - b.z));
}

static void sh_add3(double* o, qaws_vec3 a, double ka, qaws_vec3 b, double kb)
{
	o[0] = ka * a.x + kb * b.x; o[1] = ka * a.y + kb * b.y; o[2] = ka * a.z + kb * b.z;
}

static double sh_dot(double const* a, double const* b)
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void sh_unit(double* a)
{
	double n = sqrt(sh_dot(a, a));
	if (n > 0) { a[0] /= n; a[1] /= n; a[2] /= n; }
}

/* the side's point in space at s */
static qaws_vec3 sh_side_pos(qaws_shell_atlas const* a, unsigned int f, int side, double s)
{
	qaws_surface_eval_result r;
	double uv[2];
	memset(&r, 0, sizeof(r));
	sh_side_uv(a, f, side, s, uv, NULL);
	sh_point(&a->c[f], uv, QAWS_SURFACE_EVAL_POSITION, &r);
	return r.position;
}

/* the side's tangent in space at s (s growing) */
static void sh_side_tangent(qaws_shell_atlas const* a, unsigned int f, int side, double s, double* T)
{
	qaws_surface_eval_result r;
	double uv[2], duv[2];
	sh_side_uv(a, f, side, s, uv, duv);
	if (sh_point(&a->c[f], uv, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r) != QAWS_STATUS_OK)
	{
		T[0] = T[1] = T[2] = 0;
		return;
	}
	sh_add3(T, r.du, duv[0], r.dv, duv[1]);
}

/* a side that is an edge: on an untrimmed face, not along a closed
   direction and not one point; on a trimmed face, a trim piece of length */
static int sh_side_real(qaws_shell_atlas const* a, unsigned int f, int side)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	qaws_vec3 p, m, q;
	if (SH_TRIMMED(a, f) ? side < 4 : side >= 4)
		return 0;
	if (side < 4)
	{
		if ((side == 1 || side == 3) && c->pu > 0) return 0;
		if ((side == 0 || side == 2) && c->pv > 0) return 0;
	}
	p = sh_side_pos(a, f, side, 0); m = sh_side_pos(a, f, side, 0.5); q = sh_side_pos(a, f, side, 1);
	return sh_dist(p, m) > a->tol || sh_dist(q, m) > a->tol;
}

/* the counter-clockwise boundary runs a side with s growing (bottom,
   right, trim pieces) or falling (top, left) */
static int sh_side_ccw(int side)
{
	return side == 0 || side == 1 || side >= 4 ? 1 : -1;
}

/* the side before it counter-clockwise (the one ending where it starts) */
static int sh_side_prev(qaws_shell_atlas const* a, unsigned int f, int side)
{
	sh_trim const* t = &a->tr[f];
	unsigned int p, l;
	if (side < 4)
		return (side + 3) % 4;
	p = (unsigned int)(side - 4);
	l = t->loop[p];
	return 4 + (int)(p == t->lfirst[l] ? t->lfirst[l + 1] - 1 : p - 1);
}

/* the trim piece after it round its loop */
static int sh_side_next(qaws_shell_atlas const* a, unsigned int f, int side)
{
	sh_trim const* t = &a->tr[f];
	unsigned int p = (unsigned int)(side - 4), l = t->loop[p];
	return 4 + (int)(p + 1 == t->lfirst[l + 1] ? t->lfirst[l] : p + 1);
}

/* the side's parameter nearest the point x, from s0 (s0 < 0: from the
   nearest of samples along it), by Gauss-Newton */
static double sh_invert_side(qaws_shell_atlas const* a, unsigned int f, int side, double s0, qaws_vec3 x)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	double s = s0;
	unsigned int it;
	if (s0 < 0)
	{
		double best = 1e300;
		unsigned int k;
		for (k = 0; k <= 64; k++)
		{
			double d = sh_dist(sh_side_pos(a, f, side, k / 64.0), x);
			if (d < best) { best = d; s = k / 64.0; }
		}
	}
	for (it = 0; it < 30; it++)
	{
		qaws_surface_eval_result r;
		double uv[2], duv[2], d[3], p[3], dd, step;
		sh_side_uv(a, f, side, s, uv, duv);
		if (sh_point(c, uv, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r) != QAWS_STATUS_OK)
			break;
		sh_add3(d, r.du, duv[0], r.dv, duv[1]);
		p[0] = r.position.x - x.x; p[1] = r.position.y - x.y; p[2] = r.position.z - x.z;
		dd = sh_dot(d, d);
		if (!(dd > 0))
			break;
		step = sh_dot(p, d) / dd;
		s -= step;
		if (s < 0) s = 0;
		if (s > 1) s = 1;
		if (fabs(step) < 1e-15)
			break;
	}
	return s;
}

/* the sides coincide in space: +1 the same way, -1 reversed, 0 not. Two
   sides of untrimmed faces by their points at the same s; otherwise every
   point of each within the tolerance of the other (trim pieces need not
   be parametrised alike) */
static int sh_sides_match(qaws_shell_atlas const* a, unsigned int f, int sa, unsigned int g, int sb, double tol)
{
	static double const at[5] = { 0, 0.25, 0.5, 0.75, 1 };
	unsigned int k;
	if (sa < 4 && sb < 4)
	{
		int same = 1, opp = 1;
		for (k = 0; k < 5; k++)
		{
			qaws_vec3 p = sh_side_pos(a, f, sa, at[k]);
			if (sh_dist(p, sh_side_pos(a, g, sb, at[k])) > tol) same = 0;
			if (sh_dist(p, sh_side_pos(a, g, sb, 1 - at[k])) > tol) opp = 0;
		}
		return same ? 1 : (opp ? -1 : 0);
	}
	{
		double TA[3], TB[3], sm = 0.5;
		for (k = 0; k < 5; k++)
		{
			qaws_vec3 p = sh_side_pos(a, f, sa, at[k]), q = sh_side_pos(a, g, sb, at[k]);
			double s = sh_invert_side(a, g, sb, -1, p);
			if (sh_dist(p, sh_side_pos(a, g, sb, s)) > tol)
				return 0;
			if (k == 2) sm = s;
			s = sh_invert_side(a, f, sa, -1, q);
			if (sh_dist(q, sh_side_pos(a, f, sa, s)) > tol)
				return 0;
		}
		sh_side_tangent(a, f, sa, 0.5, TA);
		sh_side_tangent(a, g, sb, sm, TB);
		return sh_dot(TA, TB) >= 0 ? 1 : -1;
	}
}

/* the corners of the faces where a real side meets another (not along a
   seam, not at a pole), grouped by their point in space */
static qaws_status sh_find_vertices(qaws_shell_atlas* a)
{
	unsigned int f, j, total = a->off[a->nf];
	int k;
	a->vface = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (total + 1)));
	a->vpos = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (total + 1)));
	if (!a->vface || !a->vpos)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (f = 0; f < a->nf; f++)
		for (k = 0; k < (int)SH_NS(a, f); k++)
		{
			qaws_vec3 x;
			int pv = sh_side_prev(a, f, k);
			SH_VFACE(a, f, k) = SH_NONE;
			if (!sh_side_real(a, f, k) || !sh_side_real(a, f, pv))
				continue;
			if (k >= 4)
			{
				/* trim pieces joined smoothly, with one neighbour: no corner */
				double uv[2], e[2], d1[2], d0[2];
				sh_side_uv(a, f, k, 0, uv, d1);
				sh_side_uv(a, f, pv, 1, e, d0);
				if (fabs(atan2(d0[0] * d1[1] - d0[1] * d1[0], d0[0] * d1[0] + d0[1] * d1[1])) < 1e-6 && SH_NB(a, f, k) == SH_NB(a, f, pv))
					continue;
			}
			x = sh_side_pos(a, f, k, sh_side_ccw(k) > 0 ? 0 : 1);
			for (j = 0; j < a->nv; j++)
				if (fabs(a->vpos[3 * j] - x.x) + fabs(a->vpos[3 * j + 1] - x.y) + fabs(a->vpos[3 * j + 2] - x.z) <= a->tol)
					break;
			if (j == a->nv)
			{
				a->vpos[3 * j] = x.x; a->vpos[3 * j + 1] = x.y; a->vpos[3 * j + 2] = x.z;
				a->nv++;
			}
			SH_VFACE(a, f, k) = j;
		}
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Trims                                                                   */
/* ------------------------------------------------------------------------ */

/* the copies of uv (by whole periods of a closed direction) that may meet
   the pieces: their shifts, uv - shift near the pieces' box */
static unsigned int sh_trim_copies(sh_trim const* t, double const* uv, double (*sh)[2])
{
	unsigned int n = 0;
	int k, k0, k1;
	if (t->pu > 0 && t->pv > 0)
	{
		int j, j0, j1;
		k0 = (int)floor((uv[0] - t->hi[0]) / t->pu) - 1;
		k1 = (int)ceil((uv[0] - t->lo[0]) / t->pu) + 1;
		j0 = (int)floor((uv[1] - t->hi[1]) / t->pv) - 1;
		j1 = (int)ceil((uv[1] - t->lo[1]) / t->pv) + 1;
		for (k = k0; k <= k1; k++)
			for (j = j0; j <= j1 && n < SH_COPIES; j++) { sh[n][0] = k * t->pu; sh[n][1] = j * t->pv; n++; }
		return n;
	}
	if (t->pu > 0)
	{
		k0 = (int)floor((uv[0] - t->hi[0]) / t->pu) - 1;
		k1 = (int)ceil((uv[0] - t->lo[0]) / t->pu) + 1;
		for (k = k0; k <= k1 && n < SH_COPIES; k++) { sh[n][0] = k * t->pu; sh[n][1] = 0; n++; }
		return n;
	}
	if (t->pv > 0)
	{
		k0 = (int)floor((uv[1] - t->hi[1]) / t->pv) - 1;
		k1 = (int)ceil((uv[1] - t->lo[1]) / t->pv) + 1;
		for (k = k0; k <= k1 && n < SH_COPIES; k++) { sh[n][0] = 0; sh[n][1] = k * t->pv; n++; }
		return n;
	}
	sh[0][0] = sh[0][1] = 0;
	return 1;
}

/* inside by the pieces' polygons: on an open face their winding number
   round uv; on a face closed in u (v), the crossings of a ray from uv
   across the closed direction, over the copies (a loop may wrap round) */
static int sh_trim_winding(sh_trim const* t, double const* uv)
{
	unsigned int p, i;
	int wn = 0;
	if (t->pu > 0 && t->pv > 0)
	{
		/* closed both ways: the crossings on the way from the reference
		   point (inside) to the nearest copy of uv, over the pieces' copies */
		double q[2], lo2[2], hi2[2];
		int ku, kv, ku0, ku1, kv0, kv1, crossings = 0;
		q[0] = uv[0] - t->pu * floor((uv[0] - t->ref[0]) / t->pu + 0.5);
		q[1] = uv[1] - t->pv * floor((uv[1] - t->ref[1]) / t->pv + 0.5);
		lo2[0] = q[0] < t->ref[0] ? q[0] : t->ref[0]; hi2[0] = q[0] < t->ref[0] ? t->ref[0] : q[0];
		lo2[1] = q[1] < t->ref[1] ? q[1] : t->ref[1]; hi2[1] = q[1] < t->ref[1] ? t->ref[1] : q[1];
		ku0 = (int)floor((lo2[0] - t->hi[0]) / t->pu) - 1; ku1 = (int)ceil((hi2[0] - t->lo[0]) / t->pu) + 1;
		kv0 = (int)floor((lo2[1] - t->hi[1]) / t->pv) - 1; kv1 = (int)ceil((hi2[1] - t->lo[1]) / t->pv) + 1;
		for (ku = ku0; ku <= ku1; ku++)
			for (kv = kv0; kv <= kv1; kv++)
				for (p = 0; p < t->np; p++)
				{
					double const* r = t->poly + 2 * (SH_TRIM_N + 1) * p;
					double ox = ku * t->pu, oy = kv * t->pv;
					for (i = 0; i < SH_TRIM_N; i++)
					{
						double ax = r[2 * i] + ox, ay = r[2 * i + 1] + oy, bx = r[2 * i + 2] + ox, by = r[2 * i + 3] + oy;
						double d1 = (bx - ax) * (t->ref[1] - ay) - (t->ref[0] - ax) * (by - ay), d2 = (bx - ax) * (q[1] - ay) - (q[0] - ax) * (by - ay);
						double d3 = (q[0] - t->ref[0]) * (ay - t->ref[1]) - (ax - t->ref[0]) * (q[1] - t->ref[1]);
						double d4 = (q[0] - t->ref[0]) * (by - t->ref[1]) - (bx - t->ref[0]) * (q[1] - t->ref[1]);
						if (((d1 > 0) != (d2 > 0)) && ((d3 > 0) != (d4 > 0)))
							crossings++;
					}
				}
		return !(crossings & 1);
	}
	if (t->pu > 0 || t->pv > 0)
	{
		double sh[SH_COPIES][2];
		unsigned int nc = sh_trim_copies(t, uv, sh), k;
		int ax = t->pu > 0 ? 0 : 1, crossings = 0;
		for (k = 0; k < nc; k++)
		{
			double x = uv[0] - sh[k][0], y = uv[1] - sh[k][1];
			double a0 = ax == 0 ? x : y, b0 = ax == 0 ? y : x;
			for (p = 0; p < t->np; p++)
			{
				double const* q = t->poly + 2 * (SH_TRIM_N + 1) * p;
				for (i = 0; i < SH_TRIM_N; i++)
				{
					double xa = q[2 * i + ax], xb = q[2 * i + 2 + ax], ya = q[2 * i + 1 - ax], yb = q[2 * i + 3 - ax];
					/* (no edge of a run whose box does not straddle a0 crosses) */
					if (t->box && i % SH_TRIM_C == 0)
					{
						double const* b = t->box + 4 * (SH_TRIM_B * p + i / SH_TRIM_C);
						if (!(b[ax] <= a0 && a0 < b[2 + ax]))
						{
							i += SH_TRIM_C - 1;
							continue;
						}
					}
					if ((xa <= a0 && a0 < xb) || (xb <= a0 && a0 < xa))
						if (ya + (a0 - xa) / (xb - xa) * (yb - ya) > b0)
							crossings++;
				}
			}
		}
		return crossings & 1;
	}
	for (p = 0; p < t->np; p++)
	{
		double const* q = t->poly + 2 * (SH_TRIM_N + 1) * p;
		for (i = 0; i < SH_TRIM_N; i++)
		{
			double x0 = q[2 * i], y0 = q[2 * i + 1], x1 = q[2 * i + 2], y1 = q[2 * i + 3];
			double left = (x1 - x0) * (uv[1] - y0) - (uv[0] - x0) * (y1 - y0);
			/* (no edge of a run whose box does not straddle uv[1] counts) */
			if (t->box && i % SH_TRIM_C == 0)
			{
				double const* b = t->box + 4 * (SH_TRIM_B * p + i / SH_TRIM_C);
				if (!(b[1] <= uv[1] && uv[1] < b[3]))
				{
					i += SH_TRIM_C - 1;
					continue;
				}
			}
			if (y0 <= uv[1]) { if (y1 > uv[1] && left > 0) wn++; }
			else if (y1 <= uv[1] && left < 0) wn--;
		}
	}
	return wn;
}

/* the piece (only that one if given) and its s nearest uv, over the copies
   of uv (by the polygons, then Newton on the piece); the (u, v) distance,
   and (may be NULL) the shift of the copy: the piece's point plus it is
   near uv */
/* the squared distance from (x, y) to segment i of polygon q, and where on it (l in [0, 1]) */
static double sh_seg_d2(double const* q, unsigned int i, double x, double y, double* l_out)
{
	double ex = q[2 * i + 2] - q[2 * i], ey = q[2 * i + 3] - q[2 * i + 1], ee = ex * ex + ey * ey, l = 0, dx, dy;
	if (ee > 0) l = ((x - q[2 * i]) * ex + (y - q[2 * i + 1]) * ey) / ee;
	if (l < 0) l = 0;
	if (l > 1) l = 1;
	dx = q[2 * i] + l * ex - x; dy = q[2 * i + 1] + l * ey - y;
	*l_out = l;
	return dx * dx + dy * dy;
}

/* the squared distance from (x, y) to a box u0, v0, u1, v1 */
static double sh_box_d2(double const* b, double x, double y)
{
	double bx = x < b[0] ? b[0] - x : x > b[2] ? x - b[2] : 0, by = y < b[1] ? b[1] - y : y > b[3] ? y - b[3] : 0;
	return bx * bx + by * by;
}

static double sh_trim_nearest(sh_trim const* t, double const* uv, unsigned int only, unsigned int* piece, double* s_out, double* shift)
{
	unsigned int p, i, bp = 0, it, k, nc;
	double best = 1e300, s = 0, s0, c[2], d[2], sh[SH_COPIES][2], w[2], bs[2] = { 0, 0 };
	nc = sh_trim_copies(t, uv, sh);
	if (t->box)
	{
		/* a first bound from the run whose box is nearest, a hair above its distance: the scan below still takes the
		   first segment at the least distance, and skips the runs that cannot reach the bound */
		double bd = 1e300, l, seed = 1e300;
		unsigned int bk = 0, br = 0, r;
		for (k = 0; k < nc; k++)
			for (r = 0; r < t->np * SH_TRIM_B; r++)
			{
				double e;
				if (only != SH_NONE && r / SH_TRIM_B != only)
					continue;
				e = sh_box_d2(t->box + 4 * r, uv[0] - sh[k][0], uv[1] - sh[k][1]);
				if (e < bd) { bd = e; bk = k; br = r; }
			}
		if (bd < 1e300)
		{
			double const* q = t->poly + 2 * (SH_TRIM_N + 1) * (br / SH_TRIM_B);
			for (i = SH_TRIM_C * (br % SH_TRIM_B); i < SH_TRIM_C * (br % SH_TRIM_B + 1); i++)
			{
				double e = sh_seg_d2(q, i, uv[0] - sh[bk][0], uv[1] - sh[bk][1], &l);
				if (e < seed) seed = e;
			}
			best = seed * (1 + 1e-9) + DBL_MIN;
		}
	}
	for (k = 0; k < nc; k++)
	{
		double x = uv[0] - sh[k][0], y = uv[1] - sh[k][1];
		for (p = 0; p < t->np; p++)
		{
			double const* q = t->poly + 2 * (SH_TRIM_N + 1) * p;
			if (only != SH_NONE && p != only)
				continue;
			for (i = 0; i < SH_TRIM_N; i++)
			{
				double l, e;
				/* a run whose box is no nearer than the best so far cannot win (the margin keeps rounding of the
				   segments' distances from choosing differently) */
				if (t->box && i % SH_TRIM_C == 0 && sh_box_d2(t->box + 4 * (SH_TRIM_B * p + i / SH_TRIM_C), x, y) * (1 - 1e-12) > best)
				{
					i += SH_TRIM_C - 1;
					continue;
				}
				e = sh_seg_d2(q, i, x, y, &l);
				if (e < best) { best = e; bp = p; s = (i + l) / SH_TRIM_N; bs[0] = sh[k][0]; bs[1] = sh[k][1]; }
			}
		}
	}
	w[0] = uv[0] - bs[0]; w[1] = uv[1] - bs[1];
	s0 = s;
	for (it = 0; it < 20; it++)
	{
		double dd, step;
		sh_trim_eval(t, bp, s, c, d);
		dd = d[0] * d[0] + d[1] * d[1];
		if (!(dd > 0))
			break;
		step = ((c[0] - w[0]) * d[0] + (c[1] - w[1]) * d[1]) / dd;
		s -= step;
		if (s < 0) s = 0;
		if (s > 1) s = 1;
		if (fabs(step) < 1e-15)
			break;
	}
	sh_trim_eval(t, bp, s, c, NULL);
	{
		/* (far from a tight bend Newton may run to the far side, a maximum:
		   then the polygon's point) */
		double c0[2];
		sh_trim_eval(t, bp, s0, c0, NULL);
		if (hypot(c0[0] - w[0], c0[1] - w[1]) < hypot(c[0] - w[0], c[1] - w[1]))
		{
			s = s0;
			c[0] = c0[0]; c[1] = c0[1];
		}
	}
	*piece = bp;
	*s_out = s;
	if (shift) { shift[0] = bs[0]; shift[1] = bs[1]; }
	return hypot(c[0] - w[0], c[1] - w[1]);
}

static double sh_trim_project(sh_trim const* t, double const* uv, unsigned int only, unsigned int* piece, double* s_out)
{
	return sh_trim_nearest(t, uv, only, piece, s_out, NULL);
}

/* inside the trim: by the polygons away from the pieces; within their sag
   of a piece, by the side of the piece itself the point is on (the face on
   its left) */
static int sh_trim_inside(sh_trim const* t, double const* uv)
{
	unsigned int bp;
	double s, shift[2], c[2], d[2], near = 2 * t->sag + 1e-12 * t->diag;
	if (sh_trim_nearest(t, uv, SH_NONE, &bp, &s, shift) > near)
		return sh_trim_winding(t, uv) != 0;
	sh_trim_eval(t, bp, s, c, d);
	return -d[1] * (uv[0] - shift[0] - c[0]) + d[0] * (uv[1] - shift[1] - c[1]) >= 0;
}

static void sh_trim_free(sh_trim* t)
{
	unsigned int i;
	for (i = 0; i < t->nown; i++) qaws_curve_destroy(t->own[i]);
	qaws_internal_free(t->own);
	qaws_internal_free((void*)t->cv); qaws_internal_free(t->t0); qaws_internal_free(t->t1); qaws_internal_free(t->loop); qaws_internal_free(t->lfirst); qaws_internal_free(t->poly);
	qaws_internal_free(t->box);
	memset(t, 0, sizeof(*t));
}

/* the pieces' polygons, their extent and sag (the pieces' midway points
   against the chords) */
static void sh_trim_polys(sh_trim* t)
{
	unsigned int k, i;
	double lo[2] = { 1e300, 1e300 }, hi[2] = { -1e300, -1e300 };
	for (k = 0; k < t->np; k++)
		for (i = 0; i <= SH_TRIM_N; i++)
		{
			double* q = t->poly + 2 * ((SH_TRIM_N + 1) * k + i);
			sh_trim_eval(t, k, (double)i / SH_TRIM_N, q, NULL);
			if (q[0] < lo[0]) lo[0] = q[0];
			if (q[1] < lo[1]) lo[1] = q[1];
			if (q[0] > hi[0]) hi[0] = q[0];
			if (q[1] > hi[1]) hi[1] = q[1];
		}
	/* each run of SH_TRIM_C segments' box */
	qaws_internal_free(t->box);
	t->box = t->np ? (double*)qaws_internal_malloc(qaws_internal_mul4(sizeof(double), 4, SH_TRIM_B, t->np)) : NULL;
	for (k = 0; t->box && k < t->np * SH_TRIM_B; k++)
	{
		double const* q = t->poly + 2 * ((SH_TRIM_N + 1) * (k / SH_TRIM_B) + SH_TRIM_C * (k % SH_TRIM_B));
		double* b = t->box + 4 * k;
		b[0] = b[2] = q[0]; b[1] = b[3] = q[1];
		for (i = 1; i <= SH_TRIM_C; i++)
		{
			if (q[2 * i] < b[0]) b[0] = q[2 * i];
			if (q[2 * i + 1] < b[1]) b[1] = q[2 * i + 1];
			if (q[2 * i] > b[2]) b[2] = q[2 * i];
			if (q[2 * i + 1] > b[3]) b[3] = q[2 * i + 1];
		}
	}
	t->lo[0] = lo[0]; t->lo[1] = lo[1]; t->hi[0] = hi[0]; t->hi[1] = hi[1];
	t->diag = hypot(hi[0] - lo[0], hi[1] - lo[1]);
	t->sag = 0;
	for (k = 0; k < t->np; k++)
		for (i = 0; i < SH_TRIM_N; i++)
		{
			double const* q = t->poly + 2 * ((SH_TRIM_N + 1) * k + i);
			double m[2], ex = q[2] - q[0], ey = q[3] - q[1], ee = ex * ex + ey * ey, w = 0, dx, dy;
			sh_trim_eval(t, k, (i + 0.5) / SH_TRIM_N, m, NULL);
			if (ee > 0) w = ((m[0] - q[0]) * ex + (m[1] - q[1]) * ey) / ee;
			dx = q[0] + w * ex - m[0]; dy = q[1] + w * ey - m[1];
			if (hypot(dx, dy) > t->sag) t->sag = hypot(dx, dy);
		}
	if (t->np)
	{
		/* (just left of the first piece's middle: the face's side) */
		double c[2], d[2], dl, off;
		sh_trim_eval(t, 0, 0.5, c, d);
		dl = hypot(d[0], d[1]);
		off = 4 * t->sag + 1e-4 * t->diag;
		t->ref[0] = c[0] - off * d[1] / (dl > 0 ? dl : 1);
		t->ref[1] = c[1] + off * d[0] / (dl > 0 ? dl : 1);
	}
}

/* piece p split at the ns increasing s in ss (inside (0, 1)): the same
   curve over the stretches between */
static qaws_status sh_trim_split(sh_trim* t, unsigned int p, double const* ss, unsigned int ns)
{
	unsigned int np = t->np + ns, k, j, at = 0, l;
	qaws_curve const** cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), (np + 1)));
	double* t0 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (np + 1)));
	double* t1 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (np + 1)));
	unsigned int* loop = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (np + 1)));
	double* poly = (double*)qaws_internal_malloc(qaws_internal_mul4(sizeof(double), 2, (SH_TRIM_N + 1), (np + 1)));
	if (!cv || !t0 || !t1 || !loop || !poly)
	{
		qaws_internal_free((void*)cv); qaws_internal_free(t0); qaws_internal_free(t1); qaws_internal_free(loop); qaws_internal_free(poly);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < t->np; k++)
	{
		if (k != p)
		{
			cv[at] = t->cv[k]; t0[at] = t->t0[k]; t1[at] = t->t1[k]; loop[at] = t->loop[k]; at++;
			continue;
		}
		for (j = 0; j <= ns; j++)
		{
			double sa = j ? ss[j - 1] : 0, sb = j < ns ? ss[j] : 1, dt = t->t1[k] - t->t0[k];
			cv[at] = t->cv[k];
			t0[at] = t->t0[k] + sa * dt; t1[at] = t->t0[k] + sb * dt;
			loop[at] = t->loop[k];
			at++;
		}
	}
	for (l = t->loop[p] + 1; l <= t->nl; l++) t->lfirst[l] += ns;
	qaws_internal_free((void*)t->cv); qaws_internal_free(t->t0); qaws_internal_free(t->t1); qaws_internal_free(t->loop); qaws_internal_free(t->poly);
	t->cv = cv; t->t0 = t0; t->t1 = t1; t->loop = loop; t->poly = poly; t->np = np;
	sh_trim_polys(t);
	return QAWS_STATUS_OK;
}

/* a face's domain as its trim: an open face's four sides counter-clockwise;
   a face closed in u (v) its two rims, each a loop wrapping round once */
static qaws_status sh_trim_rect(sh_trim* t, qaws_internal_sg_ctx const* c)
{
	double x[8], y[8];
	unsigned int k, np, nl;
	memset(t, 0, sizeof(*t));
	if (c->pu > 0 && c->pv > 0)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	t->pu = c->pu; t->pv = c->pv;
	if (c->pu > 0)
	{
		/* below v0 going +u, above v1 going -u (the face on their left) */
		x[0] = c->u0; y[0] = c->v0; x[1] = c->u0 + c->pu; y[1] = c->v0;
		x[2] = c->u0 + c->pu; y[2] = c->v1; x[3] = c->u0; y[3] = c->v1;
		np = 2; nl = 2;
	}
	else if (c->pv > 0)
	{
		x[0] = c->u1; y[0] = c->v0; x[1] = c->u1; y[1] = c->v0 + c->pv;
		x[2] = c->u0; y[2] = c->v0 + c->pv; x[3] = c->u0; y[3] = c->v0;
		np = 2; nl = 2;
	}
	else
	{
		x[0] = c->u0; y[0] = c->v0; x[1] = c->u1; y[1] = c->v0; x[2] = c->u1; y[2] = c->v0; x[3] = c->u1; y[3] = c->v1;
		x[4] = c->u1; y[4] = c->v1; x[5] = c->u0; y[5] = c->v1; x[6] = c->u0; y[6] = c->v1; x[7] = c->u0; y[7] = c->v0;
		np = 4; nl = 1;
	}
	t->own = (qaws_curve**)qaws_internal_zalloc(np, sizeof(qaws_curve*));
	t->cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), np));
	t->t0 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), np));
	t->t1 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), np));
	t->loop = (unsigned int*)qaws_internal_zalloc(np, sizeof(unsigned int));
	t->lfirst = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nl + 1)));
	t->poly = (double*)qaws_internal_malloc(qaws_internal_mul4(sizeof(double), 2, (SH_TRIM_N + 1), np));
	if (!t->own || !t->cv || !t->t0 || !t->t1 || !t->loop || !t->lfirst || !t->poly)
	{
		sh_trim_free(t);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < np; k++)
	{
		qaws_bezier_desc bd;
		qaws_scalar cp[4];
		qaws_range rg;
		qaws_status st;
		cp[0] = (qaws_scalar)x[2 * k]; cp[1] = (qaws_scalar)y[2 * k]; cp[2] = (qaws_scalar)x[2 * k + 1]; cp[3] = (qaws_scalar)y[2 * k + 1];
		memset(&bd, 0, sizeof(bd));
		bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
		if ((st = qaws_curve_create_bezier(&t->own[k], &bd)) != QAWS_STATUS_OK)
		{
			t->nown = k;
			sh_trim_free(t);
			return st;
		}
		t->nown = k + 1;
		rg = qaws_curve_get_parameter_range(t->own[k]);
		t->cv[k] = t->own[k]; t->t0[k] = rg.min_value; t->t1[k] = rg.max_value;
		t->loop[k] = nl == 1 ? 0 : k;
	}
	t->np = np; t->nl = nl;
	for (k = 0; k <= nl; k++) t->lfirst[k] = nl == 1 ? (k ? np : 0) : k;
	sh_trim_polys(t);
	return QAWS_STATUS_OK;
}

/* a face's trim from its loops: each loop turned to keep the face on its
   left (a loop inside an even number of others counter-clockwise, inside
   an odd number clockwise) */
static qaws_status sh_trim_build(sh_trim* t, qaws_path_2d const* loops, unsigned int nl, double pu, double pv)
{
	unsigned int l, k, i, np = 0, at = 0;
	double* area;
	double lo[2] = { 1e300, 1e300 }, hi[2] = { -1e300, -1e300 };
	memset(t, 0, sizeof(*t));
	t->pu = pu; t->pv = pv;
	for (l = 0; l < nl; l++)
	{
		if (!loops[l].curves || !loops[l].curve_count || !loops[l].closed)
			return QAWS_STATUS_INVALID_ARGUMENT;
		np += loops[l].curve_count;
	}
	t->np = np; t->nl = nl;
	t->cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), (np + 1)));
	t->t0 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (np + 1)));
	t->t1 = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (np + 1)));
	t->loop = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (np + 1)));
	t->lfirst = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nl + 1)));
	t->poly = (double*)qaws_internal_malloc(qaws_internal_mul4(sizeof(double), 2, (SH_TRIM_N + 1), (np + 1)));
	area = (double*)qaws_internal_zalloc(nl + 1, sizeof(double));
	if (!t->cv || !t->t0 || !t->t1 || !t->loop || !t->lfirst || !t->poly || !area)
	{
		qaws_internal_free(area);
		sh_trim_free(t);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	/* the pieces as given, their polygons and each loop's signed area */
	for (l = 0; l < nl; l++)
	{
		t->lfirst[l] = at;
		for (k = 0; k < loops[l].curve_count; k++, at++)
		{
			qaws_range rg;
			if (!loops[l].curves[k])
			{
				qaws_internal_free(area);
				sh_trim_free(t);
				return QAWS_STATUS_INVALID_ARGUMENT;
			}
			rg = qaws_curve_get_parameter_range(loops[l].curves[k]);
			t->cv[at] = loops[l].curves[k];
			t->t0[at] = rg.min_value; t->t1[at] = rg.max_value;
			t->loop[at] = l;
			for (i = 0; i <= SH_TRIM_N; i++)
			{
				double* q = t->poly + 2 * ((SH_TRIM_N + 1) * at + i);
				sh_trim_eval(t, at, (double)i / SH_TRIM_N, q, NULL);
				if (i > 0) area[l] += 0.5 * (q[-2] * q[1] - q[0] * q[-1]);
				if (q[0] < lo[0]) lo[0] = q[0];
				if (q[1] < lo[1]) lo[1] = q[1];
				if (q[0] > hi[0]) hi[0] = q[0];
				if (q[1] > hi[1]) hi[1] = q[1];
			}
		}
	}
	t->lfirst[nl] = at;
	t->diag = hypot(hi[0] - lo[0], hi[1] - lo[1]);
	/* closed: each piece ends where the next starts */
	for (l = 0; l < nl; l++)
		for (k = t->lfirst[l]; k < t->lfirst[l + 1]; k++)
		{
			unsigned int nx = k + 1 < t->lfirst[l + 1] ? k + 1 : t->lfirst[l];
			double const* e = t->poly + 2 * ((SH_TRIM_N + 1) * k + SH_TRIM_N);
			double const* b = t->poly + 2 * ((SH_TRIM_N + 1) * nx);
			double gx = e[0] - b[0], gy = e[1] - b[1];
			/* (on a closed direction, up to whole periods: a loop may wrap round) */
			if (pu > 0) gx -= pu * floor(gx / pu + 0.5);
			if (pv > 0) gy -= pv * floor(gy / pv + 0.5);
			if (hypot(gx, gy) > 1e-6 * t->diag)
			{
				qaws_internal_free(area);
				sh_trim_free(t);
				return QAWS_STATUS_INVALID_ARGUMENT;
			}
		}
	/* turned: a loop's nesting decides its way round (on a closed face, the
	   side of it the face is on by crossings) */
	if (pu > 0 || pv > 0)
		sh_trim_polys(t);
	for (l = 0; l < nl; l++)
	{
		unsigned int depth = 0, m, first = t->lfirst[l], last = t->lfirst[l + 1];
		double const* q = t->poly + 2 * ((SH_TRIM_N + 1) * first + SH_TRIM_N / 2);
		int turn;
		if (pu > 0 && pv > 0)
			turn = 0;     /* closed both ways: as given, the face on their left */
		else 		if (pu > 0 || pv > 0)
		{
			double c[2], d[2], x[2], dl, off = 4 * t->sag + 1e-4 * t->diag;
			sh_trim_eval(t, first, 0.5, c, d);
			dl = hypot(d[0], d[1]);
			x[0] = c[0] - off * d[1] / (dl > 0 ? dl : 1); x[1] = c[1] + off * d[0] / (dl > 0 ? dl : 1);
			turn = sh_trim_winding(t, x) == 0;
		}
		else
		{
			for (m = 0; m < nl; m++)
			{
				unsigned int p2, j;
				int wn = 0;
				if (m == l)
					continue;
				for (p2 = t->lfirst[m]; p2 < t->lfirst[m + 1]; p2++)
				{
					double const* r = t->poly + 2 * (SH_TRIM_N + 1) * p2;
					for (j = 0; j < SH_TRIM_N; j++)
					{
						double left = (r[2 * j + 2] - r[2 * j]) * (q[1] - r[2 * j + 1]) - (q[0] - r[2 * j]) * (r[2 * j + 3] - r[2 * j + 1]);
						if (r[2 * j + 1] <= q[1]) { if (r[2 * j + 3] > q[1] && left > 0) wn++; }
						else if (r[2 * j + 3] <= q[1] && left < 0) wn--;
					}
				}
				if (wn != 0) depth++;
			}
			turn = (area[l] > 0) != (depth % 2 == 0);
		}
		if (turn)
		{
			/* reversed: the pieces in the other order, each run backwards */
			unsigned int x, y;
			for (x = first, y = last - 1; x < y; x++, y--)
			{
				qaws_curve const* tc = t->cv[x];
				double a0 = t->t0[x], a1 = t->t1[x];
				t->cv[x] = t->cv[y]; t->t0[x] = t->t0[y]; t->t1[x] = t->t1[y];
				t->cv[y] = tc; t->t0[y] = a0; t->t1[y] = a1;
			}
			for (x = first; x < last; x++)
			{
				double a0 = t->t0[x];
				t->t0[x] = t->t1[x]; t->t1[x] = a0;
				for (i = 0; i <= SH_TRIM_N; i++)
					sh_trim_eval(t, x, (double)i / SH_TRIM_N, t->poly + 2 * ((SH_TRIM_N + 1) * x + i), NULL);
			}
		}
	}
	sh_trim_polys(t);
	qaws_internal_free(area);
	return QAWS_STATUS_OK;
}

/* the s inside (0, 1) where the side passes within the tolerance through
   one of the points (not its own ends), increasing, one per place */
static unsigned int sh_side_tees(qaws_shell_atlas const* a, unsigned int f, int side, double const* pts, unsigned int npts, double* ss)
{
	qaws_vec3 e0 = sh_side_pos(a, f, side, 0), e1 = sh_side_pos(a, f, side, 1);
	unsigned int k, n = 0, i;
	for (k = 0; k < npts; k++)
	{
		qaws_vec3 x;
		double s;
		x.x = (qaws_scalar)pts[3 * k]; x.y = (qaws_scalar)pts[3 * k + 1]; x.z = (qaws_scalar)pts[3 * k + 2];
		if (sh_dist(x, e0) <= a->tol || sh_dist(x, e1) <= a->tol)
			continue;
		s = sh_invert_side(a, f, side, -1, x);
		if (!(s > 0 && s < 1) || sh_dist(sh_side_pos(a, f, side, s), x) > a->tol)
			continue;
		for (i = 0; i < n; i++)
			if (sh_dist(sh_side_pos(a, f, side, ss[i]), x) <= a->tol)
				break;
		if (i < n)
			continue;
		for (i = n; i > 0 && ss[i - 1] > s; i--) ss[i] = ss[i - 1];
		ss[i] = s;
		n++;
	}
	return n;
}

/* T-junctions: a side running through another side's end is split there,
   so that every edge joins whole sides. An untrimmed face with such a side
   becomes trimmed by its domain (a face closed in u or v by its rims); a
   face closed both ways is left whole */
static qaws_status sh_split_tees(qaws_shell_atlas* a)
{
	unsigned int f, total = 0, npts = 0;
	int k;
	double *pts, *ss;
	qaws_status st = QAWS_STATUS_OK;
	for (f = 0; f < a->nf; f++) total += SH_NS(a, f);
	pts = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (2 * total + 1)));
	ss = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (2 * total + 1)));
	if (!pts || !ss)
	{
		qaws_internal_free(pts); qaws_internal_free(ss);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (f = 0; f < a->nf; f++)
		for (k = 0; k < (int)SH_NS(a, f); k++)
		{
			unsigned int e;
			if (!sh_side_real(a, f, k))
				continue;
			for (e = 0; e < 2; e++)
			{
				qaws_vec3 x = sh_side_pos(a, f, k, e);
				pts[3 * npts] = x.x; pts[3 * npts + 1] = x.y; pts[3 * npts + 2] = x.z;
				npts++;
			}
		}
	for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
	{
		int any = 0;
		for (k = 0; k < (int)SH_NS(a, f) && !any; k++)
			if (sh_side_real(a, f, k) && sh_side_tees(a, f, k, pts, npts, ss) > 0)
				any = 1;
		if (!any)
			continue;
		if (!SH_TRIMMED(a, f))
		{
			if (a->c[f].pu > 0 && a->c[f].pv > 0)
				continue;
			if ((st = sh_trim_rect(&a->tr[f], &a->c[f])) != QAWS_STATUS_OK)
				break;
		}
		/* the pieces from the last, so the earlier keep their numbers */
		for (k = (int)SH_NS(a, f) - 1; k >= 4 && st == QAWS_STATUS_OK; k--)
		{
			unsigned int n;
			if (!sh_side_real(a, f, k) || !(n = sh_side_tees(a, f, k, pts, npts, ss)))
				continue;
			st = sh_trim_split(&a->tr[f], (unsigned int)(k - 4), ss, n);
		}
	}
	qaws_internal_free(pts); qaws_internal_free(ss);
	return st;
}

qaws_status qaws_shell_atlas_create_trimmed(qaws_shell_atlas** out_atlas, qaws_shell_face_desc const* faces, unsigned int n,
	qaws_scalar tolerance)
{
	qaws_shell_atlas* a;
	unsigned int i, j, total;
	int si, sj;
	double lo[3] = { 1e300, 1e300, 1e300 }, hi[3] = { -1e300, -1e300, -1e300 }, size;
	qaws_status st = QAWS_STATUS_OK;
	if (!faces || !n || !out_atlas)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_atlas = NULL;
	a = (qaws_shell_atlas*)qaws_internal_zalloc(1, sizeof(*a));
	if (!a)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	a->nf = n;
	a->s = (qaws_surface const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface const*), n));
	a->c = (qaws_internal_sg_ctx*)qaws_internal_zalloc(n, sizeof(qaws_internal_sg_ctx));
	a->tr = (sh_trim*)qaws_internal_zalloc(n, sizeof(sh_trim));
	a->off = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (n + 1)));
	if (!a->s || !a->c || !a->tr || !a->off)
	{
		qaws_shell_atlas_destroy(a);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		if (!faces[i].surface || (faces[i].trim_count && !faces[i].trims)) { st = QAWS_STATUS_INVALID_ARGUMENT; break; }
		a->s[i] = faces[i].surface;
		if ((st = qaws_internal_sg_init(faces[i].surface, 0, &a->c[i])) != QAWS_STATUS_OK)
			break;
		if (faces[i].trim_count)
		{
			st = sh_trim_build(&a->tr[i], faces[i].trims, faces[i].trim_count, a->c[i].pu, a->c[i].pv);
		}
	}
	/* the shell's size: the box of its faces' boundaries */
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		for (si = SH_TRIMMED(a, i) ? 4 : 0; si < (SH_TRIMMED(a, i) ? (int)SH_NS(a, i) : 4); si++)
		{
			unsigned int q;
			for (q = 0; q < 3; q++)
			{
				qaws_vec3 x = sh_side_pos(a, i, si, 0.5 * q);
				if (x.x < lo[0]) lo[0] = x.x;
				if (x.y < lo[1]) lo[1] = x.y;
				if (x.z < lo[2]) lo[2] = x.z;
				if (x.x > hi[0]) hi[0] = x.x;
				if (x.y > hi[1]) hi[1] = x.y;
				if (x.z > hi[2]) hi[2] = x.z;
			}
		}
	size = st == QAWS_STATUS_OK ? sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2])) : 0;
	a->tol = tolerance > 0 ? (double)tolerance : SH_TOL * (size > 0 ? size : 1);
	if (st == QAWS_STATUS_OK)
		st = sh_split_tees(a);
	total = 0;
	for (i = 0; i < n; i++) { a->off[i] = total; total += SH_NS(a, i); }
	a->off[n] = total;
	if (st == QAWS_STATUS_OK)
	{
		a->nb = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (total + 1)));
		a->nbside = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (total + 1)));
		a->rev = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (total + 1)));
		if (!a->nb || !a->nbside || !a->rev)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (j = 0; j < total && st == QAWS_STATUS_OK; j++) { a->nb[j] = SH_NONE; a->nbside[j] = -1; a->rev[j] = 0; }
	/* the shared sides */
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		for (si = 0; si < (int)SH_NS(a, i) && st == QAWS_STATUS_OK; si++)
		{
			if (SH_NB(a, i, si) != SH_NONE || !sh_side_real(a, i, si))
				continue;
			for (j = i; j < n && SH_NB(a, i, si) == SH_NONE; j++)
				for (sj = 0; sj < (int)SH_NS(a, j) && SH_NB(a, i, si) == SH_NONE; sj++)
				{
					int m;
					if ((j == i && sj == si) || SH_NB(a, j, sj) != SH_NONE || !sh_side_real(a, j, sj))
						continue;
					if (!(m = sh_sides_match(a, i, si, j, sj, a->tol)))
						continue;
					/* oriented alike: the edge runs opposite ways round the two faces */
					if (sh_side_ccw(si) * sh_side_ccw(sj) * m != -1)
					{
						st = QAWS_STATUS_INVALID_ARGUMENT;
						break;
					}
					SH_NB(a, i, si) = j; SH_NBSIDE(a, i, si) = sj; SH_REV(a, i, si) = m < 0;
					SH_NB(a, j, sj) = i; SH_NBSIDE(a, j, sj) = si; SH_REV(a, j, sj) = m < 0;
					a->ne++;
				}
		}
	if (st == QAWS_STATUS_OK)
		st = sh_find_vertices(a);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_atlas_destroy(a);
		return st;
	}
	*out_atlas = a;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_atlas_create(qaws_shell_atlas** out_atlas, qaws_surface const* const* surfaces, unsigned int n,
	qaws_scalar tolerance)
{
	qaws_shell_face_desc* d;
	unsigned int i;
	qaws_status st;
	if (!surfaces || !n || !out_atlas)
		return QAWS_STATUS_INVALID_ARGUMENT;
	d = (qaws_shell_face_desc*)qaws_internal_zalloc(n, sizeof(qaws_shell_face_desc));
	if (!d)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++) d[i].surface = surfaces[i];
	st = qaws_shell_atlas_create_trimmed(out_atlas, d, n, tolerance);
	qaws_internal_free(d);
	return st;
}

qaws_status qaws_shell_atlas_create_from_brep(qaws_shell_atlas** out_atlas, qaws_brep_shell const* shell, qaws_scalar tolerance)
{
	unsigned int n, i, l, loops = 0;
	qaws_shell_face_desc* f;
	qaws_path_2d* t = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!shell || !out_atlas)
		return QAWS_STATUS_INVALID_ARGUMENT;
	n = qaws_brep_get_face_count(shell);
	f = (qaws_shell_face_desc*)qaws_internal_zalloc((size_t)n + 1, sizeof(qaws_shell_face_desc));
	if (!f)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		st = qaws_brep_get_face_surface(&f[i].surface, shell, i);
		if (st == QAWS_STATUS_OK)
			loops += f[i].trim_count = qaws_internal_trim_loop_count(f[i].surface);
	}
	if (st == QAWS_STATUS_OK && loops)
	{
		t = (qaws_path_2d*)qaws_internal_zalloc(loops, sizeof(qaws_path_2d));
		if (!t)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0, loops = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		int outer = 0;
		if (!f[i].trim_count)
			continue;
		f[i].trims = t + loops;
		for (l = 0; l < f[i].trim_count; l++, loops++)
		{
			int out = 0;
			t[loops].curves = qaws_internal_trim_loop(&t[loops].curve_count, &out, f[i].surface, l);
			t[loops].closed = 1;
			outer |= out;
		}
		if (!outer)     /* its domain with holes: a face of an atlas has its domain's sides or loops */
			st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		f[i].surface = qaws_internal_trim_base(f[i].surface);
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_shell_atlas_create_trimmed(out_atlas, f, n, tolerance);
	qaws_internal_free(t);
	qaws_internal_free(f);
	return st;
}

void qaws_shell_atlas_destroy(qaws_shell_atlas* a)
{
	unsigned int i;
	if (!a)
		return;
	if (a->tr)
		for (i = 0; i < a->nf; i++) sh_trim_free(&a->tr[i]);
	qaws_internal_free(a->s); qaws_internal_free(a->c); qaws_internal_free(a->tr); qaws_internal_free(a->off); qaws_internal_free(a->nb); qaws_internal_free(a->nbside); qaws_internal_free(a->rev);
	qaws_internal_free(a->vpos); qaws_internal_free(a->vface);
	qaws_internal_free(a);
}

unsigned int qaws_shell_atlas_get_face_count(qaws_shell_atlas const* a)
{
	return a ? a->nf : 0;
}

qaws_surface const* qaws_shell_atlas_get_face(qaws_shell_atlas const* a, unsigned int face)
{
	return a && face < a->nf ? a->s[face] : NULL;
}

unsigned int qaws_shell_atlas_get_edge_count(qaws_shell_atlas const* a)
{
	return a ? a->ne : 0;
}

/* ------------------------------------------------------------------------ */
/*  Geodesics over edges                                                    */
/* ------------------------------------------------------------------------ */

/* how near uv is to the side (relative to the face's extent), and the
   side's s there */
static double sh_side_near(qaws_shell_atlas const* a, unsigned int f, int side, double const* uv, double* s)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	double d;
	if (side >= 4)
	{
		unsigned int p;
		d = sh_trim_project(&a->tr[f], uv, (unsigned int)(side - 4), &p, s);
		return d / (a->tr[f].diag > 0 ? a->tr[f].diag : 1);
	}
	if (side == 0 || side == 2)
	{
		*s = (uv[0] - c->u0) / (c->u1 - c->u0);
		d = fabs(uv[1] - (side == 0 ? c->v0 : c->v1)) / (c->v1 - c->v0);
	}
	else
	{
		*s = (uv[1] - c->v0) / (c->v1 - c->v0);
		d = fabs(uv[0] - (side == 3 ? c->u0 : c->u1)) / (c->u1 - c->u0);
	}
	if (*s < 0) *s = 0;
	if (*s > 1) *s = 1;
	return d;
}

/* inside the face: its domain (closed directions never leave it) and its
   trim */
static int sh_inside(qaws_shell_atlas const* a, unsigned int f, double const* uv)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	double eu = 1e-12 * (c->u1 - c->u0), ev = 1e-12 * (c->v1 - c->v0);
	if (c->pu <= 0 && (uv[0] < c->u0 - eu || uv[0] > c->u1 + eu)) return 0;
	if (c->pv <= 0 && (uv[1] < c->v0 - ev || uv[1] > c->v1 + ev)) return 0;
	return !SH_TRIMMED(a, f) || sh_trim_inside(&a->tr[f], uv);
}

/* the side's tangent in space (s growing) and the in-plane conormal
   pointing out of the face there */
static qaws_status sh_side_frame(qaws_shell_atlas const* a, unsigned int f, int side, double s, double* E, double* N)
{
	qaws_surface_eval_result r;
	double uv[2], duv[2], O[3];
	qaws_status st;
	sh_side_uv(a, f, side, s, uv, duv);
	st = sh_point(&a->c[f], uv, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r);
	if (st != QAWS_STATUS_OK)
		return st;
	sh_add3(E, r.du, duv[0], r.dv, duv[1]);
	if (side >= 4) sh_add3(O, r.du, duv[1], r.dv, -duv[0]);     /* right of the way round: out */
	else if (side == 0 || side == 2) sh_add3(O, r.dv, side == 0 ? -1 : 1, r.du, 0);
	else sh_add3(O, r.du, side == 3 ? -1 : 1, r.dv, 0);
	sh_unit(E);
	{
		double k = sh_dot(O, E);
		N[0] = O[0] - k * E[0]; N[1] = O[1] - k * E[1]; N[2] = O[2] - k * E[2];
		sh_unit(N);
	}
	return QAWS_STATUS_OK;
}

/* across the side: y (u, v, u', v') on face f at its side `side`, s, moved to
   the neighbour with the straightest continuation; 0 when there is none */
static int sh_cross(qaws_shell_atlas const* a, unsigned int* f, int side, double s, double* y)
{
	unsigned int g = SH_NB(a, *f, side);
	int sg2;
	qaws_surface_eval_result r, q;
	double uv[2], T[3], EA[3], NA[3], EB[3], NB[3], al, be, Tn[3], g3[3], rhs[2], det, sb;
	if (g == SH_NONE)
		return 0;
	sg2 = SH_NBSIDE(a, *f, side);
	sh_side_uv(a, *f, side, s, uv, NULL);
	if (sh_point(&a->c[*f], uv, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &r) != QAWS_STATUS_OK ||
		sh_side_frame(a, *f, side, s, EA, NA) != QAWS_STATUS_OK)
		return 0;
	sh_add3(T, r.du, y[2], r.dv, y[3]);
	al = sh_dot(T, EA);
	/* across, outwards (a graze may leave heading along the side, its
	   across part a rounding inward: on across all the same) */
	be = fabs(sh_dot(T, NA));
	/* (a graze crossed at least SH_GRAZE across, the speed kept: exactly
	   along the side it would cross back at once, and again) */
	{
		double tn = sqrt(al * al + be * be);
		if (be < SH_GRAZE * tn)
		{
			be = SH_GRAZE * tn;
			al = al < 0 ? -sqrt(tn * tn - be * be) : sqrt(tn * tn - be * be);
		}
	}
	/* the neighbour's point and frame */
	sb = sh_invert_side(a, g, sg2, side >= 4 || sg2 >= 4 ? -1 : (SH_REV(a, *f, side) ? 1 - s : s), r.position);
	sh_side_uv(a, g, sg2, sb, uv, NULL);
	if (sh_side_frame(a, g, sg2, sb, EB, NB) != QAWS_STATUS_OK ||
		sh_point(&a->c[g], uv, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &q) != QAWS_STATUS_OK)
		return 0;
	if (sh_dot(EA, EB) < 0) { EB[0] = -EB[0]; EB[1] = -EB[1]; EB[2] = -EB[2]; }
	/* into the neighbour: against its outward conormal */
	Tn[0] = al * EB[0] - be * NB[0]; Tn[1] = al * EB[1] - be * NB[1]; Tn[2] = al * EB[2] - be * NB[2];
	{
		double su[3], sv[3];
		sh_add3(su, q.du, 1, q.dv, 0);
		sh_add3(sv, q.dv, 1, q.du, 0);
		g3[0] = sh_dot(su, su); g3[1] = sh_dot(su, sv); g3[2] = sh_dot(sv, sv);
		rhs[0] = sh_dot(su, Tn); rhs[1] = sh_dot(sv, Tn);
	}
	det = g3[0] * g3[2] - g3[1] * g3[1];
	if (!(det > 0))
		return 0;
	y[0] = uv[0]; y[1] = uv[1];
	y[2] = (g3[2] * rhs[0] - g3[1] * rhs[1]) / det;
	y[3] = (g3[0] * rhs[1] - g3[1] * rhs[0]) / det;
	*f = g;
	return 1;
}

/* a run of the geodesic on one face: its start state and length */
typedef struct sh_run
{
	unsigned int face;
	double y0[4];
	double len;
} sh_run;

typedef struct sh_runs
{
	sh_run* r;
	unsigned int n, cap;
} sh_runs;

static int sh_runs_add(sh_runs* rs, unsigned int f, double const* y0, double len)
{
	if (!rs)
		return 1;
	if ((size_t)rs->n + 1 > rs->cap)
	{
		unsigned int cap = qaws_internal_grow(rs->cap, (size_t)rs->n + 1, 8);
		sh_run* q = cap ? (sh_run*)qaws_internal_realloc(rs->r, qaws_internal_mul2(sizeof(sh_run), cap)) : NULL;
		if (!q)
			return 0;
		rs->r = q;
		rs->cap = cap;
	}
	rs->r[rs->n].face = f;
	memcpy(rs->r[rs->n].y0, y0, sizeof(double) * 4);
	rs->r[rs->n].len = len;
	rs->n++;
	return 1;
}

/* along a meridian (coordinate ax varying, the other held at x): its length
   from w0 to w1, by Gauss on 8 stretches */
static double sh_meridian_length(qaws_internal_sg_ctx const* c, int ax, double x, double w0, double w1)
{
	static double const x8[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
	static double const w8[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
	double L = 0, h = (w1 - w0) / 8;
	unsigned int k, q, sg;
	for (k = 0; k < 8; k++)
		for (q = 0; q < 4; q++)
			for (sg = 0; sg < 2; sg++)
			{
				double w = w0 + h * (k + 0.5 + (sg ? 0.5 : -0.5) * x8[q]), g[3];
				if (qaws_internal_sg_first_form(g, ax ? x : w, ax ? w : x, c) == QAWS_STATUS_OK)
					L += 0.5 * fabs(h) * w8[q] * sqrt(ax ? g[2] : g[0]);
			}
	return L;
}

/* the point of the meridian at the length s from wp toward wt (bisection) */
static double sh_meridian_at(qaws_internal_sg_ctx const* c, int ax, double x, double wp, double wt, double s)
{
	double lo = wp, hi = wt;
	unsigned int it;
	for (it = 0; it < 60; it++)
	{
		double mid = 0.5 * (lo + hi);
		if (sh_meridian_length(c, ax, x, wp, mid) < s) lo = mid; else hi = mid;
	}
	return 0.5 * (lo + hi);
}

/* the geodesic from state y on face *f over the length L, across edges;
   y and *f become its end */
static qaws_status sh_trace(qaws_shell_atlas const* a, unsigned int* f, double* y, double L, sh_runs* runs, unsigned int* crossings)
{
	double left = L;
	unsigned int hops = 0;
	if (crossings) *crossings = 0;
	while (hops < 256)
	{
		qaws_internal_sg_ctx const* c = &a->c[*f];
		double y0[4], done = 0, speed = fabs(y[2]) + fabs(y[3]), step;
		int crossed = 0;
		memcpy(y0, y, sizeof(y0));
		step = speed > 0 ? 0.05 * (SH_TRIMMED(a, *f) && a->tr[*f].diag < c->diag ? a->tr[*f].diag : c->diag) / speed : left;
		if (!(step > 0)) step = left;
		while (done < left)
		{
			double h = step < left - done ? step : left - done, yt[4];
			if (SH_TRIMMED(a, *f))
			{
				/* no further than the nearest free trim piece (a step over both
				   sides of a thin hole would miss it), down to a thousandth of a step */
				unsigned int pp;
				double ss, sp = hypot(y[2], y[3]), dn = sh_trim_nearest(&a->tr[*f], y, SH_NONE, &pp, &ss, NULL);
				if (sp > 0 && dn / sp < h && SH_NB(a, *f, 4 + (int)pp) == SH_NONE)
					h = dn / sp > 1e-3 * step ? dn / sp : (1e-3 * step < h ? 1e-3 * step : h);
			}
			memcpy(yt, y, sizeof(yt));
			if (qaws_internal_sg_integrate(yt, h, c) == QAWS_STATUS_OK && sh_inside(a, *f, yt))
			{
				memcpy(y, yt, sizeof(yt));
				done += h;
				continue;
			}
			{
				/* it leaves within this step: the exit by bisection on the length */
				double lo = 0, hi = h, ylo[4], s, ys[4], dstart = done;
				unsigned int it;
				int side;
				memcpy(ys, y, sizeof(ys));
				memcpy(ylo, y, sizeof(ylo));
				for (it = 0; it < 80 && hi - lo > 1e-15 * (L + 1); it++)
				{
					double mid = 0.5 * (lo + hi), ym[4];
					memcpy(ym, y, sizeof(ym));
					if (qaws_internal_sg_integrate(ym, mid, c) == QAWS_STATUS_OK && sh_inside(a, *f, ym))
					{
						lo = mid;
						memcpy(ylo, ym, sizeof(ylo));
					}
					else
						hi = mid;
				}
				if (SH_TRIMMED(a, *f))
				{
					/* through a trim piece: the nearest one, then the geodesic
					   met with the piece itself by Newton on (length, s) (the
					   inside test went by the pieces' polygons) */
					sh_trim const* t = &a->tr[*f];
					unsigned int p, it2;
					double sp, hh = lo, ye[4], tc[2], tdc[2];
					double csh[2];
					sh_trim_nearest(t, ylo, SH_NONE, &p, &sp, csh);
					memcpy(ye, ylo, sizeof(ye));
					/* (from the step's start, before the crossing: the last point
					   inside the polygons may be past it) */
					for (it2 = 0; it2 < 16; it2++)
					{
						double F0, F1, det, dh, ds;
						sh_trim_eval(t, p, sp, tc, tdc);
						F0 = ye[0] - csh[0] - tc[0]; F1 = ye[1] - csh[1] - tc[1];
						det = -ye[2] * tdc[1] + tdc[0] * ye[3];
						if (!(fabs(det) > 0))
							break;
						dh = (-F0 * tdc[1] + tdc[0] * F1) / det;
						ds = (ye[2] * F1 - ye[3] * F0) / det;
						hh -= dh;
						sp -= ds;
						if (hh < 0) hh = 0;
						if (hh > h) hh = h;
						if (sp < 0) sp = 0;
						if (sp > 1) sp = 1;
						memcpy(ye, y, sizeof(ye));
						if (hh > 0 && qaws_internal_sg_integrate(ye, hh, c) != QAWS_STATUS_OK)
							break;
						if (fabs(dh) <= 1e-15 * (L + 1) && fabs(ds) <= 1e-15)
							break;
					}
					sh_trim_eval(t, p, sp, tc, NULL);
					if (hypot(ye[0] - csh[0] - tc[0], ye[1] - csh[1] - tc[1]) <= SH_EDGE_NEAR * t->diag)
					{
						memcpy(ylo, ye, sizeof(ylo));
						lo = hh;
					}
					side = 4 + (int)p;
					s = sp;
				}
				else
				/* the side: of those it heads out through, the one the exit is
				   nearest (a point past it may be past two sides by a corner) */
				{
					double dist[4], best = 1e300;
					int q;
					dist[0] = c->pv > 0 || ylo[3] >= 0 ? 1e300 : (ylo[1] - c->v0) / (c->v1 - c->v0);
					dist[1] = c->pu > 0 || ylo[2] <= 0 ? 1e300 : (c->u1 - ylo[0]) / (c->u1 - c->u0);
					dist[2] = c->pv > 0 || ylo[3] <= 0 ? 1e300 : (c->v1 - ylo[1]) / (c->v1 - c->v0);
					dist[3] = c->pu > 0 || ylo[2] >= 0 ? 1e300 : (ylo[0] - c->u0) / (c->u1 - c->u0);
					side = 0;
					for (q = 0; q < 4; q++)
						if (fabs(dist[q]) < best) { best = fabs(dist[q]); side = q; }
					/* none of those at the exit: a graze (a ray along a side,
					   past it by a rounding while heading along it): the side
					   it is nearest */
					if (best > SH_EDGE_NEAR)
					{
						double near[4];
						near[0] = c->pv > 0 ? 1e300 : (ylo[1] - c->v0) / (c->v1 - c->v0);
						near[1] = c->pu > 0 ? 1e300 : (c->u1 - ylo[0]) / (c->u1 - c->u0);
						near[2] = c->pv > 0 ? 1e300 : (c->v1 - ylo[1]) / (c->v1 - c->v0);
						near[3] = c->pu > 0 ? 1e300 : (ylo[0] - c->u0) / (c->u1 - c->u0);
						for (q = 0; q < 4; q++)
							if (fabs(near[q]) < best) { best = fabs(near[q]); side = q; }
					}
					/* along a closed direction: wrapped into its period (no corners there) */
					if (side == 0 || side == 2) s = c->pu > 0 ? (ylo[0] - c->u0) / c->pu - floor((ylo[0] - c->u0) / c->pu) : (ylo[0] - c->u0) / (c->u1 - c->u0);
					else s = c->pv > 0 ? (ylo[1] - c->v0) / c->pv - floor((ylo[1] - c->v0) / c->pv) : (ylo[1] - c->v0) / (c->v1 - c->v0);
					if (s < 0) s = 0;
					if (s > 1) s = 1;
				}
				done += lo;
				memcpy(y, ylo, sizeof(ylo));
				if (!sh_runs_add(runs, *f, y0, done))
					return QAWS_STATUS_ALLOCATION_FAILURE;
				/* a pole (a side along a closed direction's cross that is one
				   point, the top of a dome): through it, on the same face half
				   a period round, heading away */
				if (side < 4 && !SH_TRIMMED(a, *f) && ((c->pu > 0 && (side == 0 || side == 2)) || (c->pv > 0 && (side == 1 || side == 3))) &&
					sh_dist(sh_side_pos(a, *f, side, 0), sh_side_pos(a, *f, side, 0.5)) <= a->tol)
				{
					/* only a meridian reaches a pole (the others turn short of
					   it, and integrate past it): from the step's start along its
					   meridian to the pole, and on down the meridian half a period
					   round from a hair past it (the coordinates are singular at
					   the pole itself) */
					int ax = c->pu > 0 ? 1 : 0;
					double P = ax ? c->pu : c->pv, wp = (side == 0 || side == 3) ? (ax ? c->v0 : c->u0) : (ax ? c->v1 : c->u1);
					double D = sh_meridian_length(c, ax, ys[1 - ax], ys[ax], wp), eps = SH_TINY_RUN * c->diag * 100;
					double rem = left - dstart, go = rem - D < eps ? rem - D : eps, w;
					if (!(rem > D))
						return QAWS_STATUS_OK;
					w = sh_meridian_at(c, ax, ys[1 - ax], wp, ys[ax], go);
					y[1 - ax] = ys[1 - ax] + 0.5 * P;
					y[ax] = w;
					{
						double g[3], gw;
						if (qaws_internal_sg_first_form(g, ax ? y[0] : w, ax ? w : y[1], c) != QAWS_STATUS_OK)
							return QAWS_STATUS_NUMERICAL_FAILURE;
						gw = ax ? g[2] : g[0];
						y[2 + (1 - ax)] = 0;
						y[2 + ax] = (wp > w ? -1 : 1) / sqrt(gw > 0 ? gw : 1);
					}
					left -= dstart + D + go;
					hops++;
					crossed = 1;
					if (left <= SH_TINY_RUN * c->diag)
						return QAWS_STATUS_OK;
					break;
				}
				/* a corner of the domain: a vertex of the shell (on a trim, a
				   join of its pieces that is a vertex) */
				if (side >= 4)
				{
					int corner = s < SH_CORNER_S ? side : (s > 1 - SH_CORNER_S ? sh_side_next(a, *f, side) : -1);
					if (corner >= 0 && SH_VFACE(a, *f, corner) != SH_NONE)
						return QAWS_STATUS_OUT_OF_RANGE;
				}
				else if ((s < SH_CORNER_S || s > 1 - SH_CORNER_S) && !((side == 0 || side == 2) && c->pu > 0) && !((side == 1 || side == 3) && c->pv > 0))
					return QAWS_STATUS_OUT_OF_RANGE;
				if (!sh_cross(a, f, side, s, y))
					return QAWS_STATUS_OUT_OF_RANGE;
				left -= done;
				hops++;
				crossed = 1;
				if (crossings) (*crossings)++;
				/* (a rounding of it left: done on the edge, which is on both
				   faces; going on, a step that short could land a rounding
				   either side and cross back, and back) */
				if (left <= SH_TINY_RUN * a->c[*f].diag)
					return QAWS_STATUS_OK;
				break;
			}
		}
		if (!crossed)
			return sh_runs_add(runs, *f, y0, done) ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	}
	return QAWS_STATUS_NUMERICAL_FAILURE;
}

/* p on its face: inside its trim, or on it to a rounding (a corner, an edge) */
static int sh_on_face(qaws_shell_atlas const* a, qaws_shell_point p)
{
	double uv[2], s;
	unsigned int q;
	if (!SH_TRIMMED(a, p.face))
		return 1;
	uv[0] = p.uv.x; uv[1] = p.uv.y;
	return sh_inside(a, p.face, uv) || sh_trim_nearest(&a->tr[p.face], uv, SH_NONE, &q, &s, NULL) <= SH_EDGE_NEAR * a->tr[p.face].diag;
}

/* the start state: p with its unit (u, v) direction */
static qaws_status sh_start(qaws_shell_atlas const* a, qaws_shell_point p, double const* d, double* y)
{
	qaws_internal_sg_ctx const* c;
	double g[3], n;
	qaws_status st;
	if (!a || p.face >= a->nf || !sh_on_face(a, p))
		return QAWS_STATUS_INVALID_ARGUMENT;
	c = &a->c[p.face];
	if ((st = qaws_internal_sg_first_form(g, p.uv.x, p.uv.y, c)) != QAWS_STATUS_OK)
		return st;
	n = sqrt(g[0] * d[0] * d[0] + 2 * g[1] * d[0] * d[1] + g[2] * d[1] * d[1]);
	if (!(n > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	y[0] = p.uv.x; y[1] = p.uv.y; y[2] = d[0] / n; y[3] = d[1] / n;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_exp(qaws_shell_point* out_point, qaws_vec3* out_velocity, unsigned int* out_crossings, qaws_shell_atlas const* a,
	qaws_shell_point p, qaws_vec2 direction, qaws_scalar length)
{
	double y[4], d[2];
	unsigned int f;
	qaws_status st;
	d[0] = direction.x; d[1] = direction.y;
	if ((st = sh_start(a, p, d, y)) != QAWS_STATUS_OK)
		return st;
	f = p.face;
	if ((st = sh_trace(a, &f, y, (double)length, NULL, out_crossings)) != QAWS_STATUS_OK)
		return st;
	if (out_point)
	{
		out_point->face = f;
		out_point->uv.x = (qaws_scalar)y[0]; out_point->uv.y = (qaws_scalar)y[1];
	}
	if (out_velocity)
	{
		qaws_surface_eval_result r;
		if ((st = qaws_internal_sg_eval(&r, y[0], y[1], QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, &a->c[f])) != QAWS_STATUS_OK)
			return st;
		out_velocity->x = (qaws_scalar)(r.du.x * y[2] + r.dv.x * y[3]);
		out_velocity->y = (qaws_scalar)(r.du.y * y[2] + r.dv.y * y[3]);
		out_velocity->z = (qaws_scalar)(r.du.z * y[2] + r.dv.z * y[3]);
	}
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Shell curves                                                            */
/* ------------------------------------------------------------------------ */

struct qaws_shell_curve
{
	qaws_shell_atlas const* a;
	unsigned int n, cap;
	unsigned int* face;
	qaws_surface_curve** c;
	qaws_curve** keep;              /* (u, v) curves made here, wrapped by c */
	int closed;
};

static qaws_shell_curve* sh_curve_new(qaws_shell_atlas const* a)
{
	qaws_shell_curve* sc = (qaws_shell_curve*)qaws_internal_zalloc(1, sizeof(qaws_shell_curve));
	if (sc) sc->a = a;
	return sc;
}

static qaws_status sh_curve_push(qaws_shell_curve* sc, unsigned int face, qaws_surface_curve* c, qaws_curve* keep)
{
	if ((size_t)sc->n + 1 > sc->cap)
	{
		unsigned int cap = qaws_internal_grow(sc->cap, (size_t)sc->n + 1, 8);
		unsigned int* f = cap ? (unsigned int*)qaws_internal_realloc(sc->face, qaws_internal_mul2(sizeof(unsigned int), cap)) : NULL;
		qaws_surface_curve** cc;
		qaws_curve** kk;
		if (!f) { qaws_surface_curve_destroy(c); qaws_curve_destroy(keep); return QAWS_STATUS_ALLOCATION_FAILURE; }
		sc->face = f;
		cc = (qaws_surface_curve**)qaws_internal_realloc(sc->c, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap));
		if (!cc) { qaws_surface_curve_destroy(c); qaws_curve_destroy(keep); return QAWS_STATUS_ALLOCATION_FAILURE; }
		sc->c = cc;
		kk = (qaws_curve**)qaws_internal_realloc(sc->keep, qaws_internal_mul2(sizeof(qaws_curve*), cap));
		if (!kk) { qaws_surface_curve_destroy(c); qaws_curve_destroy(keep); return QAWS_STATUS_ALLOCATION_FAILURE; }
		sc->keep = kk;
		sc->cap = cap;
	}
	sc->face[sc->n] = face;
	sc->c[sc->n] = c;
	sc->keep[sc->n] = keep;
	sc->n++;
	return QAWS_STATUS_OK;
}

void qaws_shell_curve_destroy(qaws_shell_curve* sc)
{
	unsigned int i;
	if (!sc)
		return;
	for (i = 0; i < sc->n; i++) { qaws_surface_curve_destroy(sc->c[i]); qaws_curve_destroy(sc->keep[i]); }
	qaws_internal_free(sc->face); qaws_internal_free(sc->c); qaws_internal_free(sc->keep);
	qaws_internal_free(sc);
}

/* the curve run backwards: its runs in the other order, each reversed */
static qaws_status sh_curve_reversed(qaws_shell_curve const* in, qaws_shell_curve** out)
{
	qaws_shell_curve* sc = sh_curve_new(in->a);
	unsigned int i;
	qaws_status st = sc ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = in->n; i > 0 && st == QAWS_STATUS_OK; i--)
	{
		qaws_curve* cv = NULL;
		qaws_surface_curve* c = NULL;
		st = qaws_curve_reverse(&cv, qaws_surface_curve_get_uv(in->c[i - 1]));
		if (st == QAWS_STATUS_OK)
			st = qaws_surface_curve_create_uv(&c, in->a->s[in->face[i - 1]], cv);
		if (st == QAWS_STATUS_OK)
			st = sh_curve_push(sc, in->face[i - 1], c, cv);
		else
			qaws_curve_destroy(cv);
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_curve_destroy(sc);
		return st;
	}
	sc->closed = in->closed;
	*out = sc;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_curve_create_geodesic_ray(qaws_shell_curve** out_curve, qaws_shell_atlas const* a, qaws_shell_point p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance)
{
	double y[4], d[2];
	unsigned int f, i;
	sh_runs runs;
	qaws_shell_curve* sc;
	qaws_status st;
	if (!out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	d[0] = direction.x; d[1] = direction.y;
	if ((st = sh_start(a, p, d, y)) != QAWS_STATUS_OK)
		return st;
	memset(&runs, 0, sizeof(runs));
	f = p.face;
	st = sh_trace(a, &f, y, (double)length, &runs, NULL);
	sc = st == QAWS_STATUS_OK ? sh_curve_new(a) : NULL;
	if (st == QAWS_STATUS_OK && !sc)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < runs.n && st == QAWS_STATUS_OK; i++)
	{
		qaws_surface_curve* c = NULL;
		qaws_vec2 q, dd;
		/* a run a rounding long (a ray past a vertex by a hair): left out */
		if (!(runs.r[i].len > SH_TINY_RUN * a->c[runs.r[i].face].diag))
			continue;
		{
			/* (rounded into its face's domain on open directions: a start on a side) */
			qaws_internal_sg_ctx const* cf = &a->c[runs.r[i].face];
			double su = runs.r[i].y0[0], sv = runs.r[i].y0[1];
			if (cf->pu <= 0) { if (su < cf->u0) su = cf->u0; if (su > cf->u1) su = cf->u1; }
			if (cf->pv <= 0) { if (sv < cf->v0) sv = cf->v0; if (sv > cf->v1) sv = cf->v1; }
			q.x = (qaws_scalar)su; q.y = (qaws_scalar)sv;
			if (cf->pu <= 0) { if (q.x < (qaws_scalar)cf->u0) q.x = (qaws_scalar)cf->u0; if (q.x > (qaws_scalar)cf->u1) q.x = (qaws_scalar)cf->u1; }
			if (cf->pv <= 0) { if (q.y < (qaws_scalar)cf->v0) q.y = (qaws_scalar)cf->v0; if (q.y > (qaws_scalar)cf->v1) q.y = (qaws_scalar)cf->v1; }
		}
		dd.x = (qaws_scalar)runs.r[i].y0[2]; dd.y = (qaws_scalar)runs.r[i].y0[3];
		{
			/* a run ending on a side by a corner may, from its rounded start,
			   overshoot the domain by a rounding: shortened by as much */
			double len = runs.r[i].len, cut = SH_TINY_RUN * a->c[runs.r[i].face].diag;
			unsigned int tries;
			st = qaws_surface_curve_create_geodesic_ray(&c, a->s[runs.r[i].face], q, dd, (qaws_scalar)len, tolerance);
			for (tries = 0; st == QAWS_STATUS_OUT_OF_RANGE && tries < 4 && len > 2 * cut; tries++, cut *= 4)
			{
				len -= cut;
				st = qaws_surface_curve_create_geodesic_ray(&c, a->s[runs.r[i].face], q, dd, (qaws_scalar)len, tolerance);
			}
		}
		if (st == QAWS_STATUS_OK)
			st = sh_curve_push(sc, runs.r[i].face, c, NULL);
	}
	qaws_internal_free(runs.r);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_curve_destroy(sc);
		return st;
	}
	*out_curve = sc;
	return QAWS_STATUS_OK;
}

/* the circle's point at angle th: the ray from the centre run r; or, with a
   base, the front of an offset: the base curve's point at s0 + (s1 - s0) th
   (on face c.face) carried r along its unit conormal on the side */
typedef struct sh_circ
{
	qaws_shell_atlas const* a;
	qaws_shell_point c;
	double r;
	qaws_curve const* base;
	double s0, s1, side;
} sh_circ;

static qaws_status sh_circ_at(sh_circ const* k, double th, unsigned int* f, double* uv)
{
	double end[2], vel[2], y[4];
	qaws_status st;
	double cc[2];
	if (k->base)
	{
		/* (a front point a rounding on a shell vertex, where its geodesic
		   stops, taken a hair either side) */
		unsigned int tries;
		for (tries = 0; tries < 3; tries++)
		{
			double t = th + (tries == 1 ? 1e-7 : tries == 2 ? -1e-7 : 0);
			if ((st = qaws_internal_sg_conormal(y, k->base, k->s0 + (k->s1 - k->s0) * t, k->side, &k->a->c[k->c.face])) != QAWS_STATUS_OK)
				return st;
			*f = k->c.face;
			st = sh_trace(k->a, f, y, k->r, NULL, NULL);
			uv[0] = y[0]; uv[1] = y[1];
			if (st != QAWS_STATUS_OUT_OF_RANGE)
				break;
		}
		return st;
	}
	cc[0] = k->c.uv.x; cc[1] = k->c.uv.y;
	if ((st = qaws_internal_sg_shoot(end, vel, cc, th, 0, &k->a->c[k->c.face])) != QAWS_STATUS_OK)
		return st;
	y[0] = end[0]; y[1] = end[1]; y[2] = vel[0]; y[3] = vel[1];
	*f = k->c.face;
	st = sh_trace(k->a, f, y, k->r, NULL, NULL);
	uv[0] = y[0]; uv[1] = y[1];
	return st;
}

/* the circle's point at th seen from face f: a point of another face on a
   side it shares with f (a ray from a vertex running along a curved edge
   ends on it either side) moved into f's (u, v); *g the face it is on */
static qaws_status sh_circ_on(sh_circ const* k, unsigned int f, double th, unsigned int* g, double* uv)
{
	qaws_shell_atlas const* a = k->a;
	qaws_internal_sg_ctx const* c;
	qaws_status st = sh_circ_at(k, th, g, uv);
	int side;
	if (st != QAWS_STATUS_OK || *g == f)
		return st;
	c = &a->c[*g];
	for (side = 0; side < (int)SH_NS(a, *g); side++)
	{
		double s, d, p[2];
		qaws_surface_eval_result r;
		int sf = SH_NBSIDE(a, *g, side);
		if (SH_NB(a, *g, side) != f)
			continue;
		d = sh_side_near(a, *g, side, uv, &s);
		if (d > SH_EDGE_NEAR)
			continue;
		sh_side_uv(a, *g, side, s, p, NULL);
		if (sh_point(c, p, QAWS_SURFACE_EVAL_POSITION, &r) != QAWS_STATUS_OK)
			continue;
		sh_side_uv(a, f, sf, sh_invert_side(a, f, sf, side >= 4 || sf >= 4 ? -1 : (SH_REV(a, *g, side) ? 1 - s : s), r.position), uv, NULL);
		*g = f;
		break;
	}
	return QAWS_STATUS_OK;
}

/* a run of the circle on face f for angles in [ta, tb], its ends given
   (on the face's sides): a Hermite in (u, v) through points of the
   exponential map, refined until its midpoints agree within the tolerance
   or stop gaining (a fold of the rays: a ray from a vertex grazing a curved
   edge changes face before its end reaches the side, and the end put on
   the side differs from the ray's by as much at any refinement) */
static qaws_status sh_fit_run(sh_circ const* k, unsigned int f, double ta, double tb, double const* ea, double const* eb,
	double tol, qaws_curve** out)
{
	unsigned int n = 16;
	double prev = 1e300;
	*out = NULL;
	while (n <= 4096)
	{
		double* pts = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 4, (n + 1)));
		double *der, dt = (tb - ta) / n, worst = 0, dl = SH_FIT_DL * (tb - ta);
		unsigned int j, ff;
		qaws_status st = QAWS_STATUS_OK;
		qaws_hermite_desc hd;
		qaws_scalar* buf;
		qaws_curve* cv = NULL;
		if (!pts)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		der = pts + 2 * (n + 1);
		for (j = 0; j <= n && st == QAWS_STATUS_OK; j++)
		{
			double t = ta + dt * j, p[2], qa[2], qb[2], t0, t1;
			if (j == 0) { p[0] = ea[0]; p[1] = ea[1]; }
			else if (j == n) { p[0] = eb[0]; p[1] = eb[1]; }
			else if ((st = sh_circ_on(k, f, t, &ff, p)) == QAWS_STATUS_OK && ff != f)
				st = QAWS_STATUS_NUMERICAL_FAILURE;
			pts[2 * j] = p[0]; pts[2 * j + 1] = p[1];
			/* d/dj by a difference on the face (one-sided at the ends) */
			t0 = j == 0 ? t : t - dl;
			t1 = j == n ? t : t + dl;
			/* (the ends' own rays, not the ends put on the sides: a difference
			   over dl would magnify that rounding) */
			if (st == QAWS_STATUS_OK && (st = sh_circ_on(k, f, t0, &ff, qa)) == QAWS_STATUS_OK && ff != f) st = QAWS_STATUS_NUMERICAL_FAILURE;
			if (st == QAWS_STATUS_OK && (st = sh_circ_on(k, f, t1, &ff, qb)) == QAWS_STATUS_OK && ff != f) st = QAWS_STATUS_NUMERICAL_FAILURE;
			if (st == QAWS_STATUS_OK)
			{
				/* the copies across a closed direction: qa, qb near p */
				qaws_internal_sg_ctx const* c = &k->a->c[f];
				if (c->pu > 0) { qa[0] += c->pu * floor((p[0] - qa[0]) / c->pu + 0.5); qb[0] += c->pu * floor((p[0] - qb[0]) / c->pu + 0.5); }
				if (c->pv > 0) { qa[1] += c->pv * floor((p[1] - qa[1]) / c->pv + 0.5); qb[1] += c->pv * floor((p[1] - qb[1]) / c->pv + 0.5); }
				der[2 * j] = (qb[0] - qa[0]) / (t1 - t0) * dt;
				der[2 * j + 1] = (qb[1] - qa[1]) / (t1 - t0) * dt;
			}
		}
		/* the points continuous across a closed direction */
		for (j = 1; j <= n && st == QAWS_STATUS_OK; j++)
		{
			qaws_internal_sg_ctx const* c = &k->a->c[f];
			if (c->pu > 0) pts[2 * j] += c->pu * floor((pts[2 * j - 2] - pts[2 * j]) / c->pu + 0.5);
			if (c->pv > 0) pts[2 * j + 1] += c->pv * floor((pts[2 * j - 1] - pts[2 * j + 1]) / c->pv + 0.5);
		}
		buf = st == QAWS_STATUS_OK ? (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 4, (n + 1))) : NULL;
		if (st == QAWS_STATUS_OK && !buf)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		if (st == QAWS_STATUS_OK)
		{
			for (j = 0; j < 2 * (n + 1); j++) { buf[j] = (qaws_scalar)pts[j]; buf[2 * (n + 1) + j] = (qaws_scalar)der[j]; }
			memset(&hd, 0, sizeof(hd));
			hd.dimension = QAWS_DIMENSION_2D; hd.degree = 3;
			hd.points = buf; hd.point_count = n + 1;
			hd.derivatives = buf + 2 * (n + 1); hd.derivative_count = n + 1;
			st = qaws_curve_create_hermite(&cv, &hd);
		}
		qaws_internal_free(buf);
		for (j = 0; j < n && st == QAWS_STATUS_OK; j++)
		{
			double p[2];
			qaws_eval_result_2d e;
			if ((st = sh_circ_on(k, f, ta + dt * (j + 0.5), &ff, p)) != QAWS_STATUS_OK)
				break;
			if (ff != f)
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			if (qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(j + 0.5), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
			{
				qaws_internal_sg_ctx const* c = &k->a->c[f];
				double du = (double)e.position.x - p[0], dv = (double)e.position.y - p[1];
				if (c->pu > 0) du -= c->pu * floor(du / c->pu + 0.5);
				if (c->pv > 0) dv -= c->pv * floor(dv / c->pv + 0.5);
				if (hypot(du, dv) > worst) worst = hypot(du, dv);
			}
		}
		qaws_internal_free(pts);
		if (st != QAWS_STATUS_OK)
		{
			qaws_curve_destroy(cv);
			return st;
		}
		if (worst <= tol || n >= 4096 || (n >= 64 && worst > 0.7 * prev))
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

/* the circle's end on a face's side: the last angle still on face f (by
   bisection from ta on f to tb off it) and that point put on the side */
static qaws_status sh_circ_edge(sh_circ const* k, unsigned int f, double ta, double tb, double* t_out, double* uv_out)
{
	unsigned int it, ff;
	double p[2], lo = ta, hi = tb;
	qaws_internal_sg_ctx const* c = &k->a->c[f];
	qaws_status st = QAWS_STATUS_OK;
	for (it = 0; it < 70; it++)
	{
		double mid = 0.5 * (lo + hi);
		if ((st = sh_circ_at(k, mid, &ff, p)) != QAWS_STATUS_OK)
			return st;
		if (ff == f) lo = mid; else hi = mid;
	}
	if ((st = sh_circ_at(k, lo, &ff, p)) != QAWS_STATUS_OK)
		return st;
	/* onto the nearest side the circle crosses */
	if (SH_TRIMMED(k->a, f))
	{
		unsigned int pc;
		double sp, csh[2];
		sh_trim_nearest(&k->a->tr[f], p, SH_NONE, &pc, &sp, csh);
		sh_trim_eval(&k->a->tr[f], pc, sp, p, NULL);
		p[0] += csh[0]; p[1] += csh[1];
	}
	else
	{
		double du0 = fabs(p[0] - c->u0) / (c->u1 - c->u0), du1 = fabs(p[0] - c->u1) / (c->u1 - c->u0);
		double dv0 = fabs(p[1] - c->v0) / (c->v1 - c->v0), dv1 = fabs(p[1] - c->v1) / (c->v1 - c->v0), m = 1e300;
		int side = -1;
		if (c->pv <= 0 && dv0 < m) { m = dv0; side = 0; }
		if (c->pu <= 0 && du1 < m) { m = du1; side = 1; }
		if (c->pv <= 0 && dv1 < m) { m = dv1; side = 2; }
		if (c->pu <= 0 && du0 < m) { m = du0; side = 3; }
		if (side == 0) p[1] = c->v0;
		if (side == 1) p[0] = c->u1;
		if (side == 2) p[1] = c->v1;
		if (side == 3) p[0] = c->u0;
	}
	*t_out = lo;
	uv_out[0] = p[0]; uv_out[1] = p[1];
	return st;
}

/* a centre on a seam (to a rounding) taken a hair off it: the rays from it
   along the seam would otherwise meet whatever starts there (a trim's join,
   a vertex above it) exactly, a rounding either side */
static qaws_shell_point sh_off_seam(qaws_shell_atlas const* a, qaws_shell_point p)
{
	qaws_internal_sg_ctx const* c;
	double w;
	if (!a || p.face >= a->nf)
		return p;
	c = &a->c[p.face];
	if (c->pu > 0)
	{
		w = ((double)p.uv.x - c->u0) / c->pu;
		if (fabs(w - floor(w + 0.5)) < SH_SEAM_OFF)
			p.uv.x = (qaws_scalar)(c->u0 + c->pu * (floor(w + 0.5) + SH_SEAM_OFF));
	}
	if (c->pv > 0)
	{
		w = ((double)p.uv.y - c->v0) / c->pv;
		if (fabs(w - floor(w + 0.5)) < SH_SEAM_OFF)
			p.uv.y = (qaws_scalar)(c->v0 + c->pv * (floor(w + 0.5) + SH_SEAM_OFF));
	}
	return p;
}

qaws_status qaws_shell_curve_create_geodesic_circle(qaws_shell_curve** out_curve, qaws_shell_atlas const* a, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance)
{
	sh_circ k = { 0 };
	unsigned int n = 64, i, *fa = NULL;
	double* th = NULL;
	qaws_shell_curve* sc = NULL;
	qaws_status st = QAWS_STATUS_OK;
	double tol;
	if (!a || !out_curve || centre.face >= a->nf || !(radius > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	centre = sh_off_seam(a, centre);
	if (!sh_on_face(a, centre))
		return QAWS_STATUS_INVALID_ARGUMENT;
	k.a = a; k.c = centre; k.r = (double)radius;
	tol = tolerance > 0 ? (double)tolerance * a->c[centre.face].diag : a->c[centre.face].tol;
	/* the faces the circle visits, at n angles */
	fa = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (n + 1)));
	th = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (n + 1)));
	sc = sh_curve_new(a);
	if (!fa || !th || !sc)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		double p[2];
		th[i] = 2 * SH_PI * i / n;
		st = sh_circ_at(&k, th[i], &fa[i], p);
	}
	if (st == QAWS_STATUS_OK)
	{
		unsigned int first = n;
		for (i = 0; i < n; i++)
			if (fa[i] != fa[(i + n - 1) % n]) { first = i; break; }
		if (first == n)
		{
			/* on one face: the face's own geodesic circle */
			qaws_surface_curve* c = NULL;
			st = qaws_surface_curve_create_geodesic_arc(&c, a->s[centre.face == fa[0] ? centre.face : fa[0]], centre.uv, radius,
				0, (qaws_scalar)(2 * SH_PI), tolerance);
			if (fa[0] != centre.face && st == QAWS_STATUS_OK)
			{
				qaws_surface_curve_destroy(c);
				st = QAWS_STATUS_UNSUPPORTED_OPERATION;
			}
			else if (st == QAWS_STATUS_OK)
				st = sh_curve_push(sc, centre.face, c, NULL);
		}
		else
		{
			/* the runs, from the first change of face round to it */
			unsigned int start = first, j = 0;
			while (st == QAWS_STATUS_OK && j < n)
			{
				unsigned int f = fa[(start + j) % n], m = 0;
				double ta, tb, ea[2], eb[2], tprev = th[(start + j + n - 1) % n], tcur = th[(start + j) % n];
				qaws_curve* cv = NULL;
				qaws_surface_curve* c = NULL;
				/* the entry: the last angle off f before it, on f's side */
				{
					/* bisection from tcur (on f) back to tprev (off f) */
					if (tprev > tcur) tprev -= 2 * SH_PI;
					st = sh_circ_edge(&k, f, tcur, tprev, &ta, ea);
				}
				while (st == QAWS_STATUS_OK && fa[(start + j + m) % n] == f && m < n) m++;
				if (st != QAWS_STATUS_OK)
					break;
				{
					double tlast = th[(start + j + m - 1) % n], tnext = th[(start + j + m) % n];
					if (tlast < ta) tlast += 2 * SH_PI;
					while (tnext < tlast) tnext += 2 * SH_PI;
					st = sh_circ_edge(&k, f, tlast, tnext, &tb, eb);
					while (tb < ta) tb += 2 * SH_PI;
				}
				if (st == QAWS_STATUS_OK)
				{
					st = sh_fit_run(&k, f, ta, tb, ea, eb, tol, &cv);
				}
				if (st == QAWS_STATUS_OK)
					st = qaws_surface_curve_create_uv(&c, a->s[f], cv);
				if (st == QAWS_STATUS_OK)
					st = sh_curve_push(sc, f, c, cv);
				else
					qaws_curve_destroy(cv);
				j += m;
			}
		}
	}
	qaws_internal_free(fa); qaws_internal_free(th);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_curve_destroy(sc);
		return st;
	}
	sc->closed = 1;
	*out_curve = sc;
	return QAWS_STATUS_OK;
}

unsigned int qaws_shell_curve_get_run_count(qaws_shell_curve const* sc)
{
	return sc ? sc->n : 0;
}

qaws_status qaws_shell_curve_get_run(unsigned int* out_face, qaws_surface_curve const** out_curve, qaws_shell_curve const* sc,
	unsigned int index)
{
	if (!sc || index >= sc->n)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_face) *out_face = sc->face[index];
	if (out_curve) *out_curve = sc->c[index];
	return QAWS_STATUS_OK;
}

int qaws_shell_curve_is_closed(qaws_shell_curve const* sc)
{
	return sc ? sc->closed : 0;
}

qaws_status qaws_shell_curve_get_length(qaws_scalar* out_length, qaws_shell_curve const* sc)
{
	unsigned int i;
	double L = 0;
	if (!sc || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < sc->n; i++)
	{
		qaws_scalar l = 0;
		qaws_status st = qaws_surface_curve_get_length(&l, sc->c[i]);
		if (st != QAWS_STATUS_OK)
			return st;
		L += (double)l;
	}
	*out_length = (qaws_scalar)L;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Regions                                                                 */
/* ------------------------------------------------------------------------ */

struct qaws_shell_region
{
	qaws_shell_atlas const* a;
	qaws_surface_region** f;        /* per face, NULL: none of it */
};

/* a point on a face's boundary as (circuit, place): an open face has one
   circuit of its four sides (place 0..4, counter-clockwise from (u0, v0));
   a face closed in u has two, its bottom (u growing) and top (u falling),
   each of length 1, and likewise in v */
static void sh_place(qaws_internal_sg_ctx const* c, double const* uv, int* circuit, double* place)
{
	double su = (uv[0] - c->u0) / (c->u1 - c->u0), sv = (uv[1] - c->v0) / (c->v1 - c->v0);
	if (c->pu > 0)
	{
		double w = (uv[0] - c->u0) / c->pu;
		w -= floor(w);
		if (fabs(sv) < fabs(sv - 1)) { *circuit = 0; *place = w; }
		else { *circuit = 1; *place = 1 - w; if (*place >= 1) *place -= 1; }
		return;
	}
	if (c->pv > 0)
	{
		double w = (uv[1] - c->v0) / c->pv;
		w -= floor(w);
		if (fabs(su - 1) < fabs(su)) { *circuit = 0; *place = w; }
		else { *circuit = 1; *place = 1 - w; if (*place >= 1) *place -= 1; }
		return;
	}
	*circuit = 0;
	{
		double d0 = fabs(sv), d1 = fabs(su - 1), d2 = fabs(sv - 1), d3 = fabs(su), m = d0;
		int side = 0;
		if (d1 < m) { m = d1; side = 1; }
		if (d2 < m) { m = d2; side = 2; }
		if (d3 < m) { m = d3; side = 3; }
		if (su < 0) su = 0;
		if (su > 1) su = 1;
		if (sv < 0) sv = 0;
		if (sv > 1) sv = 1;
		*place = side == 0 ? su : side == 1 ? 1 + sv : side == 2 ? 3 - su : 4 - sv;
		if (*place >= 4) *place -= 4;
	}
}

/* the (u, v) of a place on an open face's circuit */
static void sh_place_uv(qaws_internal_sg_ctx const* c, double place, double* uv)
{
	if (place < 1) { uv[0] = c->u0 + place * (c->u1 - c->u0); uv[1] = c->v0; }
	else if (place < 2) { uv[0] = c->u1; uv[1] = c->v0 + (place - 1) * (c->v1 - c->v0); }
	else if (place < 3) { uv[0] = c->u1 - (place - 2) * (c->u1 - c->u0); uv[1] = c->v1; }
	else { uv[0] = c->u0; uv[1] = c->v1 - (place - 3) * (c->v1 - c->v0); }
}

/* on a trimmed face: the circuit is a trim loop, the place its piece's
   number in the loop plus s (0 up to the loop's piece count) */
static void sh_trim_place(sh_trim const* t, double const* uv, int* circuit, double* place)
{
	unsigned int p, l;
	double s;
	sh_trim_project(t, uv, SH_NONE, &p, &s);
	l = t->loop[p];
	*circuit = (int)l;
	*place = (double)(p - t->lfirst[l]) + s;
	if (*place >= (double)(t->lfirst[l + 1] - t->lfirst[l]))
		*place -= (double)(t->lfirst[l + 1] - t->lfirst[l]);
}

static void sh_face_place(qaws_shell_atlas const* a, unsigned int f, double const* uv, int* circuit, double* place)
{
	if (SH_TRIMMED(a, f))
		sh_trim_place(&a->tr[f], uv, circuit, place);
	else
		sh_place(&a->c[f], uv, circuit, place);
}

/* the curves made for one face's loops */
typedef struct sh_bag
{
	qaws_curve** c;
	unsigned int n, cap;
	qaws_surface_curve** sc;
	unsigned int ns, caps;
} sh_bag;

static qaws_status sh_bag_line(sh_bag* b, qaws_surface const* s, double const* p, double const* q, qaws_surface_curve const** out)
{
	qaws_bezier_desc bd;
	qaws_scalar cp[4];
	qaws_curve* k = NULL;
	qaws_surface_curve* sc = NULL;
	qaws_status st;
	cp[0] = (qaws_scalar)p[0]; cp[1] = (qaws_scalar)p[1]; cp[2] = (qaws_scalar)q[0]; cp[3] = (qaws_scalar)q[1];
	memset(&bd, 0, sizeof(bd));
	bd.dimension = QAWS_DIMENSION_2D; bd.degree = 1; bd.control_points = cp; bd.control_point_count = 2;
	if ((st = qaws_curve_create_bezier(&k, &bd)) != QAWS_STATUS_OK)
		return st;
	st = qaws_surface_curve_create_uv(&sc, s, k);
	qaws_curve_destroy(k);
	if (st != QAWS_STATUS_OK)
		return st;
	if ((size_t)b->ns + 1 > b->caps)
	{
		unsigned int cap = qaws_internal_grow(b->caps, (size_t)b->ns + 1, 16);
		qaws_surface_curve** q2 = cap ? (qaws_surface_curve**)qaws_internal_realloc(b->sc, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap)) : NULL;
		if (!q2) { qaws_surface_curve_destroy(sc); return QAWS_STATUS_ALLOCATION_FAILURE; }
		b->sc = q2;
		b->caps = cap;
	}
	b->sc[b->ns++] = sc;
	*out = sc;
	return QAWS_STATUS_OK;
}

/* a run moved by whole periods (a new surface curve) */
static qaws_status sh_bag_moved(sh_bag* b, qaws_surface const* s, qaws_surface_curve const* run, double du, double dv,
	qaws_surface_curve const** out)
{
	qaws_scalar t[6];
	qaws_curve* mv = NULL;
	qaws_surface_curve* sc = NULL;
	qaws_status st;
	if (du == 0 && dv == 0)
	{
		*out = run;
		return QAWS_STATUS_OK;
	}
	t[0] = 1; t[1] = 0; t[2] = (qaws_scalar)du; t[3] = 0; t[4] = 1; t[5] = (qaws_scalar)dv;
	if ((st = qaws_curve_transform_2d(&mv, qaws_surface_curve_get_uv(run), t)) != QAWS_STATUS_OK)
		return st;
	st = qaws_surface_curve_create_uv(&sc, s, mv);
	qaws_curve_destroy(mv);
	if (st != QAWS_STATUS_OK)
		return st;
	if ((size_t)b->ns + 1 > b->caps)
	{
		unsigned int cap = qaws_internal_grow(b->caps, (size_t)b->ns + 1, 16);
		qaws_surface_curve** q2 = cap ? (qaws_surface_curve**)qaws_internal_realloc(b->sc, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap)) : NULL;
		if (!q2) { qaws_surface_curve_destroy(sc); return QAWS_STATUS_ALLOCATION_FAILURE; }
		b->sc = q2;
		b->caps = cap;
	}
	b->sc[b->ns++] = sc;
	*out = sc;
	return QAWS_STATUS_OK;
}

/* the stretch of a trim piece from s = sa to sb (sa > sb: run backwards),
   moved by off (whole periods: another copy of it) */
static qaws_status sh_bag_trim(sh_bag* b, qaws_shell_atlas const* a, unsigned int f, unsigned int p, double sa, double sb,
	double const* off, qaws_surface_curve const** out)
{
	sh_trim const* t = &a->tr[f];
	double dt = t->t1[p] - t->t0[p];
	qaws_curve* k = NULL;
	qaws_surface_curve* sc = NULL;
	qaws_status st;
	if ((st = qaws_curve_extract(&k, t->cv[p], (qaws_scalar)(t->t0[p] + sa * dt), (qaws_scalar)(t->t0[p] + sb * dt))) != QAWS_STATUS_OK)
		return st;
	if (off && (off[0] != 0 || off[1] != 0))
	{
		qaws_scalar m[6];
		qaws_curve* mv = NULL;
		m[0] = 1; m[1] = 0; m[2] = (qaws_scalar)off[0]; m[3] = 0; m[4] = 1; m[5] = (qaws_scalar)off[1];
		st = qaws_curve_transform_2d(&mv, k, m);
		qaws_curve_destroy(k);
		if (st != QAWS_STATUS_OK)
			return st;
		k = mv;
	}
	st = qaws_surface_curve_create_uv(&sc, a->s[f], k);
	qaws_curve_destroy(k);
	if (st != QAWS_STATUS_OK)
		return st;
	if ((size_t)b->ns + 1 > b->caps)
	{
		unsigned int cap = qaws_internal_grow(b->caps, (size_t)b->ns + 1, 16);
		qaws_surface_curve** q2 = cap ? (qaws_surface_curve**)qaws_internal_realloc(b->sc, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap)) : NULL;
		if (!q2) { qaws_surface_curve_destroy(sc); return QAWS_STATUS_ALLOCATION_FAILURE; }
		b->sc = q2;
		b->caps = cap;
	}
	b->sc[b->ns++] = sc;
	*out = sc;
	return QAWS_STATUS_OK;
}

/* a trimmed face's loops as surface paths (all_curves sized for every piece) */
static qaws_status sh_trim_paths(sh_bag* b, qaws_shell_atlas const* a, unsigned int f, qaws_surface_path* paths,
	qaws_surface_curve const** all)
{
	sh_trim const* t = &a->tr[f];
	unsigned int l, p;
	qaws_status st = QAWS_STATUS_OK;
	for (l = 0; l < t->nl && st == QAWS_STATUS_OK; l++)
	{
		for (p = t->lfirst[l]; p < t->lfirst[l + 1] && st == QAWS_STATUS_OK; p++)
			st = sh_bag_trim(b, a, f, p, 0, 1, NULL, &all[p]);
		paths[l].curves = all + t->lfirst[l];
		paths[l].curve_count = t->lfirst[l + 1] - t->lfirst[l];
		paths[l].closed = 1;
	}
	return st;
}

static void sh_bag_free(sh_bag* b)
{
	unsigned int i;
	for (i = 0; i < b->ns; i++) qaws_surface_curve_destroy(b->sc[i]);
	for (i = 0; i < b->n; i++) qaws_curve_destroy(b->c[i]);
	qaws_internal_free(b->sc); qaws_internal_free(b->c);
	memset(b, 0, sizeof(*b));
}

static void sh_run_ends(qaws_surface_curve const* run, double* p0, double* p1)
{
	qaws_curve const* uv = qaws_surface_curve_get_uv(run);
	qaws_range rg = qaws_curve_get_parameter_range(uv);
	qaws_eval_result_2d e;
	qaws_curve_evaluate_2d(&e, uv, rg.min_value, QAWS_EVAL_FLAG_POSITION);
	p0[0] = e.position.x; p0[1] = e.position.y;
	qaws_curve_evaluate_2d(&e, uv, rg.max_value, QAWS_EVAL_FLAG_POSITION);
	p1[0] = e.position.x; p1[1] = e.position.y;
}

static qaws_status sh_region_paths(qaws_surface const* s, qaws_surface_region const* r, sh_bag* b, qaws_surface_path** out, unsigned int* n,
	qaws_surface_curve const*** curves);

/* the whole face as a region */
static qaws_status sh_full_face(qaws_shell_atlas const* a, unsigned int f, qaws_surface_region** out)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	sh_bag b;
	qaws_surface_curve const* cv[4];
	qaws_surface_path P;
	qaws_status st = QAWS_STATUS_OK;
	unsigned int nc = 0, k;
	memset(&b, 0, sizeof(b));
	if (SH_TRIMMED(a, f))
	{
		/* a trimmed face: its loops */
		qaws_surface_path* paths = (qaws_surface_path*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_path), (a->tr[f].nl + 1)));
		qaws_surface_curve const** all = (qaws_surface_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_curve const*), (a->tr[f].np + 1)));
		if (!paths || !all)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		if (st == QAWS_STATUS_OK)
			st = sh_trim_paths(&b, a, f, paths, all);
		if (st == QAWS_STATUS_OK)
			st = qaws_surface_clip(out, a->s[f], paths, NULL, a->tr[f].nl, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
		qaws_internal_free(paths); qaws_internal_free((void*)all);
		sh_bag_free(&b);
		return st;
	}
	if (c->pu > 0 && c->pv > 0)
	{
		/* a torus: below v0 + pv round u, and its constant */
		double p[2], q[2];
		p[0] = c->u0; p[1] = c->v0; q[0] = c->u0 + c->pu; q[1] = c->v0;
		st = sh_bag_line(&b, a->s[f], p, q, &cv[nc++]);
	}
	else if (c->pu > 0)
	{
		double p[2], q[2];
		p[0] = c->u0; p[1] = c->v0; q[0] = c->u0 + c->pu; q[1] = c->v0;
		st = sh_bag_line(&b, a->s[f], p, q, &cv[nc++]);
	}
	else if (c->pv > 0)
	{
		double p[2], q[2];
		p[0] = c->u1; p[1] = c->v0; q[0] = c->u1; q[1] = c->v0 + c->pv;
		st = sh_bag_line(&b, a->s[f], p, q, &cv[nc++]);
	}
	else
		for (k = 0; k < 4 && st == QAWS_STATUS_OK; k++)
		{
			double p[2], q[2];
			sh_place_uv(c, k, p);
			sh_place_uv(c, k + 1 < 4 ? k + 1 : 0, q);
			if (k == 3) { q[0] = c->u0; q[1] = c->v0; }
			st = sh_bag_line(&b, a->s[f], p, q, &cv[nc++]);
		}
	P.curves = cv; P.curve_count = nc; P.closed = 1;
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_clip(out, a->s[f], &P, NULL, 1, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	sh_bag_free(&b);
	return st;
}

/* one face's region from the runs on it: closed runs as they are, open
   runs (side to side) joined along the face's boundary, counter-clockwise
   from where one leaves to where the next comes in */
static qaws_status sh_face_region(qaws_shell_atlas const* a, unsigned int f, qaws_surface_curve const* const* runs, int const* open,
	unsigned int nr, qaws_surface_region** out)
{
	qaws_internal_sg_ctx const* c = &a->c[f];
	qaws_surface_path* paths = (qaws_surface_path*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_path), (nr + 1)));
	qaws_surface_curve const** all = (qaws_surface_curve const**)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_surface_curve const*), (8 + 2 * a->tr[f].np), (nr + 1)));
	int* used = (int*)qaws_internal_zalloc(nr + 1, sizeof(int));
	int* touched = (int*)qaws_internal_zalloc(a->tr[f].nl + 1, sizeof(int));
	unsigned int np = 0, na = 0, i;
	sh_bag b;
	qaws_status st = QAWS_STATUS_OK;
	memset(&b, 0, sizeof(b));
	if (!paths || !all || !used || !touched)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < nr && st == QAWS_STATUS_OK; i++)
		if (!open[i])
		{
			all[na] = runs[i];
			paths[np].curves = all + na; paths[np].curve_count = 1; paths[np].closed = 1;
			na++; np++;
			used[i] = 1;
		}
	for (i = 0; i < nr && st == QAWS_STATUS_OK; i++)
	{
		unsigned int cur = i, first = na, guard = 0;
		double shift[2] = { 0, 0 };
		if (used[i])
			continue;
		while (st == QAWS_STATUS_OK && guard++ <= nr)
		{
			double p0[2], p1[2], pe[2];
			int ce;
			double we, best = 1e300;
			unsigned int nxt = SH_NONE, k;
			qaws_surface_curve const* mv;
			used[cur] = 1;
			if ((st = sh_bag_moved(&b, a->s[f], runs[cur], shift[0], shift[1], &mv)) != QAWS_STATUS_OK)
				break;
			all[na++] = mv;
			sh_run_ends(mv, p0, p1);
			pe[0] = p1[0]; pe[1] = p1[1];
			sh_face_place(a, f, pe, &ce, &we);
			if (SH_TRIMMED(a, f)) touched[ce] = 1;
			/* the next entry along the circuit, counter-clockwise */
			for (k = 0; k < nr; k++)
			{
				double q0[2], q1[2], wk, len = SH_TRIMMED(a, f) ? (double)(a->tr[f].lfirst[ce + 1] - a->tr[f].lfirst[ce]) : ((c->pu > 0 || c->pv > 0) ? 1 : 4), d;
				int ck;
				if (!open[k] || (used[k] && k != i))
					continue;
				sh_run_ends(runs[k], q0, q1);
				sh_face_place(a, f, q0, &ck, &wk);
				if (ck != ce)
					continue;
				d = wk - we;
				if (d < 0) d += len;
				if (d < best) { best = d; nxt = k; }
			}
			if (nxt == SH_NONE)
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
			/* along the boundary from pe to the next run's start */
			{
				double q0[2], q1[2], qn[2];
				sh_run_ends(runs[nxt], q0, q1);
				if (SH_TRIMMED(a, f))
				{
					/* along the trim loop: the stretches of its pieces between */
					sh_trim const* t = &a->tr[f];
					unsigned int cnt = t->lfirst[ce + 1] - t->lfirst[ce];
					double wn, at = we, from[2], off[2], sq;
					unsigned int pq;
					int cn;
					sh_trim_place(t, q0, &cn, &wn);
					if (wn < we) wn += cnt;
					from[0] = pe[0]; from[1] = pe[1];
					/* (on a closed face: along the trim's copy at pe) */
					sh_trim_nearest(t, pe, SH_NONE, &pq, &sq, off);
					while (st == QAWS_STATUS_OK && at < wn - 1e-12)
					{
						double base = floor(at), end = base + 1 < wn ? base + 1 : wn, e[2], sa = at - base, sb = end - base;
						unsigned int p = t->lfirst[ce] + ((unsigned int)base) % cnt;
						/* (from where the walk is to the piece: a rounding apart) */
						sh_trim_eval(t, p, sa, e, NULL);
						/* (a loop wrapping round: its next piece in the next copy) */
						if (t->pu > 0) off[0] += t->pu * floor((from[0] - e[0] - off[0]) / t->pu + 0.5);
						if (t->pv > 0) off[1] += t->pv * floor((from[1] - e[1] - off[1]) / t->pv + 0.5);
						e[0] += off[0]; e[1] += off[1];
						if (hypot(e[0] - from[0], e[1] - from[1]) > SH_JOIN_GAP * t->diag)
							st = sh_bag_line(&b, a->s[f], from, e, &all[na++]);
						if (st == QAWS_STATUS_OK && sb - sa > 1e-12)
							st = sh_bag_trim(&b, a, f, p, sa, sb, off, &all[na++]);
						sh_trim_eval(t, p, sb, from, NULL);
						from[0] += off[0]; from[1] += off[1];
						at = end;
					}
					/* the next run moved onto the walk's copy (whole periods) */
					shift[0] = t->pu > 0 ? t->pu * floor((from[0] - q0[0]) / t->pu + 0.5) : 0;
					shift[1] = t->pv > 0 ? t->pv * floor((from[1] - q0[1]) / t->pv + 0.5) : 0;
					qn[0] = q0[0] + shift[0]; qn[1] = q0[1] + shift[1];
					if (st == QAWS_STATUS_OK && hypot(qn[0] - from[0], qn[1] - from[1]) > SH_JOIN_GAP * t->diag)
						st = sh_bag_line(&b, a->s[f], from, qn, &all[na++]);
				}
				else if (c->pu > 0 || c->pv > 0)
				{
					/* along a closed direction's side: the next start's copy past pe
					   that way */
					/* circuit 0 runs the closed direction growing, circuit 1 falling */
					int dir = ce == 0 ? 1 : -1;
					double P = c->pu > 0 ? c->pu : c->pv;
					unsigned int ax = c->pu > 0 ? 0 : 1;
					double target;
					if (dir > 0) target = q0[ax] + P * ceil((pe[ax] - q0[ax]) / P - 1e-12);
					else target = q0[ax] + P * floor((pe[ax] - q0[ax]) / P + 1e-12);
					qn[ax] = target;
					qn[1 - ax] = pe[1 - ax];
					if (hypot(qn[0] - pe[0], qn[1] - pe[1]) > 0)
						st = sh_bag_line(&b, a->s[f], pe, qn, &all[na++]);
					shift[0] = ax == 0 ? qn[0] - q0[0] : 0;
					shift[1] = ax == 1 ? qn[1] - q0[1] : 0;
				}
				else
				{
					double wn, at = we, from[2];
					int cn;
					sh_place(c, q0, &cn, &wn);
					if (wn < we) wn += 4;
					from[0] = pe[0]; from[1] = pe[1];
					/* the corners between */
					while (st == QAWS_STATUS_OK && floor(at) + 1 <= wn - 1e-12)
					{
						double cpt[2];
						at = floor(at) + 1;
						sh_place_uv(c, at >= 4 ? at - 4 : at, cpt);
						st = sh_bag_line(&b, a->s[f], from, cpt, &all[na++]);
						from[0] = cpt[0]; from[1] = cpt[1];
					}
					if (st == QAWS_STATUS_OK && hypot(q0[0] - from[0], q0[1] - from[1]) > 0)
						st = sh_bag_line(&b, a->s[f], from, q0, &all[na++]);
				}
			}
			if (nxt == i)
				break;
			cur = nxt;
		}
		if (st == QAWS_STATUS_OK)
		{
			paths[np].curves = all + first; paths[np].curve_count = na - first; paths[np].closed = 1;
			np++;
		}
	}
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_clip(out, a->s[f], paths, NULL, np, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
	if (st == QAWS_STATUS_OK && SH_TRIMMED(a, f) && a->tr[f].nl > 1)
	{
		/* a trimmed face's holes the runs did not touch: taken out where the
		   region holds them */
		sh_trim const* t = &a->tr[f];
		qaws_surface_path* tp = (qaws_surface_path*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_path), (t->nl + 1)));
		qaws_surface_curve const** tc = (qaws_surface_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_curve const*), (t->np + 1)));
		unsigned int l;
		if (!tp || !tc)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		if (st == QAWS_STATUS_OK)
			st = sh_trim_paths(&b, a, f, tp, tc);
		for (l = 0; l < t->nl && st == QAWS_STATUS_OK; l++)
		{
			double ar = 0;
			unsigned int p, k;
			int in = 0;
			qaws_vec2 q;
			if (touched[l])
				continue;
			for (p = t->lfirst[l]; p < t->lfirst[l + 1]; p++)
				for (k = 0; k < SH_TRIM_N; k++)
				{
					double const* x = t->poly + 2 * ((SH_TRIM_N + 1) * p + k);
					ar += 0.5 * (x[0] * x[3] - x[2] * x[1]);
				}
			if (!(ar < 0))
				continue;
			q.x = (qaws_scalar)t->poly[2 * ((SH_TRIM_N + 1) * t->lfirst[l] + SH_TRIM_N / 2)];
			q.y = (qaws_scalar)t->poly[2 * ((SH_TRIM_N + 1) * t->lfirst[l] + SH_TRIM_N / 2) + 1];
			qaws_surface_region_contains(&in, *out, q);
			if (in == 1)
			{
				qaws_surface_path* rp = NULL;
				qaws_surface_curve const** rc = NULL;
				unsigned int nrp = 0;
				qaws_surface_region* w = NULL;
				st = sh_region_paths(a->s[f], *out, &b, &rp, &nrp, &rc);
				if (st == QAWS_STATUS_OK)
					st = qaws_surface_clip(&w, a->s[f], rp, &tp[l], nrp, 1, QAWS_CLIP_DIFFERENCE, QAWS_FILL_NON_ZERO);
				if (st == QAWS_STATUS_OK)
				{
					qaws_surface_region_destroy(*out);
					*out = w;
				}
				qaws_internal_free(rp); qaws_internal_free((void*)rc);
			}
		}
		qaws_internal_free(tp); qaws_internal_free((void*)tc);
	}
	sh_bag_free(&b);
	qaws_internal_free(paths); qaws_internal_free(all); qaws_internal_free(used); qaws_internal_free(touched);
	return st;
}

qaws_status qaws_shell_region_create_whole(qaws_shell_region** out_region, qaws_shell_atlas const* a)
{
	qaws_shell_region* r;
	unsigned int f;
	qaws_status st = QAWS_STATUS_OK;
	if (!a || !out_region)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	r = (qaws_shell_region*)qaws_internal_zalloc(1, sizeof(*r));
	if (!r)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	r->a = a;
	r->f = (qaws_surface_region**)qaws_internal_zalloc(a->nf + 1, sizeof(qaws_surface_region*));
	if (!r->f)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
		st = sh_full_face(a, f, &r->f[f]);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_region_destroy(r);
		return st;
	}
	*out_region = r;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_region_create(qaws_shell_region** out_region, qaws_shell_atlas const* a, qaws_shell_curve const* const* loops,
	unsigned int nl)
{
	qaws_shell_region* r;
	unsigned int f, i, j, *state;
	qaws_status st = QAWS_STATUS_OK;
	if (!a || !out_region || (!loops && nl))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	r = (qaws_shell_region*)qaws_internal_zalloc(1, sizeof(*r));
	state = (unsigned int*)qaws_internal_zalloc(a->nf + 1, sizeof(unsigned int));   /* 0 unknown, 1 runs, 2 inside, 3 outside */
	if (!r || !state)
	{
		qaws_internal_free(r); qaws_internal_free(state);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	r->a = a;
	r->f = (qaws_surface_region**)qaws_internal_zalloc(a->nf + 1, sizeof(qaws_surface_region*));
	if (!r->f)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	/* the loops as chains: consecutive runs on one face, joined where one
	   ends inside the face (a ray from a centre, say) into one curve */
	{
		unsigned int nch = 0, capch = 0;
		unsigned int* chf = NULL;
		qaws_surface_curve const** chc = NULL;
		int* cho = NULL;
		sh_bag keep;
		memset(&keep, 0, sizeof(keep));
		for (i = 0; i < nl && st == QAWS_STATUS_OK; i++)
		{
			qaws_shell_curve const* L = loops[i];
			unsigned int s0 = 0, done = 0;
			int whole = 1;
			if (!L || !L->n)
				continue;
			for (j = 0; j < L->n; j++)
				if (L->face[j] != L->face[(j + L->n - 1) % L->n]) { s0 = j; whole = 0; break; }
			while (done < L->n && st == QAWS_STATUS_OK)
			{
				unsigned int first = (s0 + done) % L->n, cnt = 1, ff = L->face[first];
				qaws_surface_curve const* run = L->c[first];
				while (done + cnt < L->n && L->face[(first + cnt) % L->n] == ff) cnt++;
				if (cnt > 1)
				{
					/* one composite (u, v) curve, each piece moved onto the last's end */
					qaws_curve** seg = (qaws_curve**)qaws_internal_zalloc(cnt, sizeof(qaws_curve*));
					qaws_composite_desc cd;
					qaws_curve* comp = NULL;
					qaws_surface_curve* sc = NULL;
					double endp[2] = { 0, 0 };
					unsigned int q;
					if (!seg) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
					for (q = 0; q < cnt && st == QAWS_STATUS_OK; q++)
					{
						qaws_curve const* uv = qaws_surface_curve_get_uv(L->c[(first + q) % L->n]);
						double p0[2], p1[2];
						qaws_scalar t[6];
						sh_run_ends(L->c[(first + q) % L->n], p0, p1);
						t[0] = 1; t[1] = 0; t[2] = (qaws_scalar)(q ? endp[0] - p0[0] : 0);
						t[3] = 0; t[4] = 1; t[5] = (qaws_scalar)(q ? endp[1] - p0[1] : 0);
						st = qaws_curve_transform_2d(&seg[q], uv, t);
						endp[0] = p1[0] + (q ? endp[0] - p0[0] : 0);
						endp[1] = p1[1] + (q ? endp[1] - p0[1] : 0);
					}
					if (st == QAWS_STATUS_OK)
					{
						memset(&cd, 0, sizeof(cd));
						cd.dimension = QAWS_DIMENSION_2D; cd.segments = seg; cd.segment_count = cnt;
						st = qaws_curve_create_composite(&comp, &cd);
					}
					else
						for (q = 0; q < cnt; q++) qaws_curve_destroy(seg[q]);
					qaws_internal_free(seg);
					if (st == QAWS_STATUS_OK)
						st = qaws_surface_curve_create_uv(&sc, a->s[ff], comp);
					qaws_curve_destroy(comp);
					if (st == QAWS_STATUS_OK)
					{
						if ((size_t)keep.ns + 1 > keep.caps)
						{
							unsigned int cap = qaws_internal_grow(keep.caps, (size_t)keep.ns + 1, 16);
							qaws_surface_curve** q2 = cap ? (qaws_surface_curve**)qaws_internal_realloc(keep.sc, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap)) : NULL;
							if (!q2) { qaws_surface_curve_destroy(sc); st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
							keep.sc = q2;
							keep.caps = cap;
						}
						keep.sc[keep.ns++] = sc;
						run = sc;
					}
				}
				if (st != QAWS_STATUS_OK)
					break;
				if ((size_t)nch + 1 > capch)
				{
					unsigned int cap = qaws_internal_grow(capch, (size_t)nch + 1, 16);
					unsigned int* nf2 = cap ? (unsigned int*)qaws_internal_realloc(chf, qaws_internal_mul2(sizeof(unsigned int), cap)) : NULL;
					qaws_surface_curve const** nc2;
					int* no2;
					if (!nf2) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
					chf = nf2;
					nc2 = (qaws_surface_curve const**)qaws_internal_realloc((void*)chc, qaws_internal_mul2(sizeof(qaws_surface_curve const*), cap));
					if (!nc2) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
					chc = nc2;
					no2 = (int*)qaws_internal_realloc(cho, qaws_internal_mul2(sizeof(int), cap));
					if (!no2) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
					cho = no2;
					capch = cap;
				}
				chf[nch] = ff; chc[nch] = run; cho[nch] = !whole;
				nch++;
				done += cnt;
			}
		}
		/* the faces with chains */
		for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
		{
			qaws_surface_curve const** runs;
			int* open;
			unsigned int nr = 0, q;
			for (q = 0; q < nch; q++) if (chf[q] == f) nr++;
			if (!nr)
				continue;
			runs = (qaws_surface_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_curve const*), nr));
			open = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), nr));
			if (!runs || !open)
			{
				qaws_internal_free(runs); qaws_internal_free(open);
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			nr = 0;
			for (q = 0; q < nch; q++)
				if (chf[q] == f) { runs[nr] = chc[q]; open[nr] = cho[q]; nr++; }
			st = sh_face_region(a, f, runs, open, nr, &r->f[f]);
			state[f] = 1;
			qaws_internal_free(runs); qaws_internal_free(open);
		}
		qaws_internal_free(chf); qaws_internal_free((void*)chc); qaws_internal_free(cho);
		sh_bag_free(&keep);
	}
	/* the faces without: inside or outside as a neighbour's side is */
	{
		int changed = 1;
		while (changed && st == QAWS_STATUS_OK)
		{
			changed = 0;
			for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
			{
				int s2;
				if (state[f])
					continue;
				for (s2 = 0; s2 < (int)SH_NS(a, f) && !state[f]; s2++)
				{
					unsigned int g = SH_NB(a, f, s2);
					int sg2;
					if (g == SH_NONE || !state[g])
						continue;
					sg2 = SH_NBSIDE(a, f, s2);
					if (state[g] == 2 || state[g] == 3)
						state[f] = state[g];
					else
					{
						/* the neighbour's region just inside the side, at five
						   places along it (no run crosses the side, so they
						   agree but where the region only touches it) */
						unsigned int pl, ins = 0;
						qaws_internal_sg_ctx const* cg = &a->c[g];
						/* (far enough in that float membership is past the side's tolerance) */
						double const in_by = QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-6;
						for (pl = 0; pl < 5; pl++)
						{
							double uv[2], duv[2];
							int in = 0;
							qaws_vec2 q;
							sh_side_uv(a, g, sg2, 0.1 + 0.2 * pl, uv, duv);
							if (sg2 >= 4)
							{
								/* left of the trim piece's way round */
								double l = hypot(duv[0], duv[1]);
								if (l > 0) { uv[0] -= in_by * a->tr[g].diag * duv[1] / l; uv[1] += in_by * a->tr[g].diag * duv[0] / l; }
							}
							if (sg2 == 0) uv[1] += in_by * (cg->v1 - cg->v0);
							if (sg2 == 1) uv[0] -= in_by * (cg->u1 - cg->u0);
							if (sg2 == 2) uv[1] -= in_by * (cg->v1 - cg->v0);
							if (sg2 == 3) uv[0] += in_by * (cg->u1 - cg->u0);
							if (cg->pu > 0) uv[0] -= cg->pu * floor((uv[0] - cg->u0) / cg->pu);
							if (cg->pv > 0) uv[1] -= cg->pv * floor((uv[1] - cg->v0) / cg->pv);
							q.x = (qaws_scalar)uv[0]; q.y = (qaws_scalar)uv[1];
							qaws_surface_region_contains(&in, r->f[g], q);
							if (in == 1) ins++;
						}
						state[f] = ins >= 3 ? 2 : 3;
					}
					if (state[f] == 2)
						st = sh_full_face(a, f, &r->f[f]);
					changed = 1;
				}
			}
		}
	}
	qaws_internal_free(state);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_region_destroy(r);
		return st;
	}
	*out_region = r;
	return QAWS_STATUS_OK;
}

void qaws_shell_region_destroy(qaws_shell_region* r)
{
	unsigned int f;
	if (!r)
		return;
	if (r->f)
		for (f = 0; f < r->a->nf; f++) qaws_surface_region_destroy(r->f[f]);
	qaws_internal_free(r->f);
	qaws_internal_free(r);
}

qaws_surface_region const* qaws_shell_region_get_face(qaws_shell_region const* r, unsigned int face)
{
	return r && face < r->a->nf ? r->f[face] : NULL;
}

qaws_status qaws_shell_region_get_area(qaws_scalar* out_area, qaws_shell_region const* r)
{
	unsigned int f;
	double A = 0;
	if (!r || !out_area)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (f = 0; f < r->a->nf; f++)
		if (r->f[f])
		{
			qaws_scalar x = 0;
			qaws_status st = qaws_surface_region_get_area(&x, r->f[f]);
			if (st != QAWS_STATUS_OK)
				return st;
			A += (double)x;
		}
	*out_area = (qaws_scalar)A;
	return QAWS_STATUS_OK;
}
/* a (u, v) point on one of the face's shared sides */
static int sh_on_shared(qaws_shell_atlas const* a, unsigned int f, double const* uv)
{
	int side;
	double s;
	for (side = 0; side < (int)SH_NS(a, f); side++)
		if (SH_NB(a, f, side) != SH_NONE && sh_side_near(a, f, side, uv, &s) <= 10 * SH_ON_SIDE)
			return 1;
	return 0;
}

/* the surface length of a (u, v) curve over [t0, t1], by Gauss on 8
   stretches, the points held in the domain (a curve along a side may stray
   past it by a rounding) */
static double sh_uv_length(qaws_shell_atlas const* a, unsigned int f, qaws_curve const* cv, double t0, double t1)
{
	static double const x8[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
	static double const w8[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
	qaws_internal_sg_ctx const* c = &a->c[f];
	double L = 0, h = (t1 - t0) / 8.0;
	unsigned int k, q, sg;
	for (k = 0; k < 8; k++)
		for (q = 0; q < 4; q++)
			for (sg = 0; sg < 2; sg++)
			{
				qaws_eval_result_2d e;
				double t = t0 + h * (k + 0.5 + (sg ? 0.5 : -0.5) * x8[q]), g[3], u, v, du, dv;
				qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
				u = e.position.x; v = e.position.y; du = e.d1.x; dv = e.d1.y;
				if (c->pu <= 0) { if (u < c->u0) u = c->u0; if (u > c->u1) u = c->u1; }
				if (c->pv <= 0) { if (v < c->v0) v = c->v0; if (v > c->v1) v = c->v1; }
				if (qaws_internal_sg_first_form(g, u, v, c) == QAWS_STATUS_OK)
					L += 0.5 * h * w8[q] * sqrt(g[0] * du * du + 2 * g[1] * du * dv + g[2] * dv * dv);
			}
	return L;
}

/* the stretches of a face's loop along shared sides (inside the region on
   both faces, not its boundary): their surface length. A curve all along
   shared sides counts whole (a stretch along two pieces of a split side
   comes back from the clip as one curve); of a polyline, its segments
   along them (the clip may join a seam's cut, already left out of the
   perimeter, to a shared stretch) */
static double sh_shared_length(qaws_shell_atlas const* a, unsigned int f, qaws_curve const* cv)
{
	qaws_range rg = qaws_curve_get_parameter_range(cv);
	unsigned int k;
	if (qaws_curve_get_degree(cv) == 1)
	{
		qaws_scalar probe[2], *cp;
		unsigned int n = 0;
		double L = 0;
		qaws_curve_get_control_points(probe, &n, cv, 0);
		if (n >= 2 && (cp = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 2, (n + 1)))) != NULL)
		{
			qaws_curve_get_control_points(cp, &n, cv, n);
			for (k = 0; k + 1 < n; k++)
			{
				double m[2], p0[2], p1[2];
				p0[0] = cp[2 * k]; p0[1] = cp[2 * k + 1]; p1[0] = cp[2 * k + 2]; p1[1] = cp[2 * k + 3];
				m[0] = 0.5 * (p0[0] + p1[0]); m[1] = 0.5 * (p0[1] + p1[1]);
				if (sh_on_shared(a, f, p0) && sh_on_shared(a, f, m) && sh_on_shared(a, f, p1))
				{
					/* its length by Gauss along the segment */
					static double const x8[4] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
					static double const w8[4] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
					qaws_internal_sg_ctx const* c = &a->c[f];
					unsigned int q, sg;
					double d[2];
					d[0] = p1[0] - p0[0]; d[1] = p1[1] - p0[1];
					for (q = 0; q < 4; q++)
						for (sg = 0; sg < 2; sg++)
						{
							double t = 0.5 + (sg ? 0.5 : -0.5) * x8[q], g[3], u = p0[0] + t * d[0], v = p0[1] + t * d[1];
							if (c->pu <= 0) { if (u < c->u0) u = c->u0; if (u > c->u1) u = c->u1; }
							if (c->pv <= 0) { if (v < c->v0) v = c->v0; if (v > c->v1) v = c->v1; }
							if (qaws_internal_sg_first_form(g, u, v, c) == QAWS_STATUS_OK)
								L += 0.5 * w8[q] * sqrt(g[0] * d[0] * d[0] + 2 * g[1] * d[0] * d[1] + g[2] * d[1] * d[1]);
						}
				}
			}
			qaws_internal_free(cp);
			return L;
		}
	}
	for (k = 0; k <= 8; k++)
	{
		qaws_eval_result_2d e;
		double uv[2];
		qaws_curve_evaluate_2d(&e, cv, (qaws_scalar)(rg.min_value + (rg.max_value - rg.min_value) * k / 8.0), QAWS_EVAL_FLAG_POSITION);
		uv[0] = e.position.x; uv[1] = e.position.y;
		if (!sh_on_shared(a, f, uv))
			return 0;
	}
	return sh_uv_length(a, f, cv, rg.min_value, rg.max_value);
}

qaws_status qaws_shell_region_get_perimeter(qaws_scalar* out_length, qaws_shell_region const* r)
{
	unsigned int f, i, j;
	double L = 0;
	if (!r || !out_length)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (f = 0; f < r->a->nf; f++)
		if (r->f[f])
		{
			qaws_scalar x = 0;
			qaws_status st = qaws_surface_region_get_perimeter(&x, r->f[f]);
			if (st != QAWS_STATUS_OK)
				return st;
			L += (double)x;
			for (i = 0; i < qaws_surface_region_get_path_count(r->f[f]); i++)
			{
				qaws_path_2d p;
				qaws_surface_region_get_path(&p, r->f[f], i);
				for (j = 0; j < p.curve_count; j++)
					L -= sh_shared_length(r->a, f, p.curves[j]);
			}
		}
	*out_length = (qaws_scalar)L;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_region_contains(int* out_inside, qaws_shell_region const* r, qaws_shell_point p)
{
	if (!r || !out_inside || p.face >= r->a->nf)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_inside = 0;
	if (!r->f[p.face])
		return QAWS_STATUS_OK;
	return qaws_surface_region_contains(out_inside, r->f[p.face], p.uv);
}

/* a face region's loops as surface paths (their curves wrapped) */
static qaws_status sh_region_paths(qaws_surface const* s, qaws_surface_region const* r, sh_bag* b, qaws_surface_path** out, unsigned int* n,
	qaws_surface_curve const*** curves)
{
	unsigned int np = qaws_surface_region_get_path_count(r), i, j, total = 0, at = 0;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < np; i++)
	{
		qaws_path_2d p;
		qaws_surface_region_get_path(&p, r, i);
		total += p.curve_count;
	}
	*out = (qaws_surface_path*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_path), (np + 1)));
	*curves = (qaws_surface_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_curve const*), (total + 1)));
	*n = np;
	if (!*out || !*curves)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
	{
		qaws_path_2d p;
		qaws_surface_region_get_path(&p, r, i);
		(*out)[i].curves = *curves + at; (*out)[i].curve_count = p.curve_count; (*out)[i].closed = 1;
		for (j = 0; j < p.curve_count && st == QAWS_STATUS_OK; j++)
		{
			qaws_surface_curve* sc = NULL;
			st = qaws_surface_curve_create_uv(&sc, s, p.curves[j]);
			if (st == QAWS_STATUS_OK)
			{
				if ((size_t)b->ns + 1 > b->caps)
				{
					unsigned int cap = qaws_internal_grow(b->caps, (size_t)b->ns + 1, 16);
					qaws_surface_curve** q2 = cap ? (qaws_surface_curve**)qaws_internal_realloc(b->sc, qaws_internal_mul2(sizeof(qaws_surface_curve*), cap)) : NULL;
					if (!q2) { qaws_surface_curve_destroy(sc); return QAWS_STATUS_ALLOCATION_FAILURE; }
					b->sc = q2;
					b->caps = cap;
				}
				b->sc[b->ns++] = sc;
				(*curves)[at++] = sc;
			}
		}
	}
	return st;
}

/* a face's Boolean within its bounds (a union no smaller than either part,
   an intersection no larger, a difference no larger than the first, an
   exclusive-or no larger than both): when the clip breaks one (boundaries
   running together along a side, in float), the face's Boolean again with
   exact topology */
static int sh_bool_bounded(qaws_clip_type type, double ar, double ap, double aq)
{
	double big = ap > aq ? ap : aq, slack = SH_AREA_SLACK * (ap + aq) + 1e-300;
	switch (type)
	{
	case QAWS_CLIP_UNION: return ar >= big - slack && ar <= ap + aq + slack;
	case QAWS_CLIP_INTERSECTION: return ar <= (ap < aq ? ap : aq) + slack;
	case QAWS_CLIP_DIFFERENCE: return ar <= ap + slack && ar >= ap - aq - slack;
	case QAWS_CLIP_XOR: return ar <= ap + aq + slack && ar >= fabs(ap - aq) - slack;
	default: return 1;
	}
}

qaws_status qaws_shell_atlas_set_exact_boolean(qaws_shell_atlas* atlas, qaws_region_boolean_fn boolean, void* boolean_user)
{
	if (!atlas)
		return QAWS_STATUS_INVALID_ARGUMENT;
	atlas->exact_boolean = boolean;
	atlas->exact_user = boolean_user;
	return QAWS_STATUS_OK;
}

static qaws_status sh_bool_check(qaws_shell_atlas const* a, qaws_surface const* s, qaws_clip_type type, qaws_surface_region const* p,
	qaws_surface_region const* q, qaws_surface_path const* pa, unsigned int na, qaws_surface_path const* pb, unsigned int nb,
	qaws_surface_region** r)
{
	qaws_scalar ar = 0, ap = 0, aq = 0, aw = 0;
	qaws_surface_region* w = NULL;
	if (!a->exact_boolean || qaws_surface_region_get_area(&ar, *r) != QAWS_STATUS_OK || qaws_surface_region_get_area(&ap, p) != QAWS_STATUS_OK ||
		qaws_surface_region_get_area(&aq, q) != QAWS_STATUS_OK)
		return QAWS_STATUS_OK;
	if (sh_bool_bounded(type, (double)ar, (double)ap, (double)aq))
		return QAWS_STATUS_OK;
	if (qaws_surface_clip_exact(&w, s, pa, pb, na, nb, NULL, type, QAWS_FILL_NON_ZERO, a->exact_boolean, a->exact_user) == QAWS_STATUS_OK && w &&
		qaws_surface_region_get_area(&aw, w) == QAWS_STATUS_OK && sh_bool_bounded(type, (double)aw, (double)ap, (double)aq))
	{
		qaws_surface_region_destroy(*r);
		*r = w;
	}
	else
		qaws_surface_region_destroy(w);
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_region_clip(qaws_shell_region** out_region, qaws_shell_region const* x, qaws_shell_region const* y,
	qaws_clip_type type, qaws_progress const* progress)
{
	qaws_shell_region* r;
	unsigned int f;
	qaws_status st = QAWS_STATUS_OK;
	static char const* const names[1] = { "faces" };
	qaws_pg pg;
	if (!x || !y || !out_region || x->a != y->a)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	r = (qaws_shell_region*)qaws_internal_zalloc(1, sizeof(*r));
	if (!r)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	r->a = x->a;
	r->f = (qaws_surface_region**)qaws_internal_zalloc(x->a->nf + 1, sizeof(qaws_surface_region*));
	if (!r->f)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	qaws_pg_init(&pg, progress, names, 1);
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 0, x->a->nf))
		st = QAWS_STATUS_CANCELLED;
	for (f = 0; f < x->a->nf && st == QAWS_STATUS_OK; f++)
	{
		qaws_surface_region const *p = x->f[f], *q = y->f[f];
		sh_bag b;
		if (qaws_pg_chunk(&pg, f))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		qaws_surface_path *pa = NULL, *pb = NULL;
		qaws_surface_curve const **ca = NULL, **cb = NULL;
		unsigned int na = 0, nb = 0;
		if (!p && !q)
			continue;
		if ((!p || !q) && type == QAWS_CLIP_INTERSECTION)
			continue;
		if (!p && type == QAWS_CLIP_DIFFERENCE)
			continue;
		memset(&b, 0, sizeof(b));
		if (p) st = sh_region_paths(x->a->s[f], p, &b, &pa, &na, &ca);
		if (st == QAWS_STATUS_OK && q && !(type == QAWS_CLIP_DIFFERENCE && !q)) st = sh_region_paths(x->a->s[f], q, &b, &pb, &nb, &cb);
		if (st == QAWS_STATUS_OK)
		{
			if (!p)
				st = qaws_surface_clip(&r->f[f], x->a->s[f], pb, NULL, nb, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
			else if (!q)
				st = qaws_surface_clip(&r->f[f], x->a->s[f], pa, NULL, na, 0, QAWS_CLIP_NONE, QAWS_FILL_NON_ZERO);
			else
				st = qaws_surface_clip(&r->f[f], x->a->s[f], pa, pb, na, nb, type, QAWS_FILL_NON_ZERO);
			if (st == QAWS_STATUS_OK && p && q && r->f[f])
				st = sh_bool_check(x->a, x->a->s[f], type, p, q, pa, na, pb, nb, &r->f[f]);
		}
		/* nothing left on the face: none of it */
		if (st == QAWS_STATUS_OK && r->f[f] && qaws_surface_region_get_path_count(r->f[f]) == 0)
		{
			qaws_surface_region_destroy(r->f[f]);
			r->f[f] = NULL;
		}
		qaws_internal_free(pa); qaws_internal_free(pb); qaws_internal_free(ca); qaws_internal_free(cb);
		sh_bag_free(&b);
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_region_destroy(r);
		return st;
	}
	qaws_pg_end(&pg);
	*out_region = r;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Geodesic disks round vertices                                           */
/* ------------------------------------------------------------------------ */

/* the circle's arc for angles in [ta, tb] (no vertex inside), its runs
   appended: split where it changes face (bisection on the angle), each
   run fitted through the rays; m0 samples per turn find the changes */
static qaws_status sh_arc_runs_at(sh_circ const* k, double ta, double tb, double tol, unsigned int m0, qaws_shell_curve* sc)
{
	unsigned int m = (unsigned int)ceil(m0 * (tb - ta) / (2 * SH_PI)), j, fcur, fj;
	double s0, p0[2], pj[2];
	qaws_status st;
	if (m < 8) m = 8;
	if ((st = sh_circ_at(k, ta, &fcur, p0)) != QAWS_STATUS_OK)
		return st;
	s0 = ta;
	for (j = 1; j <= m && st == QAWS_STATUS_OK; j++)
	{
		double tj = ta + (tb - ta) * j / m, tprev = ta + (tb - ta) * (j - 1) / m;
		if ((st = sh_circ_at(k, tj, &fj, pj)) != QAWS_STATUS_OK)
			break;
		if (fj != fcur)
		{
			/* the run on fcur up to its side, then the next from its side */
			double t1, e1[2], t0, e0[2];
			qaws_curve* cv = NULL;
			qaws_surface_curve* c = NULL;
			if ((st = sh_circ_edge(k, fcur, tprev, tj, &t1, e1)) != QAWS_STATUS_OK)
				break;
			if ((st = sh_fit_run(k, fcur, s0, t1, p0, e1, tol, &cv)) == QAWS_STATUS_OK &&
				(st = qaws_surface_curve_create_uv(&c, k->a->s[fcur], cv)) == QAWS_STATUS_OK)
				st = sh_curve_push(sc, fcur, c, cv);
			else
				qaws_curve_destroy(cv);
			if (st != QAWS_STATUS_OK)
				break;
			if ((st = sh_circ_edge(k, fj, tj, tprev, &t0, e0)) != QAWS_STATUS_OK)
				break;
			s0 = t0; p0[0] = e0[0]; p0[1] = e0[1]; fcur = fj;
		}
		if (j == m && st == QAWS_STATUS_OK)
		{
			/* the last run, to tb */
			qaws_curve* cv = NULL;
			qaws_surface_curve* c = NULL;
			if ((st = sh_fit_run(k, fcur, s0, tb, p0, pj, tol, &cv)) == QAWS_STATUS_OK &&
				(st = qaws_surface_curve_create_uv(&c, k->a->s[fcur], cv)) == QAWS_STATUS_OK)
				st = sh_curve_push(sc, fcur, c, cv);
			else
				qaws_curve_destroy(cv);
		}
	}
	return st;
}

/* the arc's runs, sampled finer when a fit meets another face between the
   samples (a brief visit there: by a vertex, rays folding over a curved
   edge); the runs of a failed try dropped */
static qaws_status sh_arc_runs(sh_circ const* k, double ta, double tb, double tol, qaws_shell_curve* sc)
{
	unsigned int m0 = 96, n0 = sc->n;
	qaws_status st = QAWS_STATUS_NUMERICAL_FAILURE;
	while (m0 <= 96 * 64)
	{
		if ((st = sh_arc_runs_at(k, ta, tb, tol, m0, sc)) != QAWS_STATUS_NUMERICAL_FAILURE)
			break;
		while (sc->n > n0)
		{
			sc->n--;
			qaws_surface_curve_destroy(sc->c[sc->n]);
			qaws_curve_destroy(sc->keep[sc->n]);
		}
		m0 *= 4;
	}
	return st;
}

/* the ray at angle th from the centre over the radius, its runs appended,
   forwards or backwards */
/* the hair from a pole (its (u, v) cc) to the shot's start e, straight down the meridian: a run (backwards from e), when
   longer than a rounding */
static qaws_status sh_hair_run(sh_circ const* k, double const* cc, double const* e, int backwards, qaws_shell_curve* sc)
{
	qaws_internal_sg_ctx const* c = &k->a->c[k->c.face];
	qaws_vec2 pts[2];
	qaws_bezier_desc bd;
	qaws_curve* cv = NULL;
	qaws_surface_curve* sfc = NULL;
	qaws_status st;
	if (!(fabs(e[1] - cc[1]) > SH_TINY_RUN * (c->v1 - c->v0)))
		return QAWS_STATUS_OK;
	pts[backwards ? 1 : 0].x = (qaws_scalar)e[0], pts[backwards ? 1 : 0].y = (qaws_scalar)cc[1];
	pts[backwards ? 0 : 1].x = (qaws_scalar)e[0], pts[backwards ? 0 : 1].y = (qaws_scalar)e[1];
	memset(&bd, 0, sizeof bd);
	bd.dimension = QAWS_DIMENSION_2D, bd.degree = 1, bd.control_points = pts, bd.control_point_count = 2;
	if ((st = qaws_curve_create_bezier(&cv, &bd)) != QAWS_STATUS_OK)
		return st;
	if ((st = qaws_surface_curve_create_uv(&sfc, k->a->s[k->c.face], cv)) != QAWS_STATUS_OK)
	{
		qaws_curve_destroy(cv);
		return st;
	}
	return sh_curve_push(sc, k->c.face, sfc, cv);
}

static qaws_status sh_ray_runs(sh_circ const* k, double th, double tol, int backwards, qaws_shell_curve* sc)
{
	double end[2], vel[2], cc[2];
	qaws_vec2 d;
	qaws_shell_curve* ray = NULL;
	unsigned int i;
	qaws_status st;
	qaws_shell_point start = k->c;
	int pole;
	cc[0] = k->c.uv.x; cc[1] = k->c.uv.y;
	if ((st = qaws_internal_sg_shoot(end, vel, cc, th, 0, &k->a->c[k->c.face])) != QAWS_STATUS_OK)
		return st;
	/* (from a pole the ray starts a hair down its meridian, where the shot starts; the hair a run of its own) */
	pole = qaws_internal_sg_pole(cc, &k->a->c[k->c.face]);
	if (pole)
		start.uv.x = (qaws_scalar)end[0], start.uv.y = (qaws_scalar)end[1];
	d.x = (qaws_scalar)vel[0]; d.y = (qaws_scalar)vel[1];
	if ((st = qaws_shell_curve_create_geodesic_ray(&ray, k->a, start, d, (qaws_scalar)k->r, (qaws_scalar)tol)) != QAWS_STATUS_OK)
		return st;
	if (pole && !backwards)
		st = sh_hair_run(k, cc, end, 0, sc);
	for (i = 0; i < ray->n && st == QAWS_STATUS_OK; i++)
	{
		unsigned int q = backwards ? ray->n - 1 - i : i;
		qaws_curve* cv = NULL;
		qaws_surface_curve* c = NULL;
		if (backwards)
			st = qaws_curve_reverse(&cv, qaws_surface_curve_get_uv(ray->c[q]));
		else
		{
			qaws_range rg = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(ray->c[q]));
			st = qaws_curve_extract(&cv, qaws_surface_curve_get_uv(ray->c[q]), rg.min_value, rg.max_value);
		}
		if (st == QAWS_STATUS_OK)
			st = qaws_surface_curve_create_uv(&c, k->a->s[ray->face[q]], cv);
		if (st == QAWS_STATUS_OK)
			st = sh_curve_push(sc, ray->face[q], c, cv);
		else
			qaws_curve_destroy(cv);
	}
	if (pole && backwards && st == QAWS_STATUS_OK)
		st = sh_hair_run(k, cc, end, 1, sc);
	qaws_shell_curve_destroy(ray);
	return st;
}

/* the circle's end in space at angle th (a vertex hit: none) */
static int sh_circ_point3(sh_circ const* k, double th, double* x)
{
	unsigned int f;
	double uv[2];
	qaws_surface_eval_result e;
	if (sh_circ_at(k, th, &f, uv) != QAWS_STATUS_OK)
		return 0;
	if (qaws_internal_sg_eval(&e, uv[0], uv[1], QAWS_SURFACE_EVAL_POSITION, &k->a->c[f]) != QAWS_STATUS_OK)
		return 0;
	x[0] = e.position.x; x[1] = e.position.y; x[2] = e.position.z;
	return 1;
}

static double sh_d3(double const* a, double const* b)
{
	return sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]));
}

/* the directions of the vertices inside the circle: where its end point
   jumps (rays either side of a vertex part), by bisection on the angle */
static unsigned int sh_vertex_dirs(sh_circ const* k, double* out, unsigned int cap)
{
	unsigned int n = 256, i, nv = 0;
	double* x = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, (n + 1)));
	int* ok = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (n + 1)));
	double* ch = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (n + 1)));
	if (!x || !ok || !ch)
	{
		qaws_internal_free(x); qaws_internal_free(ok); qaws_internal_free(ch);
		return 0;
	}
	for (i = 0; i < n; i++)
		ok[i] = sh_circ_point3(k, 2 * SH_PI * i / n, x + 3 * i);
	for (i = 0; i < n; i++)
		ch[i] = ok[i] && ok[(i + 1) % n] ? sh_d3(x + 3 * i, x + 3 * ((i + 1) % n)) : 1e300;
	for (i = 0; i < n && nv < cap; i++)
	{
		double cp = ch[(i + n - 1) % n], cn = ch[(i + 1) % n], lo = 2 * SH_PI * i / n, hi = 2 * SH_PI * (i + 1) / n, xl[3], xh[3];
		unsigned int it;
		/* a jump: a chord far longer than its neighbours' (or a ray on the vertex) */
		if (!(ch[i] >= 1e300 || (ch[i] > 4 * cp && ch[i] > 4 * cn)))
			continue;
		if (!sh_circ_point3(k, lo, xl) || !sh_circ_point3(k, hi, xh))
		{
			out[nv++] = ok[i] ? hi : lo;
			continue;
		}
		for (it = 0; it < 60; it++)
		{
			double mid = 0.5 * (lo + hi), xm[3];
			if (!sh_circ_point3(k, mid, xm))
			{
				lo = hi = mid;
				break;
			}
			if (sh_d3(xl, xm) > sh_d3(xm, xh)) { hi = mid; xh[0] = xm[0]; xh[1] = xm[1]; xh[2] = xm[2]; }
			else { lo = mid; xl[0] = xm[0]; xl[1] = xm[1]; xl[2] = xm[2]; }
		}
		out[nv++] = 0.5 * (lo + hi);
	}
	qaws_internal_free(x); qaws_internal_free(ok); qaws_internal_free(ch);
	return nv;
}

/* a sector of the geodesic circle about k's centre: the ray at sa out, the
   arc to sb, the ray at sb back; its region */
static qaws_status sh_sector(sh_circ const* k, double sa, double sb, double tol, qaws_shell_region** out)
{
	qaws_shell_curve* sc = sh_curve_new(k->a);
	qaws_status st;
	*out = NULL;
	if (!sc)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	st = sh_ray_runs(k, sa, tol, 0, sc);
	if (st == QAWS_STATUS_OK) st = sh_arc_runs(k, sa, sb, tol, sc);
	if (st == QAWS_STATUS_OK) st = sh_ray_runs(k, sb, tol, 1, sc);
	sc->closed = 1;
	if (st == QAWS_STATUS_OK)
		st = qaws_shell_region_create(out, k->a, (qaws_shell_curve const* const*)&sc, 1);
	qaws_shell_curve_destroy(sc);
	return st;
}

/* acc := acc u g (g consumed) */
static qaws_status sh_unite(qaws_shell_region** acc, qaws_shell_region* g)
{
	qaws_shell_region* u = NULL;
	qaws_status st;
	if (!*acc)
	{
		*acc = g;
		return QAWS_STATUS_OK;
	}
	st = qaws_shell_region_clip(&u, *acc, g, QAWS_CLIP_UNION, NULL);
	qaws_shell_region_destroy(*acc);
	qaws_shell_region_destroy(g);
	*acc = u;
	return st;
}

/* the geodesic disk of radius rho about a vertex: on each face at it, the
   sector between the face's two sides there (a hair inside them), united */
static qaws_status sh_vertex_disk(qaws_shell_atlas const* a, unsigned int v, double rho, double tol, qaws_shell_region** out)
{
	unsigned int f, k;
	qaws_status st = QAWS_STATUS_OK;
	*out = NULL;
	for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
		for (k = 0; k < SH_NS(a, f) && st == QAWS_STATUS_OK; k++)
		{
			/* the corner where side k starts: from its way out round to the
			   way back along the side before it */
			qaws_internal_sg_ctx const* c = &a->c[f];
			sh_circ kc = { 0 };
			double uv[2], t0 = 0, t1 = 0, eps = SH_VERTEX_EPS, dout[2], din[2], e[2];
			int pv = sh_side_prev(a, f, (int)k), ck = sh_side_ccw((int)k), cp = sh_side_ccw(pv);
			unsigned int ns, q;
			if (SH_VFACE(a, f, k) != v)
				continue;
			sh_side_uv(a, f, (int)k, ck > 0 ? 0 : 1, uv, dout);
			sh_side_uv(a, f, pv, cp > 0 ? 1 : 0, e, din);
			if (c->pu > 0) uv[0] -= c->pu * floor((uv[0] - c->u0) / c->pu);
			if (c->pv > 0) uv[1] -= c->pv * floor((uv[1] - c->v0) / c->pv);
			dout[0] *= ck; dout[1] *= ck;
			din[0] *= -cp; din[1] *= -cp;
			if ((st = qaws_internal_sg_angle(&t0, dout, uv[0], uv[1], c)) != QAWS_STATUS_OK ||
				(st = qaws_internal_sg_angle(&t1, din, uv[0], uv[1], c)) != QAWS_STATUS_OK)
				break;
			while (t1 <= t0) t1 += 2 * SH_PI;
			kc.a = a; kc.c.face = f; kc.c.uv.x = (qaws_scalar)uv[0]; kc.c.uv.y = (qaws_scalar)uv[1]; kc.r = rho;
			ns = (unsigned int)ceil((t1 - t0) / (0.5 * SH_PI));
			for (q = 0; q < ns && st == QAWS_STATUS_OK; q++)
			{
				double sa = t0 + eps + (t1 - t0 - 2 * eps) * q / ns, sb = t0 + eps + (t1 - t0 - 2 * eps) * (q + 1) / ns;
				qaws_shell_region* g = NULL;
				if ((st = sh_sector(&kc, sa, sb, tol, &g)) == QAWS_STATUS_OK)
					st = sh_unite(out, g);
				else
					qaws_shell_region_destroy(g);
			}
		}
	return st;
}

/* the vertex the ray at angle th runs through, and its distance there: the
   atlas vertex the ray comes nearest (golden section on the length) */
static int sh_ray_vertex(sh_circ const* k, double th, unsigned int* vout, double* dist)
{
	unsigned int v, best = SH_NONE;
	double bestd = 1e300, bestL = 0;
	for (v = 0; v < k->a->nv; v++)
	{
		double lo = 0, hi = k->r, g = 0.5 * (sqrt(5.0) - 1), x1, x2, f1, f2;
		unsigned int it;
		double const* P = k->a->vpos + 3 * v;
		/* the distance from the ray's point at L to the vertex */
#define SH_RAYD(L, out) do { sh_circ kk = *k; double pt[3]; kk.r = (L); out = sh_circ_point3(&kk, th, pt) ? sh_d3(pt, P) : 1e300; } while (0)
		x1 = hi - g * (hi - lo); x2 = lo + g * (hi - lo);
		SH_RAYD(x1, f1); SH_RAYD(x2, f2);
		for (it = 0; it < 80; it++)
		{
			if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); SH_RAYD(x1, f1); }
			else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); SH_RAYD(x2, f2); }
		}
#undef SH_RAYD
		if ((f1 < f2 ? f1 : f2) < bestd)
		{
			bestd = f1 < f2 ? f1 : f2;
			bestL = 0.5 * (lo + hi);
			best = v;
		}
	}
	if (best == SH_NONE || bestd > 1e-6 * (k->r + 1))
		return 0;
	*vout = best;
	*dist = bestL;
	return 1;
}

/* the disk, pg polled at each piece (sector, vertex disk) */
static qaws_status sh_disk(qaws_shell_region** out_region, qaws_shell_atlas const* a, qaws_shell_point centre, qaws_scalar radius,
	qaws_scalar tolerance, qaws_pg* pg)
{
	sh_circ k = { 0 };
	double dirs[32], tol, eps = SH_VERTEX_EPS;
	unsigned int nv, i;
	qaws_shell_region* acc = NULL;
	qaws_status st = QAWS_STATUS_OK;
	if (!a || !out_region || centre.face >= a->nf || !(radius > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	centre = sh_off_seam(a, centre);
	if (!sh_on_face(a, centre))
		return QAWS_STATUS_INVALID_ARGUMENT;
	k.a = a; k.c = centre; k.r = (double)radius;
	tol = tolerance > 0 ? (double)tolerance * a->c[centre.face].diag : a->c[centre.face].tol;
	nv = sh_vertex_dirs(&k, dirs, 32);
	if (nv == 0)
	{
		/* no vertex inside: the circle's own region */
		qaws_shell_curve* c = NULL;
		st = qaws_shell_curve_create_geodesic_circle(&c, a, centre, radius, tolerance);
		if (st == QAWS_STATUS_OK)
			st = qaws_shell_region_create(out_region, a, (qaws_shell_curve const* const*)&c, 1);
		qaws_shell_curve_destroy(c);
		return st;
	}
	/* sectors between the vertex directions (a hair either side of each),
	   none wider than a quarter turn, united */
	{
		unsigned int z, w;
		for (z = 1; z < nv; z++)
			for (w = z; w > 0 && dirs[w - 1] > dirs[w]; w--) { double t = dirs[w]; dirs[w] = dirs[w - 1]; dirs[w - 1] = t; }
		/* one vertex seen from both sides of a sample ray: once */
		for (z = 1, w = 1; z < nv; z++)
			if (dirs[z] - dirs[w - 1] > 1e-9)
				dirs[w++] = dirs[z];
		nv = w;
		if (nv > 1 && dirs[0] + 2 * SH_PI - dirs[nv - 1] <= 1e-9)
			nv--;
	}
	for (i = 0; i < nv && st == QAWS_STATUS_OK; i++)
	{
		double ta = dirs[i] + eps, tb = (i + 1 < nv ? dirs[i + 1] : dirs[0] + 2 * SH_PI) - eps;
		unsigned int ns = (unsigned int)ceil((tb - ta) / (0.5 * SH_PI)), q;
		for (q = 0; q < ns && st == QAWS_STATUS_OK; q++)
		{
			double sa = ta + (tb - ta) * q / ns, sb = ta + (tb - ta) * (q + 1) / ns;
			qaws_shell_region* g = NULL;
			if (qaws_pg_chunk(pg, pg->done + 1))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			if ((st = sh_sector(&k, sa, sb, tol, &g)) == QAWS_STATUS_OK)
				st = sh_unite(&acc, g);
			else
				qaws_shell_region_destroy(g);
		}
	}
	/* behind each vertex inside: the disk about it of the radius left (all
	   within r of the centre through it); it fills a saddle's gap, where the
	   rays either side part, and adds nothing at a convex vertex */
	for (i = 0; i < nv && st == QAWS_STATUS_OK; i++)
	{
		unsigned int v;
		double rho0;
		qaws_shell_region* g = NULL;
		if (qaws_pg_chunk(pg, pg->done + 1))
		{
			st = QAWS_STATUS_CANCELLED;
			break;
		}
		if (!sh_ray_vertex(&k, dirs[i], &v, &rho0) || !(k.r - rho0 > 0))
			continue;
		if ((st = sh_vertex_disk(a, v, k.r - rho0, tol, &g)) == QAWS_STATUS_OK && g)
			st = sh_unite(&acc, g);
		else
			qaws_shell_region_destroy(g);
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_region_destroy(acc);
		return st;
	}
	*out_region = acc;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_region_create_geodesic_disk(qaws_shell_region** out_region, qaws_shell_atlas const* a, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance, qaws_progress const* progress)
{
	static char const* const names[1] = { "pieces" };
	qaws_pg pg;
	qaws_status st;
	qaws_pg_init(&pg, progress, names, 1);
	if (qaws_pg_stage(&pg, 0, 0))
	{
		if (out_region)
			*out_region = NULL;
		return QAWS_STATUS_CANCELLED;
	}
	st = sh_disk(out_region, a, centre, radius, tolerance, &pg);
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	return st;
}

/* ------------------------------------------------------------------------ */
/*  Shortest paths round holes                                              */
/* ------------------------------------------------------------------------ */

/* the ray from k's centre at angle th over k->r: where it ends (its face,
   (u, v), the length run) and, when it stops at a free trim piece (a hole's
   rim), that loop (else SH_NONE) */
static qaws_status sh_hit(sh_circ const* k, double th, unsigned int* f, double* uv, double* len, unsigned int* loop)
{
	double end[2], vel[2], y[4], cc[2];
	sh_runs runs;
	unsigned int i;
	qaws_status st;
	cc[0] = k->c.uv.x; cc[1] = k->c.uv.y;
	*loop = SH_NONE;
	*len = 0;
	if ((st = qaws_internal_sg_shoot(end, vel, cc, th, 0, &k->a->c[k->c.face])) != QAWS_STATUS_OK)
		return st;
	y[0] = end[0]; y[1] = end[1]; y[2] = vel[0]; y[3] = vel[1];
	*f = k->c.face;
	memset(&runs, 0, sizeof(runs));
	st = sh_trace(k->a, f, y, k->r, &runs, NULL);
	for (i = 0; i < runs.n; i++) *len += runs.r[i].len;
	qaws_internal_free(runs.r);
	uv[0] = y[0]; uv[1] = y[1];
	if (st == QAWS_STATUS_OUT_OF_RANGE && SH_TRIMMED(k->a, *f))
	{
		/* (the free piece it stopped at: the nearest) */
		unsigned int p;
		double s;
		sh_trim_nearest(&k->a->tr[*f], uv, SH_NONE, &p, &s, NULL);
		if (SH_NB(k->a, *f, 4 + (int)p) == SH_NONE)
			*loop = k->a->tr[*f].loop[p];
	}
	return st;
}

static qaws_vec3 sh_pos3(qaws_shell_atlas const* a, unsigned int f, double const* uv)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof(r));
	qaws_internal_sg_eval(&r, uv[0], uv[1], QAWS_SURFACE_EVAL_POSITION, &a->c[f]);
	return r.position;
}

/* the angle at p (its face's metric angle) of the direction toward x in space */
static double sh_aim_angle(qaws_shell_atlas const* a, qaws_shell_point p, qaws_vec3 x)
{
	qaws_internal_sg_ctx const* c = &a->c[p.face];
	qaws_surface_eval_result r;
	double w[3], su[3], sv[3], g11, g12, g22, b1, b2, det, d[2], th = 0, pp[2];
	qaws_internal_sg_eval(&r, p.uv.x, p.uv.y, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV, c);
	w[0] = x.x - r.position.x; w[1] = x.y - r.position.y; w[2] = x.z - r.position.z;
	pp[0] = p.uv.x; pp[1] = p.uv.y;
	if (qaws_internal_sg_pole(pp, c))
	{
		/* at a pole (no metric there): the meridian whose first hair heads most toward x, of 72, then by halving steps */
		double best = -2, step = 2 * SH_PI / 72, t;
		unsigned int q;
		for (q = 0; q < 72 + 40; q++)
		{
			double end[2], vel[2], e[3], n, score;
			qaws_surface_eval_result rh;
			t = q < 72 ? 2 * SH_PI * q / 72 : th + ((q - 72) % 2 ? -step : step);
			if (q >= 72 && (q - 72) % 2 == 0)
				step *= 0.5;
			if (qaws_internal_sg_shoot(end, vel, pp, t, 0, c) != QAWS_STATUS_OK
				|| qaws_internal_sg_eval(&rh, end[0], end[1], QAWS_SURFACE_EVAL_POSITION, c) != QAWS_STATUS_OK)
				continue;
			e[0] = rh.position.x - r.position.x; e[1] = rh.position.y - r.position.y; e[2] = rh.position.z - r.position.z;
			n = sqrt(sh_dot(e, e)) * sqrt(sh_dot(w, w));
			score = n > 0 ? sh_dot(e, w) / n : -2;
			if (score > best)
				best = score, th = t;
		}
		return th;
	}
	sh_add3(su, r.du, 1, r.dv, 0); sh_add3(sv, r.dv, 1, r.du, 0);
	g11 = sh_dot(su, su); g12 = sh_dot(su, sv); g22 = sh_dot(sv, sv);
	b1 = sh_dot(su, w); b2 = sh_dot(sv, w);
	det = g11 * g22 - g12 * g12;
	d[0] = (g22 * b1 - g12 * b2) / det; d[1] = (g11 * b2 - g12 * b1) / det;
	qaws_internal_sg_angle(&th, d, p.uv.x, p.uv.y, c);
	return th;
}

/* the geodesic from k's centre reaching x: (th, L) by Gauss-Newton on its
   end in space; 0 when it converges unblocked, else 1 with the loop of the
   hole it ran into (SH_NONE: no convergence) in *blocked */
static int sh_aim(sh_circ* k, qaws_vec3 x, double* th, double* L, unsigned int* blocked)
{
	unsigned int it, f, lp, back = 0;
	double uv[2], len, pth = *th, pL = *L, pn = 1e300, dth = 0, dL = 0;
	*blocked = SH_NONE;
	for (it = 0; it < 80; it++)
	{
		double r0[3], J[3][2], A11 = 0, A12 = 0, A22 = 0, g1 = 0, g2 = 0, det, h = SH_AIM_H, n0 = 0;
		qaws_vec3 e;
		unsigned int q, m;
		int stopped;
		k->r = *L;
		stopped = sh_hit(k, *th, &f, uv, &len, &lp) != QAWS_STATUS_OK;
		if (!stopped)
		{
			e = sh_pos3(k->a, f, uv);
			r0[0] = e.x - x.x; r0[1] = e.y - x.y; r0[2] = e.z - x.z;
			n0 = sqrt(sh_dot(r0, r0));
			if (n0 <= SH_AIM_EPS * (*L + 1))
				return 0;
		}
		/* a step off the domain, or no better: half of it (back-tracking) */
		if (it && (stopped || n0 >= pn) && back < 30)
		{
			dth *= 0.5; dL *= 0.5;
			*th = pth + dth; *L = pL + dL;
			back++;
			continue;
		}
		if (stopped)
		{
			*blocked = lp;
			return 1;
		}
		back = 0; pth = *th; pL = *L; pn = n0;
		for (q = 0; q < 2; q++)
		{
			k->r = *L + (q == 1 ? h : 0);
			if (sh_hit(k, *th + (q == 0 ? h : 0), &f, uv, &len, &lp) != QAWS_STATUS_OK)
			{
				*blocked = lp;
				return 1;
			}
			e = sh_pos3(k->a, f, uv);
			J[0][q] = (e.x - x.x - r0[0]) / h; J[1][q] = (e.y - x.y - r0[1]) / h; J[2][q] = (e.z - x.z - r0[2]) / h;
		}
		for (m = 0; m < 3; m++)
		{
			A11 += J[m][0] * J[m][0]; A12 += J[m][0] * J[m][1]; A22 += J[m][1] * J[m][1];
			g1 += J[m][0] * r0[m]; g2 += J[m][1] * r0[m];
		}
		det = A11 * A22 - A12 * A12;
		if (!(fabs(det) > 0))
			break;
		dth = -(A22 * g1 - A12 * g2) / det;
		dL = -(A11 * g2 - A12 * g1) / det;
		if (pL + dL <= 0) dL = 1e-9 - pL;
		*th = pth + dth; *L = pL + dL;
	}
	*th = pth; *L = pL;
	return 1;
}

/* which of the corner's two edges the ray at th leaves its face by (0: u = cu, 1: v = cv; -1 neither), its end and length */
static int sh_corner_side(sh_circ* k, unsigned int face, double cu, double cv, double th, double* uv, double* len)
{
	unsigned int f, lp;
	if (sh_hit(k, th, &f, uv, len, &lp) != QAWS_STATUS_OUT_OF_RANGE || lp != SH_NONE || f != face)
		return -1;
	return fabs(uv[0] - cu) <= fabs(uv[1] - cv) ? 0 : 1;
}

/* the geodesic from k's centre to p1 on a corner of its face's open domain, where the aim's end cannot step past
   the target: by halving the angle between rays leaving by one edge and by the other (near th); 0 when found */
static int sh_aim_corner(sh_circ* k, qaws_shell_point p1, qaws_vec3 x1, double tol, double* th, double* L)
{
	qaws_internal_sg_ctx const* c = &k->a->c[p1.face];
	double cu = p1.uv.x, cv = p1.uv.y, lo = 0, hi = 0, d, uv[2], len = 0;
	int slo = -1, shi = -1;
	unsigned int it;
	if (SH_TRIMMED(k->a, p1.face) || c->pu > 0 || c->pv > 0 || (cu != c->u0 && cu != c->u1) || (cv != c->v0 && cv != c->v1)
		|| !(*L > 0))
		return 1;
	k->r = 2 * *L;
	for (d = 1e-9; d < 1 && (slo < 0 || shi < 0 || slo == shi); d *= 2)
	{
		lo = *th - d; hi = *th + d;
		slo = sh_corner_side(k, p1.face, cu, cv, lo, uv, &len);
		shi = sh_corner_side(k, p1.face, cu, cv, hi, uv, &len);
	}
	if (slo < 0 || shi < 0 || slo == shi)
		return 1;
	for (it = 0; it < 100; it++)
	{
		double m = 0.5 * (lo + hi);
		int sm = sh_corner_side(k, p1.face, cu, cv, m, uv, &len);
		qaws_vec3 e;
		if (sm < 0)
			return 1;
		e = sh_pos3(k->a, p1.face, uv);
		*th = m; *L = len;
		if (sqrt((e.x - x1.x) * (e.x - x1.x) + (e.y - x1.y) * (e.y - x1.y) + (e.z - x1.z) * (e.z - x1.z)) <= 0.1 * tol || !(lo < m && m < hi))
			return 0;
		if (sm == slo) lo = m; else hi = m;
	}
	return 0;
}

/* the ray from k's centre grazing the hole's loop on one side (sg +1 or -1
   from th0, which runs into it): its angle and the length to where it
   touches the rim, its face and (u, v) there (bisection between running into
   the loop and passing it) */
static int sh_graze(sh_circ* k, double th0, double sg, double Lmax, unsigned int loop, double* th, double* len, unsigned int* f, double* uv)
{
	double lo = 0, hi, l;
	unsigned int lp, it;
	k->r = Lmax;
	for (hi = 0.02; hi < SH_PI; hi *= 1.5)
	{
		sh_hit(k, th0 + sg * hi, f, uv, &l, &lp);
		if (lp != loop)
			break;
		lo = hi;
	}
	if (!(hi < SH_PI))
		return 0;
	for (it = 0; it < 60; it++)
	{
		double mid = 0.5 * (lo + hi);
		sh_hit(k, th0 + sg * mid, f, uv, &l, &lp);
		if (lp == loop) lo = mid; else hi = mid;
	}
	*th = th0 + sg * lo;
	sh_hit(k, *th, f, uv, len, &lp);
	return lp == loop;
}

/* the stretch of loop l of face f from place pa to pb (the loop's way when
   fwd, else against it): its runs appended (when sc), its length */
static qaws_status sh_rim_runs(qaws_shell_atlas const* a, unsigned int f, unsigned int l, double pa, double pb, int fwd,
	qaws_shell_curve* sc, double* len)
{
	sh_trim const* t = &a->tr[f];
	unsigned int cnt = t->lfirst[l + 1] - t->lfirst[l];
	double at = pa, to = pb;
	qaws_status st = QAWS_STATUS_OK;
	*len = 0;
	if (fwd) { if (to < at) to += cnt; }
	else { if (to > at) to -= cnt; }
	while (st == QAWS_STATUS_OK && (fwd ? at < to - 1e-12 : at > to + 1e-12))
	{
		double base = fwd ? floor(at) : ceil(at) - 1, end, dt;
		unsigned int p;
		qaws_curve* cv = NULL;
		qaws_surface_curve* c = NULL;
		end = fwd ? (base + 1 < to ? base + 1 : to) : (base > to ? base : to);
		p = t->lfirst[l] + (unsigned int)((((long)base % (long)cnt) + (long)cnt) % (long)cnt);
		dt = t->t1[p] - t->t0[p];
		if ((st = qaws_curve_extract(&cv, t->cv[p], (qaws_scalar)(t->t0[p] + (at - base) * dt), (qaws_scalar)(t->t0[p] + (end - base) * dt))) == QAWS_STATUS_OK &&
			(st = qaws_surface_curve_create_uv(&c, a->s[f], cv)) == QAWS_STATUS_OK)
		{
			qaws_scalar l2 = 0;
			qaws_surface_curve_get_length(&l2, c);
			*len += (double)l2;
			if (sc)
				st = sh_curve_push(sc, f, c, cv);
			else
			{
				qaws_surface_curve_destroy(c);
				qaws_curve_destroy(cv);
			}
		}
		else
			qaws_curve_destroy(cv);
		at = end;
	}
	return st;
}

/* the geodesic from p (on face f, the surface untrimmed) touching loop l
   of f: the place on the loop where the geodesic to it arrives along the
   rim (secant on that place from *pl, the geodesic aimed by Newton from
   (*th, *L)); 0 when it does not converge */
static double sh_touch(qaws_shell_atlas const* a, unsigned int f, double const* p, unsigned int l, double pl, double* th, double* L, int* ok)
{
	sh_trim const* t = &a->tr[f];
	long cnt = (long)(t->lfirst[l + 1] - t->lfirst[l]);
	double x[2], dx[2], end[2], vel[2], b = floor(pl);
	*ok = 0;
	sh_trim_eval(t, t->lfirst[l] + (unsigned int)((((long)b % cnt) + cnt) % cnt), pl - b, x, dx);
	if (!qaws_internal_sg_reach(th, L, p, x, &a->c[f]) || qaws_internal_sg_shoot(end, vel, p, *th, *L, &a->c[f]) != QAWS_STATUS_OK)
		return 0;
	*ok = 1;
	return (vel[0] * dx[1] - vel[1] * dx[0]) / (hypot(vel[0], vel[1]) * hypot(dx[0], dx[1]));
}

static int sh_tangent(qaws_shell_atlas const* a, unsigned int f, double const* p, unsigned int l, double* pl, double* th, double* L)
{
	double q0 = *pl, q1 = *pl + 1e-4, F0, F1 = 1, th1 = *th, L1 = *L, n;
	unsigned int it;
	int ok;
	F0 = sh_touch(a, f, p, l, q0, th, L, &ok);
	if (!ok)
		return 0;
	for (it = 0; it < 40; it++)
	{
		double q2;
		th1 = *th; L1 = *L;
		F1 = sh_touch(a, f, p, l, q1, &th1, &L1, &ok);
		if (!ok)
			return 0;
		if (fabs(q1 - q0) <= 1e-14 || F1 == 0 || !(fabs(F1 - F0) > 0))
			break;
		q2 = q1 - F1 * (q1 - q0) / (F1 - F0);
		if (fabs(q2 - q1) > 0.25) q2 = q1 + (q2 > q1 ? 0.25 : -0.25);
		q0 = q1; F0 = F1; q1 = q2;
		*th = th1; *L = L1;
	}
	*th = th1; *L = L1;
	n = (double)(a->tr[f].lfirst[l + 1] - a->tr[f].lfirst[l]);
	*pl = q1 - n * floor(q1 / n);
	return fabs(F1) < SH_EDGE_NEAR;
}

static int sh_clear(qaws_shell_atlas const* a, unsigned int f, double const* uv, double th, double L, unsigned int* other);

/* the geodesics from p (on face f) touching loop l: where the tangency
   changes sign over 64 places round the loop (each geodesic aimed from the
   last), refined by sh_tangent, those clear of the hole kept; their places,
   angles and lengths, at most 4. A loop one runs into instead: *other */
static unsigned int sh_tangents(qaws_shell_atlas const* a, unsigned int f, double const* p, unsigned int l, double* pl, double* th, double* L,
	unsigned int* other)
{
	sh_trim const* t = &a->tr[f];
	unsigned int cnt = t->lfirst[l + 1] - t->lfirst[l], i, n = 0, ns = 64;
	double x[2], Fp = 0, thp = 0, Lp = 0, th0, L0;
	qaws_shell_point pp;
	qaws_vec3 xp;
	int ok, okp = 0;
	pp.face = f; pp.uv.x = (qaws_scalar)p[0]; pp.uv.y = (qaws_scalar)p[1];
	xp = sh_pos3(a, f, p);
	sh_trim_eval(t, t->lfirst[l], 0, x, NULL);
	th0 = sh_aim_angle(a, pp, sh_pos3(a, f, x));
	L0 = sh_dist(xp, sh_pos3(a, f, x));
	for (i = 0; i <= ns && n < 4; i++)
	{
		double q = (double)cnt * i / ns, F = sh_touch(a, f, p, l, q, &th0, &L0, &ok);
		if (ok && okp && (F > 0) != (Fp > 0))
		{
			double qq = (double)cnt * (i - 1) / ns, tt = thp, LL = Lp;
			unsigned int hl = SH_NONE;
			/* (one through a hole is no path) */
			if (sh_tangent(a, f, p, l, &qq, &tt, &LL))
			{
				if (sh_clear(a, f, p, tt, LL, &hl))
				{
					pl[n] = qq; th[n] = tt; L[n] = LL;
					n++;
				}
				else if (hl != SH_NONE && hl != l)
					*other = hl;
			}
		}
		okp = ok; Fp = F; thp = th0; Lp = L0;
	}
	return n;
}

/* the geodesic from uv on face f at th over L, the surface untrimmed (a
   touching one traced over the trims stops a rounding short of the rim),
   appended forwards or backwards */
static qaws_status sh_touch_runs(qaws_shell_atlas const* a, unsigned int f, double const* uv, double th, double L, double tol, int backwards,
	qaws_shell_curve* sc)
{
	double end[2], vel[2];
	qaws_vec2 d, q;
	qaws_surface_curve *ray = NULL, *c = NULL;
	qaws_curve* cv = NULL;
	qaws_status st;
	if ((st = qaws_internal_sg_shoot(end, vel, uv, th, 0, &a->c[f])) != QAWS_STATUS_OK)
		return st;
	d.x = (qaws_scalar)vel[0]; d.y = (qaws_scalar)vel[1];
	q.x = (qaws_scalar)uv[0]; q.y = (qaws_scalar)uv[1];
	if ((st = qaws_surface_curve_create_geodesic_ray(&ray, a->s[f], q, d, (qaws_scalar)L, (qaws_scalar)tol)) != QAWS_STATUS_OK)
		return st;
	if (backwards)
		st = qaws_curve_reverse(&cv, qaws_surface_curve_get_uv(ray));
	else
	{
		qaws_range rg = qaws_curve_get_parameter_range(qaws_surface_curve_get_uv(ray));
		st = qaws_curve_extract(&cv, qaws_surface_curve_get_uv(ray), rg.min_value, rg.max_value);
	}
	if (st == QAWS_STATUS_OK && (st = qaws_surface_curve_create_uv(&c, a->s[f], cv)) == QAWS_STATUS_OK)
		st = sh_curve_push(sc, f, c, cv);
	else
		qaws_curve_destroy(cv);
	qaws_surface_curve_destroy(ray);
	return st;
}

/* the geodesic from uv on face f at th over L clear of the trims: traced
   from a thousandth along it to a thousandth short of its end (its ends may
   touch rims); else the free loop it ran into (SH_NONE: none) in *other */
static int sh_clear(qaws_shell_atlas const* a, unsigned int f, double const* uv, double th, double L, unsigned int* other)
{
	sh_circ k = { 0 };
	double end[2], vel[2], e[2], len, t0;
	unsigned int hf, hl;
	*other = SH_NONE;
	if (qaws_internal_sg_shoot(end, vel, uv, th, 1e-3 * L, &a->c[f]) != QAWS_STATUS_OK ||
		qaws_internal_sg_angle(&t0, vel, end[0], end[1], &a->c[f]) != QAWS_STATUS_OK)
		return 0;
	k.a = a; k.c.face = f; k.c.uv.x = (qaws_scalar)end[0]; k.c.uv.y = (qaws_scalar)end[1]; k.r = L * (1 - 2e-3);
	if (!sh_inside(a, f, end))
		return 0;
	if (sh_hit(&k, t0, &hf, e, &len, &hl) == QAWS_STATUS_OK)
		return 1;
	*other = hl;
	return 0;
}

/* the geodesics touching loops la and lb of face f (convex holes: four, the
   outer pair and the crossing pair): a geodesic from la's place sa to lb's
   sb tangent to both, found where both tangencies change sign over a 24 x 24
   grid of places (the geodesics aimed along its rows), then Newton on
   (sa, sb); those clear of the trims kept, at most cap: their places, angle
   at la and length. A loop it runs into instead: *other */
typedef struct sh_bt
{
	double FA, FB, th, L;
	int ok;
} sh_bt;

static void sh_bitouch(qaws_shell_atlas const* a, unsigned int f, unsigned int la, unsigned int lb, double sa, double sb, sh_bt* r)
{
	sh_trim const* t = &a->tr[f];
	long ca = (long)(t->lfirst[la + 1] - t->lfirst[la]), cb = (long)(t->lfirst[lb + 1] - t->lfirst[lb]);
	double xa[2], ta[2], xb[2], tb[2], end[2], v0[2], v1[2], ba = floor(sa), bb = floor(sb);
	r->ok = 0;
	sh_trim_eval(t, t->lfirst[la] + (unsigned int)((((long)ba % ca) + ca) % ca), sa - ba, xa, ta);
	sh_trim_eval(t, t->lfirst[lb] + (unsigned int)((((long)bb % cb) + cb) % cb), sb - bb, xb, tb);
	if (!qaws_internal_sg_reach(&r->th, &r->L, xa, xb, &a->c[f]) ||
		qaws_internal_sg_shoot(end, v0, xa, r->th, 0, &a->c[f]) != QAWS_STATUS_OK ||
		qaws_internal_sg_shoot(end, v1, xa, r->th, r->L, &a->c[f]) != QAWS_STATUS_OK)
		return;
	r->FA = (v0[0] * ta[1] - v0[1] * ta[0]) / (hypot(v0[0], v0[1]) * hypot(ta[0], ta[1]));
	r->FB = (v1[0] * tb[1] - v1[1] * tb[0]) / (hypot(v1[0], v1[1]) * hypot(tb[0], tb[1]));
	r->ok = 1;
}

static unsigned int sh_bitangents(qaws_shell_atlas const* a, unsigned int f, unsigned int la, unsigned int lb, double* pa, double* pb,
	double* th, double* L, unsigned int cap, unsigned int* other)
{
	enum { NG = 24 };
	sh_trim const* t = &a->tr[f];
	double ca = (double)(t->lfirst[la + 1] - t->lfirst[la]), cb = (double)(t->lfirst[lb + 1] - t->lfirst[lb]);
	sh_bt* g = (sh_bt*)qaws_internal_malloc(qaws_internal_mul3(sizeof(sh_bt), (NG + 1), (NG + 1)));
	unsigned int i, j, n = 0;
	double xa[2], xb[2], th0, L0;
	qaws_shell_point pp;
	if (!g)
		return 0;
	sh_trim_eval(t, t->lfirst[la], 0, xa, NULL);
	sh_trim_eval(t, t->lfirst[lb], 0, xb, NULL);
	pp.face = f; pp.uv.x = (qaws_scalar)xa[0]; pp.uv.y = (qaws_scalar)xa[1];
	th0 = sh_aim_angle(a, pp, sh_pos3(a, f, xb));
	L0 = sh_dist(sh_pos3(a, f, xa), sh_pos3(a, f, xb));
	for (i = 0; i <= NG; i++)
		for (j = 0; j <= NG; j++)
		{
			sh_bt* r = &g[i * (NG + 1) + j];
			/* (aimed from the last of the row, or the row before's first) */
			r->th = j ? g[i * (NG + 1) + j - 1].th : (i ? g[(i - 1) * (NG + 1)].th : th0);
			r->L = j ? g[i * (NG + 1) + j - 1].L : (i ? g[(i - 1) * (NG + 1)].L : L0);
			sh_bitouch(a, f, la, lb, ca * i / NG, cb * j / NG, r);
			if (!r->ok) { r->th = th0; r->L = L0; }
		}
	for (i = 0; i < NG && n < cap; i++)
		for (j = 0; j < NG && n < cap; j++)
		{
			sh_bt const* c[4];
			sh_bt r;
			double sa = ca * (i + 0.5) / NG, sb = cb * (j + 0.5) / NG;
			unsigned int q, it, m;
			int sA = 0, sB = 0;
			c[0] = &g[i * (NG + 1) + j]; c[1] = c[0] + 1; c[2] = c[0] + NG + 1; c[3] = c[2] + 1;
			for (q = 0; q < 4; q++)
			{
				if (!c[q]->ok)
					break;
				sA |= c[q]->FA > 0 ? 1 : 2;
				sB |= c[q]->FB > 0 ? 1 : 2;
			}
			if (q < 4 || sA != 3 || sB != 3)
				continue;
			r.th = c[0]->th; r.L = c[0]->L;
			sh_bitouch(a, f, la, lb, sa, sb, &r);
			for (it = 0; it < 30 && r.ok; it++)
			{
				sh_bt ra = r, rb = r;
				double h = 1e-6, J[4], det, da, db;
				if (fabs(r.FA) < 1e-14 && fabs(r.FB) < 1e-14)
					break;
				sh_bitouch(a, f, la, lb, sa + h, sb, &ra);
				sh_bitouch(a, f, la, lb, sa, sb + h, &rb);
				if (!ra.ok || !rb.ok)
				{
					r.ok = 0;
					break;
				}
				J[0] = (ra.FA - r.FA) / h; J[1] = (rb.FA - r.FA) / h;
				J[2] = (ra.FB - r.FB) / h; J[3] = (rb.FB - r.FB) / h;
				det = J[0] * J[3] - J[1] * J[2];
				if (!(fabs(det) > 0))
					break;
				da = (J[3] * r.FA - J[1] * r.FB) / det;
				db = (J[0] * r.FB - J[2] * r.FA) / det;
				if (fabs(da) > 0.5 / NG * ca) da = (da > 0 ? 0.5 : -0.5) / NG * ca;
				if (fabs(db) > 0.5 / NG * cb) db = (db > 0 ? 0.5 : -0.5) / NG * cb;
				sa -= da; sb -= db;
				sh_bitouch(a, f, la, lb, sa, sb, &r);
				if (fabs(da) < 1e-14 && fabs(db) < 1e-14)
					break;
			}
			if (!r.ok || !(fabs(r.FA) < SH_EDGE_NEAR && fabs(r.FB) < SH_EDGE_NEAR))
				continue;
			sa -= ca * floor(sa / ca); sb -= cb * floor(sb / cb);
			for (m = 0; m < n; m++)
				if (fabs(pa[m] - sa) < 1e-6 * ca && fabs(pb[m] - sb) < 1e-6 * cb)
					break;
			if (m < n)
				continue;
			{
				double x[2], b = floor(sa);
				unsigned int hl;
				long cl = (long)ca;
				sh_trim_eval(t, t->lfirst[la] + (unsigned int)((((long)b % cl) + cl) % cl), sa - b, x, NULL);
				if (!sh_clear(a, f, x, r.th, r.L, &hl))
				{
					if (hl != SH_NONE && hl != la && hl != lb) *other = hl;
					continue;
				}
			}
			pa[n] = sa; pb[n] = sb; th[n] = r.th; L[n] = r.L;
			n++;
		}
	qaws_internal_free(g);
	return n;
}

/* the shortest path from p0 to p1 on face f among holes (free trim loops):
   a graph of the ends and places on the holes, joined by the geodesics
   touching them (from the ends, between holes) and the rims' stretches,
   searched by Dijkstra; with a direct geodesic (dth, dL; dL <= 0: none). The
   holes are those a candidate geodesic runs into, from the first.
   shortcut: holes of the ends' face only, at most 6 */
typedef struct sh_pn
{
	unsigned int loop;
	double place, uv[2];
} sh_pn;

typedef struct sh_pe
{
	unsigned int a, b, loop;
	double len, th, pa, pb;
	int rim, fwd;
} sh_pe;

static qaws_status sh_hole_path(qaws_shell_atlas const* a, unsigned int f, double const* u0, double const* u1, unsigned int first,
	double dth, double dL, double tol, qaws_shell_curve* sc)
{
	enum { NH = 6, NN = 256, NE = 4096 };
	sh_trim const* t = &a->tr[f];
	unsigned int holes[NH], nh = 1, round, i, j;
	sh_pn* nd = (sh_pn*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sh_pn), NN));
	sh_pe* ed = (sh_pe*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sh_pe), NE));
	double* dist = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), NN));
	unsigned int* prev = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), NN));
	unsigned char* done = (unsigned char*)qaws_internal_malloc(NN);
	qaws_status st = QAWS_STATUS_NUMERICAL_FAILURE;
	if (!nd || !ed || !dist || !prev || !done)
	{
		qaws_internal_free(nd); qaws_internal_free(ed); qaws_internal_free(dist); qaws_internal_free(prev); qaws_internal_free(done);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	holes[0] = first;
	for (round = 0; round < NH; round++)
	{
		unsigned int nn = 2, ne = 0, other = SH_NONE, h, k, z, path[NN], np = 0;
		nd[0].loop = nd[1].loop = SH_NONE;
		nd[0].uv[0] = u0[0]; nd[0].uv[1] = u0[1]; nd[1].uv[0] = u1[0]; nd[1].uv[1] = u1[1];
		if (dL > 0)
		{
			ed[ne].a = 0; ed[ne].b = 1; ed[ne].len = dL; ed[ne].th = dth; ed[ne].rim = 0;
			ne++;
		}
		for (h = 0; h < nh; h++)
		{
			/* the geodesics from either end touching hole h */
			for (z = 0; z < 2; z++)
			{
				double pl[4], th[4], L[4];
				unsigned int m = sh_tangents(a, f, nd[z].uv, holes[h], pl, th, L, &other), q;
				for (q = 0; q < m && nn < NN && ne < NE; q++, nn++, ne++)
				{
					nd[nn].loop = holes[h]; nd[nn].place = pl[q];
					ed[ne].a = z; ed[ne].b = nn; ed[ne].len = L[q]; ed[ne].th = th[q]; ed[ne].rim = 0;
				}
			}
			/* between it and the holes before it */
			for (k = 0; k < h; k++)
			{
				double pa[8], pb[8], th[8], L[8];
				unsigned int m = sh_bitangents(a, f, holes[h], holes[k], pa, pb, th, L, 8, &other), q;
				for (q = 0; q < m && nn + 1 < NN && ne < NE; q++, nn += 2, ne++)
				{
					nd[nn].loop = holes[h]; nd[nn].place = pa[q];
					nd[nn + 1].loop = holes[k]; nd[nn + 1].place = pb[q];
					ed[ne].a = nn; ed[ne].b = nn + 1; ed[ne].len = L[q]; ed[ne].th = th[q]; ed[ne].rim = 0;
				}
			}
		}
		/* the rims' stretches between the places on each hole, either way */
		for (i = 2; i < nn; i++)
			for (j = i + 1; j < nn; j++)
			{
				unsigned int w;
				if (nd[i].loop != nd[j].loop)
					continue;
				for (w = 0; w < 2 && ne < NE; w++)
				{
					double rl;
					if (sh_rim_runs(a, f, nd[i].loop, nd[i].place, nd[j].place, (int)w, NULL, &rl) != QAWS_STATUS_OK)
						continue;
					ed[ne].a = i; ed[ne].b = j; ed[ne].len = rl; ed[ne].rim = 1; ed[ne].fwd = (int)w;
					ed[ne].loop = nd[i].loop; ed[ne].pa = nd[i].place; ed[ne].pb = nd[j].place;
					ne++;
				}
			}
		if (other != SH_NONE && nh < NH)
		{
			for (h = 0; h < nh && holes[h] != other; h++) {}
			if (h == nh)
			{
				/* a hole in the way not yet in the graph: again with it */
				holes[nh++] = other;
				continue;
			}
		}
		/* Dijkstra from p0 (node 0) to p1 (node 1) */
		for (i = 0; i < nn; i++) { dist[i] = 1e300; prev[i] = NE; done[i] = 0; }
		dist[0] = 0;
		for (;;)
		{
			unsigned int u = NN;
			for (i = 0; i < nn; i++)
				if (!done[i] && dist[i] < 1e300 && (u == NN || dist[i] < dist[u]))
					u = i;
			if (u == NN || u == 1)
				break;
			done[u] = 1;
			for (k = 0; k < ne; k++)
			{
				unsigned int v = ed[k].a == u ? ed[k].b : ed[k].b == u ? ed[k].a : NN;
				if (v != NN && !done[v] && dist[u] + ed[k].len < dist[v])
				{
					dist[v] = dist[u] + ed[k].len;
					prev[v] = k;
				}
			}
		}
		if (!(dist[1] < 1e300))
			break;
		for (i = 1; i != 0 && np < NN; )
		{
			path[np++] = prev[i];
			i = ed[prev[i]].a == i ? ed[prev[i]].b : ed[prev[i]].a;
		}
		st = QAWS_STATUS_OK;
		for (i = 0, k = 0; st == QAWS_STATUS_OK && k < np; k++)
		{
			/* along the edges from p0: geodesics built from their first node,
			   backwards when walked the other way; rims either way */
			sh_pe const* e = &ed[path[np - 1 - k]];
			int fwd = e->a == i;
			if (e->rim)
				{
				double rl;
				st = sh_rim_runs(a, f, e->loop, fwd ? e->pa : e->pb, fwd ? e->pb : e->pa, fwd ? e->fwd : !e->fwd, sc, &rl);
			}
			else
			{
				double x[2];
				if (nd[e->a].loop == SH_NONE)
				{
					x[0] = nd[e->a].uv[0]; x[1] = nd[e->a].uv[1];
				}
				else
				{
					double b = floor(nd[e->a].place);
					long cl = (long)(t->lfirst[nd[e->a].loop + 1] - t->lfirst[nd[e->a].loop]);
					sh_trim_eval(t, t->lfirst[nd[e->a].loop] + (unsigned int)((((long)b % cl) + cl) % cl), nd[e->a].place - b, x, NULL);
				}
				st = sh_touch_runs(a, f, x, e->th, e->len, tol, !fwd, sc);
			}
			i = fwd ? e->b : e->a;
		}
		break;
	}
	qaws_internal_free(nd); qaws_internal_free(ed); qaws_internal_free(dist); qaws_internal_free(prev); qaws_internal_free(done);
	return st;
}

/* waypoints for aiming the geodesic from p0 to p1, from a distance field:
   Dijkstra over a grid of points on every face (each linked to its eight
   neighbours, round a closed direction too, and to the points of the
   faces beside it within a cell and a half in space), p0 and p1 linked to
   the points round them; the discrete path's points at each eighth of its
   length and that length. 0 when p1 is not reached. */
#define SH_SEED_G 40
#define SH_SEED_WAY 7

typedef struct sh_heap
{
	unsigned int* id;
	double* key;
	unsigned int n;
} sh_heap;

static void sh_heap_push(sh_heap* h, unsigned int id, double key)
{
	unsigned int i = h->n++;
	while (i > 0)
	{
		unsigned int p = (i - 1) / 2;
		if (h->key[p] <= key)
			break;
		h->id[i] = h->id[p]; h->key[i] = h->key[p];
		i = p;
	}
	h->id[i] = id; h->key[i] = key;
}

static unsigned int sh_heap_pop(sh_heap* h, double* key)
{
	unsigned int top = h->id[0], i = 0, last;
	double lk;
	*key = h->key[0];
	last = h->id[--h->n];
	lk = h->key[h->n];
	for (;;)
	{
		unsigned int c = 2 * i + 1;
		if (c >= h->n)
			break;
		if (c + 1 < h->n && h->key[c + 1] < h->key[c]) c++;
		if (h->key[c] >= lk)
			break;
		h->id[i] = h->id[c]; h->key[i] = h->key[c];
		i = c;
	}
	if (h->n)
	{
		h->id[i] = last; h->key[i] = lk;
	}
	return top;
}

static int sh_seed(qaws_shell_atlas const* a, qaws_shell_point p0, qaws_shell_point p1, qaws_vec3* way, double* L)
{
	unsigned int const G = SH_SEED_G, per = (SH_SEED_G + 1) * (SH_SEED_G + 1), nf = a->nf, nn = nf * per + 2, src = nf * per, dst = nf * per + 1;
	qaws_vec3* x = (qaws_vec3*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec3), nn));
	unsigned char* ok = (unsigned char*)qaws_internal_zalloc(nn, 1);
	double* dist = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), nn));
	unsigned int* prev = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), nn));
	unsigned int *bnd = (unsigned int*)qaws_internal_malloc(qaws_internal_mul4(sizeof(unsigned int), nf, 4, (SH_SEED_G + 1))), nbnd = 0;
	unsigned int *ea = NULL, *eb = NULL, ne = 0, cape = 0, *first = NULL, *adj = NULL;
	sh_heap h;
	unsigned int f, i, j, k;
	int found = 0;
	h.id = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nn * 10 + 16)));
	h.key = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (nn * 10 + 16)));
	h.n = 0;
	if (!x || !ok || !dist || !prev || !bnd || !h.id || !h.key || nf > 0xFFFFFFFFu / 16 / per)   /* nn * 10 + 16 counts in unsigned int */
		goto done;
	/* the grids */
	for (f = 0; f < nf; f++)
	{
		qaws_internal_sg_ctx const* c = &a->c[f];
		for (i = 0; i <= G; i++)
			for (j = 0; j <= G; j++)
			{
				unsigned int id = f * per + i * (G + 1) + j;
				double uv[2];
				uv[0] = c->u0 + (c->u1 - c->u0) * i / G;
				uv[1] = c->v0 + (c->v1 - c->v0) * j / G;
				/* (a closed direction's last row is its first) */
				if ((c->pu > 0 && i == G) || (c->pv > 0 && j == G) || !sh_inside(a, f, uv))
					continue;
				x[id] = sh_pos3(a, f, uv);
				ok[id] = 1;
				if ((i == 0 || i == G || j == 0 || j == G) && nbnd < nf * 4 * (G + 1))
					bnd[nbnd++] = id;
			}
	}
	/* links beyond a face's own grid: across shared sides, and the ends */
#define SH_LINK(p, q) do { if (ne == cape) { unsigned int nc = qaws_internal_grow(cape, (size_t)ne + 1, 1024); unsigned int* g1 = nc ? (unsigned int*)qaws_internal_realloc(ea, qaws_internal_mul2(sizeof(unsigned int), nc)) : NULL; unsigned int* g2 = g1 ? (unsigned int*)qaws_internal_realloc(eb, qaws_internal_mul2(sizeof(unsigned int), nc)) : NULL; if (g1) ea = g1; if (!g1 || !g2) goto done; eb = g2; cape = nc; } ea[ne] = (p); eb[ne] = (q); ne++; } while (0)
	for (i = 0; i < nbnd; i++)
		for (j = i + 1; j < nbnd; j++)
		{
			unsigned int p = bnd[i], q = bnd[j];
			double cell;
			if (p / per == q / per)
				continue;
			cell = 1.5 * (a->c[p / per].diag + a->c[q / per].diag) / (2 * G);
			if (sh_dist(x[p], x[q]) <= cell * 1.5)
				SH_LINK(p, q);
		}
	for (k = 0; k < 2; k++)
	{
		qaws_shell_point pp = k ? p1 : p0;
		qaws_internal_sg_ctx const* c = &a->c[pp.face];
		double uv[2];
		int ci = (int)floor(((double)pp.uv.x - c->u0) / (c->u1 - c->u0) * G), cj = (int)floor(((double)pp.uv.y - c->v0) / (c->v1 - c->v0) * G), di, dj;
		uv[0] = pp.uv.x; uv[1] = pp.uv.y;
		x[k ? dst : src] = sh_pos3(a, pp.face, uv);
		ok[k ? dst : src] = 1;
		for (di = -1; di <= 2; di++)
			for (dj = -1; dj <= 2; dj++)
			{
				int ii = ci + di, jj = cj + dj;
				if (c->pu > 0) ii = ((ii % (int)G) + (int)G) % (int)G;
				if (c->pv > 0) jj = ((jj % (int)G) + (int)G) % (int)G;
				if (ii < 0 || jj < 0 || ii > (int)G || jj > (int)G || !ok[pp.face * per + (unsigned int)ii * (G + 1) + (unsigned int)jj])
					continue;
				SH_LINK(k ? dst : src, pp.face * per + (unsigned int)ii * (G + 1) + (unsigned int)jj);
			}
	}
#undef SH_LINK
	/* the links as lists per node */
	first = (unsigned int*)qaws_internal_zalloc(nn + 1, sizeof(unsigned int));
	adj = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (2 * ne + 1)));
	if (!first || !adj)
		goto done;
	for (k = 0; k < ne; k++) { first[ea[k] + 1]++; first[eb[k] + 1]++; }
	for (k = 0; k < nn; k++) first[k + 1] += first[k];
	{
		unsigned int* fill = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nn + 1)));
		if (!fill)
			goto done;
		memcpy(fill, first, sizeof(unsigned int) * (nn + 1));
		for (k = 0; k < ne; k++) { adj[fill[ea[k]]++] = eb[k]; adj[fill[eb[k]]++] = ea[k]; }
		qaws_internal_free(fill);
	}
	/* Dijkstra from p0 */
	for (k = 0; k < nn; k++) { dist[k] = 1e300; prev[k] = nn; }
	dist[src] = 0;
	sh_heap_push(&h, src, 0);
	while (h.n)
	{
		double d;
		unsigned int u = sh_heap_pop(&h, &d), m;
		int di, dj;
		if (d > dist[u])
			continue;
		if (u == dst)
		{
			found = 1;
			break;
		}
#define SH_RELAX(v) do { double nd = d + sh_dist(x[u], x[v]); if (ok[v] && nd < dist[v] && h.n < nn * 10) { dist[v] = nd; prev[v] = u; sh_heap_push(&h, v, nd); } } while (0)
		for (m = first[u]; m < first[u + 1]; m++)
			SH_RELAX(adj[m]);
		if (u < src)
		{
			unsigned int fu = u / per, iu = (u % per) / (G + 1), ju = (u % per) % (G + 1);
			qaws_internal_sg_ctx const* c = &a->c[fu];
			for (di = -1; di <= 1; di++)
				for (dj = -1; dj <= 1; dj++)
				{
					int ii = (int)iu + di, jj = (int)ju + dj;
					if (!di && !dj)
						continue;
					if (c->pu > 0) ii = ((ii % (int)G) + (int)G) % (int)G;
					if (c->pv > 0) jj = ((jj % (int)G) + (int)G) % (int)G;
					if (ii < 0 || jj < 0 || ii > (int)G || jj > (int)G)
						continue;
					SH_RELAX(fu * per + (unsigned int)ii * (G + 1) + (unsigned int)jj);
				}
		}
#undef SH_RELAX
	}
	if (found)
	{
		/* the path's points at each eighth of its length, walked back from p1 */
		unsigned int v = dst, q;
		for (q = 0; q < SH_SEED_WAY; q++) way[q] = x[dst];
		while (v != src && prev[v] != nn)
		{
			for (q = 0; q < SH_SEED_WAY; q++)
				if (dist[v] >= dist[dst] * (q + 1) / (SH_SEED_WAY + 1))
					way[q] = x[v];
			v = prev[v];
		}
		*L = dist[dst];
	}
done:
	qaws_internal_free(x); qaws_internal_free(ok); qaws_internal_free(dist); qaws_internal_free(prev); qaws_internal_free(bnd); qaws_internal_free(ea); qaws_internal_free(eb); qaws_internal_free(first); qaws_internal_free(adj); qaws_internal_free(h.id); qaws_internal_free(h.key);
	return found;
}

/* pg's stages 0 (aim), 1 (seed) and 2 (path) */
/* shortcut: the aims, the seed's field and the path poll only at their stages' starts, poll inside if large shells cancel late */
static qaws_status sh_shortest(qaws_shell_curve** out_curve, qaws_shell_atlas const* a, qaws_shell_point p0, qaws_shell_point p1,
	qaws_scalar tolerance, qaws_pg* pg)
{
	sh_circ k0 = { 0 }, k1 = { 0 };
	qaws_vec3 x0, x1;
	double th0, th, L, tol, uv[2], seed_th = 0, seed_L = 0;
	unsigned int blocked;
	qaws_shell_curve* sc;
	qaws_status st = QAWS_STATUS_OK;
	if (!a || !out_curve || p0.face >= a->nf || p1.face >= a->nf || !sh_on_face(a, p0) || !sh_on_face(a, p1))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	{
		/* to a pole: from it, run backwards (a shot leaves a pole along a meridian, but cannot be aimed to end on one: the
		   coordinates are singular there) */
		double q0[2], q1[2];
		q0[0] = p0.uv.x; q0[1] = p0.uv.y; q1[0] = p1.uv.x; q1[1] = p1.uv.y;
		if (qaws_internal_sg_pole(q1, &a->c[p1.face]) && !qaws_internal_sg_pole(q0, &a->c[p0.face]))
		{
			qaws_shell_curve* back = NULL;
			st = sh_shortest(&back, a, p1, p0, tolerance, pg);
			if (st == QAWS_STATUS_OK)
				st = sh_curve_reversed(back, out_curve);
			qaws_shell_curve_destroy(back);
			return st;
		}
	}
	uv[0] = p0.uv.x; uv[1] = p0.uv.y; x0 = sh_pos3(a, p0.face, uv);
	uv[0] = p1.uv.x; uv[1] = p1.uv.y; x1 = sh_pos3(a, p1.face, uv);
	tol = tolerance > 0 ? (double)tolerance * a->c[p0.face].diag : a->c[p0.face].tol;
	k0.a = a; k0.c = p0; k1.a = a; k1.c = p1;
	th = th0 = sh_aim_angle(a, p0, x1);
	L = sh_dist(x0, x1);
	sc = sh_curve_new(a);
	if (!sc)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if (qaws_pg_stage(pg, 0, 0))
	{
		qaws_shell_curve_destroy(sc);
		return QAWS_STATUS_CANCELLED;
	}
	{
		/* the geodesic aimed from the chord, and from the distance field's
		   path (on a closed or curved shell the chord can lead to a longer
		   geodesic, or none): the shorter one clear of the holes; blocked
		   when neither is */
		double ths = 0, Ls = 0;
		unsigned int bs = SH_NONE;
		int chord = !sh_aim(&k0, x1, &th0, &L, &blocked), seeded = 0;
		qaws_vec3 way[SH_SEED_WAY];
		if (qaws_pg_stage(pg, 1, 0))
		{
			qaws_shell_curve_destroy(sc);
			return QAWS_STATUS_CANCELLED;
		}
		if (sh_seed(a, p0, p1, way, &Ls))
		{
			/* aimed at the path's points in turn, each from the last: the
			   geodesic followed along the field's route to p1 */
			unsigned int q;
			ths = sh_aim_angle(a, p0, way[0]);
			Ls = sh_dist(x0, way[0]);
			seeded = 1;
			for (q = 0; q <= SH_SEED_WAY && seeded; q++)
				seeded = !sh_aim(&k0, q < SH_SEED_WAY ? way[q] : x1, &ths, &Ls, &bs);
		}
		if (chord)
		{
			if (seeded && Ls < L - tol) { th0 = ths; L = Ls; }
			blocked = SH_NONE;
		}
		else if (blocked != SH_NONE)
		{
			/* round the hole the chord's geodesic ran into, the field's
			   geodesic among the others clear of it */
			if (seeded) { seed_th = ths; seed_L = Ls; }
		}
		else if (seeded)
		{
			th0 = ths; L = Ls;
			blocked = SH_NONE;
		}
		else if (bs != SH_NONE)
		{
			/* (the chord's aim did not converge; the field's ran into a hole) */
			th0 = ths; L = Ls;
			blocked = bs;
		}
		else
			blocked = SH_NONE - 1;
		if (blocked == SH_NONE - 1 && !sh_aim_corner(&k0, p1, x1, tol, &th0, &L))
			blocked = SH_NONE;
	}
	if (qaws_pg_stage(pg, 2, 0))
	{
		qaws_shell_curve_destroy(sc);
		return QAWS_STATUS_CANCELLED;
	}
	if (blocked == SH_NONE)
	{
		/* nothing in the way: the geodesic itself */
		double run;
		unsigned int hf, lp;
		k0.r = L;
		st = sh_ray_runs(&k0, th0, tol, 0, sc);
		/* p1 on the domain's edge: the ray's own trace (fitted at tol) may leave just short of it; the ray cut back
		   until it stays on, then a step straight in (u, v) onto p1.
		   shortcut: the step up to about 1e-5 long (f64), the length then not to tol; trace the ray at the aim's accuracy if a caller needs more */
		if (st == QAWS_STATUS_OUT_OF_RANGE)
		{
			qaws_status sh = sh_hit(&k0, th0, &hf, uv, &run, &lp);
			double cut;
			if (sh == QAWS_STATUS_OK)
				run = L;
			if ((sh == QAWS_STATUS_OK || (sh == QAWS_STATUS_OUT_OF_RANGE && lp == SH_NONE)) && L - run <= tol)
				for (cut = tol; cut < 1e-3 * L && st == QAWS_STATUS_OUT_OF_RANGE; cut *= 2)
				{
					k0.r = run - cut;
					st = sh_ray_runs(&k0, th0, tol, 0, sc);
				}
			if (st == QAWS_STATUS_OK && sc->n && sc->face[sc->n - 1] == p1.face)
			{
				double e0[2], e1[2];
				qaws_vec2 pts[2];
				qaws_bezier_desc bd;
				qaws_curve* cv = NULL;
				qaws_surface_curve* sfc = NULL;
				sh_run_ends(sc->c[sc->n - 1], e0, e1);
				pts[0].x = (qaws_scalar)e1[0]; pts[0].y = (qaws_scalar)e1[1]; pts[1] = p1.uv;
				memset(&bd, 0, sizeof bd);
				bd.dimension = QAWS_DIMENSION_2D, bd.degree = 1, bd.control_points = pts, bd.control_point_count = 2;
				if (pts[0].x != pts[1].x || pts[0].y != pts[1].y)
				{
					if ((st = qaws_curve_create_bezier(&cv, &bd)) == QAWS_STATUS_OK
						&& (st = qaws_surface_curve_create_uv(&sfc, a->s[p1.face], cv)) != QAWS_STATUS_OK)
						qaws_curve_destroy(cv);
					if (st == QAWS_STATUS_OK)
						st = sh_curve_push(sc, p1.face, sfc, cv);
				}
			}
		}
	}
	else if (blocked == SH_NONE - 1)
		st = QAWS_STATUS_NUMERICAL_FAILURE;
	else
	{
		/* round the holes: the touching geodesics joined along the rims, the
		   shortest; or another geodesic between the ends, clear of the holes
		   and shorter (on a curved surface, over or round a hole the other
		   way), aimed from a fan of first angles.
		   shortcut: 16 angles at two lengths, not a search of every geodesic */
		double g[2][4], ln[2][4], pl[2][4], th1 = 0, L1, best = 1e300, rl, hit[2], m[2] = { 0, 0 }, half = 0;
		double bt0 = 0, bt1 = 0, bl0 = 0, bl1 = 0, bpa = 0, bpb = 0, fth = seed_th, fL = seed_L;
		int bfwd = 1;
		unsigned int s, w, i0, i1, lp, f = 0, hf = 0, n[2] = { 0, 0 }, other;
		sh_circ* kk[2];
		kk[0] = &k0; kk[1] = &k1;
		for (s = 1; s < 32; s++)
		{
			double tt = th + 2 * SH_PI * ((s % 16) + (s < 16 ? 0 : 0.5)) / 16, LL = sh_dist(x0, x1) * (s < 16 ? 1 : 1.25);
			unsigned int bl;
			if (!sh_aim(&k0, x1, &tt, &LL, &bl) && (fL <= 0 || LL < fL))
			{
				fth = tt; fL = LL;
			}
		}
		k0.r = 4 * sh_dist(x0, x1) + 4 * L;
		if (sh_hit(&k0, th0, &hf, hit, &m[0], &lp) != QAWS_STATUS_OUT_OF_RANGE || lp != blocked)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		else if (p0.face == hf && p1.face == hf)
		{
			/* both ends on the holes' face: the graph of touching geodesics */
			double u0[2], u1[2];
			u0[0] = p0.uv.x; u0[1] = p0.uv.y; u1[0] = p1.uv.x; u1[1] = p1.uv.y;
			st = sh_hole_path(a, hf, u0, u1, blocked, fth, fL, tol, sc);
		}
		else
		{
			/* an end on another face: the rays from it grazing the one hole on
			   either side (bisection between hitting and passing it), from
			   the aimed one where it was stopped and from p1 the geodesic to
			   that point of the rim; no further than to the hole and half
			   round it (a ray passing it must not come back round to it).
			   shortcut: one hole between the ends */
			sh_trim const* t = &a->tr[hf];
			qaws_vec3 xh = sh_pos3(a, hf, hit);
			sh_rim_runs(a, hf, blocked, 0, (double)(t->lfirst[blocked + 1] - t->lfirst[blocked]), 1, NULL, &half);
			half *= 0.5;
			th1 = sh_aim_angle(a, p1, xh);
			L1 = sh_dist(x1, xh);
			uv[0] = p1.uv.x; uv[1] = p1.uv.y;
			if (p1.face == hf) qaws_internal_sg_reach(&th1, &L1, uv, hit, &a->c[hf]);
			k1.r = k0.r;
			if (sh_hit(&k1, th1, &f, hit, &m[1], &lp) != QAWS_STATUS_OUT_OF_RANGE || lp != blocked)
				st = QAWS_STATUS_NUMERICAL_FAILURE;
			for (s = 0; s < 2 && st == QAWS_STATUS_OK; s++)
			{
				if (kk[s]->c.face == hf)
				{
					uv[0] = kk[s]->c.uv.x; uv[1] = kk[s]->c.uv.y;
					n[s] = sh_tangents(a, hf, uv, blocked, pl[s], g[s], ln[s], &other);
				}
				else
					for (w = 0; w < 2; w++)
					{
						double e[2];
						int c;
						if (sh_graze(kk[s], s ? th1 : th0, w ? -1 : 1, m[s] + half, blocked, &g[s][n[s]], &ln[s][n[s]], &f, e))
						{
							sh_trim_place(&a->tr[f], e, &c, &pl[s][n[s]]);
							if (c == (int)blocked) n[s]++;
						}
					}
			}
			for (i0 = 0; i0 < n[0]; i0++)
				for (i1 = 0; i1 < n[1]; i1++)
					/* a pairing of the two ends' touching geodesics, joined either way round */
					for (w = 0; w < 2; w++)
						if (sh_rim_runs(a, hf, blocked, pl[0][i0], pl[1][i1], (int)w, NULL, &rl) == QAWS_STATUS_OK && ln[0][i0] + rl + ln[1][i1] < best)
						{
							best = ln[0][i0] + rl + ln[1][i1];
							bt0 = g[0][i0]; bt1 = g[1][i1]; bl0 = ln[0][i0]; bl1 = ln[1][i1]; bpa = pl[0][i0]; bpb = pl[1][i1]; bfwd = (int)w;
						}
			if (st == QAWS_STATUS_OK && fL > 0 && fL < best)
			{
				k0.r = fL;
				st = sh_ray_runs(&k0, fth, tol, 0, sc);
			}
			else if (st == QAWS_STATUS_OK && best < 1e300)
			{
				double e[2], dl, u[2];
				/* (the trace may meet the rim a hair before the touching length) */
				k0.r = bl0; k1.r = bl1;
				if (p0.face != hf && sh_hit(&k0, bt0, &f, e, &dl, &lp) == QAWS_STATUS_OUT_OF_RANGE) k0.r = dl;
				if (p1.face != hf && sh_hit(&k1, bt1, &f, e, &dl, &lp) == QAWS_STATUS_OUT_OF_RANGE) k1.r = dl;
				u[0] = p0.uv.x; u[1] = p0.uv.y;
				st = p0.face == hf ? sh_touch_runs(a, hf, u, bt0, bl0, tol, 0, sc) : sh_ray_runs(&k0, bt0, tol, 0, sc);
				if (st == QAWS_STATUS_OK) st = sh_rim_runs(a, hf, blocked, bpa, bpb, bfwd, sc, &rl);
				u[0] = p1.uv.x; u[1] = p1.uv.y;
				if (st == QAWS_STATUS_OK) st = p1.face == hf ? sh_touch_runs(a, hf, u, bt1, bl1, tol, 1, sc) : sh_ray_runs(&k1, bt1, tol, 1, sc);
			}
			else if (st == QAWS_STATUS_OK)
				st = QAWS_STATUS_NUMERICAL_FAILURE;
		}
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_curve_destroy(sc);
		return st;
	}
	*out_curve = sc;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_curve_create_shortest_path(qaws_shell_curve** out_curve, qaws_shell_atlas const* a, qaws_shell_point p0, qaws_shell_point p1,
	qaws_scalar tolerance, qaws_progress const* progress)
{
	static char const* const names[3] = { "aim", "seed", "path" };
	qaws_pg pg;
	qaws_status st;
	qaws_pg_init(&pg, progress, names, 3);
	st = sh_shortest(out_curve, a, p0, p1, tolerance, &pg);
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	return st;
}

/* ------------------------------------------------------------------------ */
/*  Sampling and meshing                                                    */
/* ------------------------------------------------------------------------ */

qaws_status qaws_shell_region_sample(qaws_shell_point* out_points, qaws_vec3* out_xyz, qaws_shell_region const* region,
	unsigned int count, qaws_surface_sample_desc const* desc)
{
	unsigned int f, nf, given = 0, at = 0;
	double total = 0, *area;
	unsigned int* share;
	qaws_status st = QAWS_STATUS_OK;
	if (!region)
		return QAWS_STATUS_INVALID_ARGUMENT;
	nf = region->a->nf;
	area = (double*)qaws_internal_zalloc(nf, sizeof(double));
	share = (unsigned int*)qaws_internal_zalloc(nf, sizeof(unsigned int));
	if (!area || !share)
	{
		qaws_internal_free(area); qaws_internal_free(share);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (f = 0; f < nf; f++)
		if (region->f[f])
		{
			qaws_scalar x = 0;
			qaws_surface_region_get_area(&x, region->f[f]);
			area[f] = (double)x > 0 ? (double)x : 0;
			total += area[f];
		}
	if (!(total > 0))
	{
		qaws_internal_free(area); qaws_internal_free(share);
		return count ? QAWS_STATUS_INVALID_ARGUMENT : QAWS_STATUS_OK;
	}
	/* the count shared by area, the remainders to the largest fractions */
	for (f = 0; f < nf; f++)
	{
		share[f] = (unsigned int)floor(count * area[f] / total);
		given += share[f];
	}
	while (given < count)
	{
		unsigned int bf = 0;
		double bfrac = -1;
		for (f = 0; f < nf; f++)
		{
			double fr = count * area[f] / total - share[f];
			if (area[f] > 0 && fr > bfrac) { bfrac = fr; bf = f; }
		}
		share[bf]++;
		given++;
	}
	for (f = 0; f < nf && st == QAWS_STATUS_OK; f++)
	{
		qaws_surface_sample_desc d;
		qaws_vec2* uv;
		unsigned int i;
		if (!share[f])
			continue;
		if (desc) d = *desc; else memset(&d, 0, sizeof(d));
		d.seed += 0x9E3779B97F4A7C15ull * f;
		/* (each face's call: the cancel only, its stages start over per face) */
		d.progress.report = NULL;
		uv = (qaws_vec2*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec2), (share[f])));
		if (!uv)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		st = qaws_surface_region_sample(uv, out_xyz ? out_xyz + at : NULL, region->f[f], share[f], &d);
		for (i = 0; i < share[f] && out_points && st == QAWS_STATUS_OK; i++)
		{
			out_points[at + i].face = f;
			out_points[at + i].uv = uv[i];
		}
		qaws_internal_free(uv);
		at += share[f];
	}
	qaws_internal_free(area); qaws_internal_free(share);
	return st;
}

struct qaws_shell_mesh
{
	qaws_shell_point* vp;
	qaws_vec3* vx;
	unsigned int nv, capv, capx;
	unsigned int* tri;
	unsigned int* tface;           /* per triangle: its face */
	unsigned int nt, capt, captf;
};

void qaws_shell_mesh_destroy(qaws_shell_mesh* mesh)
{
	if (!mesh)
		return;
	qaws_internal_free(mesh->vp); qaws_internal_free(mesh->vx); qaws_internal_free(mesh->tri); qaws_internal_free(mesh->tface);
	qaws_internal_free(mesh);
}

unsigned int qaws_shell_mesh_get_vertex_count(qaws_shell_mesh const* mesh) { return mesh ? mesh->nv : 0; }
unsigned int qaws_shell_mesh_get_triangle_count(qaws_shell_mesh const* mesh) { return mesh ? mesh->nt : 0; }

qaws_status qaws_shell_mesh_get_vertex(qaws_shell_point* out_point, qaws_vec3* out_xyz, qaws_shell_mesh const* mesh, unsigned int index)
{
	if (!mesh || index >= mesh->nv)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_point) *out_point = mesh->vp[index];
	if (out_xyz) *out_xyz = mesh->vx[index];
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_mesh_get_triangle(unsigned int out_vertices[3], qaws_shell_mesh const* mesh, unsigned int index)
{
	if (!mesh || index >= mesh->nt || !out_vertices)
		return QAWS_STATUS_INVALID_ARGUMENT;
	memcpy(out_vertices, mesh->tri + 3 * index, sizeof(unsigned int) * 3);
	return QAWS_STATUS_OK;
}

unsigned int qaws_shell_mesh_get_triangle_face(qaws_shell_mesh const* mesh, unsigned int index)
{
	return mesh && index < mesh->nt ? mesh->tface[index] : 0xFFFFFFFFu;
}

static int sm_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	void* g;
	unsigned int nc;
	if (need <= *cap)
		return 1;
	nc = qaws_internal_grow(*cap, need, 256);
	if (!nc)
		return 0;
	g = qaws_internal_realloc(*p, qaws_internal_mul2(size, nc));
	if (!g)
		return 0;
	*p = g;
	*cap = nc;
	return 1;
}

static int sm_add_tri(qaws_shell_mesh* m, unsigned int a, unsigned int b, unsigned int c, unsigned int face)
{
	if (!sm_grow((void**)&m->tri, &m->capt, qaws_internal_mul2(3, (size_t)m->nt + 1), sizeof(unsigned int)) || !sm_grow((void**)&m->tface, &m->captf, (size_t)m->nt + 1, sizeof(unsigned int)))
		return 0;
	m->tri[3 * m->nt] = a; m->tri[3 * m->nt + 1] = b; m->tri[3 * m->nt + 2] = c;
	m->tface[m->nt] = face;
	m->nt++;
	return 1;
}

static double shr_d3(qaws_vec3 a, qaws_vec3 b)
{
	double dx = (double)a.x - b.x, dy = (double)a.y - b.y, dz = (double)a.z - b.z;
	return sqrt(dx * dx + dy * dy + dz * dz);
}

qaws_status qaws_shell_region_triangulate(qaws_shell_mesh** out_mesh, qaws_shell_region const* region, qaws_surface_mesh_desc const* desc)
{
	qaws_shell_mesh* m;
	qaws_surface_mesh_desc d;
	unsigned int f, nf, i, j, k, nb = 0, capb = 0, *bnd = NULL;      /* boundary edges: face, a, b */
	unsigned char* own = NULL;
	double L, weld, near_line;
	qaws_status st = QAWS_STATUS_OK;
	if (!region || !out_mesh)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_mesh = NULL;
	nf = region->a->nf;
	if (desc) d = *desc; else memset(&d, 0, sizeof(d));
	/* (one stage per call: the faces' meshes poll the cancel, their reports not passed on) */
	d.progress.report = NULL;
	L = (double)d.edge_length;
	if (!(L > 0))
	{
		qaws_scalar A = 0;
		qaws_shell_region_get_area(&A, region);
		L = sqrt((double)A) / 30;
		d.edge_length = (qaws_scalar)L;
	}
	if (!(L > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	/* (vertices met from two faces agree to the rounding of their (u, v)) */
	weld = (sizeof(qaws_scalar) == 4 ? 1e-3 : 1e-6) * L;
	near_line = 2 * (d.tolerance > 0 ? (double)d.tolerance : L / 100) + weld;
	m = (qaws_shell_mesh*)qaws_internal_zalloc(1, sizeof(*m));
	if (!m)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (f = 0; f < nf && st == QAWS_STATUS_OK; f++)
	{
		qaws_mesh_2d* mm = NULL;
		unsigned int nvf, *map;
		if (!region->f[f])
			continue;
		if ((st = qaws_surface_region_triangulate(&mm, region->f[f], &d)) != QAWS_STATUS_OK)
			break;
		nvf = qaws_mesh_2d_get_vertex_count(mm);
		map = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (nvf + 1)));
		if (!map)
		{
			qaws_mesh_2d_destroy(mm);
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			break;
		}
		for (i = 0; i < nvf && st == QAWS_STATUS_OK; i++)
		{
			/* the vertex, welded to one in space within the weld */
			qaws_vec2 q = qaws_mesh_2d_get_vertex(mm, i);
			qaws_surface_eval_result r;
			double uv[2];
			uv[0] = q.x; uv[1] = q.y;
			memset(&r, 0, sizeof(r));
			sh_point(&region->a->c[f], uv, QAWS_SURFACE_EVAL_POSITION, &r);
			for (j = 0; j < m->nv && shr_d3(m->vx[j], r.position) > weld; j++) {}
			if (j == m->nv)
			{
				if (!sm_grow((void**)&m->vp, &m->capv, (size_t)m->nv + 1, sizeof(qaws_shell_point)) ||
					!sm_grow((void**)&m->vx, &m->capx, (size_t)m->nv + 1, sizeof(qaws_vec3)))
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				m->vp[m->nv].face = f; m->vp[m->nv].uv = q;
				m->vx[m->nv] = r.position;
				m->nv++;
			}
			map[i] = j;
		}
		for (i = 0; i < qaws_mesh_2d_get_triangle_count(mm) && st == QAWS_STATUS_OK; i++)
		{
			unsigned int t[3];
			qaws_mesh_2d_get_triangle(t, mm, i);
			if (!sm_add_tri(m, map[t[0]], map[t[1]], map[t[2]], f))
				st = QAWS_STATUS_ALLOCATION_FAILURE;
		}
		for (i = 0; i < qaws_mesh_2d_get_boundary_edge_count(mm) && st == QAWS_STATUS_OK; i++)
		{
			unsigned int e[2];
			qaws_mesh_2d_get_boundary_edge(e, mm, i);
			if (!sm_grow((void**)&bnd, &capb, qaws_internal_mul2(3, (size_t)nb + 1), sizeof(unsigned int)))
			{
				st = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			bnd[3 * nb] = f; bnd[3 * nb + 1] = map[e[0]]; bnd[3 * nb + 2] = map[e[1]];
			nb++;
		}
		qaws_internal_free(map);
		qaws_mesh_2d_destroy(mm);
	}
	/* the T-junctions where faces meet: each face's boundary edge split at
	   the other faces' boundary vertices lying on it (the triangle on it
	   fanned from its far vertex) */
	own = st == QAWS_STATUS_OK ? (unsigned char*)qaws_internal_zalloc(m->nv + 1, 1) : NULL;
	if (st == QAWS_STATUS_OK && !own)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (f = 0; f < nf && st == QAWS_STATUS_OK; f++)
	{
		if (!region->f[f])
			continue;
		memset(own, 0, m->nv);
		for (k = 0; k < nb; k++)
			if (bnd[3 * k] == f) { own[bnd[3 * k + 1]] = 1; own[bnd[3 * k + 2]] = 1; }
		for (k = 0; k < nb && st == QAWS_STATUS_OK; k++)
		{
			unsigned int a = bnd[3 * k + 1], b = bnd[3 * k + 2], n = 0, ws[256], t;
			double ts[256], ex, ey, ez, ee;
			if (bnd[3 * k] != f)
				continue;
			ex = (double)m->vx[b].x - m->vx[a].x; ey = (double)m->vx[b].y - m->vx[a].y; ez = (double)m->vx[b].z - m->vx[a].z;
			ee = ex * ex + ey * ey + ez * ez;
			if (!(ee > 0))
				continue;
			for (j = 0; j < nb && n < 256; j++)
			{
				unsigned int q, w;
				if (bnd[3 * j] == f)
					continue;
				for (q = 1; q <= 2 && n < 256; q++)
				{
					double s, px, py, pz;
					unsigned int r2;
					w = bnd[3 * j + q];
					if (own[w])
						continue;
					px = (double)m->vx[w].x - m->vx[a].x; py = (double)m->vx[w].y - m->vx[a].y; pz = (double)m->vx[w].z - m->vx[a].z;
					s = (px * ex + py * ey + pz * ez) / ee;
					if (!(s > 1e-9 && s < 1 - 1e-9))
						continue;
					px -= s * ex; py -= s * ey; pz -= s * ez;
					if (sqrt(px * px + py * py + pz * pz) > near_line)
						continue;
					for (r2 = 0; r2 < n && ws[r2] != w; r2++) {}
					if (r2 < n)
						continue;
					ws[n] = w; ts[n] = s; n++;
				}
			}
			if (!n)
				continue;
			/* in order along the edge */
			for (i = 1; i < n; i++)
				for (j = i; j > 0 && ts[j - 1] > ts[j]; j--)
				{
					double x = ts[j];
					unsigned int y = ws[j];
					ts[j] = ts[j - 1]; ws[j] = ws[j - 1]; ts[j - 1] = x; ws[j - 1] = y;
				}
			/* the triangle with the directed edge a -> b */
			for (t = 0; t < m->nt; t++)
			{
				unsigned int* v = m->tri + 3 * t, e2;
				for (e2 = 0; e2 < 3 && !(v[e2] == a && v[(e2 + 1) % 3] == b); e2++) {}
				if (e2 < 3)
				{
					unsigned int c = v[(e2 + 2) % 3], prev;
					v[0] = a; v[1] = ws[0]; v[2] = c;
					prev = ws[0];
					for (i = 1; i < n && st == QAWS_STATUS_OK; i++)
					{
						if (!sm_add_tri(m, prev, ws[i], c, f))
							st = QAWS_STATUS_ALLOCATION_FAILURE;
						prev = ws[i];
					}
					if (st == QAWS_STATUS_OK && !sm_add_tri(m, prev, b, c, f))
						st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
			}
			for (i = 0; i < n; i++) own[ws[i]] = 1;
		}
	}
	qaws_internal_free(own);
	qaws_internal_free(bnd);
	if (st != QAWS_STATUS_OK)
	{
		qaws_shell_mesh_destroy(m);
		return st;
	}
	*out_mesh = m;
	return QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Offsets                                                                 */
/* ------------------------------------------------------------------------ */

/* the front of the offset k from th 0 to 1, its runs pushed: the faces met
   at 32 places, a run per stretch on one face (its ends where the front
   leaves a face, by bisection), fitted as the circle's runs are */
static qaws_status sh_front_runs(sh_circ const* k, double tol, qaws_shell_curve* sc)
{
	enum { N = 32 };
	unsigned int fa[N + 1], i, j, f;
	double th[N + 1], p[2];
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i <= N && st == QAWS_STATUS_OK; i++)
	{
		th[i] = (double)i / N;
		st = sh_circ_at(k, th[i], &fa[i], p);
	}
	for (i = 0; i <= N && st == QAWS_STATUS_OK; i = j + 1)
	{
		double ta = 0, tb = 0, ea[2], eb[2];
		qaws_curve* cv = NULL;
		qaws_surface_curve* c = NULL;
		f = fa[i];
		for (j = i; j + 1 <= N && fa[j + 1] == f; j++) {}
		if (i == 0)
		{
			ta = 0;
			st = sh_circ_at(k, 0, &f, ea);
		}
		else
			st = sh_circ_edge(k, f, th[i], th[i - 1], &ta, ea);
		if (st == QAWS_STATUS_OK)
		{
			if (j == N)
			{
				unsigned int g;
				tb = 1;
				st = sh_circ_at(k, 1, &g, eb);
			}
			else
				st = sh_circ_edge(k, f, th[j], th[j + 1], &tb, eb);
		}
		if (st == QAWS_STATUS_OK && !(tb > ta))
			continue;
		if (st == QAWS_STATUS_OK)
			st = sh_fit_run(k, f, ta, tb, ea, eb, tol, &cv);
		if (st == QAWS_STATUS_OK)
			st = qaws_surface_curve_create_uv(&c, k->a->s[f], cv);
		if (st == QAWS_STATUS_OK)
			st = sh_curve_push(sc, f, c, cv);
		else
			qaws_curve_destroy(cv);
	}
	return st;
}

/* a shell curve's runs pushed onto sc, forwards or backwards */
static qaws_status sh_push_runs(qaws_shell_curve* sc, qaws_shell_curve const* from, int backwards)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < from->n && st == QAWS_STATUS_OK; i++)
	{
		unsigned int q = backwards ? from->n - 1 - i : i;
		qaws_curve* cv = NULL;
		qaws_surface_curve* c = NULL;
		qaws_curve const* uv = qaws_surface_curve_get_uv(from->c[q]);
		if (backwards)
			st = qaws_curve_reverse(&cv, uv);
		else
		{
			qaws_range rg = qaws_curve_get_parameter_range(uv);
			st = qaws_curve_extract(&cv, uv, rg.min_value, rg.max_value);
		}
		if (st == QAWS_STATUS_OK && (st = qaws_surface_curve_create_uv(&c, sc->a->s[from->face[q]], cv)) == QAWS_STATUS_OK)
			st = sh_curve_push(sc, from->face[q], c, cv);
		else
			qaws_curve_destroy(cv);
	}
	return st;
}

/* the shell ray along the base curve's conormal at s on face f */
static qaws_status sh_conormal_ray(qaws_shell_atlas const* a, unsigned int f, qaws_curve const* base, double s, double side, double d,
	double tol, qaws_shell_curve** out)
{
	double y[4];
	qaws_shell_point p;
	qaws_vec2 dir;
	qaws_range rg = qaws_curve_get_parameter_range(base);
	unsigned int tries;
	qaws_status st = QAWS_STATUS_OK;
	/* (a start on a shared side, rounded off the face, is retried a hair
	   inside the piece) */
	for (tries = 0; tries < 3; tries++)
	{
		double nudge = tries ? (tries == 1 ? 1e-7 : 1e-5) * ((double)rg.max_value - rg.min_value) : 0;
		double t = s + (s > 0.5 * ((double)rg.min_value + rg.max_value) ? -nudge : nudge);
		if ((st = qaws_internal_sg_conormal(y, base, t, side, &a->c[f])) != QAWS_STATUS_OK)
			return st;
		p.face = f; p.uv.x = (qaws_scalar)y[0]; p.uv.y = (qaws_scalar)y[1];
		dir.x = (qaws_scalar)y[2]; dir.y = (qaws_scalar)y[3];
		if ((st = qaws_shell_curve_create_geodesic_ray(out, a, p, dir, (qaws_scalar)d, (qaws_scalar)tol)) != QAWS_STATUS_OUT_OF_RANGE)
			break;
	}
	return st;
}

/* a curve of a face's region along a shared side or a seam's cut: not the
   region's boundary on the shell */
static int sh_not_boundary(qaws_shell_atlas const* a, unsigned int f, qaws_curve const* cv)
{
	qaws_range rg = qaws_curve_get_parameter_range(cv);
	qaws_internal_sg_ctx const* c = &a->c[f];
	unsigned int i, on = 0, cut = 0;
	for (i = 1; i <= 3; i++)
	{
		qaws_eval_result_2d e;
		double uv[2], w;
		qaws_curve_evaluate_2d(&e, cv, rg.min_value + (rg.max_value - rg.min_value) * (qaws_scalar)(0.25 * i), QAWS_EVAL_FLAG_POSITION);
		uv[0] = e.position.x; uv[1] = e.position.y;
		on += sh_on_shared(a, f, uv) != 0;
		if (c->pu > 0) { w = (uv[0] - c->u0) / c->pu; cut += fabs(w - floor(w + 0.5)) < 1e-9; }
		if (c->pv > 0) { w = (uv[1] - c->v0) / c->pv; cut += fabs(w - floor(w + 0.5)) < 1e-9; }
	}
	return on == 3 || cut >= 3;
}

static qaws_status sh_unite_into(qaws_shell_region** acc, qaws_shell_region* g)
{
	qaws_shell_region* u = NULL;
	qaws_status st;
	if (!*acc)
	{
		*acc = g;
		return QAWS_STATUS_OK;
	}
	st = qaws_shell_region_clip(&u, *acc, g, QAWS_CLIP_UNION, NULL);
	qaws_shell_region_destroy(g);
	if (st != QAWS_STATUS_OK)
		return st;
	qaws_shell_region_destroy(*acc);
	*acc = u;
	return QAWS_STATUS_OK;
}

qaws_status qaws_shell_region_offset(qaws_shell_region** out_region, qaws_shell_region const* region, qaws_scalar distance, qaws_scalar tolerance,
	qaws_progress const* progress)
{
	qaws_shell_atlas const* a;
	qaws_shell_region *acc = NULL, *keep = NULL;
	double d, tol, side;
	unsigned int f, i, j;
	qaws_status st = QAWS_STATUS_OK;
	static char const* const names[2] = { "pieces", "result" };
	qaws_pg pg;
	if (!region || !out_region || !(distance != 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_region = NULL;
	qaws_pg_init(&pg, progress, names, 2);
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	a = region->a;
	d = fabs((double)distance);
	side = distance > 0 ? -1 : 1;           /* the region on the boundary's left: out to its right */
	for (f = 0; f < a->nf && st == QAWS_STATUS_OK; f++)
	{
		unsigned int np;
		if (!region->f[f])
			continue;
		tol = tolerance > 0 ? (double)tolerance * a->c[f].diag : a->c[f].tol;
		np = qaws_surface_region_get_path_count(region->f[f]);
		for (i = 0; i < np && st == QAWS_STATUS_OK; i++)
		{
			qaws_path_2d p;
			if ((st = qaws_surface_region_get_path(&p, region->f[f], i)) != QAWS_STATUS_OK)
				break;
			for (j = 0; j < p.curve_count && st == QAWS_STATUS_OK; j++)
			{
				qaws_curve const* cv = p.curves[j];
				qaws_range rg = qaws_curve_get_parameter_range(cv);
				sh_circ k;
				qaws_shell_curve *loop = NULL, *r0 = NULL, *r1 = NULL;
				qaws_shell_region* g = NULL;
				qaws_eval_result_2d e;
				if (qaws_pg_chunk(&pg, pg.done + 1))
				{
					st = QAWS_STATUS_CANCELLED;
					break;
				}
				if (sh_not_boundary(a, f, cv))
					continue;
				if (p.curve_count == 1)
				{
					/* a closed piece: its front alone bounds the result (grown:
					   united; shrunk: met), no strip with a slit */
					qaws_shell_curve* front = sh_curve_new(a);
					memset(&k, 0, sizeof(k));
					k.a = a; k.c.face = f; k.r = d; k.base = cv; k.s0 = (double)rg.min_value; k.s1 = (double)rg.max_value; k.side = side;
					if (!front)
					{
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						break;
					}
					if ((st = sh_front_runs(&k, tol, front)) == QAWS_STATUS_OK)
					{
						front->closed = 1;
						st = qaws_shell_region_create(&g, a, (qaws_shell_curve const* const*)&front, 1);
					}
					qaws_shell_curve_destroy(front);
					if (st == QAWS_STATUS_OK && side < 0)
						st = sh_unite_into(&acc, g);
					else if (st == QAWS_STATUS_OK && !keep)
						keep = g;
					else if (st == QAWS_STATUS_OK)
					{
						qaws_shell_region* m2 = NULL;
						st = qaws_shell_region_clip(&m2, keep, g, QAWS_CLIP_INTERSECTION, NULL);
						qaws_shell_region_destroy(g);
						if (st == QAWS_STATUS_OK)
						{
							qaws_shell_region_destroy(keep);
							keep = m2;
						}
					}
					continue;
				}
				/* the strip between the piece and its front: the piece back,
				   the conormal ray out at its start, the front, the ray back
				   at its end (counter-clockwise when growing; turned round
				   when shrinking) */
				memset(&k, 0, sizeof(k));
				k.a = a; k.c.face = f; k.r = d; k.base = cv; k.s0 = (double)rg.min_value; k.s1 = (double)rg.max_value; k.side = side;
				{
					/* (an end on a shared side pulled a hair back along the piece: a
					   front started on the side rounds off the face; the disk at
					   the join covers the hair) */
					qaws_eval_result_2d e2;
					double q[2], hair = 10 * SH_EDGE_NEAR * (k.s1 - k.s0);
					qaws_curve_evaluate_2d(&e2, cv, rg.min_value, QAWS_EVAL_FLAG_POSITION);
					q[0] = e2.position.x; q[1] = e2.position.y;
					if (sh_on_shared(a, f, q)) k.s0 += hair;
					qaws_curve_evaluate_2d(&e2, cv, rg.max_value, QAWS_EVAL_FLAG_POSITION);
					q[0] = e2.position.x; q[1] = e2.position.y;
					if (sh_on_shared(a, f, q)) k.s1 -= hair;
				}
				loop = sh_curve_new(a);
				if (!loop)
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				{
					qaws_curve* rev = NULL;
					qaws_surface_curve* c = NULL;
					qaws_curve* part = NULL;
					if ((st = qaws_curve_extract(&part, cv, (qaws_scalar)k.s0, (qaws_scalar)k.s1)) == QAWS_STATUS_OK)
						st = qaws_curve_reverse(&rev, part);
					qaws_curve_destroy(part);
					if (st == QAWS_STATUS_OK && (st = qaws_surface_curve_create_uv(&c, a->s[f], rev)) == QAWS_STATUS_OK)
						st = sh_curve_push(loop, f, c, rev);
					else
						qaws_curve_destroy(rev);
				}
				if (st == QAWS_STATUS_OK) st = sh_conormal_ray(a, f, cv, k.s0, side, d, tol, &r0);
				if (st == QAWS_STATUS_OK) st = sh_push_runs(loop, r0, 0);
				if (st == QAWS_STATUS_OK) st = sh_front_runs(&k, tol, loop);
				if (st == QAWS_STATUS_OK) st = sh_conormal_ray(a, f, cv, k.s1, side, d, tol, &r1);
				if (st == QAWS_STATUS_OK) st = sh_push_runs(loop, r1, 1);
				qaws_shell_curve_destroy(r0);
				qaws_shell_curve_destroy(r1);
				if (st == QAWS_STATUS_OK)
				{
					loop->closed = 1;
					if (side > 0)
					{
						/* shrinking: the same loop the other way round */
						qaws_shell_curve* back = sh_curve_new(a);
						if (!back)
							st = QAWS_STATUS_ALLOCATION_FAILURE;
						else if ((st = sh_push_runs(back, loop, 1)) == QAWS_STATUS_OK)
						{
							back->closed = 1;
							qaws_shell_curve_destroy(loop);
							loop = back;
						}
						else
							qaws_shell_curve_destroy(back);
					}
				}
				if (st == QAWS_STATUS_OK)
					st = qaws_shell_region_create(&g, a, (qaws_shell_curve const* const*)&loop, 1);
				qaws_shell_curve_destroy(loop);
				if (st == QAWS_STATUS_OK)
					st = sh_unite_into(&acc, g);
				/* the join at the piece's start: a disk of the distance (round
				   joins; inside a corner it adds nothing) */
				qaws_curve_evaluate_2d(&e, cv, rg.min_value, QAWS_EVAL_FLAG_POSITION);
				if (st == QAWS_STATUS_OK)
				{
					qaws_shell_point c;
					c.face = f; c.uv = e.position;
					g = NULL;
					if ((st = sh_disk(&g, a, c, (qaws_scalar)d, tolerance, &pg)) == QAWS_STATUS_OK)
						st = sh_unite_into(&acc, g);
				}
			}
		}
	}
	/* shortcut: the Booleans poll only at the stage's start, poll inside qaws_shell_region_clip if large regions cancel late */
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, 0))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK && (acc || keep))
	{
		/* grown: the region with the strips, disks and closed fronts; shrunk:
		   the region within the closed fronts, less the strips and disks */
		qaws_shell_region *r = NULL, *base = NULL;
		if (side < 0)
			st = qaws_shell_region_clip(&r, region, acc, QAWS_CLIP_UNION, NULL);
		else
		{
			if (keep)
				st = qaws_shell_region_clip(&base, region, keep, QAWS_CLIP_INTERSECTION, NULL);
			if (st == QAWS_STATUS_OK && acc)
				st = qaws_shell_region_clip(&r, base ? base : region, acc, QAWS_CLIP_DIFFERENCE, NULL);
			else if (st == QAWS_STATUS_OK)
			{
				r = base;
				base = NULL;
			}
		}
		qaws_shell_region_destroy(base);
		if (st == QAWS_STATUS_OK)
			*out_region = r;
		else
			qaws_shell_region_destroy(r);
	}
	else if (st == QAWS_STATUS_OK)
		st = QAWS_STATUS_INVALID_ARGUMENT;
	qaws_shell_region_destroy(acc);
	qaws_shell_region_destroy(keep);
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	return st;
}
