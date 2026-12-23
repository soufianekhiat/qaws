/*
 * Straight and curved skeletons (see qaws_skeleton.h).
 *
 *   1. region: the paths united under the fill rule (qaws_clip): outer loops
 *      counter-clockwise, holes clockwise, the interior on the left
 *   2. supports: every edge's moving carrier. A line is n . p = d + w t (n
 *      its inward normal); a circular arc is |p - m| = r0 - s w t, s = +1
 *      when the region is inside the circle (it shrinks), -1 outside (it
 *      grows). Over (x, y, t) a line is a plane and a circle a cone.
 *   3. corners: the wavefront's vertices in circular lists. Between two
 *      lines, or two supports that stay tangent (a smooth joint), a corner
 *      moves at a constant velocity; otherwise along a conic, one of the two
 *      crossings of its supports (its branch).
 *   4. events, in a heap by time:
 *        - a corner meets a support (its neighbour's, or any, when reflex):
 *          three supports at one point. The differences of two cones are
 *          planes, so this is a linear system and one quadratic in t (cones
 *          of different speeds: quadrics, one quartic).
 *        - two supports touch (a circle with a line or a circle): squeeze
 *        - a reflex corner's angle reaches sigma, or its supports turn
 *          tangent: it splices, opening a circle that grows from its point
 *          (sigma = pi everywhere: the medial axis)
 *        - a circle shrinks to its centre
 *   5. the generalised intersection event at each point (Kelly and Wonka):
 *      the corners there and the edges through it make chains; a chain's
 *      inner edges end (an arc whose ends meet round the circle closes into a
 *      loop of its own: a bubble); chains sorted by angle are joined; corners
 *      between coincident opposite supports run along them (spikes)
 *   6. faces: each support's arcs walked from its edge's end back to its start
 */

#include "qaws_platform.h"
#include "qaws_skeleton.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_inspect_intersect.h"
#include "qaws_arc.h"
#include "qaws_bezier.h"
#include "qaws_nurbs.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_kinds.h"
#include "internal/qaws_internal_progress.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define SK_NONE 0xFFFFFFFFu
#if QAWS_SCALAR_IS_FLOAT
#define SK_TOL_REL 1e-6          /* default tolerance, of the extent: the input's float rounding */
#else
#define SK_TOL_REL 1e-9          /* default tolerance, of the extent */
#endif
#define SK_PI 3.14159265358979323846

#define SK_LINE 0
#define SK_CIRCLE 1

typedef struct sk_sup
{
	int kind;
	double n[2], d;             /* line: n . p = d + w t */
	double m[2], r0;            /* circle: |p - m| = r0 - s w t */
	int s;
	double w;                   /* speed */
	unsigned int na, nb;        /* the input edge's nodes; a splice circle: its centre's, twice */
	double start[2];            /* the input edge's start, in full precision */
	double a0, sweep;           /* an input arc: start angle and signed sweep; a line of a medial axis: 0, its length */
	unsigned int path, curve, span;
	int input;                  /* an input edge (2: fitted to a free-form curve) */
} sk_sup;

#define SK_LINEAR 0              /* p + v (t - t0) */
#define SK_CONIC 1               /* a crossing of its supports */

/* a splitting corner's earliest meetings with the supports ahead of it,
   queued one at a time (all of them would fill the queue with stale ones) */
#define SK_CANDS 8
typedef struct sk_cand
{
	double t, p[2];
} sk_cand;

/* a support's earliest touchings with the others, kept and queued one at a
   time like a splitting corner's meetings (an event carries 1 + its index) */
typedef struct sk_touch
{
	double t, p[2];
	unsigned int b;
} sk_touch;

typedef struct sk_touches
{
	sk_touch v[SK_CANDS];
	unsigned int n, i;          /* how many, the one queued */
	unsigned int from, upto;    /* the supports looked at */
	int more;                   /* later ones not kept */
} sk_touches;

typedef struct sk_corner
{
	int kind;
	double p[2], t0, v[2];
	int branch;
	double tend;                /* conic: when its supports turn tangent */
	unsigned int in, out;       /* the supports of the edges before and after */
	unsigned int prev, next;
	unsigned int node;          /* where it started */
	int alive, smooth, fake;    /* fake: a loop of one circle, the corner a marker */
	int initial;                /* one of the input's corners */
	sk_cand cand[SK_CANDS];     /* the next meetings with supports ahead, by time */
	unsigned int ncand, icand;  /* how many, the one queued */
	int more;                   /* later ones not kept: found again when these run out */
	unsigned int greg, gedge;   /* its own and its out edge's grid entries now */
	double gexp;                /* until when they hold */
} sk_corner;

#define SK_EV_CORNER 0           /* the corner meets a support */
#define SK_EV_SPLICE 1           /* the reflex corner opens a circle */
#define SK_EV_SQUEEZE 2          /* supports a and b touch */
#define SK_EV_TANGENT 3          /* a convex corner's supports turn tangent */

typedef struct sk_event
{
	double t, p[2];
	unsigned int kind, corner, a, b;
	unsigned int seq;
} sk_event;

typedef struct sk_ilist
{
	unsigned int* v;
	unsigned int n, cap;
} sk_ilist;

typedef struct sk_gexp
{
	double t;
	unsigned int i;
} sk_gexp;

/* an arc's path */
#define SK_GEO_LINE 0
#define SK_GEO_CONIC 1
#define SK_GEO_CIRCLE 2
#define SK_GEO_FEET 3            /* the bisector of two supports, run by where its discs touch the first */

typedef struct sk_geo
{
	int kind;
	unsigned int in, out;       /* conic: the supports, the branch, the times */
	int branch;
	double t0, t1;              /* (feet: the places along the first support) */
	double m[2], rho, a0, sweep;   /* circle: along it */
} sk_geo;

struct qaws_skeleton
{
	sk_sup* sup;                /* the input's supports first, then the splice circles */
	unsigned int nsup, ninput;
	unsigned int* loop_first;   /* loop l: supports loop_first[l] .. loop_first[l + 1], in order */
	unsigned int nloops;
	qaws_skeleton_node* nodes;
	unsigned int nnodes, capnodes;
	qaws_skeleton_arc* arcs;
	sk_geo* geo;
	unsigned int narcs, caparcs, capgeo;
	unsigned int* face_first;
	unsigned int* face_nodes;
	qaws_curve** edges;         /* per input support, its edge as a curve */
	double tol, tmax, sigma, ext;
	double speed;               /* one weight on every edge: the skeleton is built at 1, times given out over this */
	int discs;                  /* built by discs, not events: every arc runs one way in time */
};

typedef struct sk_run
{
	qaws_skeleton* s;
	qaws_pg* pg;              /* NULL: none; stepped per event */
	unsigned long long events;
	int record;
	double stop, now, eps, eps_t;
	double eps_r, far;
	double rad;                 /* near a tangency: one point (a square root of eps_r) */
	double tbound;              /* no point is farther from the boundary than half the extent */
	sk_sup* sup;
	unsigned int nsup, capsup;
	sk_corner* c;
	unsigned int nc, capc;
	unsigned int* refs;         /* per support: alive corners whose out edge is on it */
	unsigned int caprefs;
	sk_touches* sq;             /* per support: its touchings ahead */
	unsigned int capsq;
	sk_event* heap;
	unsigned int nh, caph, seq;
	unsigned int* tag;
	unsigned int captag, stamp;
	unsigned int node_from;
	int merge;                  /* the event joins corners born at its point too */
	unsigned int touch[2];      /* a squeeze's supports (SK_NONE otherwise): both must have edges there */
	unsigned int depth;         /* events within events */
	int collect;                /* events gathered into coll, not queued */
	sk_event* coll;
	unsigned int ncoll, capcoll;
	unsigned int* found;        /* a query's corners */
	unsigned int nfound, capfound;
	/* the corners and edges between lines in a grid, by where they pass
	   until they have moved about a cell (then entered again); the others
	   always looked at */
	int gon;
	double glo[2], gh, grc, gre;
	unsigned int gn;            /* cells per side */
	sk_ilist* gc;               /* per cell: corners, as (index, entry) pairs */
	sk_ilist* ge;               /* per cell: edges by their first corner, as pairs */
	sk_ilist gac, gae;          /* the corners and edges on circles, as pairs */
	sk_gexp* gq;                /* when corners' entries run out */
	unsigned int ngq, capgq;
	qaws_status st;
} sk_run;

static int sk_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	unsigned int n;
	void* q;
	if (need <= *cap)
		return 1;
	n = qaws_internal_grow(*cap, need, 16);
	if (!n)
		return 0;
	q = qaws_internal_realloc(*p, qaws_internal_mul2(size, n));
	if (!q)
		return 0;
	*p = q;
	*cap = n;
	return 1;
}

/* ------------------------------------------------------------------------ */
/*  Supports                                                                */
/* ------------------------------------------------------------------------ */

static double sk_rho(sk_sup const* e, double t)
{
	return e->r0 - e->s * e->w * t;
}

/* zero on the support at time t; > 0 on the unswept side */
static double sk_resid(sk_sup const* e, double const* p, double t)
{
	if (e->kind == SK_LINE)
		return e->n[0] * p[0] + e->n[1] * p[1] - e->d - e->w * t;
	return e->s * (e->r0 - hypot(p[0] - e->m[0], p[1] - e->m[1])) - e->w * t;
}

static int sk_cmp_uint(void const* a, void const* b)
{
	unsigned int x = *(unsigned int const*)a, y = *(unsigned int const*)b;
	return x < y ? -1 : x > y;
}

/* the edge's direction at p (the interior on its left) */
static void sk_dir_at(sk_sup const* e, double const* p, double* d)
{
	if (e->kind == SK_LINE)
	{
		d[0] = e->n[1];
		d[1] = -e->n[0];
	}
	else
	{
		double x = p[0] - e->m[0], y = p[1] - e->m[1], l = hypot(x, y);
		if (!(l > 0)) { d[0] = 1; d[1] = 0; return; }
		d[0] = -e->s * y / l;
		d[1] = e->s * x / l;
	}
}

/* the gradient of the support's equation, and its time derivative (for the
   corners' velocities) */
static void sk_grad(sk_sup const* e, double const* p, double t, double* g, double* gt)
{
	if (e->kind == SK_LINE)
	{
		g[0] = e->n[0]; g[1] = e->n[1];
		*gt = -e->w;
	}
	else
	{
		g[0] = 2 * (p[0] - e->m[0]); g[1] = 2 * (p[1] - e->m[1]);
		*gt = 2 * sk_rho(e, t) * e->s * e->w;
	}
}

/* the crossings of supports a and b at time t, in branch order: a line and
   a circle along the line; two circles by the side of the line from a's
   centre to b's. Returns 2 (1 for two lines); 0 when they do not meet,
   with pts[0] the nearest approach. */
static int sk_cross(sk_sup const* a, sk_sup const* b, double t, double eps, double* pts)
{
	if (a->kind == SK_LINE && b->kind == SK_LINE)
	{
		double det = a->n[0] * b->n[1] - a->n[1] * b->n[0], da = a->d + a->w * t, db = b->d + b->w * t;
		if (fabs(det) <= 1e-14)
			return 0;
		pts[0] = pts[2] = (da * b->n[1] - a->n[1] * db) / det;
		pts[1] = pts[3] = (a->n[0] * db - da * b->n[0]) / det;
		return 1;
	}
	if (a->kind != b->kind)
	{
		sk_sup const* l = a->kind == SK_LINE ? a : b;
		sk_sup const* c = a->kind == SK_LINE ? b : a;
		double rho = sk_rho(c, t), h = l->n[0] * c->m[0] + l->n[1] * c->m[1] - l->d - l->w * t;
		double k2 = rho * rho - h * h, k, f[2], dir[2];
		int ok = 1;
		f[0] = c->m[0] - h * l->n[0];
		f[1] = c->m[1] - h * l->n[1];
		dir[0] = l->n[1]; dir[1] = -l->n[0];
		if (k2 < 0)
		{
			ok = k2 > -2 * (fabs(rho) + eps) * eps;
			k2 = 0;
		}
		k = sqrt(k2);
		pts[0] = f[0] - k * dir[0]; pts[1] = f[1] - k * dir[1];
		pts[2] = f[0] + k * dir[0]; pts[3] = f[1] + k * dir[1];
		return ok ? 2 : 0;
	}
	{
		double dx = b->m[0] - a->m[0], dy = b->m[1] - a->m[1], dd = hypot(dx, dy);
		double ra = sk_rho(a, t), rb = sk_rho(b, t), x, k2, k, base[2], perp[2];
		int ok = 1;
		if (!(dd > 1e-300))
			return 0;
		x = (ra * ra - rb * rb + dd * dd) / (2 * dd);
		k2 = ra * ra - x * x;
		if (k2 < 0)
		{
			ok = k2 > -2 * (fabs(ra) + eps) * eps;
			k2 = 0;
		}
		k = sqrt(k2);
		base[0] = a->m[0] + x * dx / dd; base[1] = a->m[1] + x * dy / dd;
		perp[0] = -dy / dd; perp[1] = dx / dd;
		pts[0] = base[0] - k * perp[0]; pts[1] = base[1] - k * perp[1];
		pts[2] = base[0] + k * perp[0]; pts[3] = base[1] + k * perp[1];
		return ok ? 2 : 0;
	}
}

/* the times after t at which supports a and b turn tangent (up to 3) */
static unsigned int sk_tangencies(sk_sup const* a, sk_sup const* b, double* out)
{
	unsigned int n = 0;
	if (a->kind == SK_LINE && b->kind == SK_LINE)
		return 0;
	if (a->kind != b->kind)
	{
		sk_sup const* l = a->kind == SK_LINE ? a : b;
		sk_sup const* c = a->kind == SK_LINE ? b : a;
		double h0 = l->n[0] * c->m[0] + l->n[1] * c->m[1] - l->d;
		double sc = c->s * c->w;
		/* rho = r0 - s w t against h = h0 - w t, and against -h */
		if (fabs(sc - l->w) > 1e-15) out[n++] = (c->r0 - h0) / (sc - l->w);
		if (fabs(sc + l->w) > 1e-15) out[n++] = (c->r0 + h0) / (sc + l->w);
		return n;
	}
	{
		double dd = hypot(b->m[0] - a->m[0], b->m[1] - a->m[1]), sa = a->s * a->w, sb = b->s * b->w;
		if (fabs(sa + sb) > 1e-15) out[n++] = (a->r0 + b->r0 - dd) / (sa + sb);
		if (fabs(sa - sb) > 1e-15)
		{
			out[n++] = (a->r0 - b->r0 - dd) / (sa - sb);
			out[n++] = (b->r0 - a->r0 - dd) / (sb - sa);
		}
		return n;
	}
}

/* supports tangent at every time (a smooth joint that stays smooth) */
static int sk_persistent(sk_sup const* a, sk_sup const* b, double eps)
{
	if (a->kind == SK_LINE && b->kind == SK_LINE)
		return 0;
	if (a->kind != b->kind)
	{
		sk_sup const* l = a->kind == SK_LINE ? a : b;
		sk_sup const* c = a->kind == SK_LINE ? b : a;
		double h0 = l->n[0] * c->m[0] + l->n[1] * c->m[1] - l->d;
		return (fabs(c->s * c->w - l->w) <= 1e-12 && fabs(c->r0 - h0) <= eps) || (fabs(c->s * c->w + l->w) <= 1e-12 && fabs(c->r0 + h0) <= eps);
	}
	{
		double dd = hypot(b->m[0] - a->m[0], b->m[1] - a->m[1]);
		if (dd <= eps)
			return 0;
		if (fabs(a->s * a->w + b->s * b->w) <= 1e-12 && fabs(a->r0 + b->r0 - dd) <= eps) return 1;
		if (fabs(a->s * a->w - b->s * b->w) <= 1e-12 && (fabs(a->r0 - b->r0 - dd) <= eps || fabs(b->r0 - a->r0 - dd) <= eps)) return 1;
		return 0;
	}
}

/* coincident supports with opposite sides at time t: a spike's two edges */
static int sk_opposite(sk_sup const* a, sk_sup const* b, double t, double eps)
{
	if (a->kind != b->kind)
		return 0;
	if (a->kind == SK_LINE)
		return fabs(a->n[0] * b->n[1] - a->n[1] * b->n[0]) <= 1e-12 && a->n[0] * b->n[0] + a->n[1] * b->n[1] < 0;
	return a->s == -b->s && fabs(a->w - b->w) <= 1e-12 && hypot(a->m[0] - b->m[0], a->m[1] - b->m[1]) <= eps && fabs(sk_rho(a, t) - sk_rho(b, t)) <= eps;
}

static int sk_solve_quad(double a, double b, double c, double* x)
{
	double disc, q;
	if (fabs(a) <= 1e-14 * (fabs(b) + fabs(c)))
	{
		if (fabs(b) <= 1e-300)
			return 0;
		x[0] = -c / b;
		return 1;
	}
	disc = b * b - 4 * a * c;
	if (disc < 0)
	{
		if (disc > -1e-12 * b * b)
			disc = 0;
		else
			return 0;
	}
	q = -0.5 * (b + (b >= 0 ? sqrt(disc) : -sqrt(disc)));
	if (q == 0)
	{
		x[0] = 0;
		return 1;
	}
	x[0] = q / a;
	x[1] = c / q;
	return 2;
}

/* the real roots of c[0] + c[1] x + .. + c[n] x^n (n <= 4), ascending: between the derivative's (monotone stretches,
   bisected), within Cauchy's bound */
static unsigned int sk_poly_roots(double const* c, unsigned int n, double* out)
{
	double d[4], cr[4], br[6], bound = 0;
	unsigned int nd, nb = 0, i, k, nr = 0;
	while (n > 0 && c[n] == 0)
		n--;
	if (n == 0)
		return 0;
	if (n == 1)
	{
		out[0] = -c[0] / c[1];
		return 1;
	}
	for (i = 0; i < n; i++)
		bound = fmax(bound, fabs(c[i] / c[n]));
	bound += 1;
	for (i = 1; i <= n; i++)
		d[i - 1] = i * c[i];
	nd = sk_poly_roots(d, n - 1, cr);
	br[nb++] = -bound;
	for (i = 0; i < nd; i++)
		if (cr[i] > -bound && cr[i] < bound)
			br[nb++] = cr[i];
	br[nb++] = bound;
	for (i = 0; i + 1 < nb; i++)
	{
		double lo = br[i], hi = br[i + 1], flo = 0, fhi = 0;
		for (k = n + 1; k-- > 0;)
		{
			flo = flo * lo + c[k];
			fhi = fhi * hi + c[k];
		}
		if (flo == 0)
		{
			if (!nr || out[nr - 1] != lo)
				out[nr++] = lo;
			continue;
		}
		if ((flo > 0) == (fhi > 0))
			continue;
		for (k = 0; k < 200 && hi - lo > 1e-16 * (fabs(lo) + fabs(hi)); k++)
		{
			double mid = 0.5 * (lo + hi), fm = 0;
			unsigned int j;
			for (j = n + 1; j-- > 0;)
				fm = fm * mid + c[j];
			if ((fm > 0) == (flo > 0))
				lo = mid;
			else
				hi = mid;
		}
		out[nr++] = 0.5 * (lo + hi);
	}
	return nr;
}

/* the points (x, y, t) where three supports meet: up to 2 (4 when the cones' speeds differ) */
static unsigned int sk_meet3(sk_sup const* const* e, double* p, double* t)
{
	unsigned int i, nc = 0, k = 0, n;
	double row[2][5], kq[5];
	sk_sup const* o[2];
	for (i = 0; i < 3; i++) if (e[i]->kind == SK_CIRCLE) nc++;
	if (nc == 0)
	{
		double m[3][4], det, dx, dy, dt;
		for (i = 0; i < 3; i++)
		{
			m[i][0] = e[i]->n[0]; m[i][1] = e[i]->n[1]; m[i][2] = -e[i]->w; m[i][3] = e[i]->d;
		}
		det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
			+ m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
		if (!(fabs(det) > 1e-14))
			return 0;
		dx = m[0][3] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][3] * m[2][2] - m[1][2] * m[2][3])
			+ m[0][2] * (m[1][3] * m[2][1] - m[1][1] * m[2][3]);
		dy = m[0][0] * (m[1][3] * m[2][2] - m[1][2] * m[2][3]) - m[0][3] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
			+ m[0][2] * (m[1][0] * m[2][3] - m[1][3] * m[2][0]);
		dt = m[0][0] * (m[1][1] * m[2][3] - m[1][3] * m[2][1]) - m[0][1] * (m[1][0] * m[2][3] - m[1][3] * m[2][0])
			+ m[0][3] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
		p[0] = dx / det; p[1] = dy / det; t[0] = dt / det;
		return 1;
	}
	/* K, a cone: x^2 + y^2 + B x + C y - w^2 t^2 + E t + F = 0 */
	for (i = 0; i < 3; i++) if (e[i]->kind == SK_CIRCLE) { k = i; break; }
	kq[0] = -2 * e[k]->m[0]; kq[1] = -2 * e[k]->m[1]; kq[2] = 2 * e[k]->r0 * e[k]->s * e[k]->w;
	kq[4] = -e[k]->w * e[k]->w;
	kq[3] = e[k]->m[0] * e[k]->m[0] + e[k]->m[1] * e[k]->m[1] - e[k]->r0 * e[k]->r0;
	for (i = 0, n = 0; i < 3; i++)
		if (i != k) o[n++] = e[i];
	/* the others as a x + b y + c t + f + q t^2 = 0 (a cone minus K: a plane when their speeds are equal) */
	for (i = 0; i < 2; i++)
	{
		if (o[i]->kind == SK_LINE)
		{
			row[i][0] = o[i]->n[0]; row[i][1] = o[i]->n[1]; row[i][2] = -o[i]->w; row[i][3] = -o[i]->d; row[i][4] = 0;
		}
		else
		{
			double ob = -2 * o[i]->m[0], oc = -2 * o[i]->m[1], oe = 2 * o[i]->r0 * o[i]->s * o[i]->w;
			double of = o[i]->m[0] * o[i]->m[0] + o[i]->m[1] * o[i]->m[1] - o[i]->r0 * o[i]->r0;
			row[i][0] = kq[0] - ob; row[i][1] = kq[1] - oc; row[i][2] = kq[2] - oe; row[i][3] = kq[3] - of;
			row[i][4] = kq[4] + o[i]->w * o[i]->w;
		}
	}
	{
		double det = row[0][0] * row[1][1] - row[0][1] * row[1][0];
		double scale = fabs(row[0][0]) + fabs(row[0][1]) + fabs(row[1][0]) + fabs(row[1][1]);
		double d0 = row[0][1] * row[1][2] - row[0][2] * row[1][1], d1 = row[0][2] * row[1][0] - row[0][0] * row[1][2];
		double dd = d0 * d0 + d1 * d1 + det * det;
		if (row[0][4] == 0 && row[1][4] == 0 && fabs(det) > 1e-12 * scale * scale && det * det < 1e-6 * dd)
		{
			/* two planes whose line is nearly level in t (the sides of a stroke, parallel but for rounding): by the way along
			   it, x and y by t would lose their digits */
			double q[3], a, b, c, s[2], l = sqrt(dd), f0 = -row[0][3] / dd, f1 = -row[1][3] / dd;
			unsigned int nr, j;
			q[0] = f0 * (row[1][1] * det - row[1][2] * d1) + f1 * (d1 * row[0][2] - det * row[0][1]);
			q[1] = f0 * (row[1][2] * d0 - row[1][0] * det) + f1 * (det * row[0][0] - d0 * row[0][2]);
			q[2] = f0 * (row[1][0] * d1 - row[1][1] * d0) + f1 * (d0 * row[0][1] - d1 * row[0][0]);
			d0 /= l, d1 /= l, det /= l;
			a = d0 * d0 + d1 * d1 + kq[4] * det * det;
			b = 2 * (q[0] * d0 + q[1] * d1 + kq[4] * q[2] * det) + kq[0] * d0 + kq[1] * d1 + kq[2] * det;
			c = q[0] * q[0] + q[1] * q[1] + kq[4] * q[2] * q[2] + kq[0] * q[0] + kq[1] * q[1] + kq[2] * q[2] + kq[3];
			nr = (unsigned int)sk_solve_quad(a, b, c, s);
			for (j = 0; j < nr; j++)
				p[2 * j] = q[0] + s[j] * d0, p[2 * j + 1] = q[1] + s[j] * d1, t[j] = q[2] + s[j] * det;
			return nr;
		}
		if (fabs(det) > 1e-12 * scale * scale)
		{
			/* x = x0 + x1 t + x2 t^2, y = y0 + y1 t + y2 t^2 */
			double x0 = (-row[0][3] * row[1][1] + row[0][1] * row[1][3]) / det, x1 = (-row[0][2] * row[1][1] + row[0][1] * row[1][2]) / det;
			double y0 = (-row[0][0] * row[1][3] + row[0][3] * row[1][0]) / det, y1 = (-row[0][0] * row[1][2] + row[0][2] * row[1][0]) / det;
			double x2 = (-row[0][4] * row[1][1] + row[0][1] * row[1][4]) / det, y2 = (-row[0][0] * row[1][4] + row[0][4] * row[1][0]) / det;
			double qa = x1 * x1 + y1 * y1 + kq[4], qb = 2 * (x0 * x1 + y0 * y1) + kq[0] * x1 + kq[1] * y1 + kq[2];
			double qc = x0 * x0 + y0 * y0 + kq[0] * x0 + kq[1] * y0 + kq[3], r[4];
			unsigned int nr, j;
			if (x2 != 0 || y2 != 0)
			{
				/* a quartic in t; its roots where every cone's radius is >= 0 (the squares admit the mirrored cones) */
				double cf[5], r4[4];
				unsigned int n4, z;
				cf[4] = x2 * x2 + y2 * y2;
				cf[3] = 2 * (x1 * x2 + y1 * y2);
				cf[2] = qa + 2 * (x0 * x2 + y0 * y2) + kq[0] * x2 + kq[1] * y2;
				cf[1] = qb;
				cf[0] = qc;
				n4 = sk_poly_roots(cf, 4, r4);
				for (j = 0, nr = 0; j < n4; j++)
				{
					int ok = 1;
					for (z = 0; z < 3; z++)
						ok &= e[z]->kind == SK_LINE || sk_rho(e[z], r4[j]) >= -1e-9 * (1 + fabs(e[z]->r0));
					if (!ok)
						continue;
					t[nr] = r4[j];
					p[2 * nr] = x0 + (x1 + x2 * r4[j]) * r4[j];
					p[2 * nr + 1] = y0 + (y1 + y2 * r4[j]) * r4[j];
					nr++;
				}
				return nr;
			}
			nr = (unsigned int)sk_solve_quad(qa, qb, qc, r);
			for (j = 0; j < nr; j++)
			{
				t[j] = r[j];
				p[2 * j] = x0 + x1 * r[j];
				p[2 * j + 1] = y0 + y1 * r[j];
			}
			return nr;
		}
		/* parallel rows: their combination fixes t, then a line meets K */
		{
			unsigned int a = fabs(row[0][0]) + fabs(row[0][1]) >= fabs(row[1][0]) + fabs(row[1][1]) ? 0 : 1, bb = 1 - a, j, nr = 0;
			double mu, ct, cf, tt, la, lb, lc, nn, h, rr, k2, kk, f[2];
			nn = row[a][0] * row[a][0] + row[a][1] * row[a][1];
			if (!(nn > 0))
				return 0;
			mu = (row[bb][0] * row[a][0] + row[bb][1] * row[a][1]) / nn;
			ct = row[bb][2] - mu * row[a][2];
			cf = row[bb][3] - mu * row[a][3];
			{
				double cq = row[bb][4] - mu * row[a][4], ts[2];
				unsigned int nts = 0, z;
				if (cq != 0)
					nts = (unsigned int)sk_solve_quad(cq, ct, cf, ts);
				else if (fabs(ct) > 1e-14)
					ts[nts++] = -cf / ct;
				/* the line la x + lb y + lc = 0 against the circle at each time */
				nn = sqrt(nn);
				for (z = 0; z < nts; z++)
				{
					tt = ts[z];
					la = row[a][0] / nn; lb = row[a][1] / nn; lc = (row[a][2] * tt + row[a][3] + row[a][4] * tt * tt) / nn;
					rr = sk_rho(e[k], tt);
					h = la * e[k]->m[0] + lb * e[k]->m[1] + lc;
					k2 = rr * rr - h * h;
					if (k2 < 0)
						continue;
					kk = sqrt(k2);
					f[0] = e[k]->m[0] - h * la; f[1] = e[k]->m[1] - h * lb;
					for (j = 0; j < 2; j++)
					{
						double sg = j ? 1 : -1;
						t[nr] = tt;
						p[2 * nr] = f[0] + sg * kk * lb;
						p[2 * nr + 1] = f[1] - sg * kk * la;
						nr++;
					}
				}
			}
			return nr;
		}
	}
}

/* the angle along a circle from a to b in its travel direction, in [0, 2 pi) */
static double sk_angle_along(sk_sup const* e, double const* a, double const* b)
{
	double aa = atan2(a[1] - e->m[1], a[0] - e->m[0]), ab = atan2(b[1] - e->m[1], b[0] - e->m[0]), d = (ab - aa) * e->s;
	while (d < 0) d += 2 * SK_PI;
	while (d >= 2 * SK_PI) d -= 2 * SK_PI;
	return d;
}

/* the distance along support e from a to b in its travel direction */
static double sk_along(sk_sup const* e, double const* a, double const* b, double t)
{
	if (e->kind == SK_LINE)
		return (b[0] - a[0]) * e->n[1] - (b[1] - a[1]) * e->n[0];
	return sk_angle_along(e, a, b) * fabs(sk_rho(e, t));
}

/* ------------------------------------------------------------------------ */
/*  Corners                                                                 */
/* ------------------------------------------------------------------------ */

static void sk_pos(sk_run const* r, sk_corner const* c, double t, double* p)
{
	double pts[4];
	if (c->kind == SK_LINEAR)
	{
		p[0] = c->p[0] + c->v[0] * (t - c->t0);
		p[1] = c->p[1] + c->v[1] * (t - c->t0);
		return;
	}
	sk_cross(&r->sup[c->in], &r->sup[c->out], t, r->eps, pts);
	if (t >= c->tend - 1e-6 * r->s->ext)
	{
		/* at its supports' tangency the crossing moves like a square root of
		   the time: the tangent point (just before it, on the double's scale) */
		p[0] = 0.5 * (pts[0] + pts[2]);
		p[1] = 0.5 * (pts[1] + pts[3]);
		return;
	}
	p[0] = pts[2 * c->branch];
	p[1] = pts[2 * c->branch + 1];
}

/* the corner's velocity (implicitly, on its two supports) */
static void sk_vel(sk_run const* r, sk_corner const* c, double t, double* v)
{
	double p[2], ga[2], gb[2], ta, tb, det;
	if (c->kind == SK_LINEAR)
	{
		v[0] = c->v[0]; v[1] = c->v[1];
		return;
	}
	sk_pos(r, c, t, p);
	sk_grad(&r->sup[c->in], p, t, ga, &ta);
	sk_grad(&r->sup[c->out], p, t, gb, &tb);
	det = ga[0] * gb[1] - ga[1] * gb[0];
	if (fabs(det) <= 1e-12 * hypot(ga[0], ga[1]) * hypot(gb[0], gb[1]))
	{
		/* tangent: along the common tangent, fast */
		double l = hypot(ga[0], ga[1]);
		v[0] = -ga[1] / (l > 0 ? l : 1) * 1e6;
		v[1] = ga[0] / (l > 0 ? l : 1) * 1e6;
		return;
	}
	v[0] = (-ta * gb[1] + ga[1] * tb) / det;
	v[1] = (-ga[0] * tb + ta * gb[0]) / det;
}

/* the interior angle at the corner, in (0, 2 pi) */
static double sk_angle(sk_run const* r, sk_corner const* c, double t)
{
	double p[2], din[2], dout[2];
	sk_pos(r, c, t, p);
	sk_dir_at(&r->sup[c->in], p, din);
	sk_dir_at(&r->sup[c->out], p, dout);
	return SK_PI - atan2(din[0] * dout[1] - din[1] * dout[0], din[0] * dout[0] + din[1] * dout[1]);
}

/* ------------------------------------------------------------------------ */
/*  Nodes, arcs, the heap                                                   */
/* ------------------------------------------------------------------------ */

static unsigned int sk_node(sk_run* r, double const* p, double t)
{
	qaws_skeleton* s = r->s;
	unsigned int i;
	if (!r->record)
		return 0;
	for (i = s->nnodes; i-- > r->node_from;)
	{
		qaws_skeleton_node const* n = &s->nodes[i];
		if (fabs((double)n->time - t) <= r->eps_t && hypot((double)n->position.x - p[0], (double)n->position.y - p[1]) <= r->eps)
			return i;
	}
	if (!sk_grow((void**)&s->nodes, &s->capnodes, (size_t)s->nnodes + 1, sizeof(qaws_skeleton_node)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return 0;
	}
	s->nodes[s->nnodes].position.x = (qaws_scalar)p[0];
	s->nodes[s->nnodes].position.y = (qaws_scalar)p[1];
	s->nodes[s->nnodes].time = (qaws_scalar)t;
	if (t > s->tmax) s->tmax = t;
	return s->nnodes++;
}

static void sk_arc(sk_run* r, unsigned int a, unsigned int b, unsigned int fa, unsigned int fb, int smooth, sk_geo const* g)
{
	qaws_skeleton* s = r->s;
	if (!r->record || a == b)
		return;
	if (!sk_grow((void**)&s->arcs, &s->caparcs, (size_t)s->narcs + 1, sizeof(qaws_skeleton_arc)) ||
		!sk_grow((void**)&s->geo, &s->capgeo, (size_t)s->narcs + 1, sizeof(sk_geo)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	s->arcs[s->narcs].node_a = a;
	s->arcs[s->narcs].node_b = b;
	s->arcs[s->narcs].face_a = fa;
	s->arcs[s->narcs].face_b = fb;
	s->arcs[s->narcs].smooth = smooth;
	s->arcs[s->narcs].boundary = s->nodes[a].time == 0 || s->nodes[b].time == 0;
	s->geo[s->narcs] = *g;
	s->narcs++;
}

static int sk_before(sk_event const* a, sk_event const* b)
{
	return a->t < b->t || (a->t == b->t && a->seq < b->seq);
}

static void sk_push(sk_run* r, unsigned int kind, double t, double const* p, unsigned int corner, unsigned int a, unsigned int b)
{
	unsigned int i;
	sk_event e;
	if (!(t <= 1e300) || t > r->stop + r->eps_t)
		return;
	if (r->collect)
	{
		if (!sk_grow((void**)&r->coll, &r->capcoll, (size_t)r->ncoll + 1, sizeof(sk_event)))
		{
			r->st = QAWS_STATUS_ALLOCATION_FAILURE;
			return;
		}
		e.t = t; e.p[0] = p[0]; e.p[1] = p[1]; e.kind = kind; e.corner = corner; e.a = a; e.b = b; e.seq = 0;
		r->coll[r->ncoll++] = e;
		return;
	}
	if (!sk_grow((void**)&r->heap, &r->caph, (size_t)r->nh + 1, sizeof(sk_event)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	e.t = t; e.p[0] = p[0]; e.p[1] = p[1]; e.kind = kind; e.corner = corner; e.a = a; e.b = b; e.seq = r->seq++;
	i = r->nh++;
	while (i > 0 && sk_before(&e, &r->heap[(i - 1) / 2]))
	{
		r->heap[i] = r->heap[(i - 1) / 2];
		i = (i - 1) / 2;
	}
	r->heap[i] = e;
}

static sk_event sk_pop(sk_run* r)
{
	sk_event top = r->heap[0], last = r->heap[--r->nh];
	unsigned int i = 0;
	for (;;)
	{
		unsigned int a = 2 * i + 1, b = a + 1, m = i;
		sk_event const* mv = &last;
		if (a < r->nh && sk_before(&r->heap[a], mv)) { m = a; mv = &r->heap[a]; }
		if (b < r->nh && sk_before(&r->heap[b], mv)) { m = b; mv = &r->heap[b]; }
		if (m == i)
			break;
		r->heap[i] = r->heap[m];
		i = m;
	}
	if (r->nh) r->heap[i] = last;
	return top;
}

/* ------------------------------------------------------------------------ */
/*  Making and ending corners                                               */
/* ------------------------------------------------------------------------ */

/* the earliest time after t0 at which the corner's supports turn tangent */
static double sk_tend(sk_run const* r, sk_corner const* c)
{
	double ts[3], best = 1e300;
	unsigned int n = sk_tangencies(&r->sup[c->in], &r->sup[c->out], ts), i;
	for (i = 0; i < n; i++)
		if (ts[i] > c->t0 + r->eps_t && ts[i] < best)
		{
			sk_sup const* a = &r->sup[c->in];
			sk_sup const* b = &r->sup[c->out];
			double q[4], h = 1e3 * r->eps_t;
			unsigned int k;
			if ((a->kind == SK_CIRCLE && sk_rho(a, ts[i]) < -r->eps) || (b->kind == SK_CIRCLE && sk_rho(b, ts[i]) < -r->eps))
				continue;
			/* where they start to cross (a corner born just before, its event
			   within the tolerances of the touching) the crossing goes on, looked at
			   before the next tangency */
			for (k = 0; k < n; k++)
				if (ts[k] > ts[i] && 0.5 * (ts[k] - ts[i]) < h)
					h = 0.5 * (ts[k] - ts[i]);
			if (sk_cross(a, b, ts[i] + h, r->eps, q) == 2 && hypot(q[2] - q[0], q[3] - q[1]) > r->eps)
				continue;
			best = ts[i];
		}
	return best;
}

/* ------------------------------------------------------------------------ */
/*  A grid of where corners and edges pass                                  */
/* ------------------------------------------------------------------------ */

static void sk_pair_add(sk_run* r, sk_ilist* l, unsigned int i, unsigned int reg)
{
	if (!sk_grow((void**)&l->v, &l->cap, (size_t)l->n + 2, sizeof(unsigned int)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	l->v[l->n++] = i;
	l->v[l->n++] = reg;
}

static unsigned int sk_cell(sk_run const* r, double x, int axis)
{
	double u = floor((x - r->glo[axis]) / r->gh);
	return u < 0 ? 0 : u >= r->gn ? r->gn - 1 : (unsigned int)u;
}

/* entry (i, reg) into the cells of the box lo..hi widened by w; a box over
   many cells (a fast corner, a long edge) into the always list instead */
static void sk_grid_box(sk_run* r, sk_ilist* cells, sk_ilist* always, double const* lo, double const* hi, double w, unsigned int i, unsigned int reg, unsigned int most)
{
	unsigned int x0 = sk_cell(r, lo[0] - w, 0), x1 = sk_cell(r, hi[0] + w, 0);
	unsigned int y0 = sk_cell(r, lo[1] - w, 1), y1 = sk_cell(r, hi[1] + w, 1), x, y;
	if ((x1 - x0 + 1) * (y1 - y0 + 1) > most)
	{
		sk_pair_add(r, always, i, reg);
		return;
	}
	for (y = y0; y <= y1; y++)
		for (x = x0; x <= x1; x++)
			sk_pair_add(r, &cells[y * r->gn + x], i, reg);
}

static void sk_gq_push(sk_run* r, double t, unsigned int i)
{
	unsigned int k;
	if (!sk_grow((void**)&r->gq, &r->capgq, (size_t)r->ngq + 1, sizeof(sk_gexp)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	k = r->ngq++;
	while (k > 0 && r->gq[(k - 1) / 2].t > t)
	{
		r->gq[k] = r->gq[(k - 1) / 2];
		k = (k - 1) / 2;
	}
	r->gq[k].t = t;
	r->gq[k].i = i;
}

static sk_gexp sk_gq_pop(sk_run* r)
{
	sk_gexp top = r->gq[0], last = r->gq[--r->ngq];
	unsigned int k = 0;
	for (;;)
	{
		unsigned int a = 2 * k + 1, b = a + 1, m = k;
		double mt = last.t;
		if (a < r->ngq && r->gq[a].t < mt) { m = a; mt = r->gq[a].t; }
		if (b < r->ngq && r->gq[b].t < mt) m = b;
		if (m == k)
			break;
		r->gq[k] = r->gq[m];
		k = m;
	}
	if (r->ngq) r->gq[k] = last;
	return top;
}

/* a box round the points q[0..2n) */
static void sk_box(double const* q, unsigned int n, double* lo, double* hi)
{
	unsigned int k;
	lo[0] = hi[0] = q[0]; lo[1] = hi[1] = q[1];
	for (k = 1; k < n; k++)
	{
		if (q[2 * k] < lo[0]) lo[0] = q[2 * k];
		if (q[2 * k] > hi[0]) hi[0] = q[2 * k];
		if (q[2 * k + 1] < lo[1]) lo[1] = q[2 * k + 1];
		if (q[2 * k + 1] > hi[1]) hi[1] = q[2 * k + 1];
	}
}

/* the box grown to hold circle e's arc from a to b (round it when whole) */
static void sk_arc_box(sk_sup const* e, double const* a, double const* b, double rho, int whole, double* lo, double* hi)
{
	double a0 = atan2(a[1] - e->m[1], a[0] - e->m[0]), sw = whole ? 2 * SK_PI : sk_angle_along(e, a, b);
	unsigned int k;
	for (k = 0; k < 4; k++)
	{
		/* the axis directions the arc passes */
		double ang = 0.5 * SK_PI * k, d = (ang - a0) * e->s, x, y;
		while (d < 0) d += 2 * SK_PI;
		while (d >= 2 * SK_PI) d -= 2 * SK_PI;
		if (d > sw)
			continue;
		x = e->m[0] + rho * cos(ang);
		y = e->m[1] + rho * sin(ang);
		if (x < lo[0]) lo[0] = x;
		if (x > hi[0]) hi[0] = x;
		if (y < lo[1]) lo[1] = y;
		if (y > hi[1]) hi[1] = y;
	}
}

#define SK_GS 4                  /* samples along a curved path's window */

/* corner i from time t on: its path while it moves about a cell, then
   entered again (a straight one by its ends, a conic by samples with half a
   step to spare); near its supports' tangency, or turning too fast, always
   looked at */
static void sk_grid_corner(sk_run* r, unsigned int i, double t)
{
	sk_corner* c = &r->c[i];
	double q[2 * (SK_GS + 1)], lo[2], hi[2], ta, v, w = 0, pad = r->grc;
	unsigned int k, tries;
	if (!r->gon || !c->alive)
		return;
	c->greg++;
	ta = c->t0 > t ? c->t0 : t;
	if (c->kind == SK_LINEAR)
	{
		v = hypot(c->v[0], c->v[1]);
		c->gexp = ta + (v * 1e300 > r->gh ? r->gh / v : 1e300);
		sk_pos(r, c, ta, q);
		sk_pos(r, c, c->gexp < 1e299 ? c->gexp : ta, q + 2);
		sk_box(q, 2, lo, hi);
	}
	else
	{
		double vv[2];
		int ok = 0;
		sk_vel(r, c, ta, vv);
		v = hypot(vv[0], vv[1]);
		if (v > 0 && v < 1e300)
		{
			w = r->gh / v;
			if (c->tend < 1e299 && ta + w > ta + 0.5 * (c->tend - ta))
				w = 0.5 * (c->tend - ta);
		}
		for (tries = 0; tries < 6 && w > 1e3 * r->eps_t && !ok; tries++, w *= 0.25)
		{
			double step = 0;
			for (k = 0; k <= SK_GS; k++)
			{
				sk_pos(r, c, ta + w * k / SK_GS, q + 2 * k);
				if (k)
				{
					double d = hypot(q[2 * k] - q[2 * k - 2], q[2 * k + 1] - q[2 * k - 1]);
					if (d > step) step = d;
				}
			}
			ok = step <= 0.5 * r->gh;
			pad = r->grc + step;
		}
		if (!ok)
		{
			c->gexp = 1e300;
			sk_pair_add(r, &r->gac, i, c->greg);
			return;
		}
		w *= 4;                  /* the loop quartered it once more */
		c->gexp = ta + w;
		sk_box(q, SK_GS + 1, lo, hi);
	}
	sk_grid_box(r, r->gc, &r->gac, lo, hi, pad, i, c->greg, 64);
	if (c->gexp < 1e299)
		sk_gq_push(r, c->gexp, i);
}

/* the edge out of corner i from time t on, until a corner's entry runs out:
   a line between straight paths is within their four ends' hull; else the
   edge at samples (an arc with the axis points it passes), with its ends'
   largest step between samples and the circle's growth to spare */
static void sk_grid_edge(sk_run* r, unsigned int i, double t)
{
	sk_corner* c = &r->c[i];
	sk_corner const* n;
	sk_sup const* e;
	double q[8], lo[2], hi[2], ta, tb, pad = r->gre;
	unsigned int k;
	if (!r->gon || !c->alive)
		return;
	c->gedge++;
	n = &r->c[c->next];
	e = &r->sup[c->out];
	if (c->gexp >= 1e299 || n->gexp >= 1e299)
	{
		sk_pair_add(r, &r->gae, i, c->gedge);
		return;
	}
	ta = c->t0 > t ? c->t0 : t;
	if (n->t0 > ta) ta = n->t0;
	tb = c->gexp < n->gexp ? c->gexp : n->gexp;
	if (tb < ta) tb = ta;
	if (e->kind == SK_LINE && c->kind == SK_LINEAR && n->kind == SK_LINEAR)
	{
		sk_pos(r, c, ta, q);
		sk_pos(r, c, tb, q + 2);
		sk_pos(r, n, ta, q + 4);
		sk_pos(r, n, tb, q + 6);
		sk_box(q, 4, lo, hi);
	}
	else
	{
		double last[4], step = 0;
		for (k = 0; k <= SK_GS; k++)
		{
			double tk = ta + (tb - ta) * k / SK_GS, ab[4], blo[2], bhi[2];
			int whole = c->next == i;
			sk_pos(r, c, tk, ab);
			sk_pos(r, n, tk, ab + 2);
			/* ends together: a whole circle or nothing, by the rounding (both
			   within the whole one) */
			if (e->kind == SK_CIRCLE && hypot(ab[2] - ab[0], ab[3] - ab[1]) <= 1e3 * r->eps)
				whole = 1;
			if (k)
			{
				double d0 = hypot(ab[0] - last[0], ab[1] - last[1]), d1 = hypot(ab[2] - last[2], ab[3] - last[3]);
				if (d0 > step) step = d0;
				if (d1 > step) step = d1;
			}
			memcpy(last, ab, sizeof(last));
			sk_box(ab, 2, blo, bhi);
			if (e->kind == SK_CIRCLE)
				sk_arc_box(e, ab, ab + 2, fabs(sk_rho(e, tk)), whole, blo, bhi);
			if (!k)
			{
				lo[0] = blo[0]; lo[1] = blo[1]; hi[0] = bhi[0]; hi[1] = bhi[1];
			}
			else
			{
				if (blo[0] < lo[0]) lo[0] = blo[0];
				if (blo[1] < lo[1]) lo[1] = blo[1];
				if (bhi[0] > hi[0]) hi[0] = bhi[0];
				if (bhi[1] > hi[1]) hi[1] = bhi[1];
			}
		}
		pad += step + (tb - ta) / SK_GS;
	}
	sk_grid_box(r, r->ge, &r->gae, lo, hi, pad, i, c->gedge, 512);
}

/* the entries run out by t, again from t (with the edges at the corner) */
static void sk_grid_advance(sk_run* r, double t)
{
	while (r->ngq && r->gq[0].t <= t && r->st == QAWS_STATUS_OK)
	{
		sk_gexp g = sk_gq_pop(r);
		sk_corner const* c = &r->c[g.i];
		if (!c->alive || c->gexp != g.t)
			continue;           /* entered again since */
		sk_grid_corner(r, g.i, t);
		sk_grid_edge(r, g.i, t);
		if (r->c[g.i].prev != g.i)
			sk_grid_edge(r, r->c[g.i].prev, t);
	}
}

/* the alive corners below n0 that can be at p (edges: whose out edge can
   pass through p) at time t, in increasing order, into r->found */
static void sk_grid_query(sk_run* r, int edges, double const* p, double t, unsigned int n0)
{
	unsigned int k, m, pass, cell;
	sk_grid_advance(r, t);
	cell = sk_cell(r, p[1], 1) * r->gn + sk_cell(r, p[0], 0);
	r->nfound = 0;
	for (pass = 0; pass < 2; pass++)
	{
		sk_ilist* s = pass ? (edges ? &r->gae : &r->gac) : (edges ? &r->ge[cell] : &r->gc[cell]);
		m = 0;
		for (k = 0; k + 1 < s->n; k += 2)
		{
			unsigned int i = s->v[k], reg = s->v[k + 1];
			sk_corner const* c = &r->c[i];
			if (!c->alive || (edges ? c->gedge : c->greg) != reg)
				continue;       /* ended, or entered again: the entry goes */
			s->v[m++] = i;
			s->v[m++] = reg;
			if (i >= n0)
				continue;
			if (pass)
			{
				/* on a circle: only where p is on it (an edge through p to the
				   events' tolerance, a corner at p to its position's) */
				sk_sup const* a = &r->sup[c->in];
				sk_sup const* b = &r->sup[c->out];
				if (edges ? b->kind == SK_CIRCLE && fabs(sk_resid(b, p, t)) > r->eps_r
					: (a->kind == SK_CIRCLE && fabs(sk_resid(a, p, t)) > r->rad + 10 * r->eps_r) ||
					  (b->kind == SK_CIRCLE && fabs(sk_resid(b, p, t)) > r->rad + 10 * r->eps_r))
					continue;
			}
			if (!sk_grow((void**)&r->found, &r->capfound, (size_t)r->nfound + 1, sizeof(unsigned int)))
			{
				r->st = QAWS_STATUS_ALLOCATION_FAILURE;
				return;
			}
			r->found[r->nfound++] = i;
		}
		s->n = m;
	}
	if (r->nfound > 1)
	{
		qsort(r->found, r->nfound, sizeof(unsigned int), sk_cmp_uint);
		for (k = 1, m = 1; k < r->nfound; k++)
			if (r->found[k] != r->found[m - 1])
				r->found[m++] = r->found[k];
		r->nfound = m;
	}
}

static int sk_same_circle(sk_run const* r, sk_sup const* a, sk_sup const* b);

/* a new corner at p, time t, between supports in and out, linked between
   prev and next (SK_NONE: itself); *spike when its supports are coincident
   and opposite */
static unsigned int sk_corner_new(sk_run* r, double const* p, double t, unsigned int in, unsigned int out,
	unsigned int prev, unsigned int next, unsigned int node, int* spike)
{
	sk_corner* c;
	sk_sup const *a, *b;
	unsigned int i;
	*spike = 0;
	if (!sk_grow((void**)&r->c, &r->capc, (size_t)r->nc + 1, sizeof(sk_corner)) ||
		!sk_grow((void**)&r->tag, &r->captag, (size_t)r->nc + 1, sizeof(unsigned int)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return SK_NONE;
	}
	i = r->nc++;
	r->tag[i] = 0;
	c = &r->c[i];
	memset(c, 0, sizeof(*c));
	c->p[0] = p[0]; c->p[1] = p[1]; c->t0 = t;
	c->in = in; c->out = out;
	c->prev = prev == SK_NONE ? i : prev;
	c->next = next == SK_NONE ? i : next;
	c->node = node;
	c->alive = 1;
	c->tend = 1e300;
	c->kind = SK_LINEAR;
	a = &r->sup[in];
	b = &r->sup[out];
	if (in == out)
	{
		/* a loop of one support: a marker on it, moving with it */
		c->fake = c->smooth = 1;
		if (a->kind == SK_CIRCLE)
		{
			double x = p[0] - a->m[0], y = p[1] - a->m[1], l = hypot(x, y), rho = sk_rho(a, t);
			if (l > 0)
			{
				c->v[0] = -a->s * a->w * x / l; c->v[1] = -a->s * a->w * y / l;
				/* on its circle (an event's point is good to its tolerance) */
				c->p[0] = a->m[0] + rho * x / l;
				c->p[1] = a->m[1] + rho * y / l;
			}
		}
		else
		{
			c->v[0] = a->w * a->n[0]; c->v[1] = a->w * a->n[1];
		}
	}
	else if (a->kind == SK_LINE && b->kind == SK_LINE)
	{
		double det = a->n[0] * b->n[1] - a->n[1] * b->n[0], dot = a->n[0] * b->n[0] + a->n[1] * b->n[1];
		if (fabs(det) <= 1e-12)
		{
			if (dot < 0)
				*spike = 1;
			else
			{
				/* collinear: the average speed (exact for equal weights) */
				c->v[0] = 0.5 * (a->w + b->w) * a->n[0];
				c->v[1] = 0.5 * (a->w + b->w) * a->n[1];
				c->smooth = a->w == b->w;
			}
		}
		else
		{
			/* on both lines: an event's point is good to the tolerances, and its
			   error would ride along the whole path */
			double da = a->d + a->w * t, db = b->d + b->w * t;
			double x = (da * b->n[1] - a->n[1] * db) / det, y = (a->n[0] * db - da * b->n[0]) / det;
			c->v[0] = (a->w * b->n[1] - a->n[1] * b->w) / det;
			c->v[1] = (a->n[0] * b->w - a->w * b->n[0]) / det;
			if (hypot(x - p[0], y - p[1]) <= r->rad)
			{
				c->p[0] = x;
				c->p[1] = y;
			}
		}
	}
	else if (a->kind == SK_CIRCLE && b->kind == SK_CIRCLE && a->s == b->s && sk_same_circle(r, a, b))
	{
		/* one circle on both sides: a marker on it */
		double x = p[0] - a->m[0], y = p[1] - a->m[1], l = hypot(x, y);
		c->smooth = 1;
		if (l > 0) { c->v[0] = -a->s * a->w * x / l; c->v[1] = -a->s * a->w * y / l; }
	}
	else if (sk_opposite(a, b, t, r->eps))
		*spike = 1;
	else if (sk_persistent(a, b, r->eps))
	{
		/* a smooth joint: the tangent point moves along the common normal */
		c->smooth = 1;
		if (a->kind != b->kind)
		{
			sk_sup const* l = a->kind == SK_LINE ? a : b;
			c->v[0] = l->w * l->n[0]; c->v[1] = l->w * l->n[1];
		}
		else
		{
			/* along the line of centres, from the circle whose centre is not
			   here (a circle just opened at p has none yet) */
			sk_sup const* e = hypot(p[0] - a->m[0], p[1] - a->m[1]) >= hypot(p[0] - b->m[0], p[1] - b->m[1]) ? a : b;
			double x = p[0] - e->m[0], y = p[1] - e->m[1], l = hypot(x, y);
			if (l > 0) { c->v[0] = -e->s * e->w * x / l; c->v[1] = -e->s * e->w * y / l; }
		}
	}
	else
	{
		double pts[4], d0, d1;
		int touching, met;
		sk_cross(a, b, t, r->eps, pts);
		c->kind = SK_CONIC;
		d0 = hypot(pts[0] - p[0], pts[1] - p[1]);
		d1 = hypot(pts[2] - p[0], pts[3] - p[1]);
		c->branch = d1 < d0;
		/* tangent at birth (or just past it: the crossings parting like a
		   square root, both about as near the event's point), or an input's
		   corner between supports nearly tangent there (their other crossing
		   just before it on the edge coming in: the sliver between them
		   closes at once) */
		touching = hypot(pts[2] - pts[0], pts[3] - pts[1]) <= (t == 0 ? r->rad : 1e3 * r->eps);
		met = 0;
#if !QAWS_SCALAR_IS_FLOAT
		/* (float builds keep the first branch along the edge: past their
		   failures the convex branch reaches runs whose faces come up short
		   by the vertices' rounding) */
		if (t > 0)
#else
		if (0)
#endif
		{
			/* two fronts just met (on the double's scale, whatever the
			   tolerance): their crossings one point, or parting since a
			   touching a moment ago */
			double apart = hypot(pts[2] - pts[0], pts[3] - pts[1]), fine = 1e-9 * r->s->ext;
			met = apart <= 1e3 * fine;
			if (!met && apart <= r->rad)
			{
				double ts[3];
				unsigned int nt = sk_tangencies(a, b, ts), k;
				for (k = 0; k < nt; k++)
					if (ts[k] <= t + 1e2 * fine && ts[k] >= t - 1e2 * fine)
						met = 1;
			}
		}
		if (met)
		{
			/* two fronts met: where they cross the region between them opens
			   from nothing, a convex corner; the branch whose angle is the
			   smaller a little later */
			double dt = 1e3 * r->eps, a0, a1;
			c->branch = 0;
			a0 = sk_angle(r, c, t + dt);
			c->branch = 1;
			a1 = sk_angle(r, c, t + dt);
			c->branch = a1 < a0;
		}
		else if (touching && fabs(a->w - b->w) > 1e-12)
		{
			/* supports of different speeds born touching: a little later, the crossing where the edge coming in passes
			   from the unswept side of the one going out to its swept side */
			double dt = 1e3 * r->eps, q[4];
			if (sk_cross(a, b, t + dt, r->eps, q) == 2)
			{
				double h = 0.25 * hypot(q[2] - q[0], q[3] - q[1]);
				unsigned int k;
				for (k = 0; k < 2; k++)
				{
					double d[2], x0[2], x1[2];
					sk_dir_at(a, q + 2 * k, d);
					x0[0] = q[2 * k] - h * d[0]; x0[1] = q[2 * k + 1] - h * d[1];
					x1[0] = q[2 * k] + h * d[0]; x1[1] = q[2 * k + 1] + h * d[1];
					if (sk_resid(b, x0, t + dt) > 0 && sk_resid(b, x1, t + dt) < 0)
					{
						c->branch = (int)k;
						break;
					}
				}
			}
		}
		else if (touching)
		{
			/* the branch met first along the edge coming in, a little later */
			double dt = 1e3 * r->eps, q[4], from[2];
			if ((prev != SK_NONE || t == 0) && sk_cross(a, b, t + dt, r->eps, q) == 2)
			{
				double u0, u1;
				if (t == 0)
				{
					from[0] = a->start[0]; from[1] = a->start[1];
				}
				else
					sk_pos(r, &r->c[prev], t + dt, from);
				u0 = sk_along(a, from, q, t + dt);
				u1 = sk_along(a, from, q + 2, t + dt);
				if (a->kind == SK_LINE)
					c->branch = (u1 >= 0 && (u0 < 0 || u1 < u0));
				else
					c->branch = u1 < u0;
			}
		}
		c->tend = sk_tend(r, c);
	}
	if (prev != SK_NONE) r->c[prev].next = i;
	if (next != SK_NONE) r->c[next].prev = i;
	if (!sk_grow((void**)&r->refs, &r->caprefs, (size_t)r->nsup + 1, sizeof(unsigned int)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return i;
	}
	r->refs[out]++;
	sk_grid_corner(r, i, t);
	sk_grid_edge(r, i, t);
	if (prev != SK_NONE)
		sk_grid_edge(r, prev, t);
	return i;
}

/* an edge on e is nowhere behind its tangent: a line, or a growing circle's
   arc (the region outside it) */
static int sk_ahead(sk_sup const* e)
{
	return e->kind == SK_LINE || e->s < 0;
}

/* the corner ends at node, its path an arc */
static void sk_kill(sk_run* r, unsigned int i, unsigned int node, double t)
{
	sk_corner* c = &r->c[i];
	sk_geo g;
	if (!c->alive)
		return;
	c->alive = 0;
	r->refs[c->out]--;
	memset(&g, 0, sizeof(g));
	g.kind = c->kind == SK_CONIC ? SK_GEO_CONIC : SK_GEO_LINE;
	g.in = c->in; g.out = c->out; g.branch = c->branch; g.t0 = c->t0; g.t1 = t;
	sk_arc(r, c->node, node, c->in, c->out, c->smooth, &g);
}

/* ------------------------------------------------------------------------ */
/*  Events of a corner                                                      */
/* ------------------------------------------------------------------------ */

/* where corner c meets support e after now */
static void sk_hits(sk_run* r, unsigned int ci, unsigned int ei)
{
	sk_corner const* c = &r->c[ci];
	sk_sup const* e = &r->sup[ei];
	double tt[4], p[8], lo = r->now - r->eps_t;
	unsigned int n = 0, j;
	if (c->kind == SK_LINEAR)
	{
		double a[2];
		a[0] = c->p[0] - c->v[0] * c->t0; a[1] = c->p[1] - c->v[1] * c->t0;
		if (e->kind == SK_LINE)
		{
			double den = e->n[0] * c->v[0] + e->n[1] * c->v[1] - e->w;
			if (fabs(den) > 1e-14)
			{
				tt[0] = (e->d - e->n[0] * a[0] - e->n[1] * a[1]) / den;
				n = 1;
			}
		}
		else
		{
			double ax = a[0] - e->m[0], ay = a[1] - e->m[1];
			n = (unsigned int)sk_solve_quad(c->v[0] * c->v[0] + c->v[1] * c->v[1] - e->w * e->w, 2 * (ax * c->v[0] + ay * c->v[1]) + 2 * e->r0 * e->s * e->w,
				ax * ax + ay * ay - e->r0 * e->r0, tt);
		}
		for (j = 0; j < n; j++)
		{
			double q[2];
			if (tt[j] < lo || (e->kind == SK_CIRCLE && sk_rho(e, tt[j]) < -r->eps))
				continue;
			q[0] = a[0] + c->v[0] * tt[j];
			q[1] = a[1] + c->v[1] * tt[j];
			if (c->smooth && tt[j] <= c->t0 + r->eps_t && hypot(q[0] - c->p[0], q[1] - c->p[1]) <= r->eps)
				continue;           /* where it was born */
			sk_push(r, SK_EV_CORNER, tt[j] < r->now ? r->now : tt[j], q, ci, 0, 0);
		}
		return;
	}
	{
		sk_sup const* three[3];
		three[0] = &r->sup[c->in]; three[1] = &r->sup[c->out]; three[2] = e;
		n = sk_meet3(three, p, tt);
		for (j = 0; j < n; j++)
		{
			double q[2];
			if (tt[j] < lo || tt[j] > c->tend + r->eps_t)
				continue;
			if (e->kind == SK_CIRCLE && sk_rho(e, tt[j]) < -r->eps)
				continue;
			{
				/* this corner's crossing, not its twin's: the nearer of the two (near
				   their tangency both are close and the positions ill-conditioned) */
				double two[4], d0, d1;
				sk_cross(&r->sup[c->in], &r->sup[c->out], tt[j], r->eps, two);
				d0 = hypot(two[0] - p[2 * j], two[1] - p[2 * j + 1]);
				d1 = hypot(two[2] - p[2 * j], two[3] - p[2 * j + 1]);
				if ((c->branch ? d1 > d0 : d0 > d1) && (c->branch ? d1 : d0) > r->eps)
					continue;
				q[0] = p[2 * j]; q[1] = p[2 * j + 1];
			}
			if (tt[j] <= c->t0 + r->eps_r && hypot(q[0] - c->p[0], q[1] - c->p[1]) <= r->rad)
				continue;
			sk_push(r, SK_EV_CORNER, tt[j] < r->now ? r->now : tt[j], q, ci, 0, 0);
		}
	}
}

/* when a conic corner's angle reaches sigma (it grows towards 2 pi as its
   supports turn tangent) */
static double sk_splice_time(sk_run const* r, sk_corner const* c, double sigma)
{
	double lo = c->t0, hi = c->tend, flo, fhi;
	unsigned int i, n = 48;
	int parts = 0;
	if (c->kind != SK_CONIC || !(hi < 1e299))
		return 1e300;
	/* edges of different speeds that turn tangent the same way part there, whatever sigma: a gap from that very moment. At
	   sigma = pi no angle gets there otherwise (one of edges closing on each other, near 0, reads 2 pi by rounding). */
	if (sigma <= SK_PI + 1e-9 || fabs(r->sup[c->in].w - r->sup[c->out].w) > 1e-12)
	{
		double p[2], a[2], b[2];
		sk_pos(r, c, hi, p);
		sk_dir_at(&r->sup[c->in], p, a);
		sk_dir_at(&r->sup[c->out], p, b);
		parts = a[0] * b[0] + a[1] * b[1] > 0;
	}
	if (sigma <= SK_PI + 1e-9 || (parts && sigma >= 2 * SK_PI - 1e-12))
		return parts ? hi : 1e300;
	if (sigma >= 2 * SK_PI - 1e-12)
		return sk_angle(r, c, hi - 1e4 * r->eps_t - 1e-6 * (hi - lo)) > SK_PI ? hi : 1e300;
	flo = sk_angle(r, c, lo) - sigma;
	for (i = 1; i <= n; i++)
	{
		double t = c->t0 + (c->tend - c->t0) * i / n;
		fhi = sk_angle(r, c, i == n ? t - 1e4 * r->eps_t - 1e-6 * (c->tend - c->t0) : t) - sigma;
		if (flo < 0 && fhi >= 0)
		{
			unsigned int it;
			hi = t;
			for (it = 0; it < 80 && hi - lo > r->eps_t; it++)
			{
				double m = 0.5 * (lo + hi);
				if (sk_angle(r, c, m) - sigma >= 0) hi = m; else lo = m;
			}
			return hi;
		}
		lo = t;
		flo = fhi;
	}
	return parts ? c->tend : 1e300;
}

/* corner i's queued meeting with the supports ahead: its next kept one (a
   carries 1 + its index, so a stale copy is told apart) */
static void sk_push_cand(sk_run* r, unsigned int i)
{
	sk_corner const* c = &r->c[i];
	if (c->icand < c->ncand)
		sk_push(r, SK_EV_CORNER, c->cand[c->icand].t, c->cand[c->icand].p, i, 1 + c->icand, 0);
}

/* the splitting corner i against every support ahead of it, from time
   floor on: the earliest kept, the first queued */
static void sk_split_cands(sk_run* r, unsigned int i, double floor)
{
	sk_corner* c = &r->c[i];
	double here[2];
	unsigned int e, k, n = 0;
	sk_pos(r, c, r->now, here);
	r->collect = 1;
	r->ncoll = 0;
	for (e = 0; e < r->nsup; e++)
	{
		if (!r->refs[e] || e == c->in || e == c->out)
			continue;
		if (sk_resid(&r->sup[e], here, r->now) < -r->eps)
			continue;
		if (c->kind == SK_LINEAR && r->sup[e].kind == SK_LINE)
		{
			sk_sup const* q = &r->sup[e];
			if (q->n[0] * c->v[0] + q->n[1] * c->v[1] - q->w >= 0)
				continue;
		}
		sk_hits(r, i, e);
	}
	r->collect = 0;
	c = &r->c[i];
	c->more = 0;
	for (k = 0; k < r->ncoll; k++)
	{
		sk_event const* f = &r->coll[k];
		unsigned int j;
		if (!(f->t > floor))
			continue;
		if (n == SK_CANDS && f->t >= c->cand[n - 1].t)
		{
			c->more = 1;
			continue;
		}
		if (n == SK_CANDS)
		{
			c->more = 1;
			n--;
		}
		for (j = n; j > 0 && c->cand[j - 1].t > f->t; j--)
			c->cand[j] = c->cand[j - 1];
		c->cand[j].t = f->t;
		c->cand[j].p[0] = f->p[0];
		c->cand[j].p[1] = f->p[1];
		n++;
	}
	c->ncand = n;
	c->icand = 0;
	sk_push_cand(r, i);
}

/* corner i's queued meeting came and went: the next */
static void sk_next_cand(sk_run* r, unsigned int i, unsigned int a)
{
	sk_corner* c = &r->c[i];
	if (!c->alive || a != 1 + c->icand)
		return;
	c->icand++;
	if (c->icand < c->ncand)
		sk_push_cand(r, i);
	else if (c->more)
		sk_split_cands(r, i, c->cand[c->ncand - 1].t);
}

static void sk_candidates(sk_run* r, unsigned int i)
{
	sk_corner const* c = &r->c[i];
	unsigned int j = c->next, k = c->prev, e;
	double theta;
	if (c->fake)
	{
		/* a marker on a circle: it ends at the centre, or where the skeleton
		   meets its ray (a neighbour's support) */
		sk_sup const* a = &r->sup[c->in];
		if (a->kind == SK_CIRCLE && a->s > 0 && a->r0 / a->w >= r->now)
			sk_push(r, SK_EV_CORNER, a->r0 / a->w, a->m, i, 0, 0);
		if (j != i && r->c[j].out != c->in)
			sk_hits(r, i, r->c[j].out);
		if (k != i && r->c[k].in != c->in)
			sk_hits(r, i, r->c[k].in);
		return;
	}
	if (j != i && r->c[j].out != c->in && r->c[j].out != c->out)
		sk_hits(r, i, r->c[j].out);
	if (k != i && r->c[k].in != c->out && r->c[k].in != c->in)
		sk_hits(r, i, r->c[k].in);
	/* a smooth neighbour meets this one's far support too: from this side
	   the meeting is at the neighbour's tangency, a double root (between
	   arcs it is found all the same unless the speeds differ) */
	if (j != i && r->c[j].smooth && !r->c[j].fake && r->c[j].kind == SK_LINEAR && (r->sup[r->c[j].out].kind == SK_LINE || r->sup[r->c[j].in].kind == SK_LINE || fabs(r->sup[c->in].w - r->sup[r->c[j].out].w) > 1e-12) && c->in != r->c[j].out && c->in != r->c[j].in)
		sk_hits(r, j, c->in);
	if (k != i && k != j && r->c[k].smooth && !r->c[k].fake && r->c[k].kind == SK_LINEAR && (r->sup[r->c[k].in].kind == SK_LINE || r->sup[r->c[k].out].kind == SK_LINE || fabs(r->sup[c->out].w - r->sup[r->c[k].in].w) > 1e-12) && c->out != r->c[k].in && c->out != r->c[k].out)
		sk_hits(r, k, c->out);
	/* its circles shrinking to their centres */
	for (e = 0; e < 2; e++)
	{
		sk_sup const* a = &r->sup[e ? c->out : c->in];
		if (a->kind == SK_CIRCLE && a->s > 0 && a->r0 / a->w >= r->now && a->r0 / a->w <= c->tend + r->eps_t)
			sk_push(r, SK_EV_CORNER, a->r0 / a->w, a->m, i, 0, 0);
	}
	/* a conic corner born at its supports' tangency: its angle just after */
	theta = c->smooth ? SK_PI : sk_angle(r, c, c->kind == SK_CONIC ? c->t0 + 1e3 * r->eps_t : c->t0);
	if (c->kind == SK_CONIC && c->tend < 1e299)
	{
		double ts = sk_splice_time(r, c, r->s->sigma), q[2];
		if (ts < 1e299)
		{
			sk_pos(r, c, ts, q);
			sk_push(r, SK_EV_SPLICE, ts, q, i, 0, 0);
		}
		else
		{
			/* a convex corner whose supports part: it meets its twin there */
			sk_pos(r, c, c->tend, q);
			sk_push(r, SK_EV_TANGENT, c->tend, q, i, 0, 0);
		}
	}
	/* every support ahead of it: a reflex corner splits edges; between
	   lines a convex one never does first (its edges meet the other front
	   no later), but between arcs bending in it can */
	if (!(theta > SK_PI + 1e-9) && (c->smooth || (sk_ahead(&r->sup[c->in]) && sk_ahead(&r->sup[c->out]))))
		return;
	sk_split_cands(r, i, -1e300);
}

/* support a's touchings with supports from .. upto after floor: the earliest
   kept, the first queued */
static void sk_touch_find(sk_run* r, unsigned int a, double floor, unsigned int after)
{
	sk_touches* lst = &r->sq[a];
	unsigned int b, from = lst->from, upto = lst->upto;
	lst->n = lst->i = 0;
	lst->more = 0;
	for (b = from; b < upto; b++)
	{
		sk_sup const* x = &r->sup[a];
		sk_sup const* y = &r->sup[b];
		double ts[3], p[2];
		unsigned int n, i;
		if (b == a || (x->kind == SK_LINE && y->kind == SK_LINE) || !r->refs[b])
			continue;           /* (a support without edges has none again) */
		n = sk_tangencies(x, y, ts);
		for (i = 0; i < n; i++)
		{
			double t = ts[i];
			/* (edges on one line are touched at one time: past the last one kept, by time, then in their order) */
			if (after == SK_NONE ? !(t > r->now + r->eps_t) : !(t > floor || (t == floor && b > after)))
				continue;
			if ((x->kind == SK_CIRCLE && sk_rho(x, t) < r->eps) || (y->kind == SK_CIRCLE && sk_rho(y, t) < r->eps))
				continue;
			{
				/* the supports come into contact (apart before, crossing after);
				   at a parting tangency their crossings' corners just meet */
				double h = 1e-6 * r->s->ext + 1e3 * r->eps_t, q[4];
				if (sk_cross(x, y, t - h, 0, q) != 0 || sk_cross(x, y, t + h, 0, q) == 0)
					continue;
			}
			if (x->kind != y->kind)
			{
				sk_sup const* l = x->kind == SK_LINE ? x : y;
				sk_sup const* c = x->kind == SK_LINE ? y : x;
				double h = l->n[0] * c->m[0] + l->n[1] * c->m[1] - l->d - l->w * t;
				p[0] = c->m[0] - h * l->n[0];
				p[1] = c->m[1] - h * l->n[1];
			}
			else
			{
				double dx = y->m[0] - x->m[0], dy = y->m[1] - x->m[1], dd = hypot(dx, dy), rx = sk_rho(x, t), ry = sk_rho(y, t), u;
				if (!(dd > r->eps))
					continue;
				/* external: rx along the line of centres; x inside y: -rx */
				u = fabs(dd - (ry - rx)) <= fabs(dd - (rx + ry)) && fabs(dd - (ry - rx)) <= fabs(dd - (rx - ry)) ? -rx : rx;
				p[0] = x->m[0] + u * dx / dd;
				p[1] = x->m[1] + u * dy / dd;
			}
			{
				unsigned int j;
				if (lst->n == SK_CANDS && t >= lst->v[lst->n - 1].t)
				{
					lst->more = 1;
					continue;
				}
				if (lst->n == SK_CANDS)
				{
					lst->more = 1;
					lst->n--;
				}
				for (j = lst->n; j > 0 && lst->v[j - 1].t > t; j--)
					lst->v[j] = lst->v[j - 1];
				lst->v[j].t = t;
				lst->v[j].p[0] = p[0];
				lst->v[j].p[1] = p[1];
				lst->v[j].b = b;
				lst->n++;
			}
		}
	}
	if (lst->n)
		sk_push(r, SK_EV_SQUEEZE, lst->v[0].t, lst->v[0].p, 1, a, lst->v[0].b);
}

/* support a against supports from on (as they are now) */
static void sk_squeezes(sk_run* r, unsigned int a, unsigned int from)
{
	unsigned int n = r->capsq;
	if (!sk_grow((void**)&r->sq, &r->capsq, r->nsup, sizeof(sk_touches)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	if (r->capsq > n)
		memset(r->sq + n, 0, sizeof(sk_touches) * (r->capsq - n));
	r->sq[a].from = from;
	r->sq[a].upto = r->nsup;
	sk_touch_find(r, a, -1e300, SK_NONE);
}

/* support a's queued touching came and went (tag: the event's 1 + index): the next */
static void sk_next_touch(sk_run* r, unsigned int a, unsigned int tag)
{
	sk_touches* l;
	if (a >= r->capsq || !r->refs[a])
		return;
	l = &r->sq[a];
	if (tag != 1 + l->i)
		return;
	l->i++;
	if (l->i < l->n)
		sk_push(r, SK_EV_SQUEEZE, l->v[l->i].t, l->v[l->i].p, 1 + l->i, a, l->v[l->i].b);
	else if (l->more)
		sk_touch_find(r, a, l->v[l->n - 1].t, l->v[l->n - 1].b);
}

static void sk_event_at(sk_run* r, double const* p, double t);
static double sk_loop_area(sk_run const* r, unsigned int i, double t);

/* a new support: a circle growing from p at time t at speed w */
static unsigned int sk_support_circle(sk_run* r, double const* p, double t, double w, unsigned int node)
{
	sk_sup* g;
	if (!sk_grow((void**)&r->sup, &r->capsup, (size_t)r->nsup + 1, sizeof(sk_sup)) ||
		!sk_grow((void**)&r->refs, &r->caprefs, (size_t)r->nsup + 1, sizeof(unsigned int)))
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		return SK_NONE;
	}
	g = &r->sup[r->nsup];
	memset(g, 0, sizeof(*g));
	g->kind = SK_CIRCLE;
	g->m[0] = p[0]; g->m[1] = p[1];
	g->s = -1;
	g->r0 = -w * t;
	g->w = w;
	g->na = g->nb = node;
	g->path = g->curve = g->span = SK_NONE;
	r->refs[r->nsup] = 0;
	return r->nsup++;
}

/* a corner with a circle among its supports */
static int sk_curved(sk_run const* r, sk_corner const* c)
{
	return r->sup[c->in].kind == SK_CIRCLE || r->sup[c->out].kind == SK_CIRCLE;
}

/* two supports on one circle (to the rounding of a fit: circles this close
   only meet tangentially, and their crossings mean nothing) */
static int sk_same_circle(sk_run const* r, sk_sup const* a, sk_sup const* b)
{
	double tol = r->eps_r + 1e-6 * (fabs(a->r0) + fabs(b->r0));
	return a->kind == SK_CIRCLE && b->kind == SK_CIRCLE && a->s == b->s && fabs(a->w - b->w) <= 1e-12 &&
		hypot(a->m[0] - b->m[0], a->m[1] - b->m[1]) <= tol && fabs(a->r0 - b->r0) <= tol;
}

/* corner c is at p at time t: by its position, or, with a circle among its
   supports, by both supports passing through p (near a tangency the
   position is ill-conditioned: it moves like a square root of the time,
   and the supports' residuals are second order along the tangent) */
static int sk_at(sk_run const* r, sk_corner const* c, double const* p, double t)
{
	double q[2], d;
	sk_pos(r, c, t, q);
	d = hypot(q[0] - p[0], q[1] - p[1]);
	if (d <= r->eps)
		return 1;
	if (c->in == c->out || sk_same_circle(r, &r->sup[c->in], &r->sup[c->out]))
		return d <= r->rad;  /* on one circle: the residual says nothing, the position is well
		                        conditioned (moving radially); to a fit's rounding */
	if (d > r->far || (r->sup[c->in].kind == SK_LINE && r->sup[c->out].kind == SK_LINE))
		return 0;
	{
		/* the residuals to the tolerance; a little past it when the corner is
		   right there (a point solved at a near double root is good to half
		   the digits) */
		double ra = fabs(sk_resid(&r->sup[c->in], p, t)), rb = fabs(sk_resid(&r->sup[c->out], p, t));
		double tol = d <= 10 * r->eps_r ? 10 * r->eps_r : r->eps_r;
		if (!(ra <= tol && rb <= tol))
			return 0;
	}
	if (c->kind == SK_CONIC)
	{
		/* both crossings of the supports pass through p: the corner is there
		   only when its own is the nearer, unless the supports touch now
		   (their crossings one point, apart only by the time's rounding) or
		   are about to (closing in, the twins about to meet); just past a
		   touching they part and each is where it is */
		double x[4], ts[3];
		unsigned int nt, k;
		if (sk_cross(&r->sup[c->in], &r->sup[c->out], t, r->eps, x) == 2)
		{
			double dn = hypot(x[2 * c->branch] - p[0], x[2 * c->branch + 1] - p[1]);
			double df = hypot(x[2 - 2 * c->branch] - p[0], x[3 - 2 * c->branch] - p[1]);
			if (df < dn)
			{
				nt = sk_tangencies(&r->sup[c->in], &r->sup[c->out], ts);
				for (k = 0; k < nt; k++)
					if ((ts[k] >= t && ts[k] <= t + r->rad) ||
						(ts[k] >= t - r->eps_r && hypot(x[2] - x[0], x[3] - x[1]) <= 1e3 * r->eps))
						return 1;
				return 0;
			}
		}
	}
	return 1;
}

static void sk_settle(sk_run* r, unsigned int i, int spike, double t);

/* corners a and b made neighbours: the events of their meeting */
static void sk_link(sk_run* r, unsigned int a, unsigned int b)
{
	r->c[a].next = b;
	r->c[b].prev = a;
	sk_grid_edge(r, a, r->now);
	if (a == b || !r->c[a].alive || !r->c[b].alive)
		return;
	if (r->c[b].out != r->c[a].in && r->c[b].out != r->c[a].out)
		sk_hits(r, a, r->c[b].out);
	if (r->c[a].in != r->c[b].out && r->c[a].in != r->c[b].in)
		sk_hits(r, b, r->c[a].in);
}

/* the reflex corner opens a circle at its point */
static void sk_splice(sk_run* r, unsigned int i, double t)
{
	sk_corner* c = &r->c[i];
	double p[2];
	unsigned int node, g, prev = c->prev, next = c->next, in = c->in, out = c->out, c1, c2;
	int sp1 = 0, sp2 = 0;
	if (t <= c->t0 + r->eps_t)
	{
		p[0] = c->p[0]; p[1] = c->p[1];     /* where it was born */
	}
	else
		sk_pos(r, c, t, p);
	node = sk_node(r, p, t);
	sk_kill(r, i, node, t);
	g = sk_support_circle(r, p, t, r->sup[in].w > r->sup[out].w ? r->sup[in].w : r->sup[out].w, node);   /* (the faster edge's speed) */
	if (g == SK_NONE)
		return;
	sk_squeezes(r, g, 0);
	{
		/* the corners that split edges meet the opened circle too */
		unsigned int j;
		for (j = 0; j < r->nc; j++)
		{
			sk_corner const* d = &r->c[j];
			double here[2];
			if (!d->alive || d->fake)
				continue;
			/* only reflex ones among these (and with sigma at pi a reflex one
			   opens at once) */
			if (d->smooth || (sk_ahead(&r->sup[d->in]) && sk_ahead(&r->sup[d->out])))
				if (d->smooth || r->s->sigma <= SK_PI + 1e-9 || !(sk_angle(r, d, t) > SK_PI + 1e-9))
					continue;
			sk_pos(r, d, t, here);
			if (sk_resid(&r->sup[g], here, t) < -r->eps)
				continue;
			sk_hits(r, j, g);
		}
	}
	c1 = sk_corner_new(r, p, t, in, g, prev, next, node, &sp1);
	if (c1 == SK_NONE)
		return;
	c2 = sk_corner_new(r, p, t, g, out, c1, next, node, &sp2);
	if (c2 == SK_NONE)
		return;
	{
		/* the opened circle is tangent to both neighbours by construction:
		   smooth corners at the tangent points, whatever the rounding says
		   (a neighbour slower than the circle crosses it: a conic corner) */
		unsigned int k;
		for (k = 0; k < 2; k++)
		{
			sk_corner* d = &r->c[k ? c2 : c1];
			sk_sup const* e = &r->sup[k ? out : in];
			if (d->smooth)
				continue;
			if (fabs(e->w - r->sup[g].w) > 1e-12)
			{
				/* a slower neighbour: the crossing behind the point along it (where it enters the circle), or ahead (where
				   it leaves it) */
				double q[4], dir[2], dt = 1e3 * r->eps_t;
				if (d->kind == SK_CONIC && sk_cross(&r->sup[d->in], &r->sup[d->out], t + dt, r->eps, q) == 2)
				{
					double u0, u1;
					sk_dir_at(e, p, dir);
					u0 = (q[0] - p[0]) * dir[0] + (q[1] - p[1]) * dir[1];
					u1 = (q[2] - p[0]) * dir[0] + (q[3] - p[1]) * dir[1];
					d->branch = k ? u1 > u0 : u1 < u0;
				}
				continue;
			}
			d->kind = SK_LINEAR;
			d->smooth = 1;
			d->tend = 1e300;
			if (e->kind == SK_LINE)
			{
				d->v[0] = e->w * e->n[0]; d->v[1] = e->w * e->n[1];
			}
			else
			{
				double x = p[0] - e->m[0], y = p[1] - e->m[1], l = hypot(x, y);
				d->v[0] = l > 0 ? -e->s * e->w * x / l : 0;
				d->v[1] = l > 0 ? -e->s * e->w * y / l : 0;
			}
			if (k) sp2 = 0; else sp1 = 0;
		}
		/* their paths changed: where they pass again */
		sk_grid_corner(r, c1, t);
		sk_grid_corner(r, c2, t);
		sk_grid_edge(r, c1, t);
		sk_grid_edge(r, c2, t);
		sk_grid_edge(r, r->c[c1].prev, t);
	}
	sk_settle(r, c1, sp1, t);
	sk_settle(r, c2, sp2, t);
}

/* a corner between coincident opposite supports at time t: the edges lie on
   one curve, and the corner runs along it to the nearer end; both ends at
   once when they are as near */
static void sk_spike(sk_run* r, unsigned int i, double t)
{
	unsigned int guard = 0;
	while (r->st == QAWS_STATUS_OK && guard++ < 1000000)
	{
		sk_corner* c = &r->c[i];
		unsigned int a = c->prev, b = c->next, m, node, in = c->in, out = c->out;
		double pa[2], pb[2], here[2], sa, sb, q[2];
		sk_sup const* e = &r->sup[out];
		sk_geo g;
		int sp = 0;
		sk_pos(r, c, t, here);
		if (a == i)
		{
			sk_kill(r, i, sk_node(r, here, t), t);
			return;
		}
		sk_pos(r, &r->c[a], t, pa);
		sk_pos(r, &r->c[b], t, pb);
		sa = sk_along(e, here, pa, t);
		sb = sk_along(e, here, pb, t);
		if (a == b || fabs(sa - sb) <= r->eps)
		{
			q[0] = 0.5 * (pa[0] + pb[0]); q[1] = 0.5 * (pa[1] + pb[1]);
			sb = sa;
		}
		else if (sb < sa) { q[0] = pb[0]; q[1] = pb[1]; }
		else { q[0] = pa[0]; q[1] = pa[1]; }
		node = sk_node(r, q, t);
		/* the run along the support */
		memset(&g, 0, sizeof(g));
		if (e->kind == SK_LINE)
			g.kind = SK_GEO_LINE;
		else
		{
			g.kind = SK_GEO_CIRCLE;
			g.m[0] = e->m[0]; g.m[1] = e->m[1];
			g.rho = fabs(sk_rho(e, t));
			g.a0 = atan2(here[1] - e->m[1], here[0] - e->m[0]);
			g.sweep = e->s * sk_angle_along(e, here, q);
		}
		c->alive = 0;
		r->refs[c->out]--;
		sk_arc(r, c->node, node, in, out, 0, &g);
		if (a == b)
		{
			sk_kill(r, a, node, t);
			return;
		}
		if (fabs(sa - sb) <= r->eps)
		{
			unsigned int aa = r->c[a].prev, bb = r->c[b].next, ain = r->c[a].in, bout = r->c[b].out;
			sk_kill(r, a, node, t);
			sk_kill(r, b, node, t);
			if (aa == b)
				return;                    /* the loop was these three */
			if (ain == bout)
			{
				sk_link(r, aa, bb);
				return;
			}
			m = sk_corner_new(r, q, t, ain, bout, aa, bb, node, &sp);
		}
		else if (sb < sa)
		{
			unsigned int bb = r->c[b].next, bout = r->c[b].out;
			sk_kill(r, b, node, t);
			if (bout == in)
			{
				sk_link(r, a, bb);
				return;
			}
			m = sk_corner_new(r, q, t, in, bout, a, bb, node, &sp);
		}
		else
		{
			unsigned int aa = r->c[a].prev, ain = r->c[a].in;
			sk_kill(r, a, node, t);
			if (ain == out)
			{
				sk_link(r, aa, b);
				return;
			}
			m = sk_corner_new(r, q, t, ain, out, aa, b, node, &sp);
		}
		if (m == SK_NONE)
			return;
		if (!sp)
		{
			sk_settle(r, m, 0, t);
			return;
		}
		i = m;
	}
}

/* a circle opened at p at time t */
static int sk_opened_at(sk_sup const* e, double const* p, double t)
{
	return e->kind == SK_CIRCLE && !e->input && sk_rho(e, t) == 0 && e->m[0] == p[0] && e->m[1] == p[1];
}

static void sk_settle(sk_run* r, unsigned int i, int spike, double t)
{
	sk_corner* c;
	double q[2];
	int fresh;
	if (i == SK_NONE || !r->c[i].alive)
		return;
	c = &r->c[i];
	sk_pos(r, c, t, q);
	if (c->next == i && !c->fake)
	{
		sk_kill(r, i, sk_node(r, q, t), t);
		return;
	}
	if (spike)
	{
		sk_spike(r, i, t);
		return;
	}
	if (!c->fake && c->next == c->prev && r->c[c->next].in == c->out && r->c[c->next].out == c->in)
	{
		/* two corners left on the same two supports */
		double pts[4];
		unsigned int node, o = c->next;
		if (r->sup[c->in].kind == SK_LINE && r->sup[c->out].kind == SK_LINE)
		{
			node = sk_node(r, q, t);
			sk_kill(r, i, node, t);
			sk_kill(r, o, node, t);
			return;
		}
		(void)pts;
	}
	/* other corners already here (a spike run to an event's point): one
	   event with them; corners born with this one are not counted */
	{
		unsigned int j, k;
		sk_grid_query(r, 0, q, t, r->nc);
		for (k = 0; k < r->nfound; k++)
		{
			sk_corner const* o;
			double w[2];
			j = r->found[k];
			o = &r->c[j];
			if (j == i || !o->alive || o->fake || (fabs(o->t0 - c->t0) <= r->eps_t && (o->node == c->node || hypot(o->p[0] - c->p[0], o->p[1] - c->p[1]) <= r->eps)))
				continue;
			/* the other crossing of the same two supports (just past their
			   touching both pass through here) */
			if (c->kind == SK_CONIC && o->kind == SK_CONIC && o->in == c->in && o->out == c->out && o->branch != c->branch)
				continue;
			(void)w;
			if (sk_at(r, o, q, t))
			{
				int m = r->merge;
				r->merge = 1;
				sk_event_at(r, q, t);
				r->merge = m;
				return;
			}
		}
	}
	/* (a circle just opened here leaves nothing open beside it, whatever the rounding says) */
	fresh = sk_opened_at(&r->sup[c->in], c->p, t) || sk_opened_at(&r->sup[c->out], c->p, t);
	/* supports that touch here and part at once (a smooth joint between edges of different weights, the faster drawing
	   away): a gap, which a circle opened here fills */
	if (c->kind == SK_CONIC && fabs(r->sup[c->in].w - r->sup[c->out].w) > 1e-12 && !fresh)
	{
		double qx[4];
		if (sk_cross(&r->sup[c->in], &r->sup[c->out], t + 1e3 * r->eps_t, r->eps, qx) == 0)
		{
			sk_splice(r, i, t);
			return;
		}
	}
	/* a reflex corner past the splice angle opens at once */
	if (!c->smooth && !fresh && r->s->sigma < 2 * SK_PI - 1e-12 && sk_angle(r, c, c->kind == SK_CONIC ? t + 1e3 * r->eps_t : t) > r->s->sigma + 1e-9)
	{
		sk_splice(r, i, t);
		return;
	}
	sk_candidates(r, i);
}

/* ------------------------------------------------------------------------ */
/*  The generalised intersection event                                      */
/* ------------------------------------------------------------------------ */

typedef struct sk_chain
{
	unsigned int in, out;       /* supports: the first edge, the last */
	unsigned int cin, cout;     /* the corners before the first edge and after the last */
	double ang;                 /* of the ray back along the first edge */
} sk_chain;

static int sk_cmp_chain(void const* a, void const* b)
{
	double x = ((sk_chain const*)a)->ang, y = ((sk_chain const*)b)->ang;
	return x < y ? -1 : (x > y ? 1 : 0);
}

/* a loop of one circle, from p */
static void sk_bubble(sk_run* r, unsigned int e, double const* p, double t, unsigned int node)
{
	int sp;
	unsigned int f;
	sk_sup const* c = &r->sup[e];
	double q[2], l = hypot(p[0] - c->m[0], p[1] - c->m[1]);
	q[0] = p[0]; q[1] = p[1];
	if (l > 0)
	{
		/* its node on the circle */
		q[0] = c->m[0] + sk_rho(c, t) * (p[0] - c->m[0]) / l;
		q[1] = c->m[1] + sk_rho(c, t) * (p[1] - c->m[1]) / l;
		node = sk_node(r, q, t);
	}
	f = sk_corner_new(r, q, t, e, e, SK_NONE, SK_NONE, node, &sp);
	if (f != SK_NONE)
		sk_candidates(r, f);
}

static void sk_event_at(sk_run* r, double const* p_in, double t)
{
	double p[2];
	unsigned int i, ncons = 0, nsplit = 0, nch = 0, node = 0, stamp = ++r->stamp, k, n0 = r->nc, seen;
	unsigned int *cons = NULL, *split = NULL;
	sk_chain* ch = NULL;
	unsigned int* fresh = NULL;
	int* spikes = NULL;
	unsigned int touch[2];
	int merge = r->merge, skipped = 0;
	touch[0] = r->touch[0]; touch[1] = r->touch[1];
	r->touch[0] = r->touch[1] = SK_NONE;
	p[0] = p_in[0];
	if (++r->depth > 64)
	{
		/* events re-triggering one another at one point */
		r->depth--;
		r->st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	p[1] = p_in[1];
	cons = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (n0 + 1)));
	split = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (n0 + 1)));
	if (!cons || !split)
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* the corners at p; a circle's marker only when the circle ends here */
collect:
	ncons = nsplit = 0;
	stamp = ++r->stamp;
	sk_grid_query(r, 0, p, t, n0);
	for (k = 0; k < r->nfound; k++)
	{
		sk_corner const* c;
		i = r->found[k];
		c = &r->c[i];
		if (!c->alive)
			continue;
		if (c->fake && c->next == i && !(r->sup[c->in].kind == SK_CIRCLE && fabs(sk_rho(&r->sup[c->in], t)) <= r->eps))
			continue;
		/* corners this point's earlier event made at this time are its result */
		if (!merge && !c->fake && !c->initial && (sk_curved(r, c)
			? c->t0 >= t - r->eps_r && hypot(c->p[0] - p[0], c->p[1] - p[1]) <= r->rad
			: c->t0 >= t - r->eps_t && hypot(c->p[0] - p[0], c->p[1] - p[1]) <= r->eps))
		{
			skipped |= sk_at(r, c, p, t);
			continue;
		}
		if (sk_at(r, c, p, t))
		{
			r->tag[i] = stamp;
			cons[ncons++] = i;
		}
	}
	/* but one between two corners that meet here meets with them: a sliver that closes right after it was cut off */
	for (k = 0; k < r->nfound && skipped; k++)
	{
		sk_corner const* c;
		i = r->found[k];
		c = &r->c[i];
		if (c->alive && r->tag[i] != stamp && c->prev != c->next && r->tag[c->prev] == stamp && r->tag[c->next] == stamp && sk_at(r, c, p, t))
		{
			r->tag[i] = stamp;
			cons[ncons++] = i;
		}
	}
	/* the edges through p (between two corners not at p) */
	sk_grid_query(r, 1, p, t, n0);
	for (k = 0; k < r->nfound; k++)
	{
		sk_corner const* c;
		sk_sup const* e;
		double a[2], b[2], s, l;
		i = r->found[k];
		c = &r->c[i];
		if (!c->alive || r->tag[i] == stamp || r->tag[c->next] == stamp)
			continue;
		e = &r->sup[c->out];
		if (fabs(sk_resid(e, p, t)) > (e->kind == SK_LINE ? r->eps : r->eps_r))
			continue;
		if (c->next == i)
		{
			/* a whole circle */
			split[nsplit++] = i;
			continue;
		}
		sk_pos(r, c, t, a);
		sk_pos(r, &r->c[c->next], t, b);
		s = sk_along(e, a, p, t);
		l = sk_along(e, a, b, t);
		if (s > r->eps && s < l - r->eps)
			split[nsplit++] = i;
	}
	if (!(ncons >= 2 || (ncons == 1 && (nsplit > 0 || r->c[cons[0]].next == cons[0])) || nsplit >= 2))
	{
		/* nothing here but corners born a moment ago nearby: a meeting with
		   them, not this point's earlier event's result */
		if (!merge && skipped && ncons + nsplit > 0)
		{
			merge = 1;
			goto collect;
		}
		goto done;
	}
	if (touch[0] != SK_NONE)
	{
		/* supports touching where one has no edge: nothing meets (the corners
		   of a circle opened a moment ago are within the tolerances of each
		   other, not at an event) */
		unsigned int z, y, has[2] = { 0, 0 };
		for (z = 0; z < ncons + nsplit; z++)
		{
			sk_corner const* c = &r->c[z < ncons ? cons[z] : split[z - ncons]];
			for (y = 0; y < 2; y++)
				if (c->out == touch[y] || (z < ncons && c->in == touch[y]))
					has[y] = 1;
		}
		if (!has[0] || !has[1])
			goto done;
	}
	if (ncons == 0 && nsplit == 2)
	{
		/* two edges touching: a squeeze only when they face each other across
		   the unswept side (their inward normals opposite), not one behind
		   the other */
		double na[2], nb[2];
		unsigned int z;
		for (z = 0; z < 2; z++)
		{
			sk_sup const* e = &r->sup[r->c[split[z]].out];
			double* nn = z ? nb : na;
			if (e->kind == SK_LINE) { nn[0] = e->n[0]; nn[1] = e->n[1]; }
			else
			{
				double x = e->m[0] - p[0], y = e->m[1] - p[1], l = hypot(x, y);
				nn[0] = l > 0 ? e->s * x / l : 0;
				nn[1] = l > 0 ? e->s * y / l : 0;
			}
		}
		if (na[0] * nb[0] + na[1] * nb[1] > -0.5)
			goto done;
	}
	{
		/* among circles the point is good to the clustering's tolerance: the
		   exact meeting of three of the supports there, when near */
		unsigned int sup[3], ns = 0, z, curved = 0;
		for (z = 0; z < ncons + nsplit && ns < 3; z++)
		{
			sk_corner const* c = &r->c[z < ncons ? cons[z] : split[z - ncons]];
			unsigned int e2[2], y, w;
			e2[0] = c->in; e2[1] = c->out;
			for (y = 0; y < 2 && ns < 3; y++)
			{
				if (z >= ncons && y == 0) continue;     /* an edge through p: its own support */
				for (w = 0; w < ns && sup[w] != e2[y]; w++) {}
				if (w == ns) sup[ns++] = e2[y];
			}
		}
		for (z = 0; z < ns; z++) if (r->sup[sup[z]].kind == SK_CIRCLE) curved = 1;
		if (ns == 2 && curved)
		{
			/* two supports: their crossings meet at a tangency, the exact one near */
			double ts[3], q[4];
			unsigned int nt = sk_tangencies(&r->sup[sup[0]], &r->sup[sup[1]], ts);
			for (z = 0; z < nt; z++)
				if (fabs(ts[z] - t) <= r->eps_r)
				{
					sk_cross(&r->sup[sup[0]], &r->sup[sup[1]], ts[z], r->eps, q);
					if (hypot(0.5 * (q[0] + q[2]) - p[0], 0.5 * (q[1] + q[3]) - p[1]) <= r->rad)
					{
						p[0] = 0.5 * (q[0] + q[2]);
						p[1] = 0.5 * (q[1] + q[3]);
						if (ts[z] > t) t = ts[z];
					}
					break;
				}
		}
		if (ns == 3 && curved)
		{
			sk_sup const* three[3];
			double q[8], tq[4];
			unsigned int nq, best = 4;
			double bd = r->rad;
			three[0] = &r->sup[sup[0]]; three[1] = &r->sup[sup[1]]; three[2] = &r->sup[sup[2]];
			nq = sk_meet3(three, q, tq);
			for (z = 0; z < nq; z++)
			{
				double d = hypot(q[2 * z] - p[0], q[2 * z + 1] - p[1]);
				if (d <= bd && fabs(tq[z] - t) <= r->eps_r) { bd = d; best = z; }
			}
			if (best < 4)
			{
				/* kept only when it fits the three supports better (near a double
				   root the solve itself is good to half the digits) */
				double before = 0, after = 0, tt = tq[best] > t ? tq[best] : t, w;
				for (z = 0; z < 3; z++)
				{
					w = fabs(sk_resid(three[z], p, t)); if (w > before) before = w;
					w = fabs(sk_resid(three[z], q + 2 * best, tt)); if (w > after) after = w;
				}
				if (after < before)
				{
					p[0] = q[2 * best]; p[1] = q[2 * best + 1];
					t = tt;
				}
			}
		}
	}
	node = sk_node(r, p, t);
	ch = (sk_chain*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sk_chain), (ncons + nsplit + 1)));
	fresh = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (ncons + nsplit + 1)));
	spikes = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (ncons + nsplit + 1)));
	if (!ch || !fresh || !spikes)
	{
		r->st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* runs of consecutive corners at p; a loop all at p closes, but an arc
	   between two of them that runs round its circle stays as a loop (a
	   bubble) */
	for (k = 0; k < ncons; k++)
	{
		unsigned int a = cons[k], b, w;
		if (r->tag[r->c[a].prev] == stamp && r->c[a].prev != a)
		{
			unsigned int n = 0;
			w = r->c[a].prev;
			while (w != a && r->tag[w] == stamp && n++ < r->nc) w = r->c[w].prev;
			if (w != a)
				continue;
			for (w = r->c[a].next; w != a; w = r->c[w].next)
				if (w < a) break;
			if (w != a)
				continue;
			ch[nch].in = SK_NONE;
			ch[nch].cin = a;
			nch++;
			continue;
		}
		b = a;
		while (r->tag[r->c[b].next] == stamp && r->c[b].next != a)
			b = r->c[b].next;
		ch[nch].in = r->c[a].in;
		ch[nch].out = r->c[b].out;
		ch[nch].cin = r->c[a].prev;
		ch[nch].cout = r->c[b].next;
		ch[nch].ang = (double)a;          /* the run's first corner, for the bubbles */
		nch++;
	}
	/* bubbles: arcs between two corners of a run going round their circle */
	for (k = 0; k < nch; k++)
	{
		unsigned int a = ch[k].in == SK_NONE ? ch[k].cin : (unsigned int)ch[k].ang, w = a, n = 0;
		do
		{
			unsigned int nx = r->c[w].next;
			sk_sup const* e = &r->sup[r->c[w].out];
			if (r->tag[nx] != stamp || (ch[k].in != SK_NONE && w == r->c[ch[k].cout].prev && nx == ch[k].cout))
				break;
			if (e->kind == SK_CIRCLE && fabs(sk_rho(e, t)) > r->eps)
			{
				/* the arc's extent shrinking to 0 (it vanishes) or growing to a whole
				   turn (a bubble): its trend before the event, away from where the
				   two corners are too close to order */
				double pa[2], pb[2], q[2], born = r->c[w].t0 > r->c[nx].t0 ? r->c[w].t0 : r->c[nx].t0, t1, t2, e1, e2;
				t1 = t - 0.2 * (t - born);
				t2 = t - 0.1 * (t - born);
				sk_pos(r, &r->c[w], t1, pa);
				sk_pos(r, &r->c[nx], t1, pb);
				e1 = sk_angle_along(e, pa, pb);
				sk_pos(r, &r->c[w], t2, pa);
				sk_pos(r, &r->c[nx], t2, pb);
				e2 = sk_angle_along(e, pa, pb);
				if (e2 > e1 && e2 > SK_PI)
				{
					q[0] = p[0]; q[1] = p[1];
					sk_bubble(r, r->c[w].out, q, t, node);
				}
			}
			w = nx;
		} while (w != a && n++ < r->nc);
	}
	for (k = 0; k < nsplit; k++)
	{
		unsigned int d = split[k];
		ch[nch].in = ch[nch].out = r->c[d].out;
		ch[nch].cin = d;
		ch[nch].cout = r->c[d].next;
		nch++;
	}
	for (k = 0; k < ncons; k++)
		sk_kill(r, cons[k], node, t);
	/* drop the closed loops, then the chains by angle round p */
	for (i = k = 0; i < nch; i++)
		if (ch[i].in != SK_NONE)
		{
			double dir[2];
			sk_sup const* e;
			ch[k] = ch[i];
			e = &r->sup[ch[k].in];
			sk_dir_at(e, p, dir);
			ch[k].ang = atan2(-dir[1], -dir[0]);
			if (e->kind == SK_CIRCLE)
			{
				/* back along the edge by a short chord, not its tangent: edges
				   tangent at p are ordered by their curvature */
				double rho = fabs(sk_rho(e, t)), a0 = atan2(p[1] - e->m[1], p[0] - e->m[0]), da, q[2];
				da = rho > 0 ? 1e-3 * r->s->ext / rho : 0;
				if (da > 0.2) da = 0.2;
				q[0] = e->m[0] + rho * cos(a0 - e->s * da);
				q[1] = e->m[1] + rho * sin(a0 - e->s * da);
				if (rho > 0)
					ch[k].ang = atan2(q[1] - p[1], q[0] - p[0]);
			}
			k++;
		}
	nch = k;
	qsort(ch, nch, sizeof(sk_chain), sk_cmp_chain);
	/* the last edge of each chain joined to the first of the next */
	for (i = 0; i < nch; i++)
	{
		sk_chain const* a = &ch[i];
		sk_chain const* b = &ch[(i + 1) % nch];
		fresh[i] = SK_NONE;
		spikes[i] = 0;
		if (b->in == a->out)
		{
			/* one support on both sides: no corner */
			sk_link(r, b->cin, a->cout);
			continue;
		}
		fresh[i] = sk_corner_new(r, p, t, b->in, a->out, b->cin, a->cout, node, &spikes[i]);
	}
	for (i = 0; i < nch && r->st == QAWS_STATUS_OK; i++)
		if (fresh[i] != SK_NONE && r->c[fresh[i]].alive)
			sk_settle(r, fresh[i], spikes[i], t);
	/* a loop left enclosing nothing that turns inside out at once (a sliver
	   between two supports just past their tangency, cut off at its far
	   crossing) closes here */
	seen = ++r->stamp;
	for (i = 0; i < 3 * nch && r->st == QAWS_STATUS_OK; i++)
	{
		/* the loops of the new corners and of their neighbours (a new
		   corner spliced at once leaves its loop to them) */
		unsigned int f = i % 3 == 1 ? ch[i / 3].cout : i % 3 == 2 || fresh[i / 3] == SK_NONE ? ch[i / 3].cin : fresh[i / 3], w, n = 0;
		double a0, a1, tiny = 1e-8 * r->s->ext * r->s->ext;
		if (f == SK_NONE || !r->c[f].alive || r->tag[f] == seen)
			continue;
		r->tag[f] = seen;
		for (w = r->c[f].next; w != f && n < 16; w = r->c[w].next)
		{
			r->tag[w] = seen;
			n++;
		}
		if (w != f)
			continue;   /* not a small loop */
		n = 0;
		a0 = sk_loop_area(r, f, t);
		if (fabs(a0) > tiny)
			continue;
		/* inside out already a little later, and more so further on (not a
		   loop closing in between) */
		a1 = sk_loop_area(r, f, t + 1e3 * r->eps_t);
		if (!(a1 < 0 && a1 <= a0))
			continue;
		a1 = sk_loop_area(r, f, t + 1e4 * r->eps_t);
		if (!(a1 < -tiny))
			continue;
		{
			/* its corners where they coincide one point: at one point the
			   loop closes there; at two its faces meet along the sliver, a
			   run along one support at this time */
			unsigned int cs[16], at[16], nn = 0, y, z, ends[2] = { 0, 0 }, sup[2] = { 0, 0 };
			double ps[16][2];
			w = f;
			do
			{
				if (n == 16) break;
				cs[n] = w;
				sk_pos(r, &r->c[w], t, ps[n]);
				for (z = 0; z < n && hypot(ps[z][0] - ps[n][0], ps[z][1] - ps[n][1]) > 1e3 * r->eps; z++) {}
				at[n] = z < n ? at[z] : nn++;
				n++;
				w = r->c[w].next;
			} while (w != f);
			if (w != f || nn > 2)
				continue;   /* a small loop about to close: its own events */
			{
				unsigned int nodes[2];
				for (z = 0; z < nn; z++)
					for (y = 0; y < n; y++)
						if (at[y] == z) { nodes[z] = sk_node(r, ps[y], t); break; }
				/* the edges from one point to the other: their supports face
				   each other across the sliver */
				for (y = 0; y < n && nn == 2; y++)
				{
					unsigned int a = at[y], b = at[(y + 1) % n];
					if (a == b)
						continue;
					ends[a] = y;
					sup[a] = r->c[cs[y]].out;
				}
				for (y = 0; y < n; y++)
					sk_kill(r, cs[y], nodes[at[y]], t);
				if (nn == 2)
				{
					/* along a line where there is one, exact on it */
					unsigned int from = r->sup[sup[0]].kind == SK_LINE || r->sup[sup[1]].kind != SK_LINE ? 0 : 1;
					sk_sup const* e = &r->sup[sup[from]];
					double const* pa = ps[ends[from]];
					double const* pb = ps[ends[1 - from]];
					sk_geo g;
					memset(&g, 0, sizeof(g));
					if (e->kind == SK_LINE)
						g.kind = SK_GEO_LINE;
					else
					{
						g.kind = SK_GEO_CIRCLE;
						g.m[0] = e->m[0]; g.m[1] = e->m[1];
						g.rho = fabs(sk_rho(e, t));
						g.a0 = atan2(pa[1] - e->m[1], pa[0] - e->m[0]);
						g.sweep = e->s * sk_angle_along(e, pa, pb);
					}
					g.t0 = g.t1 = t;
					sk_arc(r, nodes[from], nodes[1 - from], sup[from], sup[1 - from], 0, &g);
				}
			}
		}
	}
	/* markers on circles with new neighbours: a marker outside the arc left
	   between them (a whole circle joined to another loop keeps only part of
	   itself) goes; the others get their new events */
	for (i = 0; i < nch && r->st == QAWS_STATUS_OK; i++)
	{
		unsigned int m[2], j;
		m[0] = ch[i].cin; m[1] = ch[i].cout;
		for (j = 0; j < 2; j++)
		{
			unsigned int f = m[j], a, b;
			sk_corner* c = &r->c[f];
			if (!c->alive || !c->fake || c->next == f)
				continue;
			a = c->prev;
			b = c->next;
			if (r->sup[c->in].kind == SK_CIRCLE && a != b)
			{
				sk_sup const* e = &r->sup[c->in];
				double pa[2], pf[2], pb[2], t2 = t + 1e3 * r->eps_t;
				sk_pos(r, &r->c[a], t2, pa);
				sk_pos(r, c, t2, pf);
				sk_pos(r, &r->c[b], t2, pb);
				if (sk_angle_along(e, pa, pf) + sk_angle_along(e, pf, pb) > sk_angle_along(e, pa, pb) + 1e-9)
				{
					double q[2];
					sk_pos(r, c, t, q);
					/* swept by this event's corners (it is right by its point):
					   its path ends at the event's node, the faces' corner */
					sk_kill(r, f, hypot(q[0] - p[0], q[1] - p[1]) <= r->far ? node : sk_node(r, q, t), t);
					sk_link(r, a, b);
					continue;
				}
			}
			sk_candidates(r, f);
		}
	}
done:
	qaws_internal_free(cons); qaws_internal_free(split); qaws_internal_free(ch); qaws_internal_free(fresh); qaws_internal_free(spikes);
	r->depth--;
}

/* ------------------------------------------------------------------------ */
/*  The run                                                                 */
/* ------------------------------------------------------------------------ */

static void sk_run_free(sk_run* r)
{
	unsigned int e;
	for (e = 0; r->gc && e < r->gn * r->gn; e++)
	{
		qaws_internal_free(r->gc[e].v);
		qaws_internal_free(r->ge[e].v);
	}
	qaws_internal_free(r->gc); qaws_internal_free(r->ge); qaws_internal_free(r->gac.v); qaws_internal_free(r->gae.v); qaws_internal_free(r->gq);
	qaws_internal_free(r->sq);
	qaws_internal_free(r->found);
	qaws_internal_free(r->c); qaws_internal_free(r->refs); qaws_internal_free(r->heap); qaws_internal_free(r->tag); qaws_internal_free(r->sup); qaws_internal_free(r->coll);
}

/* an event among circles (its time and point good to half the digits near
   a tangency); polygons' events are exact to the rounding */
static int sk_curved_event(sk_run const* r, sk_event const* e)
{
	if (e->kind == SK_EV_SQUEEZE)
		return 1;
	return r->sup[r->c[e->corner].in].kind == SK_CIRCLE || r->sup[r->c[e->corner].out].kind == SK_CIRCLE;
}

/* the signed area of corner i's loop at time t (exact for its arcs) */
static double sk_loop_area(sk_run const* r, unsigned int i, double t)
{
	unsigned int j = i, n = 0;
	double a = 0;
	do
	{
		sk_corner const* c = &r->c[j];
		sk_sup const* e = &r->sup[c->out];
		double p[2], q[2];
		sk_pos(r, c, t, p);
		sk_pos(r, &r->c[c->next], t, q);
		if (e->kind == SK_LINE)
			a += p[0] * q[1] - q[0] * p[1];
		else
		{
			/* to the arc's start, along it (twice its integral of x dy - y dx
			   is rho^2 sweep + rho (mx d sin - my d cos)), on to the next corner */
			double rho = fabs(sk_rho(e, t)), a0 = atan2(p[1] - e->m[1], p[0] - e->m[0]);
			double sw = e->s * (c->next == j ? 2 * SK_PI : sk_angle_along(e, p, q)), a1 = a0 + sw;
			double s0[2], s1[2];
			s0[0] = e->m[0] + rho * cos(a0); s0[1] = e->m[1] + rho * sin(a0);
			s1[0] = e->m[0] + rho * cos(a1); s1[1] = e->m[1] + rho * sin(a1);
			a += p[0] * s0[1] - s0[0] * p[1];
			a += rho * rho * sw + rho * (e->m[0] * (sin(a1) - sin(a0)) - e->m[1] * (cos(a1) - cos(a0)));
			a += s1[0] * q[1] - q[0] * s1[1];
		}
		j = c->next;
	} while (j != i && n++ <= r->nc);
	return 0.5 * a;
}

static void sk_tolerances(sk_run* r)
{
	qaws_skeleton const* s = r->s;
	r->eps = r->eps_t = s->tol;
#if QAWS_SCALAR_IS_FLOAT
	/* the input made exact in double: near tangencies to the double's scale
	   whatever the float tolerance */
	r->eps_r = 1e-7 * s->ext;
#else
	r->eps_r = s->tol > 1e-7 * s->ext ? s->tol : 1e-7 * s->ext;
#endif
	r->far = 10 * sqrt(r->eps_r * (s->ext > 0 ? s->ext : 1));
	r->rad = sqrt(r->eps_r * (s->ext > 0 ? s->ext : 1));
}

static qaws_status sk_simulate(qaws_skeleton* s, int record, double stop, sk_run* r, qaws_pg* pg)
{
	unsigned int l, i, nheld = 0;
	sk_event held[32];
	memset(r, 0, sizeof(*r));
	r->s = s;
	r->pg = pg;
	r->record = record;
	r->stop = stop;
	sk_tolerances(r);
	r->touch[0] = r->touch[1] = SK_NONE;
	r->st = QAWS_STATUS_OK;
	r->sup = (sk_sup*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sk_sup), (s->ninput + 1)));
	r->refs = (unsigned int*)qaws_internal_zalloc(s->ninput + 1, sizeof(unsigned int));
	if (!r->sup || !r->refs)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	memcpy(r->sup, s->sup, sizeof(sk_sup) * s->ninput);
	r->nsup = s->ninput;
	r->capsup = s->ninput + 1;
	r->caprefs = s->ninput + 1;
	{
		double wmax = 1;
		for (i = 0; i < s->ninput; i++) if (s->sup[i].w > wmax) wmax = s->sup[i].w;
		r->eps_t = s->tol / wmax;
	}
	{
		double wmin = 1;
		for (i = 0; i < s->ninput; i++) if (s->sup[i].w < wmin) wmin = s->sup[i].w;
		r->tbound = (0.5 * s->ext + 10 * s->tol) / wmin;
	}
	{
		/* the grid over the input, about one corner per cell; a corner is
		   there within the tolerance */
		double lo[2] = { 1e300, 1e300 }, hi[2] = { -1e300, -1e300 }, w;
		unsigned int n;
		for (i = 0; i < s->ninput; i++)
			for (l = 0; l < 2; l++)
			{
				if (s->sup[i].start[l] < lo[l]) lo[l] = s->sup[i].start[l];
				if (s->sup[i].start[l] > hi[l]) hi[l] = s->sup[i].start[l];
			}
		w = hi[0] - lo[0] > hi[1] - lo[1] ? hi[0] - lo[0] : hi[1] - lo[1];
		n = (unsigned int)sqrt((double)s->ninput);
		r->gn = n < 4 ? 4 : n > 512 ? 512 : n;
		r->gh = (w > 0 ? w : 1) / r->gn;
		r->glo[0] = lo[0]; r->glo[1] = lo[1];
		r->grc = r->gre = 4 * r->eps;
		r->gc = (sk_ilist*)qaws_internal_zalloc(qaws_internal_mul2((size_t)r->gn, r->gn), sizeof(sk_ilist));
		r->ge = (sk_ilist*)qaws_internal_zalloc(qaws_internal_mul2((size_t)r->gn, r->gn), sizeof(sk_ilist));
		if (!r->gc || !r->ge)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		r->gon = 1;
	}
	/* the input's corners, at their nodes */
	for (l = 0; l < s->nloops && r->st == QAWS_STATUS_OK; l++)
	{
		unsigned int f = s->loop_first[l], g = s->loop_first[l + 1], first = r->nc;
		for (i = f; i < g; i++)
		{
			unsigned int in = i == f ? g - 1 : i - 1, ci;
			double p[2];
			int sp;
			p[0] = s->sup[i].start[0];
			p[1] = s->sup[i].start[1];
			ci = sk_corner_new(r, p, 0, in, i, i == f ? SK_NONE : r->nc - 1, SK_NONE, s->sup[i].na, &sp);
			if (ci == SK_NONE)
				break;
			r->c[ci].initial = 1;
		}
		if (r->st == QAWS_STATUS_OK && r->nc > first)
		{
			r->c[r->nc - 1].next = first;
			r->c[first].prev = r->nc - 1;
			sk_grid_edge(r, r->nc - 1, 0);
		}
	}
	for (i = 0; i < r->nsup; i++)
		sk_squeezes(r, i, i + 1);
	{
		unsigned int n = r->nc;
		for (i = 0; i < n && r->st == QAWS_STATUS_OK; i++)
			if (r->c[i].alive)
				sk_settle(r, i, 0, 0);
	}
	double same_t = -1;
	unsigned int same_nc = 0;
	unsigned long long same = 0;
	while (r->nh && r->st == QAWS_STATUS_OK)
	{
		sk_event e;
		double q[2];
		if (r->pg && QAWS_PG_STEP(r->pg, ++r->events))
		{
			r->st = QAWS_STATUS_CANCELLED;
			break;
		}
		e = sk_pop(r);
		if (e.t > stop)
			break;
		if (e.t > r->tbound)
			break;
		/* events at one moment that keep re-making one another without the wavefront changing (no corner made): a
		   failed attempt, as the growth guard below, so the next tolerance is tried instead of looping for ever */
		if (e.t == same_t && r->nc == same_nc)
		{
			if (++same > 64 * ((unsigned long long)r->nc + 16))
			{
				r->st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
		}
		else
			same_t = e.t, same_nc = r->nc, same = 0;
		if (r->nc > 100 * (s->ninput + 10))
		{
			/* events re-making one another without end */
			r->st = QAWS_STATUS_NUMERICAL_FAILURE;
			break;
		}
		if (e.kind == SK_EV_SQUEEZE)
		{
			if (!r->refs[e.a] || !r->refs[e.b])
			{
				sk_next_touch(r, e.a, e.corner);
				continue;
			}
		}
		else if (!r->c[e.corner].alive)
			continue;
		if (e.t > r->now)
		{
			r->now = e.t;
			if (record) r->node_from = s->nnodes;
		}
		if (e.kind == SK_EV_SPLICE)
		{
			/* a corner alone at its point splices; with others there it meets them */
			unsigned int j;
			int met = 0;
			for (j = 0; j < r->nc && !met; j++)
				met = j != e.corner && r->c[j].alive && !r->c[j].fake && sk_at(r, &r->c[j], e.p, r->now);
			if (met)
				sk_event_at(r, e.p, r->now);
			else
				sk_splice(r, e.corner, r->now);
			continue;
		}
		{
			/* the queued events within the tolerances of this one are this one:
			   near tangencies their times are near-double roots, good to half
			   the digits, and their points move like square roots of them */
			sk_event keep[32];
			unsigned int nkeep = 0, k;
			double rad = r->rad;
			nheld = 0;
			while (r->nh && r->heap[0].t <= e.t + r->eps_r && nkeep < 32)
			{
				sk_event f = sk_pop(r);
				if (f.kind != SK_EV_SPLICE && sk_curved_event(r, &e) && sk_curved_event(r, &f) && hypot(f.p[0] - e.p[0], f.p[1] - e.p[1]) <= rad)
				{
					/* it comes back after this one, in case this one found
					   nothing of it (a corner gone by then if it did, an edge
					   through its point split there already) */
					if (nheld < 32)
						held[nheld++] = f;
					continue;
				}
				keep[nkeep++] = f;
			}
			for (k = 0; k < nkeep; k++)
				sk_push(r, keep[k].kind, keep[k].t, keep[k].p, keep[k].corner, keep[k].a, keep[k].b);
		}
		if (e.kind == SK_EV_SQUEEZE)
		{
			r->touch[0] = e.a;
			r->touch[1] = e.b;
			sk_event_at(r, e.p, r->now);
			sk_next_touch(r, e.a, e.corner);
		}
		else
		{
			if (r->c[e.corner].fake || e.t >= r->now)
			{
				/* the solved meeting point (a conic corner's own position is
				   ill-conditioned there) */
				q[0] = e.p[0]; q[1] = e.p[1];
			}
			else
				sk_pos(r, &r->c[e.corner], r->now, q);
			sk_event_at(r, q, r->now);
			if (e.kind == SK_EV_CORNER && e.a)
				sk_next_cand(r, e.corner, e.a);
		}
		for (i = 0; i < nheld; i++)
			if (held[i].kind == SK_EV_SQUEEZE ? r->refs[held[i].a] && r->refs[held[i].b] : r->c[held[i].corner].alive)
				sk_push(r, held[i].kind, held[i].t, held[i].p, held[i].corner, held[i].a, held[i].b);
			else if (held[i].kind == SK_EV_SQUEEZE)
				sk_next_touch(r, held[i].a, held[i].corner);
	}
	if (r->st == QAWS_STATUS_OK && stop >= r->tbound)
	{
		/* loops left enclosing nothing (slivers closed at tangencies) go;
		   any other leftover is a failure */
		unsigned int* seen = (unsigned int*)qaws_internal_zalloc(r->nc + 1, sizeof(unsigned int));
		int positive = 0;
		if (!seen)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < r->nc && !positive; i++)
			if (r->c[i].alive && !seen[i])
			{
				unsigned int j = i, n = 0;
				do { seen[j] = 1; j = r->c[j].next; } while (j != i && n++ <= r->nc);
				positive = fabs(sk_loop_area(r, i, r->now)) > 10 * r->eps * r->s->ext;
			}
		qaws_internal_free(seen);
		if (!positive)
			for (i = 0; i < r->nc; i++)
				if (r->c[i].alive)
				{
					r->c[i].alive = 0;
					r->refs[r->c[i].out]--;
				}
	}
	return r->st;
}

/* ------------------------------------------------------------------------ */
/*  The medial axis by its discs                                            */
/* ------------------------------------------------------------------------ */

/*
 * Every edge at one speed and every reflex vertex open (sigma = pi): the
 * skeleton is the medial axis, the centres of the largest discs in the
 * region, and needs no events in time (Aichholzer, Aigner, Aurenhammer,
 * Hackl, Juttler, Rabl, Medial axis computation for planar free-form shapes,
 * CAD 2009). The largest disc that touches the boundary at a point is found
 * in closed form against each other edge, and cuts the region in two there.
 * Discs at the joints between edges, then where three edges are as near, cut
 * it down to cells between two edges, whose discs run along one bisector. A
 * cell's discs are looked for among its own edges alone, so cuts never cross,
 * however the rounding falls: in a stroke of constant width, where a moving
 * front closes all along at one moment, as anywhere else.
 *
 * Each loop's elements are its edges, and its reflex vertices as arcs of
 * radius 0 that turn from one normal to the next.
 *
 * With sigma past pi a reflex vertex stays a corner between its two edges'
 * lines or circles. It is followed first, with the few others, to where it
 * meets the front of another element (as the motorcycles of Cheng and
 * Vigneron, Motorcycle graphs and straight skeletons, Algorithmica 2007), or
 * opens a circle there. Its two edges then reach on along their own lines or
 * circles as far as that path does, a place past the corner touched only by
 * discs at least as large as the one on the path, and the rest is as above.
 */
typedef struct sa_elem
{
	double p[2], n[2], t[2];    /* the start, the inward normal and the direction there */
	double k;                   /* curvature, > 0 where the region is inside (0: a line or a vertex) */
	double len, r, a0, sweep;   /* a line's length; an arc's */
	int s, line, vertex, smooth; /* (smooth: into the next one, no corner between) */
	unsigned int sup, prev, next;
	double u0, u1;              /* its part of the support (all of it, but for an edge another corner touches; past it beside a corner's path) */
	unsigned int part;
	double c0, c1;              /* the edge's own part of [0, 1], between what corners' paths add */
	unsigned int pre, post;     /* the last corner's path at its start and at its end; SK_NONE: none */
} sa_elem;

/* what follows two corners' paths that meet, between the first one's edge before and the other's edge after */
#define SA_CLOSED 0              /* a convex corner */
#define SA_SMOOTH 1              /* a smooth joint */
#define SA_ROUND 2               /* a circle opened there: an element */
#define SA_MITER 3               /* a reflex corner again: a path */

/* a reflex corner's path, between elements a and b */
typedef struct sa_miter
{
	unsigned int a, b, corner;
	unsigned int pa, pb;        /* the path before it along a's end, along b's start */
	double t0, t1, p[2];        /* from when (the point there), until when (< 0: not yet) */
	double ua0, ua, ub0, ub;    /* the places along a and b where it starts and ends */
	unsigned int from, node;
	unsigned int hit;           /* the element it meets, and where; SK_NONE: another path, or it opens a circle */
	double hu;
	unsigned int met;           /* the other path */
	int joins;                  /* it ends where two others met */
	unsigned int after, next;   /* what follows; the circle's element or the path */
} sa_miter;

/* a corner's path passing an element's front */
typedef struct sa_hit
{
	double t, p[2];
	unsigned int m, e;
} sa_hit;

/* the part [a, b] of an element, and the disc before it: a node, SK_NONE where a joint waits for its own */
typedef struct sa_piece
{
	unsigned int e, gate;
	double a, b;
} sa_piece;

typedef struct sa_cell
{
	sa_piece* p;
	unsigned int n;
} sa_cell;

/* an arc on a support's face, by its place there */
typedef struct sa_rec
{
	unsigned int e, arc;
	double key, sub;
} sa_rec;

typedef struct sa_disc
{
	double c[2], r;
	unsigned int piece;         /* touched in the cell; SK_NONE: none */
	unsigned int self;          /* the element whose own circle it is; SK_NONE: another's */
	double u;                   /* where */
} sa_disc;

typedef struct sa_ctx
{
	sk_run r;                   /* (its skeleton, for nodes and arcs) */
	sa_elem* e;
	unsigned int ne;
	sa_cell* cell;              /* to do */
	unsigned int nc, capc;
	double* at;                 /* 3 per node: its position and radius */
	unsigned int capat;
	sa_rec* rec;
	unsigned int nrec, caprec;
	unsigned int* start;        /* per element, the node where it starts */
	unsigned int* mit;          /* per element, the corner's path that waits at its start; SK_NONE: none */
	unsigned int cape;
	sa_miter* m;
	unsigned int nm, capm;
	sa_hit* hit;
	unsigned int nhit, caphit;
	double ext;
	double kink;                /* fitted curves that turn back less than this open a circle at once */
} sa_ctx;

/* the point, inward normal and direction of an element at u in [0, 1]; from its start, so that a huge circle loses nothing */
static void sa_at(sa_elem const* e, double u, double* p, double* n, double* t)
{
	double a, h, c;
	if (e->line)
	{
		p[0] = e->p[0] + u * e->len * e->t[0], p[1] = e->p[1] + u * e->len * e->t[1];
		n[0] = e->n[0], n[1] = e->n[1], t[0] = e->t[0], t[1] = e->t[1];
		return;
	}
	h = 0.5 * e->sweep * u, c = 2 * e->r * sin(h), a = e->a0 + h;
	p[0] = e->p[0] - c * sin(a), p[1] = e->p[1] + c * cos(a);
	a = e->a0 + e->sweep * u, h = e->sweep < 0 ? -1 : 1;
	n[0] = -e->s * cos(a), n[1] = -e->s * sin(a), t[0] = -h * sin(a), t[1] = h * cos(a);
}

/* a support as an element */
static void sa_support(sa_elem* e, sk_sup const* a)
{
	double q[2];
	memset(e, 0, sizeof *e);
	e->u1 = e->c1 = 1, e->pre = e->post = SK_NONE;
	e->p[0] = a->start[0], e->p[1] = a->start[1];
	if (a->kind == SK_LINE)
	{
		e->line = 1, e->len = a->sweep, e->n[0] = a->n[0], e->n[1] = a->n[1], e->t[0] = a->n[1], e->t[1] = -a->n[0];
		return;
	}
	e->vertex = !a->input, e->r = a->r0, e->a0 = a->a0, e->sweep = a->sweep, e->s = a->s, e->k = a->r0 != 0 ? a->s / a->r0 : 0;
	sa_at(e, 0, q, e->n, e->t);
}

/* the part [u0, u1] of a support as an element */
static void sa_cut(sa_elem* e, sk_sup const* a, double u0, double u1)
{
	sa_support(e, a);
	if (u0 == 0 && u1 == 1)
		return;
	{
		double p[2], n[2], t[2];
		sa_at(e, u0, p, n, t);
		e->p[0] = p[0], e->p[1] = p[1], e->n[0] = n[0], e->n[1] = n[1], e->t[0] = t[0], e->t[1] = t[1];
		e->a0 += e->sweep * u0, e->sweep *= u1 - u0, e->len *= u1 - u0;
		e->u0 = u0, e->u1 = u1;
	}
}

/* the place of an element nearest a point (past [0, 1]: off it) */
static double sa_foot(sa_elem const* e, double x, double y)
{
	double d[2], a;
	x -= e->p[0], y -= e->p[1];
	if (e->line)
		return e->len > 0 ? (x * e->t[0] + y * e->t[1]) / e->len : 0;
	/* the turn from the start to the point's direction, the one nearest the arc's middle */
	d[0] = -e->s * e->n[0], d[1] = -e->s * e->n[1];
	a = atan2(d[0] * y - d[1] * x, e->r + d[0] * x + d[1] * y);
	a += 2 * SK_PI * floor((0.5 * e->sweep - a) / (2 * SK_PI) + 0.5);
	return e->sweep != 0 ? a / e->sweep : 0;
}

/* The disc that touches the boundary at p, inward normal n, and element e's whole line or circle: its radius, and in u
   where (past [0, 1]: off the element). 0: none ahead. (A circle opened at time t is one of radius -t: its discs, larger
   than t, are past its centre.) */
static double sa_touch(sa_elem const* e, double const* p, double const* n, double* c, double* u)
{
	double x = p[0] - e->p[0], y = p[1] - e->p[1], r, a;
	if (e->vertex && e->r == 0)
	{
		a = -(x * n[0] + y * n[1]);
		if (!(a > 0))
			return 0;
		r = (x * x + y * y) / (2 * a);
	}
	else if (e->vertex)
	{
		a = 1 - (e->n[0] * n[0] + e->n[1] * n[1]) + e->k * (x * n[0] + y * n[1]);
		r = a != 0 ? (x * e->n[0] + y * e->n[1] - 0.5 * e->k * (x * x + y * y)) / a : 0;
		if (!(r > -e->r))
			return 0;
	}
	else
	{
		a = 1 - (e->n[0] * n[0] + e->n[1] * n[1]) + e->k * (x * n[0] + y * n[1]);
		if (!(a > 0))
			return 0;
		r = (x * e->n[0] + y * e->n[1] - 0.5 * e->k * (x * x + y * y)) / a;
	}
	if (!(r > 0) || !isfinite(r) || (e->k > 0 && !e->vertex && r > e->r * (1 + 1e-12)))
		return 0;
	c[0] = p[0] + r * n[0], c[1] = p[1] + r * n[1];
	*u = sa_foot(e, c[0], c[1]);
	return r;
}

/* The least radius of a disc that touches both element e and the one after or before it, k: smoothly joined arcs are
   inside or outside one another there, a vertex is on its edge's own line or circle. HUGE_VAL: no disc does; 0: any.
   (The contact by the closed form is 0 over 0 next to the joint.) */
static double sa_least(sa_ctx const* X, unsigned int e, unsigned int k)
{
	sa_elem const *E = X->e + e, *F = X->e + k;
	double r = HUGE_VAL;
	if (k != E->next && k != E->prev)
		return 0;
	if (E->vertex || F->vertex)
		return HUGE_VAL;
	if ((k == E->next && !E->smooth) || (k == E->prev && !F->smooth))
		return 0;
	if (E->k > 0)
		r = E->r;
	if (F->k > 0 && F->r < r)
		r = F->r;
	return r;
}

/* The least disc that touches element e at u: past its edge's own part the one on the corner's path there, in m which
   path. 0: any; HUGE_VAL: none. */
static double sa_birth(sa_ctx const* X, unsigned int e, double u, unsigned int* m)
{
	sa_elem const* E = X->e + e;
	double p[2], n[2], t[2], c[2], v, r;
	unsigned int k = SK_NONE, f;
	*m = SK_NONE;
	if (E->vertex)
		return -E->r;
	if (u > E->c1 && E->post != SK_NONE)
	{
		for (k = E->post; u < X->m[k].ua0 && X->m[k].pa != SK_NONE; k = X->m[k].pa)
			;
		f = X->m[k].b;
	}
	else if (u < E->c0 && E->pre != SK_NONE)
	{
		for (k = E->pre; u > X->m[k].ub0 && X->m[k].pb != SK_NONE; k = X->m[k].pb)
			;
		f = X->m[k].a;
	}
	else
		return 0;
	*m = k;
	sa_at(E, u, p, n, t);
	r = sa_touch(X->e + f, p, n, c, &v);
	if ((u > E->c1 ? v < X->e[f].c0 : v > X->e[f].c1) && r > 0)
		return r;
	/* right at the corner; or no disc there touches both past it */
	r = u > E->c1 ? u - E->c1 : E->c0 - u;
	return r * (E->line ? E->len : fabs(E->sweep) * E->r) <= 1e-7 * X->ext ? 0 : HUGE_VAL;
}

/* The largest disc of a cell that touches it at place u of element e. The elements that end at that very point are
   left out but for their own curvature. */
static void sa_probe(sa_ctx const* X, sa_cell const* C, unsigned int e, double u, sa_disc* o)
{
	sa_elem const* E = X->e + e;
	unsigned int skip[4], i, k;
	double p[2], n[2], t[2], miss = 0, born;
	unsigned int path, other;
	sa_at(E, u, p, n, t);
	born = sa_birth(X, e, u, &path) - 10 * X->r.s->tol;
	skip[0] = e, skip[1] = skip[2] = skip[3] = SK_NONE;
	if (E->vertex || u == 0)
		skip[1] = E->prev;
	if (E->vertex || u == 1)
		skip[2] = E->next;
	if (u == 0 && X->e[E->prev].vertex)
		skip[3] = X->e[E->prev].prev;
	if (u == 1 && X->e[E->next].vertex)
		skip[3] = X->e[E->next].next;
	o->r = HUGE_VAL, o->piece = o->self = SK_NONE, o->u = 0;
	if (E->k > 0 && !E->vertex)
		o->r = E->r, o->self = e;
	if (u == 0 && X->e[E->prev].k > 0 && !X->e[E->prev].vertex && X->e[E->prev].r < o->r)
		o->r = X->e[E->prev].r, o->self = E->prev;
	if (u == 1 && X->e[E->next].k > 0 && !X->e[E->next].vertex && X->e[E->next].r < o->r)
		o->r = X->e[E->next].r, o->self = E->next;
	for (i = 0; i < C->n; i++)
	{
		sa_piece const* q = C->p + i;
		sa_elem const* F = X->e + q->e;
		double c[2], v, w, r;
		for (k = 0; k < 4 && skip[k] != q->e; k++)
			;
		if (k < 4)
			continue;
		r = sa_touch(F, p, n, c, &v);
		if (!(r > 0) || r > o->r || r < born)
			continue;
		if (path != SK_NONE || F->pre != SK_NONE || F->post != SK_NONE)
		{
			/* (the path's own two edges touch its discs, there and nowhere else) */
			if (r < sa_birth(X, q->e, v, &other) - 10 * X->r.s->tol || (path != SK_NONE && other == path))
				continue;
			/* (nor, from where two paths met, the other one's) */
			if ((u == 0 || u == 1) && path != SK_NONE && other != SK_NONE && X->m[path].node == X->m[other].node && r < born + 20 * X->r.s->tol)
				continue;
		}
		r = fmax(r, sa_least(X, e, q->e));
		if (r >= HUGE_VAL || r > o->r || (r == o->r && o->self != SK_NONE))
			continue;
		w = v < q->a ? q->a : (v > q->b ? q->b : v);
		/* (an element cut where a hole was opened is twice here: the piece that holds the place) */
		if (r == o->r && (o->piece == SK_NONE || fabs(w - v) >= miss))
			continue;
		if (w != v)
		{
			/* past the piece's end by rounding only, along it or (a circle nearly centred there) by its distance */
			double g[2], m[2], d[2], off = fabs(w - v) * (F->line ? F->len : fabs(F->sweep) * (F->vertex ? r + F->r : F->r));
			sa_at(F, w, g, m, d);
			/* (the end of a corner's path is good to the tolerance) */
			if (off > ((w == 0 && F->pre != SK_NONE) || (w == 1 && F->post != SK_NONE) ? 10 * X->r.s->tol : 1e-10 * X->ext) && (F->vertex || fabs(hypot(c[0] - g[0], c[1] - g[1]) - r) > 1e-14 * X->ext))
				continue;
		}
		o->r = r, o->piece = i, o->self = SK_NONE, o->u = w, miss = fabs(w - v);
	}
	if (o->r < HUGE_VAL)
		o->c[0] = p[0] + o->r * n[0], o->c[1] = p[1] + o->r * n[1];
}

/* the node of a disc: one of the cell's own when it is the same */
static unsigned int sa_node(sa_ctx* X, sa_cell const* C, double const* c, double r)
{
	qaws_skeleton* s = X->r.s;
	unsigned int i;
	for (i = 0; C && i < C->n; i++)
		if (C->p[i].gate != SK_NONE)
		{
			double const* a = X->at + 3 * (size_t)C->p[i].gate;
			if (a[2] > 0 && fabs(a[2] - r) <= s->tol && hypot(a[0] - c[0], a[1] - c[1]) <= s->tol)
				return C->p[i].gate;
		}
	if (!sk_grow((void**)&s->nodes, &s->capnodes, (size_t)s->nnodes + 1, sizeof(qaws_skeleton_node)) ||
		!sk_grow((void**)&X->at, &X->capat, (size_t)s->nnodes + 1, 3 * sizeof(double)))
	{
		X->r.st = QAWS_STATUS_ALLOCATION_FAILURE;
		return 0;
	}
	s->nodes[s->nnodes].position.x = (qaws_scalar)c[0], s->nodes[s->nnodes].position.y = (qaws_scalar)c[1];
	s->nodes[s->nnodes].time = (qaws_scalar)r;
	X->at[3 * (size_t)s->nnodes] = c[0], X->at[3 * (size_t)s->nnodes + 1] = c[1], X->at[3 * (size_t)s->nnodes + 2] = r;
	if (r > s->tmax)
		s->tmax = r;
	return s->nnodes++;
}

static void sa_record(sa_ctx* X, unsigned int e, unsigned int arc, double key, double sub)
{
	if (!sk_grow((void**)&X->rec, &X->caprec, (size_t)X->nrec + 1, sizeof(sa_rec)))
	{
		X->r.st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	/* (by the support, its parts in turn) */
	X->rec[X->nrec].e = X->e[e].sup, X->rec[X->nrec].arc = arc, X->rec[X->nrec].key = key + 8.0 * X->e[e].part, X->rec[X->nrec++].sub = sub;
}

/* a new cell of n pieces to do; the pieces to fill in, or NULL */
static sa_piece* sa_cell_new(sa_ctx* X, unsigned int n)
{
	sa_piece* p;
	if (!sk_grow((void**)&X->cell, &X->capc, (size_t)X->nc + 1, sizeof(sa_cell)) ||
		!(p = (sa_piece*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_piece), n))))
	{
		X->r.st = QAWS_STATUS_ALLOCATION_FAILURE;
		return NULL;
	}
	X->cell[X->nc].p = p, X->cell[X->nc++].n = n;
	return p;
}

/* the pieces of C from place u of piece i round to place v of piece j, as a new cell behind disc d */
static void sa_part(sa_ctx* X, sa_cell const* C, unsigned int i, double u, unsigned int j, double v, unsigned int d)
{
	unsigned int n = (j + C->n - i) % C->n + 1, k;
	sa_piece* p;
	if (i == j && u > v)
		n += C->n;                  /* (all the way round) */
	p = sa_cell_new(X, n);
	if (!p)
		return;
	for (k = 0; k < n; k++)
		p[k] = C->p[(i + k) % C->n];
	p[0].a = u, p[0].gate = d, p[n - 1].b = v;
}

/* a joint's own path: from the boundary along its normal to its disc's centre */
static void sa_joint(sa_ctx* X, unsigned int out, unsigned int node)
{
	qaws_skeleton* s = X->r.s;
	sa_elem const* E = X->e + out;
	sk_geo g;
	unsigned int n = s->narcs;
	memset(&g, 0, sizeof g);
	if (X->mit[out] != SK_NONE)
	{
		/* a reflex corner's: run by the edge along which it goes farther */
		sa_miter const* M = X->m + X->mit[out];
		sa_elem const *A = X->e + M->a, *B = X->e + M->b;
		int second = (M->ub0 - M->ub) * (B->line ? B->len : B->r * fabs(B->sweep)) > (M->ua - M->ua0) * (A->line ? A->len : A->r * fabs(A->sweep));
		sa_elem const* F = second ? B : A;
		g.kind = SK_GEO_FEET, g.in = F->sup, g.out = second ? A->sup : B->sup;
		g.t0 = F->u0 + (F->u1 - F->u0) * (second ? M->ub0 : M->ua0), g.t1 = F->u0 + (F->u1 - F->u0) * (second ? M->ub : M->ua);
		sk_arc(&X->r, M->from, node, A->sup, B->sup, 0, &g);
		if (s->narcs > n)
			sa_record(X, M->a, n, 4, 0), sa_record(X, out, n, -1, 0);
		return;
	}
	g.kind = SK_GEO_LINE;
	sk_arc(&X->r, X->start[out], node, X->e[E->prev].sup, E->sup, 1, &g);
	if (s->narcs > n)
		sa_record(X, E->prev, n, 4, 0), sa_record(X, out, n, -1, 0);
}

/* the disc touching element e at u and element k's line or circle, and k's direction where; 0: none */
static int sa_between(sa_ctx const* X, unsigned int e, unsigned int k, double u, double* c, double* r, double* cosine)
{
	double p[2], n[2], t[2], v, q[2], m[2], d[2];
	sa_at(X->e + e, u, p, n, t);
	*r = sa_touch(X->e + k, p, n, c, &v);
	if (!(*r > 0))
		return 0;
	sa_at(X->e + k, v, q, m, d);
	*cosine = t[0] * m[0] + t[1] * m[1];
	return 1;
}

/* how far the discs of a piece move along it (round a vertex: by their size) */
static double sa_run(sa_ctx const* X, sa_piece const* p)
{
	sa_elem const* E = X->e + p->e;
	return (p->b - p->a) * (E->line ? E->len : fabs(E->sweep) * (E->vertex ? X->at[3 * (size_t)p->gate + 2] + E->r : E->r));
}

/* A cell between two pieces: the bisector from the disc between the first and the second to the other one, cut where
   its radius is least or largest (the two normals opposite there). */
static void sa_bisector(sa_ctx* X, sa_cell const* C)
{
	sa_piece const *P = C->p, *Q = C->p + 1;
	double lp = sa_run(X, P), lq = sa_run(X, Q), none = 1e-9 * X->ext;
	/* run by the piece that is not round the discs, unless it is only a point */
	int swap = lp <= none || lq <= none ? lq > lp : X->e[P->e].k > 0 && !X->e[P->e].vertex && !(X->e[Q->e].k > 0 && !X->e[Q->e].vertex);
	sa_piece const *B = swap ? Q : P, *O = swap ? P : Q;
	double u0 = swap ? B->a : B->b, u1 = swap ? B->b : B->a, last = u0, h0 = 0, w0 = u0;
	int straight = (X->e[P->e].line && X->e[Q->e].line) || (lp <= none && lq <= none);  /* (two vertices: a line too, but not run evenly in time) */
	unsigned int from = Q->gate, i, seq = 0;
	if (P->gate == Q->gate)
		return;
	for (i = 1; i <= 9 && X->r.st == QAWS_STATUS_OK; i++)
	{
		double w = i == 9 ? u1 : u0 + (u1 - u0) * (i - 0.5) / 8, c[2], r, h = 0;
		unsigned int to = SK_NONE;
		double at = w;
		if (i == 9)
			to = P->gate;
		else if (!straight && sa_between(X, B->e, O->e, w, c, &r, &h) && fabs(h) > 1e-9)
		{
			if (h0 != 0 && (h > 0) != (h0 > 0))
			{
				double lo = w0, hi = w, m = 0.5 * (lo + hi), g;
				unsigned int k;
				for (k = 0; k < 60 && m != lo && m != hi && sa_between(X, B->e, O->e, m, c, &r, &g); k++, m = 0.5 * (lo + hi))
					if ((g > 0) == (h0 > 0)) lo = m;
					else hi = m;
				if (sa_between(X, B->e, O->e, m, c, &r, &g))
					to = sa_node(X, C, c, r), at = m;
			}
			h0 = h, w0 = w;
		}
		if (to != SK_NONE && to != from)
		{
			qaws_skeleton* s = X->r.s;
			int up = X->at[3 * (size_t)to + 2] >= X->at[3 * (size_t)from + 2];
			unsigned int n = s->narcs;
			sk_geo g;
			memset(&g, 0, sizeof g);
			g.kind = straight ? SK_GEO_LINE : SK_GEO_FEET;
			g.in = X->e[B->e].sup, g.out = X->e[O->e].sup;
			g.t0 = up ? last : at, g.t1 = up ? at : last;
			g.t0 = X->e[B->e].u0 + g.t0 * (X->e[B->e].u1 - X->e[B->e].u0), g.t1 = X->e[B->e].u0 + g.t1 * (X->e[B->e].u1 - X->e[B->e].u0);
			/* (the first piece is on the left on the way) */
			sk_arc(&X->r, up ? from : to, up ? to : from, X->e[up ? P->e : Q->e].sup, X->e[up ? Q->e : P->e].sup, 0, &g);
			if (s->narcs > n)
				sa_record(X, P->e, n, P->a + P->b, seq), sa_record(X, Q->e, n, Q->a + Q->b, -(double)seq), seq++;
			from = to, last = at;
		}
	}
}

/* a cell of three pieces and more, all its discs known: cut by a disc that touches three */
static void sa_branch(sa_ctx* X, sa_cell const* C)
{
	unsigned int n = C->n, b, i, node;
	for (b = 0; b < n && X->r.st == QAWS_STATUS_OK; b++)
	{
		/* along piece b its discs touch the piece before it at one end and the one after it at the other: where they
		   change over */
		unsigned int before = (b + n - 1) % n, after = (b + 1) % n;
		double lo = C->p[b].a, hi = C->p[b].b, vb = C->p[before].b, va = C->p[after].a;
		sa_disc d = { { 0, 0 }, 0, SK_NONE, SK_NONE, 0 };
		if (!(hi > lo))
			continue;
		for (i = 0; i < 80; i++)
		{
			double m = 0.5 * (lo + hi);
			if (!(m > lo && m < hi))
				break;
			sa_probe(X, C, C->p[b].e, m, &d);
			if (d.piece == SK_NONE || d.piece == b)
				break;
			if (d.piece == before) lo = m, vb = d.u;
			else if (d.piece == after) hi = m, va = d.u;
			else
			{
				/* another one: the cell in two */
				node = sa_node(X, C, d.c, d.r);
				sa_part(X, C, b, m, d.piece, d.u, node);
				sa_part(X, C, d.piece, d.u, b, m, node);
				return;
			}
		}
		if (d.piece != before && d.piece != after)
			continue;                   /* (its own centre, or nothing: another piece to start from) */
		node = sa_node(X, C, d.c, d.r);
		sa_part(X, C, before, vb, b, lo, node);
		sa_part(X, C, b, lo, after, va, node);
		sa_part(X, C, after, va, before, vb, node);
		return;
	}
	if (X->r.st == QAWS_STATUS_OK)
	{
		/* all one circle's arcs round one centre: nothing between them */
		for (i = 1; i < n && C->p[i].gate == C->p[0].gate; i++)
			;
		if (i < n)
			X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
	}
}

/* ---- the reflex corners that stay corners (sigma past pi) ---- */

static int sa_cmp_hit(void const* p, void const* q)
{
	double a = ((sa_hit const*)p)->t, b = ((sa_hit const*)q)->t;
	return (a > b) - (a < b);
}

/* a new element, a circle opened at p at time t between a and b, turning by turn from a's normal there; its number */
static unsigned int sa_opened(sa_ctx* X, double const* p, double t, unsigned int a, unsigned int b, double turn, unsigned int node)
{
	unsigned int g, e = X->ne;
	double q[2], n[2], d[2];
	sk_sup* w;
	if (e == X->cape)
	{
		X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
		return SK_NONE;
	}
	g = sk_support_circle(&X->r, p, t, 1, node);
	if (g == SK_NONE)
		return SK_NONE;
	sa_at(X->e + a, sa_foot(X->e + a, p[0], p[1]), q, n, d);
	w = X->r.sup + g;
	w->a0 = atan2(n[1], n[0]), w->sweep = turn;
	w->start[0] = p[0] - t * n[0], w->start[1] = p[1] - t * n[1];
	sa_support(X->e + e, w);
	X->e[e].sup = g, X->e[e].prev = a, X->e[e].next = b, X->start[e] = node, X->mit[e] = SK_NONE;
	return X->ne++;
}

/* when path m passes element e's front */
static void sa_passes(sa_ctx* X, unsigned int m, unsigned int e, double* bound)
{
	sk_run* r = &X->r;
	sa_miter const* M = X->m + m;
	sa_elem const* E = X->e + e;
	double tol = r->s->tol, len = E->line ? E->len : fabs(E->sweep) * (E->vertex ? 1 : E->r), slack = tol / (len > 0 ? len : 1);
	unsigned int i;
	if (E->sup == X->e[M->a].sup || E->sup == X->e[M->b].sup)
		return;
	r->collect = 1, r->ncoll = 0;
	sk_hits(r, M->corner, E->sup);
	r->collect = 0;
	for (i = 0; i < r->ncoll && r->st == QAWS_STATUS_OK; i++)
	{
		sk_event const* f = r->coll + i;
		double u;
		if (f->t > *bound + tol || (f->t <= M->t0 + tol && hypot(f->p[0] - M->p[0], f->p[1] - M->p[1]) <= 10 * tol))
			continue;
		u = sa_foot(E, f->p[0], f->p[1]);
		if (u >= -slack && u <= 1 + slack)
		{
			if (f->t < *bound)
				*bound = f->t;
		}
		else if (E->line ? (u < 0 ? E->pre : E->post) == SK_NONE : E->pre == SK_NONE && E->post == SK_NONE)
			continue;
		if (!sk_grow((void**)&X->hit, &X->caphit, (size_t)X->nhit + 1, sizeof(sa_hit)))
		{
			r->st = QAWS_STATUS_ALLOCATION_FAILURE;
			return;
		}
		X->hit[X->nhit].t = f->t, X->hit[X->nhit].p[0] = f->p[0], X->hit[X->nhit].p[1] = f->p[1];
		X->hit[X->nhit].m = m, X->hit[X->nhit++].e = e;
	}
}

/* the place of p along an edge past its end (or before its start): round a small circle more than half a turn on */
static double sa_past(sa_elem const* E, double const* p, int end)
{
	double u = sa_foot(E, p[0], p[1]);
	if (!E->line && (end ? u < 0 : u > 1))
		u += (end ? 2 : -2) * SK_PI / fabs(E->sweep);
	return u;
}

/* a new path between elements a and b, from p at time t; its number */
static unsigned int sa_path(sa_ctx* X, unsigned int a, unsigned int b, double const* p, double t, unsigned int from)
{
	sa_miter* M;
	if (!sk_grow((void**)&X->m, &X->capm, (size_t)X->nm + 1, sizeof(sa_miter)))
	{
		X->r.st = QAWS_STATUS_ALLOCATION_FAILURE;
		return SK_NONE;
	}
	M = X->m + X->nm;
	memset(M, 0, sizeof *M);
	M->a = a, M->b = b, M->p[0] = p[0], M->p[1] = p[1], M->t0 = t, M->t1 = -1, M->from = from;
	M->pa = X->e[a].post, M->pb = X->e[b].pre;
	M->ua0 = t > 0 ? sa_past(X->e + a, p, 1) : 1, M->ub0 = t > 0 ? sa_past(X->e + b, p, 0) : 0;
	M->hit = M->met = M->next = SK_NONE;
	X->e[a].post = X->e[b].pre = X->nm;
	return X->nm++;
}

/* a path's passings, up to the first for sure */
static void sa_follow(sa_ctx* X, unsigned int m)
{
	sk_run* r = &X->r;
	sa_miter* M = X->m + m;
	double bound = 1e300, ts;
	unsigned int e;
	int spike;
	r->now = M->t0;
	M->corner = sk_corner_new(r, M->p, M->t0, X->e[M->a].sup, X->e[M->b].sup, SK_NONE, SK_NONE, 0, &spike);
	if (M->corner == SK_NONE)
		return;
	if (spike || r->c[M->corner].smooth)
	{
		r->st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	if (M->t0 == 0 && r->c[M->corner].kind == SK_CONIC)
	{
		/* the crossing at the corner itself, however near the other one is */
		sk_corner* c = r->c + M->corner;
		double q[4];
		if (sk_cross(X->r.sup + c->in, X->r.sup + c->out, 0, r->eps, q) == 2)
			c->branch = hypot(q[2] - M->p[0], q[3] - M->p[1]) < hypot(q[0] - M->p[0], q[1] - M->p[1]);
		c->tend = sk_tend(r, c);
	}
	ts = sk_splice_time(r, r->c + M->corner, r->s->sigma);
	if (ts < 1e299)
	{
		if (!sk_grow((void**)&X->hit, &X->caphit, (size_t)X->nhit + 1, sizeof(sa_hit)))
		{
			r->st = QAWS_STATUS_ALLOCATION_FAILURE;
			return;
		}
		bound = ts;
		X->hit[X->nhit].t = ts, X->hit[X->nhit].m = m, X->hit[X->nhit].e = SK_NONE;
		sk_pos(r, r->c + M->corner, ts, X->hit[X->nhit++].p);
	}
	/* shortcut: every element against every path, a grid when regions of thousands of corners are slow */
	for (e = 0; e < X->ne && r->st == QAWS_STATUS_OK; e++)
		sa_passes(X, m, e, &bound);
}

/* path m ends at p at time t */
static void sa_end(sa_ctx* X, unsigned int m, double const* p, double t, unsigned int node)
{
	sa_miter* M = X->m + m;
	M->t1 = t, M->node = node;
	M->ua = sa_past(X->e + M->a, p, 1), M->ub = sa_past(X->e + M->b, p, 0);
	if (!(M->ua > M->ua0) || !(M->ub < M->ub0))
		X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;    /* (a path always leaves both behind) */
}

/* how the way turns at p from element a to element b */
static double sa_turn(sa_ctx const* X, unsigned int a, unsigned int b, double const* p)
{
	double x[2], y[2];
	sk_dir_at(X->r.sup + X->e[a].sup, p, x), sk_dir_at(X->r.sup + X->e[b].sup, p, y);
	return atan2(x[0] * y[1] - x[1] * y[0], x[0] * y[0] + x[1] * y[1]);
}

/* what follows where path m and the one it met end, between m's edge before and the other's edge after */
static void sa_after(sa_ctx* X, unsigned int m, double const* p, double t)
{
	sa_miter* M = X->m + m;
	unsigned int a = M->a, b = X->m[M->met].b, k;
	double turn;
	if (a == b)
	{
		X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	turn = sa_turn(X, a, b, p);
	M->after = SA_CLOSED;
	/* (reflex, it is within what both corners leave open: past that, the part between the two edges has just closed) */
	if (turn > 1e-7 || turn < fmax(sa_turn(X, a, M->b, p), sa_turn(X, X->m[M->met].a, b, p)) - 1e-7)
		return;
	X->e[a].next = b, X->e[b].prev = a;
	if (turn >= -1e-7)
		M->after = SA_SMOOTH, X->e[a].smooth = 1;
	else if (-turn <= X->kink || SK_PI - turn >= X->r.s->sigma - 1e-9)
	{
		M->after = SA_ROUND, M->next = k = sa_opened(X, p, t, a, b, turn, M->node);
		if (k != SK_NONE)
			X->e[a].next = X->e[b].prev = k;
	}
	else
	{
		k = sa_path(X, a, b, p, t, M->node);
		X->m[m].after = SA_MITER, X->m[m].next = k;
	}
}

/* Paths m[0 .. n) end together at p, or two do on another edge's front: nothing goes on from there, every part between them
   closes. 0: something does. */
static int sa_all_close(sa_ctx const* X, unsigned int const* m, unsigned int n, double const* p)
{
	double from[8], open[8], d[2];
	unsigned int i, k, z;
	for (i = 0; i < n; i++)
	{
		/* what each corner leaves open: from its edge after, round to its edge before */
		sk_dir_at(X->r.sup + X->e[X->m[m[i]].b].sup, p, d);
		from[i] = atan2(d[1], d[0]), open[i] = SK_PI - sa_turn(X, X->m[m[i]].a, X->m[m[i]].b, p);
	}
	for (i = 0; i < n && n > 2; i++)
		for (k = 0; k < n; k++)
		{
			double w = i == k ? 0 : SK_PI - sa_turn(X, X->m[m[i]].a, X->m[m[k]].b, p);
			if (w < SK_PI - 1e-7)
				continue;
			for (z = 0; z < n; z++)
			{
				double at = from[k] - from[z] + 1e-7;
				at -= 2 * SK_PI * floor(at / (2 * SK_PI));
				if (at + w > open[z] + 3e-7)
					break;
			}
			if (z == n)
				return 0;
		}
	return 1;
}

/* an element's own front, other than those of paths a and b, passes p at time t */
static int sa_front(sa_ctx const* X, unsigned int a, unsigned int b, double const* p, double t)
{
	unsigned int e;
	double tol = 10 * X->r.s->tol, u;
	for (e = 0; e < X->ne; e++)
	{
		sa_elem const* E = X->e + e;
		double len = E->line ? E->len : fabs(E->sweep) * (E->vertex ? 1 : E->r);
		if (e == X->m[a].a || e == X->m[a].b || e == X->m[b].a || e == X->m[b].b || fabs(sk_resid(X->r.sup + E->sup, p, t)) > tol)
			continue;
		u = sa_foot(E, p[0], p[1]);
		if (u * len >= -tol && (u - 1) * len <= tol && t >= (E->vertex ? -E->r : 0))
			return 1;
	}
	return 0;
}

/* every path to its end, in the order of time: a place past another edge's corner counts once that corner's path is
   there */
static void sa_paths(sa_ctx* X)
{
	sk_run* r = &X->r;
	double tol = r->s->tol;
	unsigned int i, k, e, n = X->nm;
	for (i = 0; i < n && r->st == QAWS_STATUS_OK; i++)
		sa_follow(X, i);
	qsort(X->hit, X->nhit, sizeof(sa_hit), sa_cmp_hit);
	for (i = 0; i < X->nhit && r->st == QAWS_STATUS_OK; i++)
	{
		sa_hit const h = X->hit[i];
		sa_miter* M = X->m + h.m;
		unsigned int nhit = X->nhit, nm = X->nm, ne = X->ne, node, all[8], nall = 1;
		if (M->t1 >= 0)
			continue;
		if (h.e == SK_NONE)
		{
			node = sa_node(X, NULL, h.p, h.t);
			sa_end(X, h.m, h.p, h.t, node);
			if (r->st == QAWS_STATUS_OK)
				k = sa_opened(X, h.p, h.t, M->a, M->b, SK_PI - r->s->sigma, node), M->next = k;
			if (r->st == QAWS_STATUS_OK)
				X->e[M->a].next = X->e[M->b].prev = M->next;
		}
		else
		{
			sa_elem const* E = X->e + h.e;
			double u = sa_foot(E, h.p[0], h.p[1]), len = E->line ? E->len : fabs(E->sweep) * (E->vertex ? 1 : E->r), slack = tol / (len > 0 ? len : 1);
			if (u > 1 + slack || u < -slack)
			{
				/* past the edge: as far as the corner's path there is by now */
				unsigned int end, on = 0;
				for (end = 0; end < 2 && !on; end++)
				{
					double q[2];
					k = end ? E->post : E->pre;
					if (k == SK_NONE)
						continue;
					u = sa_past(E, h.p, (int)end);
					if (X->m[k].t1 < 0)
						sk_pos(r, r->c + X->m[k].corner, h.t, q);
					if (end ? u > 1 && u <= (X->m[k].t1 < 0 ? sa_past(E, q, 1) : X->m[k].ua) + slack
						: u < 0 && u >= (X->m[k].t1 < 0 ? sa_past(E, q, 0) : X->m[k].ub) - slack)
						on = 1;
				}
				if (!on)
					continue;
			}
			else
				u = u < 0 ? 0 : (u > 1 ? 1 : u);
			for (k = 0; k < X->nm; k++)
			{
				double q[2];
				if (k == h.m || X->m[k].t1 >= 0 || X->m[k].t0 >= h.t - tol)
					continue;
				sk_pos(r, r->c + X->m[k].corner, h.t, q);
				if (hypot(q[0] - h.p[0], q[1] - h.p[1]) > 10 * tol)
					continue;
				/* shortcut: up to 8 paths at a point, more are left to the events */
				if (nall < 8)
					all[nall] = k;
				nall++;
			}
			all[0] = h.m;
			if (nall > 8 || !sa_all_close(X, all, nall, h.p))
			{
				r->st = QAWS_STATUS_NUMERICAL_FAILURE;
				return;
			}
			node = sa_node(X, NULL, h.p, h.t);
			sa_end(X, h.m, h.p, h.t, node);
			if (nall == 1)
				M->hit = h.e, M->hu = u;
			else
			{
				for (k = 1; k < nall; k++)
					sa_end(X, all[k], h.p, h.t, node), X->m[all[k]].joins = k > 1;
				M->met = all[1], X->m[all[1]].met = h.m;
				if (r->st == QAWS_STATUS_OK && nall == 2 && !sa_front(X, h.m, all[1], h.p, h.t))
				{
					sa_after(X, h.m, h.p, h.t);
					if (r->st == QAWS_STATUS_OK)
						sa_after(X, all[1], h.p, h.t);
				}
			}
		}
		/* the new paths, and the new circles against the others */
		for (k = nm; k < X->nm && r->st == QAWS_STATUS_OK; k++)
			sa_follow(X, k);
		r->now = h.t;
		for (e = ne; e < X->ne && r->st == QAWS_STATUS_OK; e++)
			for (k = 0; k < nm && r->st == QAWS_STATUS_OK; k++)
				if (X->m[k].t1 < 0)
				{
					double bound = 1e300;
					sa_passes(X, k, e, &bound);
				}
		if (X->nhit > nhit)
			qsort(X->hit + i + 1, X->nhit - i - 1, sizeof(sa_hit), sa_cmp_hit);
	}
	for (k = 0; k < X->nm; k++)
		if (X->m[k].t1 < 0 && r->st == QAWS_STATUS_OK)
			r->st = QAWS_STATUS_NUMERICAL_FAILURE;
	if (r->st != QAWS_STATUS_OK)
		return;
	/* the edges reach on as far as their paths; every place is along them from now on */
	for (e = 0; e < X->ne; e++)
	{
		sa_elem* E = X->e + e;
		sa_elem old = *E;
		double lo = old.pre == SK_NONE ? 0 : X->m[old.pre].ub, hi = old.post == SK_NONE ? 1 : X->m[old.post].ua, w = hi - lo;
		if (old.pre == SK_NONE && old.post == SK_NONE)
			continue;
		if (!old.line && w * fabs(old.sweep) > 2 * SK_PI)
		{
			r->st = QAWS_STATUS_NUMERICAL_FAILURE;
			return;
		}
		sa_cut(E, r->sup + old.sup, old.u0 + lo * (old.u1 - old.u0), old.u0 + hi * (old.u1 - old.u0));
		E->smooth = old.smooth, E->sup = old.sup, E->prev = old.prev, E->next = old.next, E->part = old.part, E->pre = old.pre, E->post = old.post;
		E->c0 = (0 - lo) / w, E->c1 = (1 - lo) / w;
		for (k = 0; k < X->nm; k++)
		{
			sa_miter* M = X->m + k;
			if (M->a == e)
				M->ua0 = (M->ua0 - lo) / w, M->ua = (M->ua - lo) / w;
			if (M->b == e)
				M->ub0 = (M->ub0 - lo) / w, M->ub = (M->ub - lo) / w;
			if (M->hit == e)
				M->hu = (M->hu - lo) / w;
		}
	}
}

/* what follows path m at the head of the pieces p (n, room for one more), after the one that ends where it met another */
static unsigned int sa_seat(sa_ctx* X, unsigned int m, sa_piece* p, unsigned int n)
{
	sa_miter const* M = X->m + m;
	unsigned int e = p[0].e, i;
	if (M->after == SA_CLOSED)
	{
		p[0].gate = M->node;
		return n;
	}
	p[0].gate = SK_NONE, X->start[e] = M->node, X->mit[e] = M->after == SA_MITER ? M->next : SK_NONE;
	if (M->after != SA_ROUND)
		return n;
	for (i = n; i > 0; i--)
		p[i] = p[i - 1];
	p[0].e = M->next, p[0].a = 0, p[0].b = 1, p[0].gate = SK_NONE;
	return n + 1;
}

/* the piece of a cell where its joint before element e waits, or that holds place u of it (u < 0: the joint); SK_NONE */
static unsigned int sa_find(sa_cell const* C, unsigned int e, double u)
{
	unsigned int i, best = SK_NONE;
	double off = 1e-9;
	for (i = 0; i < C->n; i++)
	{
		sa_piece const* q = C->p + i;
		double d;
		if (q->e != e || (u < 0 && q->gate != SK_NONE))
			continue;
		d = u < 0 ? 0 : fmax(q->a - u, u - q->b);
		if (d < off)
			off = d, best = i;
	}
	return best;
}

/* a place of a cell's loop moved to the start of the next piece, or of its own, when it is a joint but for rounding */
static void sa_snap(sa_ctx const* X, sa_cell const* C, unsigned int* i, double* u)
{
	sa_elem const* E = X->e + C->p[*i].e;
	double len = E->line ? E->len : fabs(E->sweep) * (E->vertex ? 1 : E->r), tol = 1e-7 * (E->vertex ? 1 : X->ext);
	if ((1 - *u) * len <= tol && C->p[(*i + 1) % C->n].gate == SK_NONE && X->mit[C->p[(*i + 1) % C->n].e] == SK_NONE)
		*i = (*i + 1) % C->n, *u = 0;
	else if (*u * len <= tol && C->p[*i].gate == SK_NONE && X->mit[C->p[*i].e] == SK_NONE)
		*u = 0;
}

/* the waiting joint at piece i of a cell is a reflex corner: its path, and the cell cut (or joined to the cell O) at
   its end. 0: its end is not there. */
static int sa_corner(sa_ctx* X, sa_cell const* C, unsigned int i, sa_cell const* O)
{
	unsigned int m = X->mit[C->p[i].e], n = C->n, j, k, a, b;
	sa_miter const M = X->m[m];
	sa_cell const* D = O ? O : C;
	sa_piece* p;
	if (M.joins)
	{
		/* to the disc where the others met, once it is there */
		for (j = 0; j < D->n && D->p[j].gate != M.node; j++)
			;
		if (O || j == D->n)
			return 0;
		sa_joint(X, M.b, M.node);
		X->mit[M.b] = SK_NONE;
		for (k = 0; k < 2; k++)
		{
			unsigned int f = k ? j : i, len = ((k ? i : j) + n - f) % n, z;
			p = sa_cell_new(X, len);
			if (!p)
				return 1;
			for (z = 0; z < len; z++)
				p[z] = C->p[(f + z) % n];
			p[0].gate = M.node;
		}
		return 1;
	}
	if (M.hit == SK_NONE && M.met == SK_NONE)
	{
		/* a circle opened there, between its two edges */
		if (O)
			return 0;
		p = sa_cell_new(X, n + 1);
		if (!p)
			return 1;
		sa_joint(X, C->p[i].e, M.node);
		for (k = 0; k < n; k++)
			p[k + 1] = C->p[(i + k) % n];
		p[0].e = M.next, p[0].a = 0, p[0].b = 1, p[0].gate = SK_NONE;
		X->start[M.b] = M.node, X->mit[M.b] = SK_NONE;
		return 1;
	}
	j = M.met != SK_NONE ? sa_find(D, X->m[M.met].b, -1) : sa_find(D, M.hit, M.hu);
	if (j == SK_NONE || (M.met != SK_NONE && X->mit[D->p[j].e] != M.met))
		return 0;
	sa_joint(X, M.b, M.node);
	X->mit[M.b] = SK_NONE;
	if (M.met != SK_NONE)
		sa_joint(X, X->m[M.met].b, M.node), X->mit[X->m[M.met].b] = SK_NONE;
	if (O)
	{
		p = sa_cell_new(X, n + O->n + 3);
		if (!p)
			return 1;
		for (k = 0; k < n; k++)
			p[k] = C->p[(i + k) % n];
		p[0].gate = M.node;
		a = M.met != SK_NONE ? sa_seat(X, M.met, p, n) : n;
		for (k = 0; k < O->n; k++)
			p[a + k] = O->p[(j + k) % O->n];
		p[a].gate = M.node;
		if (M.met != SK_NONE)
			b = sa_seat(X, m, p + a, O->n);
		else
			p[a].a = M.hu, p[a + O->n] = O->p[j], p[a + O->n].b = M.hu, b = O->n + 1;
		if (M.met == SK_NONE && O->n == 1)
			p[a + 1].gate = O->p[j].gate;
		X->cell[X->nc - 1].n = a + b;
		return 1;
	}
	if (M.met == SK_NONE)
	{
		double u = M.hu < C->p[j].a ? C->p[j].a : (M.hu > C->p[j].b ? C->p[j].b : M.hu), c[2];
		unsigned int f = C->p[j].e, last;
		int joint, head = 0, tail = 0;
		sa_snap(X, C, &j, &u);
		last = (j + n - 1) % n;
		joint = u == 0 && C->p[j].gate == SK_NONE && j != i;
		c[0] = X->at[3 * (size_t)M.node], c[1] = X->at[3 * (size_t)M.node + 1];
		/* at the end of an edge on one line or circle with one of the path's: the two go on as one front */
		if (!X->e[f].vertex && !X->e[C->p[j].e].vertex)
			head = fabs(sa_turn(X, f, M.b, c)) <= 1e-7, tail = joint && fabs(sa_turn(X, M.a, C->p[j].e, c)) <= 1e-7;
		if (joint)
			sa_joint(X, C->p[j].e, M.node), sa_part(X, C, i, C->p[i].a, last, C->p[last].b, M.node);
		else
			sa_part(X, C, i, C->p[i].a, j, u, M.node);
		if (head && X->r.st == QAWS_STATUS_OK)
			X->cell[X->nc - 1].p[0].gate = SK_NONE, X->start[M.b] = M.node, X->e[M.b].prev = joint ? C->p[last].e : f;
		sa_part(X, C, j, u, (i + n - 1) % n, C->p[(i + n - 1) % n].b, M.node);
		if (tail && X->r.st == QAWS_STATUS_OK)
			X->cell[X->nc - 1].p[0].gate = SK_NONE, X->start[C->p[j].e] = M.node, X->e[C->p[j].e].prev = M.a;
		return 1;
	}
	for (k = 0; k < 2; k++)
	{
		/* from one joint to the other */
		unsigned int f = k ? j : i, g = k ? i : j, len = (g + n - f) % n, z;
		p = sa_cell_new(X, len + 1);
		if (!p)
			return 1;
		for (z = 0; z < len; z++)
			p[z] = C->p[(f + z) % n];
		X->cell[X->nc - 1].n = sa_seat(X, k ? m : M.met, p, len);
	}
	return 1;
}

/* The corners' paths, before any other disc: first those that something follows (the circles they open, and where some in
   one cell meet), then, with the holes open, the rest. */
static void sa_first(sa_ctx* X, int rest)
{
	unsigned int c, i, late = 0;
	for (c = 0; X->nm && X->r.st == QAWS_STATUS_OK;)
	{
		sa_cell C;
		int done = 0;
		if (c == X->nc)
		{
			if (late++ || !rest)
				return;
			c = 0;
			continue;
		}
		C = X->cell[c];
		for (i = 0; i < C.n && !done; i++)
		{
			sa_miter const* M = C.p[i].gate == SK_NONE && X->mit[C.p[i].e] != SK_NONE ? X->m + X->mit[C.p[i].e] : NULL;
			done = M && (late || M->hit == SK_NONE) && sa_corner(X, &C, i, NULL);
		}
		if (!done)
			c++;
		else if (X->r.st == QAWS_STATUS_OK)
			qaws_internal_free(C.p), X->cell[c] = X->cell[--X->nc], c = late = 0;
	}
}

/* one cell */
static void sa_step(sa_ctx* X, sa_cell const* C)
{
	unsigned int n = C->n, i, open = 0, at = SK_NONE, node;
	sa_disc d;
	for (i = 0; i < n; i++)
		open += C->p[i].gate == SK_NONE;
	if (!open)
	{
		if (n == 2)
			sa_bisector(X, C);
		else if (n > 2)
			sa_branch(X, C);
		return;
	}
	/* the middle one of the joints that wait */
	for (i = 0, open = (open + 1) / 2; open; i++)
		if (C->p[i].gate == SK_NONE)
			at = i, open--;
	if (X->mit[C->p[at].e] != SK_NONE)
	{
		if (!sa_corner(X, C, at, NULL))
			X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	sa_probe(X, C, C->p[at].e, 0, &d);
	if (d.self != SK_NONE)
	{
		/* the joint's own arc closes round its centre: to its other end */
		int out = d.self == C->p[at].e;
		d.piece = out ? at : (at + n - 1) % n, d.u = out ? C->p[d.piece].b : C->p[d.piece].a;
	}
	if (d.piece == SK_NONE)
	{
		X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	node = sa_node(X, C, d.c, d.r);
	if (X->r.st != QAWS_STATUS_OK)
		return;
	sa_joint(X, C->p[at].e, node);
	if (d.piece == at)
	{
		/* (on its own piece's end) */
		sa_part(X, C, at, 0, at, d.u, node);
		sa_part(X, C, at, d.u, (at + n - 1) % n, C->p[(at + n - 1) % n].b, node);
		if (n == 1 && X->r.st == QAWS_STATUS_OK)
			X->cell[X->nc - 1].p[0].a = X->cell[X->nc - 1].p[0].b;
		return;
	}
	sa_part(X, C, at, 0, d.piece, d.u, node);
	sa_part(X, C, d.piece, d.u, (at + n - 1) % n, C->p[(at + n - 1) % n].b, node);
}

/* the loop C from place u of piece i all the way round, behind disc d; the pieces written */
static unsigned int sa_round(sa_ctx* X, sa_cell const* C, unsigned int i, double u, unsigned int d, sa_piece* p)
{
	unsigned int k, n = C->n;
	for (k = 0; k <= n; k++)
		p[k] = C->p[(i + k) % n];
	p[0].a = u, p[0].gate = d;
	if (u == 0 && C->p[i].gate == SK_NONE)
	{
		sa_joint(X, C->p[i].e, d);      /* (the joint has its disc: nothing left of the piece behind it) */
		return n;
	}
	p[n].b = u;
	return n + 1;
}

/* A hole's loop (cell h) opened to the rest at its rightmost point: the disc there has the hole all on its left, so it
   touches another loop, one that reaches farther right. */
static void sa_open_hole(sa_ctx* X, unsigned int h)
{
	sa_cell const H = X->cell[h];
	sa_cell all, O;
	double best = -HUGE_VAL, u = 0;
	unsigned int i, j, k, c, b = 0, node, n = 0;
	sa_disc d;
	sa_piece* p;
	/* at a reflex corner's path to another loop, when there is one: first to one of its corners' */
	for (j = 0; j < 2; j++)
	for (i = 0; i < H.n; i++)
		if (H.p[i].gate == SK_NONE && X->mit[H.p[i].e] != SK_NONE && (X->m[X->mit[H.p[i].e]].met == SK_NONE) == (j == 1))
			for (c = 0; c < X->nc; c++)
			{
				O = X->cell[c];
				if (c == h || !O.n || !sa_corner(X, &H, i, &O))
					continue;
				qaws_internal_free(H.p), X->cell[h].p = NULL, X->cell[h].n = 0;
				qaws_internal_free(O.p), X->cell[c].p = NULL, X->cell[c].n = 0;
				return;
			}
	for (i = 0; i < H.n; i++)
	{
		sa_elem const* E = X->e + H.p[i].e;
		double x[2], m[2], t[2], a, v = 0;
		/* at an edge's start, or where the normal points right */
		for (j = E->vertex || E->pre != SK_NONE ? 1 : 0; j < (E->line ? 1u : 2u); j++)
		{
			if (j)
			{
				a = E->s < 0 ? -E->a0 : SK_PI - E->a0;
				a += 2 * SK_PI * floor((0.5 * E->sweep - a) / (2 * SK_PI) + 0.5), v = a / E->sweep;
				if (!(v > -1e-9 && v < 1 + 1e-9))
					continue;
				v = v < 0 ? 0 : (v > 1 ? 1 : v);
			}
			/* (another hole opened to it may have cut it) */
			if (v < H.p[i].a || v > H.p[i].b)
				continue;
			sa_at(E, v, x, m, t);
			if (x[0] > best || (x[0] == best && j))
				best = x[0], b = i, u = v;
		}
	}
	sa_snap(X, &H, &b, &u);
	for (c = 0; c < X->nc; c++)
		n += X->cell[c].n;
	all.n = n, all.p = (sa_piece*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_piece), n));
	if (!all.p)
	{
		X->r.st = QAWS_STATUS_ALLOCATION_FAILURE;
		return;
	}
	for (c = n = 0; c < X->nc; c++)
		for (i = 0; i < X->cell[c].n; i++)
			all.p[n++] = X->cell[c].p[i];
	sa_probe(X, &all, H.p[b].e, u, &d);
	qaws_internal_free(all.p);
	for (c = 0, k = d.piece; k != SK_NONE && k >= X->cell[c].n; c++)
		k -= X->cell[c].n;
	if (d.piece == SK_NONE || c == h)
	{
		X->r.st = QAWS_STATUS_NUMERICAL_FAILURE;
		return;
	}
	O = X->cell[c];
	sa_snap(X, &O, &k, &d.u);
	node = sa_node(X, NULL, d.c, d.r);
	p = X->r.st == QAWS_STATUS_OK ? sa_cell_new(X, H.n + O.n + 2) : NULL;
	if (!p)
		return;
	n = sa_round(X, &H, b, u, node, p);
	n += sa_round(X, &O, k, d.u, node, p + n);
	X->cell[X->nc - 1].n = n;
	/* (their old cells left empty) */
	qaws_internal_free(H.p), X->cell[h].p = NULL, X->cell[h].n = 0;
	qaws_internal_free(O.p), X->cell[c].p = NULL, X->cell[c].n = 0;
}

static int sa_cmp_rec(void const* p, void const* q)
{
	sa_rec const *a = (sa_rec const*)p, *b = (sa_rec const*)q;
	if (a->e != b->e)
		return a->e < b->e ? -1 : 1;
	if (a->key != b->key)
		return a->key > b->key ? -1 : 1;
	return (a->sub > b->sub) - (a->sub < b->sub);
}

/* the faces: along each element from its end back to its start, the arcs its discs drew */
static qaws_status sa_faces(sa_ctx* X)
{
	qaws_skeleton* s = X->r.s;
	unsigned int f, i, total = 0;
	qaws_status st = QAWS_STATUS_OK;
	s->face_first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)s->nsup + 1));
	s->face_nodes = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)X->nrec + 2 * (size_t)s->nsup + 1));
	if (!s->face_first || !s->face_nodes)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	qsort(X->rec, X->nrec, sizeof(sa_rec), sa_cmp_rec);
	for (f = 0; f < s->nsup && st == QAWS_STATUS_OK; f++)
	{
		unsigned int na = s->sup[f].na, cur = s->sup[f].nb, lo = 0, hi = X->nrec;
		while (lo < hi)
		{
			unsigned int m = (lo + hi) / 2;
			if (X->rec[m].e < f) lo = m + 1;
			else hi = m;
		}
		s->face_first[f] = total;
		s->face_nodes[total++] = na;
		if (cur != na)
			s->face_nodes[total++] = cur;
		for (; lo < X->nrec && X->rec[lo].e == f && st == QAWS_STATUS_OK; lo++)
		{
			/* the next one, or one as far along that goes on from here (pieces of no length) */
			for (i = lo; i < X->nrec && X->rec[i].e == f && X->rec[i].key >= X->rec[lo].key - 1e-6; i++)
			{
				qaws_skeleton_arc const* a = s->arcs + X->rec[i].arc;
				if (a->node_a == cur || a->node_b == cur)
				{
					sa_rec t = X->rec[i];
					for (; i > lo; i--)
						X->rec[i] = X->rec[i - 1];
					X->rec[lo] = t, cur = a->node_a == cur ? a->node_b : a->node_a;
					break;
				}
			}
			if (i != lo)
				st = QAWS_STATUS_NUMERICAL_FAILURE;
			else if (cur != na)
				s->face_nodes[total++] = cur;
		}
		if (cur != na)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
	}
	s->face_first[s->nsup] = total;
	return st;
}

/* a part of a support: its places, its start's node and the part next round the region */
typedef struct sa_seg
{
	unsigned int sup, part, node, nx;
	double u0, u1;
} sa_seg;

typedef struct sa_spot
{
	double x, y, u;
	unsigned int seg, prev;
} sa_spot;

static int sa_cmp_spot(void const* p, void const* q)
{
	sa_spot const *a = (sa_spot const*)p, *b = (sa_spot const*)q;
	if (a->x != b->x)
		return a->x < b->x ? -1 : 1;
	return (a->seg > b->seg) - (a->seg < b->seg);
}

static int sa_cmp_place(void const* p, void const* q)
{
	double a = ((sa_spot const*)p)->u, b = ((sa_spot const*)q)->u;
	return (a > b) - (a < b);
}

/* how far a support is from a point, and its nearest place there */
static double sa_place(sa_elem const* e, double x, double y, double* u)
{
	double p[2], n[2], t[2];
	*u = sa_foot(e, x, y);
	*u = *u < 0 ? 0 : (*u > 1 ? 1 : *u);
	sa_at(e, *u, p, n, t);
	return hypot(p[0] - x, p[1] - y);
}

/* The supports in parts, linked round the region (seg, count n). Where loops touch at a point, or a corner touches an
   edge, which is cut there, each part is followed by the one across the region's own wedge, so that no loop passes
   through a point another one holds. */
static qaws_status sa_link(qaws_skeleton const* s, sk_sup* sup, sa_seg** out, unsigned int* count)
{
	unsigned int i, j, k, m, l, n = s->ninput, cap = 0, ncut = 0, capcut = 0, base = 0, *to = NULL;
	double tol = s->tol;
	sa_seg* seg = NULL;
	sa_spot *at = (sa_spot*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_spot), (size_t)n + 1)), *cut = NULL;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	*out = NULL, *count = 0;
	if (!at)
		return st;
	for (i = 0; i < n; i++)
		at[i].x = sup[i].start[0], at[i].y = sup[i].start[1], at[i].u = 0, at[i].seg = at[i].prev = i;
	qsort(at, n, sizeof(sa_spot), sa_cmp_spot);
	for (l = 0; l < s->nloops; l++)
	{
		unsigned int first = base;
		for (i = s->loop_first[l]; i < s->loop_first[l + 1]; i++)
		{
			/* the corners on it, off its ends */
			sa_elem E;
			double end[2], z[2], lo, hi, u;
			unsigned int a = 0, b = n, na = sup[i].na;
			sa_support(&E, sup + i);
			sa_at(&E, 1, end, z, z);
			lo = fmin(E.p[0], end[0]), hi = fmax(E.p[0], end[0]);
			if (!E.line)
			{
				/* (its box: no farther out than its bulge) */
				u = fmin(fabs(E.sweep), SK_PI), u = E.r * (1 - cos(0.5 * u)) + (fabs(E.sweep) > SK_PI ? E.r : 0);
				lo -= u, hi += u;
			}
			while (a < b)
			{
				m = (a + b) / 2;
				if (at[m].x < lo - tol) a = m + 1;
				else b = m;
			}
			for (ncut = 0; a < n && at[a].x <= hi + tol; a++)
			{
				if (hypot(at[a].x - E.p[0], at[a].y - E.p[1]) <= 2 * tol || hypot(at[a].x - end[0], at[a].y - end[1]) <= 2 * tol ||
					!(sa_place(&E, at[a].x, at[a].y, &u) <= tol) || !(u > 0 && u < 1))
					continue;
				if (!sk_grow((void**)&cut, &capcut, (size_t)ncut + 1, sizeof(sa_spot)))
					goto done;
				cut[ncut] = at[a], cut[ncut++].u = u;
			}
			if (ncut > 1)
				qsort(cut, ncut, sizeof(sa_spot), sa_cmp_place);
			for (j = 0, u = 0, k = 0; j <= ncut; j++)
			{
				if (j < ncut && (cut[j].u - u) * (E.line ? E.len : fabs(E.sweep) * E.r) <= 2 * tol)
					continue;               /* (several corners there: one cut) */
				if (!sk_grow((void**)&seg, &cap, (size_t)base + 1, sizeof(sa_seg)))
					goto done;
				seg[base].sup = i, seg[base].part = k++, seg[base].node = na, seg[base].u0 = u, seg[base].u1 = u = j < ncut ? cut[j].u : 1;
				seg[base].nx = base + 1, base++;
				if (j < ncut)
					na = sup[cut[j].seg].na;
			}
		}
		if (base > first)
			seg[base - 1].nx = first;
	}
	n = base;
	qaws_internal_free(at);
	at = (sa_spot*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_spot), (size_t)n + 1));
	to = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)n + 1));
	if (!at || !to)
		goto done;
	for (i = 0; i < n; i++)
	{
		sa_elem E;
		j = seg[i].nx;
		sa_cut(&E, sup + seg[j].sup, seg[j].u0, seg[j].u1);
		at[j].x = E.p[0], at[j].y = E.p[1], at[j].seg = j, at[j].prev = i;
	}
	qsort(at, n, sizeof(sa_spot), sa_cmp_spot);
	for (i = 0; i < n; i++)
	{
		double d = HUGE_VAL;
		/* those at one point brought together behind the first */
		for (j = i + 1, m = i + 1; j < n && at[j].x - at[i].x <= 2 * tol; j++)
			if (fabs(at[j].y - at[i].y) <= 2 * tol)
			{
				sa_spot t = at[j];
				for (k = j; k > m; k--)
					at[k] = at[k - 1];
				at[m++] = t;
			}
		if (m == i + 1)
			continue;
		for (j = i; j < m; j++)
			for (k = 0; k < 2; k++)
			{
				sa_seg const* g = seg + (k ? at[j].prev : at[j].seg);
				sk_sup const* a = sup + g->sup;
				d = fmin(d, 1e-3 * (g->u1 - g->u0) * (a->kind == SK_LINE ? a->sweep : a->r0 * fabs(a->sweep)));
			}
		for (j = i; j < m; j++)
		{
			/* from the way back along the part that arrives, the first way out clockwise */
			sa_elem A, B;
			double q[2], x[2], z[2], best = HUGE_VAL;
			sa_seg const* g = seg + at[j].prev;
			sa_cut(&A, sup + g->sup, g->u0, g->u1);
			sa_at(&A, 1 - d / (A.line ? A.len : A.r * fabs(A.sweep)), q, z, z);
			for (k = i; k < m; k++)
			{
				double a;
				g = seg + at[k].seg;
				sa_cut(&B, sup + g->sup, g->u0, g->u1);
				sa_at(&B, d / (B.line ? B.len : B.r * fabs(B.sweep)), x, z, z);
				a = atan2(q[1] - at[j].y, q[0] - at[j].x) - atan2(x[1] - at[k].y, x[0] - at[k].x);
				a += a <= 0 ? 2 * SK_PI : 0;
				if (a < best)
					best = a, to[j] = at[k].seg;
			}
		}
		for (j = i; j < m; j++)
			for (k = i; k < j; k++)
				if (to[j] == to[k])
					d = 0;
		for (j = i; j < m && d > 0; j++)
		{
			/* (one node for all) */
			sa_seg* g = seg + at[j].seg;
			g->node = seg[at[i].seg].node;
			if (g->u0 == 0)
				sup[g->sup].na = g->node;
			g = seg + at[j].prev;
			g->nx = to[j];
			if (g->u1 == 1)
				sup[g->sup].nb = seg[at[i].seg].node;
		}
		i = m - 1;
	}
	st = QAWS_STATUS_OK;
done:
	qaws_internal_free(at), qaws_internal_free(cut), qaws_internal_free(to);
	*out = seg, *count = n;
	return st;
}

static void sk_arc_eval(qaws_skeleton const* s, unsigned int i, double u, double* p, double* t);

/* No corner of the boundary inside a disc, at the nodes and halfway along the arcs: where one is, the boundary crosses itself, and the discs of each side do
   not know of the other. */
static qaws_status sa_verify(sa_ctx const* X, unsigned int first)
{
	qaws_skeleton const* s = X->r.s;
	unsigned int i, a, b, m, n = s->ninput;
	double tol = fmax(10 * s->tol, 1e-7 * X->ext);
	qaws_status st = QAWS_STATUS_OK;
	sa_spot* at = (sa_spot*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_spot), (size_t)n + 1));
	if (!at)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++)
		at[i].x = s->sup[i].start[0], at[i].y = s->sup[i].start[1], at[i].u = 0, at[i].seg = at[i].prev = i;
	qsort(at, n, sizeof(sa_spot), sa_cmp_spot);
	for (i = first; i < s->nnodes + s->narcs && st == QAWS_STATUS_OK; i++)
	{
		double c[3], r;
		if (i < s->nnodes)
			memcpy(c, X->at + 3 * (size_t)i, sizeof c);
		else
			sk_arc_eval(s, i - s->nnodes, 0.5, c, c + 2);
		r = c[2] - tol;
		if (!(r > 0))
			continue;
		for (a = 0, b = n; a < b;)
		{
			m = (a + b) / 2;
			if (at[m].x < c[0] - r) a = m + 1;
			else b = m;
		}
		for (; a < n && at[a].x < c[0] + r; a++)
			if ((at[a].x - c[0]) * (at[a].x - c[0]) + (at[a].y - c[1]) * (at[a].y - c[1]) < r * r)
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				break;
			}
	}
	qaws_internal_free(at);
	return st;
}

/* the medial axis of the supports, with the corners up to sigma kept (but for those of fitted curves that turn back less
   than kink); NUMERICAL_FAILURE: the discs do not add up (the skeleton to be reset by the caller) */
static qaws_status sk_medial_axis(qaws_skeleton* s, double kink, qaws_pg* pg)
{
	sa_ctx X;
	sk_sup* sup = (sk_sup*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sk_sup), (size_t)s->ninput + 1));
	unsigned int *hole = NULL, l, i, j, nseg = 0, nsup = s->ninput, nodes0 = s->nnodes, holes = 0;
	unsigned long long steps = 0;
	sa_seg* seg = NULL;
	qaws_status st;
	memset(&X, 0, sizeof X);
	X.r.s = s, X.r.record = 1, X.r.st = QAWS_STATUS_ALLOCATION_FAILURE, X.ext = s->ext, X.r.stop = 1e300, X.kink = kink;
	sk_tolerances(&X.r);
	if (sup && sk_grow((void**)&X.at, &X.capat, (size_t)nodes0 + 1, 3 * sizeof(double)))
	{
		memcpy(sup, s->sup, sizeof(sk_sup) * s->ninput);
		memset(X.at, 0, 3 * sizeof(double) * nodes0);
		for (l = 0; l < s->nloops; l++)
			for (i = s->loop_first[l]; i < s->loop_first[l + 1]; i++)
			{
				sk_sup *a = sup + i, *b = sup + (i + 1 < s->loop_first[l + 1] ? i + 1 : s->loop_first[l]);
				if (a->kind == SK_LINE)
					a->sweep = hypot(b->start[0] - a->start[0], b->start[1] - a->start[1]);
				X.at[3 * (size_t)a->na] = a->start[0], X.at[3 * (size_t)a->na + 1] = a->start[1];
			}
		X.r.st = sa_link(s, sup, &seg, &nseg);
	}
	if (X.r.st == QAWS_STATUS_OK)
	{
		/* room for a vertex behind every part, and the circles corners open on their way */
		sk_sup* more = (sk_sup*)qaws_internal_realloc(sup, qaws_internal_mul2(sizeof(sk_sup), (size_t)s->ninput + nseg + 1));
		if (more)
			sup = more;
		hole = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)nseg + 1));
		X.cape = 4 * nseg + 16;
		X.start = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), X.cape));
		X.mit = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), X.cape));
		X.e = (sa_elem*)qaws_internal_zalloc(X.cape, sizeof(sa_elem));
		if (!more || !hole || !X.start || !X.mit || !X.e)
			X.r.st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	X.r.sup = sup;
	for (l = 0; l < nseg && X.r.st == QAWS_STATUS_OK; l++)
	{
		unsigned int first = X.ne;
		sa_piece* p;
		double area = 0, o[2];
		if (seg[l].nx == SK_NONE)
			continue;                   /* (its loop done) */
		for (i = l; seg[i].nx != SK_NONE;)
		{
			sa_seg const *g = seg + i, *h = seg + g->nx;
			sa_elem *E = X.e + X.ne, B;
			double q[2], n[2], t[2], turn, z[2], y[2], flat;
			sa_cut(E, sup + g->sup, g->u0, g->u1);
			sa_cut(&B, sup + h->sup, h->u0, h->u1);
			E->sup = g->sup, E->part = g->part, X.start[X.ne] = g->node, X.mit[X.ne] = SK_NONE;
			X.ne++;
			if (i == l)
				o[0] = E->p[0], o[1] = E->p[1];
			area += 0.5 * ((E->p[0] - o[0]) * (B.p[1] - o[1]) - (B.p[0] - o[0]) * (E->p[1] - o[1]));
			if (!E->line)
				area += 0.5 * E->r * E->r * (E->sweep - sin(E->sweep));
			/* the vertex after it: reflex ones are elements */
			sa_at(E, 1, q, n, t);
			turn = atan2(t[0] * B.t[1] - t[1] * B.t[0], t[0] * B.t[0] + t[1] * B.t[1]);
			/* a joint of fitted curves that turns by d: a disc misses a side by up to about d of its radius when it is
			   smooth, and is good to 1e-16 / d^2 when it is a corner. As near a full turn back it is a cusp. */
			flat = sup[g->sup].input == 2 || sup[h->sup].input == 2 ? 1e-5 : 1e-7;
			if (fabs(turn) > SK_PI - (flat > 1e-7 ? flat : 1e-9))
			{
				/* a cusp: into the region or out of it, by which way its sides part */
				double le = E->line ? E->len : E->r * fabs(E->sweep), lb = B.line ? B.len : B.r * fabs(B.sweep), d = 1e-3 * fmin(le, lb);
				sa_at(E, 1 - d / le, y, z, z), sa_at(&B, d / lb, q, z, z);
				turn = (q[0] - B.p[0]) * (y[1] - B.p[1]) - (q[1] - B.p[1]) * (y[0] - B.p[0]) >= 0 ? SK_PI : -SK_PI;
			}
			if (turn < -flat && SK_PI - turn < s->sigma - 1e-9 && !(-turn <= kink && (sup[g->sup].input == 2 || sup[h->sup].input == 2)))
				E->next = SK_NONE - 1;      /* (a reflex vertex that stays a corner: its path below) */
			else if (turn < -flat)
			{
				sa_elem* V = X.e + X.ne;
				sk_sup* w = sup + nsup;
				memset(w, 0, sizeof *w);
				w->kind = SK_CIRCLE, w->m[0] = w->start[0] = B.p[0], w->m[1] = w->start[1] = B.p[1], w->s = -1, w->w = 1, w->na = w->nb = h->node;
				w->path = w->curve = w->span = SK_NONE, w->a0 = atan2(n[1], n[0]), w->sweep = turn;
				sa_support(V, w);
				V->sup = nsup++, X.mit[X.ne] = SK_NONE, X.start[X.ne++] = h->node;
			}
			else if (turn > flat)
				E->next = SK_NONE;          /* (a convex vertex: marked for its gate below) */
			else
				E->smooth = 1;
			j = seg[i].nx, seg[i].nx = SK_NONE, i = j;
		}
		if (area < 0)
			hole[holes++] = first;
		p = sa_cell_new(&X, X.ne - first);
		if (!p)
			break;
		for (i = first; i < X.ne; i++)
		{
			j = i > first ? i - 1 : X.ne - 1;
			p[i - first].e = i, p[i - first].a = 0, p[i - first].b = 1;
			p[i - first].gate = X.e[j].next == SK_NONE ? X.start[i] : SK_NONE;
			X.e[i].prev = j;
		}
		for (i = first; i < X.ne; i++)
		{
			j = i + 1 < X.ne ? i + 1 : first;
			if (X.e[i].next == SK_NONE - 1)
				X.mit[j] = sa_path(&X, i, j, X.e[j].p, 0, X.start[j]);
			X.e[i].next = j;
		}
	}
	X.r.sup = sup, X.r.nsup = nsup, X.r.capsup = s->ninput + nseg + 1;
	if (X.nm && X.r.st == QAWS_STATUS_OK)
		sa_paths(&X);
	sup = X.r.sup, nsup = X.r.nsup;
	sa_first(&X, 0);
	for (l = 0; l < holes && X.r.st == QAWS_STATUS_OK; l++)
	{
		/* the cell its first element is in by now */
		unsigned int k = 0;
		for (j = 0; j < X.nc; j++)
		{
			for (k = 0; k < X.cell[j].n && X.cell[j].p[k].e != hole[l]; k++)
				;
			if (k < X.cell[j].n)
				break;
		}
		if (j < X.nc)
			sa_open_hole(&X, j);
		sa_first(&X, 0);
	}
	if (X.r.st == QAWS_STATUS_OK)
		sa_first(&X, 1);
	while (X.nc && X.r.st == QAWS_STATUS_OK)
	{
		sa_cell C = X.cell[--X.nc];
		steps++;
		if (pg && QAWS_PG_STEP(pg, steps))
			X.r.st = QAWS_STATUS_CANCELLED;
		else if (C.n)
			sa_step(&X, &C);
		qaws_internal_free(C.p);
		if (steps > 100 * ((unsigned long long)X.ne + 10))
			X.r.st = QAWS_STATUS_NUMERICAL_FAILURE;
	}
	st = X.r.st;
	if (st == QAWS_STATUS_OK)
	{
		sk_sup* old = s->sup;
		unsigned int n = s->nsup;
		s->sup = sup, s->nsup = nsup;
		st = sa_faces(&X);
		if (st == QAWS_STATUS_OK)
			st = sa_verify(&X, nodes0);
		if (st == QAWS_STATUS_OK)
			qaws_internal_free(old), sup = NULL, s->discs = 1;
		else
			s->sup = old, s->nsup = n;
	}
	while (X.nc)
		qaws_internal_free(X.cell[--X.nc].p);
	qaws_internal_free(sup), qaws_internal_free(seg), qaws_internal_free(X.start), qaws_internal_free(hole), qaws_internal_free(X.e), qaws_internal_free(X.at), qaws_internal_free(X.cell), qaws_internal_free(X.rec);
	qaws_internal_free(X.mit), qaws_internal_free(X.m), qaws_internal_free(X.hit), qaws_internal_free(X.r.c), qaws_internal_free(X.r.refs), qaws_internal_free(X.r.tag), qaws_internal_free(X.r.coll);
	return st;
}

/* ------------------------------------------------------------------------ */
/*  The input                                                               */
/* ------------------------------------------------------------------------ */

/* the knot span of a B-spline holding t (0 for a Bezier) */
static unsigned int sk_span(qaws_curve const* c, double t)
{
	qaws_scalar buf[256], *k = buf;
	unsigned int n = 0, i, span = 0, deg;
	if (c->kind != QAWS_CURVE_KIND_BSPLINE && c->kind != QAWS_CURVE_KIND_NURBS)
		return 0;
	deg = c->degree;
	if (qaws_bspline_get_knots(buf, &n, c, 256) == QAWS_STATUS_BUFFER_TOO_SMALL)
	{
		k = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), n));
		if (!k) return 0;
		qaws_bspline_get_knots(k, &n, c, n);
	}
	for (i = deg + 1; i + 1 + deg < n; i++)
		if ((double)k[i] > (double)k[i - 1] && (double)k[i] <= t)
			span++;
	if (k != buf) qaws_internal_free(k);
	return span;
}

static int sk_is_line(qaws_curve const* c)
{
	return c->degree == 1 && (c->kind == QAWS_CURVE_KIND_BSPLINE || c->kind == QAWS_CURVE_KIND_BEZIER);
}

void qaws_skeleton_destroy(qaws_skeleton* s)
{
	unsigned int i;
	if (!s)
		return;
	if (s->edges)
		for (i = 0; i < s->ninput; i++)
			if (s->edges[i]) qaws_curve_destroy(s->edges[i]);
	qaws_internal_free(s->edges);
	qaws_internal_free(s->sup);
	qaws_internal_free(s->loop_first);
	qaws_internal_free(s->nodes);
	qaws_internal_free(s->arcs);
	qaws_internal_free(s->geo);
	qaws_internal_free(s->face_first);
	qaws_internal_free(s->face_nodes);
	qaws_internal_free(s);
}

/* the input curve of the output's piece between vertices i and i + 1: of the curves those vertices lie on, the one
   nearest the piece's point q (a vertex where one curve ends and the next starts names either) */
static void sk_source(qaws_skeleton_desc const* desc, qaws_clip_vertex const* v, unsigned int n, unsigned int i, double const* q,
	unsigned int* path, unsigned int* curve)
{
	double best = HUGE_VAL;
	unsigned int k, j, nc = 0, cand[24];
	*path = v[i].path_a;
	*curve = v[i].curve_a;
	/* the candidates: each vertex's curves, and their neighbours along the path (a vertex may name the curve ending there) */
	for (k = 0; k < 12; k++)
	{
		qaws_clip_vertex const* x = &v[(i + (k % 4) / 2) % n];
		unsigned int pp = k & 1 ? x->path_b : x->path_a, cc = k & 1 ? x->curve_b : x->curve_a;
		if ((k & 1 ? x->operand_b : x->operand_a) != 0 || pp >= desc->path_count || cc >= desc->paths[pp].curve_count)
			continue;
		if (k >= 4)
			cc = (cc + (k < 8 ? 1 : desc->paths[pp].curve_count - 1)) % desc->paths[pp].curve_count;
		for (j = 0; j < nc && !(cand[2 * j] == pp && cand[2 * j + 1] == cc); j++)
			;
		if (j == nc)
		{
			cand[2 * nc] = pp;
			cand[2 * nc + 1] = cc;
			nc++;
		}
	}
	for (j = 0; j < nc; j++)
	{
		qaws_curve const* c = desc->paths[cand[2 * j]].curves[cand[2 * j + 1]];
		qaws_vec2 at;
		qaws_scalar u = 0;
		qaws_eval_result_2d e;
		double d = 0;
		at.x = (qaws_scalar)q[0];
		at.y = (qaws_scalar)q[1];
		if (nc > 1)
		{
			if (qaws_curve_find_closest_parameter_2d(&u, c, at) != QAWS_STATUS_OK || qaws_curve_evaluate_2d(&e, c, u, QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK)
				continue;
			d = hypot((double)e.position.x - q[0], (double)e.position.y - q[1]);
		}
		if (d < best)
		{
			best = d;
			*path = cand[2 * j];
			*curve = cand[2 * j + 1];
		}
	}
}

/* the faces: each support's arcs walked from its edge's end back to its start */
static qaws_status sk_faces(qaws_skeleton* s)
{
	unsigned int f, i, total = 0, *cnt, *first, *list, *used, *back, *walks;
	int open = 0;
	cnt = (unsigned int*)qaws_internal_zalloc(s->nsup + 1, sizeof(unsigned int));
	first = (unsigned int*)qaws_internal_zalloc(s->nsup + 1, sizeof(unsigned int));
	list = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (2 * s->narcs + 1)));
	used = (unsigned int*)qaws_internal_zalloc(s->narcs + 1, sizeof(unsigned int));
	back = (unsigned int*)qaws_internal_zalloc(s->narcs + 1, sizeof(unsigned int));
	walks = (unsigned int*)qaws_internal_zalloc(2 * (size_t)s->narcs + 2, sizeof(unsigned int));
	s->face_first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (s->nsup + 1)));
	s->face_nodes = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (4 * s->narcs + 2 * s->nsup + 1)));
	if (!cnt || !first || !list || !used || !back || !walks || !s->face_first || !s->face_nodes)
	{
		qaws_internal_free(cnt); qaws_internal_free(first); qaws_internal_free(list); qaws_internal_free(used); qaws_internal_free(back); qaws_internal_free(walks);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < s->narcs; i++)
	{
		cnt[s->arcs[i].face_a]++;
		if (s->arcs[i].face_b != s->arcs[i].face_a) cnt[s->arcs[i].face_b]++;
	}
	for (f = 0; f < s->nsup; f++) { first[f + 1] = first[f] + cnt[f]; cnt[f] = 0; }
	for (i = 0; i < s->narcs; i++)
	{
		unsigned int a = s->arcs[i].face_a, b = s->arcs[i].face_b;
		list[first[a] + cnt[a]++] = i;
		if (b != a) list[first[b] + cnt[b]++] = i;
	}
	for (f = 0; f < s->nsup; f++)
	{
		unsigned int cur = s->sup[f].nb, guard = 0, na = s->sup[f].na;
		double din[2] = { 0, 0 }, area = 0, o[2], at[2];
		unsigned int last = SK_NONE;
		int have_dir = 0;
		o[0] = (double)s->nodes[na].position.x; o[1] = (double)s->nodes[na].position.y;
		at[0] = (double)s->nodes[cur].position.x - o[0]; at[1] = (double)s->nodes[cur].position.y - o[1];
		if (s->sup[f].input && s->sup[f].kind == SK_CIRCLE)
			area = 0.5 * s->sup[f].r0 * s->sup[f].r0 * (s->sup[f].sweep - sin(s->sup[f].sweep));
		s->face_first[f] = total;
		s->face_nodes[total++] = na;
		if (cur != na)
			s->face_nodes[total++] = cur;
		if (s->sup[f].input)
		{
			/* arriving along the edge */
			double q[2];
			q[0] = (double)s->nodes[cur].position.x; q[1] = (double)s->nodes[cur].position.y;
			sk_dir_at(&s->sup[f], q, din);
			have_dir = 1;
		}
		while ((cur != na || guard == 0) && guard++ <= 2 * (first[f + 1] - first[f]) + 1)
		{
			unsigned int j, best = SK_NONE;
			double bestd = 1e300, q[2];
			q[0] = (double)s->nodes[cur].position.x; q[1] = (double)s->nodes[cur].position.y;
			for (j = first[f]; j < first[f + 1]; j++)
			{
				qaws_skeleton_arc const* a = &s->arcs[list[j]];
				double x[2], tt, ang, dd;
				int fwd;
				if (used[list[j]] == f + 1 || (a->node_a != cur && a->node_b != cur))
					continue;
				fwd = a->node_a == cur;
				if (!have_dir)
				{
					/* a splice's face starts out along the arc of the corner
					   leaving its circle */
					if (fwd && a->face_a == f) { best = list[j]; break; }
					if (best == SK_NONE) best = list[j];
					continue;
				}
				/* the arc first clockwise from the way back keeps the face on the left */
				sk_arc_eval(s, list[j], fwd ? 1e-4 : 1 - 1e-4, x, &tt);
				ang = atan2(-din[1], -din[0]) - atan2(x[1] - q[1], x[0] - q[0]);
				while (ang <= 1e-12) ang += 2 * SK_PI;
				while (ang > 2 * SK_PI) ang -= 2 * SK_PI;
				dd = ang;
				if (dd < bestd) { bestd = dd; best = list[j]; }
			}
			if (best == SK_NONE && have_dir)
			{
				/* a dead end: back along a path into the face (a slit), first the
				   one entered by earlier, by the same turn; the arc just taken last */
				for (j = first[f]; j < first[f + 1]; j++)
				{
					qaws_skeleton_arc const* a = &s->arcs[list[j]];
					double x[2], tt, ang;
					int fwd;
					if (used[list[j]] != f + 1 || back[list[j]] == f + 1 || list[j] == last || (a->node_a != cur && a->node_b != cur))
						continue;
					fwd = a->node_a == cur;
					sk_arc_eval(s, list[j], fwd ? 1e-4 : 1 - 1e-4, x, &tt);
					ang = atan2(-din[1], -din[0]) - atan2(x[1] - q[1], x[0] - q[0]);
					while (ang <= 1e-12) ang += 2 * SK_PI;
					while (ang > 2 * SK_PI) ang -= 2 * SK_PI;
					if (ang < bestd) { bestd = ang; best = list[j]; }
				}
				if (best == SK_NONE && last != SK_NONE && back[last] != f + 1)
					best = last;
				if (best != SK_NONE)
					back[best] = f + 1;
			}
			if (best == SK_NONE)
				break;
			used[best] = f + 1;
			if (s->arcs[best].face_a == f) walks[2 * best]++;
			if (s->arcs[best].face_b == f) walks[2 * best + 1]++;
			last = best;
			{
				int fwd = s->arcs[best].node_a == cur;
				double x[2], tt, y[2], l;
				unsigned int k;
				for (k = 1; k <= 16; k++)
				{
					sk_arc_eval(s, best, (fwd ? k : 16 - k) / 16.0, x, &tt);
					x[0] -= o[0]; x[1] -= o[1];
					area += 0.5 * (at[0] * x[1] - x[0] * at[1]);
					at[0] = x[0]; at[1] = x[1];
				}
				cur = fwd ? s->arcs[best].node_b : s->arcs[best].node_a;
				sk_arc_eval(s, best, fwd ? 1 - 1e-4 : 1e-4, x, &tt);
				y[0] = (double)s->nodes[cur].position.x; y[1] = (double)s->nodes[cur].position.y;
				l = hypot(y[0] - x[0], y[1] - x[1]);
				if (l > 0) { din[0] = (y[0] - x[0]) / l; din[1] = (y[1] - x[1]) / l; have_dir = 1; }
			}
			if (cur != na)
				s->face_nodes[total++] = cur;
		}
		/* (inside out: a loop that should have closed ran on) */
		if (cur != na || area < -1e-4 * s->ext * s->ext)
			open = 1;
	}
	s->face_first[s->nsup] = total;
	/* each arc between two faces walked by both */
	for (i = 0; i < s->narcs && !open; i++)
		if (s->arcs[i].face_a != s->arcs[i].face_b && !(walks[2 * i] && walks[2 * i + 1]))
			open = 1;
	qaws_internal_free(cnt); qaws_internal_free(first); qaws_internal_free(list); qaws_internal_free(used); qaws_internal_free(back); qaws_internal_free(walks);
	/* a face whose walk never came back or is inside out, or an arc left out:
	   arcs that do not meet as a skeleton */
	return open ? QAWS_STATUS_NUMERICAL_FAILURE : QAWS_STATUS_OK;
}

/* ------------------------------------------------------------------------ */
/*  Free-form curves: G1 arc splines (biarcs)                               */
/* ------------------------------------------------------------------------ */

typedef struct sk_prim
{
	int arc;                    /* else a line from a to b */
	double a[2], b[2];
	double m[2], r, a0, sweep;
} sk_prim;

/* the arc (or line) leaving a along the unit tangent ta and ending at b */
static void sk_arc_from(double const* a, double const* ta, double const* b, sk_prim* o)
{
	double c[2], cr, cc, dt, k;
	c[0] = b[0] - a[0]; c[1] = b[1] - a[1];
	cr = ta[0] * c[1] - ta[1] * c[0];
	dt = ta[0] * c[0] + ta[1] * c[1];
	cc = c[0] * c[0] + c[1] * c[1];
	o->a[0] = a[0]; o->a[1] = a[1]; o->b[0] = b[0]; o->b[1] = b[1];
	if (!(cc > 0) || fabs(cr) <= 1e-12 * cc)
	{
		o->arc = 0;
		return;
	}
	k = 2 * cr / cc;
	o->arc = 1;
	o->m[0] = a[0] - ta[1] / k;
	o->m[1] = a[1] + ta[0] / k;
	o->r = 1 / fabs(k);
	o->a0 = atan2(a[1] - o->m[1], a[0] - o->m[0]);
	o->sweep = 2 * atan2(cr, dt);
}

/* the distance from p to a line or arc */
static double sk_prim_dist(sk_prim const* g, double const* p)
{
	if (!g->arc)
	{
		double d[2], l2, s;
		d[0] = g->b[0] - g->a[0]; d[1] = g->b[1] - g->a[1];
		l2 = d[0] * d[0] + d[1] * d[1];
		s = l2 > 0 ? ((p[0] - g->a[0]) * d[0] + (p[1] - g->a[1]) * d[1]) / l2 : 0;
		if (s < 0) s = 0;
		if (s > 1) s = 1;
		return hypot(g->a[0] + s * d[0] - p[0], g->a[1] + s * d[1] - p[1]);
	}
	{
		double ang = atan2(p[1] - g->m[1], p[0] - g->m[0]) - g->a0, two = 2 * SK_PI;
		/* the angle from the arc's start in its sweep's direction */
		if (g->sweep < 0) ang = -ang;
		while (ang < 0) ang += two;
		while (ang >= two) ang -= two;
		if (ang <= fabs(g->sweep))
			return fabs(hypot(p[0] - g->m[0], p[1] - g->m[1]) - g->r);
		return fmin(hypot(p[0] - g->a[0], p[1] - g->a[1]), hypot(p[0] - g->b[0], p[1] - g->b[1]));
	}
}

/* the point and unit tangent of the curve at t (the chord's direction where
   the derivative vanishes) */
static int sk_point_tangent(qaws_curve const* c, double t, double tother, double* p, double* tg)
{
	qaws_eval_result_2d e, f;
	double l;
	if (qaws_curve_evaluate_2d(&e, c, (qaws_scalar)t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1) != QAWS_STATUS_OK)
		return 0;
	p[0] = (double)e.position.x; p[1] = (double)e.position.y;
	tg[0] = (double)e.d1.x; tg[1] = (double)e.d1.y;
	l = hypot(tg[0], tg[1]);
	if (!(l > 1e-300))
	{
		if (qaws_curve_evaluate_2d(&f, c, (qaws_scalar)(t + 1e-6 * (tother - t)), QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK)
			return 0;
		tg[0] = (double)f.position.x - p[0]; tg[1] = (double)f.position.y - p[1];
		if (tother < t) { tg[0] = -tg[0]; tg[1] = -tg[1]; }
		l = hypot(tg[0], tg[1]);
		if (!(l > 0))
			return 0;
	}
	tg[0] /= l; tg[1] /= l;
	return 1;
}

/* the equal-tangent biarc from (p0, t0) to (p1, t1); 0 when it does not exist */
static int sk_biarc(double const* p0, double const* t0, double const* p1, double const* t1, sk_prim* o)
{
	double v[2], vt, tt, d, q1[2], q2[2], j[2], jt[2], l;
	v[0] = p1[0] - p0[0]; v[1] = p1[1] - p0[1];
	vt = v[0] * (t0[0] + t1[0]) + v[1] * (t0[1] + t1[1]);
	tt = 1 - (t0[0] * t1[0] + t0[1] * t1[1]);
	if (tt < 1e-12)
	{
		double den = 4 * (v[0] * t1[0] + v[1] * t1[1]);
		if (!(den > 0))
			return 0;
		d = (v[0] * v[0] + v[1] * v[1]) / den;
	}
	else
		d = (-vt + sqrt(vt * vt + 2 * tt * (v[0] * v[0] + v[1] * v[1]))) / (2 * tt);
	if (!(d > 0))
		return 0;
	q1[0] = p0[0] + d * t0[0]; q1[1] = p0[1] + d * t0[1];
	q2[0] = p1[0] - d * t1[0]; q2[1] = p1[1] - d * t1[1];
	j[0] = 0.5 * (q1[0] + q2[0]); j[1] = 0.5 * (q1[1] + q2[1]);
	jt[0] = q2[0] - q1[0]; jt[1] = q2[1] - q1[1];
	l = hypot(jt[0], jt[1]);
	if (!(l > 0))
	{
		jt[0] = t0[0]; jt[1] = t0[1];
	}
	else
	{
		jt[0] /= l; jt[1] /= l;
	}
	sk_arc_from(p0, t0, j, &o[0]);
	sk_arc_from(j, jt, p1, &o[1]);
	return 1;
}

typedef struct sk_prims
{
	sk_prim* g;
	unsigned int n, cap;
} sk_prims;

/* the piece [ta, tb] of c as biarcs within tol, halved until it fits */
static qaws_status sk_fit(qaws_curve const* c, double ta, double tb, double tol, unsigned int depth, sk_prims* out)
{
	double p0[2], p1[2], t0[2], t1[2], worst = 0;
	sk_prim g[2];
	unsigned int k, i;
	int ok = sk_point_tangent(c, ta, tb, p0, t0) && sk_point_tangent(c, tb, ta, p1, t1) && sk_biarc(p0, t0, p1, t1, g);
	if (ok)
	{
		for (k = 1; k < 16 && worst <= tol; k++)
		{
			qaws_eval_result_2d e;
			double q[2], d0, d1;
			if (qaws_curve_evaluate_2d(&e, c, (qaws_scalar)(ta + (tb - ta) * k / 16), QAWS_EVAL_FLAG_POSITION) != QAWS_STATUS_OK)
				return QAWS_STATUS_NUMERICAL_FAILURE;
			q[0] = (double)e.position.x; q[1] = (double)e.position.y;
			d0 = sk_prim_dist(&g[0], q);
			d1 = sk_prim_dist(&g[1], q);
			if ((d0 < d1 ? d0 : d1) > worst) worst = d0 < d1 ? d0 : d1;
		}
	}
	if ((!ok || worst > tol) && depth < 24 && tb - ta > 1e-12 * (fabs(ta) + fabs(tb) + 1))
	{
		qaws_status st = sk_fit(c, ta, 0.5 * (ta + tb), tol, depth + 1, out);
		if (st == QAWS_STATUS_OK)
			st = sk_fit(c, 0.5 * (ta + tb), tb, tol, depth + 1, out);
		return st;
	}
	if (!ok)
	{
		/* a chord where no biarc exists (a vanishing piece) */
		g[0].arc = 0;
		g[0].a[0] = p0[0]; g[0].a[1] = p0[1]; g[0].b[0] = p1[0]; g[0].b[1] = p1[1];
		g[1] = g[0];
		g[1].a[0] = p1[0]; g[1].a[1] = p1[1];
	}
	for (i = 0; i < 2; i++)
	{
		if (hypot(g[i].b[0] - g[i].a[0], g[i].b[1] - g[i].a[1]) <= 1e-12 * tol + 1e-300)
			continue;
		if (out->n && g[i].arc && out->g[out->n - 1].arc)
		{
			/* on the circle of the arc before (a biarc of a circular piece): one arc */
			sk_prim* h = &out->g[out->n - 1];
			if (hypot(h->m[0] - g[i].m[0], h->m[1] - g[i].m[1]) <= 1e-9 * (h->r + g[i].r) && fabs(h->r - g[i].r) <= 1e-9 * (h->r + g[i].r) &&
				(h->sweep > 0) == (g[i].sweep > 0))
			{
				h->b[0] = g[i].b[0]; h->b[1] = g[i].b[1];
				h->sweep += g[i].sweep;
				continue;
			}
		}
		if (!sk_grow((void**)&out->g, &out->cap, (size_t)out->n + 1, sizeof(sk_prim)))
			return QAWS_STATUS_ALLOCATION_FAILURE;
		out->g[out->n++] = g[i];
	}
	return QAWS_STATUS_OK;
}

/* a whole curve as biarcs: span by span (a span's end can be a corner) */
static qaws_status sk_fit_curve(qaws_curve const* c, double tol, sk_prims* out)
{
	qaws_range rg = qaws_curve_get_parameter_range(c);
	unsigned int k, n = c->span_count ? c->span_count : 1;
	qaws_status st = QAWS_STATUS_OK;
	for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
	{
		double a = c->span_count ? (double)c->span_boundaries[k] : (double)rg.min_value;
		double b = c->span_count ? (double)c->span_boundaries[k + 1] : (double)rg.max_value;
		if (b > a)
			st = sk_fit(c, a, b, tol, 0, out);
	}
	return st;
}

static qaws_status sk_add_support(qaws_skeleton* s, unsigned int* cap, sk_sup const* e, double const* start)
{
	if (!sk_grow((void**)&s->sup, cap, (size_t)s->nsup + 1, sizeof(sk_sup)) ||
		!sk_grow((void**)&s->nodes, &s->capnodes, (size_t)s->nnodes + 1, sizeof(qaws_skeleton_node)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	s->sup[s->nsup] = *e;
	s->sup[s->nsup].start[0] = start[0];
	s->sup[s->nsup].start[1] = start[1];
	s->nodes[s->nnodes].position.x = (qaws_scalar)start[0];
	s->nodes[s->nnodes].position.y = (qaws_scalar)start[1];
	s->nodes[s->nnodes].time = 0;
	s->sup[s->nsup].na = s->nnodes++;
	s->nsup++;
	return QAWS_STATUS_OK;
}

static qaws_status sk_edge_curve(sk_sup const* e, qaws_skeleton_node const* a, qaws_skeleton_node const* b, qaws_curve** out)
{
	if (e->kind == SK_LINE)
	{
		qaws_scalar cp[4];
		qaws_bezier_desc d;
		cp[0] = a->position.x; cp[1] = a->position.y; cp[2] = b->position.x; cp[3] = b->position.y;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.degree = 1; d.control_points = cp; d.control_point_count = 2;
		return qaws_curve_create_bezier(out, &d);
	}
	{
		qaws_arc_segment g;
		qaws_arc_desc d;
		memset(&g, 0, sizeof(g));
		g.center[0] = (qaws_scalar)e->m[0]; g.center[1] = (qaws_scalar)e->m[1];
		g.radius = (qaws_scalar)e->r0;
		g.angle_start = (qaws_scalar)e->a0;
		g.angle_end = (qaws_scalar)(e->a0 + e->sweep);
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.segments = &g; d.segment_count = 1;
		return qaws_curve_create_arc(out, &d);
	}
}

/* which side of e's whole line or circle a point is on (> 0: the region's) */
static double sk_side(sa_elem const* e, double const* p)
{
	double x = p[0] - e->p[0], y = p[1] - e->p[1];
	return x * e->n[0] + y * e->n[1] - 0.5 * e->k * (x * x + y * y);
}

/* Two edges that meet in a cusp and cross again next to it, closer than the union tells apart, leave a loop with no
   inside at its tip: the loop of supports from first on cut there. */
static void sk_trim_tips(qaws_skeleton* s, unsigned int first, double thin)
{
	unsigned int n = s->nsup - first, v, i, j, k, m = 0;
	sk_sup* sup = s->sup + first;
	if (n < 4)
		return;
	for (v = 0; v < n; v++)
	{
		sa_elem A, B;
		double q[2], z[2], ta[2], best[4] = { 0, 0, 0, 0 };
		unsigned int bi = SK_NONE, bj = 0, reach = n / 2 - 1 < 64 ? n / 2 - 1 : 64;
		sa_support(&A, sup + (v + n - 1) % n);
		sa_at(&A, 1, q, z, ta);
		sa_support(&B, sup + v);
		if (ta[0] * B.t[0] + ta[1] * B.t[1] > -0.5 || sup[v].input == 3)
			continue;
		for (i = 0; i <= reach; i++)
		{
			sk_sup const *a = sup + (v + n - 1 - i) % n, *an = sup + (v + n - i) % n;
			sa_support(&A, a);
			A.len = hypot(an->start[0] - a->start[0], an->start[1] - a->start[1]);
			for (j = 0; j <= reach; j++)
			{
				sk_sup const *b = sup + (v + j) % n, *bn = sup + (v + j + 1) % n;
				double f = 0, u = 0, w;
				if (a->input == 3 || b->input == 3)
					continue;
				sa_support(&B, b);
				B.len = hypot(bn->start[0] - b->start[0], bn->start[1] - b->start[1]);
				for (k = 0; k <= 9; k++)
				{
					/* (off the vertex the two share) */
					double x = k == 9 ? (i ? 1 : 1 - 1e-4) : k / 8.0 * (1 - 1e-3), g;
					sa_at(&A, x, q, z, z);
					g = sk_side(&B, q);
					if (k && f != 0 && (g > 0) != (f > 0))
					{
						double lo = u, hi = x, mid;
						unsigned int it;
						for (it = 0; it < 60; it++)
						{
							mid = 0.5 * (lo + hi);
							sa_at(&A, mid, q, z, z);
							if ((sk_side(&B, q) > 0) == (f > 0)) lo = mid;
							else hi = mid;
						}
						if (sa_place(&B, q[0], q[1], &w) <= 1e-8 * thin && lo > 1e-6 && w > (j ? 1e-6 : 1e-4) && w < 1 - 1e-6 && i + j >= bi + bj + (bi == SK_NONE))
							bi = i, bj = j, best[0] = lo, best[1] = w, best[2] = q[0], best[3] = q[1];
					}
					f = g, u = x;
				}
			}
		}
		if (bi == SK_NONE)
			continue;
		{
			/* the loop from the crossing round the tip: its area against its length */
			double area = 0, length = 0, c[2], e[2];
			c[0] = best[2], c[1] = best[3];
			for (k = 0; k <= bi + bj + 1; k++)
			{
				sk_sup const *a = sup + (v + n - 1 - bi + k) % n, *an = sup + (v + n - bi + k) % n;
				double x0 = k ? a->start[0] : c[0], y0 = k ? a->start[1] : c[1];
				e[0] = k <= bi + bj ? an->start[0] : c[0], e[1] = k <= bi + bj ? an->start[1] : c[1];
				area += 0.5 * ((x0 - c[0]) * (e[1] - c[1]) - (e[0] - c[0]) * (y0 - c[1]));
				length += hypot(e[0] - x0, e[1] - y0);
			}
			if (fabs(area) > thin * length)
				continue;
		}
		{
			sk_sup *a = sup + (v + n - 1 - bi) % n, *b = sup + (v + bj) % n;
			a->sweep *= best[0];
			b->a0 += b->sweep * best[1], b->sweep *= 1 - best[1];
			b->start[0] = best[2], b->start[1] = best[3];
			s->nodes[b->na].position.x = (qaws_scalar)best[2], s->nodes[b->na].position.y = (qaws_scalar)best[3];
			for (k = 1; k < bi + bj + 1; k++)
				sup[(v + n - 1 - bi + k) % n].input = 3;      /* (gone, for now) */
		}
	}
	for (i = 0; i < n; i++)
		if (sup[i].input != 3)
			sup[m++] = sup[i];
	s->nsup = first + m;
}

/* finer: how many times the free-form curves were fitted anew already */
static qaws_status sk_create(qaws_skeleton** out, qaws_skeleton_desc const* desc, unsigned int finer)
{
	qaws_skeleton* s;
	qaws_clip_result* region = NULL;
	qaws_status st;
	unsigned int np, pi, capsup = 0;
	double lo[2] = { 1e300, 1e300 }, hi[2] = { -1e300, -1e300 }, fit_tol;
	int fitted = 0, discs;
	sk_run r;
	static char const* const names[3] = { "region", "events", "faces" };
	qaws_pg pg;
	if (!desc || !out || (desc->path_count && !desc->paths))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (desc->splice_angle != 0 && !((double)desc->splice_angle >= SK_PI - 1e-6 && (double)desc->splice_angle <= 2 * SK_PI + 1e-6))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	qaws_pg_init(&pg, &desc->progress, names, 3);
	/* shortcut: the region (the union, the free-form fits) polls only at its start, poll inside if large inputs cancel late */
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	st = qaws_clip_boolean(&region, desc->paths, NULL, desc->path_count, 0, QAWS_CLIP_UNION, desc->fill_rule);
	if (st != QAWS_STATUS_OK)
		return st;
	s = (qaws_skeleton*)qaws_internal_zalloc(1, sizeof(qaws_skeleton));
	if (!s)
	{
		qaws_clip_result_destroy(region);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	s->speed = 1;
	s->sigma = desc->splice_angle != 0 ? (double)desc->splice_angle : 2 * SK_PI;
	if (fabs(s->sigma - SK_PI) < 1e-6)
		s->sigma = SK_PI;       /* (a float pi is over it) */
	if (s->sigma > 2 * SK_PI - 1e-6)
		s->sigma = 2 * SK_PI;   /* (as a float 2 pi is: no cusp would reach it) */
	np = qaws_clip_result_get_path_count(region);
	{
		/* the free-form curves' fit tolerance, of the region's extent */
		double ext0 = 0;
		for (pi = 0; pi < np; pi++)
		{
			qaws_path_2d path;
			qaws_vec2 a, b;
			qaws_clip_result_get_path(&path, region, pi);
			if (qaws_path_compute_bounds_2d(&a, &b, &path) == QAWS_STATUS_OK && hypot((double)b.x - a.x, (double)b.y - a.y) > ext0)
				ext0 = hypot((double)b.x - a.x, (double)b.y - a.y);
		}
		fit_tol = desc->curve_tolerance > 0 ? (double)desc->curve_tolerance : 1e-4 * (ext0 > 0 ? ext0 : 1);
	}
	s->loop_first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (np + 1)));
	if (!s->loop_first)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	/* the supports, loop by loop; a node at every input corner */
	for (pi = 0; pi < np && st == QAWS_STATUS_OK; pi++)
	{
		qaws_path_2d path;
		qaws_clip_vertex const* vx = NULL;
		unsigned int nv = 0, ci, first = s->nsup, first_node = s->nnodes, k, nseg = 0, segi = 0;
		int byseg;
		qaws_clip_result_get_path(&path, region, pi);
		qaws_clip_result_get_vertices(&vx, &nv, region, 0, pi);
		s->loop_first[s->nloops] = first;
		/* the vertices one per curve, or one per segment when lines were joined into polylines */
		for (ci = 0; ci < path.curve_count; ci++)
		{
			qaws_scalar dummy[2];
			unsigned int n = 0;
			if (sk_is_line(path.curves[ci]))
			{
				qaws_curve_get_control_points(dummy, &n, path.curves[ci], 0);
				nseg += n > 0 ? n - 1 : 0;
			}
			else
				nseg++;
		}
		byseg = vx && nv == nseg && nv != path.curve_count;
		for (ci = 0; ci < path.curve_count && st == QAWS_STATUS_OK; ci++)
		{
			qaws_curve const* c = path.curves[ci];
			unsigned int sp = 0, sc = 0;
			if ((vx && nv == path.curve_count) || (byseg && !sk_is_line(c)))
			{
				qaws_range rg = qaws_curve_get_parameter_range(c);
				qaws_eval_result_2d em;
				double mq[2] = { 0, 0 };
				if (qaws_curve_evaluate_2d(&em, c, (qaws_scalar)(0.5 * ((double)rg.min_value + rg.max_value)), QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
				{
					mq[0] = (double)em.position.x;
					mq[1] = (double)em.position.y;
				}
				sk_source(desc, vx, nv, byseg ? segi++ : ci, mq, &sp, &sc);
			}
			if (sk_is_line(c))
			{
				qaws_scalar buf[2 * 64], *cp = buf;
				unsigned int n = 0, j;
				if (qaws_curve_get_control_points(buf, &n, c, 64) == QAWS_STATUS_BUFFER_TOO_SMALL)
				{
					cp = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 2, n));
					if (!cp) { st = QAWS_STATUS_ALLOCATION_FAILURE; break; }
					qaws_curve_get_control_points(cp, &n, c, n);
				}
				for (j = 0; j + 1 < n && st == QAWS_STATUS_OK; j++)
				{
					double a[2], b[2], len;
					sk_sup e;
					a[0] = (double)cp[2 * j]; a[1] = (double)cp[2 * j + 1];
					b[0] = (double)cp[2 * j + 2]; b[1] = (double)cp[2 * j + 3];
					len = hypot(b[0] - a[0], b[1] - a[1]);
					if (!(len > 0))
						continue;
					memset(&e, 0, sizeof(e));
					e.kind = SK_LINE;
					e.n[0] = -(b[1] - a[1]) / len;
					e.n[1] = (b[0] - a[0]) / len;
					e.d = e.n[0] * a[0] + e.n[1] * a[1];
					e.w = 1;
					e.input = 1;
					if (byseg)
					{
						double mq[2];
						mq[0] = 0.5 * (a[0] + b[0]);
						mq[1] = 0.5 * (a[1] + b[1]);
						sk_source(desc, vx, nv, segi + j, mq, &sp, &sc);
					}
					e.path = sp; e.curve = sc; e.span = 0;
					if (sp < desc->path_count && sc < desc->paths[sp].curve_count)
					{
						qaws_curve const* src = desc->paths[sp].curves[sc];
						qaws_vec2 mid;
						qaws_scalar t = 0;
						mid.x = (qaws_scalar)(0.5 * (a[0] + b[0]));
						mid.y = (qaws_scalar)(0.5 * (a[1] + b[1]));
						if (qaws_curve_find_closest_parameter_2d(&t, src, mid) == QAWS_STATUS_OK)
							e.span = sk_span(src, (double)t);
					}
					if (desc->weight_fn)
					{
						e.w = (double)desc->weight_fn(desc->weight_user, e.path, e.curve, e.span);
						if (!(e.w > 0))
							st = QAWS_STATUS_INVALID_ARGUMENT;
					}
					if (st == QAWS_STATUS_OK)
						st = sk_add_support(s, &capsup, &e, a);
					if (a[0] < lo[0]) lo[0] = a[0];
					if (a[1] < lo[1]) lo[1] = a[1];
					if (a[0] > hi[0]) hi[0] = a[0];
					if (a[1] > hi[1]) hi[1] = a[1];
				}
				segi += n > 0 ? n - 1 : 0;
				if (cp != buf) qaws_internal_free(cp);
			}
			else if (c->kind == QAWS_CURVE_KIND_ARC && c->dimension == QAWS_DIMENSION_2D)
			{
				qaws_arc_impl const* impl = (qaws_arc_impl const*)c->impl;
				unsigned int j;
				for (j = 0; j < impl->segment_count && st == QAWS_STATUS_OK; j++)
				{
					qaws_arc_segment const* g = &impl->segments[j];
					double sw = (double)g->angle_end - (double)g->angle_start, a[2];
					sk_sup e;
					if (!(fabs(sw) > 0) || !((double)g->radius > 0))
						continue;
					memset(&e, 0, sizeof(e));
					e.kind = SK_CIRCLE;
					e.m[0] = (double)g->center[0]; e.m[1] = (double)g->center[1];
					e.r0 = (double)g->radius;
					e.s = sw > 0 ? 1 : -1;
					e.w = 1;
					e.a0 = (double)g->angle_start;
					e.sweep = sw;
					e.input = 1;
					e.path = sp; e.curve = sc; e.span = j;
					if (desc->weight_fn)
					{
						e.w = (double)desc->weight_fn(desc->weight_user, e.path, e.curve, e.span);
						if (!(e.w > 0))
							st = QAWS_STATUS_INVALID_ARGUMENT;
					}
					a[0] = e.m[0] + e.r0 * cos(e.a0);
					a[1] = e.m[1] + e.r0 * sin(e.a0);
					if (st == QAWS_STATUS_OK)
						st = sk_add_support(s, &capsup, &e, a);
					{
						/* the extent from points on the arc (a flat arc's circle is huge) */
						unsigned int q;
						for (q = 0; q <= 8; q++)
						{
							double ang = e.a0 + e.sweep * q / 8, x = e.m[0] + e.r0 * cos(ang), y = e.m[1] + e.r0 * sin(ang);
							if (x < lo[0]) lo[0] = x;
							if (y < lo[1]) lo[1] = y;
							if (x > hi[0]) hi[0] = x;
							if (y > hi[1]) hi[1] = y;
						}
					}
				}
			}
			else
			{
				/* any other curve: G1 arc splines within the curve tolerance */
				sk_prims pr;
				unsigned int j;
				memset(&pr, 0, sizeof(pr));
				fitted = 1;
				st = sk_fit_curve(c, fit_tol, &pr);
				for (j = 0; j < pr.n && st == QAWS_STATUS_OK; j++)
				{
					sk_prim const* g = &pr.g[j];
					sk_sup e;
					memset(&e, 0, sizeof(e));
					if (!g->arc)
					{
						double len = hypot(g->b[0] - g->a[0], g->b[1] - g->a[1]);
						e.kind = SK_LINE;
						e.n[0] = -(g->b[1] - g->a[1]) / len;
						e.n[1] = (g->b[0] - g->a[0]) / len;
						e.d = e.n[0] * g->a[0] + e.n[1] * g->a[1];
					}
					else
					{
						e.kind = SK_CIRCLE;
						e.m[0] = g->m[0]; e.m[1] = g->m[1];
						e.r0 = g->r;
						e.s = g->sweep > 0 ? 1 : -1;
						e.a0 = g->a0;
						e.sweep = g->sweep;
					}
					e.w = 1;
					e.input = 2;           /* fitted: exact doubles */
					e.path = sp; e.curve = sc; e.span = j;
					if (desc->weight_fn)
					{
						/* (weighed by the source's span at the piece's start) */
						qaws_curve const* src = sp < desc->path_count && sc < desc->paths[sp].curve_count ? desc->paths[sp].curves[sc] : c;
						qaws_vec2 at;
						qaws_scalar u = 0;
						at.x = (qaws_scalar)g->a[0];
						at.y = (qaws_scalar)g->a[1];
						e.w = (double)desc->weight_fn(desc->weight_user, e.path, e.curve,
							qaws_curve_find_closest_parameter_2d(&u, src, at) == QAWS_STATUS_OK ? sk_span(src, (double)u) : 0);
						if (!(e.w > 0))
						{
							st = QAWS_STATUS_INVALID_ARGUMENT;
							break;
						}
					}
					st = sk_add_support(s, &capsup, &e, g->a);
					if (g->a[0] < lo[0]) lo[0] = g->a[0];
					if (g->a[1] < lo[1]) lo[1] = g->a[1];
					if (g->a[0] > hi[0]) hi[0] = g->a[0];
					if (g->a[1] > hi[1]) hi[1] = g->a[1];
				}
				qaws_internal_free(pr.g);
			}
		}
		/* a full circle is one support; a polygon needs three */
		for (k = first; k < s->nsup && s->sup[k].kind != SK_CIRCLE; k++) {}
		if (st == QAWS_STATUS_OK && s->nsup - first < 3 && k == s->nsup)
		{
			s->nsup = first;
			s->nnodes = first_node;
		}
#if QAWS_SCALAR_IS_FLOAT
		if (st == QAWS_STATUS_OK && s->nsup - first > 1)
		{
			/* float vertices miss float arcs by their rounding: each edge
			   through its own start and the next one's, exactly in double (a
			   line through both, an arc's centre moved onto their bisector) */
			for (k = first; k < s->nsup; k++)
			{
				sk_sup* e = &s->sup[k];
				double const* a = e->start;
				double const* b = s->sup[k + 1 < s->nsup ? k + 1 : first].start;
				double ux = b[0] - a[0], uy = b[1] - a[1], l = hypot(ux, uy);
				if (!(l > 0) || e->input != 1)
					continue;
				if (e->kind == SK_LINE)
				{
					e->n[0] = -uy / l;
					e->n[1] = ux / l;
					e->d = e->n[0] * a[0] + e->n[1] * a[1];
				}
				else
				{
					double mx = 0.5 * (a[0] + b[0]), my = 0.5 * (a[1] + b[1]), px = -uy / l, py = ux / l, h, sw;
					h = (e->m[0] - mx) * px + (e->m[1] - my) * py;
					e->m[0] = mx + h * px;
					e->m[1] = my + h * py;
					e->r0 = hypot(a[0] - e->m[0], a[1] - e->m[1]);
					e->a0 = atan2(a[1] - e->m[1], a[0] - e->m[0]);
					sw = atan2(b[1] - e->m[1], b[0] - e->m[0]) - e->a0;
					while (sw - e->sweep > SK_PI) sw -= 2 * SK_PI;
					while (e->sweep - sw > SK_PI) sw += 2 * SK_PI;
					e->sweep = sw;
				}
			}
		}
#endif
		if (st == QAWS_STATUS_OK && fitted)
			sk_trim_tips(s, first, fit_tol);
		if (st == QAWS_STATUS_OK && s->nsup > first)
		{
			for (k = first; k < s->nsup; k++)
				s->sup[k].nb = s->sup[k + 1 < s->nsup ? k + 1 : first].na;
			s->nloops++;
		}
	}
	qaws_clip_result_destroy(region);
	s->ninput = s->nsup;
	if (st == QAWS_STATUS_OK)
	{
		double ext = hypot(hi[0] - lo[0], hi[1] - lo[1]);
		s->loop_first[s->nloops] = s->nsup;
		/* fitted arcs are exact doubles: events among them resolve to the
		   double default even where float vertices need the float one */
		s->tol = desc->tolerance > 0 ? (double)desc->tolerance : (fitted ? 1e-9 : SK_TOL_REL) * (ext > 0 ? ext : 1);
		s->ext = ext > 0 ? ext : 1;
		/* the input's edges as curves, for the faces */
		s->edges = (qaws_curve**)qaws_internal_zalloc(s->ninput + 1, sizeof(qaws_curve*));
		if (!s->edges)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (pi = 0; pi < s->ninput && st == QAWS_STATUS_OK; pi++)
			st = sk_edge_curve(&s->sup[pi], &s->nodes[s->sup[pi].na], &s->nodes[s->sup[pi].nb], &s->edges[pi]);
	}
	if (st == QAWS_STATUS_OK)
	{
		/* a loop that never closed is a near-coincidence the tolerance cut
		   the wrong way: the default tolerance is tried coarser and finer */
#if QAWS_SCALAR_IS_FLOAT
		/* the input made exact in double: finer tolerances hold too, down to
		   the double default */
		static double const scales[4] = { 1, 8, 1e-3, 1.25e-4 };
#else
		static double const scales[4] = { 1, 0.125, 8, 1.0 / 64 };
#endif
		unsigned int attempt, nodes0 = s->nnodes, attempts = desc->tolerance > 0 ? 1 : (unsigned int)(sizeof(scales) / sizeof(scales[0]));
		double tol0 = s->tol;
		sk_sup* inputs = (sk_sup*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sk_sup), (s->ninput + 1)));
		if (!inputs)
			attempts = 0, st = QAWS_STATUS_ALLOCATION_FAILURE;
		else
			memcpy(inputs, s->sup, sizeof(sk_sup) * s->ninput);
		discs = 1;
		for (pi = 1; pi < s->ninput; pi++)
			discs = discs && s->sup[pi].w == s->sup[0].w;
		if (discs && s->ninput)
		{
			s->speed = s->sup[0].w;
			for (pi = 0; pi < s->ninput; pi++)
				s->sup[pi].w = 1;
			if (inputs)
				memcpy(inputs, s->sup, sizeof(sk_sup) * s->ninput);
		}
		if (discs && attempts && (fitted || s->sigma <= SK_PI + 1e-9))
		{
			qaws_skeleton* again = NULL;
			if (qaws_pg_iteration(&pg, 0, attempts) || qaws_pg_stage(&pg, 1, 0))
				st = QAWS_STATUS_CANCELLED;
			else
				st = sk_medial_axis(s, s->sigma <= SK_PI + 1e-9 ? 0 : sqrt(16 * fit_tol / s->ext), &pg);
			if (st == QAWS_STATUS_NUMERICAL_FAILURE && fitted && finer < 3)
			{
				/* a part thinner than the fit's tolerance: its sides, fitted each on its own, may cross */
				qaws_skeleton_desc d = *desc;
				d.curve_tolerance = (qaws_scalar)(fit_tol / 8);
				st = sk_create(&again, &d, finer + 1);
			}
			if (again)
			{
				qaws_internal_free(inputs);
				qaws_skeleton_destroy(s);
				*out = again;
				return QAWS_STATUS_OK;
			}
			if (st != QAWS_STATUS_NUMERICAL_FAILURE || finer)
				attempts = 0;
			else
				qaws_internal_free(s->face_first), s->face_first = NULL, qaws_internal_free(s->face_nodes), s->face_nodes = NULL;
		}
		for (attempt = 0; attempt < attempts; attempt++)
		{
			if (attempt)
			{
				/* back to the input */
				sk_sup* fresh = (sk_sup*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sk_sup), (s->ninput + 1)));
				if (!fresh)
				{
					st = QAWS_STATUS_ALLOCATION_FAILURE;
					break;
				}
				memcpy(fresh, inputs, sizeof(sk_sup) * s->ninput);
				qaws_internal_free(s->sup);
				s->sup = fresh;
				s->nsup = s->ninput;
				qaws_internal_free(s->face_first); s->face_first = NULL;
				qaws_internal_free(s->face_nodes); s->face_nodes = NULL;
			}
			s->tol = tol0 * scales[attempt];
			s->nnodes = nodes0;
			s->narcs = 0;
			s->tmax = 0;
			if (qaws_pg_iteration(&pg, attempt, attempts) || qaws_pg_stage(&pg, 1, 0))
			{
				st = QAWS_STATUS_CANCELLED;
				break;
			}
			st = sk_simulate(s, 1, 1e300, &r, &pg);
			if (st == QAWS_STATUS_OK)
			{
				unsigned int i;
				for (i = 0; i < r.nc; i++)
					if (r.c[i].alive)
					{
						st = QAWS_STATUS_NUMERICAL_FAILURE;   /* a loop that never closed */
						break;
					}
			}
			if (st == QAWS_STATUS_OK)
			{
				/* keep the splice circles */
				qaws_internal_free(s->sup);
				s->sup = r.sup;
				s->nsup = r.nsup;
				r.sup = NULL;
			}
			sk_run_free(&r);
			/* shortcut: the faces' walk polls only at its start, poll inside if large skeletons cancel late */
			if (st == QAWS_STATUS_OK && qaws_pg_stage(&pg, 2, 0))
				st = QAWS_STATUS_CANCELLED;
			if (st == QAWS_STATUS_OK)
				st = sk_faces(s);
			if (st != QAWS_STATUS_NUMERICAL_FAILURE)
				break;
		}
		if (st == QAWS_STATUS_NUMERICAL_FAILURE && discs && !fitted && s->sigma > SK_PI + 1e-9)
		{
			/* lines and arcs whose events do not come out in order: by discs, past the few reflex corners' own */
			memcpy(s->sup, inputs, sizeof(sk_sup) * s->ninput);
			s->nsup = s->ninput, s->tol = tol0, s->nnodes = nodes0, s->narcs = 0, s->tmax = 0;
			qaws_internal_free(s->face_first), s->face_first = NULL, qaws_internal_free(s->face_nodes), s->face_nodes = NULL;
			st = qaws_pg_stage(&pg, 1, 0) ? QAWS_STATUS_CANCELLED : sk_medial_axis(s, 0, &pg);
		}
		qaws_internal_free(inputs);
	}
	if (st != QAWS_STATUS_OK)
	{
		qaws_skeleton_destroy(s);
		return st;
	}
	qaws_pg_end(&pg);
	*out = s;
	return QAWS_STATUS_OK;
}

qaws_status qaws_skeleton_create(qaws_skeleton** out, qaws_skeleton_desc const* desc)
{
	return sk_create(out, desc, 0);
}

unsigned int qaws_skeleton_get_node_count(qaws_skeleton const* s) { return s ? s->nnodes : 0; }
unsigned int qaws_skeleton_get_arc_count(qaws_skeleton const* s) { return s ? s->narcs : 0; }
unsigned int qaws_skeleton_get_face_count(qaws_skeleton const* s) { return s ? s->nsup : 0; }
qaws_scalar qaws_skeleton_get_max_time(qaws_skeleton const* s) { return s ? (qaws_scalar)(s->tmax / s->speed) : 0; }

qaws_status qaws_skeleton_get_node(qaws_skeleton_node* out, qaws_skeleton const* s, unsigned int i)
{
	if (!s || !out || i >= s->nnodes)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = s->nodes[i];
	out->time = (qaws_scalar)((double)out->time / s->speed);
	return QAWS_STATUS_OK;
}

qaws_status qaws_skeleton_get_arc(qaws_skeleton_arc* out, qaws_skeleton const* s, unsigned int i)
{
	if (!s || !out || i >= s->narcs)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = s->arcs[i];
	return QAWS_STATUS_OK;
}

qaws_status qaws_skeleton_get_face(qaws_skeleton_face* out, qaws_skeleton const* s, unsigned int i)
{
	if (!s || !out || i >= s->nsup)
		return QAWS_STATUS_INVALID_ARGUMENT;
	out->nodes = s->face_nodes + s->face_first[i];
	out->node_count = s->face_first[i + 1] - s->face_first[i];
	out->path = s->sup[i].path;
	out->curve = s->sup[i].curve;
	out->span = s->sup[i].span;
	out->weight = (qaws_scalar)(s->sup[i].w * s->speed);
	out->edge = i < s->ninput ? s->edges[i] : NULL;
	out->circle = s->sup[i].kind == SK_CIRCLE;
	out->center.x = (qaws_scalar)s->sup[i].m[0];
	out->center.y = (qaws_scalar)s->sup[i].m[1];
	out->radius = (qaws_scalar)s->sup[i].r0;
	out->side = s->sup[i].s;
	out->normal.x = (qaws_scalar)s->sup[i].n[0];
	out->normal.y = (qaws_scalar)s->sup[i].n[1];
	out->offset = (qaws_scalar)s->sup[i].d;
	return QAWS_STATUS_OK;
}

/* the point of arc i at u in [0, 1], and its time */
static void sk_arc_eval(qaws_skeleton const* s, unsigned int i, double u, double* p, double* t)
{
	sk_geo const* g = &s->geo[i];
	qaws_skeleton_node const* a = &s->nodes[s->arcs[i].node_a];
	qaws_skeleton_node const* b = &s->nodes[s->arcs[i].node_b];
	if (g->kind == SK_GEO_CIRCLE)
	{
		double ang = g->a0 + g->sweep * u;
		p[0] = g->m[0] + g->rho * cos(ang);
		p[1] = g->m[1] + g->rho * sin(ang);
		*t = (double)a->time;
		return;
	}
	if (g->kind == SK_GEO_FEET)
	{
		sa_elem e[2];
		double n[2], d[2], q[2], c[2], v, r;
		unsigned int k;
		for (k = 0; k < 2; k++)
			sa_support(e + k, s->sup + (k ? g->out : g->in));
		sa_at(e, g->t0 + (g->t1 - g->t0) * u, q, n, d);
		r = u == 0 || u == 1 ? 0 : sa_touch(e + 1, q, n, c, &v);
		if (r > 0)
		{
			p[0] = c[0], p[1] = c[1], *t = r;
			return;
		}
	}
	if (g->kind == SK_GEO_CONIC)
	{
		double pts[4];
		*t = g->t0 + (g->t1 - g->t0) * u;
		sk_cross(&s->sup[g->in], &s->sup[g->out], *t, s->tol, pts);
		p[0] = pts[2 * g->branch];
		p[1] = pts[2 * g->branch + 1];
		if (u == 0) { p[0] = (double)a->position.x; p[1] = (double)a->position.y; }
		if (u == 1) { p[0] = (double)b->position.x; p[1] = (double)b->position.y; }
		return;
	}
	p[0] = (double)a->position.x + ((double)b->position.x - a->position.x) * u;
	p[1] = (double)a->position.y + ((double)b->position.y - a->position.y) * u;
	*t = (double)a->time + ((double)b->time - a->time) * u;
}

qaws_status qaws_skeleton_evaluate_arc(qaws_vec2* point, qaws_scalar* time, qaws_skeleton const* s, unsigned int i, qaws_scalar u)
{
	double p[2], t;
	if (!s || i >= s->narcs || !point)
		return QAWS_STATUS_INVALID_ARGUMENT;
	sk_arc_eval(s, i, (double)u, p, &t);
	point->x = (qaws_scalar)p[0];
	point->y = (qaws_scalar)p[1];
	if (time) *time = (qaws_scalar)(t / s->speed);
	return QAWS_STATUS_OK;
}

/* a conic piece of arc i over [u0, u1] as a rational quadratic: the end
   tangents meet at the middle control point, whose weight puts the curve
   through the conic's point on the line from the chord's middle */
static int sk_conic_piece(qaws_skeleton const* s, unsigned int i, double u0, double u1, double* cp, double* w)
{
	sk_geo const* g = &s->geo[i];
	double p0[2], p2[2], t0, t2, d0[2], d2[2], det, a, q[2], lo = u0, hi = u1, f0, m[2];
	unsigned int it;
	sk_arc_eval(s, i, u0, p0, &t0);
	sk_arc_eval(s, i, u1, p2, &t2);
	{
		/* tangents from close points on either side */
		double h = 1e-7 * (u1 - u0) + 1e-12, x[2], tt;
		sk_arc_eval(s, i, u0 + h, x, &tt);
		d0[0] = x[0] - p0[0]; d0[1] = x[1] - p0[1];
		sk_arc_eval(s, i, u1 - h, x, &tt);
		d2[0] = p2[0] - x[0]; d2[1] = p2[1] - x[1];
	}
	(void)g;
	det = d0[0] * d2[1] - d0[1] * d2[0];
	if (!(fabs(det) > 1e-14 * hypot(d0[0], d0[1]) * hypot(d2[0], d2[1])))
		return 0;
	a = ((p2[0] - p0[0]) * d2[1] - (p2[1] - p0[1]) * d2[0]) / det;
	if (!(a > 0))
		return 0;
	cp[0] = p0[0]; cp[1] = p0[1];
	cp[2] = p0[0] + a * d0[0]; cp[3] = p0[1] + a * d0[1];
	cp[4] = p2[0]; cp[5] = p2[1];
	m[0] = 0.5 * (p0[0] + p2[0]); m[1] = 0.5 * (p0[1] + p2[1]);
	/* the shoulder: the conic's point on the segment m -> P1 */
	{
		double x[2], tt;
		sk_arc_eval(s, i, lo, x, &tt);
		f0 = (cp[2] - m[0]) * (x[1] - m[1]) - (cp[3] - m[1]) * (x[0] - m[0]);
		for (it = 0; it < 100; it++)
		{
			double mid = 0.5 * (lo + hi), fm;
			sk_arc_eval(s, i, mid, x, &tt);
			fm = (cp[2] - m[0]) * (x[1] - m[1]) - (cp[3] - m[1]) * (x[0] - m[0]);
			if ((fm > 0) == (f0 > 0)) { lo = mid; f0 = fm; } else hi = mid;
		}
		sk_arc_eval(s, i, 0.5 * (lo + hi), q, &tt);
	}
	{
		double ex = q[0] - m[0], ey = q[1] - m[1], fx = cp[2] - q[0], fy = cp[3] - q[1], nn = fx * fx + fy * fy;
		if (!(nn > 0))
			return 0;
		*w = (ex * fx + ey * fy) / nn;
	}
	return *w > 0;
}

qaws_status qaws_skeleton_get_arc_curve(qaws_curve** out, qaws_skeleton const* s, unsigned int i)
{
	sk_geo const* g;
	if (!s || i >= s->narcs || !out)
		return QAWS_STATUS_INVALID_ARGUMENT;
	g = &s->geo[i];
	if (g->kind == SK_GEO_CIRCLE)
	{
		qaws_arc_segment a;
		qaws_arc_desc d;
		memset(&a, 0, sizeof(a));
		a.center[0] = (qaws_scalar)g->m[0]; a.center[1] = (qaws_scalar)g->m[1];
		a.radius = (qaws_scalar)g->rho;
		a.angle_start = (qaws_scalar)g->a0;
		a.angle_end = (qaws_scalar)(g->a0 + g->sweep);
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.segments = &a; d.segment_count = 1;
		return qaws_curve_create_arc(out, &d);
	}
	if (g->kind == SK_GEO_CONIC || g->kind == SK_GEO_FEET)
	{
		/* rational quadratic pieces, halved until each is one */
		double cps[3 * 2 * 16], ws[16], u[17];
		unsigned int n = 1, k;
		for (;;)
		{
			int ok = 1;
			for (k = 0; k <= n; k++) u[k] = (double)k / n;
			for (k = 0; k < n && ok; k++)
				ok = sk_conic_piece(s, i, u[k], u[k + 1], cps + 6 * k, &ws[k]);
			if (ok)
				break;
			if (n == 16)
			{
				n = 0;
				break;
			}
			n *= 2;
		}
		if (n)
		{
			qaws_scalar cp[2 * 33], kw[33], kn[36];
			qaws_nurbs_desc d;
			unsigned int j = 0;
			for (k = 0; k < n; k++)
			{
				if (k == 0) { cp[2 * j] = (qaws_scalar)cps[0]; cp[2 * j + 1] = (qaws_scalar)cps[1]; kw[j++] = 1; }
				cp[2 * j] = (qaws_scalar)cps[6 * k + 2]; cp[2 * j + 1] = (qaws_scalar)cps[6 * k + 3]; kw[j++] = (qaws_scalar)ws[k];
				cp[2 * j] = (qaws_scalar)cps[6 * k + 4]; cp[2 * j + 1] = (qaws_scalar)cps[6 * k + 5]; kw[j++] = 1;
			}
			/* clamped knots, each joint doubled */
			kn[0] = kn[1] = kn[2] = 0;
			for (k = 1; k < n; k++) { kn[1 + 2 * k] = kn[2 + 2 * k] = (qaws_scalar)((double)k / n); }
			kn[2 * n + 1] = kn[2 * n + 2] = kn[2 * n + 3] = 1;
			memset(&d, 0, sizeof(d));
			d.dimension = QAWS_DIMENSION_2D; d.degree = 2;
			d.control_points = cp; d.control_point_count = j;
			d.knots = kn; d.knot_count = j + 3;
			d.weights = kw; d.weight_count = j;
			return qaws_curve_create_nurbs(out, &d);
		}
	}
	{
		qaws_scalar cp[4];
		qaws_bezier_desc d;
		qaws_skeleton_node const* a = &s->nodes[s->arcs[i].node_a];
		qaws_skeleton_node const* b = &s->nodes[s->arcs[i].node_b];
		cp[0] = a->position.x; cp[1] = a->position.y; cp[2] = b->position.x; cp[3] = b->position.y;
		memset(&d, 0, sizeof(d));
		d.dimension = QAWS_DIMENSION_2D; d.degree = 1; d.control_points = cp; d.control_point_count = 2;
		return qaws_curve_create_bezier(out, &d);
	}
}

/* ------------------------------------------------------------------------ */
/*  Offsets                                                                 */
/* ------------------------------------------------------------------------ */

/* where an arc passes the offset's time, on one of its faces */
typedef struct sa_pass
{
	unsigned int f, arc;
	double w, p[2];             /* the place along the face's support; the point */
} sa_pass;

static int sa_cmp_pass(void const* p, void const* q)
{
	sa_pass const *a = (sa_pass const*)p, *b = (sa_pass const*)q;
	if (a->f != b->f)
		return a->f < b->f ? -1 : 1;
	return (a->w > b->w) - (a->w < b->w);
}

/* The points at distance T, off a medial axis: every arc that passes T is a corner between its two faces, and the
   corners along a face, two by two, bound its pieces. The curves loop by loop from lp[] (room for one per arc each). */
static qaws_status sa_offset(qaws_skeleton const* s, double T, qaws_curve*** out, unsigned int* ncur, unsigned int** out_lp, unsigned int* nloops)
{
	unsigned int n = 0, i, j, k;
	sa_pass* at = (sa_pass*)qaws_internal_malloc(qaws_internal_mul2(sizeof(sa_pass), 2 * (size_t)s->narcs + 1));
	unsigned int* from = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)s->narcs + 1));
	qaws_curve** cv = *out = (qaws_curve**)qaws_internal_zalloc((size_t)s->narcs + 1, sizeof(qaws_curve*));
	unsigned int* lp = *out_lp = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)s->narcs + 2));
	qaws_status st = QAWS_STATUS_OK;
	if (!at || !from || !cv || !lp)
	{
		qaws_internal_free(at), qaws_internal_free(from);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; i < s->narcs; i++)
	{
		qaws_skeleton_arc const* a = s->arcs + i;
		double lo = 0, hi = 1, p[2], t;
		from[i] = SK_NONE;
		if ((s->nodes[a->node_a].time > T) == (s->nodes[a->node_b].time > T))
			continue;
		for (k = 0; k < 60; k++)
		{
			double m = 0.5 * (lo + hi);
			sk_arc_eval(s, i, m, p, &t);
			if ((t > T) == (s->nodes[a->node_b].time > T)) hi = m;
			else lo = m;
		}
		sk_arc_eval(s, i, 0.5 * (lo + hi), p, &t);
		for (k = 0; k < 2; k++)
		{
			sa_elem E;
			at[n].f = k ? a->face_b : a->face_a, at[n].arc = i, at[n].p[0] = p[0], at[n].p[1] = p[1];
			sa_support(&E, s->sup + at[n].f);
			if (E.vertex)
			{
				/* (by the direction: all of it is one point) */
				double x = p[0] - s->sup[at[n].f].m[0], y = p[1] - s->sup[at[n].f].m[1], d = atan2(E.n[0] * y - E.n[1] * x, E.n[0] * x + E.n[1] * y);
				d += 2 * SK_PI * floor((0.5 * E.sweep - d) / (2 * SK_PI) + 0.5);
				at[n].w = d / E.sweep;
			}
			else
				at[n].w = sa_foot(&E, p[0], p[1]);
			/* (a joint: the end of the one, the start of the other, the same point on a full circle) */
			if (a->smooth && a->face_a == a->face_b)
				at[n].w = k ? 0 : 1;
			n++;
		}
	}
	qsort(at, n, sizeof(sa_pass), sa_cmp_pass);
	/* pieces 2 by 2 along each face; from: the piece that starts at an arc */
	for (i = 0; i < n && st == QAWS_STATUS_OK; i += 2)
	{
		if (i + 1 == n || at[i].f != at[i + 1].f || from[at[i].arc] != SK_NONE)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		else
			from[at[i].arc] = i;
	}
	for (i = 0; i < n && st == QAWS_STATUS_OK; i += 2)
	{
		if (at[i].f == SK_NONE)
			continue;
		lp[(*nloops)++] = *ncur;
		for (j = i; j != SK_NONE && at[j].f != SK_NONE && st == QAWS_STATUS_OK; j = from[at[j + 1].arc])
		{
			sa_pass const *a = at + j, *b = at + j + 1;
			sk_sup const* e = s->sup + a->f;
			if (hypot(b->p[0] - a->p[0], b->p[1] - a->p[1]) > 0 || (e->kind == SK_CIRCLE && fabs(b->w - a->w) > 0.5))
			{
				if (e->kind == SK_LINE)
				{
					qaws_scalar cp[4];
					qaws_bezier_desc d;
					cp[0] = (qaws_scalar)a->p[0], cp[1] = (qaws_scalar)a->p[1], cp[2] = (qaws_scalar)b->p[0], cp[3] = (qaws_scalar)b->p[1];
					memset(&d, 0, sizeof d);
					d.dimension = QAWS_DIMENSION_2D, d.degree = 1, d.control_points = cp, d.control_point_count = 2;
					st = qaws_curve_create_bezier(&cv[*ncur], &d);
				}
				else
				{
					qaws_arc_segment g;
					qaws_arc_desc d;
					memset(&g, 0, sizeof g);
					g.center[0] = (qaws_scalar)e->m[0], g.center[1] = (qaws_scalar)e->m[1];
					g.radius = (qaws_scalar)fabs(e->r0 - e->s * T);
					g.angle_start = (qaws_scalar)(e->a0 + e->sweep * a->w), g.angle_end = (qaws_scalar)(e->a0 + e->sweep * b->w);
					memset(&d, 0, sizeof d);
					d.dimension = QAWS_DIMENSION_2D, d.segments = &g, d.segment_count = 1;
					st = qaws_curve_create_arc(&cv[*ncur], &d);
				}
				if (st == QAWS_STATUS_OK)
					(*ncur)++;
			}
			at[j].f = SK_NONE;
		}
		if (j != i && st == QAWS_STATUS_OK)
			st = QAWS_STATUS_NUMERICAL_FAILURE;
		if (lp[*nloops - 1] == *ncur)
			(*nloops)--;
	}
	lp[*nloops] = *ncur;
	qaws_internal_free(at), qaws_internal_free(from);
	return st;
}

qaws_status qaws_skeleton_offset(qaws_clip_result** out, qaws_skeleton const* s, qaws_scalar time, qaws_progress const* progress)
{
	static char const* const names[1] = { "events" };
	qaws_pg pg;
	sk_run r;
	qaws_status st;
	unsigned int i, nloops = 0, ncur = 0;
	qaws_curve** curves = NULL;
	qaws_curve const** cv = NULL;
	unsigned int* lp = NULL;
	qaws_path_2d* paths = NULL;
	double T = (double)time;
	if (!s || !out || !(time >= 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	T *= s->speed;
	qaws_pg_init(&pg, progress, names, 1);
	if (qaws_pg_stage(&pg, 0, 0))
		return QAWS_STATUS_CANCELLED;
	if (s->discs && T > 0)
	{
		memset(&r, 0, sizeof r);
		st = sa_offset(s, T, &curves, &ncur, &lp, &nloops);
	}
	else
		st = sk_simulate((qaws_skeleton*)s, 0, T, &r, &pg);
	if (st == QAWS_STATUS_OK && !lp)
	{
		unsigned int* seen = (unsigned int*)qaws_internal_zalloc(r.nc + 1, sizeof(unsigned int));
		curves = (qaws_curve**)qaws_internal_zalloc(r.nc + 1, sizeof(qaws_curve*));
		lp = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (r.nc + 2)));
		if (!seen || !curves || !lp)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < r.nc && st == QAWS_STATUS_OK; i++)
		{
			unsigned int j = i, n = 0, start = ncur;
			double area = 0;
			if (!r.c[i].alive || seen[i])
				continue;
			do
			{
				sk_corner const* c = &r.c[j];
				sk_sup const* e = &r.sup[c->out];
				double a[2], b[2];
				seen[j] = 1;
				sk_pos(&r, c, T, a);
				sk_pos(&r, &r.c[c->next], T, b);
				if (e->kind == SK_LINE)
				{
					if (hypot(b[0] - a[0], b[1] - a[1]) > 0)
					{
						qaws_scalar cp[4];
						qaws_bezier_desc d;
						cp[0] = (qaws_scalar)a[0]; cp[1] = (qaws_scalar)a[1]; cp[2] = (qaws_scalar)b[0]; cp[3] = (qaws_scalar)b[1];
						memset(&d, 0, sizeof(d));
						d.dimension = QAWS_DIMENSION_2D; d.degree = 1; d.control_points = cp; d.control_point_count = 2;
						st = qaws_curve_create_bezier(&curves[ncur], &d);
						if (st == QAWS_STATUS_OK) ncur++;
					}
					area += a[0] * b[1] - b[0] * a[1];
				}
				else
				{
					double rho = fabs(sk_rho(e, T)), sw = c->next == j ? 2 * SK_PI : sk_angle_along(e, a, b);
					if (rho > 0 && sw > 0)
					{
						qaws_arc_segment g;
						qaws_arc_desc d;
						memset(&g, 0, sizeof(g));
						g.center[0] = (qaws_scalar)e->m[0]; g.center[1] = (qaws_scalar)e->m[1];
						g.radius = (qaws_scalar)rho;
						g.angle_start = (qaws_scalar)atan2(a[1] - e->m[1], a[0] - e->m[0]);
						g.angle_end = (qaws_scalar)((double)g.angle_start + e->s * sw);
						memset(&d, 0, sizeof(d));
						d.dimension = QAWS_DIMENSION_2D; d.segments = &g; d.segment_count = 1;
						st = qaws_curve_create_arc(&curves[ncur], &d);
						if (st == QAWS_STATUS_OK) ncur++;
						area += e->s * sw * rho * rho + (a[0] * b[1] - b[0] * a[1]);
					}
				}
				j = c->next;
				n++;
			} while (j != i && n <= r.nc && st == QAWS_STATUS_OK);
			if (ncur > start && fabs(area) > 0)
				lp[nloops++] = start;
			else
			{
				while (ncur > start) qaws_curve_destroy(curves[--ncur]);
			}
		}
		lp[nloops] = ncur;
		qaws_internal_free(seen);
	}
	sk_run_free(&r);
	if (st == QAWS_STATUS_OK)
	{
		cv = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve*), (ncur + 1)));
		paths = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (nloops + 1)));
		if (!cv || !paths)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < ncur && st == QAWS_STATUS_OK; i++) cv[i] = curves[i];
		for (i = 0; i < nloops && st == QAWS_STATUS_OK; i++)
		{
			paths[i].curves = cv + lp[i];
			paths[i].curve_count = lp[i + 1] - lp[i];
			paths[i].closed = 1;
		}
		if (st == QAWS_STATUS_OK)
			st = qaws_clip_boolean(out, paths, NULL, nloops, 0, QAWS_CLIP_UNION, QAWS_FILL_POSITIVE);
	}
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	for (i = 0; curves && i < ncur; i++)
		if (curves[i]) qaws_curve_destroy(curves[i]);
	qaws_internal_free(curves); qaws_internal_free(lp); qaws_internal_free(cv); qaws_internal_free(paths);
	return st;
}


/* ------------------------------------------------------------------------ */
/*  Roofs                                                                    */
/* ------------------------------------------------------------------------ */

typedef struct sk_roof_build
{
	qaws_roof* r;
	unsigned int vcap, fcap, icap, nn;
	unsigned long long* cut_key;    /* per cut vertex (after 2 nn): its node pair */
	unsigned int ncut, cutcap;
	double slope, ht;
} sk_roof_build;

static int sk_roof_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	void* q;
	unsigned int c;
	if (need <= *cap)
		return 1;
	c = qaws_internal_grow(*cap, need, 64);
	q = c ? qaws_internal_realloc(*p, qaws_internal_mul2(size, c)) : NULL;
	if (!q)
		return 0;
	*p = q, *cap = c;
	return 1;
}

/* the vertex where the face edge between nodes a and b (times ta, tb) crosses the cut: one per node pair, its point
   from the pair in index order (both faces the same bits); NONE on failure */
static unsigned int sk_roof_cut(sk_roof_build* b, qaws_skeleton const* sk, unsigned int a, unsigned int c)
{
	unsigned long long key = a < c ? (unsigned long long)a << 32 | c : (unsigned long long)c << 32 | a;
	unsigned int i, lo = a < c ? a : c, hi = a < c ? c : a, v;
	qaws_skeleton_node n0, n1;
	double s;
	/* shortcut: a linear search of the cuts made, a sorted index if roofs grow to many thousand cuts */
	for (i = 0; i < b->ncut; i++)
		if (b->cut_key[i] == key)
			return 2 * b->nn + i;
	if (!sk_roof_grow((void**)&b->cut_key, &b->cutcap, (size_t)b->ncut + 1, sizeof *b->cut_key)
		|| !sk_roof_grow((void**)&b->r->positions, &b->vcap, 3 * ((size_t)2 * b->nn + b->ncut + 1), sizeof(qaws_scalar)))
		return 0xFFFFFFFFu;
	qaws_skeleton_get_node(&n0, sk, lo);
	qaws_skeleton_get_node(&n1, sk, hi);
	s = ((double)b->ht - (double)n0.time) / ((double)n1.time - (double)n0.time);
	v = 2 * b->nn + b->ncut;
	b->r->positions[3 * (size_t)v] = (qaws_scalar)((double)n0.position.x + s * ((double)n1.position.x - (double)n0.position.x));
	b->r->positions[3 * (size_t)v + 1] = (qaws_scalar)((double)n0.position.y + s * ((double)n1.position.y - (double)n0.position.y));
	b->r->positions[3 * (size_t)v + 2] = (qaws_scalar)(b->slope * b->ht);
	b->cut_key[b->ncut++] = key;
	return v;
}

static int sk_roof_face(sk_roof_build* b, unsigned int* vs, unsigned int n, unsigned int edge, int flat)
{
	unsigned int m = 0, i;
	qaws_roof* r = b->r;
	/* consecutive repeats dropped, the last when it is the first */
	for (i = 0; i < n; i++)
		if (!m || vs[i] != vs[m - 1])
			vs[m++] = vs[i];
	while (m > 1 && vs[m - 1] == vs[0])
		m--;
	if (m < 3)
		return 1;
	if (!sk_roof_grow((void**)&r->face_sizes, &b->fcap, (size_t)r->face_count + 1, sizeof(unsigned int))
		|| !sk_roof_grow((void**)&r->face_vertices, &b->icap, (size_t)r->vertex_count + m, sizeof(unsigned int)))
		return 0;
	{
		unsigned int c2 = b->fcap;   /* (face_edges and face_flat share face_sizes' capacity) */
		unsigned int* fe = (unsigned int*)qaws_internal_realloc(r->face_edges, qaws_internal_mul2(sizeof(unsigned int), c2));
		int* ff;
		if (!fe)
			return 0;
		r->face_edges = fe;
		ff = (int*)qaws_internal_realloc(r->face_flat, qaws_internal_mul2(sizeof(int), c2));
		if (!ff)
			return 0;
		r->face_flat = ff;
	}
	memcpy(r->face_vertices + r->vertex_count, vs, sizeof(unsigned int) * m);
	r->vertex_count += m;   /* (the index count while building; the vertex count set at the end) */
	r->face_edges[r->face_count] = edge, r->face_flat[r->face_count] = flat;
	r->face_sizes[r->face_count++] = m;
	return 1;
}

void qaws_roof_destroy(qaws_roof* roof)
{
	if (!roof)
		return;
	qaws_internal_free(roof->positions);
	qaws_internal_free(roof->face_vertices);
	qaws_internal_free(roof->face_sizes);
	qaws_internal_free(roof->face_edges);
	qaws_internal_free(roof->face_flat);
	qaws_internal_free(roof);
}

qaws_status qaws_roof_create(qaws_roof** out_roof, qaws_roof_desc const* desc)
{
	qaws_skeleton_desc sd;
	qaws_skeleton* sk = NULL;
	sk_roof_build b;
	unsigned int i, k, nf, *lo = NULL, *up = NULL, *map = NULL, nidx;
	qaws_status st;
	if (out_roof)
		*out_roof = NULL;
	if (!out_roof || !desc || !(desc->slope >= 0) || !(desc->height_limit >= 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&sd, 0, sizeof sd);
	sd.paths = desc->paths, sd.path_count = desc->path_count, sd.fill_rule = desc->fill_rule;
	sd.weight_fn = desc->weight_fn, sd.weight_user = desc->weight_user, sd.tolerance = desc->tolerance;
	if ((st = qaws_skeleton_create(&sk, &sd)) != QAWS_STATUS_OK)
		return st;
	memset(&b, 0, sizeof b);
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	b.r = (qaws_roof*)qaws_internal_zalloc(1, sizeof(qaws_roof));
	if (!b.r)
		goto done;
	b.nn = qaws_skeleton_get_node_count(sk);
	b.slope = desc->slope > 0 ? (double)desc->slope : 1.0;
	b.ht = desc->height_limit > 0 ? (double)desc->height_limit / b.slope : HUGE_VAL;
	nf = qaws_skeleton_get_face_count(sk);
	/* the nodes (lifted) and their copies on the flat top */
	if (!sk_roof_grow((void**)&b.r->positions, &b.vcap, 3 * (2 * (size_t)b.nn + 1), sizeof(qaws_scalar)))
		goto done;
	for (i = 0; i < b.nn; i++)
	{
		qaws_skeleton_node nd;
		qaws_skeleton_get_node(&nd, sk, i);
		b.r->positions[3 * (size_t)i] = b.r->positions[3 * ((size_t)b.nn + i)] = nd.position.x;
		b.r->positions[3 * (size_t)i + 1] = b.r->positions[3 * ((size_t)b.nn + i) + 1] = nd.position.y;
		b.r->positions[3 * (size_t)i + 2] = (qaws_scalar)(b.slope * (double)nd.time);
		b.r->positions[3 * ((size_t)b.nn + i) + 2] = (qaws_scalar)(b.slope * fmin((double)nd.time, b.ht));
	}
	for (i = 0; i < nf; i++)
	{
		qaws_skeleton_face f;
		unsigned int nl = 0, nu = 0;
		qaws_skeleton_get_face(&f, sk, i);
		if (f.circle || !f.edge || qaws_curve_get_kind(f.edge) == QAWS_CURVE_KIND_ARC)
		{
			st = QAWS_STATUS_UNSUPPORTED_OPERATION;
			goto done;
		}
		qaws_internal_free(lo), qaws_internal_free(up);
		lo = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (2 * (size_t)f.node_count + 1));
		up = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (2 * (size_t)f.node_count + 1));
		if (!lo || !up)
			goto done;
		/* Sutherland-Hodgman against time <= ht (lower, sloped) and >= ht (upper, flat) */
		for (k = 0; k < f.node_count; k++)
		{
			unsigned int a = f.nodes[k], c = f.nodes[(k + 1) % f.node_count];
			qaws_skeleton_node na, nc;
			double ta, tc;
			qaws_skeleton_get_node(&na, sk, a);
			qaws_skeleton_get_node(&nc, sk, c);
			ta = (double)na.time, tc = (double)nc.time;
			if (ta <= b.ht)
				lo[nl++] = a;
			if (ta >= b.ht)
				up[nu++] = ta == b.ht ? a : b.nn + a;
			if ((ta < b.ht && tc > b.ht) || (ta > b.ht && tc < b.ht))
			{
				unsigned int v = sk_roof_cut(&b, sk, a, c);
				if (v == 0xFFFFFFFFu)
					goto done;
				lo[nl++] = v, up[nu++] = v;
			}
		}
		if (!sk_roof_face(&b, lo, nl, i, 0) || !sk_roof_face(&b, up, nu, i, 1))
			goto done;
	}
	/* the vertices the faces use, in order of first use */
	nidx = b.r->vertex_count;
	map = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (2 * (size_t)b.nn + b.ncut + 1));
	if (!map)
		goto done;
	for (i = 0; i < 2 * b.nn + b.ncut; i++)
		map[i] = 0xFFFFFFFFu;
	b.r->vertex_count = 0;
	for (i = 0; i < nidx; i++)
	{
		unsigned int v = b.r->face_vertices[i];
		if (map[v] == 0xFFFFFFFFu)
		{
			map[v] = b.r->vertex_count;
			b.r->vertex_count++;
		}
		b.r->face_vertices[i] = map[v];
	}
	{
		qaws_scalar* np = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 3, (size_t)b.r->vertex_count + 1));
		if (!np)
			goto done;
		for (i = 0; i < 2 * b.nn + b.ncut; i++)
			if (map[i] != 0xFFFFFFFFu)
				memcpy(np + 3 * (size_t)map[i], b.r->positions + 3 * (size_t)i, 3 * sizeof(qaws_scalar));
		qaws_internal_free(b.r->positions);
		b.r->positions = np;
	}
	*out_roof = b.r, b.r = NULL;
	st = QAWS_STATUS_OK;
done:
	qaws_roof_destroy(b.r);
	qaws_internal_free(b.cut_key), qaws_internal_free(lo), qaws_internal_free(up), qaws_internal_free(map);
	qaws_skeleton_destroy(sk);
	return st;
}


/* ------------------------------------------------------------------------ */
/*  Lots                                                                     */
/* ------------------------------------------------------------------------ */

typedef struct sk_lot_part
{
	qaws_clip_result* r;            /* (owned by the results list) */
	unsigned int outer, depth;
} sk_lot_part;

typedef struct sk_lot_run
{
	qaws_clip_result** res;
	unsigned int nres, capres;
	sk_lot_part* parts;
	unsigned int nparts, capparts;
	double* xy;                     /* scratch corners */
	unsigned int capxy;
} sk_lot_run;

/* a path's corners (lines only) into run->xy; 0 when a curve is not a line or on allocation failure */
static int sk_lot_corners(sk_lot_run* run, unsigned int* out_n, qaws_path_2d const* path)
{
	unsigned int ci, n = 0;
	for (ci = 0; ci < path->curve_count; ci++)
	{
		qaws_curve const* c = path->curves[ci];
		qaws_scalar buf[2 * 64], *cp = buf;
		unsigned int m = 0, j;
		if (!sk_is_line(c))
			return 0;
		if (qaws_curve_get_control_points(buf, &m, c, 64) == QAWS_STATUS_BUFFER_TOO_SMALL)
		{
			cp = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 2, m));
			if (!cp)
				return 0;
			qaws_curve_get_control_points(cp, &m, c, m);
		}
		if (!sk_roof_grow((void**)&run->xy, &run->capxy, 2 * ((size_t)n + m), sizeof(double)))
		{
			if (cp != buf)
				qaws_internal_free(cp);
			return 0;
		}
		for (j = 0; j + 1 < m; j++)
			run->xy[2 * n] = (double)cp[2 * j], run->xy[2 * n + 1] = (double)cp[2 * j + 1], n++;
		if (cp != buf)
			qaws_internal_free(cp);
	}
	*out_n = n;
	return 1;
}

/* the part's paths (its outer and the holes right in it) into out (capacity cap), their count */
static unsigned int sk_lot_paths(qaws_path_2d* out, unsigned int cap, sk_lot_part const* p)
{
	unsigned int i, n = 0, np = qaws_clip_result_get_path_count(p->r);
	for (i = 0; i < np && n < cap; i++)
		if (i == p->outer || qaws_clip_result_get_parent(p->r, i) == p->outer)
			qaws_clip_result_get_path(&out[n++], p->r, i);
	return n;
}

static double sk_lot_area(qaws_path_2d const* paths, unsigned int n)
{
	qaws_scalar a = 0;
	qaws_region_compute_area_2d(&a, paths, n);
	return fabs((double)a);
}

static int sk_lot_cmp(void const* a, void const* b)
{
	double const *p = (double const*)a, *q = (double const*)b;
	return p[0] < q[0] ? -1 : p[0] > q[0] ? 1 : p[1] < q[1] ? -1 : p[1] > q[1];
}

/* the long axis (unit) of the corners xy[0..n): the minimal-area rectangle's long side over the convex hull's edges,
   or the longest edge of the loop */
static void sk_lot_axis(double* u, double* xy, unsigned int n, int longest)
{
	unsigned int i, j, h = 0, k0;
	double best = HUGE_VAL;
	u[0] = 1, u[1] = 0;
	if (longest)
	{
		for (i = 0; i < n; i++)
		{
			double dx = xy[2 * ((i + 1) % n)] - xy[2 * i], dy = xy[2 * ((i + 1) % n) + 1] - xy[2 * i + 1], l = hypot(dx, dy);
			if (-l < best && l > 0)
				best = -l, u[0] = dx / l, u[1] = dy / l;
		}
		return;
	}
	/* Andrew's monotone chain, in place (the hull's corners first) */
	qsort(xy, n, 2 * sizeof(double), sk_lot_cmp);
	{
		double* H = (double*)qaws_internal_malloc(sizeof(double) * 2 * (2 * (size_t)n + 1));
		if (!H)
			return;
		for (k0 = 0; k0 < 2; k0++)
		{
			unsigned int lo = h;
			for (i = 0; i < n; i++)
			{
				double const* p = xy + 2 * (k0 ? n - 1 - i : i);
				while (h >= lo + 2 && (H[2 * h - 4] - H[2 * h - 2]) * (p[1] - H[2 * h - 1]) - (H[2 * h - 3] - H[2 * h - 1]) * (p[0] - H[2 * h - 2]) <= 0)
					h--;
				H[2 * h] = p[0], H[2 * h + 1] = p[1], h++;
			}
			h--;
		}
		for (i = 0; i < h; i++)
		{
			double dx = H[2 * ((i + 1) % h)] - H[2 * i], dy = H[2 * ((i + 1) % h) + 1] - H[2 * i + 1], l = hypot(dx, dy);
			double e[2], a0 = HUGE_VAL, a1 = -HUGE_VAL, b0 = HUGE_VAL, b1 = -HUGE_VAL;
			if (l == 0)
				continue;
			e[0] = dx / l, e[1] = dy / l;
			/* shortcut: every hull edge against every hull corner (quadratic), rotating calipers if parts grow large */
			for (j = 0; j < h; j++)
			{
				double s = H[2 * j] * e[0] + H[2 * j + 1] * e[1], t = -H[2 * j] * e[1] + H[2 * j + 1] * e[0];
				a0 = fmin(a0, s), a1 = fmax(a1, s), b0 = fmin(b0, t), b1 = fmax(b1, t);
			}
			if ((a1 - a0) * (b1 - b0) < best)
			{
				best = (a1 - a0) * (b1 - b0);
				if (a1 - a0 >= b1 - b0)
					u[0] = e[0], u[1] = e[1];
				else
					u[0] = -e[1], u[1] = e[0];
			}
		}
		qaws_internal_free(H);
	}
}

/* the region's parts kept by one side of the line through c across u (side +1: (p - c) . u >= 0), as a new result */
static qaws_status sk_lot_half(qaws_clip_result** out, qaws_path_2d const* paths, unsigned int n, double const* c, double const* u,
	double big, int side)
{
	double v[2] = { -u[1], u[0] }, a[2];
	qaws_scalar box[8];
	qaws_curve* cv = NULL;
	qaws_curve const* cc;
	qaws_path_2d clip;
	qaws_status st;
	unsigned int k;
	/* c - big v, c - big v + side big u, c + big v + side big u, c + big v: counter-clockwise for side +1, reversed for -1 */
	for (k = 0; k < 4; k++)
	{
		double sv = k == 0 || k == 1 ? -big : big, su = k == 1 || k == 2 ? side * big : 0;
		a[0] = c[0] + sv * v[0] + su * u[0], a[1] = c[1] + sv * v[1] + su * u[1];
		box[2 * (side > 0 ? k : 3 - k)] = (qaws_scalar)a[0], box[2 * (side > 0 ? k : 3 - k) + 1] = (qaws_scalar)a[1];
	}
	if ((st = qaws_curve_create_polyline_2d(&cv, box, 4, 1)) != QAWS_STATUS_OK)
		return st;
	cc = cv;
	clip.curves = &cc, clip.curve_count = 1, clip.closed = 1;
	st = qaws_clip_boolean(out, paths, &clip, n, 1, QAWS_CLIP_INTERSECTION, QAWS_FILL_NON_ZERO);
	qaws_curve_destroy(cv);
	return st;
}

static int sk_lot_push_result(sk_lot_run* run, qaws_clip_result* r)
{
	if (!sk_roof_grow((void**)&run->res, &run->capres, (size_t)run->nres + 1, sizeof *run->res))
	{
		qaws_clip_result_destroy(r);
		return 0;
	}
	run->res[run->nres++] = r;
	return 1;
}

/* the outer paths of r as parts at depth d; their count in *out_added; 0 on allocation failure */
static int sk_lot_push_parts(sk_lot_run* run, qaws_clip_result* r, unsigned int d, unsigned int* out_added)
{
	unsigned int i, np = qaws_clip_result_get_path_count(r);
	*out_added = 0;
	for (i = 0; i < np; i++)
		if (!qaws_clip_result_is_hole(r, i))
		{
			if (!sk_roof_grow((void**)&run->parts, &run->capparts, (size_t)run->nparts + 1, sizeof *run->parts))
				return 0;
			run->parts[run->nparts].r = r, run->parts[run->nparts].outer = i, run->parts[run->nparts].depth = d;
			run->nparts++, (*out_added)++;
		}
	return 1;
}

void qaws_lots_destroy(qaws_lots* lots)
{
	if (!lots)
		return;
	qaws_internal_free(lots->positions);
	qaws_internal_free(lots->loop_sizes);
	qaws_internal_free(lots->loop_lots);
	qaws_internal_free(lots);
}

qaws_status qaws_lots_create(qaws_lots** out_lots, qaws_lots_desc const* desc)
{
	sk_lot_run run;
	qaws_clip_result* region = NULL;
	qaws_lots* L = NULL;
	qaws_path_2d* pv = NULL;
	unsigned int cappv = 0, i, maxit, rnd, capp = 0, capl = 0, nc = 0;
	double minA, big;
	qaws_status st;
	if (out_lots)
		*out_lots = NULL;
	if (!out_lots || !desc || (desc->path_count && !desc->paths) || !(desc->min_area >= 0) || !(desc->irregularity >= 0 && desc->irregularity <= 1)
		|| (desc->min_area == 0 && desc->max_iterations == 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&run, 0, sizeof run);
	maxit = desc->max_iterations ? desc->max_iterations : 32;
	minA = (double)desc->min_area;
	rnd = desc->seed * 2654435761u + 12345u;
	if ((st = qaws_clip_boolean(&region, desc->paths, NULL, desc->path_count, 0, QAWS_CLIP_UNION, desc->fill_rule)) != QAWS_STATUS_OK)
		return st;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (!sk_lot_push_result(&run, region))
		goto done;
	{
		qaws_vec2 lo = { 0, 0 }, hi = { 0, 0 };
		unsigned int np = qaws_clip_result_get_path_count(region), added;
		double ext = 0;
		for (i = 0; i < np; i++)
		{
			qaws_path_2d path;
			unsigned int n;
			qaws_clip_result_get_path(&path, region, i);
			if (!sk_lot_corners(&run, &n, &path))
			{
				st = QAWS_STATUS_UNSUPPORTED_OPERATION;
				goto done;
			}
			if (qaws_path_compute_bounds_2d(&lo, &hi, &path) == QAWS_STATUS_OK)
				ext = fmax(ext, hypot((double)hi.x - lo.x, (double)hi.y - lo.y) + hypot((double)lo.x, (double)lo.y));
		}
		big = 4 * (ext > 0 ? ext : 1);
		if (!sk_lot_push_parts(&run, region, 0, &added))
			goto done;
	}
	if (!(L = (qaws_lots*)qaws_internal_zalloc(1, sizeof(qaws_lots))))
		goto done;
	/* depth first: a part is cut, its pieces pushed, or it is a lot */
	while (run.nparts)
	{
		sk_lot_part p = run.parts[--run.nparts];
		unsigned int n = 0, k, nl = 0, holes = 0, cut = 0;
		{
			unsigned int np = qaws_clip_result_get_path_count(p.r);
			for (k = 0; k < np; k++)
				holes += qaws_clip_result_get_parent(p.r, k) == p.outer;
		}
		if (!sk_roof_grow((void**)&pv, &cappv, (size_t)holes + 1, sizeof *pv))
			goto done;
		n = sk_lot_paths(pv, holes + 1, &p);
		if (p.depth < maxit && sk_lot_area(pv, n) >= 2 * minA)
		{
			unsigned int m;
			double u[2], c[2], s0 = HUGE_VAL, s1 = -HUGE_VAL, t;
			qaws_clip_result *ra = NULL, *rb = NULL;
			if (!sk_lot_corners(&run, &m, &pv[0]))
				goto done;
			sk_lot_axis(u, run.xy, m, desc->longest_edge);   /* (sorts the corners) */
			if (!sk_lot_corners(&run, &m, &pv[0]))
				goto done;
			for (k = 0; k < m; k++)
			{
				double s = run.xy[2 * k] * u[0] + run.xy[2 * k + 1] * u[1];
				s0 = fmin(s0, s), s1 = fmax(s1, s);
			}
			rnd = rnd * 1664525u + 1013904223u;
			t = 0.5 + 0.5 * (double)desc->irregularity * ((double)(rnd >> 8) / 16777216.0 - 0.5);
			c[0] = (s0 + t * (s1 - s0)) * u[0], c[1] = (s0 + t * (s1 - s0)) * u[1];
			if ((st = sk_lot_half(&ra, pv, n, c, u, big, -1)) != QAWS_STATUS_OK || (st = sk_lot_half(&rb, pv, n, c, u, big, 1)) != QAWS_STATUS_OK)
			{
				qaws_clip_result_destroy(ra);
				goto done;
			}
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			if (!sk_lot_push_result(&run, ra))
			{
				qaws_clip_result_destroy(rb);
				goto done;
			}
			if (!sk_lot_push_result(&run, rb))
				goto done;
			/* the cut kept when every piece is at least min_area */
			cut = 1;
			{
				qaws_clip_result* both[2];
				unsigned int h;
				both[0] = ra, both[1] = rb;
				for (h = 0; h < 2 && cut; h++)
				{
					unsigned int np = qaws_clip_result_get_path_count(both[h]);
					for (k = 0; k < np && cut; k++)
						if (!qaws_clip_result_is_hole(both[h], k))
						{
							sk_lot_part q;
							qaws_path_2d* qv;
							unsigned int nq = 0, j;
							q.r = both[h], q.outer = k, q.depth = 0;
							for (j = 0; j < np; j++)
								nq += j == k || qaws_clip_result_get_parent(both[h], j) == k;
							if (!(qv = (qaws_path_2d*)qaws_internal_malloc(sizeof(qaws_path_2d) * nq)))
								goto done;
							nq = sk_lot_paths(qv, nq, &q);
							cut = sk_lot_area(qv, nq) >= minA;
							qaws_internal_free(qv);
						}
					cut = cut && np > 0;
				}
			}
			if (cut)
			{
				unsigned int added;
				if (!sk_lot_push_parts(&run, ra, p.depth + 1, &added) || !sk_lot_push_parts(&run, rb, p.depth + 1, &added))
					goto done;
				continue;
			}
		}
		/* a lot: its loops */
		for (k = 0; k < n; k++)
		{
			unsigned int m;
			if (!sk_lot_corners(&run, &m, &pv[k])
				|| !sk_roof_grow((void**)&L->positions, &capp, 2 * ((size_t)nc + m), sizeof(qaws_scalar))
				|| !sk_roof_grow((void**)&L->loop_sizes, &capl, (size_t)L->loop_count + 1, sizeof(unsigned int)))
				goto done;
			{
				unsigned int* ll = (unsigned int*)qaws_internal_realloc(L->loop_lots, qaws_internal_mul2(sizeof(unsigned int), capl));
				if (!ll)
					goto done;
				L->loop_lots = ll;
			}
			for (i = 0; i < 2 * m; i++)
				L->positions[2 * (size_t)nc + i] = (qaws_scalar)run.xy[i];
			nc += m;
			L->loop_lots[L->loop_count] = L->lot_count;
			L->loop_sizes[L->loop_count++] = m;
			nl++;
		}
		L->lot_count += nl > 0;
	}
	*out_lots = L, L = NULL;
	st = QAWS_STATUS_OK;
done:
	qaws_lots_destroy(L);
	for (i = 0; i < run.nres; i++)
		qaws_clip_result_destroy(run.res[i]);
	qaws_internal_free(run.res), qaws_internal_free(run.parts), qaws_internal_free(run.xy), qaws_internal_free(pv);
	return st;
}
