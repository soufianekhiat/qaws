/*
 * A surface's silhouette (qaws_surface_silhouette.h): marching triangles on a grid over (u, v), four to a cell round its
 * middle, the crossings solved for by bracketing and joined into polylines.
 */

#include "qaws_platform.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface_silhouette.h"
#include "qaws_surface.h"
#include "qaws_surface_trim.h"
#include <string.h>
#include <math.h>

#define SI_NONE 0xFFFFFFFFu
#if QAWS_SCALAR_IS_FLOAT
#define SI_FLAT 3e-6                    /* sines within this of the level count as on it */
#define SI_SAME 1e-5
#define SI_NUDGE 1e-3
#else
#define SI_FLAT 1e-12
#define SI_SAME 1e-9
#define SI_NUDGE 1e-6
#endif

struct qaws_surface_silhouette
{
	qaws_surface_silhouette_point* p;
	unsigned int* off;                  /* lines + 1 */
	unsigned char* closed;
	unsigned int lines, points, pcap, ocap, ccap;
};

typedef struct si_point
{
	double uv[2], x[3];
} si_point;

typedef struct si_ctx
{
	qaws_surface const* s;
	double lo[2], len[2], cell[2], w[3], level, area, tol;
	int persp, wrap[2], trimmed, bad;
	unsigned int n;                     /* cells a side */
	qaws_surface_silhouette* out;
	si_point* line;                     /* the line being made */
	unsigned int count, cap;
} si_ctx;

/* how much the surface faces the viewer past the level (0 or more: it does); x may be NULL */
static double si_value(si_ctx* C, double const* uv, double* x)
{
	qaws_surface_eval_result r;
	double q[2], n[3], w[3], l = 0, m;
	unsigned int k, t;
	for (k = 0; k < 2; k++)
	{
		q[k] = uv[k];
		if (C->wrap[k] && (q[k] < C->lo[k] || q[k] > C->lo[k] + C->len[k]))
			q[k] -= C->len[k] * floor((q[k] - C->lo[k]) / C->len[k]);
		q[k] = fmin(C->lo[k] + C->len[k], fmax(C->lo[k], q[k]));
	}
	for (t = 0; t < 2; t++)
	{
		if (qaws_surface_evaluate(&r, C->s, (qaws_scalar)q[0], (qaws_scalar)q[1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV) != QAWS_STATUS_OK)
		{
			C->bad = 1;
			return 0;
		}
		if (t == 0 && x)
			x[0] = (double)r.position.x, x[1] = (double)r.position.y, x[2] = (double)r.position.z;
		n[0] = (double)r.du.y * r.dv.z - (double)r.du.z * r.dv.y, n[1] = (double)r.du.z * r.dv.x - (double)r.du.x * r.dv.z, n[2] = (double)r.du.x * r.dv.y - (double)r.du.y * r.dv.x;
		l = sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
		if (l > 0.01 * SI_NUDGE * C->area)
			break;
		/* at a pole, the normal a little way in */
		for (k = 0; k < 2; k++)
			q[k] += (q[k] < C->lo[k] + 0.5 * C->len[k] ? SI_NUDGE : -SI_NUDGE) * C->len[k];
	}
	if (C->persp)
		w[0] = C->w[0] - (double)r.position.x, w[1] = C->w[1] - (double)r.position.y, w[2] = C->w[2] - (double)r.position.z;
	else
		memcpy(w, C->w, sizeof w);
	m = l * sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
	return (m > 0 ? (n[0] * w[0] + n[1] * w[1] + n[2] * w[2]) / m - C->level : 0) + SI_FLAT;
}

/* where the sign changes between a and b, whose values fa and fb differ in it */
static void si_root(si_point* o, si_ctx* C, double const* a, double fa, double const* b, double fb)
{
	double s = 0, t = 1, m = 0.5, f;
	unsigned int i;
	int side = 0;
	for (i = 0; i < 80 && t - s > 1e-15; i++)
	{
		/* regula falsi (Illinois), each third step a halving: a crease's jump has no slope */
		m = i % 3 == 2 ? 0.5 * (s + t) : s + (t - s) * fa / (fa - fb);
		m = fmin(t, fmax(s, m));
		o->uv[0] = a[0] + m * (b[0] - a[0]), o->uv[1] = a[1] + m * (b[1] - a[1]);
		f = si_value(C, o->uv, o->x);
		if (fabs(f - SI_FLAT) < 0.01 * SI_FLAT || m == s || m == t)
			break;
		if ((f >= 0) == (fa >= 0))
			s = m, fa = f, fb *= side == 1 ? 0.5 : 1, side = 1;
		else
			t = m, fb = f, fa *= side == 2 ? 0.5 : 1, side = 2;
	}
	o->uv[0] = a[0] + m * (b[0] - a[0]), o->uv[1] = a[1] + m * (b[1] - a[1]);
	si_value(C, o->uv, o->x);
}

/* the curve's point about halfway from p to q; 0: none near */
static int si_between(si_point* o, si_ctx* C, si_point const* p, si_point const* q)
{
	double d[2], c[2], e[2][2], f[2], h;
	unsigned int k, i;
	for (k = 0; k < 2; k++)
		c[k] = 0.5 * (p->uv[k] + q->uv[k]), d[k] = (q->uv[k] - p->uv[k]) / C->cell[k];
	h = d[0], d[0] = -d[1] * C->cell[0], d[1] = h * C->cell[1];
	e[0][0] = e[1][0] = c[0], e[0][1] = e[1][1] = c[1], f[0] = f[1] = si_value(C, c, NULL);
	for (h = 1.0 / 64; h <= 1; h *= 4)
		for (i = 0; i < 2; i++)
		{
			double g[2], v;
			for (k = 0; k < 2; k++)
			{
				g[k] = c[k] + (i ? -h : h) * d[k];
				if (!C->wrap[k])
					g[k] = fmin(C->lo[k] + C->len[k], fmax(C->lo[k], g[k]));
			}
			v = si_value(C, g, NULL);
			if ((v >= 0) != (f[i] >= 0))
			{
				si_root(o, C, e[i], f[i], g, v);
				return 1;
			}
			e[i][0] = g[0], e[i][1] = g[1], f[i] = v;
		}
	return 0;
}

static int si_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	unsigned int c = need > *cap ? qaws_internal_grow(*cap, need, 64) : *cap;
	void* q;
	if (c == *cap)
		return c >= need;
	if (!c || !(q = qaws_internal_realloc(*p, qaws_internal_mul2(c, size))))
		return 0;
	*p = q, *cap = c;
	return 1;
}

static int si_push(si_ctx* C, si_point const* p)
{
	if (C->count)
	{
		si_point const* l = C->line + C->count - 1;
		if (fabs(p->uv[0] - l->uv[0]) < 1e-7 * C->cell[0] && fabs(p->uv[1] - l->uv[1]) < 1e-7 * C->cell[1])
			return 1;
	}
	if (!si_grow((void**)&C->line, &C->cap, (size_t)C->count + 1, sizeof *p))
		return 0;
	C->line[C->count++] = *p;
	return 1;
}

/* the points needed between p and q, then q */
static int si_refine(si_ctx* C, si_point const* p, si_point const* q, unsigned int depth)
{
	si_point m;
	double a = 0, b = 0, t, d = 0;
	unsigned int k;
	if (depth < 12 && si_between(&m, C, p, q))
	{
		for (k = 0; k < 3; k++)
			a += (q->x[k] - p->x[k]) * (q->x[k] - p->x[k]), b += (q->x[k] - p->x[k]) * (m.x[k] - p->x[k]);
		t = a > 0 ? fmin(1, fmax(0, b / a)) : 0;
		for (k = 0; k < 3; k++)
			b = m.x[k] - p->x[k] - t * (q->x[k] - p->x[k]), d += b * b;
		/* (the first halving whatever its distance: an inflection's is 0) */
		if (d > C->tol * C->tol || depth == 0)
			return si_refine(C, p, &m, depth + 1) && si_refine(C, &m, q, depth + 1);
	}
	return si_push(C, q);
}

static int si_inside(si_ctx const* C, si_point const* p)
{
	double q[2];
	unsigned int k;
	int in = 0;
	for (k = 0; k < 2; k++)
		q[k] = C->wrap[k] ? p->uv[k] - C->len[k] * floor((p->uv[k] - C->lo[k]) / C->len[k]) : p->uv[k];
	return qaws_surface_trim_contains(&in, C->s, (qaws_scalar)q[0], (qaws_scalar)q[1]) == QAWS_STATUS_OK && in;
}

static int si_out(si_ctx* C, si_point const* p)
{
	qaws_surface_silhouette* S = C->out;
	qaws_surface_silhouette_point* o;
	if (!si_grow((void**)&S->p, &S->pcap, (size_t)S->points + 1, sizeof *S->p))
		return 0;
	o = S->p + S->points++;
	o->uv.x = (qaws_scalar)p->uv[0], o->uv.y = (qaws_scalar)p->uv[1];
	o->position.x = (qaws_scalar)p->x[0], o->position.y = (qaws_scalar)p->x[1], o->position.z = (qaws_scalar)p->x[2];
	return 1;
}

static int si_end(si_ctx* C, int closed)
{
	qaws_surface_silhouette* S = C->out;
	if (S->points < S->off[S->lines] + 2)
	{
		S->points = S->off[S->lines];
		return 1;
	}
	if (!si_grow((void**)&S->off, &S->ocap, (size_t)S->lines + 2, sizeof *S->off) || !si_grow((void**)&S->closed, &S->ccap, (size_t)S->lines + 1, 1))
		return 0;
	S->closed[S->lines] = (unsigned char)closed, S->off[++S->lines] = S->points;
	return 1;
}

/* the line made, its parts inside the trim curves */
static int si_write(si_ctx* C, int closed)
{
	unsigned int n = C->count, i, k, first = 0;
	int in = 1, was;
	si_point p, last = { { 0 } };
	for (i = 0; C->trimmed && i < n && in; i++)
		in = si_inside(C, C->line + i), first = i;
	if (in)
	{
		/* (a closed line's last point is its first again) */
		for (i = 0; i + (closed != 0) < n; i++)
			if (!si_out(C, C->line + i))
				return 0;
		return si_end(C, closed);
	}
	/* from a point outside when the line closes, so no part is cut in two there */
	for (first = closed ? first : 0, was = 0, i = 0; i < n; i++)
	{
		p = C->line[closed ? (first + i) % (n - 1) : i];
		/* (a closed line's parameters go on past its end) */
		for (k = 0; k < 2 && i; k++)
			if (C->wrap[k])
				p.uv[k] += C->len[k] * floor((last.uv[k] - p.uv[k]) / C->len[k] + 0.5);
		in = si_inside(C, &p);
		if (i && in != was)
		{
			si_point a = last, b = p, m;
			for (k = 0; k < 50 && si_between(&m, C, &a, &b); k++)
				if (si_inside(C, &m) == was)
					a = m;
				else
					b = m;
			if (!si_out(C, in ? &b : &a) || (!in && !si_end(C, 0)))
				return 0;
		}
		if (in && !si_out(C, &p))
			return 0;
		was = in, last = p;
	}
	return !was || si_end(C, 0);
}

qaws_status qaws_surface_silhouette_create(qaws_surface_silhouette** out, qaws_surface const* surface, qaws_surface_silhouette_desc const* desc)
{
	si_ctx C;
	double *f = NULL, size[3][2], l;
	si_point *at = NULL;
	unsigned int *link = NULL, n, i, j, k, t, e, count, pass;
	unsigned char *pole = NULL, *done = NULL;
	qaws_range r;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (!out)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	if (!surface || !desc || !isfinite((double)desc->angle) || fabs((double)desc->angle) > 1.57 || !isfinite((double)desc->tolerance) || desc->tolerance < 0 || desc->grid_samples > 4096)
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&C, 0, sizeof C);
	C.s = surface, C.persp = desc->perspective, C.level = sin((double)desc->angle), n = C.n = desc->grid_samples ? desc->grid_samples : 64;
	C.trimmed = qaws_surface_get_trim_base(surface) != NULL;
	C.w[0] = (double)desc->eye.x, C.w[1] = (double)desc->eye.y, C.w[2] = (double)desc->eye.z;
	if (!C.persp)
	{
		l = fmax(fabs((double)desc->direction.x), fmax(fabs((double)desc->direction.y), fabs((double)desc->direction.z)));
		if (!(l > 0))
			return QAWS_STATUS_INVALID_ARGUMENT;
		C.w[0] = -(double)desc->direction.x / l, C.w[1] = -(double)desc->direction.y / l, C.w[2] = -(double)desc->direction.z / l;
	}
	if (!isfinite(C.w[0] + C.w[1] + C.w[2]))
		return QAWS_STATUS_INVALID_ARGUMENT;
	r = qaws_surface_get_u_range(surface), C.lo[0] = (double)r.min_value, C.len[0] = (double)r.max_value - C.lo[0];
	r = qaws_surface_get_v_range(surface), C.lo[1] = (double)r.min_value, C.len[1] = (double)r.max_value - C.lo[1];
	if (!(C.len[0] > 0) || !(C.len[1] > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	C.cell[0] = C.len[0] / n, C.cell[1] = C.len[1] / n;
	/* edges: along u n (n + 1), along v as many, a cell's four to its middle; nodes, then middles */
	count = 2 * n * (n + 1) + 4 * n * n;
	f = (double*)qaws_internal_malloc(sizeof(double) * ((size_t)(n + 1) * (n + 1) + (size_t)n * n));
	at = (si_point*)qaws_internal_malloc(sizeof(si_point) * ((size_t)(n + 1) * (n + 1) > count ? (size_t)(n + 1) * (n + 1) : count));
	link = (unsigned int*)qaws_internal_malloc(2 * sizeof(unsigned int) * (size_t)count);
	pole = (unsigned char*)qaws_internal_zalloc(count, 1), done = (unsigned char*)qaws_internal_zalloc(count, 1);
	if (!f || !at || !link || !pole || !done || !(C.out = (qaws_surface_silhouette*)qaws_internal_zalloc(1, sizeof *C.out)) ||
		!si_grow((void**)&C.out->off, &C.out->ocap, 1, sizeof(unsigned int)))
		goto done;
	C.out->off[0] = 0;
	memset(link, 0xFF, 2 * sizeof(unsigned int) * (size_t)count);
	for (i = 0; i <= n; i++)
		for (j = 0; j <= n; j++)
		{
			qaws_surface_eval_result q;
			double du, dv;
			at[i * (n + 1) + j].uv[0] = i == n ? C.lo[0] + C.len[0] : C.lo[0] + i * C.cell[0], at[i * (n + 1) + j].uv[1] = j == n ? C.lo[1] + C.len[1] : C.lo[1] + j * C.cell[1];
			if ((st = qaws_surface_evaluate(&q, surface, (qaws_scalar)at[i * (n + 1) + j].uv[0], (qaws_scalar)at[i * (n + 1) + j].uv[1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV)) != QAWS_STATUS_OK)
				goto done;
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			at[i * (n + 1) + j].x[0] = (double)q.position.x, at[i * (n + 1) + j].x[1] = (double)q.position.y, at[i * (n + 1) + j].x[2] = (double)q.position.z;
			for (k = 0; k < 3; k++)
				l = at[i * (n + 1) + j].x[k], size[k][0] = i + j ? fmin(size[k][0], l) : l, size[k][1] = i + j ? fmax(size[k][1], l) : l;
			/* (the largest |du x dv|, about) */
			du = (double)q.du.x * q.du.x + (double)q.du.y * q.du.y + (double)q.du.z * q.du.z, dv = (double)q.dv.x * q.dv.x + (double)q.dv.y * q.dv.y + (double)q.dv.z * q.dv.z;
			l = (double)q.du.x * q.dv.x + (double)q.du.y * q.dv.y + (double)q.du.z * q.dv.z, C.area = fmax(C.area, sqrt(fmax(0, du * dv - l * l)));
		}
	l = hypot(hypot(size[0][1] - size[0][0], size[1][1] - size[1][0]), size[2][1] - size[2][0]);
	C.tol = desc->tolerance > 0 ? (double)desc->tolerance : 1e-4 * l, C.wrap[0] = C.wrap[1] = 1;
	for (i = 0; i <= n; i++)
		for (k = 0; k < 2; k++)
		{
			double const *a = at[k ? i * (n + 1) : i].x, *b = at[k ? i * (n + 1) + n : n * (n + 1) + i].x;
			C.wrap[k] &= hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]) <= SI_SAME * l;
		}
	/* a side of the domain that is one point: its edges */
	for (t = 0; t < 4; t++)
	{
		double const* a = at[t == 1 ? n * (n + 1) : t == 3 ? n : 0].x;
		int one = 1;
		for (i = 0; i <= n; i++)
		{
			double const* b = at[t < 2 ? (t ? n * (n + 1) : 0) + i : i * (n + 1) + (t == 3 ? n : 0)].x;
			one &= hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]) <= SI_SAME * l;
		}
		for (i = 0; one && i < n; i++)
			pole[t < 2 ? n * (n + 1) + (t ? n * n : 0) + i : i * (n + 1) + (t == 3 ? n : 0)] = (unsigned char)(t + 1);
	}
	for (i = 0; i <= n; i++)
		for (j = 0; j <= n; j++)
			f[i * (n + 1) + j] = si_value(&C, at[(C.wrap[0] ? i % n : i) * (n + 1) + (C.wrap[1] ? j % n : j)].uv, NULL);
	/* each cell's four triangles: two of three edges crossed, or none. Edge numbers: (i, j) to (i + 1, j) is i (n + 1) + j,
	   (i, j) to (i, j + 1) n (n + 1) + i n + j, corner c to the middle 2 n (n + 1) + 4 cell + c; a seam's are one */
	for (i = 0; i < n; i++)
		for (j = 0; j < n; j++)
		{
			unsigned int cell = i * n + j, node[5], edge[8], i1 = C.wrap[0] && i + 1 == n ? 0 : i + 1, j1 = C.wrap[1] && j + 1 == n ? 0 : j + 1;
			double uv[5][2], v[5];
			node[0] = i * (n + 1) + j, node[1] = node[0] + n + 1, node[2] = node[1] + 1, node[3] = node[0] + 1, node[4] = (n + 1) * (n + 1) + cell;
			uv[0][0] = uv[3][0] = C.lo[0] + i * C.cell[0], uv[1][0] = uv[2][0] = C.lo[0] + (i + 1) * C.cell[0];
			uv[0][1] = uv[1][1] = C.lo[1] + j * C.cell[1], uv[2][1] = uv[3][1] = C.lo[1] + (j + 1) * C.cell[1];
			uv[4][0] = C.lo[0] + (i + 0.5) * C.cell[0], uv[4][1] = C.lo[1] + (j + 0.5) * C.cell[1];
			f[node[4]] = si_value(&C, uv[4], NULL);
			for (k = 0; k < 5; k++)
				v[k] = f[node[k]];
			edge[0] = i * (n + 1) + j, edge[1] = n * (n + 1) + i1 * n + j, edge[2] = i * (n + 1) + j1, edge[3] = n * (n + 1) + i * n + j;
			for (k = 0; k < 4; k++)
				edge[4 + k] = 2 * n * (n + 1) + 4 * cell + k;
			for (k = 0; k < 8; k++)
			{
				/* (an edge two cells share is solved for once, from its lower end) */
				unsigned int a = k < 4 ? (k == 2 ? 3 : k == 3 ? 0 : k) : k - 4, b = k < 4 ? (k == 0 ? 1 : k == 1 ? 2 : k == 2 ? 2 : 3) : 4;
				if ((v[a] >= 0) != (v[b] >= 0) && !done[edge[k]])
					si_root(at + edge[k], &C, uv[a], v[a], uv[b], v[b]), done[edge[k]] = 1;
			}
			for (k = 0; k < 4; k++)
			{
				unsigned int tri[3], cut[2], m = 0;
				tri[0] = edge[k], tri[1] = edge[4 + (k + 1) % 4], tri[2] = edge[4 + k];
				if ((v[k] >= 0) != (v[(k + 1) % 4] >= 0))
					cut[m++] = tri[0];
				if ((v[(k + 1) % 4] >= 0) != (v[4] >= 0))
					cut[m++] = tri[1];
				if ((v[4] >= 0) != (v[k] >= 0) && m < 2)
					cut[m++] = tri[2];
				for (t = 0; m == 2 && t < 2; t++)
					link[2 * (size_t)cut[t] + (link[2 * (size_t)cut[t]] != SI_NONE)] = cut[1 - t];
			}
		}
	if (C.bad)
	{
		st = QAWS_STATUS_NUMERICAL_FAILURE;
		goto done;
	}
	/* two lines that end at a pole are one */
	for (t = 1; t < 5; t++)
	{
		unsigned int a[2] = { SI_NONE, SI_NONE }, m = 0;
		for (e = 0; e < 2 * n * (n + 1); e++)
			if (pole[e] == t && link[2 * (size_t)e] != SI_NONE && link[2 * (size_t)e + 1] == SI_NONE)
				a[m < 2 ? m : 0] = e, m++;
		if (m == 2)
			link[2 * (size_t)a[0] + 1] = a[1], link[2 * (size_t)a[1] + 1] = a[0];
	}
	/* open lines from their ends, then closed ones */
	memset(done, 0, count);
	for (pass = 0; pass < 2; pass++)
		for (e = 0; e < count; e++)
		{
			unsigned int was = SI_NONE, now = e, next;
			si_point p, q;
			int closed = 0;
			if (done[e] || link[2 * (size_t)e] == SI_NONE || (!pass && link[2 * (size_t)e + 1] != SI_NONE))
				continue;
			C.count = 0, p = at[e];
			if (!si_push(&C, &p))
				goto done;
			for (done[e] = 1;; was = now, now = next)
			{
				next = link[2 * (size_t)now] != was || was == SI_NONE ? link[2 * (size_t)now] : link[2 * (size_t)now + 1];
				if (next == SI_NONE || (done[next] && next != e))
					break;
				q = at[next];
				for (k = 0; k < 2; k++)
					if (C.wrap[k] && !(pole[now] && pole[now] == pole[next]))
						q.uv[k] += C.len[k] * floor((p.uv[k] - q.uv[k]) / C.len[k] + 0.5);
				if (!(pole[now] && pole[now] == pole[next] ? si_push(&C, &q) : si_refine(&C, &p, &q, 0)))
					goto done;
				p = q, done[next] = 1;
				if (next == e)
				{
					closed = 1;
					break;
				}
			}
			if (C.count > 1 && !si_write(&C, closed))
				goto done;
		}
	if (C.bad)
	{
		st = QAWS_STATUS_NUMERICAL_FAILURE;
		goto done;
	}
	*out = C.out, C.out = NULL, st = QAWS_STATUS_OK;
done:
	qaws_surface_silhouette_destroy(C.out);
	qaws_internal_free(f), qaws_internal_free(at), qaws_internal_free(link), qaws_internal_free(pole), qaws_internal_free(done), qaws_internal_free(C.line);
	return st;
}

void qaws_surface_silhouette_destroy(qaws_surface_silhouette* S)
{
	if (!S)
		return;
	qaws_internal_free(S->p), qaws_internal_free(S->off), qaws_internal_free(S->closed), qaws_internal_free(S);
}

qaws_status qaws_surface_silhouette_get_counts(unsigned int* out_lines, unsigned int* out_points, qaws_surface_silhouette const* S)
{
	if (!S)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_lines)
		*out_lines = S->lines;
	if (out_points)
		*out_points = S->points;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_silhouette_get_lines(qaws_surface_silhouette_point* out_points, unsigned int* out_offsets, unsigned char* out_closed,
	qaws_surface_silhouette const* S)
{
	if (!S)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_points && S->points)
		memcpy(out_points, S->p, sizeof *out_points * S->points);
	if (out_offsets)
		memcpy(out_offsets, S->off, sizeof *out_offsets * ((size_t)S->lines + 1));
	if (out_closed && S->lines)
		memcpy(out_closed, S->closed, S->lines);
	return QAWS_STATUS_OK;
}
