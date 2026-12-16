/*
 * Slits in crossing panels and nesting (qaws_fabricate.h).
 */

#include "qaws_platform.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_flatten.h"
#include "internal/qaws_internal_progress.h"
#include "internal/qaws_internal_wide.h"
#include "qaws_fabricate.h"
#include "qaws_curve.h"
#include "qaws_offset.h"
#include "qaws_clip_int.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int fb_grow(void** p, unsigned int* cap, size_t need, size_t size)
{
	unsigned int c = need > *cap ? qaws_internal_grow(*cap, need, 16) : *cap;
	void* q;
	if (c == *cap)
		return c >= need;
	if (!c || !(q = qaws_internal_realloc(*p, qaws_internal_mul2(c, size))))
		return 0;
	*p = q, *cap = c;
	return 1;
}

static int fb_bad(double v)
{
	return !isfinite(v) || v < 0;
}

/* ---- regions on a grid ------------------------------------------------------------------------------------------ */

/* a region on the integer grid: simple paths, outer ones counter-clockwise, holes clockwise */
typedef struct fn_region
{
	int64_t* p;
	unsigned int *off, n;
	unsigned char* hole;
	int64_t lo[2], hi[2];
	double grow;                        /* how far its curves may pass its sides */
} fn_region;

static void fn_free(fn_region* R)
{
	qaws_internal_free(R->p), qaws_internal_free(R->off), qaws_internal_free(R->hole), memset(R, 0, sizeof *R);
}

/* a result's paths after those R has */
static int fn_take(fn_region* R, qaws_clip_int_result const* r)
{
	unsigned int i, k, n = qaws_clip_int_result_get_path_count(r), c;
	int64_t const* p;
	size_t total = R->n ? R->off[R->n] : 0;
	void* q;
	for (i = 0; i < n; i++)
		qaws_clip_int_result_get_path(&p, &c, r, i), total += c;
	if (total > 0x3FFFFFFFu)
		return 0;
	if ((q = qaws_internal_realloc(R->p, 2 * sizeof(int64_t) * (total + 1))) != NULL)
		R->p = (int64_t*)q;
	if (!q || !(q = qaws_internal_realloc(R->off, sizeof(unsigned int) * ((size_t)R->n + n + 1))))
		return 0;
	R->off = (unsigned int*)q;
	if (!(q = qaws_internal_realloc(R->hole, (size_t)R->n + n + 1)))
		return 0;
	R->hole = (unsigned char*)q;
	if (!R->n)
		R->off[0] = 0, R->lo[0] = R->lo[1] = INT64_MAX, R->hi[0] = R->hi[1] = INT64_MIN;
	for (i = 0; i < n; i++, R->n++)
	{
		qaws_clip_int_result_get_path(&p, &c, r, i), memcpy(R->p + 2 * (size_t)R->off[R->n], p, 2 * sizeof(int64_t) * c);
		R->off[R->n + 1] = R->off[R->n] + c, R->hole[R->n] = (unsigned char)qaws_clip_int_result_is_hole(r, i);
		for (k = 0; k < 2 * c; k++)
			R->lo[k % 2] = p[k] < R->lo[k % 2] ? p[k] : R->lo[k % 2], R->hi[k % 2] = p[k] > R->hi[k % 2] ? p[k] : R->hi[k % 2];
	}
	return 1;
}

static double fn_area(fn_region const* R)
{
	double s = 0;
	unsigned int i;
	for (i = 0; i < R->n; i++)
		s += 0.5 * qaws_path_int_area2(R->p + 2 * (size_t)R->off[i], R->off[i + 1] - R->off[i]);
	return s;
}

/* the shape turned, its curves flattened, on the grid */
static qaws_status fn_shape(fn_region* R, qaws_nest_shape const* S, double angle, double unit, double flat)
{
	qaws_flat_seg* g = NULL;
	qaws_path_int* path = (qaws_path_int*)qaws_internal_malloc(sizeof *path * ((size_t)S->path_count + 1));
	unsigned int n = 0, cap = 0, i, k, *from = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * ((size_t)S->path_count + 1));
	int64_t* p = NULL;
	double c = cos(angle), s = sin(angle), dev = 0;
	qaws_clip_int_desc cd;
	qaws_clip_int_result* r = NULL;
	qaws_status st = path && from ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; st == QAWS_STATUS_OK && i < S->path_count; i++)
		for (from[i] = n, k = 0; k < S->paths[i].curve_count && st == QAWS_STATUS_OK; k++)
			st = qaws_internal_flatten_curve(&g, &n, &cap, S->paths[i].curves[k], 2, (qaws_scalar)flat, 0);
	if (st == QAWS_STATUS_OK && !(p = (int64_t*)qaws_internal_malloc(2 * sizeof(int64_t) * ((size_t)n + 1))))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st == QAWS_STATUS_OK)
	{
		for (i = 0; i < n; i++)
		{
			double x = (double)g[i].p0[0], y = (double)g[i].p0[1];
			p[2 * (size_t)i] = (int64_t)floor((c * x - s * y) * unit + 0.5), p[2 * (size_t)i + 1] = (int64_t)floor((s * x + c * y) * unit + 0.5);
			dev = fmax(dev, (double)g[i].r);
		}
		for (i = 0; i < S->path_count; i++)
			path[i].points = p + 2 * (size_t)from[i], path[i].point_count = (i + 1 < S->path_count ? from[i + 1] : n) - from[i];
		memset(&cd, 0, sizeof cd), cd.subjects = path, cd.subject_count = S->path_count, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = S->fill_rule;
		st = qaws_clip_int_execute(&r, &cd);
	}
	if (st == QAWS_STATUS_OK && !fn_take(R, r))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	R->grow = dev * unit;
	qaws_clip_int_result_destroy(r), qaws_internal_free(path), qaws_internal_free(from), qaws_internal_free(p), qaws_internal_free(g);
	return st;
}

/* ---- slits ------------------------------------------------------------------------------------------------------ */

#define FS_FLAT 1e-5                    /* of a panel: how far its sides flattened may be from its curves, where its stretches are looked for */

typedef struct fs_panel
{
	double o[3], x[3], y[3], n[3], mid[2], reach;   /* its frame; the middle of its region's box and how far that goes */
	fn_region region;                   /* its curves flattened, on a grid of `unit` steps in 1 */
	double unit;
	qaws_scalar* rect;                  /* 8 a slit */
	unsigned int count, cap;
} fs_panel;

typedef struct fs_spans
{
	double* s;                          /* 2 each, in order */
	double* cut;                        /* 5 each: where it is cut (HUGE_VAL not); from and to where it goes right across the strip, lowest and highest */
	double* edge;                       /* 2 each: the region's sides in the strip, along it */
	int64_t* p;
	qaws_path_int* path;
	unsigned int n, cap, ccap, ecap, pcap, pathcap;
} fs_spans;

static double fs_dot(double const* a, double const* b)
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void fs_cross(double* o, double const* a, double const* b)
{
	o[0] = a[1] * b[2] - a[2] * b[1], o[1] = a[2] * b[0] - a[0] * b[2], o[2] = a[0] * b[1] - a[1] * b[0];
}

static int fs_unit(double* a)
{
	double m = fmax(fabs(a[0]), fmax(fabs(a[1]), fabs(a[2]))), l;
	if (!(m > 0) || !isfinite(m))
		return 0;
	a[0] /= m, a[1] /= m, a[2] /= m, l = sqrt(fs_dot(a, a));
	a[0] /= l, a[1] /= l, a[2] /= l;
	return 1;
}

static int fs_cmp(void const* a, void const* b)
{
	double const *p = (double const*)a, *q = (double const*)b;
	return p[0] < q[0] ? -1 : p[0] > q[0];
}

/* the stretches of the line p + s d (d unit) where the panel's region comes within w / 2 of it: its pieces in that strip, those side
   by side as one */
static qaws_status fs_inside(fs_spans* S, fs_panel const* F, double const* p, double const* d, double w)
{
	fn_region const* R = &F->region;
	double c = (F->mid[0] - p[0]) * d[0] + (F->mid[1] - p[1]) * d[1], lo = HUGE_VAL, hi = -HUGE_VAL;
	int64_t b[8];
	qaws_path_int box;
	qaws_clip_int_desc cd;
	qaws_clip_int_result* r = NULL;
	qaws_status st;
	unsigned int i, k, m, e = 0;
	S->n = 0;
	if (!R->n || fabs((F->mid[0] - p[0]) * d[1] - (F->mid[1] - p[1]) * d[0]) > F->reach + 0.5 * w)
		return QAWS_STATUS_OK;
	if (!fb_grow((void**)&S->p, &S->pcap, R->off[R->n], 2 * sizeof(int64_t)) || !fb_grow((void**)&S->path, &S->pathcap, R->n, sizeof *S->path))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* across the line, then along it */
	for (i = 0; i < R->off[R->n]; i++)
	{
		double x = (double)R->p[2 * (size_t)i] - p[0] * F->unit, y = (double)R->p[2 * (size_t)i + 1] - p[1] * F->unit, at = y * d[0] - x * d[1];
		S->p[2 * (size_t)i] = (int64_t)floor(at + 0.5), S->p[2 * (size_t)i + 1] = (int64_t)floor(x * d[0] + y * d[1] - c * F->unit + 0.5);
		lo = fmin(lo, at), hi = fmax(hi, at);
	}
	w *= 0.5 * F->unit;
	if (lo >= w || hi <= -w)
		return QAWS_STATUS_OK;
	for (i = 0; i < R->n; i++)
		S->path[i].points = S->p + 2 * (size_t)R->off[i], S->path[i].point_count = R->off[i + 1] - R->off[i];
	b[0] = b[6] = (int64_t)floor(fmax(-w, lo - 2) + 0.5), b[2] = b[4] = (int64_t)floor(fmin(w, hi + 2) + 0.5), b[5] = b[7] = (int64_t)(1.1 * F->reach * F->unit) + 2, b[1] = b[3] = -b[5];
	box.points = b, box.point_count = 4;
	memset(&cd, 0, sizeof cd), cd.subjects = S->path, cd.subject_count = R->n, cd.clips = &box, cd.clip_count = 1, cd.clip_type = QAWS_CLIP_INTERSECTION, cd.fill_rule = QAWS_FILL_NON_ZERO;
	if ((st = qaws_clip_int_execute(&r, &cd)) != QAWS_STATUS_OK)
		return st;
	m = qaws_clip_int_result_get_path_count(r);
	if (!fb_grow((void**)&S->s, &S->cap, m, 2 * sizeof(double)) || !fb_grow((void**)&S->cut, &S->ccap, m, 5 * sizeof(double)))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < m && st == QAWS_STATUS_OK; i++)
	{
		int64_t const* q;
		unsigned int n;
		qaws_clip_int_result_get_path(&q, &n, r, i), lo = HUGE_VAL, hi = -HUGE_VAL;
		if (!fb_grow((void**)&S->edge, &S->ecap, (size_t)e + n, 2 * sizeof(double)))
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; k < n && st == QAWS_STATUS_OK; k++)
		{
			int64_t const *g = q + 2 * (size_t)k, *o = q + 2 * (size_t)((k + 1) % n);
			if (g[0] != o[0] || (g[0] != b[0] && g[0] != b[2]))
				S->edge[2 * (size_t)e] = (double)(g[1] < o[1] ? g[1] : o[1]) / F->unit + c, S->edge[2 * (size_t)e++ + 1] = (double)(g[1] > o[1] ? g[1] : o[1]) / F->unit + c;
		}
		if (qaws_clip_int_result_is_hole(r, i))
			continue;
		for (k = 0; k < n; k++)
			lo = fmin(lo, (double)q[2 * (size_t)k + 1]), hi = fmax(hi, (double)q[2 * (size_t)k + 1]);
		S->s[2 * (size_t)S->n] = lo / F->unit + c, S->s[2 * (size_t)S->n + 1] = hi / F->unit + c, S->n++;
	}
	qaws_clip_int_result_destroy(r);
	if (S->n)
		qsort(S->s, S->n, 2 * sizeof(double), fs_cmp);
	for (i = k = 0; i < S->n; i++)
		if (k && S->s[2 * (size_t)i] <= S->s[2 * (size_t)k - 1] + 1e-6 * F->reach)
			S->s[2 * (size_t)k - 1] = fmax(S->s[2 * (size_t)k - 1], S->s[2 * (size_t)i + 1]);
		else
			S->s[2 * (size_t)k] = S->s[2 * (size_t)i], S->s[2 * (size_t)k + 1] = S->s[2 * (size_t)i + 1], k++;
	S->n = k;
	/* (where none of its sides is, the region goes right across) */
	if (e)
		qsort(S->edge, e, 2 * sizeof(double), fs_cmp);
	for (i = k = 0; i < S->n; i++)
	{
		double *t = S->cut + 5 * (size_t)i, at = S->s[2 * (size_t)i];
		for (t[0] = HUGE_VAL, t[1] = t[2] = HUGE_VAL, t[3] = t[4] = -HUGE_VAL; k <= e; k++)
		{
			double next = k < e ? fmin(S->edge[2 * (size_t)k], S->s[2 * (size_t)i + 1]) : S->s[2 * (size_t)i + 1];
			if (next - at > 0.2 * w / F->unit)
			{
				if (t[1] == HUGE_VAL)
					t[1] = at, t[2] = next;
				t[3] = at, t[4] = next;
			}
			if (k == e || S->edge[2 * (size_t)k] > S->s[2 * (size_t)i + 1])
				break;
			at = fmax(at, S->edge[2 * (size_t)k + 1]);
		}
	}
	return st;
}

/* a slit w wide about the line from s to the end of its stretch, up (way 1) or down (-1) it, and past the border */
static int fs_slit(fs_panel* F, double const* p, double const* d, double s, double end, double w, int way)
{
	double out = end + way * (0.01 * w + 2 * FS_FLAT * F->reach);
	qaws_scalar* r;
	unsigned int k;
	if (!fb_grow((void**)&F->rect, &F->cap, (size_t)F->count + 1, 8 * sizeof(qaws_scalar)))
		return 0;
	r = F->rect + 8 * (size_t)F->count++;
	for (k = 0; k < 4; k++)
	{
		/* counter-clockwise */
		double a = (k == 1 || k == 2) == (way > 0) ? out : s, b = k < 2 ? -0.5 * w : 0.5 * w;
		r[2 * k] = (qaws_scalar)(p[0] + a * d[0] - b * d[1]), r[2 * k + 1] = (qaws_scalar)(p[1] + a * d[1] + b * d[0]);
	}
	return 1;
}

/* a result less its scraps: pieces (with what is in them: nothing, at that size) under `least` in area */
static qaws_status fs_tidy(qaws_clip_result** r, double least)
{
	unsigned int i, k, n = qaws_clip_result_get_path_count(*r);
	qaws_path_2d* p = (qaws_path_2d*)qaws_internal_malloc(sizeof *p * ((size_t)n + 1));
	qaws_clip_result* o = NULL;
	qaws_clip_desc cd;
	qaws_status st = p ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = k = 0; i < n && st == QAWS_STATUS_OK; i++)
	{
		qaws_scalar a = 0;
		if ((st = qaws_clip_result_get_path(&p[k], *r, i)) == QAWS_STATUS_OK && (st = qaws_path_compute_area_2d(&a, &p[k])) == QAWS_STATUS_OK)
			k += qaws_clip_result_is_hole(*r, i) || fabs((double)a) >= least;
	}
	if (st == QAWS_STATUS_OK && k < n)
	{
		memset(&cd, 0, sizeof cd), cd.subjects = p, cd.subject_count = k, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
		if ((st = qaws_clip_execute(&o, &cd)) == QAWS_STATUS_OK)
			qaws_clip_result_destroy(*r), *r = o;
	}
	qaws_internal_free(p);
	return st;
}

/* the region less its slits; those made one first, so that any fill rule reads them right */
static qaws_status fs_cut(qaws_clip_result** out, unsigned int* apart, qaws_panel const* P, fs_panel const* F)
{
	qaws_curve** c = (qaws_curve**)qaws_internal_zalloc((size_t)F->count + 1, sizeof *c);
	qaws_path_2d* q = (qaws_path_2d*)qaws_internal_malloc(sizeof *q * ((size_t)F->count + 1));
	qaws_clip_result* one = NULL;
	qaws_clip_desc cd;
	qaws_status st = c && q ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	unsigned int i, n = 0;
	for (i = 0; st == QAWS_STATUS_OK && i < F->count; i++)
		if ((st = qaws_curve_create_polyline_2d(&c[i], F->rect + 8 * (size_t)i, 4, 1)) == QAWS_STATUS_OK)
			q[i].curves = (qaws_curve const* const*)&c[i], q[i].curve_count = 1, q[i].closed = 1;
	if (st == QAWS_STATUS_OK && F->count)
	{
		memset(&cd, 0, sizeof cd), cd.subjects = q, cd.subject_count = F->count, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
		st = qaws_clip_execute(&one, &cd);
		n = st == QAWS_STATUS_OK ? qaws_clip_result_get_path_count(one) : 0;
	}
	if (st == QAWS_STATUS_OK && n > F->count)
	{
		qaws_internal_free(q);
		if (!(q = (qaws_path_2d*)qaws_internal_malloc(sizeof *q * (size_t)n)))
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (i = 0; st == QAWS_STATUS_OK && i < n; i++)
		st = qaws_clip_result_get_path(&q[i], one, i);
	if (st == QAWS_STATUS_OK)
	{
		memset(&cd, 0, sizeof cd), cd.subjects = P->paths, cd.subject_count = P->path_count, cd.clips = q, cd.clip_count = n;
		cd.clip_type = n ? QAWS_CLIP_DIFFERENCE : QAWS_CLIP_UNION, cd.fill_rule = P->fill_rule;
		st = qaws_clip_execute(out, &cd);
	}
	if (st == QAWS_STATUS_OK && n)
		st = fs_tidy(out, 0.01 * (double)P->thickness * (double)P->thickness);
	if (st == QAWS_STATUS_OK)
	{
		unsigned int had = 0, has = 0;
		for (i = 0; i < F->region.n; i++)
			had += !F->region.hole[i];
		for (i = 0; i < qaws_clip_result_get_path_count(*out); i++)
			has += !qaws_clip_result_is_hole(*out, i);
		*apart += has > had;
	}
	qaws_clip_result_destroy(one);
	for (i = 0; c && i < F->count; i++)
		qaws_curve_destroy(c[i]);
	qaws_internal_free(c), qaws_internal_free(q);
	return st;
}

qaws_status qaws_panels_cut_slits(qaws_clip_result** out, qaws_slit_report* report, qaws_panel const* panels, unsigned int count, qaws_slit_desc const* desc)
{
	fs_panel* F;
	fs_spans A = { 0 }, B = { 0 };
	double dir[3];
	unsigned int i, j, k, a, b, joints = 0, blocked = 0, apart = 0;
	qaws_slit_desc zero;
	qaws_status st = QAWS_STATUS_OK;
	if (!desc)
		memset(&zero, 0, sizeof zero), desc = &zero;
	dir[0] = (double)desc->direction.x, dir[1] = (double)desc->direction.y, dir[2] = (double)desc->direction.z;
	if (!out || (count && !panels) || fb_bad((double)desc->clearance) || fb_bad((double)desc->gap) || fb_bad((double)desc->min_length) || !isfinite(dir[0] + dir[1] + dir[2]))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < count; i++)
		out[i] = NULL;
	fs_unit(dir);
	if (!(F = (fs_panel*)qaws_internal_zalloc((size_t)count + 1, sizeof *F)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
	{
		qaws_panel const* P = &panels[i];
		double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL };
		st = QAWS_STATUS_INVALID_ARGUMENT;
		F[i].o[0] = (double)P->origin.x, F[i].o[1] = (double)P->origin.y, F[i].o[2] = (double)P->origin.z;
		F[i].x[0] = (double)P->x_axis.x, F[i].x[1] = (double)P->x_axis.y, F[i].x[2] = (double)P->x_axis.z;
		F[i].y[0] = (double)P->y_axis.x, F[i].y[1] = (double)P->y_axis.y, F[i].y[2] = (double)P->y_axis.z;
		if (!P->paths || !P->path_count || !(P->thickness > 0) || !isfinite((double)P->thickness) || !isfinite(F[i].o[0] + F[i].o[1] + F[i].o[2]) || !fs_unit(F[i].x) || !fs_unit(F[i].y))
			break;
		fs_cross(F[i].n, F[i].x, F[i].y);
		if (!(fs_dot(F[i].n, F[i].n) > 1e-12) || !fs_unit(F[i].n))
			break;
		fs_cross(F[i].y, F[i].n, F[i].x);
		for (k = 0; k < P->path_count; k++)
		{
			qaws_vec2 l, h;
			if ((st = qaws_path_compute_bounds_2d(&l, &h, &P->paths[k])) != QAWS_STATUS_OK)
				break;
			lo[0] = fmin(lo[0], (double)l.x), lo[1] = fmin(lo[1], (double)l.y), hi[0] = fmax(hi[0], (double)h.x), hi[1] = fmax(hi[1], (double)h.y);
		}
		if (st != QAWS_STATUS_OK)
			break;
		F[i].reach = 0.5 * hypot(hi[0] - lo[0], hi[1] - lo[1]), F[i].mid[0] = 0.5 * (lo[0] + hi[0]), F[i].mid[1] = 0.5 * (lo[1] + hi[1]);
		{
			double span = fmax(hypot(F[i].mid[0], F[i].mid[1]) + F[i].reach, 1e-300);
			qaws_nest_shape shape;
			memset(&shape, 0, sizeof shape), shape.paths = P->paths, shape.path_count = P->path_count, shape.fill_rule = P->fill_rule;
			F[i].unit = ldexp(1.0, 40 - (int)ceil(log2(span)));
			if (F[i].reach > 0)
				st = fn_shape(&F[i].region, &shape, 0, F[i].unit, FS_FLAT * F[i].reach);
		}
	}
	for (i = 0; i < count; i++)
		for (j = i + 1; j < count && st == QAWS_STATUS_OK; j++)
		{
			fs_panel* f[2] = { &F[i], &F[j] };
			double u[3], at[3], p[2][2], d[2][2], w[2], s, c, ca, cb, along, least, top = -HUGE_VAL, low = HUGE_VAL;
			fs_cross(u, f[0]->n, f[1]->n), s = sqrt(fs_dot(u, u)), c = fs_dot(f[0]->n, f[1]->n);
			if (s < 1e-6)
				continue;
			u[0] /= s, u[1] /= s, u[2] /= s, along = fs_dot(u, dir);
			for (k = 3; k-- > 0 && fabs(along) < 1e-6;)
				along = u[k];
			if (along < 0)
				u[0] = -u[0], u[1] = -u[1], u[2] = -u[2];
			/* a point of both planes */
			ca = fs_dot(f[0]->n, f[0]->o), cb = fs_dot(f[1]->n, f[1]->o);
			for (k = 0; k < 3; k++)
				at[k] = ((ca - cb * c) * f[0]->n[k] + (cb - ca * c) * f[1]->n[k]) / (s * s);
			for (a = 0; a < 2; a++)
			{
				double e[3] = { at[0] - f[a]->o[0], at[1] - f[a]->o[1], at[2] - f[a]->o[2] };
				p[a][0] = fs_dot(e, f[a]->x), p[a][1] = fs_dot(e, f[a]->y), d[a][0] = fs_dot(u, f[a]->x), d[a][1] = fs_dot(u, f[a]->y);
				w[a] = ((double)panels[a ? i : j].thickness + (double)panels[a ? j : i].thickness * fabs(c)) / s + (double)desc->clearance;
			}
			least = fmax((double)desc->min_length, 1e-6 * fmax(f[0]->reach, f[1]->reach));
			if ((st = fs_inside(&A, f[0], p[0], d[0], w[0])) != QAWS_STATUS_OK || (st = fs_inside(&B, f[1], p[1], d[1], w[1])) != QAWS_STATUS_OK)
				break;
			/* up the line: a stretch of the first is cut from the lowest it shares, one of the second from the highest, and that clears the
			   others on it */
			for (a = b = 0; a < A.n && b < B.n;)
			{
				double *q = A.s + 2 * (size_t)a, *t = B.s + 2 * (size_t)b, l = fmax(q[0], t[0]), h = fmin(q[1], t[1]);
				if (h - l >= least)
				{
					double const *u0 = A.cut + 5 * (size_t)a, *u1 = B.cut + 5 * (size_t)b, from = fmax(u0[3], u1[1]), to = fmin(u0[4], u1[2]);
					joints++;
					/* (a limb beside the strip hangs on where the panel goes right across it: the first is to keep some of its highest such place,
					   the second of its lowest) */
					if (fmax(l, from) < fmin(h, to))
						l = fmax(l, from), h = fmin(h, to);
					else if (fmax(l, u0[3]) < fmin(h, u1[2]))
						l = fmax(l, u0[3]), h = fmin(h, u1[2]);
					/* (not both: the one with the longer place) */
					else if (fmax(l, u0[3]) < fmin(h, u0[4]) && u0[4] - u0[3] >= u1[2] - u1[1])
						l = fmax(l, u0[3]), h = fmin(h, u0[4]);
					else if (fmax(l, u1[1]) < fmin(h, u1[2]))
						l = fmax(l, u1[1]), h = fmin(h, u1[2]);
					if (A.cut[5 * (size_t)a] == HUGE_VAL && !(q[1] < t[1] && a + 1 < A.n && fmin(q[3], t[1]) - fmax(q[2], t[0]) >= least))
						A.cut[5 * (size_t)a] = 0.5 * (l + h - (double)desc->gap), B.cut[5 * (size_t)b] = 0.5 * (l + h + (double)desc->gap);
				}
				if (q[1] < t[1])
					a++;
				else
					b++;
			}
			for (a = 0; a < A.n && st == QAWS_STATUS_OK; a++)
			{
				if (A.cut[5 * (size_t)a] != HUGE_VAL && !fs_slit(f[0], p[0], d[0], A.cut[5 * (size_t)a], A.s[2 * (size_t)a + 1], w[0], 1))
					st = QAWS_STATUS_ALLOCATION_FAILURE;
				top = fmax(top, fmin(A.cut[5 * (size_t)a], A.s[2 * (size_t)a + 1]));
			}
			for (b = 0; b < B.n && st == QAWS_STATUS_OK; b++)
			{
				if (B.cut[5 * (size_t)b] != HUGE_VAL && !fs_slit(f[1], p[1], d[1], B.cut[5 * (size_t)b], B.s[2 * (size_t)b], w[1], -1))
					st = QAWS_STATUS_ALLOCATION_FAILURE;
				low = fmin(low, B.cut[5 * (size_t)b] != HUGE_VAL ? fmax(B.cut[5 * (size_t)b], B.s[2 * (size_t)b]) : B.s[2 * (size_t)b]);
			}
			blocked += low < top - least;
		}
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		st = fs_cut(&out[i], &apart, &panels[i], &F[i]);
	for (i = 0; i < count; i++)
	{
		if (st != QAWS_STATUS_OK)
			qaws_clip_result_destroy(out[i]), out[i] = NULL;
		qaws_internal_free(F[i].rect), fn_free(&F[i].region);
	}
	qaws_internal_free(F), qaws_internal_free(A.s), qaws_internal_free(A.cut), qaws_internal_free(A.edge), qaws_internal_free(A.p), qaws_internal_free(A.path);
	qaws_internal_free(B.s), qaws_internal_free(B.cut), qaws_internal_free(B.edge), qaws_internal_free(B.p), qaws_internal_free(B.path);
	if (st == QAWS_STATUS_OK && report)
		report->joints = joints, report->blocked = blocked, report->cut_apart = apart;
	return st;
}

/* ---- nesting ---------------------------------------------------------------------------------------------------- */

#if QAWS_SCALAR_IS_FLOAT
#define FN_SLACK 2e-6                   /* of the sheets' size: how much parts may overlap, so one with nothing to spare fits */
#else
#define FN_SLACK 1e-7
#endif

typedef struct fn_ctx
{
	double unit, slack, spacing, margin;   /* grid steps in 1; the rest in grid steps */
	unsigned int parts, turns;
	fn_region *part, *shut, *solid;     /* parts x turns; those with their gaps closed; those, then per sheet what it is not, each less
	                                       the slack, so that a slot just as wide as a part still has a place for it */
	fn_region** fit;                    /* (parts x turns + sheets) x (parts x turns): where a part's origin may not be */
	double *area, *low;                 /* per part, then per sheet; per sheet its lowest point */
	int64_t* box;                       /* 4 per sheet */
	qaws_path_int* clip;
	int64_t* shifted;
	unsigned int cap, scap;
} fn_ctx;

typedef struct fn_place
{
	unsigned int piece, part, turn, sheet;   /* sheet: of all copies */
	int64_t at[2];
} fn_place;

/* a region's points dropped where its border stays within eps of them, which its `grow` then allows for */
static qaws_status fn_thin(fn_region* R, double eps)
{
	unsigned int i, j, k, m, n, total = R->n ? R->off[R->n] : 0, at = 0;
	int64_t* v = (int64_t*)qaws_internal_malloc(2 * sizeof(int64_t) * ((size_t)total + 1));
	qaws_path_int* path = (qaws_path_int*)qaws_internal_malloc(sizeof *path * ((size_t)R->n + 1));
	fn_region o = { 0 };
	qaws_clip_int_desc cd;
	qaws_clip_int_result* r = NULL;
	qaws_status st = v && path ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	double worst = 0;
	for (i = 0; i < R->n && st == QAWS_STATUS_OK; i++)
	{
		int64_t const* p = R->p + 2 * (size_t)R->off[i];
		unsigned int from = at, low = 0, last;
		double dev = 0;
		n = R->off[i + 1] - R->off[i];
		for (k = 1; k < n; k++)
			if (p[2 * (size_t)k] < p[2 * (size_t)low] || (p[2 * (size_t)k] == p[2 * (size_t)low] && p[2 * (size_t)k + 1] < p[2 * (size_t)low + 1]))
				low = k;
		for (last = 0; last < n;)
		{
			int64_t const* a = p + 2 * (size_t)((low + last) % n);
			double here = 0;
			v[2 * (size_t)at] = a[0], v[2 * (size_t)at++ + 1] = a[1];
			for (j = last + 1; j < n; j++)
			{
				/* (on to j + 1, if all between keep near) */
				int64_t const* b = p + 2 * (size_t)((low + j + 1) % n);
				double ux = (double)(b[0] - a[0]), uy = (double)(b[1] - a[1]), l = ux * ux + uy * uy, off2 = 0;
				for (m = last + 1; m <= j && off2 <= eps * eps; m++)
				{
					int64_t const* q = p + 2 * (size_t)((low + m) % n);
					double x = (double)(q[0] - a[0]), y = (double)(q[1] - a[1]), t = l > 0 ? fmin(fmax((x * ux + y * uy) / l, 0), 1) : 0;
					x -= t * ux, y -= t * uy, off2 = fmax(off2, x * x + y * y);
				}
				if (off2 > eps * eps)
					break;
				here = off2;
			}
			dev = fmax(dev, here), last = j;
		}
		if (at - from < 3)
			memcpy(v + 2 * (size_t)from, p, 2 * sizeof(int64_t) * n), at = from + n, dev = 0;
		path[i].points = v + 2 * (size_t)from, path[i].point_count = at - from, worst = fmax(worst, dev);
	}
	if (st == QAWS_STATUS_OK && at < total)
	{
		memset(&cd, 0, sizeof cd), cd.subjects = path, cd.subject_count = R->n, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
		if ((st = qaws_clip_int_execute(&r, &cd)) == QAWS_STATUS_OK && !fn_take(&o, r))
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		qaws_clip_int_result_destroy(r), o.grow = R->grow + sqrt(worst);
		if (st == QAWS_STATUS_OK && o.n)
			fn_free(R), *R = o;
		else
			fn_free(&o);
	}
	qaws_internal_free(v), qaws_internal_free(path);
	return st;
}

/* a region's border moved out by `by` (in: < 0) */
static qaws_status fn_spread(fn_region* out, fn_region const* R, double by, qaws_join_type join, double arc)
{
	qaws_path_int* path = (qaws_path_int*)qaws_internal_malloc(sizeof *path * ((size_t)R->n + 1));
	qaws_offset_int_group og;
	qaws_offset_int_desc od;
	qaws_clip_int_result* r = NULL;
	qaws_status st;
	unsigned int i;
	if (!path)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < R->n; i++)
		path[i].points = R->p + 2 * (size_t)R->off[i], path[i].point_count = R->off[i + 1] - R->off[i];
	memset(&od, 0, sizeof od), memset(&og, 0, sizeof og), og.paths = path, og.path_count = R->n, og.join_type = join;
	od.groups = &og, od.group_count = 1, od.miter_limit = 10, od.arc_tolerance = arc, od.delta = by;
	if ((st = qaws_offset_int_execute(&r, &od)) == QAWS_STATUS_OK && !fn_take(out, r))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	out->grow = R->grow;
	qaws_clip_int_result_destroy(r), qaws_internal_free(path);
	return st;
}

/* a region with its gaps narrower than twice the spacing filled: out by it and back in. Nothing that keeps the spacing could be there,
   and a part full of slits has far fewer points to sum */
static qaws_status fn_close(fn_region* out, fn_region const* R, double spacing, double eps)
{
	fn_region wide = { 0 };
	/* (arcs' chords cut in by a 50th: back by that much less, so that nothing of the region is lost) */
	qaws_status st = fn_spread(&wide, R, spacing, QAWS_JOIN_ROUND, spacing / 50);
	if (st == QAWS_STATUS_OK)
		st = fn_spread(out, &wide, -0.98 * spacing, QAWS_JOIN_ROUND, spacing / 50);
	if (st == QAWS_STATUS_OK)
		st = fn_thin(out, eps);
	fn_free(&wide);
	return st;
}

/* a box `pad` round the sheet, less it */
static qaws_status fn_rest(fn_region* R, fn_region const* S, int64_t pad)
{
	int64_t b[8];
	qaws_path_int box, *path = (qaws_path_int*)qaws_internal_malloc(sizeof *path * ((size_t)S->n + 1));
	qaws_clip_int_desc cd;
	qaws_clip_int_result* r = NULL;
	qaws_status st;
	unsigned int i;
	if (!path)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	b[0] = b[6] = S->lo[0] - pad, b[1] = b[3] = S->lo[1] - pad, b[2] = b[4] = S->hi[0] + pad, b[5] = b[7] = S->hi[1] + pad;
	box.points = b, box.point_count = 4;
	for (i = 0; i < S->n; i++)
		path[i].points = S->p + 2 * (size_t)S->off[i], path[i].point_count = S->off[i + 1] - S->off[i];
	memset(&cd, 0, sizeof cd), cd.subjects = &box, cd.subject_count = 1, cd.clips = path, cd.clip_count = S->n, cd.clip_type = QAWS_CLIP_DIFFERENCE, cd.fill_rule = QAWS_FILL_NON_ZERO;
	st = qaws_clip_int_execute(&r, &cd);
	if (st == QAWS_STATUS_OK && !fn_take(R, r))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	R->grow = S->grow;
	qaws_clip_int_result_destroy(r), qaws_internal_free(path);
	return st;
}

static int fn_cmp_int(void const* a, void const* b)
{
	int64_t x = *(int64_t const*)a, y = *(int64_t const*)b;
	return x < y ? -1 : x > y;
}

/* a region with holes as pieces without: sliced upright through the middle of each (its points within a grid step of where they were) */
static qaws_status fn_open(fn_region* R)
{
	unsigned int i, k, n = 0;
	int64_t* at = (int64_t*)qaws_internal_malloc(sizeof(int64_t) * ((size_t)R->n + 2));
	qaws_path_int box, *path = (qaws_path_int*)qaws_internal_malloc(sizeof *path * ((size_t)R->n + 1));
	fn_region o = { 0 };
	qaws_status st = at && path ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < R->n && st == QAWS_STATUS_OK; i++)
	{
		int64_t lo = INT64_MAX, hi = INT64_MIN, x;
		path[i].points = R->p + 2 * (size_t)R->off[i], path[i].point_count = R->off[i + 1] - R->off[i];
		for (k = R->off[i]; k < R->off[i + 1]; k++)
			x = R->p[2 * (size_t)k], lo = x < lo ? x : lo, hi = x > hi ? x : hi;
		if (R->hole[i])
			at[++n] = lo + (hi - lo) / 2;
	}
	if (n && st == QAWS_STATUS_OK)
	{
		at[0] = R->lo[0], qsort(at + 1, n, sizeof *at, fn_cmp_int), at[++n] = R->hi[0];
		for (i = 0; i < n && st == QAWS_STATUS_OK; i++)
		{
			int64_t b[8];
			qaws_clip_int_desc cd;
			qaws_clip_int_result* r = NULL;
			if (at[i] == at[i + 1])
				continue;
			b[0] = b[6] = at[i], b[2] = b[4] = at[i + 1], b[1] = b[3] = R->lo[1], b[5] = b[7] = R->hi[1], box.points = b, box.point_count = 4;
			memset(&cd, 0, sizeof cd), cd.subjects = path, cd.subject_count = R->n, cd.clips = &box, cd.clip_count = 1, cd.clip_type = QAWS_CLIP_INTERSECTION, cd.fill_rule = QAWS_FILL_NON_ZERO;
			if ((st = qaws_clip_int_execute(&r, &cd)) == QAWS_STATUS_OK && !fn_take(&o, r))
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			qaws_clip_int_result_destroy(r);
		}
		o.grow = R->grow;
		if (st == QAWS_STATUS_OK)
			fn_free(R), *R = o;
		else
			fn_free(&o);
	}
	qaws_internal_free(at), qaws_internal_free(path);
	return st;
}

/* the sign of a x b, exact */
static int fn_side(int64_t const* a, int64_t const* b)
{
	uint64_t ph, pl, qh, ql;
	qaws_mul_i64(&ph, &pl, a[0], b[1]), qaws_mul_i64(&qh, &ql, a[1], b[0]);
	return ph != qh ? ((int64_t)ph < (int64_t)qh ? -1 : 1) : pl != ql ? (pl < ql ? -1 : 1) : 0;
}

/* whether d points between a and b, at most half a turn on: 1, or 2 where the turn is a right one; as if every d were turned a hair
   to the left (first) or the right */
static unsigned int fn_between(int64_t const* a, int64_t const* b, int64_t const* d, int first)
{
	int turn = fn_side(a, b), lo, hi;
	double on = (double)a[0] * (double)b[0] + (double)a[1] * (double)b[1];
	if (!turn && on > 0)
		return 0;
	if (turn < 0)
	{
		int64_t const* t = a;
		a = b, b = t;
	}
	lo = fn_side(a, d), hi = fn_side(d, b);
	/* (along a or b itself) */
	if (!lo && (double)a[0] * (double)d[0] + (double)a[1] * (double)d[1] > 0)
		return first ? turn < 0 ? 2 : 1 : 0;
	if (!hi && (double)b[0] * (double)d[0] + (double)b[1] * (double)d[1] > 0)
		return first ? 0 : turn < 0 ? 2 : 1;
	return lo > 0 && hi > 0 ? turn < 0 ? 2 : 1 : 0;
}

/* The convolution of simple loop q's border with p's mirrored: closed paths, on from v + 2 *at and path[*np], that go round each
   place of p's origin once per piece of what p then shares with q */
static qaws_status fn_convolve(int64_t* v, size_t* at, qaws_path_int* path, size_t* np, int64_t const* q, unsigned int nq, int64_t const* p, unsigned int m)
{
	unsigned char* out = (unsigned char*)qaws_internal_zalloc(nq, m);   /* per pair of points the ways on: 1 q's edge, 2 p's, 4 q's last back, 8 p's */
	unsigned int i, j, k;
	int ok = out != NULL;
	for (i = 0; ok && i < nq; i++)
		for (j = 0; j < m; j++)
		{
			unsigned int in = (i + 1) % nq, jn = (j + 1) % m, il = (i + nq - 1) % nq, jl = (j + m - 1) % m;
			int64_t e[2], f[2], el[2], fl[2];
			for (k = 0; k < 2; k++)
			{
				e[k] = q[2 * (size_t)in + k] - q[2 * (size_t)i + k], el[k] = q[2 * (size_t)i + k] - q[2 * (size_t)il + k];
				f[k] = p[2 * (size_t)j + k] - p[2 * (size_t)jn + k], fl[k] = p[2 * (size_t)jl + k] - p[2 * (size_t)j + k];
			}
			k = fn_between(fl, f, e, 1);
			if (k)
				out[k == 1 ? (size_t)i * m + j : (size_t)in * m + j] |= k == 1 ? 1 : 4;
			k = fn_between(el, e, f, 0);
			if (k)
				out[k == 1 ? (size_t)i * m + j : (size_t)i * m + jn] |= k == 1 ? 2 : 8;
		}
	for (i = 0; ok && i < nq; i++)
		for (j = 0; ok && j < m; j++)
			while (ok && out[(size_t)i * m + j])
			{
				unsigned int a = i, b = j, w;
				size_t from = *at;
				while ((w = out[(size_t)a * m + b]) != 0)
				{
					v[2 * *at] = q[2 * (size_t)a] - p[2 * (size_t)b], v[2 * *at + 1] = q[2 * (size_t)a + 1] - p[2 * (size_t)b + 1], ++*at;
					out[(size_t)a * m + b] = (unsigned char)(w & (w - 1));
					if (w & 1)
						a = (a + 1) % nq;
					else if (w & 2)
						b = (b + 1) % m;
					else if (w & 4)
						a = (a + nq - 1) % nq;
					else
						b = (b + m - 1) % m;
				}
				ok = a == i && b == j;
				path[*np].points = v + 2 * from, path[(*np)++].point_count = (unsigned int)(*at - from);
			}
	if (!out)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	qaws_internal_free(out);
	/* (every point has as many ways in as on, unless it comes twice running, which no result of a union has) */
	return ok ? QAWS_STATUS_OK : QAWS_STATUS_INTERNAL_ERROR;
}

/* where P's origin makes it meet Q, spread by delta; both without holes */
static qaws_status fn_nofit(fn_region* out, fn_region const* Q, fn_region const* P, double delta)
{
	size_t eq = Q->n ? Q->off[Q->n] : 0, ep = P->off[P->n], at = 0, np = 0;
	unsigned int i, j;
	int64_t* v = (int64_t*)qaws_internal_malloc(qaws_internal_mul2(qaws_internal_add2(qaws_internal_mul3(eq, ep, 2), 1), 2 * sizeof(int64_t)));
	qaws_path_int* path = (qaws_path_int*)qaws_internal_malloc(qaws_internal_mul2(qaws_internal_add2(qaws_internal_mul2(eq, ep), 1), sizeof *path));
	qaws_clip_int_desc cd;
	qaws_offset_int_group og;
	qaws_offset_int_desc od;
	qaws_clip_int_result *r = NULL, *s = NULL;
	qaws_status st = v && path ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < Q->n; i++)
		for (j = 0; j < P->n && st == QAWS_STATUS_OK; j++)
			st = fn_convolve(v, &at, path, &np, Q->p + 2 * (size_t)Q->off[i], Q->off[i + 1] - Q->off[i], P->p + 2 * (size_t)P->off[j], P->off[j + 1] - P->off[j]);
	if (st == QAWS_STATUS_OK && np > 0x3FFFFFFFu)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (st != QAWS_STATUS_OK)
		goto done;
	memset(&cd, 0, sizeof cd), cd.subjects = path, cd.subject_count = (unsigned int)np, cd.clip_type = QAWS_CLIP_UNION, cd.fill_rule = QAWS_FILL_NON_ZERO;
	if ((st = qaws_clip_int_execute(&r, &cd)) != QAWS_STATUS_OK)
		goto done;
	memset(&od, 0, sizeof od), memset(&og, 0, sizeof og), og.path_count = qaws_clip_int_result_get_path_count(r);
	for (i = 0; i < og.path_count; i++)
		qaws_clip_int_result_get_path(&path[i].points, &path[i].point_count, r, i);
	/* (an arc's chords cut in: spread by that much more) */
	og.paths = path, og.join_type = QAWS_JOIN_ROUND;
	od.groups = &og, od.group_count = 1, od.arc_tolerance = delta / 200, od.delta = delta + od.arc_tolerance;
	if ((delta < 1 || (st = qaws_offset_int_execute(&s, &od)) == QAWS_STATUS_OK) && !fn_take(out, delta < 1 ? r : s))
		st = QAWS_STATUS_ALLOCATION_FAILURE;
done:
	qaws_clip_int_result_destroy(r), qaws_clip_int_result_destroy(s), qaws_internal_free(v), qaws_internal_free(path);
	return st;
}

/* that of obstacle q (a part and its turn, then the sheets) for part and turn p, made when first asked for */
static qaws_status fn_fit(fn_region const** out, fn_ctx* C, unsigned int q, unsigned int p)
{
	unsigned int n = C->parts * C->turns;
	fn_region** at = &C->fit[(size_t)q * n + p];
	if (!*at)
	{
		fn_region const *Q = &C->solid[q], *P = q < n ? &C->shut[p] : &C->part[p];
		qaws_status st;
		if (!(*at = (fn_region*)qaws_internal_zalloc(1, sizeof **at)))
			return QAWS_STATUS_ALLOCATION_FAILURE;
		if ((st = fn_nofit(*at, Q, P, (q < n ? C->spacing : C->margin) + Q->grow + P->grow)) != QAWS_STATUS_OK)
		{
			fn_free(*at), qaws_internal_free(*at), *at = NULL;
			return st;
		}
	}
	*out = *at;
	return QAWS_STATUS_OK;
}

/* the best place of a part on a sheet of a kind among the pieces laid there; *found 0: none */
static qaws_status fn_put(int* found, fn_place* best, fn_ctx* C, fn_place const* laid, unsigned int count, unsigned int kind)
{
	unsigned int n = C->parts * C->turns, t, i, j, k, nc, ns;
	int64_t const *S = C->box + 4 * (size_t)kind, none[2] = { 0, 0 };
	double score[3] = { 0, 0, 0 }, top = C->low[kind], step = 8 * C->slack;
	qaws_status st;
	*found = 0;
	for (i = 0; i < count; i++)
		if (laid[i].sheet == best->sheet)
			top = fmax(top, (double)(laid[i].at[1] + C->part[laid[i].part * C->turns + laid[i].turn].hi[1]));
	for (t = 0; t < C->turns; t++)
	{
		unsigned int p = best->part * C->turns + t;
		fn_region const *P = &C->part[p], *R;
		int64_t pad = (int64_t)(2 * C->slack) + 1, b[8];
		qaws_path_int dom;
		qaws_clip_int_desc cd;
		qaws_clip_int_result* r = NULL;
		/* (where its origin keeps its box in the sheet's) */
		b[0] = b[6] = S[0] - P->lo[0] - pad, b[1] = b[3] = S[1] - P->lo[1] - pad, b[2] = b[4] = S[2] - P->hi[0] + pad, b[5] = b[7] = S[3] - P->hi[1] + pad;
		if (b[2] <= b[0] || b[5] <= b[1])
			continue;
		dom.points = b, dom.point_count = 4, nc = 0, ns = 0;
		for (i = 0; i <= count; i++)
		{
			int64_t const* at = i < count ? laid[i].at : none;
			if (i < count && laid[i].sheet != best->sheet)
				continue;
			if ((st = fn_fit(&R, C, i < count ? laid[i].part * C->turns + laid[i].turn : n + kind, p)) != QAWS_STATUS_OK)
				return st;
			if (!R->n || R->lo[0] + at[0] >= b[2] || R->hi[0] + at[0] <= b[0] || R->lo[1] + at[1] >= b[5] || R->hi[1] + at[1] <= b[1])
				continue;
			if (!fb_grow((void**)&C->clip, &C->cap, (size_t)nc + R->n, sizeof *C->clip) || !fb_grow((void**)&C->shifted, &C->scap, (size_t)ns + R->off[R->n], 2 * sizeof(int64_t)))
				return QAWS_STATUS_ALLOCATION_FAILURE;
			for (j = 0; j < R->n; j++, nc++)
				for (C->clip[nc].point_count = R->off[j + 1] - R->off[j], k = R->off[j]; k < R->off[j + 1]; k++, ns++)
					C->shifted[2 * (size_t)ns] = R->p[2 * (size_t)k] + at[0], C->shifted[2 * (size_t)ns + 1] = R->p[2 * (size_t)k + 1] + at[1];
		}
		/* (the points' addresses, once the array has stopped growing) */
		for (j = 0, ns = 0; j < nc; j++)
			C->clip[j].points = C->shifted + 2 * (size_t)ns, ns += C->clip[j].point_count;
		memset(&cd, 0, sizeof cd), cd.subjects = &dom, cd.subject_count = 1, cd.clips = C->clip, cd.clip_count = nc, cd.clip_type = QAWS_CLIP_DIFFERENCE, cd.fill_rule = QAWS_FILL_NON_ZERO;
		if ((st = qaws_clip_int_execute(&r, &cd)) != QAWS_STATUS_OK)
			return st;
		for (i = 0; i < qaws_clip_int_result_get_path_count(r); i++)
		{
			int64_t const* q;
			qaws_clip_int_result_get_path(&q, &k, r, i);
			for (j = 0; j < k; j++, q += 2)
			{
				/* (places a hair apart are one) */
				double h = floor(fmax(top, (double)(q[1] + P->hi[1])) / step + 0.5), y = floor((double)(q[1] + P->lo[1]) / step + 0.5), x = floor((double)(q[0] + P->lo[0]) / step + 0.5);
				if (!*found || h < score[0] || (h == score[0] && (y < score[1] || (y == score[1] && x < score[2]))))
					*found = 1, score[0] = h, score[1] = y, score[2] = x, best->turn = t, best->at[0] = q[0], best->at[1] = q[1];
			}
		}
		qaws_clip_int_result_destroy(r);
	}
	return QAWS_STATUS_OK;
}

typedef struct fn_score
{
	double missing, height;
	unsigned int sheets;
} fn_score;

/* every piece, in an order */
static qaws_status fn_all(fn_place* laid, fn_score* score, fn_ctx* C, unsigned int const* order, unsigned int const* part, unsigned int count,
	unsigned int const* kind, unsigned int copies, unsigned char* full, qaws_pg* pg, unsigned long long done)
{
	unsigned int i, s, open = 0;
	qaws_status st;
	memset(full, 0, (size_t)copies * C->parts), memset(score, 0, sizeof *score);
	for (i = 0; i < count; i++)
	{
		fn_place b;
		int found = 0;
		memset(&b, 0, sizeof b), b.piece = order[i], b.part = part[order[i]];
		if (qaws_pg_chunk(pg, done + i))
			return QAWS_STATUS_CANCELLED;
		for (s = 0; s < copies && !found; s++)
		{
			unsigned char* f = full + (size_t)s * C->parts + b.part;
			/* (no room for one leaves none for the next like it, nor does a sheet like an empty one that had none) */
			if (*f || (s > open && kind[s] == kind[s - 1] && f[-(ptrdiff_t)C->parts]))
			{
				*f = 1;
				continue;
			}
			b.sheet = s;
			if ((st = fn_put(&found, &b, C, laid, i, kind[s])) != QAWS_STATUS_OK)
				return st;
			*f = !found;
		}
		if (found)
			open = b.sheet + 1 > open ? b.sheet + 1 : open;
		else
			b.sheet = QAWS_NEST_NONE, score->missing += C->area[b.part];
		laid[i] = b;
	}
	score->sheets = open;
	for (i = 0; i < count; i++)
		if (open && laid[i].sheet == open - 1)
			score->height = fmax(score->height, (double)(laid[i].at[1] + C->part[laid[i].part * C->turns + laid[i].turn].hi[1]) - C->low[kind[open - 1]]);
	return QAWS_STATUS_OK;
}

static int fn_worse(fn_score const* a, fn_score const* b)
{
	return a->missing != b->missing ? a->missing > b->missing : a->sheets != b->sheets ? a->sheets > b->sheets : a->height > b->height;
}

typedef struct fn_order
{
	double area;
	unsigned int piece;
} fn_order;

static int fn_cmp(void const* a, void const* b)
{
	fn_order const *p = (fn_order const*)a, *q = (fn_order const*)b;
	return p->area != q->area ? (p->area > q->area ? -1 : 1) : p->piece < q->piece ? -1 : p->piece > q->piece;
}

static unsigned int fn_random(uint64_t* s, unsigned int n)
{
	uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
	z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull, z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
	return (unsigned int)((((z ^ (z >> 31)) >> 32) * n) >> 32);
}

qaws_status qaws_nest_2d(qaws_nest_placement* out, qaws_nest_report* report, qaws_nest_shape const* parts,
	qaws_nest_shape const* sheets, unsigned int part_count, unsigned int sheet_count, qaws_nest_desc const* desc)
{
	static char const* const stages[] = { "parts" };
	fn_ctx C;
	qaws_nest_desc zero;
	qaws_pg pg;
	fn_score best = { 0 }, now = { 0 };
	fn_order* key = NULL;
	fn_place *laid = NULL, *kept = NULL;
	unsigned int *part = NULL, *kind = NULL, *order = NULL, i, j, k, n = 0, copies = 0, count;
	unsigned char* full = NULL;
	double size = 0, reach = 0, flat, used = 0, whole = 0;
	uint64_t seed;
	qaws_status st = QAWS_STATUS_OK;
	if (!desc)
		memset(&zero, 0, sizeof zero), desc = &zero;
	if (!out || !parts || !part_count || !sheets || !sheet_count || fb_bad((double)desc->spacing) || fb_bad((double)desc->margin) || fb_bad((double)desc->tolerance) ||
		desc->turns > 360 || part_count > 0xFFFFFu || sheet_count > 0xFFFFFu)
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&C, 0, sizeof C);
	for (i = 0; i < part_count + sheet_count; i++)
	{
		qaws_nest_shape const* S = i < part_count ? &parts[i] : &sheets[i - part_count];
		double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL };
		if (!S->paths || !S->path_count || S->count > 0xFFFFFu || n > 0xFFFFFFu || copies > 0xFFFFFFu)
			return QAWS_STATUS_INVALID_ARGUMENT;
		for (k = 0; k < S->path_count; k++)
		{
			qaws_vec2 l, h;
			if ((st = qaws_path_compute_bounds_2d(&l, &h, &S->paths[k])) != QAWS_STATUS_OK)
				return st;
			lo[0] = fmin(lo[0], (double)l.x), lo[1] = fmin(lo[1], (double)l.y), hi[0] = fmax(hi[0], (double)h.x), hi[1] = fmax(hi[1], (double)h.y);
		}
		if (!isfinite(hi[0] - lo[0] + hi[1] - lo[1]))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (i >= part_count)
			size = fmax(size, fmax(hi[0] - lo[0], hi[1] - lo[1])), copies += S->count ? S->count : 1;
		else
			n += S->count ? S->count : 1;
		reach = fmax(reach, hypot(fmax(fabs(lo[0]), fabs(hi[0])), fmax(fabs(lo[1]), fabs(hi[1]))));
	}
	if (!(size > 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	flat = desc->tolerance > 0 ? (double)desc->tolerance : 1e-4 * size;
	/* (2^40 grid steps to the farthest point) */
	C.unit = ldexp(1.0, 40 - (int)ceil(log2(fmax(size, reach)))), C.slack = fmax(16, FN_SLACK * size * C.unit);
	C.spacing = (double)desc->spacing * C.unit, C.margin = (double)desc->margin * C.unit;
	C.parts = part_count, C.turns = desc->turns ? desc->turns : 1, count = part_count * C.turns;
	C.part = (fn_region*)qaws_internal_zalloc(count, sizeof(fn_region)), C.shut = (fn_region*)qaws_internal_zalloc(count, sizeof(fn_region)), C.solid = (fn_region*)qaws_internal_zalloc((size_t)count + sheet_count, sizeof(fn_region));
	C.fit = (fn_region**)qaws_internal_zalloc(qaws_internal_mul2((size_t)count + sheet_count, count), sizeof(fn_region*));
	C.area = (double*)qaws_internal_malloc(sizeof(double) * ((size_t)part_count + sheet_count)), C.low = (double*)qaws_internal_malloc(sizeof(double) * (size_t)sheet_count);
	C.box = (int64_t*)qaws_internal_malloc(4 * sizeof(int64_t) * (size_t)sheet_count);
	key = (fn_order*)qaws_internal_malloc(sizeof *key * (size_t)n), laid = (fn_place*)qaws_internal_malloc(sizeof *laid * (size_t)n), kept = (fn_place*)qaws_internal_malloc(sizeof *kept * (size_t)n);
	part = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (size_t)n), order = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (size_t)n);
	kind = (unsigned int*)qaws_internal_malloc(sizeof(unsigned int) * (size_t)copies), full = (unsigned char*)qaws_internal_malloc(qaws_internal_mul2(copies, part_count));
	if (!C.part || !C.shut || !C.solid || !C.fit || !C.area || !C.low || !C.box || !key || !laid || !kept || !part || !order || !kind || !full)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		if ((st = fn_shape(&C.part[i], &parts[i / C.turns], 6.283185307179586 * (i % C.turns) / C.turns, C.unit, flat)) == QAWS_STATUS_OK && i % C.turns == 0)
			C.area[i / C.turns] = fn_area(&C.part[i]), st = C.area[i / C.turns] > 0 ? st : QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		if ((st = fn_thin(&C.part[i], flat * C.unit)) != QAWS_STATUS_OK || (st = C.spacing > 64 ? fn_close(&C.shut[i], &C.part[i], C.spacing, flat * C.unit) : fn_spread(&C.shut[i], &C.part[i], 0, QAWS_JOIN_MITER, 0)) != QAWS_STATUS_OK ||
			(st = fn_spread(&C.solid[i], &C.shut[i], -C.slack, QAWS_JOIN_MITER, 0)) != QAWS_STATUS_OK || (st = fn_open(&C.solid[i])) != QAWS_STATUS_OK || (st = fn_open(&C.shut[i])) != QAWS_STATUS_OK || (st = fn_open(&C.part[i])) != QAWS_STATUS_OK)
			break;
	for (i = 0; i < sheet_count && st == QAWS_STATUS_OK; i++)
	{
		fn_region R = { 0 }, rest = { 0 };
		if ((st = fn_shape(&R, &sheets[i], 0, C.unit, flat)) == QAWS_STATUS_OK)
		{
			C.area[part_count + i] = fn_area(&R), C.low[i] = (double)R.lo[1], memcpy(C.box + 4 * (size_t)i, R.lo, sizeof R.lo), memcpy(C.box + 4 * (size_t)i + 2, R.hi, sizeof R.hi);
			st = C.area[part_count + i] > 0 ? fn_rest(&rest, &R, (int64_t)(8 * C.slack) + 16) : QAWS_STATUS_INVALID_ARGUMENT;
			if (st == QAWS_STATUS_OK && (st = fn_thin(&rest, flat * C.unit)) == QAWS_STATUS_OK && (st = fn_spread(&C.solid[count + i], &rest, -C.slack, QAWS_JOIN_MITER, 0)) == QAWS_STATUS_OK)
				st = fn_open(&C.solid[count + i]);
		}
		fn_free(&R), fn_free(&rest);
	}
	if (st != QAWS_STATUS_OK)
		goto done;
	for (i = n = 0; i < part_count; i++)
		for (k = 0; k < (parts[i].count ? parts[i].count : 1); k++, n++)
			part[n] = i, key[n].area = C.area[i], key[n].piece = n;
	for (i = j = 0; i < sheet_count; i++)
		for (k = 0; k < (sheets[i].count ? sheets[i].count : 1); k++)
			kind[j++] = i;
	qsort(key, n, sizeof *key, fn_cmp);
	for (i = 0; i < n; i++)
		order[i] = key[i].piece;
	qaws_pg_init(&pg, &desc->progress, stages, 1);
	if (qaws_pg_stage(&pg, 0, ((unsigned long long)desc->iterations + 1) * n))
		st = QAWS_STATUS_CANCELLED;
	else
		st = fn_all(kept, &best, &C, order, part, n, kind, copies, full, &pg, 0);
	for (seed = desc->seed, i = 0; i < desc->iterations && st == QAWS_STATUS_OK && n > 1; i++)
	{
		unsigned int a = fn_random(&seed, n), b = fn_random(&seed, n), t = order[a];
		order[a] = order[b], order[b] = t;
		if (part[order[a]] != part[order[b]] && (st = fn_all(laid, &now, &C, order, part, n, kind, copies, full, &pg, ((unsigned long long)i + 1) * n)) == QAWS_STATUS_OK && !fn_worse(&now, &best))
		{
			fn_place* swap = laid;
			laid = kept, kept = swap, best = now;
		}
		else
			order[b] = order[a], order[a] = t;
	}
	if (st != QAWS_STATUS_OK)
		goto done;
	qaws_pg_end(&pg);
	for (i = k = 0; i < n; i++)
	{
		qaws_nest_placement* o = &out[kept[i].piece];
		memset(o, 0, sizeof *o), o->part = kept[i].part, o->sheet = kept[i].sheet;
		if (o->sheet == QAWS_NEST_NONE)
			continue;
		o->angle = (qaws_scalar)(6.283185307179586 * kept[i].turn / C.turns), o->offset.x = (qaws_scalar)((double)kept[i].at[0] / C.unit), o->offset.y = (qaws_scalar)((double)kept[i].at[1] / C.unit);
		k++, used += C.area[o->part];
	}
	for (i = 0; i < best.sheets; i++)
		whole += C.area[part_count + kind[i]];
	if (report)
		report->placed = k, report->unplaced = n - k, report->sheets_used = best.sheets, report->height = (qaws_scalar)(best.height / C.unit), report->used = (qaws_scalar)(whole > 0 ? used / whole : 0);
done:
	for (i = 0; C.part && i < count; i++)
		fn_free(&C.part[i]);
	for (i = 0; C.shut && i < count; i++)
		fn_free(&C.shut[i]);
	for (i = 0; C.solid && i < count + sheet_count; i++)
		fn_free(&C.solid[i]);
	for (i = 0; C.fit && i < count + sheet_count; i++)
		for (j = 0; j < count; j++)
			if (C.fit[(size_t)i * count + j])
				fn_free(C.fit[(size_t)i * count + j]), qaws_internal_free(C.fit[(size_t)i * count + j]);
	qaws_internal_free(C.part), qaws_internal_free(C.shut), qaws_internal_free(C.solid), qaws_internal_free(C.fit), qaws_internal_free(C.area), qaws_internal_free(C.low), qaws_internal_free(C.box);
	qaws_internal_free(C.clip), qaws_internal_free(C.shifted), qaws_internal_free(key), qaws_internal_free(laid), qaws_internal_free(kept), qaws_internal_free(part);
	qaws_internal_free(order), qaws_internal_free(kind), qaws_internal_free(full);
	return st;
}
