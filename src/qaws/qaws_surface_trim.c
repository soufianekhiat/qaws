#include "qaws_surface_trim.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_surface.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_curve.h"
#include "internal/qaws_internal_parallel.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "qaws_platform.h"

typedef struct qaws_trim_loop_internal
{
	qaws_curve const** curves;
	unsigned int curve_count;
	int is_outer;
} qaws_trim_loop_internal;

typedef struct qaws_surface_trim_impl
{
	qaws_surface const* base;
	qaws_trim_loop_internal* loops;
	unsigned int loop_count;
} qaws_surface_trim_impl;

/* The winding contribution of the polygon edge (x1, y1) -> (x2, y2) around (px, py): +1 an upward crossing with the point left of
   the edge, -1 a downward one with it right, else 0 */
static int winding_edge(qaws_scalar x1, qaws_scalar y1, qaws_scalar x2, qaws_scalar y2, qaws_scalar px, qaws_scalar py)
{
	qaws_scalar cross = (x2 - x1) * (py - y1) - (px - x1) * (y2 - y1);
	if (y1 <= py)
		return y2 > py && cross > QAWS_ZERO ? 1 : 0;
	return y2 <= py && cross < QAWS_ZERO ? -1 : 0;
}

static void loop_point(qaws_scalar* p, qaws_curve const* crv, qaws_scalar t)
{
	qaws_eval_result_2d r;
	memset(&r, 0, sizeof r);
	p[0] = p[1] = QAWS_ZERO;
	if (qaws_curve_evaluate_2d(&r, crv, t, QAWS_EVAL_FLAG_POSITION) == QAWS_STATUS_OK)
		p[0] = r.position.x, p[1] = r.position.y;
}

/* halvings that take a sample's step down to the parameter's rounding */
#define TRIM_DEPTH (QAWS_SCALAR_IS_FLOAT ? 18 : 40)

/* the curve's part between two of its points: its chord's, halved while (u, v) is near enough to lie between the two and the
   chord is longer than its ends' rounding (a curve that sets off slowly, or a parameter near 0, has millions of parameters
   within that) */
static int winding_part(qaws_curve const* crv, qaws_scalar t0, qaws_scalar const* p, qaws_scalar t1, qaws_scalar const* q,
	qaws_scalar u, qaws_scalar v, unsigned int depth)
{
	qaws_scalar const dx = p[0] < q[0] ? q[0] - p[0] : p[0] - q[0], dy = p[1] < q[1] ? q[1] - p[1] : p[1] - q[1];
	qaws_scalar const m = (dx + dy) / 2, t = (t0 + t1) / 2;
	qaws_scalar c[2];
	qaws_scalar const least = 4 * (QAWS_SCALAR_IS_FLOAT ? (qaws_scalar)FLT_EPSILON : (qaws_scalar)DBL_EPSILON) * (qaws_scalar)(fabs(p[0]) + fabs(p[1]));
	if (!depth || m <= least || (u < p[0] - m && u < q[0] - m) || (u > p[0] + m && u > q[0] + m) || (v < p[1] - m && v < q[1] - m)
		|| (v > p[1] + m && v > q[1] + m) || !(t > t0 && t < t1))
		return winding_edge(p[0], p[1], q[0], q[1], u, v);
	loop_point(c, crv, t);
	return winding_part(crv, t0, p, t, c, u, v, depth - 1) + winding_part(crv, t, c, t1, q, u, v, depth - 1);
}

#define TRIM_SAMPLES 100   /* per curve */

/* sample si of a curve's TRIM_SAMPLES */
static qaws_scalar sample_at(qaws_range range, unsigned int si)
{
	return si == TRIM_SAMPLES ? range.max_value
		: range.min_value + (qaws_scalar)si / (qaws_scalar)TRIM_SAMPLES * (range.max_value - range.min_value);
}

/* Sample a trim loop into a polygon, finer near the point, and test containment: the winding number summed edge by edge as the samples come (closed by the
   edge from the last sample back to the first), so a query allocates nothing */
static int loop_contains_point(
	qaws_trim_loop_internal const* loop,
	qaws_scalar u, qaws_scalar v)
{
	unsigned int ci, si;
	qaws_scalar first[2] = { QAWS_ZERO, QAWS_ZERO }, last[2] = { QAWS_ZERO, QAWS_ZERO };
	int winding = 0;

	if (u != u || v != v)
		return 0;
	for (ci = 0; ci < loop->curve_count; ++ci)
	{
		qaws_curve const* crv = loop->curves[ci];
		qaws_range const range = qaws_curve_get_parameter_range(crv);
		qaws_scalar t0 = range.min_value, p[2];
		loop_point(p, crv, t0);
		if (ci)
			winding += winding_edge(last[0], last[1], p[0], p[1], u, v);
		else
			first[0] = p[0], first[1] = p[1];
		for (si = 1; si <= TRIM_SAMPLES; ++si)
		{
			qaws_scalar const t1 = sample_at(range, si);
			qaws_scalar q[2];
			loop_point(q, crv, t1);
			winding += winding_part(crv, t0, p, t1, q, u, v, TRIM_DEPTH);
			t0 = t1, p[0] = q[0], p[1] = q[1];
		}
		last[0] = p[0], last[1] = p[1];
	}
	if (loop->curve_count)
		winding += winding_edge(last[0], last[1], first[0], first[1], u, v);

	return (winding != 0) ? 1 : 0;
}

/* Trimmed surface evaluation: delegates entirely to base surface. */
static qaws_status trimmed_surface_eval(
	qaws_surface const* surface,
	qaws_scalar u,
	qaws_scalar v,
	unsigned int eval_flags,
	qaws_surface_eval_result* out_result)
{
	qaws_surface_trim_impl const* impl =
		(qaws_surface_trim_impl const*)surface->impl;
	return qaws_surface_evaluate(out_result, impl->base, u, v, eval_flags);
}

static void trimmed_surface_destroy(void* impl_ptr, qaws_allocator const* allocator)
{
	qaws_surface_trim_impl* impl = (qaws_surface_trim_impl*)impl_ptr;
	if (impl)
	{
		unsigned int i;
		if (impl->loops)
		{
			for (i = 0; i < impl->loop_count; ++i)
			{
				if (impl->loops[i].curves)
					qaws_internal_dealloc(impl->loops[i].curves, allocator);
			}
			qaws_internal_dealloc(impl->loops, allocator);
		}
	}
	qaws_internal_dealloc(impl, allocator);
}

static int trimmed_surface_is_rational(qaws_surface const* s)
{
	(void)s;
	return 0;
}

static qaws_surface_vtable const trimmed_surface_vtable = {
	trimmed_surface_eval,
	trimmed_surface_destroy,
	trimmed_surface_is_rational,
	NULL /* diff */
};

qaws_status qaws_surface_create_trimmed_ex(
	qaws_surface** out_surface,
	qaws_surface_trim_desc const* desc,
	qaws_allocator const* allocator)
{
	qaws_surface* surface;
	qaws_surface_trim_impl* impl;
	qaws_range u_range, v_range;
	unsigned int i;

	if (!desc || !out_surface) return QAWS_STATUS_INVALID_ARGUMENT;
	if (!desc->base) return QAWS_STATUS_INVALID_ARGUMENT;
	if (desc->loop_count > 0 && !desc->loops)
		return QAWS_STATUS_INVALID_ARGUMENT;

	/* Validate trim loops */
	for (i = 0; i < desc->loop_count; ++i)
	{
		unsigned int ci;
		if (desc->loops[i].curve_count == 0 || !desc->loops[i].curves)
			return QAWS_STATUS_INVALID_ARGUMENT;
		for (ci = 0; ci < desc->loops[i].curve_count; ++ci)
		{
			if (!desc->loops[i].curves[ci])
				return QAWS_STATUS_INVALID_ARGUMENT;
			if (qaws_curve_get_dimension(desc->loops[i].curves[ci]) != QAWS_DIMENSION_2D)
				return QAWS_STATUS_INVALID_DIMENSION;
		}
	}

	u_range = qaws_surface_get_u_range(desc->base);
	v_range = qaws_surface_get_v_range(desc->base);

	surface = qaws_internal_surface_alloc_ex(QAWS_SURFACE_KIND_TRIMMED,
		0, 0, u_range, v_range,
		&trimmed_surface_vtable, allocator);
	if (!surface) return QAWS_STATUS_ALLOCATION_FAILURE;

	impl = (qaws_surface_trim_impl*)qaws_internal_alloc(sizeof(qaws_surface_trim_impl), allocator);
	if (!impl)
	{
		qaws_internal_surface_free(surface);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	impl->base = desc->base;
	impl->loop_count = desc->loop_count;
	impl->loops = NULL;

	if (desc->loop_count > 0)
	{
		impl->loops = (qaws_trim_loop_internal*)qaws_internal_alloc(qaws_internal_mul2(desc->loop_count, sizeof(qaws_trim_loop_internal)), allocator);
		if (!impl->loops)
		{
			qaws_internal_dealloc(impl, allocator);
			qaws_internal_surface_free(surface);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}

		for (i = 0; i < desc->loop_count; ++i)
		{
			unsigned int ci;
			qaws_trim_loop const* src = &desc->loops[i];

			impl->loops[i].curve_count = src->curve_count;
			impl->loops[i].is_outer = src->is_outer;
			impl->loops[i].curves = (qaws_curve const**)qaws_internal_alloc(qaws_internal_mul2(src->curve_count, sizeof(qaws_curve const*)), allocator);
			if (!impl->loops[i].curves)
			{
				/* Clean up previously allocated loops */
				unsigned int j;
				for (j = 0; j < i; ++j)
					qaws_internal_dealloc(impl->loops[j].curves, allocator);
				qaws_internal_dealloc(impl->loops, allocator);
				qaws_internal_dealloc(impl, allocator);
				qaws_internal_surface_free(surface);
				return QAWS_STATUS_ALLOCATION_FAILURE;
			}
			for (ci = 0; ci < src->curve_count; ++ci)
				impl->loops[i].curves[ci] = src->curves[ci];
		}
	}

	surface->impl = impl;
	*out_surface = surface;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_create_trimmed(
	qaws_surface** out_surface,
	qaws_surface_trim_desc const* desc)
{
	return qaws_surface_create_trimmed_ex(out_surface, desc, NULL);
}

qaws_status qaws_surface_trim_contains(
	int* out_inside,
	qaws_surface const* trimmed_surface, qaws_scalar u,
	qaws_scalar v)
{
	qaws_surface_trim_impl const* impl;
	int inside = 1;
	int has_outer = 0;
	unsigned int i;

	if (!trimmed_surface || !out_inside)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (qaws_surface_get_kind(trimmed_surface) != QAWS_SURFACE_KIND_TRIMMED)
		return QAWS_STATUS_INVALID_ARGUMENT;

	impl = (qaws_surface_trim_impl const*)trimmed_surface->impl;

	/* Check outer loops first */
	for (i = 0; i < impl->loop_count; ++i)
	{
		if (impl->loops[i].is_outer)
		{
			has_outer = 1;
			if (!loop_contains_point(&impl->loops[i], u, v))
			{
				inside = 0;
				break;
			}
		}
	}

	/* If inside outer (or no outer loop), check hole loops */
	if (inside)
	{
		for (i = 0; i < impl->loop_count; ++i)
		{
			if (!impl->loops[i].is_outer)
			{
				if (loop_contains_point(&impl->loops[i], u, v))
				{
					inside = 0;
					break;
				}
			}
		}
	}

	(void)has_outer;

	*out_inside = inside;
	return QAWS_STATUS_OK;
}

qaws_surface const* qaws_internal_trim_base(qaws_surface const* surface)
{
	if (!surface || qaws_surface_get_kind(surface) != QAWS_SURFACE_KIND_TRIMMED)
		return NULL;
	return ((qaws_surface_trim_impl const*)surface->impl)->base;
}

unsigned int qaws_internal_trim_loop_count(qaws_surface const* surface)
{
	if (!qaws_internal_trim_base(surface))
		return 0;
	return ((qaws_surface_trim_impl const*)surface->impl)->loop_count;
}

qaws_curve const* const* qaws_internal_trim_loop(unsigned int* out_count, int* out_outer, qaws_surface const* surface, unsigned int index)
{
	qaws_surface_trim_impl const* impl;
	if (index >= qaws_internal_trim_loop_count(surface))
		return NULL;
	impl = (qaws_surface_trim_impl const*)surface->impl;
	*out_count = impl->loops[index].curve_count;
	*out_outer = impl->loops[index].is_outer;
	return impl->loops[index].curves;
}

qaws_surface const* qaws_surface_get_trim_base(qaws_surface const* surface)
{
	return qaws_internal_trim_base(surface);
}

unsigned int qaws_surface_get_trim_loop_count(qaws_surface const* surface)
{
	return qaws_internal_trim_loop_count(surface);
}

qaws_curve const* const* qaws_surface_get_trim_loop(unsigned int* out_count, int* out_outer, qaws_surface const* surface,
	unsigned int index)
{
	return qaws_internal_trim_loop(out_count, out_outer, surface, index);
}

/* ------------------------------------------------------------------------ */
/*  Prepared queries                                                        */
/* ------------------------------------------------------------------------ */

/* a chord between two of a loop's samples (curve NULL: the edge from one curve's end to the next one's start), and as far as a
   point can be beside it and still make winding_part halve it */
typedef struct tq_piece
{
	qaws_curve const* curve;
	qaws_scalar t0, t1, p[2], q[2];
	qaws_scalar hi_x, lo_y, hi_y;
} tq_piece;

/* a loop's pieces, and per band of y those that reach into it, the farthest to the right first */
typedef struct tq_loop
{
	tq_piece* pieces;
	unsigned int piece_count, band_count;
	unsigned int* first;    /* band b's items: [first[b], first[b + 1]) */
	unsigned int* items;
	double lo, scale;
	int is_outer;
} tq_loop;

struct qaws_trim_query
{
	tq_loop* loops;
	unsigned int loop_count;
};

/* never falls as y grows, so a piece's bands hold every y between its ends' */
static unsigned int tq_band(tq_loop const* l, qaws_scalar y)
{
	double const b = ((double)y - l->lo) * l->scale;
	return b >= l->band_count ? l->band_count - 1 : b > 0 ? (unsigned int)b : 0;
}

static void tq_piece_set(tq_piece* o, qaws_curve const* curve, qaws_scalar t0, qaws_scalar const* p, qaws_scalar t1, qaws_scalar const* q)
{
	qaws_scalar const dx = p[0] < q[0] ? q[0] - p[0] : p[0] - q[0], dy = p[1] < q[1] ? q[1] - p[1] : p[1] - q[1];
	qaws_scalar const m = curve ? (dx + dy) / 2 : 0;
	o->curve = curve;
	o->t0 = t0; o->t1 = t1;
	o->p[0] = p[0]; o->p[1] = p[1]; o->q[0] = q[0]; o->q[1] = q[1];
	o->hi_x = (p[0] > q[0] ? p[0] : q[0]) + m;
	o->hi_y = (p[1] > q[1] ? p[1] : q[1]) + m;
	o->lo_y = (p[1] < q[1] ? p[1] : q[1]) - m;
}

typedef struct tq_key { qaws_scalar x; unsigned int piece; } tq_key;

static int tq_cmp(void const* a, void const* b)
{
	tq_key const *x = (tq_key const*)a, *y = (tq_key const*)b;
	return x->x != y->x ? (x->x > y->x ? -1 : 1) : x->piece < y->piece ? -1 : x->piece > y->piece;
}

static qaws_status tq_loop_build(tq_loop* o, qaws_trim_loop_internal const* loop)
{
	unsigned int ci, si, i, b, n = 0;
	qaws_scalar first[2] = { QAWS_ZERO, QAWS_ZERO }, p[2] = { QAWS_ZERO, QAWS_ZERO };
	double lo = 0, hi = 0, tall = 0;
	tq_key* order;
	o->is_outer = loop->is_outer;
	o->pieces = (tq_piece*)qaws_internal_malloc(qaws_internal_mul3(sizeof(tq_piece), loop->curve_count, TRIM_SAMPLES + 1));
	if (!o->pieces)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (ci = 0; ci < loop->curve_count; ++ci)
	{
		qaws_curve const* crv = loop->curves[ci];
		qaws_range const range = qaws_curve_get_parameter_range(crv);
		qaws_scalar q[2], t0 = range.min_value;
		loop_point(q, crv, t0);
		if (ci)
			tq_piece_set(&o->pieces[n++], NULL, 0, p, 0, q);
		else
			first[0] = q[0], first[1] = q[1];
		p[0] = q[0], p[1] = q[1];
		for (si = 1; si <= TRIM_SAMPLES; ++si)
		{
			qaws_scalar const t1 = sample_at(range, si);
			loop_point(q, crv, t1);
			tq_piece_set(&o->pieces[n++], crv, t0, p, t1, q);
			t0 = t1, p[0] = q[0], p[1] = q[1];
		}
	}
	tq_piece_set(&o->pieces[n++], NULL, 0, p, 0, first);
	o->piece_count = n;
	for (i = 0; i < n; i++)
	{
		tq_piece const* q = &o->pieces[i];
		lo = i ? fmin(lo, (double)q->lo_y) : (double)q->lo_y;
		hi = i ? fmax(hi, (double)q->hi_y) : (double)q->hi_y;
		tall += (double)q->hi_y - (double)q->lo_y;
	}
	/* a band per piece, fewer where the pieces are tall: about five entries a piece at most */
	o->band_count = hi > lo && tall > 0 ? (unsigned int)fmax(1, fmin(n, 4.0 * n * (hi - lo) / tall)) : 1;
	o->lo = lo;
	o->scale = hi > lo ? o->band_count / (hi - lo) : 0;
	o->first = (unsigned int*)qaws_internal_zalloc((size_t)o->band_count + 2, sizeof(unsigned int));
	order = (tq_key*)qaws_internal_malloc(qaws_internal_mul2(sizeof(tq_key), n));
	if (o->first && order)
	{
		for (i = 0; i < n; i++)
		{
			order[i].x = o->pieces[i].hi_x; order[i].piece = i;
			for (b = tq_band(o, o->pieces[i].lo_y); b <= tq_band(o, o->pieces[i].hi_y); b++)
				o->first[b + 2]++;
		}
		for (b = 0; b < o->band_count; b++)
			o->first[b + 2] += o->first[b + 1];
		o->items = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), o->first[o->band_count + 1]));
	}
	if (o->items)
	{
		/* (first[b + 1] runs from band b's start to its end as the band fills) */
		qsort(order, n, sizeof *order, tq_cmp);
		for (i = 0; i < n; i++)
			for (b = tq_band(o, o->pieces[order[i].piece].lo_y); b <= tq_band(o, o->pieces[order[i].piece].hi_y); b++)
				o->items[o->first[b + 1]++] = order[i].piece;
	}
	qaws_internal_free(order);
	return o->items ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
}

void qaws_trim_query_destroy(qaws_trim_query* query)
{
	unsigned int i;
	if (!query)
		return;
	for (i = 0; query->loops && i < query->loop_count; i++)
	{
		qaws_internal_free(query->loops[i].pieces);
		qaws_internal_free(query->loops[i].first);
		qaws_internal_free(query->loops[i].items);
	}
	qaws_internal_free(query->loops);
	qaws_internal_free(query);
}

qaws_status qaws_trim_query_create(qaws_trim_query** out_query, qaws_surface const* trimmed_surface)
{
	qaws_surface_trim_impl const* impl;
	qaws_trim_query* query;
	qaws_status st = QAWS_STATUS_OK;
	unsigned int i;
	if (out_query)
		*out_query = NULL;
	if (!out_query || !qaws_internal_trim_base(trimmed_surface))
		return QAWS_STATUS_INVALID_ARGUMENT;
	impl = (qaws_surface_trim_impl const*)trimmed_surface->impl;
	query = (qaws_trim_query*)qaws_internal_zalloc(1, sizeof *query);
	if (!query)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	query->loop_count = impl->loop_count;
	query->loops = (tq_loop*)qaws_internal_zalloc((size_t)impl->loop_count + 1, sizeof(tq_loop));
	if (!query->loops)
		st = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < impl->loop_count && st == QAWS_STATUS_OK; i++)
		st = tq_loop_build(&query->loops[i], &impl->loops[i]);
	if (st != QAWS_STATUS_OK)
	{
		qaws_trim_query_destroy(query);
		return st;
	}
	*out_query = query;
	return QAWS_STATUS_OK;
}

/* loop_contains_point's sum over the pieces level with the point, up to the first with nothing right of it */
static int tq_loop_contains(tq_loop const* l, qaws_scalar u, qaws_scalar v)
{
	unsigned int const b = tq_band(l, v);
	unsigned int i;
	int winding = 0;
	for (i = l->first[b]; i < l->first[b + 1]; i++)
	{
		tq_piece const* q = &l->pieces[l->items[i]];
		if (u > q->hi_x)
			break;
		if (v < q->lo_y || v > q->hi_y)
			continue;
		winding += q->curve ? winding_part(q->curve, q->t0, q->p, q->t1, q->q, u, v, TRIM_DEPTH) : winding_edge(q->p[0], q->p[1], q->q[0], q->q[1], u, v);
	}
	return winding != 0;
}

int qaws_internal_trim_query_inside(qaws_trim_query const* query, qaws_scalar u, qaws_scalar v)
{
	unsigned int i;
	for (i = 0; i < query->loop_count; i++)
	{
		int const in = u == u && v == v && tq_loop_contains(&query->loops[i], u, v);
		if (in != (query->loops[i].is_outer != 0))
			return 0;
	}
	return 1;
}

typedef struct tq_job
{
	qaws_trim_query const* query;
	qaws_vec2 const* points;
	int* out;
} tq_job;

static qaws_status tq_chunk(void* user, unsigned int chunk, unsigned int begin, unsigned int end)
{
	tq_job const* j = (tq_job const*)user;
	unsigned int i;
	(void)chunk;
	for (i = begin; i < end; i++)
		j->out[i] = qaws_internal_trim_query_inside(j->query, j->points[i].x, j->points[i].y);
	return QAWS_STATUS_OK;
}

qaws_status qaws_trim_query_contains(int* out_inside, qaws_trim_query const* query, qaws_vec2 const* points, unsigned int count,
	qaws_batch_executor const* executor)
{
	tq_job j;
	if (!query || (count && (!out_inside || !points)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	j.query = query; j.points = points; j.out = out_inside;
	return qaws_internal_parallel(count, 1024, tq_chunk, &j, executor);
}
