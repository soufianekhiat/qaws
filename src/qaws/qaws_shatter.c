/*
 * Seams and shatter of 2D regions of curves (qaws_shatter.h): the seams
 * from the batch intersection of every curve, the pieces from the clip engine.
 */

#include "qaws_platform.h"
#include "qaws_shatter.h"
#include "qaws_curve_batch_intersect.h"
#include "qaws_clip_engine.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_clip_faces.h"
#include "internal/qaws_internal_progress.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include <math.h>
#include <string.h>

/* every curve of both operands, in turn: A's paths then B's */
typedef struct shr_curve
{
	qaws_curve const* curve;
	unsigned int operand, path, index; /* index: in its path */
	qaws_vec2 start, end;              /* its end points */
} shr_curve;

typedef struct shr_scene
{
	shr_curve* c;
	unsigned int n;
	unsigned int* first;               /* path p of the scene (A's then B's): curves [first[p], first[p + 1]) */
	double extent;
} shr_scene;

static qaws_vec2 shr_at(qaws_curve const* c, qaws_scalar t)
{
	qaws_eval_result_2d r;
	memset(&r, 0, sizeof r);
	qaws_curve_evaluate_2d(&r, c, t, QAWS_EVAL_FLAG_POSITION);
	return r.position;
}

static int shr_valid(qaws_path_2d const* p, unsigned int n)
{
	unsigned int i;
	if (!p || !n)
		return 0;
	for (i = 0; i < n; i++)
	{
		unsigned int k;
		if (!p[i].curve_count || !p[i].curves)
			return 0;
		for (k = 0; k < p[i].curve_count; k++)
			if (!p[i].curves[k])
				return 0;
	}
	return 1;
}

static void shr_scene_free(shr_scene* s)
{
	qaws_internal_free(s->c);
	qaws_internal_free(s->first);
	memset(s, 0, sizeof *s);
}

static qaws_status shr_scene_build(shr_scene* s, qaws_region_seam_desc const* d)
{
	unsigned int total = 0, i, k, p = 0;
	double lo[2] = { HUGE_VAL, HUGE_VAL }, hi[2] = { -HUGE_VAL, -HUGE_VAL };
	memset(s, 0, sizeof *s);
	for (i = 0; i < d->a_count; i++)
		total += d->a[i].curve_count;
	for (i = 0; i < d->b_count; i++)
		total += d->b[i].curve_count;
	s->c = (shr_curve*)qaws_internal_malloc(qaws_internal_mul2(sizeof(shr_curve), total));
	s->first = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)d->a_count + d->b_count + 1));
	if (!s->c || !s->first)
	{
		shr_scene_free(s);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < 2; k++)
	{
		qaws_path_2d const* paths = k ? d->b : d->a;
		unsigned int np = k ? d->b_count : d->a_count;
		for (i = 0; i < np; i++, p++)
		{
			unsigned int j;
			s->first[p] = s->n;
			for (j = 0; j < paths[i].curve_count; j++)
			{
				shr_curve* c = &s->c[s->n++];
				qaws_range r = qaws_curve_get_parameter_range(paths[i].curves[j]);
				c->curve = paths[i].curves[j];
				c->operand = k;
				c->path = i;
				c->index = j;
				c->start = shr_at(c->curve, r.min_value);
				c->end = shr_at(c->curve, r.max_value);
				lo[0] = fmin(lo[0], fmin((double)c->start.x, (double)c->end.x));
				lo[1] = fmin(lo[1], fmin((double)c->start.y, (double)c->end.y));
				hi[0] = fmax(hi[0], fmax((double)c->start.x, (double)c->end.x));
				hi[1] = fmax(hi[1], fmax((double)c->start.y, (double)c->end.y));
			}
		}
	}
	s->first[p] = s->n;
	s->extent = fmax(fmax(hi[0] - lo[0], hi[1] - lo[1]), 1e-300);
	return QAWS_STATUS_OK;
}

static double shr_dist(qaws_vec2 a, qaws_vec2 b)
{
	return hypot((double)a.x - (double)b.x, (double)a.y - (double)b.y);
}

/* the scene path of curve i (A's paths, then B's) */
static unsigned int shr_path_of(shr_scene const* s, qaws_region_seam_desc const* d, unsigned int i)
{
	return s->c[i].operand ? d->a_count + s->c[i].path : s->c[i].path;
}

/* curves i and j are consecutive in one path (either order, the last and the first of a closed one) and meet at q */
static int shr_joint(shr_scene const* s, qaws_region_seam_desc const* d, unsigned int i, unsigned int j, qaws_vec2 q, double near_)
{
	unsigned int p, f, e;
	int closed;
	if (s->c[i].operand != s->c[j].operand || s->c[i].path != s->c[j].path || i == j)
		return 0;
	p = shr_path_of(s, d, i);
	f = s->first[p];
	e = s->first[p + 1];
	closed = (s->c[i].operand ? d->b : d->a)[s->c[i].path].closed;
	if (j + 1 == i || (closed && j + 1 == e && i == f && e - f > 1))
	{
		unsigned int t = i;
		i = j;
		j = t;
	}
	if (i + 1 == j || (closed && i + 1 == e && j == f && e - f > 1))
		return shr_dist(s->c[i].end, q) <= near_ && shr_dist(s->c[j].start, q) <= near_;
	return 0;
}

qaws_status qaws_region_seams_2d(qaws_region_seam_point* out_points, unsigned int* out_count, qaws_region_seam_desc const* desc,
	unsigned int capacity)
{
	shr_scene s;
	qaws_curve const** curves = NULL;
	unsigned int* family = NULL;
	qaws_curve_batch_hit_2d* hits = NULL;
	qaws_vec2* ends = NULL;          /* the overlaps' end points */
	qaws_region_seam_point* kept = NULL;
	unsigned int nhits = 0, nends = 0, count = 0, i;
	qaws_curve_batch_desc bd;
	qaws_progress quiet;
	qaws_status st;
	double near_;
	if (!out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_count = 0;
	if (!desc || !desc->kinds || !shr_valid(desc->a, desc->a_count) || (desc->b_count && !shr_valid(desc->b, desc->b_count)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	st = shr_scene_build(&s, desc);
	if (st != QAWS_STATUS_OK)
		return st;
	near_ = fmax((double)desc->tolerance, (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9) * s.extent);
	curves = (qaws_curve const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve const*), s.n));
	family = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), s.n));
	if (!curves || !family)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < s.n; i++)
	{
		curves[i] = s.c[i].curve;
		family[i] = s.c[i].operand;
	}
	memset(&bd, 0, sizeof bd);
	bd.curves = curves;
	bd.curve_count = s.n;
	/* only A-B wanted: curves of one operand never paired (their overlaps then unseen: none of A-B's business) */
	bd.families = (desc->kinds & (QAWS_SEAM_A_A | QAWS_SEAM_B_B)) ? NULL : family;
	bd.flags = (desc->kinds & (QAWS_SEAM_A_A | QAWS_SEAM_B_B)) ? QAWS_CURVE_BATCH_SELF : 0u;
	bd.flatness = desc->flatness;
	bd.executor = desc->executor;
	/* (the counting pass polls the cancel only: the reports come from the pass that writes, one run of the stages) */
	if (desc->progress)
	{
		quiet = *desc->progress;
		quiet.report = NULL;
		bd.progress = &quiet;
	}
	st = qaws_curve_batch_find_intersections_2d(NULL, &nhits, NULL, 0, &bd);
	bd.progress = desc->progress;
	if (st != QAWS_STATUS_OK && st != QAWS_STATUS_BUFFER_TOO_SMALL)
		goto done;
	if (nhits)
	{
		unsigned int got = 0;
		hits = (qaws_curve_batch_hit_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_curve_batch_hit_2d), nhits));
		ends = (qaws_vec2*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_vec2), 2 * (size_t)nhits));
		kept = (qaws_region_seam_point*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_region_seam_point), nhits));
		if (!hits || !ends || !kept)
		{
			st = QAWS_STATUS_ALLOCATION_FAILURE;
			goto done;
		}
		st = qaws_curve_batch_find_intersections_2d(hits, &got, NULL, nhits, &bd);
		if (st != QAWS_STATUS_OK)
			goto done;
		nhits = got;
	}
	st = QAWS_STATUS_OK;
	/* the overlaps' ends: meetings there are curves running together, no crossing */
	for (i = 0; i < nhits; i++)
		if (hits[i].kind == QAWS_CURVE_HIT_OVERLAP)
		{
			ends[nends++] = hits[i].position;
			ends[nends++] = shr_at(s.c[hits[i].curve_a].curve, hits[i].parameter_a_end);
		}
	for (i = 0; i < nhits; i++)
	{
		qaws_curve_batch_hit_2d const* h = &hits[i];
		shr_curve const *ca = &s.c[h->curve_a], *cb = &s.c[h->curve_b];
		unsigned int kind, k, j;
		qaws_region_seam_point pt;
		int skip = 0;
		if (h->kind == QAWS_CURVE_HIT_OVERLAP)
			continue;
		kind = ca->operand != cb->operand ? QAWS_SEAM_A_B : ca->operand ? QAWS_SEAM_B_B : QAWS_SEAM_A_A;
		if (!(desc->kinds & kind) || shr_joint(&s, desc, h->curve_a, h->curve_b, h->position, near_))
			continue;
		for (k = 0; k < nends && !skip; k++)
			skip = shr_dist(ends[k], h->position) <= near_;
		/* one point where several curves meet at one place */
		for (j = 0; j < count && !skip; j++)
			skip = kept[j].kind == kind && shr_dist(kept[j].position, h->position) <= near_;
		if (skip)
			continue;
		memset(&pt, 0, sizeof pt);
		pt.position = h->position;
		pt.kind = kind;
		{
			/* curve1: the lower operand, path, curve */
			int swap = cb->operand < ca->operand || (cb->operand == ca->operand && (cb->path < ca->path || (cb->path == ca->path && cb->index < ca->index)));
			shr_curve const *c1 = swap ? cb : ca, *c2 = swap ? ca : cb;
			pt.operand1 = c1->operand;
			pt.path1 = c1->path;
			pt.curve1 = c1->index;
			pt.t1 = swap ? h->parameter_b : h->parameter_a;
			pt.operand2 = c2->operand;
			pt.path2 = c2->path;
			pt.curve2 = c2->index;
			pt.t2 = swap ? h->parameter_a : h->parameter_b;
		}
		kept[count] = pt;
		if (out_points && count < capacity)
			out_points[count] = pt;
		count++;
	}
	*out_count = count;
	if (count > capacity)
		st = QAWS_STATUS_BUFFER_TOO_SMALL;
done:
	qaws_internal_free(curves);
	qaws_internal_free(family);
	qaws_internal_free(hits);
	qaws_internal_free(ends);
	qaws_internal_free(kept);
	shr_scene_free(&s);
	return st;
}

/* ---- shatter ---- */

typedef struct shr_piece
{
	qaws_path_2d* paths;
	unsigned int count;
	int inside;
} shr_piece;

struct qaws_region_shatter
{
	qaws_clip_result* result[4];       /* outside (A - B), inside (A n B), and A and B as read (their curves) */
	qaws_clip_result** faces;          /* B as cuts: A's faces cut along them, one result each */
	unsigned int face_count;
	shr_piece* pieces;
	unsigned int count;
};

void qaws_region_shatter_destroy(qaws_region_shatter* h)
{
	unsigned int i;
	if (!h)
		return;
	for (i = 0; i < h->count; i++)
		qaws_internal_free(h->pieces[i].paths);
	qaws_internal_free(h->pieces);
	for (i = 0; i < 4; i++)
		if (h->result[i])
			qaws_clip_result_destroy(h->result[i]);
	for (i = 0; i < h->face_count; i++)
		qaws_clip_result_destroy(h->faces[i]);
	qaws_internal_free(h->faces);
	qaws_internal_free(h);
}

unsigned int qaws_region_shatter_get_count(qaws_region_shatter const* h)
{
	return h ? h->count : 0u;
}

qaws_status qaws_region_shatter_get(qaws_path_2d const** out_paths, unsigned int* out_path_count, int* out_inside,
	qaws_region_shatter const* h, unsigned int index)
{
	if (!h || index >= h->count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_paths)
		*out_paths = h->pieces[index].paths;
	if (out_path_count)
		*out_path_count = h->pieces[index].count;
	if (out_inside)
		*out_inside = h->pieces[index].inside;
	return QAWS_STATUS_OK;
}

/* the paths of a clip result */
static qaws_status shr_result_paths(qaws_clip_result const* r, qaws_path_2d** out, unsigned int* out_count)
{
	unsigned int n = qaws_clip_result_get_path_count(r), i;
	*out = NULL;
	*out_count = n;
	if (!n)
		return QAWS_STATUS_OK;
	*out = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), n));
	if (!*out)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++)
	{
		qaws_status st = qaws_clip_result_get_path(&(*out)[i], r, i);
		if (st != QAWS_STATUS_OK)
			return st;
	}
	return QAWS_STATUS_OK;
}

/* one operand read under its own fill rule: the union of its paths alone (outer paths counter-clockwise, holes
   clockwise: winding 1 inside, 0 outside) */
static qaws_status shr_normalize(qaws_clip_result** out, qaws_path_2d const* paths, unsigned int count, qaws_fill_rule rule,
	qaws_scalar tolerance, qaws_progress const* quiet)
{
	qaws_clip_desc cd;
	memset(&cd, 0, sizeof cd);
	cd.subjects = paths;
	cd.subject_count = count;
	cd.clip_type = QAWS_CLIP_UNION;
	cd.fill_rule = rule;
	cd.tolerance = tolerance;
	return qaws_clip_execute_ex(out, &cd, quiet);
}

/* each top path (even depth) of r with its holes (its children): one piece */
static qaws_status shr_take_pieces(qaws_region_shatter* h, qaws_clip_result const* r, int inside)
{
	unsigned int n = qaws_clip_result_get_path_count(r), i, j;
	for (i = 0; i < n; i++)
	{
		shr_piece* pc;
		unsigned int holes = 0;
		if (qaws_clip_result_is_hole(r, i))
			continue;
		for (j = 0; j < n; j++)
			holes += qaws_clip_result_get_parent(r, j) == i;
		pc = &h->pieces[h->count];
		pc->paths = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (size_t)holes + 1));
		if (!pc->paths)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		pc->inside = inside;
		pc->count = 0;
		h->count++;
		qaws_clip_result_get_path(&pc->paths[pc->count++], r, i);
		for (j = 0; j < n; j++)
			if (qaws_clip_result_get_parent(r, j) == i)
				qaws_clip_result_get_path(&pc->paths[pc->count++], r, j);
	}
	return QAWS_STATUS_OK;
}

static char const* const shr_shatter_stages[] = { "normalize", "clip" };

qaws_status qaws_region_shatter_create_2d(qaws_region_shatter** out_shatter, qaws_region_seam_desc const* desc)
{
	qaws_region_shatter* h;
	qaws_clip_result *na = NULL, *nb = NULL;
	qaws_path_2d *pa = NULL, *pb = NULL;
	unsigned int ka = 0, kb = 0, k;
	qaws_status st;
	qaws_pg g;
	qaws_progress quiet;
	qaws_progress const* qp = NULL;
	if (!out_shatter)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_shatter = NULL;
	if (!desc || !shr_valid(desc->a, desc->a_count) || !shr_valid(desc->b, desc->b_count))
		return QAWS_STATUS_INVALID_ARGUMENT;
	h = (qaws_region_shatter*)qaws_internal_zalloc(1, sizeof(qaws_region_shatter));
	if (!h)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	/* the reports are the stages' (each a clip done); the clips inside poll the cancel only */
	qaws_pg_init(&g, desc->progress, shr_shatter_stages, 2);
	if (desc->progress)
	{
		quiet = *desc->progress;
		quiet.report = NULL;
		qp = &quiet;
	}
	st = qaws_pg_stage(&g, 0, desc->b_is_region ? 2u : 1u) ? QAWS_STATUS_CANCELLED
		: shr_normalize(&na, desc->a, desc->a_count, desc->a_rule, desc->tolerance, qp);
	if (st == QAWS_STATUS_OK && desc->b_is_region)
	{
		QAWS_PG_STEP(&g, 1);
		st = shr_normalize(&nb, desc->b, desc->b_count, desc->b_rule, desc->tolerance, qp);
	}
	if (st == QAWS_STATUS_OK && qaws_pg_stage(&g, 1, desc->b_is_region ? 2u : 1u))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK)
		st = shr_result_paths(na, &pa, &ka);
	if (st == QAWS_STATUS_OK && nb)
		st = shr_result_paths(nb, &pb, &kb);
	if (st == QAWS_STATUS_OK && !desc->b_is_region && ka)
	{
		/* B's curves with no inside: A's region cut along them, every face of it a piece, not told inside or out */
		qaws_clip_desc cd;
		unsigned int most = 0, f;
		memset(&cd, 0, sizeof cd);
		cd.subjects = pa;
		cd.subject_count = ka;
		cd.fill_rule = QAWS_FILL_NON_ZERO;
		cd.tolerance = desc->tolerance;
		cd.executor = desc->executor;
		st = qaws_internal_clip_cut_faces(&h->faces, &h->face_count, &cd, desc->b, desc->b_count);
		for (f = 0; f < h->face_count && st == QAWS_STATUS_OK; f++)
			most += qaws_clip_result_get_path_count(h->faces[f]);
		h->pieces = most ? (shr_piece*)qaws_internal_zalloc(most, sizeof(shr_piece)) : NULL;
		if (st == QAWS_STATUS_OK && most && !h->pieces)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		for (f = 0; f < h->face_count && st == QAWS_STATUS_OK; f++)
			st = shr_take_pieces(h, h->faces[f], -1);
	}
	for (k = 0; k < 2 && st == QAWS_STATUS_OK && desc->b_is_region; k++)
	{
		qaws_clip_desc cd;
		memset(&cd, 0, sizeof cd);
		cd.subjects = pa;
		cd.subject_count = ka;
		cd.clips = pb;
		cd.clip_count = kb;
		cd.clip_type = k ? QAWS_CLIP_INTERSECTION : QAWS_CLIP_DIFFERENCE;
		cd.fill_rule = QAWS_FILL_NON_ZERO;
		cd.tolerance = desc->tolerance;
		cd.executor = desc->executor;
		QAWS_PG_STEP(&g, k);
		if (!ka) /* nothing of A: no piece */
			continue;
		st = qaws_clip_execute_ex(&h->result[k], &cd, qp);
	}
	if (st == QAWS_STATUS_OK && desc->b_is_region)
	{
		unsigned int most = 0;
		for (k = 0; k < 2; k++)
			if (h->result[k])
				most += qaws_clip_result_get_path_count(h->result[k]);
		h->pieces = most ? (shr_piece*)qaws_internal_zalloc(most, sizeof(shr_piece)) : NULL;
		if (most && !h->pieces)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < 2 && st == QAWS_STATUS_OK; k++)
		if (h->result[k])
			st = shr_take_pieces(h, h->result[k], (int)k);
	qaws_internal_free(pa);
	qaws_internal_free(pb);
	h->result[2] = na; /* (kept: the pieces may be its curves) */
	h->result[3] = nb;
	if (st == QAWS_STATUS_OK && g.p && qaws_pg_poll(&g))
		st = QAWS_STATUS_CANCELLED;
	if (st == QAWS_STATUS_OK)
		qaws_pg_end(&g);
	if (st != QAWS_STATUS_OK)
	{
		qaws_region_shatter_destroy(h);
		return st;
	}
	*out_shatter = h;
	return QAWS_STATUS_OK;
}
