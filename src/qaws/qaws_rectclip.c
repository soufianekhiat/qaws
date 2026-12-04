/*
 * Rectangle clipping and Minkowski sums on the two Boolean engines.
 */

#include "qaws_platform.h"
#include "qaws_rectclip.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_curve.h"
#include "internal/qaws_internal_clip.h"
#include "internal/qaws_internal_clip64.h"
#include "qaws_clip_engine.h"
#include "internal/qaws_internal_progress.h"
#include <stdlib.h>
#include <string.h>

/* the caller's cancel alone, for the clips and unions inside (their stages are not the call's) */
static qaws_progress const* rc_inner(qaws_progress* inner, qaws_pg const* pg)
{
	if (!pg->p || !pg->p->cancel)
		return NULL;
	memset(inner, 0, sizeof *inner);
	inner->cancel = pg->p->cancel;
	inner->user_data = pg->p->user_data;
	return inner;
}

static char const* const rc_stages[1] = { "paths" };
static char const* const mk_stages[2] = { "runs", "merge" };

/* ======================================================================== */
/*  Rectangles                                                              */
/* ======================================================================== */

static qaws_status rc_clip(qaws_scalar const rect[4], qaws_path_2d const* paths, unsigned int n, int open,
	qaws_clip_result** out, qaws_progress const* progress)
{
	qaws_pg pg;
	qaws_progress inner;
	qaws_progress const* in;
	qaws_scalar box[8];
	qaws_curve* r = NULL;
	qaws_curve const* rv;
	qaws_path_2d rp;
	qaws_clip_result* all = NULL;
	unsigned int i;
	qaws_status s;
	if (!rect || (!paths && n) || !out)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	box[0] = rect[0]; box[1] = rect[1]; box[2] = rect[2]; box[3] = rect[1];
	box[4] = rect[2]; box[5] = rect[3]; box[6] = rect[0]; box[7] = rect[3];
	qaws_pg_init(&pg, progress, rc_stages, 1);
	in = rc_inner(&inner, &pg);
	if (qaws_pg_stage(&pg, 0, n))
		return QAWS_STATUS_CANCELLED;
	if (!(rect[2] > rect[0]) || !(rect[3] > rect[1]))
	{
		s = qaws_internal_clip_result_empty(out);
		if (s == QAWS_STATUS_OK)
			qaws_pg_end(&pg);
		return s;
	}
	s = qaws_curve_create_polyline_2d(&r, box, 4, 1);
	if (s != QAWS_STATUS_OK)
		return s;
	rv = r;
	rp.curves = &rv; rp.curve_count = 1; rp.closed = 1;
	s = qaws_internal_clip_result_empty(&all);
	/* every path on its own, as Clipper2's RectClip */
	for (i = 0; i < n && s == QAWS_STATUS_OK; i++)
	{
		qaws_clip_desc d;
		qaws_clip_result* one = NULL;
		if (qaws_pg_chunk(&pg, i))
		{
			s = QAWS_STATUS_CANCELLED;
			break;
		}
		memset(&d, 0, sizeof(d));
		if (open)
		{
			d.open_subjects = &paths[i];
			d.open_subject_count = 1;
		}
		else
		{
			d.subjects = &paths[i];
			d.subject_count = 1;
		}
		d.clips = &rp;
		d.clip_count = 1;
		d.clip_type = QAWS_CLIP_INTERSECTION;
		d.fill_rule = QAWS_FILL_NON_ZERO;
		s = qaws_clip_execute_ex(&one, &d, in);
		if (s == QAWS_STATUS_OK)
			s = qaws_internal_clip_result_append(all, one);
	}
	qaws_curve_destroy(r);
	if (s != QAWS_STATUS_OK)
	{
		qaws_clip_result_destroy(all);
		return s;
	}
	qaws_pg_end(&pg);
	*out = all;
	return QAWS_STATUS_OK;
}

qaws_status qaws_rect_clip_2d(qaws_clip_result** out, qaws_scalar const rect[4], qaws_path_2d const* paths, unsigned int n,
	qaws_progress const* progress)
{
	return rc_clip(rect, paths, n, 0, out, progress);
}

qaws_status qaws_rect_clip_lines_2d(qaws_clip_result** out, qaws_scalar const rect[4], qaws_path_2d const* paths, unsigned int n,
	qaws_progress const* progress)
{
	return rc_clip(rect, paths, n, 1, out, progress);
}

static qaws_status rc_clip64(int64_t const rect[4], qaws_path_int const* paths, unsigned int n, int open, qaws_clip_int_result** out,
	qaws_progress const* progress)
{
	qaws_pg pg;
	qaws_progress inner;
	qaws_progress const* in;
	int64_t box[8];
	qaws_path_int rp;
	qaws_clip_int_result* all = NULL;
	unsigned int i;
	qaws_status s;
	if (!rect || (!paths && n) || !out)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	qaws_pg_init(&pg, progress, rc_stages, 1);
	in = rc_inner(&inner, &pg);
	if (qaws_pg_stage(&pg, 0, n))
		return QAWS_STATUS_CANCELLED;
	if (!(rect[2] > rect[0]) || !(rect[3] > rect[1]))
	{
		s = qaws_internal_clip_int_result_empty(out);
		if (s == QAWS_STATUS_OK)
			qaws_pg_end(&pg);
		return s;
	}
	box[0] = rect[0]; box[1] = rect[1]; box[2] = rect[2]; box[3] = rect[1];
	box[4] = rect[2]; box[5] = rect[3]; box[6] = rect[0]; box[7] = rect[3];
	rp.points = box;
	rp.point_count = 4;
	s = qaws_internal_clip_int_result_empty(&all);
	for (i = 0; i < n && s == QAWS_STATUS_OK; i++)
	{
		qaws_clip_int_desc d;
		qaws_clip_int_result* one = NULL;
		if (qaws_pg_chunk(&pg, i))
		{
			s = QAWS_STATUS_CANCELLED;
			break;
		}
		memset(&d, 0, sizeof(d));
		if (in)
			d.progress = *in;
		if (open) { d.open_subjects = &paths[i]; d.open_subject_count = 1; }
		else { d.subjects = &paths[i]; d.subject_count = 1; }
		d.clips = &rp;
		d.clip_count = 1;
		d.clip_type = QAWS_CLIP_INTERSECTION;
		d.fill_rule = QAWS_FILL_NON_ZERO;
		s = qaws_clip_int_execute(&one, &d);
		if (s == QAWS_STATUS_OK)
			s = qaws_internal_clip_int_result_append(all, one);
	}
	if (s != QAWS_STATUS_OK)
	{
		qaws_clip_int_result_destroy(all);
		return s;
	}
	qaws_pg_end(&pg);
	*out = all;
	return QAWS_STATUS_OK;
}

qaws_status qaws_rect_clip_int(qaws_clip_int_result** out, int64_t const rect[4], qaws_path_int const* paths, unsigned int n,
	qaws_progress const* progress)
{
	return rc_clip64(rect, paths, n, 0, out, progress);
}

qaws_status qaws_rect_clip_lines_int(qaws_clip_int_result** out, int64_t const rect[4], qaws_path_int const* paths, unsigned int n,
	qaws_progress const* progress)
{
	return rc_clip64(rect, paths, n, 1, out, progress);
}

/* ======================================================================== */
/*  Minkowski                                                               */
/* ======================================================================== */

/* the quads of path edges e0..e1-1 (q_i -> q_i+1) and every pattern edge (p_j -> p_j+1), each made
   counter-clockwise: 4 points per quad into out */
static unsigned int mk_quads(double const* pat, unsigned int np, double const* path, unsigned int nq, unsigned int e0,
	unsigned int e1, double sign, double* out)
{
	unsigned int i, j, m = 0;
	for (i = e0; i < e1; i++)
	{
		unsigned int i2 = (i + 1) % nq;
		for (j = 0; j < np; j++)
		{
			unsigned int j2 = (j + 1) % np, k;
			double q[8], area = 0.0;
			q[0] = path[2 * i] + sign * pat[2 * j];    q[1] = path[2 * i + 1] + sign * pat[2 * j + 1];
			q[2] = path[2 * i2] + sign * pat[2 * j];   q[3] = path[2 * i2 + 1] + sign * pat[2 * j + 1];
			q[4] = path[2 * i2] + sign * pat[2 * j2];  q[5] = path[2 * i2 + 1] + sign * pat[2 * j2 + 1];
			q[6] = path[2 * i] + sign * pat[2 * j2];   q[7] = path[2 * i + 1] + sign * pat[2 * j2 + 1];
			for (k = 0; k < 4; k++)
				area += q[2 * k] * q[2 * ((k + 1) % 4) + 1] - q[2 * ((k + 1) % 4)] * q[2 * k + 1];
			if (area < 0)
			{
				/* reverse to counter-clockwise */
				double t0 = q[2], t1 = q[3];
				q[2] = q[6]; q[3] = q[7];
				q[6] = t0; q[7] = t1;
			}
			memcpy(&out[8 * m], q, sizeof(q));
			m++;
		}
	}
	return m;
}

/* The quads are unioned a run of path edges at a time, then the runs' unions are merged two by two: a quad overlaps
   the quads of the path edges near it, so one union of all of them holds every crossing of every overlapping pair at
   once (gigabytes for a pattern swept along a long path), while a run's crossings are its own and a merge's are
   where two pieces of the sweep meet. */
#define MK_RUN_QUADS 512u

static unsigned int mk_run_edges(unsigned int np)
{
	return np < MK_RUN_QUADS ? MK_RUN_QUADS / np : 1;
}

/* one union of the run's quads */
static qaws_status mk_run_float(double const* pat, unsigned int np, double const* pth, unsigned int nq, unsigned int e0,
	unsigned int e1, double sign, double* quads, qaws_curve** cs, qaws_curve const** views, qaws_path_2d* paths,
	qaws_progress const* in, qaws_clip_result** out)
{
	qaws_clip_desc d;
	unsigned int nquad = mk_quads(pat, np, pth, nq, e0, e1, sign, quads), i, k;
	qaws_status s = QAWS_STATUS_OK;
	for (i = 0; i < nquad && s == QAWS_STATUS_OK; i++)
	{
		qaws_scalar q[8];
		for (k = 0; k < 8; k++) q[k] = (qaws_scalar)quads[8 * i + k];
		s = qaws_curve_create_polyline_2d(&cs[i], q, 4, 1);
		views[i] = cs[i];
		paths[i].curves = &views[i];
		paths[i].curve_count = 1;
		paths[i].closed = 1;
	}
	memset(&d, 0, sizeof d);
	d.subjects = paths;
	d.subject_count = nquad;
	d.clip_type = QAWS_CLIP_UNION;
	d.fill_rule = QAWS_FILL_NON_ZERO;
	if (s == QAWS_STATUS_OK)
		s = qaws_clip_execute_ex(out, &d, in);
	for (i = 0; i < nquad; i++)
	{
		qaws_curve_destroy(cs[i]);
		cs[i] = NULL;
	}
	return s;
}

/* the union of two unions (each operand even-odd: a union's paths are its outlines and holes) */
static qaws_status mk_merge_float(qaws_clip_result const* a, qaws_clip_result const* b, qaws_progress const* in, qaws_clip_result** out)
{
	qaws_clip_desc d;
	unsigned int na = qaws_clip_result_get_path_count(a), nb = qaws_clip_result_get_path_count(b), i;
	qaws_path_2d* p = (qaws_path_2d*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_2d), (size_t)na + nb + 1));
	qaws_status s = p ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < na && s == QAWS_STATUS_OK; i++)
		s = qaws_clip_result_get_path(&p[i], a, i);
	for (i = 0; i < nb && s == QAWS_STATUS_OK; i++)
		s = qaws_clip_result_get_path(&p[na + i], b, i);
	memset(&d, 0, sizeof d);
	d.subjects = p;
	d.subject_count = na;
	d.clips = p + na;
	d.clip_count = nb;
	d.clip_type = QAWS_CLIP_UNION;
	d.fill_rule = QAWS_FILL_EVEN_ODD;
	if (s == QAWS_STATUS_OK)
		s = qaws_clip_execute_ex(out, &d, in);
	qaws_internal_free(p);
	return s;
}

static qaws_status mk_float(qaws_scalar const* pattern, unsigned int np, qaws_scalar const* path, unsigned int nq, int closed,
	double sign, qaws_clip_result** out, qaws_progress const* progress)
{
	qaws_pg pg;
	qaws_progress inner;
	qaws_progress const* in;
	double *pat, *pth, *quads;
	unsigned int edges, run, nrun, r, i, merged;
	qaws_curve** cs;
	qaws_curve const** views;
	qaws_path_2d* paths;
	qaws_clip_result** part;
	qaws_status s = QAWS_STATUS_OK;
	if (!pattern || !path || !out || np < 1 || nq < 1)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	edges = nq >= 2 ? (closed ? nq : nq - 1) : 0;
	run = mk_run_edges(np);
	nrun = edges ? (edges + run - 1) / run : 1;
	qaws_pg_init(&pg, progress, mk_stages, 2);
	in = rc_inner(&inner, &pg);
	if (qaws_pg_stage(&pg, 0, nrun))
		return QAWS_STATUS_CANCELLED;
	pat = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, np));
	pth = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 2, nq));
	quads = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 8, (size_t)run * np + 1));
	cs = (qaws_curve**)qaws_internal_zalloc((size_t)run * np + 1, sizeof(qaws_curve*));
	views = (qaws_curve const**)qaws_internal_zalloc((size_t)run * np + 1, sizeof(qaws_curve*));
	paths = (qaws_path_2d*)qaws_internal_zalloc((size_t)run * np + 1, sizeof(qaws_path_2d));
	part = (qaws_clip_result**)qaws_internal_zalloc(nrun, sizeof(qaws_clip_result*));
	if (!pat || !pth || !quads || !cs || !views || !paths || !part)
		s = QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; s == QAWS_STATUS_OK && i < 2 * np; i++) pat[i] = pattern[i];
	for (i = 0; s == QAWS_STATUS_OK && i < 2 * nq; i++) pth[i] = path[i];
	for (r = 0; r < nrun && s == QAWS_STATUS_OK; r++)
	{
		unsigned int e0 = r * run, e1 = e0 + run < edges ? e0 + run : edges;
		s = qaws_pg_chunk(&pg, r) ? QAWS_STATUS_CANCELLED : mk_run_float(pat, np, pth, nq, e0, e1, sign, quads, cs, views, paths, in, &part[r]);
	}
	qaws_internal_free(cs); qaws_internal_free((void*)views); qaws_internal_free(paths);
	qaws_internal_free(pat); qaws_internal_free(pth); qaws_internal_free(quads);
	/* neighbours merged, level by level */
	merged = 0;
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, nrun - 1))
		s = QAWS_STATUS_CANCELLED;
	while (nrun > 1 && s == QAWS_STATUS_OK)
	{
		unsigned int m = 0;
		for (r = 0; r < nrun; r += 2)
		{
			qaws_clip_result* u = part[r];
			if (r + 1 < nrun && s == QAWS_STATUS_OK)
			{
				u = NULL;
				s = qaws_pg_chunk(&pg, merged++) ? QAWS_STATUS_CANCELLED : mk_merge_float(part[r], part[r + 1], in, &u);
				qaws_clip_result_destroy(part[r]);
				qaws_clip_result_destroy(part[r + 1]);
			}
			else if (r + 1 < nrun)
				qaws_clip_result_destroy(part[r + 1]);
			part[r] = part[r + 1 < nrun ? r + 1 : r] = NULL;
			part[m++] = u;
		}
		nrun = m;
	}
	if (s == QAWS_STATUS_OK)
	{
		qaws_pg_end(&pg);
		*out = part[0];
	}
	else
		for (r = 0; part && r < nrun; r++)
			qaws_clip_result_destroy(part[r]);
	qaws_internal_free(part);
	return s;
}

/* one union of the run's quads (int64) */
static qaws_status mk_run_64(int64_t const* pattern, unsigned int np, int64_t const* path, unsigned int nq, unsigned int e0,
	unsigned int e1, int64_t sg, int64_t* q64, qaws_path_int* paths, qaws_progress const* in, qaws_clip_int_result** out)
{
	qaws_clip_int_desc d;
	unsigned int i, j, m = 0;
	for (i = e0; i < e1; i++)
	{
		unsigned int i2 = (i + 1) % nq;
		for (j = 0; j < np; j++)
		{
			unsigned int j2 = (j + 1) % np;
			int64_t* q = &q64[8 * m];
			q[0] = path[2 * i] + sg * pattern[2 * j];    q[1] = path[2 * i + 1] + sg * pattern[2 * j + 1];
			q[2] = path[2 * i2] + sg * pattern[2 * j];   q[3] = path[2 * i2 + 1] + sg * pattern[2 * j + 1];
			q[4] = path[2 * i2] + sg * pattern[2 * j2];  q[5] = path[2 * i2 + 1] + sg * pattern[2 * j2 + 1];
			q[6] = path[2 * i] + sg * pattern[2 * j2];   q[7] = path[2 * i + 1] + sg * pattern[2 * j2 + 1];
			if (qaws_path_int_area2(q, 4) < 0)
			{
				int64_t t0 = q[2], t1 = q[3];
				q[2] = q[6]; q[3] = q[7];
				q[6] = t0; q[7] = t1;
			}
			paths[m].points = q;
			paths[m].point_count = 4;
			m++;
		}
	}
	memset(&d, 0, sizeof(d));
	if (in)
		d.progress = *in;
	d.subjects = paths;
	d.subject_count = m;
	d.clip_type = QAWS_CLIP_UNION;
	d.fill_rule = QAWS_FILL_NON_ZERO;
	return qaws_clip_int_execute(out, &d);
}

static qaws_status mk_merge_64(qaws_clip_int_result const* a, qaws_clip_int_result const* b, qaws_progress const* in,
	qaws_clip_int_result** out)
{
	unsigned int na = qaws_clip_int_result_get_path_count(a), nb = qaws_clip_int_result_get_path_count(b), i;
	qaws_path_int* p = (qaws_path_int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_int), (size_t)na + nb + 1));
	qaws_clip_int_desc d;
	qaws_status s = p ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < na && s == QAWS_STATUS_OK; i++)
		s = qaws_clip_int_result_get_path(&p[i].points, &p[i].point_count, a, i);
	for (i = 0; i < nb && s == QAWS_STATUS_OK; i++)
		s = qaws_clip_int_result_get_path(&p[na + i].points, &p[na + i].point_count, b, i);
	if (s == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof(d));
		if (in)
			d.progress = *in;
		d.subjects = p;
		d.subject_count = na;
		d.clips = p + na;
		d.clip_count = nb;
		d.clip_type = QAWS_CLIP_UNION;
		d.fill_rule = QAWS_FILL_EVEN_ODD;
		s = qaws_clip_int_execute(out, &d);
	}
	qaws_internal_free(p);
	return s;
}

static qaws_status mk_64(int64_t const* pattern, unsigned int np, int64_t const* path, unsigned int nq, int closed,
	double sign, qaws_clip_int_result** out, qaws_progress const* progress)
{
	qaws_pg pg;
	qaws_progress inner;
	qaws_progress const* in;
	unsigned int edges, run, nrun, r, merged;
	int64_t* q64;
	qaws_path_int* paths;
	qaws_clip_int_result** part;
	qaws_status s = QAWS_STATUS_OK;
	if (!pattern || !path || !out || np < 1 || nq < 1)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out = NULL;
	edges = nq >= 2 ? (closed ? nq : nq - 1) : 0;
	run = mk_run_edges(np);
	nrun = edges ? (edges + run - 1) / run : 1;
	qaws_pg_init(&pg, progress, mk_stages, 2);
	in = rc_inner(&inner, &pg);
	if (qaws_pg_stage(&pg, 0, nrun))
		return QAWS_STATUS_CANCELLED;
	q64 = (int64_t*)qaws_internal_malloc(qaws_internal_mul3(sizeof(int64_t), 8, (size_t)run * np + 1));
	paths = (qaws_path_int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_path_int), (size_t)run * np + 1));
	part = (qaws_clip_int_result**)qaws_internal_zalloc(nrun, sizeof(qaws_clip_int_result*));
	if (!q64 || !paths || !part)
		s = QAWS_STATUS_ALLOCATION_FAILURE;
	for (r = 0; r < nrun && s == QAWS_STATUS_OK; r++)
	{
		unsigned int e0 = r * run, e1 = e0 + run < edges ? e0 + run : edges;
		s = qaws_pg_chunk(&pg, r) ? QAWS_STATUS_CANCELLED : mk_run_64(pattern, np, path, nq, e0, e1, sign < 0 ? -1 : 1, q64, paths, in, &part[r]);
	}
	qaws_internal_free(q64); qaws_internal_free(paths);
	merged = 0;
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, nrun - 1))
		s = QAWS_STATUS_CANCELLED;
	while (nrun > 1 && s == QAWS_STATUS_OK)
	{
		unsigned int m = 0;
		for (r = 0; r < nrun; r += 2)
		{
			qaws_clip_int_result* u = part[r];
			if (r + 1 < nrun && s == QAWS_STATUS_OK)
			{
				u = NULL;
				s = qaws_pg_chunk(&pg, merged++) ? QAWS_STATUS_CANCELLED : mk_merge_64(part[r], part[r + 1], in, &u);
				qaws_clip_int_result_destroy(part[r]);
				qaws_clip_int_result_destroy(part[r + 1]);
			}
			else if (r + 1 < nrun)
				qaws_clip_int_result_destroy(part[r + 1]);
			part[r] = part[r + 1 < nrun ? r + 1 : r] = NULL;
			part[m++] = u;
		}
		nrun = m;
	}
	if (s == QAWS_STATUS_OK)
	{
		qaws_pg_end(&pg);
		*out = part[0];
	}
	else
		for (r = 0; part && r < nrun; r++)
			qaws_clip_int_result_destroy(part[r]);
	qaws_internal_free(part);
	return s;
}

qaws_status qaws_minkowski_sum_2d(qaws_clip_result** out, qaws_scalar const* pattern, qaws_scalar const* path, unsigned int np, unsigned int nq,
	int closed, qaws_progress const* progress)
{
	return mk_float(pattern, np, path, nq, closed, 1.0, out, progress);
}

qaws_status qaws_minkowski_diff_2d(qaws_clip_result** out, qaws_scalar const* pattern, qaws_scalar const* path, unsigned int np, unsigned int nq,
	int closed, qaws_progress const* progress)
{
	return mk_float(pattern, np, path, nq, closed, -1.0, out, progress);
}

qaws_status qaws_minkowski_sum_int(qaws_clip_int_result** out, int64_t const* pattern, int64_t const* path, unsigned int np, unsigned int nq,
	int closed, qaws_progress const* progress)
{
	return mk_64(pattern, np, path, nq, closed, 1.0, out, progress);
}

qaws_status qaws_minkowski_diff_int(qaws_clip_int_result** out, int64_t const* pattern, int64_t const* path, unsigned int np, unsigned int nq,
	int closed, qaws_progress const* progress)
{
	return mk_64(pattern, np, path, nq, closed, -1.0, out, progress);
}
