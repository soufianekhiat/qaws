#include "qaws_surface_batch.h"
#include "qaws_surface_batch_intersect.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_eval.h"
#include "qaws_surface.h"
#include "internal/qaws_internal_types.h"
#include "internal/qaws_internal_broadphase.h"
#include "internal/qaws_internal_flatten.h"
#include "internal/qaws_internal_batch.h"
#include "internal/qaws_internal_parallel.h"
#include "internal/qaws_internal_progress.h"
#include "internal/qaws_internal_surface.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "qaws_platform.h"
#include "qaws_curve_batch_intersect.h"

#define sb_dot QAWS_SFX(qaws_internal_surface_batch_sb_dot)

/*
 * Batched curve / surface intersection.
 *
 *   1. flatten every curve into chord segments and every surface into
 *      (u, v) patches (qaws_internal_flatten_*), boxes inflated by twice the
 *      measured deviation;
 *   2. one grid over all pieces (qaws_internal_broadphase); only segment /
 *      patch pairs are kept;
 *   3. the segment against the patch's two triangles, with a slack scaled by
 *      both inflations, seeds (t, u, v);
 *   4. Newton on S(u, v) - C(t) = 0, polished to rounding level;
 *   5. coincident hits of one curve / surface pair are kept once.
 */

#define SB_NEWTON_ITERS 24

#if QAWS_SCALAR_IS_FLOAT
#define SB_POS_REL ((qaws_scalar)2e-5)
#define SB_PAR_REL ((qaws_scalar)1e-4)
#define SB_STEP_REL ((qaws_scalar)1e-7)   /* Newton steps below it: converged */
#else
#define SB_POS_REL ((qaws_scalar)1e-10)
#define SB_PAR_REL ((qaws_scalar)1e-7)
#define SB_STEP_REL ((qaws_scalar)1e-15)
#endif

qaws_scalar sb_dot(qaws_scalar const* a, qaws_scalar const* b)
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* ------------------------------------------------------------------ */
/*  Prepared surface sets                                              */
/* ------------------------------------------------------------------ */

static char const* const ss_stages[] = { "flatten" };
static char const* const sc_stages[] = { "flatten", "query" };

/* the grid over a set's patches and trim pieces */
static qaws_status sf_grid(qaws_surface_set* set)
{
	unsigned int const n = set->npatch + set->npiece;
	qaws_bp_box* boxes;
	unsigned int i, k;
	qaws_status s;
	if (!n)
		return QAWS_STATUS_OK;
	boxes = (qaws_bp_box*)qaws_internal_malloc(qaws_internal_mul2(n, sizeof(qaws_bp_box)));
	if (!boxes)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < n; i++)
	{
		qaws_scalar const* lo = i < set->npatch ? set->patches[i].lo : set->pieces[i - set->npatch].lo;
		qaws_scalar const* hi = i < set->npatch ? set->patches[i].hi : set->pieces[i - set->npatch].hi;
		for (k = 0; k < 3; k++)
		{
			boxes[i].lo[k] = (double)lo[k];
			boxes[i].hi[k] = (double)hi[k];
		}
	}
	s = qaws_internal_grid_create(&set->grid, boxes, n, 3);
	qaws_internal_free(boxes);
	return s;
}

/* a trim curve's point on its surface, how it moves there (d may be NULL), and whether it is in the surface's domain */
static qaws_status sf_trim_point(qaws_scalar* uv, qaws_scalar* p, qaws_scalar* d, int* in, qaws_curve const* c, qaws_surface const* s, qaws_scalar t)
{
	qaws_range const ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
	qaws_scalar const eu = (ur.max_value - ur.min_value) * SB_PAR_REL, ev = (vr.max_value - vr.min_value) * SB_PAR_REL;
	qaws_eval_result_2d e;
	qaws_surface_eval_result r;
	qaws_status st;
	memset(&r, 0, sizeof r);
	st = qaws_curve_evaluate_2d(&e, c, t, d ? QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1 : QAWS_EVAL_FLAG_POSITION);
	if (st == QAWS_STATUS_OK)
		st = qaws_surface_evaluate(&r, s, e.position.x, e.position.y,
			d ? QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV : QAWS_SURFACE_EVAL_POSITION);
	if (st != QAWS_STATUS_OK)
		return st;
	uv[0] = e.position.x; uv[1] = e.position.y;
	p[0] = r.position.x; p[1] = r.position.y; p[2] = r.position.z;
	*in = uv[0] >= ur.min_value - eu && uv[0] <= ur.max_value + eu && uv[1] >= vr.min_value - ev && uv[1] <= vr.max_value + ev;
	if (d)
	{
		d[0] = r.du.x * e.d1.x + r.dv.x * e.d1.y;
		d[1] = r.du.y * e.d1.x + r.dv.y * e.d1.y;
		d[2] = r.du.z * e.d1.x + r.dv.z * e.d1.y;
	}
	return QAWS_STATUS_OK;
}

/* a trim curve from t0 to t1 in pieces, halved until its quarter points are within the flatness of the chord's */
static qaws_status sf_trim_split(qaws_surface_set* set, unsigned int* cap, qaws_curve const* c, unsigned int owner, qaws_scalar t0, qaws_scalar const* a,
	int a_in, qaws_scalar t1, qaws_scalar const* b, int b_in, unsigned int depth)
{
	qaws_surface const* s = set->desc.surfaces[owner];
	qaws_scalar uv[2], q[3][3], r = 0;
	int in[3];
	unsigned int i, k;
	qaws_trim_piece* o;
	for (i = 0; i < 3; i++)
	{
		qaws_scalar const w = (qaws_scalar)(i + 1) / 4;
		qaws_scalar d[3], l;
		qaws_status const st = sf_trim_point(uv, q[i], NULL, &in[i], c, s, t0 + w * (t1 - t0));
		if (st != QAWS_STATUS_OK)
			return st;
		for (k = 0; k < 3; k++)
			d[k] = q[i][k] - (a[k] + w * (b[k] - a[k]));
		l = (qaws_scalar)sqrt(sb_dot(d, d));
		r = l > r ? l : r;
	}
	if (r > set->flat && depth)
	{
		qaws_scalar const t = t0 + (t1 - t0) / 2;
		qaws_status const st = sf_trim_split(set, cap, c, owner, t0, a, a_in, t, q[1], in[1], depth - 1);
		return st != QAWS_STATUS_OK ? st : sf_trim_split(set, cap, c, owner, t, q[1], in[1], t1, b, b_in, depth - 1);
	}
	if (set->npiece == *cap)
	{
		unsigned int const n = qaws_internal_grow(*cap, (size_t)set->npiece + 1, 64);
		qaws_trim_piece* g = n ? (qaws_trim_piece*)qaws_internal_realloc(set->pieces, qaws_internal_mul2(n, sizeof *g)) : NULL;
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		set->pieces = g;
		*cap = n;
	}
	o = &set->pieces[set->npiece++];
	o->curve = c; o->owner = owner;
	o->t0 = t0; o->t1 = t1;
	o->in[0] = a_in; o->in[1] = b_in;
	for (k = 0; k < 3; k++)
	{
		o->p[0][k] = a[k]; o->p[1][k] = b[k];
		o->lo[k] = (a[k] < b[k] ? a[k] : b[k]) - 2 * r;
		o->hi[k] = (a[k] > b[k] ? a[k] : b[k]) + 2 * r;
	}
	return QAWS_STATUS_OK;
}

/* the queries, the trim curves' pieces and the patches' kept corners */
static qaws_status sf_trims(qaws_surface_set* set)
{
	unsigned int i, l, c, k, cap = 0;
	qaws_status st = QAWS_STATUS_OK;
	set->trims = (qaws_trim_query**)qaws_internal_zalloc((size_t)set->desc.surface_count + 1, sizeof(qaws_trim_query*));
	set->kept = (unsigned char*)qaws_internal_malloc((size_t)set->npatch + 1);
	if (!set->trims || !set->kept)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < set->desc.surface_count && st == QAWS_STATUS_OK; i++)
	{
		qaws_surface const* s = set->desc.surfaces[i];
		if (!qaws_internal_trim_base(s))
			continue;
		st = qaws_trim_query_create(&set->trims[i], s);
		for (l = 0; l < qaws_internal_trim_loop_count(s) && st == QAWS_STATUS_OK; l++)
		{
			unsigned int count = 0;
			int outer;
			qaws_curve const* const* curves = qaws_internal_trim_loop(&count, &outer, s, l);
			for (c = 0; c < count && st == QAWS_STATUS_OK; c++)
			{
				/* shortcut: 32 parts to start with, more when a curve can turn away and back between their quarter points */
				qaws_range const range = curves[c]->parameter_range;
				qaws_scalar t0 = range.min_value, uv[2], a[3];
				int a_in;
				st = sf_trim_point(uv, a, NULL, &a_in, curves[c], s, t0);
				for (k = 1; k <= 32 && st == QAWS_STATUS_OK; k++)
				{
					qaws_scalar const t1 = k == 32 ? range.max_value : range.min_value + (range.max_value - range.min_value) * (qaws_scalar)k / 32;
					qaws_scalar b[3];
					int b_in;
					st = sf_trim_point(uv, b, NULL, &b_in, curves[c], s, t1);
					if (st == QAWS_STATUS_OK)
						st = sf_trim_split(set, &cap, curves[c], i, t0, a, a_in, t1, b, b_in, 16);
					t0 = t1; a_in = b_in;
					memcpy(a, b, sizeof a);
				}
			}
		}
	}
	for (i = 0; i < set->npatch && st == QAWS_STATUS_OK; i++)
	{
		qaws_flat_patch const* P = &set->patches[i];
		qaws_trim_query const* q = set->trims[P->owner];
		set->kept[i] = 0;
		for (k = 0; k < 4; k++)
			if (!q || qaws_internal_trim_query_inside(q, k & 1 ? P->u1 : P->u0, k & 2 ? P->v1 : P->v0))
				set->kept[i] |= (unsigned char)(1u << k);
	}
	return st;
}

/* is (u, v) of a surface kept? */
static int sf_kept(qaws_surface_set const* set, unsigned int surface, qaws_scalar u, qaws_scalar v)
{
	return !set->trims || !set->trims[surface] || qaws_internal_trim_query_inside(set->trims[surface], u, v);
}

qaws_status qaws_surface_set_create(qaws_surface_set** out_set, qaws_surface_batch_desc const* desc)
{
	qaws_pg g;
	qaws_surface_set* set;
	unsigned int i, n, cap = 0;
	qaws_status s = QAWS_STATUS_OK;
	if (!desc || !out_set || (desc->surface_count && !desc->surfaces))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_set = NULL;
	n = desc->surface_count;
	for (i = 0; i < n; i++)
		if (!desc->surfaces[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	set = (qaws_surface_set*)qaws_internal_zalloc(1, sizeof(qaws_surface_set));
	if (!set)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	set->desc = *desc;
	set->desc.surfaces = (qaws_surface const* const*)qaws_internal_malloc(qaws_internal_mul2((n ? n : 1), sizeof(qaws_surface*)));
	set->desc.families = desc->families ? (unsigned int const*)qaws_internal_malloc(qaws_internal_mul2((n ? n : 1), sizeof(unsigned int))) : NULL;
	if (!set->desc.surfaces || (desc->families && !set->desc.families))
	{
		qaws_surface_set_destroy(set);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	memcpy((void*)set->desc.surfaces, desc->surfaces, n * sizeof(qaws_surface*));
	if (desc->families)
		memcpy((void*)set->desc.families, desc->families, n * sizeof(unsigned int));
	set->desc.progress = NULL;   /* (not kept: the queries take their own) */
	set->ext = qaws_internal_flatten_extent(NULL, 0, 3, desc->surfaces, n);
	set->flat = desc->flatness > 0 ? desc->flatness : set->ext / 512;
	qaws_pg_init(&g, desc->progress, ss_stages, 1);
	if (qaws_pg_stage(&g, 0, n))
		s = QAWS_STATUS_CANCELLED;
	for (i = 0; i < n && s == QAWS_STATUS_OK; i++)
	{
		s = qaws_internal_flatten_surface(&set->patches, &set->npatch, &cap, desc->surfaces[i], set->flat, i);
		if (s == QAWS_STATUS_OK && QAWS_PG_STEP(&g, i + 1))
			s = QAWS_STATUS_CANCELLED;
	}
	if (s == QAWS_STATUS_OK && desc->trims)
		s = sf_trims(set);
	if (s == QAWS_STATUS_OK)
		s = sf_grid(set);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&g);
	if (s != QAWS_STATUS_OK)
	{
		qaws_surface_set_destroy(set);
		return s;
	}
	*out_set = set;
	return QAWS_STATUS_OK;
}

void qaws_surface_set_destroy(qaws_surface_set* set)
{
	unsigned int i;
	if (!set)
		return;
	for (i = 0; set->trims && i < set->desc.surface_count; i++)
		qaws_trim_query_destroy(set->trims[i]);
	qaws_internal_free(set->trims);
	qaws_internal_free(set->pieces);
	qaws_internal_free(set->kept);
	qaws_internal_grid_destroy(set->grid);
	qaws_internal_free((void*)set->desc.surfaces);
	qaws_internal_free((void*)set->desc.families);
	qaws_internal_free(set->patches);
	qaws_internal_free(set);
}

unsigned int qaws_surface_set_get_patch_count(qaws_surface_set const* set)
{
	return set ? set->npatch : 0;
}

#define SS_MARCH_STEPS 96

/* ------------------------------------------------------------------ */
/*  Closest points on surfaces                                         */
/* ------------------------------------------------------------------ */

#define SC_ITERS 32

/* nearest point of triangle (a, b, c) to p: barycentrics w (Ericson's regions) */
static void sc_triangle(qaws_scalar const* p, qaws_scalar const* a, qaws_scalar const* b, qaws_scalar const* c, qaws_scalar* w)
{
	qaws_scalar ab[3], ac[3], ap[3], bp[3], cp[3], d1, d2, d3, d4, d5, d6, va, vb, vc, den, v, t;
	int k;
	for (k = 0; k < 3; k++)
	{
		ab[k] = b[k] - a[k];
		ac[k] = c[k] - a[k];
		ap[k] = p[k] - a[k];
		bp[k] = p[k] - b[k];
		cp[k] = p[k] - c[k];
	}
	d1 = sb_dot(ab, ap); d2 = sb_dot(ac, ap);
	if (d1 <= 0 && d2 <= 0) { w[0] = 1; w[1] = w[2] = 0; return; }
	d3 = sb_dot(ab, bp); d4 = sb_dot(ac, bp);
	if (d3 >= 0 && d4 <= d3) { w[1] = 1; w[0] = w[2] = 0; return; }
	vc = d1 * d4 - d3 * d2;
	if (vc <= 0 && d1 >= 0 && d3 <= 0)
	{
		v = d1 / (d1 - d3);
		w[0] = 1 - v; w[1] = v; w[2] = 0;
		return;
	}
	d5 = sb_dot(ab, cp); d6 = sb_dot(ac, cp);
	if (d6 >= 0 && d5 <= d6) { w[2] = 1; w[0] = w[1] = 0; return; }
	vb = d5 * d2 - d1 * d6;
	if (vb <= 0 && d2 >= 0 && d6 <= 0)
	{
		t = d2 / (d2 - d6);
		w[0] = 1 - t; w[2] = t; w[1] = 0;
		return;
	}
	va = d3 * d6 - d5 * d4;
	if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
	{
		t = (d4 - d3) / ((d4 - d3) + (d5 - d6));
		w[1] = 1 - t; w[2] = t; w[0] = 0;
		return;
	}
	den = 1 / (va + vb + vc);
	w[1] = vb * den;
	w[2] = vc * den;
	w[0] = 1 - w[1] - w[2];
}

/* Newton on (S - p) . S_u = (S - p) . S_v = 0 from (u, v), clamped */
static qaws_scalar sc_refine(qaws_surface const* s, qaws_scalar const* p, qaws_scalar* u, qaws_scalar* v, qaws_scalar* pos)
{
	qaws_range ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
	unsigned int it, flags = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DUU | QAWS_SURFACE_EVAL_DUV | QAWS_SURFACE_EVAL_DVV;
	qaws_surface_eval_result r;
	qaws_scalar w[3];
	for (it = 0; it < SC_ITERS; it++)
	{
		qaws_scalar su[3], sv[3], suu[3], suv[3], svv[3], g0, g1, h00, h01, h11, det, du, dv;
		if (qaws_surface_evaluate(&r, s, *u, *v, flags) != QAWS_STATUS_OK)
			break;
		w[0] = r.position.x - p[0]; w[1] = r.position.y - p[1]; w[2] = r.position.z - p[2];
		su[0] = r.du.x; su[1] = r.du.y; su[2] = r.du.z;
		sv[0] = r.dv.x; sv[1] = r.dv.y; sv[2] = r.dv.z;
		suu[0] = r.duu.x; suu[1] = r.duu.y; suu[2] = r.duu.z;
		suv[0] = r.duv.x; suv[1] = r.duv.y; suv[2] = r.duv.z;
		svv[0] = r.dvv.x; svv[1] = r.dvv.y; svv[2] = r.dvv.z;
		g0 = sb_dot(w, su);
		g1 = sb_dot(w, sv);
		h00 = sb_dot(su, su) + sb_dot(w, suu);
		h01 = sb_dot(su, sv) + sb_dot(w, suv);
		h11 = sb_dot(sv, sv) + sb_dot(w, svv);
		det = h00 * h11 - h01 * h01;
		if (!(det > 0 && h00 > 0))
		{
			/* not convex here: the Gauss-Newton part only */
			h00 = sb_dot(su, su);
			h01 = sb_dot(su, sv);
			h11 = sb_dot(sv, sv);
			det = h00 * h11 - h01 * h01;
			if (!(det > 0))
				break;
		}
		/* active set: a parameter on its bound with the descent pointing out
		   stays there and the other one takes the 1D step along that edge */
		{
			int hold_u = (*u <= ur.min_value && g0 > 0) || (*u >= ur.max_value && g0 < 0);
			int hold_v = (*v <= vr.min_value && g1 > 0) || (*v >= vr.max_value && g1 < 0);
			if (hold_u && hold_v)
				break;   /* a corner where the distance grows inward */
			if (hold_u || hold_v)
			{
				qaws_scalar e = hold_v ? sb_dot(su, su) + sb_dot(w, suu) : sb_dot(sv, sv) + sb_dot(w, svv);
				if (!(e > 0))
					e = hold_v ? sb_dot(su, su) : sb_dot(sv, sv);
				if (!(e > 0))
					break;
				du = hold_v ? g0 / e : 0;
				dv = hold_u ? g1 / e : 0;
				goto step;
			}
		}
		du = (h11 * g0 - h01 * g1) / det;
		dv = (h00 * g1 - h01 * g0) / det;
		/* a parameter the step would take out of the domain stops on its
		   bound and the other one takes the 1D step along that edge */
		if ((*u - du < ur.min_value || *u - du > ur.max_value) && h11 > 0)
		{
			qaws_scalar ub = *u - du < ur.min_value ? ur.min_value : ur.max_value;
			du = *u - ub;
			dv = g1 / h11;
		}
		else if ((*v - dv < vr.min_value || *v - dv > vr.max_value) && h00 > 0)
		{
			qaws_scalar vb = *v - dv < vr.min_value ? vr.min_value : vr.max_value;
			dv = *v - vb;
			du = g0 / h00;
		}
	step:
		*u -= du;
		*v -= dv;
		if (*u < ur.min_value) *u = ur.min_value;
		if (*u > ur.max_value) *u = ur.max_value;
		if (*v < vr.min_value) *v = vr.min_value;
		if (*v > vr.max_value) *v = vr.max_value;
		if (fabs(du) <= (ur.max_value - ur.min_value) * SB_STEP_REL && fabs(dv) <= (vr.max_value - vr.min_value) * SB_STEP_REL)
			break;
	}
	qaws_surface_evaluate(&r, s, *u, *v, QAWS_SURFACE_EVAL_POSITION);
	pos[0] = r.position.x; pos[1] = r.position.y; pos[2] = r.position.z;
	w[0] = pos[0] - p[0]; w[1] = pos[1] - p[1]; w[2] = pos[2] - p[2];
	return (qaws_scalar)sqrt(sb_dot(w, w));
}

/* the nearest point of a trim piece: one of its ends, or where the way to p is square to it. HUGE_VAL: none in the domain */
static qaws_scalar sc_piece(qaws_surface const* s, qaws_trim_piece const* P, qaws_scalar const* p, qaws_scalar* u, qaws_scalar* v, qaws_scalar* pos)
{
	qaws_scalar t[2], f[2], best = (qaws_scalar)HUGE_VAL;
	unsigned int it, k;
	int side = -1;
	t[0] = P->t0; t[1] = P->t1;
	f[0] = f[1] = 0;
	for (it = 0; it < 64; it++)
	{
		qaws_scalar uv[2], q[3], d[3], w[3], l, g, at;
		int in;
		if (it < 2)
			at = t[it];
		else
		{
			/* the false position, a side's value halved when it stays put twice */
			if (!(f[0] < 0 && f[1] > 0))
				break;
			at = t[1] - f[1] * (t[1] - t[0]) / (f[1] - f[0]);
			if (!(at > t[0] && at < t[1]))
				at = t[0] + (t[1] - t[0]) / 2;
			if (!(at > t[0] && at < t[1]) || t[1] - t[0] <= (P->t1 - P->t0) * SB_STEP_REL)
				break;
		}
		if (sf_trim_point(uv, q, d, &in, P->curve, s, at) != QAWS_STATUS_OK)
			break;
		for (k = 0; k < 3; k++)
			w[k] = q[k] - p[k];
		l = (qaws_scalar)sqrt(sb_dot(w, w));
		if (in && l < best)
		{
			best = l;
			*u = uv[0]; *v = uv[1];
			pos[0] = q[0]; pos[1] = q[1]; pos[2] = q[2];
		}
		g = sb_dot(w, d);
		if (it < 2)
			f[it] = g;
		else
		{
			k = g > 0;
			t[k] = at; f[k] = g;
			if (side == (int)k)
				f[1 - k] /= 2;
			side = (int)k;
			if (g == 0)
				break;
		}
	}
	return best;
}

typedef struct sc_cand
{
	unsigned int patch;         /* npatch on: a trim piece */
	qaws_scalar lb;
} sc_cand;

typedef struct sc_ctx
{
	qaws_surface_set const* set;
	unsigned int* stamp;
	unsigned int query;
	qaws_scalar const* p;
	qaws_scalar best_ub;
	sc_cand* cand;
	unsigned int ncand, capcand;
	int failed;
} sc_ctx;

static void sc_visit(void* user, unsigned int item)
{
	sc_ctx* x = (sc_ctx*)user;
	qaws_surface_set const* S = x->set;
	qaws_flat_patch const* P = item < S->npatch ? &S->patches[item] : NULL;
	qaws_trim_piece const* T = P ? NULL : &S->pieces[item - S->npatch];
	qaws_scalar const *lo = P ? P->lo : T->lo, *hi = P ? P->hi : T->hi;
	qaws_scalar lb = 0, e;
	int k, i;
	if (x->stamp[item] == x->query)
		return;
	x->stamp[item] = x->query;
	for (k = 0; k < 3; k++)
	{
		e = x->p[k] < lo[k] ? lo[k] - x->p[k] : (x->p[k] > hi[k] ? x->p[k] - hi[k] : 0);
		lb += e * e;
	}
	lb = (qaws_scalar)sqrt(lb);
	if (lb > x->best_ub)
		return;
	/* the corners (a piece's ends) lie on the surface: an upper bound */
	for (i = 0; i < (P ? 4 : 2); i++)
	{
		qaws_scalar d[3], dd;
		if (P ? S->kept && !(S->kept[item] >> i & 1) : !T->in[i])
			continue;
		for (k = 0; k < 3; k++)
			d[k] = (P ? P->p[i][k] : T->p[i][k]) - x->p[k];
		dd = (qaws_scalar)sqrt(sb_dot(d, d));
		if (dd < x->best_ub)
			x->best_ub = dd;
	}
	if (x->ncand == x->capcand)
	{
		unsigned int cap = qaws_internal_grow(x->capcand, (size_t)x->ncand + 1, 64);
		sc_cand* g = cap ? (sc_cand*)qaws_internal_realloc(x->cand, qaws_internal_mul2(cap, sizeof(sc_cand))) : NULL;
		if (!g)
		{
			x->failed = 1;
			return;
		}
		x->cand = g;
		x->capcand = cap;
	}
	x->cand[x->ncand].patch = item;
	x->cand[x->ncand].lb = lb;
	x->ncand++;
}

static int sc_cmp(void const* a, void const* b)
{
	qaws_scalar x = ((sc_cand const*)a)->lb, y = ((sc_cand const*)b)->lb;
	return x < y ? -1 : (x > y ? 1 : 0);
}

#define SC_GRAIN 32

typedef struct sc_job
{
	qaws_surface_set const* set;
	qaws_scalar const* points;
	qaws_scalar max_distance;
	qaws_surface_batch_closest* out;
	qaws_surface_batch_stats* stats;   /* one per chunk */
} sc_job;

static qaws_status sc_chunk(void* ctx, unsigned int chunk, unsigned int begin, unsigned int end)
{
	static int const tri[2][3] = { { 0, 1, 3 }, { 0, 3, 2 } };
	sc_job const* J = (sc_job const*)ctx;
	qaws_surface_set const* S = J->set;
	unsigned int const nitem = S->npatch + S->npiece;
	qaws_surface_batch_stats* stats = &J->stats[chunk];
	sc_ctx x;
	unsigned int i, k;
	qaws_status s = QAWS_STATUS_OK;
	memset(&x, 0, sizeof(x));
	x.stamp = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(nitem, sizeof(unsigned int)));
	if (!x.stamp)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < nitem; i++)
		x.stamp[i] = ~0u;
	x.set = S;
	for (i = begin; i < end && s == QAWS_STATUS_OK; i++)
	{
		qaws_scalar const* p = J->points + 3 * i;
		qaws_scalar best = (qaws_scalar)HUGE_VAL, bu = 0, bv = 0, bp[3] = { 0, 0, 0 };
		unsigned int r, c, bsurf = QAWS_CURVE_BATCH_NONE;
		double pd[3];
		x.query = i;
		x.p = p;
		x.best_ub = J->max_distance > 0 ? J->max_distance : (qaws_scalar)HUGE_VAL;
		x.ncand = 0;
		pd[0] = (double)p[0]; pd[1] = (double)p[1]; pd[2] = (double)p[2];
		for (r = 0;; r++)
		{
			double b = qaws_internal_grid_ring(S->grid, pd, r, sc_visit, &x);
			if (x.failed)
			{
				s = QAWS_STATUS_ALLOCATION_FAILURE;
				break;
			}
			if (b == HUGE_VAL || b > (double)x.best_ub)
				break;
		}
		if (s != QAWS_STATUS_OK)
			break;
		/* nearest box first, while a box can beat the best refined point */
		qsort(x.cand, x.ncand, sizeof(sc_cand), sc_cmp);
		for (c = 0; c < x.ncand; c++)
		{
			unsigned int const item = x.cand[c].patch;
			qaws_flat_patch const* P = &S->patches[item < S->npatch ? item : 0];
			unsigned int const owner = item < S->npatch ? P->owner : S->pieces[item - S->npatch].owner;
			qaws_scalar uc[4], vc[4], wb[3], u, v, d, pos[3], seed_d = (qaws_scalar)HUGE_VAL;
			int t, ts = 0;
			qaws_scalar wsel[3] = { 1, 0, 0 };
			if (x.cand[c].lb > best || x.cand[c].lb > x.best_ub)
				break;
			stats->candidate_count++;
			stats->newton_count++;
			if (item >= S->npatch)
			{
				u = v = pos[0] = pos[1] = pos[2] = 0;
				d = sc_piece(S->desc.surfaces[owner], &S->pieces[item - S->npatch], p, &u, &v, pos);
				goto candidate;
			}
			uc[0] = P->u0; vc[0] = P->v0; uc[1] = P->u1; vc[1] = P->v0; uc[2] = P->u0; vc[2] = P->v1; uc[3] = P->u1; vc[3] = P->v1;
			/* the seed: the nearest point of the patch's two triangles */
			for (t = 0; t < 2; t++)
			{
				qaws_scalar q[3], dq[3], dd;
				sc_triangle(p, P->p[tri[t][0]], P->p[tri[t][1]], P->p[tri[t][2]], wb);
				for (k = 0; k < 3; k++)
				{
					q[k] = wb[0] * P->p[tri[t][0]][k] + wb[1] * P->p[tri[t][1]][k] + wb[2] * P->p[tri[t][2]][k];
					dq[k] = q[k] - p[k];
				}
				dd = sb_dot(dq, dq);
				if (dd < seed_d)
				{
					seed_d = dd;
					ts = t;
					wsel[0] = wb[0]; wsel[1] = wb[1]; wsel[2] = wb[2];
				}
			}
			u = wsel[0] * uc[tri[ts][0]] + wsel[1] * uc[tri[ts][1]] + wsel[2] * uc[tri[ts][2]];
			v = wsel[0] * vc[tri[ts][0]] + wsel[1] * vc[tri[ts][1]] + wsel[2] * vc[tri[ts][2]];
			d = sc_refine(S->desc.surfaces[owner], p, &u, &v, pos);
			if (!sf_kept(S, owner, u, v))
			{
				/* taken away there: the nearest is on a trim curve, or at another patch's; the corners kept stand in */
				d = (qaws_scalar)HUGE_VAL;
				for (t = 0; t < 4; t++)
				{
					qaws_scalar w[3], l;
					for (k = 0; k < 3; k++)
						w[k] = P->p[t][k] - p[k];
					l = (qaws_scalar)sqrt(sb_dot(w, w));
					if ((S->kept[item] >> t & 1) && l < d)
					{
						d = l;
						u = uc[t]; v = vc[t];
						pos[0] = P->p[t][0]; pos[1] = P->p[t][1]; pos[2] = P->p[t][2];
					}
				}
			}
		candidate:
			if (d < best || (d == best && owner < bsurf && d < (qaws_scalar)HUGE_VAL))
			{
				best = d;
				bsurf = owner;
				bu = u;
				bv = v;
				bp[0] = pos[0]; bp[1] = pos[1]; bp[2] = pos[2];
			}
		}
		if (bsurf != QAWS_CURVE_BATCH_NONE && (J->max_distance <= 0 || best <= J->max_distance))
		{
			J->out[i].surface = bsurf;
			J->out[i].u = bu;
			J->out[i].v = bv;
			J->out[i].distance = best;
			J->out[i].position.x = bp[0];
			J->out[i].position.y = bp[1];
			J->out[i].position.z = bp[2];
			stats->hit_count++;
		}
	}
	qaws_internal_free(x.stamp);
	qaws_internal_free(x.cand);
	return s;
}

static qaws_status sc_run(qaws_surface_set const* set, qaws_scalar const* points, unsigned int point_count, qaws_scalar max_distance, qaws_batch_executor const* executor, qaws_surface_batch_closest* out, qaws_surface_batch_stats* stats,
	qaws_pg* g)
{
	sc_job J;
	unsigned int i, k, nchunk;
	qaws_status s;
	memset(&J, 0, sizeof(J));
	stats->patch_count = set->npatch;
	for (i = 0; i < point_count; i++)
	{
		memset(&out[i], 0, sizeof(out[i]));
		out[i].surface = QAWS_CURVE_BATCH_NONE;
	}
	if (!set->npatch || !point_count)
		return QAWS_STATUS_OK;
	nchunk = qaws_internal_chunk_count(point_count, SC_GRAIN);
	J.stats = (qaws_surface_batch_stats*)qaws_internal_zalloc(nchunk, sizeof(qaws_surface_batch_stats));
	if (!J.stats)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	J.set = set;
	J.points = points;
	J.max_distance = max_distance;
	J.out = out;
	s = qaws_internal_parallel_pg(point_count, SC_GRAIN, sc_chunk, &J, executor, g);
	for (k = 0; k < nchunk; k++)
	{
		stats->candidate_count += J.stats[k].candidate_count;
		stats->newton_count += J.stats[k].newton_count;
		stats->hit_count += J.stats[k].hit_count;
	}
	qaws_internal_free(J.stats);
	return s;
}

qaws_status qaws_surface_batch_find_closest(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_batch_closest_desc const* desc)
{
	qaws_surface_batch_stats st;
	qaws_surface_set set;   /* of this call alone */
	unsigned int cap = 0, i;
	qaws_pg g;
	qaws_status s = QAWS_STATUS_OK;
	memset(&st, 0, sizeof(st));
	memset(&set, 0, sizeof(set));
	if (out_stats)
		*out_stats = st;
	if (!desc || (desc->surface_count && !desc->surfaces) || (desc->point_count && (!desc->points || !out_points)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->surface_count; i++)
		if (!desc->surfaces[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	set.desc.surfaces = desc->surfaces;
	set.desc.surface_count = desc->surface_count;
	set.ext = qaws_internal_flatten_extent(NULL, 0, 3, desc->surfaces, desc->surface_count);
	set.flat = desc->flatness > 0 ? desc->flatness : set.ext / 512;
	qaws_pg_init(&g, desc->progress, sc_stages, 2);
	if (qaws_pg_stage(&g, 0, desc->surface_count))
		s = QAWS_STATUS_CANCELLED;
	for (i = 0; i < desc->surface_count && s == QAWS_STATUS_OK; i++)
	{
		s = qaws_internal_flatten_surface(&set.patches, &set.npatch, &cap, desc->surfaces[i], set.flat, i);
		if (s == QAWS_STATUS_OK && QAWS_PG_STEP(&g, i + 1))
			s = QAWS_STATUS_CANCELLED;
	}
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&g, 1, desc->point_count))
		s = QAWS_STATUS_CANCELLED;
	if (s == QAWS_STATUS_OK)
		s = sf_grid(&set);
	if (s == QAWS_STATUS_OK)
		s = sc_run(&set, desc->points, desc->point_count, desc->max_distance, desc->executor, out_points, &st, &g);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&g);
	if (out_stats)
		*out_stats = st;
	qaws_internal_grid_destroy(set.grid);
	qaws_internal_free(set.patches);
	return s;
}

qaws_status qaws_surface_set_find_closest(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* points,
	unsigned int point_count,
	qaws_scalar max_distance)
{
	return qaws_surface_set_find_closest_ex(out_points, out_stats, set, points, point_count, max_distance, NULL);
}

static char const* const ssq_stages[] = { "query" };

qaws_status qaws_surface_set_find_closest_ex(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* points,
	unsigned int point_count,
	qaws_scalar max_distance,
	qaws_progress const* progress)
{
	qaws_surface_batch_stats st;
	qaws_pg g;
	qaws_status s;
	memset(&st, 0, sizeof(st));
	if (out_stats)
		*out_stats = st;
	if (!set || (point_count && (!points || !out_points)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	qaws_pg_init(&g, progress, ssq_stages, 1);
	if (qaws_pg_stage(&g, 0, point_count))
		return QAWS_STATUS_CANCELLED;
	s = sc_run(set, points, point_count, max_distance, set->desc.executor, out_points, &st, &g);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&g);
	if (out_stats)
		*out_stats = st;
	return s;
}

#define SR_GRAIN 64

/*
 * Batched curve / surface intersection.
 *
 *   1. flatten every curve into chord segments and every surface into
 *      (u, v) patches (qaws_internal_flatten_*), boxes inflated by twice the
 *      measured deviation;
 *   2. one grid over all pieces (qaws_internal_broadphase); only segment /
 *      patch pairs are kept;
 *   3. the segment against the patch's two triangles, with a slack scaled by
 *      both inflations, seeds (t, u, v);
 *   4. Newton on S(u, v) - C(t) = 0, polished to rounding level;
 *   5. coincident hits of one curve / surface pair are kept once.
 */

#define SB_NEWTON_ITERS 24

#if QAWS_SCALAR_IS_FLOAT
#define SB_POS_REL ((qaws_scalar)2e-5)
#define SB_PAR_REL ((qaws_scalar)1e-4)
#define SB_STEP_REL ((qaws_scalar)1e-7)   /* Newton steps below it: converged */
#else
#define SB_POS_REL ((qaws_scalar)1e-10)
#define SB_PAR_REL ((qaws_scalar)1e-7)
#define SB_STEP_REL ((qaws_scalar)1e-15)
#endif

typedef struct sb_hit
{
	unsigned int curve, surface;
	qaws_scalar t, u, v;
	qaws_scalar p[3];
} sb_hit;

typedef struct sb_ctx
{
	qaws_curve_surface_batch_desc const* desc;
	qaws_flat_seg* segs;
	unsigned int nseg, capseg;
	qaws_flat_patch* patches;
	unsigned int npatch, cappatch;
	sb_hit* hits;
	unsigned int nhit, caphit;
	qaws_scalar flat, pos_tol;
	qaws_surface_batch_stats stats;
	qaws_pg* pg;                     /* polled between the pair chunks (never NULL; its p NULL: no progress) */
	qaws_surface_set const* set;     /* the surfaces' (NULL: a batch's own) */
} sb_ctx;

static void sb_cross(qaws_scalar const* a, qaws_scalar const* b, qaws_scalar* c)
{
	c[0] = a[1] * b[2] - a[2] * b[1];
	c[1] = a[2] * b[0] - a[0] * b[2];
	c[2] = a[0] * b[1] - a[1] * b[0];
}

static qaws_scalar sb_det3(qaws_scalar const* a, qaws_scalar const* b, qaws_scalar const* c)
{
	qaws_scalar x[3];
	sb_cross(b, c, x);
	return sb_dot(a, x);
}

/* Newton on F(t, u, v) = S(u, v) - C(t), J = [-C', Su, Sv] */
static int sb_newton(sb_ctx* x, qaws_curve const* c, qaws_surface const* s, qaws_scalar* t, qaws_scalar* u, qaws_scalar* v, qaws_scalar* pos)
{
	qaws_range ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
	qaws_scalar tmin = c->parameter_range.min_value, tmax = c->parameter_range.max_value;
	unsigned int it, polish = 0;
	for (it = 0; it < SB_NEWTON_ITERS; it++)
	{
		qaws_scalar pc[3], dc[3], f[3], a[3], su[3], sv[3], det;
		qaws_surface_eval_result r;
		int k;
		if (qaws_internal_curve_point(pc, dc, c, 3, *t, QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1) != QAWS_STATUS_OK
			|| qaws_surface_evaluate(&r, s, *u, *v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV) != QAWS_STATUS_OK)
			return 0;
		f[0] = r.position.x - pc[0]; f[1] = r.position.y - pc[1]; f[2] = r.position.z - pc[2];
		su[0] = r.du.x; su[1] = r.du.y; su[2] = r.du.z;
		sv[0] = r.dv.x; sv[1] = r.dv.y; sv[2] = r.dv.z;
		for (k = 0; k < 3; k++)
			a[k] = -dc[k];
		/* converged: two more steps take it to rounding level */
		if (sqrt(sb_dot(f, f)) <= x->pos_tol && polish++ == 2)
		{
			pos[0] = (r.position.x + pc[0]) / 2; pos[1] = (r.position.y + pc[1]) / 2; pos[2] = (r.position.z + pc[2]) / 2;
			return 1;
		}
		det = sb_det3(a, su, sv);
		if (!(fabs(det) > (qaws_scalar)1e-12 * sqrt(sb_dot(a, a) * sb_dot(su, su) * sb_dot(sv, sv))))
		{
			if (!polish)
				return 0;
			pos[0] = (r.position.x + pc[0]) / 2; pos[1] = (r.position.y + pc[1]) / 2; pos[2] = (r.position.z + pc[2]) / 2;
			return 1;
		}
		/* Cramer: J d = f */
		*t -= sb_det3(f, su, sv) / det;
		*u -= sb_det3(a, f, sv) / det;
		*v -= sb_det3(a, su, f) / det;
		if (*t < tmin) *t = tmin;
		if (*t > tmax) *t = tmax;
		if (*u < ur.min_value) *u = ur.min_value;
		if (*u > ur.max_value) *u = ur.max_value;
		if (*v < vr.min_value) *v = vr.min_value;
		if (*v > vr.max_value) *v = vr.max_value;
	}
	return 0;
}

static qaws_status sb_push(sb_ctx* x, unsigned int curve, unsigned int surface, qaws_scalar t, qaws_scalar u, qaws_scalar v, qaws_scalar const* p)
{
	sb_hit* h;
	if (x->nhit == x->caphit)
	{
		unsigned int cap = qaws_internal_grow(x->caphit, (size_t)x->nhit + 1, 256);
		sb_hit* g = cap ? (sb_hit*)qaws_internal_realloc(x->hits, qaws_internal_mul2(cap, sizeof(sb_hit))) : NULL;
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		x->hits = g;
		x->caphit = cap;
	}
	h = &x->hits[x->nhit++];
	h->curve = curve; h->surface = surface;
	h->t = t; h->u = u; h->v = v;
	h->p[0] = p[0]; h->p[1] = p[1]; h->p[2] = p[2];
	return QAWS_STATUS_OK;
}

/* segment [a, b] against triangle (q0, q1, q2): line parameter s and
   barycentrics (b1, b2), with slack; 0 when parallel or outside */
static int sb_seg_tri(qaws_scalar const* a, qaws_scalar const* b, qaws_scalar const* q0, qaws_scalar const* q1, qaws_scalar const* q2,
	qaws_scalar eps, qaws_scalar delta, qaws_scalar* s, qaws_scalar* b1, qaws_scalar* b2)
{
	qaws_scalar d[3], e1[3], e2[3], h[3], w[3], q[3], det;
	int k;
	for (k = 0; k < 3; k++)
	{
		d[k] = b[k] - a[k];
		e1[k] = q1[k] - q0[k];
		e2[k] = q2[k] - q0[k];
		w[k] = a[k] - q0[k];
	}
	sb_cross(d, e2, h);
	det = sb_dot(e1, h);
	if (!(fabs(det) > (qaws_scalar)1e-14 * sqrt(sb_dot(d, d) * sb_dot(e1, e1) * sb_dot(e2, e2))))
		return 0;
	*b1 = sb_dot(w, h) / det;
	sb_cross(w, e1, q);
	*b2 = sb_dot(d, q) / det;
	*s = sb_dot(e2, q) / det;
	return *b1 >= -eps && *b2 >= -eps && *b1 + *b2 <= 1 + eps && *s >= -delta && *s <= 1 + delta;
}

static qaws_status sb_pair(sb_ctx* x, qaws_flat_seg const* S, qaws_flat_patch const* P)
{
	qaws_curve const* c = x->desc->curves[S->owner];
	qaws_surface const* sf = x->desc->surfaces[P->owner];
	/* triangles (00, 10, 11) and (00, 11, 01) with their (u, v) corners */
	static int const tri[2][3] = { { 0, 1, 3 }, { 0, 3, 2 } };
	qaws_scalar uc[4], vc[4], slack = P->r + S->r + x->pos_tol, size, len, d[3];
	int k, i;
	uc[0] = P->u0; vc[0] = P->v0; uc[1] = P->u1; vc[1] = P->v0;
	uc[2] = P->u0; vc[2] = P->v1; uc[3] = P->u1; vc[3] = P->v1;
	for (i = 0; i < 3; i++)
		d[i] = P->p[3][i] - P->p[0][i];
	size = (qaws_scalar)sqrt(sb_dot(d, d));
	for (i = 0; i < 3; i++)
		d[i] = S->p1[i] - S->p0[i];
	len = (qaws_scalar)sqrt(sb_dot(d, d));
	for (k = 0; k < 2; k++)
	{
		qaws_scalar s, b1, b2, t, u, v, pos[3];
		qaws_scalar eps = size > 0 ? 2 * slack / size : 1, delta = len > 0 ? 2 * slack / len : 1;
		if (!sb_seg_tri(S->p0, S->p1, P->p[tri[k][0]], P->p[tri[k][1]], P->p[tri[k][2]], eps, delta, &s, &b1, &b2))
			continue;
		x->stats.newton_count++;
		if (s < 0) s = 0;
		if (s > 1) s = 1;
		t = S->t0 + s * (S->t1 - S->t0);
		u = (1 - b1 - b2) * uc[tri[k][0]] + b1 * uc[tri[k][1]] + b2 * uc[tri[k][2]];
		v = (1 - b1 - b2) * vc[tri[k][0]] + b1 * vc[tri[k][1]] + b2 * vc[tri[k][2]];
		if (sb_newton(x, c, sf, &t, &u, &v, pos))
		{
			qaws_status st = sb_push(x, S->owner, P->owner, t, u, v, pos);
			if (st != QAWS_STATUS_OK)
				return st;
		}
	}
	return QAWS_STATUS_OK;
}

/* pieces 0..nseg-1 are segments, then patches: only mixed pairs */
static int sb_accept(void* user, unsigned int i, unsigned int j)
{
	sb_ctx const* x = (sb_ctx const*)user;
	return i < x->nseg && j >= x->nseg;
}

static qaws_status sb_visit_chunk(void* user, unsigned int chunk, unsigned int i, unsigned int j)
{
	sb_ctx* c = &((sb_ctx*)user)[chunk];
	return sb_pair(c, &c->segs[i], &c->patches[j - c->nseg]);
}

/* the segment / patch pairs, cells in chunks with their own hit lists */
static qaws_status sb_pairs(sb_ctx* x, qaws_bp_box const* boxes, unsigned int n)
{
	qaws_bp_grid* grid = NULL;
	sb_ctx* ch = NULL;
	unsigned int k, nch = 0, cand = 0;
	qaws_status s = qaws_internal_grid_create(&grid, boxes, n, 3);
	if (s == QAWS_STATUS_OK)
		nch = qaws_internal_grid_pair_chunks(grid);
	if (s == QAWS_STATUS_OK && nch)
	{
		ch = (sb_ctx*)qaws_internal_malloc(qaws_internal_mul2(nch, sizeof(sb_ctx)));
		if (!ch)
			s = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; s == QAWS_STATUS_OK && k < nch; k++)
		{
			ch[k] = *x;
			ch[k].hits = NULL;
			ch[k].nhit = ch[k].caphit = 0;
			memset(&ch[k].stats, 0, sizeof(ch[k].stats));
		}
		if (s == QAWS_STATUS_OK)
			s = qaws_internal_grid_pairs_stop(&cand, grid, boxes, sb_accept, x, sb_visit_chunk, ch, x->desc->executor, x->pg->p ? qaws_pg_stop_each : NULL,
				x->pg);
		for (k = 0; ch && k < nch; k++)
		{
			if (s == QAWS_STATUS_OK && ch[k].nhit)
			{
				sb_hit* g = (sb_hit*)qaws_internal_realloc(x->hits, qaws_internal_mul2(qaws_internal_add2(x->nhit, ch[k].nhit), sizeof(sb_hit)));
				if (!g)
					s = QAWS_STATUS_ALLOCATION_FAILURE;
				else
				{
					memcpy(g + x->nhit, ch[k].hits, ch[k].nhit * sizeof(sb_hit));
					x->hits = g;
					x->nhit += ch[k].nhit;
					x->caphit = x->nhit;
				}
			}
			x->stats.newton_count += ch[k].stats.newton_count;
			qaws_internal_free(ch[k].hits);
		}
	}
	x->stats.cell_count = grid ? qaws_internal_grid_cells(grid) : 0;
	x->stats.candidate_count = cand;
	qaws_internal_free(ch);
	qaws_internal_grid_destroy(grid);
	return s;
}

static int sb_cmp(void const* p, void const* q)
{
	sb_hit const* a = (sb_hit const*)p;
	sb_hit const* b = (sb_hit const*)q;
	if (a->curve != b->curve) return a->curve < b->curve ? -1 : 1;
	if (a->surface != b->surface) return a->surface < b->surface ? -1 : 1;
	if (a->t != b->t) return a->t < b->t ? -1 : 1;
	return 0;
}

static void sb_merge(sb_ctx* x)
{
	unsigned int i, n = 0, group = 0;
	qsort(x->hits, x->nhit, sizeof(sb_hit), sb_cmp);
	for (i = 0; i < x->nhit; i++)
	{
		sb_hit const* h = &x->hits[i];
		qaws_curve const* c = x->desc->curves[h->curve];
		qaws_scalar pt = (c->parameter_range.max_value - c->parameter_range.min_value) * SB_PAR_REL;
		unsigned int j;
		int dup = 0;
		if (n == 0 || x->hits[n - 1].curve != h->curve || x->hits[n - 1].surface != h->surface)
			group = n;
		for (j = group; j < n && !dup; j++)
		{
			sb_hit const* k = &x->hits[j];
			qaws_scalar d[3];
			d[0] = k->p[0] - h->p[0]; d[1] = k->p[1] - h->p[1]; d[2] = k->p[2] - h->p[2];
			dup = fabs(k->t - h->t) <= pt || sqrt(sb_dot(d, d)) <= 16 * x->pos_tol;
		}
		if (!dup)
			x->hits[n++] = *h;
	}
	x->nhit = n;
}

/* the grid over the prepared segments and patches, refinement, merge, output */
static qaws_status sb_solve(sb_ctx* x, qaws_curve_surface_batch_hit* out_hits, unsigned int hit_capacity, unsigned int* out_count)
{
	qaws_bp_box* boxes = NULL;
	unsigned int i, k, n;
	qaws_status s = QAWS_STATUS_OK;
	x->stats.segment_count = x->nseg;
	x->stats.patch_count = x->npatch;
	if (x->nseg && x->npatch)
	{
		boxes = (qaws_bp_box*)qaws_internal_malloc(qaws_internal_mul2((x->nseg + x->npatch), sizeof(qaws_bp_box)));
		if (!boxes)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < x->nseg + x->npatch; i++)
			for (k = 0; k < 3; k++)
			{
				boxes[i].lo[k] = (double)(i < x->nseg ? x->segs[i].lo[k] : x->patches[i - x->nseg].lo[k]);
				boxes[i].hi[k] = (double)(i < x->nseg ? x->segs[i].hi[k] : x->patches[i - x->nseg].hi[k]);
			}
		s = sb_pairs(x, boxes, x->nseg + x->npatch);
		qaws_internal_free(boxes);
	}
	if (s != QAWS_STATUS_OK)
		return s;
	sb_merge(x);
	if (x->set && x->set->trims)
	{
		for (i = n = 0; i < x->nhit; i++)
			if (sf_kept(x->set, x->hits[i].surface, x->hits[i].u, x->hits[i].v))
				x->hits[n++] = x->hits[i];
		x->nhit = n;
	}
	for (n = 0; n < x->nhit && n < hit_capacity; n++)
	{
		sb_hit const* h = &x->hits[n];
		qaws_curve_surface_batch_hit* o = &out_hits[n];
		o->curve = h->curve; o->surface = h->surface;
		o->t = h->t; o->u = h->u; o->v = h->v;
		o->position.x = h->p[0]; o->position.y = h->p[1]; o->position.z = h->p[2];
	}
	*out_count = x->nhit;
	x->stats.hit_count = x->nhit;
	return QAWS_STATUS_OK;
}

static char const* const sb_stages[2] = { "flatten", "pairs" };

qaws_status qaws_curve_surface_batch_find_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_surface_batch_desc const* desc)
{
	qaws_pg pg;
	sb_ctx x;
	qaws_scalar ext;
	unsigned int i;
	qaws_status s = QAWS_STATUS_OK;
	if (out_stats)
		memset(out_stats, 0, sizeof(*out_stats));
	if (!desc || !out_count || (!out_hits && hit_capacity) || (desc->curve_count && !desc->curves) || (desc->surface_count && !desc->surfaces))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_count = 0;
	for (i = 0; i < desc->curve_count; i++)
	{
		if (!desc->curves[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (desc->curves[i]->dimension != QAWS_DIMENSION_3D)
			return QAWS_STATUS_INVALID_DIMENSION;
	}
	for (i = 0; i < desc->surface_count; i++)
		if (!desc->surfaces[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&x, 0, sizeof(x));
	x.desc = desc;
	x.pg = &pg;
	qaws_pg_init(&pg, desc->progress, sb_stages, 2);
	if (qaws_pg_stage(&pg, 0, (unsigned long long)desc->curve_count + desc->surface_count))
		return QAWS_STATUS_CANCELLED;
	ext = qaws_internal_flatten_extent(desc->curves, desc->curve_count, 3, desc->surfaces, desc->surface_count);
	x.flat = desc->flatness > 0 ? desc->flatness : ext / 512;
	x.pos_tol = ext * SB_POS_REL;
	for (i = 0; i < desc->curve_count && s == QAWS_STATUS_OK; i++)
		s = QAWS_PG_STEP(&pg, i) ? QAWS_STATUS_CANCELLED : qaws_internal_flatten_curve(&x.segs, &x.nseg, &x.capseg, desc->curves[i], 3, x.flat, i);
	for (i = 0; i < desc->surface_count && s == QAWS_STATUS_OK; i++)
		s = QAWS_PG_STEP(&pg, (unsigned long long)desc->curve_count + i) ? QAWS_STATUS_CANCELLED
			: qaws_internal_flatten_surface(&x.patches, &x.npatch, &x.cappatch, desc->surfaces[i], x.flat, i);
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, 0))
		s = QAWS_STATUS_CANCELLED;
	if (s == QAWS_STATUS_OK)
		s = sb_solve(&x, out_hits, hit_capacity, out_count);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	if (out_stats)
		*out_stats = x.stats;
	qaws_internal_free(x.segs);
	qaws_internal_free(x.patches);
	qaws_internal_free(x.hits);
	return s;
}

qaws_status qaws_curve_set_find_surface_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	qaws_curve_set const* curves,
	qaws_surface_set const* surfaces,
	unsigned int hit_capacity)
{
	return qaws_curve_set_find_surface_intersections_ex(out_hits, out_count, out_stats, curves, surfaces, hit_capacity, NULL);
}

qaws_status qaws_curve_set_find_surface_intersections_ex(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	qaws_curve_set const* curves,
	qaws_surface_set const* surfaces,
	unsigned int hit_capacity,
	qaws_progress const* progress)
{
	qaws_pg pg;
	sb_ctx x;
	qaws_curve_surface_batch_desc d;
	qaws_status s;
	if (out_stats)
		memset(out_stats, 0, sizeof(*out_stats));
	if (!curves || !surfaces || !out_count || (!out_hits && hit_capacity))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_count = 0;
	if (curves->desc.curve_count && curves->dim != 3)
		return QAWS_STATUS_INVALID_DIMENSION;
	memset(&d, 0, sizeof(d));
	d.curves = curves->desc.curves;
	d.curve_count = curves->desc.curve_count;
	d.surfaces = surfaces->desc.surfaces;
	d.surface_count = surfaces->desc.surface_count;
	d.executor = curves->desc.executor;
	memset(&x, 0, sizeof(x));
	x.desc = &d;
	/* the prepared pieces as they are */
	x.segs = curves->segs;
	x.nseg = curves->nseg;
	x.patches = surfaces->patches;
	x.npatch = surfaces->npatch;
	x.set = surfaces;
	x.flat = curves->flat > surfaces->flat ? curves->flat : surfaces->flat;
	x.pos_tol = (curves->ext > surfaces->ext ? curves->ext : surfaces->ext) * SB_POS_REL;
	x.pg = &pg;
	qaws_pg_init(&pg, progress, sb_stages + 1, 1);
	s = qaws_pg_stage(&pg, 0, 0) ? QAWS_STATUS_CANCELLED : sb_solve(&x, out_hits, hit_capacity, out_count);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	if (out_stats)
		*out_stats = x.stats;
	qaws_internal_free(x.hits);
	return s;
}

/* ------------------------------------------------------------------ */
/*  Surfaces x surfaces                                                */
/* ------------------------------------------------------------------ */

typedef struct ss_seg
{
	unsigned int a, b;          /* surfaces, a < b */
	qaws_ssi_point p[2];
} ss_seg;

typedef struct ss_ctx
{
	qaws_surface_batch_desc const* desc;
	qaws_flat_patch* patches;
	unsigned int npatch, cappatch;
	ss_seg* segs;
	unsigned int nseg, capseg;
	qaws_scalar flat, pos_tol;
	qaws_surface_batch_stats stats;
	qaws_pg* pg;                     /* polled between the pair chunks and the chains (never NULL; its p NULL: no progress) */
} ss_ctx;

static qaws_scalar ss_det3x3(qaws_scalar m[3][3])
{
	return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
		+ m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

static void ss_finish(qaws_ssi_point* pt, qaws_surface_eval_result const* ra, qaws_surface_eval_result const* rb)
{
	pt->position.x = (ra->position.x + rb->position.x) / 2;
	pt->position.y = (ra->position.y + rb->position.y) / 2;
	pt->position.z = (ra->position.z + rb->position.z) / 2;
}

/* minimum-norm Newton on F = S_a(u1, v1) - S_b(u2, v2): dx = J^T (J J^T)^-1 F */
static int ss_newton(ss_ctx* x, qaws_surface const* sa, qaws_surface const* sb, qaws_ssi_point* pt)
{
	qaws_range ua = qaws_surface_get_u_range(sa), va = qaws_surface_get_v_range(sa);
	qaws_range ub = qaws_surface_get_u_range(sb), vb = qaws_surface_get_v_range(sb);
	unsigned int it, polish = 0, flags = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV;
	for (it = 0; it < SB_NEWTON_ITERS; it++)
	{
		qaws_surface_eval_result ra, rb;
		qaws_scalar f[3], J[4][3], M[3][3], y[3], det;
		int r, c, k;
		if (qaws_surface_evaluate(&ra, sa, pt->u1, pt->v1, flags) != QAWS_STATUS_OK || qaws_surface_evaluate(&rb, sb, pt->u2, pt->v2, flags) != QAWS_STATUS_OK)
			return 0;
		f[0] = ra.position.x - rb.position.x; f[1] = ra.position.y - rb.position.y; f[2] = ra.position.z - rb.position.z;
		/* converged: two more steps take it to rounding level */
		if (sqrt(sb_dot(f, f)) <= x->pos_tol && polish++ == 2)
		{
			ss_finish(pt, &ra, &rb);
			return 1;
		}
		J[0][0] = ra.du.x; J[0][1] = ra.du.y; J[0][2] = ra.du.z;
		J[1][0] = ra.dv.x; J[1][1] = ra.dv.y; J[1][2] = ra.dv.z;
		J[2][0] = -rb.du.x; J[2][1] = -rb.du.y; J[2][2] = -rb.du.z;
		J[3][0] = -rb.dv.x; J[3][1] = -rb.dv.y; J[3][2] = -rb.dv.z;
		for (r = 0; r < 3; r++)
			for (c = 0; c < 3; c++)
			{
				M[r][c] = 0;
				for (k = 0; k < 4; k++)
					M[r][c] += J[k][r] * J[k][c];
			}
		det = ss_det3x3(M);
		if (!(fabs(det) > (qaws_scalar)1e-14 * (M[0][0] * M[1][1] * M[2][2])))
		{
			if (!polish)
				return 0;
			ss_finish(pt, &ra, &rb);
			return 1;
		}
		for (c = 0; c < 3; c++)
		{
			qaws_scalar Mc[3][3];
			for (r = 0; r < 3; r++)
				for (k = 0; k < 3; k++)
					Mc[r][k] = k == c ? f[r] : M[r][k];
			y[c] = ss_det3x3(Mc) / det;
		}
		pt->u1 -= sb_dot(J[0], y);
		pt->v1 -= sb_dot(J[1], y);
		pt->u2 -= sb_dot(J[2], y);
		pt->v2 -= sb_dot(J[3], y);
		if (pt->u1 < ua.min_value) pt->u1 = ua.min_value;
		if (pt->u1 > ua.max_value) pt->u1 = ua.max_value;
		if (pt->v1 < va.min_value) pt->v1 = va.min_value;
		if (pt->v1 > va.max_value) pt->v1 = va.max_value;
		if (pt->u2 < ub.min_value) pt->u2 = ub.min_value;
		if (pt->u2 > ub.max_value) pt->u2 = ub.max_value;
		if (pt->v2 < vb.min_value) pt->v2 = vb.min_value;
		if (pt->v2 > vb.max_value) pt->v2 = vb.max_value;
	}
	return 0;
}

/* barycentrics of p in triangle (q0, q1, q2), projected on its plane */
static void ss_bary(qaws_scalar const* p, qaws_scalar const* q0, qaws_scalar const* q1, qaws_scalar const* q2, qaws_scalar* w)
{
	qaws_scalar v0[3], v1[3], v2[3], d00, d01, d11, d20, d21, den;
	int k;
	for (k = 0; k < 3; k++)
	{
		v0[k] = q1[k] - q0[k];
		v1[k] = q2[k] - q0[k];
		v2[k] = p[k] - q0[k];
	}
	d00 = sb_dot(v0, v0); d01 = sb_dot(v0, v1); d11 = sb_dot(v1, v1);
	d20 = sb_dot(v2, v0); d21 = sb_dot(v2, v1);
	den = d00 * d11 - d01 * d01;
	if (!(den > 0))
	{
		w[0] = 1; w[1] = w[2] = 0;
		return;
	}
	w[1] = (d11 * d20 - d01 * d21) / den;
	w[2] = (d00 * d21 - d01 * d20) / den;
	w[0] = 1 - w[1] - w[2];
}

typedef struct ss_cand
{
	qaws_scalar p[3];
	qaws_scalar wa[3], wb[3];   /* barycentrics in the triangles of A and B */
} ss_cand;

/* points where the edges of triangle e cross the plane of triangle g (or its
   vertices lie exactly on it) inside g,
   appended to out[n..4); e_is_a: e is the triangle of surface A */
static unsigned int ss_edges(qaws_scalar const* const* e, qaws_scalar const* const* g, int e_is_a, ss_cand* out, unsigned int n)
{
	qaws_scalar g1[3], g2[3], nrm[3], d[3], eps = (qaws_scalar)1e-9;
	int i, k;
	for (k = 0; k < 3; k++)
	{
		g1[k] = g[1][k] - g[0][k];
		g2[k] = g[2][k] - g[0][k];
	}
	sb_cross(g1, g2, nrm);
	for (i = 0; i < 3; i++)
	{
		qaws_scalar w[3];
		for (k = 0; k < 3; k++)
			w[k] = e[i][k] - g[0][k];
		d[i] = sb_dot(nrm, w);
	}
	for (i = 0; i < 3 && n < 4; i++)
	{
		int j = (i + 1) % 3;
		qaws_scalar s, wo[3], we[3];
		ss_cand* c;
		/* a strict crossing of edge (i, j), or vertex i exactly on the plane */
		if (d[i] == 0)
			s = 0;
		else if ((d[i] < 0 && d[j] > 0) || (d[i] > 0 && d[j] < 0))
			s = d[i] / (d[i] - d[j]);
		else
			continue;
		c = &out[n];
		for (k = 0; k < 3; k++)
			c->p[k] = e[i][k] + s * (e[j][k] - e[i][k]);
		ss_bary(c->p, g[0], g[1], g[2], wo);
		if (wo[0] < -eps || wo[1] < -eps || wo[2] < -eps)
			continue;
		we[0] = we[1] = we[2] = 0;
		we[i] = 1 - s;
		we[j] = s;
		for (k = 0; k < 3; k++)
		{
			c->wa[k] = e_is_a ? we[k] : wo[k];
			c->wb[k] = e_is_a ? wo[k] : we[k];
		}
		n++;
	}
	return n;
}

static qaws_status ss_pair(ss_ctx* x, qaws_flat_patch const* A, qaws_flat_patch const* B)
{
	static int const tri[2][3] = { { 0, 1, 3 }, { 0, 3, 2 } };
	qaws_surface const* sa = x->desc->surfaces[A->owner];
	qaws_surface const* sb = x->desc->surfaces[B->owner];
	qaws_scalar ua[4], va[4], ub[4], vb[4];
	int i, j, k;
	ua[0] = A->u0; va[0] = A->v0; ua[1] = A->u1; va[1] = A->v0; ua[2] = A->u0; va[2] = A->v1; ua[3] = A->u1; va[3] = A->v1;
	ub[0] = B->u0; vb[0] = B->v0; ub[1] = B->u1; vb[1] = B->v0; ub[2] = B->u0; vb[2] = B->v1; ub[3] = B->u1; vb[3] = B->v1;
	for (i = 0; i < 2; i++)
		for (j = 0; j < 2; j++)
		{
			qaws_scalar const* ta[3];
			qaws_scalar const* tb[3];
			ss_cand c[4];
			unsigned int n, p0 = 0, p1 = 0, q, r;
			qaws_scalar best = -1;
			ss_seg sg;
			for (k = 0; k < 3; k++)
			{
				ta[k] = A->p[tri[i][k]];
				tb[k] = B->p[tri[j][k]];
			}
			n = ss_edges(ta, tb, 1, c, 0);
			n = ss_edges(tb, ta, 0, c, n);
			if (n < 2)
				continue;
			/* the two candidates farthest apart end the segment */
			for (q = 0; q < n; q++)
				for (r = q + 1; r < n; r++)
				{
					qaws_scalar dd[3], l;
					for (k = 0; k < 3; k++)
						dd[k] = c[q].p[k] - c[r].p[k];
					l = sb_dot(dd, dd);
					if (l > best)
					{
						best = l;
						p0 = q;
						p1 = r;
					}
				}
			if (!(best > 0))
				continue;
			sg.a = A->owner;
			sg.b = B->owner;
			for (q = 0; q < 2; q++)
			{
				ss_cand const* e = &c[q ? p1 : p0];
				qaws_ssi_point* pt = &sg.p[q];
				pt->u1 = pt->v1 = pt->u2 = pt->v2 = 0;
				for (k = 0; k < 3; k++)
				{
					pt->u1 += e->wa[k] * ua[tri[i][k]];
					pt->v1 += e->wa[k] * va[tri[i][k]];
					pt->u2 += e->wb[k] * ub[tri[j][k]];
					pt->v2 += e->wb[k] * vb[tri[j][k]];
				}
				x->stats.newton_count++;
				if (!ss_newton(x, sa, sb, pt))
					break;
			}
			if (q < 2)
				continue;
			if (x->nseg == x->capseg)
			{
				unsigned int cap = qaws_internal_grow(x->capseg, (size_t)x->nseg + 1, 256);
				ss_seg* g = cap ? (ss_seg*)qaws_internal_realloc(x->segs, qaws_internal_mul2(cap, sizeof(ss_seg))) : NULL;
				if (!g)
					return QAWS_STATUS_ALLOCATION_FAILURE;
				x->segs = g;
				x->capseg = cap;
			}
			x->segs[x->nseg++] = sg;
		}
	return QAWS_STATUS_OK;
}

static int ss_accept(void* user, unsigned int i, unsigned int j)
{
	ss_ctx const* x = (ss_ctx const*)user;
	unsigned int a = x->patches[i].owner, b = x->patches[j].owner;
	return a != b && (!x->desc->families || x->desc->families[a] != x->desc->families[b]);
}

static qaws_status ss_visit_chunk(void* user, unsigned int chunk, unsigned int i, unsigned int j)
{
	ss_ctx* c = &((ss_ctx*)user)[chunk];
	return ss_pair(c, &c->patches[i], &c->patches[j]);
}

/* the patch pairs, cells in chunks with their own segment lists (merged in
   chunk order: the result does not depend on the executor) */
static qaws_status ss_pairs(ss_ctx* x, qaws_bp_box const* boxes, unsigned int n)
{
	qaws_bp_grid* grid = NULL;
	ss_ctx* ch = NULL;
	unsigned int k, nch = 0, cand = 0;
	qaws_status s = qaws_internal_grid_create(&grid, boxes, n, 3);
	if (s == QAWS_STATUS_OK)
		nch = qaws_internal_grid_pair_chunks(grid);
	if (s == QAWS_STATUS_OK && nch)
	{
		ch = (ss_ctx*)qaws_internal_malloc(qaws_internal_mul2(nch, sizeof(ss_ctx)));
		if (!ch)
			s = QAWS_STATUS_ALLOCATION_FAILURE;
		for (k = 0; s == QAWS_STATUS_OK && k < nch; k++)
		{
			ch[k] = *x;
			ch[k].segs = NULL;
			ch[k].nseg = ch[k].capseg = 0;
			memset(&ch[k].stats, 0, sizeof(ch[k].stats));
		}
		if (s == QAWS_STATUS_OK)
			s = qaws_internal_grid_pairs_stop(&cand, grid, boxes, ss_accept, x, ss_visit_chunk, ch, x->desc->executor, x->pg->p ? qaws_pg_stop_each : NULL,
				x->pg);
		for (k = 0; ch && k < nch; k++)
		{
			if (s == QAWS_STATUS_OK && ch[k].nseg)
			{
				ss_seg* g = (ss_seg*)qaws_internal_realloc(x->segs, qaws_internal_mul2((x->nseg + ch[k].nseg), sizeof(ss_seg)));
				if (!g)
					s = QAWS_STATUS_ALLOCATION_FAILURE;
				else
				{
					memcpy(g + x->nseg, ch[k].segs, ch[k].nseg * sizeof(ss_seg));
					x->segs = g;
					x->nseg += ch[k].nseg;
					x->capseg = x->nseg;
				}
			}
			x->stats.newton_count += ch[k].stats.newton_count;
			qaws_internal_free(ch[k].segs);
		}
	}
	x->stats.cell_count = grid ? qaws_internal_grid_cells(grid) : 0;
	x->stats.candidate_count = cand;
	qaws_internal_free(ch);
	qaws_internal_grid_destroy(grid);
	return s;
}

static int ss_cmp_seg(void const* p, void const* q)
{
	ss_seg const* a = (ss_seg const*)p;
	ss_seg const* b = (ss_seg const*)q;
	if (a->a != b->a) return a->a < b->a ? -1 : 1;
	if (a->b != b->b) return a->b < b->b ? -1 : 1;
	return 0;
}

typedef struct ss_end
{
	qaws_scalar x;
	unsigned int id;            /* 2 segment + end */
} ss_end;

static int ss_cmp_end(void const* p, void const* q)
{
	qaws_scalar a = ((ss_end const*)p)->x, b = ((ss_end const*)q)->x;
	return a < b ? -1 : (a > b ? 1 : 0);
}

static qaws_scalar ss_dist2(qaws_ssi_point const* p, qaws_ssi_point const* q)
{
	qaws_scalar dx = p->position.x - q->position.x, dy = p->position.y - q->position.y, dz = p->position.z - q->position.z;
	return dx * dx + dy * dy + dz * dz;
}

typedef struct ss_bridge
{
	unsigned int a, b;          /* dangling root nodes */
	qaws_scalar d2;
} ss_bridge;

static int ss_cmp_bridge(void const* p, void const* q)
{
	qaws_scalar a = ((ss_bridge const*)p)->d2, b = ((ss_bridge const*)q)->d2;
	return a < b ? -1 : (a > b ? 1 : 0);
}

static unsigned int ss_find(unsigned int* parent, unsigned int i)
{
	while (parent[i] != i)
	{
		parent[i] = parent[parent[i]];
		i = parent[i];
	}
	return i;
}

typedef struct ss_out
{
	qaws_surface_batch_curve* curves;
	unsigned int curve_cap, ncurve;
	qaws_ssi_point* points;
	unsigned int point_cap, npoint;
} ss_out;

/* one polyline; written only when the whole curve fits */
static void ss_emit(ss_out* o, unsigned int a, unsigned int b, qaws_ssi_point const* const* pts, unsigned int n, int closed)
{
	unsigned int k;
	if (o->ncurve < o->curve_cap && o->npoint + n <= o->point_cap)
	{
		qaws_surface_batch_curve* c = &o->curves[o->ncurve];
		c->surface_a = a;
		c->surface_b = b;
		c->first = o->npoint;
		c->count = n;
		c->closed = closed;
		for (k = 0; k < n; k++)
			o->points[o->npoint + k] = *pts[k];
	}
	o->ncurve++;
	o->npoint += n;
}

/* Nodes of the segment graph in parent (union-find over the 2 m end points):
   end points that coincide are joined, then each dangling end is bridged
   to its nearest dangling partner within the bridge distance, one to one,
   so runs of short segments never collapse. deg receives the final degree
   of every root. */
static qaws_status ss_nodes(ss_ctx const* x, ss_seg const* segs, unsigned int m, ss_end* ends, unsigned int* parent, unsigned int* deg)
{
	unsigned int ne = 2 * m, i, j;
	qaws_scalar tight = 64 * x->pos_tol, bridge = 4 * x->flat + 16 * x->pos_tol;
	qaws_status st = QAWS_STATUS_OK;
#define SS_PT(e) (&segs[(e) / 2].p[(e) % 2])
	memset(deg, 0, ne * sizeof(unsigned int));
	/* 1. end points that coincide (neighbouring triangle pairs compute the
	   same edge / plane point): a tight union, along a sweep in x */
	for (i = 0; i < ne; i++)
	{
		ends[i].x = SS_PT(i)->position.x;
		ends[i].id = i;
		parent[i] = i;
	}
	qsort(ends, ne, sizeof(ss_end), ss_cmp_end);
	for (i = 0; i < ne; i++)
		for (j = i + 1; j < ne && ends[j].x - ends[i].x <= tight; j++)
			if (ss_dist2(SS_PT(ends[i].id), SS_PT(ends[j].id)) <= tight * tight)
			{
				unsigned int ri = ss_find(parent, ends[i].id), rj = ss_find(parent, ends[j].id);
				if (ri != rj)
					parent[ri < rj ? rj : ri] = ri < rj ? ri : rj;
			}
	/* 2. gaps (quadtree T-junctions): each dangling end joins its nearest
	   dangling partner within the bridge distance, one to one, so runs of
	   short segments never collapse */
	for (i = 0; i < m; i++)
	{
		unsigned int u = ss_find(parent, 2 * i), v = ss_find(parent, 2 * i + 1);
		if (u != v)
		{
			deg[u]++;
			deg[v]++;
		}
	}
	{
		ss_bridge* br = NULL;
		unsigned int nbr = 0, capbr = 0;
		for (i = 0; i < ne; i++)
		{
			unsigned int ri = ss_find(parent, ends[i].id);
			if (deg[ri] != 1)
				continue;
			for (j = i + 1; j < ne && ends[j].x - ends[i].x <= bridge; j++)
			{
				unsigned int rj = ss_find(parent, ends[j].id);
				qaws_scalar d2;
				if (rj == ri || deg[rj] != 1)
					continue;
				d2 = ss_dist2(SS_PT(ends[i].id), SS_PT(ends[j].id));
				if (d2 > bridge * bridge)
					continue;
				if (nbr == capbr)
				{
					ss_bridge* g;
					unsigned int nc = qaws_internal_grow(capbr, (size_t)nbr + 1, 64);
					g = nc ? (ss_bridge*)qaws_internal_realloc(br, qaws_internal_mul2(nc, sizeof(ss_bridge))) : NULL;
					if (!g)
					{
						qaws_internal_free(br);
						st = QAWS_STATUS_ALLOCATION_FAILURE;
						goto done;
					}
					br = g;
					capbr = nc;
				}
				br[nbr].a = ri;
				br[nbr].b = rj;
				br[nbr].d2 = d2;
				nbr++;
			}
		}
		qsort(br, nbr, sizeof(ss_bridge), ss_cmp_bridge);
		for (i = 0; i < nbr; i++)
		{
			unsigned int a = br[i].a, b = br[i].b;
			if (deg[a] != 1 || deg[b] != 1 || ss_find(parent, a) != a || ss_find(parent, b) != b)
				continue;
			parent[a < b ? b : a] = a < b ? a : b;
			deg[a < b ? a : b] = 2;
			deg[a < b ? b : a] = 0;
		}
		qaws_internal_free(br);
	}
	/* final degrees */
	memset(deg, 0, ne * sizeof(unsigned int));
	for (i = 0; i < m; i++)
	{
		unsigned int u = ss_find(parent, 2 * i), v = ss_find(parent, 2 * i + 1);
		if (u != v)
		{
			deg[u]++;
			deg[v]++;
		}
	}
done:
#undef SS_PT
	return st;
}

/* is the point on a parameter boundary of either surface (a true open end)? */
static int ss_on_boundary(qaws_surface const* sa, qaws_surface const* sb, qaws_ssi_point const* p)
{
	qaws_range r[4];
	qaws_scalar v[4];
	int k;
	r[0] = qaws_surface_get_u_range(sa); r[1] = qaws_surface_get_v_range(sa);
	r[2] = qaws_surface_get_u_range(sb); r[3] = qaws_surface_get_v_range(sb);
	v[0] = p->u1; v[1] = p->v1; v[2] = p->u2; v[3] = p->v2;
	for (k = 0; k < 4; k++)
	{
		qaws_scalar e = (r[k].max_value - r[k].min_value) * SB_PAR_REL;
		if (v[k] <= r[k].min_value + e || v[k] >= r[k].max_value - e)
			return 1;
	}
	return 0;
}

static qaws_status ss_append(ss_seg** L, unsigned int* m, unsigned int* cap, unsigned int a, unsigned int b, qaws_ssi_point const* p, qaws_ssi_point const* q)
{
	if (*m == *cap)
	{
		unsigned int c = qaws_internal_grow(*cap, (size_t)*m + 1, 64);
		ss_seg* g = c ? (ss_seg*)qaws_internal_realloc(*L, qaws_internal_mul2(c, sizeof(ss_seg))) : NULL;
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		*L = g;
		*cap = c;
	}
	(*L)[*m].a = a;
	(*L)[*m].b = b;
	(*L)[*m].p[0] = *p;
	(*L)[*m].p[1] = *q;
	(*m)++;
	return QAWS_STATUS_OK;
}

/* one predictor step of length h along T = n_a x n_b (oriented by dir),
   corrected onto both surfaces */
static int ss_step(ss_ctx* x, qaws_surface const* sa, qaws_surface const* sb, qaws_ssi_point* p, qaws_scalar* dir, qaws_scalar h)
{
	unsigned int flags = QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV;
	qaws_surface_eval_result ra, rb;
	qaws_scalar au[3], av[3], bu[3], bv[3], na[3], nb[3], t[3], l, d[3];
	qaws_surface_eval_result const* rr[2];
	qaws_scalar const* uu[2];
	qaws_scalar const* vv[2];
	qaws_scalar delta[2][2];
	int k, s;
	if (qaws_surface_evaluate(&ra, sa, p->u1, p->v1, flags) != QAWS_STATUS_OK || qaws_surface_evaluate(&rb, sb, p->u2, p->v2, flags) != QAWS_STATUS_OK)
		return 0;
	au[0] = ra.du.x; au[1] = ra.du.y; au[2] = ra.du.z; av[0] = ra.dv.x; av[1] = ra.dv.y; av[2] = ra.dv.z;
	bu[0] = rb.du.x; bu[1] = rb.du.y; bu[2] = rb.du.z; bv[0] = rb.dv.x; bv[1] = rb.dv.y; bv[2] = rb.dv.z;
	sb_cross(au, av, na);
	sb_cross(bu, bv, nb);
	sb_cross(na, nb, t);
	l = (qaws_scalar)sqrt(sb_dot(t, t));
	if (!(l > 0))
		return 0;
	if (sb_dot(t, dir) < 0)
		l = -l;
	for (k = 0; k < 3; k++)
		d[k] = h * t[k] / l;
	/* parameter moves of each surface for the move d (least squares) */
	rr[0] = &ra; rr[1] = &rb;
	uu[0] = au; vv[0] = av; uu[1] = bu; vv[1] = bv;
	for (s = 0; s < 2; s++)
	{
		qaws_scalar m00 = sb_dot(uu[s], uu[s]), m01 = sb_dot(uu[s], vv[s]), m11 = sb_dot(vv[s], vv[s]);
		qaws_scalar g0 = sb_dot(uu[s], d), g1 = sb_dot(vv[s], d), det = m00 * m11 - m01 * m01;
		if (!(det > 0))
			return 0;
		delta[s][0] = (m11 * g0 - m01 * g1) / det;
		delta[s][1] = (m00 * g1 - m01 * g0) / det;
	}
	(void)rr;
	p->u1 += delta[0][0]; p->v1 += delta[0][1];
	p->u2 += delta[1][0]; p->v2 += delta[1][1];
	for (k = 0; k < 3; k++)
		dir[k] = d[k];
	return ss_newton(x, sa, sb, p);
}

#define SS_MARCH_STEPS 96

/* Gaps where the flattened triangles missed (a shallow crossing angle):
   from every dangling end off the surface boundaries, march along the
   intersection curve until another dangling end is within reach; the new
   segments are appended to *L. */
static qaws_status ss_close_gaps(ss_ctx* x, ss_seg** L, unsigned int* m, unsigned int* cap)
{
	unsigned int n0 = *m, ne = 2 * n0, i;
	qaws_scalar h = 2 * x->flat;
	qaws_surface const* sa = x->desc->surfaces[(*L)[0].a];
	qaws_surface const* sb = x->desc->surfaces[(*L)[0].b];
	unsigned int a = (*L)[0].a, b = (*L)[0].b;
	ss_end* ends = (ss_end*)qaws_internal_malloc(qaws_internal_mul2(ne, sizeof(ss_end)));
	unsigned int* parent = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(ne, sizeof(unsigned int)));
	unsigned int* deg = (unsigned int*)qaws_internal_zalloc(ne, sizeof(unsigned int));
	unsigned char* dangling = (unsigned char*)qaws_internal_zalloc(ne, 1);
	qaws_status st = QAWS_STATUS_OK;
#define SG_PT(e) (&(*L)[(e) / 2].p[(e) % 2])
	if (!ends || !parent || !deg || !dangling || n0 > 0x7FFFFFFEu)   /* 2 n0 end points count in unsigned int */
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* the nodes after joining and bridging: only real gaps remain */
	st = ss_nodes(x, *L, n0, ends, parent, deg);
	if (st != QAWS_STATUS_OK)
		goto done;
	/* dangling: a node of degree 1 off the boundaries, marked on the end
	   point whose segment leaves the node (it gives the outward direction) */
	for (i = 0; i < ne; i++)
	{
		unsigned int r = ss_find(parent, i);
		if (deg[r] == 1 && ss_find(parent, i ^ 1u) != r && !ss_on_boundary(sa, sb, SG_PT(i)))
			dangling[i] = 1;
	}
	for (i = 0; i < ne && st == QAWS_STATUS_OK; i++)
	{
		qaws_ssi_point cur, nxt;
		qaws_scalar dir[3];
		unsigned int k, e = i;
		if (!dangling[i])
			continue;
		dangling[i] = 0;
		/* the end of the segment holding the root point i */
		cur = *SG_PT(e);
		{
			qaws_ssi_point const* q = &(*L)[e / 2].p[1 - e % 2];
			dir[0] = cur.position.x - q->position.x;
			dir[1] = cur.position.y - q->position.y;
			dir[2] = cur.position.z - q->position.z;
		}
		for (k = 0; k < SS_MARCH_STEPS && st == QAWS_STATUS_OK; k++)
		{
			unsigned int t, hit = ne;
			nxt = cur;
			if (!ss_step(x, sa, sb, &nxt, dir, h))
				break;
			/* another dangling end within reach closes the gap */
			for (t = 0; t < ne; t++)
				if (dangling[t] && ss_dist2(&nxt, SG_PT(t)) <= (qaws_scalar)2.25 * h * h)
				{
					hit = t;
					break;
				}
			if (hit < ne)
			{
				qaws_ssi_point target = *SG_PT(hit);
				st = ss_append(L, m, cap, a, b, &cur, &nxt);
				if (st == QAWS_STATUS_OK)
					st = ss_append(L, m, cap, a, b, &nxt, &target);
				dangling[hit] = 0;
				break;
			}
			st = ss_append(L, m, cap, a, b, &cur, &nxt);
			if (ss_on_boundary(sa, sb, &nxt))
				break;
			cur = nxt;
		}
	}
#undef SG_PT
done:
	qaws_internal_free(ends);
	qaws_internal_free(parent);
	qaws_internal_free(deg);
	qaws_internal_free(dangling);
	return st;
}

/* chains the m segments of one surface pair into polylines */
static qaws_status ss_chain(ss_ctx* x, ss_seg const* segs, unsigned int m, ss_out* o)
{
	unsigned int ne = 2 * m, i;
	ss_end* ends = (ss_end*)qaws_internal_malloc(qaws_internal_mul2(ne, sizeof(ss_end)));
	unsigned int* parent = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(ne, sizeof(unsigned int)));
	unsigned int* deg = (unsigned int*)qaws_internal_zalloc(ne, sizeof(unsigned int));
	unsigned int* adj_start = (unsigned int*)qaws_internal_zalloc(ne + 1, sizeof(unsigned int));
	unsigned int* adj = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(ne, sizeof(unsigned int)));
	unsigned char* used = (unsigned char*)qaws_internal_zalloc(m ? m : 1, 1);
	qaws_ssi_point const** line = (qaws_ssi_point const**)qaws_internal_malloc(qaws_internal_mul2((m + 2), sizeof(qaws_ssi_point*)));
	qaws_status st = QAWS_STATUS_OK;
#define SS_PT(e) (&segs[(e) / 2].p[(e) % 2])
	if (!ends || !parent || !deg || !adj_start || !adj || !used || !line || m > 0x7FFFFFFEu)   /* 2 m + 1 end points count in unsigned int */
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	st = ss_nodes(x, segs, m, ends, parent, deg);
	if (st != QAWS_STATUS_OK)
		goto done;
	memset(deg, 0, ne * sizeof(unsigned int));
	/* graph on the root nodes: segment s joins root(2s) and root(2s + 1) */
	for (i = 0; i < m; i++)
	{
		unsigned int u = ss_find(parent, 2 * i), v = ss_find(parent, 2 * i + 1);
		if (u == v)
		{
			used[i] = 1;   /* shorter than the merge distance */
			continue;
		}
		deg[u]++;
		deg[v]++;
	}
	for (i = 0; i < ne; i++)
		adj_start[i + 1] = adj_start[i] + deg[i];
	memset(deg, 0, ne * sizeof(unsigned int));
	for (i = 0; i < m; i++)
		if (!used[i])
		{
			unsigned int u = ss_find(parent, 2 * i), v = ss_find(parent, 2 * i + 1);
			adj[adj_start[u] + deg[u]++] = i;
			adj[adj_start[v] + deg[v]++] = i;
		}
	/* walks: from ends and junctions first, then the loops */
	{
		int pass;
		for (pass = 0; pass < 2; pass++)
			for (i = 0; i < ne; i++)
			{
				unsigned int e;
				if (ss_find(parent, i) != i || deg[i] == 0 || (pass == 0 && deg[i] == 2))
					continue;
				for (e = adj_start[i]; e < adj_start[i] + deg[i]; e++)
				{
					unsigned int node = i, s = adj[e], n = 0;
					int closed = 0;
					if (used[s])
						continue;
					line[n++] = SS_PT(i);
					for (;;)
					{
						unsigned int u = ss_find(parent, 2 * s), f;
						unsigned int next = u == node ? ss_find(parent, 2 * s + 1) : u;
						used[s] = 1;
						node = next;
						if (node == i)
						{
							closed = 1;
							break;
						}
						line[n++] = SS_PT(node);
						if (deg[node] != 2)
							break;
						s = (unsigned int)-1;
						for (f = adj_start[node]; f < adj_start[node] + deg[node]; f++)
							if (!used[adj[f]])
								s = adj[f];
						if (s == (unsigned int)-1)
							break;
					}
					ss_emit(o, segs[0].a, segs[0].b, line, n, closed);
				}
			}
	}
#undef SS_PT
done:
	qaws_internal_free(ends);
	qaws_internal_free(parent);
	qaws_internal_free(deg);
	qaws_internal_free(adj_start);
	qaws_internal_free(adj);
	qaws_internal_free(used);
	qaws_internal_free(line);
	return st;
}

/* the grid over the prepared patches, segments, gap closing, chaining */
static qaws_status ss_solve(ss_ctx* x, ss_out* o)
{
	qaws_bp_box* boxes;
	unsigned int i, k, g = 0;
	qaws_status s = QAWS_STATUS_OK;
	x->stats.patch_count = x->npatch;
	if (x->npatch > 1)
	{
		boxes = (qaws_bp_box*)qaws_internal_malloc(qaws_internal_mul2(x->npatch, sizeof(qaws_bp_box)));
		if (!boxes)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		for (i = 0; i < x->npatch; i++)
			for (k = 0; k < 3; k++)
			{
				boxes[i].lo[k] = (double)x->patches[i].lo[k];
				boxes[i].hi[k] = (double)x->patches[i].hi[k];
			}
		s = ss_pairs(x, boxes, x->npatch);
		qaws_internal_free(boxes);
	}
	if (s != QAWS_STATUS_OK)
		return s;
	if (qaws_pg_stage(x->pg, x->pg->index + 1, x->nseg))
		return QAWS_STATUS_CANCELLED;
	qsort(x->segs, x->nseg, sizeof(ss_seg), ss_cmp_seg);
	for (i = 1; i <= x->nseg && s == QAWS_STATUS_OK; i++)
		if (i == x->nseg || x->segs[i].a != x->segs[g].a || x->segs[i].b != x->segs[g].b)
		{
			if (QAWS_PG_STEP(x->pg, i))
				return QAWS_STATUS_CANCELLED;
			/* the group's segments, gaps closed by marching, then chained */
			unsigned int m = i - g, cap = m;
			ss_seg* L = (ss_seg*)qaws_internal_malloc(qaws_internal_mul2(m, sizeof(ss_seg)));
			if (!L)
				return QAWS_STATUS_ALLOCATION_FAILURE;
			memcpy(L, x->segs + g, m * sizeof(ss_seg));
			s = ss_close_gaps(x, &L, &m, &cap);
			if (s == QAWS_STATUS_OK)
				s = ss_chain(x, L, m, o);
			qaws_internal_free(L);
			g = i;
		}
	x->stats.hit_count = o->npoint;
	return s;
}

static qaws_status ss_check_out(unsigned int* out_curve_count, unsigned int* out_point_count, qaws_surface_batch_curve* out_curves,
	unsigned int curve_capacity, qaws_ssi_point* out_points, unsigned int point_capacity)
{
	if (!out_curve_count || !out_point_count || (!out_curves && curve_capacity) || (!out_points && point_capacity))
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve_count = 0;
	*out_point_count = 0;
	return QAWS_STATUS_OK;
}

static char const* const sbi_stages[3] = { "flatten", "pairs", "chain" };

qaws_status qaws_surface_batch_find_intersections(
	qaws_surface_batch_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* out_points,
	unsigned int* out_point_count,
	qaws_surface_batch_stats* out_stats,
	unsigned int curve_capacity,
	unsigned int point_capacity,
	qaws_surface_batch_desc const* desc)
{
	ss_ctx x;
	ss_out o;
	qaws_scalar ext;
	unsigned int i;
	qaws_status s;
	qaws_pg pg;
	if (out_stats)
		memset(out_stats, 0, sizeof(*out_stats));
	s = ss_check_out(out_curve_count, out_point_count, out_curves, curve_capacity, out_points, point_capacity);
	if (s != QAWS_STATUS_OK || !desc || (desc->surface_count && !desc->surfaces))
		return s != QAWS_STATUS_OK ? s : QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->surface_count; i++)
		if (!desc->surfaces[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&x, 0, sizeof(x));
	memset(&o, 0, sizeof(o));
	x.desc = desc;
	x.pg = &pg;
	qaws_pg_init(&pg, desc->progress, sbi_stages, 3);
	if (qaws_pg_stage(&pg, 0, desc->surface_count))
		return QAWS_STATUS_CANCELLED;
	ext = qaws_internal_flatten_extent(NULL, 0, 3, desc->surfaces, desc->surface_count);
	x.flat = desc->flatness > 0 ? desc->flatness : ext / 512;
	x.pos_tol = ext * SB_POS_REL;
	for (i = 0; i < desc->surface_count && s == QAWS_STATUS_OK; i++)
		s = QAWS_PG_STEP(&pg, i) ? QAWS_STATUS_CANCELLED : qaws_internal_flatten_surface(&x.patches, &x.npatch, &x.cappatch, desc->surfaces[i], x.flat, i);
	o.curves = out_curves;
	o.curve_cap = curve_capacity;
	o.points = out_points;
	o.point_cap = point_capacity;
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, 0))
		s = QAWS_STATUS_CANCELLED;
	if (s == QAWS_STATUS_OK)
		s = ss_solve(&x, &o);
	if (s == QAWS_STATUS_OK)
	{
		*out_curve_count = o.ncurve;
		*out_point_count = o.npoint;
		qaws_pg_end(&pg);
	}
	if (out_stats)
		*out_stats = x.stats;
	qaws_internal_free(x.patches);
	qaws_internal_free(x.segs);
	return s;
}

qaws_status qaws_surface_set_find_intersections(
	qaws_surface_batch_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* out_points,
	unsigned int* out_point_count,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_surface_set const* other,
	unsigned int curve_capacity,
	unsigned int point_capacity)
{
	return qaws_surface_set_find_intersections_ex(out_curves, out_curve_count, out_points, out_point_count, out_stats, set, other, curve_capacity,
		point_capacity, NULL);
}

qaws_status qaws_surface_set_find_intersections_ex(
	qaws_surface_batch_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* out_points,
	unsigned int* out_point_count,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_surface_set const* other,
	unsigned int curve_capacity,
	unsigned int point_capacity,
	qaws_progress const* progress)
{
	qaws_pg pg;
	ss_ctx x;
	ss_out o;
	qaws_surface_batch_desc d;
	qaws_surface const** surfs = NULL;
	unsigned int* fam = NULL;
	qaws_flat_patch* patches = NULL;
	unsigned int na, nb, i;
	qaws_status s;
	if (out_stats)
		memset(out_stats, 0, sizeof(*out_stats));
	s = ss_check_out(out_curve_count, out_point_count, out_curves, curve_capacity, out_points, point_capacity);
	if (s != QAWS_STATUS_OK || !set)
		return s != QAWS_STATUS_OK ? s : QAWS_STATUS_INVALID_ARGUMENT;
	memset(&x, 0, sizeof(x));
	memset(&o, 0, sizeof(o));
	na = set->desc.surface_count;
	nb = other ? other->desc.surface_count : 0;
	if (!other)
	{
		/* the prepared patches as they are */
		x.desc = &set->desc;
		x.patches = set->patches;
		x.npatch = set->npatch;
		x.flat = set->flat;
		x.pos_tol = set->ext * SB_POS_REL;
	}
	else
	{
		/* both sets side by side: other's surfaces numbered after set's, in another family */
		surfs = (qaws_surface const**)qaws_internal_malloc(qaws_internal_mul2((na + nb ? na + nb : 1), sizeof(qaws_surface*)));
		fam = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2((na + nb ? na + nb : 1), sizeof(unsigned int)));
		patches = (qaws_flat_patch*)qaws_internal_malloc(qaws_internal_mul2((set->npatch + other->npatch ? set->npatch + other->npatch : 1), sizeof(qaws_flat_patch)));
		if (!surfs || !fam || !patches)
		{
			s = QAWS_STATUS_ALLOCATION_FAILURE;
			goto done;
		}
		memcpy((void*)surfs, set->desc.surfaces, na * sizeof(qaws_surface*));
		memcpy((void*)(surfs + na), other->desc.surfaces, nb * sizeof(qaws_surface*));
		for (i = 0; i < na + nb; i++)
			fam[i] = i >= na;
		memcpy(patches, set->patches, set->npatch * sizeof(qaws_flat_patch));
		memcpy(patches + set->npatch, other->patches, other->npatch * sizeof(qaws_flat_patch));
		for (i = set->npatch; i < set->npatch + other->npatch; i++)
			patches[i].owner += na;
		memset(&d, 0, sizeof(d));
		d.surfaces = surfs;
		d.surface_count = na + nb;
		d.families = fam;
		d.executor = set->desc.executor;
		x.desc = &d;
		x.patches = patches;
		x.npatch = set->npatch + other->npatch;
		x.flat = set->flat > other->flat ? set->flat : other->flat;
		x.pos_tol = (set->ext > other->ext ? set->ext : other->ext) * SB_POS_REL;
	}
	o.curves = out_curves;
	o.curve_cap = curve_capacity;
	o.points = out_points;
	o.point_cap = point_capacity;
	x.pg = &pg;
	qaws_pg_init(&pg, progress, sbi_stages + 1, 2);
	s = qaws_pg_stage(&pg, 0, 0) ? QAWS_STATUS_CANCELLED : ss_solve(&x, &o);
	if (s == QAWS_STATUS_OK)
	{
		qaws_pg_end(&pg);
		/* across two sets, surface_b indexes other */
		if (other)
			for (i = 0; i < o.ncurve && i < curve_capacity; i++)
				out_curves[i].surface_b -= na;
		*out_curve_count = o.ncurve;
		*out_point_count = o.npoint;
	}
done:
	if (out_stats)
		*out_stats = x.stats;
	qaws_internal_free(x.segs);
	qaws_internal_free((void*)surfs);
	qaws_internal_free(fam);
	qaws_internal_free(patches);
	return s;
}

/* ------------------------------------------------------------------ */
/*  Closest points on surfaces                                         */
/* ------------------------------------------------------------------ */

#define SC_ITERS 32

#define SC_GRAIN 32

/* ------------------------------------------------------------------ */
/*  Ray casting                                                        */
/* ------------------------------------------------------------------ */

typedef struct sr_ctx
{
	qaws_surface_set const* set;
	unsigned int* stamp;
	unsigned int ray;
	qaws_scalar o[3], d[3], tmax, pos_tol;
	qaws_scalar best_t, best_u, best_v, best_p[3];
	unsigned int best_s;
	qaws_surface_batch_stats* stats;
} sr_ctx;

/* Newton on F(t, u, v) = S(u, v) - (o + t d), J = [-d, Su, Sv], t kept in [0, tmax] */
static int sr_newton(sr_ctx const* x, qaws_surface const* s, qaws_scalar* t, qaws_scalar* u, qaws_scalar* v, qaws_scalar* pos)
{
	qaws_range ur = qaws_surface_get_u_range(s), vr = qaws_surface_get_v_range(s);
	unsigned int it, polish = 0;
	qaws_scalar a[3];
	a[0] = -x->d[0]; a[1] = -x->d[1]; a[2] = -x->d[2];
	for (it = 0; it < SB_NEWTON_ITERS; it++)
	{
		qaws_surface_eval_result r;
		qaws_scalar f[3], su[3], sv[3], det;
		if (qaws_surface_evaluate(&r, s, *u, *v, QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV) != QAWS_STATUS_OK)
			return 0;
		f[0] = r.position.x - x->o[0] - *t * x->d[0];
		f[1] = r.position.y - x->o[1] - *t * x->d[1];
		f[2] = r.position.z - x->o[2] - *t * x->d[2];
		su[0] = r.du.x; su[1] = r.du.y; su[2] = r.du.z;
		sv[0] = r.dv.x; sv[1] = r.dv.y; sv[2] = r.dv.z;
		if (sqrt(sb_dot(f, f)) <= x->pos_tol && polish++ == 2)
		{
			pos[0] = r.position.x; pos[1] = r.position.y; pos[2] = r.position.z;
			return 1;
		}
		det = sb_det3(a, su, sv);
		if (!(fabs(det) > (qaws_scalar)1e-12 * sqrt(sb_dot(a, a) * sb_dot(su, su) * sb_dot(sv, sv))))
		{
			if (!polish)
				return 0;
			pos[0] = r.position.x; pos[1] = r.position.y; pos[2] = r.position.z;
			return 1;
		}
		*t -= sb_det3(f, su, sv) / det;
		*u -= sb_det3(a, f, sv) / det;
		*v -= sb_det3(a, su, f) / det;
		if (*t < 0) *t = 0;
		if (x->tmax > 0 && *t > x->tmax) *t = x->tmax;
		if (*u < ur.min_value) *u = ur.min_value;
		if (*u > ur.max_value) *u = ur.max_value;
		if (*v < vr.min_value) *v = vr.min_value;
		if (*v > vr.max_value) *v = vr.max_value;
	}
	return 0;
}

/* the ray against triangle (q0, q1, q2): t and barycentrics, with slack */
static int sr_tri(qaws_scalar const* o, qaws_scalar const* d, qaws_scalar const* q0, qaws_scalar const* q1, qaws_scalar const* q2, qaws_scalar eps,
	qaws_scalar* t, qaws_scalar* b1, qaws_scalar* b2)
{
	qaws_scalar e1[3], e2[3], h[3], w[3], q[3], det;
	int k;
	for (k = 0; k < 3; k++)
	{
		e1[k] = q1[k] - q0[k];
		e2[k] = q2[k] - q0[k];
		w[k] = o[k] - q0[k];
	}
	sb_cross(d, e2, h);
	det = sb_dot(e1, h);
	if (!(fabs(det) > (qaws_scalar)1e-14 * sqrt(sb_dot(d, d) * sb_dot(e1, e1) * sb_dot(e2, e2))))
		return 0;
	*b1 = sb_dot(w, h) / det;
	sb_cross(w, e1, q);
	*b2 = sb_dot(d, q) / det;
	*t = sb_dot(e2, q) / det;
	return *b1 >= -eps && *b2 >= -eps && *b1 + *b2 <= 1 + eps;
}

static int sr_visit(void* user, unsigned int const* items, unsigned int count, double t_exit)
{
	static int const tri[2][3] = { { 0, 1, 3 }, { 0, 3, 2 } };
	sr_ctx* x = (sr_ctx*)user;
	unsigned int i;
	qaws_scalar dl = (qaws_scalar)sqrt(sb_dot(x->d, x->d));
	for (i = 0; i < count; i++)
	{
		qaws_flat_patch const* P;
		qaws_scalar uc[4], vc[4], dd[3], size;
		int k, j;
		if (items[i] >= x->set->npatch || x->stamp[items[i]] == x->ray)
			continue;
		P = &x->set->patches[items[i]];
		x->stamp[items[i]] = x->ray;
		x->stats->candidate_count++;
		uc[0] = P->u0; vc[0] = P->v0; uc[1] = P->u1; vc[1] = P->v0; uc[2] = P->u0; vc[2] = P->v1; uc[3] = P->u1; vc[3] = P->v1;
		for (j = 0; j < 3; j++)
			dd[j] = P->p[3][j] - P->p[0][j];
		size = (qaws_scalar)sqrt(sb_dot(dd, dd));
		for (k = 0; k < 2; k++)
		{
			qaws_scalar t, b1, b2, u, v, pos[3], eps = size > 0 ? 2 * (P->r + x->pos_tol) / size : 1;
			if (!sr_tri(x->o, x->d, P->p[tri[k][0]], P->p[tri[k][1]], P->p[tri[k][2]], eps, &t, &b1, &b2))
				continue;
			/* behind the origin, past max_t or past the best, beyond the slack */
			if (t < -(P->r + x->pos_tol) / (dl > 0 ? dl : 1) || (x->tmax > 0 && t > x->tmax + (P->r + x->pos_tol) / dl) || t > x->best_t + (P->r + x->pos_tol) / dl)
				continue;
			x->stats->newton_count++;
			if (t < 0) t = 0;
			u = (1 - b1 - b2) * uc[tri[k][0]] + b1 * uc[tri[k][1]] + b2 * uc[tri[k][2]];
			v = (1 - b1 - b2) * vc[tri[k][0]] + b1 * vc[tri[k][1]] + b2 * vc[tri[k][2]];
			if (sr_newton(x, x->set->desc.surfaces[P->owner], &t, &u, &v, pos) && (t < x->best_t || (t == x->best_t && P->owner < x->best_s))
				&& sf_kept(x->set, P->owner, u, v))
			{
				x->best_t = t;
				x->best_u = u;
				x->best_v = v;
				x->best_s = P->owner;
				x->best_p[0] = pos[0]; x->best_p[1] = pos[1]; x->best_p[2] = pos[2];
			}
		}
	}
	/* nothing in a later cell can come before a hit inside this one */
	return x->best_s != QAWS_CURVE_BATCH_NONE && (double)x->best_t <= t_exit;
}

#define SR_GRAIN 64

typedef struct sb_job
{
	qaws_surface_set const* set;
	qaws_scalar const* origins;
	qaws_scalar const* directions;
	qaws_scalar max_t, pos_tol;
	qaws_surface_ray_hit* out;
	qaws_surface_batch_stats* stats;   /* one per chunk */
} sb_job;

static qaws_status sr_chunk(void* ctx, unsigned int chunk, unsigned int begin, unsigned int end)
{
	sb_job const* J = (sb_job const*)ctx;
	sr_ctx x;
	unsigned int i, k;
	memset(&x, 0, sizeof(x));
	x.stamp = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(J->set->npatch, sizeof(unsigned int)));
	if (!x.stamp)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < J->set->npatch; i++)
		x.stamp[i] = ~0u;
	x.set = J->set;
	x.tmax = J->max_t;
	x.pos_tol = J->pos_tol;
	x.stats = &J->stats[chunk];
	for (i = begin; i < end; i++)
	{
		double od[3], ddv[3];
		for (k = 0; k < 3; k++)
		{
			x.o[k] = J->origins[3 * i + k];
			x.d[k] = J->directions[3 * i + k];
			od[k] = (double)x.o[k];
			ddv[k] = (double)x.d[k];
		}
		if (!(sb_dot(x.d, x.d) > 0))
			continue;
		x.ray = i;
		x.best_t = (qaws_scalar)HUGE_VAL;
		x.best_s = QAWS_CURVE_BATCH_NONE;
		qaws_internal_grid_ray(J->set->grid, od, ddv, J->max_t > 0 ? (double)J->max_t : HUGE_VAL, sr_visit, &x);
		if (x.best_s != QAWS_CURVE_BATCH_NONE)
		{
			qaws_surface_ray_hit* o = &J->out[i];
			o->surface = x.best_s;
			o->t = x.best_t;
			o->u = x.best_u;
			o->v = x.best_v;
			o->position.x = x.best_p[0];
			o->position.y = x.best_p[1];
			o->position.z = x.best_p[2];
			x.stats->hit_count++;
		}
	}
	qaws_internal_free(x.stamp);
	return QAWS_STATUS_OK;
}

static qaws_status sr_run(qaws_surface_set const* set, qaws_scalar const* origins, qaws_scalar const* directions, unsigned int ray_count, qaws_scalar max_t,
	 qaws_batch_executor const* executor, qaws_surface_ray_hit* out,
	qaws_surface_batch_stats* stats, qaws_pg* pg)
{
	sb_job J;
	unsigned int i, k, nchunk;
	qaws_status s;
	memset(&J, 0, sizeof(J));
	stats->patch_count = set->npatch;
	for (i = 0; i < ray_count; i++)
	{
		memset(&out[i], 0, sizeof(out[i]));
		out[i].surface = QAWS_CURVE_BATCH_NONE;
	}
	if (!set->npatch || !ray_count)
		return QAWS_STATUS_OK;
	nchunk = qaws_internal_chunk_count(ray_count, SR_GRAIN);
	J.stats = (qaws_surface_batch_stats*)qaws_internal_zalloc(nchunk, sizeof(qaws_surface_batch_stats));
	if (!J.stats)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	J.set = set;
	J.origins = origins;
	J.directions = directions;
	J.max_t = max_t;
	J.pos_tol = set->ext * SB_POS_REL;
	J.out = out;
	s = qaws_internal_parallel_stop(ray_count, SR_GRAIN, sr_chunk, &J, executor, pg->p ? qaws_pg_stop_each : NULL, pg);
	for (k = 0; k < nchunk; k++)
	{
		stats->candidate_count += J.stats[k].candidate_count;
		stats->newton_count += J.stats[k].newton_count;
		stats->hit_count += J.stats[k].hit_count;
	}
	qaws_internal_free(J.stats);
	return s;
}

static char const* const sr_stages[2] = { "flatten", "rays" };

qaws_status qaws_surface_batch_raycast(
	qaws_surface_ray_hit* out_hits,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_ray_desc const* desc)
{
	qaws_surface_batch_stats st;
	qaws_surface_set set;   /* of this call alone */
	unsigned int cap = 0, i;
	qaws_status s = QAWS_STATUS_OK;
	qaws_pg pg;
	memset(&st, 0, sizeof(st));
	memset(&set, 0, sizeof(set));
	if (out_stats)
		*out_stats = st;
	if (!desc || (desc->surface_count && !desc->surfaces) || (desc->ray_count && (!desc->origins || !desc->directions || !out_hits)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < desc->surface_count; i++)
		if (!desc->surfaces[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
	qaws_pg_init(&pg, desc->progress, sr_stages, 2);
	if (qaws_pg_stage(&pg, 0, desc->surface_count))
		return QAWS_STATUS_CANCELLED;
	set.desc.surfaces = desc->surfaces;
	set.desc.surface_count = desc->surface_count;
	set.ext = qaws_internal_flatten_extent(NULL, 0, 3, desc->surfaces, desc->surface_count);
	set.flat = desc->flatness > 0 ? desc->flatness : set.ext / 512;
	for (i = 0; i < desc->surface_count && s == QAWS_STATUS_OK; i++)
		s = QAWS_PG_STEP(&pg, i) ? QAWS_STATUS_CANCELLED : qaws_internal_flatten_surface(&set.patches, &set.npatch, &cap, desc->surfaces[i], set.flat, i);
	if (s == QAWS_STATUS_OK && qaws_pg_stage(&pg, 1, desc->ray_count))
		s = QAWS_STATUS_CANCELLED;
	if (s == QAWS_STATUS_OK)
		s = sf_grid(&set);
	if (s == QAWS_STATUS_OK)
		s = sr_run(&set, desc->origins, desc->directions, desc->ray_count, desc->max_t, desc->executor, out_hits, &st, &pg);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	if (out_stats)
		*out_stats = st;
	qaws_internal_grid_destroy(set.grid);
	qaws_internal_free(set.patches);
	return s;
}

qaws_status qaws_surface_set_raycast(
	qaws_surface_ray_hit* out_hits,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* origins,
	qaws_scalar const* directions,
	unsigned int ray_count,
	qaws_scalar max_t)
{
	return qaws_surface_set_raycast_ex(out_hits, out_stats, set, origins, directions, ray_count, max_t, NULL);
}

qaws_status qaws_surface_set_raycast_ex(
	qaws_surface_ray_hit* out_hits,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* origins,
	qaws_scalar const* directions,
	unsigned int ray_count,
	qaws_scalar max_t,
	qaws_progress const* progress)
{
	qaws_surface_batch_stats st;
	qaws_status s;
	qaws_pg pg;
	memset(&st, 0, sizeof(st));
	if (out_stats)
		*out_stats = st;
	if (!set || (ray_count && (!origins || !directions || !out_hits)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	qaws_pg_init(&pg, progress, sr_stages + 1, 1);
	s = qaws_pg_stage(&pg, 0, ray_count) ? QAWS_STATUS_CANCELLED
		: sr_run(set, origins, directions, ray_count, max_t, set->desc.executor, out_hits, &st, &pg);
	if (s == QAWS_STATUS_OK)
		qaws_pg_end(&pg);
	if (out_stats)
		*out_stats = st;
	return s;
}
