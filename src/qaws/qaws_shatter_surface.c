/*
 * Seams and shatter of curved surfaces (qaws_shatter.h): the seams from the
 * batch surface intersection, each A surface's domain cut along its seams by
 * the clip engine's faces.
 */

#include "qaws_platform.h"
#include "qaws_shatter.h"
#include "qaws_surface_batch_intersect.h"
#include "internal/qaws_internal_clip_faces.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_surface.h"
#include "qaws_curve.h"
#include "qaws_eval.h"
#include "qaws_inspect.h"
#include "qaws_surface.h"
#include "qaws_surface_trim.h"
#include <math.h>
#include <string.h>

typedef struct shs_surf
{
	qaws_surface const* s;
	qaws_surface const* base;          /* s itself when not trimmed */
	unsigned int operand, index;
	double u0, u1, v0, v1;             /* the base's domain */
	double pu, pv;                     /* the domain's width where the base closes on itself that way (a tube's
	                                      round), else 0 */
} shs_surf;

typedef struct shs_seam
{
	qaws_seam_info info;
	unsigned int first;                /* its points: pts[first .. first + info.point_count) */
} shs_seam;

struct qaws_surface_seams
{
	shs_seam* seam;
	unsigned int count, cap;
	qaws_seam_point* pts;
	unsigned int npts, cappts;
};

static int shs_valid(qaws_surface const* const* s, unsigned int n)
{
	unsigned int i;
	if (n && !s)
		return 0;
	for (i = 0; i < n; i++)
		if (!s[i])
			return 0;
	return 1;
}

/* A's surfaces, then B's; the scene's extent from a few samples of each */
static qaws_status shs_scene(shs_surf** out, unsigned int* out_n, double* out_ext, qaws_surface_seam_desc const* d)
{
	unsigned int n = d->a_count + d->b_count, k, i, j;
	double lo[3] = { HUGE_VAL, HUGE_VAL, HUGE_VAL }, hi[3] = { -HUGE_VAL, -HUGE_VAL, -HUGE_VAL };
	shs_surf* f = (shs_surf*)qaws_internal_zalloc((size_t)n + 1, sizeof(shs_surf));
	if (!f)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (k = 0; k < n; k++)
	{
		qaws_range ru, rv;
		f[k].operand = k < d->a_count ? 0u : 1u;
		f[k].index = k < d->a_count ? k : k - d->a_count;
		f[k].s = f[k].operand ? d->b[f[k].index] : d->a[f[k].index];
		f[k].base = qaws_internal_trim_base(f[k].s);
		if (!f[k].base)
			f[k].base = f[k].s;
		ru = qaws_surface_get_u_range(f[k].base);
		rv = qaws_surface_get_v_range(f[k].base);
		f[k].u0 = (double)ru.min_value, f[k].u1 = (double)ru.max_value;
		f[k].v0 = (double)rv.min_value, f[k].v1 = (double)rv.max_value;
		for (j = 0; j <= 4; j++)
			for (i = 0; i <= 4; i++)
			{
				qaws_surface_eval_result r;
				unsigned int q;
				memset(&r, 0, sizeof r);
				qaws_surface_evaluate(&r, f[k].base, (qaws_scalar)(f[k].u0 + (f[k].u1 - f[k].u0) * i / 4),
					(qaws_scalar)(f[k].v0 + (f[k].v1 - f[k].v0) * j / 4), QAWS_SURFACE_EVAL_POSITION);
				for (q = 0; q < 3; q++)
				{
					double x = q == 0 ? (double)r.position.x : q == 1 ? (double)r.position.y : (double)r.position.z;
					lo[q] = fmin(lo[q], x), hi[q] = fmax(hi[q], x);
				}
			}
	}
	*out = f;
	*out_n = n;
	*out_ext = fmax(fmax(hi[0] - lo[0], hi[1] - lo[1]), fmax(hi[2] - lo[2], 1e-300));
	/* a base closed in a direction (its two borders that way one curve, at three points of it): there a parameter
	   wraps, and a seam crossing the wrap steps from one border to the other */
	for (k = 0; k < n; k++)
	{
		double const tol = 1e-9 * *out_ext;
		int dir;
		for (dir = 0; dir < 2; dir++)
		{
			int closed = 1;
			for (i = 0; i <= 2 && closed; i++)
			{
				qaws_surface_eval_result ra, rb;
				double const t = dir == 0 ? f[k].v0 + (f[k].v1 - f[k].v0) * i / 2 : f[k].u0 + (f[k].u1 - f[k].u0) * i / 2;
				memset(&ra, 0, sizeof ra);
				memset(&rb, 0, sizeof rb);
				qaws_surface_evaluate(&ra, f[k].base, (qaws_scalar)(dir == 0 ? f[k].u0 : t), (qaws_scalar)(dir == 0 ? t : f[k].v0),
					QAWS_SURFACE_EVAL_POSITION);
				qaws_surface_evaluate(&rb, f[k].base, (qaws_scalar)(dir == 0 ? f[k].u1 : t), (qaws_scalar)(dir == 0 ? t : f[k].v1),
					QAWS_SURFACE_EVAL_POSITION);
				closed = fabs((double)ra.position.x - (double)rb.position.x) <= tol && fabs((double)ra.position.y - (double)rb.position.y) <= tol &&
					fabs((double)ra.position.z - (double)rb.position.z) <= tol;
			}
			if (closed && dir == 0)
				f[k].pu = f[k].u1 - f[k].u0;
			else if (closed)
				f[k].pv = f[k].v1 - f[k].v0;
		}
	}
	return QAWS_STATUS_OK;
}

/* b moved by whole periods to the nearest of its copies to a (period 0: b) */
static double shs_unwrap(double a, double b, double period)
{
	if (period <= 0)
		return b;
	while (b - a > 0.5 * period)
		b -= period;
	while (a - b > 0.5 * period)
		b += period;
	return b;
}

/* x moved by whole periods into [lo, lo + period] (period 0: x) */
static double shs_wrap(double x, double lo, double period)
{
	if (period <= 0)
		return x;
	while (x > lo + period)
		x -= period;
	while (x < lo)
		x += period;
	return x;
}

static int shs_on_border(shs_surf const* f, double u, double v)
{
	double const eu = 1e-6 * (f->u1 - f->u0), ev = 1e-6 * (f->v1 - f->v0);
	return fabs(u - f->u0) <= eu || fabs(u - f->u1) <= eu || fabs(v - f->v0) <= ev || fabs(v - f->v1) <= ev;
}

/* the surfaces' normals (S_u x S_v) parallel there: they lie on each other (coplanar, tangent), no crossing */
static void shs_normal(qaws_surface const* s, qaws_scalar u, qaws_scalar v, double* n)
{
	qaws_surface_eval_result r;
	memset(&r, 0, sizeof r);
	qaws_surface_evaluate(&r, s, u, v, QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
	n[0] = (double)r.du.y * r.dv.z - (double)r.du.z * r.dv.y;
	n[1] = (double)r.du.z * r.dv.x - (double)r.du.x * r.dv.z;
	n[2] = (double)r.du.x * r.dv.y - (double)r.du.y * r.dv.x;
}

static int shs_parallel(shs_surf const* fa, shs_surf const* fb, qaws_ssi_point const* q)
{
	double na[3], nb[3], c[3], la, lb;
	shs_normal(fa->base, q->u1, q->v1, na);
	shs_normal(fb->base, q->u2, q->v2, nb);
	la = sqrt(na[0] * na[0] + na[1] * na[1] + na[2] * na[2]);
	lb = sqrt(nb[0] * nb[0] + nb[1] * nb[1] + nb[2] * nb[2]);
	if (!(la > 0) || !(lb > 0))
		return 0;
	c[0] = na[1] * nb[2] - na[2] * nb[1];
	c[1] = na[2] * nb[0] - na[0] * nb[2];
	c[2] = na[0] * nb[1] - na[1] * nb[0];
	return sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]) < (QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-6) * la * lb;
}

static int shs_in_trim(shs_surf const* f, double u, double v)
{
	int in = 1;
	if (f->s != f->base)
		qaws_surface_trim_contains(&in, f->s, (qaws_scalar)u, (qaws_scalar)v);
	return in;
}

static qaws_status shs_push(qaws_surface_seams* R, qaws_seam_info const* info, qaws_seam_point const* pts)
{
	if (R->count == R->cap)
	{
		unsigned int nc = R->cap ? 2 * R->cap : 16;
		shs_seam* g = (shs_seam*)qaws_internal_realloc(R->seam, qaws_internal_mul2(sizeof(shs_seam), nc));
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		R->seam = g, R->cap = nc;
	}
	while (R->npts + info->point_count > R->cappts)
	{
		unsigned int nc = R->cappts ? 2 * R->cappts : 256;
		qaws_seam_point* g = (qaws_seam_point*)qaws_internal_realloc(R->pts, qaws_internal_mul2(sizeof(qaws_seam_point), nc));
		if (!g)
			return QAWS_STATUS_ALLOCATION_FAILURE;
		R->pts = g, R->cappts = nc;
	}
	R->seam[R->count].info = *info;
	R->seam[R->count].first = R->npts;
	memcpy(R->pts + R->npts, pts, sizeof(qaws_seam_point) * info->point_count);
	R->npts += info->point_count;
	R->count++;
	return QAWS_STATUS_OK;
}

void qaws_surface_seams_destroy(qaws_surface_seams* R)
{
	if (!R)
		return;
	qaws_internal_free(R->seam);
	qaws_internal_free(R->pts);
	qaws_internal_free(R);
}

unsigned int qaws_surface_seams_get_count(qaws_surface_seams const* R)
{
	return R ? R->count : 0u;
}

qaws_status qaws_surface_seams_get(qaws_seam_info* out_info, qaws_seam_point* out_points, qaws_surface_seams const* R, unsigned int index)
{
	if (!R || index >= R->count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_info)
		*out_info = R->seam[index].info;
	if (out_points)
		memcpy(out_points, R->pts + R->seam[index].first, sizeof(qaws_seam_point) * R->seam[index].info.point_count);
	return QAWS_STATUS_OK;
}

/* a run of a batch curve's points, the seam it makes when long enough */
static qaws_status shs_run(qaws_surface_seams* R, qaws_seam_info info, qaws_seam_point const* pts, unsigned int n, double floor_len)
{
	double len = 0;
	unsigned int i;
	if (n < 2)
		return QAWS_STATUS_OK;
	for (i = 0; i + 1 < n; i++)
		len += sqrt(((double)pts[i + 1].position.x - (double)pts[i].position.x) * ((double)pts[i + 1].position.x - (double)pts[i].position.x)
			+ ((double)pts[i + 1].position.y - (double)pts[i].position.y) * ((double)pts[i + 1].position.y - (double)pts[i].position.y)
			+ ((double)pts[i + 1].position.z - (double)pts[i].position.z) * ((double)pts[i + 1].position.z - (double)pts[i].position.z));
	if (len <= floor_len) /* a touch at a point */
		return QAWS_STATUS_OK;
	info.point_count = n;
	return shs_push(R, &info, pts);
}

/* the batch's pieces of one surface pair (curves [i0, i1)) chained into polylines: their ends merged within tol,
   repeated pieces once, runs through points two pieces meet at joined; each polyline's points (indices into sp) in
   out[off[c] .. off[c + 1]), closed[c] for a loop. Returns the polyline count. */
static unsigned int shs_chain(qaws_surface_batch_curve const* cv, unsigned int i0, unsigned int i1, qaws_ssi_point const* sp, double tol,
	unsigned int* out, unsigned int* off, int* closed, unsigned int* work)
{
	unsigned int nseg = 0, i, k, npt = 0, nchain = 0, at = 0;
	unsigned int *seg, *ord, *vid, *deg, *first, *adj, *used, *pt;
	/* work: 15 n + 1 for n the group's point count (at most n pieces, 2 n ends) */
	for (i = i0; i < i1; i++)
		npt += cv[i].count;
	seg = work;
	ord = seg + 2 * (size_t)npt;
	vid = ord + 2 * (size_t)npt;
	deg = vid + 2 * (size_t)npt;
	first = deg + 2 * (size_t)npt;
	adj = first + 2 * (size_t)npt + 1;
	used = adj + 2 * (size_t)npt;
	pt = used + npt;
	for (i = i0; i < i1; i++)
	{
		unsigned int const c0 = cv[i].first, n = cv[i].count;
		for (k = 0; k + 1 < n; k++)
			seg[2 * nseg] = c0 + k, seg[2 * nseg + 1] = c0 + k + 1, nseg++;
		if (cv[i].closed && n > 2)
			seg[2 * nseg] = c0 + n - 1, seg[2 * nseg + 1] = c0, nseg++;
	}
	/* the ends merged: sorted along x, each joined to the first earlier one within tol */
	for (i = 0; i < 2 * nseg; i++)
		ord[i] = i;
	for (i = 1; i < 2 * nseg; i++)
	{
		unsigned int key = ord[i], j = i;
		double kx = (double)sp[seg[key]].position.x;
		while (j > 0 && (double)sp[seg[ord[j - 1]]].position.x > kx)
			ord[j] = ord[j - 1], j--;
		ord[j] = key;
	}
	for (i = 0; i < 2 * nseg; i++)
	{
		qaws_ssi_point const* q = &sp[seg[ord[i]]];
		unsigned int j;
		vid[ord[i]] = ord[i];
		for (j = i; j > 0; j--)
		{
			qaws_ssi_point const* r = &sp[seg[ord[j - 1]]];
			if ((double)q->position.x - (double)r->position.x > tol)
				break;
			if (fabs((double)q->position.y - (double)r->position.y) <= tol && fabs((double)q->position.z - (double)r->position.z) <= tol)
			{
				vid[ord[i]] = vid[ord[j - 1]];
				break;
			}
		}
	}
	/* pieces once: by their merged ends (none of no length) */
	for (i = 0; i < nseg; i++)
	{
		unsigned int a = vid[2 * i], b = vid[2 * i + 1], j;
		used[i] = a == b;
		for (j = 0; j < i && !used[i]; j++)
			if (!used[j] && ((vid[2 * j] == a && vid[2 * j + 1] == b) || (vid[2 * j] == b && vid[2 * j + 1] == a)))
				used[i] = 1;
	}
	/* each merged end's pieces */
	for (i = 0; i < 2 * nseg; i++)
		deg[i] = 0;
	for (i = 0; i < nseg; i++)
		if (!used[i])
			deg[vid[2 * i]]++, deg[vid[2 * i + 1]]++;
	first[0] = 0;
	for (i = 0; i < 2 * nseg; i++)
		first[i + 1] = first[i] + deg[i];
	for (i = 0; i < 2 * nseg; i++)
		pt[i] = 0;
	for (i = 0; i < nseg; i++)
		if (!used[i])
		{
			adj[first[vid[2 * i]] + pt[vid[2 * i]]++] = i;
			adj[first[vid[2 * i + 1]] + pt[vid[2 * i + 1]]++] = i;
		}
	/* walks: from every end not met by exactly two pieces, then the loops left */
	{
		unsigned int pass;
		for (pass = 0; pass < 2; pass++)
			for (i = 0; i < 2 * nseg; i++)
			{
				unsigned int e;
				if (vid[i] != i || (pass == 0 && deg[i] == 2) || (pass == 1 && deg[i] != 2))
					continue;
				for (e = first[i]; e < first[i + 1]; e++)
				{
					unsigned int sgi = adj[e], v = i, start = at;
					if (used[sgi])
						continue;
					off[nchain] = at;
					out[at++] = seg[v == vid[2 * sgi] ? 2 * sgi : 2 * sgi + 1];
					for (;;)
					{
						unsigned int w = vid[2 * sgi] == v ? vid[2 * sgi + 1] : vid[2 * sgi], f, next = 0xFFFFFFFFu;
						used[sgi] = 1;
						if (w == i && pass == 1)
							break; /* round the loop */
						out[at++] = seg[vid[2 * sgi] == w ? 2 * sgi : 2 * sgi + 1];
						if (deg[w] != 2)
							break;
						for (f = first[w]; f < first[w + 1]; f++)
							if (!used[adj[f]])
								next = adj[f];
						if (next == 0xFFFFFFFFu)
							break;
						v = w;
						sgi = next;
					}
					closed[nchain] = pass == 1;
					if (at - start >= 2)
						nchain++;
					else
						at = start;
				}
			}
	}
	off[nchain] = at;
	return nchain;
}

/* p = (u1, v1, u2, v2) moved onto S_a(u1, v1) = S_b(u2, v2) by Newton's method, the least change of the four
   parameters (delta = -J^T (J J^T)^-1 F, J = [Sa_u Sa_v -Sb_u -Sb_v]), clamped to the domains; x the point. 0 when it
   does not settle */
static int shs_newton(shs_surf const* fa, shs_surf const* fb, double* p, double* x, double tol)
{
	unsigned int it, k;
	for (it = 0; it < 16; it++)
	{
		qaws_surface_eval_result ra, rb;
		double F[3], J[3][4], M[3][3], y[3], det, inv[3][3], g;
		memset(&ra, 0, sizeof ra);
		memset(&rb, 0, sizeof rb);
		qaws_surface_evaluate(&ra, fa->base, (qaws_scalar)p[0], (qaws_scalar)p[1], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		qaws_surface_evaluate(&rb, fb->base, (qaws_scalar)p[2], (qaws_scalar)p[3], QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
		F[0] = (double)ra.position.x - (double)rb.position.x;
		F[1] = (double)ra.position.y - (double)rb.position.y;
		F[2] = (double)ra.position.z - (double)rb.position.z;
		x[0] = 0.5 * ((double)ra.position.x + (double)rb.position.x);
		x[1] = 0.5 * ((double)ra.position.y + (double)rb.position.y);
		x[2] = 0.5 * ((double)ra.position.z + (double)rb.position.z);
		g = sqrt(F[0] * F[0] + F[1] * F[1] + F[2] * F[2]);
		if (g <= tol)
			return 1;
		J[0][0] = ra.du.x, J[1][0] = ra.du.y, J[2][0] = ra.du.z;
		J[0][1] = ra.dv.x, J[1][1] = ra.dv.y, J[2][1] = ra.dv.z;
		J[0][2] = -rb.du.x, J[1][2] = -rb.du.y, J[2][2] = -rb.du.z;
		J[0][3] = -rb.dv.x, J[1][3] = -rb.dv.y, J[2][3] = -rb.dv.z;
		for (k = 0; k < 9; k++)
		{
			unsigned int r = k / 3, c = k % 3, q;
			M[r][c] = 0;
			for (q = 0; q < 4; q++)
				M[r][c] += J[r][q] * J[c][q];
		}
		inv[0][0] = M[1][1] * M[2][2] - M[1][2] * M[2][1];
		inv[0][1] = M[0][2] * M[2][1] - M[0][1] * M[2][2];
		inv[0][2] = M[0][1] * M[1][2] - M[0][2] * M[1][1];
		inv[1][0] = M[1][2] * M[2][0] - M[1][0] * M[2][2];
		inv[1][1] = M[0][0] * M[2][2] - M[0][2] * M[2][0];
		inv[1][2] = M[0][2] * M[1][0] - M[0][0] * M[1][2];
		inv[2][0] = M[1][0] * M[2][1] - M[1][1] * M[2][0];
		inv[2][1] = M[0][1] * M[2][0] - M[0][0] * M[2][1];
		inv[2][2] = M[0][0] * M[1][1] - M[0][1] * M[1][0];
		det = M[0][0] * inv[0][0] + M[0][1] * inv[1][0] + M[0][2] * inv[2][0];
		if (!(fabs(det) > 1e-300))
			return 0;
		for (k = 0; k < 3; k++)
			y[k] = (inv[k][0] * F[0] + inv[k][1] * F[1] + inv[k][2] * F[2]) / det;
		for (k = 0; k < 4; k++)
			p[k] -= J[0][k] * y[0] + J[1][k] * y[1] + J[2][k] * y[2];
		p[0] = fmin(fmax(p[0], fa->u0), fa->u1), p[1] = fmin(fmax(p[1], fa->v0), fa->v1);
		p[2] = fmin(fmax(p[2], fb->u0), fb->u1), p[3] = fmin(fmax(p[3], fb->v0), fb->v1);
	}
	return 0;
}

/* the crossings room is made for before they are counted */
#define SHS_CURVES 256u
#define SHS_POINTS 8192u

/* the seams of the kinds asked between the scene's surfaces, into R */
static qaws_status shs_seams(qaws_surface_seams* R, shs_surf const* f, unsigned int ns, double ext, qaws_surface_seam_desc const* d,
	unsigned int kinds)
{
	qaws_surface const** bases = NULL;
	unsigned int* family = NULL;
	qaws_surface_batch_curve* cv = NULL;
	qaws_ssi_point* sp = NULL;
	qaws_seam_point* run = NULL;
	unsigned int *chain = NULL, *coff = NULL, *work = NULL;
	int* cclosed = NULL;
	unsigned int nc = 0, np = 0, i, k;
	qaws_surface_batch_desc bd;
	qaws_progress quiet;
	qaws_status st;
	double const floor_len = (QAWS_SCALAR_IS_FLOAT ? 1e-3 : 1e-6) * ext;
	double const step = ext / (d->resolution ? d->resolution : 64);
	double const gap_tol = d->tolerance > 0 ? (double)d->tolerance : (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-12) * ext;
	bases = (qaws_surface const**)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface const*), (size_t)ns + 1));
	family = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)ns + 1));
	if (!bases || !family)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < ns; i++)
	{
		bases[i] = f[i].base;
		family[i] = f[i].operand;
	}
	memset(&bd, 0, sizeof bd);
	bd.surfaces = bases;
	bd.surface_count = ns;
	bd.families = (kinds & (QAWS_SEAM_A_A | QAWS_SEAM_B_B)) ? NULL : family;
	bd.flatness = d->resolution ? (qaws_scalar)(ext / (8.0 * d->resolution)) : (qaws_scalar)0;
	bd.executor = d->executor;
	bd.progress = d->progress;
	/* into room for the usual scene; the rare one with more tells how much it takes and is searched again, its reports made already */
	nc = SHS_CURVES, np = SHS_POINTS;
	for (i = 0; i < 2; i++)
	{
		unsigned int const capc = nc, capp = np;
		cv = (qaws_surface_batch_curve*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_surface_batch_curve), capc));
		sp = (qaws_ssi_point*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_ssi_point), (size_t)capp + 1));
		st = cv && sp ? qaws_surface_batch_find_intersections(cv, &nc, sp, &np, NULL, capc, capp, &bd) : QAWS_STATUS_ALLOCATION_FAILURE;
		if ((st != QAWS_STATUS_OK && st != QAWS_STATUS_BUFFER_TOO_SMALL) || (nc <= capc && np <= capp))
			break;
		qaws_internal_free(cv), qaws_internal_free(sp);
		cv = NULL, sp = NULL;
		if (d->progress)
		{
			quiet = *d->progress;
			quiet.report = NULL;
			bd.progress = &quiet;
		}
	}
	if (st != QAWS_STATUS_OK || !nc)
		goto done;
	run = (qaws_seam_point*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_seam_point), (size_t)(np + 2) * 65));
	chain = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), 2 * (size_t)np + 2));
	coff = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), (size_t)np + 2));
	cclosed = (int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(int), (size_t)np + 2));
	work = (unsigned int*)qaws_internal_malloc(qaws_internal_mul2(sizeof(unsigned int), 16 * (size_t)np + 8));
	if (!run || !chain || !coff || !cclosed || !work)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	for (i = 0; i < nc && st == QAWS_STATUS_OK;)
	{
		shs_surf const *fa = &f[cv[i].surface_a], *fb = &f[cv[i].surface_b];
		unsigned int kind = fa->operand != fb->operand ? QAWS_SEAM_A_B : fa->operand ? QAWS_SEAM_B_B : QAWS_SEAM_A_A, i1 = i, nch, ch;
		while (i1 < nc && cv[i1].surface_a == cv[i].surface_a && cv[i1].surface_b == cv[i].surface_b)
			i1++;
		nch = (kinds & kind) ? shs_chain(cv, i, i1, sp, (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-9) * ext, chain, coff, cclosed, work) : 0;
		i = i1;
		for (ch = 0; ch < nch && st == QAWS_STATUS_OK; ch++)
		{
			unsigned int const c0 = coff[ch], cn = coff[ch + 1] - coff[ch];
			qaws_seam_info info;
			unsigned int n = 0, all_in = 1;
			int shared = fa->operand == fb->operand;
			/* surfaces of one operand meeting along a border they share: no seam */
			for (k = 0; k < cn && shared; k++)
			{
				qaws_ssi_point const* q = &sp[chain[c0 + k]];
				shared = shs_on_border(fa, (double)q->u1, (double)q->v1) && shs_on_border(fb, (double)q->u2, (double)q->v2);
			}
			if (shared)
				continue;
			memset(&info, 0, sizeof info);
			info.kind = kind;
			info.operand1 = fa->operand, info.surface1 = fa->index;
			info.operand2 = fb->operand, info.surface2 = fb->index;
			/* broken where a point leaves either surface's trim, or where the surfaces lie on each other */
			for (k = 0; k < cn && st == QAWS_STATUS_OK; k++)
			{
				qaws_ssi_point const* q = &sp[chain[c0 + k]];
				if (shs_in_trim(fa, (double)q->u1, (double)q->v1) && shs_in_trim(fb, (double)q->u2, (double)q->v2) && !shs_parallel(fa, fb, q))
				{
					qaws_seam_point* o;
					if (n)
					{
						/* points between, at most step apart (up to 64 more), moved onto both surfaces */
						qaws_seam_point const prev = run[n - 1];
						double const dx = (double)q->position.x - (double)prev.position.x, dy = (double)q->position.y - (double)prev.position.y,
							dz = (double)q->position.z - (double)prev.position.z;
						unsigned int m = (unsigned int)fmin(64.0, ceil(sqrt(dx * dx + dy * dy + dz * dz) / step)), j;
						for (j = 1; j < m; j++)
						{
							double const t = (double)j / m;
							double pp[4], x[3];
							/* across a closed direction's wrap the short way round, not back across the whole domain */
							pp[0] = shs_wrap((1 - t) * (double)prev.u1 + t * shs_unwrap((double)prev.u1, (double)q->u1, fa->pu), fa->u0, fa->pu);
							pp[1] = shs_wrap((1 - t) * (double)prev.v1 + t * shs_unwrap((double)prev.v1, (double)q->v1, fa->pv), fa->v0, fa->pv);
							pp[2] = shs_wrap((1 - t) * (double)prev.u2 + t * shs_unwrap((double)prev.u2, (double)q->u2, fb->pu), fb->u0, fb->pu);
							pp[3] = shs_wrap((1 - t) * (double)prev.v2 + t * shs_unwrap((double)prev.v2, (double)q->v2, fb->pv), fb->v0, fb->pv);
							if (!shs_newton(fa, fb, pp, x, gap_tol))
								continue;
							o = &run[n++];
							o->position.x = (qaws_scalar)x[0], o->position.y = (qaws_scalar)x[1], o->position.z = (qaws_scalar)x[2];
							o->u1 = (qaws_scalar)pp[0], o->v1 = (qaws_scalar)pp[1], o->u2 = (qaws_scalar)pp[2], o->v2 = (qaws_scalar)pp[3];
						}
					}
					o = &run[n++];
					o->position = q->position;
					o->u1 = q->u1, o->v1 = q->v1, o->u2 = q->u2, o->v2 = q->v2;
					continue;
				}
				all_in = 0;
				info.closed = 0;
				st = shs_run(R, info, run, n, floor_len);
				n = 0;
			}
			info.closed = all_in && cclosed[ch];
			if (st == QAWS_STATUS_OK)
				st = shs_run(R, info, run, n, floor_len);
		}
	}
done:
	qaws_internal_free(chain);
	qaws_internal_free(coff);
	qaws_internal_free(cclosed);
	qaws_internal_free(work);
	qaws_internal_free(bases);
	qaws_internal_free(family);
	qaws_internal_free(cv);
	qaws_internal_free(sp);
	qaws_internal_free(run);
	return st;
}

qaws_status qaws_surface_seams_create(qaws_surface_seams** out_seams, qaws_surface_seam_desc const* desc)
{
	qaws_surface_seams* R;
	shs_surf* f = NULL;
	unsigned int ns = 0;
	double ext = 1;
	qaws_status st;
	if (out_seams)
		*out_seams = NULL;
	if (!out_seams || !desc || !desc->kinds || !(desc->a_count + desc->b_count) || !shs_valid(desc->a, desc->a_count)
		|| !shs_valid(desc->b, desc->b_count))
		return QAWS_STATUS_INVALID_ARGUMENT;
	R = (qaws_surface_seams*)qaws_internal_zalloc(1, sizeof(qaws_surface_seams));
	if (!R)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	st = shs_scene(&f, &ns, &ext, desc);
	if (st == QAWS_STATUS_OK)
		st = shs_seams(R, f, ns, ext, desc, desc->kinds);
	qaws_internal_free(f);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_seams_destroy(R);
		return st;
	}
	*out_seams = R;
	return QAWS_STATUS_OK;
}

/* ---- shatter ---- */

struct qaws_surface_shatter
{
	qaws_surface** piece;
	unsigned int* from;
	int* inside;
	unsigned int count, cap;
	qaws_curve** curve;                /* the pieces' trim curves (a trim borrows them) */
	unsigned int ncurve, capc;
};

void qaws_surface_shatter_destroy(qaws_surface_shatter* H)
{
	unsigned int i;
	if (!H)
		return;
	for (i = 0; i < H->count; i++)
		qaws_surface_destroy(H->piece[i]);
	for (i = 0; i < H->ncurve; i++)
		qaws_curve_destroy(H->curve[i]);
	qaws_internal_free(H->piece);
	qaws_internal_free(H->from);
	qaws_internal_free(H->inside);
	qaws_internal_free(H->curve);
	qaws_internal_free(H);
}

unsigned int qaws_surface_shatter_get_count(qaws_surface_shatter const* H)
{
	return H ? H->count : 0u;
}

qaws_status qaws_surface_shatter_get(qaws_surface const** out_piece, unsigned int* out_surface, int* out_inside,
	qaws_surface_shatter const* H, unsigned int index)
{
	if (!H || index >= H->count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (out_piece)
		*out_piece = H->piece[index];
	if (out_surface)
		*out_surface = H->from[index];
	if (out_inside)
		*out_inside = H->inside[index];
	return QAWS_STATUS_OK;
}

static qaws_status shs_keep_curve(qaws_surface_shatter* H, qaws_curve* c)
{
	if (H->ncurve == H->capc)
	{
		unsigned int nc = H->capc ? 2 * H->capc : 64;
		qaws_curve** g = (qaws_curve**)qaws_internal_realloc(H->curve, qaws_internal_mul2(sizeof(qaws_curve*), nc));
		if (!g)
		{
			qaws_curve_destroy(c);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		H->curve = g, H->capc = nc;
	}
	H->curve[H->ncurve++] = c;
	return QAWS_STATUS_OK;
}

/* a path's curves as one polygon (x, y pairs into *xy, *n of them): a straight span by its start, a curved one by 8
   points; the path's end left out (it is its start) */
static qaws_status shs_polygon(qaws_path_2d const* p, double** xy, unsigned int* n, unsigned int* cap)
{
	unsigned int k, s, j;
	*n = 0;
	for (k = 0; k < p->curve_count; k++)
	{
		qaws_curve const* c = p->curves[k];
		unsigned int deg = qaws_curve_get_degree(c), spans = qaws_curve_get_span_count(c), per = deg == 1 ? 1u : 8u;
		for (s = 0; s < spans; s++)
			for (j = 0; j < per; j++)
			{
				qaws_eval_result_2d r;
				if (*n == *cap)
				{
					unsigned int nc = *cap ? 2 * *cap : 256;
					double* g = (double*)qaws_internal_realloc(*xy, qaws_internal_mul3(sizeof(double), 2, nc));
					if (!g)
						return QAWS_STATUS_ALLOCATION_FAILURE;
					*xy = g, *cap = nc;
				}
				memset(&r, 0, sizeof r);
				qaws_curve_evaluate_span_2d(&r, c, s, (qaws_scalar)((double)j / per), QAWS_EVAL_FLAG_POSITION);
				(*xy)[2 * (size_t)*n] = (double)r.position.x, (*xy)[2 * (size_t)*n + 1] = (double)r.position.y;
				/* (a repeated point: the joint between two curves) */
				if (*n && (*xy)[2 * (size_t)*n] == (*xy)[2 * (size_t)*n - 2] && (*xy)[2 * (size_t)*n + 1] == (*xy)[2 * (size_t)*n - 1])
					continue;
				(*n)++;
			}
	}
	return QAWS_STATUS_OK;
}

/* a polygon as degree-1 curves of 50, 25, 20, 10, 5, 4, 2 or 1 edges (a trim's containment test samples a curve at 100
   even parameters, so every corner is one of them), kept in H and listed in cv; their count, 0 on failure */
static unsigned int shs_polygon_curves(qaws_surface_shatter* H, double const* xy, unsigned int n, qaws_curve const** cv)
{
	static unsigned int const sizes[8] = { 50, 25, 20, 10, 5, 4, 2, 1 };
	unsigned int s = 0, c = 0, k = 0, i;
	qaws_scalar pts[2 * 51];
	while (s < n)
	{
		qaws_curve* curve = NULL;
		while (sizes[k] > n - s)
			k++;
		for (i = 0; i <= sizes[k]; i++)
		{
			unsigned int v = (s + i) % n;
			pts[2 * i] = (qaws_scalar)xy[2 * (size_t)v], pts[2 * i + 1] = (qaws_scalar)xy[2 * (size_t)v + 1];
		}
		if (qaws_curve_create_polyline_2d(&curve, pts, sizes[k] + 1, 0) != QAWS_STATUS_OK || shs_keep_curve(H, curve) != QAWS_STATUS_OK)
			return 0;
		cv[c++] = curve;
		s += sizes[k];
	}
	return c;
}

/* a point inside the polygons (even-odd): the middle of the widest stretch of the scanline through their middle */
static void shs_inner_point(double const* const* xy, unsigned int const* n, unsigned int loops, double* out)
{
	double lo = HUGE_VAL, hi = -HUGE_VAL, y, best = -1, xs[512];
	unsigned int m = 0, l, i, a, b;
	for (i = 0; i < n[0]; i++)
		lo = fmin(lo, xy[0][2 * i + 1]), hi = fmax(hi, xy[0][2 * i + 1]);
	y = 0.5 * (lo + hi) + 1e-7 * (hi - lo);
	out[0] = xy[0][0], out[1] = xy[0][1];
	for (l = 0; l < loops; l++)
		for (i = 0; i < n[l] && m < 512; i++)
		{
			double const *p = xy[l] + 2 * i, *q = xy[l] + 2 * ((i + 1) % n[l]);
			if ((p[1] <= y) != (q[1] <= y))
				xs[m++] = p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1]);
		}
	for (a = 1; a < m; a++)
		for (b = a; b > 0 && xs[b] < xs[b - 1]; b--)
		{
			double t = xs[b];
			xs[b] = xs[b - 1], xs[b - 1] = t;
		}
	for (a = 0; a + 1 < m; a += 2)
		if (xs[a + 1] - xs[a] > best)
		{
			best = xs[a + 1] - xs[a];
			out[0] = 0.5 * (xs[a] + xs[a + 1]), out[1] = y;
		}
}

/* B's surfaces as triangles (those inside their trims), for the winding number */
typedef struct shs_tris
{
	double* x;
	unsigned int n;
} shs_tris;

static qaws_status shs_tris_build(shs_tris* T, shs_surf const* f, unsigned int ns, unsigned int res)
{
	unsigned int k, i, j, q, total = 0;
	double* grid = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 3, ((size_t)res + 1) * (res + 1)));
	memset(T, 0, sizeof *T);
	for (k = 0; k < ns; k++)
		total += f[k].operand ? 2 * res * res : 0;
	T->x = (double*)qaws_internal_malloc(qaws_internal_mul3(sizeof(double), 9, (size_t)total + 1));
	if (!grid || !T->x)
	{
		qaws_internal_free(grid);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	for (k = 0; k < ns; k++)
	{
		shs_surf const* s = &f[k];
		if (!s->operand)
			continue;
		for (j = 0; j <= res; j++)
			for (i = 0; i <= res; i++)
			{
				qaws_surface_eval_result r;
				memset(&r, 0, sizeof r);
				qaws_surface_evaluate(&r, s->base, (qaws_scalar)(s->u0 + (s->u1 - s->u0) * i / res), (qaws_scalar)(s->v0 + (s->v1 - s->v0) * j / res),
					QAWS_SURFACE_EVAL_POSITION);
				grid[3 * ((size_t)j * (res + 1) + i)] = (double)r.position.x;
				grid[3 * ((size_t)j * (res + 1) + i) + 1] = (double)r.position.y;
				grid[3 * ((size_t)j * (res + 1) + i) + 2] = (double)r.position.z;
			}
		for (j = 0; j < res; j++)
			for (i = 0; i < res; i++)
			{
				unsigned int const c[4] = { j * (res + 1) + i, j * (res + 1) + i + 1, (j + 1) * (res + 1) + i + 1, (j + 1) * (res + 1) + i };
				unsigned int const halves[2][3] = { { c[0], c[1], c[2] }, { c[0], c[2], c[3] } };
				unsigned int t;
				for (t = 0; t < 2; t++)
				{
					unsigned int const* tri = halves[t];
					double const cu = s->u0 + (s->u1 - s->u0) * (i + (t ? 1.0 / 3 : 2.0 / 3)) / res;
					double const cv2 = s->v0 + (s->v1 - s->v0) * (j + (t ? 2.0 / 3 : 1.0 / 3)) / res;
					if (!shs_in_trim(s, cu, cv2))
						continue;
					for (q = 0; q < 3; q++)
						memcpy(T->x + 9 * (size_t)T->n + 3 * q, grid + 3 * (size_t)tri[q], 3 * sizeof(double));
					T->n++;
				}
			}
	}
	qaws_internal_free(grid);
	return QAWS_STATUS_OK;
}

/* the winding number of B's triangles at p, by solid angles */
static double shs_winding(shs_tris const* T, double const* p)
{
	double w = 0;
	unsigned int t, k;
	for (t = 0; t < T->n; t++)
	{
		double a[3], b[3], c[3], la, lb, lc, num, den;
		for (k = 0; k < 3; k++)
		{
			a[k] = T->x[9 * (size_t)t + k] - p[k];
			b[k] = T->x[9 * (size_t)t + 3 + k] - p[k];
			c[k] = T->x[9 * (size_t)t + 6 + k] - p[k];
		}
		la = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
		lb = sqrt(b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
		lc = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
		num = a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) + a[2] * (b[0] * c[1] - b[1] * c[0]);
		den = la * lb * lc + (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) * lc + (b[0] * c[0] + b[1] * c[1] + b[2] * c[2]) * la
			+ (c[0] * a[0] + c[1] * a[1] + c[2] * a[2]) * lb;
		w += 2 * atan2(num, den);
	}
	return w / (4 * 3.14159265358979323846);
}

/* surface f (of A) cut along its A-B seams in R into pieces, added to H */
static qaws_status shs_shatter_surface(qaws_surface_shatter* H, shs_surf const* f, qaws_surface_seams const* R, shs_tris const* T, int b_is_solid)
{
	qaws_path_2d* dom = NULL;
	qaws_path_2d* cuts = NULL;
	qaws_curve** made = NULL;           /* the domain's rectangle and the cut curves, freed here */
	unsigned int nmade = 0, ndom = 0, ncut = 0, i, j, nfaces = 0;
	qaws_clip_result** faces = NULL;
	qaws_curve const** single = NULL;   /* one curve per made path */
	qaws_scalar* pts = NULL;
	double const span = (f->u1 - f->u0) + (f->v1 - f->v0), ext = 2e-3 * span;
	qaws_clip_desc cd;
	qaws_status st = QAWS_STATUS_OK;
	unsigned int nl = qaws_internal_trim_loop_count(f->s);
	made = (qaws_curve**)qaws_internal_zalloc((size_t)R->count + 2, sizeof(qaws_curve*));
	single = (qaws_curve const**)qaws_internal_zalloc((size_t)R->count + 2, sizeof(qaws_curve const*));
	dom = (qaws_path_2d*)qaws_internal_zalloc((size_t)nl + 1, sizeof(qaws_path_2d));
	cuts = (qaws_path_2d*)qaws_internal_zalloc((size_t)R->count + 1, sizeof(qaws_path_2d));
	pts = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 2, (size_t)R->npts + 2));
	if (!made || !single || !dom || !cuts || !pts)
	{
		st = QAWS_STATUS_ALLOCATION_FAILURE;
		goto done;
	}
	/* the domain: the trim loops, or the base's rectangle */
	if (nl && f->s != f->base)
		for (i = 0; i < nl; i++)
		{
			int outer = 0;
			unsigned int nc = 0;
			qaws_curve const* const* c = qaws_internal_trim_loop(&nc, &outer, f->s, i);
			dom[ndom].curves = c, dom[ndom].curve_count = nc, dom[ndom].closed = 1;
			ndom++;
		}
	else
	{
		qaws_scalar const r[8] = { (qaws_scalar)f->u0, (qaws_scalar)f->v0, (qaws_scalar)f->u1, (qaws_scalar)f->v0, (qaws_scalar)f->u1, (qaws_scalar)f->v1,
			(qaws_scalar)f->u0, (qaws_scalar)f->v1 };
		st = qaws_curve_create_polyline_2d(&made[nmade], r, 4, 1);
		if (st != QAWS_STATUS_OK)
			goto done;
		single[nmade] = made[nmade];
		dom[0].curves = &single[nmade], dom[0].curve_count = 1, dom[0].closed = 1;
		nmade++;
		ndom = 1;
	}
	/* the A-B seams on it, open ones carried a little past their ends (to cross the domain's border they stop on) */
	for (i = 0; i < R->count && st == QAWS_STATUS_OK; i++)
	{
		qaws_seam_info const* in = &R->seam[i].info;
		qaws_seam_point const* sp = R->pts + R->seam[i].first;
		int side;
		unsigned int n = in->point_count;
		if (in->kind != QAWS_SEAM_A_B)
			continue;
		if (in->operand1 == 0 && in->surface1 == f->index)
			side = 1;
		else if (in->operand2 == 0 && in->surface2 == f->index)
			side = 2;
		else
			continue;
		for (j = 0; j < n; j++)
		{
			pts[2 * j] = side == 1 ? sp[j].u1 : sp[j].u2;
			pts[2 * j + 1] = side == 1 ? sp[j].v1 : sp[j].v2;
		}
		if (!in->closed && n >= 2)
		{
			for (j = 0; j < 2; j++)
			{
				unsigned int const e = j ? n - 1 : 0, o = j ? n - 2 : 1;
				double du = (double)pts[2 * e] - (double)pts[2 * o], dv = (double)pts[2 * e + 1] - (double)pts[2 * o + 1], l = hypot(du, dv);
				if (l > 0)
				{
					pts[2 * e] = (qaws_scalar)((double)pts[2 * e] + ext * du / l);
					pts[2 * e + 1] = (qaws_scalar)((double)pts[2 * e + 1] + ext * dv / l);
				}
			}
		}
		st = qaws_curve_create_polyline_2d(&made[nmade], pts, n, in->closed);
		if (st != QAWS_STATUS_OK)
			goto done;
		single[nmade] = made[nmade];
		cuts[ncut].curves = &single[nmade], cuts[ncut].curve_count = 1, cuts[ncut].closed = in->closed;
		nmade++;
		ncut++;
	}
	memset(&cd, 0, sizeof cd);
	cd.subjects = dom;
	cd.subject_count = ndom;
	cd.fill_rule = QAWS_FILL_EVEN_ODD;
	st = qaws_internal_clip_cut_faces(&faces, &nfaces, &cd, cuts, ncut);
	/* each face a trimmed piece over the base */
	for (i = 0; i < nfaces && st == QAWS_STATUS_OK; i++)
	{
		unsigned int np = qaws_clip_result_get_path_count(faces[i]), k, at = 0, total = 0;
		double** xy = (double**)qaws_internal_zalloc((size_t)np + 1, sizeof(double*));
		unsigned int* cnt = (unsigned int*)qaws_internal_zalloc((size_t)np + 1, sizeof(unsigned int));
		unsigned int* capn = (unsigned int*)qaws_internal_zalloc((size_t)np + 1, sizeof(unsigned int));
		qaws_trim_loop* loops = (qaws_trim_loop*)qaws_internal_zalloc((size_t)np + 1, sizeof(qaws_trim_loop));
		qaws_curve const** cv = NULL;
		qaws_surface* piece = NULL;
		qaws_surface_trim_desc td;
		double pin[2];
		int inside = -1;
		if (!xy || !cnt || !capn || !loops)
			st = QAWS_STATUS_ALLOCATION_FAILURE;
		/* the outer path first */
		for (k = 0; k < np && st == QAWS_STATUS_OK; k++)
		{
			qaws_path_2d p;
			unsigned int slot = qaws_clip_result_is_hole(faces[i], k) ? 1 + at++ : 0;
			if (slot >= np)
				slot = np - 1;
			st = qaws_clip_result_get_path(&p, faces[i], k);
			if (st == QAWS_STATUS_OK)
				st = shs_polygon(&p, &xy[slot], &cnt[slot], &capn[slot]);
			total += cnt[slot];
		}
		if (st == QAWS_STATUS_OK)
		{
			cv = (qaws_curve const**)qaws_internal_zalloc((size_t)total + np + 1, sizeof(qaws_curve const*));
			if (!cv)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
		}
		for (k = 0, at = 0; k < np && st == QAWS_STATUS_OK; k++)
		{
			unsigned int got = cnt[k] >= 3 ? shs_polygon_curves(H, xy[k], cnt[k], cv + at) : 0;
			if (!got)
				st = QAWS_STATUS_ALLOCATION_FAILURE;
			loops[k].curves = cv + at, loops[k].curve_count = got, loops[k].is_outer = k == 0;
			at += got;
		}
		if (st == QAWS_STATUS_OK)
		{
			memset(&td, 0, sizeof td);
			td.base = f->base;
			td.loops = loops;
			td.loop_count = np;
			st = qaws_surface_create_trimmed(&piece, &td);
		}
		if (st == QAWS_STATUS_OK && b_is_solid)
		{
			qaws_surface_eval_result r;
			double p3[3];
			shs_inner_point((double const* const*)xy, cnt, np, pin);
			memset(&r, 0, sizeof r);
			qaws_surface_evaluate(&r, f->base, (qaws_scalar)pin[0], (qaws_scalar)pin[1], QAWS_SURFACE_EVAL_POSITION);
			p3[0] = (double)r.position.x, p3[1] = (double)r.position.y, p3[2] = (double)r.position.z;
			inside = shs_winding(T, p3) >= 0.5;
		}
		if (st == QAWS_STATUS_OK && H->count == H->cap)
		{
			unsigned int nc = H->cap ? 2 * H->cap : 16;
			qaws_surface** p2 = (qaws_surface**)qaws_internal_realloc(H->piece, qaws_internal_mul2(sizeof(qaws_surface*), nc));
			unsigned int* f2 = p2 ? (unsigned int*)qaws_internal_realloc(H->from, qaws_internal_mul2(sizeof(unsigned int), nc)) : NULL;
			int* i2 = f2 ? (int*)qaws_internal_realloc(H->inside, qaws_internal_mul2(sizeof(int), nc)) : NULL;
			if (p2)
				H->piece = p2;
			if (f2)
				H->from = f2;
			if (i2)
			{
				H->inside = i2;
				H->cap = nc;
			}
			else
				st = QAWS_STATUS_ALLOCATION_FAILURE;
		}
		if (st == QAWS_STATUS_OK)
		{
			H->piece[H->count] = piece;
			H->from[H->count] = f->index;
			H->inside[H->count++] = inside;
		}
		else if (piece)
			qaws_surface_destroy(piece);
		for (k = 0; k < np && xy; k++)
			qaws_internal_free(xy[k]);
		qaws_internal_free(xy);
		qaws_internal_free(cnt);
		qaws_internal_free(capn);
		qaws_internal_free(loops);
		qaws_internal_free(cv);
	}
done:
	for (i = 0; i < nfaces; i++)
		qaws_clip_result_destroy(faces[i]);
	qaws_internal_free(faces);
	for (i = 0; i < nmade; i++)
		qaws_curve_destroy(made[i]);
	qaws_internal_free(made);
	qaws_internal_free(single);
	qaws_internal_free(dom);
	qaws_internal_free(cuts);
	qaws_internal_free(pts);
	return st;
}

qaws_status qaws_surface_shatter_create(qaws_surface_shatter** out_shatter, qaws_surface_seam_desc const* desc, int b_is_solid)
{
	qaws_surface_shatter* H;
	qaws_surface_seams R;
	shs_surf* f = NULL;
	shs_tris T;
	unsigned int ns = 0, k;
	double ext = 1;
	qaws_status st;
	if (out_shatter)
		*out_shatter = NULL;
	if (!out_shatter || !desc || !desc->a_count || !desc->b_count || !shs_valid(desc->a, desc->a_count) || !shs_valid(desc->b, desc->b_count))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&R, 0, sizeof R);
	memset(&T, 0, sizeof T);
	H = (qaws_surface_shatter*)qaws_internal_zalloc(1, sizeof(qaws_surface_shatter));
	if (!H)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	st = shs_scene(&f, &ns, &ext, desc);
	if (st == QAWS_STATUS_OK && desc->b_count)
		st = shs_seams(&R, f, ns, ext, desc, QAWS_SEAM_A_B);
	if (st == QAWS_STATUS_OK && b_is_solid)
		st = shs_tris_build(&T, f, ns, desc->resolution ? desc->resolution : 64);
	for (k = 0; k < desc->a_count && st == QAWS_STATUS_OK; k++)
		st = shs_shatter_surface(H, &f[k], &R, &T, b_is_solid);
	qaws_internal_free(f);
	qaws_internal_free(R.seam);
	qaws_internal_free(R.pts);
	qaws_internal_free(T.x);
	if (st != QAWS_STATUS_OK)
	{
		qaws_surface_shatter_destroy(H);
		return st;
	}
	*out_shatter = H;
	return QAWS_STATUS_OK;
}
