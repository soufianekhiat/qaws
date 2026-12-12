#include "qaws_internal_surface.h"
#include "qaws_internal_curve.h"
#include "../qaws_inspect.h"
#include "../qaws_surface.h"
#include "../qaws_curve.h"
#include "qaws_internal_memory.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

qaws_surface* qaws_internal_surface_alloc_ex(
	qaws_surface_kind kind,
	unsigned int u_degree,
	unsigned int v_degree,
	qaws_range u_range,
	qaws_range v_range,
	qaws_surface_vtable const* vtable,
	qaws_allocator const* allocator)
{
	/* a custom allocator is kept by value right after the surface (see qaws_internal_curve_alloc_ex) */
	int custom = allocator && allocator->alloc;
	size_t at = (sizeof(qaws_surface) + sizeof(void*) - 1) / sizeof(void*) * sizeof(void*);
	qaws_surface* s = (qaws_surface*)qaws_internal_alloc(at + (custom ? sizeof(qaws_allocator) : 0), allocator);
	if (!s) return NULL;
	s->kind = kind;
	s->u_degree = u_degree;
	s->v_degree = v_degree;
	s->u_range = u_range;
	s->v_range = v_range;
	s->vtable = vtable;
	s->impl = NULL;
	s->allocator = NULL;
	if (custom)
	{
		qaws_allocator* copy = (qaws_allocator*)((unsigned char*)s + at);
		memset(copy, 0, sizeof *copy);
		copy->alloc = allocator->alloc;
		copy->dealloc = allocator->dealloc;
		copy->user_data = allocator->user_data;
		if (allocator->alloc == qaws_allocator_extended)
		{
			copy->alloc_sized = allocator->alloc_sized;
			copy->dealloc_sized = allocator->dealloc_sized;
			copy->resize = allocator->resize;
		}
		s->allocator = copy;
	}
	return s;
}

qaws_surface* qaws_internal_surface_alloc(
	qaws_surface_kind kind,
	unsigned int u_degree,
	unsigned int v_degree,
	qaws_range u_range,
	qaws_range v_range,
	qaws_surface_vtable const* vtable)
{
	return qaws_internal_surface_alloc_ex(
		kind, u_degree, v_degree, u_range, v_range, vtable, NULL);
}

void qaws_internal_surface_free(qaws_surface* surface)
{
	if (surface)
	{
		if (surface->vtable && surface->vtable->destroy_impl && surface->impl)
			surface->vtable->destroy_impl(surface->impl, surface->allocator);
		qaws_internal_dealloc(surface, surface->allocator);
	}
}

unsigned int qaws_internal_surface_uniform_knots(
	qaws_scalar* out_knots,
	unsigned int capacity,
	unsigned int degree,
	unsigned int num_cp)
{
	unsigned int knot_count = num_cp + degree + 1;
	unsigned int i;
	unsigned int n_internal;
	if (knot_count > capacity) return 0;

	/* Clamped: first (degree+1) knots = 0, last (degree+1) knots = 1 */
	for (i = 0; i <= degree; i++)
		out_knots[i] = (qaws_scalar)0;
	n_internal = knot_count - 2 * (degree + 1);
	for (i = 0; i < n_internal; i++)
		out_knots[degree + 1 + i] = (qaws_scalar)(i + 1) / (qaws_scalar)(n_internal + 1);
	for (i = 0; i <= degree; i++)
		out_knots[knot_count - 1 - i] = (qaws_scalar)1;
	return knot_count;
}

qaws_status qaws_internal_surface_write_nurbs_form(
	struct qaws_surface_nurbs_form* io_form,
	unsigned int u_degree,
	unsigned int v_degree,
	unsigned int u_count,
	unsigned int v_count,
	qaws_scalar const* control_points,
	qaws_scalar const* weights,
	qaws_scalar const* u_knots,
	qaws_scalar const* v_knots)
{
	size_t n = (size_t)u_count * v_count, i;
	io_form->u_degree = u_degree;
	io_form->v_degree = v_degree;
	io_form->u_point_count = u_count;
	io_form->v_point_count = v_count;
	io_form->u_knot_count = u_count + u_degree + 1;
	io_form->v_knot_count = v_count + v_degree + 1;
	for (i = 0; io_form->control_points && i < n; i++)
	{
		io_form->control_points[i].x = control_points[i * 3];
		io_form->control_points[i].y = control_points[i * 3 + 1];
		io_form->control_points[i].z = control_points[i * 3 + 2];
	}
	for (i = 0; io_form->weights && i < n; i++)
		io_form->weights[i] = weights ? weights[i] : (qaws_scalar)1;
	if (io_form->u_knots)
	{
		if (u_knots)
			memcpy(io_form->u_knots, u_knots, sizeof(qaws_scalar) * io_form->u_knot_count);
		else
			qaws_internal_surface_uniform_knots(io_form->u_knots, io_form->u_knot_count, u_degree, u_count);
	}
	if (io_form->v_knots)
	{
		if (v_knots)
			memcpy(io_form->v_knots, v_knots, sizeof(qaws_scalar) * io_form->v_knot_count);
		else
			qaws_internal_surface_uniform_knots(io_form->v_knots, io_form->v_knot_count, v_degree, v_count);
	}
	return QAWS_STATUS_OK;
}

void qaws_internal_surface_catmull_rom_blend(
	qaws_vec3* out_pos, qaws_vec3* out_deriv,
	qaws_vec3 const* pts, qaws_scalar const* params,
	unsigned int n_pts, qaws_scalar t)
{
	unsigned int seg;
	unsigned int i0, i1, i2, i3;
	qaws_scalar s, dt;
	qaws_vec3 m0, m1;
	qaws_scalar s2, s3;
	qaws_scalar h00, h10, h01, h11;
	qaws_scalar dh00, dh10, dh01, dh11;
	qaws_scalar inv_dt;

	/* Special case: 2 points = linear interpolation */
	if (n_pts == 2)
	{
		qaws_scalar denom = params[1] - params[0];
		qaws_scalar alpha;
		if (QAWS_FABS(denom) < QAWS_LITERAL(1e-12))
			alpha = QAWS_LITERAL(0.5);
		else
			alpha = (t - params[0]) / denom;
		if (alpha < QAWS_ZERO) alpha = QAWS_ZERO;
		if (alpha > QAWS_ONE) alpha = QAWS_ONE;
		out_pos->x = (QAWS_ONE - alpha) * pts[0].x + alpha * pts[1].x;
		out_pos->y = (QAWS_ONE - alpha) * pts[0].y + alpha * pts[1].y;
		out_pos->z = (QAWS_ONE - alpha) * pts[0].z + alpha * pts[1].z;
		if (out_deriv)
		{
			qaws_scalar inv = (QAWS_FABS(denom) < QAWS_LITERAL(1e-12))
				? QAWS_ZERO : QAWS_ONE / denom;
			out_deriv->x = (pts[1].x - pts[0].x) * inv;
			out_deriv->y = (pts[1].y - pts[0].y) * inv;
			out_deriv->z = (pts[1].z - pts[0].z) * inv;
		}
		return;
	}

	/* Find segment: params[seg] <= t < params[seg+1] */
	seg = 0;
	{
		unsigned int k;
		for (k = 0; k < n_pts - 2; k++)
		{
			if (t < params[k + 1])
			{
				seg = k;
				break;
			}
			seg = k;
		}
		if (t >= params[n_pts - 2])
			seg = n_pts - 2;
	}

	/* Indices for the 4 surrounding points (clamped) */
	i1 = seg;
	i2 = seg + 1;
	i0 = (seg > 0) ? seg - 1 : 0;
	i3 = (seg + 2 < n_pts) ? seg + 2 : n_pts - 1;

	/* Local parameter s in [0,1] within the segment */
	dt = params[i2] - params[i1];
	if (QAWS_FABS(dt) < QAWS_LITERAL(1e-12))
	{
		*out_pos = pts[i1];
		if (out_deriv)
		{
			out_deriv->x = QAWS_ZERO;
			out_deriv->y = QAWS_ZERO;
			out_deriv->z = QAWS_ZERO;
		}
		return;
	}
	s = (t - params[i1]) / dt;
	if (s < QAWS_ZERO) s = QAWS_ZERO;
	if (s > QAWS_ONE) s = QAWS_ONE;

	/* Compute tangents at i1 and i2 using Catmull-Rom (non-uniform) */
	{
		qaws_scalar dp_prev = params[i2] - params[i0];
		if (QAWS_FABS(dp_prev) < QAWS_LITERAL(1e-12))
			dp_prev = QAWS_ONE;
		m0.x = (pts[i2].x - pts[i0].x) / dp_prev * dt;
		m0.y = (pts[i2].y - pts[i0].y) / dp_prev * dt;
		m0.z = (pts[i2].z - pts[i0].z) / dp_prev * dt;
	}
	{
		qaws_scalar dp_next = params[i3] - params[i1];
		if (QAWS_FABS(dp_next) < QAWS_LITERAL(1e-12))
			dp_next = QAWS_ONE;
		m1.x = (pts[i3].x - pts[i1].x) / dp_next * dt;
		m1.y = (pts[i3].y - pts[i1].y) / dp_next * dt;
		m1.z = (pts[i3].z - pts[i1].z) / dp_next * dt;
	}

	/* Hermite basis functions */
	s2 = s * s;
	s3 = s2 * s;
	h00 = QAWS_LITERAL(2.0) * s3 - QAWS_LITERAL(3.0) * s2 + QAWS_ONE;
	h10 = s3 - QAWS_LITERAL(2.0) * s2 + s;
	h01 = -QAWS_LITERAL(2.0) * s3 + QAWS_LITERAL(3.0) * s2;
	h11 = s3 - s2;

	out_pos->x = h00 * pts[i1].x + h10 * m0.x + h01 * pts[i2].x + h11 * m1.x;
	out_pos->y = h00 * pts[i1].y + h10 * m0.y + h01 * pts[i2].y + h11 * m1.y;
	out_pos->z = h00 * pts[i1].z + h10 * m0.z + h01 * pts[i2].z + h11 * m1.z;

	if (out_deriv)
	{
		/* Derivatives of Hermite basis w.r.t. s */
		dh00 = QAWS_LITERAL(6.0) * s2 - QAWS_LITERAL(6.0) * s;
		dh10 = QAWS_LITERAL(3.0) * s2 - QAWS_LITERAL(4.0) * s + QAWS_ONE;
		dh01 = -QAWS_LITERAL(6.0) * s2 + QAWS_LITERAL(6.0) * s;
		dh11 = QAWS_LITERAL(3.0) * s2 - QAWS_LITERAL(2.0) * s;

		/* ds/dt = 1/dt, so d/dt = d/ds * (1/dt) */
		inv_dt = QAWS_ONE / dt;
		out_deriv->x = (dh00 * pts[i1].x + dh10 * m0.x
			+ dh01 * pts[i2].x + dh11 * m1.x) * inv_dt;
		out_deriv->y = (dh00 * pts[i1].y + dh10 * m0.y
			+ dh01 * pts[i2].y + dh11 * m1.y) * inv_dt;
		out_deriv->z = (dh00 * pts[i1].z + dh10 * m0.z
			+ dh01 * pts[i2].z + dh11 * m1.z) * inv_dt;
	}
}

unsigned int qaws_internal_catmull_rom_weights(
	unsigned int* out_index,
	qaws_scalar const* params,
	unsigned int n_pts,
	qaws_scalar t,
	qaws_scalar (*out_w)[4])
{
	unsigned int seg = 0, i0, i1, i2, i3, r, k;
	qaws_scalar dt, s, c0, c1, inv = QAWS_ONE;
	qaws_scalar h[4][4]; /* h[r][basis] for basis h00, h10, h01, h11 */

	for (r = 0; r < QAWS_INTERNAL_CR_ROWS; r++)
		for (k = 0; k < 4; k++)
			out_w[r][k] = QAWS_ZERO;

	/* Same cases as qaws_internal_surface_catmull_rom_blend. */
	if (n_pts == 2)
	{
		qaws_scalar denom = params[1] - params[0];
		qaws_scalar alpha, d;
		out_index[0] = out_index[2] = 0;
		out_index[1] = out_index[3] = 1;
		if (QAWS_FABS(denom) < QAWS_LITERAL(1e-12))
		{
			out_w[0][0] = out_w[0][1] = QAWS_LITERAL(0.5);
			return 4;
		}
		alpha = (t - params[0]) / denom;
		d = QAWS_ONE / denom;
		if (alpha < QAWS_ZERO) { alpha = QAWS_ZERO; d = QAWS_ZERO; }
		if (alpha > QAWS_ONE) { alpha = QAWS_ONE; d = QAWS_ZERO; }
		out_w[0][0] = QAWS_ONE - alpha;
		out_w[0][1] = alpha;
		out_w[1][0] = -d;
		out_w[1][1] = d;
		return 4;
	}

	for (k = 0; k < n_pts - 2; k++)
	{
		if (t < params[k + 1])
		{
			seg = k;
			break;
		}
		seg = k;
	}
	if (t >= params[n_pts - 2])
		seg = n_pts - 2;

	i1 = seg;
	i2 = seg + 1;
	i0 = (seg > 0) ? seg - 1 : 0;
	i3 = (seg + 2 < n_pts) ? seg + 2 : n_pts - 1;
	out_index[0] = i0;
	out_index[1] = i1;
	out_index[2] = i2;
	out_index[3] = i3;

	dt = params[i2] - params[i1];
	if (QAWS_FABS(dt) < QAWS_LITERAL(1e-12))
	{
		out_w[0][1] = QAWS_ONE;
		return 4;
	}
	s = (t - params[i1]) / dt;
	if (s < QAWS_ZERO || s > QAWS_ONE)
	{
		/* Clamped outside the parameter span: constant in t. */
		s = s < QAWS_ZERO ? QAWS_ZERO : QAWS_ONE;
		inv = QAWS_ZERO;
	}
	else
		inv = QAWS_ONE / dt;

	{
		qaws_scalar dp_prev = params[i2] - params[i0];
		qaws_scalar dp_next = params[i3] - params[i1];
		if (QAWS_FABS(dp_prev) < QAWS_LITERAL(1e-12)) dp_prev = QAWS_ONE;
		if (QAWS_FABS(dp_next) < QAWS_LITERAL(1e-12)) dp_next = QAWS_ONE;
		c0 = dt / dp_prev;
		c1 = dt / dp_next;
	}

	/* Hermite basis and its s-derivatives. */
	h[0][0] = 2 * s * s * s - 3 * s * s + 1;  h[0][1] = s * s * s - 2 * s * s + s;
	h[0][2] = -2 * s * s * s + 3 * s * s;     h[0][3] = s * s * s - s * s;
	h[1][0] = 6 * s * s - 6 * s;              h[1][1] = 3 * s * s - 4 * s + 1;
	h[1][2] = -6 * s * s + 6 * s;             h[1][3] = 3 * s * s - 2 * s;
	h[2][0] = 12 * s - 6;                     h[2][1] = 6 * s - 4;
	h[2][2] = -12 * s + 6;                    h[2][3] = 6 * s - 2;
	h[3][0] = 12;                             h[3][1] = 6;
	h[3][2] = -12;                            h[3][3] = 6;

	{
		qaws_scalar scale = QAWS_ONE;
		for (r = 0; r < 4; r++)
		{
			/* Q = h00 P1 + h10 c0 (P2 - P0) + h01 P2 + h11 c1 (P3 - P1) */
			out_w[r][0] = -h[r][1] * c0 * scale;
			out_w[r][1] = (h[r][0] - h[r][3] * c1) * scale;
			out_w[r][2] = (h[r][2] + h[r][1] * c0) * scale;
			out_w[r][3] = h[r][3] * c1 * scale;
			scale *= inv;
		}
	}
	return 4;
}
/* ---- spline spaces and the fit in them ---- */

#define QAWS_SF_MAX_DEGREE 31

void qaws_internal_spline_space_init(qaws_internal_spline_space* space, unsigned int degree)
{
	memset(space, 0, sizeof *space);
	space->degree = degree;
}

void qaws_internal_spline_space_free(qaws_internal_spline_space* space)
{
	qaws_internal_free(space->at);
	qaws_internal_free(space->continuity);
	memset(space, 0, sizeof *space);
}

/* a breakpoint at t (ignored outside (0, 1)), its continuity the lower of the two when there already is one */
static qaws_status sf_add_break(qaws_internal_spline_space* s, qaws_scalar t, int continuity)
{
	unsigned int i, k;
	if (!(t > QAWS_ZERO && t < QAWS_ONE))
		return QAWS_STATUS_OK;
	for (i = 0; i < s->count && s->at[i] < t; i++)
		;
	if (i < s->count && s->at[i] == t)
	{
		if (continuity < s->continuity[i])
			s->continuity[i] = continuity;
		return QAWS_STATUS_OK;
	}
	if (s->count == s->capacity)
	{
		unsigned int cap = s->capacity ? 2 * s->capacity : 16;
		qaws_scalar* at = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * cap);
		int* c = (int*)qaws_internal_malloc(sizeof(int) * cap);
		if (!at || !c)
		{
			qaws_internal_free(at);
			qaws_internal_free(c);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		if (s->count)
		{
			memcpy(at, s->at, sizeof(qaws_scalar) * s->count);
			memcpy(c, s->continuity, sizeof(int) * s->count);
		}
		qaws_internal_free(s->at);
		qaws_internal_free(s->continuity);
		s->at = at, s->continuity = c, s->capacity = cap;
	}
	for (k = s->count; k > i; k--)
	{
		s->at[k] = s->at[k - 1];
		s->continuity[k] = s->continuity[k - 1];
	}
	s->at[i] = t, s->continuity[i] = continuity;
	s->count++;
	return QAWS_STATUS_OK;
}

qaws_status qaws_internal_spline_space_add_curve(qaws_internal_spline_space* space, qaws_curve const* curve)
{
	qaws_curve_nurbs_form form;
	qaws_range r = qaws_curve_get_parameter_range(curve);
	qaws_scalar* data;
	qaws_scalar len = r.max_value - r.min_value;
	unsigned int i, j;
	qaws_status st;
	memset(&form, 0, sizeof form);
	if ((st = qaws_curve_get_nurbs_form(&form, curve)) != QAWS_STATUS_OK)
		return st;
	if (!(len > QAWS_ZERO) || form.degree > QAWS_SF_MAX_DEGREE)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	data = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * ((size_t)form.point_count + form.knot_count + 1));
	if (!data)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	form.weights = data;
	form.knots = data + form.point_count;
	if ((st = qaws_curve_get_nurbs_form(&form, curve)) == QAWS_STATUS_OK)
	{
		for (i = 1; i < form.point_count; i++)
			if (form.weights[i] != form.weights[0])
				st = QAWS_STATUS_UNSUPPORTED_OPERATION;
		if (form.degree > space->degree)
			space->degree = form.degree;
		/* each distinct knot inside the range: C^(degree - multiplicity) there */
		for (i = 0; st == QAWS_STATUS_OK && i < form.knot_count; i = j)
		{
			qaws_scalar k = form.knots[i];
			for (j = i; j < form.knot_count && form.knots[j] == k; j++)
				;
			if (k > r.min_value && k < r.max_value)
			{
				int c = (int)form.degree - (int)(j - i);
				if (c < 0)
					st = QAWS_STATUS_UNSUPPORTED_OPERATION;
				else
					st = sf_add_break(space, (k - r.min_value) / len, c);
			}
		}
	}
	qaws_internal_free(data);
	return st;
}

qaws_status qaws_internal_spline_space_add_blend(qaws_internal_spline_space* space, qaws_scalar const* params, unsigned int count)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	if (count < 2)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	for (i = 0; i + 1 < count; i++)
		if (!(params[i + 1] - params[i] >= QAWS_LITERAL(1e-12)))
			return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (space->degree < (count > 2 ? 3u : 1u))
		space->degree = count > 2 ? 3u : 1u;
	for (i = 0; st == QAWS_STATUS_OK && i < count; i++)
		st = sf_add_break(space, params[i], i == 0 || i + 1 == count ? 0 : 1);
	return st;
}

qaws_status qaws_internal_spline_space_add_uniform(qaws_internal_spline_space* space, unsigned int degree, unsigned int spans)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	if (degree > space->degree)
		space->degree = degree;
	for (i = 1; st == QAWS_STATUS_OK && i < spans; i++)
		st = sf_add_break(space, (qaws_scalar)i / (qaws_scalar)spans, (int)degree - 1);
	return st;
}

/* the clamped knot vector of a space on [0, 1]: degree + 1 ends, each breakpoint degree - continuity times */
static qaws_scalar* sf_knots(qaws_internal_spline_space const* s, unsigned int* out_count)
{
	unsigned int p = s->degree, n = 2 * (p + 1), i, k, m = 0;
	qaws_scalar* U;
	for (i = 0; i < s->count; i++)
		if (s->continuity[i] < (int)p)
			n += p - (unsigned int)s->continuity[i];
	U = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * n);
	if (!U)
		return NULL;
	for (k = 0; k <= p; k++) U[m++] = QAWS_ZERO;
	for (i = 0; i < s->count; i++)
		for (k = 0; s->continuity[i] < (int)p && k < p - (unsigned int)s->continuity[i]; k++) U[m++] = s->at[i];
	for (k = 0; k <= p; k++) U[m++] = QAWS_ONE;
	*out_count = n;
	return U;
}

/* the span of t among n basis functions of degree p (the last span at the end) and its p + 1 basis values (de Boor) */
static unsigned int sf_basis(qaws_scalar const* U, unsigned int n, unsigned int p, double t, double* N)
{
	unsigned int lo = p, hi = n, span, j, r;
	double left[QAWS_SF_MAX_DEGREE + 1], right[QAWS_SF_MAX_DEGREE + 1];
	if (t >= (double)U[n])
		span = n - 1;
	else
	{
		while (hi - lo > 1)
		{
			unsigned int mid = (lo + hi) / 2;
			if (t < (double)U[mid])
				hi = mid;
			else
				lo = mid;
		}
		span = lo;
	}
	N[0] = 1;
	for (j = 1; j <= p; j++)
	{
		double saved = 0;
		left[j] = t - (double)U[span + 1 - j];
		right[j] = (double)U[span + j] - t;
		for (r = 0; r < j; r++)
		{
			double den = right[r + 1] + left[j - r], tmp = den != 0 ? N[r] / den : 0;
			N[r] = saved + right[r + 1] * tmp;
			saved = left[j - r] * tmp;
		}
		N[j] = saved;
	}
	return span;
}

/* the collocation matrix at the Greville points g (n of them, written), banded (width 2p + 1), factored without pivoting
   (collocation at Greville points is totally positive: elimination without pivoting is stable) */
static qaws_status sf_collocate(double* band, double* g, qaws_scalar const* U, unsigned int n, unsigned int p)
{
	unsigned int w = 2 * p + 1, i, k, j;
	double N[QAWS_SF_MAX_DEGREE + 1];
	memset(band, 0, sizeof(double) * (size_t)n * w);
	for (i = 0; i < n; i++)
	{
		unsigned int span;
		double s = 0;
		for (k = 1; k <= p; k++) s += (double)U[i + k];
		g[i] = p ? s / p : 0.5 * ((double)U[i] + (double)U[i + 1]);
		span = sf_basis(U, n, p, g[i], N);
		for (k = 0; k <= p; k++)
		{
			j = span - p + k;
			if (j + p < i || j > i + p)
				return QAWS_STATUS_INTERNAL_ERROR;
			band[(size_t)i * w + (j + p - i)] = N[k];
		}
	}
	for (k = 0; k < n; k++)
	{
		double piv = band[(size_t)k * w + p];
		if (!(fabs(piv) > 1e-300))
			return QAWS_STATUS_NUMERICAL_FAILURE;
		for (i = k + 1; i < n && i <= k + p; i++)
		{
			double l = band[(size_t)i * w + (k + p - i)] / piv;
			band[(size_t)i * w + (k + p - i)] = l;
			for (j = k + 1; j < n && j <= k + p; j++) band[(size_t)i * w + (j + p - i)] -= l * band[(size_t)k * w + (j + p - k)];
		}
	}
	return QAWS_STATUS_OK;
}

/* x (n entries of 3 doubles, stride doubles apart) solved in place against the factored band */
static void sf_solve(double const* band, unsigned int n, unsigned int p, double* x, size_t stride)
{
	unsigned int w = 2 * p + 1, i, j, c;
	for (i = 1; i < n; i++)
		for (j = i > p ? i - p : 0; j < i; j++)
			for (c = 0; c < 3; c++) x[i * stride + c] -= band[(size_t)i * w + (j + p - i)] * x[j * stride + c];
	for (i = n; i-- > 0;)
	{
		for (j = i + 1; j < n && j <= i + p; j++)
			for (c = 0; c < 3; c++) x[i * stride + c] -= band[(size_t)i * w + (j + p - i)] * x[j * stride + c];
		for (c = 0; c < 3; c++) x[i * stride + c] /= band[(size_t)i * w + p];
	}
}

qaws_status qaws_internal_surface_fit_space(
	struct qaws_surface_nurbs_form* io_form,
	qaws_surface const* surface,
	qaws_internal_spline_space const* u_space,
	qaws_internal_spline_space const* v_space)
{
	unsigned int pu = u_space->degree, pv = v_space->degree, ku = 0, kv = 0, nu, nv, i, j;
	double u0 = (double)surface->u_range.min_value, du = (double)surface->u_range.max_value - u0;
	double v0 = (double)surface->v_range.min_value, dv = (double)surface->v_range.max_value - v0;
	qaws_scalar *U = NULL, *V = NULL, *cp = NULL;
	double *bu = NULL, *bv = NULL, *gu = NULL, *gv = NULL, *F = NULL;
	qaws_status st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (pu < 1 || pv < 1 || pu > QAWS_SF_MAX_DEGREE || pv > QAWS_SF_MAX_DEGREE)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	U = sf_knots(u_space, &ku);
	V = sf_knots(v_space, &kv);
	if (!U || !V)
		goto done;
	nu = ku - pu - 1, nv = kv - pv - 1;
	if (io_form->control_points)
	{
		bu = (double*)qaws_internal_malloc(sizeof(double) * (size_t)nu * (2 * pu + 1));
		bv = (double*)qaws_internal_malloc(sizeof(double) * (size_t)nv * (2 * pv + 1));
		gu = (double*)qaws_internal_malloc(sizeof(double) * nu);
		gv = (double*)qaws_internal_malloc(sizeof(double) * nv);
		F = (double*)qaws_internal_malloc(sizeof(double) * 3 * (size_t)nu * nv);
		cp = (qaws_scalar*)qaws_internal_malloc(sizeof(qaws_scalar) * 3 * (size_t)nu * nv);
		if (!bu || !bv || !gu || !gv || !F || !cp)
			goto done;
		if ((st = sf_collocate(bu, gu, U, nu, pu)) != QAWS_STATUS_OK || (st = sf_collocate(bv, gv, V, nv, pv)) != QAWS_STATUS_OK)
			goto done;
		for (i = 0; i < nu; i++)
			for (j = 0; j < nv; j++)
			{
				qaws_surface_eval_result r;
				double* f = F + 3 * ((size_t)i * nv + j);
				memset(&r, 0, sizeof r);
				if ((st = qaws_surface_evaluate(&r, surface, (qaws_scalar)(u0 + gu[i] * du), (qaws_scalar)(v0 + gv[j] * dv),
					QAWS_SURFACE_EVAL_POSITION)) != QAWS_STATUS_OK)
					goto done;
				f[0] = (double)r.position.x, f[1] = (double)r.position.y, f[2] = (double)r.position.z;
			}
		for (j = 0; j < nv; j++) sf_solve(bu, nu, pu, F + 3 * (size_t)j, 3 * (size_t)nv);
		for (i = 0; i < nu; i++) sf_solve(bv, nv, pv, F + 3 * (size_t)i * nv, 3);
		for (i = 0; i < 3 * nu * nv; i++) cp[i] = (qaws_scalar)F[i];
	}
	/* (the knots onto the surface's parameter ranges) */
	for (i = 0; i < ku; i++) U[i] = (qaws_scalar)(u0 + (double)U[i] * du);
	for (i = 0; i < kv; i++) V[i] = (qaws_scalar)(v0 + (double)V[i] * dv);
	U[ku - 1] = surface->u_range.max_value, V[kv - 1] = surface->v_range.max_value;
	st = qaws_internal_surface_write_nurbs_form(io_form, pu, pv, nu, nv, cp, NULL, U, V);
done:
	qaws_internal_free(U); qaws_internal_free(V); qaws_internal_free(cp);
	qaws_internal_free(bu); qaws_internal_free(bv); qaws_internal_free(gu); qaws_internal_free(gv); qaws_internal_free(F);
	return st;
}
