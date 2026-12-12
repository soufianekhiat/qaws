#include "qaws_surface_bspline.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_diff.h"
#include "internal/qaws_internal_basis.h"
#include "internal/qaws_internal_curve.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "qaws_platform.h"
#include "simd/qaws_simd.h"

/* the tensor sums: the u and v basis functions and derivatives (rows of degree + 1, u_es and v_es scalars apart) times
   the control points of knot spans u_span and v_span */
QAWS_INTERNAL_FORCE_INLINE qaws_status bspline_surface_sum(
	qaws_surface_bspline_impl const* impl,
	unsigned int ud,
	unsigned int vd,
	unsigned int u_span,
	unsigned int v_span,
	qaws_scalar const* u_ders,
	unsigned int u_es,
	qaws_scalar const* v_ders,
	unsigned int v_es,
	unsigned int max_u_deriv,
	unsigned int max_v_deriv,
	unsigned int eval_flags,
	qaws_surface_eval_result* out_result)
{
	unsigned int vc = impl->v_count;
	qaws_scalar const* cp = impl->control_points;
	unsigned int u_order = ud + 1;
	unsigned int v_order = vd + 1;
	unsigned int ku, kv, i, j;
	qaws_scalar S[3][3][3]; /* S[ku][kv] = d^(ku+kv) S / du^ku dv^kv */

	/* Compute S[ku][kv] = sum_i sum_j N'_i^(ku)(u) * N'_j^(kv)(v) * P[i][j] */
	memset(S, 0, sizeof(S));
	for (ku = 0; ku <= max_u_deriv; ku++)
	{
		for (kv = 0; kv <= max_v_deriv; kv++)
		{
			/* only the sums a flag reads (each has its own accumulator) */
			unsigned int const reads = ku == 0 ? (kv == 0 ? QAWS_SURFACE_EVAL_POSITION : kv == 1 ? QAWS_SURFACE_EVAL_DV : QAWS_SURFACE_EVAL_DVV)
				: ku == 1 ? (kv == 0 ? QAWS_SURFACE_EVAL_DU : kv == 1 ? QAWS_SURFACE_EVAL_DUV : 0)
				: (kv == 0 ? QAWS_SURFACE_EVAL_DUU : 0);
			if (!(eval_flags & reads))
				continue;
			for (i = 0; i < u_order; i++)
			{
				unsigned int ci = u_span - ud + i;
				qaws_scalar Nu = u_ders[(ku * u_order + i) * u_es];
				for (j = 0; j < v_order; j++)
				{
					unsigned int cj = v_span - vd + j;
					qaws_scalar Nv = v_ders[(kv * v_order + j) * v_es];
					qaws_scalar w = Nu * Nv;
					unsigned int cp_idx = (ci * vc + cj) * 3;
					S[ku][kv][0] += w * cp[cp_idx + 0];
					S[ku][kv][1] += w * cp[cp_idx + 1];
					S[ku][kv][2] += w * cp[cp_idx + 2];
				}
			}
		}
	}

	/* Position */
	if (eval_flags & QAWS_SURFACE_EVAL_POSITION)
	{
		out_result->position.x = S[0][0][0];
		out_result->position.y = S[0][0][1];
		out_result->position.z = S[0][0][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_POSITION;
	}

	/* du */
	if (eval_flags & QAWS_SURFACE_EVAL_DU)
	{
		out_result->du.x = S[1][0][0];
		out_result->du.y = S[1][0][1];
		out_result->du.z = S[1][0][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_DU;
	}

	/* dv */
	if (eval_flags & QAWS_SURFACE_EVAL_DV)
	{
		out_result->dv.x = S[0][1][0];
		out_result->dv.y = S[0][1][1];
		out_result->dv.z = S[0][1][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_DV;
	}

	/* duu */
	if ((eval_flags & QAWS_SURFACE_EVAL_DUU) && max_u_deriv >= 2)
	{
		out_result->duu.x = S[2][0][0];
		out_result->duu.y = S[2][0][1];
		out_result->duu.z = S[2][0][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_DUU;
	}

	/* dvv */
	if ((eval_flags & QAWS_SURFACE_EVAL_DVV) && max_v_deriv >= 2)
	{
		out_result->dvv.x = S[0][2][0];
		out_result->dvv.y = S[0][2][1];
		out_result->dvv.z = S[0][2][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_DVV;
	}

	/* duv */
	if ((eval_flags & QAWS_SURFACE_EVAL_DUV) && max_u_deriv >= 1 && max_v_deriv >= 1)
	{
		out_result->duv.x = S[1][1][0];
		out_result->duv.y = S[1][1][1];
		out_result->duv.z = S[1][1][2];
		out_result->valid_flags |= QAWS_SURFACE_EVAL_DUV;
	}

	/* Normal */
	if (eval_flags & QAWS_SURFACE_EVAL_NORMAL)
	{
		qaws_internal_surface_normal(&out_result->normal, out_result->du, out_result->dv);
		out_result->valid_flags |= QAWS_SURFACE_EVAL_NORMAL;
	}
	return QAWS_STATUS_OK;
}

/* Evaluate a tensor-product B-spline surface at (u,v).
   Uses basis function derivatives from qaws_internal_bspline_basis_derivs. */
static qaws_status bspline_surface_eval(
	qaws_surface const* surface,
	qaws_scalar u,
	qaws_scalar v,
	unsigned int eval_flags,
	qaws_surface_eval_result* out_result)
{
	qaws_surface_bspline_impl const* impl =
		(qaws_surface_bspline_impl const*)surface->impl;
	unsigned int ud = surface->u_degree;
	unsigned int vd = surface->v_degree;
	unsigned int uc = impl->u_count;
	unsigned int vc = impl->v_count;

	unsigned int u_span, v_span;
	unsigned int max_u_deriv = 0, max_v_deriv = 0;

	/* Determine derivative orders needed */
	if (eval_flags & (QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DUU))
		max_u_deriv = (eval_flags & QAWS_SURFACE_EVAL_DUU) ? 2 : 1;
	if (eval_flags & (QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DVV))
		max_v_deriv = (eval_flags & QAWS_SURFACE_EVAL_DVV) ? 2 : 1;
	if (eval_flags & QAWS_SURFACE_EVAL_DUV)
	{
		if (max_u_deriv < 1) max_u_deriv = 1;
		if (max_v_deriv < 1) max_v_deriv = 1;
	}
	if (max_u_deriv > ud) max_u_deriv = ud;
	if (max_v_deriv > vd) max_v_deriv = vd;

	/* Find knot spans */
	u_span = qaws_internal_find_knot_span(
		impl->u_knots, impl->u_knot_count, ud, uc, u);
	v_span = qaws_internal_find_knot_span(
		impl->v_knots, impl->v_knot_count, vd, vc, v);

	/* Compute basis function derivatives */
	{
		qaws_scalar u_ders[3 * 64]; /* (max_u_deriv+1) * u_order */
		qaws_scalar v_ders[3 * 64]; /* (max_v_deriv+1) * v_order */

		qaws_internal_bspline_basis_derivs(
			u_ders, impl->u_knots,
			impl->u_knot_count, ud, u_span, u, max_u_deriv);
		qaws_internal_bspline_basis_derivs(
			v_ders, impl->v_knots,
			impl->v_knot_count, vd, v_span, v, max_v_deriv);
		return bspline_surface_sum(impl, ud, vd, u_span, v_span, u_ders, 1, v_ders, 1, max_u_deriv, max_v_deriv, eval_flags, out_result);
	}
}

/* the batch of qaws_surface_evaluate_batch on a B-spline surface of degrees 1 to 5: the u and v basis functions of a SIMD
   register's worth of points at once, each result as qaws_surface_evaluate makes it, bit for bit */
qaws_status qaws_internal_bspline_surface_eval_batch(
	qaws_surface_eval_result* out_results,
	qaws_surface const* surface,
	qaws_scalar const* u_params,
	qaws_scalar const* v_params,
	unsigned int count,
	unsigned int eval_flags)
{
	qaws_surface_bspline_impl const* impl = (qaws_surface_bspline_impl const*)surface->impl;
	unsigned int const ud = surface->u_degree, vd = surface->v_degree, lanes = qaws_internal_bspline_basis_lanes(ud);
	unsigned int max_u_deriv = 0, max_v_deriv = 0, i0, l, uk = 0, vk = 0;
	int have = 0;
	QAWS_SIMD_ALIGN qaws_scalar u_ders[3 * 6 * QAWS_INTERNAL_BASIS_LANES_MAX], v_ders[3 * 6 * QAWS_INTERNAL_BASIS_LANES_MAX];
	QAWS_SIMD_ALIGN qaws_scalar u[QAWS_INTERNAL_BASIS_LANES_MAX], v[QAWS_INTERNAL_BASIS_LANES_MAX];
	unsigned int u_span[QAWS_INTERNAL_BASIS_LANES_MAX], v_span[QAWS_INTERNAL_BASIS_LANES_MAX];
	if (!lanes || qaws_internal_bspline_basis_lanes(vd) != lanes || surface->kind != QAWS_SURFACE_KIND_BSPLINE
		|| !surface->vtable || surface->vtable->eval_3d != bspline_surface_eval)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	/* the flags and orders as qaws_surface_evaluate and bspline_surface_eval set them */
	if (eval_flags & QAWS_SURFACE_EVAL_NORMAL)
		eval_flags |= QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV;
	if (eval_flags & (QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DUU))
		max_u_deriv = (eval_flags & QAWS_SURFACE_EVAL_DUU) ? 2 : 1;
	if (eval_flags & (QAWS_SURFACE_EVAL_DV | QAWS_SURFACE_EVAL_DVV))
		max_v_deriv = (eval_flags & QAWS_SURFACE_EVAL_DVV) ? 2 : 1;
	if (eval_flags & QAWS_SURFACE_EVAL_DUV)
	{
		if (max_u_deriv < 1) max_u_deriv = 1;
		if (max_v_deriv < 1) max_v_deriv = 1;
	}
	if (max_u_deriv > ud) max_u_deriv = ud;
	if (max_v_deriv > vd) max_v_deriv = vd;
	for (i0 = 0; i0 < count; i0 += lanes)
	{
		unsigned int const n = count - i0 < lanes ? count - i0 : lanes;
		for (l = 0; l < lanes; l++)
		{
			unsigned int const i = i0 + (l < n ? l : n - 1);
			qaws_scalar a = u_params[i], b = v_params[i];
			if (a < surface->u_range.min_value) a = surface->u_range.min_value;
			if (a > surface->u_range.max_value) a = surface->u_range.max_value;
			if (b < surface->v_range.min_value) b = surface->v_range.min_value;
			if (b > surface->v_range.max_value) b = surface->v_range.max_value;
			u[l] = a, v[l] = b;
			/* a knot span reused strictly inside it and the domain's ends (where the search finds that one) */
			if (!(have && a > impl->u_knots[ud] && a < impl->u_knots[impl->u_count] && impl->u_knots[uk] <= a && a < impl->u_knots[uk + 1]))
				uk = qaws_internal_find_knot_span(impl->u_knots, impl->u_knot_count, ud, impl->u_count, a);
			if (!(have && b > impl->v_knots[vd] && b < impl->v_knots[impl->v_count] && impl->v_knots[vk] <= b && b < impl->v_knots[vk + 1]))
				vk = qaws_internal_find_knot_span(impl->v_knots, impl->v_knot_count, vd, impl->v_count, b);
			u_span[l] = uk, v_span[l] = vk;
			have = 1;
		}
		qaws_internal_bspline_basis_derivs_lanes(u_ders, impl->u_knots, u_span, u, ud, max_u_deriv);
		qaws_internal_bspline_basis_derivs_lanes(v_ders, impl->v_knots, v_span, v, vd, max_v_deriv);
		for (l = 0; l < n; l++)
		{
			qaws_surface_eval_result* r = out_results + i0 + l;
			memset(r, 0, sizeof(*r));
			bspline_surface_sum(impl, ud, vd, u_span[l], v_span[l], u_ders + l, QAWS_INTERNAL_BASIS_LANES_MAX,
				v_ders + l, QAWS_INTERNAL_BASIS_LANES_MAX, max_u_deriv, max_v_deriv, eval_flags, r);
		}
	}
	return QAWS_STATUS_OK;
}

static void bspline_surface_destroy(void* impl, qaws_allocator const* allocator)
{
	qaws_surface_bspline_impl* bi = (qaws_surface_bspline_impl*)impl;
	if (bi)
	{
		qaws_internal_dealloc(bi->control_points, allocator);
		qaws_internal_dealloc(bi->u_knots, allocator);
		qaws_internal_dealloc(bi->v_knots, allocator);
		qaws_internal_dealloc(bi, allocator);
	}
}

static int bspline_surface_is_rational(qaws_surface const* s)
{
	(void)s;
	return 0;
}

/* -------------------------------------------------------------------------- */
/*  Differential rules: linear in the control net                             */
/* -------------------------------------------------------------------------- */

#define BSPLINE_SURFACE_DIFF_CAPS (QAWS_CAP_TANGENT | QAWS_CAP_ADJOINT | QAWS_CAP_TANGENT2 | \
	QAWS_CAP_LOCAL_SUPPORT | QAWS_CAP_LINEAR)

static unsigned int bspline_surface_describe_fields(qaws_surface const* surface,
	qaws_field_desc* out, unsigned int capacity)
{
	qaws_surface_bspline_impl const* impl = (qaws_surface_bspline_impl const*)surface->impl;
	if (capacity >= 1)
		out[0] = qaws_internal_field_desc(QAWS_FIELD_CONTROL_POINTS, QAWS_VALUE_VEC3,
			impl->u_count * impl->v_count, QAWS_DOMAIN_POSITION, QAWS_CONSTRAINT_NONE,
			QAWS_DIFF_SMOOTH, BSPLINE_SURFACE_DIFF_CAPS);
	if (capacity >= 2)
		out[1] = qaws_internal_field_desc(QAWS_FIELD_U_KNOTS, QAWS_VALUE_SCALAR,
			impl->u_knot_count, QAWS_DOMAIN_PARAMETRIC, QAWS_CONSTRAINT_MONOTONIC,
			QAWS_DIFF_PIECEWISE_SMOOTH, QAWS_CAP_TANGENT | QAWS_CAP_ADJOINT | QAWS_CAP_TANGENT2);
	if (capacity >= 3)
		out[2] = qaws_internal_field_desc(QAWS_FIELD_V_KNOTS, QAWS_VALUE_SCALAR,
			impl->v_knot_count, QAWS_DOMAIN_PARAMETRIC, QAWS_CONSTRAINT_MONOTONIC,
			QAWS_DIFF_PIECEWISE_SMOOTH, QAWS_CAP_TANGENT | QAWS_CAP_ADJOINT | QAWS_CAP_TANGENT2);
	return 3;
}

static qaws_status bspline_surface_primal_field(qaws_surface const* surface, qaws_diff_field field,
	qaws_scalar const** out_data, unsigned int* out_count, unsigned int* out_components)
{
	qaws_surface_bspline_impl const* impl = (qaws_surface_bspline_impl const*)surface->impl;
	switch (field)
	{
	case QAWS_FIELD_CONTROL_POINTS:
		*out_data = impl->control_points;
		*out_count = impl->u_count * impl->v_count;
		*out_components = 3;
		return QAWS_STATUS_OK;
	case QAWS_FIELD_U_KNOTS:
		*out_data = impl->u_knots;
		*out_count = impl->u_knot_count;
		*out_components = 1;
		return QAWS_STATUS_OK;
	case QAWS_FIELD_V_KNOTS:
		*out_data = impl->v_knots;
		*out_count = impl->v_knot_count;
		*out_components = 1;
		return QAWS_STATUS_OK;
	default:
		return QAWS_STATUS_INVALID_ARGUMENT;
	}
}

static qaws_status bspline_surface_linear_support(qaws_surface const* surface,
	qaws_scalar u, qaws_scalar v, unsigned int order, qaws_surface_support* out)
{
	qaws_surface_bspline_impl const* impl = (qaws_surface_bspline_impl const*)surface->impl;
	qaws_scalar nu[(QAWS_DIFF_MAX_ORDER + 1) * QAWS_DIFF_MAX_SUPPORT];
	qaws_scalar nv[(QAWS_DIFF_MAX_ORDER + 1) * QAWS_DIFF_MAX_SUPPORT];
	unsigned int ud = surface->u_degree, vd = surface->v_degree, r, i;
	unsigned int u_span, v_span;

	if (ud + 1 > QAWS_DIFF_MAX_SUPPORT || vd + 1 > QAWS_DIFF_MAX_SUPPORT || order > QAWS_DIFF_MAX_ORDER)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;

	/* Same span search as bspline_surface_eval. */
	u_span = qaws_internal_find_knot_span(impl->u_knots, impl->u_knot_count, ud, impl->u_count, u);
	v_span = qaws_internal_find_knot_span(impl->v_knots, impl->v_knot_count, vd, impl->v_count, v);
	qaws_internal_bspline_basis_derivs_any(nu, impl->u_knots, impl->u_knot_count, ud, u_span, u, order);
	qaws_internal_bspline_basis_derivs_any(nv, impl->v_knots, impl->v_knot_count, vd, v_span, v, order);

	out->kind = QAWS_SUPPORT_LOCAL;
	out->field = QAWS_FIELD_CONTROL_POINTS;
	out->u_first = u_span - ud;
	out->u_count = ud + 1;
	out->v_first = v_span - vd;
	out->v_count = vd + 1;
	out->u_stride = impl->v_count;
	out->v_stride = 1;
	out->on_boundary =
		(u_span > ud && u == impl->u_knots[u_span]) ||
		(v_span > vd && v == impl->v_knots[v_span]);
	out->weight_field = QAWS_FIELD_NONE;
	out->has_weights = 1;
	out->order = order;
	for (r = 0; r <= order; r++)
	{
		for (i = 0; i <= ud; i++)
			out->u_weights[r][i] = nu[r * (ud + 1) + i];
		for (i = 0; i <= vd; i++)
			out->v_weights[r][i] = nv[r * (vd + 1) + i];
	}
	return QAWS_STATUS_OK;
}

static qaws_surface_diff_vtable const bspline_surface_diff_vtable = {
	BSPLINE_SURFACE_DIFF_CAPS,
	QAWS_DIFF_PIECEWISE_SMOOTH,
	bspline_surface_describe_fields,
	bspline_surface_primal_field,
	bspline_surface_linear_support,
	NULL,
	NULL,
	NULL,
	NULL
};

static qaws_status bspline_surface_nurbs_form(qaws_surface const* surface, struct qaws_surface_nurbs_form* io_form)
{
	qaws_surface_bspline_impl const* impl = (qaws_surface_bspline_impl const*)surface->impl;
	return qaws_internal_surface_write_nurbs_form(io_form, surface->u_degree, surface->v_degree,
		impl->u_count, impl->v_count, impl->control_points, NULL, impl->u_knots, impl->v_knots);
}

static qaws_surface_vtable const bspline_surface_vtable = {
	bspline_surface_eval,
	bspline_surface_destroy,
	bspline_surface_is_rational,
	&bspline_surface_diff_vtable,
	bspline_surface_nurbs_form
};

qaws_status qaws_surface_create_bspline_ex(
	qaws_surface** out_surface,
	qaws_surface_bspline_desc const* desc,
	qaws_allocator const* allocator)
{
	qaws_surface* surface;
	qaws_surface_bspline_impl* impl;
	size_t cp_size;
	qaws_range u_range, v_range;
	qaws_scalar* u_knots = NULL;
	qaws_scalar* v_knots = NULL;
	unsigned int u_knot_count, v_knot_count;

	if (!desc || !out_surface) return QAWS_STATUS_INVALID_ARGUMENT;
	if (desc->u_degree < 1 || desc->v_degree < 1 || desc->u_degree > QAWS_INTERNAL_BASIS_MAX_DEGREE || desc->v_degree > QAWS_INTERNAL_BASIS_MAX_DEGREE)
		return QAWS_STATUS_INVALID_DEGREE;
	if (desc->u_point_count < desc->u_degree + 1)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;
	if (desc->v_point_count < desc->v_degree + 1)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;
	/* u * v * 3 indexes the flat control points in unsigned int (also keeps count + degree + 1 from wrapping) */
	if (desc->u_point_count > 0xFFFFFFFFu / 3 / desc->v_point_count)
		return QAWS_STATUS_INVALID_CONTROL_POINT_COUNT;
	if (!desc->control_points) return QAWS_STATUS_INVALID_ARGUMENT;

	/* Generate or copy U knots */
	if (desc->u_knot_count == 0 || !desc->u_knots)
	{
		u_knot_count = desc->u_point_count + desc->u_degree + 1;
		u_knots = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), u_knot_count), allocator);
		if (!u_knots) return QAWS_STATUS_ALLOCATION_FAILURE;
		qaws_internal_surface_uniform_knots(
			u_knots, u_knot_count, desc->u_degree, desc->u_point_count);
	}
	else
	{
		u_knot_count = desc->u_knot_count;
		if (u_knot_count != desc->u_point_count + desc->u_degree + 1)
		{
			return QAWS_STATUS_INVALID_KNOT_VECTOR;
		}
		u_knots = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), u_knot_count), allocator);
		if (!u_knots) return QAWS_STATUS_ALLOCATION_FAILURE;
		memcpy(u_knots, desc->u_knots, sizeof(qaws_scalar) * u_knot_count);
	}

	/* Generate or copy V knots */
	if (desc->v_knot_count == 0 || !desc->v_knots)
	{
		v_knot_count = desc->v_point_count + desc->v_degree + 1;
		v_knots = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), v_knot_count), allocator);
		if (!v_knots) { qaws_internal_dealloc(u_knots, allocator); return QAWS_STATUS_ALLOCATION_FAILURE; }
		qaws_internal_surface_uniform_knots(
			v_knots, v_knot_count, desc->v_degree, desc->v_point_count);
	}
	else
	{
		v_knot_count = desc->v_knot_count;
		if (v_knot_count != desc->v_point_count + desc->v_degree + 1)
		{
			qaws_internal_dealloc(u_knots, allocator);
			return QAWS_STATUS_INVALID_KNOT_VECTOR;
		}
		v_knots = (qaws_scalar*)qaws_internal_alloc(qaws_internal_mul2(sizeof(qaws_scalar), v_knot_count), allocator);
		if (!v_knots) { qaws_internal_dealloc(u_knots, allocator); return QAWS_STATUS_ALLOCATION_FAILURE; }
		memcpy(v_knots, desc->v_knots, sizeof(qaws_scalar) * v_knot_count);
	}

	/* Domain range */
	u_range.min_value = u_knots[desc->u_degree];
	u_range.max_value = u_knots[desc->u_point_count];
	v_range.min_value = v_knots[desc->v_degree];
	v_range.max_value = v_knots[desc->v_point_count];

	surface = qaws_internal_surface_alloc_ex(
		QAWS_SURFACE_KIND_BSPLINE,
		desc->u_degree, desc->v_degree,
		u_range, v_range,
		&bspline_surface_vtable,
		allocator);
	if (!surface)
	{
		qaws_internal_dealloc(u_knots, allocator); qaws_internal_dealloc(v_knots, allocator);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	impl = (qaws_surface_bspline_impl*)qaws_internal_alloc(sizeof(qaws_surface_bspline_impl), allocator);
	if (!impl)
	{
		qaws_internal_dealloc(u_knots, allocator); qaws_internal_dealloc(v_knots, allocator);
		qaws_internal_surface_free(surface);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	cp_size = qaws_internal_mul4((size_t)desc->u_point_count, desc->v_point_count, 3, sizeof(qaws_scalar));
	impl->control_points = (qaws_scalar*)qaws_internal_alloc(cp_size, allocator);
	if (!impl->control_points)
	{
		qaws_internal_dealloc(u_knots, allocator); qaws_internal_dealloc(v_knots, allocator); qaws_internal_dealloc(impl, allocator);
		qaws_internal_surface_free(surface);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}

	/* Copy control points from vec3 array to flat scalar array */
	{
		unsigned int total = desc->u_point_count * desc->v_point_count;
		unsigned int k;
		for (k = 0; k < total; k++)
		{
			impl->control_points[k * 3 + 0] = desc->control_points[k].x;
			impl->control_points[k * 3 + 1] = desc->control_points[k].y;
			impl->control_points[k * 3 + 2] = desc->control_points[k].z;
		}
	}

	impl->u_count = desc->u_point_count;
	impl->v_count = desc->v_point_count;
	impl->u_knots = u_knots;
	impl->u_knot_count = u_knot_count;
	impl->v_knots = v_knots;
	impl->v_knot_count = v_knot_count;

	surface->impl = impl;
	*out_surface = surface;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_create_bspline(
	qaws_surface** out_surface,
	qaws_surface_bspline_desc const* desc)
{
	return qaws_surface_create_bspline_ex(out_surface, desc, NULL);
}
