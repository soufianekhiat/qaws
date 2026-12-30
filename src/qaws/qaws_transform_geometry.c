/*
 * Curves and surfaces placed by a qaws_transform (qaws_transform_geometry.h). x -> m x + t, m = R diag(scale), in doubles.
 */

#include "qaws_transform_geometry.h"
#include "qaws_arc.h"
#include "qaws_bezier.h"
#include "qaws_bspline.h"
#include "qaws_composite.h"
#include "qaws_diff.h"
#include "qaws_hermite.h"
#include "qaws_nurbs.h"
#include "qaws_operations.h"
#include "qaws_polynomial.h"
#include "qaws_rational_bezier.h"
#include "qaws_surface.h"
#include "qaws_surface_bezier.h"
#include "qaws_surface_bilinear.h"
#include "qaws_surface_bspline.h"
#include "qaws_surface_nurbs.h"
#include "qaws_surface_primitive.h"
#include "internal/qaws_internal_diff.h"
#include "internal/qaws_internal_kinds.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_transform.h"
#include "internal/qaws_internal_types.h"
#include <float.h>
#include <math.h>
#include <string.h>

/* lengths and right angles this near, relative, are the same */
#define TG_SAME (QAWS_SCALAR_IS_FLOAT ? 4e-6 : 1e-14)

static int tg_init(double* m, double* t, double* sign, qaws_transform const* x)
{
	qaws_tf f;
	unsigned int i, k;
	if (!qaws_tf_init(&f, x))
		return 0;
	for (i = 0; i < 3; i++)
		for (k = 0; k < 3; k++)
			m[3 * i + k] = f.r[3 * i + k] * f.s[k];
	for (k = 0; k < 3; k++)
		t[k] = f.t[k];
	*sign = f.det_sign;
	return 1;
}

static void tg_dir(double* o, double const* m, double const* d)
{
	double const x = d[0], y = d[1], z = d[2];
	o[0] = m[0] * x + m[1] * y + m[2] * z, o[1] = m[3] * x + m[4] * y + m[5] * z, o[2] = m[6] * x + m[7] * y + m[8] * z;
}

static void tg_scalars(qaws_scalar* out, double const* m, double const* t, qaws_scalar const* in, unsigned int n)
{
	unsigned int i, k;
	for (i = 0; i < n; i++)
	{
		double d[3] = { (double)in[3 * i], (double)in[3 * i + 1], (double)in[3 * i + 2] };
		tg_dir(d, m, d);
		for (k = 0; k < 3; k++)
			out[3 * i + k] = (qaws_scalar)(d[k] + (t ? t[k] : 0));
	}
}

static qaws_vec3 tg_vec(double const* m, double const* t, qaws_vec3 v)
{
	tg_scalars(&v.x, m, t, &v.x, 1);
	return v;
}

/* -------------------------------------------------------------------------- */
/*  Curves                                                                    */
/* -------------------------------------------------------------------------- */

static qaws_status tg_arcs(qaws_curve** out, qaws_curve const* c, double const* m, double const* t)
{
	qaws_arc_impl const* a = (qaws_arc_impl const*)c->impl;
	qaws_arc_segment* g = (qaws_arc_segment*)qaws_internal_malloc(qaws_internal_mul2(sizeof *g, a->segment_count));
	qaws_arc_desc d;
	unsigned int i, k;
	qaws_status st;
	if (!g)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < a->segment_count; i++)
	{
		qaws_arc_segment const* s = &a->segments[i];
		double u[3] = { (double)s->axis_u[0], (double)s->axis_u[1], (double)s->axis_u[2] }, v[3] = { (double)s->axis_v[0], (double)s->axis_v[1], (double)s->axis_v[2] };
		double const u0 = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), v0 = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]), r = (double)s->radius;
		double lu, lv, dot;
		g[i] = *s;
		tg_scalars(g[i].center, m, t, s->center, 1);
		tg_dir(u, m, u), tg_dir(v, m, v);
		lu = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]), lv = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
		dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
		if (fabs(u0 - 1) <= TG_SAME && fabs(v0 - 1) <= TG_SAME && fabs(lu - lv) <= TG_SAME * lu && fabs(dot) <= TG_SAME * lu * lv)
		{
			g[i].radius = (qaws_scalar)(r * lu);
			for (k = 0; k < 3; k++)
				g[i].axis_u[k] = (qaws_scalar)(u[k] / lu), g[i].axis_v[k] = (qaws_scalar)(v[k] / lv);
		}
		else
		{
			/* (an ellipse's arc has radius 1 and its axes the lengths) */
			g[i].radius = QAWS_ONE;
			for (k = 0; k < 3; k++)
				g[i].axis_u[k] = (qaws_scalar)(r * u[k]), g[i].axis_v[k] = (qaws_scalar)(r * v[k]);
		}
	}
	memset(&d, 0, sizeof d);
	d.dimension = QAWS_DIMENSION_3D, d.segments = g, d.segment_count = a->segment_count;
	st = qaws_curve_create_arc(out, &d);
	qaws_internal_free(g);
	return st;
}

static qaws_status tg_composite(qaws_curve** out, qaws_curve const* c, qaws_transform const* x)
{
	qaws_composite_impl const* a = (qaws_composite_impl const*)c->impl;
	qaws_curve** seg = (qaws_curve**)qaws_internal_zalloc(a->segment_count, sizeof *seg);
	qaws_composite_desc d;
	unsigned int i;
	qaws_status st = seg ? QAWS_STATUS_OK : QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0; i < a->segment_count && st == QAWS_STATUS_OK; i++)
		st = qaws_curve_transform_3d(&seg[i], a->segments[i], x);
	if (st == QAWS_STATUS_OK)
	{
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.segments = seg, d.segment_count = a->segment_count;
		st = qaws_curve_create_composite(out, &d);
	}
	for (i = 0; i < a->segment_count && seg && st != QAWS_STATUS_OK; i++)
		qaws_curve_destroy(seg[i]);
	qaws_internal_free(seg);
	return st;
}

qaws_status qaws_curve_transform_3d(qaws_curve** out_curve, qaws_curve const* curve, qaws_transform const* transform)
{
	double m[9], t[3], sign;
	qaws_scalar const *from = NULL, *more = NULL;   /* its points, and for a Hermite curve its tangents */
	qaws_scalar* p;
	unsigned int n = 0;
	qaws_status st;
	if (!out_curve)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_curve = NULL;
	if (!curve || !transform || !tg_init(m, t, &sign, transform))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (curve->dimension != QAWS_DIMENSION_3D)
		return QAWS_STATUS_INVALID_DIMENSION;
	switch (curve->kind)
	{
	case QAWS_CURVE_KIND_ARC: return tg_arcs(out_curve, curve, m, t);
	case QAWS_CURVE_KIND_COMPOSITE: return tg_composite(out_curve, curve, transform);
	case QAWS_CURVE_KIND_BEZIER: from = ((qaws_bezier_impl const*)curve->impl)->control_points, n = ((qaws_bezier_impl const*)curve->impl)->control_point_count; break;
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
		from = ((qaws_rational_bezier_impl const*)curve->impl)->control_points, n = ((qaws_rational_bezier_impl const*)curve->impl)->control_point_count; break;
	case QAWS_CURVE_KIND_BSPLINE: from = ((qaws_bspline_impl const*)curve->impl)->control_points, n = ((qaws_bspline_impl const*)curve->impl)->control_point_count; break;
	case QAWS_CURVE_KIND_NURBS: from = ((qaws_nurbs_impl const*)curve->impl)->control_points, n = ((qaws_nurbs_impl const*)curve->impl)->control_point_count; break;
	case QAWS_CURVE_KIND_HERMITE:
		from = ((qaws_hermite_impl const*)curve->impl)->points, more = ((qaws_hermite_impl const*)curve->impl)->tangents;
		n = ((qaws_hermite_impl const*)curve->impl)->point_count;
		break;
	case QAWS_CURVE_KIND_POLYNOMIAL:
		from = ((qaws_polynomial_impl const*)curve->impl)->coefficients, n = ((qaws_polynomial_impl const*)curve->impl)->coefficient_count;
		break;
	default:
	{
		qaws_curve* e = NULL;
		st = qaws_curve_extract(&e, curve, curve->parameter_range.min_value, curve->parameter_range.max_value);
		if (st == QAWS_STATUS_OK)
			st = e->kind == curve->kind ? QAWS_STATUS_UNSUPPORTED_OPERATION : qaws_curve_transform_3d(out_curve, e, transform);
		qaws_curve_destroy(e);
		return st;
	}
	}
	p = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul3(sizeof(qaws_scalar), 6, n));
	if (!p)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if (curve->kind == QAWS_CURVE_KIND_POLYNOMIAL)
		/* (the constant term alone is moved) */
		tg_scalars(p, m, t, from, 1), tg_scalars(p + 3, m, NULL, from + 3, n - 1);
	else
		tg_scalars(p, m, t, from, n);
	if (more)
		tg_scalars(p + 3 * (size_t)n, m, NULL, more, n);
	switch (curve->kind)
	{
	case QAWS_CURVE_KIND_BEZIER:
	{
		qaws_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.control_points = p, d.control_point_count = n;
		st = qaws_curve_create_bezier(out_curve, &d);
		break;
	}
	case QAWS_CURVE_KIND_RATIONAL_BEZIER:
	{
		qaws_rational_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.control_points = p, d.control_point_count = n;
		d.weights = ((qaws_rational_bezier_impl const*)curve->impl)->weights, d.weight_count = n;
		st = qaws_curve_create_rational_bezier(out_curve, &d);
		break;
	}
	case QAWS_CURVE_KIND_BSPLINE:
	{
		qaws_bspline_impl const* a = (qaws_bspline_impl const*)curve->impl;
		qaws_bspline_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.control_points = p, d.control_point_count = n;
		d.knots = a->knots, d.knot_count = a->knot_count;
		st = qaws_curve_create_bspline(out_curve, &d);
		break;
	}
	case QAWS_CURVE_KIND_NURBS:
	{
		qaws_nurbs_impl const* a = (qaws_nurbs_impl const*)curve->impl;
		qaws_nurbs_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.control_points = p, d.control_point_count = n;
		d.knots = a->knots, d.knot_count = a->knot_count, d.weights = a->weights, d.weight_count = a->weight_count;
		st = qaws_curve_create_nurbs(out_curve, &d);
		break;
	}
	case QAWS_CURVE_KIND_HERMITE:
	{
		qaws_hermite_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.points = p, d.derivatives = p + 3 * (size_t)n;
		d.point_count = d.derivative_count = n;
		st = qaws_curve_create_hermite(out_curve, &d);
		break;
	}
	default:
	{
		qaws_polynomial_desc d;
		memset(&d, 0, sizeof d);
		d.dimension = QAWS_DIMENSION_3D, d.degree = curve->degree, d.coefficients = p, d.coefficient_count = n;
		d.t_min = curve->parameter_range.min_value, d.t_max = curve->parameter_range.max_value;
		st = qaws_curve_create_polynomial(out_curve, &d);
		break;
	}
	}
	qaws_internal_free(p);
	return st;
}

/* -------------------------------------------------------------------------- */
/*  A surface through a placement                                             */
/* -------------------------------------------------------------------------- */

static qaws_status tg_eval(qaws_surface const* surface, qaws_scalar u, qaws_scalar v, unsigned int flags, qaws_surface_eval_result* out)
{
	qaws_surface_transformed_impl const* a = (qaws_surface_transformed_impl const*)surface->impl;
	qaws_surface_eval_result r;
	qaws_status const st = qaws_surface_evaluate(&r, a->base, u, v, flags);
	if (st != QAWS_STATUS_OK)
		return st;
	out->valid_flags |= r.valid_flags;
	out->position = tg_vec(a->m, a->t, r.position);
	out->du = tg_vec(a->m, NULL, r.du), out->dv = tg_vec(a->m, NULL, r.dv);
	out->duu = tg_vec(a->m, NULL, r.duu), out->duv = tg_vec(a->m, NULL, r.duv), out->dvv = tg_vec(a->m, NULL, r.dvv);
	if (flags & QAWS_SURFACE_EVAL_NORMAL)
	{
		/* m's cofactors carry a normal: right where the derivatives vanish too */
		double const *m = a->m, n[3] = { (double)r.normal.x, (double)r.normal.y, (double)r.normal.z };
		double const c[9] = { m[4] * m[8] - m[5] * m[7], m[5] * m[6] - m[3] * m[8], m[3] * m[7] - m[4] * m[6], m[2] * m[7] - m[1] * m[8],
			m[0] * m[8] - m[2] * m[6], m[1] * m[6] - m[0] * m[7], m[1] * m[5] - m[2] * m[4], m[2] * m[3] - m[0] * m[5], m[0] * m[4] - m[1] * m[3] };
		double q[3], l;
		tg_dir(q, c, n);
		l = sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
		out->normal = qaws_v3((qaws_scalar)(q[0] / l), (qaws_scalar)(q[1] / l), (qaws_scalar)(q[2] / l));
	}
	return QAWS_STATUS_OK;
}

static void tg_destroy(void* impl, qaws_allocator const* allocator)
{
	qaws_internal_dealloc(impl, allocator);
}

static int tg_is_rational(qaws_surface const* s)
{
	return qaws_surface_is_rational(((qaws_surface_transformed_impl const*)s->impl)->base);
}

/* no numbers of its own to differentiate by: the base's, through the placement */
static unsigned int tg_describe_fields(qaws_surface const* surface, qaws_field_desc* out, unsigned int capacity)
{
	(void)surface; (void)out; (void)capacity;
	return 0;
}

static qaws_status tg_primal_field(qaws_surface const* surface, qaws_diff_field field, qaws_scalar const** out_data, unsigned int* out_count,
	unsigned int* out_components)
{
	(void)surface; (void)field; (void)out_data; (void)out_count; (void)out_components;
	return QAWS_STATUS_INVALID_ARGUMENT;
}

static unsigned int tg_children(qaws_surface const* surface, qaws_diff_child* out, unsigned int capacity)
{
	if (capacity >= 1)
		out[0].curve = NULL, out[0].surface = ((qaws_surface_transformed_impl const*)surface->impl)->base;
	return 1;
}

static qaws_status tg_tangent(qaws_diff_context const* ctx, qaws_surface const* surface, qaws_scalar u, qaws_scalar v, qaws_scalar u_dot,
	qaws_scalar v_dot, unsigned int channels, qaws_diff_views const* views, qaws_surface_jet* primal, qaws_surface_jet* tangent,
	qaws_surface_jet* tangent2)
{
	qaws_surface_transformed_impl const* a = (qaws_surface_transformed_impl const*)surface->impl;
	unsigned int k;
	qaws_status const st = tangent2 ? qaws_surface_eval_batch_tangent2(primal, tangent, tangent2, a->base, &u, &v, &u_dot, &v_dot,
			qaws_internal_child_views(views, 0), 1, channels, ctx)
		: qaws_surface_eval_tangent(primal, tangent, a->base, qaws_internal_child_views(views, 0), u, v, u_dot, v_dot, channels, ctx);
	for (k = 0; k < QAWS_SURFACE_JET_COUNT && st == QAWS_STATUS_OK; k++)
	{
		if (!(channels & (1u << k)))
			continue;
		primal->d[k] = tg_vec(a->m, k ? NULL : a->t, primal->d[k]);
		tangent->d[k] = tg_vec(a->m, NULL, tangent->d[k]);
		if (tangent2)
			tangent2->d[k] = tg_vec(a->m, NULL, tangent2->d[k]);
	}
	return st;
}

static qaws_status tg_adjoint(qaws_diff_context const* ctx, qaws_surface const* surface, qaws_scalar u, qaws_scalar v, unsigned int channels,
	qaws_surface_jet const* ybar, qaws_diff_views* views, qaws_scalar* u_adjoint, qaws_scalar* v_adjoint)
{
	qaws_surface_transformed_impl const* a = (qaws_surface_transformed_impl const*)surface->impl;
	double const* m = a->m;
	double const back[9] = { m[0], m[3], m[6], m[1], m[4], m[7], m[2], m[5], m[8] };
	qaws_surface_jet y = *ybar;
	unsigned int k;
	for (k = 0; k < QAWS_SURFACE_JET_COUNT; k++)
		if (channels & (1u << k))
			y.d[k] = tg_vec(back, NULL, y.d[k]);
	return qaws_surface_eval_adjoint((qaws_diff_views*)qaws_internal_child_views(views, 0), u_adjoint, v_adjoint, a->base, &y, u, v, channels, ctx);
}

static qaws_surface_diff_vtable const tg_diff_vtable = {
	QAWS_CAP_TANGENT | QAWS_CAP_ADJOINT | QAWS_CAP_TANGENT2,
	QAWS_DIFF_PIECEWISE_SMOOTH,
	tg_describe_fields,
	tg_primal_field,
	NULL,
	NULL,
	tg_tangent,
	tg_adjoint,
	tg_children
};

static qaws_surface_vtable const tg_vtable = {
	tg_eval,
	tg_destroy,
	tg_is_rational,
	&tg_diff_vtable
};

static qaws_status tg_through(qaws_surface** out, qaws_surface const* s, double const* m, double const* t)
{
	qaws_surface_transformed_impl* a = (qaws_surface_transformed_impl*)qaws_internal_alloc(sizeof *a, NULL);
	unsigned int i, k;
	if (!a)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	a->base = s;
	memcpy(a->m, m, sizeof a->m), memcpy(a->t, t, sizeof a->t);
	if (s->kind == QAWS_SURFACE_KIND_TRANSFORMED)
	{
		/* (one placed again is placed once, by both) */
		qaws_surface_transformed_impl const* b = (qaws_surface_transformed_impl const*)s->impl;
		a->base = b->base;
		for (i = 0; i < 3; i++)
			for (k = 0; k < 3; k++)
				a->m[3 * i + k] = m[3 * i] * b->m[k] + m[3 * i + 1] * b->m[3 + k] + m[3 * i + 2] * b->m[6 + k];
		tg_dir(a->t, m, b->t);
		for (k = 0; k < 3; k++)
			a->t[k] += t[k];
	}
	*out = qaws_internal_surface_alloc_ex(QAWS_SURFACE_KIND_TRANSFORMED, a->base->u_degree, a->base->v_degree, a->base->u_range, a->base->v_range, &tg_vtable, NULL);
	if (!*out)
	{
		qaws_internal_dealloc(a, NULL);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	(*out)->impl = a;
	return QAWS_STATUS_OK;
}

qaws_surface const* qaws_surface_get_transform_base(qaws_surface const* surface)
{
	return surface && surface->kind == QAWS_SURFACE_KIND_TRANSFORMED ? ((qaws_surface_transformed_impl const*)surface->impl)->base : NULL;
}

/* -------------------------------------------------------------------------- */
/*  Surfaces that keep their kind                                             */
/* -------------------------------------------------------------------------- */

static void tg_set_uv(qaws_scalar* uv, double a, double b, double c, double d)
{
	if (uv)
		uv[0] = (qaws_scalar)a, uv[1] = 0, uv[2] = (qaws_scalar)b, uv[3] = 0, uv[4] = (qaws_scalar)c, uv[5] = (qaws_scalar)d;
}

static qaws_range tg_scaled(qaws_range r, double s)
{
	double const a = s * (double)r.min_value, b = s * (double)r.max_value;
	r.min_value = (qaws_scalar)fmin(a, b), r.max_value = (qaws_scalar)fmax(a, b);
	return r;
}

/* UNSUPPORTED_OPERATION where the scales make it another shape */
static qaws_status tg_primitive(qaws_surface** out, qaws_scalar* uv, qaws_surface const* s, double const* m, double const* t, double sign)
{
	qaws_surface_primitive_impl const* a = (qaws_surface_primitive_impl const*)s->impl;
	qaws_surface_primitive_desc d;
	double e[3][3], l[3], dot[3];
	unsigned int i, k;
	qaws_surface_get_primitive(&d, s);
	for (i = 0; i < 3; i++)
	{
		qaws_vec3 const* v = i == 0 ? &a->x : i == 1 ? &a->y : &a->z;
		double const w[3] = { (double)v->x, (double)v->y, (double)v->z };
		tg_dir(e[i], m, w);
		l[i] = sqrt(e[i][0] * e[i][0] + e[i][1] * e[i][1] + e[i][2] * e[i][2]);
	}
	for (i = 0; i < 3; i++)
	{
		k = (i + 1) % 3;
		dot[i] = fabs(e[i][0] * e[k][0] + e[i][1] * e[k][1] + e[i][2] * e[k][2]) / (l[i] * l[k]);
	}
	d.origin = tg_vec(m, t, a->origin);
	if (s->kind == QAWS_SURFACE_KIND_PLANE)
	{
		if (fabs(l[0] - l[1]) <= TG_SAME * l[0])
			l[0] = l[1] = 0.5 * (l[0] + l[1]);
		if (dot[0] > TG_SAME)
		{
			/* its axes sheared: the four corners, over [0, 1]^2 */
			qaws_surface_bilinear_desc b;
			double const u0 = (double)s->u_range.min_value, u1 = (double)s->u_range.max_value, v0 = (double)s->v_range.min_value, v1 = (double)s->v_range.max_value;
			for (i = 0; i < 4; i++)
				for (k = 0; k < 3; k++)
					(&(i == 0 ? &b.p00 : i == 1 ? &b.p10 : i == 2 ? &b.p01 : &b.p11)->x)[k] = (qaws_scalar)((double)(&d.origin.x)[k] + (i % 2 ? u1 : u0) * e[0][k]
						+ (i / 2 ? v1 : v0) * e[1][k]);
			tg_set_uv(uv, 1 / (u1 - u0), -u0 / (u1 - u0), 1 / (v1 - v0), -v0 / (v1 - v0));
			return qaws_surface_create_bilinear(out, &b);
		}
		d.x_axis = qaws_v3((qaws_scalar)(e[0][0] / l[0]), (qaws_scalar)(e[0][1] / l[0]), (qaws_scalar)(e[0][2] / l[0]));
		for (k = 0; k < 3; k++)
			(&d.axis.x)[k] = (qaws_scalar)((e[0][(k + 1) % 3] * e[1][(k + 2) % 3] - e[0][(k + 2) % 3] * e[1][(k + 1) % 3]) / (l[0] * l[1]));
		d.u_range = tg_scaled(d.u_range, l[0]), d.v_range = tg_scaled(d.v_range, l[1]);
		tg_set_uv(uv, l[0], 0, l[1], 0);
		return qaws_surface_create_plane(out, &d);
	}
	if (dot[0] > TG_SAME || dot[1] > TG_SAME || dot[2] > TG_SAME || fabs(l[0] - l[1]) > TG_SAME * l[0]
		|| ((s->kind == QAWS_SURFACE_KIND_SPHERE || s->kind == QAWS_SURFACE_KIND_TORUS) && fabs(l[2] - l[0]) > TG_SAME * l[0]))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	/* a mirrored frame is left-handed: its axis the other way, and with it v */
	for (k = 0; k < 3; k++)
		(&d.axis.x)[k] = (qaws_scalar)(sign * e[2][k] / l[2]), (&d.x_axis.x)[k] = (qaws_scalar)(e[0][k] / l[0]);
	d.radius = (qaws_scalar)((double)d.radius * l[0]), d.tube_radius = (qaws_scalar)((double)d.tube_radius * l[0]);
	d.slope = (qaws_scalar)(sign * (double)d.slope * l[0] / l[2]);
	{
		double const w = s->kind == QAWS_SURFACE_KIND_SPHERE || s->kind == QAWS_SURFACE_KIND_TORUS ? sign : sign * l[2];
		d.v_range = tg_scaled(d.v_range, w);
		tg_set_uv(uv, 1, 0, w, 0);
	}
	return qaws_internal_surface_create_primitive(out, s->kind, &d, NULL);
}

static qaws_status tg_net(qaws_surface** out, qaws_surface const* s, double const* m, double const* t)
{
	qaws_scalar const* from = NULL;
	unsigned int nu = 0, nv = 0;
	qaws_vec3* p;
	qaws_status st;
	if (s->kind == QAWS_SURFACE_KIND_BILINEAR)
	{
		qaws_surface_bilinear_impl const* a = (qaws_surface_bilinear_impl const*)s->impl;
		qaws_surface_bilinear_desc d;
		d.p00 = tg_vec(m, t, a->p00), d.p10 = tg_vec(m, t, a->p10), d.p01 = tg_vec(m, t, a->p01), d.p11 = tg_vec(m, t, a->p11);
		return qaws_surface_create_bilinear(out, &d);
	}
	if (s->kind == QAWS_SURFACE_KIND_BEZIER)
	{
		qaws_surface_bezier_impl const* a = (qaws_surface_bezier_impl const*)s->impl;
		from = a->control_points, nu = a->u_count, nv = a->v_count;
	}
	else if (s->kind == QAWS_SURFACE_KIND_BSPLINE)
	{
		qaws_surface_bspline_impl const* a = (qaws_surface_bspline_impl const*)s->impl;
		from = a->control_points, nu = a->u_count, nv = a->v_count;
	}
	else
	{
		qaws_surface_nurbs_impl const* a = (qaws_surface_nurbs_impl const*)s->impl;
		from = a->control_points, nu = a->u_count, nv = a->v_count;
	}
	p = (qaws_vec3*)qaws_internal_malloc(qaws_internal_mul3(sizeof *p, nu, nv));
	if (!p)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	tg_scalars(&p[0].x, m, t, from, nu * nv);
	if (s->kind == QAWS_SURFACE_KIND_BEZIER)
	{
		qaws_surface_bezier_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = nu - 1, d.v_degree = nv - 1, d.control_points = p, d.u_point_count = nu, d.v_point_count = nv;
		st = qaws_surface_create_bezier(out, &d);
	}
	else if (s->kind == QAWS_SURFACE_KIND_BSPLINE)
	{
		qaws_surface_bspline_impl const* a = (qaws_surface_bspline_impl const*)s->impl;
		qaws_surface_bspline_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = s->u_degree, d.v_degree = s->v_degree, d.control_points = p, d.u_point_count = nu, d.v_point_count = nv;
		d.u_knots = a->u_knots, d.u_knot_count = a->u_knot_count, d.v_knots = a->v_knots, d.v_knot_count = a->v_knot_count;
		st = qaws_surface_create_bspline(out, &d);
	}
	else
	{
		qaws_surface_nurbs_impl const* a = (qaws_surface_nurbs_impl const*)s->impl;
		qaws_surface_nurbs_desc d;
		memset(&d, 0, sizeof d);
		d.u_degree = s->u_degree, d.v_degree = s->v_degree, d.control_points = p, d.u_point_count = nu, d.v_point_count = nv, d.weights = a->weights;
		d.u_knots = a->u_knots, d.u_knot_count = a->u_knot_count, d.v_knots = a->v_knots, d.v_knot_count = a->v_knot_count;
		st = qaws_surface_create_nurbs(out, &d);
	}
	qaws_internal_free(p);
	return st;
}

qaws_status qaws_surface_transform(qaws_surface** out_surface, qaws_scalar* out_uv, qaws_surface const* surface, qaws_transform const* transform)
{
	double m[9], t[3], sign;
	qaws_status st;
	if (!out_surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_surface = NULL;
	if (!surface || !transform || !tg_init(m, t, &sign, transform))
		return QAWS_STATUS_INVALID_ARGUMENT;
	tg_set_uv(out_uv, 1, 0, 1, 0);
	switch (surface->kind)
	{
	case QAWS_SURFACE_KIND_TRIMMED:
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	case QAWS_SURFACE_KIND_BEZIER:
	case QAWS_SURFACE_KIND_BSPLINE:
	case QAWS_SURFACE_KIND_NURBS:
	case QAWS_SURFACE_KIND_BILINEAR:
		return tg_net(out_surface, surface, m, t);
	default:
		break;
	}
	if (qaws_internal_surface_is_primitive(surface))
	{
		st = tg_primitive(out_surface, out_uv, surface, m, t, sign);
		if (st != QAWS_STATUS_UNSUPPORTED_OPERATION)
			return st;
	}
	return tg_through(out_surface, surface, m, t);
}
