/*
 * Planes, cylinders, cones, spheres and tori (qaws_surface_primitive.h). All but the plane are one formula,
 *
 *   S(u, v) = O + r(v) e(u) + h(v) Z,   e(u) = cos(u) X + sin(u) Y,
 *
 * with the profile (r, h) a line, (radius + second v, v), or an arc, (ring + tube cos v, tube sin v): a sphere is an arc
 * with no ring. r >= 0 over the range, so the nearest or farthest u never depends on v, and closest points and bounds
 * come down to the profile's plane.
 */

#include "qaws_surface_primitive.h"
#include "qaws_surface_nurbs.h"
#include "qaws_surface.h"
#include "qaws_platform.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_diff.h"
#include "internal/qaws_internal_memory.h"
#include "core/qaws_dual_core.h"
#include <float.h>
#include <math.h>
#include <string.h>

#define SP_PI 3.14159265358979323846

int qaws_internal_surface_is_primitive(qaws_surface const* s)
{
	return s->kind >= QAWS_SURFACE_KIND_PLANE && s->kind <= QAWS_SURFACE_KIND_TORUS;
}

/* the profile an arc: its ring and tube radii */
static int sp_arc(qaws_surface const* s, qaws_scalar* ring, qaws_scalar* tube)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)s->impl;
	int const torus = s->kind == QAWS_SURFACE_KIND_TORUS;
	*ring = torus ? m->radius : QAWS_ZERO;
	*tube = torus ? m->second : m->radius;
	return torus || s->kind == QAWS_SURFACE_KIND_SPHERE;
}

/* -------------------------------------------------------------------------- */
/*  Evaluation                                                                */
/* -------------------------------------------------------------------------- */

static qaws_vec3 sp_mix(qaws_vec3 a, qaws_scalar x, qaws_vec3 b, qaws_scalar y)
{
	return qaws_v3(a.x * x + b.x * y, a.y * x + b.y * y, a.z * x + b.z * y);
}

static qaws_status sp_eval(qaws_surface const* surface, qaws_scalar u, qaws_scalar v, unsigned int flags, qaws_surface_eval_result* out)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	qaws_scalar r, h, r1, h1, r2 = QAWS_ZERO, h2 = QAWS_ZERO, ring, tube, nr, nh;
	qaws_vec3 e, t;
	out->valid_flags |= flags;
	if (surface->kind == QAWS_SURFACE_KIND_PLANE)
	{
		if (flags & QAWS_SURFACE_EVAL_POSITION)
			out->position = qaws_v3_add(m->origin, sp_mix(m->x, u, m->y, v));
		if (flags & QAWS_SURFACE_EVAL_DU) out->du = m->x;
		if (flags & QAWS_SURFACE_EVAL_DV) out->dv = m->y;
		if (flags & QAWS_SURFACE_EVAL_NORMAL) out->normal = m->z;
		return QAWS_STATUS_OK;   /* (the second derivatives 0: the result comes zeroed) */
	}
	if (sp_arc(surface, &ring, &tube))
	{
		nr = QAWS_COS(v), nh = QAWS_SIN(v);
		r = ring + tube * nr, h = tube * nh;
		r1 = -tube * nh, h1 = tube * nr;
		r2 = -tube * nr, h2 = -tube * nh;
	}
	else
	{
		r = m->radius + m->second * v, h = v;
		r1 = m->second, h1 = QAWS_ONE;
		nr = QAWS_ONE / QAWS_SQRT(QAWS_ONE + r1 * r1), nh = -r1 * nr;
	}
	{
		qaws_scalar const c = QAWS_COS(u), s = QAWS_SIN(u);
		e = sp_mix(m->x, c, m->y, s);
		t = sp_mix(m->y, c, m->x, -s);
	}
	if (flags & QAWS_SURFACE_EVAL_POSITION) out->position = qaws_v3_add(m->origin, sp_mix(e, r, m->z, h));
	if (flags & QAWS_SURFACE_EVAL_DU) out->du = qaws_v3_scale(t, r);
	if (flags & QAWS_SURFACE_EVAL_DV) out->dv = sp_mix(e, r1, m->z, h1);
	if (flags & QAWS_SURFACE_EVAL_DUU) out->duu = qaws_v3_scale(e, -r);
	if (flags & QAWS_SURFACE_EVAL_DUV) out->duv = qaws_v3_scale(t, r1);
	if (flags & QAWS_SURFACE_EVAL_DVV) out->dvv = sp_mix(e, r2, m->z, h2);
	if (flags & QAWS_SURFACE_EVAL_NORMAL) out->normal = sp_mix(e, nr, m->z, nh);
	return QAWS_STATUS_OK;
}

static void sp_destroy(void* impl, qaws_allocator const* allocator)
{
	qaws_internal_dealloc(impl, allocator);
}

static int sp_is_rational(qaws_surface const* s)
{
	(void)s;
	return 0;
}

/* a plane's: its bilinear net, on its own parameters. The others' NURBS forms run on other parameters
   (qaws_surface_convert_primitive_to_nurbs), so they have none here */
static qaws_status sp_nurbs_form(qaws_surface const* s, struct qaws_surface_nurbs_form* io_form)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)s->impl;
	qaws_range const u = s->u_range, v = s->v_range;
	qaws_scalar ku[4], kv[4], cp[12];
	unsigned int i;
	if (s->kind != QAWS_SURFACE_KIND_PLANE)
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	for (i = 0; i < 4; i++)
	{
		qaws_vec3 const p = qaws_v3_add(m->origin, sp_mix(m->x, i < 2 ? u.min_value : u.max_value, m->y, i % 2 ? v.max_value : v.min_value));
		cp[3 * i] = p.x, cp[3 * i + 1] = p.y, cp[3 * i + 2] = p.z;
		ku[i] = i < 2 ? u.min_value : u.max_value;
		kv[i] = i < 2 ? v.min_value : v.max_value;
	}
	return qaws_internal_surface_write_nurbs_form(io_form, 1, 1, 2, 2, cp, NULL, ku, kv);
}

/* -------------------------------------------------------------------------- */
/*  Differential rules: the origin, the radius (RADIUS), the tube's radius     */
/*  (RADIUS_B) or the cone's slope (SCALE); the frame is fixed                 */
/* -------------------------------------------------------------------------- */

#define SP_CAPS (QAWS_CAP_TANGENT | QAWS_CAP_ADJOINT | QAWS_CAP_TANGENT2)

static unsigned int sp_fields(qaws_surface const* s, qaws_diff_field* f)
{
	unsigned int n = 0;
	f[n++] = QAWS_FIELD_CENTER;
	if (s->kind != QAWS_SURFACE_KIND_PLANE) f[n++] = QAWS_FIELD_RADIUS;
	if (s->kind == QAWS_SURFACE_KIND_TORUS) f[n++] = QAWS_FIELD_RADIUS_B;
	if (s->kind == QAWS_SURFACE_KIND_CONE) f[n++] = QAWS_FIELD_SCALE;
	return n;
}

static unsigned int sp_describe_fields(qaws_surface const* surface, qaws_field_desc* out, unsigned int capacity)
{
	qaws_diff_field f[3];
	unsigned int const n = sp_fields(surface, f);
	unsigned int i;
	for (i = 0; i < n && i < capacity; i++)
		out[i] = qaws_internal_field_desc(f[i], i ? QAWS_VALUE_SCALAR : QAWS_VALUE_VEC3, 1, i == 0 ? QAWS_DOMAIN_POSITION
				: f[i] == QAWS_FIELD_SCALE ? QAWS_DOMAIN_GENERIC : QAWS_DOMAIN_LENGTH,
			QAWS_CONSTRAINT_NONE, QAWS_DIFF_SMOOTH, SP_CAPS);
	return n;
}

static qaws_status sp_primal_field(qaws_surface const* surface, qaws_diff_field field, qaws_scalar const** out_data, unsigned int* out_count,
	unsigned int* out_components)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	qaws_diff_field f[3];
	unsigned int const n = sp_fields(surface, f);
	unsigned int i;
	for (i = 0; i < n; i++)
		if (f[i] == field)
		{
			*out_data = i == 0 ? &m->origin.x : i == 1 ? &m->radius : &m->second;
			*out_count = 1;
			*out_components = i == 0 ? 3 : 1;
			return QAWS_STATUS_OK;
		}
	return QAWS_STATUS_INVALID_ARGUMENT;
}

static unsigned int sp_children(qaws_surface const* surface, qaws_diff_child* out, unsigned int capacity)
{
	(void)surface; (void)out; (void)capacity;
	return 0;
}

static qaws_dual1 sp_cos(qaws_dual1 x)
{
	qaws_scalar const c = QAWS_COS(x.v), s = QAWS_SIN(x.v);
	return qaws_dual1_make(c, -s * x.t, -c * x.t * x.t - s * x.tt);
}

static qaws_dual1 sp_sin(qaws_dual1 x)
{
	qaws_scalar const c = QAWS_COS(x.v), s = QAWS_SIN(x.v);
	return qaws_dual1_make(s, c * x.t, -s * x.t * x.t + c * x.tt);
}

/* the ten partials from dual inputs; in: u, v, the origin's three, the radius, the second number */
static void sp_jets(qaws_surface const* surface, qaws_dual1 const* in, qaws_dual3* S)
{
	static unsigned char const du[QAWS_SURFACE_JET_COUNT] = { 0, 1, 0, 2, 1, 0, 3, 2, 1, 0 }, dv[QAWS_SURFACE_JET_COUNT] = { 0, 0, 1, 0, 1, 2, 0, 1, 2, 3 };
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	qaws_dual3 const X = qaws_dual3_const(m->x), Y = qaws_dual3_const(m->y), Z = qaws_dual3_const(m->z);
	qaws_dual3 const O = qaws_dual3_make(qaws_v3(in[2].v, in[3].v, in[4].v), qaws_v3(in[2].t, in[3].t, in[4].t), qaws_v3_zero());
	qaws_dual1 const zero = qaws_dual1_const(QAWS_ZERO), one = qaws_dual1_const(QAWS_ONE);
	qaws_dual1 r[4], h[4], c, s;
	qaws_dual3 e[4];
	unsigned int k;
	if (surface->kind == QAWS_SURFACE_KIND_PLANE)
	{
		for (k = 0; k < QAWS_SURFACE_JET_COUNT; k++)
			S[k] = k == 1 ? X : k == 2 ? Y : qaws_dual3_const(qaws_v3_zero());
		S[0] = qaws_dual3_add(O, qaws_dual3_add(qaws_dual3_scale(X, in[0]), qaws_dual3_scale(Y, in[1])));
		return;
	}
	c = sp_cos(in[0]), s = sp_sin(in[0]);
	e[0] = qaws_dual3_add(qaws_dual3_scale(X, c), qaws_dual3_scale(Y, s));
	e[1] = qaws_dual3_sub(qaws_dual3_scale(Y, c), qaws_dual3_scale(X, s));
	e[2] = qaws_dual3_mul_const(e[0], -QAWS_ONE);
	e[3] = qaws_dual3_mul_const(e[1], -QAWS_ONE);
	if (surface->kind == QAWS_SURFACE_KIND_SPHERE || surface->kind == QAWS_SURFACE_KIND_TORUS)
	{
		int const torus = surface->kind == QAWS_SURFACE_KIND_TORUS;
		qaws_dual1 const tube = torus ? in[6] : in[5];
		h[0] = qaws_dual1_mul(tube, sp_sin(in[1]));
		h[1] = qaws_dual1_mul(tube, sp_cos(in[1]));
		h[2] = qaws_dual1_sub(zero, h[0]);
		h[3] = qaws_dual1_sub(zero, h[1]);
		r[0] = torus ? qaws_dual1_add(in[5], h[1]) : h[1];
		r[1] = h[2], r[2] = h[3], r[3] = h[0];
	}
	else
	{
		r[0] = qaws_dual1_add(in[5], qaws_dual1_mul(in[6], in[1]));
		r[1] = in[6], r[2] = r[3] = zero;
		h[0] = in[1], h[1] = one, h[2] = h[3] = zero;
	}
	for (k = 0; k < QAWS_SURFACE_JET_COUNT; k++)
	{
		S[k] = qaws_dual3_scale(e[du[k]], r[dv[k]]);
		if (du[k] == 0)
			S[k] = qaws_dual3_add(S[k], qaws_dual3_scale(Z, h[dv[k]]));
	}
	S[0] = qaws_dual3_add(S[0], O);
}

static void sp_values(qaws_surface const* surface, qaws_scalar u, qaws_scalar v, qaws_scalar* x)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	x[0] = u, x[1] = v, x[2] = m->origin.x, x[3] = m->origin.y, x[4] = m->origin.z, x[5] = m->radius, x[6] = m->second;
}

static qaws_status sp_tangent(qaws_diff_context const* ctx, qaws_surface const* surface, qaws_scalar u, qaws_scalar v, qaws_scalar u_dot,
	qaws_scalar v_dot, unsigned int channels, qaws_diff_views const* views, qaws_surface_jet* primal, qaws_surface_jet* tangent,
	qaws_surface_jet* tangent2)
{
	qaws_scalar x[7], d[7] = { 0, 0, 0, 0, 0, 0, 0 };
	qaws_diff_field f[3];
	unsigned int const n = sp_fields(surface, f);
	qaws_dual1 in[7];
	qaws_dual3 S[QAWS_SURFACE_JET_COUNT];
	unsigned int k;
	(void)ctx;
	sp_values(surface, u, v, x);
	d[0] = u_dot, d[1] = v_dot;
	for (k = 0; k < n && views; k++)
	{
		qaws_field_view const* fv = qaws_diff_views_find(views, f[k]);
		if (fv)
			qaws_internal_view_read(k ? &d[4 + k] : &d[2], fv, 0, k ? 1 : 3);
	}
	for (k = 0; k < 7; k++)
		in[k] = qaws_dual1_make(x[k], d[k], QAWS_ZERO);
	sp_jets(surface, in, S);
	memset(primal, 0, sizeof(*primal));
	memset(tangent, 0, sizeof(*tangent));
	if (tangent2)
		memset(tangent2, 0, sizeof(*tangent2));
	for (k = 0; k < QAWS_SURFACE_JET_COUNT; k++)
	{
		if (!(channels & (1u << k)))
			continue;
		primal->d[k] = S[k].v;
		tangent->d[k] = S[k].t;
		if (tangent2)
			tangent2->d[k] = S[k].tt;
	}
	primal->channels = tangent->channels = channels;
	if (tangent2)
		tangent2->channels = channels;
	return QAWS_STATUS_OK;
}

/* the exact pullback, one forward seed an input */
static qaws_status sp_adjoint(qaws_diff_context const* ctx, qaws_surface const* surface, qaws_scalar u, qaws_scalar v, unsigned int channels,
	qaws_surface_jet const* ybar, qaws_diff_views* views, qaws_scalar* u_adjoint, qaws_scalar* v_adjoint)
{
	qaws_scalar x[7], bar[7];
	qaws_diff_field f[3];
	unsigned int const n = sp_fields(surface, f);
	unsigned int seed, k;
	(void)ctx;
	sp_values(surface, u, v, x);
	for (seed = 0; seed < 7; seed++)
	{
		qaws_dual1 in[7];
		qaws_dual3 S[QAWS_SURFACE_JET_COUNT];
		for (k = 0; k < 7; k++)
			in[k] = qaws_dual1_make(x[k], k == seed ? QAWS_ONE : QAWS_ZERO, QAWS_ZERO);
		sp_jets(surface, in, S);
		bar[seed] = QAWS_ZERO;
		for (k = 0; k < QAWS_SURFACE_JET_COUNT; k++)
			if (channels & (1u << k))
				bar[seed] += qaws_v3_dot(ybar->d[k], S[k].t);
	}
	if (u_adjoint) *u_adjoint += bar[0];
	if (v_adjoint) *v_adjoint += bar[1];
	for (k = 0; k < n && views; k++)
	{
		qaws_field_view* fv = qaws_diff_views_find(views, f[k]);
		if (fv)
			qaws_internal_view_add(fv, 0, k ? 1 : 3, k ? &bar[4 + k] : &bar[2]);
	}
	return QAWS_STATUS_OK;
}

static qaws_surface_diff_vtable const sp_diff_vtable = {
	SP_CAPS,
	QAWS_DIFF_SMOOTH,
	sp_describe_fields,
	sp_primal_field,
	NULL,
	NULL,
	sp_tangent,
	sp_adjoint,
	sp_children
};

static qaws_surface_vtable const sp_vtable = {
	sp_eval,
	sp_destroy,
	sp_is_rational,
	&sp_diff_vtable,
	sp_nurbs_form
};

/* -------------------------------------------------------------------------- */
/*  Creation                                                                  */
/* -------------------------------------------------------------------------- */

static double sp_unit(double* v)
{
	double const m = fmax(fabs(v[0]), fmax(fabs(v[1]), fabs(v[2])));
	double l;
	if (!(m > 0) || !(m <= DBL_MAX))
		return 0;
	v[0] /= m, v[1] /= m, v[2] /= m;
	l = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
	v[0] /= l, v[1] /= l, v[2] /= l;
	return m * l;
}

/* Z the axis, X the hint's part square to it (none: the coordinate axis least along Z), Y = Z x X */
static int sp_frame(qaws_surface_primitive_impl* m, qaws_vec3 axis, qaws_vec3 hint)
{
	double z[3], x[3], y[3], d;
	unsigned int i, pass;
	z[0] = (double)axis.x, z[1] = (double)axis.y, z[2] = (double)axis.z;
	x[0] = (double)hint.x, x[1] = (double)hint.y, x[2] = (double)hint.z;
	if (!(sp_unit(z) > 0))
		return 0;
	if (x[0] == 0 && x[1] == 0 && x[2] == 0)
	{
		i = fabs(z[0]) <= fabs(z[1]) && fabs(z[0]) <= fabs(z[2]) ? 0 : fabs(z[1]) <= fabs(z[2]) ? 1 : 2;
		x[i] = 1;
	}
	else if (!(sp_unit(x) > 0))
		return 0;
	for (pass = 0; pass < 2; pass++)
	{
		d = x[0] * z[0] + x[1] * z[1] + x[2] * z[2];
		for (i = 0; i < 3; i++)
			x[i] -= d * z[i];
		if (!(sp_unit(x) > (pass ? 0 : QAWS_SCALAR_IS_FLOAT ? 1e-6 : 1e-12)))
			return 0;   /* (along the axis) */
	}
	y[0] = z[1] * x[2] - z[2] * x[1], y[1] = z[2] * x[0] - z[0] * x[2], y[2] = z[0] * x[1] - z[1] * x[0];
	m->x = qaws_v3((qaws_scalar)x[0], (qaws_scalar)x[1], (qaws_scalar)x[2]);
	m->y = qaws_v3((qaws_scalar)y[0], (qaws_scalar)y[1], (qaws_scalar)y[2]);
	m->z = qaws_v3((qaws_scalar)z[0], (qaws_scalar)z[1], (qaws_scalar)z[2]);
	return 1;
}

/* a range with 0, 0 taken as [lo, hi]; 0 when it is empty, not finite or longer than most (0: any length) */
static int sp_range(qaws_range* r, double lo, double hi, double most)
{
	if (r->min_value == 0 && r->max_value == 0 && hi > lo)
		r->min_value = (qaws_scalar)lo, r->max_value = (qaws_scalar)hi;
	return isfinite((double)r->min_value) && isfinite((double)r->max_value) && r->max_value > r->min_value
		&& (most == 0 || (double)r->max_value - (double)r->min_value <= most * (1 + 8 * (QAWS_SCALAR_IS_FLOAT ? FLT_EPSILON : DBL_EPSILON)));
}

/* the t in [a, b] with cos(t - x) greatest */
static double sp_near(double x, double a, double b)
{
	double const t = x - 2 * SP_PI * floor((x - a) / (2 * SP_PI));
	return t <= b ? t : t - b <= a + 2 * SP_PI - t ? b : a;
}

qaws_status qaws_internal_surface_create_primitive(qaws_surface** out_surface, qaws_surface_kind kind, qaws_surface_primitive_desc const* desc,
	qaws_allocator const* allocator)
{
	int const plane = kind == QAWS_SURFACE_KIND_PLANE, sphere = kind == QAWS_SURFACE_KIND_SPHERE, torus = kind == QAWS_SURFACE_KIND_TORUS;
	int const cone = kind == QAWS_SURFACE_KIND_CONE;
	double const eps = QAWS_SCALAR_IS_FLOAT ? FLT_EPSILON : DBL_EPSILON, turn = 2 * SP_PI, hp = 0.5 * SP_PI;
	qaws_surface_primitive_impl m, *impl;
	qaws_surface* s;
	qaws_range u, v;
	if (!out_surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_surface = NULL;
	if (!desc || !isfinite((double)desc->origin.x) || !isfinite((double)desc->origin.y) || !isfinite((double)desc->origin.z))
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(&m, 0, sizeof m);
	m.origin = desc->origin;
	if (!sp_frame(&m, desc->axis, desc->x_axis))
		return QAWS_STATUS_INVALID_ARGUMENT;
	u = desc->u_range, v = desc->v_range;
	if (!sp_range(&u, 0, plane ? 0 : turn, plane ? 0 : turn) || !sp_range(&v, sphere ? -hp : 0, sphere ? hp : torus ? turn : 0, sphere || torus ? turn : 0))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!plane)
	{
		m.radius = desc->radius;
		m.second = torus ? desc->tube_radius : cone ? desc->slope : QAWS_ZERO;
		if (!(cone || (torus ? m.radius >= 0 : m.radius > 0)) || !isfinite((double)m.radius) || !isfinite((double)m.second) || (torus && !(m.second > 0))
			|| (cone && m.second == 0))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (sphere && ((double)v.min_value < -hp * (1 + 4 * eps) || (double)v.max_value > hp * (1 + 4 * eps)))
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (cone)
		{
			double const a = (double)m.second * (double)v.min_value, b = (double)m.second * (double)v.max_value;
			if ((double)m.radius + fmin(a, b) < -8 * eps * (fabs((double)m.radius) + fmax(fabs(a), fabs(b))))
				return QAWS_STATUS_INVALID_ARGUMENT;
		}
		if (torus)
		{
			double const c = cos(sp_near(SP_PI, (double)v.min_value, (double)v.max_value));
			if ((double)m.radius + (double)m.second * c < -8 * eps * ((double)m.radius + (double)m.second))
				return QAWS_STATUS_INVALID_ARGUMENT;
		}
	}
	s = qaws_internal_surface_alloc_ex(kind, plane ? 1 : 0, plane ? 1 : 0, u, v, &sp_vtable, allocator);
	if (!s)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	impl = (qaws_surface_primitive_impl*)qaws_internal_alloc(sizeof m, allocator);
	if (!impl)
	{
		qaws_internal_surface_free(s);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	*impl = m;
	s->impl = impl;
	*out_surface = s;
	return QAWS_STATUS_OK;
}

qaws_status qaws_surface_create_plane(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc)
{
	return qaws_internal_surface_create_primitive(out_surface, QAWS_SURFACE_KIND_PLANE, desc, NULL);
}

qaws_status qaws_surface_create_cylinder(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc)
{
	return qaws_internal_surface_create_primitive(out_surface, QAWS_SURFACE_KIND_CYLINDER, desc, NULL);
}

qaws_status qaws_surface_create_cone(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc)
{
	return qaws_internal_surface_create_primitive(out_surface, QAWS_SURFACE_KIND_CONE, desc, NULL);
}

qaws_status qaws_surface_create_sphere(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc)
{
	return qaws_internal_surface_create_primitive(out_surface, QAWS_SURFACE_KIND_SPHERE, desc, NULL);
}

qaws_status qaws_surface_create_torus(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc)
{
	return qaws_internal_surface_create_primitive(out_surface, QAWS_SURFACE_KIND_TORUS, desc, NULL);
}

qaws_status qaws_surface_get_primitive(qaws_surface_primitive_desc* out_desc, qaws_surface const* surface)
{
	qaws_surface_primitive_impl const* m;
	if (!out_desc || !surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!qaws_internal_surface_is_primitive(surface))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	m = (qaws_surface_primitive_impl const*)surface->impl;
	memset(out_desc, 0, sizeof *out_desc);
	out_desc->origin = m->origin;
	out_desc->axis = m->z;
	out_desc->x_axis = m->x;
	out_desc->radius = m->radius;
	if (surface->kind == QAWS_SURFACE_KIND_TORUS) out_desc->tube_radius = m->second;
	if (surface->kind == QAWS_SURFACE_KIND_CONE) out_desc->slope = m->second;
	out_desc->u_range = surface->u_range;
	out_desc->v_range = surface->v_range;
	return QAWS_STATUS_OK;
}

/* the offset along the normal as the same kind; UNSUPPORTED_OPERATION where it is none (a radius gone, the axis passed) */
qaws_status qaws_internal_surface_offset_primitive(qaws_surface** out_surface, qaws_surface const* surface, qaws_scalar distance,
	qaws_allocator const* allocator)
{
	qaws_surface_primitive_desc d;
	double along = 0;
	qaws_status st = qaws_surface_get_primitive(&d, surface);
	if (st != QAWS_STATUS_OK)
		return st;
	switch (surface->kind)
	{
	case QAWS_SURFACE_KIND_PLANE:
		along = (double)distance;
		break;
	case QAWS_SURFACE_KIND_CONE:
	{
		/* the normal (1, -slope) / q in the profile's plane: the radius grown by its first part, the origin moved by the second */
		double const s = (double)d.slope, q = sqrt(1 + s * s);
		d.radius = (qaws_scalar)((double)d.radius + (double)distance / q);
		along = -(double)distance * s / q;
		break;
	}
	case QAWS_SURFACE_KIND_TORUS:
		d.tube_radius += distance;
		break;
	default:
		d.radius += distance;
		break;
	}
	d.origin.x = (qaws_scalar)((double)d.origin.x + along * (double)d.axis.x);
	d.origin.y = (qaws_scalar)((double)d.origin.y + along * (double)d.axis.y);
	d.origin.z = (qaws_scalar)((double)d.origin.z + along * (double)d.axis.z);
	st = qaws_internal_surface_create_primitive(out_surface, surface->kind, &d, allocator);
	return st == QAWS_STATUS_INVALID_ARGUMENT ? QAWS_STATUS_UNSUPPORTED_OPERATION : st;
}

/* -------------------------------------------------------------------------- */
/*  Closest point, bounds                                                     */
/* -------------------------------------------------------------------------- */

static void sp_local(qaws_surface_primitive_impl const* m, double const* p, double* q)
{
	double const d[3] = { p[0] - (double)m->origin.x, p[1] - (double)m->origin.y, p[2] - (double)m->origin.z };
	q[0] = d[0] * (double)m->x.x + d[1] * (double)m->x.y + d[2] * (double)m->x.z;
	q[1] = d[0] * (double)m->y.x + d[1] * (double)m->y.y + d[2] * (double)m->y.z;
	q[2] = d[0] * (double)m->z.x + d[1] * (double)m->z.y + d[2] * (double)m->z.z;
}

qaws_status qaws_internal_surface_closest_primitive(double* out_distance, double* out_gap, qaws_scalar* out_u, qaws_scalar* out_v,
	qaws_surface const* surface, double const* p)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	double const u0 = (double)surface->u_range.min_value, u1 = (double)surface->u_range.max_value;
	double const v0 = (double)surface->v_range.min_value, v1 = (double)surface->v_range.max_value;
	double q[3], u, v, du, dv, dw, size;
	qaws_scalar ring, tube;
	if (!qaws_internal_surface_is_primitive(surface))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	sp_local(m, p, q);
	size = fabs(p[0]) + fabs(p[1]) + fabs(p[2]) + fabs((double)m->origin.x) + fabs((double)m->origin.y) + fabs((double)m->origin.z);
	if (surface->kind == QAWS_SURFACE_KIND_PLANE)
	{
		u = fmin(fmax(q[0], u0), u1), v = fmin(fmax(q[1], v0), v1);
		du = q[0] - u, dv = q[1] - v, dw = q[2];
		size += fmax(fabs(u0), fabs(u1)) + fmax(fabs(v0), fabs(v1));
	}
	else
	{
		/* |p - S|^2 = (r(v) - a)^2 + (h(v) - q_z)^2 + (rho sin)^2, a = rho cos, both of the turn from p to u: u the nearest
		   whatever v is, then the profile's nearest to (a, q_z) */
		double const rho = hypot(q[0], q[1]), th = atan2(q[1], q[0]);
		double a, r, h;
		u = rho > 0 ? sp_near(th, u0, u1) : u0;
		a = rho * cos(u - th), dw = rho * sin(u - th);
		if (sp_arc(surface, &ring, &tube))
		{
			double const x = a - (double)ring;
			v = x != 0 || q[2] != 0 ? sp_near(atan2(q[2], x), v0, v1) : v0;
			r = (double)ring + (double)tube * cos(v), h = (double)tube * sin(v);
			size += (double)ring + (double)tube;
		}
		else
		{
			double const s = (double)m->second;
			v = fmin(fmax(((a - (double)m->radius) * s + q[2]) / (1 + s * s), v0), v1);
			r = (double)m->radius + s * v, h = v;
			size += fabs(r) + fabs(h);
		}
		du = r - a, dv = h - q[2];
	}
	*out_u = (qaws_scalar)u, *out_v = (qaws_scalar)v;
	*out_distance = sqrt(du * du + dv * dv + dw * dw);
	*out_gap = 16 * (QAWS_SCALAR_IS_FLOAT ? FLT_EPSILON : DBL_EPSILON) * size;
	return QAWS_STATUS_OK;
}

qaws_status qaws_internal_surface_bounds_primitive(qaws_vec3* out_min, qaws_vec3* out_max, qaws_surface const* surface)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)surface->impl;
	double const u0 = (double)surface->u_range.min_value, u1 = (double)surface->u_range.max_value;
	double const v0 = (double)surface->v_range.min_value, v1 = (double)surface->v_range.max_value;
	unsigned int k, side;
	qaws_scalar ring, tube;
	int arc;
	if (!qaws_internal_surface_is_primitive(surface))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	arc = sp_arc(surface, &ring, &tube);
	for (k = 0; k < 3; k++)
		for (side = 0; side < 2; side++)
		{
			/* the greatest of sg S_k: over u of sg e_k, then over the profile */
			double const sg = side ? 1 : -1, o = (double)(&m->origin.x)[k];
			double const x = sg * (double)(&m->x.x)[k], y = sg * (double)(&m->y.x)[k], z = sg * (double)(&m->z.x)[k];
			double best;
			if (surface->kind == QAWS_SURFACE_KIND_PLANE)
				best = fmax(x * u0, x * u1) + fmax(y * v0, y * v1);
			else
			{
				double const u = sp_near(atan2(y, x), u0, u1), e = x * cos(u) + y * sin(u);
				if (arc)
				{
					double const v = sp_near(atan2(z, e), v0, v1);
					best = ((double)ring + (double)tube * cos(v)) * e + (double)tube * sin(v) * z;
				}
				else
					best = fmax(((double)m->radius + (double)m->second * v0) * e + v0 * z, ((double)m->radius + (double)m->second * v1) * e + v1 * z);
			}
			(side ? &out_max->x : &out_min->x)[k] = (qaws_scalar)(o + sg * best);
		}
	return QAWS_STATUS_OK;
}

/* -------------------------------------------------------------------------- */
/*  NURBS                                                                     */
/* -------------------------------------------------------------------------- */

/* the pieces of a range of angles: at most a quarter turn each (one given in floats can round a little past it) */
static unsigned int sp_pieces(qaws_range r)
{
	unsigned int const n = (unsigned int)ceil(((double)r.max_value - (double)r.min_value) / (0.5 * SP_PI) * (1 - 1e-6));
	return n < 1 ? 1 : n;
}

static double sp_joint(qaws_range r, unsigned int i, unsigned int n)
{
	double const a = (double)r.min_value, b = (double)r.max_value;
	return i == n ? b : a + (b - a) * i / n;
}

/* the control points of the unit arc over r: (cos, sin) at the ends, (cos, sin) of the middle over the half piece's cosine
   between, that cosine their weight; knots doubled at the joints. Returns the count, 2 n + 1 */
static unsigned int sp_arc_net(double* cs, double* w, qaws_scalar* knots, qaws_range r)
{
	unsigned int const n = sp_pieces(r);
	unsigned int i, k = 0;
	knots[k++] = r.min_value;
	for (i = 0; i <= n; i++)
	{
		double const a = sp_joint(r, i, n);
		cs[4 * i] = cos(a), cs[4 * i + 1] = sin(a), w[2 * i] = 1;
		knots[k++] = (qaws_scalar)a, knots[k++] = (qaws_scalar)a;
		if (i < n)
		{
			double const b = sp_joint(r, i + 1, n), mid = 0.5 * (a + b), c = cos(0.5 * (b - a));
			cs[4 * i + 2] = cos(mid) / c, cs[4 * i + 3] = sin(mid) / c, w[2 * i + 1] = c;
		}
	}
	knots[k] = r.max_value;
	return 2 * n + 1;
}

qaws_status qaws_surface_convert_primitive_to_nurbs(qaws_surface** out_surface, qaws_surface const* surface)
{
	/* (at most 4 pieces, and one more for a turn's rounding: 11 points, 14 knots) */
	double cu[22], wu[11], cv[22], wv[11];
	qaws_scalar ku[14], kv[14], w[121];
	qaws_vec3 cp[121];
	qaws_surface_nurbs_desc d;
	qaws_surface_primitive_impl const* m;
	qaws_scalar ring, tube;
	unsigned int nu, nv, i, j;
	int arc;
	if (!out_surface || !surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_surface = NULL;
	if (!qaws_internal_surface_is_primitive(surface))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	m = (qaws_surface_primitive_impl const*)surface->impl;
	arc = sp_arc(surface, &ring, &tube);
	memset(&d, 0, sizeof d);
	d.u_degree = surface->kind == QAWS_SURFACE_KIND_PLANE ? 1 : 2;
	d.v_degree = arc ? 2 : 1;
	if (d.u_degree == 2)
		nu = sp_arc_net(cu, wu, ku, surface->u_range);
	else
	{
		nu = 2;
		wu[0] = wu[1] = 1;
		ku[0] = ku[1] = surface->u_range.min_value, ku[2] = ku[3] = surface->u_range.max_value;
	}
	if (arc)
		nv = sp_arc_net(cv, wv, kv, surface->v_range);
	else
	{
		nv = 2;
		wv[0] = wv[1] = 1;
		kv[0] = kv[1] = surface->v_range.min_value, kv[2] = kv[3] = surface->v_range.max_value;
	}
	for (i = 0; i < nu; i++)
		for (j = 0; j < nv; j++)
		{
			/* the point in the frame */
			double x, y, z;
			unsigned int k;
			if (d.u_degree == 1)
				x = (double)ku[2 * i], y = (double)kv[2 * j], z = 0;
			else
			{
				double const v = (double)kv[2 * j < 4 ? 2 * j : 0];
				double const r = arc ? (double)ring + (double)tube * cv[2 * j] : (double)m->radius + (double)m->second * v;
				x = r * cu[2 * i], y = r * cu[2 * i + 1], z = arc ? (double)tube * cv[2 * j + 1] : v;
			}
			for (k = 0; k < 3; k++)
				(&cp[i * nv + j].x)[k] = (qaws_scalar)((double)(&m->origin.x)[k] + x * (double)(&m->x.x)[k] + y * (double)(&m->y.x)[k]
					+ z * (double)(&m->z.x)[k]);
			w[i * nv + j] = (qaws_scalar)(wu[i] * wv[j]);
		}
	d.control_points = cp;
	d.u_point_count = nu, d.v_point_count = nv;
	d.weights = w;
	d.u_knots = ku, d.u_knot_count = nu + d.u_degree + 1;
	d.v_knots = kv, d.v_knot_count = nv + d.v_degree + 1;
	return qaws_surface_create_nurbs(out_surface, &d);
}

/* within a piece [a, b] of half angle h round its middle c, the arc's parameter x and its angle t: tan((t - c) / 2) =
   tan(h / 2) (x - c) / h */
static qaws_scalar sp_reparametrize(qaws_scalar x, qaws_range r, int from_nurbs)
{
	unsigned int const n = sp_pieces(r);
	double const t = fmin(fmax((double)x, (double)r.min_value), (double)r.max_value);
	unsigned int i = 0;
	double a, b, c, h, y;
	while (i + 1 < n && t >= sp_joint(r, i + 1, n))
		i++;
	a = sp_joint(r, i, n), b = sp_joint(r, i + 1, n);
	if (t == a || t == b)
		return (qaws_scalar)t;
	c = 0.5 * (a + b), h = 0.5 * (b - a);
	y = from_nurbs ? 2 * atan(tan(0.5 * h) * (t - c) / h) : h * tan(0.5 * (t - c)) / tan(0.5 * h);
	return (qaws_scalar)fmin(fmax(c + y, a), b);
}

qaws_status qaws_surface_convert_primitive_parameters(qaws_vec2* out_uv, qaws_surface const* surface, qaws_vec2 uv, int from_nurbs)
{
	qaws_scalar ring, tube;
	if (!out_uv || !surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!qaws_internal_surface_is_primitive(surface))
		return QAWS_STATUS_UNSUPPORTED_OPERATION;
	if (surface->kind != QAWS_SURFACE_KIND_PLANE)
		uv.x = sp_reparametrize(uv.x, surface->u_range, from_nurbs);
	if (sp_arc(surface, &ring, &tube))
		uv.y = sp_reparametrize(uv.y, surface->v_range, from_nurbs);
	*out_uv = uv;
	return QAWS_STATUS_OK;
}
