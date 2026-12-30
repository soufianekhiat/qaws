#ifndef QAWS_INTERNAL_SURFACE_H
#define QAWS_INTERNAL_SURFACE_H

#include "../qaws_platform.h"
#include "../qaws_surface_types.h"

typedef struct qaws_surface_vtable qaws_surface_vtable;
typedef struct qaws_surface_diff_vtable qaws_surface_diff_vtable;
struct qaws_surface_nurbs_form; /* qaws_inspect.h */

struct qaws_surface
{
	qaws_surface_kind kind;
	unsigned int u_degree;
	unsigned int v_degree;
	qaws_range u_range;
	qaws_range v_range;
	qaws_surface_vtable const* vtable;
	void* impl;
	qaws_allocator const* allocator; /* NULL = use malloc/free */
};

struct qaws_surface_vtable
{
	qaws_status (*eval_3d)(
		qaws_surface const* surface,
		qaws_scalar u,
		qaws_scalar v,
		unsigned int eval_flags,
		qaws_surface_eval_result* out_result);

	void (*destroy_impl)(void* impl, qaws_allocator const* allocator);

	int (*is_rational)(qaws_surface const* surface);

	/* Differential rules, NULL when the family is not differentiable yet. */
	qaws_surface_diff_vtable const* diff;

	/* The surface's exact NURBS form into io_form (qaws_surface_get_nurbs_form's
	   two calls), NULL when the family has none. */
	qaws_status (*nurbs_form)(qaws_surface const* surface, struct qaws_surface_nurbs_form* io_form);
};

/* Bezier surface impl */
typedef struct qaws_surface_bezier_impl
{
	qaws_scalar* control_points;  /* 3 scalars per point, row-major */
	unsigned int u_count;
	unsigned int v_count;
} qaws_surface_bezier_impl;

/* B-spline surface impl */
typedef struct qaws_surface_bspline_impl
{
	qaws_scalar* control_points;
	unsigned int u_count;
	unsigned int v_count;
	qaws_scalar* u_knots;
	unsigned int u_knot_count;
	qaws_scalar* v_knots;
	unsigned int v_knot_count;
} qaws_surface_bspline_impl;

/* NURBS surface impl */
typedef struct qaws_surface_nurbs_impl
{
	qaws_scalar* control_points;
	unsigned int u_count;
	unsigned int v_count;
	qaws_scalar* weights;
	qaws_scalar* u_knots;
	unsigned int u_knot_count;
	qaws_scalar* v_knots;
	unsigned int v_knot_count;
} qaws_surface_nurbs_impl;

/* Surface of revolution impl: S(u, v) = origin + r(t) (cos(theta) X + sin(theta) Y) + h(t) Z, theta = u angle,
   t = prof_range.min + v (prof_range.max - prof_range.min), (r, h) the 2D profile */
typedef struct qaws_surface_revolution_impl
{
	qaws_curve const* profile;
	qaws_range prof_range;
	qaws_vec3 origin;
	qaws_vec3 X_axis;   /* perpendicular to rotation axis */
	qaws_vec3 Y_axis;   /* perpendicular to rotation axis and X_axis */
	qaws_vec3 Z_axis;   /* normalized rotation axis direction */
	qaws_scalar angle;
} qaws_surface_revolution_impl;

/* Bilinear patch impl: S(u, v) = (1 - u)(1 - v) p00 + u (1 - v) p10 + (1 - u) v p01 + u v p11 */
typedef struct qaws_surface_bilinear_impl
{
	qaws_vec3 p00;
	qaws_vec3 p10;
	qaws_vec3 p01;
	qaws_vec3 p11;
} qaws_surface_bilinear_impl;

/* Extrusion impl: S(u, v) = the profile at prof_range.min + u its length + v length dir */
typedef struct qaws_surface_extrusion_impl
{
	qaws_curve const* profile;
	qaws_range prof_range;
	qaws_vec3 dir;          /* normalized direction */
	qaws_scalar length;
	int profile_is_2d;
	qaws_vec3 extent;       /* dir * length: the differentiable extrusion vector */
} qaws_surface_extrusion_impl;

/* Ruled surface impl: S(u, v) = (1 - v) A + v B, each at its range's min + u its length */
typedef struct qaws_surface_ruled_impl
{
	qaws_curve const* curve_a;
	qaws_curve const* curve_b;
	qaws_range range_a;
	qaws_range range_b;
} qaws_surface_ruled_impl;

/* Plane, cylinder, cone, sphere, torus impl (qaws_surface_primitive.c): the frame, the radius and the torus's tube radius or
   the cone's slope */
typedef struct qaws_surface_primitive_impl
{
	qaws_vec3 origin;
	qaws_vec3 x;
	qaws_vec3 y;
	qaws_vec3 z;
	qaws_scalar radius;
	qaws_scalar second;
} qaws_surface_primitive_impl;

/* A surface seen through x -> m x + t (qaws_transform_geometry.c), m by rows */
typedef struct qaws_surface_transformed_impl
{
	qaws_surface const* base;
	double m[9];
	double t[3];
} qaws_surface_transformed_impl;

struct qaws_surface_primitive_desc;
int qaws_internal_surface_is_primitive(qaws_surface const* s);
qaws_status qaws_internal_surface_create_primitive(qaws_surface** out_surface, qaws_surface_kind kind, struct qaws_surface_primitive_desc const* desc,
	qaws_allocator const* allocator);
/* Each UNSUPPORTED_OPERATION for the other kinds: the closest point with its distance and what rounding can make of it; the
   box; the offset along the normal as the same kind (UNSUPPORTED_OPERATION too where it folds). */
qaws_status qaws_internal_surface_closest_primitive(double* out_distance, double* out_gap, qaws_scalar* out_u, qaws_scalar* out_v,
	qaws_surface const* surface, double const* p);
qaws_status qaws_internal_surface_bounds_primitive(qaws_vec3* out_min, qaws_vec3* out_max, qaws_surface const* surface);
qaws_status qaws_internal_surface_offset_primitive(qaws_surface** out_surface, qaws_surface const* surface, qaws_scalar distance,
	qaws_allocator const* allocator);

qaws_surface* qaws_internal_surface_alloc(
	qaws_surface_kind kind,
	unsigned int u_degree,
	unsigned int v_degree,
	qaws_range u_range,
	qaws_range v_range,
	qaws_surface_vtable const* vtable);

qaws_surface* qaws_internal_surface_alloc_ex(
	qaws_surface_kind kind,
	unsigned int u_degree,
	unsigned int v_degree,
	qaws_range u_range,
	qaws_range v_range,
	qaws_surface_vtable const* vtable,
	qaws_allocator const* allocator);

void qaws_internal_surface_free(qaws_surface* surface);

/* Writes a NURBS form into io_form: the degrees and counts always, then each
   of its non-NULL arrays. control_points: 3 scalars a point, row u, column v.
   weights NULL: 1. u_knots / v_knots NULL: uniform clamped on [0, 1]. */
qaws_status qaws_internal_surface_write_nurbs_form(
	struct qaws_surface_nurbs_form* io_form,
	unsigned int u_degree,
	unsigned int v_degree,
	unsigned int u_count,
	unsigned int v_count,
	qaws_scalar const* control_points,
	qaws_scalar const* weights,
	qaws_scalar const* u_knots,
	qaws_scalar const* v_knots);

/* Generate uniform clamped knot vector into out_knots.
   knot_count = num_cp + degree + 1. Returns knot_count. */
unsigned int qaws_internal_surface_uniform_knots(
	qaws_scalar* out_knots,
	unsigned int capacity,
	unsigned int degree,
	unsigned int num_cp);

/* Normalize the cross product du x dv into out.
   Falls back to +Z when the cross product is degenerate. */
QAWS_INLINE void qaws_internal_surface_normal(qaws_vec3* out, qaws_vec3 du, qaws_vec3 dv)
{
	qaws_scalar nx = du.y * dv.z - du.z * dv.y;
	qaws_scalar ny = du.z * dv.x - du.x * dv.z;
	qaws_scalar nz = du.x * dv.y - du.y * dv.x;
	qaws_scalar len = QAWS_SQRT(nx * nx + ny * ny + nz * nz);
	if (len > QAWS_LITERAL(1e-12))
	{
		out->x = nx / len; out->y = ny / len; out->z = nz / len;
	}
	else
	{
		out->x = 0; out->y = 0; out->z = 1;
	}
}

/* Rows of qaws_internal_catmull_rom_weights: derivative orders 0..5. */
#define QAWS_INTERNAL_CR_ROWS 6

/* The Catmull-Rom blend as explicit weights: blend(t) = sum_k out_w[r][k] *
   pts[out_index[k]] for the r-th derivative with respect to t (indices may
   repeat at the ends). Matches qaws_internal_surface_catmull_rom_blend. */
unsigned int qaws_internal_catmull_rom_weights(
	unsigned int* out_index,
	qaws_scalar const* params,
	unsigned int n_pts,
	qaws_scalar t,
	qaws_scalar (*out_w)[4]);

/* Non-uniform Catmull-Rom blend through n_pts points with the given
   parameter values. out_deriv may be NULL. */
void qaws_internal_surface_catmull_rom_blend(
	qaws_vec3* out_pos,
	qaws_vec3* out_deriv,
	qaws_vec3 const* pts,
	qaws_scalar const* params,
	unsigned int n_pts,
	qaws_scalar t);

/* A trimmed surface's base (NULL when the surface is not trimmed) and its trim loops: loop index's curves (2D, in the
   base's (u, v)), their count and whether it is an outer loop (qaws_shatter.c) */
qaws_surface const* qaws_internal_trim_base(qaws_surface const* surface);
unsigned int qaws_internal_trim_loop_count(qaws_surface const* surface);
struct qaws_curve;
struct qaws_curve const* const* qaws_internal_trim_loop(unsigned int* out_count, int* out_outer, qaws_surface const* surface, unsigned int index);
/* qaws_trim_query_contains for one point */
struct qaws_trim_query;
int qaws_internal_trim_query_inside(struct qaws_trim_query const* query, qaws_scalar u, qaws_scalar v);

/* qaws_surface_evaluate_batch on B-spline and NURBS surfaces of degrees 1 to 5: the u and v basis functions of a SIMD
   register's worth of points at once (qaws_internal_bspline_basis_derivs_lanes), each result as qaws_surface_evaluate
   makes it, bit for bit (the first failing status); QAWS_STATUS_UNSUPPORTED_OPERATION for the other surfaces and degrees
   and without SIMD (the caller loops). */
qaws_status qaws_internal_bspline_surface_eval_batch(
	qaws_surface_eval_result* out_results,
	qaws_surface const* surface,
	qaws_scalar const* u_params,
	qaws_scalar const* v_params,
	unsigned int count,
	unsigned int eval_flags);
qaws_status qaws_internal_nurbs_surface_eval_batch(
	qaws_surface_eval_result* out_results,
	qaws_surface const* surface,
	qaws_scalar const* u_params,
	qaws_scalar const* v_params,
	unsigned int count,
	unsigned int eval_flags);

/* A spline space along one direction of a surface's [0, 1]: a degree and its breakpoints inside (0, 1), each with the
   continuity the space keeps there (C^k). Spaces add up: the degree the highest, at each breakpoint the lowest
   continuity, so the sum of functions from each lies in the merged space. */
typedef struct qaws_internal_spline_space
{
	unsigned int degree;
	unsigned int count;
	unsigned int capacity;
	qaws_scalar* at;          /* sorted */
	int* continuity;
} qaws_internal_spline_space;

void qaws_internal_spline_space_init(qaws_internal_spline_space* space, unsigned int degree);
void qaws_internal_spline_space_free(qaws_internal_spline_space* space);
/* A curve's polynomial pieces, its parameter range mapped onto [0, 1]. UNSUPPORTED_OPERATION when it has no NURBS form,
   is rational (weights not all equal) or breaks (a knot of multiplicity past its degree inside the range). */
qaws_status qaws_internal_spline_space_add_curve(qaws_internal_spline_space* space, qaws_curve const* curve);
/* The pieces of qaws_internal_surface_catmull_rom_blend through count points at params: cubic and C1 at the inner
   params, linear for two, constant past the ends (C0 there). UNSUPPORTED_OPERATION for params not increasing. */
qaws_status qaws_internal_spline_space_add_blend(qaws_internal_spline_space* space, qaws_scalar const* params, unsigned int count);
/* degree, spans uniform spans, C^(degree - 1) between them */
qaws_status qaws_internal_spline_space_add_uniform(qaws_internal_spline_space* space, unsigned int degree, unsigned int spans);

/* The surface's NURBS form in the tensor space u_space x v_space (their [0, 1] mapped onto the surface's parameter
   ranges; weights 1, clamped knots): the control grid interpolating the surface at the space's Greville points. Exact to rounding when the surface lies in that space;
   otherwise an interpolant. The fit runs only when io_form->control_points is set (the counting call is cheap). */
qaws_status qaws_internal_surface_fit_space(
	struct qaws_surface_nurbs_form* io_form,
	qaws_surface const* surface,
	qaws_internal_spline_space const* u_space,
	qaws_internal_spline_space const* v_space);

#endif /* QAWS_INTERNAL_SURFACE_H */
