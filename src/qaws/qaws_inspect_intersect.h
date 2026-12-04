/* qaws_inspect_intersect.h: curve and surface intersections, and geodesics on surfaces */
#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_INSPECT_INTERSECT_H_F32
#define QAWS_INSPECT_INTERSECT_H_F32
#define QAWS_INSPECT_INTERSECT_H_BODY
#endif
#else
#ifndef QAWS_INSPECT_INTERSECT_H_F64
#define QAWS_INSPECT_INTERSECT_H_F64
#define QAWS_INSPECT_INTERSECT_H_BODY
#endif
#endif
#ifdef QAWS_INSPECT_INTERSECT_H_BODY
#undef QAWS_INSPECT_INTERSECT_H_BODY
#define QAWS_INSPECT_INTERSECT_H
#include "qaws_inspect.h"
#include "qaws_progress.h"



/* Self-intersection detection */
qaws_status qaws_curve_find_self_intersections_2d(
	qaws_intersection_2d* out_intersections,
	unsigned int* out_count,
	qaws_curve const* curve,
	unsigned int intersection_capacity);

qaws_status qaws_curve_find_self_intersections_3d(
	qaws_intersection_3d* out_intersections,
	unsigned int* out_count,
	qaws_curve const* curve,
	unsigned int intersection_capacity);

/* Curve-curve intersection */
qaws_status qaws_curve_find_intersections_2d(
	qaws_intersection_2d* out_intersections,
	unsigned int* out_count,
	qaws_curve const* curve_a,
	qaws_curve const* curve_b,
	unsigned int intersection_capacity);

qaws_status qaws_curve_find_intersections_3d(
	qaws_intersection_3d* out_intersections,
	unsigned int* out_count,
	qaws_curve const* curve_a,
	qaws_curve const* curve_b,
	unsigned int intersection_capacity);

/* Find parameter values where a 3D curve crosses a plane.
   Uses bisection root-finding on the signed distance function dot(C(t) - plane.point, plane.normal). */
qaws_status qaws_curve_find_plane_intersections(
	qaws_scalar* out_parameters,
	qaws_vec3* out_positions,
	unsigned int* out_count,
	qaws_curve const* curve,
	qaws_plane const* plane,
	unsigned int capacity);

qaws_status qaws_surface_find_curve_intersections(
	qaws_surface_curve_intersection* out_intersections,
	unsigned int* out_count,
	qaws_surface const* surface,
	qaws_curve const* curve,
	unsigned int capacity);

/* Geodesic curve on surface */

/* Compute a geodesic curve (shortest path) between two points on a surface.
   Uses a shooting method with RK4 integration of the geodesic ODE.
   max_iterations controls the shooting refinement (0 = default 20).
   step_count controls the integration resolution (0 = default 200).
   The output is a 3D B-spline curve lying on the surface. */
qaws_status qaws_surface_compute_geodesic(
	qaws_curve** out_curve,
	qaws_surface const* surface,
	unsigned int step_count,
	qaws_scalar start_u,
	qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	unsigned int max_iterations);

/* Geodesic path via edge flipping (Sharp & Crane, SGP 2020).
   Tessellates the surface, finds the shortest discrete geodesic on the mesh
   via Dijkstra + iterative edge-flip shortening, returns a 3D B-spline.
   tessellation_desc: mesh resolution (NULL = defaults).
   max_iterations: flip iteration limit (0 = default 1000).
   progress (qaws_progress.h, NULL: none): the stages "tessellate",
   "path" and "shorten" (done of its passes, cancel polled at each):
   QAWS_STATUS_CANCELLED, no curve. */
qaws_status qaws_surface_compute_geodesic_flip(
	qaws_curve** out_curve,
	qaws_surface const* surface, qaws_tessellation_desc const* tessellation_desc,
	qaws_scalar start_u, qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	unsigned int max_iterations,
	qaws_progress const* progress);

/* Geodesic path via heat method (Crane, Weischedel, Wardetzky 2017).
   Computes geodesic distance from start, traces shortest path to end
   by gradient descent on the distance field. Returns a 3D B-spline.
   progress (qaws_progress.h, NULL: none): the stages "tessellate",
   "heat" (the two solves, polled per iteration) and "trace", cancel polled at each:
   QAWS_STATUS_CANCELLED, no curve. */
qaws_status qaws_surface_compute_geodesic_heat(
	qaws_curve** out_curve,
	qaws_surface const* surface, qaws_tessellation_desc const* tessellation_desc,
	qaws_scalar start_u, qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	qaws_progress const* progress);

/* Geodesic distance field via heat method (Crane, Weischedel, Wardetzky 2017).
   Tessellates the surface, solves heat diffusion + Poisson on the mesh.
   Returns per-vertex distances + (u,v) coordinates of mesh vertices.
   out_distances[i] is the geodesic distance at vertex (out_u[i], out_v[i]).
   capacity is the size of the output buffers. out_count receives the actual count.
   progress (qaws_progress.h, NULL: none): the stages "tessellate" and
   "heat" (the two solves, polled per iteration), cancel polled at each: QAWS_STATUS_CANCELLED,
   the outputs untouched. */
qaws_status qaws_surface_compute_geodesic_distance(
	qaws_scalar* out_u,
	qaws_scalar* out_v, qaws_scalar* out_distances,
	unsigned int* out_count,
	qaws_surface const* surface,
	unsigned int capacity,
	qaws_tessellation_desc const* tessellation_desc,
	qaws_scalar source_u,
	qaws_scalar source_v,
	qaws_progress const* progress);

#endif
