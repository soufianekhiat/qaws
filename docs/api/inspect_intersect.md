# qaws_inspect_intersect.h: curve intersections and surface geodesics

Pairwise and self intersections of curves, curve / plane and curve /
surface intersections, and geodesics on surfaces (shooting, edge flips,
heat method) with geodesic distance fields. The result types
(`qaws_intersection_2d`, `qaws_intersection_3d`, `qaws_plane`,
`qaws_surface_curve_intersection`) and `qaws_tessellation_desc` are qaws's
([inspect.md](../../../qaws/docs/api/inspect.md)). For many curves at once
use [curve_batch_processing.md](curve_batch_intersect.md).

Declared for both precisions (see core.md).

## Curve intersections

```c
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
```

- Each result has `parameter_a`, `parameter_b` and `position`. For a self
  intersection, `parameter_a` and `parameter_b` are two distinct
  parameters of the same curve mapping to the same position.
- Both curves are sampled densely (256 samples over the parameter range);
  close sample pairs seed Newton, and duplicates are dropped.
- At most `intersection_capacity` results are written; `*out_count` is the
  total found.
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
  argument; `QAWS_STATUS_INVALID_DIMENSION` when a curve is not of the
  function's dimension; `QAWS_STATUS_ALLOCATION_FAILURE`; evaluation
  statuses.

```c
qaws_intersection_2d hits[32];
unsigned int n;
qaws_curve_find_intersections_2d(hits, &n, curve_a, curve_b, 32);
/* hits[i].parameter_a, hits[i].parameter_b, hits[i].position; n may exceed 32 */
```

## Curve / plane

```c
qaws_status qaws_curve_find_plane_intersections(
	qaws_scalar* out_parameters,
	qaws_vec3* out_positions,
	unsigned int* out_count,
	qaws_curve const* curve,
	qaws_plane const* plane,
	unsigned int capacity);
```

Parameters where a 3D curve crosses a plane: bisection root-finding on the
signed distance dot(C(t) - plane.point, plane.normal), bracketed by 128
samples. `out_parameters` and `out_positions` may each be NULL. At most
`capacity` crossings; `*out_count` is the number written. Statuses:
`QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `curve`,
`plane` or `out_count`; `QAWS_STATUS_INVALID_DIMENSION` for a curve that is
not 3D; evaluation statuses.

## Curve / surface

```c
qaws_status qaws_surface_find_curve_intersections(
	qaws_surface_curve_intersection* out_intersections,
	unsigned int* out_count,
	qaws_surface const* surface,
	qaws_curve const* curve,
	unsigned int capacity);
```

Where a 3D curve meets a surface: curve samples (64) seeded from the
nearest surface grid point, refined by Newton, duplicates dropped. At most
`capacity` results; `*out_count` is the number written. Statuses:
`QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `surface`,
`curve` or `out_count`; `QAWS_STATUS_INVALID_DIMENSION` for a curve that is
not 3D; evaluation statuses.

## Geodesics

All geodesic curves are new 3D B-splines lying on the surface, owned by the
caller and freed with `qaws_curve_destroy`; `*out_curve` is NULL on
failure. Start and end are given in the surface's (u, v). The mesh-based
calls tessellate the surface with `tessellation_desc` (NULL: defaults).
Progress is described in [progress.md](progress.md) (NULL: none).

### qaws_surface_compute_geodesic

```c
qaws_status qaws_surface_compute_geodesic(
	qaws_curve** out_curve,
	qaws_surface const* surface,
	unsigned int step_count,
	qaws_scalar start_u,
	qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	unsigned int max_iterations);
```

A shooting method with RK4 integration of the geodesic ODE. `max_iterations`
controls the shooting refinement (0: 20), `step_count` the integration
resolution (0: 200). Statuses: `QAWS_STATUS_OK`;
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL `surface` or `out_curve`;
`QAWS_STATUS_DEGENERATE_CURVE` when start and end coincide (closer than
1e-10 in (u, v)); `QAWS_STATUS_ALLOCATION_FAILURE`.

### qaws_surface_compute_geodesic_flip

```c
qaws_status qaws_surface_compute_geodesic_flip(
	qaws_curve** out_curve,
	qaws_surface const* surface, qaws_tessellation_desc const* tessellation_desc,
	qaws_scalar start_u, qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	unsigned int max_iterations,
	qaws_progress const* progress);
```

Edge flipping (Sharp and Crane, SGP 2020): tessellates the surface, finds a
path by Dijkstra, then shortens it by iterative edge flips
(`max_iterations` 0: 1000). `progress`: the stages tessellate, path and
shorten (done of its passes), cancel polled at each:
`QAWS_STATUS_CANCELLED`, no curve.

### qaws_surface_compute_geodesic_heat

```c
qaws_status qaws_surface_compute_geodesic_heat(
	qaws_curve** out_curve,
	qaws_surface const* surface, qaws_tessellation_desc const* tessellation_desc,
	qaws_scalar start_u, qaws_scalar start_v,
	qaws_scalar end_u,
	qaws_scalar end_v,
	qaws_progress const* progress);
```

Heat method (Crane, Weischedel and Wardetzky 2017): the geodesic distance
from start, then the shortest path to end by gradient descent on it.
`progress`: the stages tessellate, heat (the two solves, polled per
iteration) and trace, cancel polled at each: `QAWS_STATUS_CANCELLED`, no
curve.

### qaws_surface_compute_geodesic_distance

```c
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
```

A geodesic distance field by the heat method: tessellates the surface,
solves heat diffusion and a Poisson equation on the mesh, and returns
per-vertex distances with the (u, v) of each mesh vertex:
`out_distances[i]` is the distance at (`out_u[i]`, `out_v[i]`) from the
mesh vertex nearest the source. `out_u` and `out_v` may be NULL.

- `capacity` is the size of each output buffer; `*out_count` receives the
  vertex count.
- `QAWS_STATUS_BUFFER_TOO_SMALL` when `capacity` is below the vertex
  count; `*out_count` then holds the count needed.
- `progress`: the stages tessellate and heat (the two solves, polled per
  iteration), cancel polled at each: `QAWS_STATUS_CANCELLED`, the outputs
  untouched.
- `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `surface`, `out_distances` or
  `out_count`.
