# qaws_surface_batch_intersect.h: batched surface intersections and ray casts

Intersections of many curves with many surfaces, of many surfaces with one
another, and first hits of many rays, through one flattening and one grid.
The descs, hit types, statistics and prepared sets are qaws's
`qaws_surface_batch.h`
([surface_batch.md](../../../qaws/docs/api/surface_batch.md)); the
intersection points are `qaws_ssi_point`
([surface_intersect.md](surface_intersect.md)); the flattening and the grid
are those of [curve_batch_processing.md](curve_batch_intersect.md).

Declared for both precisions (see core.md).

Common rules: the functions write `min(n, capacity)` items and report the
total; `out_stats` may be NULL (it is zeroed first); a buffer may be NULL
when its capacity is 0. Every desc takes an optional `executor` that runs
the grid cells (or the query chunks) on the caller's threads.

## Curves x surfaces

```c
qaws_status qaws_curve_surface_batch_find_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_surface_batch_desc const* desc);

qaws_status qaws_curve_set_find_surface_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	qaws_curve_set const* curves,
	qaws_surface_set const* surfaces,
	unsigned int hit_capacity);
qaws_status qaws_curve_set_find_surface_intersections_ex(qaws_curve_surface_batch_hit* out_hits, unsigned int* out_count,
	qaws_surface_batch_stats* out_stats, qaws_curve_set const* curves, qaws_surface_set const* surfaces, unsigned int hit_capacity,
	qaws_progress const* progress);
```

- Writes `min(count, hit_capacity)` hits; `*out_count` is the total. Hits
  are sorted by (curve, surface, t).
- The `_set_` form queries a prepared 3D curve set (`qaws_curve_set`)
  against a prepared surface set.
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
  desc, set or `out_count`, a NULL buffer with a non-zero capacity, counts
  without arrays, or a NULL curve or surface;
  `QAWS_STATUS_INVALID_DIMENSION` for a curve that is not 3D;
  `QAWS_STATUS_ALLOCATION_FAILURE`.

Only segment / patch pairs are kept from the grid. Each pair: the segment
is intersected with the patch's two triangles (slack scaled by both
inflations); the result seeds Newton on S(u, v) = C(t), polished to
rounding level; coincident hits of one curve / surface pair are kept once.

## Surfaces x surfaces

```c
qaws_status qaws_surface_batch_find_intersections(
	qaws_surface_batch_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* out_points,
	unsigned int* out_point_count,
	qaws_surface_batch_stats* out_stats,
	unsigned int curve_capacity,
	unsigned int point_capacity,
	qaws_surface_batch_desc const* desc);

qaws_status qaws_surface_set_find_intersections(
	qaws_surface_batch_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* out_points,
	unsigned int* out_point_count,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_surface_set const* other,
	unsigned int curve_capacity,
	unsigned int point_capacity);
qaws_status qaws_surface_set_find_intersections_ex(qaws_surface_batch_curve* out_curves, unsigned int* out_curve_count, qaws_ssi_point* out_points,
	unsigned int* out_point_count, qaws_surface_batch_stats* out_stats, qaws_surface_set const* set, qaws_surface_set const* other,
	unsigned int curve_capacity, unsigned int point_capacity, qaws_progress const* progress);
```

- Each `qaws_surface_batch_curve` names its two surfaces and a run
  (`first`, `count`) of `out_points`, open or closed.
- Writes `min(n, capacity)` curves and points; a curve whose points do not
  fit is not written. `*out_curve_count` and `*out_point_count` are the
  totals.
- `qaws_surface_set_find_intersections`: `other == NULL` intersects the
  set with itself, using its families; otherwise every surface of `set`
  with every surface of `other` (`surface_a` indexes `set`, `surface_b`
  indexes `other`). At equal flatness the results equal the one-shot call
  curve for curve and point for point (test 81).
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for NULL
  counts, a NULL buffer with a non-zero capacity, a NULL desc or set, or a
  NULL surface; `QAWS_STATUS_ALLOCATION_FAILURE`.

Patch pairs of different surfaces (and different families, when given):

1. Their triangles are intersected. A vertex lying exactly on the other
   triangle's plane counts as a crossing.
2. Each small segment's ends are moved onto both true surfaces by a
   minimum-norm Newton on S_a(u1, v1) = S_b(u2, v2):
   dx = J^T (J J^T)^-1 F.
3. End points that coincide are joined. Each dangling end is bridged to its
   nearest dangling partner within four flatness bounds, one to one.
4. Ends still dangling away from the surface boundaries mark gaps where the
   triangles missed at a shallow crossing angle. From each one the call
   marches along n_a x n_b in steps of two flatness bounds, correcting
   onto both surfaces, until another dangling end is in reach.
5. The segments are walked into open or closed polylines.

Tangential contacts and branches closer than the flatness bound are not
resolved.

## Ray casting

```c
qaws_status qaws_surface_batch_raycast(
	qaws_surface_ray_hit* out_hits,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_ray_desc const* desc);

qaws_status qaws_surface_set_raycast(
	qaws_surface_ray_hit* out_hits,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* origins,
	qaws_scalar const* directions,
	unsigned int ray_count,
	qaws_scalar max_t);
qaws_status qaws_surface_set_raycast_ex(qaws_surface_ray_hit* out_hits, qaws_surface_batch_stats* out_stats, qaws_surface_set const* set,
	qaws_scalar const* origins, qaws_scalar const* directions, unsigned int ray_count, qaws_scalar max_t, qaws_progress const* progress);
```

- `out_hits` receives `ray_count` results: the first hit of every ray
  o + t d with 0 <= t <= max_t (`max_t` 0: no limit), or
  `QAWS_CURVE_BATCH_NONE` as the surface for no hit. Origins and
  directions are 3 scalars per ray; t is in units of each direction.
- Stats: `candidate_count` the patches met, `newton_count` those refined,
  `hit_count` the rays that hit.
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
  desc or set, a NULL surface, or rays without origins, directions or
  `out_hits`; `QAWS_STATUS_ALLOCATION_FAILURE`.

Each ray walks the grid over the flattened patches cell by cell
(Amanatides-Woo). A patch met is tested against its two triangles, with
slack from its inflation, and the result seeds Newton on
S(u, v) = o + t d. The walk stops once the best hit lies before the
current cell's exit. Tangential grazes are not reported.

## Progress

The descs' `progress` (qaws's `qaws_progress`, the same fields as `qaws_progress`, [progress.md](progress.md)) is
read. Stages: curves x surfaces `"flatten"` (done: the curves and surfaces) and `"pairs"`; surfaces x surfaces
`"flatten"`, `"pairs"` and `"chain"` (done: the segments); rays `"flatten"` and `"rays"`. Cancel is polled per curve
or surface flattened, between the chunks of pairs or rays and between the chains: `QAWS_STATUS_CANCELLED`, the
counts 0 and the output arrays partly written. The set calls take a `qaws_progress` in their `_ex` form (their
stages but `"flatten"`).

## Numbers

f64 timings from test 81 and `qaws_batch_showcase` (Release build):

| Scene | Batch | All pairs |
|---|---|---|
| 300 lines x 3 paraboloids | 383 hits (closed form), 0.007 s | 385 (2 duplicates), 0.44 s |
| 3 paraboloids x 6 planes | 19 curves, every circle closed / every arc, 0.009 s | marching: 6 curves, 0.18 s |
| B-spline terrain x 16 planes (contours) | 31 curves, 0.014 s | marching: 5 curves, 0.17 s |
| 150 arcs x terrain | 129 impacts, 0.003 s | 129, 0.073 s |

Test 81 casts 1000 rays against three paraboloids and a plane. Every first
hit matches the closed form, with t error under 4e-13, in 0.007 s.
