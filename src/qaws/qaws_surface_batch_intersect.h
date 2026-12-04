/* qaws_surface_batch_intersect.h: intersections and raycasts of surface batches and sets */
#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_BATCH_INTERSECT_H_F32
#define QAWS_SURFACE_BATCH_INTERSECT_H_F32
#define QAWS_SURFACE_BATCH_INTERSECT_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_BATCH_INTERSECT_H_F64
#define QAWS_SURFACE_BATCH_INTERSECT_H_F64
#define QAWS_SURFACE_BATCH_INTERSECT_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_BATCH_INTERSECT_H_BODY
#undef QAWS_SURFACE_BATCH_INTERSECT_H_BODY
#define QAWS_SURFACE_BATCH_INTERSECT_H
#include "qaws_surface_batch.h"
#include "qaws_curve_batch_intersect.h"
#include "qaws_surface_intersect.h"
#include "qaws_progress.h"

/*
 * Progress: the desc's progress (qaws_progress.h, the same fields as
 * qaws_progress) is read. Stages: curves x surfaces "flatten" (done: the
 * curves and surfaces) and "pairs"; surfaces x surfaces "flatten", "pairs" and
 * "chain" (done: the segments); rays "flatten" and "rays". Cancel polled per
 * curve or surface flattened, between the pair or ray chunks and between the
 * chains (QAWS_STATUS_CANCELLED: the counts 0, the output arrays partly
 * written). The set calls take a qaws_progress in their _ex form
 * (their stages but "flatten").
 */



/* Writes min(count, capacity) hits; *out_count is the total. out_stats may be NULL. */
qaws_status qaws_curve_surface_batch_find_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_surface_batch_desc const* desc);

/* Writes min(n, capacity) curves and points (curves whose points do not fit
   are not written); *out_curve_count / *out_point_count are the totals. */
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

qaws_status qaws_curve_set_find_surface_intersections(
	qaws_curve_surface_batch_hit* out_hits,
	unsigned int* out_count,
	qaws_surface_batch_stats* out_stats,
	qaws_curve_set const* curves,
	qaws_surface_set const* surfaces,
	unsigned int hit_capacity);
qaws_status qaws_surface_set_find_intersections_ex(qaws_surface_batch_curve* out_curves, unsigned int* out_curve_count, qaws_ssi_point* out_points,
	unsigned int* out_point_count, qaws_surface_batch_stats* out_stats, qaws_surface_set const* set, qaws_surface_set const* other,
	unsigned int curve_capacity, unsigned int point_capacity, qaws_progress const* progress);
qaws_status qaws_curve_set_find_surface_intersections_ex(qaws_curve_surface_batch_hit* out_hits, unsigned int* out_count,
	qaws_surface_batch_stats* out_stats, qaws_curve_set const* curves, qaws_surface_set const* surfaces, unsigned int hit_capacity,
	qaws_progress const* progress);

/* out_hits receives ray_count results; out_stats may be NULL
   (candidate_count: patches met, newton_count: refined, hit_count: rays that hit). */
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

#endif
