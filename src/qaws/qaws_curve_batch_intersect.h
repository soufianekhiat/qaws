/* qaws_curve_batch_intersect.h: intersections and level crossings of curve batches and sets */
#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_CURVE_BATCH_INTERSECT_H_F32
#define QAWS_CURVE_BATCH_INTERSECT_H_F32
#define QAWS_CURVE_BATCH_INTERSECT_H_BODY
#endif
#else
#ifndef QAWS_CURVE_BATCH_INTERSECT_H_F64
#define QAWS_CURVE_BATCH_INTERSECT_H_F64
#define QAWS_CURVE_BATCH_INTERSECT_H_BODY
#endif
#endif
#ifdef QAWS_CURVE_BATCH_INTERSECT_H_BODY
#undef QAWS_CURVE_BATCH_INTERSECT_H_BODY
#define QAWS_CURVE_BATCH_INTERSECT_H
#include "qaws_curve_batch.h"
#include "qaws_progress.h"

/*
 * Progress: the desc's progress (qaws_progress.h, the same fields as
 * qaws_progress) is read. The batch finds report the stages "flatten" (done:
 * the curves) and "pairs", the level crossings "flatten" and "crossings" (done:
 * the segments); cancel polled per curve flattened and between the pair or
 * segment chunks (QAWS_STATUS_CANCELLED, nothing written). The set finds take
 * a qaws_progress in their _ex form (one stage "pairs").
 */



/* Writes min(count, capacity) hits; *out_count is the total found.
   out_stats may be NULL. */
qaws_status qaws_curve_batch_find_intersections_2d(
	qaws_curve_batch_hit_2d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_batch_desc const* desc);

qaws_status qaws_curve_batch_find_intersections_3d(
	qaws_curve_batch_hit_3d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_batch_desc const* desc);

/* Writes min(count, capacity) crossings; *out_count is the total. */
qaws_status qaws_curve_batch_find_level_crossings(
	qaws_level_crossing* out_crossings,
	unsigned int* out_count,
	unsigned int capacity,
	qaws_level_crossing_desc const* desc);

qaws_status qaws_curve_set_find_intersections_2d(
	qaws_curve_batch_hit_2d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set,
	qaws_curve_set const* other,
	unsigned int hit_capacity);

qaws_status qaws_curve_set_find_intersections_3d(
	qaws_curve_batch_hit_3d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set,
	qaws_curve_set const* other,
	unsigned int hit_capacity);

qaws_status qaws_curve_set_find_intersections_2d_ex(qaws_curve_batch_hit_2d* out_hits, unsigned int* out_count, qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set, qaws_curve_set const* other, unsigned int hit_capacity, qaws_progress const* progress);
qaws_status qaws_curve_set_find_intersections_3d_ex(qaws_curve_batch_hit_3d* out_hits, unsigned int* out_count, qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set, qaws_curve_set const* other, unsigned int hit_capacity, qaws_progress const* progress);

#endif
