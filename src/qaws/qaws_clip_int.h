#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_CLIP_INT_H_F32
#define QAWS_CLIP_INT_H_F32
#define QAWS_CLIP_INT_H_BODY
#endif
#else
#ifndef QAWS_CLIP_INT_H_F64
#define QAWS_CLIP_INT_H_F64
#define QAWS_CLIP_INT_H_BODY
#endif
#endif
#ifdef QAWS_CLIP_INT_H_BODY
#undef QAWS_CLIP_INT_H_BODY
#define QAWS_CLIP_INT_H

#include <stdint.h>
#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"

/*
 * Exact Boolean operations on int64 polygons (Clipper2's Clipper64).
 *
 * Coordinates are integers with |x|, |y| <= QAWS_CLIP_INT_MAX_COORD (2^61 - 1,
 * Clipper2's range). Every predicate is exact: crossings are rational points
 * (the numerator and denominator of a segment / segment crossing fit in 256
 * and 128 bits), vertices are equal only when they are the same point, and
 * the order of edges round a vertex, the orientation of faces and the
 * containment of parts come from exact integer signs. Collinear overlaps,
 * touching vertices and vertices on edges are resolved exactly; nothing
 * depends on a tolerance.
 *
 * The result's topology is exact. Its vertices are given both rounded to
 * the nearest integer (Clipper2's output, cleaned of the repeated and
 * collinear points rounding makes) and as the double nearest each exact
 * rational point.
 *
 * Same clip types, fill rules, flags (QAWS_CLIP_PRESERVE_COLLINEAR,
 * QAWS_CLIP_REVERSE_SOLUTION), nesting and open subjects as qaws_clip.
 *
 * Thread-safe.
 */

#define QAWS_CLIP_INT_MAX_COORD ((int64_t)0x1FFFFFFFFFFFFFFF)

typedef struct qaws_path_int
{
	int64_t const* points;      /* x, y pairs */
	unsigned int point_count;
} qaws_path_int;

typedef struct qaws_clip_int_desc
{
	qaws_path_int const* subjects;
	unsigned int subject_count;
	qaws_path_int const* open_subjects;
	unsigned int open_subject_count;
	qaws_path_int const* clips;
	unsigned int clip_count;
	qaws_clip_type clip_type;
	qaws_fill_rule fill_rule;
	unsigned int flags;         /* QAWS_CLIP_* */
	qaws_progress progress;   /* (qaws_progress.h) the stages paths, crossings, graph, faces and output, cancel
	                               polled at each (QAWS_STATUS_CANCELLED, no result); qaws_clip_int_execute_batch
	                               ignores it */
} qaws_clip_int_desc;

typedef struct qaws_clip_int_result qaws_clip_int_result;

qaws_status qaws_clip_int_execute(qaws_clip_int_result** out_result, qaws_clip_int_desc const* desc);
/* Many independent clips in one call (see qaws_clip_execute_batch). */
qaws_status qaws_clip_int_execute_batch(qaws_clip_int_result** out_results, qaws_clip_int_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);
void qaws_clip_int_result_destroy(qaws_clip_int_result* result);

/* Closed paths, rounded to integers (x, y pairs). */
unsigned int qaws_clip_int_result_get_path_count(qaws_clip_int_result const* result);
qaws_status qaws_clip_int_result_get_path(int64_t const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);
/* The same path's exact vertices before rounding (as the nearest doubles):
   every point where the exact boundary turns, so it may have more vertices
   than the rounded path. Paths that round to nothing (no area left) are
   dropped from both. */
qaws_status qaws_clip_int_result_get_path_exact(double const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);
unsigned int qaws_clip_int_result_get_parent(qaws_clip_int_result const* result, unsigned int index);
int qaws_clip_int_result_is_hole(qaws_clip_int_result const* result, unsigned int index);
unsigned int qaws_clip_int_result_get_depth(qaws_clip_int_result const* result, unsigned int index);

/* Open paths, rounded. */
unsigned int qaws_clip_int_result_get_open_path_count(qaws_clip_int_result const* result);
qaws_status qaws_clip_int_result_get_open_path(int64_t const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);

/* Twice the signed area of an int64 path, exactly as a double rounded once
   (Clipper2's Area times 2). */
double qaws_path_int_area2(int64_t const* points, unsigned int count);

#endif /* QAWS_CLIP_INT_H */
