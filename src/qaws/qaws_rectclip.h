#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_RECTCLIP_H_F32
#define QAWS_RECTCLIP_H_F32
#define QAWS_RECTCLIP_H_BODY
#endif
#else
#ifndef QAWS_RECTCLIP_H_F64
#define QAWS_RECTCLIP_H_F64
#define QAWS_RECTCLIP_H_BODY
#endif
#endif
#ifdef QAWS_RECTCLIP_H_BODY
#undef QAWS_RECTCLIP_H_BODY
#define QAWS_RECTCLIP_H

#include <stdint.h>
#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_path.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"
#include "qaws_clip_int.h"
#include "qaws_progress.h"

/*
 * Rectangle clipping and Minkowski sums (Clipper2's RectClip,
 * RectClipLines, MinkowskiSum, MinkowskiDiff).
 *
 * Rectangles: rect = { left, bottom, right, top }. Closed paths are clipped
 * to the rectangle each on its own (as Clipper2's RectClip: a path's
 * self-overlaps are not merged with other paths', and the even-odd rule is
 * not applied across paths); open paths become the pieces inside.
 *
 * Minkowski: the pattern (a closed polygon) swept along the path: for each
 * edge of the path and each edge of the pattern, the quad between the two
 * translated copies, and the union of all quads (non-zero). Sum translates
 * by +pattern, difference by -pattern. A closed path's sweep is the band
 * round its boundary (Clipper2's convention).
 *
 * progress (qaws_progress.h, may be NULL): the rectangle clips report
 * stage "paths" (done: the paths clipped), the Minkowski sums stages
 * "runs" (the runs of quads unioned) and "merge" (the merges); cancel is
 * polled between them and inside each clip or union
 * (QAWS_STATUS_CANCELLED, no result).
 *
 * Thread-safe.
 */

/* Each closed path clipped to the rectangle; results appended in path
   order into one result. */
qaws_status qaws_rect_clip_2d(qaws_clip_result** out_result, qaws_scalar const rect[4], qaws_path_2d const* paths,
	unsigned int path_count, qaws_progress const* progress);

/* Open paths: the pieces inside the rectangle (open paths of the result). */
qaws_status qaws_rect_clip_lines_2d(qaws_clip_result** out_result, qaws_scalar const rect[4], qaws_path_2d const* paths,
	unsigned int path_count, qaws_progress const* progress);

qaws_status qaws_rect_clip_int(qaws_clip_int_result** out_result, int64_t const rect[4], qaws_path_int const* paths,
	unsigned int path_count, qaws_progress const* progress);
qaws_status qaws_rect_clip_lines_int(qaws_clip_int_result** out_result, int64_t const rect[4], qaws_path_int const* paths,
	unsigned int path_count, qaws_progress const* progress);

/* Minkowski sum / difference of a pattern polygon (pattern_count points) and
   a polyline path (path_count points, closed or open). */
qaws_status qaws_minkowski_sum_2d(qaws_clip_result** out_result, qaws_scalar const* pattern,
	qaws_scalar const* path, unsigned int pattern_count, unsigned int path_count, int closed,
	qaws_progress const* progress);
qaws_status qaws_minkowski_diff_2d(qaws_clip_result** out_result, qaws_scalar const* pattern,
	qaws_scalar const* path, unsigned int pattern_count, unsigned int path_count, int closed,
	qaws_progress const* progress);
qaws_status qaws_minkowski_sum_int(qaws_clip_int_result** out_result, int64_t const* pattern,
	int64_t const* path, unsigned int pattern_count, unsigned int path_count, int closed,
	qaws_progress const* progress);
qaws_status qaws_minkowski_diff_int(qaws_clip_int_result** out_result, int64_t const* pattern,
	int64_t const* path, unsigned int pattern_count, unsigned int path_count, int closed,
	qaws_progress const* progress);

#endif /* QAWS_RECTCLIP_H */
