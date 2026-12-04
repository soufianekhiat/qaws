/* qaws_clip_engine.h: qaws_clip's engine: clip execution, batches and the curve Boolean */
#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_CLIP_ENGINE_H_F32
#define QAWS_CLIP_ENGINE_H_F32
#define QAWS_CLIP_ENGINE_H_BODY
#endif
#else
#ifndef QAWS_CLIP_ENGINE_H_F64
#define QAWS_CLIP_ENGINE_H_F64
#define QAWS_CLIP_ENGINE_H_BODY
#endif
#endif
#ifdef QAWS_CLIP_ENGINE_H_BODY
#undef QAWS_CLIP_ENGINE_H_BODY
#define QAWS_CLIP_ENGINE_H
#include "qaws_clip.h"
#include "qaws_progress.h"



qaws_status qaws_clip_execute(qaws_clip_result** out_result, qaws_clip_desc const* desc);
/* The same with a progress (qaws_progress.h; may be NULL): the stages paths, crossings, graph, faces and output,
   cancel polled at each and through the curve pairs (QAWS_STATUS_CANCELLED, no result). */
qaws_status qaws_clip_execute_ex(qaws_clip_result** out_result, qaws_clip_desc const* desc, qaws_progress const* progress);

/* Many independent clips in one call, in parallel through the executor (each
   job's own executor is not used: the jobs are the parallel part); results
   in order, the same as one call each; on a failure none is kept. */
qaws_status qaws_clip_execute_batch(qaws_clip_result** out_results, qaws_clip_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);

/* One-call helpers (Clipper2's BooleanOp / Union / Intersect / Difference / Xor). */
qaws_status qaws_clip_boolean(qaws_clip_result** out_result, qaws_path_2d const* subjects,
	qaws_path_2d const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule);

#endif
