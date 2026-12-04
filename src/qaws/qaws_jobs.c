/*
 * Many independent clip and offset jobs in one call, in parallel through an
 * executor: each job is solved on its own, results in order, the same as
 * one call each.
 */

#include "qaws_platform.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"
#include "qaws_clip_int.h"
#include "qaws_offset.h"
#include "internal/qaws_internal_parallel.h"
#include "qaws_curve_batch_intersect.h"
#include <stdlib.h>
#include <string.h>

typedef enum jb_kind { JB_CLIP, JB_CLIP64, JB_OFFSET, JB_OFFSET64 } jb_kind;

typedef struct jb_ctx
{
	jb_kind kind;
	void const* descs;
	void** out;
} jb_ctx;

static qaws_status jb_job(void* ctx, unsigned int chunk, unsigned int begin, unsigned int end)
{
	jb_ctx const* j = (jb_ctx const*)ctx;
	unsigned int i;
	(void)chunk;
	for (i = begin; i < end; i++)
	{
		qaws_status s;
		switch (j->kind)
		{
		case JB_CLIP:
		{
			/* the job runs serially: the batch is the parallel part */
			qaws_clip_desc d = ((qaws_clip_desc const*)j->descs)[i];
			d.executor = NULL;
			s = qaws_clip_execute((qaws_clip_result**)&j->out[i], &d);
			break;
		}
		case JB_CLIP64:
		{
			qaws_clip_int_desc d = ((qaws_clip_int_desc const*)j->descs)[i];
			memset(&d.progress, 0, sizeof d.progress);   /* (its callbacks are the calling thread's only) */
			s = qaws_clip_int_execute((qaws_clip_int_result**)&j->out[i], &d);
			break;
		}
		case JB_OFFSET:
		{
			qaws_offset_desc d = ((qaws_offset_desc const*)j->descs)[i];
			d.executor = NULL;
			memset(&d.progress, 0, sizeof d.progress);   /* (its callbacks are the calling thread's only) */
			s = qaws_offset_execute((qaws_clip_result**)&j->out[i], &d);
			break;
		}
		default:
		{
			qaws_offset_int_desc d = ((qaws_offset_int_desc const*)j->descs)[i];
			memset(&d.progress, 0, sizeof d.progress);
			s = qaws_offset_int_execute((qaws_clip_int_result**)&j->out[i], &d);
			break;
		}
		}
		if (s != QAWS_STATUS_OK) return s;
	}
	return QAWS_STATUS_OK;
}

static qaws_status jb_run(jb_kind kind, void const* descs, unsigned int count, qaws_batch_executor const* executor, void** out)
{
	jb_ctx c;
	qaws_status s;
	unsigned int i;
	if ((count && (!descs || !out)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < count; i++) out[i] = NULL;
	c.kind = kind;
	c.descs = descs;
	c.out = out;
	s = qaws_internal_parallel(count, 1, jb_job, &c, executor);
	if (s != QAWS_STATUS_OK)
	{
		/* all or nothing */
		for (i = 0; i < count; i++)
		{
			if (!out[i]) continue;
			if (kind == JB_CLIP || kind == JB_OFFSET) qaws_clip_result_destroy((qaws_clip_result*)out[i]);
			else qaws_clip_int_result_destroy((qaws_clip_int_result*)out[i]);
			out[i] = NULL;
		}
	}
	return s;
}

qaws_status qaws_clip_execute_batch(qaws_clip_result** out_results, qaws_clip_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor)
{
	return jb_run(JB_CLIP, descs, count, executor, (void**)out_results);
}

qaws_status qaws_clip_int_execute_batch(qaws_clip_int_result** out_results, qaws_clip_int_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor)
{
	return jb_run(JB_CLIP64, descs, count, executor, (void**)out_results);
}

qaws_status qaws_offset_execute_batch(qaws_clip_result** out_results, qaws_offset_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor)
{
	return jb_run(JB_OFFSET, descs, count, executor, (void**)out_results);
}

qaws_status qaws_offset_int_execute_batch(qaws_clip_int_result** out_results, qaws_offset_int_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor)
{
	return jb_run(JB_OFFSET64, descs, count, executor, (void**)out_results);
}
