/* qaws_internal_clip64.h: the int64 clipper's result helpers, shared by the clip and offset engines */
#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_INTERNAL_CLIP64_H_F32
#define QAWS_INTERNAL_CLIP64_H_F32
#define QAWS_INTERNAL_CLIP64_H_BODY
#endif
#else
#ifndef QAWS_INTERNAL_CLIP64_H_F64
#define QAWS_INTERNAL_CLIP64_H_F64
#define QAWS_INTERNAL_CLIP64_H_BODY
#endif
#endif
#ifdef QAWS_INTERNAL_CLIP64_H_BODY
#undef QAWS_INTERNAL_CLIP64_H_BODY
#define QAWS_INTERNAL_CLIP64_H
#include "internal/qaws_internal_clip.h"
#include "qaws_clip_engine.h"
#include "qaws_clip_int.h"


qaws_status qaws_internal_clip_int_result_append(qaws_clip_int_result* dst, qaws_clip_int_result* src);
qaws_status qaws_internal_clip_int_result_empty(qaws_clip_int_result** out);

#endif
