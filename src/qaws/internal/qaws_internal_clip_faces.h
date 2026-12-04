#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_INTERNAL_CLIP_FACES_H_F32
#define QAWS_INTERNAL_CLIP_FACES_H_F32
#define QAWS_INTERNAL_CLIP_FACES_H_BODY
#endif
#else
#ifndef QAWS_INTERNAL_CLIP_FACES_H_F64
#define QAWS_INTERNAL_CLIP_FACES_H_F64
#define QAWS_INTERNAL_CLIP_FACES_H_BODY
#endif
#endif
#ifdef QAWS_INTERNAL_CLIP_FACES_H_BODY
#undef QAWS_INTERNAL_CLIP_FACES_H_BODY
#define QAWS_INTERNAL_CLIP_FACES_H
#include "qaws_clip.h"

/* The region of desc's subjects (under desc->fill_rule; no clips, no open subjects) cut along the cuts' curves: each
   face of the arrangement of the subjects and the cuts lying inside the subjects is one result (its outer loop and
   its holes), *out_count of them in *out_faces (an array the caller frees with qaws_internal_free, each result with
   qaws_clip_result_destroy). The cuts are cut at everything, each other included; a cut that only enters a face (a
   slit) does not split it and is no part of its loops; a cut along the subjects' boundary is that boundary. */
qaws_status qaws_internal_clip_cut_faces(qaws_clip_result*** out_faces, unsigned int* out_count, qaws_clip_desc const* desc,
	qaws_path_2d const* cuts, unsigned int cut_count);

#endif
