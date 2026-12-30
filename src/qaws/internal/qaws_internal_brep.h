#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_INTERNAL_BREP_H_F32
#define QAWS_INTERNAL_BREP_H_F32
#define QAWS_INTERNAL_BREP_H_BODY
#endif
#else
#ifndef QAWS_INTERNAL_BREP_H_F64
#define QAWS_INTERNAL_BREP_H_F64
#define QAWS_INTERNAL_BREP_H_BODY
#endif
#endif
#ifdef QAWS_INTERNAL_BREP_H_BODY
#undef QAWS_INTERNAL_BREP_H_BODY
#define QAWS_INTERNAL_BREP_H
#include "qaws_brep.h"

/* Geometry a shell owns: freed with the last shell holding it. The shell takes the object, also when keeping it fails
   (it is destroyed then). */
qaws_status qaws_internal_brep_own_surface(qaws_brep_shell* shell, qaws_surface* surface);
qaws_status qaws_internal_brep_own_curve(qaws_brep_shell* shell, qaws_curve* curve);
/* the shell also holds what `from` owns */
qaws_status qaws_internal_brep_share(qaws_brep_shell* shell, qaws_brep_shell const* from);
/* the edge's curve in space, NULL when it has none */
qaws_curve const* qaws_internal_brep_edge_curve(qaws_brep_shell const* shell, qaws_brep_edge_id edge);
int qaws_internal_brep_face_reversed(qaws_brep_shell const* shell, qaws_brep_face_id face);
/* the volume between the face and the point o, what is behind the face counted positive: over a closed shell's faces, its volume */
double qaws_internal_brep_face_volume(qaws_brep_shell const* shell, qaws_brep_face_id face, double const* o);
/* the curve's spans, those inside a composite's segments among them: their count, and their count + 1 ends (out may be
   NULL) */
unsigned int qaws_internal_curve_spans(double* out, qaws_curve const* curve);

#endif
