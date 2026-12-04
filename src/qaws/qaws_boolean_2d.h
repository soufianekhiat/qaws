#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_BOOLEAN_2D_H_F32
#define QAWS_BOOLEAN_2D_H_F32
#define QAWS_BOOLEAN_2D_H_BODY
#endif
#else
#ifndef QAWS_BOOLEAN_2D_H_F64
#define QAWS_BOOLEAN_2D_H_F64
#define QAWS_BOOLEAN_2D_H_BODY
#endif
#endif
#ifdef QAWS_BOOLEAN_2D_H_BODY
#undef QAWS_BOOLEAN_2D_H_BODY
#define QAWS_BOOLEAN_2D_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_curve.h"
#include "qaws_progress.h"

#ifndef QAWS_ENUM_QAWS_BOOLEAN_OP
#define QAWS_ENUM_QAWS_BOOLEAN_OP
typedef enum qaws_boolean_op {
	QAWS_BOOLEAN_UNION = 0,
	QAWS_BOOLEAN_INTERSECTION,
	QAWS_BOOLEAN_DIFFERENCE
} qaws_boolean_op;
#endif

/* Perform a boolean operation on two planar regions (through qaws_clip,
   see qaws_clip.h for many paths, fill rules and the other clip types).
   Each region is defined by a closed 2D curve (boundary).
   The result is one or more closed 2D curves representing the boundary
   of the resulting region.
   Each result path (outer or hole) is one curve: a copy of the exact piece,
   or a composite of pieces; holes run clockwise. BUFFER_TOO_SMALL when
   there are more paths than boundary_capacity (the first ones are written).
   Curves must be 2D and closed (or treated as closed by connecting endpoints).
   progress (qaws_progress.h, may be NULL): the clip's stages (paths,
   crossings, graph, faces, output), cancel polled through them
   (QAWS_STATUS_CANCELLED, no curves written). */
qaws_status qaws_boolean_2d(
	qaws_curve** out_boundaries,
	unsigned int* out_count,
	qaws_curve const* region_a,
	qaws_curve const* region_b,
	unsigned int boundary_capacity,
	qaws_boolean_op operation,
	qaws_progress const* progress);

#endif /* QAWS_BOOLEAN_2D_H */
