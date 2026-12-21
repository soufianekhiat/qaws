#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_OUTLINE_H_F32
#define QAWS_OUTLINE_H_F32
#define QAWS_OUTLINE_H_BODY
#endif
#else
#ifndef QAWS_OUTLINE_H_F64
#define QAWS_OUTLINE_H_F64
#define QAWS_OUTLINE_H_BODY
#endif
#endif
#ifdef QAWS_OUTLINE_H_BODY
#undef QAWS_OUTLINE_H_BODY
#define QAWS_OUTLINE_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_path.h"

/*
 * Outlines: closed 2D shapes built from loose curves (lines, Beziers, any 2D qaws curve), as outlines of icons, cut
 * paths and lettering come: pieces in any order and direction, ends that meet only within some tolerance, small gaps.
 * qaws_outline_close joins them into paths; the paths are read with a fill rule as any qaws region (qaws_path.h), and
 * qaws_clip with QAWS_CLIP_UNION makes a simple region of them (no overlaps, holes known).
 *
 * Thread-safe on immutable curves; an outline is immutable once made.
 */

typedef struct qaws_outline qaws_outline;

typedef struct qaws_outline_close_desc
{
	qaws_scalar tolerance;              /* ends this close are one point (moved to their middle); 0: 1e-9 of the curves'
	                                       extent (1e-5 in float) */
	qaws_scalar max_gap;                /* ends farther than tolerance but this close are joined by a line; 0: tolerance
	                                       (no line added) */
} qaws_outline_close_desc;

typedef struct qaws_outline_close_report
{
	unsigned int closed;                /* closed paths */
	unsigned int open;                  /* chains that do not close (kept as open paths) */
	unsigned int snapped;               /* joints whose ends were moved to their middle */
	unsigned int bridged;               /* joints closed by a line */
	unsigned int dropped;               /* pieces shorter than the tolerance, left out */
	qaws_scalar largest_snap;           /* the largest distance between two ends made one */
	qaws_scalar largest_bridge;         /* the longest line added */
} qaws_outline_close_report;

/* The curves joined end to start into paths. A piece may join at either end (it is reversed when needed); at each step
   a chain takes the nearest free end within max_gap, or closes when its own start is at least as near. A piece whose
   ends already meet is a path alone. Chains that cannot close are kept as open paths (counted in the report, never
   closed by a guess). The outline owns copies of the curves (B-splines, or NURBS when rational; ends moved where
   snapped), in the order the chains run. report and desc may be NULL. INVALID_ARGUMENT for a missing argument, a
   curve not 2D, a tolerance or gap negative or not finite */
qaws_status qaws_outline_close(qaws_outline** out_outline, qaws_outline_close_report* report, qaws_curve const* const* curves,
	unsigned int curve_count, qaws_outline_close_desc const* desc);

void qaws_outline_destroy(qaws_outline* outline);

/* Its paths, closed ones first. The views stay valid until the outline is destroyed. */
unsigned int qaws_outline_get_path_count(qaws_outline const* outline);
qaws_status qaws_outline_get_path(qaws_path_2d* out_path, qaws_outline const* outline, unsigned int index);

#endif /* QAWS_OUTLINE_H */
