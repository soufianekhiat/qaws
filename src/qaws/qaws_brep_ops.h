#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_BREP_OPS_H_F32
#define QAWS_BREP_OPS_H_F32
#define QAWS_BREP_OPS_H_BODY
#endif
#else
#ifndef QAWS_BREP_OPS_H_F64
#define QAWS_BREP_OPS_H_F64
#define QAWS_BREP_OPS_H_BODY
#endif
#endif
#ifdef QAWS_BREP_OPS_H_BODY
#undef QAWS_BREP_OPS_H_BODY
#define QAWS_BREP_OPS_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_brep.h"
#include "qaws_batch_executor.h"
#include "qaws_progress.h"

/*
 * Operations on B-rep shells: sewing, Booleans, cutting by a sheet, merging
 * faces.
 *
 * All of them go through one arrangement of the faces. The faces' sides are
 * matched in space (the shells' own edge lists are not read, so shells built
 * from faces alone will do); the curves two faces cross in are fitted on both
 * faces to one parameter; every vertex splits every curve passing through it;
 * each face is then walked along its sides and cuts into pieces. Two pieces
 * meeting along an edge therefore share that very edge.
 *
 * A result is a new shell: its edges carry curves in space, its cut faces are
 * trimmed surfaces over the input's surfaces, one trim curve an edge, in the
 * order of the face's edge list. It owns the curves and surfaces made for it,
 * and shares those its inputs own; surfaces the caller lent to an input must
 * outlive the result too.
 *
 * Nothing is returned that does not hold together: an operation on a solid
 * whose result has an edge without exactly two faces, running opposite ways
 * along it, gives QAWS_STATUS_INVALID_TOPOLOGY (the union of two solids
 * that touch only along a line or at a point is refused so where the touch is
 * seen, else both come back as they are). Faces lying on one another
 * (coplanar, or parts of one cylinder) are handled; faces touching
 * tangentially along a curve that is no edge of either are not seen as
 * touching there.
 */

typedef struct qaws_brep_ops_desc
{
	qaws_scalar tolerance;                  /* sides and vertices this close are one; 0: 1e-7 of the size (f32: 1e-4) */
	unsigned int resolution;                /* crossings of two faces are looked for at this many steps over the size; 0: 64 */
	qaws_batch_executor const* executor;    /* optional: runs the crossings' pair search in parallel */
	qaws_progress const* progress;          /* optional: cancel, and reports of the crossings' stages */
} qaws_brep_ops_desc;

typedef struct qaws_brep_ops_report
{
	qaws_scalar tolerance;                  /* the one used */
	qaws_scalar gap;                        /* the farthest an edge's two trims are from each other in space, as sampled */
	unsigned int cut_count;                 /* edges made where faces cross */
	unsigned int overlap_count;             /* pieces of one shell lying on the other */
} qaws_brep_ops_report;

#ifndef QAWS_ENUM_QAWS_BREP_BOOLEAN
#define QAWS_ENUM_QAWS_BREP_BOOLEAN
typedef enum qaws_brep_boolean_type
{
	QAWS_BREP_UNION = 0,
	QAWS_BREP_INTERSECTION,
	QAWS_BREP_DIFFERENCE                    /* a less b */
} qaws_brep_boolean_type;
#endif

/* desc and out_report may be NULL in every call. */

/* The shell of faces given as surfaces (trimmed or not), their normals outward or, where reversed[i], inward (reversed
   NULL: none): sides that coincide in space become shared edges, one side running past another's end is split there.
   An open sheet is a valid result. INVALID_TOPOLOGY when more than two faces share an edge or two run the same way. */
qaws_status qaws_brep_sew(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_surface const* const* surfaces,
	int const* reversed, unsigned int count, qaws_brep_ops_desc const* desc);

/* a and b closed, normals outward. b may also be an open sheet passing right through a: it then stands for the space
   behind it, so the difference is a's part on the side its normals point to and the intersection the part behind, each
   closed by the sheet (union: INVALID_ARGUMENT). An empty result is a shell without faces. */
qaws_status qaws_brep_boolean(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* a,
	qaws_brep_shell const* b, qaws_brep_boolean_type type, qaws_brep_ops_desc const* desc);

/* The shell with the faces that are parts of one surface made one: neighbours over the same surface, neighbours on one
   plane (over a quad made for them). Edges running straight on from one another, or parts of one curve, at a vertex
   nothing else meets become one too. Faces meeting where a surface closes on itself stay apart. */
qaws_status qaws_brep_merge_faces(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report, qaws_brep_shell const* shell,
	qaws_brep_ops_desc const* desc);

#endif
