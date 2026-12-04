#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SHATTER_H_F32
#define QAWS_SHATTER_H_F32
#define QAWS_SHATTER_H_BODY
#endif
#else
#ifndef QAWS_SHATTER_H_F64
#define QAWS_SHATTER_H_F64
#define QAWS_SHATTER_H_BODY
#endif
#endif
#ifdef QAWS_SHATTER_H_BODY
#undef QAWS_SHATTER_H_BODY
#define QAWS_SHATTER_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_surface_types.h"
#include "qaws_path.h"
#include "qaws_batch_executor.h"

/*
 * Seams and shatter of curved surfaces, as Houdini's Boolean "Seam" and
 * "Shatter". Two operands, A and B, are lists of surfaces (trimmed or not):
 * the faces of a body or a sheet.
 *
 * Seams: the batch surface intersection of every base surface
 * (qaws_surface_batch_find_intersections: marching and Newton on the true
 * surfaces, its pieces chained into curves; desc.resolution sets its flatness
 * to 1/(8 resolution) of the scene, 0 its own 2^-9), every curve given points
 * at most 1/resolution (0: 64) of the scene apart, each moved onto both
 * surfaces by Newton's method (to desc.tolerance, 0: 1e-12 of the scene,
 * 1e-5 in f32), and broken where it leaves either surface's trim. Of the kinds asked: QAWS_SEAM_A_B where a surface of A crosses one of
 * B, QAWS_SEAM_A_A (QAWS_SEAM_B_B) where two of one operand do - not along a
 * border they share, nor where the two lie on each other (their normals
 * parallel: coplanar or tangent there); a seam no longer than 1e-6 of the scene
 * (1e-3 in f32) is a touch at a point, left out. Each point carries its position and its
 * parameters on both surfaces (surface1 the lower operand, then index).
 *
 * Shatter: every surface of A cut along its A-B seams into pieces: its domain
 * (its trim loops, or its base's rectangle) cut along the seams' (u, v)
 * polylines by the clip engine's faces (open seams carried a little past
 * their ends to cross the border they stop on), each face a trimmed surface
 * over the A surface's base (its loops flattened into polygons). With
 * b_is_solid (B's surfaces bound a solid, their normals outward), each piece
 * is told inside or outside B by the winding number of B's surfaces (a grid
 * of desc.resolution, 0: 64, per surface) at a point of it: a piece lying on
 * B's boundary (cut along B's edges there) has winding 1/2, told inside. A
 * piece is valid while the shatter lives and A's surfaces do.
 *
 * Tangential contacts and seams finer than the flatness are not resolved.
 */

#define QAWS_SEAM_A_B 1u
#define QAWS_SEAM_A_A 2u
#define QAWS_SEAM_B_B 4u

typedef struct qaws_surface_seam_desc
{
	qaws_surface const* const* a;     /* operand A's surfaces */
	unsigned int a_count;
	qaws_surface const* const* b;     /* operand B's surfaces (may be none for A_A seams) */
	unsigned int b_count;
	unsigned int kinds;               /* QAWS_SEAM_*: the seams wanted (shatter: A_B always) */
	unsigned int resolution;          /* flatness 1/(8 resolution) of the scene, points 1/resolution apart; 0: 64 */
	qaws_scalar tolerance;            /* a point's gap between the two surfaces; 0: 1e-12 (f32: 1e-5) of the scene */
	qaws_batch_executor const* executor;   /* optional: runs the pair search in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
} qaws_surface_seam_desc;

typedef struct qaws_seam_point
{
	qaws_vec3 position;
	qaws_scalar u1, v1;               /* on surface1 */
	qaws_scalar u2, v2;               /* on surface2 */
} qaws_seam_point;

typedef struct qaws_seam_info
{
	unsigned int kind;                /* QAWS_SEAM_* */
	unsigned int operand1, surface1;  /* operand 0: A, 1: B; the surface's index in it */
	unsigned int operand2, surface2;
	unsigned int point_count;
	int closed;
} qaws_seam_info;

typedef struct qaws_surface_seams qaws_surface_seams;

/* INVALID_ARGUMENT: no surface, a NULL one, kinds 0 */
qaws_status qaws_surface_seams_create(qaws_surface_seams** out_seams, qaws_surface_seam_desc const* desc);
void qaws_surface_seams_destroy(qaws_surface_seams* seams);
unsigned int qaws_surface_seams_get_count(qaws_surface_seams const* seams);
/* seam index's description, and its points (info.point_count of them; out_points may be NULL) */
qaws_status qaws_surface_seams_get(qaws_seam_info* out_info, qaws_seam_point* out_points, qaws_surface_seams const* seams, unsigned int index);

typedef struct qaws_surface_shatter qaws_surface_shatter;

/* INVALID_ARGUMENT as qaws_surface_seams_create, or no surface in B */
qaws_status qaws_surface_shatter_create(qaws_surface_shatter** out_shatter, qaws_surface_seam_desc const* desc, int b_is_solid);
void qaws_surface_shatter_destroy(qaws_surface_shatter* shatter);
unsigned int qaws_surface_shatter_get_count(qaws_surface_shatter const* shatter);
/* piece index: the trimmed surface (owned by the shatter), the A surface it was cut from, and 1 inside B, 0 outside, -1 not
   told (B not a solid); any output may be NULL */
qaws_status qaws_surface_shatter_get(qaws_surface const** out_piece, unsigned int* out_surface, int* out_inside,
	qaws_surface_shatter const* shatter, unsigned int index);

/*
 * Seams and shatter of 2D regions of curves (as Houdini's Boolean "Seam" and
 * "Shatter"): the seams from the batch intersection of every curve (qaws_curve_batch_find_intersections_2d: Newton on the true curves,
 * crossings told from touches and overlaps), the pieces from the clip engine
 * (qaws_clip_execute). Operands are lists of paths (qaws_path.h).
 *
 * The seam descs' executor runs the batch intersection and the clips. The
 * seams' progress is the batch intersection's (its stages flatten and pairs,
 * or flatten, pairs and chain for surfaces, qaws_curve_batch_intersect.h and
 * qaws_surface_batch_intersect.h); the surface shatter's too, its cuts after
 * it not polled. The 2D shatter reports the stages normalize and clip, the
 * clips inside polling the cancel. QAWS_STATUS_CANCELLED: no output.
 *
 * Seams: the points where a curve of A crosses or touches one of B
 * (QAWS_SEAM_A_B), or two curves of one operand do (QAWS_SEAM_A_A,
 * QAWS_SEAM_B_B), each with its parameter on both curves (curve1 the lower
 * operand, path and curve). Not seams: where a path's curves join, a stretch
 * two curves share (an overlap), and any meeting at the end of such a stretch
 * (curves running together on one side there: squares sharing a side meet at
 * its corners, which are no crossings). One point where several curves meet
 * at one place (a crossing through a path's corner, squares touching at their
 * corners). desc.flatness is the batch's chord deviation; desc.tolerance (0:
 * 1e-9 of the extent, 1e-5 in f32) is how close two meetings are one.
 *
 * Shatter: A's region cut along B's curves into pieces, each a region of
 * closed paths (its outer path counter-clockwise, its holes clockwise) made of
 * exact pieces of A's and B's curves. Each operand is read under its own fill
 * rule (A's own curves where its region lies on both sides do not cut it).
 * With B a region, A n B gives the pieces inside B (1) and A - B those
 * outside (0): every connected part one piece, regions touching at a point
 * apart. With B curves with no inside (b_is_region 0: open or closed paths,
 * as a surface is in 3D), every face of the arrangement of A's boundary and
 * B's curves inside A is a piece, not told inside or out (-1): a cut that
 * only enters A (a slit) splits nothing, a cut along A's boundary is that
 * boundary. The paths and their curves are owned by the shatter.
 */
typedef struct qaws_region_seam_desc
{
	qaws_path_2d const* a;
	unsigned int a_count;
	qaws_fill_rule a_rule;
	qaws_path_2d const* b;
	unsigned int b_count;
	qaws_fill_rule b_rule;
	int b_is_region;                  /* 0: B's paths are curves with no inside */
	unsigned int kinds;               /* QAWS_SEAM_*: the seams wanted */
	qaws_scalar flatness;             /* the batch intersection's chord deviation from the curves */
	qaws_scalar tolerance;            /* seams: how close two meetings are one, 0: 1e-9 (f32: 1e-5) of the extent; shatter: the clips' */
	qaws_batch_executor const* executor;   /* optional: runs the pair search in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
} qaws_region_seam_desc;

typedef struct qaws_region_seam_point
{
	qaws_vec2 position;
	unsigned int kind;                /* QAWS_SEAM_* */
	unsigned int operand1, path1, curve1;
	qaws_scalar t1;
	unsigned int operand2, path2, curve2;
	qaws_scalar t2;
} qaws_region_seam_point;

/* The crossing points (at most capacity written; out_points may be NULL to count), their number in *out_count;
   BUFFER_TOO_SMALL when there are more than capacity. INVALID_ARGUMENT: no path in A (or in B), a path without curves,
   kinds 0. */
qaws_status qaws_region_seams_2d(qaws_region_seam_point* out_points, unsigned int* out_count, qaws_region_seam_desc const* desc,
	unsigned int capacity);

typedef struct qaws_region_shatter qaws_region_shatter;

/* INVALID_ARGUMENT as qaws_region_seams_2d (kinds ignored) */
qaws_status qaws_region_shatter_create_2d(qaws_region_shatter** out_shatter, qaws_region_seam_desc const* desc);
void qaws_region_shatter_destroy(qaws_region_shatter* shatter);
unsigned int qaws_region_shatter_get_count(qaws_region_shatter const* shatter);
/* piece index: its paths (outer first, then holes) and their count, and 1 inside B, 0 outside, -1 not told; any output
   may be NULL */
qaws_status qaws_region_shatter_get(qaws_path_2d const** out_paths, unsigned int* out_path_count, int* out_inside,
	qaws_region_shatter const* shatter, unsigned int index);

#endif /* QAWS_SHATTER_H */
