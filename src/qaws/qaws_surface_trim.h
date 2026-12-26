#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_TRIM_H_F32
#define QAWS_SURFACE_TRIM_H_F32
#define QAWS_SURFACE_TRIM_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_TRIM_H_F64
#define QAWS_SURFACE_TRIM_H_F64
#define QAWS_SURFACE_TRIM_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_TRIM_H_BODY
#undef QAWS_SURFACE_TRIM_H_BODY
#define QAWS_SURFACE_TRIM_H

#include "qaws_surface_types.h"
#include "qaws_curve.h"
#include "qaws_batch_executor.h"

/* Trimmed surface: restricts a base surface to a region defined by trim loops
   in (u,v) parameter space.

   A trim loop is a closed sequence of 2D curves in parameter space.
   The outer boundary defines the kept region (points inside are kept).
   Inner loops define holes (points inside are removed).

   If no outer loop is provided, the base's whole domain is the outer boundary.
   The base surface is borrowed (not owned). Trim curves are borrowed. */

typedef struct qaws_trim_loop
{
	qaws_curve const* const* curves;  /* array of 2D curves forming closed loop (borrowed) */
	unsigned int curve_count;
	int is_outer;                      /* 1 = outer boundary, 0 = hole */
} qaws_trim_loop;

typedef struct qaws_surface_trim_desc
{
	qaws_surface const* base;          /* base surface (borrowed) */
	qaws_trim_loop const* loops;       /* array of trim loops */
	unsigned int loop_count;
} qaws_surface_trim_desc;

qaws_status qaws_surface_create_trimmed(
	qaws_surface** out_surface,
	qaws_surface_trim_desc const* desc);

/* Query whether a (u,v) point is inside the trimmed region.
   Returns QAWS_STATUS_OK and sets *out_inside to 1 (inside) or 0 (outside). */
qaws_status qaws_surface_trim_contains(
	int* out_inside,
	qaws_surface const* trimmed_surface, qaws_scalar u,
	qaws_scalar v);

/* The same question asked many times of one trimmed surface: its loops' samples taken once and sorted into bands, so a
   point meets only those level with it, and the curves are evaluated only for a point right beside them. The answers are
   qaws_surface_trim_contains's. Any threads may ask at once. The surface, its base and its curves must outlive the query
   and stay unchanged. INVALID_ARGUMENT for a surface that is not trimmed. */
typedef struct qaws_trim_query qaws_trim_query;

qaws_status qaws_trim_query_create(qaws_trim_query** out_query, qaws_surface const* trimmed_surface);
void qaws_trim_query_destroy(qaws_trim_query* query);
/* out_inside: 1 or 0 per point, count of them, in (u, v); executor may be NULL */
qaws_status qaws_trim_query_contains(int* out_inside, qaws_trim_query const* query, qaws_vec2 const* points, unsigned int count,
	qaws_batch_executor const* executor);

/* A trimmed surface read back (a trimmed surface made here, by
   qaws_surface_region_create_trimmed, or a shatter's piece): its base surface
   (NULL when the surface is not trimmed), its loop count (0 then), and loop
   index's 2D curves in the base's (u, v) - their count in *out_count, and
   *out_outer 1 for an outer loop, 0 for a hole - NULL past the loops. The
   curves are the trimmed surface's: valid while it lives. */
qaws_surface const* qaws_surface_get_trim_base(qaws_surface const* surface);
unsigned int qaws_surface_get_trim_loop_count(qaws_surface const* surface);
qaws_curve const* const* qaws_surface_get_trim_loop(unsigned int* out_count, int* out_outer, qaws_surface const* surface,
	unsigned int index);

#endif /* QAWS_SURFACE_TRIM_H */
