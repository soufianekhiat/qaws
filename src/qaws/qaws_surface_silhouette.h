#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_SILHOUETTE_H_F32
#define QAWS_SURFACE_SILHOUETTE_H_F32
#define QAWS_SURFACE_SILHOUETTE_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_SILHOUETTE_H_F64
#define QAWS_SURFACE_SILHOUETTE_H_F64
#define QAWS_SURFACE_SILHOUETTE_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_SILHOUETTE_H_BODY
#undef QAWS_SURFACE_SILHOUETTE_H_BODY
#define QAWS_SURFACE_SILHOUETTE_H

#include "qaws_surface_types.h"

/*
 * A surface's silhouette (Rhino's Silhouette): the curves where it turns from facing the viewer to facing away, n . w = 0
 * for its normal n and the way w to the viewer, whatever hides them; with an angle, where the two make a given one: the
 * line a mould drawn along the view parts on, or keeps a draft angle to.
 *
 * Found as a change of sign on a grid over (u, v), then solved for by bracketing: every point is on the curve to rounding,
 * and points are added until the polyline is within tolerance of it between them. A crease the surface turns on is one too.
 * Curves are followed across the seam of a closed direction, (u, v) going on beyond the domain, and through a pole (two
 * points there, in one place, with different parameters). On a trimmed surface they are cut at the trim curves. A part
 * seen edge-on counts as facing the viewer: the line is its border with what faces away. The surface's own borders are
 * not included. A loop smaller than a grid cell can be missed: raise grid_samples.
 */

typedef struct qaws_surface_silhouette qaws_surface_silhouette;

typedef struct qaws_surface_silhouette_desc
{
	qaws_vec3 direction;            /* the way the view goes (need not be unit); unused in perspective */
	int perspective;                /* seen from eye */
	qaws_vec3 eye;
	qaws_scalar angle;              /* radians in (-pi/2, pi/2): between the surface (du x dv its outside) and the view, positive
	                                   where it faces the viewer; 0: the silhouette */
	qaws_scalar tolerance;          /* the polylines' distance from the curves; 0: 1e-4 of the surface's size */
	unsigned int grid_samples;      /* cells in u and in v; 0: 64, at most 4096 */
} qaws_surface_silhouette_desc;

typedef struct qaws_surface_silhouette_point
{
	qaws_vec2 uv;
	qaws_vec3 position;
} qaws_surface_silhouette_point;

/* INVALID_ARGUMENT for a missing argument, a direction that is 0, a value not finite or out of range */
qaws_status qaws_surface_silhouette_create(qaws_surface_silhouette** out_silhouette, qaws_surface const* surface,
	qaws_surface_silhouette_desc const* desc);
void qaws_surface_silhouette_destroy(qaws_surface_silhouette* silhouette);

qaws_status qaws_surface_silhouette_get_counts(unsigned int* out_lines, unsigned int* out_points, qaws_surface_silhouette const* silhouette);
/* any may be NULL: out_offsets lines + 1, line i the points out_offsets[i] .. [i + 1]; out_closed whether its last point joins
   its first */
qaws_status qaws_surface_silhouette_get_lines(qaws_surface_silhouette_point* out_points, unsigned int* out_offsets, unsigned char* out_closed,
	qaws_surface_silhouette const* silhouette);

#endif /* QAWS_SURFACE_SILHOUETTE_H */
