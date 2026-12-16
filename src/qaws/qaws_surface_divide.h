#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_DIVIDE_H_F32
#define QAWS_SURFACE_DIVIDE_H_F32
#define QAWS_SURFACE_DIVIDE_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_DIVIDE_H_F64
#define QAWS_SURFACE_DIVIDE_H_F64
#define QAWS_SURFACE_DIVIDE_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_DIVIDE_H_BODY
#undef QAWS_SURFACE_DIVIDE_H_BODY
#define QAWS_SURFACE_DIVIDE_H

#include "qaws_surface_types.h"

/*
 * A surface divided into a grid of points (Rhino's Paneling Tools grids): the corners of panels, of a structure's cells, of
 * a pattern. The grid is u_count x v_count points, point (i, j) at i * v_count + j, i along u and j along v.
 *
 *   COUNT       the domain cut into u_count by v_count equal spans of the parameters: one point more each way.
 *   LENGTH      points u_length apart, measured along the curve of constant v through the reference, and v_length apart along
 *               the curve of constant u through it: their parameters, crossed. Exact spacing on those two curves only.
 *   CHORD       the same with straight distances between neighbours on the two curves.
 *   PARAMETERS  the parameters given.
 *   DISTANCE    points u_length apart along the reference's curve of constant v, then from each of them points v_length
 *               apart along its own curve of constant u: the spacing along v holds on every column, and the rows are no
 *               longer curves of constant v. Each column goes as far both ways as the shortest does.
 *
 * LENGTH, CHORD and DISTANCE start at the reference and go both ways to the domain's ends: the last points stop short of the
 * border by less than a length. Lengths are integrated to about 1e-10 of the curve's. A trimmed surface is divided over its
 * whole domain.
 */

#ifndef QAWS_ENUM_QAWS_SURFACE_DIVIDE_MODE
#define QAWS_ENUM_QAWS_SURFACE_DIVIDE_MODE
typedef enum qaws_surface_divide_mode
{
	QAWS_SURFACE_DIVIDE_COUNT = 0,
	QAWS_SURFACE_DIVIDE_LENGTH,
	QAWS_SURFACE_DIVIDE_CHORD,
	QAWS_SURFACE_DIVIDE_PARAMETERS,
	QAWS_SURFACE_DIVIDE_DISTANCE
} qaws_surface_divide_mode;
#endif

typedef struct qaws_surface_divide_desc
{
	qaws_surface_divide_mode mode;
	unsigned int u_count, v_count;          /* COUNT: spans, 1 or more; PARAMETERS: how many are given, 2 or more */
	qaws_scalar u_length, v_length;         /* LENGTH, CHORD, DISTANCE: over 0 */
	qaws_scalar const *u_parameters, *v_parameters; /* PARAMETERS: increasing, in the domain */
	qaws_vec2 const* reference;             /* (u, v) of a grid point; NULL: the domain's low corner */
} qaws_surface_divide_desc;

typedef struct qaws_surface_divide_point
{
	qaws_vec2 uv;
	qaws_vec3 position;
} qaws_surface_divide_point;

/* out_points: u_count * v_count of them; with capacity short (0, out_points NULL, to ask), QAWS_STATUS_BUFFER_TOO_SMALL and
   the counts. INVALID_ARGUMENT for a missing argument, a count or length that does not suit the mode, parameters not
   increasing or out of the domain, a reference out of it, a grid of more than 2^24 points. */
qaws_status qaws_surface_divide(qaws_surface_divide_point* out_points, unsigned int* out_u_count, unsigned int* out_v_count,
	qaws_surface const* surface, qaws_surface_divide_desc const* desc, unsigned int capacity);

#endif /* QAWS_SURFACE_DIVIDE_H */
