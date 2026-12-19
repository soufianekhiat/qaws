#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_INTERPOLATING_H_F32
#define QAWS_INTERPOLATING_H_F32
#define QAWS_INTERPOLATING_H_BODY
#endif
#else
#ifndef QAWS_INTERPOLATING_H_F64
#define QAWS_INTERPOLATING_H_F64
#define QAWS_INTERPOLATING_H_BODY
#endif
#endif
#ifdef QAWS_INTERPOLATING_H_BODY
#undef QAWS_INTERPOLATING_H_BODY
#define QAWS_INTERPOLATING_H

#include "qaws_types.h"
#include "qaws_status.h"

/*
 * Smooth 2D splines solved from points alone: the tangents (and, for the
 * curvature-matching methods, the shapes) come from a global solve over all
 * the points, so moving one point moves the whole curve a little.
 *
 * The result is a composite of Bezier segments, its parameter domain
 * [0, segment_count]. Consecutive duplicate points are dropped first.
 *
 *   CUBIC_C2  Cubic segments, equal parameter intervals, C2 at every point;
 *             an open curve has zero second derivative at its ends. Point i
 *             is at parameter i.
 *   HOBBY     Cubic segments with Hobby's tangent angles and velocities: G1
 *             at every point, close to circular arcs where the points allow
 *             it. Point i is at parameter i.
 *   KAPPA     Quadratic segments, one per interior point, G2 where they join
 *             (G1 where the curve inflects at a join: there only the size of
 *             the curvature matches), each with its curvature maximum at its
 *             point. Segments join
 *             between points, so a point is inside a segment, not at an
 *             integer parameter; an open curve needs at least 3 points.
 *   CUBIC_G2  Cubic segments with the tangent directions and lengths solved
 *             so the curvature matches at every point: G2. Point i is at
 *             parameter i.
 *   S9        Segments whose curvature is a function of arc length, set by
 *             their end angles, the angles solved so the curvature matches at
 *             every point: rounder than a single cubic allows, with low
 *             curvature variation. The result is those segments as cubics,
 *             so G2 holds to the accuracy of that approximation, and a point
 *             is at a join between cubics, several per point: not at an
 *             integer parameter matching its index. A solve uses about
 *             145 KB of stack.
 *
 * An open curve of two distinct points is the straight segment for every
 * method. A closed curve needs at least 3 distinct points.
 *
 * Returns INVALID_ARGUMENT for a NULL or non-finite input or an unknown
 * method, DEGENERATE_CURVE when too few distinct points remain, and
 * NUMERICAL_FAILURE when the solve gives no finite result.
 */

#ifndef QAWS_ENUM_QAWS_INTERPOLATING_METHOD
#define QAWS_ENUM_QAWS_INTERPOLATING_METHOD
typedef enum qaws_interpolating_method
{
	QAWS_INTERPOLATING_CUBIC_C2 = 0,
	QAWS_INTERPOLATING_HOBBY,
	QAWS_INTERPOLATING_KAPPA,
	QAWS_INTERPOLATING_CUBIC_G2,
	QAWS_INTERPOLATING_S9
} qaws_interpolating_method;
#endif

typedef struct qaws_interpolating_spline_desc
{
	qaws_vec2 const* points;
	unsigned int point_count;
	qaws_interpolating_method method;
	int closed;                        /* non-zero: the last point joins the first */
} qaws_interpolating_spline_desc;

qaws_status qaws_curve_create_interpolating_spline(
	qaws_curve** out_curve,
	qaws_interpolating_spline_desc const* desc);

/*
 * Interpolating spline of a chosen degree through 2D or 3D points.
 *
 * Polynomial pieces of degree `degree` (1 to QAWS_CORE_MAX_DEGREE, 16),
 * C(degree - 1) where they join, one piece per pair of consecutive points
 * (closed: also from the last point back to the first). The pieces' lengths
 * in parameter follow `parameters` (increasing; point_count values, closed:
 * point_count + 1, the last closing the loop) or, without them,
 * `parameterization` (DEFAULT and CHORDAL chord lengths, UNIFORM equal
 * steps, CENTRIPETAL square roots of the chord lengths; consecutive
 * duplicate points are then dropped, and for a closed curve trailing points
 * equal to the first).
 *
 * The result is a composite of degree-`degree` Bezier segments, one per
 * piece, so point i is at composite parameter i. A segment's parameter runs
 * over [0, 1] across its piece: derivatives along the composite are those
 * along the parameters times the piece's length to the derivative's order.
 *
 * An open curve takes degree - 1 end conditions, each a derivative order
 * (1 to degree - 1, distinct at each end) and its value along the
 * composite's parameter (a clamped cubic: order 1 at both ends). Without
 * any (both counts 0) the ends are natural: the derivatives of orders
 * degree / 2 + 1 to degree - 1 vanish at both ends, and for an even degree,
 * whose count is one short, the degree-th derivative is also continuous at
 * the second point. A natural open curve of two points is the straight
 * segment. A closed curve takes no end conditions: it is C(degree - 1)
 * across the first point too. A closed curve of even degree has its joins
 * halfway between consecutive points in parameter, each point inside its
 * own piece (where an interpolant always exists), so point i is inside
 * composite segment i, not at parameter i.
 *
 * The solve takes the even derivatives at the joins as unknowns, so the
 * points and the even derivatives' continuity hold by construction; the
 * odd derivatives' continuity and the end conditions form a banded system,
 * scaled by powers of two and refined twice. High degrees on few points
 * may have no solution: NUMERICAL_FAILURE.
 *
 * Returns INVALID_ARGUMENT for a NULL or non-finite input, parameters not
 * increasing, conditions on a closed curve or not degree - 1 of them, or an
 * order out of range or repeated at one end; INVALID_DIMENSION and
 * INVALID_DEGREE for those out of range; DEGENERATE_CURVE when fewer than
 * 2 distinct points remain (closed: 3); NUMERICAL_FAILURE when the system
 * is singular or its solution is not finite.
 */

typedef struct qaws_spline_end_condition
{
	unsigned int order;                 /* derivative order, 1 to degree - 1 */
	qaws_vec3 value;                    /* that derivative along the composite's parameter (z unused in 2D) */
} qaws_spline_end_condition;

typedef struct qaws_interpolating_degree_desc
{
	qaws_dimension dimension;
	void const* points;                 /* point_count qaws_vec2 or qaws_vec3 */
	unsigned int point_count;
	unsigned int degree;
	qaws_scalar const* parameters;      /* optional, see above */
	qaws_parameterization parameterization;
	qaws_spline_end_condition const* start_conditions;
	unsigned int start_condition_count;
	qaws_spline_end_condition const* end_conditions;
	unsigned int end_condition_count;
	int closed;                         /* non-zero: the last point joins the first */
} qaws_interpolating_degree_desc;

qaws_status qaws_curve_create_interpolating_degree(
	qaws_curve** out_curve,
	qaws_interpolating_degree_desc const* desc);

/*
 * Interpolating surface of chosen degrees through a grid of 3D points: the
 * tensor product of the splines above, natural ends (or periodic across a
 * closed direction), so every row of points lies on a spline of degree
 * v_degree and every column on one of degree u_degree, C(degree - 1) along
 * each. points: u_count * v_count, row major, v fastest (point (i, j) at
 * points[i * v_count + j]).
 *
 * The parameters along each direction are `u_parameters` / `v_parameters`
 * (increasing; count values, closed: count + 1, the last closing the loop)
 * or, without them, `parameterization`'s lengths along each line of the
 * grid, each line's scaled to a sum of 1 and averaged over the lines (lines
 * of zero length, a pole, left out). The result is a B-spline surface over
 * [0, 1] x [0, 1], the parameters scaled onto it: point (i, j) is at
 * (u_i, v_j) (a closed even degree: inside its patch, the joins halfway
 * between the parameters, as for the curves). Its knots repeat `degree`
 * times at each join, so it holds the patches exactly; the surface is
 * C(degree - 1) there all the same.
 *
 * Returns INVALID_ARGUMENT for a NULL or non-finite input or parameters not
 * increasing, INVALID_DEGREE for a degree outside 1 to 16,
 * DEGENERATE_CURVE for fewer than 2 rows or columns (3 across a closed
 * direction) or a direction whose averaged lengths have a zero gap, and
 * NUMERICAL_FAILURE when a solve is singular.
 */

typedef struct qaws_interpolating_grid_desc
{
	qaws_vec3 const* points;            /* u_count * v_count, row major, v fastest */
	unsigned int u_count;
	unsigned int v_count;
	unsigned int u_degree;
	unsigned int v_degree;
	qaws_scalar const* u_parameters;    /* optional, see above */
	qaws_scalar const* v_parameters;    /* optional, see above */
	qaws_parameterization parameterization;
	int u_closed;                       /* non-zero: the last row joins the first */
	int v_closed;                       /* non-zero: the last column joins the first */
} qaws_interpolating_grid_desc;

struct qaws_surface;

qaws_status qaws_surface_create_interpolating_grid(
	struct qaws_surface** out_surface,
	qaws_interpolating_grid_desc const* desc);

#endif /* QAWS_INTERPOLATING_H */
