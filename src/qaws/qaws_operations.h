#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_OPERATIONS_H_F32
#define QAWS_OPERATIONS_H_F32
#define QAWS_OPERATIONS_H_BODY
#endif
#else
#ifndef QAWS_OPERATIONS_H_F64
#define QAWS_OPERATIONS_H_F64
#define QAWS_OPERATIONS_H_BODY
#endif
#endif
#ifdef QAWS_OPERATIONS_H_BODY
#undef QAWS_OPERATIONS_H_BODY
#define QAWS_OPERATIONS_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_surface_types.h"

/* Thread-safe: operates on immutable input curves. */

qaws_status qaws_curve_split(
	qaws_curve** out_left,
	qaws_curve** out_right,
	qaws_curve const* curve,
	qaws_scalar parameter);

/*
 * The piece of a curve between parameters t0 and t1, as a new curve that lies
 * exactly on the source (t0 > t1: the piece reversed). The new curve is of the
 * simplest kind that represents the piece exactly:
 *
 *   Bezier, rational Bezier, B-spline, NURBS, polynomial, arc, clothoid:
 *     the same kind (B-spline and NURBS keep the source parameters);
 *   Hermite, Catmull-Rom, trajectory, subdivision:
 *     a cubic Bezier (one span) or cubic B-spline whose knots are the
 *     source parameters;
 *   composite: the piece of one segment, or a composite of pieces;
 *   reparameterized: the piece of its source.
 *
 * Yuksel curves have no polynomial form; their pieces are cubic B-splines
 * fitted to 1e-9 (1e-5 in float builds) of the piece's extent.
 * Parameters within rounding of the domain are clamped onto it.
 */
qaws_status qaws_curve_extract(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar t0,
	qaws_scalar t1);

qaws_status qaws_curve_join(
	qaws_curve** out_joined,
	qaws_curve const* curve_a,
	qaws_curve const* curve_b);

/*
 * Compute the offset (parallel) curve at signed distance.
 * Positive distance offsets to the left of the travel direction.
 * 2D only.
 *
 * At cusps (where curvature radius < |distance|), the raw offset
 * reverses direction. The backward loops are trimmed at their
 * self-intersection points so the result is a clean boundary.
 *
 * trim levels:
 *   0  Raw offset — cusp loop removal only.
 *   1  + Distance-based trim: removes points closer than |distance|
 *      to the curve (inside the swept boundary).
 *   2  + Self-intersection cleanup: detects remaining polyline
 *      self-intersections, extracts each loop as a separate
 *      closed curve (closed at the crossing point), and
 *      discards the tails. Produces clean, non-self-intersecting
 *      closed loops.
 */
qaws_status qaws_curve_offset_2d(
	qaws_curve** out_curves,
	unsigned int* out_count,
	qaws_curve const* curve,
	unsigned int curve_capacity,
	qaws_scalar distance,
	int trim);

/*
 * The parallel curve at signed distance as a chain of cubic Bezier segments
 * (a composite), within tolerance of the true offset. Positive distance is to
 * the left of the travel direction. 2D only.
 *
 * Each span is first made cubics (a cubic polynomial span is one exactly),
 * then each cubic offset: split at inflections and curvature maxima, each
 * piece tried as a single offset cubic, then as circular arcs, then halved. A
 * cusp becomes an arc about it, a corner between spans a line. Where the
 * curvature radius is below |distance| the result keeps its loops: use
 * qaws_curve_offset_2d to have them trimmed.
 *
 * tolerance: the largest distance error, > 0, in the curve's units.
 * Returns DEGENERATE_CURVE when the curve has no extent.
 */
qaws_status qaws_curve_offset_cubic_2d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar distance,
	qaws_scalar tolerance);

/*
 * Create an arc-length reparameterized wrapper curve.
 * The resulting curve has parameter domain [0, total_arc_length]
 * and maps uniformly to arc length along the source curve.
 *
 * The source curve must outlive the returned wrapper (non-owning reference).
 * table_resolution controls the arc-length lookup table size (0 = default 256).
 */
qaws_status qaws_curve_reparameterize_arc_length(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	unsigned int table_resolution);

/*
 * Offset a 3D curve by a distance along a direction field.
 *
 * direction_mode:
 *   0 = constant direction (uses the direction parameter)
 *   1 = curve normal (Frenet frame normal)
 *   2 = surface normal (requires surface parameter)
 *
 * For mode 0, direction must be non-NULL.
 * For mode 2, surface must be non-NULL.
 * sample_count controls the output resolution (0 = default 256).
 */
qaws_status qaws_curve_offset_3d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_surface const* surface,
	qaws_vec3 const* direction,
	unsigned int sample_count,
	qaws_scalar distance,
	int direction_mode);

/*
 * Merge a chain of curve segments into fewer, higher-quality curves.
 * The input curves should share endpoints (C0 continuity).
 *
 * target_degree: degree of the output B-spline (0 = default 3).
 * tolerance: maximum allowed deviation from original chain.
 */
qaws_status qaws_curve_merge_chain(
	qaws_curve** out_curves,
	unsigned int* out_count,
	qaws_curve const* const* curves,
	unsigned int curve_count,
	unsigned int curve_capacity,
	unsigned int target_degree,
	qaws_scalar tolerance);

/*
 * Reparameterize curve_b so both curves traverse the same total arc length.
 * The result has parameter domain [0, arc_length(curve_a)].
 * curve_b must outlive the returned wrapper (non-owning reference).
 * table_resolution controls lookup table size (0 = default 256).
 */
qaws_status qaws_curve_match_arc_length(
	qaws_curve** out_curve,
	qaws_curve const* curve_a,
	qaws_curve const* curve_b,
	unsigned int table_resolution);

/*
 * Insert circular arc fillets at sharp corners of a 2D composite curve.
 * radius: fillet arc radius at each corner.
 * The output is a new composite curve with smooth transitions.
 */
qaws_status qaws_curve_fillet_2d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar radius);

/*
 * Insert straight-line chamfers at sharp corners of a 2D composite curve.
 * distance: chamfer setback distance from each corner.
 * The output is a new composite curve with chamfered corners.
 */
qaws_status qaws_curve_chamfer_2d(
	qaws_curve** out_curve,
	qaws_curve const* curve,
	qaws_scalar distance);

/*
 * Blend curve (Grasshopper Blend Curve, Rhino BlendCrv): a Bezier from an
 * end of curve a to an end of curve b, G0 to G3 at each by continuity (0
 * position, 1 tangent, 2 curvature, 3 curvature's rate). Its degree is
 * continuity_a + continuity_b + 1. At each end its derivatives up to the
 * continuity are the curve's own under the linear reparameterization by a
 * speed s, (+-s)^j C^(j) (the sign going on along the curve away from the
 * join), so the joint is C^k in that reparameterization and G^k exactly.
 * s makes the blend's speed there bulge * the distance between the ends
 * (bulge 0 = 1). end_a, end_b: 1 the curve's end, 0 its start. The curves
 * of one dimension; DEGENERATE_CURVE where a curve stops (zero first
 * derivative) or the ends coincide; UNSUPPORTED_OPERATION when a curve
 * gives no third derivative and G3 is asked.
 */
typedef struct qaws_curve_blend_desc
{
	qaws_curve const* curve_a;
	int end_a;
	unsigned int continuity_a;      /* 0 to 3 */
	qaws_scalar bulge_a;
	qaws_curve const* curve_b;
	int end_b;
	unsigned int continuity_b;
	qaws_scalar bulge_b;
} qaws_curve_blend_desc;

qaws_status qaws_curve_blend(qaws_curve** out_curve, qaws_curve_blend_desc const* desc);

/*
 * Tween curve (Grasshopper Tween Curve, Rhino TweenCurves): the curve
 * (1 - factor) a + factor b. Two non-rational Beziers of one degree are
 * matched by parameter, exactly (their control points mixed). Any other
 * pair is matched by arc length: sample_count points each (0 = 64) at equal
 * lengths, mixed, and a cubic B-spline of sample_count / 2 control points
 * fitted to them (shortcut: a fixed count, not refined to a tolerance; add
 * one if tweens of long wiggly curves come out too smooth). Curves of one
 * dimension; factor outside [0, 1] extrapolates.
 */
qaws_status qaws_curve_tween(qaws_curve** out_curve, qaws_curve const* curve_a, qaws_curve const* curve_b, qaws_scalar factor,
	unsigned int sample_count);

/*
 * Blend surface (Grasshopper BlendSrf, Rhino BlendSrf): a surface from an
 * edge of surface a to an edge of surface b, G0 to G2 at each by
 * continuity. Across, each station is the blend curve of
 * qaws_curve_blend between the surfaces' cross derivatives there (one speed
 * per side, the mean distance between the edges over the mean cross speed,
 * times bulge), a Bezier of degree continuity_a + continuity_b + 1; along,
 * station_count stations (0 = 32) fitted by a cubic B-spline of half as
 * many control points (shortcut: the continuity holds at the stations and
 * within that fit between them, add a tolerance-driven refinement if
 * blends between busy edges need it). The edges run in their surfaces'
 * parameter direction; reverse_b runs b's backwards. The result's u runs
 * along the edges, v from a (0) to b (1).
 */
#define QAWS_SURFACE_EDGE_U_MIN 0u
#define QAWS_SURFACE_EDGE_U_MAX 1u
#define QAWS_SURFACE_EDGE_V_MIN 2u
#define QAWS_SURFACE_EDGE_V_MAX 3u

typedef struct qaws_surface_blend_desc
{
	qaws_surface const* surface_a;
	unsigned int edge_a;            /* QAWS_SURFACE_EDGE_* */
	unsigned int continuity_a;      /* 0 to 2 */
	qaws_scalar bulge_a;            /* 0 = 1 */
	qaws_surface const* surface_b;
	unsigned int edge_b;
	unsigned int continuity_b;
	qaws_scalar bulge_b;
	int reverse_b;
	unsigned int station_count;     /* 0 = 32, 8 to 1024 */
} qaws_surface_blend_desc;

qaws_status qaws_surface_blend(qaws_surface** out_surface, qaws_surface_blend_desc const* desc);

/*
 * Surface from a grid of points (Grasshopper Surface From Points): the
 * B-spline surface of degrees u_degree, v_degree fitted by least squares
 * (control counts 0: as many as points, the surface then through every
 * point), at chord-length parameters averaged over the grid's lines, its
 * corners and border points' ends exact. points: u_count * v_count, row
 * major, v fastest.
 */
qaws_status qaws_surface_fit_grid(qaws_surface** out_surface, qaws_vec3 const* points, unsigned int u_count, unsigned int v_count,
	unsigned int u_degree, unsigned int v_degree, unsigned int u_control_count, unsigned int v_control_count);

/*
 * Fit loft (Grasshopper Fit Loft): a surface near a sequence of 3D sections, not through them. Each section is taken at
 * samples stations of equal arc length (so their points line up by the fraction of their length) and the grid is fitted
 * as qaws_surface_fit_grid does: u along the sections, of u_degree (0: 3) and u_control_count control points (0: a
 * quarter of samples); v across them, of v_degree (0: 3, or fewer for fewer sections) and v_control_count (0: as many
 * as sections, the surface then through every section's stations). INVALID_ARGUMENT for fewer than 2 sections, a
 * missing one, samples below 4 or past 4096; DEGENERATE_CURVE for a section of no length; INVALID_CONTROL_POINT_COUNT
 * as qaws_surface_fit_grid.
 */
typedef struct qaws_surface_fit_loft_desc
{
	qaws_curve const* const* sections;  /* 3D, borrowed */
	unsigned int section_count;
	unsigned int samples;               /* stations along each section; 0: 64 */
	unsigned int u_degree, v_degree;
	unsigned int u_control_count, v_control_count;
} qaws_surface_fit_loft_desc;

qaws_status qaws_surface_fit_loft(qaws_surface** out_surface, qaws_surface_fit_loft_desc const* desc);

/*
 * Patch (Rhino Patch, Grasshopper Patch): a bicubic B-spline surface fitted to scattered points and curves (each taken
 * at curve_samples points, 0: 64), as a height field over a plane: through the points' centroid, normal desc's (zero:
 * the points' least spread), u along their widest spread in it, the surface spanning their rectangle there in
 * u_spans by v_spans spans (0: 10, at most 100). The heights minimize the mean square distance to the points plus
 * stiffness (0: 1) times a thin plate energy in units of the rectangle's size: larger stiffness, a flatter surface;
 * smaller, a closer one. The surface's (u, v) maps linearly onto the plane's rectangle. Points must lie over the plane
 * one height each (a surface that folds over its plane is out of reach); the surface is not trimmed to the curves.
 * INVALID_ARGUMENT for a missing argument, fewer than 3 points in all, a point or normal not finite, spans past 100,
 * curve_samples past 4096, a stiffness negative; DEGENERATE_CURVE for points on one line seen from the plane.
 */
typedef struct qaws_surface_fit_patch_desc
{
	qaws_vec3 const* points;
	unsigned int point_count;
	qaws_curve const* const* curves;    /* 3D, borrowed */
	unsigned int curve_count;
	unsigned int curve_samples;
	unsigned int u_spans, v_spans;
	qaws_scalar stiffness;
	qaws_vec3 normal;
} qaws_surface_fit_patch_desc;

qaws_status qaws_surface_fit_patch(qaws_surface** out_surface, qaws_surface_fit_patch_desc const* desc);

#endif /* QAWS_OPERATIONS_H */
