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

#endif /* QAWS_OPERATIONS_H */
