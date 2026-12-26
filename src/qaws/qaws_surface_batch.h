#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_BATCH_H_F32
#define QAWS_SURFACE_BATCH_H_F32
#define QAWS_SURFACE_BATCH_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_BATCH_H_F64
#define QAWS_SURFACE_BATCH_H_F64
#define QAWS_SURFACE_BATCH_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_BATCH_H_BODY
#undef QAWS_SURFACE_BATCH_H_BODY
#define QAWS_SURFACE_BATCH_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_surface_types.h"
#include "qaws_curve_batch.h"

/*
 * Intersections of N 3D curves with M surfaces at once.
 *
 * Curves are flattened into chord segments and surfaces into (u, v)
 * patches, each with a box inflated by its measured deviation. One grid
 * over every segment and patch gives the segment / patch pairs that may
 * meet; each is seeded by intersecting the segment with the patch's two
 * triangles and refined by Newton on S(u, v) = C(t). The cost grows with the
 * pieces and their nearby pairs, not with the curve / surface pairs.
 *
 * Tangential contacts are not reported (singular Jacobian). Thread-safe on
 * immutable curves and surfaces.
 */

typedef struct qaws_curve_surface_batch_desc
{
	qaws_curve const* const* curves;        /* 3D */
	unsigned int curve_count;
	qaws_surface const* const* surfaces;
	unsigned int surface_count;
	qaws_scalar flatness;                   /* deviation bound; 0 = 2^-9 of the scene extent */
	qaws_batch_executor const* executor;   /* optional: runs the work in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
} qaws_curve_surface_batch_desc;

/* sorted by (curve, surface, t) */
typedef struct qaws_curve_surface_batch_hit
{
	unsigned int curve;
	unsigned int surface;
	qaws_scalar t, u, v;
	qaws_vec3 position;
} qaws_curve_surface_batch_hit;

typedef struct qaws_surface_batch_stats
{
	unsigned int segment_count;     /* curve chord segments */
	unsigned int patch_count;       /* surface patches */
	unsigned int cell_count;        /* grid cells */
	unsigned int candidate_count;   /* piece pairs whose boxes overlap */
	unsigned int newton_count;      /* candidates refined */
	unsigned int hit_count;
} qaws_surface_batch_stats;

/*
 * Intersection curves of N surfaces at once.
 *
 * Every surface is flattened into patches; one grid over all patches gives
 * the patch pairs of different surfaces (and different families, when
 * `families` is given) that may meet. Their triangles are intersected, and
 * the end points of each small segment are moved onto both true surfaces
 * by a minimum-norm Newton on S_a(u1, v1) = S_b(u2, v2). The segments of
 * each surface pair are chained into polylines through end points closer
 * than a few flatness bounds.
 *
 * Tangential contacts and branches closer than the flatness bound are not
 * resolved. Thread-safe on immutable surfaces.
 */
typedef struct qaws_surface_batch_desc
{
	qaws_surface const* const* surfaces;
	unsigned int surface_count;
	unsigned int const* families;   /* optional, one id per surface */
	qaws_scalar flatness;           /* deviation bound; 0 = 2^-9 of the scene extent */
	qaws_batch_executor const* executor;   /* optional: runs the work in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
	int trims;                      /* sets only: 1 = trimmed surfaces are met only where they are kept (below) */
} qaws_surface_batch_desc;

/* points[first .. first + count - 1] of the point buffer; closed when the
   last point joins the first. Sorted by (surface_a, surface_b). */
typedef struct qaws_surface_batch_curve
{
	unsigned int surface_a;         /* surface_a < surface_b */
	unsigned int surface_b;
	unsigned int first, count;
	int closed;
} qaws_surface_batch_curve;


/*
 * Prepared surface sets: the flattening done once, for surfaces queried
 * again and again (a terrain against changing planes, curves or other
 * surfaces). A set keeps pointers to its surfaces: they must outlive it
 * and stay unchanged.
 *
 * Pair queries over a set against itself use its desc (families); against
 * another set, surface_a indexes the first set and surface_b the other.
 *
 * Trimmed surfaces count whole, their base's domain over, unless desc.trims
 * is 1: then a ray or a curve goes through what a trim took away, and a
 * closest point is one of the kept part or of its trim curves (inside the
 * base's domain; they must outlive the set too). The curves where two
 * surfaces meet are not cut at the trims either way.
 */
typedef struct qaws_surface_set qaws_surface_set;

qaws_status qaws_surface_set_create(qaws_surface_set** out_set, qaws_surface_batch_desc const* desc);
void qaws_surface_set_destroy(qaws_surface_set* set);
unsigned int qaws_surface_set_get_patch_count(qaws_surface_set const* set);

/*
 * Closest points on surfaces: for every query point, the nearest point over
 * M surfaces at once. One grid over the flattened patches is searched ring
 * by ring outward; a patch is refined while its box can beat the nearest
 * true surface point seen (patch corners, then refined points), by Newton
 * on (S - p) . S_u = (S - p) . S_v = 0 clamped to the domain, from the
 * nearest point of the patch's two triangles. The nearest wins (the lower
 * surface index on a tie). Local minima of the distance inside one patch
 * that the seed does not reach are not reported: the flatness bound keeps
 * patches close to planar.
 */
typedef struct qaws_surface_batch_closest_desc
{
	qaws_surface const* const* surfaces;
	unsigned int surface_count;
	qaws_scalar const* points;          /* point_count points of 3 scalars */
	unsigned int point_count;
	qaws_scalar max_distance;           /* 0 = no limit */
	qaws_scalar flatness;               /* 0 = 2^-9 of the extent */
	qaws_batch_executor const* executor;   /* optional: runs the work in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
} qaws_surface_batch_closest_desc;

typedef struct qaws_surface_batch_closest
{
	unsigned int surface;               /* QAWS_CURVE_BATCH_NONE: none within max_distance */
	qaws_scalar u, v;
	qaws_scalar distance;
	qaws_vec3 position;
} qaws_surface_batch_closest;

/* out_points receives point_count results; out_stats may be NULL
   (candidate_count: patches refined, hit_count: points with a surface). */
qaws_status qaws_surface_batch_find_closest(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_batch_closest_desc const* desc);

/*
 * Ray casting: the first hit of every ray o + t d (t >= 0, t <= max_t) over
 * M surfaces at once. The rays walk one grid over the flattened patches
 * cell by cell (Amanatides-Woo); a patch met is seeded by the ray against
 * its two triangles and refined by Newton on S(u, v) = o + t d; the walk
 * stops once the best hit lies before the current cell's exit. Tangential
 * grazes are not reported.
 */
typedef struct qaws_surface_ray_desc
{
	qaws_surface const* const* surfaces;
	unsigned int surface_count;
	qaws_scalar const* origins;         /* 3 scalars per ray */
	qaws_scalar const* directions;      /* 3 scalars per ray; t is in units of each */
	unsigned int ray_count;
	qaws_scalar max_t;                  /* 0 = no limit */
	qaws_scalar flatness;               /* 0 = 2^-9 of the extent */
	qaws_batch_executor const* executor;   /* optional: runs the work in parallel */
	qaws_progress const* progress;          /* optional: cancel and progress reports (qaws_progress.h) */
} qaws_surface_ray_desc;

typedef struct qaws_surface_ray_hit
{
	unsigned int surface;               /* QAWS_CURVE_BATCH_NONE: no hit */
	qaws_scalar t, u, v;
	qaws_vec3 position;
} qaws_surface_ray_hit;

qaws_status qaws_surface_set_find_closest(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* points,
	unsigned int point_count,
	qaws_scalar max_distance);
/* the same with a progress (qaws_progress.h; may be NULL): stage "query" */
qaws_status qaws_surface_set_find_closest_ex(
	qaws_surface_batch_closest* out_points,
	qaws_surface_batch_stats* out_stats,
	qaws_surface_set const* set,
	qaws_scalar const* points,
	unsigned int point_count,
	qaws_scalar max_distance,
	qaws_progress const* progress);

#endif /* QAWS_SURFACE_BATCH_H */
