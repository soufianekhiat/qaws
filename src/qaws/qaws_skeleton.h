#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SKELETON_H_F32
#define QAWS_SKELETON_H_F32
#define QAWS_SKELETON_H_BODY
#endif
#else
#ifndef QAWS_SKELETON_H_F64
#define QAWS_SKELETON_H_F64
#define QAWS_SKELETON_H_BODY
#endif
#endif
#ifdef QAWS_SKELETON_H_BODY
#undef QAWS_SKELETON_H_BODY
#define QAWS_SKELETON_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_path.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"
#include "qaws_progress.h"

/*
 * Straight and curved skeletons of a region: the boundary moves inwards,
 * every edge at its own speed (its weight), and the skeleton is the trace of
 * the moving boundary's vertices. Each edge sweeps one face; the time a
 * point is swept is the roof's height there.
 *
 * Edges are straight lines or circular arcs. A line moves parallel to
 * itself (the straight skeleton, Aichholzer and Aurenhammer). An arc
 * shrinks or grows about its centre (the mitered offsets and skeletons of
 * circular arc polygons, Weiss, Juttler and Aurenhammer, EuroCG 2018 /
 * IJCGA 2020): its vertices travel on conics. A reflex vertex whose edges
 * turn tangent, or whose angle reaches the splice angle sigma, opens a
 * circle that grows from its point. sigma = 2 pi (the default) keeps the
 * mitered (straight) skeleton; sigma = pi opens every reflex vertex at
 * once: the medial axis and the classical offsets.
 *
 * Space-time form: over (x, y, t) a line is the plane n . p = d + w t (n its
 * inward normal) and an arc the cone |p - m| = r -+ w t. Every event is three
 * of these meeting at a point; the difference of two cones of one speed is a
 * plane, so each is a linear system and at most one quadratic (cones of
 * different speeds: one quartic). Two supports touching
 * (squeeze), an arc whose ends meet round its circle (bubble) and a circle
 * shrinking to its centre are the other events.
 *
 * Coincident events follow Kelly and Wonka's generalised intersection event
 * (procedural extrusions, TOG 2011; twak/campskeleton): every wavefront
 * vertex and edge at the event's point and time is taken at once. Runs of
 * consecutive vertices there form chains, and an edge through the point is
 * a chain of its own. The edges inside a chain end. The chains, sorted by
 * angle round the point, are joined last edge to the next chain's first.
 * Edges that meet along a stretch (a corridor of constant width closing all
 * at once) collapse along it.
 *
 * The medial axis with one weight on every edge (sigma = pi) needs no
 * events (times are those of weight 1 over the weight): it is
 * the centres of the largest discs in the region (Aichholzer, Aigner,
 * Aurenhammer, Hackl, Juttler, Rabl, CAD 2009). The largest disc at a
 * boundary point has a closed form against each other edge and cuts the
 * region in two; discs at the edges' joints, then where three edges are as
 * near, leave cells between two edges, whose discs run along one bisector.
 * Shapes of even width, letters above all, where a moving front closes
 * everywhere at nearly one time, are no harder than others. Loops may touch
 * at points. Its offsets are read off its arcs. Where that fails (the discs
 * are checked against the boundary's corners) free-form curves are fitted
 * 8 times finer, up to 3 times, then the events are played.
 *
 * Past pi a region with free-form curves (one weight) takes the same
 * way. The reflex corners that stay corners are followed first, in the
 * order of time (as the motorcycles of Cheng and Vigneron, Algorithmica
 * 2007), until they reach another edge's front, meet, or open a circle;
 * their two edges are drawn on as far as that, and a place past a corner
 * counts only for discs at least as large as the one on the corner's path
 * there. A reflex corner beside a fitted curve that turns by less than
 * sqrt(16 tolerance / extent) opens a circle at once: within the curve
 * tolerance of its miter. Regions of lines and arcs alone play the events,
 * and take the discs only when those fail.
 *
 * The region is the paths united under the fill rule (qaws_clip), so outer
 * boundaries run counter-clockwise and holes clockwise. Lines (degree 1
 * Beziers or B-splines, polylines) and circular arcs (qaws_curve_create_arc)
 * are taken exactly; any other curve (Beziers, NURBS, ellipses, ...) as a G1
 * arc spline: equal-tangent biarcs, halved until within the curve tolerance,
 * whose smooth joints carry no skeleton. The skeleton is then exact for
 * that spline. (Where two of them meet in a cusp and cross again beside it,
 * closer than the union tells apart, the tip past the crossing is left out.)
 * Weights must be > 0. Edges of different weights always play the events:
 * on free-form outlines of even width, the closer the weights the nearer the
 * events come to one another, and the more often they do not come out in
 * order (QAWS_STATUS_NUMERICAL_FAILURE). A circle opened at a
 * reflex vertex moves at the faster of its two edges' speeds, so at sigma =
 * pi the result is the weighted medial axis (each edge's distance over its
 * weight); a smooth joint whose edges part (the faster drawing away) opens
 * one at once. Consecutive collinear lines with different weights are
 * ambiguous (Biedl et al., CGTA 2015), and their vertex moves at the
 * average speed. Arcs between circles of different speeds are Cartesian
 * ovals: qaws_skeleton_get_arc_curve fits them with rational quadratics.
 *
 * Thread-safe on an immutable skeleton.
 */

typedef struct qaws_skeleton qaws_skeleton;

/* The weight (speed) of the input edge on span `span` of curve `curve` of
   path `path`; a span is a Bezier's whole curve, a B-spline's knot span or an
   arc curve's segment. */
typedef qaws_scalar (*qaws_skeleton_weight_fn)(void* user, unsigned int path, unsigned int curve, unsigned int span);

typedef struct qaws_skeleton_desc
{
	qaws_path_2d const* paths;      /* closed paths */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_skeleton_weight_fn weight_fn;   /* optional: NULL = every weight 1 */
	void* weight_user;
	qaws_scalar tolerance;          /* events this close are one; 0 = 1e-9 of the extent (in float 1e-6, for the vertices' rounding, unless free-form curves are fitted) */
	qaws_scalar splice_angle;       /* sigma in [pi, 2 pi]; 0 = 2 pi (mitered); pi: the medial axis */
	qaws_scalar curve_tolerance;    /* free-form curves as G1 arc splines within this; 0 = 1e-4 of the extent */
	qaws_progress progress;       /* (qaws_progress.h) the stage "region", then per attempt (an iteration: the
	                                   default tolerance retried coarser and finer) "events" (done of the events)
	                                   and "faces", cancel polled through them: QAWS_STATUS_CANCELLED, no skeleton */
} qaws_skeleton_desc;

/* A skeleton node: where wavefront vertices start (the input's corners, at
   time 0) or meet. */
typedef struct qaws_skeleton_node
{
	qaws_vec2 position;
	qaws_scalar time;
} qaws_skeleton_node;

/* A skeleton arc: one wavefront vertex's path from node_a to node_b (a
   segment, or a conic between curved edges), between the faces of its two
   edges; or a collapse along coincident edges. smooth: the path of a
   vertex where the edges meet tangentially (part of the faces' boundaries,
   not of the skeleton proper). boundary: an end on the input (time 0); the
   arcs with neither flag are the pure skeleton, clear of the boundary. */
typedef struct qaws_skeleton_arc
{
	unsigned int node_a, node_b;
	unsigned int face_a, face_b;
	int smooth;
	int boundary;
} qaws_skeleton_arc;

/* A face: the part of the region one support sweeps. The input's edges come
   first, then the circles opened by splices (their faces start at the
   spliced vertex). The boundary runs from node 0 to node 1 along the edge,
   then through the skeleton back to node 0 (counter-clockwise). The
   support: a line n . p = offset (n the inward normal) moving at weight,
   or a circle (center, radius at time 0, side +1 when it shrinks). */
typedef struct qaws_skeleton_face
{
	unsigned int const* nodes;
	unsigned int node_count;
	qaws_curve const* edge;         /* the input edge, owned by the skeleton; NULL for a splice */
	unsigned int path, curve, span; /* the input edge's source */
	qaws_scalar weight;
	int circle;
	qaws_vec2 normal;
	qaws_scalar offset;
	qaws_vec2 center;
	qaws_scalar radius;
	int side;
} qaws_skeleton_face;

qaws_status qaws_skeleton_create(qaws_skeleton** out_skeleton, qaws_skeleton_desc const* desc);
void qaws_skeleton_destroy(qaws_skeleton* skeleton);

unsigned int qaws_skeleton_get_node_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_node(qaws_skeleton_node* out_node, qaws_skeleton const* skeleton, unsigned int index);
unsigned int qaws_skeleton_get_arc_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_arc(qaws_skeleton_arc* out_arc, qaws_skeleton const* skeleton, unsigned int index);
unsigned int qaws_skeleton_get_face_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_face(qaws_skeleton_face* out_face, qaws_skeleton const* skeleton, unsigned int index);

/* The point of an arc at u in [0, 1] (node_a to node_b), exactly, and the
   time it is swept. */
qaws_status qaws_skeleton_evaluate_arc(qaws_vec2* out_point, qaws_scalar* out_time, qaws_skeleton const* skeleton,
	unsigned int index, qaws_scalar u);

/* The arc as a new curve (destroy it): a line, a circular arc, or a degree
   2 rational NURBS (the exact conic, in pieces when it turns far). */
qaws_status qaws_skeleton_get_arc_curve(qaws_curve** out_curve, qaws_skeleton const* skeleton, unsigned int index);

/* The time the region is swept out (the roof's top). */
qaws_scalar qaws_skeleton_get_max_time(qaws_skeleton const* skeleton);

/* The wavefront at time t >= 0 (the inward offset by t, mitered or round
   by the splice angle, weighted): its loops of lines and arcs, outer
   counter-clockwise, holes clockwise, as a qaws_clip result. Empty past
   the max time. progress (qaws_progress.h, NULL: none): one stage "events" (done of the events up to t), cancel
   polled through it: QAWS_STATUS_CANCELLED, no result. */
qaws_status qaws_skeleton_offset(qaws_clip_result** out_result, qaws_skeleton const* skeleton, qaws_scalar time,
	qaws_progress const* progress);

/*
 * Roofs (hip roofs over a footprint, Blender's and Houdini's roof tools,
 * PolyExpand2D's sloped surface): the region's straight skeleton lifted,
 * each point at height slope * the time the boundary sweeps it, so every
 * edge's face is a roof plane rising at slope / its weight. height_limit > 0
 * cuts the roof there: each face's part below kept sloped, its part above
 * laid flat at the limit (the flat top as one piece per face, coplanar).
 * The faces are planar polygons, counter-clockwise seen from above; lines
 * only (UNSUPPORTED_OPERATION for a region with arcs or free-form curves).
 * shortcut: no gables (an edge of weight 0 stays a wall, the skeleton
 * needs weights > 0), add the zero-weight event if gables are wanted;
 * a face the cut leaves in two pieces comes out as one polygon joined
 * along the cut.
 */
typedef struct qaws_roof_desc
{
	qaws_path_2d const* paths;      /* closed paths, lines (polylines, degree 1 curves) */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_skeleton_weight_fn weight_fn;   /* optional: NULL = every weight 1 */
	void* weight_user;
	qaws_scalar slope;              /* rise per run for weight 1; 0 = 1 (45 degrees) */
	qaws_scalar height_limit;       /* 0 = none */
	qaws_scalar tolerance;          /* the skeleton's (0 = its default) */
} qaws_roof_desc;

typedef struct qaws_roof
{
	qaws_scalar* positions;         /* 3 per vertex (x, y, height) */
	unsigned int vertex_count;
	unsigned int* face_vertices;    /* each face's vertices in turn */
	unsigned int* face_sizes;
	unsigned int* face_edges;       /* per face the skeleton face (input edge) it comes from */
	int* face_flat;                 /* per face 1 on the flat top */
	unsigned int face_count;
} qaws_roof;

qaws_status qaws_roof_create(qaws_roof** out_roof, qaws_roof_desc const* desc);
void qaws_roof_destroy(qaws_roof* roof);

/*
 * Lots (Houdini Labs Lot Subdivision, its oriented bounding box and longest
 * edge modes): the region cut in two again and again, each part across its
 * long axis, until a part is under twice min_area or max_iterations cuts
 * deep. The axis is the long side of the part's minimal-area bounding
 * rectangle (or with longest_edge its longest outer edge); the cut sits at
 * the middle of the part's extent along it, moved by irregularity (0 to 1:
 * up to a quarter of the extent either way, from seed). A cut that leaves a
 * piece under min_area is not made (that part is a lot), so every lot is at
 * least min_area unless the region's part was smaller. A cut that splits a
 * concave part in more than two gives each piece as a part. Lines only
 * (UNSUPPORTED_OPERATION for a region with arcs or free-form curves).
 */
typedef struct qaws_lots_desc
{
	qaws_path_2d const* paths;      /* closed paths of lines */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_scalar min_area;           /* > 0, or 0 with max_iterations > 0 */
	unsigned int max_iterations;    /* cuts deep; 0 = 32 */
	qaws_scalar irregularity;       /* 0 to 1 */
	unsigned int seed;
	int longest_edge;               /* 1: the axis along the longest edge, else the minimal bounding rectangle */
} qaws_lots_desc;

typedef struct qaws_lots
{
	qaws_scalar* positions;         /* 2 per corner, loop after loop */
	unsigned int* loop_sizes;
	unsigned int* loop_lots;        /* per loop its lot: its outer loop (counter-clockwise) first, then its holes (clockwise) */
	unsigned int loop_count;
	unsigned int lot_count;
} qaws_lots;

qaws_status qaws_lots_create(qaws_lots** out_lots, qaws_lots_desc const* desc);
void qaws_lots_destroy(qaws_lots* lots);

#endif /* QAWS_SKELETON_H */
