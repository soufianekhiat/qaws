# qaws_skeleton.h: straight, mitered and curved skeletons

Straight and curved skeletons of a region bounded by lines and circular
arcs, by a kinetic wavefront: the boundary moves inwards, every edge at its
own speed (its weight), and the skeleton is the trace of the moving
boundary's vertices. Each edge sweeps one face; the time a point is swept
is the roof's height there. The same structure gives the inward offsets
(the wavefront at any time) and, at splice angle pi, the medial axis.

Declared for both precisions (see core.md). Thread-safe on an immutable
skeleton.

## The model, as the header states it

- **Edges** are straight lines or circular arcs.
  - A line moves parallel to itself: the straight skeleton (Aichholzer and
    Aurenhammer).
  - An arc shrinks or grows about its centre: the mitered offsets and
    skeletons of circular arc polygons (Weiss, Juttler and Aurenhammer,
    EuroCG 2018 / IJCGA 2020). Its vertices travel on conics.
- **Splices.** A reflex vertex whose edges turn tangent, or whose angle
  reaches the splice angle sigma, opens a circle that grows from its point.
  sigma = 2 pi (the default) keeps the mitered (straight) skeleton;
  sigma = pi opens every reflex vertex at once: the medial axis and the
  classical offsets.
- **Space-time form.** Over (x, y, t) a line is the plane
  n . p = d + w t (n its inward normal) and an arc the cone
  |p - m| = r -+ w t. Every event is three of these meeting at a point; the
  difference of two cones of one speed is a plane, so each event is a
  linear system and at most one quadratic (cones of different speeds: one
  quartic). The other events are two supports touching (squeeze), an arc
  whose ends meet round its circle (bubble), and a circle shrinking to its
  centre.
- **Coincident events** follow Kelly and Wonka's generalised intersection
  event (procedural extrusions, TOG 2011; twak/campskeleton): every
  wavefront vertex and edge at the event's point and time is taken at
  once. Runs of consecutive vertices there form chains, and an edge
  through the point is a chain of its own. The edges inside a chain end.
  The chains, sorted by angle round the point, are joined last edge to the
  next chain's first. Edges that meet along a stretch (a corridor of
  constant width closing all at once) collapse along it.
- **The medial axis by discs.** With one weight on every edge and sigma = pi
  no events are played (times are those of weight 1 over the weight): the
  axis is the centres of the largest discs in the region
  (Aichholzer, Aigner, Aurenhammer, Hackl, Juttler, Rabl, CAD 2009). The
  largest disc at a boundary point has a closed form against each other
  edge and cuts the region in two; discs at the edges' joints, then where
  three edges are as near, leave cells between two edges, whose discs run
  along one bisector. Shapes of even width, letters above all, where a
  moving front closes everywhere at nearly one time, are no harder than
  others, and loops may touch at points. Where that fails (the discs are
  checked against the boundary's corners) free-form curves are fitted 8
  times finer, up to 3 times, then the events are played.
- **Free-form curves past pi, by discs too.** With one weight on every edge,
  a region with free-form curves takes the same way at any sigma. The reflex corners
  that stay corners are followed first, in the order of time (as the
  motorcycles of Cheng and Vigneron, Algorithmica 2007), until they reach
  another edge's front, meet, or open a circle. Their two edges are drawn
  on as far as that, and a place past a corner counts only for discs at
  least as large as the one on the corner's path there. A reflex corner
  beside a fitted curve that turns by less than sqrt(16 tolerance / extent)
  (2.3 degrees by default) opens a circle at once, which differs from its
  miter by less than the curve tolerance; one that turns by less than 1e-5
  is smooth. Regions of lines and arcs alone play the events, and take the
  discs only when those fail.
- **Input.** The region is the paths united under the fill rule
  (`qaws_clip`), so outer boundaries run counter-clockwise and holes
  clockwise. Lines (degree 1 Beziers or B-splines, polylines) and circular
  arcs (`qaws_curve_create_arc`) are taken exactly. Any other curve
  (Beziers, NURBS, ellipses, ...) is taken as a G1 arc spline: equal-tangent
  biarcs, halved until within the curve tolerance, whose smooth joints
  carry no skeleton. The skeleton is then exact for that spline. Where two
  of them meet in a cusp and cross again beside it, closer than the union
  tells apart, the tip past the crossing is left out.
- **Weights** must be > 0. Edges of different weights always play the
  events. On free-form outlines of even width, letters above all, the
  closer the weights the nearer the events come to one another, and the more
  often they do not come out in order: the build then returns
  `QAWS_STATUS_NUMERICAL_FAILURE`, not a wrong skeleton. A circle opened at a reflex
  vertex moves at the faster of its two edges' speeds, so at sigma = pi the
  result is the weighted medial axis (each edge's distance over its
  weight). A smooth joint whose edges part (the faster drawing away) opens
  a circle at once. Consecutive collinear lines with different weights are
  ambiguous (Biedl et al., CGTA 2015); their vertex moves at the average
  speed. Arcs between circles of different speeds are Cartesian ovals:
  `qaws_skeleton_get_arc_curve` fits them with rational quadratics.

## Types

```c
typedef struct qaws_skeleton qaws_skeleton;

typedef qaws_scalar (*qaws_skeleton_weight_fn)(void* user, unsigned int path, unsigned int curve, unsigned int span);

typedef struct qaws_skeleton_desc
{
	qaws_path_2d const* paths;      /* closed paths */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_skeleton_weight_fn weight_fn;
	void* weight_user;
	qaws_scalar tolerance;
	qaws_scalar splice_angle;
	qaws_scalar curve_tolerance;
	qaws_progress progress;
} qaws_skeleton_desc;
```

`qaws_skeleton_weight_fn` returns the weight (speed) of the input edge on
span `span` of curve `curve` of path `path`; a span is a Bezier's whole
curve, a B-spline's knot span or an arc curve's segment.

| Field | Meaning | Zero |
|---|---|---|
| `paths`, `path_count` | closed paths (borrowed for the call) | |
| `fill_rule` | how the paths are united into the region | |
| `weight_fn`, `weight_user` | optional per-edge speed | every weight 1 |
| `tolerance` | events this close are one | 1e-9 of the extent (in float builds 1e-6, for the vertices' rounding, unless free-form curves are fitted) |
| `splice_angle` | sigma in [pi, 2 pi]; pi gives the medial axis | 2 pi (mitered) |
| `curve_tolerance` | free-form curves as G1 arc splines within this | 1e-4 of the extent |
| `progress` | the stage region, then per attempt (an iteration: the default tolerance retried coarser and finer) events (done of the events) and faces; cancel polled through them ([progress.md](progress.md)) | none |

```c
typedef struct qaws_skeleton_node
{
	qaws_vec2 position;
	qaws_scalar time;
} qaws_skeleton_node;
```

A node is where wavefront vertices start (the input's corners, at time 0)
or meet.

```c
typedef struct qaws_skeleton_arc
{
	unsigned int node_a, node_b;
	unsigned int face_a, face_b;
	int smooth;
	int boundary;
} qaws_skeleton_arc;
```

An arc is one wavefront vertex's path from `node_a` to `node_b` (a
segment, or a conic between curved edges), between the faces of its two
edges (`face_a`, `face_b`); or a collapse along coincident edges.

- `smooth`: the path of a vertex where the edges meet tangentially (part
  of the faces' boundaries, not of the skeleton proper).
- `boundary`: an end on the input (time 0).
- The arcs with neither flag are the pure skeleton, clear of the boundary.

```c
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
```

A face is the part of the region one support sweeps. The input's edges
come first, then the circles opened by splices (their faces start at the
spliced vertex).

| Field | Meaning |
|---|---|
| `nodes`, `node_count` | the boundary: from node 0 to node 1 along the edge, then through the skeleton back to node 0 (counter-clockwise); owned by the skeleton |
| `edge` | the input edge, owned by the skeleton; NULL for a splice |
| `path`, `curve`, `span` | the input edge's source |
| `weight` | the support's speed |
| `circle` | non-zero: the support is a circle, else a line |
| `normal`, `offset` | a line support: n . p = offset, n the inward normal, moving at `weight` |
| `center`, `radius`, `side` | a circle support: centre, radius at time 0, `side` +1 when it shrinks |

## Functions

### qaws_skeleton_create, qaws_skeleton_destroy

```c
qaws_status qaws_skeleton_create(qaws_skeleton** out_skeleton, qaws_skeleton_desc const* desc);
void qaws_skeleton_destroy(qaws_skeleton* skeleton);
```

Builds the skeleton; `*out_skeleton` is owned by the caller and freed with
`qaws_skeleton_destroy` (NULL accepted), which also frees the faces'
`edge` curves and node arrays.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`desc` or `out_skeleton`, paths counted but NULL, a `splice_angle` outside
[pi, 2 pi] (0 aside), or a weight that is not > 0;
`QAWS_STATUS_NUMERICAL_FAILURE` when the run fails its checks (a loop that
never closes, events that keep remaking one another, faces that do not
close up or are inside out) after the retries; `QAWS_STATUS_CANCELLED` (no skeleton);
`QAWS_STATUS_ALLOCATION_FAILURE`; statuses of the region's union.

### Nodes, arcs, faces

```c
unsigned int qaws_skeleton_get_node_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_node(qaws_skeleton_node* out_node, qaws_skeleton const* skeleton, unsigned int index);
unsigned int qaws_skeleton_get_arc_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_arc(qaws_skeleton_arc* out_arc, qaws_skeleton const* skeleton, unsigned int index);
unsigned int qaws_skeleton_get_face_count(qaws_skeleton const* skeleton);
qaws_status qaws_skeleton_get_face(qaws_skeleton_face* out_face, qaws_skeleton const* skeleton, unsigned int index);
```

Counts are 0 for a NULL skeleton. The getters copy the item into the
caller's struct; pointers inside a face point into the skeleton and live
until it is destroyed. `QAWS_STATUS_INVALID_ARGUMENT` for a NULL argument
or an index out of range.

### qaws_skeleton_evaluate_arc, qaws_skeleton_get_arc_curve

```c
qaws_status qaws_skeleton_evaluate_arc(qaws_vec2* out_point, qaws_scalar* out_time, qaws_skeleton const* skeleton,
	unsigned int index, qaws_scalar u);
qaws_status qaws_skeleton_get_arc_curve(qaws_curve** out_curve, qaws_skeleton const* skeleton, unsigned int index);
```

- `evaluate_arc`: the point of arc `index` at u in [0, 1] (node_a to
  node_b), exactly, and the time it is swept (`out_time` may be NULL).
- `get_arc_curve`: the arc as a new curve, owned by the caller and freed
  with `qaws_curve_destroy`: a line, a circular arc, or a degree 2 rational
  NURBS (the exact conic, in pieces when it turns far; for Cartesian ovals
  a fit of rational quadratics).
- `QAWS_STATUS_INVALID_ARGUMENT` for a NULL skeleton or output, or an index
  out of range.

### qaws_skeleton_get_max_time

```c
qaws_scalar qaws_skeleton_get_max_time(qaws_skeleton const* skeleton);
```

The time the region is swept out (the roof's top); 0 for a NULL skeleton.

### qaws_skeleton_offset

```c
qaws_status qaws_skeleton_offset(qaws_clip_result** out_result, qaws_skeleton const* skeleton, qaws_scalar time,
	qaws_progress const* progress);
```

The wavefront at time t >= 0: the inward offset by t, mitered or round by
the splice angle, weighted. Its loops of lines and arcs (outer
counter-clockwise, holes clockwise) come as a new `qaws_clip_result`, freed
with `qaws_clip_result_destroy`; empty past the max time. A skeleton built by
discs (above) gives it straight from its arcs; the others rerun the events
up to t.

`progress` (NULL: none): one stage, events (done of the events up to t),
cancel polled through it: `QAWS_STATUS_CANCELLED`, no result.
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL skeleton or output, or a negative
(or NaN) time.

## Example

```c
qaws_skeleton_desc d = { paths, path_count, QAWS_FILL_NON_ZERO };
d.weight_fn = speed; d.weight_user = user;   /* optional: weighted */
d.splice_angle = 3.14159265358979;           /* optional: the medial axis */
qaws_skeleton* s;
qaws_skeleton_create(&s, &d);

qaws_skeleton_get_node(&node, s, i);         /* position and time */
qaws_skeleton_get_arc(&arc, s, i);           /* node_a to node_b, faces, smooth, boundary */
qaws_skeleton_evaluate_arc(&p, &t, s, i, u); /* exact point and time along it */
qaws_skeleton_get_arc_curve(&curve, s, i);   /* a line, a circular arc, or the exact conic */
qaws_skeleton_get_face(&face, s, i);         /* the edge, then the skeleton back; its support */
qaws_skeleton_get_max_time(s);               /* the roof's top */
qaws_skeleton_offset(&result, s, t, NULL);   /* the wavefront at time t */
qaws_skeleton_destroy(s);
```

## Implementation notes

- **Free-form fit.** Each span is fitted with an equal-tangent biarc,
  halved until within `curve_tolerance`; consecutive arcs on one circle
  merge. Where curvature peaks (a petal's tip), the spline's
  piecewise-constant curvature ends the branch in a short segment between
  the centres of adjacent arcs, instead of at one centre of curvature.
- **Corners.** A corner between two lines, or between two supports that
  stay tangent (a smooth joint), moves at a constant velocity. Any other
  corner is one of the two crossings of its supports (its branch), moving
  on a conic. Quartic events take their real roots by bisection between
  their derivative's.
- **Events** are kept in a heap by time. Edge, split and vertex events,
  and any number of them coinciding, are all the generalised intersection
  event.
- **Near tangencies.** Positions near a tangency move like a square root of
  time, so a corner with a circle among its supports counts as at an
  event's point only when its own crossing is the nearer one; events among
  circles within the tolerances of one another are one event (near-double
  roots good to half the digits); a loop an event leaves enclosing nothing
  is a sliver closed at once, its two faces meeting along it.
- **Faces.** Each support's arcs are walked from its edge's end back to its
  start, turning so the face stays on the left. A face is entered along a
  smooth path (a slit) and left back along it. A circle opened and closed
  at one instant (in a sliver) has an empty face: its one node.
- **Precision.** Arithmetic is in double precision throughout. In float
  builds each input edge is first made exact in double (a line through its
  start and the next edge's; an arc's centre moved onto the bisector of
  its ends), so the meetings at the vertices are exact.
- **Checks and retries.** With the default tolerance, a failed run is
  redone with the tolerance 8 times finer, 8 times coarser, then 64 times
  finer (in float builds: 8 times coarser, then the double default and 8
  times finer still). An explicit `tolerance` is run once.
- **Cost.** A splitting corner keeps its 8 earliest meetings with the live
  supports and queues one at a time; touchings likewise. An event finds
  the corners and edges at its point through a grid. Collecting a
  splitting corner's meetings, and a new circle's touchings, still scans
  the supports, so those parts stay quadratic. A random star-shaped
  polygon with spiky sides takes 4 ms with 256 vertices, 25 ms with 1,024,
  0.28 s with 4,096 and 1.0 s with 8,192 (mitered); its medial axis takes
  7 ms, 59 ms, 0.58 s and 2.7 s.
- **Robustness.** 1,000 random unions of grid rectangles (almost all
  events degenerate) all tile their regions; random star-shaped polygons
  build from 48 to 8,192 vertices (685 tried). Random star-shaped regions
  of bulging arcs, with or without a round hole, 400 at each sigma: all
  800 runs complete and tile their regions, arcs on their supports to
  within 3e-6 of the size. In float builds 793 of the 800 build, each
  tiling its region.

## Tests

Test 99 (`tests/99_skeleton.c`) runs in f64 and f32.

- **Polygons**, each checked for distance (both ends of every arc at
  weighted distance w t from both faces' edges), tiling (the faces' areas
  sum to the region's) and wavefront (at five times, the wavefront's area
  equals the faces' unswept parts). Closed forms: the square and the
  3 x 1 rectangle, regular polygons (one centre node at the inradius), a
  square with a centred square hole, a weighted rectangle. Shapes: an L, a
  comb, a plus, a floor plan, an orthogonal spiral, stars, random
  star-shaped polygons with holes, unions of grid rectangles.
- **Curved**: supports (arcs sampled with `qaws_skeleton_evaluate_arc`
  lie on both faces' supports), medial axis (at sigma = pi every point off
  the smooth paths is at distance t from the input), tiling, and the
  wavefront against the round inward offset (`qaws_offset_execute`,
  round joins). Shapes: a disc, a stadium, a rounded rectangle, a half
  disc, a lens, a disc with an off-centre hole, a square with a round bite
  or bump, the medial axes of an L, a comb and a star, and weighted cases.
- **Random curved regions** (double builds), 40 at each sigma: all build,
  tile their regions, and their arcs lie on their supports to 1e-5 of the
  size.
- **Weighted free-form**, at both sigma: a T, a cross, a bean and a ring
  with one weight, a weight that changes from edge to edge, and one per
  loop (float builds: the ring with one weight only).
- **Free-form**, at both sigma: an ellipse (NURBS), an ellipse with a round
  hole, and a blob of four cubics; at sigma = pi every skeleton point is
  within twice the fit tolerance of its time, against the true curves. At
  2 pi also strokes of even width with round ends, a square hole in a round
  shape, and rings of quadratics crossed by bars, as letters are.
- **Progress**: a 300-corner polygon's skeleton and wavefront as without
  progress.
