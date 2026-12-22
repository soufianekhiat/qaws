# qaws_outline.h: closed shapes from loose curves, laid out

Outlines of icons, cut paths and lettering come as pieces in any order, with ends that meet only roughly.
`qaws_outline_close` joins them into closed paths; `qaws_outline_place` lays shapes out in a row or along a guide curve
and unites them into one region (a `qaws_clip_result`, see [clip.md](clip.md)).

Declared for both precisions (see core.md). Thread-safe on immutable curves.

```c
typedef struct qaws_outline qaws_outline;

typedef struct qaws_outline_close_desc
{
	qaws_scalar tolerance;              /* ends this close are one point (moved to their middle); 0: 1e-9 of the curves'
	                                       extent (1e-5 in float) */
	qaws_scalar max_gap;                /* ends farther than tolerance but this close are joined by a line; 0: tolerance
	                                       (no line added) */
} qaws_outline_close_desc;

typedef struct qaws_outline_close_report
{
	unsigned int closed;                /* closed paths */
	unsigned int open;                  /* chains that do not close (kept as open paths) */
	unsigned int snapped;               /* joints whose ends were moved to their middle */
	unsigned int bridged;               /* joints closed by a line */
	unsigned int dropped;               /* pieces shorter than the tolerance, left out */
	qaws_scalar largest_snap;           /* the largest distance between two ends made one */
	qaws_scalar largest_bridge;         /* the longest line added */
} qaws_outline_close_report;

/* The curves joined end to start into paths. A piece may join at either end (it is reversed when needed); at each step
   a chain takes the nearest free end within max_gap, or closes when its own start is at least as near. A piece whose
   ends already meet is a path alone. Chains that cannot close are kept as open paths (counted in the report, never
   closed by a guess). The outline owns copies of the curves (B-splines, or NURBS when rational; ends moved where
   snapped), in the order the chains run. report and desc may be NULL. INVALID_ARGUMENT for a missing argument, a
   curve not 2D, a tolerance or gap negative or not finite */
qaws_status qaws_outline_close(qaws_outline** out_outline, qaws_outline_close_report* report, qaws_curve const* const* curves,
	unsigned int curve_count, qaws_outline_close_desc const* desc);

void qaws_outline_destroy(qaws_outline* outline);

/* Its paths, closed ones first. The views stay valid until the outline is destroyed. */
unsigned int qaws_outline_get_path_count(qaws_outline const* outline);
qaws_status qaws_outline_get_path(qaws_path_2d* out_path, qaws_outline const* outline, unsigned int index);

/* A shape: closed paths read together with a fill rule. */
typedef struct qaws_outline_shape
{
	qaws_path_2d const* paths;
	unsigned int path_count;
} qaws_outline_shape;

typedef struct qaws_outline_placement
{
	unsigned int shape;                 /* index in the shapes */
	qaws_scalar m[6];                   /* where it goes in the layout: x' = m[0] x + m[1] y + m[2], y' = m[3] x + m[4] y + m[5] */
	qaws_scalar anchor;                 /* on a guide without bend: the layout x whose point of the guide carries the shape
	                                       (its middle, for shapes set in a row) */
} qaws_outline_placement;

typedef struct qaws_outline_place_desc
{
	qaws_outline_shape const* shapes;
	unsigned int shape_count;
	qaws_outline_placement const* placements;
	unsigned int placement_count;
	qaws_fill_rule fill_rule;           /* of each shape, alone; the placed shapes are then united whatever they overlap */
	qaws_curve const* guide;            /* optional 2D curve the layout's x axis lies on: x is arc length along it, y the
	                                       distance to the left of its travel */
	qaws_scalar guide_start;            /* arc length of the layout's x = 0 */
	int bend;                           /* with a guide: 0 carries each shape whole on the guide's frame at its anchor, else
	                                       every point goes to its own place along the guide */
	qaws_scalar tolerance;              /* of the bent curves' fit and of the union; 0: 1e-6 of the layout's extent (1e-5 in
	                                       float) and the union's default */
	qaws_batch_executor const* executor;    /* optional, for the unions */
} qaws_outline_place_desc;

/* Shapes laid out and united into one region: each made simple with the fill rule, placed (once per placement; a mirrored
   one stays a filled shape), carried or bent along the guide when there is one, then all united. Past the guide's ends it
   goes on straight; a closed guide goes round. Bent curves are cubics fitted within the tolerance. The guide's tangent
   should be continuous: a bent shape is torn at a corner; one that reaches past the guide's centre of curvature folds
   over. INVALID_ARGUMENT for a missing argument, a placement of no shape, an open path, a guide not 2D or of no length, a
   number not finite. */
qaws_status qaws_outline_place(qaws_clip_result** out_result, qaws_outline_place_desc const* desc);
```

## Example: shapes round a circle

```c
/* a full circle runs counter-clockwise: reversed, what stands on its left stands outside */
qaws_curve_create_ellipse_2d(&circle, 0, 0, r, r, 0);
qaws_curve_reverse(&guide, circle);

placements[i].shape = which[i];
placements[i].m[0] = placements[i].m[4] = 1;            /* its size */
placements[i].m[2] = x[i];                              /* arc length where it starts */
placements[i].anchor = x[i] + width[i] / 2;             /* carried by its middle */

desc.shapes = shapes, desc.shape_count = shape_count;
desc.placements = placements, desc.placement_count = placement_count;
desc.fill_rule = QAWS_FILL_NON_ZERO;
desc.guide = guide;
desc.bend = 0;                                          /* 1: every point to its own place along the guide */
qaws_outline_place(&region, &desc);
```

In float the union's default tolerance is 1e-4 of the extent, as wide as a hairline: give `tolerance` for thin shapes.
