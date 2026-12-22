# qaws_outline.h: closed shapes from loose curves, laid out, thicker or thinner, their centerlines, and strokes

Outlines of icons, cut paths and lettering come as pieces in any order, with ends that meet only roughly.
`qaws_outline_close` joins them into closed paths; `qaws_outline_place` lays shapes out in a row or along a guide curve
and unites them into one region (a `qaws_clip_result`, see [clip.md](clip.md)). `qaws_outline_centerline_create` finds the
curves that run down the middle of a shape's strokes, with the half width along them. `qaws_outline_embolden` makes the
strokes thicker or thinner. `qaws_outline_stroke` draws paths with a pen, solid or in dashes.
`qaws_outline_bands` prepares a region for finding how much of each pixel it covers.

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
	qaws_scalar anchor;                 /* carried on a guide: the layout x whose point of the guide carries the shape
	                                       (its middle, for shapes set in a row) */
} qaws_outline_placement;

/* how a shape follows the guide */
#ifndef QAWS_ENUM_QAWS_OUTLINE_PLACE_MODE
#define QAWS_ENUM_QAWS_OUTLINE_PLACE_MODE
typedef enum qaws_outline_place_mode
{
	QAWS_OUTLINE_CARRY = 0,             /* whole, on the guide's frame at its anchor */
	QAWS_OUTLINE_MORPH,                 /* every point at its own place along the guide, whatever that does to the shape: where
	                                       the guide turns fast it stretches outside the turn and squeezes inside it */
	QAWS_OUTLINE_ARAP                   /* toward its morphed place, as rigid as possible: it leans and flexes with the guide,
	                                       its strokes keeping their widths */
} qaws_outline_place_mode;
#endif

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
	qaws_outline_place_mode mode;       /* with a guide */
	qaws_scalar stiffness;              /* ARAP: 0 is 1; larger is closer to carried, smaller to morphed */
	qaws_scalar tolerance;              /* of the deformed curves' fit and of the union; 0: 1e-6 of the layout's extent (1e-5
	                                       in float) and the union's default */
	qaws_batch_executor const* executor;    /* optional, for the unions */
} qaws_outline_place_desc;

/* Shapes laid out and united into one region: each made simple with the fill rule, placed (once per placement; a mirrored
   one stays a filled shape), then carried, morphed or moved as rigidly as possible along the guide when there is one, and
   all united. Past the guide's ends it goes on straight; a closed guide goes round. Deformed curves are cubics fitted
   within the tolerance. A morphed shape reaching past the guide's centre of curvature folds over; across a corner of the
   guide it is joined straight. ARAP meshes each placed shape (elements about a 24th of its size) and minimizes the sum
   over its triangles of their distance to a rotation (Liu et al. 2008) with a pull to the morphed place. INVALID_ARGUMENT
   for a missing argument, a placement of no shape, an open path, a guide not 2D or of no length, a negative stiffness, a
   number not finite. */
qaws_status qaws_outline_place(qaws_clip_result** out_result, qaws_outline_place_desc const* desc);

/*
 * The centerline of a region: the points with two nearest boundary points, each with its distance to them (the medial
 * axis), as smooth curves between ends and forks. Branches into corners and small bumps are pruned.
 *
 * The boundary is sampled as densely as the region is narrow and triangulated (constrained Delaunay); the triangles'
 * neighbours give the axis's shape, and each of its points is then put where the two boundary curves themselves are
 * equally far, the curves between them within the tolerance. Where four sides and more are almost equally far (the middle
 * of a jagged blob), forks may join in another order than the true axis's, off by a few hundredths of the radius there.
 */
typedef struct qaws_outline_centerline qaws_outline_centerline;

typedef struct qaws_outline_centerline_desc
{
	qaws_path_2d const* paths;          /* closed paths */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_scalar prune;                  /* an end branch goes while the boundary round it is longer than its chord by less than
	                                       this times the radius there; 0: 1, which drops corners wider than about 75 degrees
	                                       and keeps tapers and stroke ends. Larger drops serifs and short strokes */
	qaws_scalar tolerance;              /* of the curves and radii between the points; 0: 1e-5 of the extent */
} qaws_outline_centerline_desc;

typedef struct qaws_outline_centerline_curve
{
	qaws_curve const* curve;            /* 3D: x, y and the radius (distance to the boundary) as z; owned by the centerline */
	unsigned int start, end;            /* its nodes: curves that meet share them */
	int closed;                         /* a loop with no fork: start and end are one node */
	                                    /* (a dot, all of whose branches are pruned, is a curve of one point: its middle and
	                                       radius; start and end are one node, not closed) */
} qaws_outline_centerline_curve;

/* A region too thin to hold any point off its boundary has no curves. INVALID_ARGUMENT for a missing argument, an open
   path, a negative or not finite setting. */
qaws_status qaws_outline_centerline_create(qaws_outline_centerline** out_centerline, qaws_outline_centerline_desc const* desc);
void qaws_outline_centerline_destroy(qaws_outline_centerline* centerline);
unsigned int qaws_outline_centerline_get_curve_count(qaws_outline_centerline const* centerline);
qaws_status qaws_outline_centerline_get_curve(qaws_outline_centerline_curve* out_curve, qaws_outline_centerline const* centerline, unsigned int index);
unsigned int qaws_outline_centerline_get_node_count(qaws_outline_centerline const* centerline);

/* thicker or thinner: every side moved out (positive) or in (negative) by dx across and dy up, as an ellipse of those half
   axes rolled along the boundary would */
typedef struct qaws_outline_embolden_desc
{
	qaws_path_2d const* paths;          /* closed paths */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_scalar dx, dy;                 /* not of opposite signs (call twice for that: thicker first keeps more). With one 0
	                                       every point slides along the other axis only; else the least counts as at least a
	                                       64th of the other */
	qaws_join_type join_type;           /* at the corners that open up, as qaws_offset's (a round one is the ellipse's arc);
	                                       not used with dx or dy 0, where corners slide as they are */
	qaws_scalar miter_limit;            /* as qaws_offset's; 0: 2 */
	qaws_scalar min_width;              /* thinning keeps strokes at least this wide, or as wide as they are when narrower: one
	                                       that would come out thinner is this wide round its centerline instead. 0: strokes
	                                       may vanish */
	qaws_scalar tolerance;              /* of the moved curves and of the unions; 0: 1e-6 of the extent (1e-5 in float) and
	                                       the unions' default */
	qaws_batch_executor const* executor;    /* optional, for the unions */
} qaws_outline_embolden_desc;

/* The region of the paths, thicker or thinner. A stroke held at min_width ends in a half circle and still draws back at
   its ends; corners sharper than about 29 degrees count as strokes, wider ones draw back as they do without min_width.
   out_held (optional): the stretches of centerline held. INVALID_ARGUMENT for a missing argument, an open path, dx and dy
   of opposite signs, a negative width, limit or tolerance, a number not finite. */
qaws_status qaws_outline_embolden(qaws_clip_result** out_result, unsigned int* out_held, qaws_outline_embolden_desc const* desc);

/* how a stroke or a dash ends */
typedef enum qaws_outline_cap
{
	QAWS_OUTLINE_CAP_BUTT = 0,          /* cut square at its end */
	QAWS_OUTLINE_CAP_SQUARE,            /* half the width further, cut square */
	QAWS_OUTLINE_CAP_ROUND              /* a half circle */
} qaws_outline_cap;

/*
 * Lines drawn with a pen: the region a stroke of some width covers along paths.
 */
typedef struct qaws_outline_stroke_desc
{
	qaws_path_2d const* paths;          /* open or closed, each of 2D curves, or of 3D ones that carry half their width as z
	                                       (a centerline's curves), running on from one curve to the next */
	unsigned int path_count;
	qaws_scalar width;                  /* of the 2D ones, from side to side */
	qaws_outline_cap cap;               /* of open paths and dashes; paths of 3D curves have round caps and joins */
	qaws_join_type join_type;           /* at corners */
	qaws_scalar miter_limit;            /* as qaws_offset's; 0: 2 */
	qaws_scalar const* dashes;          /* optional: lengths drawn and skipped in turn along each path, over and over (an odd
	                                       count: drawn and skipped trade places every time round), caps not counted */
	unsigned int dash_count;
	qaws_scalar dash_offset;            /* the place in the pattern where each path starts */
	qaws_scalar tolerance;              /* of the sides' curves; 0: 1e-6 of the paths' extent (1e-5 in float) */
	qaws_batch_executor const* executor;    /* optional, for the unions */
} qaws_outline_stroke_desc;

/* The strokes' region, all united: where the path turns tighter than half its width, at its cusps and where strokes cross
   it is still what the pen covers, each place once. A dash that crosses a closed path's start is one dash. A dash of no
   length, and a path of no length, is a dot: a circle with round caps, a square along the path with square ones, nothing
   with butt ones. INVALID_ARGUMENT for a missing argument, a path mixing 2D and 3D curves, a width not positive for 2D
   curves, a negative setting or dash, dashes that are all 0, more than a million dashes on a path, a number not finite. */
qaws_status qaws_outline_stroke(qaws_clip_result** out_result, qaws_outline_stroke_desc const* desc);

typedef struct qaws_outline_bands qaws_outline_bands;

typedef struct qaws_outline_bands_desc
{
	qaws_path_2d const* paths;          /* closed, a clean region's (qaws_clip_result_get_path): outer ones and holes turn
	                                       opposite ways and none overlap */
	unsigned int path_count;
	unsigned int max_bands;             /* each way; 0: 64, 4096 at most */
	qaws_scalar tolerance;              /* of the quadratics; 0: 1e-5 of the region's extent */
} qaws_outline_bands_desc;

typedef struct qaws_outline_bands_view
{
	qaws_scalar const* curves;          /* 6 per curve: start, control point, end; each path's follow one another */
	unsigned int const* band_first;     /* band i's curves are band_curves[band_first[i] .. band_first[i + 1]): the
	                                       horizontal bands from the lowest up, then the vertical ones from left to right */
	unsigned int const* band_curves;    /* in each band the curves reaching farthest right (up, in vertical ones) come first */
	unsigned int curve_count, horizontal_count, vertical_count;
	qaws_vec2 min_point, max_point;     /* the region's box, cut into bands of one height and of one width */
} qaws_outline_bands_view;

/* The bands' counts are the fewest whose longest band is within an eighth of the shortest longest one. INVALID_ARGUMENT
   for a missing argument, an open path, a curve not 2D, a negative tolerance, too many bands, a number not finite. */
qaws_status qaws_outline_bands_create(qaws_outline_bands** out_bands, qaws_outline_bands_desc const* desc);

void qaws_outline_bands_destroy(qaws_outline_bands* bands);

/* the arrays, held by the bands */
qaws_status qaws_outline_bands_get_view(qaws_outline_bands_view* out_view, qaws_outline_bands const* bands);

/* The share of a pixel round each point that the region covers, estimated as a shader does from where the horizontal and
   the vertical line through the point cross the boundary (Lengyel's root classification): exact for a straight edge along
   an axis, off by some hundredths on slanted ones and by up to a few tenths at corners and features thinner than the
   pixel. pixel: its width and height. */
qaws_status qaws_outline_bands_estimate_coverage(qaws_scalar* out_coverage, qaws_outline_bands const* bands, qaws_vec2 const* points,
	unsigned int point_count, qaws_vec2 pixel);

/* the same, exact but for rounding: the area of the region (of its quadratics) in the pixel over the pixel's */
qaws_status qaws_outline_bands_compute_coverage(qaws_scalar* out_coverage, qaws_outline_bands const* bands, qaws_vec2 const* points,
	unsigned int point_count, qaws_vec2 pixel);
```

## The three ways along a guide

- `QAWS_OUTLINE_CARRY`: each shape whole, turned with the guide at its anchor. Its outline is exact; in a tight turn
  neighbours meet or part.
- `QAWS_OUTLINE_MORPH`: every point at its own place along the guide, whatever that does to the shape. In a tight turn it
  stretches outside and squeezes inside; stems fan out.
- `QAWS_OUTLINE_ARAP`: between the two. The shape leans and flexes toward its morphed place and keeps its strokes' widths;
  `stiffness` sets how much. The slowest: a mesh and a solve per placement (tens of milliseconds for a letter).

## Thicker, thinner

`qaws_outline_embolden` moves both sides of every stroke: a stem gets `2 dx` wider, a bar `2 dy` taller. The usual ways
to set it:

- `dx = dy`: an even weight change, the same as `qaws_offset` by that distance.
- `dx > dy`: stems gain more than bars, which keeps a small shape's openings.
- `dy = 0`: only widths change; heights stay as they are to the last digit.

Thinning alone loses every stroke narrower than twice the move. With `min_width` those are drawn again at that width round
their centerline (as wide as they were, when they were narrower), so hairlines and thin joins stay. What tapers fast, as a
bracketed serif or a blunt corner, still draws back. A minimum width costs a centerline: up to five times the time without.

## Strokes

`qaws_outline_stroke` gives the region a pen covers, as one outline with exact curves rather than overlapping strips:

- Paths of 2D curves get one `width`, with butt, square or round caps and the joins of `qaws_offset`.
- Paths of 3D curves carry half their width as z, so it may change along the way. The curves of a centerline are such
  paths: stroked, they give the shape back but for its corners. Their caps and joins are round.
- Where a path turns tighter than the pen, or has a cusp, the region is what the pen touches: no gaps and no spikes.
- `dashes` are lengths along the path, as in SVG; `dash_offset` moves the pattern. A dash on a closed path's start is whole.

The default `tolerance` is 1e-6 of the size (1e-5 in float). A centerline stroked back is about ten times faster with one as
large as the centerline's own error, 1e-4 of the size say: bends too small to see are then not worked out.

In float the work is done in double and the finished region converted; a curve with no NURBS form (a clothoid, say) is
worked out in float, where a width that changes along tight turns may leave false loops inside.

```c
qaws_scalar pattern[2] = { 3, 1 };
memset(&desc, 0, sizeof desc);
desc.paths = paths, desc.path_count = path_count;
desc.width = 0.5;
desc.cap = QAWS_OUTLINE_CAP_ROUND;
desc.join_type = QAWS_JOIN_ROUND;
desc.dashes = pattern, desc.dash_count = 2;
qaws_outline_stroke(&region, &desc);
```

## Pixel coverage

`qaws_outline_bands` turns a region into flat arrays of quadratics, sorted into horizontal and vertical bands, so that a
point looks at a few curves instead of all of them. `qaws_outline_bands_get_view` gives the arrays, ready to copy to a
graphics card. Two functions read them on the CPU:

- `qaws_outline_bands_compute_coverage` is exact: the area of the region in each pixel. The pixels of a grid add up to the
  region's area to rounding.
- `qaws_outline_bands_estimate_coverage` does what a shader does with two rays (Lengyel's method). On lettering at 12 to 64
  pixels an em it is off by 0.01 to 0.05 on average on edge pixels, and by 0.2 to 0.4 at the worst corners.

The paths must be a clean region: unite shapes that overlap first (`qaws_clip_execute`), or places covered twice count twice.

```c
qaws_outline_bands_desc desc;
qaws_vec2 pixel = { 1.0 / 24, 1.0 / 24 };
memset(&desc, 0, sizeof desc);
desc.paths = paths, desc.path_count = path_count;
qaws_outline_bands_create(&bands, &desc);
qaws_outline_bands_compute_coverage(coverage, bands, centers, pixel_count, pixel);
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
desc.mode = QAWS_OUTLINE_CARRY;
qaws_outline_place(&region, &desc);
```

In float the union's default tolerance is 1e-4 of the extent, as wide as a hairline: give `tolerance` for thin shapes.
