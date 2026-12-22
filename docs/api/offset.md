# qaws_offset.h: offsetting paths of curves and int64 polygons

Offsets (inflation and deflation) of closed regions and open paths:
Clipper2's `ClipperOffset` and `InflatePaths`, working on curves as well as
polygons, plus a port of Clipper2's integer offset for int64 paths. Use the
curve form for regions of curves; the int64 form matches Clipper2's own
results on `Paths64`.

Declared for both precisions (see core.md). Thread-safe on immutable curves.

## Types

```c
typedef enum qaws_join_type
{
	QAWS_JOIN_SQUARE = 0,   /* corners cut square at exactly |delta| from the corner */
	QAWS_JOIN_BEVEL,        /* corners cut by the line between the two offsets */
	QAWS_JOIN_ROUND,        /* a circular arc of radius |delta| round the corner */
	QAWS_JOIN_MITER         /* the offsets extended to meet, squared beyond the miter limit */
} qaws_join_type;

typedef enum qaws_end_type
{
	QAWS_END_POLYGON = 0,   /* closed path, offset on one side */
	QAWS_END_JOINED,        /* path offset on both sides: an open one's ends joined with the join type, a closed one a ring */
	QAWS_END_BUTT,          /* open path, ends cut square at the end points */
	QAWS_END_SQUARE,        /* open path, ends extended by |delta| and cut square */
	QAWS_END_ROUND          /* open path, half circles at the ends */
} qaws_end_type;

typedef struct qaws_offset_group
{
	qaws_path_2d const* paths;
	unsigned int path_count;
	qaws_join_type join_type;
	qaws_end_type end_type;
} qaws_offset_group;

typedef qaws_scalar (*qaws_offset_delta_fn)(void* user, unsigned int group, unsigned int path,
	qaws_vec2 point, qaws_vec2 normal);

typedef struct qaws_offset_desc
{
	qaws_offset_group const* groups;
	unsigned int group_count;
	qaws_scalar delta;
	qaws_scalar miter_limit;
	qaws_scalar tolerance;
	unsigned int flags;
	qaws_offset_delta_fn delta_fn;
	void* delta_user;
	qaws_batch_executor const* executor;
	qaws_progress progress;
} qaws_offset_desc;
```

`qaws_offset_delta_fn` is a variable offset (Clipper2's delta callback):
it returns the delta at a point of path `path` of group `group`, given the
unit normal of the offset side.

| Field | Type | Meaning | Zero |
|---|---|---|---|
| `groups`, `group_count` | `qaws_offset_group const*`, `unsigned int` | paths with their join and end types | |
| `delta` | `qaws_scalar` | the offset distance; positive grows regions | |
| `miter_limit` | `qaws_scalar` | in multiples of \|delta\| | 2 (Clipper2's default) |
| `tolerance` | `qaws_scalar` | the curve offsets' fit | 1e-6 of max(\|delta\|, extent) |
| `flags` | `unsigned int` | `QAWS_CLIP_PRESERVE_COLLINEAR`, `QAWS_CLIP_REVERSE_SOLUTION` | none |
| `delta_fn`, `delta_user` | `qaws_offset_delta_fn`, `void*` | optional: replaces `delta` | constant `delta` |
| `executor` | `qaws_batch_executor const*` | optional parallel executor | serial |
| `progress` | `qaws_progress` | progress and cancel ([progress.md](progress.md)) | none |

**Orientation.** Positive deltas grow regions: the offset is to the right
of travel for a group whose outermost path (the one with the lowest point)
runs counter-clockwise, to the left otherwise. A group whose outermost
path runs clockwise is offset the other way; its loops are turned round
for the union and the result keeps the input's orientation, as Clipper2
does. Open paths are offset by |delta|.

**Progress and cancel.** `desc.progress` reports the stages paths (done of
the paths offset) and union, and in double precision check, robust paths
and robust union (a path rebuilt where the check fails). Cancel is polled
at each stage and per path: `QAWS_STATUS_CANCELLED`, no result (no
`keep_partial`). `qaws_offset_execute_batch` ignores it. Test 87: 40
squares grown by 1.5 with round joins give the same area as without
progress; cancelled at any of its polls it makes no result.

## Functions on curves

### qaws_offset_execute

```c
qaws_status qaws_offset_execute(qaws_clip_result** out_result, qaws_offset_desc const* desc);
```

The offset region as a `qaws_clip_result` (paths and nesting as the
Boolean operations, see [clip.md](clip.md)), owned
by the caller and freed with `qaws_clip_result_destroy`.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`desc`; `QAWS_STATUS_CANCELLED`; `QAWS_STATUS_ALLOCATION_FAILURE`; statuses
of the union (`qaws_clip_execute`) and of curve evaluation.

### qaws_offset_paths

```c
qaws_status qaws_offset_paths(qaws_clip_result** out_result, qaws_path_2d const* paths, unsigned int path_count,
	qaws_scalar delta, qaws_join_type join_type, qaws_end_type end_type);
```

One group, one delta (Clipper2's `InflatePaths`): a zeroed desc with
defaults for everything else. Same statuses and ownership.

### qaws_offset_execute_batch

```c
qaws_status qaws_offset_execute_batch(qaws_clip_result** out_results, qaws_offset_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);
```

Many independent offsets in one call, as `qaws_clip_execute_batch`
([clip_engine.md](clip_engine.md#qaws_clip_execute_batch)): each job runs
serially (its `executor` and `progress` are not used), results in order,
all or nothing.

## How it works

1. **Pieces.** Each path is cut into pieces: polylines by segment,
   composites by segment, arcs by arc segment.
   - A line is translated by delta along its normal.
   - An arc becomes the concentric arc of radius r +- delta.
   - Any other curve becomes G1 cubics fitted to the true offset
     C(t) + delta N(t) within the tolerance. See [Curves](#curves) below.
     Only the direction of C' is used, so every kind of parameterization
     works.
   - Under a delta callback, the offset varies along the curve. Cubics are
     then put through four offset points, and each is split until three
     probes lie within the tolerance.
2. **Corners.**
   - On the outer side of a corner, the join is placed between the two
     offsets:

     | Join | Shape |
     |---|---|
     | round | an exact arc of radius \|delta\| |
     | miter | the two offsets extended to meet; squared beyond the miter limit (Clipper2's rule `1 + cos a > 2 / ml^2`) |
     | square | cut perpendicular to the bisector at exactly \|delta\| from the corner |
     | bevel | a straight line between the two offsets |

   - On the inner side, the two offsets are linked through the corner, as
     Clipper2 does. The loops this makes are removed by the final union.
3. **Open paths.** These are offset by |delta| and travel the path forward
   and back. Butt, square and round ends become the caps at the two
   turnarounds. A joined end treats the two turnarounds as corners with
   the join type.
4. **Clean-up.** Every raw loop goes through one union with the positive
   fill rule (`qaws_clip`). That removes self-overlaps, the cusps of
   curve offsets, inner loops, and anything that shrank past nothing.
5. **Check** (double precision). No point of a true offset is closer to the
   input than |delta|. The result is sampled (two points per span) against
   the input; if any point is closer, by more than the fits' tolerance, the
   closed paths that shrink are rebuilt from the definition: the interior
   minus the band within |delta| of the path. The band is the union of
   every span stroked with flat ends and a disc at every span's start.
   That removes the loops the corner links leave where a lobe shrinks past
   its radius, and points pulled back onto the input. Rebuilt corners are
   round whatever the join type. Calls with butt or square ends, bevel
   joins, a `delta_fn` or a zero delta are not checked (cut ends and bevels
   reach closer than |delta| to the input).

   In float builds there is no check: a float arrangement cannot hold the
   raw loops of a shrinking path (whole lobes can be lost, which no
   distance check sees), so such paths are always rebuilt, in integers
   (`qaws_clip_int`): the path flattened to the fit tolerance, the discs
   as polygons round their circles, the interior cut by all the strokes and
   discs at once (non-zero rule), and the loops returned as polylines
   without the points within a tenth of the tolerance of their neighbours'
   chord.

   Overlapping paths are offset each on its own, then united (Clipper2's
   rule), so near their junctions the result is the union of the shrunk
   paths, not their union shrunk.

## Curves

This follows "Fast GPU stroke expansion" (Levien and Uguray, HPG 2024).
The paper outputs line segments for a GPU rasterizer; this outputs curves.

1. **Euler cuts.** Each smooth span is cut, in travel order, wherever it
   stops looking like an Euler spiral (clothoid). The test is:
   - the paper's error estimate on the end points and derivatives;
   - plus the gap at the middle to the Hermite cubic of those ends, for
     curve kinds that are not cubics;
   - and a check that the tangent at the middle does not turn back from
     either end.

   Between two cuts, the curvature k is then close to linear.
2. **Cusps of the offset.** The offset O = C + d n has
   O' = |C'| (1 + d k) T. It runs forward where 1 + d k > 0 and backward
   where 1 + d k < 0, with a cusp at each root. With k close to linear
   between cuts, each root lies between two cuts of opposite sign. It is
   then polished on the true curve by Illinois steps. Test 90 checks the
   cusps against Mathematica to 1e-10.
3. **Forward runs** become cubics with their ends and end tangents held,
   so neighbouring cubics meet G1. The two arm lengths come from the
   closer of two starting guesses:
   - least squares on samples;
   - the Hermite arms from the true speed, which vanishes at a cusp, so
     the cubic's end is a cusp too.

   Gauss-Newton on the samples' distances then refines the arms. A cubic
   is split in two while it misses the offset by more than the tolerance.
   A NURBS circle grown by 1 takes 16 cubics.
4. **Backward runs** become the evolute E = C - n / k, the centres of
   curvature. The offset meets the evolute at its cusps. The chain runs:
   - along O up to the cusp,
   - along E to the next cusp,
   - then along O again.

   This is the smooth form of Clipper's link through an inner corner, and
   in the limit of a sharp corner it is exactly that link. For one side,
   the backward run alone already winds with the sign of delta, so the
   positive union would be right without the evolute. The evolute is used
   because it is smooth where the backward run ends in two cusps: a
   parabola offset toward its focus at 1e-9 takes 30 cubics, against 54
   with the backward run. E has its own cusps where k peaks, and its
   cubics are cut there too.
5. **Cusps of the curve** (C' = 0, where the tangent turns back between
   two of the finest cuts) split the run. There the offset jumps from
   C + d n to C - d n, and the true offset is the half circle between
   them, which a round join supplies. Collinear control points that double
   back, the paper's `do_linear` case, are handled the same way.
6. **Output.** Straight pieces become lines and runs of curved pieces
   become cubic B-splines. Coincident straight edges then merge exactly in
   the union.

Figure 6 of `qaws_better2d_showcase` shows the raw chains, the cusps and
the evolutes. Figure 7 shows the hard cases from the paper: a cusp at two
widths, a straight line doubling back, a loop, a near-cusp of radius 0.01,
a tight parabola, a tiny S under a stroke three times its size, and a wide
inflection. Test 90 checks each against a distance oracle on a grid: a
point lies in the stroke if and only if its distance to the curve is below
delta.

## int64 paths

```c
typedef struct qaws_offset_int_group
{
	qaws_path_int const* paths;
	unsigned int path_count;
	qaws_join_type join_type;
	qaws_end_type end_type;
} qaws_offset_int_group;

typedef struct qaws_offset_int_desc
{
	qaws_offset_int_group const* groups;
	unsigned int group_count;
	double delta;
	double miter_limit;               /* in multiples of |delta|; 0 = 2 */
	double arc_tolerance;             /* round joins' deviation; 0 = |delta| / 500 */
	unsigned int flags;               /* QAWS_CLIP_PRESERVE_COLLINEAR, QAWS_CLIP_REVERSE_SOLUTION */
	qaws_progress progress;         /* the union's: qaws_clip_int_desc.progress; the batch ignores it */
} qaws_offset_int_desc;

qaws_status qaws_offset_int_execute(qaws_clip_int_result** out_result, qaws_offset_int_desc const* desc);
qaws_status qaws_offset_int_execute_batch(qaws_clip_int_result** out_results, qaws_offset_int_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);
qaws_status qaws_offset_int_paths(qaws_clip_int_result** out_result, qaws_path_int const* paths, unsigned int path_count,
	double delta, qaws_join_type join_type, qaws_end_type end_type);
```

Clipper2's `ClipperOffset` on `Paths64`, algorithm ported from Clipper2 by
Angus Johnson (Boost licence). The result matches Clipper2's own:

- every point is rounded to the integer grid as Clipper2 rounds it;
- round joins and ends are arcs of straight steps within `arc_tolerance`;
- at a concave corner the path runs through the vertex itself;
- miter, square and bevel joins follow Clipper2's rules, including its
  case for nearly straight joins;
- the clean-up is one exact union (`qaws_clip_int`) with the positive
  fill rule, or negative for a reversed group. The result keeps the
  input's orientation unless the reverse flag is set.

`qaws_offset_int_paths` is one group, miter limit 2 and the default arc
tolerance (Clipper2's `InflatePaths`). `qaws_offset_int_execute_batch`
runs many offsets as `qaws_clip_execute_batch`.

Results are `qaws_clip_int_result` ([clip_int.md](clip_int.md)), freed
with `qaws_clip_int_result_destroy`. Statuses: `QAWS_STATUS_OK`;
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL `desc` or `out_result`, or a
non-zero `group_count` with NULL `groups`; `QAWS_STATUS_ALLOCATION_FAILURE`;
statuses of the exact union.

## Numbers

Test 87 checks these closed forms:

- **A 10 x 10 square grown by 1:**
  - miter: 144
  - square: 132 + 8 sqrt(2)
  - bevel: 142
  - round: 140 + pi
- **The same square shrunk:** by 1 it is 64; by 6 nothing is left.
- **A square with a hole, grown by 1:** 140. The outer edge grows and the
  hole shrinks.
- **A segment of length 10, delta 1:**
  - butt: 20
  - square: 24
  - round: 20 + pi
  - joined with round joins: 20 + pi
- **Circles:**
  - An arc-kind circle of radius 5 grown by 1 gives 36 pi exactly, from
    concentric arcs.
  - A NURBS circle grown by 1 gives 36 pi, and shrunk by 2 gives 9 pi, both
    within the fit tolerance.
- **An open Bezier with round ends:** 2 d L + pi d^2.
- **A thin triangle with miter joins:** the apex is cut within 2 deltas.
- **A constant delta callback** equals the plain offset.

Test 90 checks:

- the offset's cusps against Mathematica (a parabola and both sides of a
  cubic S), each one a joint of the chain;
- the chain lies on the true offset or the evolute;
- the chain is G1 except at the cusps;
- stars grown and shrunk past their radii of curvature, and the hard cases
  of figure 7, against the distance oracle, in f64 and f32.

`qaws_better2d_showcase` (figure 4) runs 12 offset series in 0.04 s.

Test 93 runs Clipper2's TestOffsets.cpp and TestOffsetOrientation.cpp in C,
with Clipper2's own expectations:

- the Offsets.txt corpus: exactly one outer path, on int64 paths and on
  curves (`qaws_offset_execute`);
- the regression issues #405, #424, #448, #456, #482, #593, #715, #724,
  #733, #873 and #965: vertex counts, distances within the arc tolerance,
  orientation, over-shrunk paths vanishing, and an area of exactly 122.
