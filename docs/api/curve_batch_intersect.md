# qaws_curve_batch_intersect.h: intersections of many curves, level crossings

Intersections of N curves at once (2D and 3D), queries on prepared curve
sets, and crossings of curves with the level sets of a scalar field. The
descs, hit types, statistics and prepared sets are qaws's
`qaws_curve_batch.h` ([curve_batch.md](../../../qaws/docs/api/curve_batch.md));
this header holds the solvers. Use it instead of pairwise calls whenever
more than a few curves meet.

Declared for both precisions (see core.md). Thread-safe on immutable curves.

## Batch intersections

```c
qaws_status qaws_curve_batch_find_intersections_2d(
	qaws_curve_batch_hit_2d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_batch_desc const* desc);

qaws_status qaws_curve_batch_find_intersections_3d(
	qaws_curve_batch_hit_3d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	unsigned int hit_capacity,
	qaws_curve_batch_desc const* desc);
```

- Writes `min(count, hit_capacity)` hits; `*out_count` is the total found,
  so compare it with the capacity and call again with a larger buffer.
- `out_stats` may be NULL. `out_hits` may be NULL when `hit_capacity` is 0.
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a bad desc,
  a NULL `out_count`, or a NULL buffer with a non-zero capacity;
  `QAWS_STATUS_INVALID_DIMENSION` when a curve does not have the function's
  dimension; `QAWS_STATUS_ALLOCATION_FAILURE`.
- Output is sorted by `(curve_a, curve_b, parameter_a)`.

### Why a batch

Intersecting N curves pair by pair re-samples both curves for every pair and
costs about N^2 / 2 pair tests. The batch shares the work:

1. **Flatten once.** Every curve, knot span by knot span, becomes chord
   segments. A piece is split while its midpoint or a quarter point lies
   farther than the flatness bound from its chord. Each segment's box is its
   chord box inflated by twice the measured deviation.
2. **One grid.** A uniform grid over every segment of every curve, sized to
   about one segment per cell and filled by counting sort.
3. **Candidates.** Inside each cell, segment pairs from curves allowed to meet
   whose boxes overlap. Each pair is handled once, in the cell holding the
   low corner of the two boxes' overlap.
4. **Refine.** Chords closer than their two inflations seed Newton on the true
   curves (Gauss-Newton in 3D), polished to rounding level. A bent piece
   running along the other within its deviation can hold two crossings in
   one pair of segments: Newton is then seeded again from each segment end.
5. **Merge.** Coincident hits of one curve pair are kept once.

The cost grows with the total segment count plus the number of nearby
segment pairs, not with the number of curve pairs.

### Families

`families` in the desc gives each curve an id, and curves with the same id
are never intersected with each other. For a heightfield, give the contour
lines one family and the gradient lines another: only the contour x
gradient pairs are then searched.

### Hit kinds

- **CROSSING**: the curves pass from one side to the other. This covers
  transversal hits, and tangent hits with an odd contact, such as y = x^3
  against its inflection tangent.
- **TOUCH**: they meet without crossing: tangent circles, a line tangent to
  a circle, the end of an open curve lying on another curve.
- **OVERLAP**: they share a stretch, over `[parameter_a, parameter_a_end]`
  on curve a (always increasing) and `[parameter_b, parameter_b_end]` on
  curve b (decreasing when the curves run opposite ways). Two polygons
  sharing part of an edge give one overlap, and so does an arc lying on a
  NURBS circle.

How each kind is found:

- **Overlaps.** Nearly parallel chords trigger the overlap test. Segment
  ends that lie on the other curve, within 16 times the position tolerance,
  bound a candidate stretch; three points between them must lie on the
  other curve too. Overlaps of one curve pair that meet are joined into one
  maximal stretch, and point hits on a stretch are dropped. The seam of a
  closed curve counts as the same point from both sides.
- **Tangencies.** Hits of one pair joined by a stretch within tolerance
  become one hit, placed at its middle. To classify it, the test steps off
  both ends of the stretch along curve a until it leaves the tolerance (up
  to 1% of the scene extent, 10% in float builds), then compares which side
  of curve b each end lies on.

3D hits are CROSSING or OVERLAP.

## Queries on prepared sets

```c
qaws_status qaws_curve_set_find_intersections_2d(
	qaws_curve_batch_hit_2d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set,
	qaws_curve_set const* other,
	unsigned int hit_capacity);

qaws_status qaws_curve_set_find_intersections_3d(
	qaws_curve_batch_hit_3d* out_hits,
	unsigned int* out_count,
	qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set,
	qaws_curve_set const* other,
	unsigned int hit_capacity);

qaws_status qaws_curve_set_find_intersections_2d_ex(qaws_curve_batch_hit_2d* out_hits, unsigned int* out_count, qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set, qaws_curve_set const* other, unsigned int hit_capacity, qaws_progress const* progress);
qaws_status qaws_curve_set_find_intersections_3d_ex(qaws_curve_batch_hit_3d* out_hits, unsigned int* out_count, qaws_curve_batch_stats* out_stats,
	qaws_curve_set const* set, qaws_curve_set const* other, unsigned int hit_capacity, qaws_progress const* progress);
```

A set (`qaws_curve_set_create`) flattens its curves once; a query re-runs
only the grid and the narrow phase.

- `other == NULL` intersects the set with itself, using its families and
  flags, exactly as the one-shot call.
- Otherwise every curve of `set` is intersected with every curve of
  `other`; `curve_a` indexes `set` and `curve_b` indexes `other`.
- Buffers and statuses as the batch calls (`set` NULL:
  `QAWS_STATUS_INVALID_ARGUMENT`; a set of the wrong dimension:
  `QAWS_STATUS_INVALID_DIMENSION`).

Example: 64 fixed contours queried against 6 frames of 64 gradient lines
give the same 49152 hits as the one-shot calls, in 0.085 s instead of
0.097 s at equal flatness.

## Level crossings

```c
qaws_status qaws_curve_batch_find_level_crossings(
	qaws_level_crossing* out_crossings,
	unsigned int* out_count,
	unsigned int capacity,
	qaws_level_crossing_desc const* desc);
```

Where curves cross the level sets h = L of a scalar field, for every level
at once, without building the level curves (`qaws_level_crossing_desc` and
`qaws_level_crossing` are in qaws's `qaws_curve_batch.h`). For a
heightfield, the curves are the gradient lines and the levels the contour
heights.

- Writes `min(count, capacity)` crossings; `*out_count` is the total.
- Statuses: `QAWS_STATUS_OK` (also for no curves or no levels);
  `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `desc`, `field` or `out_count`,
  a NULL buffer with a non-zero capacity, counts without arrays, a NULL
  curve, or levels not strictly ascending; `QAWS_STATUS_INVALID_DIMENSION`
  when the curves are not all 2D or all 3D.

1. Each curve is flattened once.
2. The field values at a segment's ends bracket the levels it crosses (a
   binary search in the sorted levels). A segment is split while h is not
   close to linear along it, so a level crossed twice inside it is not
   missed. A value exactly on a level belongs to the piece where it is the
   lower end, so each crossing is counted once.
3. Each bracket is solved for h(C(t)) = L: Newton (gradient . C') with the
   gradient, Illinois secant without it; both kept inside the bracket.

The field may leave `gradient` untouched when it has none. A curve that
touches a level without crossing it is not reported. Example: 128 parabola
gradient lines against 128 levels of x^2 + 2y^2 give the 32768 crossings
of the batch with contour curves, in 0.010 s instead of 0.074 s.

## Progress

The descs' `progress` (qaws's `qaws_progress`, the same fields as `qaws_progress`, [progress.md](progress.md)) is
read. The batch finds report the stages `"flatten"` (done: the curves) and `"pairs"`; the level crossings
`"flatten"` and `"crossings"` (done: the segments). Cancel is polled per curve flattened and between the chunks of
pairs or segments: `QAWS_STATUS_CANCELLED`, nothing written. The set finds take a `qaws_progress` in their `_ex`
form (one stage `"pairs"`). Pairs walked by the serial sweep (chosen when it tests fewer pairs than the grid, as for
nested contours) are polled before and after the walk only.

## Parallel execution

Every desc takes qaws's optional `executor`
([curve_batch.md](../../../qaws/docs/api/curve_batch.md#parallel-execution)).
Here the chunks are segments (level crossings) or the cells of the
broad-phase grid (intersections). The grid build and the final merge and
sort stay on the calling thread. Test 81 runs every batch serially, on a
scrambled single-threaded executor and on 4 threads; all give the serial
results bit for bit.

## Numbers

f64 timings from test 79 and `qaws_batch_showcase` (Release build):

| Scene | Batch | All pairs | Speedup |
|---|---|---|---|
| 16 x 16 conic contours x polynomial gradient lines | 0.002 s, 512 hits | 0.025 s, 512 hits | x12 |
| 128 x 128 of the same | 0.09 s, 32768 hits | 1.3 s, 27498 hits (misses) | x14 |
| Gaussian heightfield, 72 B-spline curves | 0.010 s, 375 hits | 3.2 s, 375 hits | x317 |
| Gaussian heightfield, 143 B-spline curves | 0.032 s, 1446 hits | 15.6 s, 1446 hits | x489 |

Threads (figure 8 of the batch showcase, 1 to 16 threads of a 20-core
machine): curve intersections (contours x gradient lines) 208 ms serial,
x2.3 on 16 threads; ray casting (36000 rays) 161 ms, x8.2.
