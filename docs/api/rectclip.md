# qaws_rectclip.h: rectangle clipping and Minkowski sums

Clipping paths to an axis-aligned rectangle and Minkowski sums and
differences of a polygon pattern along a path: Clipper2's `RectClip`,
`RectClipLines`, `MinkowskiSum` and `MinkowskiDiff`, on both Boolean
engines (curves through [clip_engine.md](clip_engine.md), int64 polygons
through [clip_int.md](clip_int.md)).

Declared for both precisions (see core.md). Thread-safe.

## Rectangle clipping

```c
qaws_status qaws_rect_clip_2d(qaws_clip_result** out_result, qaws_scalar const rect[4], qaws_path_2d const* paths,
	unsigned int path_count, qaws_progress const* progress);
qaws_status qaws_rect_clip_lines_2d(qaws_clip_result** out_result, qaws_scalar const rect[4], qaws_path_2d const* paths,
	unsigned int path_count, qaws_progress const* progress);
qaws_status qaws_rect_clip_int(qaws_clip_int_result** out_result, int64_t const rect[4], qaws_path_int const* paths,
	unsigned int path_count, qaws_progress const* progress);
qaws_status qaws_rect_clip_lines_int(qaws_clip_int_result** out_result, int64_t const rect[4], qaws_path_int const* paths,
	unsigned int path_count, qaws_progress const* progress);
```

- `rect = { left, bottom, right, top }`. A rectangle with
  `right <= left` or `top <= bottom` gives an empty result.
- **Closed paths** (`qaws_rect_clip_2d`, `qaws_rect_clip_int`) are
  clipped to the rectangle each on its own, as Clipper2's `RectClip`: a
  path's self-overlaps are not merged with other paths', and the even-odd
  rule is not applied across paths. Two overlapping paths stay two, and the
  results are appended in path order into one result.
- **Open paths** (`qaws_rect_clip_lines_2d`, `qaws_rect_clip_lines_int`)
  become the pieces inside the rectangle, the open paths of the result.
- **Paths of any curve kind** can be clipped in the `_2d` versions. A
  circle clipped at a corner gives exactly a quarter of its arc, for
  example.
- **A path that crosses itself** has its overlap resolved by the non-zero
  rule. Clipper2's `RectClip` leaves self-intersections in place.

Results are owned by the caller: `qaws_clip_result_destroy` for the `_2d`
versions, `qaws_clip_int_result_destroy` for the `_int` versions.
Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`rect` or `out_result`, or NULL `paths` with a non-zero count;
`QAWS_STATUS_ALLOCATION_FAILURE`; statuses of the underlying clip
(`QAWS_STATUS_OUT_OF_RANGE` for int64 coordinates beyond
`QAWS_CLIP_INT_MAX_COORD`).

## Minkowski sum and difference

```c
qaws_status qaws_minkowski_sum_2d(qaws_clip_result** out_result, qaws_scalar const* pattern,
	qaws_scalar const* path, unsigned int pattern_count, unsigned int path_count, int closed, qaws_progress const* progress);
qaws_status qaws_minkowski_diff_2d(qaws_clip_result** out_result, qaws_scalar const* pattern,
	qaws_scalar const* path, unsigned int pattern_count, unsigned int path_count, int closed, qaws_progress const* progress);
qaws_status qaws_minkowski_sum_int(qaws_clip_int_result** out_result, int64_t const* pattern,
	int64_t const* path, unsigned int pattern_count, unsigned int path_count, int closed, qaws_progress const* progress);
qaws_status qaws_minkowski_diff_int(qaws_clip_int_result** out_result, int64_t const* pattern,
	int64_t const* path, unsigned int pattern_count, unsigned int path_count, int closed, qaws_progress const* progress);
```

| Parameter | Meaning |
|---|---|
| `pattern`, `pattern_count` | a closed polygon, `pattern_count` x, y pairs |
| `path`, `path_count` | a polyline, `path_count` x, y pairs |
| `closed` | non-zero: the path is closed |

The pattern is swept along the path: for each edge of the path and each
edge of the pattern, the quad between the two translated copies of the
pattern edge is made counter-clockwise, and the result is the union of all
quads under the non-zero rule.

- The sum translates by +pattern, the difference by -pattern.
- A closed path's sweep is the band round its boundary (Clipper2's
  convention).
- A path of one point gives an empty result.
- The union is made a run of path edges at a time (about 512 quads), and
  the runs' unions are merged two by two, so memory follows a run's
  crossings rather than those of every overlapping quad pair of the whole
  sweep (a 64-point pattern along a 20k-point path: about 50 MB). The int64
  merges take the runs' rounded outlines, so a vertex where two runs meet
  may move by the rounding (half a unit).
- The int64 versions build the quads exactly, so sums of coordinates must
  stay within `QAWS_CLIP_INT_MAX_COORD`.

## Progress and cancel

`progress` (`qaws_progress.h`, may be NULL): the rectangle clips report
stage `"paths"` (`done`: the paths clipped of `path_count`), the Minkowski
sums stages `"runs"` (the runs of quads unioned) and `"merge"` (the merges
of the runs' unions). Cancel is polled between them and inside each clip
or union; a cancelled call gives `QAWS_STATUS_CANCELLED` and no result.

Ownership as for rectangle clipping. Statuses: `QAWS_STATUS_OK`;
`QAWS_STATUS_INVALID_ARGUMENT` for a NULL argument or a zero count;
`QAWS_STATUS_ALLOCATION_FAILURE`; statuses of the union.

## Numbers

Test 88 checks:

- **A square, a square and a circle clipped to [0, 10] x [0, 5]:** three
  paths with area 25 + 18 + pi.
- **A zig-zag clipped by the rectangle's lines:** one piece inside.
- **int64:** area 43, exactly.
- **A square swept along a square path:** the band 12^2 - 8^2 = 80, in
  float and exactly in int64.
- **A square swept along a segment:** 12 x 2.
- **A triangle's sum and difference along a segment:** equal areas.
