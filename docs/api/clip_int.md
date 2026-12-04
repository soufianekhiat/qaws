# qaws_clip_int.h: exact Boolean operations on int64 polygons

Boolean operations on polygons with int64 coordinates, with exact topology:
Clipper2's `Clipper64`, where every predicate is exact and nothing depends
on a tolerance. Use it when the input lives on an integer grid and the
result's topology must be exact; for curves and floating-point input use
[clip_engine.md](clip_engine.md). The clip types, fill rules and flags are
qaws's `qaws_clip.h` ([clip.md](../../../qaws/docs/api/clip.md)).

Declared for both precisions (see core.md). Thread-safe.

## Types

```c
#define QAWS_CLIP_INT_MAX_COORD ((int64_t)0x1FFFFFFFFFFFFFFF)

typedef struct qaws_path_int
{
	int64_t const* points;      /* x, y pairs */
	unsigned int point_count;
} qaws_path_int;

typedef struct qaws_clip_int_desc
{
	qaws_path_int const* subjects;
	unsigned int subject_count;
	qaws_path_int const* open_subjects;
	unsigned int open_subject_count;
	qaws_path_int const* clips;
	unsigned int clip_count;
	qaws_clip_type clip_type;
	qaws_fill_rule fill_rule;
	unsigned int flags;         /* QAWS_CLIP_* */
	qaws_progress progress;
} qaws_clip_int_desc;

typedef struct qaws_clip_int_result qaws_clip_int_result;
```

- `QAWS_CLIP_INT_MAX_COORD` is 2^61 - 1, Clipper2's range: every
  coordinate must satisfy |x|, |y| <= it.
- `qaws_path_int`: `point_count` points, `2 * point_count` integers.
  Closed paths are closed implicitly; do not repeat the first point.

| Field | Type | Meaning |
|---|---|---|
| `subjects`, `subject_count` | `qaws_path_int const*`, `unsigned int` | closed subject paths |
| `open_subjects`, `open_subject_count` | `qaws_path_int const*`, `unsigned int` | open subject paths (polylines) |
| `clips`, `clip_count` | `qaws_path_int const*`, `unsigned int` | closed clip paths |
| `clip_type` | `qaws_clip_type` | as `qaws_clip`; `QAWS_CLIP_NONE` gives an empty result |
| `fill_rule` | `qaws_fill_rule` | as `qaws_clip` |
| `flags` | `unsigned int` | `QAWS_CLIP_PRESERVE_COLLINEAR`, `QAWS_CLIP_REVERSE_SOLUTION` |
| `progress` | `qaws_progress` | the stages `"paths"`, `"crossings"`, `"graph"`, `"faces"` and `"output"`, cancel polled at each (`QAWS_STATUS_CANCELLED`, no result; [progress.md](progress.md)); the batch ignores it |

The input arrays are borrowed for the call only.

## Functions

### qaws_clip_int_execute, qaws_clip_int_execute_batch, qaws_clip_int_result_destroy

```c
qaws_status qaws_clip_int_execute(qaws_clip_int_result** out_result, qaws_clip_int_desc const* desc);
qaws_status qaws_clip_int_execute_batch(qaws_clip_int_result** out_results, qaws_clip_int_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);
void qaws_clip_int_result_destroy(qaws_clip_int_result* result);
```

- `qaws_clip_int_execute` writes a new result to `*out_result` (NULL on
  failure), owned by the caller and freed with
  `qaws_clip_int_result_destroy` (NULL is accepted).
- Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` when `desc` or
  `out_result` is NULL, a non-zero count comes with a NULL array, or a path
  has points but a NULL `points`; `QAWS_STATUS_OUT_OF_RANGE` when a
  coordinate is beyond `QAWS_CLIP_INT_MAX_COORD`;
  `QAWS_STATUS_ALLOCATION_FAILURE`.
- `qaws_clip_int_execute_batch` runs `count` independent clips in
  parallel through `executor`, as `qaws_clip_execute_batch`
  ([clip_engine.md](clip_engine.md#qaws_clip_execute_batch)): results in
  order, the same as one call each; on a failure none is kept.

### Closed paths

```c
unsigned int qaws_clip_int_result_get_path_count(qaws_clip_int_result const* result);
qaws_status qaws_clip_int_result_get_path(int64_t const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);
qaws_status qaws_clip_int_result_get_path_exact(double const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);
unsigned int qaws_clip_int_result_get_parent(qaws_clip_int_result const* result, unsigned int index);
int qaws_clip_int_result_is_hole(qaws_clip_int_result const* result, unsigned int index);
unsigned int qaws_clip_int_result_get_depth(qaws_clip_int_result const* result, unsigned int index);
```

- `get_path`: the closed path rounded to integers, as x, y pairs.
- `get_path_exact`: the same path's exact vertices before rounding, as the
  nearest doubles: every point where the exact boundary turns, so it may
  have more vertices than the rounded path.
- Paths that round to nothing (no area left) are dropped from both.
- The returned arrays point into the result and live until it is destroyed.
- `get_path` and `get_path_exact` return `QAWS_STATUS_INVALID_ARGUMENT` for
  a NULL argument or an index out of range.
- `get_parent` returns the enclosing path's index, or `0xFFFFFFFF` for an
  outer path or an index out of range. `is_hole` and `get_depth` return 0
  for an index out of range. The count is 0 for a NULL result.

### Open paths

```c
unsigned int qaws_clip_int_result_get_open_path_count(qaws_clip_int_result const* result);
qaws_status qaws_clip_int_result_get_open_path(int64_t const** out_points, unsigned int* out_count,
	qaws_clip_int_result const* result, unsigned int index);
```

The open paths, rounded, with the same lifetime and statuses as
`get_path`.

### qaws_path_int_area2

```c
double qaws_path_int_area2(int64_t const* points, unsigned int count);
```

Twice the signed area of an int64 path (Clipper2's `Area` times 2),
summed exactly and rounded once to a double. Positive for a
counter-clockwise path.

## Exactness

Clipper2's orientation tests are exact, but it rounds every new vertex to
the integer grid and then repairs the damage with tolerances. Here nothing
is rounded before the topology is fixed:

- **Crossings** are rational points: the numerator and denominator of a
  segment / segment crossing fit in 256 and 128 bits.
- **Collinear segments** cut each other at the end points that lie inside
  the other one, and straight edges between the same two vertices are one
  edge. A shared stretch is therefore one edge, with the summed winding
  steps of every segment along it.
- **Vertices** are equal only when they are the same rational point.
  Points are sorted by exact comparison, with a double prefilter.
- **The edges around a vertex** are ordered by half-plane, then by the
  exact sign of the cross product of the integer segment directions.
- **A cycle's orientation** is its turn at its lowest vertex.
- **Containment of separate parts** is an exact crossing count.
- **Arithmetic** is on wide integers. Cross-product signs, rounding and the
  segment-pair filter decide in double when the error bound allows and fall
  back to the exact value otherwise.

Faces, windings, clip types, fill rules, loops cut at touch points, nesting
and open subjects all work as in [clip.md](../../../qaws/docs/api/clip.md).

## Rounding the output

Output vertices are rounded to the nearest integer. Clipper2 truncates
instead. Rounding is the only inexact step, and it can leave repeated
points and new collinear corners in a rounded path:

- Repeated points are dropped.
- Collinear corners are dropped unless `QAWS_CLIP_PRESERVE_COLLINEAR` is
  set. Spikes are always dropped.
- A path that rounds to no area is dropped.

The exact vertices, before any of this, are available alongside
(`qaws_clip_int_result_get_path_exact`).

## Parity and numbers

Test 85 runs Clipper2's `Polygons.txt`, 195 records, through this engine:

- **Areas** match Clipper2 to within its own tolerances, or within the
  perimeter of the result. That bound covers the different rounding.
- **Path counts** lie between ours with touching pieces joined and the
  exact engine's count. Pieces that touch at a point and slivers under one
  unit are where Clipper2's rounding and ours part ways.
- **An oracle** samples a grid of points per record and checks the result
  against the inputs' fill rule and clip type. It finds 0 wrong points out
  of 110,016.
- **Record 62** is the one exception. Clipper2 stores 2 paths there, while
  the exact union is one polygon.

Test 86 checks:

- every clip type;
- shared edges, corner touches and identical inputs;
- rectangles at 2^60 overlapping on half their edges;
- Clipper2's #831 bow tie at 0x4000000000000;
- fill rules, nesting and open subjects.

Timings come from `qaws_clipper2_compare` (`bench/clipper2_compare.cpp`).
They are the best of 3 runs in a Release build on one thread:

| Case | Clipper2 | qaws_clip_int_execute | qaws_clip_execute (polylines) |
|---|---|---|---|
| 2 random polygons of 100 vertices, intersection | 0.0007 s | 0.012 s | 0.014 s |
| 2 random polygons of 400 vertices | 0.015 s | 0.35 s | 0.34 s |
| union of 2000 squares | 0.005 s | 0.046 s | 0.068 s |
| union of 8000 squares | 0.021 s | 0.34 s | 0.32 s |
| Clipper2's 195 test records | 0.026 s | 0.33 s | 0.54 s |

Both engines are 9 to 23 times slower than Clipper2. They give the same
areas, and their topology is exact rather than repaired. The exact engine
builds every crossing's rational point and every cut's exact parameter as
soon as it finds them; most of the time goes there and into sorting the
wide-integer records.
