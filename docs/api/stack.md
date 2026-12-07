# qaws_stack.h: 2.5D shapes as stacks of parallel contours

A stack is a list of planar regions at increasing heights, interpolated
between them: sections at any height and Booleans of two stacks level by
level. Use it for shapes
given by slices or contours (a cone, a sphere of circles, a height map's
contours { h >= z }).

Declared for both precisions (see [precision.md](precision.md)). Thread-safe on immutable curves.

## Types

```c
typedef enum qaws_stack_interp
{
	QAWS_STACK_LINEAR = 0,
	QAWS_STACK_CUBIC
} qaws_stack_interp;

typedef enum qaws_stack_blend
{
	QAWS_STACK_BLEND_AUTO = 0,
	QAWS_STACK_BLEND_MATCH,
	QAWS_STACK_BLEND_DISTANCE
} qaws_stack_blend;

typedef struct qaws_stack_level
{
	qaws_scalar z;
	qaws_path_2d const* paths;
	unsigned int path_count;
} qaws_stack_level;

typedef struct qaws_stack_2d
{
	qaws_stack_level const* levels;     /* increasing z */
	unsigned int level_count;
	qaws_fill_rule fill_rule;
	qaws_stack_interp interp;
	qaws_stack_blend blend;
	unsigned int grid;                  /* DISTANCE: marching squares cells across; 0 = 192 */
} qaws_stack_2d;
```

| Field | Meaning | Zero |
|---|---|---|
| `levels`, `level_count` | the levels at increasing heights z (any spacing); each a region of closed paths read with `fill_rule` | no levels: every section empty |
| `fill_rule` | how each level's paths are read | |
| `interp` | `QAWS_STACK_LINEAR` blends the two levels around z; `QAWS_STACK_CUBIC` blends four with non-uniform Catmull-Rom weights | linear |
| `blend` | how two levels blend (below) | auto |
| `grid` | the distance blend's marching-squares cells across | 192 |

The stack borrows its levels and paths; they must outlive every call that
takes it.

## Sections

```c
qaws_status qaws_stack_section_2d(qaws_clip_result** out_result, qaws_stack_2d const* stack, qaws_scalar z);
```

The region of a stack at height z, as a new `qaws_clip_result` (freed with
`qaws_clip_result_destroy`). Outside the first and last levels it is
empty; at a level's own height it is that level's region (its union under
the fill rule). Between levels k and k + 1, with
s = (z - z_k) / (z_k+1 - z_k):

- **`QAWS_STACK_BLEND_MATCH`.** Contours are paired one to one between the
  levels (by nearest centre) and blended: C(t) = (1 - s) C_k(t) + s C_k+1(t).
  - Contours of the same structure (kind, degree, knots) blend control
    points and weights, exactly: two concentric NURBS circles give the
    circle of the blended radius.
  - A point contour (one degenerate curve) takes the other contour's
    structure, so a circle and a point give a cone exactly.
  - Others are resampled by arc length (start and direction aligned) into
    closed Catmull-Rom curves.
- **`QAWS_STACK_BLEND_DISTANCE`.** The section is where
  (1 - s) d_k + s d_k+1 <= 0, d the signed distance to each level's region
  (negative inside). It handles contours that split, merge or appear
  between levels. It is traced by marching squares on a `grid` and refined
  onto the zero set; the result is polylines.
- **`QAWS_STACK_BLEND_AUTO`.** MATCH when both levels have the same number
  of contours, each one curve, else DISTANCE.
- **`QAWS_STACK_CUBIC`** blends four levels with non-uniform Catmull-Rom
  weights (tangents from the neighbouring levels), so a sphere given by
  circles follows its curved profile. Both blends are linear in the levels,
  so the cubic weights serve either one.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`stack` or `out_result`, or levels counted but NULL;
`QAWS_STATUS_UNSUPPORTED_OPERATION` when `blend` is MATCH and the levels
cannot be matched; statuses of the clip engine.

## Booleans of stacks

```c
typedef struct qaws_stack_result qaws_stack_result;

qaws_status qaws_stack_boolean_2d(qaws_stack_result** out_result, qaws_stack_2d const* a, qaws_stack_2d const* b,
	qaws_clip_type clip_type, qaws_batch_executor const* executor, qaws_progress const* progress);
void qaws_stack_result_destroy(qaws_stack_result* result);
unsigned int qaws_stack_result_get_level_count(qaws_stack_result const* result);
qaws_scalar qaws_stack_result_get_z(qaws_stack_result const* result, unsigned int level);
qaws_clip_result const* qaws_stack_result_get_level(qaws_stack_result const* result, unsigned int level);
```

- The result has one level at every height either stack has a level at
  (sorted, each height once). Each level is `clip_type` applied to the two
  sections there (non-zero rule). A stack contributes nothing where it has
  no level.
- The levels are solved independently, in parallel through `executor`
  (NULL: serial); the results do not depend on it.
- `progress` ([progress.md](progress.md), NULL: none): one stage, levels
  (done of the levels). The levels run in batches of 16 with cancel polled
  between them on the calling thread: `QAWS_STATUS_CANCELLED`, no result.
- The result is owned by the caller and freed with
  `qaws_stack_result_destroy` (NULL accepted), which also frees its
  levels. `get_level` returns a borrowed `qaws_clip_result` that lives
  until then.
- Getters: the count is 0 for a NULL result; `get_z` returns 0 and
  `get_level` NULL for a level out of range.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `a`,
`b` or `out_result`; `QAWS_STATUS_CANCELLED`;
`QAWS_STATUS_ALLOCATION_FAILURE`; statuses of the sections and clips.

## Numbers

Test 183 checks:

- **A cone,** from a circle of radius 2 at z = 0 and a point at z = 4: the
  section at z = 1 has area 2.25 pi to 1e-9, and is a NURBS curve. Above
  the apex the section is empty; at a level, it is that level's region.
- **A sphere from 17 circles at uneven heights:** away from the poles, the
  cubic blend's radius error is under a quarter of the linear blend's.
- **An ellipse splitting into two circles:** the distance section at 0.9
  has 2 parts, with an area between the two levels'.
- **Cone x sphere:** 13 levels. At z = 1 the result is the closed-form
  lens of the two discs. The result is identical on a reversed executor.

Figure 5 of the better2d showcase draws these stacks.
