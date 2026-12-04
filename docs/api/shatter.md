# API Reference: qaws_shatter.h

Seams and shatter, in the sense of Houdini's Boolean "Seam" and "Shatter",
for curved surfaces in 3D and for 2D regions of curves.

- **Seams**: the curves (3D) or points (2D) where the operands cross.
- **Shatter**: operand A cut along its crossings with B into pieces, each
  told inside or outside B when B bounds a solid or region.

Names are shown without precision suffix; each exists as `_f32` and `_f64`
(see [precision.md](precision.md)). All functions are thread-safe on
immutable inputs. Concepts: [../shatter.md](../shatter.md).

---

## Seam kinds

```c
#define QAWS_SEAM_A_B 1u   /* an A element crosses a B element */
#define QAWS_SEAM_A_A 2u   /* two elements of A cross */
#define QAWS_SEAM_B_B 4u   /* two elements of B cross */
```

Bits for the `kinds` fields and the `kind` of each result.

---

## Surfaces (3D)

Operands A and B are lists of surfaces, trimmed or not: the faces of a body
or a sheet.

How it works: the batch surface intersection of every base surface
([surface_batch_intersect.md](surface_batch_intersect.md): marching and
Newton on the true surfaces, its pieces chained into curves) finds the
seams; `resolution` sets its flatness to 1/(8 `resolution`) of the scene (0:
its own 2^-9). Every curve is then given points at most 1/`resolution` (0:
64) of the scene apart, each moved onto both surfaces by Newton's method (to
`tolerance`; 0: 1e-12 of the scene, 1e-5 in f32), and broken where it leaves
either surface's trim.

Degenerate cases: two surfaces lying on each other (their normals parallel:
coplanar or tangent there) give no seam there. A seam no longer than 1e-6 of
the scene (1e-3 in f32) is a touch at a point, left out. Tangential contacts
and seams finer than the flatness are not resolved.

### Types

```c
typedef struct qaws_surface_seam_desc {
	qaws_surface const* const* a;   /* operand A's surfaces */
	unsigned int a_count;
	qaws_surface const* const* b;   /* operand B's surfaces (may be none for A_A seams) */
	unsigned int b_count;
	unsigned int kinds;             /* QAWS_SEAM_*: the seams wanted (shatter: A_B always) */
	unsigned int resolution;        /* flatness 1/(8 resolution) of the scene, points 1/resolution apart; 0: 64 */
	qaws_scalar tolerance;          /* a point's gap between the two surfaces; 0: 1e-12 (f32: 1e-5) of the scene */
	qaws_batch_executor const* executor;   /* optional: runs the pair search in parallel */
	qaws_progress const* progress;         /* optional: cancel and progress reports */
} qaws_surface_seam_desc;

typedef struct qaws_seam_point {
	qaws_vec3 position;
	qaws_scalar u1, v1;             /* on surface1 */
	qaws_scalar u2, v2;             /* on surface2 */
} qaws_seam_point;

typedef struct qaws_seam_info {
	unsigned int kind;                 /* QAWS_SEAM_* */
	unsigned int operand1, surface1;   /* operand 0: A, 1: B; the surface's index in it */
	unsigned int operand2, surface2;
	unsigned int point_count;
	int closed;
} qaws_seam_info;

typedef struct qaws_surface_seams qaws_surface_seams;       /* opaque */
typedef struct qaws_surface_shatter qaws_surface_shatter;   /* opaque */
```

### Seams

```c
qaws_status  qaws_surface_seams_create(qaws_surface_seams** out_seams, qaws_surface_seam_desc const* desc);
void         qaws_surface_seams_destroy(qaws_surface_seams* seams);
unsigned int qaws_surface_seams_get_count(qaws_surface_seams const* seams);
qaws_status  qaws_surface_seams_get(qaws_seam_info* out_info, qaws_seam_point* out_points,
	qaws_surface_seams const* seams, unsigned int index);
```

`qaws_surface_seams_create` finds the seams of the kinds asked:
`QAWS_SEAM_A_B` where a surface of A crosses one of B, `QAWS_SEAM_A_A`
(`QAWS_SEAM_B_B`) where two surfaces of A (of B) cross, not along a border
they share nor where the two lie on each other. B may be empty when only
A-A seams are wanted. A seam runs between ends (a surface's border, three surfaces
meeting) or is closed (its first point not repeated). surface1 is the lower
operand, then the lower index. Returns `QAWS_STATUS_INVALID_ARGUMENT` for no
surface, a NULL surface, or `kinds` 0.

`qaws_surface_seams_get` fills seam `index`'s description and writes its
`info.point_count` points to `out_points`, which may be NULL to read the
description only. Size the buffer from a first call with NULL.

### Shatter

```c
qaws_status  qaws_surface_shatter_create(qaws_surface_shatter** out_shatter, qaws_surface_seam_desc const* desc,
	int b_is_solid);
void         qaws_surface_shatter_destroy(qaws_surface_shatter* shatter);
unsigned int qaws_surface_shatter_get_count(qaws_surface_shatter const* shatter);
qaws_status  qaws_surface_shatter_get(qaws_surface const** out_piece, unsigned int* out_surface, int* out_inside,
	qaws_surface_shatter const* shatter, unsigned int index);
```

Every surface of A is cut along its A-B seams (`kinds` is taken as A_B)
into pieces: its domain (its trim loops, or its base's rectangle) cut along
the seams' (u, v) polylines by the clip engine's faces
([clip_engine.md](clip_engine.md)), open seams carried a little past their
ends to cross the border they stop on. Each face is a trimmed surface
([surface_trim.md](surface_trim.md)) over the A surface's base, its loops
flattened into polygons.

- `b_is_solid`: B's surfaces bound a solid with outward normals. Each piece
  is then told inside or outside B by the winding number of B's surfaces (a
  grid of `resolution`, 0: 64, per surface) at a point of it. A piece lying
  on B's boundary (cut along B's edges there) has winding 1/2, told inside.
- `qaws_surface_shatter_create` returns `QAWS_STATUS_INVALID_ARGUMENT` as
  `qaws_surface_seams_create` does, or when B has no surface.
- `qaws_surface_shatter_get` gives piece `index`: the trimmed surface
  (owned by the shatter, do not destroy it), the index of the A surface it
  was cut from, and 1 inside B, 0 outside, -1 not told (B not a solid). Any
  output may be NULL.
- A piece is valid while the shatter and A's surfaces live.

### Progress and threads

`executor` ([batch_executor.md](batch_executor.md)) runs the batch surface
intersection's pair search. `progress` ([progress.md](progress.md)) is the
batch surface intersection's: stages `"flatten"`, `"pairs"` and `"chain"`
([surface_batch_intersect.md](surface_batch_intersect.md#progress)).
Cancelled: `QAWS_STATUS_CANCELLED` and no object made. The shatter's cuts
after it are not polled.

---

## Regions (2D)

Operands are lists of paths ([path.md](path.md)). A is a region (closed
paths read with `a_rule`). B is a region (`b_rule`) or, with `b_is_region`
0, curves with no inside (open or closed paths), as a surface is in 3D.

How it works: the seams come from the batch intersection of every curve
([curve_batch_intersect.md](curve_batch_intersect.md):
`qaws_curve_batch_find_intersections_2d`, Newton on the true curves,
crossings told from touches and overlaps). The pieces come from the clip
engine ([clip_engine.md](clip_engine.md): `qaws_clip_execute`), each operand
first normalized under its own fill rule.

### Types

```c
typedef struct qaws_region_seam_desc {
	qaws_path_2d const* a;
	unsigned int a_count;
	qaws_fill_rule a_rule;
	qaws_path_2d const* b;
	unsigned int b_count;
	qaws_fill_rule b_rule;
	int b_is_region;           /* 0: B's paths are curves with no inside */
	unsigned int kinds;        /* QAWS_SEAM_*: the seams wanted */
	qaws_scalar flatness;      /* the batch intersection's chord deviation from the curves */
	qaws_scalar tolerance;     /* how close two meetings are one; 0: 1e-9 (f32: 1e-5) of the extent */
	qaws_batch_executor const* executor;   /* optional: runs the pair search (and the clips) in parallel */
	qaws_progress const* progress;         /* optional: cancel and progress reports */
} qaws_region_seam_desc;

typedef struct qaws_region_seam_point {
	qaws_vec2 position;
	unsigned int kind;                         /* QAWS_SEAM_* */
	unsigned int operand1, path1, curve1;
	qaws_scalar t1;
	unsigned int operand2, path2, curve2;
	qaws_scalar t2;
} qaws_region_seam_point;

typedef struct qaws_region_shatter qaws_region_shatter;   /* opaque */
```

### Seams

```c
qaws_status qaws_region_seams_2d(qaws_region_seam_point* out_points, unsigned int* out_count,
	qaws_region_seam_desc const* desc, unsigned int capacity);
```

The points where a curve of A crosses or touches one of B
(`QAWS_SEAM_A_B`), or two curves of one operand do (`QAWS_SEAM_A_A`,
`QAWS_SEAM_B_B`). Each carries its parameter on both curves; curve1 is the
lower operand, path and curve. B may be empty (`b_count` 0) for A-A seams.

- Not seams: where a path's curves join, a stretch two curves share (an
  overlap), and any meeting at the end of such a stretch (curves running
  together on one side there: squares sharing a side meet at its corners,
  which are no crossings).
- One point where several curves meet at one place (a crossing through a
  path's corner, squares touching at their corners).
- `flatness` is the batch intersection's chord deviation; `tolerance` (0:
  1e-9 of the extent, 1e-5 in f32) is how close two meetings are one.

- At most `capacity` points are written; `out_points` may be NULL to count.
  `*out_count` receives the number of points.
- `QAWS_STATUS_BUFFER_TOO_SMALL`: more than `capacity` points.
- `QAWS_STATUS_INVALID_ARGUMENT`: no path in A (or in B), a path without
  curves, `kinds` 0.

### Shatter

```c
qaws_status  qaws_region_shatter_create_2d(qaws_region_shatter** out_shatter, qaws_region_seam_desc const* desc);
void         qaws_region_shatter_destroy(qaws_region_shatter* shatter);
unsigned int qaws_region_shatter_get_count(qaws_region_shatter const* shatter);
qaws_status  qaws_region_shatter_get(qaws_path_2d const** out_paths, unsigned int* out_path_count, int* out_inside,
	qaws_region_shatter const* shatter, unsigned int index);
```

A's region cut along B's curves into pieces by the clip engine. Each
operand is read under its own fill rule: A's own curves where its region
lies on both sides (crossings of its paths inside it) do not cut it.

- Each piece is a region of closed paths, its outer path counter-clockwise
  and its holes clockwise, made of exact pieces of A's and B's curves.
- With B a region: A n B gives the pieces inside B (1) and A - B those
  outside (0). Every connected part is one piece; regions touching at a
  point are apart.
- With B curves with no inside (`b_is_region` 0): every face of the
  arrangement of A's boundary and B's curves inside A is a piece, not told
  inside or out (-1). A cut that only enters A (a slit) splits nothing; a
  cut along A's boundary is that boundary.
- `tolerance` is passed to the clip engine (0: its own default,
  [clip.md](clip.md)); `flatness` is not used.
- `qaws_region_shatter_create_2d`: `QAWS_STATUS_INVALID_ARGUMENT` as
  `qaws_region_seams_2d` (`kinds` is ignored).
- `qaws_region_shatter_get` gives piece `index`: its paths (outer first,
  then holes) and their count, and 1 inside B, 0 outside, -1 not told. Any
  output may be NULL. The paths and their curves are owned by the shatter
  and live until it is destroyed.

### Progress and threads

`executor` ([batch_executor.md](batch_executor.md)) runs the batch
intersection's pair search and the clips. `progress`
([progress.md](progress.md)):

- `qaws_region_seams_2d` reports the batch intersection's stages
  `"flatten"` and `"pairs"`
  ([curve_batch_intersect.md](curve_batch_intersect.md#progress)).
- `qaws_region_shatter_create_2d` reports `"normalize"` (the operands under
  their fill rules) then `"clip"` (the pieces); the clips inside poll the
  cancel only.

Cancelled: `QAWS_STATUS_CANCELLED` and no output.
