# API Reference: qaws_brep_ops.h

Operations on B-rep shells ([brep.md](brep.md)): faces sewn into a shell,
Booleans of two solids, a solid cut by a sheet, faces that are parts of one
surface merged.

Names are shown without precision suffix; each exists as `_f32` and `_f64`
(see [precision.md](precision.md)).

---

## What a result is

- A new shell. Its edges carry curves in space. A face that was cut is a
  trimmed surface over the input's surface, with one trim curve for each edge,
  in the order of the face's edge list; a face that was not is the input's.
- It owns the curves and surfaces made for it and shares those its inputs
  own: the inputs may be destroyed. Surfaces the caller lent to an input
  must outlive the result too.
- It holds together, or it is not returned: a solid's result with an edge
  that does not have exactly two faces running opposite ways along it gives
  `QAWS_STATUS_INVALID_TOPOLOGY`. The union of two solids
  that touch only along a line or at a point is refused so where the touch is
  seen; else both come back as they are, not joined.

## Settings and report

```c
typedef struct qaws_brep_ops_desc {
	qaws_scalar tolerance;                /* sides and vertices this close are one; 0: 1e-7 of the size (f32: 1e-4) */
	unsigned int resolution;              /* crossings are looked for at this many steps over the size; 0: 64 */
	qaws_batch_executor const* executor;  /* optional */
	qaws_progress const* progress;        /* optional */
} qaws_brep_ops_desc;

typedef struct qaws_brep_ops_report {
	qaws_scalar tolerance;                /* the one used */
	qaws_scalar gap;                      /* the farthest an edge's two trims are from each other, as sampled */
	unsigned int cut_count;               /* edges made where faces cross */
	unsigned int overlap_count;           /* pieces of one shell lying on the other */
} qaws_brep_ops_report;
```

`desc` and `out_report` may be NULL in every call. Crossing curves are
fitted within 0.02 of the tolerance. A crossing that meets a side of either
face is found however short it is; one closing inside both faces, smaller than
a step of `resolution`, can be missed.

## qaws_brep_sew

```c
qaws_status qaws_brep_sew(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report,
	qaws_surface const* const* surfaces, int const* reversed, unsigned int count,
	qaws_brep_ops_desc const* desc);
```

The shell of faces given as surfaces, trimmed or not. Sides that coincide in
space become shared edges; one running past another's end is split there.
`reversed[i]` says that a surface's normal points inward (NULL: none does).
An open sheet is a valid result. `QAWS_STATUS_INVALID_TOPOLOGY` when more
than two faces share an edge or two run the same way along it.

## qaws_brep_boolean

```c
typedef enum qaws_brep_boolean_type {
	QAWS_BREP_UNION = 0,
	QAWS_BREP_INTERSECTION,
	QAWS_BREP_DIFFERENCE                  /* a less b */
} qaws_brep_boolean_type;

qaws_status qaws_brep_boolean(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report,
	qaws_brep_shell const* a, qaws_brep_shell const* b, qaws_brep_boolean_type type,
	qaws_brep_ops_desc const* desc);
```

- `a` and `b` are closed, normals outward. Shells built from faces alone will
  do: edge lists are not read, the sides are matched in space.
- `b` may be an open sheet passing right through `a`. It then stands for the
  space behind it: the difference is the part of `a` on the side the sheet's
  normals point to, the intersection the part behind, each closed by the
  sheet. A union with a sheet is `QAWS_STATUS_INVALID_ARGUMENT`.
- An empty result is a shell without faces.
- Faces lying on one another (coplanar, parts of one cylinder) are handled.
  Faces touching tangentially along a curve that is no edge of either are not
  seen as touching there.

## qaws_brep_merge_faces

```c
qaws_status qaws_brep_merge_faces(qaws_brep_shell** out_shell, qaws_brep_ops_report* out_report,
	qaws_brep_shell const* shell, qaws_brep_ops_desc const* desc);
```

The shell with neighbouring faces that are parts of one surface made one:
those over the same surface, and those on one plane, over a quad made for
them. Edges running straight on from one another at a vertex nothing else
meets become one too. Faces meeting where a surface closes on itself stay
apart.
