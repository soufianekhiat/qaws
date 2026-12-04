# API Reference: qaws_boolean_2d.h

The Boolean operation selector for 2D regions, and the Boolean of two regions
each bounded by one closed 2D curve. For many paths, fill rules and the other
clip types see [clip.md](clip.md) and [clip_engine.md](clip_engine.md); for
seams and shatter of regions see [shatter.md](shatter.md).

```c
typedef enum qaws_boolean_op {
	QAWS_BOOLEAN_UNION = 0,
	QAWS_BOOLEAN_INTERSECTION,
	QAWS_BOOLEAN_DIFFERENCE
} qaws_boolean_op;
```

| Member | Value | Result |
|---|---|---|
| `QAWS_BOOLEAN_UNION` | 0 | in A or in B |
| `QAWS_BOOLEAN_INTERSECTION` | 1 | in A and in B |
| `QAWS_BOOLEAN_DIFFERENCE` | 2 | in A and not in B |

## qaws_boolean_2d

```c
qaws_status qaws_boolean_2d(
	qaws_curve** out_boundaries,
	unsigned int* out_count,
	qaws_curve const* region_a,
	qaws_curve const* region_b,
	unsigned int boundary_capacity,
	qaws_boolean_op operation,
	qaws_progress const* progress);
```

| Parameter | Meaning |
|---|---|
| `out_boundaries` | array of `boundary_capacity` curve pointers, filled with the result paths |
| `out_count` | the number of result paths |
| `region_a`, `region_b` | the regions' boundaries: 2D curves, closed (or treated as closed by connecting their endpoints) |
| `boundary_capacity` | room in `out_boundaries` |
| `operation` | `QAWS_BOOLEAN_UNION`, `QAWS_BOOLEAN_INTERSECTION` or `QAWS_BOOLEAN_DIFFERENCE` |
| `progress` | may be NULL: the clip's stages (`"paths"`, `"crossings"`, `"graph"`, `"faces"`, `"output"`), cancel polled through them |

- The result is one or more closed 2D curves bounding the resulting region. Each result path (outer or hole) is one
  curve: a copy of the exact piece, or a composite of pieces. Holes run clockwise.
- `QAWS_STATUS_BUFFER_TOO_SMALL` when there are more paths than `boundary_capacity` (the first ones are written).
- `QAWS_STATUS_INVALID_ARGUMENT` for a NULL argument, `boundary_capacity` 0 or an unknown operation;
  `QAWS_STATUS_INVALID_DIMENSION` for a region curve that is not 2D.
- The curves written are the caller's to destroy (`qaws_curve_destroy`).
- `QAWS_STATUS_CANCELLED` when the progress's cancel stops it; no curves are written then.

`qaws_boolean_op` has no precision; `qaws_boolean_2d` is declared for both precisions (see [core.md](core.md)).
