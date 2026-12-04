# qaws_surface_intersect.h: surface-surface intersection by marching

The intersection curves of two surfaces, found by a marching method with
Newton refinement. Each result point carries its parameters on both
surfaces and its 3D position. `qaws_ssi_point` is also the point type of
the batched surface intersections
([surface_batch_processing.md](surface_batch_intersect.md)), which are
the better choice for many surfaces or when branches must not be missed.

Declared for both precisions (see core.md).

## Types

```c
typedef struct qaws_ssi_point
{
	qaws_scalar u1, v1;   /* parameters on surface A */
	qaws_scalar u2, v2;   /* parameters on surface B */
	qaws_vec3 position;    /* 3D intersection point */
} qaws_ssi_point;

typedef struct qaws_ssi_curve
{
	qaws_ssi_point* points;
	unsigned int point_count;
} qaws_ssi_curve;

typedef struct qaws_ssi_desc
{
	qaws_surface const* surface_a;
	qaws_surface const* surface_b;
	qaws_scalar tolerance;          /* convergence tolerance (0 = default 1e-6) */
	unsigned int grid_samples;      /* seed grid density per axis (0 = default 20) */
	unsigned int max_march_steps;   /* max steps per curve (0 = default 500) */
	qaws_scalar step_size;          /* march step size (0 = auto) */
} qaws_ssi_desc;
```

| Field | Meaning | Zero |
|---|---|---|
| `surface_a`, `surface_b` | the two surfaces (borrowed for the call) | (required) |
| `tolerance` | Newton convergence tolerance | 1e-6 |
| `grid_samples` | seed grid density per axis | 20 |
| `max_march_steps` | maximum steps per curve, in each direction | 500 |
| `step_size` | march step size | 1 / `grid_samples` |

A `qaws_ssi_curve` is a run of `point_count` points in the caller's
point buffer.

## qaws_surface_intersect

```c
qaws_status qaws_surface_intersect(
	qaws_ssi_curve* out_curves,
	unsigned int* out_curve_count,
	qaws_ssi_point* point_buffer,
	unsigned int curve_capacity,
	unsigned int point_capacity,
	qaws_ssi_desc const* desc);
```

| Parameter | Meaning |
|---|---|
| `out_curves` | caller-provided array of `curve_capacity` curves |
| `out_curve_count` | receives the number of curves found (at most `curve_capacity`) |
| `point_buffer` | caller-provided buffer of `point_capacity` points; every curve's `points` points into it |
| `desc` | the two surfaces and the march settings |

1. **Seeds.** Each surface is sampled on a `grid_samples` x
   `grid_samples` grid of cell centres over the parameter square [0, 1] x
   [0, 1]; pairs of samples closer than the larger surface diagonal over
   `grid_samples` are refined by Newton onto both surfaces, duplicates
   dropped (at most 1000 seeds).
2. **March.** From each unused seed, the curve is marched forward and
   backward along the intersection, each step corrected by Newton, and
   assembled as backward points (reversed), the seed, forward points.

The buffers bound the output silently: marching stops when `curve_capacity`
curves are written or fewer than 3 points remain, and a curve that does not
fit is truncated. No seeds gives 0 curves and `QAWS_STATUS_OK`.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`desc`, `out_curves`, `out_curve_count`, `point_buffer` or surface, or a
zero capacity; `QAWS_STATUS_ALLOCATION_FAILURE`.

The points are written into the caller's buffers; nothing is allocated
for the caller.
