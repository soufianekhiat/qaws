# qaws_clip_engine.h: Boolean operations on regions of curves

Boolean operations (intersection, union, difference, xor) on regions bounded
by curves of any kind, and on polygons. This is Clipper2's `ClipperD`
working on curves. The desc, the clip types, the fill rules and the result
are qaws's `qaws_clip.h` ([clip.md](../../../qaws/docs/api/clip.md)). Use it
for floating-point regions; for exact integer polygons use
[clip_int.md](clip_int.md).

Declared for both precisions (see core.md).

## Functions

### qaws_clip_execute

```c
qaws_status qaws_clip_execute(qaws_clip_result** out_result, qaws_clip_desc const* desc);
qaws_status qaws_clip_execute_ex(qaws_clip_result** out_result, qaws_clip_desc const* desc, qaws_progress const* progress);
```

Runs one clip described by a `qaws_clip_desc` (subjects, open subjects,
clips, clip type, fill rule, flags, optional executor).

- `_ex` takes a `progress` (may be NULL, [progress.md](progress.md)): the stages `"paths"`, `"crossings"`,
  `"graph"`, `"faces"` and `"output"`, cancel polled at each and through the curve pairs of the crossings
  (`QAWS_STATUS_CANCELLED`, no result).

- Subjects and clips are regions, read with the fill rule. A region path
  that does not close is closed by a straight line.
- Open subjects are clipped by the regions.
- `*out_result` is a new `qaws_clip_result`, owned by the caller and freed
  with `qaws_clip_result_destroy`. It is NULL on failure.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` when `out_result`
or `desc` is NULL, or a non-zero count comes with a NULL array;
`QAWS_STATUS_ALLOCATION_FAILURE`; statuses of the curve evaluation and
intersection it runs.

### qaws_clip_boolean

```c
qaws_status qaws_clip_boolean(qaws_clip_result** out_result, qaws_path_2d const* subjects,
	qaws_path_2d const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule);
```

One-call helper (Clipper2's `BooleanOp`, `Union`, `Intersect`,
`Difference`, `Xor`): fills a zeroed `qaws_clip_desc` with the arguments
(no open subjects, no flags, no executor) and calls `qaws_clip_execute`.
Same statuses and ownership.

### qaws_clip_execute_batch

```c
qaws_status qaws_clip_execute_batch(qaws_clip_result** out_results, qaws_clip_desc const* descs, unsigned int count,
	qaws_batch_executor const* executor);
```

Many independent clips in one call, in parallel through `executor` (NULL:
serial).

- `out_results` has room for `count` results; result `i` belongs to
  `descs[i]` and is freed with `qaws_clip_result_destroy`.
- Each job runs serially: its own `executor` field is not used, because
  the jobs are the parallel part.
- The results come back in order, identical to one call each, whatever
  order the executor runs them in.
- All or nothing: if a job fails, its status is returned and every result
  is destroyed and set to NULL.

Statuses: `QAWS_STATUS_INVALID_ARGUMENT` when `count` is non-zero and
`descs` or `out_results` is NULL; otherwise the first failing job's status.

The same batch form exists for the other engines:
`qaws_clip_int_execute_batch` ([clip_int.md](clip_int.md)),
`qaws_offset_execute_batch` and `qaws_offset_int_execute_batch`
([offset.md](offset.md)). Test 95 runs 48 jobs of each kind serially,
backwards and interleaved, and checks every result vertex for vertex.

## How it works

1. **Hits.** One batched intersection of every input curve, including
   self-intersections, gives crossings, touches and shared stretches (see
   [curve_batch_processing.md](curve_batch_processing.md#hit-kinds)).
2. **Vertices.** Hits and curve ends within the tolerance are one vertex.
   - Lines whose ends lie within the tolerance of each other's line are
     collinear: their crossing would land anywhere along them, so they
     overlap instead. An end within the tolerance of another line's inside
     cuts it there.
   - A vertex within the tolerance of a line cuts the line there (snap
     rounding), so no line passes a vertex that clustering moved.
   - A tangent contact is only known to within about the square root of
     the hits' precision. One that near a curve's end is moved onto the end,
     where the curves meet at a corner.
3. **Edges.**
   - Each curve is cut at its vertices.
   - Edges joining the same vertices that run along each other become one
     edge, which carries the winding steps of all of them. A shared polygon
     edge is one such case, and so is an arc on a circle.
   - Edges whose steps cancel are dropped. Spikes and doubled-back
     stretches are such edges.
4. **Graph.**
   - The half-edges are sorted around each vertex by tangent angle. When
     tangents tie, the curve that bends left first goes first.
     - A tie is within 1e-5 rad, the noise of a tangent contact's angles.
       It is decided by probing each curve 1e-2 of the shorter edge along,
       so that bending beats rounding.
     - A direction along -x can come out at -pi or at pi by rounding, so
       angles that close to -pi count as pi. Tangent edges there then tie,
       instead of sorting to opposite ends of the fan.
   - A face is a cycle of "turn clockwise at the next vertex".
   - Each counter-clockwise cycle bounds a face. A clockwise cycle is the
     outside of a connected part, and belongs to the smallest face of
     another part that winds around it.
5. **Windings.** Faces get their subject and clip winding numbers by walking
   from the unbounded face (0, 0) across edges. A curve's area is closed to
   its vertices with chords, so a sliver's orientation is not lost to the
   gaps between the curve's ends and the vertices.
6. **Truth tables.** A face is inside the result by Clipper2's tables, with
   *in* meaning the fill rule holds:

   | Clip type | Inside |
   |---|---|
   | intersection | in subject and in clip |
   | union | in subject or in clip |
   | difference | in subject and not in clip |
   | xor | in exactly one |

7. **Output.**
   - The half-edges with an inside face on their left are walked into
     loops. At a vertex, the walk takes the next such half-edge clockwise.
   - Two parts touching at a point therefore come out as two paths, as in
     Clipper2.
   - Outer paths run counter-clockwise and holes clockwise.
8. **Open subjects.**
   - They are cut where they meet the regions.
   - Each piece is kept by where its middle lies: inside the clip for an
     intersection, outside both regions for a union, and outside the clip
     otherwise.
   - Crossings between open subjects do not cut them, as in Clipper2.

## Numbers

Test 84 checks these against closed forms:

- Two squares, with every clip type.
- Squares sharing an edge (one rectangle), touching at a corner (two
  paths), and identical.
- A pentagram under each fill rule.
- A square with a hole and an island, at depths 0, 1 and 2.
- Two circles: the lens area, in NURBS pieces.
- A circle minus a square.
- A line clipped by a square.
- The z callback.

`qaws_better2d_showcase` (figure 2) runs 12 operations on polygons, NURBS
ellipses and cubic B-spline blobs in 12 ms.
