# Seams and Shatter

This page covers `qaws_shatter.h`. It works in 3D on curved surfaces and in 2D on regions of curves. Both versions
answer two questions:

- **Seams:** where do the operands cross?
- **Shatter:** what are the pieces of operand A when it is cut along those crossings, and is each piece inside or
  outside operand B?

These match the "Seam" and "Shatter" modes of Houdini's Boolean node. Signatures are in
[api/shatter.md](api/shatter.md).

> Names are given without their precision suffix. Each one exists as `name_f32` and `name_f64`; see
> [precision.md](precision.md).

## Surfaces

### Inputs

`qaws_surface_seam_desc` holds:

- **A and B.** Each is a list of surfaces, trimmed or not, such as the faces of a body or a sheet. B may be empty when
  only A-A seams are wanted.
- **`kinds`.** Which seams to compute: `QAWS_SEAM_A_B`, `QAWS_SEAM_A_A`, `QAWS_SEAM_B_B`.
- **`resolution`.** Sets the batch surface intersection's flatness to 1/(8 `resolution`) of the scene (its own 2^-9
  when 0) and the spacing of seam points to at most 1/`resolution` of the scene (64 when 0).
- **`tolerance`.** The largest gap allowed between the two surfaces at a seam point (1e-12 of the scene by default,
  1e-5 in f32).

### How seams are found

1. The batch surface intersection of every base surface (see
   [api/surface_batch_intersect.md](api/surface_batch_intersect.md)) marches along the true surfaces with Newton's
   method and chains its pieces into curves.
2. Every curve is given points at most 1/`resolution` of the scene apart.
3. Newton's method moves each point onto both surfaces, to `tolerance`.
4. A curve is broken where it leaves either surface's trim.

### Seam output

Each seam is a curve that either runs between two ends (a surface border, or a point where three surfaces meet) or is
closed. A closed seam does not repeat its first point. `qaws_seam_info` gives the seam's kind, its two surfaces and
their operands, and its point count. Each `qaws_seam_point` carries a position and its (u, v) on both surfaces.
Surface 1 is from the lower operand, then the lower index. A-A and B-B seams leave out crossings along a border that
the two surfaces share. No seam is made where two surfaces lie on each other (their normals parallel: coplanar or
tangent there).

### Shatter

`qaws_surface_shatter_create` cuts every surface of A along its A-B seams. The surface's domain (its trim loops, or
its base's rectangle) is cut along the seams' (u, v) polylines into the clip engine's faces (see
[api/clip_engine.md](api/clip_engine.md)). An open seam is carried a little past its ends so it crosses the border it
stops on. Each face is a piece: a trimmed surface (see [brep.md](brep.md)) over the A surface's base, its loops
flattened into polygons.

- **Inside or outside.** With `b_is_solid`, B's surfaces must bound a solid with outward normals. Each piece is then
  marked inside or outside B by the winding number of B's surfaces (a grid of `resolution`, 64 by default, per surface)
  at one of its points. `qaws_surface_shatter_get` reports 1 for inside, 0 for outside, or -1 when B is not a solid.
- **Ownership.** The shatter owns its pieces. A piece stays valid while the shatter and A's surfaces live.

### Robustness

- **Touches.** A seam no longer than 1e-6 of the scene (1e-3 in f32), such as a touch at a point, is left out.
- **Surfaces on each other.** Where two surfaces lie on each other, no seam is made there.
- **Surfaces on B's boundary.** A piece lying on B's boundary is cut along B's edges there. Its winding number is 1/2,
  and it is marked inside.
- **Limits.** Tangential contacts and seams finer than the flatness are not resolved.

## Regions

### Inputs

`qaws_region_seam_desc` works on paths (see [regions_2d.md](regions_2d.md)):

- **A** is a region: closed paths read with `a_rule`.
- **B** is a region read with `b_rule`. With `b_is_region = 0`, B is instead a set of curves with no inside (open or
  closed paths), the way a surface is in 3D. B may be empty when only A-A seams are wanted.
- **`flatness`** is the batch intersection's chord deviation from the curves.
- **`tolerance`** is how close two meetings are to count as one (1e-9 of the extent by default, 1e-5 in f32). Shatter
  passes it to the clip engine instead.

### How it works

Seams come from the batch intersection of every curve (`qaws_curve_batch_find_intersections_2d`, see
[api/curve_batch_intersect.md](api/curve_batch_intersect.md)): Newton's method on the true curves, with crossings told
apart from touches and overlaps. Pieces come from the clip engine (`qaws_clip_execute`, see
[api/clip_engine.md](api/clip_engine.md)): each operand is first normalized under its own fill rule.

### Seams

`qaws_region_seams_2d` returns crossing points, not curves. Each point carries:

- its kind (`A_B`, `A_A`, `B_B`);
- the operand, path, curve and parameter on both curves.

Points where a path's own curves join are not seams. Several curves meeting at one place give one point. The call counts
the points when `out_points` is NULL, and returns `BUFFER_TOO_SMALL` when there are more than `capacity`.

### Shatter

`qaws_region_shatter_create_2d` cuts A's region along B's curves into pieces:

- **What cuts A.** Each operand is read under its own fill rule, so A's own curves do not cut it where its region lies
  on both sides of them, such as crossings of its paths inside it.
- **Piece shape.** Each piece is a region of closed paths. The outer path runs counter-clockwise and holes run
  clockwise.
- **Exact curves.** A piece's curves are exact pieces of A's and B's curves.
- **B a region.** A n B gives the pieces inside B (1) and A - B the pieces outside (0). Every connected part is one
  piece; regions touching at a point are apart.
- **B curves with no inside.** With `b_is_region = 0`, every face of the arrangement of A's boundary and B's curves
  inside A is a piece, not marked inside or outside (-1). A cut that only enters A (a slit) splits nothing, and a cut
  along A's boundary is that boundary.
- **Ownership.** The shatter owns the paths and their curves.

### Degenerate meetings

- A stretch two curves share (an overlap) is not a seam, nor is any meeting at the end of such a stretch: squares
  sharing a side meet at its corners, which are not crossings.
- A meeting where the curves only touch gives one seam point.
- Several curves meeting at one place (a crossing through a path's corner, squares touching at their corners) give one
  seam point.

## Errors and threading

`INVALID_ARGUMENT` is returned for no surface, a NULL surface, a path without curves, or `kinds == 0`. Shatter also
returns it when B has no surface or path. Region shatter ignores `kinds`.

All of these functions only read their inputs, so they are safe to call from several threads on shared surfaces and
curves. Seams and shatter objects do not change after they are created, so several threads may read them at once.

`executor` ([api/batch_executor.md](api/batch_executor.md)) runs the batch intersections' pair search and the 2D clips.
`progress` ([api/progress.md](api/progress.md)): surface seams and surface shatter report the batch surface
intersection's stages `flatten`, `pairs` and `chain` (the shatter's cuts after it are not polled); 2D seams report the
batch curve intersection's `flatten` then `pairs`; 2D shatter reports `normalize` then `clip`, the clips inside polling
the cancel only. Cancelled: `QAWS_STATUS_CANCELLED` and no object made.
