# B-rep Shells and Trimmed Surfaces

This page covers the two structures qaws uses to build bodies out of surfaces:

- A **B-rep shell** (`qaws_brep.h`) records which faces, edges and vertices make up a body and how they connect.
- A **trimmed surface** (`qaws_surface_trim.h`) restricts one surface to a region of its parameter space.

Signatures are in [api/brep.md](api/brep.md) and [api/surface_trim.md](api/surface_trim.md).

> Names are given without their precision suffix. Each one exists as `name_f32` and `name_f64`; see
> [precision.md](precision.md).

## The shell

A `qaws_brep_shell` represents a solid or a sheet as a set of faces:

- A **vertex** is a 3D position.
- An **edge** joins a start vertex and an end vertex. It can optionally carry a 3D curve (`curve_3d`).
- A **face** is a surface, optionally trimmed, with a flag `is_reversed` that marks a normal pointing inward. It also
  holds an ordered list of its edges, each with an orientation of +1 or -1.

All ids are dense indices in order of creation, and `QAWS_BREP_INVALID_ID` marks "none".

### How faces and edges connect

Each edge has two sides:

- A face that uses the edge with orientation +1 sits on its left.
- A face that uses it with orientation -1 sits on its right.

`qaws_brep_add_face` refuses (`INVALID_ARGUMENT`) a face whose edge side is already taken, so an edge never has more
than two faces. An edge with one face is a boundary edge. These two sides are what the header calls the half-edges of
the edge: half-edge `2e` is edge `e`'s use on its left face (from `v_start` to `v_end`), `2e + 1` its use on its right
face (from `v_end` to `v_start`). `qaws_brep_get_face_halfedge` gives a face's first half-edge and
`qaws_brep_get_halfedge` its face, next and previous half-edges in the face's edge list (its loop when the edges were
given in loop order), twin, origin and target, so a loop or the faces around a vertex can be walked without searching
the edge lists.

### Loops

A face with holes has several loops. `qaws_brep_add_face_loops` takes them one after another, the outer one first, and
`qaws_brep_get_face_loop` gives them back. Half-edges then go round their own loop.

### Solids side by side

A shell can also stand for several solids that share walls. After `qaws_brep_allow_walls` an edge may have any number of
faces, and a wall between two solids is a single face:

- `qaws_brep_get_edge_uses` lists every face on an edge, with the way each runs along it. The left and right face are only
  the first on each side then.
- A **region** is one of the parts the faces cut space into: solid, empty, or the outside. Each face has one in front of it
  (where its normal points, turned over when `is_reversed`) and one behind it. The shell keeps what
  `qaws_brep_add_region` and `qaws_brep_set_face_regions` tell it; it does not work regions out.
- `qaws_brep_compute_volume` then counts the solid regions, walls between them left out, and
  `qaws_brep_compute_region_volume` one region, `qaws_brep_compute_moments` its
  centroid and second moments too.

A void inside a solid is a region too, its faces turning their front into it.

### Building a shell

Build a shell bottom-up:

1. `qaws_brep_create` makes an empty shell.
2. Add the vertices.
3. Add the edges, which reference existing vertices.
4. Add the faces, which reference existing edges.

The shell copies its own records (positions, edge lists, orientations). It **borrows** the surfaces and curves: they
must outlive the shell, and `qaws_brep_destroy` does not free them. Shell memory comes from the allocator chain in
[memory.md](memory.md). There is no `_ex` variant.

### Queries

- **Counts:** the number of vertices, edges and faces.
- **One entity:** a vertex position, a face's surface, an edge's vertices, an edge's left and right faces.
- **Adjacency lists:** a face's edges, the edges at a vertex, the faces at a vertex (without duplicates).

List queries follow the library's buffer convention. They return the count through `out_count`, and if the output
array is NULL they only count. When the array is smaller than the list, they return `BUFFER_TOO_SMALL`. An id that is
out of range returns `OUT_OF_RANGE`.

### Validation and measures

`qaws_brep_validate` returns a set of `qaws_brep_validation_flags`:

- `NOT_CLOSED`: some edge lacks a face on one side. With walls, some edge has a single face.
- `NOT_MANIFOLD`: some edge has the same face on both sides, more than two faces, or two running the same way.
- `NOT_ORIENTABLE`: two faces traverse a shared edge in the same direction.
- `HAS_DEGENERATE`: an edge is shorter than `QAWS_EPSILON`, or a face has fewer than 3 edges.
- `HAS_OPEN_LOOP`: in a loop given as one, an edge does not start where the one before it ends.

The measures:

- `qaws_brep_euler_characteristic` returns V - E + F, which is 2 for a closed genus-0 shell.
- `qaws_brep_compute_surface_area` sums the faces' areas: `qaws_surface_compute_area` for a whole face, an integral
  round the trim loops for a trimmed one.
- `qaws_brep_compute_volume` applies the divergence theorem. Each face's integral is taken round its trim loops (its
  domain's border when it has none) by Green's theorem, with Gauss points on every span of every trim curve, so a
  trimmed face counts for what is left of it; over a flat parallelogram the inner integral is known and nothing is sampled. A reversed face counts with its normal flipped. The function returns the
  absolute value. It is meaningful only for closed shells.

## Trimmed surfaces

`qaws_surface_create_trimmed` wraps a base surface with trim loops in (u, v):

- A `qaws_trim_loop` is a closed sequence of 2D curves.
- An outer loop (`is_outer = 1`) keeps the points inside it. A hole loop removes the points inside it.
- With no outer loop, the whole domain is kept.

The trimmed surface copies the loop arrays but **borrows** the base surface and the trim curves. Both must outlive it.
The `_ex` variant takes an allocator (see [memory.md](memory.md)).

### Domain and evaluation

The trimmed surface's domain is its base's:

- Evaluation clamps (u, v) to that rectangle and evaluates the base there.
- Evaluation does not test the trim. Every function that evaluates a surface sees the whole base.

### Testing a point against the trim

`qaws_surface_trim_contains(u, v)` tests a point against the trim:

1. Each loop is sampled at 100 points per curve into a polygon.
2. The point passes a loop when the polygon's winding number around it is non-zero.
3. The point is inside when it is inside every outer loop and inside no hole.

The test is approximate near the loops, to the resolution of that sampling. The function allocates nothing and is
safe to call from several threads.

## How the two fit together

A B-rep face takes any `qaws_surface`, and a trimmed surface is the usual face geometry. The pieces that
`qaws_surface_shatter_create` returns are trimmed surfaces over the cut surface's base, with polygonal loops (see
[shatter.md](shatter.md)), so they can be used as faces directly. Shatter also reads the trims of its trimmed input
surfaces: seam points outside a trim are dropped.
