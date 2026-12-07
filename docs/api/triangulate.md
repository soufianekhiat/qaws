# qaws_triangulate.h: meshing regions of curves

Planar meshes of regions bounded by curves: constrained Delaunay
triangulation, Ruppert refinement, isotropic remeshing and
quadrangulation, with boundary and constraint vertices kept on the true
curves throughout. Meshes can also be made from arrays.

Declared for both precisions (see core.md). Thread-safe on immutable
curves; the mesh owns copies of the boundary curves.

## Types

```c
typedef struct qaws_mesh_2d qaws_mesh_2d;

/* target edge length at a point (refinement and remeshing) */
typedef qaws_scalar (*qaws_size_fn)(void* user, qaws_vec2 point);

typedef struct qaws_triangulate_desc
{
	qaws_path_2d const* paths;
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_path_2d const* constraints;
	unsigned int constraint_count;
	qaws_scalar tolerance;
	qaws_scalar min_angle;
	qaws_scalar max_area;
	qaws_size_fn size_fn;
	void* size_user;
	unsigned int max_vertices;
	qaws_progress progress;
} qaws_triangulate_desc;
```

| Field | Meaning | Zero |
|---|---|---|
| `paths`, `path_count` | the region: closed paths read with `fill_rule` | |
| `fill_rule` | how the paths are read | |
| `constraints`, `constraint_count` | optional: curves the mesh must follow inside the region (clipped to it; they may meet, not cross) | none |
| `tolerance` | boundary chord deviation | 1e-3 of the extent |
| `min_angle` | degrees, at most 33 | no refinement by angle |
| `max_area` | largest triangle area | none |
| `size_fn`, `size_user` | optional: longest edge allowed at a point | none |
| `max_vertices` | bound on the work | 4 million |
| `progress` | stages region, boundary (done of the paths), recover (of the segments) and refine (done: the vertices so far); cancel polled at each and through them ([progress.md](progress.md)) | none |

## Triangulation

```c
qaws_status qaws_triangulate_region_2d(qaws_mesh_2d** out_mesh, qaws_triangulate_desc const* desc);
void qaws_mesh_2d_destroy(qaws_mesh_2d* mesh);
```

`*out_mesh` is a new mesh owned by the caller, freed with
`qaws_mesh_2d_destroy` (NULL accepted). The paths and constraints are
borrowed for the call only.

Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a NULL
`desc` or `out_mesh`, or a non-zero count with a NULL array;
`QAWS_STATUS_CANCELLED` (no mesh); `QAWS_STATUS_ALLOCATION_FAILURE`;
statuses of the region's union.

1. **The region** is cleaned by one union (`qaws_clip_execute`) with its
   fill rule: nested loops of curves, self-crossings and overlaps resolved.
2. **Constraints** are clipped to the region (open subjects against the
   clean loops). A piece that ends on the boundary forces a boundary sample
   at that same point, so the two share a vertex.
3. **Samples.** Each curve is sampled span by span to the tolerance, which
   keeps the corners of polylines and the knots of splines. Every boundary
   vertex lies on its curve, and its curve and parameter are kept.
4. **Lattice.** Coordinates are snapped onto a lattice of 2^-48 of the
   region's extent (a move far below any tolerance), so that orientation
   and in-circle tests are exact: a double filter, then 384-bit integers.
5. **Constrained Delaunay.** Points are inserted by Bowyer-Watson. Boundary
   edges are recovered by flips; crossing constraints meet at a new vertex
   on both curves (the chords' crossing polished onto both by Newton).
6. **Inside and outside.** Triangles are kept by parity across the
   boundary. Constraint edges do not change the side.

**Refinement (Ruppert).** A triangle with an angle below `min_angle`, an
area over `max_area` or an edge longer than the size field gets its
circumcentre. A circumcentre that encroaches on a boundary edge (lies in
its diametral circle) splits that edge instead, at the parameter midpoint
on the curve, so the boundary converges to the true curves. `min_angle` up
to 33 degrees terminates for inputs without sharp corners; corners sharper
than 60 degrees keep their small angles (their triangles are not refined
below the tolerance), and `max_vertices` bounds the work in any case.

## Remeshing and quadrangulation

```c
qaws_status qaws_mesh_2d_remesh(qaws_mesh_2d* mesh, qaws_scalar target_length, qaws_size_fn size_fn, void* size_user,
	unsigned int iterations, qaws_progress const* progress);
qaws_status qaws_mesh_2d_quadrangulate(qaws_mesh_2d* mesh, int all_quads, unsigned int smoothing_iterations, qaws_progress const* progress);
```

**Remeshing (Botsch-Kobbelt)**, in place, toward edges of `target_length`
(or the size field when `size_fn` is given), `iterations` rounds of:

1. **Split** edges longer than 4/3 of the target. A boundary or constraint
   edge is split at its parameter midpoint on its curve.
2. **Collapse** edges shorter than 4/5 of the target, keeping the link
   condition, no inverted triangle, no new edge over 4/3 of the target, and
   a feature vertex only along its own feature edge.
3. **Flip** edges to Delaunay, never a feature edge.
4. **Smooth.** Free vertices move halfway to their neighbours' centroid;
   boundary and constraint vertices move along the parameter, staying on
   their curves. Corners stay.

`progress` (NULL: none): per round the stages split, collapse, flip and
smooth (done of their passes), cancel polled at each pass.

**Quadrangulation**, in place: triangles paired into convex
quadrilaterals, the best shaped pairs first, never across a boundary or
constraint edge (with augmenting paths that re-pair chains so unmatched
triangles find partners). With `all_quads`, every quadrilateral is then
split into 4 and every triangle left into 3 through edge midpoints
(boundary and constraint midpoints on their curves) and centroids, so the
mesh is quadrilaterals only. Then `smoothing_iterations` rounds of
smoothing that keep every quadrilateral convex. The triangles left (none
with `all_quads`) stay triangles. `progress` (NULL: none): the stages
pairs (done of the edges), match (of its passes), split and smooth (of the
iterations), cancel polled through them.

Both carry every vertex attribute onto the new vertices (see Vertex
attributes). Both work on a copy written back at the end, so a cancel or an
allocation failure leaves the mesh, attributes included, untouched. Statuses: `QAWS_STATUS_OK`; `QAWS_STATUS_INVALID_ARGUMENT` for a
NULL mesh (and, for remeshing, when `target_length <= 0` without a
`size_fn`); `QAWS_STATUS_UNSUPPORTED_OPERATION` on a mesh already
quadrangulated or made from arrays;
`QAWS_STATUS_CANCELLED`; `QAWS_STATUS_ALLOCATION_FAILURE`.

## Reading the mesh

```c
unsigned int qaws_mesh_2d_get_vertex_count(qaws_mesh_2d const* mesh);
qaws_vec2 qaws_mesh_2d_get_vertex(qaws_mesh_2d const* mesh, unsigned int vertex);
unsigned int qaws_mesh_2d_get_triangle_count(qaws_mesh_2d const* mesh);
void qaws_mesh_2d_get_triangle(unsigned int out_vertices[3], qaws_mesh_2d const* mesh, unsigned int triangle);
unsigned int qaws_mesh_2d_get_quad_count(qaws_mesh_2d const* mesh);
void qaws_mesh_2d_get_quad(unsigned int out_vertices[4], qaws_mesh_2d const* mesh, unsigned int quad);

int qaws_mesh_2d_get_vertex_source(unsigned int* out_curve, qaws_scalar* out_parameter, qaws_mesh_2d const* mesh, unsigned int vertex);
unsigned int qaws_mesh_2d_get_boundary_curve_count(qaws_mesh_2d const* mesh);
qaws_curve const* qaws_mesh_2d_get_boundary_curve(qaws_mesh_2d const* mesh, unsigned int curve);

unsigned int qaws_mesh_2d_get_boundary_edge_count(qaws_mesh_2d const* mesh);
void qaws_mesh_2d_get_boundary_edge(unsigned int out_vertices[2], qaws_mesh_2d const* mesh, unsigned int edge);
unsigned int qaws_mesh_2d_get_constraint_edge_count(qaws_mesh_2d const* mesh);
void qaws_mesh_2d_get_constraint_edge(unsigned int out_vertices[2], qaws_mesh_2d const* mesh, unsigned int edge);
```

- Triangles and quads give counter-clockwise vertex indices.
- `get_vertex_source`: for a vertex on the boundary or a constraint, its
  curve (an index among `get_boundary_curve`, which lists the boundary
  curves then the constraint pieces) and parameter there, returning 1;
  returns 0 for a free vertex. A vertex where two boundary curves meet
  reports the curve it starts. Either output may be NULL.
- `get_boundary_curve` returns a curve owned by the mesh, valid until it
  is destroyed.
- Boundary edges are listed each once, oriented with the region on the
  left; constraint edges each once.
- Counts are 0 for a NULL mesh. The item getters do not check their index:
  it must be below the matching count.

## Meshes from arrays

```c
typedef struct qaws_mesh_2d_desc
{
	qaws_scalar const* positions;           /* 2 per vertex */
	unsigned int vertex_count;
	unsigned int const* face_vertices;      /* each face's vertices counter-clockwise, in turn */
	unsigned int const* face_sizes;         /* 3 or 4 each; NULL: triangles */
	unsigned int face_count;
} qaws_mesh_2d_desc;

qaws_status qaws_mesh_2d_create(qaws_mesh_2d** out_mesh, qaws_mesh_2d_desc const* desc);
```

- The arrays are copied. Faces are triangles and quadrilaterals; the
  boundary edges are the edges with no face across, the region on their
  left.
- `QAWS_STATUS_INVALID_ARGUMENT` for a NULL `out_mesh` or `desc`, counts
  without arrays, a face size other than 3 or 4 or an index out of range;
  `QAWS_STATUS_INVALID_TOPOLOGY` for a vertex twice in a row in a face or a
  directed edge used twice (a non-manifold or misoriented edge).
- Such a mesh has no curves under its vertices
  (`qaws_mesh_2d_get_vertex_source` reports none), so remeshing and
  quadrangulation, which follow the curves, return
  `QAWS_STATUS_UNSUPPORTED_OPERATION` on it.

## Local edits

```c
qaws_status qaws_mesh_2d_split_edge(unsigned int* out_vertex, qaws_mesh_2d* mesh, qaws_scalar const* position, unsigned int a, unsigned int b);
qaws_status qaws_mesh_2d_collapse_edge(qaws_mesh_2d* mesh, unsigned int a, unsigned int b, qaws_scalar const* position);
qaws_status qaws_mesh_2d_flip_edge(qaws_mesh_2d* mesh, unsigned int a, unsigned int b);
qaws_status qaws_mesh_2d_split_face(unsigned int* out_vertex, qaws_mesh_2d* mesh, qaws_scalar const* position, unsigned int face);
```

Edits on triangles of any mesh (triangulated or made from arrays); the
getters above follow every edit. `position` is 2 scalars, or NULL for the
default below. `out_vertex` may be NULL.

| Edit | Does | NULL position |
|---|---|---|
| `split_edge` | a vertex on edge (a, b); the triangles on either side split in two | the edge's midpoint |
| `split_face` | a vertex inside triangle `face`, joined to its corners | the centroid |
| `flip_edge` | the edge of two triangles turned to join their other corners | |
| `collapse_edge` | a merged into b, which moves to `position` | b stays where it is |

- **Features.** Splitting a boundary or constraint edge leaves two feature
  edges; the curve's parameter interval is split in the ratio where the
  position projects on the edge, and the new vertex reports that curve and
  parameter (`get_vertex_source`). The vertex is placed at `position`, not
  moved onto the curve. A collapse that moves b keeps b's curve and
  parameter.
- **Indices.** A new vertex is the last one and new triangles are
  appended: `split_edge` keeps each side's triangle index for one of its
  halves (the one at a on the side holding a->b, at b on the other),
  `split_face` keeps the face's index for the triangle on its first edge,
  `flip_edge` keeps both indices. A collapse removes vertex a (the last
  vertex takes index a) and the edge's triangles (the last triangles take
  their slots). Feature edges keep their order, boundary edges first: a
  split one is followed by its second half, a collapsed one is removed.
- **Refusals**, `QAWS_STATUS_INVALID_TOPOLOGY` with the mesh untouched:
  any triangle that would turn clockwise or flat (a position outside the
  face, or past the triangles of the edge); flipping a boundary or feature
  edge, a quadrilateral that is not strictly convex, or onto an edge that
  exists; collapsing when the vertices next to both a and b are not just
  the corners across the edge (the link condition), when a is on a feature
  edge and (a, b) is not one, or when a is a corner (it ends feature edges
  other than two, two curves or a closed curve's ends meet there, or it
  sits on a knot of its curve) or the merged feature edge exists already.
- `QAWS_STATUS_INVALID_ARGUMENT`: a NULL mesh, a vertex or face out of
  range, no edge (a, b). `QAWS_STATUS_UNSUPPORTED_OPERATION`: the edge is a
  quadrilateral's, or a collapse touches a quadrilateral's corner.
  `QAWS_STATUS_ALLOCATION_FAILURE` leaves the mesh as it was.
- A triangulated mesh edited this way can still be remeshed and
  quadrangulated.

## Vertex attributes

```c
typedef enum qaws_mesh_2d_attribute_rule
{
	QAWS_MESH_2D_ATTRIBUTE_LINEAR = 0,
	QAWS_MESH_2D_ATTRIBUTE_NORMALIZED,
	QAWS_MESH_2D_ATTRIBUTE_NEAREST,
	QAWS_MESH_2D_ATTRIBUTE_ANGLE
} qaws_mesh_2d_attribute_rule;

typedef struct qaws_mesh_2d_attribute_desc
{
	unsigned int components;              /* 1 to 16 */
	qaws_mesh_2d_attribute_rule rule;
} qaws_mesh_2d_attribute_desc;

qaws_status qaws_mesh_2d_add_attribute(unsigned int* out_attribute, qaws_mesh_2d* mesh, qaws_scalar const* values,
	qaws_mesh_2d_attribute_desc const* desc);
unsigned int qaws_mesh_2d_get_attribute_count(qaws_mesh_2d const* mesh);
qaws_status qaws_mesh_2d_get_attribute(qaws_scalar const** out_values, qaws_mesh_2d_attribute_desc* out_desc, qaws_mesh_2d const* mesh,
	unsigned int attribute);
qaws_status qaws_mesh_2d_set_attribute(qaws_mesh_2d* mesh, unsigned int attribute, qaws_scalar const* values);
qaws_status qaws_mesh_2d_remove_attribute(qaws_mesh_2d* mesh, unsigned int attribute);
```

- Values are `components` per vertex, vertex after vertex (`add`: NULL
  for zeros; `set`: required). Attribute indices count up from 0;
  `remove` shifts later ones down.
- `get_attribute` gives a pointer into the mesh, valid until the next
  edit, and the desc; either output may be NULL.
- The edits mix values with weights: `split_edge` the edge's ends by where
  the position projects on it, `split_face` the corners barycentrically,
  `collapse_edge` a and b by where `position` projects on the edge (NULL:
  b's values kept).

| Rule | Mix |
|---|---|
| `LINEAR` | the weighted mean |
| `NORMALIZED` | the weighted mean scaled to unit length (directions) |
| `NEAREST` | the value of the heaviest-weighted vertex (ids, labels); ties: the edge's a, a collapse's b |
| `ANGLE` | radians, periodic: each value taken within a half turn of the first vertex's, the mean returned in (-pi, pi] |

- `QAWS_STATUS_INVALID_ARGUMENT` for a NULL mesh, `out_attribute`, `desc`
  or `set`'s values, components outside 1..16, an unknown rule, or an
  attribute index out of range.
- Remeshing and quadrangulation rebuild the vertices and carry every
  attribute over, its desc and index kept (`get_attribute_count`
  unchanged). Each new vertex takes its values from the mesh before the
  call, by the attribute's rule: a vertex at the exact position of a vertex
  before keeps that vertex's values bit for bit (so vertices that do not
  move keep theirs); any other mixes the corners of the triangle before
  that holds it, barycentrically; one outside every triangle before (a
  boundary or constraint vertex placed on a curved curve, or off by
  round-off) mixes the ends of the nearest edge by where it projects there.
  The triangles are bucketed on a uniform grid, so the cost stays about
  linear in the vertex count.

## Numbers

Test 91 checks these in f64 and f32:

| Case | What is checked |
|---|---|
| Square | 2 triangles, area exact |
| NURBS disc | every boundary vertex on the circle (1e-12); every free edge locally Delaunay; the area the inscribed polygon's |
| Annulus | no triangle in the hole; Euler characteristic 0 |
| Degenerate inputs | collinear and repeated points, a bow-tie under both rules, squares touching at a corner |
| Refinement | 30 degrees reached; a maximum area kept; a size field kept |
| Remeshing | disc: mean edge within 20% of the target, smallest angle above 25, area kept; annulus under a size field: topology kept |
| Constrained square | a line and a circle: no triangle across the line, its edges exactly 4 long, plain, refined and remeshed; all quads, constrained: every quad convex, none across the line |
| Crossing constraints | both diagonals: none across either, edges 8 sqrt(2) long |
| Quads on a disc | quad-dominant: at most a fifth triangles; all quads; every quad convex; boundary on the circle |
| Progress | a refined disc, remeshed and quadrangulated, as without progress; a cancel at any poll leaves no mesh |
| Edits on a square from arrays | a flip there and back; diagonal split at its midpoint, face split at its centroid, a collapse: 4, 6, 4 triangles, area 1; nine refusals (border flip, outside point, corner across an inner edge, a fold, no edge, no face, no vertex) with the mesh unchanged; boundary splits: 6 boundary edges; every directed edge once, boundary consistent; attributes: positions as a LINEAR attribute stay exact, an ANGLE across the seam mixes to pi, NORMALIZED to (sqrt(1/2), sqrt(1/2)), NEAREST takes a's id |
| Edits beside a quadrilateral | a split of its edges and a collapse onto its corner unsupported; the triangle split |
| Edits on a constrained square | boundary and constraint splits: feature edges split, new vertices on their curves; constraint flip, box-corner collapse and a boundary vertex across an inner edge refused, mesh unchanged; a free flip, a free collapse and a slide along the boundary keep area 16; remeshing, then quadrangulation (all quads, 4 smoothings), after the edits carry the attributes: positions as a LINEAR attribute equal the new vertices within 1e-9 of the extent (1e-4 in f32), a constant stays constant, NEAREST ids stay among the old ones, the 3 descs kept |

Test 129 reads an annulus through the corner-store view, before and after
quadrangulation, and edits a square made from arrays. Figure 8 of
`qaws_better2d_showcase` draws nine of these meshes.
