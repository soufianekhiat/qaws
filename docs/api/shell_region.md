# qaws_shell_region.h: curves and regions across shell faces

`qaws_shell_region.h` carries the surface toolkit
([surface_region.md](surface_region.md)) over the shared edges of a shell: a
cube of patches, a sphere of hemispheres, a network of NURBS or trimmed
faces. Declared for both precisions (see [core.md](core.md)). The full list
of signatures is in [Reference](#reference).

```c
qaws_shell_atlas* atlas;
qaws_shell_atlas_create(&atlas, surfaces, n, 0);        /* or _create_from_brep, _create_trimmed */

qaws_shell_curve* c;
qaws_shell_curve_create_geodesic_circle(&c, atlas, centre, r, 0);
qaws_shell_region* region;
qaws_shell_region_create(&region, atlas, &c, 1);
qaws_shell_region_get_area(&area, region);
qaws_shell_region_clip(&u, a, b, QAWS_CLIP_UNION, NULL);
qaws_shell_exp(&q, &velocity, &crossings, atlas, p, direction, length);
```

## The atlas

- **Shared edges.** Two faces share an edge where a side of one face's
  parameter domain coincides in space with a side of another's (sampled
  along the side, in either direction).
- **Not edges.** A side along a closed direction is a seam, and a side that
  is one point is a pole; neither counts as an edge.
- **Orientation.** The faces must be oriented alike, with each shared edge
  running opposite ways round the two faces. Otherwise creation returns
  `INVALID_ARGUMENT`.
- **Crossing.** A point crossing an edge goes to the neighbour's side point
  at the same place in space, found by Gauss-Newton along that side.

## Geodesics over edges

- **Integration.** On each face the geodesic is integrated as in
  `qaws_surface_region.h`. Where it leaves the domain, the exit is found by
  bisection on the length.
- **Continuation.** The direction keeps its component along the edge and
  its component across it, the latter turned into the next face's tangent
  plane. This is the straightest continuation: across a smooth join it is
  the geodesic itself, and across a crease (a cube's edge) it unfolds the
  two faces about the edge.
- **Vertices.** A geodesic reaching a face's corner, a vertex of the shell,
  is not continued and returns `OUT_OF_RANGE`.

## Circles and regions

- **Circles.** A geodesic circle is the rays of the exponential map across
  faces. The angles where it changes face are found by bisection. Each
  face's run is a (u, v) Hermite curve through ray ends, with derivatives
  by differences in the angle, refined until its midpoints agree with the
  rays.
- **Regions.** A region is a `qaws_surface_region` on each face. On a face,
  the runs are joined along the face's sides, counter-clockwise from where
  one leaves to where the next comes in (round corners on open faces; along
  a closed direction's side as one circuit). A face without runs is inside
  or outside as its neighbour's side says.
- **Measures and Booleans.** Areas and Booleans go face by face. The
  perimeter leaves out the stretches along shared sides.

## Checks (test 107, f64)

| Check | Agreement |
|---|---|
| Cube of six flat faces: shared edges found | 12 |
| Cube: a straightest ray over an edge against the unfolded line | 2e-12 |
| Cube: circles over one edge and over two by a vertex against pi r^2 (area) and 2 pi r | 1e-11 |
| Cube: two circles over edges, union + intersection - both | 8e-14 |
| Two hemispheres: a circle over the equator against the cap and 2 pi sin r | 8e-12 |
| Two hemispheres: a great circle over the equator twice, back at its start | 2e-12 |
| Cube: a geodesic disk round a corner against the unfolded cone of angle 3 pi/2 | 5e-11 |
| Saddle (five squares round a vertex, angle 5 pi/2): a disk through it against pi r^2 + (pi/4)(r - rho)^2 | 3e-11 |
| Monkey saddle (six squares, angle 3 pi): a disk through the vertex against pi r^2 + (pi/2)(r - rho)^2 | 5e-11 |
| Monkey saddle of hypars (curved faces): the disk at two tolerances; warped either way | 1.4e-7; 0 |
| Monkey saddle of bicubic patches (curved faces and edges): two disks through the vertex, union + intersection - both; against the f64 disks in f32 | 1e-9; 1.3e-5 |

In f32 the same checks hold to 3e-5. Figure 23 shows a fan of straightest
geodesics over a cube's edges, circles over edges and their union, and
circles across two hemispheres, a disk round a cube corner and a disk
through a saddle vertex. Figure 24 shows disks through saddle vertices: five
and six faces round a vertex, flat and bent into bicubic patches, rays
parting at the vertex, and on the bent monkey saddle two disks through the
vertex under union, intersection, difference and exclusive-or, the surfaces
shaded and drawn back to front.

## Trimmed faces

`qaws_shell_atlas_create_trimmed(&atlas, faces, n, 0)` takes each face as a
surface and, optionally, loops of (u, v) curves bounding it
(`qaws_shell_face_desc`). Each curve of a loop is one side of the face.

- **Orientation.** Loops are turned to keep the face on their left: a loop
  inside an even number of others runs counter-clockwise, its holes
  clockwise. A loop that does not close is refused (`INVALID_ARGUMENT`), as
  is a ray's, circle's or disk's start off its trimmed face.
- **Closed surfaces.** On a surface closed in u (or v) a loop is given in
  continuous (u, v), and may cross the seam (a hole on it) or wrap round
  once (a cylinder's rim: a line from (0, v) to (1, v)). It closes up to
  whole periods. Inside is then by the crossings of a ray across the closed
  direction over the copies of the point, and each loop is turned so that
  the point just left of it is inside. Exits and region walks follow the
  copy of the trim the geodesic meets.
- **Closed both ways.** On a torus the loops are taken as given (the face
  on their left: there is no outside to tell by). Inside is by the
  crossings on the way from a point just left of the first loop to the
  nearest copy of the point.
- **Edges.** A trim curve meets any other face's side (a trim curve or a
  side of an untrimmed domain) where every point of each lies within the
  tolerance of the other, whatever the two parametrisations. A plate's hole
  meets the top of a tube, a square's circular hole meets a disk of another
  surface.
- **Inside.** A point is inside a trimmed face by its loops' polygons (128
  points per curve) away from the curves; within the polygons' sag of a
  curve, by which side of the curve itself it lies on.
- **Crossing.** Where a geodesic leaves a trimmed face, its exit is solved
  with the trim curve by Newton on (length, curve parameter); the crossing
  then takes the curve's own tangent and outward conormal.
- **Corners.** A join of two trim curves is a vertex of the shell where the
  boundary turns or the neighbour changes; a smooth join with one
  neighbour (a circle given as one curve) is not.
- **T-junctions.** A side running through another side's end (one long
  side meeting two faces side by side) is split there, so every edge joins
  whole sides: a trim curve into stretches of itself, and an untrimmed
  face's side by turning the face into one trimmed by its domain (a face
  closed in u or v by its two rims, loops wrapping round once). The T
  point is a vertex (its sides' neighbours differ). This holds for
  `qaws_shell_atlas_create` as well.
- **Seams.** A disk's or circle's centre on a seam (to a rounding) is taken
  1e-10 of the period off it (1e-5 in float): the rays from it along the
  seam would meet whatever starts there exactly. A region's boundary along
  a seam (the clip's cut into the period cell) is not in its perimeter.
- **Faces without runs.** A face no boundary crosses is inside or outside as
  a neighbour's region is just inside their shared side, at five places
  along it (a region only touching the side does not count).
- **Regions.** A region's runs on a trimmed face are closed along the trim
  loops (stretches of the trim curves between them); a hole no run touches
  is taken out where the region holds it.

| Check (test 108, f64) | Agreement |
|---|---|
| Plane split by a circle (two trimmed faces of two surfaces): a ray over the disk and out against the straight line | 1e-15 |
| The same: a disk across the circle against pi r^2 and 2 pi r; each face's part against the lens | 3e-12; 6e-12; 2e-12 |
| Plate with a hole and a tube: three straightest rays into the tube against the helices of the unrolled cylinder | 7e-15 |
| Cube of planes trimmed to its faces: circles over one and two edges against pi r^2 and 2 pi r | 5e-11 |
| The same: a disk round a corner against the untrimmed cube's | 2e-12 |
| T-junction (a 2 x 1 face meeting two unit faces, flat and as walls): three disks against pi r^2 and 2 pi r | 1e-10 |
| The same: a disk on a wall just touching the edge below it stays on its wall | 4e-11 |
| Cylinder trimmed by its rims and a hole on the seam, the hole's disk of the same surface: three disks against pi r^2 and 2 pi r (unrolled) | 2e-9 |
| The same: a ray over the hole's disk and the seam against the unrolled line | 2e-15 |
| Tube capped by one disk or by two half disks (T points on the rim): disks over the rim alike either way and round the tube | 2e-12 |
| Torus with a hole where its seams cross and the hole's disk: disks over the hole and a ray against the whole torus | 5e-11; 2e-14 |

In f32 the same checks hold to 3e-5. Figure 25 shows the split plane, the
plate and tube (helices through the hole, a disk over the rim, a union with
a disk inside the tube) and the trimmed cube.

## Shortest paths round holes

`qaws_shell_curve_create_shortest_path(&curve, atlas, p0, p1, tolerance, progress)`
gives the shortest path between two points. A ray stops at a hole's rim
(a free trim loop); the shortest path goes round the hole instead.

- **Clear.** It aims the geodesic from p0 at p1 by Gauss-Newton on its
  angle and length, each step halved while it leaves the domain or misses
  by more. If no hole stops that geodesic, it is the path.
- **Seeded by a distance field.** On a closed or curved shell the chord
  can lead to a longer geodesic, or none. Dijkstra on a 40 x 40 grid per
  face (eight neighbours, the faces' boundary nodes joined across shared
  sides) gives a path; the geodesic is aimed at its points at each eighth
  of its length in turn, each aim starting from the last, then at p1. The
  shorter of the two clear geodesics wins; when the chord's is stopped by
  a hole, the seeded one is a candidate against the holes' graph below.
- **Ends on the holes' face.** It builds a graph and searches it with
  Dijkstra.
  - **Nodes:** the two ends and places on the holes' rims.
  - **End to hole:** geodesics from an end that touch a hole. The touching
    places are found on the surface itself: the tangency (the cross product
    of the arrival velocity with the rim's tangent) changes sign over 64
    places round the loop, and a secant step refines each sign change.
  - **Hole to hole:** geodesics touching two holes. Both tangencies change
    sign within a cell of a 24 x 24 grid of rim places, and Newton on the
    two places refines each one.
  - **Rims:** the stretches of each rim between its nodes, either way.
  - **Which holes:** the graph starts with the hole that stops the aimed
    geodesic. A hole that one of the candidate geodesics runs into is
    added, and the graph is rebuilt (up to 6 holes). A geodesic that runs
    through a hole is not an edge.
- **An end on another face.** It uses the traced rays that graze the one
  hole, found by bisection between hitting it and passing it, joined along
  its rim.
- **Other geodesics.** It also aims from a fan of 32 first angles. A
  geodesic that is clear of the holes and shorter than the taut string
  wins. On a torus this can be the path over the tube, past the hole.

| Check (test 108) | f64 | f32 |
|---|---|---|
| Plate with a round hole: three paths round it and one clear of it, against the taut string (tangents and the arc) | 1e-11 | 6e-7 |
| Two and three holes in a row, ends beyond them: against the closed form (tangents, arcs to the tops, segments between) | 3e-13 (bound 1e-9) | 4e-7 (bound 1e-5) |
| An end on a coplanar neighbouring face: against the unfolded taut string | bound 1e-6 | bound 1e-4 |

The cylinder with a hole on its seam matches the unrolled taut string to
1e-12.

Limits:
- With an end on another face, only one hole may lie between the ends.
- The fan and the seed do not search every geodesic. The seed follows the
  grid's shortest route, within a cell of the true one, and a geodesic in
  another homotopy class shorter by less than the grid's error can be
  missed.
- Bitangents assume convex holes. A concave hole's touching geodesics are
  still checked against the trims.

## Sampling and meshing

```c
qaws_shell_region_sample(points, xyz, region, count, &desc);   /* shell points (face, uv) and in space */
qaws_shell_region_triangulate(&mesh, region, &mesh_desc);      /* one mesh across the faces */
```

- **Sampling.** The count is shared out between the faces by their parts'
  areas, with the remainders going to the largest fractions. Each face's
  part is then sampled as `qaws_surface_region_sample`, with the seed moved
  on per face; its progress gets the cancel only (each face's stages would
  start over).
- **Meshing.** Each face's part is meshed as
  `qaws_surface_region_triangulate`, with one edge length for all faces:
  the desc's, else 1/30 of the square root of the region's area. Then:
  - vertices meeting in space are welded (within 1e-6 of the edge length,
    1e-3 in f32);
  - each face's boundary edges are split at the other faces' boundary
    vertices lying on them (within twice the boundary tolerance of the
    chord), the triangle on the edge fanned from its far vertex. There are
    no T-junctions where faces meet: the mesh is conformal.

  Triangles run counter-clockwise about the faces' S_u x S_v. A vertex
  keeps the (face, uv) of the face that made it.

| Check (test 111) | f64 | f32 |
|---|---|---|
| A disk round a cube's corner (three faces): the mesh's area against the region's | 1e-5 | 3e-4 |
| The same: edges in one triangle add up to the perimeter (no cracks); no edge in three triangles | 6e-6 | 2e-4 |
| Samples: all inside; each face's count within one of its share by area | yes | yes |

Figure 29 shows the mesh and the samples.

## Offsets

```c
qaws_shell_region_offset(&out, region, distance, 0, NULL);   /* > 0 grown, < 0 shrunk */
```

The points within the distance of the region (grown), or its points
farther than |distance| from its boundary (shrunk), measured along the
shell.

- **Fronts.** Each boundary piece (a curve of a face's part that is not
  along a shared side or a seam's cut) has a front: its points carried
  |distance| along their conormal, outward when growing and inward when
  shrinking, across edges by the straightest continuation. The front is
  fitted per face the way shell circles are: the faces met at 32 places,
  the changes of face found by bisection, and each run a Hermite curve.
- **Open pieces.** Each gives a strip: the piece backwards, the conormal ray
  at its start, the front, and the ray back at its end. A piece end on a
  shared side is pulled back by 10 times the edge tolerance, as a fraction
  of the piece, because a front started on the side rounds off the face in
  f32. When shrinking, the loop is turned round.
- **Closed pieces** (a path of one curve). The front alone bounds the
  result: united with it when growing, met with it when shrinking. This
  avoids a strip with a slit, which the f32 clip mishandles.
- **Joins.** A geodesic disk of the distance at every piece's start gives
  the round joins, and covers the hair at shared sides.
- **Result.** When growing: the region united with the strips, disks and
  fronts. When shrinking: the region met with the closed fronts, less the
  strips and disks.
- **Vertices.** A front point that lands on a shell vertex by a rounding is
  taken a hair to either side.

| Check (test 111) | f64 | f32 |
|---|---|---|
| Geodesic disks grown by 0.25 (two across edges, one round a cube's corner) against the disks of r + 0.25 | 7e-10 | 5e-6 |
| The two without a vertex inside, shrunk by 0.25, against the disks of r - 0.25 | 2e-10 | 1.1e-5 |

Shrinking a disk round a cube's corner leaves 0.0025 more than the disk
of r - d, the same in f32 and f64. Near a cone point, some points are
farther from the boundary than r minus their distance from the centre,
because the geodesics through the vertex do not extend. No closed form
checks that case. Figure 29's third panel shows it.

Limits:
- A boundary piece must curve less than 1/|distance| towards its front;
  cusps are not handled.
- Each piece adds a disk and a strip to the union, so a boundary of many
  pieces is slow (20 s for the disk round the corner in f64).

## Thin holes

On a trimmed face a trace step goes no further than the nearest free trim
piece, and no less than a thousandth of a step. A hole far smaller than a
step can no longer fall between two steps: test 108 stops rays at holes
0.016, 0.006 and 0.002 across, against a step of 0.2. The nearest piece is
the polygon's point when Newton runs to the far side of a tight bend.

## Limits

- Rays that hit a vertex exactly stop there; disks round vertices go
  through `qaws_shell_region_create_geodesic_disk`.

## Disks round vertices

`qaws_shell_region_create_geodesic_disk(&region, atlas, centre, r, 0, progress)` gives
the points within r along the shell, vertices included.

- **Vertex directions.** Rays passing either side of a shell vertex part, so
  the circle's end point jumps there. Those jumps are found among 256 rays
  and pinned down by bisection on the angle.
- **Sectors.** The disk is the union of sectors between the vertex
  directions, stopping 1e-10 rad either side of each (1e-4 in float) and
  none wider than a quarter turn. Each sector is a ray out, the circle's arc
  and a ray back.
- **Behind a convex vertex.** Behind a cube's corner (a cone of angle
  3 pi/2), the sectors on the two sides overlap where the disk is reached
  both ways round, and the union is the disk.
- **Behind a saddle vertex.** Round a vertex with more than 2 pi of angle
  (five squares round it, 5 pi/2), the rays either side of the vertex
  direction part and leave a gap behind it. Every point within r - rho of
  the vertex (rho the vertex's distance from the centre) is within r of the
  centre, so the disk about the vertex of radius r - rho is added: the union
  of the corner sectors of each face at the vertex. Where geodesics through
  the vertex are shortest this fills the gap exactly; behind a convex vertex
  it adds nothing.
- **Runs by a corner.** A ray passing a vertex by a hair may leave a run a
  rounding long (left out) or, from its rounded start, overshoot the domain
  by a rounding at its end (shortened by as much).
- **Curved edges.** Faces bent into bicubic patches have curved edges, and
  rays from a vertex along them fold. A ray grazing a side, past it by a
  rounding while heading along it, crosses at the side it is nearest. A
  ray ending exactly on a shared side counts for either face. Arc fits stop
  refining when doubling no longer gains, since a fold leaves a kink no
  sampling removes. In float the vertex sectors stop 1e-4 rad inside the
  sides: a ray hugging a side meets the boundary walked along it nearly
  tangent, and the float clipper can lose a piece there.
- **Booleans checked.** Each face's Boolean must keep its bounds (a union no
  smaller than either part, an intersection no larger, a difference no
  larger than the first, an exclusive-or between the difference and the
  sum). Out of them, the face's Boolean is redone with exact topology
  (`qaws_surface_clip_exact`) through the Boolean given to
  `qaws_shell_atlas_set_exact_boolean`; with none set (the default) the
  float result is kept.
- **Chains.** A sector's runs on the centre's face meet inside the face, so
  regions take each loop's consecutive runs on one face as one chain (one
  composite curve).

## Progress and cancel

`qaws_shell_region_create_geodesic_disk`, `qaws_shell_region_offset`, `qaws_shell_region_clip` and `qaws_shell_curve_create_shortest_path` take a `qaws_progress const*` last (NULL: none; qaws_progress.h):

| Call | Stages | Cancel polled |
|---|---|---|
| geodesic disk | pieces (done of the sectors and vertex disks united) | at each piece |
| offset | pieces (done of the boundary pieces), result (the Booleans) | at each piece and its join disk's pieces; the Booleans at their start |
| shortest path | aim, seed, path | at each stage's start |
| clip | faces (done of the faces) | at each face |

A cancel returns `QAWS_STATUS_CANCELLED` and no region or curve. `qaws_shell_region_triangulate` passes the cancel of `qaws_surface_mesh_desc.progress` to each face's mesh; it sends no reports. Tests 108 and 111: a shortest path round a hole, a disk round a cube's corner and its offset, each as without progress; cancelled at its 1st to last poll, nothing published.

## Reference

Every public name of the header. Objects returned through `out_*` are owned
by the caller and freed with the matching `_destroy`. Surfaces and trim
curves are borrowed by the atlas and must outlive it; regions, curves and
meshes refer to their atlas, which must outlive them.

### Types

```c
typedef struct qaws_shell_atlas qaws_shell_atlas;     /* opaque */
typedef struct qaws_shell_curve qaws_shell_curve;     /* opaque */
typedef struct qaws_shell_region qaws_shell_region;   /* opaque */
typedef struct qaws_shell_mesh qaws_shell_mesh;       /* opaque */

typedef struct qaws_shell_point
{
	unsigned int face;
	qaws_vec2 uv;
} qaws_shell_point;

typedef struct qaws_shell_face_desc
{
	qaws_surface const* surface;
	qaws_path_2d const* trims;
	unsigned int trim_count;
} qaws_shell_face_desc;
```

| Field of `qaws_shell_face_desc` | Meaning |
|---|---|
| `surface` | the face's surface (borrowed) |
| `trims` | closed loops in its (u, v), each curve one side of the face (borrowed); NULL with 0: the whole domain |
| `trim_count` | number of loops |

### Atlas

```c
qaws_status qaws_shell_atlas_create(qaws_shell_atlas** out_atlas, qaws_surface const* const* surfaces, unsigned int surface_count,
	qaws_scalar tolerance);
qaws_status qaws_shell_atlas_create_trimmed(qaws_shell_atlas** out_atlas, qaws_shell_face_desc const* faces, unsigned int face_count,
	qaws_scalar tolerance);
qaws_status qaws_shell_atlas_create_from_brep(qaws_shell_atlas** out_atlas, qaws_brep_shell const* shell, qaws_scalar tolerance);
void qaws_shell_atlas_destroy(qaws_shell_atlas* atlas);
qaws_status qaws_shell_atlas_set_exact_boolean(qaws_shell_atlas* atlas, qaws_region_boolean_fn boolean, void* boolean_user);
unsigned int qaws_shell_atlas_get_face_count(qaws_shell_atlas const* atlas);
qaws_surface const* qaws_shell_atlas_get_face(qaws_shell_atlas const* atlas, unsigned int face);
unsigned int qaws_shell_atlas_get_edge_count(qaws_shell_atlas const* atlas);
```

- `tolerance`: the distance in space at which sides coincide; 0 = 1e-7 of
  the shell's size (1e-4 in float). `INVALID_ARGUMENT` when faces meet
  oriented oppositely, or a trim loop does not close.
- `create_from_brep`: the shell's faces, trimmed ones by their loops. Surfaces
  whose own normals disagree across an edge (some faces reversed) are
  `INVALID_ARGUMENT`; a face trimmed by holes only, without an outer loop,
  `UNSUPPORTED_OPERATION`.
- `create_trimmed`: sides meet any other face's sides where they coincide
  in space, whatever their parametrisations; T-junctions are split.
- `set_exact_boolean`: the exact 2D Boolean (`qaws_region_boolean_fn`,
  [surface_region.md](surface_region.md)) a face's region Boolean is redone
  through when its float result fails its area bounds; NULL (the default)
  keeps the float result. `INVALID_ARGUMENT` for a NULL atlas.
- `get_edge_count`: the shared edges found, each once.

### Geodesics and curves

```c
qaws_status qaws_shell_exp(qaws_shell_point* out_point, qaws_vec3* out_velocity, unsigned int* out_crossings, qaws_shell_atlas const* atlas,
	qaws_shell_point p, qaws_vec2 direction, qaws_scalar length);
qaws_status qaws_shell_curve_create_geodesic_ray(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance);
qaws_status qaws_shell_curve_create_geodesic_circle(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance);
qaws_status qaws_shell_curve_create_shortest_path(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point p0,
	qaws_shell_point p1, qaws_scalar tolerance, qaws_progress const* progress);
void qaws_shell_curve_destroy(qaws_shell_curve* curve);
unsigned int qaws_shell_curve_get_run_count(qaws_shell_curve const* curve);
qaws_status qaws_shell_curve_get_run(unsigned int* out_face, qaws_surface_curve const** out_curve, qaws_shell_curve const* curve,
	unsigned int index);
int qaws_shell_curve_is_closed(qaws_shell_curve const* curve);
qaws_status qaws_shell_curve_get_length(qaws_scalar* out_length, qaws_shell_curve const* curve);
```

- `exp`: `direction` is in the (u, v) of p's face; `out_crossings` counts
  the faces crossed. `OUT_OF_RANGE` where the geodesic leaves the shell (a
  free side) or reaches a vertex.
- Rays, circles and disks from a point off its trimmed face:
  `INVALID_ARGUMENT`.
- `create_geodesic_circle`: counter-clockwise.
- `create_shortest_path`: `NUMERICAL_FAILURE` when no path is found,
  `CANCELLED` (no curve) when cancelled.
- `get_run`: the runs in order along the curve, each a face and its surface
  curve, owned by the shell curve.

### Regions

```c
qaws_status qaws_shell_region_create(qaws_shell_region** out_region, qaws_shell_atlas const* atlas, qaws_shell_curve const* const* loops,
	unsigned int loop_count);
qaws_status qaws_shell_region_create_whole(qaws_shell_region** out_region, qaws_shell_atlas const* atlas);
qaws_status qaws_shell_region_create_geodesic_disk(qaws_shell_region** out_region, qaws_shell_atlas const* atlas, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance, qaws_progress const* progress);
qaws_status qaws_shell_region_clip(qaws_shell_region** out_region, qaws_shell_region const* a, qaws_shell_region const* b,
	qaws_clip_type clip_type, qaws_progress const* progress);
void qaws_shell_region_destroy(qaws_shell_region* region);
qaws_surface_region const* qaws_shell_region_get_face(qaws_shell_region const* region, unsigned int face);
qaws_status qaws_shell_region_get_area(qaws_scalar* out_area, qaws_shell_region const* region);
qaws_status qaws_shell_region_get_perimeter(qaws_scalar* out_length, qaws_shell_region const* region);
qaws_status qaws_shell_region_contains(int* out_inside, qaws_shell_region const* region, qaws_shell_point p);
qaws_status qaws_shell_region_offset(qaws_shell_region** out_region, qaws_shell_region const* region, qaws_scalar distance,
	qaws_scalar tolerance, qaws_progress const* progress);
```

- `create`: closed shell curves, each counter-clockwise round what it
  encloses.
- `create_whole`: every face whole (its trimmed domain).
- `clip`: both regions of one atlas, face by face.
- `get_face`: the region's part on a face, owned by the region; NULL when
  it has none.
- `contains`: 1 inside, 0 outside, -1 on the boundary.
- `offset`: > 0 grows, < 0 shrinks; each boundary piece must curve less
  than 1/|distance| towards the front.
- Calls with `progress` return `CANCELLED` and no region when cancelled.

### Sampling and meshing

```c
qaws_status qaws_shell_region_sample(qaws_shell_point* out_points, qaws_vec3* out_xyz, qaws_shell_region const* region,
	unsigned int count, qaws_surface_sample_desc const* desc);
qaws_status qaws_shell_region_triangulate(qaws_shell_mesh** out_mesh, qaws_shell_region const* region, qaws_surface_mesh_desc const* desc);
void qaws_shell_mesh_destroy(qaws_shell_mesh* mesh);
unsigned int qaws_shell_mesh_get_vertex_count(qaws_shell_mesh const* mesh);
qaws_status qaws_shell_mesh_get_vertex(qaws_shell_point* out_point, qaws_vec3* out_xyz, qaws_shell_mesh const* mesh, unsigned int index);
unsigned int qaws_shell_mesh_get_triangle_count(qaws_shell_mesh const* mesh);
qaws_status qaws_shell_mesh_get_triangle(unsigned int out_vertices[3], qaws_shell_mesh const* mesh, unsigned int index);
unsigned int qaws_shell_mesh_get_triangle_face(qaws_shell_mesh const* mesh, unsigned int index);
```

- `sample`: `out_points` and `out_xyz` may be NULL; `desc` NULL is random,
  seed 0 (the seed moved on per face).
- `get_vertex`: its point on (one of) its faces and in space.
  `get_triangle_face`: the face a triangle lies on.
