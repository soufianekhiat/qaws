# Changelog

All notable changes to Qaws are documented here.

## [Unreleased]

### Added

- `qaws_region_create_2d`, `qaws_region_locate_points_2d`,
  `qaws_region_destroy_2d` (`qaws_path.h`): a region prepared once (extent
  and flattening) for many point locations, each answer the one
  `qaws_region_locate_point_2d` gives; an executor and a progress with
  cancel for the batch. Test 180, test 182.
- Test 182: synthetic stress of the hot calls, timed, with a hash of every
  output bit (`QAWS_STRESS=k`, `QAWS_STRESS_ONLY=case`).

- `qaws_surface_seams_*` and `qaws_surface_shatter_*` (`qaws_shatter.h`): seams
  and shatter of curved surfaces, as Houdini's Boolean "Seam" and "Shatter".
  Seams: the curves where a surface of A crosses one of B (or two of one
  operand cross, not along a border they share), found on warped grids of
  the surfaces' domains, chained by the grid edges they cross and moved onto
  both true surfaces by Newton's method (a parameter on its domain's border
  held there), each point with its parameters on both surfaces; a trimmed
  surface's seams cut at its trim. Shatter: every surface of A cut along its
  seams with B into trimmed pieces over its base, each told inside or
  outside B when B bounds a solid. Test 85.
- `qaws_region_seams_2d`, `qaws_region_shatter_*` (`qaws_shatter.h`): the same
  for 2D regions of curves. Seams: where A's curves cross B's (or an
  operand's cross each other), refined onto both curves, each with its two
  parameters. Shatter: A's region cut along B's curves (a region, or open
  curves with no inside) into pieces whose paths are exact pieces of the
  input curves (`qaws_curve_extract`), A's own inner crossings merged away,
  each piece told inside or outside B by winding numbers carried across the
  arranged curves. Test 85.
- `qaws_set_kept_memory_limit`, `qaws_release_kept_memory`: blocks of the C
  allocator from 4 KB to 1 MB that the library frees are kept (16 MB in all by
  default) and handed to the next requests of their size class, so repeated
  calls stop taking their memory from the system each time (on Windows the
  heap returned freed pages and faulted them in again at the next touch).
- `qaws_curve_create_interpolating_spline`: 2D splines solved from points
  alone (uniform C2 cubics, Hobby's spline, kappa curves, curvature-matching
  G2 cubics and the S9 spline), open or closed, as
  a composite of Bezier segments. Test 84.
- `qaws_curve_offset_cubic_2d`: the parallel curve as cubic Bezier segments
  within a tolerance, from any 2D curve; cusps become arcs, corners between
  spans lines. Test 84.

### Fixed

- `qaws_curve_compute_bounds_2d/3d` on Bezier, rational Bezier, B-spline,
  NURBS and views over whole spans: the true box (each span's ends and the
  roots of each coordinate's derivative), where 64 samples per span could
  miss an extreme between them; 12 times faster on a 64-point cubic. Test 17.
- `qaws_curve_compute_parameter_at_arc_length` integrates only up to the
  span the length ends in, not the whole curve first (2.8 times faster).
- `qaws_curve_evaluate_batch_2d/3d` on B-spline and NURBS curves and
  `qaws_surface_evaluate_batch` on B-spline and NURBS surfaces, degrees 1 to
  5: the basis functions of a SIMD register's worth of parameters at once,
  spans reused across sorted parameters; each result equal to the one-point
  evaluation bit for bit (curves 1.8-2.6, surfaces 1.2-2.1 times faster,
  SSE2 to AVX2). The SIMD layer (`src/qaws/simd`) gains correctly rounded
  division and negation. Test 144.
- `qaws_polyline_simplify_2d` takes the nearest point from a heap (100k
  points: 28.9 s to 44 ms) and `qaws_surface_tessellate` finds its vertices
  and edge vertices through a table and sorted orders (15 times faster):
  both were quadratic. Same results.
- `qaws_exact_orient2d` and `qaws_exact_orient3d` past the filter: when every
  coordinate difference is exact in f64 (nearby points), the determinant is
  summed without error as a floating-point expansion before the integer path
  is tried. Same signs; the exact work of a 2M-point convex hull on a sphere
  drops from about 4 s to 0.5 s. Test 64 adds 200000 near-coplanar quadruples
  against an independent integer determinant.

- `qaws_curve_extract` on Hermite, Catmull-Rom, trajectory and subdivision
  curves: a cut within rounding of a span boundary (a few ulps short of it)
  is that boundary, as the B-spline path already did. It kept a sliver of
  the span before it as a span of its own, whose derivative at the piece's
  start was noise (a cap's tangent pointing backwards, which made a region
  Boolean misorder the edges round a vertex). Test 82.

### Removed (2.0.0, breaking)

- **qaws is curve and surface evaluation.** Processing left the library:
  meshing (surface, tetrahedra, hexahedra, remeshing, quads, repair and
  the mesh algorithms), 2D clipping and Booleans, offsets of regions,
  triangulation, stacks, skeletons, mean value coordinates, region
  sampling, surface and shell regions, geodesics, repulsive curves and
  surfaces, integral functionals, curve / curve, curve / surface and
  surface / surface intersections (float and certified), level crossings,
  ray casts and fillet surfaces. Their headers, tests, examples and docs
  went with them, together with the repulsive and surface functional GPU
  cores (`core/qaws_repulsive_core.h`,
  `core/qaws_bspline_surface_functional_core.h`).
- **Kept**: every curve and surface family, evaluation (owned, borrowed,
  prepared, batched), differential geometry, sampling, traversal,
  tessellation, simple operations (split, join, extract, offset of one
  curve, fillet and chamfer of 2D curves, conversions), fitting, import
  and export, B-reps and motions, closest points in every form (sampled,
  certified, exact, batched), winding numbers, the exact kernel's
  predicates, integers and exact curves and surfaces, derivatives of all
  of these, and the types other libraries share: `qaws_clip_result`,
  `qaws_clip_desc`, the curve and surface batch descs and hits.

### Changed (3.0.0, breaking)

- **The parameter convention of Alwan, Suwar and Abaad** (CONTRIBUTING.md):
  outputs first, then reports, in-out buffers, the object handle, input
  buffers (strides beside them), sizes, descriptors, scalars, and the
  context, allocator or executor last. Constructors put the new object
  first: `qaws_curve_create_bezier(&curve, &desc)`. Every public, internal,
  mesh-module and shader-core declaration follows it; `tools/qaws_api_tool.c`
  checks it (CTest `qaws_api_convention`). Callers reorder their arguments;
  a type-checking compiler finds most call sites, but two arguments of the
  same type swap silently, so review each call.
- **Both precisions in one binary.** Every scalar-bearing function and type
  exists as `name_f32` and `name_f64`. `QAWS_SCALAR_IS_FLOAT` no longer
  selects the library; it selects which precision a caller's unsuffixed
  names, `qaws_scalar` and the scalar macros mean (default 1, as before).
  `qaws_both.h` declares both in one translation unit; `qaws_f32` and
  `qaws_f64` are the scalar types. The allocator (`qaws_allocator.h`: the
  descriptor, the default, thread and scratch allocators, the arena) is
  precision-free and exists once: an allocator installed once serves both
  precisions. The amalgamation is compiled twice (through two generated
  wrappers), and `QAWS_UNITY_BUILD` builds one translation unit per
  precision.

### Added

- Guaranteed ranges over a parameter interval: `qaws_curve_enclose` bounds C, C' and C'' over [t0, t1] the same way
  (each span's window blossomed in intervals; Hermite and uniform Catmull-Rom spans as their Bezier points, made in
  intervals), for Bezier, rational Bezier, B-spline, NURBS, Hermite, Catmull-Rom and borrowed spline curves (test 157).
- Guaranteed ranges over a parameter box: `qaws_surface_enclose` bounds S and its first and second derivatives over
  [u0, u1] x [v0, v1] from the box's Bezier nets (each span's windows blossomed in interval arithmetic rounded outward;
  the quotient rule for rational surfaces), narrowing with the box (test 156).
  About 17 to 60 times faster than at first (4.75 us for a biquadratic patch at order 2): outward rounding by two
  ulps without `nextafter`, inline minimum and maximum, exact zeros kept exact (no rounding floor carried into
  subnormals), a polynomial net's weights left at 1.
- References: `QAWS_INTERPOLANT_PHONG` (Phong tessellation, Boubekeur and Alexa 2008), a quadratic patch in the PN machinery
  (test 122).
- Decimation merge rules: `qaws_decimate_desc.merges` set how vertex attributes meet in a collapse (MINIMUM, MAXIMUM,
  SUM, AVERAGE; INTERPOLATE by default), so counts are kept in total and extremes survive (test 167).
- Passes over one place: `qaws_sweep_desc.combines` combine an attribute's values over the passes of a spin (each turn)
  or of the implicit sweep (each run of time within reach) by FIRST, LAST, MINIMUM, MAXIMUM, SUM or AVERAGE; generated
  `passes` and `dwell` (tests 180, 184, figure 76).
- Attribute promotion (`qaws_mesh_promote.h`, after Houdini's Attribute Promote): `qaws_mesh_3d_promote_attribute` moves
  an attribute between vertices, corners, faces and edges by MAXIMUM, MINIMUM, AVERAGE (by its rule), MODE, MEDIAN, SUM,
  SUM_OF_SQUARES, RMS, FIRST or LAST, with a piece attribute, an index attribute, a new name; `qaws_mesh_3d_reduce_attribute`
  over the whole mesh. Test 186, figure 75, `docs/api/mesh_promote.md`.
- Attribute tracks: `qaws_sweep_desc.tracks` animate the body's vertex, corner or face attributes by keys over the motion;
  each place of the sweep takes the value at the time it was swept, blended between keys by the attribute's rule (tests
  180, 184, figure 74).
- Generated sweep attributes: `qaws_sweep_desc.generate` ORs `qaws_sweep_generate` flags (`TIME`, `INDEX`, `ANGLE`,
  `ORIENTATION`, `POSITION`, `VELOCITY`, `DISTANCE`, `SOURCE`), per corner from the time each place was swept and the
  body's point that swept it, by slabs, spins and implicitly (tests 180, 184, figure 73).
- `qaws_sweep_desc.strict`: slabs also halved until no edge twists by more than 4 tolerances over one, so an edge
  sliding along itself while turning passes the true sweep by the tolerance at most (a turned box: 0.64 tolerances where
  it was 1.28, on twice the slabs; test 180).
- Meshes from host buffers (`qaws_mesh_view.h`): `qaws_mesh_view` (positions f32 or f64 at any stride or planar,
  16- or 32-bit indices with a stride), `qaws_mesh_3d_create_from_view`, `qaws_mesh_3d_set_positions_from_view`,
  `qaws_mesh_bvh_create_view`, `qaws_mesh_bvh_refit_view`, `qaws_motion_create_vertices_borrowed` (each vertex on
  its chord between two frames of the host's buffer, read at each evaluation: exact contact times); no staging copy, no
  allocation per frame (`qaws_mesh_bvh_refit` now refits in place too). Test 185, `docs/api/mesh_view.md`.
  Contact detection and the sweeps take their temporaries from the thread's scratch allocator; contact detection runs
  through `qaws_sweep_desc.executor` (64 shares of the triangles, the same reports on any executor).
- Implicit sweeps: `qaws_mesh_3d_sweep_implicit`, the swept solid as the level set of the least over time of the moving
  shape's signed distance, sampled in time (bounding spheres pruning, golden sections refining a rigid motion's time),
  dual contoured on a grid (`qaws_sweep_desc.resolution`); any motion, smooth, within a cell of the explicit sweep
  (test 184, figure 72). Attributes carried from each vertex's source point (the triangle at an edge of the shape chosen
  by normal, so seams stay sharp; a face touching a place over a span of time: its first touch); the contour's normals on
  the surface from differences of phi (no staircase on diagonal walls). An asymmetric spin drifting past the tolerance a
  turn is swept implicitly by `qaws_mesh_3d_sweep` (`qaws_sweep_report.implicit`) where its slabs could not finish.
- Continuous collision detection: `qaws_mesh_3d_first_contact`, the first time a moving mesh (rigid or vertex motion)
  meets a standing obstacle, by the sweep's slabs, each triangle's swept prism against the obstacle's triangles (BVH,
  exact predicates), the first touching slab halved to the tolerance; no tunnelling through thin walls at any speed
  (test 183, figure 71). The obstacle may move too (its own motion, prisms against prisms); straight motions on both
  sides give the exact time (vertex-face and edge-edge coplanarity roots on exact integers, `report.exact`).
  `qaws_mesh_3d_first_self_contact`: a mesh against itself under a vertex motion, over its triangle pairs sharing no
  vertex (a strip pinching at its cusp, two parts of one mesh closing). Vertex motions moving each vertex on its chord at
  a constant rate get exact times too: cubic events on exact integers, isolated by Bernstein halving.
- Sweeps of spins: a motion turning a whole turn or more about one axis, drifting under the tolerance a turn (a grinding
  wheel, a drill), is swept as the body's solid of revolution along its drift (`qaws_sweep_report.turns`): passes over
  the same places coincide instead of piling up hulls dozens deep. Attributes from the point the turn first brings to
  each place. A torus 100/10 mm, 3 turns at 10 turns/s, carves its groove in 1.5 s (figure 68). A body symmetric about
  the axis (an end mill, a drill) is revolved at any drift; NORMALs where a crease traced the surface are the faces'; the
  profile's straight sides one edge each (a spinning cube 5,460 faces to 168). `qaws_sweep_desc.revolve_spins` revolves
  an asymmetric body's spin drifting past the tolerance too (a one-flute cutter fed 25 tolerances a turn: 0.01 s where
  the slabs did not finish), the overshoot bound in `qaws_sweep_report.spin_drift` (figure 69).
- Remeshing keeps the attributes' seams as lines (corner or face values that jump across an edge, edge values) without
  making them features: no face across one (a cube's per-triangle colours: 70 faces across its diagonals, now none);
  edge values carried to their pieces (they were lost); a corner read from its own footpoint on the face's side (a
  remeshed face over two reference triangles read its corners clamped into one: UVs off by 0.165), figure 70.
- Sweeps' simplify keeps the vertices where an attribute is not one linear function across their faces (a revolved
  floor's colour rings were flattened to the rim's colour: the decimation weighs only the shape).

### Changed

- `qaws_exact_orient2d` and `qaws_exact_orient3d` decide points sharing a coordinate (all equal in x, say) zero at
  once: a zero column of the determinant. Such zeros sit past the f64 filter and were decoded into multi-limb
  integers; flat faces of CAD models give many of them. Same signs, same `out_path` (exact).
- Motions from two poses turn any number of turns: the angular velocities say how many (a quaternion only says where the
  body ends), and past a half turn the motion is cut into pieces of an eighth of a turn at most, joined with matching
  positions, orientations and rates (three turns about z within 1.2e-3 of the uniform spin). Only a half turn the
  velocities do not orient is refused (it was any half turn or more).

- Self-intersections and Booleans on heavily overlapping input (a spinning torus's sweep: hulls lying almost on one
  another): a face's points and pieces are met along its longest axis (sorted spans, only overlapping ones tested), and
  its cuts are recovered by a Sloan walk (the crossed edges found by walking the cut, each point's triangle kept) instead
  of rescanning the face per flip. A 5,408-triangle soup: settling 15 s to 3 s, the cuts' recovery from minutes to
  seconds.
- The resolution's final check of crossing pieces passes over pairs a floating point plane separates by more than a
  thousandth of the tolerance before any exact test (coplanar stacks of pieces paired millions of neighbours that only
  touch): a spinning wheel's quarter-turn sweep 31.5 s to 8.6 s, test 181 12 s to 2 s.
- Decimation round busy vertices (a fan's centre, as sweeps and Booleans leave): after a collapse into a vertex of more
  than 32 edges only the edges it gained are costed, the others when they come off the heap (a quadric only grows, so
  the old cost bounds the new one); corner wedges grouped by union-find. A 33,695-face swept wheel simplified in 5 s
  instead of 76 s.

- Sweeps: `qaws_sweep_desc.simplify` removes the vertices the overlapping slabs leave in flat regions and on straight
  creases (each collapse within a thousandth of the tolerance) and turns the flat regions toward Delaunay: a turning
  cube 1572 faces to 204, a thin box 1144 to 264, the shape, features and attributes kept. Off by default.

- Self-intersections and Booleans scale: pairs from a grid fitted to the triangles
  (`qaws_internal_grid_create_fit`; the volume rule made a surface's cells hold
  dozens of boxes), filtered read-only through `qaws_intersect_desc.executor` and
  cut in a fixed order (results independent of threads), neighbours rejected by
  their free corners' sides, edge records made only for faces that meet
  something, the check limited to pieces of different faces. A 522k-triangle
  resolution: 4.05 s to 0.77 s on one thread, 0.55 s on 8. The grid walk reads
  each cell's boxes once and compares cell indices instead of coordinates; the
  repair's intersection search uses the fitted grid.

### Fixed

- Spins: the revolution's source points missed the profile's top and bottom heights (rounded to its integer grid, matched
  within 1e-9) and fell back to the nearest vertex: attributes there came from the wrong point (0.059 off on a box's
  inner rim); the angle behind kept within one turn.
- Remeshing on a caller's reference keeps attribute seams as lines too: `qaws_mesh_reference_desc.seams` makes the
  reference's seams creases and remembers them (the remesh's own reference uses it); test 168 runs both references, the
  same result (no face across a seam).
- Sweeps of spins carry edge values (they came out zeros): an edge of the revolution from points of one body edge, or a
  ring a body vertex traces along one of its edges, takes that edge's values (test 180).
- Sweeps: a face sliding along itself (a cube's top moved sideways or turned in its plane) lost its values on the
  sweep's top: the side faces' hulls' top walls lying in that plane carried theirs. Such walls now take the values of the
  face whose plane they lie in, at the edge that swept them (test 181, figure 72).
- Sweeps: a mesh without feature edges leaked a block per sweep (`swp_crease_features` returned before freeing it); found by
  the scratch arena of the test runner.
- Booleans: a patch's two samples (just in front of and behind it) are brought within 0.4 of the first other surface
  their rays meet: sheets nearer than the samples' 1e-6 D (a turning box's hull walls within 1e-5 of one another at
  its rim) put a sample on the wrong side and dropped a strip, leaving the result open (figure 60's thin box turned a
  quarter: 127 pieces at 32 slabs, now closed). The operands' BVHs serve the rays and the winding numbers.
- Decimation: corner attributes of every rule follow the collapses by wedges, interpolated by their rules (QUATERNION,
  ANGLE, colours and NEAREST were copied from the removed vertex: a swept tool's orientation bled from an earlier pose
  into its end corners); corners are matched to their wedges to round-off (a renormalized quaternion missed its own),
  q and -q as one; up to 256 corners round an edge (past 64 the values were left as the collapse copied them: a swept
  cube's top up to 1.95 off in a linear field); edges carrying an edge value are kept as lines (they were collapsed
  away, their values lost).
- Mesh edits: where a collapse merges two edges, the merged edge keeps a value either had, on both its sides (one
  side could read zero).
- Sweeps: a face turning as it moves (out at some corners, in at others) was extruded whole or not at all, so a
  turning solid's sweep missed material (a swept cube up to 0.11 inside the true sweep at tolerance 0.004); each slab now
  adds the convex hull of every outgoing face's two positions. Test 181 checks the cube inside the result at 101 times.
- Booleans: solids touching along an edge came out open (its four faces paired at random); each face is now paired with
  its own lobe's neighbour round the edge. A small patch sampled on the wrong side of a surface nearer than the sample
  (pieces crossing at a shallow angle) is mended from its neighbours round the edges where they meet. Test 163.
- Sweeps: a turning edge's wall (a twisted quad) was split along a fixed diagonal, so two slabs' walls could leave a
  sliver pocket between them (the result open at an edge of four faces); walls now fold outward. Sweep features: every
  layer's copies and the corners' paths kept where the result turns by more than half the input's softest crease
  (copies on chord-bent walls or inside faces dropped, the first and last poses' always kept); every copy of a path
  marked, so none is lost. Booleans report `closed` as the mesh made (an edge of four faces passed the edge count).
- Booleans: a cut between two pieces of one plane (a box face's two triangles) was marked a feature; cuts must now be
  creases. Sweeps no longer mark the copies of features between slabs (on a curved wall, or inside a face).
- `qaws_volume_mesh_hexahedralize` (GRID): the inside test cast its rays along the grid lines, so a line along two
  triangles' shared edge (a box face's diagonal) missed both and the misses cancelled: whole rows of cubes were taken
  as outside (a unit box at a quarter refused, at a fifth 44 cubes instead of 159). The rays now always run just off
  the lines.
- Mesh Booleans: a self-union of parts overlapping in a plane (copies facing
  the same way or folded back) kept every copy, leaving the result open; the
  lowest input face's pieces now stand for the overlap.
- Remeshing against a reference with input feature lines that are not its
  creases (cut isolines against the uncut mesh): the lines were snapped
  toward the reference's nearest crease (the border), splitting without end
  (13k faces where 2k were due). They are now kept as lines across the
  surface.
- Self-intersection resolution: points where a face's edge crosses another's
  plane were made before the pair was known to meet, splitting edges beside
  the other face; coplanar neighbours touching at a corner or along an edge
  were clipped against each other within the tolerance. A clean mesh now comes
  back unchanged, and a chain of Booleans no longer grows stray vertices (the
  CSG emblem of figure 27: 3784 faces instead of 7918). Boolean results have the
  edges inside flat regions turned toward Delaunay.

### Changed

- BILATERAL smoothing moves each vertex to the least-squares point of its filtered
  planes (a corner to where they meet) instead of their mean. Test 165.

### Changed

- BVHs build on an executor (`qaws_mesh_bvh_desc.executor`): the top of the tree split on the calling thread, its subtrees
  on the executor, nodes numbered by their ranges so the tree is the same either way (261k triangles: 0.24 s to 0.17 s on 8
  threads). Test 159.
- Booleans faster: the operands' BVHs built side by side on the executor (when the calling thread allocates from the
  shared default), the result's edges paired by sorting only the edges with an unpaired corner: two 65k-triangle spheres
  united in 0.25 s serially (was 0.29), 0.14 s on 8 threads (was 0.155). Test 163 (the same union on 4 threads).

### Added

- Certified sweep chords: with `qaws_sweep_desc.strict`, each slab's deviation from its chords is bounded rather than
  sampled ((b - a)^2 / 8 times the largest |x''| over the slab, from Bernstein bounds of the pose or vertex motion's
  polynomials), `qaws_sweep_report.certified` telling when every slab was (a motion along a curve stays sampled).
  Test 180.
- Texture attributes (`qaws_mesh_texture.h`): an attribute on a grid of texels over a mesh's (u, v), the caller's array:
  `qaws_mesh_3d_bake_texture` rasterizes a vertex, corner or face attribute at the texels' centres by its rule (with a
  gutter of grown rings, repeated axes unwrapped, faces filtered by a texture id), `qaws_texture_sample` and
  `qaws_mesh_3d_sample_texture` read it back bilinearly by the rule. Test 187.
- `qaws_mesh_3d_bake_texture_from`: a texture baked from another mesh (each texel's point taken to the source's closest
  point, its attribute there by the rule; `max_distance`): a detailed mesh's colours on a decimated one's texture. Test 187,
  figure 81 (showcase key `.`).
- `qaws_mesh_3d_sweep_texture`: a sweep's generated or carried attribute evaluated per texel of the swept solid's texture
  (each texel's point taken to the moving body as the implicit sweep takes its vertices, passes and combines included),
  at the texture's resolution rather than the tessellation's: a decelerating cube's time on a 12-triangle box within
  0.0005 where the vertices' exact times interpolated are 0.54 off. Test 184, figure 82 (showcase key `,`).
- Textures over a surface patch (`qaws_texture_desc.footpoints`): (u, v) from the vertices' footpoints over the patch's
  domain, faces along its border through the surface's closest points; texture ids read each Boolean operand's texture
  onto its own faces. Test 187; docs/api/mesh_texture.md.
- Rotation-minimizing frames along curves: `qaws_motion_create_curve_frames` with `QAWS_MOTION_FRAME_ROTATION_MINIMIZING`
  carries the body's rotation along a 3D curve with no turn about its tangent (double reflection, Wang et al. 2008; the
  angular velocity c' x c'' / |c'|^2): a plate swept along a space cubic is a pipe of the section's area times the length.
  Tests 179, 180, figure 60.
- Booleans flag coplanar overlaps: where B lies on A, A's faces standing for both carry the face attribute `overlap` (1;
  present only when there are any) and `qaws_boolean_report.overlapped` counts them. Test 163.
- Weighted promotion: `qaws_attribute_promote_desc.weighted` and `qaws_mesh_3d_reduce_attribute_weighted` weigh each source
  by its area (a face; a corner its share; a vertex the sum of its corners') or length (an edge) in AVERAGE, SUM,
  SUM_OF_SQUARES and RMS: a weighted SUM over the mesh is the attribute's integral over the surface. Test 186.
- Sweeps by slabs find every pass: with `PASSES` or `DWELL` generated or a combine other than `FIRST`, the result's values
  come per vertex from the motion (the runs of time the body is within twice the tolerance, as the implicit sweep finds
  them), no longer the first touch alone. Test 184.
- STRUCTURED on trimmed faces of surfaces closed in u or v: a four-sided loop across the seam (each piece moved by whole
  periods), and a band between two rims (cut open along the segment joining their starts, welded back). Test 126, figure 80.

### Fixed

- A sweep's result no longer carries the internal "source" face attribute (the soup's faces), which made every face's
  border a seam: decimating it did nothing (a slowing cube's 164 faces stayed 164; now 24, the volume kept). Test 180.
- A sweep no longer leaves out the hull of a face moving out by less than the tolerance while travelling farther than it
  (a rim sliding nearly along itself by a bend of the path): the sliver beside it was lost and the wall folded back on
  itself (a 16-sided prism along a curve at tolerance 0.004). Test 181.

### Added

- Sweeps mark the creases a rim traces where it runs along the motion (its envelope): every vertex of a feature edge
  traces a rail, the result keeping its creases only. Test 181 (a 16-sided prism swept sideways), figure 67.
- Sweeps mark the paths their feature corners trace as features (a swept box's long edges), keeping the result's creases
  only. The surface connector keeps edge attributes. Test 181, figure 67.
- Volume attributes through hexahedralization, boundary layers and the volume connector (test 182, figure 66).
- Attributes on volume meshes: per vertex, corner, cell (`QAWS_MESH_CELL`) and facet (`QAWS_MESH_FACET`), with the surface
  API; kept by cloning and the border, by improvement (flips only inside regions where they are continuous), taken from
  the border surface by tetrahedralization. Test 182, figure 65.
- The `ANGLE` attribute rule (periodic, mixed the short way round). Subdivision carries edge attributes (an edge's pieces
  keep its value) and mixes quaternions and angles sign-free (q q^T, cosines and sines). Test 181, figure 64.
- Attribute rules `VECTOR` (mixed linearly, turned with sweeps, never negated) and `QUATERNION` (mixed on one side and
  made unit, composed with sweeps' rotations). Booleans match a vertex attribute with a corner one of the same name.
  Test 181, figure 63 (sweep schemes carving, the rules compared).
- Edge attributes (`QAWS_MESH_EDGE`): kept by edits on an edge and its pieces, carried by Booleans and sweeps. The
  `TANGENT` rule (handedness negated on turned faces). `qaws_mesh_3d_boolean` keeps the operands' feature edges and marks
  the cuts as features. Test 181, figure 62.
- `qaws_mesh_3d_boolean`: Booleans of meshes carrying their attributes (matched by name; vertex and corner values
  interpolated by rule in their source faces, per corner; face values copied; NORMAL ones negated on turned pieces).
  `qaws_mesh_3d_sweep` and `qaws_mesh_sweep_boolean` carry attributes the same way, directions turned with the motion.
  Attribute rules `NORMAL`, `SRGB` (linear-light blending) and `OKLAB` (perceptual blending), alpha premultiplied,
  honoured by every operator that mixes values. Test 181, figure 61.
- `qaws_mesh_sweep_boolean`: continuous Booleans, a tool swept along a sequence of moves against a stock (carving,
  sculpting, contact), the changed volume reported. Test 180, figure 60.
- `qaws_mesh_3d_sweep` (`qaws_mesh_sweep.h`): the solid a closed mesh sweeps under a `qaws_motion`, time cut by the
  chords' deviation, each slab's front faces extruded, all united by the Boolean; translations exact. Test 180, figure 60.
- `qaws_motion.h`: motions for sweeps. Rigid from two poses (Hermite translations, cubic or quintic; rotations by the
  Cayley map of a Hermite Gibbs vector, rational in t), along a 3D curve, or per vertex. Test 179, docs/api/motion.md.
- Point clouds without normals with cavities: a part inside an odd number of others is turned inward (a hollow
  sphere's volume as with its true normals). Test 161.
- Curved tetrahedra's Jacobian bound tightened by simplex subdivision where loose (bisection of the longest edge): the
  cubic sphere keeps 2 more cells curved, test 174 in 5 s from 9.
- Curved elements' untangling: border nodes slide on the reference when the free nodes alone do not suffice, and a move
  may not fail another element round the node (the spheres: 6 relaxed cells to 5, the cubic one's Jacobian 0.167 to 0.178).
  Test 174.
- `executor` in `qaws_mesh_offset_desc` (the distance queries and the Booleans on the caller's threads); mesh Booleans
  sample their patches through a BVH past 2e6 solid angles (a rounded cube's offset 25% faster on one thread).
- Contoured offsets and watertight surfaces in less memory: dual contouring stores the crossed cells only, the grid
  only its values and sides (about 10 bytes a point from 142; a 64-cell offset 51.5 MB to 25 MB, the same surfaces).
- Memoryless decimation: Lindstrom and Turk's border constraint (the border chain's area vector kept): a planar region's
  area exact. Test 167.
- Decimation keeps corner attributes (UVs, split normals) right through the collapses: wedges valued at the new
  position from their old triangles (they were left as copied, the moved vertex with its old corners' values). Test 167.
- `qaws_mesh_3d_geodesic_borders`: the geodesic Voronoi regions' borders placed inside the triangles from each source's
  exact distances (the squared distances' difference linear on a triangle unfolded; junctions of three exact). Test 164,
  figure 28.
- Adaptive Catmull-Clark (`adaptive_angle`): faces at a turn split into quads, their neighbours fanned in triangles from
  their face points (no T-junction). Test 172, figure 54.
- sqrt(3) subdivision: Kobbelt's ternary rule on borders and creases every second level (the ternary cubic
  B-spline; chain ends interpolated). Test 172.
- The butterfly's extraordinary crease and border rule (Zorin): an edge next to a crease or border vertex whose side
  holds n != 3 triangles takes the valence 2 n ring reflected oddly across the crease. Test 172.
- Weights on every skeleton: `qaws_skeleton`'s arcs and the circles opened at reflex vertices move at their weights
  (a vertex's the faster edge's), so sigma = pi gives the weighted medial axis; events between cones of different
  speeds by a quartic. `qaws_surface_medial_desc` gains `weight_fn` for the surface medial axis and mitered skeleton.
  Fixed: an edge of the united region named the wrong input curve when lines were joined into one polyline (or a
  vertex named the curve ending there), so weights per curve landed on neighbours. Tests 99, 106; figure 38 (2D).
- BFF with prescribed border angles (`bff_turning`, one per vertex; the rest of 2π spread by length): a cap to a
  square, its angles exact. Test 166, figure 55.
- Atlas packing by the charts' shapes (rasterized, largest first, a quarter turn allowed; a skyline of boxes as
  the fallback): a blob's fill 0.57 to 0.60. Test 166, figure 56.
- Polycube labels: patches too small for hexahedra (under 3 h^2, a spike's walls) merged into a neighbour's label (a
  spike 0.6 high from 0.025 to 0.62); the atlas groups by the same graph cut (a blob's fill 0.52 to 0.57). Tests
  176, 166.
- GLOBAL quads: the curvature-aligned field kept on a tie on closed surfaces with a handle (thin tori no longer
  spiral); the handles' cuts quantized with the cones on any genus. Test 136.
- FRAME_FIELD through singular edges, sturdier: rounding that undoes rounds turning cells over, the
  relaxation holding only the surface's creases and stepping up the Jacobian's gradient, the cut keeping a handle's
  disc; a can and a ball valid at every size from 0.3 to 0.5, a torus meshed. Test 128, figure 59.
- FRAME_FIELD hexahedra through singular edges: the field relaxed by MBO, an integer-grid map with
  transitions across a reduced cut (CubeCover), its lattice read off as HexEx does, the hexahedra relaxed;
  a can and a ball meshed. Test 128, figure 59 (key X).
- GLOBAL quads quantize a torus's two periods together (tree-cotree cuts, the map's energy
  fitted over the four steps): tori whose flow's grid spiralled across a seam close once round
  each loop. Test 136, figure 58 (key W).
- Polycube labels by an alpha-expansion graph cut (normals against the axes, short label
  borders): a box with a bump hexahedralized at scaled Jacobian 0.68 (0.36 before).
  Test 176, figure 57 (key V).
- Parameterization atlases: `auto_seams` cuts charts by the axis direction nearest each
  normal (borders smoothed), `max_stretch` splits charts that stretch too much, `pack` turns
  and packs them into the unit square (shelves, one scale; `fill` reported).
  Test 166, figure 56 (key U).
- BFF parameterization (`QAWS_PARAM_BFF`, Sawhney and Crane 2017): the border's lengths
  kept, or mapped to a disc (`bff_disk`). Test 166, figure 55 (key T).
- Contoured offsets evaluate the distance only where the level may pass (blocks
  halved from a coarse stride): the same surfaces, 22% of the evaluations at 128
  cells. The report's `evaluated`. Test 171.
- Adaptive subdivision (`adaptive_angle`, Loop and the butterfly): only where the
  surface turns, transitions without T-junctions. Test 172, figure 54 (key S).
- Memoryless decimation (`QAWS_DECIMATE_MEMORYLESS`, Lindstrom and Turk 1998): costs
  from the current faces, the volume kept to round-off. Test 167.
- Watertight surfaces from points without normals (`normals` NULL): estimated by
  PCA and oriented along a minimum spanning tree (Hoppe et al. 1992). Test 161,
  figure 48.
- Untangling curved volume elements: an element under the Jacobian bound has its
  inside nodes moved by pattern search before any relaxing, the border kept
  (the report's `untangled`). Test 174, figure 53.
- Cubic volume elements (`qaws_volume_mesh_cubic_nodes`): P3 tetrahedra and tricubic
  hexahedra, the border on a reference at equal arc lengths, the inside by
  transfinite blends, the Jacobians certified. Quadratic elements now place
  edge nodes by arc length and inside faces by Coons too. Test 174, figure 53
  (key R).
- sqrt(3) subdivision (`QAWS_MESH_SUBDIVIDE_SQRT3`, Kobbelt 2000): three triangles
  for one per level. Test 172, figure 50 (key O).
- Rounded offsets (`QAWS_MESH_OFFSET_ROUND`): the true offset of the triangles,
  cylinders at convex edges and spheres at convex corners, as a union of
  slabs, wedges and cones; inward offsets of flat solids exact. Test 171,
  figure 52 (key Q).
- Attributes in the decimation's quadric (`attribute_weight`, Hoppe 1999): vertex
  colours and other LINEAR attributes steer the collapses and are placed by the
  same solve. Test 167, figure 51 (key P).
- Exact geodesics in bounded memory: processed windows' slots reused (59 MB at
  100k vertices, was 460 MB at 20k); times measured to 100k vertices.
- Exact geodesic distances anywhere (`qaws_mesh_3d_geodesic_exact_at`): at
  locations inside the triangles, from the windows kept. Test 164.
- Nearest sources (`qaws_mesh_3d_geodesic_nearest`): each vertex's nearest
  source from the heat method's or the exact distances, the geodesic Voronoi
  regions. Test 164, figure 28.
- Exact geodesics up to a radius (`max_distance` of
  `qaws_mesh_3d_geodesic_exact`): the windows within it only, the same
  distances there, HUGE_VAL beyond. Test 164.
- The modified butterfly (`QAWS_MESH_SUBDIVIDE_BUTTERFLY`): interpolating
  subdivision of triangles (Zorin, Schröder and Sweldens), the ten points,
  extraordinary rings and crease four points; cubics reproduced. Test 172,
  figure 50 (key O).
- Subdivision's limit normals (`qaws_mesh_subdivide_desc.limit_normals`): the
  vertex attribute "limit_normal", exact at smooth vertices by the tangent
  masks (Loop's; Catmull-Clark's of Halstead, Kass and DeRose). Test 172.
- Subdivision's limit positions (`qaws_mesh_subdivide_desc.limit`): the last
  level's vertices moved onto the Loop or Catmull-Clark limit surface, creases
  by the cubic B-spline's limit. Test 172.
- Quad layouts (`QAWS_QUADS_LAYOUT`): GLOBAL's quads parted into grid patches by
  their motorcycle graph, a face attribute "patch". Test 178, figure 46 (key K).
- Quads from the input's own faces: `QAWS_QUADS_PAIRING` (triangles paired by a
  matching with augmenting paths, `pure` splitting the result) and
  `QAWS_QUADS_SPLIT` (every face split round its centre on the reference).
  Test 177, figure 45 (key J).
- Hexahedra of polycube maps (`QAWS_HEXES_POLYCUBE`): the inside deformed until
  its border faces the axes (Gregson et al.), the integer-grid map's lattice
  read off with the deformation's rotations as frames; spheres and rings of
  genus one, which FRAME_FIELD refuses. Test 176, figure 44 (key I).
- Tetrahedra keeping the border (`qaws_tetrahedralize_desc.keep_border`): the
  recovery's border points moved inside (Steiner point suppression), the
  border's triangles merged back, the cells improved after; Schonhardt's
  polyhedron filled with its 8 triangles. Test 175, figure 43 (key H).
- Curved volume elements (`qaws_volume_mesh_quadratic_nodes`,
  `qaws_volume_curve.h`): P2 tetrahedra and triquadratic hexahedra, the
  border's nodes on a mesh reference, the displacement spread inside, elements
  relaxed until their sampled Jacobians pass. Test 174, figure 42 (key G).
- Improvement of tetrahedral meshes (`qaws_volume_mesh_improve`,
  `qaws_volume_improve.h`): smoothing up the worst quality's gradient, edge
  removal by the ring's best triangulation and face removal (Klingner and
  Shewchuk), the border kept exactly. Test 173, figure 41 (key F).
- Subdivision of meshes (`qaws_mesh_3d_subdivide`, `qaws_mesh_subdivide.h`): Loop
  and Catmull-Clark levels on a `qaws_mesh_3d`, the feature edges creases
  (semi-sharp by a sharpness per edge), corners kept, attributes carried by
  their rules. Test 172, figure 40 (key E).
- Offsets of meshes (`qaws_mesh_3d_offset`, `qaws_mesh_offset.h`): the surface
  at a signed distance, shells and thickened sheets, by contouring the exact
  distance (dual contouring, shared with the watertight surfaces) or by
  moving the vertices along mitred directions with the self-intersections
  resolved by the self-union. Test 171, figure 39 (key D).
- Repulsive curves on a mesh (`qaws_repulsive_mesh_curves.h`): curve
  vertices as locations on a mesh's triangles, the tangent-point energy with
  each pair's distance the larger of the chord and the geodesic (heat
  method), steps walked across the triangles. Test 170, figures 37 and 38
  (keys B, C).
- The mesh connector (`qaws_mesh_3d_connect`): two border loops (on two
  meshes or one) joined by a bridge matched by arc length, Hermite-blended
  along both surfaces (tangent to both), rows and counts graded, quads or
  zipped triangles, optional smoothing; chains of borders (strips), the
  attributes and features carried, the bridge measured by the quality
  report; planar meshes (`qaws_mesh_2d_connect`); volume patches joined by
  prisms and hexahedra (`qaws_volume_mesh_connect`). Test 169, figures 35
  and 36 (keys z, A).
- Metric CVT: `QAWS_REMESH_CVT` takes `qaws_remesh_desc.metric` (it was
  UNSUPPORTED_OPERATION): an anisotropic CVT with each Voronoi cell
  measured in its seed's metric (Du and Wang 2005), density sqrt det M, the
  count from the metric area, Delaunay flips in the metric. On a square at
  0.02 by 0.2, edges 1.009 +- 0.076 in the metric (LOCAL 1.059 +- 0.122).
  Test 158.
- Remeshing from attributes: `qaws_mesh_3d_cut_isolines` (an attribute's
  isolines cut in as feature lines, kept through remeshing),
  `qaws_metric_field_create_intersection` (several attributes' metrics
  made one) and `qaws_metric_field_create_graded` (H-gradation). Test 168,
  figure 34 (key y).
- Decimation by quadric error metrics (`qaws_mesh_3d_decimate`): a target
  count or an error bound, border and feature lines held by constraint
  planes, feature corners kept, folds refused, attributes carried, the
  certified deviation from the input on request; creases found by angle,
  silhouettes kept from given views (planes through the view rays) or
  weighted from octahedral views (faces seen, outlines), per-vertex
  importance, a bound on the faces' turn. Test 167, figures 32 and 33
  (keys w, x).
- Deformation and parameterization (`qaws_mesh_3d_deform`,
  `qaws_mesh_3d_parameterize`): ARAP, Laplacian and biharmonic editing by
  handles in a region; LSCM and ARAP flattening with seams cut open, charts
  laid side by side, distortion reported (BFF reserved). The smoothing
  module's sparse Laplacian and factored systems shared. Test 166, figure 30
  (key u).
- Smoothing and fairing (`qaws_mesh_3d_smooth`, `qaws_mesh_3d_fair`):
  Laplacian, Taubin, implicit mean curvature and bi-Laplacian smoothing,
  cotangent or uniform weights, border, held vertices and feature corners
  kept, feature lines smoothed along themselves, the volume kept on request;
  fairing of free vertices as a membrane, thin plate or curvature-continuous
  surface. Test 165, figure 29 (key t).
- Geodesics on meshes (`qaws_mesh_geodesic`): distances by the heat method
  (Crane et al. 2013) on the intrinsic Delaunay triangulation (stretched and
  obtuse triangles handled), its matrices factored once by the sparse LDL^T so each
  query is a few solves; sources anywhere on the triangles; Neumann,
  Dirichlet or mean border conditions; paths down the distance shortened
  through the triangles they cross (unfolded, funnel algorithm). Exact
  polyhedral distances by `qaws_mesh_3d_geodesic_exact` (ICH windows,
  pseudo-sources at saddles and borders). Test 164, figure 28 (key s).
- Mesh Booleans (`qaws_mesh_boolean`): union, intersection, difference and
  self-union of closed triangle meshes, on the resolved arrangement: patches
  bounded by the cuts, each sampled once in front of and behind it by the
  operands' winding numbers, kept and turned outward where they separate the
  result; coplanar overlaps kept once. Test 163, meshing figure 27. The repair's
  exact pair test skips shared corners (no exact zero ground out), and the
  resolution checks only the cut faces' pieces.
- Self-intersections resolved numerically (`qaws_mesh_resolve_intersections`):
  crossing triangles cut along their intersections into a conforming arrangement,
  points keyed by what made them (edge-plane, three planes, edge-edge) and snapped
  to the input's features within a tolerance, coplanar overlaps cut along each
  other's edges, cut faces triangulated again (constrained Delaunay), the result
  checked by exact predicates. Test 162, meshing figure 26.
- Watertight surfaces from any triangle input (`qaws_mesh_make_watertight`): the
  generalized winding number's inside (or within an offset) contoured on a grid by
  dual contouring with Hermite data from rays against the input (sharp features
  kept), holes first filled tangent to the surface (faired fills), overlaps
  united, sheets wrapped. Test 161, meshing figure 25.
- Repair completed: holes filled along creases (crease ends joined across the hole,
  corners recovered, each part faired on its own), long holes halved by short
  diagonals, unused vertices reported, small closed parts removed by volume,
  non-manifold edges and vertices split into manifold sheets
  (`QAWS_MESH_REPAIR_SPLIT_NON_MANIFOLD`), self-intersections found with exact
  predicates and marked (`QAWS_MESH_REPAIR_FIND_INTERSECTIONS`). Test 139,
  meshing figure 24.
- Quality reports (`qaws_quality_report.h`): angles, dihedral angles, shape (mean
  ratio), aspect ratio, scaled Jacobian, edge ratio and size per element of 2D,
  surface and volume meshes (inverted elements negative), and a summary
  (statistics, histogram, worst elements, threshold counts). Test 160, meshing
  figure 23.
- Spatial queries on meshes (`qaws_mesh_bvh.h`): a BVH over segments, triangles or
  tetrahedra (binned SAH), from arrays, soups, `qaws_mesh_3d`, `qaws_mesh_2d` or
  `qaws_volume_mesh`; closest points and point location, watertight rays (closest
  or any hit), generalized winding numbers (second-order far field), signed
  distances signed by them, refit; batches through the executor. Test 159,
  meshing figure 22.
- Single-file amalgamation: `buildsystem/amalgamate.py` collapses the tree into
  one `qaws.h` and one `qaws.c`, for consumers with no build system. Exposed as
  the CMake `amalgamate` target and the `QAWS_AMALGAMATION` /
  `QAWS_TEST_AMALGAMATION` options, and as the Sharpmake `QawsAmalgam` project.
- `QAWS_UNITY_BUILD` CMake option to compile the library as one translation unit.
- `examples/amalgam_standalone.c`, a worked no-build-system example.
- `docs/integration.md` covering integration without CMake, including Xcode/iOS
  notes on SIMD dispatch.
- `.github/workflows/permutations.yml` builds every combination of OS, scalar
  type, SIMD, and translation-unit layout, and compiles the amalgamation
  standalone on all three platforms.
- Boundary layers: `qaws_volume_mesh_grow_layers` (`qaws_boundary_layers.h`)
  grows layers of prisms and hexahedra from a surface's triangles and quads,
  inward or outward, at a first height and a growth ratio, thinned where
  they would meet the surface or each other; every corner's Jacobian
  positive (test 156).
- Curved elements: `qaws_mesh_generate_nodes_surface` / `_shell` (with
  `qaws_mesh_generate_node_counts`) give a generated mesh's nodes at order 2
  or 3 (P2, P3 triangles; Q2, Q3 quads) on the exact geometry: order - 1 per
  edge shared by both faces, a cubic triangle's centroid, a quad's
  (order - 1)^2 inside, each snapped onto its element's face. A torus at
  0.4 comes 50 to 140 times closer to the surface than its straight
  elements (test 157, showcase figure 20).
- Metric remeshing: `qaws_remesh_desc.metric` remeshes (LOCAL) to an
  anisotropic metric field (as Mmgs): every length, angle and shape it
  weighs measured in the metric, each vertex's taken in its tangent plane.
  Metric fields (`qaws_mesh_field.h`) are given per reference vertex
  (`qaws_metric_field_create_vertices`) or built from a solution's values
  for its linear interpolation to stay within an error
  (`qaws_metric_field_create_hessian`: the Hessian fitted on two rings,
  M = (2/9) |H| / error, Frey and Alauzet 2005). A tanh layer on a 64 x 64
  grid comes out in 133 vertices, interpolated within 1.3 times the error,
  its triangles six times longer along the layer than across (isotropic at
  the smallest size, the layer alone would take about 2300); a constant
  metric gives every edge within [1/sqrt 2, sqrt 2] of unit length (test
  158, showcase figure 21).
- Halide evaluates the curve and surface records (`qaws_curve_record_core.h`,
  `qaws_surface_record_core.h`) with the knot span found at run time, an
  `Expr` per element; `qaws_index` (an `int`, an `Expr` in Halide) for the
  indices the data decide. `examples/eval_record_halide.cpp` checks them
  against the C cores by hand (1.5e-15 relative).

### Changed

- LOCAL remeshing collapses along straight feature lines and borders: the
  feature edge a collapse carries on was refused as a chord over the crease
  (its midpoint on it), so a straight border never coarsened. A 64 x 64
  grid of the unit square remeshed to 0.2 now has 42 vertices (338 before);
  generated boxes come out coarser along their edges.

- Deduplicated `compute_normal` (16 identical copies) and `catmull_rom_blend`
  (2 identical copies) across the surface sources into
  `internal/qaws_internal_surface.{h,c}`. This removes the only symbol
  collisions that prevented single-translation-unit builds.
- CMake compiler settings moved into a shared `qaws_configure_target` function
  so the per-file and amalgamated libraries cannot drift apart.
- Shell regions: the trims' nearest-point and inside tests skip the runs of
  their polygons whose boxes cannot matter (results unchanged, bit for bit):
  trimmed shells about 2.5 times faster (test 108: 133 s to 45 s).
- Tests: a fast default tier and `QAWS_TEST_HEAVY=1` for the slow checks
  (docs/building.md); the runner reports each suite's time. The default run
  takes 360 s serially instead of 783 s.
- Tests: `TEST_BOUND(bound, n)`, a double bound that rounding sets in float
  (at least n roundings of the scalar); the mesh suites 114 and 122 to 139
  pass with `QAWS_SCALAR_IS_FLOAT` but for five quality checks against
  baselines measured in double (126 box, 134 torus, 135 blob, 136 can, 137
  density, stroke and attractor), which the f64 build fails too with its
  input rounded to float: the quad meshers are sensitive to input noise of
  1e-7 (open).
- Sharpmake: the test project builds again at /W4 /WX (Release f32 and f64):
  tests 93 and 94 read their data through an undefined `QAWS_TEST_DATA_DIR`
  (now defaulted in test_common.h), variables possibly used uninitialized,
  shadowed locals, 32-bit shifts widened; `QAWS_UNUSED` for the core
  headers; constant conditions (the precision branches) and the SDK's
  winbase.h warning disabled for the tests only.

## [1.0.0] - 2026-03-12

First public release.

### Curve families (13)

- Bezier (linear through arbitrary degree, 2D/3D)
- Hermite (cubic, 2D/3D)
- Catmull-Rom (uniform, chordal, centripetal parameterization, open/closed, 2D/3D)
- B-Spline (arbitrary degree, uniform/custom knots, open/closed, 2D/3D)
- NURBS (arbitrary degree, weighted, open/closed, 2D/3D)
- Trajectory (time-keyed cubic, optional velocity/acceleration, open/closed, 2D/3D)
- Yuksel C2 (Bezier, Circular, Elliptical, Hybrid modes, open/closed, 2D/3D)
- Rational Bezier (weighted De Casteljau, 2D/3D)
- Arc (circular/elliptical, multi-segment, 2D/3D)
- Polynomial (monomial form, Horner evaluation, 2D/3D)
- Clothoid (Euler spiral, linear curvature, 2D)
- Subdivision (Chaikin, Lane-Riesenfeld 3/4, open/closed, 2D/3D)
- Composite (heterogeneous multi-segment, 2D/3D)

### Surface types (5)

- Bezier patch (tensor product)
- B-Spline surface
- NURBS surface
- Swept surface (profile along path)
- Ruled surface (linear blend of two curves)

### Evaluation

- Position, D1, D2, D3 derivatives
- Per-span evaluation
- Batch evaluation (SIMD-accelerated: AVX2, SSE2, NEON)
- Surface evaluation with partial derivatives and normals

### Sampling

- Uniform parameter sampling
- Adaptive (error-tolerance based)
- Curvature-weighted
- Feature-preserving
- Streaming (callback-based)

### Traversal

- Parameter, arc-length, and timed modes
- Motion profiles: constant speed, constant acceleration, trapezoidal, S-curve, custom
- 10 easing functions (quad, cubic, sine -- in/out/in-out)
- Wrap modes: clamp, loop, ping-pong
- Multi-curve traversal

### Inspection

- Arc length, bounding box, closest point
- Tangent, normal, curvature, torsion, speed
- Frenet frame (3D)
- Inflection points, extrema
- Winding number (2D)
- Curvature comb (2D/3D)
- Curve-curve intersection, self-intersection

### Operations

- Split at parameter
- Join two curves
- Offset / parallel curve (2D, with self-intersection cleanup)
- Reverse
- Arc-length reparameterization

### Conversion

- Hermite -> Bezier, Catmull-Rom -> Bezier
- Bezier -> B-Spline, B-Spline -> NURBS
- Degree elevation, degree reduction (Bezier)

### Import / export

- SVG path data export (exact for Bezier/Hermite/Catmull-Rom, approximate for others)
- Polyline export (uniform / curvature-weighted, 2D/3D)
- Polyline import as Catmull-Rom or Trajectory
- B-spline fitting (least-squares)

### Multi-backend

- C (full runtime, SIMD batch eval, float/double)
- HLSL (22 core eval functions, SM 5.0+)
- GLSL (22 core eval functions, Vulkan/OpenGL)
- Halide (22 core eval functions, symbolic IR)
- Automatic backend detection via compiler macros
- Prepare functions for CPU-to-GPU coefficient upload

### Infrastructure

- Zero dependencies (C11 standard library only)
- Immutable, thread-safe curves and surfaces
- Custom allocator support (`_ex` variants)
- Stack-allocated inline curves (no malloc, degree <= 7)
- CMake install rules, pkg-config, CMake config export
- Sharpmake build system support
- MIT license
