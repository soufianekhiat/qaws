# qaws_surface_region.h: curves and regions on a parametric surface

Curves and regions on a parametric surface, traced by the surface's own
geometry: geodesics, geodesic circles and offsets, Booleans, areas,
sampling, meshing, distance queries and medial axes. Declared for both
precisions (see [core.md](core.md)); arithmetic is in double throughout. The
full list of signatures is in [Reference](#reference). A geodesic is solved
on the surface. A geodesic circle is the set of points at one geodesic
distance from its centre. Both are kept as their images in the parameter
plane (u, v), which are generally curved. They are not projections of
planar shapes.

```c
qaws_surface_curve* c;
qaws_surface_curve_create_geodesic(&c, surface, a_uv, b_uv, 0);           /* geodesic from a to b */
qaws_surface_curve_create_geodesic_ray(&c, surface, p_uv, dir_uv, len, 0); /* from p along dir */
qaws_surface_curve_create_geodesic_arc(&c, surface, centre_uv, r, a0, a1, 0); /* geodesic circle arc */
qaws_surface_curve_create_bezier(&c, surface, controls_uv, 4, 0);         /* Bezier curve, geodesics for its lines */
qaws_surface_curve_create_uv(&c, surface, uv_curve);                       /* a curve drawn in (u, v) */

qaws_surface_curve_get_uv(c);              /* its (u, v) image: a qaws 2D curve */
qaws_surface_curve_get_length(&len, c);    /* surface length */
qaws_surface_curve_evaluate(&uv, &xyz, c, t);
qaws_surface_curve_destroy(c);

qaws_surface_get_metric(g, christoffel, surface, u, v);   /* E F G, G^k_ij */
qaws_surface_exp(&q, &vel, surface, p_uv, dir_uv, len, 0); /* the exponential map */
```

## The geometry

The surface S(u, v) carries the metric

```
ds^2 = E du^2 + 2 F du dv + G dv^2,   E = S_u.S_u, F = S_u.S_v, G = S_v.S_v,
```

and its geodesics solve, by arc length,

```
u'' = -(G1_11 u'^2 + 2 G1_12 u' v' + G1_22 v'^2),
v'' = -(G2_11 u'^2 + 2 G2_12 u' v' + G2_22 v'^2),
```

with `G^k_ij = g^-1 (S_u . S_ij, S_v . S_ij)` from the surface's first and
second derivatives. This works for every surface kind that evaluates
them.

## How curves are built

- **Integration**: the Dormand-Prince 5(4) pair with error control on the
  (u, v) position.
- **Representation**: a cubic Hermite spline in (u, v) through equal steps,
  with positions and velocities exact at the nodes. Geodesics step by arc
  length, circles by angle. The steps are halved until every span's
  midpoint is within the tolerance of the solution.
- **Geodesic between two points**: shooting from a. Newton runs on the
  leaving angle and the length. The angle's derivative comes from
  neighbouring shots; the length's is the end velocity. The start is the
  chord. When Newton fails from there, continuation walks the target along
  the chord. The result is locally shortest: on surfaces with several
  geodesics between the points, it is the one the chord leads to.
- **Geodesic circle**: the points exp_c(r (cos theta e1 + sin theta e2)) over theta.
  - e1 is along S_u, and e2 is a quarter turn from it about S_u x S_v.
  - Tangents come from a five-point stencil in theta.
  - A full turn closes the curve.
  - A circle that crosses itself (past the injectivity radius at its
    centre) is refused with `INVALID_ARGUMENT`.
- **Closed directions** (a cylinder's or a revolution's u): opposite edges
  of the domain that coincide in space are found at creation. Curves cross
  them continuously, with their (u, v) images in the covering plane (u past
  the domain where they went round).
- **Poles** (a whole edge of the domain mapped to one point, a sphere's
  ends): a geodesic circle centred on one has its rays start along the
  meridians u = u0 + P theta / (2 pi), a hair from the pole where the
  metric is regular. Its (u, v) image runs once round the period, against u
  at v0 so that it is counter-clockwise seen from outside.

## Accuracy and cost

- **Tolerance**: relative to the parameter domain's diagonal. It defaults
  to 1e-10 (1e-5 in float builds).
- **Test 101**, in f64:
  - against closed forms: a geodesic's length on a sphere matches the great
    circle to 3e-14, a geodesic circle's points and length 2 pi R sin(r/R)
    match to 1.4e-10, geodesics on a cylinder match the unrolled distances
    to 1e-15, and a flat non-affine patch gives straight geodesics to 4e-14;
  - against Mathematica (NDSolve) on a bicubic Bezier patch: the
    exponential map, a geodesic between two points and a geodesic circle
    agree to 3e-14.
- **Cost**: a geodesic across a sphere takes about 2 ms; a full circle with
  512 spans about 40 ms.

## Tests

Test 101 (`tests/101_surface_geodesic.c`), f64 and f32, with ground truth
from `tests/reference/101_surface_geodesic.wls`. Figure 16 in
`examples/better2d_showcase` draws geodesic polygons and circles on a
sphere, a bicubic patch and a torus, beside their parameter planes.

## What is guaranteed

Numerical results hold to the tolerance; certified results are proven
under a stated contract or refused. Callers should know which is which:

| Operation | Kind | What it is, and is not |
|---|---|---|
| `qaws_surface_distance`, `qaws_surface_curve_create_geodesic` | numerical | the locally shortest geodesic the chord leads to, not the global one |
| `qaws_surface_log`, `qaws_tangent_map_log` | numerical | the shortest geodesic found from a fan of 64 round the point; one arriving between two of them where they are far apart can be missed |
| `qaws_surface_curve_create_shortest_path` | numerical | aimed from a grid search's route and a fan of directions; a shorter geodesic in another class can be missed |
| `qaws_surface_region_mitered_skeleton` | numerical | a wavefront with edge and split events for reflex corners; the nearest-edge mesh for convex ones (and as the fallback) |
| `qaws_surface_geodesic_enclose`, `qaws_geodesic_enclosure_cross` | certified | boxes proven to hold the true geodesic; crossings proven or `CERTIFICATION_FAILED` |
| `qaws_surface_geodesics_certify` | certified | crossings proven; corners only where declared, under the corner contract (below) |
| `qaws_surface_geodesic_polygon_area` | certified | bounds on the region the closed curve (gaps joined) winds round; winding numbers proven |
| `qaws_surface_clip_exact` | certified | exact topology for the curves as given (geodesics as their images) |
| Derivatives (`qaws_diff_*`) | | cover curves and surfaces; clipping, meshing and the region operations here have no derivatives |

## Regions: Booleans and measures

```c
qaws_surface_curve const* edges[4] = { e0, e1, e2, e3 };
qaws_surface_path square = { edges, 4, 1 }, circle = { &c, 1, 1 };
qaws_surface_region* r;
qaws_surface_clip(&r, surface, &square, &circle, 1, 1, QAWS_CLIP_UNION, QAWS_FILL_NON_ZERO);

qaws_surface_region_get_area(&area, r);          /* surface area */
qaws_surface_region_get_perimeter(&length, r);   /* boundary length on the surface */
qaws_surface_region_integrate(out, r, dim, f, user);   /* integral of f dA */
qaws_surface_region_contains(&inside, r, uv);    /* 1, 0, or -1 on the boundary */
qaws_surface_region_get_path(&uv_path, r, i);    /* the loops in (u, v) */
qaws_surface_region_create_trimmed(&trimmed, r); /* a trimmed surface */
qaws_surface_region_destroy(r);
```

- **Topology.** A patch maps (u, v) one to one onto the surface. So two
  curves cross on the surface exactly where their (u, v) images cross, and
  a point is inside a region exactly when its (u, v) is. `qaws_clip` on the
  images gives the regions' topology, under every clip type and fill rule.
  The curves are the true ones, traced intrinsically, so there is no
  projection error.
- **Area** is the double integral of sqrt(EG - F^2) du dv. Integrals of f dA use the same
  construction, with any density f against the area element. Both go by
  Green's theorem: P(u, v) is the integral of the area element along u,
  with 8-point Gauss panels over each eighth of the domain. The loop integral of P dv is then
  taken round the loops, with 8-point Gauss on every half span of the
  boundary curves.
- **Perimeter**: the integral of sqrt(g(c', c')) dt along the loops.
- **Seams.** On surfaces closed in u or v (cylinders, revolutions, tori),
  the operands are brought into one period before the Boolean:
  - each loop is cut into its period cells (clipped by each cell under the
    fill rule of its own orientation), the pieces translated back by whole
    periods;
  - a loop going once round a closed direction (a latitude line, a pole
    circle) is capped along the domain's edge, and the cap's constant
    restored with the whole period;
  - each operand is united under its fill rule, then the Boolean runs
    under non-zero.
  Loops going round more than once, or round both directions of a torus,
  return `UNSUPPORTED_OPERATION`.
- **Poles**: the area element vanishes there, so areas and integrals over
  caps are ordinary; edges along the seam or on a pole are left out of the
  perimeter.

### Accuracy (test 102, f64)

| Check | Agreement |
|---|---|
| Sphere: geodesic circles' areas against 2 pi R^2 (1 - cos(r/R)) | 7e-11 |
| Sphere: perimeters against 2 pi R sin(r/R) | 1.1e-10 |
| Sphere: a geodesic triangle against Girard's R^2 (angles - pi) | 2.2e-10 |
| Sphere: union, intersection, difference, xor by inclusion and exclusion | 4e-13 |
| Flat sheared patch: a geodesic circle's area against pi r^2 | 4e-11 |
| Flat sheared patch: a union against the 2D engine on the plane's coordinates | 3e-11 |
| Cylinder: a geodesic circle against the unrolled pi r^2 | 5e-11 |
| Wavy bicubic patch: Gauss-Bonnet on a geodesic triangle (the integral of K dA against the angle sum less pi) | 6e-12 |
| Sphere: a geodesic circle across the seam against the cap | 7e-11 |
| Sphere: circles centred on the poles, area and perimeter | 1e-15 |
| Sphere: caps and a band from latitude lines drawn in (u, v) | 9e-15 |
| Sphere: two circles across the seam by inclusion and exclusion | 2e-12 |
| Cylinder: a band between two loops round it, area and perimeter | 4e-15 |
| Cylinder: a circle across the seam against pi r^2 | 5e-11 |
| Torus: circles across either seam against the same circle away from it | 4e-13 |

In f32 the same checks hold to 6e-6.

A Boolean of two circles with their areas takes about 10 ms. Figure 17
shades Booleans on a patch and a sphere with their surface areas.
Figure 18 shows regions across the seams of a sphere, a cylinder and a
torus, and round the sphere's poles.

## Offsets

```c
qaws_surface_offset(&r, surface, paths, n, QAWS_FILL_NON_ZERO, distance, 0, NULL);
qaws_surface_curve_create_offset(&offset_curve, curve, distance, 0);
```

- **Offset curves.** Each point of the base is carried |distance| along
  the geodesic leaving it at a right angle: to the left of travel (about
  S_u x S_v) for a positive distance, to the right for a negative one.
  The points are fitted by a Hermite spline in (u, v), refined until the
  midpoints agree with the exponential map to the tolerance.
- **Regions.** The points within |d| of a region are reached either along
  a conormal geodesic from a smooth boundary point or from a corner. So the
  grown region (d > 0) is the region with:
  - the strips the outward conormal geodesics of length d sweep;
  - geodesic circles of radius d round the convex corners.
  The shrunk region (d < 0) is the region less the inward strips and
  circles round the reflex corners.
- **Corners.** A corner is where the boundary's pieces meet turning, with
  the turn measured in the metric. Only the corners on the side the offset
  moves to need a circle: elsewhere the two strips already overlap. Smooth
  joins need none. A piece ending at a cut along a seam is matched with the
  piece leaving the same point on the seam's other side, so a corner on a
  seam counts like any other. Leaving out the unneeded circles also keeps
  large offsets on open patches inside the patch: an outward circle at an
  inward offset's convex corner would leave the domain.
- **Boundary.** The strips follow the region's own boundary (its loops
  from `qaws_surface_clip`, inside on their left), not the input paths. So
  overlapping operands and holes are handled, and cuts along seams and
  poles are left out. The boundary is split into smooth pieces at its
  corners.
- **Open paths** give their tubes: strips on both sides, with circles at
  every vertex and round ends.
- **Topology.** The strips, circles and region are combined by
  `qaws_clip` in (u, v), cut into one period on closed surfaces, so the
  topology is exact. Folds of the strips past cusps (where the boundary
  curves more than 1/|d| towards the offset) fall inside the other strips
  and circles.

### Accuracy (test 103, f64)

| Check | Agreement |
|---|---|
| Sphere: a geodesic circle grown and shrunk against the circles of radius rho +/- d (area, perimeter) | 1e-10 |
| Sphere: a geodesic triangle grown against A + L R sin(d/R) + (2 pi - A/R^2) R^2 (1 - cos(d/R)) | 1.5e-10 |
| Sphere: a geodesic segment's tube against 2 l R sin(d/R) + 2 pi R^2 (1 - cos(d/R)) | 1.3e-10 |
| Sphere: the offset curve of a circle at the radius rho + d | 6e-11 |
| Sphere: two overlapping circles' union grown against the union of the larger circles | 9e-10 |
| Sphere: a geodesic triangle across the seam, a corner on it, grown against the closed form | 1.5e-10 |
| Flat sheared patch: a parallelogram grown, A + P d + pi d^2, and shrunk, A - P d + d^2 sum cot(theta/2) | 3e-11 |
| Cylinder: a circle across the seam grown and shrunk against pi (rho +/- d)^2 | 6e-11 |
| Cylinder: a band round it grown on both sides | 4e-15 |
| Wavy patch and torus: a geodesic circle's offset against the circle of radius rho +/- d (Gauss lemma) | 2.5e-10 |

In f32 the same checks hold to 7e-5. Figure 19 shows offsets on a sphere,
a wavy patch and a torus.

**Progress and cancel of offsets and shortest paths.** `qaws_surface_offset` and `qaws_surface_curve_create_shortest_path` take a `qaws_progress const*` last (NULL: none; qaws_progress.h). The offset reports the stages region, tube (done: the geodesic strips and circles swept, cancel polled at each), union and result (the Booleans polled at their start); the shortest path passes it to `qaws_shell_curve_create_shortest_path` (aim, seed, path; the trimmed atlas before it is not polled). A cancel returns `QAWS_STATUS_CANCELLED` and no region or curve. Tests 103 and 110: an offset and a path round a region as without progress.

## Sampling and meshing

```c
qaws_surface_sample_desc sd = { QAWS_REGION_SAMPLE_SOBOL, seed, NULL, NULL };
qaws_surface_region_sample(uv, points, region, count, &sd);

qaws_surface_mesh_desc md = { edge_length, 0, 0, 3 };
qaws_mesh_2d* mesh;
qaws_surface_region_triangulate(&mesh, region, &md);
```

- **Sampling.** The region's loops in (u, v) go through `qaws_region_sampler`
  (qaws_region_sample.h). Its density is the area element sqrt(EG - F^2),
  times an optional density per unit area, so its mass-keeping map sends the
  unit square's patterns (random, Sobol, stratified, Halton, R2) to points
  uniform in surface area. The patterns keep their structure through the
  map.
  - **Blue noise** is sample elimination (Yuksel 2015) on five candidates a
    point, with distances measured in space.
  - Regions across seams and round poles sample like any other: the area
    element vanishes at a pole.
- **Meshing.** A constrained Delaunay mesh of the (u, v) loops
  (qaws_triangulate.h), refined by the size field L / sqrt(lambda_max(g)). lambda_max is
  the metric's largest eigenvalue, so no edge is longer than about L on the
  surface. The boundary tolerance is converted the same way. Botsch-Kobbelt
  remeshing rounds can follow.
  - On closed surfaces the cuts along seams are boundary edges of the
    (u, v) mesh; their vertices on the two sides are one point on the
    surface.
  - Near a pole the triangles grow long in u on the surface, since the
    size field is isotropic in (u, v).

### Accuracy (test 104, f64)

| Check | Agreement |
|---|---|
| Sphere, Sobol: mean cos(angle from the centre) over a circle across the seam, against (1 + cos(r/R)) / 2 | 2.5e-6 |
| Sphere, Sobol: z uniform over a band (Archimedes), mean and mean square | 2.3e-6 |
| Sphere, Sobol with the density 1 + z/R: the mean of z against its closed form | 2.2e-6 |
| Sphere, blue noise: 500 points' smallest distance against the packing radius | 1.28 times |
| Sphere: a circle across the seam meshed to 0.05: the triangles' area (relative), the longest edge | 1e-4, 0.0496 |
| Flat sheared patch: a parallelogram's mesh against its area | 4e-15 |
| Torus: a circle across both seams meshed to 0.03 (relative area) | 7.6e-5 |

The same checks pass in f32. Figure 20 shows the points and the meshes.

## Exact topology

```c
qaws_surface_clip_exact(&r, surface, a, b, na, nb, NULL, QAWS_CLIP_UNION, QAWS_FILL_NON_ZERO,
                          boolean, boolean_user);
```

- **What is exact.** qaws has no exact 2D Boolean of its own: the caller
  passes one as `qaws_region_boolean_fn` (an exact Boolean library's region
  Boolean), and every Boolean of the (u, v) images
  goes through it on an integer lattice, so shared edges, touching corners,
  coincident loops and tangencies are decided exactly, not within a
  tolerance. This includes the cuts into period cells and the unions there
  on closed surfaces. A NULL `boolean` returns `INVALID_ARGUMENT`.
  - Curves drawn in (u, v) are taken exactly.
  - Geodesics are taken as their (u, v) Hermite images, which lie within the
    tolerance of the true curves.
- **The default lattice** is 2^-32 of the domain's extent plus a period, with
  48 parameter bits (2^-26 and 24 in float builds).
- **Moved, not cut.** A loop lying within one period cell is moved into the
  first cell without being cut.
- **Cuts at seams.** A curved boundary cut at a seam gives pieces whose ends
  are the doubles nearest the exact cuts. A piece's end a few ulps past its
  curve's start is that start on the kernel's parameter lattice, and the
  kernel orders it there (no edge of zero length). Curved and straight boundaries across
  seams certify.
- **Measures and queries** on the result are the same as for
  `qaws_surface_clip`.

### Checks (test 105)

- **Against the float path:** two geodesic circles' four Booleans, a circle
  moved by a period, and a circle on a torus give the same areas (1e-8).
- **Degenerate inputs drawn in (u, v):**
  - a region with itself: union and intersection are the region, one loop,
    and the difference is empty;
  - squares sharing an edge unite into one loop, with the area the sum to
    2e-16;
  - squares touching at a corner unite into two loops;
  - squares sharing part of an edge across the seam unite with the area the
    sum.
- **Circles across the seam:** five circles and their unions with shifted
  copies certify, with the float path's areas (1e-8).

Figure 21 shows a ring of sixteen squares sharing their sides united into
one band, checkerboards, and a lens.

## Validated geodesics

```c
qaws_geodesic_enclosure* e = NULL;
qaws_surface_geodesic_enclose(&e, surface, 0, p, direction, length, NULL);   /* width 0 = 1e-6 of the domain */
qaws_geodesic_enclosure_get_step(&t0, &t1, &lo, &hi, e, i);           /* a box proven to hold the geodesic over [t0, t1] */
qaws_geodesic_enclosure_get_end(&lo, &hi, &vlo, &vhi, e);             /* boxes for the end and its unit velocity */
qaws_geodesic_enclosure_cross(lo, hi, &count, e, f, cap);             /* crossings of two, certified */
```

On polynomial and rational surfaces (Bezier, B-spline, NURBS, bilinear,
biquadratic), planes, cylinders, cones, spheres and tori, and surfaces of
revolution of such profiles, a geodesic gets
boxes in (u, v) proven to hold it, not just a curve within a tolerance.

- **Arithmetic.** Intervals with outward rounding: each bound moves out by
  one rounding after every operation, and bounds under 1e-290 are put at it
  (denormals are very slow).
- **The surface.** Each Bezier patch carries its derivative nets up to the
  third order, in intervals. A B-spline is cut into Bezier patches by
  knot insertion, also in intervals. A derivative over a box is the net's
  Bernstein form over the box, met with the mean value form from the next
  order. A box over several patches takes the hull. A NURBS (positive
  weights) is cut the same way on its homogeneous points (w P, w); a
  rational patch's derivatives come from the homogeneous ones by the
  quotient rule (Leibniz on X = S W, orders 0 to 3, in intervals). A knot
  of full multiplicity joins its patches with the same tangent only when
  the weights arrange it (a NURBS circle's): that is proven on the nets
  along the whole line, a kink refused. For each two patches meeting there
  the edge's points agree and, polynomial, so do the derivative nets' edge
  rows across it; rational (S_u = (X_u - S W_u) / W), every Bernstein
  coefficient of the edge polynomial (X_u+ - X_u-) W - (W_u+ - W_u-) X
  vanishes (to the data's rounding). A profile of arcs: each joint's two
  tangents agree.
- **Surfaces of revolution.** S = O + r(t) e(theta) + h(t) Z, theta = u
  angle, t = t0 + v s, e = cos X + sin Y. The profile (Bezier, rational
  Bezier, B-spline, NURBS) is taken as a surface of one row, so its r, h
  and their derivatives over a box come from the same nets (knot lines
  included, in v). A profile of arcs gives them by cos and sin of its
  angle, as the curve evaluates it (theta = a0 + sweep (t - t0) / (t1 -
  t0) over each arc's span); its joints are lines (the curvature jumps),
  each checked to join with one point and one tangent, a corner refused.
  The circle's cos and sin are interval ranges (the
  ends' values a few roundings out, an extremum inside taken), and
  d^a_u d^b_v S = angle^a s^b (r^(b) e^(a) + [a = 0] h^(b) Z). A full turn
  is closed in u (smooth across its seam), a closed profile in v.
- **Poles.** Where a whole turn's arc profile ends on the axis a quarter
  turn from it (a sphere's pole), (u, v) degenerate. Within the cap round
  it (the arc up to a quarter turn from the end) the surface is the
  sphere's, S = O + x X + y Y + (c + sg sqrt(R^2 - x^2 - y^2)) Z over the
  plane across the axis: its derivatives in closed form, in intervals.
  The set moves to that chart when it comes within 0.3 of the cap's radius
  of the pole, and back past 0.5 (re-wrapped in a box each way: rho = R
  sin(kr tau), theta = angle u, and back by asin and the box's angles).
  Step boxes in the cap come back in (u, v); one round the pole takes
  every u, its speeds unbounded, and an end whose box holds the pole comes
  back so too. Each step near a pole also keeps its box in the cap chart
  (the cap's own steps, and those in (u, v) within the chart's reach,
  carried over), and crossings take each pair of steps in one chart: both
  near one pole, in its cap; else in (u, v). A stretch proves at most one
  crossing over its steps, so stretches of the two charts sharing steps of
  both curves are refused: none is counted twice. A crossing found in a
  cap comes back as its stretch's (u, v) boxes met (every u at the pole);
  a declared corner met there, as its two end steps' (u, v) boxes.
- **Poles of spline profiles.** A whole turn whose spline profile ends on
  the axis (r = 0 there, to the data's rounding) with its tangent across it
  (h_t = 0 alike) has a pole there, at the end of a profile patch. Its cap
  chart is F(x, y) = f(rho), with f(rho) = h - hp over rho = r. The band
  (half the profile's range, short of its C1 lines) is held as
  (alpha, beta) = (r, h - hp) / tau, with tau = |t - tp|. Its nets are
  divided as for a spline pole: the end row dropped, the next row's h put
  on hp, their change bounding the deviation; so beta and f' vanish at the
  pole. It is taken when rho_tau = alpha + dirn tau alpha_t > 0 over the
  band, so rho increases with tau and its inverse comes from point bounds
  on either side of a Newton solution.
  - With g = f' / rho, d = f'' - g and c, s = (x, y) / rho:
    F_x = g x, F_xx = g + c^2 d, F_xy = c s d,
    F_xxx = c^3 f''' + 3 c s^2 D, F_xxy = c^2 s f''' + s (1 - 3 c^2) D
    (alike in y), D = d / rho. f', f'' and f''' come from the profile by
    the chain rule in t.
  - f' vanishes at the pole, so g = int_0^1 f''(s rho) ds and
    D = int_0^1 (1 - s) f'''(xi_s) ds lie within f''([0, rho]) and
    f'''([0, rho]) / 2; off the pole they are met with the quotients. Round
    the pole c and s are within [-1, 1].
  - So F is bounded to the third order at the pole too: C2 there, its third
    derivatives depending on the way in when f''' does not vanish. The
    steps there are the usual Taylor ones.
- **Poles of spline surfaces.** A surface closed in u whose edge v = vp
  collapses to a point (its patches' edge rows one point) is taken for a
  pole when the surface about it lies on a quadric whose axes are the
  pole's normal and principal directions (a NURBS sphere's or ellipsoid's,
  a paraboloid's). In the frame at the pole P0 (N the normal, from the
  edge's v-derivatives; X, Y across it) the quadric is
  qa x^2 + qb y^2 + qg z^2 = 2 z (a sphere of radius R: all three -1/R),
  fitted by least squares to samples of the band (with a cross term
  2 qe x y, then the frame turned onto the principal directions to clear
  it); the cap is the widest band in v (half the range, 0.3, 0.15) then
  proven on it. The proof is on the nets: over each patch's part of the
  band (de Casteljau in intervals), with x W = (X - P0 W) . X and so on
  (X = w P, W = w), the Bernstein coefficients of
  qa x^2 + qb y^2 + qg z^2 - 2 z (times W^2, zero on the quadric) bound
  Q, and those of W (1 - qg z), all positive, keep the band on the graph's
  branch, b = 1 - qg z > 0; the graph z = F(x, y) is there while
  b^2 > qg Q, and |z - F| <= |Q| / b. The cap chart is the graph's, the
  boxes grown by the bound (the NURBS hemisphere's: 3.6e-14, 1.2e-8 from
  float data).
  Into the chart: (x, y) = ((S - P0) . X, (S - P0) . Y) and its Jacobian,
  in intervals. Back: Krawczyk on that map from a float Newton solution, the
  parameters held to the cap's band (the projection is one to one only
  there), the speeds by the Jacobian's interval inverse; a box round the
  pole takes every u and the band cut, by bisection, to where its rho can
  be. Each parameter's starting radius comes from its own row of the
  Jacobian's inverse (u's is larger by 1 / rho near the pole). When Newton
  from the last solution fails (the guess across the pole), it restarts
  from the u whose point lies most nearly in the box's direction.
- **Poles on no quadric.** When no quadric is proven, the cap chart is the
  surface's own graph z = F(x, y) over the tangent plane. It is taken when
  the band (half the range in v, short of a C1 line in v) is C1 at least
  across its lines in u (the seam one of them when S_uu differs on either
  side of it). A pole needs only a tangent plane (G1): F's second derivatives may depend on the
  way in, as on a B-spline dome whose rings are octagons.
  - The divided nets. Near the pole x = nu a, y = nu b, z = nu e, with
    nu = |v - vp| and (a, b, e) = L / (nu W), L the nets in the pole's frame.
    A patch at the pole has its nets divided by nu exactly in the Bernstein
    basis. The edge row, on P0 to the data's rounding, is dropped. The next
    row's heights are put on the tangent plane first, so e and F's gradient
    vanish all along the pole; these changes bound the deviation, and the
    boxes grow by it. The result is raised back to the weight's degree. A
    patch away from the pole becomes the rational patch (L, nu W).
  - The checks. Over the band's pieces (halved where unproven),
    Jt = a_u (b + nu b_nu) - b_u (a + nu a_nu) keeps one sign (the
    Jacobian of (x, y) is nu Jt), and rho / nu = |(a, b)| >= mr > 0.
  - F's derivatives. With Q = G_u / nu, a function G of (u, v) has
    G_x = (Q Bt - G_v b_u) / Jt and G_y = (G_v a_u - Q At) / Jt (At = x_v,
    Bt = y_v), with no nu left over. F_x and F_y come from G = z (Q = e_u),
    in second-order interval duals. The second derivatives come from F_x and
    F_y, with Q the quotient off the pole, and dirn G_uv over the box (the
    mean value form from the pole) on a box reaching it. The third come from
    those, off the pole only.
  - Boxes. A box's parameters come by Krawczyk. A box round the pole takes
    every u (in 32 pieces, Jt keeping its sign over each) and nu up to
    rho / mr, and has derivatives to the second order only.
  - Steps. At the pole the Taylor forms lack the third derivatives, and
    near it their steps shrink (F's third derivatives grow as 1 / rho on a
    G1 pole, and their enclosures through the polar parameters more). So
    when the Taylor step is shorter or fails, a step of twice the set's
    width is taken by y(t + h) in y + h f(B). Its growth, h |Df| (w + h), is
    then close to a Taylor step's own. The Taylor size kept for the next
    try is halved when it fails, but not below 1e-3 of that step.
  - C1 lines in u. Across one S_uu jumps, so F's second derivatives jump
    across its image, a curve through the pole. A box whose parameters
    reach such a line (within a few roundings) has its second derivatives
    hulled over both sides and no third, as at the pole, so it steps first
    order. On a dome quadratic in u (every knot a C1 line, the seam one), at
    width 1e-5, a meridian over the pole ends 2.7e-3 wide and one along a
    knot line 9.8e-4 (19275 steps); a smaller width does not narrow them
    (3.6e-3 and 8.9e-4 from the default), the jump's hull dominating.
  - Not taken: a line in u only C0 (G1 across it), or an edge with no
    tangent plane (a cone's apex: the row next to it off any plane through
    it).
- **Apexes.** An edge in v that is one point (9 points along it within
  1e-9 of the surface's size, 1e-5 in floats) with no pole's chart is a
  cone's apex: there is no tangent plane, and a geodesic into it does not
  go on. In (u, v) the steps toward it shrink with the distance and never
  reach it (a meridian into a cone of revolution took 240000 steps from
  v = 3.3e-6 to 1.4e-6). So a set within 1e-4 of the range in v of an apex
  is refused (NUMERICAL_FAILURE), and so is one within 1e-2 once a step is
  under 1e-3 of the distance: a path winding round the apex close by (a
  meridian whose float data is a hair off symmetric) would crawl the same
  way. Geodesics passing farther off are enclosed as anywhere.
- **Seams.** A direction whose opposite edges are one curve with the same
  tangent across them (65 points compared, within 1e-9 of the surface's
  size, 1e-5 in floats) is closed: a box there is cut at the seam's copies
  and each part evaluated a period over, the knot lines repeat each
  period, and the seam is crossed as one of them. The boxes follow the
  geodesic across, their coordinate running past the domain by whole
  periods. Crossings of two enclosures meet the second at every period
  copy. The certified arrangement meets each pair so too (the float
  images run on in the lifted coordinate as the boxes do). The area moves
  each segment by whole periods to start next to where the one before
  ends; a chain that then does not close winds round the closed direction
  and bounds no region (`UNSUPPORTED_OPERATION`), as does one a period
  wide.
- **The equation.** y = (u, v, u', v') with y' = f(y), f = (u', v', a) and
  a^k = -G^k_ij w^i w^j. Its second derivative y'' = (a, Da) takes the
  gradient of a in (u, v) by interval duals (through the third
  derivatives) and in w directly.
- **A step** of length h from the set y^ + A r:
  - the a priori box B: Y + [0, h] f(B) within B (Picard), from Y + [0, h]
    f(Y) inflated; the geodesic over the step lies in B, and B is the
    step's box;
  - the end: y^ + h f(y^) + (I + h Df(Y)) A r + h^2/2 y''(B), carried in
    Lohner's moving frame: A is the orthonormal part of the propagated
    matrix (Gram-Schmidt, widest columns first), and r is re-enclosed
    through an interval enclosure of A's inverse (from A^T and the bound
    |I - A^T A|). The set stays a thin slanted parallelepiped instead of a
    box re-wrapped every step. It is met with the box the step maps the
    previous one to (y^ + h f(y^) + (I + h Df(Y)) (Y - y^) + ...), which
    cuts the parallelepiped's corners;
  - across a line where the surface is only C1 (a quadratic's inner knot,
    a cubic's double one) the second derivatives jump, and with them a: the
    Taylor and mean value forms fail there. The steps stop short of the
    line, then the whole set crosses in one step. The derivative of a path
    crossing at tau is V(h, tau) S V(tau, 0), with S = I + (a_after -
    a_before) e^T / w the saltation matrix (w the speed across the line)
    and V the variational flow on either side; the step's map is Lipschitz,
    so the mean value form holds with the hull of these. The path from y^
    is split where it crosses, each part from its own side's patches;
  - along such a line (a set straddling it with the speed across it near
    0, or a crossing whose step does not close), only S_uu jumps at a line
    u = c (S and S_u go on), so of the Christoffel symbols only G^k_11 =
    g^kl S_uu . S_l, and a's term G^k_11 u'^2. With f_c the field without
    it, continuous and smooth on either side, y(t + h) lies in
    y + h f_c(y) + h^2/2 y''(B) + h f_j(B): the derivative of f_c along the
    paths and its Jacobian for the mean value form are hulls over both
    sides, f_j = -G^k_11 u'^2 bounded over B. It is small while u' is, so
    a geodesic along a knot line steps as one off it (the half-ellipsoid's
    principal sections u = 0 and 0.25: 4040 and 6591 steps, boxes 4.1e-6
    and 4.7e-6, where y + h f(B) took 280000 and 98000 for 9.0e-5 and
    4.8e-4);
  - a line crossed while the set runs along one of the other direction:
    the line crossed (its speed away from 0) is the one the steps stop
    short of, and the step over it, short since the whole set passes in
    it, is y + h f(B). A set run along a knot line across three others:
    27793 steps, boxes 1.6e-5 (with the line run along taken as the one
    met, nothing cut the steps short of those crossed: 815719 steps, boxes
    5.4e-3).
- **Steps.** The remainder goes as h^3 against an allowance proportional to
  h, so the step is scaled by the square root of their ratio. A velocity's
  remainder counts with the length left. Expect about ten times the steps
  for a hundred times narrower boxes (a second-order method).
- **Crossings.** Two enclosed geodesics:
  - none where no step boxes meet;
  - exactly one in a stretch where they meet, when the cross product of the
    two velocity hulls there has one sign (no second crossing: the chord
    between two would lie in both direction cones), and Miranda's theorem
    holds for A(s) - B(t) seen across each curve's mean direction
    (opposite signs on opposite faces of the stretch, so a crossing);
  - otherwise `CERTIFICATION_FAILED`. The crossing's box is the hull of the
    meeting step boxes' common parts, about a step across.
- **Refusals.** Other surfaces, degrees past 7, a weight not positive, a
  kinked knot line: `UNSUPPORTED_OPERATION`. A geodesic
  reaching the domain's edge: `OUT_OF_RANGE`, also when the set is within
  twice its width of the edge and no step can be validated there (the a
  priori box's margin reaches past it). A step that cannot be validated
  elsewhere (the metric degenerates): `NUMERICAL_FAILURE`.

| Check (test 109) | f64 | f32 |
|---|---|---|
| Parabolic cylinder z = x^2, length 1.5: the closed form's end (unrolled by arc length) inside the end box | box 1.8e-6 | same |
| A plane parametrized unevenly (bicubic), length 0.6: the straight line's end inside | box 3e-6 | same |
| Bicubic B-spline bump, length 0.9: the float geodesic's end (tolerance 1e-12) inside | box 1.3e-5 | box only |
| Crossings on the bump: one, its box holding the float crossing; none for a pair apart | 1.3e-4 box | counts |
| Biquadratic egg crate (C1 at its knots), three geodesics across its lines one at a time and one along the diagonal through a knot corner (both lines in one step): the accurate ends inside the end boxes; one leaving the domain across lines: `OUT_OF_RANGE` | box 5.5e-5 | under 1e-4 |
| Biquadratic B-spline symmetric about its knot line u = 0.5 (S_uu jumping across it): that line, a geodesic, run along both ways across v's three knot lines at width 1e-5, the ends by its arc length inside | box 1.6e-4, 9432 steps | 1.7e-4, 9432 |
| NURBS hemisphere (double knots, C1 by its weights), three great circles across its knot lines: the closed form's ends (back to (u, v) by the closest point) inside | box 2.1e-6 | same |
| A spherical triangle on the hemisphere across a knot line (resolution 1024): its area bounded round Girard's angle excess 0.29526 | [0.28872, 0.30188] | contains it |
| Across the hemisphere's seam u = 0 = 1: a great circle's end box past u = 1 holding the closed form's; two great circles crossing near it from either side, one crossing found a period over, its box holding the true point, and the pair certified as an arrangement; a spherical triangle over the seam, its area round Girard's 0.268296; a triangle round the pole refused | [0.26284, 0.27380] | same |
| A cylinder of revolution (a straight profile, geodesics straight in (u, v)) from u = 0.8 round its seam: the line's end inside | box 1.6e-6 | 1.7e-6 |
| A torus of revolution of a NURBS circle (rational, closed both ways), across both seams: the accurate geodesic's end (a period over) inside | box 1.8e-6 | 1.9e-6 |
| Of arcs: the unit sphere's zone of latitudes [-1, 1], a great circle from u = 0.9 over the seam (its end back to (u, v) in closed form) inside | box 2.1e-6 | same |
| Of arcs: a torus of a whole circle, across both seams, the accurate end inside | box 1.9e-6 | same |
| The unit sphere of a half circle: a meridian over its north pole, a great circle passing 0.04 from it, a meridian leaving it; the closed form's ends inside | box 5.5e-6 | 8.1e-6 |
| The same, ending at the pole: the end's box every u, v from 0.999999 to 1 | | same |
| The NURBS hemisphere's pole: a meridian over it, a great circle by it, one from it (the closed form's ends back by the closest point) inside; one ending at it, every u, v from 0.99997 | box 1.8e-5 | 2.4e-5 |
| The NURBS half-ellipsoid's pole (semi-axes 1.5, 1, 0.8; a quadric's cap): four geodesics over it 1.6 long, two along the knot lines u = 0 and 0.25 (its principal sections), two 0.02 off them; the ends by RK4 on the implicit ellipsoid inside, fewer than 20000 steps each | box 1.4e-5, 10676 steps | 1.7e-5, 10686 |
| A whole turn of a cubic Bezier profile (0, 1), (0.4, 1), (0.8, 0.6), (1, 0) (its pole on no sphere, F only C2 there), 1.2 long from v = 0.6: the meridian u = 0.1 over the pole, its end on u = 0.6 by the arc length; two geodesics heading 0.05 and 0.15 off it, by the pole, their ends by RK4 in (u, v) (f64) inside | boxes 3.5e-6 (the meridian, 6291 steps) to 1.4e-5 (10459), at most 15907 steps | under 1e-4 |
| A B-spline dome's pole (on no quadric; periodic bicubic in u, rings of 8 points, only G1 at the pole), width 1e-5, 1.2 long from v = 0.6: the mirror meridian u = 0.3125 over the pole, its end on u = 0.8125 by the arc length; two geodesics heading 0.02 and 0.05 off it, by the pole in its cap, their ends by RK4 in (u, v) (f64) inside | boxes 9.4e-5 (the meridian, 6121 steps) to 4.3e-4 (8767) | same |
| Crossings at poles: two meridians at the sphere's pole (one, its box reaching v = 1); a meridian and a great circle passing by the pole (one, at v = 0.99167, the true point inside); the NURBS hemisphere's two meridians (one, reaching its pole) | | same |
| A spherical triangle with a corner 0.094 from the pole, all within the cap's reach: certified (no crossings, its corners met in the cap), its area round Girard's 0.285987 | [0.281695, 0.290321] | [0.281701, 0.290325] |
| Refusals: a surface of revolution of a Hermite profile; a geodesic leaving the domain; a double knot meeting at a kink (the same knot with one tangent taken); a profile of two arcs round a corner (an S of two taken); a NURBS double knot whose weights break its tangent | | |

**Progress and cancel of enclosures.** `qaws_surface_geodesic_enclose`, `_geodesics_certify` and `_geodesic_polygon_area` take a `qaws_progress const*` last (NULL: none; qaws_progress.h). Enclose reports one stage, steps (done of 1000000 along the length); certify reports enclose (1000 a segment) and cross (of the pairs); polygon_area reports enclose and cells (of the cells, then of their rows). Cancel is polled at each, through the steps, the pairs and the cells. A cancel returns `QAWS_STATUS_CANCELLED` with no enclosure and the outputs untouched. Test 109: on two geodesic triangles of a bump, each as without progress; cancelled at its 1st to last poll, nothing published.

### Certified arrangements and areas

```c
qaws_geodesic_segment g[n];   /* start, (u, v) direction, length */
qaws_surface_geodesics_certify(&crossings, surface, g, next, n, 0, NULL);   /* next[i]: the segment starting where i ends */
qaws_surface_geodesic_polygon_area(&lo, &hi, surface, g, n, 0, 512, NULL);   /* g round a polygon */
```

- **Arrangements.** Every pair of segments' enclosures is crossed, and the
  float images (`qaws_surface_curve_create_geodesic_ray`) must cross
  exactly as often, each crossing inside a certified box. A Boolean of
  regions bounded by these segments, taken with `qaws_surface_clip_exact`
  on the images, then has the true geodesics' topology away from the
  declared corners.
- **Corners are declared, never inferred.** Ends that are merely near are
  crossed like any other stretch: if the boxes cannot tell whether two
  segments cross there, certification fails. A polygon's corner is
  declared by `next[i] = j` (segment i ends where segment j starts;
  `QAWS_GEODESIC_NO_CORNER` or `next` NULL for none); two segments whose
  starts are the same point exactly share it too. A shot segment's true
  end is not exactly the next start, so a declared corner is a contract
  that changes the geometry:
  - the two tubes must meet there, else `CERTIFICATION_FAILED` (in f32,
    pass a width that covers the data's own error, e.g. 1e-4 for edges
    taken from float fits);
  - the stretch where they meet is proven by transversality to hold at
    most one meeting, and the corner is taken as simple: the segments cut
    at their meeting, or joined across the gap;
  - inside the corner's box (the meeting and both end step boxes, grown
    by the images' tolerance) crossings are neither counted nor checked.
- **Areas.** The polygon is the closed curve of the segments, each true
  end joined to the next start by a straight (u, v) segment; its region is
  where that curve winds a nonzero number of times round.
  - The chain of boxes round the curve: each segment's step boxes, then
    the box from its last one to the next start.
  - A polyline through a point of each two consecutive boxes' common part
    (it holds the curve's point where one hands over to the next) runs in
    the boxes as the curve does, so straight-line homotopy in each convex
    box gives it the same winding number round any point outside them.
  - A grid over the boxes (resolution cells along the longer side). Each
    free component of cells (clear of every box) is classified by that
    winding number at one cell's centre, each side test proven in
    intervals; when one cannot be told, `CERTIFICATION_FAILED`. A pocket
    cut off by the tubes is thus classified, not assumed inside.
  - Each cell counts with the interval of |Su x Sv| over it (the
    derivatives' interval forms), clamped to the domain: inside cells in
    both bounds, the boxes' cells in the upper one only. The gap shrinks
    as the cells do: about the perimeter times a cell, plus the area
    element's change over a cell.

| Check (test 109) | f64 | f32 |
|---|---|---|
| Two geodesic triangles on the bump (edges from `qaws_surface_curve_create_shortest_path`): crossings certified, as many as the float curves' | 2 | 2 |
| Corners undeclared: the same triangles fail (ends a hair apart are not shared) | yes | yes |
| A triangle's area, 512 cells: the bounds hold the float region's area, gap under 6% | [0.16793, 0.17617] holds 0.17205 (1.1 s) | same to 1e-5 |
| Regression: a C on the identity plane whose passage (0.002 wide) the grid closes: its area 0.4796 in the bounds | [0.4514, 0.4999] at 256 cells, [0.4761, 0.4823] at 2048 | same |
| Regression: two segments crossing 5e-8 from one's end and the other's start, no corner declared: never certified as no crossing | fails | fails |

In f32 the triangles take tubes 1e-4 wide (their edges' data miss the
corners by about 1e-5).

The boxes are computed in double in both builds; f32 builds round the
reported bounds outward to floats.
 Figure 27 shows three geodesics on the
bump, the crossing's step boxes and box, and an end box with the float end
inside.

## Geodesic queries

```c
qaws_surface_distance(&d, surface, a, b, 0);                                  /* along the surface */
qaws_surface_log(xy, surface, p, points, count, 0);                          /* the surface about p laid flat */
qaws_surface_find_center(&q, &sum, surface, points, weights, count, 2, 0);   /* the points' average */
qaws_surface_curve_closest_point(&t, &q, &d, curve, p, 0);                   /* a curve's point nearest p */
qaws_surface_curve_intersect(crossings, &count, a, b, capacity);             /* where two curves cross */
qaws_surface_curve_closest_points(&ta, &tb, &pa, &pb, &d, a, b, 0);          /* two curves' nearest pair */
qaws_surface_region_distance(&d, &nearest, region, p, 0);                    /* signed: negative inside */
```

The curves are any surface curves: geodesics, circles' arcs, offsets, or
curves drawn in (u, v).

- **Distance between two points.** The length of the geodesic between them,
  aimed by shooting from the chord. It is the locally shortest geodesic,
  the one the chord leads to, as in `qaws_surface_curve_create_geodesic`.
- **The logarithmic map.** `qaws_surface_exp`'s inverse: per point, the
  direction and the distance to set off with from p to get there along the
  shortest geodesic, as x y in p's tangent plane (x along S_u). With it a
  drawing, a grid or a brush is laid on a surface about p without
  a mesh. 64 geodesics are run from p once; each point is aimed at by Newton
  from every place they pass nearest it, over a closed direction's seam too,
  and the shortest that arrives is kept. As a velocity for
  `qaws_surface_exp`, with g = {E, F, G} from `qaws_surface_get_metric` and
  D = E G - F^2: du = x / sqrt(E) - y F / sqrt(E D), dv = y E / sqrt(E D),
  the length hypot(x, y).
  Against great circles, from the poles too: 4e-11; against a torus's
  global distances (Mathematica): 2e-13. On a torus about 5 ms a point.
- **The same about one point, many times.** `qaws_tangent_map` keeps the 64
  geodesics from p, run once out to `distance` along the surface (0: all of
  it; points farther than it may not be found). `qaws_tangent_map_log` is then
  `qaws_surface_log` for any points at any time, and `qaws_tangent_map_exp`
  the way back from x y in the tangent plane to (u, v): a decal or a brush
  dragged about under the hand. A point asked alone takes 2 ms instead of 50
  on a bicubic surface of 5 x 5 spans. Points are shared out through the
  executor; any threads may ask at once; the surface must outlive the map.
  `HUGE_VAL` twice where `log` finds no geodesic, or `exp`'s leaves the
  surface.
- **A curve's closest point to p.** Inside the curve, the nearest point is
  where the geodesic from the curve to p leaves the curve square: the root
  of f(t) = g(c'(t), w(t)), with w that geodesic's unit starting velocity.
  The search:
  - samples 64 points of the curve;
  - brackets f round the three nearest local minima of the chord in space;
  - refines each bracket by Illinois regula falsi;
  - also compares the curve's two ends.
- **Crossings.** The (u, v) images are met with
  `qaws_curve_find_intersections_2d`. On a closed surface, b's copies one
  and two periods away in each closed direction are met too. A crossing is
  as accurate as the images, which lie within the tolerance of the true
  curves.
- **Two curves' closest points.** A crossing at distance 0 when they cross.
  Otherwise it takes the nearest pair of 64 x 64 samples, then alternates
  closest points (b's to a's point, then a's to b's) until they stop
  moving.
- **A point's distance to a region.** The nearest boundary curve, skipping
  the region's cuts along seams. Curves are taken nearest first by a lower
  bound (the chord in space to 16 samples, less the samples' spacing, since
  a geodesic is no shorter than its chord); the search stops once the bound
  passes the best distance. The sign comes from
  `qaws_surface_region_contains`.
- **Shortest paths round a region.** `qaws_surface_curve_create_shortest_path(&curve,
  surface, obstacles, p0, p1, 0, progress)` trims the surface to the region's outside: the
  region's loops run backwards as holes, bounded by the domain's edges or by a
  closed direction's two rims. It then runs
  `qaws_shell_curve_create_shortest_path` (geodesics touching the holes,
  joined along their rims) and returns the runs end to end as one curve
  drawn in (u, v). A region whose boundary is cut along a seam is refused.
  With no obstacles (NULL) it is the shortest geodesic over the whole
  surface, seeded by the shells' distance field: on a torus, over the tube
  or round the hole, whichever is shorter.

| Check (test 110) | f64 | f32 |
|---|---|---|
| Sphere: distance between two points against the great circle | 1e-13 | 1e-6 |
| Sphere: a point's distance to a geodesic against the angle to its plane | 2e-11 | 3e-7 |
| Sphere: two geodesics' crossing against the great circles' meeting; closest distance 0 | 6.5e-11 | 1e-5 |
| Sphere: signed distance to a geodesic disk, outside and inside | 3e-10 | 1e-6 |
| Cylinder: two geodesic segments apart against the unrolled segments | 1e-12 | 2.4e-7 |
| Shortest paths round a disk, on a plate and on a cylinder, against the taut string (unrolled) | 2e-10 | 1.7e-5 |
| Torus R = 1, r = 0.35, no obstacles: four shortest paths (seeded) against the global distances (Mathematica, `reference/110_torus_distance.wls`) | 1e-8 | 1e-4 |

Figure 28 shows points joined to their closest points on a geodesic, a
crossing, a closest pair, signed distances to a disk, and shortest paths
round two disks on the B-spline bump.

Geodesic fits (paths and circles) are refined by doubling until their
midpoints agree with the integrated rays, and stop once the error no longer
falls (it falls sixteenfold per doubling for a cubic): on a steep surface
the rays' own accuracy (3e-9 there) can sit above the tolerance.

## Medial axis

```c
qaws_surface_medial_desc md = { 0.04 };          /* resolution on the surface */
qaws_surface_medial_axis* m;
qaws_surface_region_medial_axis(&m, region, &md);
qaws_surface_medial_axis_get_segment(uv, radius, m, i);
qaws_surface_medial_axis_get_junction(&uv, &radius, m, i);
qaws_surface_medial_axis_get_max_inscribed(&centre, &radius, m);
```

- **What it is.** The axis is the set of points at the same geodesic
  distance from two or more nearest boundary points: the centres of the
  largest geodesic circles inside the region.
- **Boundary features.** The boundary is taken as its smooth pieces, split
  at corners, plus its corners. Cuts along seams and poles are not features,
  and their ends are not corners, since the boundary continues smoothly
  across them.
- **Labels.** Conormal geodesics are traced inward from samples of the
  pieces, with fans of geodesics from the corners. They label a mesh of the
  region, sized by the metric, with each vertex's nearest feature. Labels
  are then checked across edges by true distances.
- **Crossings.** A mesh edge whose ends have nearest boundary points far
  apart crosses the axis. The crossing is found on the edge where the two
  features' true geodesic distances agree: a piece's by Newton on its foot
  point, a corner's by shooting. A crossing nearer a third feature is off
  the axis and is dropped.
- **Junctions.** Within a triangle, two crossings are joined by a segment.
  Where three features meet, the junction (equally far from all three) is
  found by Newton.
- **Accuracy.** The axis is resolved to the resolution along it, and its
  points are on the true axis to the tolerance.
- **Weights.** With `weight_fn` (`qaws_skeleton`'s type) each feature's
  distance is divided by its weight, in the labels, the crossings and the
  junctions: the weighted medial axis, its radii those times. A piece's
  weight comes from `weight_fn` with the path and curve as
  `qaws_surface_region_get_path` gives them and the knot span where the
  piece starts; a corner takes the larger of its two pieces'.
- **Pure axis.** `pure = 1` drops every branch (segments chained through
  points of degree two) with an end on the boundary (radius 0, a convex
  corner, or a last end within 4 resolutions of it); junctions are kept, a
  junction whose branches all went stays as a lone point.
- **Planes.** On a plane parametrized affinely the axis is the planar one,
  exact: the loops mapped to the plane's isometric frame, `qaws_skeleton`
  at splice angle pi, lines as one segment, conics in pieces within the
  resolution.

| Field of `qaws_surface_medial_desc` | Meaning | Zeroed |
|---|---|---|
| `qaws_scalar resolution` | mesh edge length on the surface | 1/40 of sqrt(area) |
| `qaws_skeleton_weight_fn weight_fn` | each boundary piece's weight (> 0) | every weight 1 |
| `void* weight_user` | passed to `weight_fn` | |
| `qaws_progress progress` | stages and cancel (below) | none |
| `int pure` | 1: drop branches touching the boundary | 0: the whole axis |

### Checks (test 106, f64)

| Check | Agreement |
|---|---|
| Sphere: a band between latitudes, the axis on the middle latitude at the half-width | 2.5e-11 |
| Sphere: a geodesic triangle's junction and largest circle against the spherical inradius | 1.3e-11 |
| Cylinder: a rectangle's axis, unrolled, on the plane rectangle's, radii the side distances | 3.5e-12 |
| Wavy patch: axis points inside the region shrunk by r - 1e-6, outside it shrunk by r + 1e-6 | 5 of 5 |
| Wavy patch: shrunk by the largest inscribed radius less 1e-6 a part left, plus 1e-6 nothing | yes |
| Flat patch, a rectangle with its bottom at weight 2: radii the plane's weighted distances, the largest 1.6 / 3 | 1e-7 |

In f32 the same checks hold to 3e-6. A test run takes about 14 s. Figure 22
shows axes, junctions and the largest inscribed circles on a sphere, a wavy
patch and a torus.

## Mitered skeletons

```c
qaws_surface_region_mitered_skeleton(&axis, region, &desc);   /* the medial axis accessors */
```

The straight skeleton's analogue on a surface. There are no lines to move,
so each edge (the boundary between two corners, smooth joins merged)
moves as its line: the edge carried on past both ends by the geodesics of
its end tangents. Its front at time t is that curve's geodesic offset by t.

- **Who sweeps a point first.** The edge nearest it (the foot of the
  conormal geodesic on its line) among the edges whose wedge holds it: at
  a convex corner the point must be nearer the edge's line than the
  neighbour's, at a reflex corner farther. Inside a reflex corner this
  gives the mitre (the bisector), where the medial axis has a parabola.
- **Distances.** The side of the line comes first, in (u, v) (the map
  keeps sides): right of it, the edge does not count; left, the foot by
  Newton from the nearest point, then from a fan of starts.
- **The skeleton.** A mesh of the region (the resolution, 0: 1/40 of the
  square root of the area), each vertex labelled; where two labels meet
  on a mesh edge, bisection finds the change; two crossings in a triangle
  make a segment, three labels a junction (Newton on the three distances).
  Crossings at radius 0 are the boundary: snapped to the corner within a
  mesh edge, else dropped.
- **Weights.** With `weight_fn` each edge moves at its weight (its first
  piece's): the distances are divided by it in the wedges' comparisons and
  the junctions, the times the swept distances over it.
- **Reflex corners: the wavefront.** Each vertex is the point its two
  fronts reach together (Newton on the two distances), moved in steps of
  time; its paths are the segments. Edge events (a front's part shrunk to
  nothing: a junction, its neighbours joined) and split events (a vertex
  reaching another front inside its part: that part cut in two) are found
  by bisection in time and placed by Newton on the three lines. Curved
  fronts touching inside both are cut there and two vertices leave along
  the ridge; collinear fronts join, facing parallel ones meet along a ridge.
  When the wavefront fails, the nearest-edge mesh above is used, every edge
  tried in its wedges.
- **Every corner convex**: the nearest-edge mesh above.
- **Planes.** On a plane parametrized affinely: the planar straight
  skeleton (`qaws_skeleton`, mitered), exact, split events included, each
  span at its own weight.
- **Refused** (`UNSUPPORTED_OPERATION`): a loop without corners (its
  skeleton is the medial axis) and loops cut along a seam or a pole.

| Check (test 106) | f64 | f32 |
|---|---|---|
| An L on a cylinder, unrolled: segment ends on the plane L's straight skeleton, times the swept distances; the mitre from the reflex corner found | 1e-8 (ends at corners 1e-5) | 2e-4 |
| A rectangle on a flat patch, its bottom at weight 2: times the weighted distances, the top 1.6 / 3 | 1e-7 | |

Figure 30 shows mitered skeletons against medial axes for an L on the
wavy patch and a dart of shortest paths on the bump.

**Progress and cancel of medial axes and skeletons.** `qaws_surface_medial_desc.progress` (qaws_progress.h) reports the medial axis's stages features, traces (done of the features), mesh, labels (of the vertices, then the triangles) and axis (of the triangles), and the mitered skeleton's edges, mesh, labels (of the vertices) and crossings (of the triangles). Cancel is polled at each, through them and inside the mesh. A cancel returns `QAWS_STATUS_CANCELLED` and no axis. `qaws_surface_mesh_desc.progress` is passed to the triangulation (`qaws_triangulate_desc.progress`); its remeshing polls the same cancel. Test 106: a rectangle on a flat patch, each as without progress, no axis when cancelled at its 1st to last poll.

## Reference

Every public name of the header. `tolerance` 0 means the default (1e-10 of
the domain's diagonal, 1e-5 in float builds). Objects returned through
`out_*` pointers are owned by the caller and freed with the matching
`_destroy`; `get_*` views stay valid while their owner lives.

### Types

```c
typedef struct qaws_surface_curve qaws_surface_curve;            /* opaque */
typedef struct qaws_surface_region qaws_surface_region;          /* opaque */
typedef struct qaws_geodesic_enclosure qaws_geodesic_enclosure;  /* opaque */
typedef struct qaws_surface_medial_axis qaws_surface_medial_axis; /* opaque; also the mitered skeleton */

typedef enum qaws_surface_curve_kind
{
	QAWS_SURFACE_CURVE_UV = 0,          /* a curve drawn in (u, v) */
	QAWS_SURFACE_CURVE_GEODESIC,        /* a geodesic segment (or ray) */
	QAWS_SURFACE_CURVE_GEODESIC_ARC,    /* an arc of a geodesic circle */
	QAWS_SURFACE_CURVE_GEODESIC_OFFSET  /* a curve's geodesic offset */
} qaws_surface_curve_kind;

typedef struct qaws_geodesic_segment { qaws_vec2 start; qaws_vec2 direction; qaws_scalar length; } qaws_geodesic_segment;
#define QAWS_GEODESIC_NO_CORNER 0xffffffffu   /* next[i] value: no declared corner */

typedef struct qaws_surface_path
{
	qaws_surface_curve const* const* curves;   /* consecutive curves, end to start (borrowed) */
	unsigned int curve_count;
	int closed;
} qaws_surface_path;

typedef struct qaws_surface_crossing
{
	qaws_scalar parameter_a;    /* of curve a's (u, v) image */
	qaws_scalar parameter_b;
	qaws_vec2 point;            /* in a's (u, v) */
} qaws_surface_crossing;

typedef void (*qaws_surface_region_fn)(void* user, qaws_scalar u, qaws_scalar v, qaws_vec3 point, qaws_scalar* out_values);

struct qaws_exact_desc;
typedef qaws_status (*qaws_region_boolean_fn)(void* user, qaws_clip_result** out_result, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule, qaws_path_2d const* subjects, unsigned int subject_count, qaws_path_2d const* clips,
	unsigned int clip_count, struct qaws_exact_desc const* lattice);
```

`qaws_region_boolean_fn`: the exact 2D Boolean of closed regions run on
the (u, v) images (clips NULL with `clip_count` 0 and `QAWS_CLIP_UNION`: the
subjects' union under the rule), every decision exact on the lattice.

| Field of `qaws_surface_sample_desc` | Meaning | Zeroed |
|---|---|---|
| `unsigned int kind` | `QAWS_REGION_SAMPLE_*` ([region_sample.md](region_sample.md)); `BOX` not supported | random |
| `unsigned long long seed` | the pattern's seed | 0 |
| `qaws_scalar (*density)(void* user, qaws_scalar u, qaws_scalar v)` | optional, >= 0, per unit surface area | uniform in area |
| `void* density_user` | passed to `density` | |
| `qaws_progress progress` | stages "prepare" (the sampler, cancel only), "draw" (the points, or blue noise's candidates), "eliminate" (blue noise) and "evaluate" (the points on the surface); `QAWS_STATUS_CANCELLED`, the outputs then partly written | none |

| Field of `qaws_surface_mesh_desc` | Meaning | Zeroed |
|---|---|---|
| `qaws_scalar edge_length` | surface length | 1/30 of the region's size |
| `qaws_scalar tolerance` | boundary deviation on the surface | edge_length / 100 |
| `qaws_scalar min_angle` | degrees in (u, v) | 25 |
| `unsigned int remesh_iterations` | Botsch-Kobbelt rounds after refinement | none |
| `qaws_progress progress` | as `qaws_triangulate_desc.progress`; the remeshing is not polled | none |

`qaws_surface_medial_desc`: see [Medial axis](#medial-axis).

### Metric, exponential map and curves

```c
qaws_status qaws_surface_get_metric(qaws_scalar* out_g, qaws_scalar* out_christoffel, qaws_surface const* surface,
	qaws_scalar u, qaws_scalar v);
qaws_status qaws_surface_exp(qaws_vec2* out_point, qaws_vec2* out_velocity, qaws_surface const* surface, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_uv(qaws_surface_curve** out_curve, qaws_surface const* surface,
	qaws_curve const* uv_curve);
qaws_status qaws_surface_curve_create_geodesic(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 a,
	qaws_vec2 b, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_geodesic_ray(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_geodesic_arc(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 centre,
	qaws_scalar radius, qaws_scalar angle0, qaws_scalar angle1, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_bezier(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_vec2 const* controls,
	unsigned int control_count, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_offset(qaws_surface_curve** out_curve, qaws_surface_curve const* base, qaws_scalar distance,
	qaws_scalar tolerance);
void qaws_surface_curve_destroy(qaws_surface_curve* curve);
qaws_surface_curve_kind qaws_surface_curve_get_kind(qaws_surface_curve const* curve);
qaws_surface const* qaws_surface_curve_get_surface(qaws_surface_curve const* curve);
qaws_curve const* qaws_surface_curve_get_uv(qaws_surface_curve const* curve);
qaws_status qaws_surface_curve_get_length(qaws_scalar* out_length, qaws_surface_curve const* curve);
qaws_status qaws_surface_curve_evaluate(qaws_vec2* out_uv, qaws_vec3* out_point, qaws_surface_curve const* curve,
	qaws_scalar t);
```

- `get_metric`: `out_g` = { E, F, G }, `out_christoffel` = { G1_11, G1_12,
  G1_22, G2_11, G2_12, G2_22 }, either may be NULL. `NUMERICAL_FAILURE` where
  S_u x S_v = 0.
- `exp`: `out_velocity` (unit, in (u, v)) may be NULL.
- `create_uv` copies the 2D curve. The surface is borrowed by every curve
  and must outlive it.
- `create_geodesic_arc`: angles in radians, a full turn closes the circle;
  `INVALID_ARGUMENT` past the injectivity radius (the circle crosses itself).
- `create_bezier`: de Casteljau's construction with geodesics for its straight
  lines, each run the share t of its length; on a plane the Bezier curve. It
  leaves the first control along the first leg and reaches the last along the
  last one, so two curves join smoothly where those legs make one geodesic. A
  control a period over in a closed direction makes its leg go round. 2 to
  `QAWS_SURFACE_CURVE_BEZIER_CONTROLS` (64) controls, not all one point; t from
  0 to 1 runs evenly over the (u, v) image's range. `NUMERICAL_FAILURE` where a
  geodesic is not found.
- `create_offset`: the base must be G1; positive distance to the left of
  travel about S_u x S_v.
- `get_uv`: the (u, v) image, owned by the surface curve; its range from
  `qaws_curve_get_parameter_range`. `evaluate` takes that image's parameter.
- `get_length`: geodesics exact to the tolerance; others by Gauss quadrature
  of |S_u u' + S_v v'|.

### Validated geodesics

```c
qaws_status qaws_surface_geodesic_enclose(qaws_geodesic_enclosure** out_enclosure, qaws_surface const* surface, qaws_scalar width, qaws_vec2 p,
	qaws_vec2 direction, qaws_scalar length, qaws_progress const* progress);
void qaws_geodesic_enclosure_destroy(qaws_geodesic_enclosure* enclosure);
unsigned int qaws_geodesic_enclosure_get_step_count(qaws_geodesic_enclosure const* enclosure);
qaws_status qaws_geodesic_enclosure_get_step(qaws_scalar* out_t0, qaws_scalar* out_t1, qaws_vec2* out_lo,
	qaws_vec2* out_hi, qaws_geodesic_enclosure const* enclosure, unsigned int index);
qaws_status qaws_geodesic_enclosure_get_end(qaws_vec2* out_point_lo, qaws_vec2* out_point_hi, qaws_vec2* out_velocity_lo,
	qaws_vec2* out_velocity_hi, qaws_geodesic_enclosure const* enclosure);
qaws_status qaws_geodesic_enclosure_cross(qaws_vec2* out_lo, qaws_vec2* out_hi, unsigned int* out_count,
	qaws_geodesic_enclosure const* a, qaws_geodesic_enclosure const* b, unsigned int capacity);
qaws_status qaws_surface_geodesics_certify(unsigned int* out_crossings, qaws_surface const* surface, qaws_geodesic_segment const* segments,
	unsigned int const* next, unsigned int count, qaws_scalar width, qaws_progress const* progress);
qaws_status qaws_surface_geodesic_polygon_area(qaws_scalar* out_lo, qaws_scalar* out_hi, qaws_surface const* surface,
	qaws_geodesic_segment const* segments, unsigned int count, qaws_scalar width, unsigned int resolution, qaws_progress const* progress);
```

- `width`: the end box's side to aim for, relative to the domain's diagonal
  (0 = 1e-6). `resolution`: cells along the longer side (0 = 256).
- `enclose` statuses: `UNSUPPORTED_OPERATION` (other surfaces, a weight not
  positive, a kinked full-multiplicity knot), `OUT_OF_RANGE` (a box leaves
  the domain across an open edge), `NUMERICAL_FAILURE` (a step cannot be
  validated, a cone's apex), `CANCELLED`.
- `cross` writes up to `capacity` boxes and the full count;
  `CERTIFICATION_FAILED` when a stretch cannot be told.
- `certify`: `out_crossings` may be NULL; `next` may be NULL.
  `CERTIFICATION_FAILED` when a pair cannot be told apart, a declared corner
  is not met, or the float images disagree.
- `polygon_area`: `CERTIFICATION_FAILED` when a winding number cannot be
  proven; `UNSUPPORTED_OPERATION` when the chain does not close on a closed
  surface or spans a period.
- On `CANCELLED` nothing is created and the outputs are untouched.

### Regions

```c
qaws_status qaws_surface_clip(qaws_surface_region** out_region, qaws_surface const* surface, qaws_surface_path const* subjects,
	qaws_surface_path const* clips, unsigned int subject_count,
	unsigned int clip_count, qaws_clip_type clip_type,
	qaws_fill_rule fill_rule);
qaws_status qaws_surface_clip_exact(qaws_surface_region** out_region, qaws_surface const* surface, qaws_surface_path const* subjects,
	qaws_surface_path const* clips, unsigned int subject_count,
	unsigned int clip_count, struct qaws_exact_desc const* exact,
	qaws_clip_type clip_type, qaws_fill_rule fill_rule, qaws_region_boolean_fn boolean, void* boolean_user);
void qaws_surface_region_destroy(qaws_surface_region* region);
unsigned int qaws_surface_region_get_path_count(qaws_surface_region const* region);
qaws_status qaws_surface_region_get_path(qaws_path_2d* out_uv_path, qaws_surface_region const* region, unsigned int index);
int qaws_surface_region_is_hole(qaws_surface_region const* region, unsigned int index);
qaws_status qaws_surface_offset(qaws_surface_region** out_region, qaws_surface const* surface,
	qaws_surface_path const* paths, unsigned int path_count, qaws_fill_rule fill_rule, qaws_scalar distance,
	qaws_scalar tolerance,
	qaws_progress const* progress);
qaws_status qaws_surface_region_get_area(qaws_scalar* out_area, qaws_surface_region const* region);
qaws_status qaws_surface_region_get_perimeter(qaws_scalar* out_length, qaws_surface_region const* region);
qaws_status qaws_surface_region_integrate(qaws_scalar* out_values, qaws_surface_region const* region, unsigned int dim,
	qaws_surface_region_fn fn, void* user);
qaws_status qaws_surface_region_contains(int* out_inside, qaws_surface_region const* region, qaws_vec2 uv);
qaws_surface const* qaws_surface_region_get_surface(qaws_surface_region const* region);
qaws_status qaws_surface_region_create_trimmed(qaws_surface** out_surface, qaws_surface_region const* region);
```

- `clip`: `QAWS_CLIP_NONE` or no clips gives the subjects' union under the
  rule. Every curve must lie on `surface`.
- `clip_exact`: `exact` NULL gives the lattice 2^-32 of the domain's extent
  with a period either side (2^-26 in float builds). `boolean` NULL:
  `INVALID_ARGUMENT`; `CERTIFICATION_FAILED` when a decision cannot be
  proven.
- `get_path`: outside loops counter-clockwise, holes clockwise; the view is
  valid while the region lives. `is_hole` returns 1 for a hole.
- `offset`: each boundary curve smooth (corners between curves); open paths
  give tubes with round ends; `CANCELLED` gives no region.
- `integrate`: `dim` values of `fn` against the area element.
- `contains`: 1 inside, 0 outside, -1 on the boundary within the tolerance.
- `create_trimmed`: the region's loops are borrowed; the region must
  outlive the trimmed surface (freed by its qaws destroy function).

### Geodesic queries

```c
qaws_status qaws_surface_distance(qaws_scalar* out_distance, qaws_surface const* surface, qaws_vec2 a, qaws_vec2 b,
	qaws_scalar tolerance);
qaws_status qaws_surface_log(qaws_vec2* out_coordinates, qaws_surface const* surface, qaws_vec2 p, qaws_vec2 const* points,
	unsigned int count, qaws_scalar tolerance);
qaws_status qaws_tangent_map_create(qaws_tangent_map** out_map, qaws_surface const* surface, qaws_vec2 p, qaws_scalar distance,
	qaws_scalar tolerance);
void qaws_tangent_map_destroy(qaws_tangent_map* map);
qaws_status qaws_tangent_map_log(qaws_vec2* out_coordinates, qaws_tangent_map const* map, qaws_vec2 const* points, unsigned int count,
	qaws_batch_executor const* executor);
qaws_status qaws_tangent_map_exp(qaws_vec2* out_points, qaws_tangent_map const* map, qaws_vec2 const* coordinates, unsigned int count,
	qaws_batch_executor const* executor);
qaws_status qaws_surface_find_center(qaws_vec2* out_center, qaws_scalar* out_sum, qaws_surface const* surface, qaws_vec2 const* points,
	qaws_scalar const* weights, unsigned int count, unsigned int power, qaws_scalar tolerance);
qaws_status qaws_surface_curve_closest_point(qaws_scalar* out_parameter, qaws_vec2* out_point, qaws_scalar* out_distance,
	qaws_surface_curve const* curve, qaws_vec2 p, qaws_scalar tolerance);
qaws_status qaws_surface_curve_intersect(qaws_surface_crossing* out_crossings, unsigned int* out_count, qaws_surface_curve const* a,
	qaws_surface_curve const* b, unsigned int capacity);
qaws_status qaws_surface_curve_closest_points(qaws_scalar* out_parameter_a, qaws_scalar* out_parameter_b, qaws_vec2* out_point_a,
	qaws_vec2* out_point_b, qaws_scalar* out_distance, qaws_surface_curve const* a, qaws_surface_curve const* b,
	qaws_scalar tolerance);
qaws_status qaws_surface_region_distance(qaws_scalar* out_distance, qaws_vec2* out_nearest, qaws_surface_region const* region,
	qaws_vec2 p, qaws_scalar tolerance);
qaws_status qaws_surface_curve_create_shortest_path(qaws_surface_curve** out_curve, qaws_surface const* surface, qaws_surface_region const* obstacles,
	qaws_vec2 p0, qaws_vec2 p1, qaws_scalar tolerance, qaws_progress const* progress);
```

- `log` within a few hundredths of a pole aims from the end farther from it, along the way by the pole. In floats, between
  points close to opposite ends of the surface, the way round the other side can come out instead.
- `find_center`: `weights` NULL is 1 each, `power` 2 the mean, 1 the median; `out_sum` may be NULL.
  `INVALID_ARGUMENT` for no point, a weight negative or not finite, none above 0, another power;
  `NUMERICAL_FAILURE` when from none of the points all the others are reached.
- `closest_point`, `closest_points`: any output may be NULL.
  `region_distance`: `out_nearest` may be NULL.
- `intersect` writes up to `capacity` crossings and the count of all.
- `create_shortest_path`: `obstacles` NULL gives the shortest geodesic;
  `UNSUPPORTED_OPERATION` when the region's boundary is cut along a seam;
  `CANCELLED` gives no curve.

### Sampling and meshing

```c
qaws_status qaws_surface_region_sample(qaws_vec2* out_uv, qaws_vec3* out_points,
	qaws_surface_region const* region, unsigned int count, qaws_surface_sample_desc const* desc);
struct qaws_mesh_2d;
qaws_status qaws_surface_region_triangulate(struct qaws_mesh_2d** out_mesh, qaws_surface_region const* region,
	qaws_surface_mesh_desc const* desc);
```

- `sample`: `out_uv` and `out_points` may be NULL; `desc` NULL is random,
  seed 0.
- `triangulate`: a (u, v) mesh (see [triangulate.md](triangulate.md)); its
  vertices on the surface by `qaws_surface_evaluate`.

### Medial axis and mitered skeleton

```c
qaws_status qaws_surface_region_medial_axis(qaws_surface_medial_axis** out_axis, qaws_surface_region const* region,
	qaws_surface_medial_desc const* desc);
qaws_status qaws_surface_region_mitered_skeleton(qaws_surface_medial_axis** out_axis, qaws_surface_region const* region,
	qaws_surface_medial_desc const* desc);
void qaws_surface_medial_axis_destroy(qaws_surface_medial_axis* axis);
unsigned int qaws_surface_medial_axis_get_segment_count(qaws_surface_medial_axis const* axis);
qaws_status qaws_surface_medial_axis_get_segment(qaws_vec2 out_uv[2], qaws_scalar out_radius[2],
	qaws_surface_medial_axis const* axis, unsigned int index);
unsigned int qaws_surface_medial_axis_get_junction_count(qaws_surface_medial_axis const* axis);
qaws_status qaws_surface_medial_axis_get_junction(qaws_vec2* out_uv, qaws_scalar* out_radius,
	qaws_surface_medial_axis const* axis, unsigned int index);
qaws_status qaws_surface_medial_axis_get_max_inscribed(qaws_vec2* out_centre, qaws_scalar* out_radius,
	qaws_surface_medial_axis const* axis);
```

Segments are in (u, v) with the radii (distances, or weighted times) at
their ends; junctions are points equally far from three boundary features.
`mitered_skeleton` returns `UNSUPPORTED_OPERATION` for a loop without a
corner or one cut along a seam or a pole; both return `CANCELLED` (no axis)
when cancelled.
