#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SHELL_REGION_H_F32
#define QAWS_SHELL_REGION_H_F32
#define QAWS_SHELL_REGION_H_BODY
#endif
#else
#ifndef QAWS_SHELL_REGION_H_F64
#define QAWS_SHELL_REGION_H_F64
#define QAWS_SHELL_REGION_H_BODY
#endif
#endif
#ifdef QAWS_SHELL_REGION_H_BODY
#undef QAWS_SHELL_REGION_H_BODY
#define QAWS_SHELL_REGION_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_surface_types.h"
#include "qaws_clip.h"
#include "qaws_clip_engine.h"
#include "qaws_surface_region.h"
#include "qaws_brep.h"
#include "qaws_progress.h"

/*
 * Curves and regions across the faces of a shell (qaws_surface_region.h
 * carried over shared edges).
 *
 * The atlas is the faces whose parameter domains meet along their sides: a
 * side of one face whose image coincides in space with a side of another
 * (in either direction) is a shared edge. A point crossing it moves to the
 * other face's side point at the same place (by inversion along that side).
 * The faces must be oriented alike (S_u x S_v all outward, or all inward):
 * a shared edge runs opposite ways in the two faces' counter-clockwise
 * boundaries. Sides along a face's closed direction are its seam, and a
 * side that is one point is a pole; neither is an edge.
 *
 * Faces may be trimmed (qaws_shell_atlas_create_trimmed): bounded by loops
 * of (u, v) curves, each curve a side, meeting other faces' sides along
 * those curves.
 *
 * Geodesics are continued over edges as the straightest curves: the
 * direction keeps its components along the edge and across it (the
 * across part turned into the next face's tangent plane). Across a smooth
 * join this is the geodesic itself; across a crease it unfolds the two
 * faces about the edge. A geodesic reaching a face's corner (a shell
 * vertex) is not continued.
 *
 * A region on the shell is its part on every face, each a qaws_surface_region
 * of that face: the boundary's pieces on the face closed along the face's
 * sides (counter-clockwise, from where a piece leaves to where the next
 * comes in), faces without pieces inside or outside as their neighbours
 * say. Areas, perimeters and Booleans go face by face.
 */

typedef struct qaws_shell_atlas qaws_shell_atlas;
typedef struct qaws_shell_curve qaws_shell_curve;
typedef struct qaws_shell_region qaws_shell_region;

/* a point of the shell: a face and its (u, v) */
typedef struct qaws_shell_point
{
	unsigned int face;
	qaws_vec2 uv;
} qaws_shell_point;

/* The atlas of the surfaces (borrowed: they must outlive it). tolerance:
   the distance in space at which sides coincide; 0 = 1e-7 of the shell's
   size (1e-4 in float). INVALID_ARGUMENT when faces meet oriented
   oppositely. */
qaws_status qaws_shell_atlas_create(qaws_shell_atlas** out_atlas, qaws_surface const* const* surfaces, unsigned int surface_count,
	qaws_scalar tolerance);
/* A face of a trimmed shell: its surface and the loops in its (u, v)
   bounding it, each closed and each of its curves one side of the face
   (an edge is a side shared whole with another face's side). Loops are
   turned to keep the face on their left (a loop inside an even number of
   others counter-clockwise, its holes clockwise; on a surface closed in u
   or v, a loop may cross the seam or wrap round once; on a surface closed
   both ways, loops are taken as given, the face on their left); with no
   loops the face is its whole domain. Surfaces and curves are borrowed. */
typedef struct qaws_shell_face_desc
{
	qaws_surface const* surface;
	qaws_path_2d const* trims;
	unsigned int trim_count;
} qaws_shell_face_desc;

/* The atlas of faces some of which are trimmed: their sides meet any
   other face's sides (trim curves or sides of domains) where they coincide
   in space, whatever their parametrisations; a side running through another
   side's end is split there (T-junctions). Rays, circles and disks from a
   point off its trimmed face: INVALID_ARGUMENT. */
qaws_status qaws_shell_atlas_create_trimmed(qaws_shell_atlas** out_atlas, qaws_shell_face_desc const* faces, unsigned int face_count,
	qaws_scalar tolerance);
/* The atlas of a B-rep shell's faces, trimmed ones by their loops. Surfaces
   whose own normals disagree across an edge (a shell with some faces
   reversed) are INVALID_ARGUMENT, as above; UNSUPPORTED_OPERATION for a face
   trimmed by holes only, without an outer loop. */
qaws_status qaws_shell_atlas_create_from_brep(qaws_shell_atlas** out_atlas, qaws_brep_shell const* shell, qaws_scalar tolerance);
void qaws_shell_atlas_destroy(qaws_shell_atlas* atlas);
/* An exact 2D Boolean for the atlas's region Booleans (qaws_surface_region.h):
   a face whose float Boolean fails its area bounds is redone with exact
   topology through it. NULL (the default): the float result is kept. */
qaws_status qaws_shell_atlas_set_exact_boolean(qaws_shell_atlas* atlas, qaws_region_boolean_fn boolean, void* boolean_user);

unsigned int qaws_shell_atlas_get_face_count(qaws_shell_atlas const* atlas);
qaws_surface const* qaws_shell_atlas_get_face(qaws_shell_atlas const* atlas, unsigned int face);
/* The shared edges found (each once). */
unsigned int qaws_shell_atlas_get_edge_count(qaws_shell_atlas const* atlas);

/* The point and velocity reached from p along the straightest geodesic
   leaving it in the (u, v) direction of its face, for the surface length
   `length`, across edges; the faces crossed. OUT_OF_RANGE where it leaves
   the shell (a free side) or reaches a vertex. */
qaws_status qaws_shell_exp(qaws_shell_point* out_point, qaws_vec3* out_velocity, unsigned int* out_crossings, qaws_shell_atlas const* atlas,
	qaws_shell_point p, qaws_vec2 direction, qaws_scalar length);

/* That geodesic as a shell curve: one surface curve per face run. */
qaws_status qaws_shell_curve_create_geodesic_ray(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point p,
	qaws_vec2 direction, qaws_scalar length, qaws_scalar tolerance);

/* The geodesic circle of radius r about the centre across faces, counter-
   clockwise: its runs on each face fitted as (u, v) Hermite curves through
   points of the exponential map, the edge crossings found by bisection on
   the angle. */
qaws_status qaws_shell_curve_create_geodesic_circle(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance);

/* The shortest path from p0 to p1 across faces: the geodesic between them
   (aimed by Gauss-Newton on its angle and length); where a hole (a free
   trim loop) is in the way, the taut path round the holes: with both ends
   on the holes' face, the shortest over the graph of the geodesics touching
   the holes (from the ends and between holes) and the rims' stretches, the
   holes those a candidate runs into (up to 6); with an end on another face,
   the rays grazing the one hole, joined along its rim. A geodesic aimed from
   a fan of first angles, clear of the holes and shorter, wins (over a
   torus's tube, past its hole). To a pole (a closed u's side that is one
   point): from it, run backwards (a shot leaves a pole along a meridian).
   NUMERICAL_FAILURE when no path is found. */
/* progress (qaws_progress.h; NULL: none): the stages "aim", "seed" and
   "path", cancel polled at each: QAWS_STATUS_CANCELLED, no curve */
qaws_status qaws_shell_curve_create_shortest_path(qaws_shell_curve** out_curve, qaws_shell_atlas const* atlas, qaws_shell_point p0,
	qaws_shell_point p1, qaws_scalar tolerance, qaws_progress const* progress);

void qaws_shell_curve_destroy(qaws_shell_curve* curve);

/* The runs, in order along the curve: the face and its surface curve
   (owned by the shell curve). */
unsigned int qaws_shell_curve_get_run_count(qaws_shell_curve const* curve);
qaws_status qaws_shell_curve_get_run(unsigned int* out_face, qaws_surface_curve const** out_curve, qaws_shell_curve const* curve,
	unsigned int index);
int qaws_shell_curve_is_closed(qaws_shell_curve const* curve);
qaws_status qaws_shell_curve_get_length(qaws_scalar* out_length, qaws_shell_curve const* curve);

/* The region bounded by closed shell curves (each counter-clockwise round
   what it encloses). */
qaws_status qaws_shell_region_create(qaws_shell_region** out_region, qaws_shell_atlas const* atlas, qaws_shell_curve const* const* loops,
	unsigned int loop_count);
/* The whole shell: every face whole (its trimmed domain). */
qaws_status qaws_shell_region_create_whole(qaws_shell_region** out_region, qaws_shell_atlas const* atlas);

/* The geodesic disk of radius r about the centre: the points within r
   along the shell. With no shell vertex inside, the region of
   qaws_shell_curve_create_geodesic_circle. With vertices inside, the rays
   either side of a vertex part (the circle jumps there): the vertices'
   directions are found as those jumps (bisection on the angle), and the
   disk is the union of sectors between them (a hair either side), each a
   ray out, the circle's arc and a ray back. Behind a convex vertex (a cube's
   corner) the sectors overlap where the disk is reached both ways round,
   and the union is the disk. */
/* progress (qaws_progress.h; NULL: none): one stage "pieces" (done of the
   sectors and vertex disks united), cancel polled at each piece:
   QAWS_STATUS_CANCELLED, no region */
qaws_status qaws_shell_region_create_geodesic_disk(qaws_shell_region** out_region, qaws_shell_atlas const* atlas, qaws_shell_point centre,
	qaws_scalar radius, qaws_scalar tolerance, qaws_progress const* progress);

/* The Boolean of two regions of one atlas, face by face. progress
   (qaws_progress.h, NULL: none): one stage "faces" (done of the faces),
   cancel polled at each: QAWS_STATUS_CANCELLED, no region. */
qaws_status qaws_shell_region_clip(qaws_shell_region** out_region, qaws_shell_region const* a, qaws_shell_region const* b,
	qaws_clip_type clip_type, qaws_progress const* progress);

void qaws_shell_region_destroy(qaws_shell_region* region);

/* The region's part on a face: NULL when it has none. */
qaws_surface_region const* qaws_shell_region_get_face(qaws_shell_region const* region, unsigned int face);
qaws_status qaws_shell_region_get_area(qaws_scalar* out_area, qaws_shell_region const* region);
qaws_status qaws_shell_region_get_perimeter(qaws_scalar* out_length, qaws_shell_region const* region);
/* 1 inside, 0 outside, -1 on the boundary. */
qaws_status qaws_shell_region_contains(int* out_inside, qaws_shell_region const* region, qaws_shell_point p);

/* The region grown by distance (> 0: the points within it of the region)
   or shrunk (< 0: the region's points farther than |distance| from its
   boundary), along the shell: each boundary piece's strip to its front
   (the piece's points carried along its conormal across edges, fitted per
   face as circles are), closed by the conormal rays at its ends, and
   geodesic disks at the pieces' starts for round joins; united with the
   region, or taken from it. Each boundary piece must curve less than
   1/|distance| towards the front (no cusps). */
/* progress (qaws_progress.h; NULL: none): the stages "pieces" (done of
   the boundary pieces, each one's join disk polled too) and "result" (the
   Booleans, polled at their start): QAWS_STATUS_CANCELLED, no region */
qaws_status qaws_shell_region_offset(qaws_shell_region** out_region, qaws_shell_region const* region, qaws_scalar distance,
	qaws_scalar tolerance, qaws_progress const* progress);

/* count points spread over the region: shared out between the faces by
   their parts' areas (largest remainders), each face's part sampled as
   qaws_surface_region_sample (desc's seed moved on per face; desc NULL:
   random, seed 0). out_points and out_xyz may be NULL. */
qaws_status qaws_shell_region_sample(qaws_shell_point* out_points, qaws_vec3* out_xyz, qaws_shell_region const* region,
	unsigned int count, qaws_surface_sample_desc const* desc);

/* One triangle mesh of the region across the faces, conformal where they
   meet: each face's part meshed as qaws_surface_region_triangulate with one
   edge length for all (desc's, else 1/30 of the square root of the
   region's area), vertices meeting in space welded, and each face's
   boundary edges split at the other faces' boundary vertices on them (no
   T-junctions along shared edges). Triangles counter-clockwise about the
   faces' S_u x S_v. */
typedef struct qaws_shell_mesh qaws_shell_mesh;

qaws_status qaws_shell_region_triangulate(qaws_shell_mesh** out_mesh, qaws_shell_region const* region, qaws_surface_mesh_desc const* desc);
void qaws_shell_mesh_destroy(qaws_shell_mesh* mesh);
unsigned int qaws_shell_mesh_get_vertex_count(qaws_shell_mesh const* mesh);
/* a vertex: its point on (one of) its faces and in space */
qaws_status qaws_shell_mesh_get_vertex(qaws_shell_point* out_point, qaws_vec3* out_xyz, qaws_shell_mesh const* mesh, unsigned int index);
unsigned int qaws_shell_mesh_get_triangle_count(qaws_shell_mesh const* mesh);
qaws_status qaws_shell_mesh_get_triangle(unsigned int out_vertices[3], qaws_shell_mesh const* mesh, unsigned int index);
/* the face a triangle lies on */
unsigned int qaws_shell_mesh_get_triangle_face(qaws_shell_mesh const* mesh, unsigned int index);

#endif /* QAWS_SHELL_REGION_H */
