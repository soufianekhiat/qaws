#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_BREP_H_F32
#define QAWS_BREP_H_F32
#define QAWS_BREP_H_BODY
#endif
#else
#ifndef QAWS_BREP_H_F64
#define QAWS_BREP_H_F64
#define QAWS_BREP_H_BODY
#endif
#endif
#ifdef QAWS_BREP_H_BODY
#undef QAWS_BREP_H_BODY
#define QAWS_BREP_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_surface_types.h"
#include "qaws_curve.h"
#include <stdint.h>

/* B-rep (Boundary Representation) shell: topological structure
   representing a solid or sheet body as a collection of faces.

   Each face is a (possibly trimmed) surface with oriented boundary edges.
   Edges are shared between exactly two faces (manifold) or are boundary edges.
   Vertices are shared between edges.

   The topology uses a half-edge data structure:
   - Each edge e has two half-edges: 2e, its use on its left face (the face
     that lists it with orientation +1, from v_start to v_end), and 2e + 1,
     its use on its right face (orientation -1, from v_end to v_start).
   - Each half-edge knows its face, next/prev half-edges in the face loop,
     and its twin half-edge on the adjacent face (qaws_brep_get_halfedge).

   A face's edges are listed loop by loop, the outer one first
   (qaws_brep_add_face_loops, qaws_brep_get_face_loop).

   Walls: a shell may also stand for several solids side by side. Once
   qaws_brep_allow_walls is called an edge may have any number of faces, a
   wall between two solids is one face, and every face has a region on
   either side: solid, empty, or the outside. The left and right face, and
   the half-edges, are then those of the first face on each side;
   qaws_brep_get_edge_uses lists all.

   Surfaces and curves are borrowed (not owned by the shell). */

typedef struct qaws_brep_shell qaws_brep_shell;

/* Opaque handles for topological entities */
typedef unsigned int qaws_brep_face_id;
typedef unsigned int qaws_brep_edge_id;
typedef unsigned int qaws_brep_vertex_id;
typedef unsigned int qaws_brep_halfedge_id;
typedef unsigned int qaws_brep_region_id;

#define QAWS_BREP_INVALID_ID ((unsigned int)0xFFFFFFFF)

/* Face information */
typedef struct qaws_brep_face_desc
{
	qaws_surface const* surface;    /* the face geometry (borrowed) */
	int is_reversed;                /* 1 = normal points inward */
} qaws_brep_face_desc;

/* Edge information */
typedef struct qaws_brep_edge_desc
{
	qaws_brep_vertex_id v_start;
	qaws_brep_vertex_id v_end;
	qaws_curve const* curve_3d;     /* 3D edge curve (borrowed, may be NULL) */
} qaws_brep_edge_desc;

/* Shell creation */
qaws_status qaws_brep_create(qaws_brep_shell** out_shell);
void qaws_brep_destroy(qaws_brep_shell* shell);

/* The same shell again: its own lists, the surfaces and curves shared (those lent to the first are lent to it too) */
qaws_status qaws_brep_copy(qaws_brep_shell** out_shell, qaws_brep_shell const* shell);

/* From now on an edge of the shell may have any number of faces; a shell refuses a third one otherwise */
qaws_status qaws_brep_allow_walls(qaws_brep_shell* shell);
int qaws_brep_has_walls(qaws_brep_shell const* shell);

/* Add topological entities */
qaws_status qaws_brep_add_vertex(
	qaws_brep_vertex_id* out_id,
	qaws_brep_shell* shell,
	qaws_vec3 position);

qaws_status qaws_brep_add_edge(
	qaws_brep_edge_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_desc const* desc);

qaws_status qaws_brep_add_face(
	qaws_brep_face_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_id const* edge_ids,
	int const* edge_orientations,   /* +1 or -1 per edge */
	unsigned int edge_count,
	qaws_brep_face_desc const* desc);

/* The same with the edges in loops, loop_sizes[i] edges in loop i, the outer one first: each edge starts where the one
   before it ends (qaws_brep_validate says so when not). A loop without edges is INVALID_ARGUMENT. */
qaws_status qaws_brep_add_face_loops(
	qaws_brep_face_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_id const* edge_ids,
	int const* edge_orientations,
	unsigned int const* loop_sizes,
	unsigned int loop_count,
	qaws_brep_face_desc const* desc);

/* Query topology */
unsigned int qaws_brep_get_vertex_count(qaws_brep_shell const* shell);
unsigned int qaws_brep_get_edge_count(qaws_brep_shell const* shell);
unsigned int qaws_brep_get_face_count(qaws_brep_shell const* shell);

qaws_status qaws_brep_get_vertex_position(
	qaws_vec3* out_position,
	qaws_brep_shell const* shell,
	qaws_brep_vertex_id id);

qaws_status qaws_brep_get_face_surface(
	qaws_surface const** out_surface,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id);

qaws_status qaws_brep_get_edge_vertices(
	qaws_brep_vertex_id* out_v_start,
	qaws_brep_vertex_id* out_v_end,
	qaws_brep_shell const* shell,
	qaws_brep_edge_id id);

qaws_status qaws_brep_get_edge_faces(
	qaws_brep_face_id* out_face_left,
	qaws_brep_face_id* out_face_right,
	qaws_brep_shell const* shell,
	qaws_brep_edge_id id);

qaws_status qaws_brep_get_face_edges(
	qaws_brep_edge_id* out_edges,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_face_id id);

/* A face's loops: as given to qaws_brep_add_face_loops, else one of all its edges. 0 for a face past the count. */
unsigned int qaws_brep_get_face_loop_count(qaws_brep_shell const* shell, qaws_brep_face_id id);
/* out_edges and out_orientations may be NULL; OUT_OF_RANGE for a face or loop past the count */
qaws_status qaws_brep_get_face_loop(
	qaws_brep_edge_id* out_edges,
	int* out_orientations,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_face_id id,
	unsigned int loop);

/* Every use of an edge by a face, in the order the faces were added or the one qaws_brep_order_edge_uses set. A face may use
   an edge twice, once each way: where its surface closes on itself. */
typedef struct qaws_brep_edge_use
{
	qaws_brep_face_id face;
	unsigned int loop;              /* of the face */
	unsigned int index;             /* in the loop */
	int orientation;                /* +1: the face runs it from v_start to v_end */
} qaws_brep_edge_use;

qaws_status qaws_brep_get_edge_uses(
	qaws_brep_edge_use* out_uses,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_edge_id id);

/* Puts an edge's uses in another order: use order[i] as listed now comes i-th. Meant for the order of the faces round the edge,
   by the right hand from v_start to v_end. INVALID_ARGUMENT unless every use is there once. */
qaws_status qaws_brep_order_edge_uses(
	qaws_brep_shell* shell,
	qaws_brep_edge_id id,
	unsigned int const* order,
	unsigned int count);

/* Regions: the parts of space the faces cut it into. A face's front is the side its normal points to, turned over when
   is_reversed: outward for a solid's face. */
#ifndef QAWS_ENUM_QAWS_BREP_REGION_KIND
#define QAWS_ENUM_QAWS_BREP_REGION_KIND
typedef enum qaws_brep_region_kind
{
	QAWS_BREP_REGION_OUTSIDE = 0,   /* the one without end */
	QAWS_BREP_REGION_EMPTY,         /* a void inside */
	QAWS_BREP_REGION_SOLID
} qaws_brep_region_kind;
#endif

qaws_status qaws_brep_add_region(
	qaws_brep_region_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_region_kind kind);

/* none left, every face's unknown again */
qaws_status qaws_brep_clear_regions(qaws_brep_shell* shell);

unsigned int qaws_brep_get_region_count(qaws_brep_shell const* shell);

qaws_status qaws_brep_get_region_kind(
	qaws_brep_region_kind* out_kind,
	qaws_brep_shell const* shell,
	qaws_brep_region_id id);

/* QAWS_BREP_INVALID_ID: not known, as for a face just added */
qaws_status qaws_brep_set_face_regions(
	qaws_brep_shell* shell,
	qaws_brep_face_id id,
	qaws_brep_region_id front,
	qaws_brep_region_id back);

qaws_status qaws_brep_get_face_regions(
	qaws_brep_region_id* out_front,
	qaws_brep_region_id* out_back,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id);

/* A half-edge's neighbours. face, next and prev are QAWS_BREP_INVALID_ID
   when no face uses the half-edge; twin is h ^ 1 when a face uses it, else
   QAWS_BREP_INVALID_ID. */
typedef struct qaws_brep_halfedge_info
{
	qaws_brep_edge_id edge;         /* h / 2 */
	qaws_brep_face_id face;
	qaws_brep_halfedge_id next;     /* the next in the face's edge list (its loop when the edges were given in order) */
	qaws_brep_halfedge_id prev;
	qaws_brep_halfedge_id twin;
	qaws_brep_vertex_id origin;     /* where it starts (v_start for 2e, v_end for 2e + 1) */
	qaws_brep_vertex_id target;
} qaws_brep_halfedge_info;

/* the first half-edge of a face's loop (QAWS_BREP_INVALID_ID for a face
   without edges); OUT_OF_RANGE for a face past the count */
qaws_status qaws_brep_get_face_halfedge(
	qaws_brep_halfedge_id* out_halfedge,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id);

/* OUT_OF_RANGE for h >= 2 * the edge count */
qaws_status qaws_brep_get_halfedge(
	qaws_brep_halfedge_info* out_info,
	qaws_brep_shell const* shell,
	qaws_brep_halfedge_id h);

/* Adjacency queries */
qaws_status qaws_brep_get_vertex_edges(
	qaws_brep_edge_id* out_edges,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_vertex_id id);

qaws_status qaws_brep_get_vertex_faces(
	qaws_brep_face_id* out_faces,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_vertex_id id);

/* Validation */
#ifndef QAWS_ENUM_QAWS_BREP_VALIDATION_FLAGS
#define QAWS_ENUM_QAWS_BREP_VALIDATION_FLAGS
typedef enum qaws_brep_validation_flags
{
	QAWS_BREP_VALID            = 0,
	QAWS_BREP_NOT_MANIFOLD     = 1 << 0,  /* edge shared by more than 2 faces */
	QAWS_BREP_NOT_CLOSED       = 1 << 1,  /* boundary edges exist */
	QAWS_BREP_NOT_ORIENTABLE   = 1 << 2,  /* inconsistent face orientations */
	QAWS_BREP_HAS_DEGENERATE   = 1 << 3,  /* zero-area face or zero-length edge */
	QAWS_BREP_HAS_OPEN_LOOP    = 1 << 4   /* a loop given as one does not run from edge to edge */
} qaws_brep_validation_flags;
#endif

qaws_status qaws_brep_validate(
	unsigned int* out_flags,
	qaws_brep_shell const* shell);

/* Euler characteristic: V - E + F = 2 for closed genus-0 shell */
qaws_status qaws_brep_euler_characteristic(
	int* out_chi,
	qaws_brep_shell const* shell);

/* Names and where things came from. Every vertex, edge and face has a tag, a number the caller's to set, 0 until then, and an
   origin: what the operation that made the shell made it from, written by it. Neither is read by anything here; a copy has both. */
#ifndef QAWS_ENUM_QAWS_BREP_ENTITY
#define QAWS_ENUM_QAWS_BREP_ENTITY
typedef enum qaws_brep_entity
{
	QAWS_BREP_VERTEX = 0,
	QAWS_BREP_EDGE,
	QAWS_BREP_FACE
} qaws_brep_entity;
#endif

/* An entity of a shell an operation was given, or what the operation made for it (the round of an edge, say) */
typedef struct qaws_brep_source
{
	unsigned int shell;             /* which of them, in the order they were given */
	qaws_brep_entity kind;
	unsigned int id;
	int made;                       /* 1: not itself but what was made for it */
} qaws_brep_source;

/* count 0: not known. 1: from of[0]: that itself or a part of it, or made for it; an edge or a vertex from a face lies on a side
   of it. 2: where of[0] and of[1] meet (two of them, where there are more). */
typedef struct qaws_brep_origin
{
	unsigned int count;
	qaws_brep_source of[2];
} qaws_brep_origin;

/* OUT_OF_RANGE for an id past the kind's count, INVALID_ARGUMENT for no such kind or an origin of more than 2 */
qaws_status qaws_brep_set_tag(qaws_brep_shell* shell, qaws_brep_entity kind, unsigned int id, uint64_t tag);
qaws_status qaws_brep_get_tag(uint64_t* out_tag, qaws_brep_shell const* shell, qaws_brep_entity kind, unsigned int id);
qaws_status qaws_brep_set_origin(qaws_brep_shell* shell, qaws_brep_entity kind, unsigned int id, qaws_brep_origin const* origin);
qaws_status qaws_brep_get_origin(qaws_brep_origin* out_origin, qaws_brep_shell const* shell, qaws_brep_entity kind, unsigned int id);

/* Compute shell volume (only valid for closed shells), by the divergence theorem over the faces: what they are the boundary
   of, or where they have regions that of the solid ones, walls between two of them not counted. */
qaws_status qaws_brep_compute_volume(
	qaws_scalar* out_volume,
	qaws_brep_shell const* shell);

/* The volume of one region (INFINITY for the outside), by the faces that have it on one side */
qaws_status qaws_brep_compute_region_volume(
	qaws_scalar* out_volume,
	qaws_brep_shell const* shell,
	qaws_brep_region_id id);

/* A volume, its middle, and its second moments about that: the sums over it of xx, yy, zz, xy, yz, zx, x from the middle */
typedef struct qaws_brep_moments
{
	qaws_scalar volume;
	qaws_vec3 centroid;
	qaws_scalar second[6];
} qaws_brep_moments;

/* Of one region (OUT_OF_RANGE for the outside), or QAWS_BREP_INVALID_ID: all that is solid. DEGENERATE_CURVE: no volume */
qaws_status qaws_brep_compute_moments(
	qaws_brep_moments* out_moments,
	qaws_brep_shell const* shell,
	qaws_brep_region_id id);

/* Compute total surface area (sum of all face areas, a wall's once). */
qaws_status qaws_brep_compute_surface_area(
	qaws_scalar* out_area,
	qaws_brep_shell const* shell);

#endif /* QAWS_BREP_H */
