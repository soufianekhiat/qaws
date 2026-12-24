#include "qaws_brep.h"
#include "internal/qaws_internal_brep.h"
#include "internal/qaws_internal_memory.h"
#include "internal/qaws_internal_surface.h"
#include "internal/qaws_internal_types.h"
#include "qaws_eval.h"
#include "qaws_curve.h"
#include "qaws_surface.h"
#include "qaws_inspect.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "qaws_platform.h"

/* ===================================================================
 * Internal data structures
 * =================================================================== */

#define BREP_INITIAL_CAPACITY 8

typedef struct brep_vertex
{
	qaws_vec3 position;
} brep_vertex;

typedef struct brep_edge
{
	qaws_brep_vertex_id v_start;
	qaws_brep_vertex_id v_end;
	qaws_curve const* curve_3d;
	qaws_brep_face_id face_left;    /* QAWS_BREP_INVALID_ID if boundary */
	qaws_brep_face_id face_right;   /* QAWS_BREP_INVALID_ID if boundary */
} brep_edge;

typedef struct brep_face
{
	qaws_surface const* surface;
	int is_reversed;
	qaws_brep_edge_id* edge_ids;
	int* edge_orientations;
	unsigned int edge_count;
} brep_face;

/* geometry shells own together: freed with the last of them */
typedef struct brep_pool
{
	long volatile holders;
	qaws_surface** surfaces;
	unsigned int surface_count, surface_capacity;
	qaws_curve** curves;
	unsigned int curve_count, curve_capacity;
} brep_pool;

struct qaws_brep_shell
{
	brep_vertex* vertices;
	unsigned int vertex_count;
	unsigned int vertex_capacity;

	brep_edge* edges;
	unsigned int edge_count;
	unsigned int edge_capacity;

	brep_face* faces;
	unsigned int face_count;
	unsigned int face_capacity;

	brep_pool** pools;              /* its own among them */
	unsigned int pool_count;
	unsigned int pool_capacity;
	brep_pool* own;
};

/* ===================================================================
 * Helpers
 * =================================================================== */

static int brep_grow_vertices(qaws_brep_shell* shell)
{
	unsigned int new_cap;
	brep_vertex* new_buf;

	if (shell->vertex_count < shell->vertex_capacity)
		return 1;

	new_cap = shell->vertex_capacity == 0
		? BREP_INITIAL_CAPACITY
		: shell->vertex_capacity * 2;
	new_buf = (brep_vertex*)qaws_internal_realloc(
		shell->vertices, qaws_internal_mul2(new_cap, sizeof(brep_vertex)));
	if (!new_buf)
		return 0;

	shell->vertices = new_buf;
	shell->vertex_capacity = new_cap;
	return 1;
}

static int brep_grow_edges(qaws_brep_shell* shell)
{
	unsigned int new_cap;
	brep_edge* new_buf;

	if (shell->edge_count < shell->edge_capacity)
		return 1;

	new_cap = shell->edge_capacity == 0
		? BREP_INITIAL_CAPACITY
		: shell->edge_capacity * 2;
	new_buf = (brep_edge*)qaws_internal_realloc(
		shell->edges, qaws_internal_mul2(new_cap, sizeof(brep_edge)));
	if (!new_buf)
		return 0;

	shell->edges = new_buf;
	shell->edge_capacity = new_cap;
	return 1;
}

static int brep_grow_faces(qaws_brep_shell* shell)
{
	unsigned int new_cap;
	brep_face* new_buf;

	if (shell->face_count < shell->face_capacity)
		return 1;

	new_cap = shell->face_capacity == 0
		? BREP_INITIAL_CAPACITY
		: shell->face_capacity * 2;
	new_buf = (brep_face*)qaws_internal_realloc(
		shell->faces, qaws_internal_mul2(new_cap, sizeof(brep_face)));
	if (!new_buf)
		return 0;

	shell->faces = new_buf;
	shell->face_capacity = new_cap;
	return 1;
}

/* ===================================================================
 * Creation / destruction
 * =================================================================== */

qaws_status qaws_brep_create(qaws_brep_shell** out_shell)
{
	qaws_brep_shell* shell;

	if (!out_shell)
		return QAWS_STATUS_INVALID_ARGUMENT;

	shell = (qaws_brep_shell*)qaws_internal_zalloc(1, sizeof(qaws_brep_shell));
	if (!shell)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	*out_shell = shell;
	return QAWS_STATUS_OK;
}

#if defined(_MSC_VER)
#include <intrin.h>
#define BREP_ADD(p, d) (_InterlockedExchangeAdd((p), (d)) + (d))
#else
#define BREP_ADD(p, d) __atomic_add_fetch((p), (d), __ATOMIC_ACQ_REL)
#endif

static void brep_pool_release(brep_pool* pool)
{
	unsigned int i;
	if (BREP_ADD(&pool->holders, -1) > 0)
		return;
	/* (the trimmed surfaces before the curves they borrow) */
	for (i = pool->surface_count; i-- > 0;)
		qaws_surface_destroy(pool->surfaces[i]);
	for (i = 0; i < pool->curve_count; i++)
		qaws_curve_destroy(pool->curves[i]);
	qaws_internal_free(pool->surfaces);
	qaws_internal_free(pool->curves);
	qaws_internal_free(pool);
}

void qaws_brep_destroy(qaws_brep_shell* shell)
{
	unsigned int i;

	if (!shell)
		return;

	for (i = 0; i < shell->face_count; i++) {
		qaws_internal_free(shell->faces[i].edge_ids);
		qaws_internal_free(shell->faces[i].edge_orientations);
	}

	for (i = 0; i < shell->pool_count; i++)
		brep_pool_release(shell->pools[i]);

	qaws_internal_free(shell->pools);
	qaws_internal_free(shell->vertices);
	qaws_internal_free(shell->edges);
	qaws_internal_free(shell->faces);
	qaws_internal_free(shell);
}

static int brep_grow(void** list, unsigned int* capacity, unsigned int count, size_t size)
{
	unsigned int cap;
	void* grown;
	if (count < *capacity)
		return 1;
	cap = qaws_internal_grow(*capacity, (size_t)count + 1, BREP_INITIAL_CAPACITY);
	grown = cap ? qaws_internal_realloc(*list, qaws_internal_mul2(cap, size)) : NULL;
	if (!grown)
		return 0;
	*list = grown;
	*capacity = cap;
	return 1;
}

static qaws_status brep_hold(qaws_brep_shell* shell, brep_pool* pool)
{
	unsigned int i;
	for (i = 0; i < shell->pool_count; i++)
		if (shell->pools[i] == pool)
			return QAWS_STATUS_OK;
	if (!brep_grow((void**)&shell->pools, &shell->pool_capacity, shell->pool_count, sizeof *shell->pools))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	BREP_ADD(&pool->holders, 1);
	shell->pools[shell->pool_count++] = pool;
	return QAWS_STATUS_OK;
}

static brep_pool* brep_own_pool(qaws_brep_shell* shell)
{
	if (!shell->own) {
		brep_pool* pool = (brep_pool*)qaws_internal_zalloc(1, sizeof(brep_pool));
		if (!pool)
			return NULL;
		if (brep_hold(shell, pool) != QAWS_STATUS_OK) {
			qaws_internal_free(pool);
			return NULL;
		}
		shell->own = pool;
	}
	return shell->own;
}

qaws_status qaws_internal_brep_own_surface(qaws_brep_shell* shell, qaws_surface* surface)
{
	brep_pool* pool = brep_own_pool(shell);
	if (!pool || !brep_grow((void**)&pool->surfaces, &pool->surface_capacity, pool->surface_count, sizeof *pool->surfaces)) {
		qaws_surface_destroy(surface);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	pool->surfaces[pool->surface_count++] = surface;
	return QAWS_STATUS_OK;
}

qaws_status qaws_internal_brep_own_curve(qaws_brep_shell* shell, qaws_curve* curve)
{
	brep_pool* pool = brep_own_pool(shell);
	if (!pool || !brep_grow((void**)&pool->curves, &pool->curve_capacity, pool->curve_count, sizeof *pool->curves)) {
		qaws_curve_destroy(curve);
		return QAWS_STATUS_ALLOCATION_FAILURE;
	}
	pool->curves[pool->curve_count++] = curve;
	return QAWS_STATUS_OK;
}

qaws_status qaws_internal_brep_share(qaws_brep_shell* shell, qaws_brep_shell const* from)
{
	unsigned int i;
	qaws_status st = QAWS_STATUS_OK;
	for (i = 0; i < from->pool_count && st == QAWS_STATUS_OK; i++)
		st = brep_hold(shell, from->pools[i]);
	return st;
}

qaws_curve const* qaws_internal_brep_edge_curve(qaws_brep_shell const* shell, qaws_brep_edge_id edge)
{
	return shell && edge < shell->edge_count ? shell->edges[edge].curve_3d : NULL;
}

int qaws_internal_brep_face_reversed(qaws_brep_shell const* shell, qaws_brep_face_id face)
{
	return shell->faces[face].is_reversed;
}

/* ===================================================================
 * Add topological entities
 * =================================================================== */

qaws_status qaws_brep_add_vertex(
	qaws_brep_vertex_id* out_id,
	qaws_brep_shell* shell,
	qaws_vec3 position)
{
	brep_vertex* v;

	if (!shell || !out_id)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (!brep_grow_vertices(shell))
		return QAWS_STATUS_ALLOCATION_FAILURE;

	v = &shell->vertices[shell->vertex_count];
	v->position = position;

	*out_id = shell->vertex_count;
	shell->vertex_count++;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_add_edge(
	qaws_brep_edge_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_desc const* desc)
{
	brep_edge* e;

	if (!shell || !desc || !out_id)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (desc->v_start >= shell->vertex_count ||
		desc->v_end >= shell->vertex_count)
		return QAWS_STATUS_INVALID_ARGUMENT;

	if (!brep_grow_edges(shell))
		return QAWS_STATUS_ALLOCATION_FAILURE;

	e = &shell->edges[shell->edge_count];
	e->v_start = desc->v_start;
	e->v_end = desc->v_end;
	e->curve_3d = desc->curve_3d;
	e->face_left = QAWS_BREP_INVALID_ID;
	e->face_right = QAWS_BREP_INVALID_ID;

	*out_id = shell->edge_count;
	shell->edge_count++;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_add_face(
	qaws_brep_face_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_id const* edge_ids,
	int const* edge_orientations,
	unsigned int edge_count,
	qaws_brep_face_desc const* desc)
{
	brep_face* f;
	qaws_brep_face_id face_id;
	unsigned int i;

	if (!shell || !desc || !out_id)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (edge_count > 0 && (!edge_ids || !edge_orientations))
		return QAWS_STATUS_INVALID_ARGUMENT;

	/* Validate edge ids */
	for (i = 0; i < edge_count; i++) {
		if (edge_ids[i] >= shell->edge_count)
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (edge_orientations[i] != 1 && edge_orientations[i] != -1)
			return QAWS_STATUS_INVALID_ARGUMENT;
	}

	/* Check that assigning this face to the edges won't violate manifold */
	face_id = shell->face_count;
	for (i = 0; i < edge_count; i++) {
		brep_edge* e = &shell->edges[edge_ids[i]];
		if (edge_orientations[i] == 1) {
			if (e->face_left != QAWS_BREP_INVALID_ID)
				return QAWS_STATUS_INVALID_ARGUMENT;
		} else {
			if (e->face_right != QAWS_BREP_INVALID_ID)
				return QAWS_STATUS_INVALID_ARGUMENT;
		}
	}

	if (!brep_grow_faces(shell))
		return QAWS_STATUS_ALLOCATION_FAILURE;

	f = &shell->faces[face_id];
	f->surface = desc->surface;
	f->is_reversed = desc->is_reversed;
	f->edge_count = edge_count;
	f->edge_ids = NULL;
	f->edge_orientations = NULL;

	if (edge_count > 0) {
		f->edge_ids = (qaws_brep_edge_id*)qaws_internal_malloc(
			qaws_internal_mul2(edge_count, sizeof(qaws_brep_edge_id)));
		f->edge_orientations = (int*)qaws_internal_malloc(
			qaws_internal_mul2(edge_count, sizeof(int)));
		if (!f->edge_ids || !f->edge_orientations) {
			qaws_internal_free(f->edge_ids);
			qaws_internal_free(f->edge_orientations);
			f->edge_ids = NULL;
			f->edge_orientations = NULL;
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		memcpy(f->edge_ids, edge_ids,
			edge_count * sizeof(qaws_brep_edge_id));
		memcpy(f->edge_orientations, edge_orientations,
			edge_count * sizeof(int));
	}

	/* Update edge face adjacency */
	for (i = 0; i < edge_count; i++) {
		brep_edge* e = &shell->edges[edge_ids[i]];
		if (edge_orientations[i] == 1)
			e->face_left = face_id;
		else
			e->face_right = face_id;
	}

	*out_id = face_id;
	shell->face_count++;
	return QAWS_STATUS_OK;
}

/* ===================================================================
 * Query topology
 * =================================================================== */

unsigned int qaws_brep_get_vertex_count(qaws_brep_shell const* shell)
{
	return shell ? shell->vertex_count : 0;
}

unsigned int qaws_brep_get_edge_count(qaws_brep_shell const* shell)
{
	return shell ? shell->edge_count : 0;
}

unsigned int qaws_brep_get_face_count(qaws_brep_shell const* shell)
{
	return shell ? shell->face_count : 0;
}

qaws_status qaws_brep_get_vertex_position(
	qaws_vec3* out_position,
	qaws_brep_shell const* shell,
	qaws_brep_vertex_id id)
{
	if (!shell || !out_position)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->vertex_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	*out_position = shell->vertices[id].position;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_face_surface(
	qaws_surface const** out_surface,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id)
{
	if (!shell || !out_surface)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	*out_surface = shell->faces[id].surface;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_edge_vertices(
	qaws_brep_vertex_id* out_v_start,
	qaws_brep_vertex_id* out_v_end,
	qaws_brep_shell const* shell,
	qaws_brep_edge_id id)
{
	if (!shell || !out_v_start || !out_v_end)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->edge_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	*out_v_start = shell->edges[id].v_start;
	*out_v_end = shell->edges[id].v_end;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_edge_faces(
	qaws_brep_face_id* out_face_left,
	qaws_brep_face_id* out_face_right,
	qaws_brep_shell const* shell,
	qaws_brep_edge_id id)
{
	if (!shell || !out_face_left || !out_face_right)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->edge_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	*out_face_left = shell->edges[id].face_left;
	*out_face_right = shell->edges[id].face_right;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_face_halfedge(
	qaws_brep_halfedge_id* out_halfedge,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id)
{
	brep_face const* f;
	if (!shell || !out_halfedge)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	f = &shell->faces[id];
	*out_halfedge = f->edge_count ? 2 * f->edge_ids[0] + (f->edge_orientations[0] == -1) : QAWS_BREP_INVALID_ID;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_halfedge(
	qaws_brep_halfedge_info* out_info,
	qaws_brep_shell const* shell,
	qaws_brep_halfedge_id h)
{
	brep_edge const* e;
	qaws_brep_face_id face;
	unsigned int j;
	int ori;
	if (!shell || !out_info)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (h / 2 >= shell->edge_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	e = &shell->edges[h / 2];
	ori = h & 1 ? -1 : 1;
	face = h & 1 ? e->face_right : e->face_left;
	out_info->edge = h / 2;
	out_info->face = face;
	out_info->next = out_info->prev = out_info->twin = QAWS_BREP_INVALID_ID;
	out_info->origin = h & 1 ? e->v_end : e->v_start;
	out_info->target = h & 1 ? e->v_start : e->v_end;
	if (face == QAWS_BREP_INVALID_ID)
		return QAWS_STATUS_OK;
	if ((h & 1 ? e->face_left : e->face_right) != QAWS_BREP_INVALID_ID)
		out_info->twin = h ^ 1u;
	{
		brep_face const* f = &shell->faces[face];
		for (j = 0; j < f->edge_count; j++)
			if (f->edge_ids[j] == h / 2 && f->edge_orientations[j] == ori)
			{
				unsigned int n = j + 1 < f->edge_count ? j + 1 : 0, p = j ? j - 1 : f->edge_count - 1;
				out_info->next = 2 * f->edge_ids[n] + (f->edge_orientations[n] == -1);
				out_info->prev = 2 * f->edge_ids[p] + (f->edge_orientations[p] == -1);
				break;
			}
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_face_edges(
	qaws_brep_edge_id* out_edges,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_face_id id)
{
	brep_face const* f;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	f = &shell->faces[id];
	*out_count = f->edge_count;

	if (out_edges) {
		if (capacity < f->edge_count)
			return QAWS_STATUS_BUFFER_TOO_SMALL;
		memcpy(out_edges, f->edge_ids,
			f->edge_count * sizeof(qaws_brep_edge_id));
	}

	return QAWS_STATUS_OK;
}

/* ===================================================================
 * Adjacency queries
 * =================================================================== */

qaws_status qaws_brep_get_vertex_edges(
	qaws_brep_edge_id* out_edges,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_vertex_id id)
{
	unsigned int i;
	unsigned int count;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->vertex_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	count = 0;
	for (i = 0; i < shell->edge_count; i++) {
		if (shell->edges[i].v_start == id ||
			shell->edges[i].v_end == id) {
			if (out_edges) {
				if (count >= capacity)
					return QAWS_STATUS_BUFFER_TOO_SMALL;
				out_edges[count] = i;
			}
			count++;
		}
	}

	*out_count = count;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_vertex_faces(
	qaws_brep_face_id* out_faces,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_vertex_id id)
{
	unsigned int i;
	unsigned int j;
	unsigned int count;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->vertex_count)
		return QAWS_STATUS_OUT_OF_RANGE;

	count = 0;

	/* Scan edges touching this vertex, collect their faces (deduplicated) */
	for (i = 0; i < shell->edge_count; i++) {
		brep_edge const* e = &shell->edges[i];
		if (e->v_start != id && e->v_end != id)
			continue;

		/* Try to add face_left */
		if (e->face_left != QAWS_BREP_INVALID_ID) {
			int found = 0;
			for (j = 0; j < count; j++) {
				if (out_faces && out_faces[j] == e->face_left) {
					found = 1;
					break;
				}
			}
			if (!found) {
				if (out_faces) {
					if (count >= capacity)
						return QAWS_STATUS_BUFFER_TOO_SMALL;
					out_faces[count] = e->face_left;
				}
				count++;
			}
		}

		/* Try to add face_right */
		if (e->face_right != QAWS_BREP_INVALID_ID) {
			int found = 0;
			for (j = 0; j < count; j++) {
				if (out_faces && out_faces[j] == e->face_right) {
					found = 1;
					break;
				}
			}
			if (!found) {
				if (out_faces) {
					if (count >= capacity)
						return QAWS_STATUS_BUFFER_TOO_SMALL;
					out_faces[count] = e->face_right;
				}
				count++;
			}
		}
	}

	*out_count = count;
	return QAWS_STATUS_OK;
}

/* ===================================================================
 * Validation
 * =================================================================== */

qaws_status qaws_brep_validate(
	unsigned int* out_flags,
	qaws_brep_shell const* shell)
{
	unsigned int flags;
	unsigned int i;

	if (!shell || !out_flags)
		return QAWS_STATUS_INVALID_ARGUMENT;

	flags = QAWS_BREP_VALID;

	for (i = 0; i < shell->edge_count; i++) {
		brep_edge const* e = &shell->edges[i];

		/* Check for boundary edges (not closed) */
		if (e->face_left == QAWS_BREP_INVALID_ID ||
			e->face_right == QAWS_BREP_INVALID_ID) {
			flags |= QAWS_BREP_NOT_CLOSED;
		}

		/* Check non-manifold: both faces same (degenerate adjacency) */
		if (e->face_left != QAWS_BREP_INVALID_ID &&
			e->face_right != QAWS_BREP_INVALID_ID &&
			e->face_left == e->face_right) {
			flags |= QAWS_BREP_NOT_MANIFOLD;
		}

		/* Check degenerate edge: zero length */
		if (e->v_start < shell->vertex_count &&
			e->v_end < shell->vertex_count) {
			qaws_vec3 const* a = &shell->vertices[e->v_start].position;
			qaws_vec3 const* b = &shell->vertices[e->v_end].position;
			qaws_scalar dx = b->x - a->x;
			qaws_scalar dy = b->y - a->y;
			qaws_scalar dz = b->z - a->z;
			qaws_scalar len2 = dx * dx + dy * dy + dz * dz;
			if (len2 < QAWS_EPSILON * QAWS_EPSILON)
				flags |= QAWS_BREP_HAS_DEGENERATE;
		}
	}

	/* Check orientation consistency: for each edge shared by two faces,
	   the two faces should traverse the edge in opposite directions.
	   Since face_left is set when orientation == +1 and face_right when
	   orientation == -1, a properly oriented manifold edge always has
	   one face on each side by construction. We verify that no edge
	   is referenced by the same face on both sides (already checked above),
	   and additionally verify the stored orientations are consistent. */
	for (i = 0; i < shell->edge_count; i++) {
		brep_edge const* e = &shell->edges[i];

		if (e->face_left == QAWS_BREP_INVALID_ID ||
			e->face_right == QAWS_BREP_INVALID_ID)
			continue;
		/* (a face closing on itself takes each side once) */
		if (e->face_left == e->face_right)
			continue;

		/* For a properly oriented shell, the left face uses orientation +1
		   and the right face uses orientation -1. We verify this by checking
		   the face edge lists. */
		{
			brep_face const* fl = &shell->faces[e->face_left];
			brep_face const* fr = &shell->faces[e->face_right];
			int left_ori = 0;
			int right_ori = 0;
			unsigned int j;

			for (j = 0; j < fl->edge_count; j++) {
				if (fl->edge_ids[j] == i) {
					left_ori = fl->edge_orientations[j];
					break;
				}
			}
			for (j = 0; j < fr->edge_count; j++) {
				if (fr->edge_ids[j] == i) {
					right_ori = fr->edge_orientations[j];
					break;
				}
			}

			/* Consistent orientation: opposite signs */
			if (left_ori != 0 && right_ori != 0 &&
				left_ori == right_ori) {
				flags |= QAWS_BREP_NOT_ORIENTABLE;
			}
		}
	}

	/* Check degenerate faces: face with fewer than 3 edges */
	for (i = 0; i < shell->face_count; i++) {
		if (shell->faces[i].edge_count < 3)
			flags |= QAWS_BREP_HAS_DEGENERATE;
	}

	*out_flags = flags;
	return QAWS_STATUS_OK;
}

/* ===================================================================
 * Euler characteristic
 * =================================================================== */

qaws_status qaws_brep_euler_characteristic(
	int* out_chi,
	qaws_brep_shell const* shell)
{
	if (!shell || !out_chi)
		return QAWS_STATUS_INVALID_ARGUMENT;

	*out_chi = (int)shell->vertex_count
		- (int)shell->edge_count
		+ (int)shell->face_count;
	return QAWS_STATUS_OK;
}

/* ===================================================================
 * Measures
 * =================================================================== */

unsigned int qaws_internal_curve_spans(double* out, qaws_curve const* curve)
{
	unsigned int i, j, n = 0;
	if (curve->kind != QAWS_CURVE_KIND_COMPOSITE) {
		for (i = 0; out && i <= curve->span_count; i++)
			out[i] = (double)curve->span_boundaries[i];
		return curve->span_count;
	}
	for (i = 0; i < curve->span_count; i++) {
		qaws_curve const* g = ((qaws_composite_impl const*)curve->impl)->segments[i];
		unsigned int const m = qaws_internal_curve_spans(out ? out + n : NULL, g);
		if (out) {
			double const a = out[n], w = out[n + m] - a, c = (double)curve->span_boundaries[i], d = (double)curve->span_boundaries[i + 1];
			for (j = 0; j < m; j++)
				out[n + j] = c + (d - c) * (out[n + j] - a) / w;
			out[n + m] = d;
		}
		n += m;
	}
	return n;
}

/* the integral along u from the domain's start to u of the face's share of 3 volumes (x . n, x from o) or of its area
   (|n|), n = S_u x S_v, at v */
static double brep_strip(qaws_surface const* s, double u0, double u, double width, double v, double const* o, int area)
{
	static double const node[5] = { -0.90617984593866399, -0.53846931010568309, 0, 0.53846931010568309, 0.90617984593866399 };
	static double const weight[5] = { 0.23692688505618909, 0.47862867049936647, 0.56888888888888889, 0.47862867049936647, 0.23692688505618909 };
	unsigned int const n = (unsigned int)(16 * fabs(u - u0) / width) + 1;
	double const h = (u - u0) / n;
	double sum = 0;
	unsigned int i, k;
	for (i = 0; i < n; i++)
		for (k = 0; k < 5; k++) {
			qaws_surface_eval_result r;
			double a[3];
			memset(&r, 0, sizeof(r));
			qaws_surface_evaluate(&r, s, (qaws_scalar)(u0 + h * (i + 0.5 + 0.5 * node[k])), (qaws_scalar)v,
				QAWS_SURFACE_EVAL_POSITION | QAWS_SURFACE_EVAL_DU | QAWS_SURFACE_EVAL_DV);
			a[0] = (double)r.du.y * r.dv.z - (double)r.du.z * r.dv.y;
			a[1] = (double)r.du.z * r.dv.x - (double)r.du.x * r.dv.z;
			a[2] = (double)r.du.x * r.dv.y - (double)r.du.y * r.dv.x;
			sum += 0.5 * h * weight[k] * (area ? sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])
				: ((double)r.position.x - o[0]) * a[0] + ((double)r.position.y - o[1]) * a[1] + ((double)r.position.z - o[2]) * a[2]);
		}
	return sum;
}

typedef struct brep_flow {
	qaws_surface const* base;
	double const* o;
	double u0, width;
	int area;
	double turn;                    /* the (u, v) area to the curve's left, summed */
} brep_flow;

/* the share of a loop's curve from a to a + w: that strip's integral by dv; NULL is the domain's side u = u0 + width by v */
static double brep_flow_part(brep_flow* f, qaws_curve const* g, double a, double w)
{
	static double const node[5] = { -0.90617984593866399, -0.53846931010568309, 0, 0.53846931010568309, 0.90617984593866399 };
	static double const weight[5] = { 0.23692688505618909, 0.47862867049936647, 0.56888888888888889, 0.47862867049936647, 0.23692688505618909 };
	double sum = 0;
	unsigned int k;
	for (k = 0; k < 5; k++) {
		qaws_eval_result_2d r;
		double d;
		memset(&r, 0, sizeof(r));
		if (g)
			qaws_curve_evaluate_2d(&r, g, (qaws_scalar)(a + w * (0.5 + 0.5 * node[k])), QAWS_EVAL_FLAG_POSITION | QAWS_EVAL_FLAG_D1);
		else
			r.position.x = (qaws_scalar)(f->u0 + f->width), r.position.y = (qaws_scalar)(a + w * (0.5 + 0.5 * node[k])), r.d1.y = 1;
		d = 0.5 * w * weight[k] * (double)r.d1.y;
		f->turn += d * ((double)r.position.x - f->u0);
		sum += d * brep_strip(f->base, f->u0, (double)r.position.x, f->width, (double)r.position.y, f->o, f->area);
	}
	return sum;
}

/* the same in halves until they add up to the whole (value, within tol): next to a pole a curve turns fast, a
   surface of many spans has as many bends */
static double brep_flow_fine(brep_flow* f, qaws_curve const* g, double a, double w, double value, double tol, unsigned int depth)
{
	double const x = brep_flow_part(f, g, a, 0.5 * w), y = brep_flow_part(f, g, a + 0.5 * w, 0.5 * w);
	/* (its own rounding is as near as they get) */
	if (!depth || !(fabs(x + y - value) > tol + (QAWS_SCALAR_IS_FLOAT ? 4e-6 : 1e-14) * fabs(value)))
		return x + y;
	return brep_flow_fine(f, g, a, 0.5 * w, x, tol, depth - 1) + brep_flow_fine(f, g, a + 0.5 * w, 0.5 * w, y, tol, depth - 1);
}

/* that integral over the face's trimmed domain: round its loops, by Green's theorem */
static double brep_face_integral(qaws_surface const* surface, double const* o, int area)
{
	double const rel = QAWS_SCALAR_IS_FLOAT ? 1e-6 : 1e-9;
	qaws_surface const* base = qaws_internal_trim_base(surface);
	unsigned int const loops = qaws_internal_trim_loop_count(surface);
	qaws_range ru, rv;
	brep_flow f;
	double u0, u1, v0, v1, tol, total = 0;
	unsigned int l, c, s, i;
	int outer = 0;
	if (!base)
		base = surface;
	ru = qaws_surface_get_u_range(base);
	rv = qaws_surface_get_v_range(base);
	u0 = (double)ru.min_value, u1 = (double)ru.max_value, v0 = (double)rv.min_value, v1 = (double)rv.max_value;
	/* what to be right to: a share of the surface's own area, times its size for a volume */
	f.base = base, f.o = o, f.u0 = u0, f.width = u1 - u0, f.area = 1;
	tol = rel * brep_flow_part(&f, NULL, v0, v1 - v0);
	tol *= area ? 1 : sqrt(tol / rel);
	f.area = area;
	for (l = 0; l < loops; l++) {
		unsigned int count = 0;
		int out = 0;
		double sum = 0, turn = 0;
		qaws_curve const* const* curves = qaws_internal_trim_loop(&count, &out, surface, l);
		outer |= out;
		for (c = 0; c < count; c++) {
			qaws_curve const* g = curves[c];
			unsigned int const spans = qaws_internal_curve_spans(NULL, g), per = spans < 8 ? (8 + spans - 1) / spans : 1;
			double* at = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)spans * (per + 1) + 1));
			double* part = at ? at + spans + 1 : NULL;
			if (!at)
				return NAN;
			qaws_internal_curve_spans(at, g);
			f.turn = 0;
			for (s = 0; s < spans; s++)
				for (i = 0; i < per; i++) {
					double const w = (at[s + 1] - at[s]) / per;
					part[s * per + i] = brep_flow_part(&f, g, at[s] + w * i, w);
				}
			turn += f.turn;
			for (s = 0; s < spans; s++)
				for (i = 0; i < per; i++) {
					double const w = (at[s + 1] - at[s]) / per;
					sum += brep_flow_fine(&f, g, at[s] + w * i, w, part[s * per + i], tol / (spans * per), 6);
				}
			qaws_internal_free(at);
		}
		total += (turn > 0) == (out != 0) ? sum : -sum;
	}
	if (!outer) {
		double const w = (v1 - v0) / 8;
		for (i = 0; i < 8; i++)
			total += brep_flow_fine(&f, NULL, v0 + w * i, w, brep_flow_part(&f, NULL, v0 + w * i, w), tol / 8, 7);
	}
	return total;
}

qaws_status qaws_brep_compute_volume(
	qaws_scalar* out_volume,
	qaws_brep_shell const* shell)
{
	double total = 0, o[3] = { 0, 0, 0 };
	unsigned int i;

	if (!shell || !out_volume)
		return QAWS_STATUS_INVALID_ARGUMENT;

	/* (about a vertex: far from the origin the shares would cancel) */
	if (shell->vertex_count) {
		o[0] = (double)shell->vertices[0].position.x;
		o[1] = (double)shell->vertices[0].position.y;
		o[2] = (double)shell->vertices[0].position.z;
	}
	for (i = 0; i < shell->face_count; i++)
		if (shell->faces[i].surface) {
			double const v = brep_face_integral(shell->faces[i].surface, o, 0) / 3;
			total += shell->faces[i].is_reversed ? -v : v;
		}

	*out_volume = (qaws_scalar)fabs(total);
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_compute_surface_area(
	qaws_scalar* out_area,
	qaws_brep_shell const* shell)
{
	unsigned int i;
	qaws_scalar total_area;

	if (!shell || !out_area)
		return QAWS_STATUS_INVALID_ARGUMENT;

	total_area = QAWS_ZERO;

	for (i = 0; i < shell->face_count; i++) {
		qaws_surface const* surf = shell->faces[i].surface;
		qaws_scalar face_area;
		qaws_status s;

		if (!surf)
			continue;

		s = QAWS_STATUS_OK;
		if (qaws_internal_trim_base(surf)) {
			double const o[3] = { 0, 0, 0 };
			face_area = (qaws_scalar)brep_face_integral(surf, o, 1);
		} else
			s = qaws_surface_compute_area(&face_area, surf);
		if (s != QAWS_STATUS_OK)
			return s;

		total_area += face_area;
	}

	*out_area = total_area;
	return QAWS_STATUS_OK;
}
