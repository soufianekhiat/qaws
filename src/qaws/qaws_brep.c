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

/* what the caller calls it, and what it was made from */
typedef struct brep_name
{
	uint64_t tag;
	qaws_brep_origin origin;
} brep_name;

typedef struct brep_vertex
{
	qaws_vec3 position;
	brep_name name;
} brep_vertex;

typedef struct brep_edge
{
	qaws_brep_vertex_id v_start;
	qaws_brep_vertex_id v_end;
	qaws_curve const* curve_3d;
	qaws_brep_face_id face_left;    /* QAWS_BREP_INVALID_ID if boundary */
	qaws_brep_face_id face_right;   /* QAWS_BREP_INVALID_ID if boundary */
	unsigned int first_use, last_use, use_count;    /* the faces' uses of it, a chain */
	brep_name name;
} brep_edge;

/* a face's use of an edge: use first_use + i is the face's i-th */
typedef struct brep_use
{
	qaws_brep_face_id face;
	unsigned int next;              /* the edge's next, QAWS_BREP_INVALID_ID after the last */
} brep_use;

typedef struct brep_face
{
	qaws_surface const* surface;
	int is_reversed;
	qaws_brep_edge_id* edge_ids;
	int* edge_orientations;
	unsigned int edge_count;
	unsigned int first_use;
	unsigned int* loop_starts;      /* loop_count + 1 places in the lists; NULL: one loop, the list as it was given */
	unsigned int loop_count;
	qaws_brep_region_id front, back;
	brep_name name;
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

	brep_use* uses;
	unsigned int use_count;
	unsigned int use_capacity;
	int walls;                      /* an edge may have any number of faces */

	int* regions;                   /* qaws_brep_region_kind each */
	unsigned int region_count;
	unsigned int region_capacity;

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
		qaws_internal_free(shell->faces[i].loop_starts);
	}

	for (i = 0; i < shell->pool_count; i++)
		brep_pool_release(shell->pools[i]);

	qaws_internal_free(shell->pools);
	qaws_internal_free(shell->vertices);
	qaws_internal_free(shell->edges);
	qaws_internal_free(shell->faces);
	qaws_internal_free(shell->uses);
	qaws_internal_free(shell->regions);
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
	memset(v, 0, sizeof *v);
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
	memset(e, 0, sizeof *e);
	e->v_start = desc->v_start;
	e->v_end = desc->v_end;
	e->curve_3d = desc->curve_3d;
	e->face_left = QAWS_BREP_INVALID_ID;
	e->face_right = QAWS_BREP_INVALID_ID;
	e->first_use = e->last_use = QAWS_BREP_INVALID_ID;
	e->use_count = 0;

	*out_id = shell->edge_count;
	shell->edge_count++;
	return QAWS_STATUS_OK;
}

static void brep_face_free(brep_face* f)
{
	qaws_internal_free(f->edge_ids);
	qaws_internal_free(f->edge_orientations);
	qaws_internal_free(f->loop_starts);
	f->edge_ids = NULL;
	f->edge_orientations = NULL;
	f->loop_starts = NULL;
}

/* loop_sizes NULL: the edges in one list */
static qaws_status brep_add(
	qaws_brep_face_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_id const* edge_ids,
	int const* edge_orientations,
	unsigned int const* loop_sizes,
	unsigned int loop_count,
	unsigned int edge_count,
	qaws_brep_face_desc const* desc)
{
	brep_face* f;
	qaws_brep_face_id face_id;
	unsigned int i;

	/* Validate edge ids */
	for (i = 0; i < edge_count; i++) {
		if (edge_ids[i] >= shell->edge_count)
			return QAWS_STATUS_INVALID_ARGUMENT;
		if (edge_orientations[i] != 1 && edge_orientations[i] != -1)
			return QAWS_STATUS_INVALID_ARGUMENT;
	}

	/* Check that assigning this face to the edges won't violate manifold */
	face_id = shell->face_count;
	for (i = 0; i < edge_count && !shell->walls; i++) {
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
	if (edge_count > 0 && !brep_grow((void**)&shell->uses, &shell->use_capacity, shell->use_count + edge_count - 1, sizeof(brep_use)))
		return QAWS_STATUS_ALLOCATION_FAILURE;

	f = &shell->faces[face_id];
	memset(f, 0, sizeof *f);
	f->surface = desc->surface;
	f->is_reversed = desc->is_reversed;
	f->edge_count = edge_count;
	f->first_use = shell->use_count;
	f->loop_count = loop_sizes ? loop_count : edge_count > 0;
	f->front = f->back = QAWS_BREP_INVALID_ID;

	if (edge_count > 0) {
		f->edge_ids = (qaws_brep_edge_id*)qaws_internal_malloc(
			qaws_internal_mul2(edge_count, sizeof(qaws_brep_edge_id)));
		f->edge_orientations = (int*)qaws_internal_malloc(
			qaws_internal_mul2(edge_count, sizeof(int)));
		if (loop_sizes)
			f->loop_starts = (unsigned int*)qaws_internal_malloc(
				qaws_internal_mul2((size_t)loop_count + 1, sizeof(unsigned int)));
		if (!f->edge_ids || !f->edge_orientations || (loop_sizes && !f->loop_starts)) {
			brep_face_free(f);
			return QAWS_STATUS_ALLOCATION_FAILURE;
		}
		memcpy(f->edge_ids, edge_ids,
			edge_count * sizeof(qaws_brep_edge_id));
		memcpy(f->edge_orientations, edge_orientations,
			edge_count * sizeof(int));
		if (loop_sizes) {
			f->loop_starts[0] = 0;
			for (i = 0; i < loop_count; i++)
				f->loop_starts[i + 1] = f->loop_starts[i] + loop_sizes[i];
		}
	}

	/* Update edge face adjacency (with walls, the first face on each side stays the edge's) */
	for (i = 0; i < edge_count; i++) {
		brep_edge* e = &shell->edges[edge_ids[i]];
		qaws_brep_face_id* side = edge_orientations[i] == 1 ? &e->face_left : &e->face_right;
		unsigned int const u = shell->use_count + i;
		if (!shell->walls || *side == QAWS_BREP_INVALID_ID)
			*side = face_id;
		shell->uses[u].face = face_id;
		shell->uses[u].next = QAWS_BREP_INVALID_ID;
		if (e->use_count++)
			shell->uses[e->last_use].next = u;
		else
			e->first_use = u;
		e->last_use = u;
	}
	shell->use_count += edge_count;

	*out_id = face_id;
	shell->face_count++;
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
	if (!shell || !desc || !out_id)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (edge_count > 0 && (!edge_ids || !edge_orientations))
		return QAWS_STATUS_INVALID_ARGUMENT;
	return brep_add(out_id, shell, edge_ids, edge_orientations, NULL, 0, edge_count, desc);
}

qaws_status qaws_brep_add_face_loops(
	qaws_brep_face_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_edge_id const* edge_ids,
	int const* edge_orientations,
	unsigned int const* loop_sizes,
	unsigned int loop_count,
	qaws_brep_face_desc const* desc)
{
	size_t total = 0;
	unsigned int i;

	if (!shell || !desc || !out_id || (loop_count > 0 && (!edge_ids || !edge_orientations || !loop_sizes)))
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < loop_count; i++) {
		if (!loop_sizes[i])
			return QAWS_STATUS_INVALID_ARGUMENT;
		total += loop_sizes[i];
	}
	if (total >= QAWS_BREP_INVALID_ID)
		return QAWS_STATUS_INVALID_ARGUMENT;
	return brep_add(out_id, shell, edge_ids, edge_orientations, loop_count ? loop_sizes : NULL, loop_count, (unsigned int)total, desc);
}

qaws_status qaws_brep_allow_walls(qaws_brep_shell* shell)
{
	if (!shell)
		return QAWS_STATUS_INVALID_ARGUMENT;
	shell->walls = 1;
	return QAWS_STATUS_OK;
}

int qaws_brep_has_walls(qaws_brep_shell const* shell)
{
	return shell ? shell->walls : 0;
}

static int brep_dup(void** out, void const* from, unsigned int count, size_t size)
{
	*out = NULL;
	if (!count)
		return 1;
	*out = qaws_internal_malloc(qaws_internal_mul2(count, size));
	if (!*out)
		return 0;
	memcpy(*out, from, count * size);
	return 1;
}

qaws_status qaws_brep_copy(qaws_brep_shell** out_shell, qaws_brep_shell const* shell)
{
	qaws_brep_shell* c = NULL;
	qaws_status st;
	unsigned int i;

	if (!out_shell)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_shell = NULL;
	if (!shell)
		return QAWS_STATUS_INVALID_ARGUMENT;
	st = qaws_brep_create(&c);
	if (st != QAWS_STATUS_OK)
		return st;
	c->walls = shell->walls;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	if (!brep_dup((void**)&c->vertices, shell->vertices, shell->vertex_count, sizeof(brep_vertex)))
		goto fail;
	c->vertex_count = c->vertex_capacity = shell->vertex_count;
	if (!brep_dup((void**)&c->edges, shell->edges, shell->edge_count, sizeof(brep_edge)))
		goto fail;
	c->edge_count = c->edge_capacity = shell->edge_count;
	if (!brep_dup((void**)&c->uses, shell->uses, shell->use_count, sizeof(brep_use)))
		goto fail;
	c->use_count = c->use_capacity = shell->use_count;
	if (!brep_dup((void**)&c->regions, shell->regions, shell->region_count, sizeof(int)))
		goto fail;
	c->region_count = c->region_capacity = shell->region_count;
	if (!brep_dup((void**)&c->faces, shell->faces, shell->face_count, sizeof(brep_face)))
		goto fail;
	c->face_capacity = shell->face_count;
	for (i = 0; i < shell->face_count; i++) {
		brep_face const* f = &shell->faces[i];
		brep_face* g = &c->faces[i];
		int ok;
		g->edge_ids = NULL, g->edge_orientations = NULL, g->loop_starts = NULL;
		c->face_count = i + 1;          /* (what destroy frees) */
		ok = brep_dup((void**)&g->edge_ids, f->edge_ids, f->edge_count, sizeof *f->edge_ids)
			&& brep_dup((void**)&g->edge_orientations, f->edge_orientations, f->edge_count, sizeof *f->edge_orientations)
			&& (!f->loop_starts || brep_dup((void**)&g->loop_starts, f->loop_starts, f->loop_count + 1, sizeof *f->loop_starts));
		if (!ok)
			goto fail;
	}
	st = qaws_internal_brep_share(c, shell);
	if (st != QAWS_STATUS_OK)
		goto fail;
	*out_shell = c;
	return QAWS_STATUS_OK;
fail:
	qaws_brep_destroy(c);
	return st;
}

/* ===================================================================
 * Regions
 * =================================================================== */

qaws_status qaws_brep_add_region(
	qaws_brep_region_id* out_id,
	qaws_brep_shell* shell,
	qaws_brep_region_kind kind)
{
	if (!shell || !out_id || (unsigned int)kind > QAWS_BREP_REGION_SOLID)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!brep_grow((void**)&shell->regions, &shell->region_capacity, shell->region_count, sizeof(int)))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	shell->regions[shell->region_count] = (int)kind;
	*out_id = shell->region_count++;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_clear_regions(qaws_brep_shell* shell)
{
	unsigned int i;
	if (!shell)
		return QAWS_STATUS_INVALID_ARGUMENT;
	shell->region_count = 0;
	for (i = 0; i < shell->face_count; i++)
		shell->faces[i].front = shell->faces[i].back = QAWS_BREP_INVALID_ID;
	return QAWS_STATUS_OK;
}

unsigned int qaws_brep_get_region_count(qaws_brep_shell const* shell)
{
	return shell ? shell->region_count : 0;
}

qaws_status qaws_brep_get_region_kind(
	qaws_brep_region_kind* out_kind,
	qaws_brep_shell const* shell,
	qaws_brep_region_id id)
{
	if (!shell || !out_kind)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->region_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	*out_kind = (qaws_brep_region_kind)shell->regions[id];
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_set_face_regions(
	qaws_brep_shell* shell,
	qaws_brep_face_id id,
	qaws_brep_region_id front,
	qaws_brep_region_id back)
{
	if (!shell || (front != QAWS_BREP_INVALID_ID && front >= shell->region_count)
		|| (back != QAWS_BREP_INVALID_ID && back >= shell->region_count))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	shell->faces[id].front = front;
	shell->faces[id].back = back;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_face_regions(
	qaws_brep_region_id* out_front,
	qaws_brep_region_id* out_back,
	qaws_brep_shell const* shell,
	qaws_brep_face_id id)
{
	if (!shell || !out_front || !out_back)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	*out_front = shell->faces[id].front;
	*out_back = shell->faces[id].back;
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

/* the loop the face's edge j is in: from first up to last */
static unsigned int brep_loop_of(unsigned int* first, unsigned int* last, brep_face const* f, unsigned int j)
{
	unsigned int lo = 0, hi = f->loop_count;
	if (!f->loop_starts) {
		*first = 0;
		*last = f->edge_count;
		return 0;
	}
	while (hi - lo > 1) {
		unsigned int const mid = lo + (hi - lo) / 2;
		if (f->loop_starts[mid] <= j)
			lo = mid;
		else
			hi = mid;
	}
	*first = f->loop_starts[lo];
	*last = f->loop_starts[lo + 1];
	return lo;
}

unsigned int qaws_brep_get_face_loop_count(qaws_brep_shell const* shell, qaws_brep_face_id id)
{
	return shell && id < shell->face_count ? shell->faces[id].loop_count : 0;
}

qaws_status qaws_brep_get_face_loop(
	qaws_brep_edge_id* out_edges,
	int* out_orientations,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_face_id id,
	unsigned int loop)
{
	brep_face const* f;
	unsigned int first, count;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->face_count || loop >= shell->faces[id].loop_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	f = &shell->faces[id];
	first = f->loop_starts ? f->loop_starts[loop] : 0;
	count = (f->loop_starts ? f->loop_starts[loop + 1] : f->edge_count) - first;
	*out_count = count;
	if ((out_edges || out_orientations) && capacity < count)
		return QAWS_STATUS_BUFFER_TOO_SMALL;
	if (out_edges)
		memcpy(out_edges, f->edge_ids + first, count * sizeof(qaws_brep_edge_id));
	if (out_orientations)
		memcpy(out_orientations, f->edge_orientations + first, count * sizeof(int));
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_get_edge_uses(
	qaws_brep_edge_use* out_uses,
	unsigned int* out_count,
	qaws_brep_shell const* shell,
	unsigned int capacity,
	qaws_brep_edge_id id)
{
	brep_edge const* e;
	unsigned int u, n = 0;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->edge_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	e = &shell->edges[id];
	*out_count = e->use_count;
	if (!out_uses)
		return QAWS_STATUS_OK;
	if (capacity < e->use_count)
		return QAWS_STATUS_BUFFER_TOO_SMALL;
	for (u = e->first_use; u != QAWS_BREP_INVALID_ID; u = shell->uses[u].next) {
		brep_face const* f = &shell->faces[shell->uses[u].face];
		unsigned int first, last, j = u - f->first_use;
		out_uses[n].face = shell->uses[u].face;
		out_uses[n].loop = brep_loop_of(&first, &last, f, j);
		out_uses[n].index = j - first;
		out_uses[n++].orientation = f->edge_orientations[j];
	}
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_order_edge_uses(
	qaws_brep_shell* shell,
	qaws_brep_edge_id id,
	unsigned int const* order,
	unsigned int count)
{
	brep_edge* e;
	unsigned int* chain;
	unsigned int i, u;
	qaws_status st = QAWS_STATUS_OK;

	if (!shell || (count > 0 && !order))
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->edge_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	e = &shell->edges[id];
	if (count != e->use_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (!count)
		return QAWS_STATUS_OK;
	chain = (unsigned int*)qaws_internal_malloc(qaws_internal_mul3(sizeof(unsigned int), 2, count));
	if (!chain)
		return QAWS_STATUS_ALLOCATION_FAILURE;
	for (i = 0, u = e->first_use; i < count; i++, u = shell->uses[u].next)
		chain[i] = u, chain[count + i] = 0;
	for (i = 0; i < count && st == QAWS_STATUS_OK; i++)
		if (order[i] >= count || chain[count + order[i]]++)
			st = QAWS_STATUS_INVALID_ARGUMENT;
	if (st == QAWS_STATUS_OK) {
		e->first_use = chain[order[0]];
		e->last_use = chain[order[count - 1]];
		for (i = 0; i < count; i++)
			shell->uses[chain[order[i]]].next = i + 1 < count ? chain[order[i + 1]] : QAWS_BREP_INVALID_ID;
	}
	qaws_internal_free(chain);
	return st;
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
				unsigned int first, last, n, p;
				brep_loop_of(&first, &last, f, j);
				n = j + 1 < last ? j + 1 : first, p = j > first ? j - 1 : last - 1;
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
	unsigned char* met;
	unsigned int i, side, u;
	unsigned int count = 0;
	qaws_status st = QAWS_STATUS_OK;

	if (!shell || !out_count)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->vertex_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	met = (unsigned char*)qaws_internal_zalloc((size_t)shell->face_count + 1, 1);
	if (!met)
		return QAWS_STATUS_ALLOCATION_FAILURE;

	/* Scan edges touching this vertex, collect their faces: the left one, the right one, then any others */
	for (i = 0; i < shell->edge_count && st == QAWS_STATUS_OK; i++) {
		brep_edge const* e = &shell->edges[i];
		if (e->v_start != id && e->v_end != id)
			continue;
		for (side = 0, u = e->first_use; (side < 2 || u != QAWS_BREP_INVALID_ID) && st == QAWS_STATUS_OK; side++) {
			qaws_brep_face_id face;
			if (side < 2)
				face = side ? e->face_right : e->face_left;
			else
				face = shell->uses[u].face, u = shell->uses[u].next;
			if (face == QAWS_BREP_INVALID_ID || met[face])
				continue;
			met[face] = 1;
			if (out_faces && count >= capacity)
				st = QAWS_STATUS_BUFFER_TOO_SMALL;
			else if (out_faces)
				out_faces[count] = face;
			count++;
		}
	}
	qaws_internal_free(met);
	if (st == QAWS_STATUS_OK)
		*out_count = count;
	return st;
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

		/* Check for boundary edges (not closed); with walls, an edge no face uses bounds nothing, one that two faces
		   run the same way is between them all the same */
		if (shell->walls ? e->use_count == 1 : e->face_left == QAWS_BREP_INVALID_ID ||
			e->face_right == QAWS_BREP_INVALID_ID) {
			flags |= QAWS_BREP_NOT_CLOSED;
		}
		if (e->use_count > 2 || (e->use_count == 2 && (e->face_left == QAWS_BREP_INVALID_ID || e->face_right == QAWS_BREP_INVALID_ID)))
			flags |= QAWS_BREP_NOT_MANIFOLD;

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

	/* Check degenerate faces: face with fewer than 3 edges. Loops given as such: each edge has to start where the one
	   before it ends */
	for (i = 0; i < shell->face_count; i++) {
		brep_face const* f = &shell->faces[i];
		unsigned int l, j;
		if (f->edge_count < 3)
			flags |= QAWS_BREP_HAS_DEGENERATE;
		for (l = 0; f->loop_starts && l < f->loop_count; l++)
			for (j = f->loop_starts[l]; j < f->loop_starts[l + 1]; j++) {
				unsigned int const n = j + 1 < f->loop_starts[l + 1] ? j + 1 : f->loop_starts[l];
				brep_edge const* a = &shell->edges[f->edge_ids[j]];
				brep_edge const* b = &shell->edges[f->edge_ids[n]];
				if ((f->edge_orientations[j] == 1 ? a->v_end : a->v_start) != (f->edge_orientations[n] == 1 ? b->v_start : b->v_end))
					flags |= QAWS_BREP_HAS_OPEN_LOOP;
			}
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
 * Names and origins
 * =================================================================== */

static brep_name* brep_name_of(qaws_brep_shell* shell, qaws_brep_entity kind, unsigned int id, qaws_status* st)
{
	unsigned int n;
	*st = QAWS_STATUS_INVALID_ARGUMENT;
	if (!shell || (unsigned int)kind > QAWS_BREP_FACE)
		return NULL;
	n = kind == QAWS_BREP_VERTEX ? shell->vertex_count : kind == QAWS_BREP_EDGE ? shell->edge_count : shell->face_count;
	*st = id < n ? QAWS_STATUS_OK : QAWS_STATUS_OUT_OF_RANGE;
	if (id >= n)
		return NULL;
	return kind == QAWS_BREP_VERTEX ? &shell->vertices[id].name : kind == QAWS_BREP_EDGE ? &shell->edges[id].name : &shell->faces[id].name;
}

qaws_status qaws_brep_set_tag(qaws_brep_shell* shell, qaws_brep_entity kind, unsigned int id, uint64_t tag)
{
	qaws_status st;
	brep_name* n = brep_name_of(shell, kind, id, &st);
	if (n)
		n->tag = tag;
	return st;
}

qaws_status qaws_brep_get_tag(uint64_t* out_tag, qaws_brep_shell const* shell, qaws_brep_entity kind, unsigned int id)
{
	qaws_status st;
	brep_name const* n = brep_name_of((qaws_brep_shell*)shell, kind, id, &st);
	if (!out_tag)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (n)
		*out_tag = n->tag;
	return st;
}

qaws_status qaws_brep_set_origin(qaws_brep_shell* shell, qaws_brep_entity kind, unsigned int id, qaws_brep_origin const* origin)
{
	qaws_status st;
	brep_name* n = brep_name_of(shell, kind, id, &st);
	if (!origin || origin->count > 2)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (n)
		n->origin = *origin;
	return st;
}

qaws_status qaws_brep_get_origin(qaws_brep_origin* out_origin, qaws_brep_shell const* shell, qaws_brep_entity kind, unsigned int id)
{
	qaws_status st;
	brep_name const* n = brep_name_of((qaws_brep_shell*)shell, kind, id, &st);
	if (!out_origin)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (n)
		*out_origin = n->origin;
	return st;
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

/* brep_strip of a plane, cylinder, cone, sphere or torus, in closed form: S = O + r(v) e(u) + z(v) Z has
   S_u x S_v = r z' e(u) - r r' Z */
static double brep_strip_primitive(qaws_surface const* s, double u0, double u, double v, double const* o, int area)
{
	qaws_surface_primitive_impl const* m = (qaws_surface_primitive_impl const*)s->impl;
	double const w[3] = { (double)m->origin.x - o[0], (double)m->origin.y - o[1], (double)m->origin.z - o[2] };
	double const wx = w[0] * (double)m->x.x + w[1] * (double)m->x.y + w[2] * (double)m->x.z;
	double const wy = w[0] * (double)m->y.x + w[1] * (double)m->y.y + w[2] * (double)m->y.z;
	double const wz = w[0] * (double)m->z.x + w[1] * (double)m->z.y + w[2] * (double)m->z.z;
	double const h = u - u0, a = (double)m->radius, b = (double)m->second;
	double r = a, z = v, dr = 0, dz = 1;
	switch (qaws_surface_get_kind(s)) {
	case QAWS_SURFACE_KIND_PLANE: return area ? h : h * wz;
	case QAWS_SURFACE_KIND_CONE: r = a + b * v, dr = b; break;
	case QAWS_SURFACE_KIND_SPHERE: r = a * cos(v), z = a * sin(v), dr = -z, dz = r; break;
	case QAWS_SURFACE_KIND_TORUS: r = a + b * cos(v), z = b * sin(v), dr = -z, dz = b * cos(v); break;
	default: break;
	}
	if (area)
		return h * r * sqrt(dr * dr + dz * dz);
	return r * dz * (r * h + wx * (sin(u) - sin(u0)) - wy * (cos(u) - cos(u0))) - r * dr * (z + wz) * h;
}

/* what is summed over a face: 0: its share of 3 volumes (x . n, x from o); 1: its area (|n|); from 2 on: x . n times a coordinate of x
   (2, 3, 4), times two of them (5: xx, yy, zz, xy, yz, zx), its share of 4 and of 5 such moments of a volume */
static double brep_weight(int what, double const* x)
{
	static unsigned char const pair[6][2] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 1, 2 }, { 2, 0 } };
	return what < 2 ? 1 : what < 5 ? x[what - 2] : x[pair[what - 5][0]] * x[pair[what - 5][1]];
}

/* the integral along u from the domain's start to u of what is summed, n = S_u x S_v, at v */
static double brep_strip(qaws_surface const* s, double u0, double u, double width, double v, double const* o, int area)
{
	static double const node[5] = { -0.90617984593866399, -0.53846931010568309, 0, 0.53846931010568309, 0.90617984593866399 };
	static double const weight[5] = { 0.23692688505618909, 0.47862867049936647, 0.56888888888888889, 0.47862867049936647, 0.23692688505618909 };
	unsigned int const n = (unsigned int)(16 * fabs(u - u0) / width) + 1;
	double const h = (u - u0) / n;
	double sum = 0;
	unsigned int i, k;
	if (area < 2 && qaws_internal_surface_is_primitive(s))
		return brep_strip_primitive(s, u0, u, v, o, area);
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
			if (area == 1)
				sum += 0.5 * h * weight[k] * sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
			else {
				double const x[3] = { (double)r.position.x - o[0], (double)r.position.y - o[1], (double)r.position.z - o[2] };
				sum += 0.5 * h * weight[k] * (x[0] * a[0] + x[1] * a[1] + x[2] * a[2]) * brep_weight(area, x);
			}
		}
	return sum;
}

typedef struct brep_flow {
	qaws_surface const* base;
	double const* o;
	double u0, width;
	int area;
	int flat;                       /* the base an even map onto a plane: the same share everywhere, `share` a unit of (u, v) */
	double share;
	double turn;                    /* the (u, v) area to the curve's left, summed */
	double* knots;                  /* the base's in u, rising: between them it is smooth; NULL: all of it */
	unsigned int knot_count;
} brep_flow;

/* the base's different knots in u, inside its range */
static void brep_find_knots(brep_flow* f)
{
	qaws_surface_nurbs_form n;
	qaws_scalar* k;
	unsigned int i;
	f->knots = NULL, f->knot_count = 0;
	memset(&n, 0, sizeof(n));
	if (qaws_internal_surface_is_primitive(f->base) || qaws_surface_get_nurbs_form(&n, f->base) != QAWS_STATUS_OK || n.u_knot_count < 2)
		return;
	k = (qaws_scalar*)qaws_internal_malloc(qaws_internal_mul2(sizeof(qaws_scalar), n.u_knot_count));
	f->knots = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), n.u_knot_count));
	n.u_knots = k;
	if (k && f->knots && qaws_surface_get_nurbs_form(&n, f->base) == QAWS_STATUS_OK)
		for (i = 0; i < n.u_knot_count; i++)
			if ((double)k[i] > f->u0 && (double)k[i] < f->u0 + f->width && (!f->knot_count || (double)k[i] > f->knots[f->knot_count - 1]))
				f->knots[f->knot_count++] = (double)k[i];
	qaws_internal_free(k);
}

/* brep_strip between u0 and u in the parts the knots make of it */
static double brep_strips(brep_flow const* f, double u0, double u, double v)
{
	double const lo = fmin(u0, u), hi = fmax(u0, u);
	double at = lo, sum = 0;
	unsigned int i;
	for (i = 0; i < f->knot_count; i++)
		if (f->knots[i] > at && f->knots[i] < hi) {
			sum += brep_strip(f->base, at, f->knots[i], f->width, v, f->o, f->area);
			at = f->knots[i];
		}
	sum += brep_strip(f->base, at, hi, f->width, v, f->o, f->area);
	return u < u0 ? -sum : sum;
}

/* a bilinear base that is a parallelogram: n the same everywhere, and the height of its plane over o */
static void brep_find_flat(brep_flow* f, double u1, double v0, double v1)
{
	double p[4][3], a[3], b[3], n[3], off = 0, size = 0;
	unsigned int i;
	f->flat = 0;
	if (f->area > 1)
		return;
	if (qaws_surface_get_kind(f->base) == QAWS_SURFACE_KIND_PLANE) {
		f->share = brep_strip_primitive(f->base, 0, 1, v0, f->o, f->area);
		f->flat = 1;
		return;
	}
	if (qaws_surface_get_kind(f->base) != QAWS_SURFACE_KIND_BILINEAR)
		return;
	for (i = 0; i < 4; i++) {
		qaws_surface_eval_result r;
		memset(&r, 0, sizeof(r));
		qaws_surface_evaluate(&r, f->base, (qaws_scalar)(i & 1 ? u1 : f->u0), (qaws_scalar)(i & 2 ? v1 : v0), QAWS_SURFACE_EVAL_POSITION);
		p[i][0] = (double)r.position.x, p[i][1] = (double)r.position.y, p[i][2] = (double)r.position.z;
	}
	for (i = 0; i < 3; i++) {
		double const d = p[0][i] + p[3][i] - p[1][i] - p[2][i];
		a[i] = p[1][i] - p[0][i], b[i] = p[2][i] - p[0][i];
		off += d * d, size += a[i] * a[i] + b[i] * b[i];
	}
	if (off > (QAWS_SCALAR_IS_FLOAT ? 1e-13 : 1e-30) * size)
		return;
	n[0] = a[1] * b[2] - a[2] * b[1], n[1] = a[2] * b[0] - a[0] * b[2], n[2] = a[0] * b[1] - a[1] * b[0];
	f->share = (f->area ? sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2])
		: (p[0][0] - f->o[0]) * n[0] + (p[0][1] - f->o[1]) * n[1] + (p[0][2] - f->o[2]) * n[2]) / (f->width * (v1 - v0));
	f->flat = 1;
}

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
		sum += d * (f->flat ? f->share * ((double)r.position.x - f->u0)
			: brep_strips(f, f->u0, (double)r.position.x, (double)r.position.y));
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

/* the share of a loop's whole curve, right to tol */
static double brep_flow_curve(brep_flow* f, qaws_curve const* g, double tol)
{
	unsigned int const spans = qaws_internal_curve_spans(NULL, g), per = spans < 8 ? (8 + spans - 1) / spans : 1;
	double* at = (double*)qaws_internal_malloc(qaws_internal_mul2(sizeof(double), (size_t)spans + 1));
	double sum = 0;
	unsigned int s, i;
	if (!at)
		return NAN;
	qaws_internal_curve_spans(at, g);
	for (s = 0; s < spans; s++)
		for (i = 0; i < per; i++) {
			double const w = (at[s + 1] - at[s]) / per, a = at[s] + w * i, part = brep_flow_part(f, g, a, w);
			sum += tol < HUGE_VAL ? brep_flow_fine(f, g, a, w, part, tol / (spans * per), 14) : part;
		}
	qaws_internal_free(at);
	return sum;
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
	unsigned int l, c, i;
	int outer = 0;
	if (!base)
		base = surface;
	ru = qaws_surface_get_u_range(base);
	rv = qaws_surface_get_v_range(base);
	u0 = (double)ru.min_value, u1 = (double)ru.max_value, v0 = (double)rv.min_value, v1 = (double)rv.max_value;
	/* what to be right to: a share of the surface's own area, times its size for a volume */
	f.base = base, f.o = o, f.u0 = u0, f.width = u1 - u0, f.area = 1;
	brep_find_knots(&f);
	brep_find_flat(&f, u1, v0, v1);
	tol = rel * brep_flow_part(&f, NULL, v0, v1 - v0);
	if (area != 1) {
		/* (its size, as seen from o) */
		double far = tol / rel;
		for (i = 0; i < 5 && area > 1; i++) {
			qaws_surface_eval_result r;
			double x[3];
			memset(&r, 0, sizeof(r));
			qaws_surface_evaluate(&r, base, (qaws_scalar)(i == 4 ? 0.5 * (u0 + u1) : i & 1 ? u1 : u0), (qaws_scalar)(i == 4 ? 0.5 * (v0 + v1) : i & 2 ? v1 : v0), QAWS_SURFACE_EVAL_POSITION);
			x[0] = (double)r.position.x - o[0], x[1] = (double)r.position.y - o[1], x[2] = (double)r.position.z - o[2];
			far = fmax(far, x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
		}
		tol *= pow(far, area == 0 ? 0.5 : area < 5 ? 1 : 1.5);
	}
	f.area = area;
	brep_find_flat(&f, u1, v0, v1);
	if (f.flat && !loops) {
		qaws_internal_free(f.knots);
		return f.share * f.width * (v1 - v0);
	}
	for (l = 0; l < loops; l++) {
		unsigned int count = 0;
		int out = 0;
		int const flat = f.flat;
		double sum = 0, turn, fine;
		qaws_curve const* const* curves = qaws_internal_trim_loop(&count, &out, surface, l);
		outer |= out;
		/* from the loop's own first u: closed, it sums to the same from any, and of a small face of a wide surface these are
		   small numbers */
		if (count) {
			qaws_eval_result_2d r;
			memset(&r, 0, sizeof(r));
			qaws_curve_evaluate_2d(&r, curves[0], qaws_curve_get_parameter_range(curves[0]).min_value, QAWS_EVAL_FLAG_POSITION);
			f.u0 = (double)r.position.x;
		}
		/* its (u, v) area, and by that how near its share has to be */
		f.turn = 0, f.flat = 1;
		for (c = 0; c < count; c++)
			brep_flow_curve(&f, curves[c], HUGE_VAL);
		turn = f.turn, f.flat = flat;
		fine = tol * fmin(fmax(fabs(turn) / (f.width * (v1 - v0)), 1e-6), 1);
		for (c = 0; c < count; c++)
			sum += brep_flow_curve(&f, curves[c], fine);
		total += (turn > 0) == (out != 0) ? sum : -sum;
	}
	f.u0 = u0;
	if (!outer) {
		double const w = (v1 - v0) / 8;
		for (i = 0; i < 8; i++)
			total += brep_flow_fine(&f, NULL, v0 + w * i, w, brep_flow_part(&f, NULL, v0 + w * i, w), tol / 8, 14);
	}
	qaws_internal_free(f.knots);
	return total;
}

double qaws_internal_brep_face_volume(qaws_brep_shell const* shell, qaws_brep_face_id face, double const* o)
{
	brep_face const* f = &shell->faces[face];
	double const v = f->surface ? brep_face_integral(f->surface, o, 0) / 3 : 0;
	return f->is_reversed ? -v : v;
}

/* which of the shell's regions a volume is of: one, or every solid one (QAWS_BREP_INVALID_ID) */
static int brep_counts(qaws_brep_shell const* shell, qaws_brep_region_id region, qaws_brep_region_id side)
{
	if (side == QAWS_BREP_INVALID_ID)
		return 0;
	return region == QAWS_BREP_INVALID_ID ? shell->regions[side] == QAWS_BREP_REGION_SOLID : side == region;
}

/* what: as brep_weight; about: summed about this place, NULL: a vertex */
static double brep_volume(qaws_brep_shell const* shell, qaws_brep_region_id region, int what, double const* about)
{
	double total = 0, o[3] = { 0, 0, 0 };
	unsigned int i;

	/* (about a vertex: far from the origin the shares would cancel) */
	if (shell->vertex_count) {
		o[0] = (double)shell->vertices[0].position.x;
		o[1] = (double)shell->vertices[0].position.y;
		o[2] = (double)shell->vertices[0].position.z;
	}
	if (about)
		memcpy(o, about, sizeof(o));
	for (i = 0; i < shell->face_count; i++)
		if (shell->faces[i].surface) {
			brep_face const* f = &shell->faces[i];
			/* what is counted behind the face less what is in front of it; a face without regions has what it bounds behind it */
			int const by = f->front == QAWS_BREP_INVALID_ID && f->back == QAWS_BREP_INVALID_ID ? region == QAWS_BREP_INVALID_ID
				: brep_counts(shell, region, f->back) - brep_counts(shell, region, f->front);
			if (by)
				total += by * (what ? (f->is_reversed ? -1 : 1) * brep_face_integral(f->surface, o, what) / (what < 5 ? 4 : 5) : qaws_internal_brep_face_volume(shell, i, o));
		}
	return total;
}

qaws_status qaws_brep_compute_volume(
	qaws_scalar* out_volume,
	qaws_brep_shell const* shell)
{
	if (!shell || !out_volume)
		return QAWS_STATUS_INVALID_ARGUMENT;
	*out_volume = (qaws_scalar)fabs(brep_volume(shell, QAWS_BREP_INVALID_ID, 0, NULL));
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_compute_region_volume(
	qaws_scalar* out_volume,
	qaws_brep_shell const* shell,
	qaws_brep_region_id id)
{
	if (!shell || !out_volume)
		return QAWS_STATUS_INVALID_ARGUMENT;
	if (id >= shell->region_count)
		return QAWS_STATUS_OUT_OF_RANGE;
	*out_volume = shell->regions[id] == QAWS_BREP_REGION_OUTSIDE ? (qaws_scalar)INFINITY : (qaws_scalar)brep_volume(shell, id, 0, NULL);
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_compute_moments(qaws_brep_moments* out_moments, qaws_brep_shell const* shell, qaws_brep_region_id id)
{
	double o[3] = { 0, 0, 0 }, c[3], v, sign;
	unsigned int i, k;
	if (!shell || !out_moments)
		return QAWS_STATUS_INVALID_ARGUMENT;
	memset(out_moments, 0, sizeof(*out_moments));
	if (id != QAWS_BREP_INVALID_ID && (id >= shell->region_count || shell->regions[id] == QAWS_BREP_REGION_OUTSIDE))
		return QAWS_STATUS_OUT_OF_RANGE;
	v = brep_volume(shell, id, 0, NULL);
	if (isnan(v))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	if (!(fabs(v) > 0))
		return QAWS_STATUS_DEGENERATE_CURVE;
	sign = v < 0 ? -1 : 1;
	/* (the middle twice: from the first one it is told to its own size, not to how far off the shell is) */
	for (i = 0; i < 2; i++) {
		if (!i && shell->vertex_count)
			o[0] = (double)shell->vertices[0].position.x, o[1] = (double)shell->vertices[0].position.y, o[2] = (double)shell->vertices[0].position.z;
		for (k = 0; k < 3; k++)
			c[k] = o[k] + brep_volume(shell, id, 2 + (int)k, o) / v;
		memcpy(o, c, sizeof(o));
	}
	out_moments->volume = (qaws_scalar)(sign * v);
	out_moments->centroid.x = (qaws_scalar)o[0], out_moments->centroid.y = (qaws_scalar)o[1], out_moments->centroid.z = (qaws_scalar)o[2];
	for (k = 0; k < 6; k++)
		out_moments->second[k] = (qaws_scalar)(sign * brep_volume(shell, id, 5 + (int)k, o));
	for (k = 0; k < 6; k++)
		if (isnan((double)out_moments->second[k]))
			return QAWS_STATUS_ALLOCATION_FAILURE;
	return QAWS_STATUS_OK;
}

qaws_status qaws_brep_compute_surface_area(
	qaws_scalar* out_area,
	qaws_brep_shell const* shell)
{
	double const o[3] = { 0, 0, 0 };
	double total = 0;
	unsigned int i;

	if (!shell || !out_area)
		return QAWS_STATUS_INVALID_ARGUMENT;
	for (i = 0; i < shell->face_count; i++)
		if (shell->faces[i].surface)
			total += brep_face_integral(shell->faces[i].surface, o, 1);
	if (isnan(total))
		return QAWS_STATUS_ALLOCATION_FAILURE;
	*out_area = (qaws_scalar)total;
	return QAWS_STATUS_OK;
}
