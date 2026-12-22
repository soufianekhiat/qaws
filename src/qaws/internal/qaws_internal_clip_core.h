/* qaws_internal_clip_core.h: the clip engine's types and constants, shared by qaws_clip.c (results, output)
   and qaws_clip_engine.c (execution) */
#ifndef QAWS_INTERNAL_CLIP_CORE_H
#define QAWS_INTERNAL_CLIP_CORE_H

#include "../qaws_clip.h"
#include "../qaws_platform.h"
#include "qaws_internal_memory.h"

#if QAWS_SCALAR_IS_FLOAT
#define CL_TOL_REL 1e-4
#define CL_AREA_REL 1e-6
#define CL_ANG_TIE 5e-3     /* tangent angles this close are a tie: a tangent contact's noise, the root of 2e-5 */
#define CL_TANGENT_SIN 1e-2 /* hits this tangent may lie a tangent contact's reach off */
#define CL_SIDE_STEP 1e-3   /* a span's own derivative is read this far off its boundary */
#define CL_STILL_REL 1e-3    /* a derivative this small over an edge, in its lengths, has no sure direction */
#define CL_PROBE_REL 0.25   /* tie probes this far along the shorter edge: bending beats rounding */
#else
#define CL_TOL_REL 6.4e-9
#define CL_AREA_REL 1e-12
#define CL_ANG_TIE 1e-5     /* a tangent contact's angles carry the square root of the hits' 1e-10 */
#define CL_TANGENT_SIN 1e-3
#define CL_SIDE_STEP 1e-7
#define CL_STILL_REL 1e-7
#define CL_PROBE_REL 1e-2
#endif

#define CL_ANG_NEAR 1e-2    /* curves this near in direction may cross again within the tolerance of their vertex: they
                               are told apart where they are clear of it */
#define CL_PI 3.14159265358979323846
#define CL_NONE QAWS_CLIP_NONE_INDEX

/* ======================================================================== */
/*  Data                                                                    */
/* ======================================================================== */

typedef struct cl_src
{
	qaws_curve const* c;
	unsigned int operand, path, curve;   /* operand 0 subject, 1 clip, 2 open subject, 3 cut (cl_run's faces) */
	double base, scale;                  /* input curve parameter = base + scale t */
} cl_src;

typedef struct cl_point
{
	double p[2];
	unsigned int sa, sb;                 /* sources (sb CL_NONE: one) */
	double ta, tb;
	unsigned int parent;                 /* union-find */
} cl_point;

typedef struct cl_vertex
{
	double p[2];
	unsigned int sa, sb;
	double ta, tb;
	unsigned int first, count;           /* outgoing half-edges, CCW (into vout) */
} cl_vertex;

typedef struct cl_edge
{
	unsigned int src;
	double t0, t1;                       /* along src, t0 < t1 */
	unsigned int v0, v1;
	int ds, dc;                          /* winding steps across it, right to left of t0 -> t1 */
	int alive;
} cl_edge;

typedef struct cl_half
{
	double ang;                          /* tangent angle leaving the origin */
	double dir[2];
	double len;                          /* chord length of the edge */
	double area;                         /* integral of x dy along it (NAN until computed) */
	unsigned int next, face, pos;
	int out, seen;
} cl_half;

struct qaws_clip_result
{
	qaws_curve** curves;                 /* owned */
	unsigned int curve_count, curve_cap;
	qaws_curve const** views;            /* curves as const for path views */
	struct cl_out_path
	{
		unsigned int first, count;       /* into curves */
		unsigned int vfirst, vcount;     /* into vertices */
		unsigned int parent, depth;
		int hole;
	} *paths, *open_paths;
	unsigned int path_count, path_cap, open_count, open_cap;
	qaws_clip_vertex* vertices;
	unsigned int vertex_count, vertex_cap;
};

typedef struct cl_ctx
{
	qaws_clip_desc const* d;
	cl_src* src;
	unsigned int nsrc, capsrc;
	qaws_curve** temp;                   /* lines we made (polyline segments, closing lines) */
	unsigned int ntemp, captemp;
	cl_point* pts;
	unsigned int npts, cappts;
	cl_vertex* v;
	unsigned int nv;
	cl_edge* e;
	unsigned int ne, cape;
	cl_edge* oe;                         /* open-subject edges */
	unsigned int noe, capoe;
	cl_half* h;
	unsigned int* vout;
	unsigned int* face_of_cycle;
	double tol, ext;
	qaws_clip_result* r;
} cl_ctx;

#define CL_GROW(ptr, n, cap, type) \
	do { if ((n) >= 0x7FFFFFFFu) { return QAWS_STATUS_ALLOCATION_FAILURE; } /* doubling the capacity stays in unsigned int */ \
		if ((n) == (cap)) { unsigned int nc_ = (cap) ? 2 * (cap) : 64; type* np_ = (type*)qaws_internal_realloc((ptr), qaws_internal_mul2(sizeof(type), nc_)); \
		if (!np_) { return QAWS_STATUS_ALLOCATION_FAILURE; } (ptr) = np_; (cap) = nc_; } } while (0)

/* a piece of a source as an output curve: (src, ta -> tb), ends on vertices */
typedef struct cl_piece
{
	unsigned int src;
	double ta, tb;
	unsigned int va, vb;
	unsigned int h;                      /* the half-edge (closed loops) */
	double area;                         /* its integral of x dy */
} cl_piece;

#endif /* QAWS_INTERNAL_CLIP_CORE_H */
