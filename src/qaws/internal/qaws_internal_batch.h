#ifndef QAWS_INTERNAL_BATCH_H
#define QAWS_INTERNAL_BATCH_H

#include "../qaws_curve_batch.h"
#include "../qaws_surface_batch.h"
#include "qaws_internal_flatten.h"
#include "qaws_internal_broadphase.h"
#include "../qaws_surface_trim.h"

/* Prepared sets, shared by the curve and the surface batches. */

struct qaws_curve_set
{
	qaws_curve_batch_desc desc;     /* curves and families owned by the set */
	unsigned int dim;
	qaws_flat_seg* segs;
	unsigned int nseg;
	unsigned int* seg_count;
	qaws_scalar flat, ext, pos_tol;
};

/* a stretch of a trim curve on its surface */
typedef struct qaws_trim_piece
{
	qaws_curve const* curve;
	qaws_scalar t0, t1;
	qaws_scalar p[2][3];        /* its ends */
	int in[2];                  /* are they in the surface's domain? */
	qaws_scalar lo[3], hi[3];   /* its box, inflated as a patch's */
	unsigned int owner;         /* surface index */
} qaws_trim_piece;

struct qaws_surface_set
{
	qaws_surface_batch_desc desc;   /* surfaces and families owned by the set */
	qaws_flat_patch* patches;
	unsigned int npatch;
	qaws_bp_grid* grid;             /* over the patches, then the trim pieces (NULL: none) */
	/* with desc.trims: a query per surface (NULL for one not trimmed), the trim curves, and per patch which corners are kept (bit i) */
	qaws_trim_query** trims;
	qaws_trim_piece* pieces;
	unsigned int npiece;
	unsigned char* kept;
	qaws_scalar flat, ext;
};

#endif /* QAWS_INTERNAL_BATCH_H */
