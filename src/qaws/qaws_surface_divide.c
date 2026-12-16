/*
 * A surface divided into a grid of points (qaws_surface_divide.h): parameters at given lengths along curves of constant u
 * or v, the lengths integrated by Gauss-Legendre over a fixed cutting of the curve and inverted by bisection.
 */

#include "qaws_platform.h"
#include "internal/qaws_internal_memory.h"
#include "qaws_surface_divide.h"
#include "qaws_surface.h"
#include <string.h>
#include <math.h>

#define SD_CELLS 256                    /* a curve's pieces, each integrated with 4 points */
#define SD_MOST (1u << 24)

/* the curve of constant v (along 0) or u (along 1) at `at` */
typedef struct sd_curve
{
	qaws_surface const* s;
	int along;
	double at, lo, hi;
} sd_curve;

static int sd_eval(sd_curve const* c, double t, double* x, double* speed)
{
	qaws_surface_eval_result r;
	double u = c->along ? c->at : t, v = c->along ? t : c->at;
	if (qaws_surface_evaluate(&r, c->s, (qaws_scalar)u, (qaws_scalar)v, QAWS_SURFACE_EVAL_POSITION | (c->along ? QAWS_SURFACE_EVAL_DV : QAWS_SURFACE_EVAL_DU))
		!= QAWS_STATUS_OK)
		return 0;
	if (x)
		x[0] = (double)r.position.x, x[1] = (double)r.position.y, x[2] = (double)r.position.z;
	if (speed)
	{
		qaws_vec3 d = c->along ? r.dv : r.du;
		*speed = sqrt((double)d.x * d.x + (double)d.y * d.y + (double)d.z * d.z);
	}
	return 1;
}

/* the length from a to b, 4 points */
static int sd_piece(sd_curve const* c, double a, double b, double* out)
{
	static double const x[4] = { -0.861136311594052575, -0.339981043584856265, 0.339981043584856265, 0.861136311594052575 },
		w[4] = { 0.347854845137453857, 0.652145154862546143, 0.652145154862546143, 0.347854845137453857 };
	double s = 0, v;
	int i;
	for (i = 0; i < 4; i++)
	{
		if (!sd_eval(c, (a + b) / 2 + x[i] * (b - a) / 2, NULL, &v))
			return 0;
		s += w[i] * v;
	}
	*out = s * (b - a) / 2;
	return 1;
}

/* the parameter a length (LENGTH) or a straight distance (CHORD) from t, toward hi (way 1) or lo (-1); 0: none before the end */
static int sd_next(sd_curve const* c, double const* table, int chord, double t, int way, double length, double* out)
{
	double h = (c->hi - c->lo) / SD_CELLS, a = t, b, left = length, p[3], q[3], d, x = 0;
	int k = (int)floor((t - c->lo) / h), i;
	k = k < 0 ? 0 : k >= SD_CELLS ? SD_CELLS - 1 : k;
	if (way > 0 && t >= c->lo + (k + 1) * h)
		k++;
	if (way < 0 && t <= c->lo + k * h)
		k--;
	if (chord && !sd_eval(c, t, p, NULL))
		return 0;
	/* (the piece the target is in: [a, b], a nearer t) */
	for (;; k += way, a = b)
	{
		if (k < 0 || k >= SD_CELLS)
			return 0;
		b = c->lo + (k + (way > 0)) * h;
		if (chord)
		{
			if (!sd_eval(c, b, q, NULL))
				return 0;
			d = sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2]));
			if (d >= length)
				break;
		}
		else
		{
			if (a == t ? !sd_piece(c, way > 0 ? a : b, way > 0 ? b : a, &d) : (d = table[k + 1] - table[k], 0))
				return 0;
			if (d >= left)
				break;
			left -= d;
		}
	}
	for (i = 0; i < 60; i++)
	{
		x = (a + b) / 2;
		if (chord)
		{
			if (!sd_eval(c, x, q, NULL))
				return 0;
			d = sqrt((q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) + (q[2] - p[2]) * (q[2] - p[2])) - length;
		}
		else
		{
			if (!sd_piece(c, way > 0 ? a : x, way > 0 ? x : a, &d))
				return 0;
			d -= left;
			if (d < 0)
				left = -d;              /* (a moves up to x: what is left from there) */
		}
		if (d < 0)
			a = x;
		else
			b = x;
	}
	*out = x;
	return 1;
}

/* the marks from `from` both ways, increasing: out (NULL to count), how many; 0 on a failed evaluation */
static unsigned int sd_marks(double* out, sd_curve const* c, int chord, double from, double length, unsigned int* below)
{
	double table[SD_CELLS + 1], h = (c->hi - c->lo) / SD_CELLS, t, d;
	unsigned int n = 1, down = 0, i;
	int way;
	for (table[0] = 0, i = 0; !chord && i < SD_CELLS; i++)
	{
		if (!sd_piece(c, c->lo + i * h, c->lo + (i + 1) * h, &d))
			return 0;
		table[i + 1] = table[i] + d;
	}
	for (t = from; n <= SD_MOST && sd_next(c, table, chord, t, -1, length, &t); n++)
		down++;
	if (out)
		for (out[down] = from, t = from, i = down; i-- > 0;)
			sd_next(c, table, chord, t, -1, length, &t), out[i] = t;
	for (way = 1, t = from; n <= SD_MOST && sd_next(c, table, chord, t, way, length, &t); n++)
		if (out)
			out[n] = t;
	if (below)
		*below = down;
	return n;
}

qaws_status qaws_surface_divide(qaws_surface_divide_point* out, unsigned int* out_nu, unsigned int* out_nv, qaws_surface const* s,
	qaws_surface_divide_desc const* d, unsigned int capacity)
{
	qaws_range ru, rv;
	sd_curve cu, cv;
	double *u = NULL, *v = NULL, *col = NULL, ref[2];
	unsigned int nu = 0, nv = 0, i, j, below = 0, above = 0;
	int walked, chord;
	qaws_status st = QAWS_STATUS_INVALID_ARGUMENT;
	if (!s || !d || !out_nu || !out_nv || (!out && capacity) || (unsigned int)d->mode > QAWS_SURFACE_DIVIDE_DISTANCE)
		return st;
	ru = qaws_surface_get_u_range(s), rv = qaws_surface_get_v_range(s);
	ref[0] = d->reference ? (double)d->reference->x : (double)ru.min_value, ref[1] = d->reference ? (double)d->reference->y : (double)rv.min_value;
	if (!(ref[0] >= ru.min_value && ref[0] <= ru.max_value && ref[1] >= rv.min_value && ref[1] <= rv.max_value) || !(ru.max_value > ru.min_value)
		|| !(rv.max_value > rv.min_value))
		return st;
	walked = d->mode == QAWS_SURFACE_DIVIDE_DISTANCE, chord = d->mode == QAWS_SURFACE_DIVIDE_CHORD;
	cu.s = cv.s = s, cu.along = 0, cu.at = ref[1], cu.lo = (double)ru.min_value, cu.hi = (double)ru.max_value;
	cv.along = 1, cv.at = ref[0], cv.lo = (double)rv.min_value, cv.hi = (double)rv.max_value;
	if (d->mode == QAWS_SURFACE_DIVIDE_COUNT || d->mode == QAWS_SURFACE_DIVIDE_PARAMETERS)
	{
		int given = d->mode == QAWS_SURFACE_DIVIDE_PARAMETERS;
		if (!d->u_count || !d->v_count || d->u_count >= SD_MOST || d->v_count >= SD_MOST
			|| (given && (!d->u_parameters || !d->v_parameters || d->u_count < 2 || d->v_count < 2)))
			return st;
		nu = d->u_count + !given, nv = d->v_count + !given;
	}
	else
	{
		if (!(d->u_length > 0 && d->v_length > 0 && isfinite(d->u_length) && isfinite(d->v_length)))
			return st;
		nu = sd_marks(NULL, &cu, chord, ref[0], (double)d->u_length, NULL), nv = walked ? 1 : sd_marks(NULL, &cv, chord, ref[1], (double)d->v_length, NULL);
		if (!nu || !nv)
			return QAWS_STATUS_NUMERICAL_FAILURE;
	}
	if (nu > SD_MOST || nv > SD_MOST || (size_t)nu * nv > SD_MOST)
		return st;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	u = (double*)qaws_internal_malloc(sizeof(double) * nu), v = (double*)qaws_internal_malloc(sizeof(double) * (walked ? 1 : nv));
	if (!u || !v)
		goto done;
	st = QAWS_STATUS_INVALID_ARGUMENT;
	if (d->mode == QAWS_SURFACE_DIVIDE_COUNT)
	{
		for (i = 0; i < nu; i++)
			u[i] = i + 1 == nu ? cu.hi : cu.lo + (cu.hi - cu.lo) * i / (nu - 1);
		for (j = 0; j < nv; j++)
			v[j] = j + 1 == nv ? cv.hi : cv.lo + (cv.hi - cv.lo) * j / (nv - 1);
	}
	else if (d->mode == QAWS_SURFACE_DIVIDE_PARAMETERS)
	{
		for (i = 0; i < nu; i++)
			if (u[i] = (double)d->u_parameters[i], !(u[i] >= cu.lo && u[i] <= cu.hi && (!i || u[i] > u[i - 1])))
				goto done;
		for (j = 0; j < nv; j++)
			if (v[j] = (double)d->v_parameters[j], !(v[j] >= cv.lo && v[j] <= cv.hi && (!j || v[j] > v[j - 1])))
				goto done;
	}
	else
	{
		sd_marks(u, &cu, chord, ref[0], (double)d->u_length, NULL);
		if (!walked)
			sd_marks(v, &cv, chord, ref[1], (double)d->v_length, NULL);
	}
	if (walked)
	{
		/* each column as far below and above the reference's row as the shortest goes */
		for (i = 0; i < nu; i++)
		{
			unsigned int lo, n;
			cv.at = u[i], n = sd_marks(NULL, &cv, 0, ref[1], (double)d->v_length, &lo);
			if (!n)
			{
				st = QAWS_STATUS_NUMERICAL_FAILURE;
				goto done;
			}
			below = i && below < lo ? below : lo, above = i && above < n - 1 - lo ? above : n - 1 - lo;
		}
		nv = below + above + 1;
		if ((size_t)nu * nv > SD_MOST)
			goto done;
	}
	*out_nu = nu, *out_nv = nv, st = QAWS_STATUS_BUFFER_TOO_SMALL;
	if ((size_t)nu * nv > capacity)
		goto done;
	st = QAWS_STATUS_ALLOCATION_FAILURE;
	col = (double*)qaws_internal_malloc(sizeof(double) * (SD_CELLS + 1 + (size_t)nv) * 2);
	if (!col)
		goto done;
	for (st = QAWS_STATUS_OK, i = 0; i < nu && st == QAWS_STATUS_OK; i++)
	{
		double const* at = v;
		if (walked)
		{
			/* (the column's own marks; it has at least `below` under the reference) */
			double table[SD_CELLS + 1], h = (cv.hi - cv.lo) / SD_CELLS, t, piece;
			unsigned int k;
			for (cv.at = u[i], table[0] = 0, k = 0; k < SD_CELLS; k++)
				sd_piece(&cv, cv.lo + k * h, cv.lo + (k + 1) * h, &piece), table[k + 1] = table[k] + piece;
			for (col[below] = t = ref[1], k = below; k-- > 0;)
				sd_next(&cv, table, 0, t, -1, (double)d->v_length, &t), col[k] = t;
			for (t = ref[1], k = below + 1; k < nv; k++)
				sd_next(&cv, table, 0, t, 1, (double)d->v_length, &t), col[k] = t;
			at = col;
		}
		for (j = 0; j < nv; j++)
		{
			qaws_surface_eval_result r;
			qaws_surface_divide_point* p = out + (size_t)i * nv + j;
			st = qaws_surface_evaluate(&r, s, (qaws_scalar)u[i], (qaws_scalar)at[j], QAWS_SURFACE_EVAL_POSITION);
			if (st != QAWS_STATUS_OK)
				break;
			p->uv.x = (qaws_scalar)u[i], p->uv.y = (qaws_scalar)at[j], p->position = r.position;
		}
	}
done:
	qaws_internal_free(u), qaws_internal_free(v), qaws_internal_free(col);
	return st;
}
