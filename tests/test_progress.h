/* A qaws_progress for the tests: cancel at a chosen poll, and every report checked against qaws_progress.h's
   contract (done never back within a stage of an iteration, total not below it, a stage ended (done == total) before
   the next starts, the stages in order within an iteration, the iterations rising). */

#ifndef TEST_PROGRESS_H
#define TEST_PROGRESS_H

#include "qaws_status.h"
#include "qaws_progress.h"
#include <string.h>

typedef struct tp_log
{
	int polls, cancel_at;                 /* the polls so far; cancel at that one (0: never) */
	unsigned int reports, bad, stage, iteration, stage_count;
	unsigned long long done, total;
	int open;                             /* a stage started, its end not yet seen */
} tp_log;

static int tp_cancel(void* u)
{
	tp_log* g = (tp_log*)u;
	return ++g->polls >= g->cancel_at && g->cancel_at;
}

static void tp_report(qaws_progress_report const* r, void* u)
{
	tp_log* g = (tp_log*)u;
	int const same = g->reports && r->iteration == g->iteration && r->stage_index == g->stage;
	g->bad += r->stage_index >= r->stage_count || r->total < r->done || (r->max_iterations && r->iteration >= r->max_iterations) ||
		!r->stage || (g->reports && r->stage_count != g->stage_count);
	g->bad += same && r->done < g->done;
	g->bad += g->reports && !same && (g->open || r->iteration < g->iteration || (r->iteration == g->iteration && r->stage_index < g->stage));
	g->open = !(same && r->done == r->total);
	g->stage = r->stage_index;
	g->iteration = r->iteration;
	g->stage_count = r->stage_count;
	g->done = r->done;
	g->total = r->total;
	g->reports++;
}

/* p reporting into g (zeroed), cancelling at poll cancel_at (0: never) */
static void tp_attach(qaws_progress* p, tp_log* g, int cancel_at)
{
	memset(g, 0, sizeof *g);
	g->cancel_at = cancel_at;
	memset(p, 0, sizeof *p);
	p->cancel = tp_cancel;
	p->report = tp_report;
	p->user_data = g;
}

/* A call under test: run with progress p, its outputs freed; a cancelled run that left an output returns
   QAWS_STATUS_INTERNAL_ERROR instead of QAWS_STATUS_CANCELLED. */
typedef qaws_status (*tp_call)(void* user, qaws_progress const* p);

typedef struct tp_sweep_result
{
	qaws_status status;                   /* the run with reports */
	unsigned int reports, bad, stage;     /* its reports, those out of order, its last stage */
	int open, polls;                      /* its last stage left open; its polls */
	int cancelled;                        /* of the 4 runs cancelled at polls 1, polls / 4, polls / 2 and polls: those that
	                                         gave QAWS_STATUS_CANCELLED */
} tp_sweep_result;

/* fn run once with reports checked, then cancelled at fractions of its polls */
static inline void tp_sweep(tp_sweep_result* r, tp_call fn, void* user)
{
	tp_log g;
	qaws_progress p;
	int at[4], q;
	tp_attach(&p, &g, 0);
	r->status = fn(user, &p);
	r->reports = g.reports;
	r->bad = g.bad;
	r->stage = g.stage;
	r->open = g.open;
	r->polls = g.polls;
	r->cancelled = 0;
	at[0] = 1; at[1] = r->polls / 4; at[2] = r->polls / 2; at[3] = r->polls;
	for (q = 0; q < 4; q++)
	{
		tp_attach(&p, &g, at[q] > 0 ? at[q] : 1);
		r->cancelled += fn(user, &p) == QAWS_STATUS_CANCELLED;
	}
}

#endif
