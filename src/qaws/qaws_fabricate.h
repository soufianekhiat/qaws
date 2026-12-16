#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_FABRICATE_H_F32
#define QAWS_FABRICATE_H_F32
#define QAWS_FABRICATE_H_BODY
#endif
#else
#ifndef QAWS_FABRICATE_H_F64
#define QAWS_FABRICATE_H_F64
#define QAWS_FABRICATE_H_BODY
#endif
#endif
#ifdef QAWS_FABRICATE_H_BODY
#undef QAWS_FABRICATE_H_BODY
#define QAWS_FABRICATE_H

#include "qaws_types.h"
#include "qaws_status.h"
#include "qaws_path.h"
#include "qaws_clip.h"
#include "qaws_progress.h"

/*
 * Parts cut from flat sheets: slits that let crossing panels slide into each other, and parts laid out on sheets with
 * little waste.
 *
 * Thread-safe on immutable curves.
 */

/* ------------------------------------------------------------------------ */
/*  Slits                                                                   */
/* ------------------------------------------------------------------------ */

/* A flat panel in space: a region in its own plane, the point (x, y) at origin + x x_axis + y y_axis, the sheet half its
   thickness to each side. The axes are made unit and square to each other (y_axis gives way). */
typedef struct qaws_panel
{
	qaws_path_2d const* paths;      /* closed */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	qaws_vec3 origin, x_axis, y_axis;
	qaws_scalar thickness;
} qaws_panel;

typedef struct qaws_slit_desc
{
	qaws_vec3 direction;            /* of two crossing panels the first has its slit open this way along their line, the second
	                                   against it; 0, or square to the line: z, else y, else x */
	qaws_scalar clearance;          /* added to every slit's width */
	qaws_scalar gap;                /* added to every two slits' depths, half each */
	qaws_scalar min_length;         /* shorter crossings get no slit, and stay in each other's way; 0: all get one */
} qaws_slit_desc;

typedef struct qaws_slit_report
{
	unsigned int joints;            /* stretches where two panels cross */
	unsigned int blocked;           /* pairs of panels in each other's way when slid together: see below */
	unsigned int cut_apart;         /* panels in more pieces than before */
} qaws_slit_report;

/*
 * Slits where panels cross (Grasshopper's Region Slits; its Box Slits with the boxes' mid planes): along each stretch
 * of two panels' common line inside both, each gets a slit over half of it, open to its own border, so they slide
 * together half way. A slit is as wide as the other sheet, wider where they cross aslant ((t_other + t_own |cos a|) /
 * sin a), and ends square; a stretch is where the regions reach into that width, not only their middle lines, so no two
 * sheets are left in the same place. Two slits meet half way, or where each leaves its panel whole: past a waist or a
 * fork beside the line; where both have one at the same place, one of them loses a limb there, which its result then
 * has as a piece of its own. Where one stretch of a panel meets several of the other, one slit across them all does.
 * out_panels: panel_count results, each panel's region less its slits (curves kept exactly where not cut) and less
 * scraps so cut loose (under a hundredth of the thickness squared), the caller's to destroy, all NULL on failure.
 * Parallel panels do not cross.
 * The second panel slides in against direction if nothing of it is then under anything of the first. Where the line
 * leaves a panel and enters it again (an arm over a leg, a ring) that can fail, and the pair counts as blocked, joint
 * or not: try another direction, or cut such panels in two. With none blocked, two families of parallel panels go
 * together one by one.
 * Panels about an axis through flat rings have no one direction that leads outward for all: cut each half of them in a
 * call of its own, with opposite directions, the rings of the first call's results going into the second.
 * report and desc may be NULL. INVALID_ARGUMENT for a missing argument, axes that are 0 or parallel, a thickness not
 * positive, a value negative or not finite.
 */
qaws_status qaws_panels_cut_slits(qaws_clip_result** out_panels, qaws_slit_report* report, qaws_panel const* panels, unsigned int panel_count,
	qaws_slit_desc const* desc);

/* ------------------------------------------------------------------------ */
/*  Nesting                                                                 */
/* ------------------------------------------------------------------------ */

#define QAWS_NEST_NONE 0xFFFFFFFFu

/* A part or a sheet: a region (a sheet may be any shape, with holes for what is used up) and how many of it */
typedef struct qaws_nest_shape
{
	qaws_path_2d const* paths;      /* closed */
	unsigned int path_count;
	qaws_fill_rule fill_rule;
	unsigned int count;             /* 0: 1 */
} qaws_nest_shape;

typedef struct qaws_nest_desc
{
	qaws_scalar spacing;            /* kept between parts */
	qaws_scalar margin;             /* kept to the sheet's border */
	unsigned int turns;             /* each part tried at this many equal turns: 0 or 1 as given, 2 either way along a grain,
	                                   at most 360 */
	unsigned int iterations;        /* more orders tried, the best kept; 0: only the largest part first */
	unsigned int seed;              /* for those orders */
	qaws_scalar tolerance;          /* how far outlines may be simplified, curves flattened; 0: 1e-4 of the largest sheet. Parts so
	                                   simplified are kept apart by as much more: larger is faster, not tighter */
	qaws_progress progress;         /* one stage, "parts": done of every order's parts */
} qaws_nest_desc;

/* a part's point p goes to R(angle) p + offset on its sheet */
typedef struct qaws_nest_placement
{
	unsigned int part, sheet;       /* the shape; the sheet, counted through every sheet's copies (QAWS_NEST_NONE: no room) */
	qaws_scalar angle;              /* radians */
	qaws_vec2 offset;
} qaws_nest_placement;

typedef struct qaws_nest_report
{
	unsigned int placed, unplaced, sheets_used;
	qaws_scalar height;             /* how high above the last used sheet's lowest point its parts reach */
	qaws_scalar used;               /* the placed parts' area over the used sheets' */
} qaws_nest_report;

/*
 * Parts laid out on sheets: each part, the largest first, goes where it leaves its sheet's parts lowest, then lowest
 * itself, then leftmost, of all the places where it overlaps none. Those are what is left when its no-fit polygons
 * (Minkowski sums) with the parts laid, and with what the sheet is not, are taken off by one exact integer Boolean: so
 * parts go into each other's notches and holes, and may fill a sheet with nothing to spare. A part that fits no sheet in
 * use opens the next. The order is a rule of thumb, not an optimum; iterations try others by swaps. Parts of several
 * pieces move as one.
 * Parts, and parts and border, come at most 1e-7 of the largest sheet's side (2e-6 in float) nearer than spacing and
 * margin ask, overlapping by that much when they ask for 0.
 * out_placements: one per copy of each part, in the parts' order (the sum of their counts). report and desc may be NULL.
 * INVALID_ARGUMENT for a missing argument, a region with no area, a value negative or not finite; CANCELLED.
 */
qaws_status qaws_nest_2d(qaws_nest_placement* out_placements, qaws_nest_report* report, qaws_nest_shape const* parts,
	qaws_nest_shape const* sheets, unsigned int part_count, unsigned int sheet_count, qaws_nest_desc const* desc);

#endif /* QAWS_FABRICATE_H */
