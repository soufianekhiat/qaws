# Outlines: closed shapes from curves, placed, united, thickened, thinned, skeletonized, stroked and covered

qaws processes curves and shapes, never fonts. Nothing here reads a font file, shapes text, or knows a glyph table.
The caller hands in curves (lines, quadratic and cubic Beziers, any qaws curve) and, to lay shapes out, placements
(which shape, where, at what scale and turn, or where along a guide curve). A text shaper (kb_text_shape, HarfBuzz)
gives glyph ids and positions; the caller looks up each glyph's curves and passes them as shapes. Everything below
works on any 2D outline: logos, icons, cut paths, glyphs.

## What exists already
- Paths and regions with fill rules (`qaws_path.h`), curved Booleans with exact pieces (`qaws_clip.h`,
  `qaws_clip_engine.h`), offsets of curved paths with joins, ends and cusp handling after Levien and Uguray
  (`qaws_offset.h`), skeletons and roofs (`qaws_skeleton.h`), triangulation (`qaws_triangulate.h`), winding and
  point location.
- What is missing is the glue for loose input (curves that do not quite join), placement along lines and guide
  curves, thickening that is not uniform (separate x and y, the emboldening type rasterizers use), thinning that
  keeps strokes from vanishing, a centerline (medial axis of a curved shape, pruned), a stroker for open paths with
  caps, joins, dashes and variable width, and coverage evaluation with band acceleration (the Slug method).

## The hard cases
Two families of shapes break naive code and are the test corpus from the start:
- **Hairlines**: strokes thinner than a hundredth of the em, serifs that taper to nothing, tangent contours, two
  sides of a stroke closer than the clip tolerance. Thinning must not tear them, unions must not fuse their sides,
  skeletons must not shatter them into spurs.
- **Heavy and decorative shapes**: hundreds of small overlapping contours per shape (wet paint, microbes, glitch
  and distressed display faces), contours that overlap on purpose (variable outlines keep overlaps), coincident and
  near-coincident edges between neighbouring pieces, tiny holes. Unions must be fast and must give one clean region.

The corpus is generated in the tests (seeded), not read from files: hairline letters built from offset curves of
width down to 1e-4, blobs of 200 to 2,000 random small contours, outlines overlapping themselves, rings with
coincident edges, near-tangent circles.

## Fonts as the stress test
Lettering is the hardest everyday input for qaws's 2D algorithms, so this work is first a stress test of them: the
curved Booleans (`qaws_clip`), offsets (`qaws_offset`), skeletons, triangulation and point location all run on outlines
with thousands of curves, hairlines below the clip tolerance, heavy overlaps, and cusps (thickening a tight serif or
stroking a sharply curved path makes the offset turn back). What breaks there is fixed in those algorithms, not
worked around in the outline layer. The first found: the float union of 300 overlapping curved contours loses about
1.4% of the area, and float's default clip tolerance (1e-4 of the extent) is a hairline's width.

Besides the generated shapes, the tests take a corpus of outlines extracted once from open fonts (SIL OFL: a hairline
face, a heavy display face with many small overlapping contours, a variable face with overlaps kept) and stored as
curve data under `tests/data/outlines/` (control points, no font file and no font code in qaws).

## Comparisons
Each step is measured against a reference method, ported as plain C into the test harness (not into the library):
- **Coverage against Slug** (Lengyel, JCGT 2017; reference shaders MIT, the patent dedicated to the public domain in
  2026): its per-pixel coverage from horizontal and vertical rays with root classification, against qaws's exact
  area coverage on the same outlines and pixel grids. Reported: largest and mean coverage difference, and where Slug's
  known weak spots (curve ends on a band edge, near-tangent rays) show.
- **Strokes against Rougier** (Shader-Based Antialiased, Dashed, Stroked Polylines, JCGT 2013): distance-field
  coverage of polylines with caps, joins and dashes, against the exact coverage of qaws's stroke outline.
- **Cusps against the exact stroke**: where the offset turns back (1 + d k < 0), the stroke's true boundary is the
  set of points at distance d (the evolute bounds it), as Levien and Uguray (2024) and Kilgard's polar stroking (2020)
  treat it. qaws's stroke and thickening are checked against a dense distance test to the source curve (Hausdorff
  distance of the outline to the true boundary), on cubics with a real cusp, tight curvature and inflections.

## Steps
1. **Closing.** `qaws_outline_close`: loose curves into closed paths. Pieces join end to start within a tolerance
   (ends snapped to their mean), whichever order and direction they come in; a gap past the tolerance but within
   `max_gap` closes by a line; zero-length pieces drop; chains that cannot close are reported, not invented.
   Output: closed paths, each with its orientation, and a report.
2. **Normalizing** needs no new call: `qaws_clip` with `QAWS_CLIP_UNION` and the shape's fill rule (nonzero for
   most outlines) already gives one simple region (no overlaps, outer paths counter-clockwise, holes clockwise,
   nesting known). The tests run it on the hard corpus.
3. **Placing.** `qaws_outline_place`: shapes and placements (translation, scale, turn; or a guide curve with an arc
   length and a normal offset, each shape either carried rigidly on the guide's frame or bent along it, x along arc
   length and y along the normal) into one region (a `qaws_clip_result`), united as in step 2.
4. **Thickening and thinning.** `qaws_outline_embolden`: the region grown by dx across and dy up (separately, as
   rasterizers embolden), joins and miter limit as `qaws_offset`; negative values thin. Thinning can keep strokes:
   a part that would vanish is held at a minimum width taken from its centerline (step 5), and the report counts
   them.
5. **Skeleton.** `qaws_outline_centerline`: the medial axis of a curved region (curves equidistant from two
   boundary pieces), each point with its radius, pruned by a feature size so serifs and corners do not grow spurs;
   output open and closed curves with their radius as a function along them (for single-stroke writing and for
   variable-width strokes).
6. **Stroking.** `qaws_outline_stroke`: open and closed paths into the outline of their stroke: width constant or
   along the path, caps (butt, square, round), joins (bevel, miter with limit, round), dashes with an offset; offset
   curves by Euler spirals within a tolerance (Levien and Uguray 2024), cusps and evolutes as `qaws_offset` does,
   the result united with the nonzero rule. Centerlines from step 5 stroked back give single-stroke text.
7. **Coverage.** `qaws_outline_bands`: a region converted to quadratics within a tolerance (cubics split), its
   curves sorted into horizontal and vertical bands (counts chosen to minimize the largest band), and coverage at a
   point or over a pixel by Lengyel's root classification (the Slug method), with an exact area coverage by Green's
   theorem as the reference. The band data is laid out flat so a shader can read it as it is.

## Rules
- Names say what is done to a shape (`outline`), never `font` or `glyph`.
- Every step has a test on the hard corpus and a picture in `working_dir/shots/`.
- Tolerances are explicit in each desc with defaults relative to the shape's size; reports give what was snapped,
  closed, dropped or held.
