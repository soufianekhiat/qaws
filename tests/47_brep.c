/*
 * Test 47: B-rep (Boundary Representation) shell
 *
 * Tests B-rep topology creation, adjacency queries, validation,
 * volume and area computation; loops, walls between solids, regions.
 */

#include "test_common.h"
#include "qaws_brep.h"
#include "qaws_surface_bilinear.h"
#include "qaws_surface.h"
#include "qaws_surface_primitive.h"

static void test_brep_box(void)
{
	/* Build a box B-rep from 6 bilinear faces.
	   Should form a valid closed manifold shell. */
	qaws_brep_shell* shell = NULL;
	qaws_status status;
	qaws_brep_vertex_id vids[8];
	qaws_brep_edge_id eids[12];
	qaws_brep_face_id fids[6];
	qaws_surface* faces[6] = {NULL};
	unsigned int val_flags = 0;
	int chi = 0;
	unsigned int i;

	printf("  test_brep_box...\n");

	/* Box vertices (unit cube offset from origin to avoid degenerate faces):
	   Cube from (0.5, 0.5, 0.5) to (1.5, 1.5, 1.5), volume = 1.0 */
	qaws_vec3 positions[8] = {
		{(qaws_scalar)0.5,(qaws_scalar)0.5,(qaws_scalar)0.5},
		{(qaws_scalar)1.5,(qaws_scalar)0.5,(qaws_scalar)0.5},
		{(qaws_scalar)1.5,(qaws_scalar)1.5,(qaws_scalar)0.5},
		{(qaws_scalar)0.5,(qaws_scalar)1.5,(qaws_scalar)0.5},
		{(qaws_scalar)0.5,(qaws_scalar)0.5,(qaws_scalar)1.5},
		{(qaws_scalar)1.5,(qaws_scalar)0.5,(qaws_scalar)1.5},
		{(qaws_scalar)1.5,(qaws_scalar)1.5,(qaws_scalar)1.5},
		{(qaws_scalar)0.5,(qaws_scalar)1.5,(qaws_scalar)1.5}
	};

	status = qaws_brep_create(&shell);
	TEST_ASSERT_STATUS(status);
	TEST_ASSERT(shell != NULL, "shell created");

	/* Add vertices */
	for (i = 0; i < 8; i++)
	{
		status = qaws_brep_add_vertex(&vids[i], shell, positions[i]);
		TEST_ASSERT_STATUS(status);
	}
	TEST_ASSERT(qaws_brep_get_vertex_count(shell) == 8, "8 vertices");

	/* Add edges (12 edges of a cube) */
	{
		qaws_brep_edge_desc edesc;
		/* Bottom face edges */
		edesc.curve_3d = NULL;
		edesc.v_start = 0; edesc.v_end = 1; qaws_brep_add_edge(&eids[0], shell, &edesc);
		edesc.v_start = 1; edesc.v_end = 2; qaws_brep_add_edge(&eids[1], shell, &edesc);
		edesc.v_start = 2; edesc.v_end = 3; qaws_brep_add_edge(&eids[2], shell, &edesc);
		edesc.v_start = 3; edesc.v_end = 0; qaws_brep_add_edge(&eids[3], shell, &edesc);
		/* Top face edges */
		edesc.v_start = 4; edesc.v_end = 5; qaws_brep_add_edge(&eids[4], shell, &edesc);
		edesc.v_start = 5; edesc.v_end = 6; qaws_brep_add_edge(&eids[5], shell, &edesc);
		edesc.v_start = 6; edesc.v_end = 7; qaws_brep_add_edge(&eids[6], shell, &edesc);
		edesc.v_start = 7; edesc.v_end = 4; qaws_brep_add_edge(&eids[7], shell, &edesc);
		/* Vertical edges */
		edesc.v_start = 0; edesc.v_end = 4; qaws_brep_add_edge(&eids[8], shell, &edesc);
		edesc.v_start = 1; edesc.v_end = 5; qaws_brep_add_edge(&eids[9], shell, &edesc);
		edesc.v_start = 2; edesc.v_end = 6; qaws_brep_add_edge(&eids[10], shell, &edesc);
		edesc.v_start = 3; edesc.v_end = 7; qaws_brep_add_edge(&eids[11], shell, &edesc);
	}
	TEST_ASSERT(qaws_brep_get_edge_count(shell) == 12, "12 edges");

	/* Create bilinear surfaces for each face */
	{
		qaws_surface_bilinear_desc bdesc;
		/* Bottom: z=0 */
		bdesc.p00 = positions[0]; bdesc.p10 = positions[1];
		bdesc.p01 = positions[3]; bdesc.p11 = positions[2];
		qaws_surface_create_bilinear(&faces[0], &bdesc);

		/* Top: z=1 */
		bdesc.p00 = positions[4]; bdesc.p10 = positions[5];
		bdesc.p01 = positions[7]; bdesc.p11 = positions[6];
		qaws_surface_create_bilinear(&faces[1], &bdesc);

		/* Front: y=0 */
		bdesc.p00 = positions[0]; bdesc.p10 = positions[1];
		bdesc.p01 = positions[4]; bdesc.p11 = positions[5];
		qaws_surface_create_bilinear(&faces[2], &bdesc);

		/* Back: y=1 */
		bdesc.p00 = positions[3]; bdesc.p10 = positions[2];
		bdesc.p01 = positions[7]; bdesc.p11 = positions[6];
		qaws_surface_create_bilinear(&faces[3], &bdesc);

		/* Left: x=0 */
		bdesc.p00 = positions[0]; bdesc.p10 = positions[3];
		bdesc.p01 = positions[4]; bdesc.p11 = positions[7];
		qaws_surface_create_bilinear(&faces[4], &bdesc);

		/* Right: x=1 */
		bdesc.p00 = positions[1]; bdesc.p10 = positions[2];
		bdesc.p01 = positions[5]; bdesc.p11 = positions[6];
		qaws_surface_create_bilinear(&faces[5], &bdesc);
	}

	/* Add faces with edge references */
	{
		qaws_brep_face_desc fdesc;
		qaws_brep_edge_id fedges[4];
		int foris[4];

		/* Bottom face (z=min): du×dv points +z (inward), need flip */
		fdesc.surface = faces[0]; fdesc.is_reversed = 1;
		fedges[0] = eids[0]; fedges[1] = eids[1]; fedges[2] = eids[2]; fedges[3] = eids[3];
		foris[0] = 1; foris[1] = 1; foris[2] = 1; foris[3] = 1;
		qaws_brep_add_face(&fids[0], shell, fedges, foris, 4, &fdesc);

		/* Top face (z=max): du×dv points +z (outward), OK */
		fdesc.surface = faces[1]; fdesc.is_reversed = 0;
		fedges[0] = eids[4]; fedges[1] = eids[5]; fedges[2] = eids[6]; fedges[3] = eids[7];
		foris[0] = 1; foris[1] = 1; foris[2] = 1; foris[3] = 1;
		qaws_brep_add_face(&fids[1], shell, fedges, foris, 4, &fdesc);

		/* Front face (y=min): du×dv points -y (outward), OK */
		fdesc.surface = faces[2]; fdesc.is_reversed = 0;
		fedges[0] = eids[0]; fedges[1] = eids[9]; fedges[2] = eids[4]; fedges[3] = eids[8];
		foris[0] = -1; foris[1] = 1; foris[2] = -1; foris[3] = -1;
		qaws_brep_add_face(&fids[2], shell, fedges, foris, 4, &fdesc);

		/* Back face (y=max): du×dv points -y (inward), need flip */
		fdesc.surface = faces[3]; fdesc.is_reversed = 1;
		fedges[0] = eids[2]; fedges[1] = eids[11]; fedges[2] = eids[6]; fedges[3] = eids[10];
		foris[0] = -1; foris[1] = 1; foris[2] = -1; foris[3] = -1;
		qaws_brep_add_face(&fids[3], shell, fedges, foris, 4, &fdesc);

		/* Left face (x=min): du×dv points +x (inward), need flip */
		fdesc.surface = faces[4]; fdesc.is_reversed = 1;
		fedges[0] = eids[3]; fedges[1] = eids[8]; fedges[2] = eids[7]; fedges[3] = eids[11];
		foris[0] = -1; foris[1] = 1; foris[2] = -1; foris[3] = -1;
		qaws_brep_add_face(&fids[4], shell, fedges, foris, 4, &fdesc);

		/* Right face (x=max): du×dv points +x (outward), OK */
		fdesc.surface = faces[5]; fdesc.is_reversed = 0;
		fedges[0] = eids[1]; fedges[1] = eids[10]; fedges[2] = eids[5]; fedges[3] = eids[9];
		foris[0] = -1; foris[1] = 1; foris[2] = -1; foris[3] = -1;
		qaws_brep_add_face(&fids[5], shell, fedges, foris, 4, &fdesc);
	}
	TEST_ASSERT(qaws_brep_get_face_count(shell) == 6, "6 faces");

	/* Euler characteristic: V - E + F = 8 - 12 + 6 = 2 (sphere topology) */
	status = qaws_brep_euler_characteristic(&chi, shell);
	TEST_ASSERT_STATUS(status);
	printf("    Euler characteristic: %d (expected 2)\n", chi);
	TEST_ASSERT(chi == 2, "Euler V-E+F = 2");

	/* Volume should be 1.0 for a unit cube */
	{
		qaws_scalar volume = 0;
		status = qaws_brep_compute_volume(&volume, shell);
		TEST_ASSERT_STATUS(status);
		printf("    Volume: %.4f (expected 1.0)\n", (double)volume);
		{
			qaws_scalar diff = volume - (qaws_scalar)1.0;
			if (diff < 0) diff = -diff;
			TEST_ASSERT(diff < (qaws_scalar)0.1, "volume ~ 1.0");
		}
	}

	/* Surface area should be 6.0 for a unit cube */
	{
		qaws_scalar area = 0;
		status = qaws_brep_compute_surface_area(&area, shell);
		TEST_ASSERT_STATUS(status);
		printf("    Surface area: %.4f (expected 6.0)\n", (double)area);
		{
			qaws_scalar diff = area - (qaws_scalar)6.0;
			if (diff < 0) diff = -diff;
			TEST_ASSERT(diff < (qaws_scalar)0.5, "area ~ 6.0");
		}
	}

	/* Validation */
	status = qaws_brep_validate(&val_flags, shell);
	TEST_ASSERT_STATUS(status);
	printf("    Validation flags: 0x%x\n", val_flags);

	/* Topology queries */
	{
		qaws_brep_vertex_id vs, ve;
		qaws_brep_face_id fl, fr;

		status = qaws_brep_get_edge_vertices(&vs, &ve, shell, eids[0]);
		TEST_ASSERT_STATUS(status);
		printf("    Edge 0: v%u -> v%u\n", vs, ve);

		status = qaws_brep_get_edge_faces(&fl, &fr, shell, eids[0]);
		TEST_ASSERT_STATUS(status);
		printf("    Edge 0 faces: f%u, f%u\n", fl, fr);
	}

	/* Half-edges: each face's list closes after its 4 edges, prev undoes next; on the closed box every half-edge has a twin
	   on another face, running the other way; on the faces given in loop order (bottom, top) next starts where h ends */
	{
		unsigned int f, k, bad = 0, walked = 0;
		for (f = 0; f < 6; f++)
		{
			qaws_brep_halfedge_id h0 = QAWS_BREP_INVALID_ID, h;
			qaws_brep_halfedge_info a, b, t;
			if (qaws_brep_get_face_halfedge(&h0, shell, fids[f]) != QAWS_STATUS_OK || h0 == QAWS_BREP_INVALID_ID)
			{
				bad++;
				continue;
			}
			h = h0;
			for (k = 0; k < 4; k++, walked++)
			{
				if (qaws_brep_get_halfedge(&a, shell, h) != QAWS_STATUS_OK || a.face != fids[f] || a.edge != h / 2
					|| qaws_brep_get_halfedge(&b, shell, a.next) != QAWS_STATUS_OK || (f < 2 && b.origin != a.target) || b.prev != h
					|| a.twin == QAWS_BREP_INVALID_ID || qaws_brep_get_halfedge(&t, shell, a.twin) != QAWS_STATUS_OK || t.face == a.face
					|| t.origin != a.target || t.target != a.origin || t.twin != h)
					bad++;
				h = a.next;
			}
			if (h != h0)
				bad++;
		}
		printf("    Half-edges walked: %u (24), %u wrong\n", walked, bad);
		TEST_ASSERT(walked == 24 && bad == 0, "half-edge loops, twins, next and prev");
		{
			qaws_brep_halfedge_info info;
			TEST_ASSERT(qaws_brep_get_halfedge(&info, shell, 2 * 12) == QAWS_STATUS_OUT_OF_RANGE, "half-edge past the edges: OUT_OF_RANGE");
		}
	}

	/* Cleanup */
	qaws_brep_destroy(shell);
	for (i = 0; i < 6; i++)
		if (faces[i]) qaws_surface_destroy(faces[i]);
}

static void test_brep_adjacency(void)
{
	/* Test adjacency queries on a simple shell */
	qaws_brep_shell* shell = NULL;
	qaws_status status;
	qaws_brep_vertex_id vid;
	qaws_brep_edge_id eid;
	qaws_brep_face_id fid;
	qaws_vec3 pos;

	printf("  test_brep_adjacency...\n");

	status = qaws_brep_create(&shell);
	TEST_ASSERT_STATUS(status);

	/* Add 3 vertices forming a triangle */
	pos.x = 0; pos.y = 0; pos.z = 0;
	qaws_brep_add_vertex(&vid, shell, pos);
	pos.x = 1;
	qaws_brep_add_vertex(&vid, shell, pos);
	pos.x = 0; pos.y = 1;
	qaws_brep_add_vertex(&vid, shell, pos);

	/* Add 3 edges */
	{
		qaws_brep_edge_desc edesc;
		edesc.curve_3d = NULL;
		edesc.v_start = 0; edesc.v_end = 1;
		qaws_brep_add_edge(&eid, shell, &edesc);
		edesc.v_start = 1; edesc.v_end = 2;
		qaws_brep_add_edge(&eid, shell, &edesc);
		edesc.v_start = 2; edesc.v_end = 0;
		qaws_brep_add_edge(&eid, shell, &edesc);
	}

	/* Add 1 face */
	{
		qaws_brep_face_desc fdesc;
		qaws_brep_edge_id fedges[3] = {0, 1, 2};
		int foris[3] = {1, 1, 1};
		fdesc.surface = NULL;
		fdesc.is_reversed = 0;
		qaws_brep_add_face(&fid, shell, fedges, foris, 3, &fdesc);
	}

	/* Query vertex edges */
	{
		qaws_brep_edge_id vedges[8];
		unsigned int count = 0;
		status = qaws_brep_get_vertex_edges(vedges, &count, shell, 8, 0);
		TEST_ASSERT_STATUS(status);
		printf("    Vertex 0 has %u edges\n", count);
		TEST_ASSERT(count == 2, "vertex 0 has 2 edges");
	}

	/* Query face edges */
	{
		qaws_brep_edge_id fedges[8];
		unsigned int count = 0;
		status = qaws_brep_get_face_edges(fedges, &count, shell, 8, 0);
		TEST_ASSERT_STATUS(status);
		printf("    Face 0 has %u edges\n", count);
		TEST_ASSERT(count == 3, "face 0 has 3 edges");
	}

	/* Query vertex position */
	{
		qaws_vec3 vpos;
		status = qaws_brep_get_vertex_position(&vpos, shell, 1);
		TEST_ASSERT_STATUS(status);
		TEST_ASSERT(approx_eq(vpos.x, (qaws_scalar)1.0), "vertex 1 x=1");
	}

	qaws_brep_destroy(shell);
}

/* boxes of a lattice's cells as one shell: a flat face over every side between two cells of different kind (0: outside, -1: a void,
   else the solid's number), normals out of the lower-numbered side as asked, edges shared */
typedef struct brep_cells
{
	qaws_brep_shell* shell;
	qaws_surface* faces[256];
	unsigned int face_count;
	unsigned int vertex[6][6][6], edge[6][6][6][3];
	int cell[5][5][5];              /* a border of outside round 3 cells a side */
} brep_cells;

static unsigned int cells_vertex(brep_cells* c, int const* at)
{
	unsigned int* v = &c->vertex[at[0]][at[1]][at[2]];
	if (*v == QAWS_BREP_INVALID_ID)
	{
		qaws_vec3 p;
		p.x = (qaws_scalar)at[0], p.y = (qaws_scalar)at[1], p.z = (qaws_scalar)at[2];
		qaws_brep_add_vertex(v, c->shell, p);
	}
	return *v;
}

/* the edge from `at` one step along axis k */
static unsigned int cells_edge(brep_cells* c, int const* at, int k)
{
	unsigned int* e = &c->edge[at[0]][at[1]][at[2]][k];
	if (*e == QAWS_BREP_INVALID_ID)
	{
		int to[3];
		qaws_brep_edge_desc d;
		memcpy(to, at, sizeof to);
		to[k]++;
		d.v_start = cells_vertex(c, at), d.v_end = cells_vertex(c, to), d.curve_3d = NULL;
		qaws_brep_add_edge(e, c->shell, &d);
	}
	return *e;
}

/* region[1 + kind]: the regions' ids */
static void cells_build(brep_cells* c, qaws_brep_region_id const* region)
{
	int i[3], k, bad = 0;
	for (k = 0; k < 3; k++)
		for (i[0] = 1; i[0] < 5; i[0]++)
			for (i[1] = 1; i[1] < 5; i[1]++)
				for (i[2] = 1; i[2] < 5; i[2]++)
				{
					int lo[3], a = (k + 1) % 3, b = (k + 2) % 3, below, above, j;
					qaws_surface_bilinear_desc sd;
					qaws_brep_face_desc fd;
					qaws_brep_edge_id e[4], f;
					int o[4] = { 1, 1, -1, -1 };
					qaws_vec3 q[4];
					memcpy(lo, i, sizeof lo);
					lo[k]--;
					below = c->cell[lo[0]][lo[1]][lo[2]], above = c->cell[i[0]][i[1]][i[2]];
					if (below == above)
						continue;
					/* the square with corner i across axis k, its normal along +k: turned over when what is solid is above */
					for (j = 0; j < 4; j++)
					{
						int at[3];
						memcpy(at, i, sizeof at);
						at[a] += j == 1 || j == 2, at[b] += j >= 2;
						cells_vertex(c, at);
						q[j].x = (qaws_scalar)at[0], q[j].y = (qaws_scalar)at[1], q[j].z = (qaws_scalar)at[2];
					}
					memset(&sd, 0, sizeof sd);
					sd.p00 = q[0], sd.p10 = q[1], sd.p11 = q[2], sd.p01 = q[3];
					bad |= qaws_surface_create_bilinear(&c->faces[c->face_count], &sd) != QAWS_STATUS_OK;
					fd.surface = c->faces[c->face_count++], fd.is_reversed = below <= 0;
					{
						int at[3];
						memcpy(at, i, sizeof at);
						e[0] = cells_edge(c, at, a), e[3] = cells_edge(c, at, b);
						at[a]++, e[1] = cells_edge(c, at, b);
						at[a]--, at[b]++, e[2] = cells_edge(c, at, a);
					}
					if (fd.is_reversed)
					{
						/* listed as seen from its front */
						unsigned int t = e[1];
						e[1] = e[3], e[3] = t;
						o[0] = 1, o[1] = 1, o[2] = -1, o[3] = -1;
						t = e[0], e[0] = e[1], e[1] = e[2], e[2] = e[3], e[3] = t;
						o[0] = 1, o[1] = 1, o[2] = -1, o[3] = -1;
					}
					bad |= qaws_brep_add_face(&f, c->shell, e, o, 4, &fd) != QAWS_STATUS_OK;
					bad |= qaws_brep_set_face_regions(c->shell, f, region[1 + (fd.is_reversed ? below : above)], region[1 + (fd.is_reversed ? above : below)]) != QAWS_STATUS_OK;
				}
	TEST_ASSERT(!bad, "cells: every face added, its regions set");
}

static void cells_start(brep_cells* c)
{
	memset(c, 0, sizeof *c);
	memset(c->vertex, 0xFF, sizeof c->vertex);
	memset(c->edge, 0xFF, sizeof c->edge);
	TEST_ASSERT_STATUS(qaws_brep_create(&c->shell));
	TEST_ASSERT_STATUS(qaws_brep_allow_walls(c->shell));
}

static void cells_end(brep_cells* c)
{
	unsigned int i;
	qaws_brep_destroy(c->shell);
	for (i = 0; i < c->face_count; i++)
		qaws_surface_destroy(c->faces[i]);
}

static void test_brep_walls(void)
{
	/* two cubes side by side: one wall between them, its four edges with three faces each; the volumes one by one and together;
	   the same from a copy once the first is gone */
	static brep_cells c;
	qaws_brep_region_id region[4] = { QAWS_BREP_INVALID_ID, 0, 0, 0 };
	qaws_brep_region_kind kind = QAWS_BREP_REGION_EMPTY;
	qaws_brep_shell* copy = NULL;
	qaws_brep_edge_use uses[4];
	qaws_scalar v = 0, a = 0;
	unsigned int flags = 0, i, n, walls = 0, threes = 0, order[3] = { 2, 0, 1 }, again[3] = { 0, 0, 1 }, wall_edge = 0;
	printf("  test_brep_walls...\n");
	cells_start(&c);
	TEST_ASSERT(qaws_brep_has_walls(c.shell), "walls allowed");
	qaws_brep_add_region(&region[1], c.shell, QAWS_BREP_REGION_OUTSIDE);
	qaws_brep_add_region(&region[2], c.shell, QAWS_BREP_REGION_SOLID);
	qaws_brep_add_region(&region[3], c.shell, QAWS_BREP_REGION_SOLID);
	c.cell[1][1][1] = 1, c.cell[2][1][1] = 2;
	cells_build(&c, region);
	TEST_ASSERT(qaws_brep_get_vertex_count(c.shell) == 12 && qaws_brep_get_edge_count(c.shell) == 20 && qaws_brep_get_face_count(c.shell) == 11,
		"two cubes: 12 vertices, 20 edges, 11 faces");
	for (i = 0; i < 11; i++)
	{
		qaws_brep_region_id f = 0, b = 0;
		qaws_brep_get_face_regions(&f, &b, c.shell, i);
		walls += f != region[1] && b != region[1];
	}
	for (i = 0; i < 20; i++)
	{
		n = 0;
		qaws_brep_get_edge_uses(NULL, &n, c.shell, 0, i);
		if (n == 3)
			threes++, wall_edge = i;
	}
	TEST_ASSERT(walls == 1 && threes == 4, "one wall, its four edges with three faces");
	TEST_ASSERT_STATUS(qaws_brep_validate(&flags, c.shell));
	TEST_ASSERT(flags == QAWS_BREP_NOT_MANIFOLD, "closed, not manifold");
	TEST_ASSERT_STATUS(qaws_brep_copy(&copy, c.shell));
	qaws_brep_destroy(c.shell);
	c.shell = copy;
	TEST_ASSERT(qaws_brep_get_region_count(copy) == 3 && qaws_brep_get_region_kind(&kind, copy, region[3]) == QAWS_STATUS_OK
			&& kind == QAWS_BREP_REGION_SOLID, "the copy has the regions");
	qaws_brep_compute_volume(&v, copy);
	TEST_ASSERT(fabs((double)v - 2) < 1e-6, "both cubes: 2");
	for (i = 2; i < 4; i++)
	{
		qaws_brep_compute_region_volume(&v, copy, region[i]);
		TEST_ASSERT(fabs((double)v - 1) < 1e-6, "one cube: 1");
	}
	qaws_brep_compute_region_volume(&v, copy, region[1]);
	TEST_ASSERT(isinf((double)v), "the outside: without end");
	qaws_brep_compute_surface_area(&a, copy);
	TEST_ASSERT(fabs((double)a - 11) < 1e-5, "11 squares");
	{
		/* each cube's middle and spread, and both's: along the way they lie side by side 4 times as much each, and as far out */
		qaws_brep_moments m[3];
		double apart = 0, sum[3] = { 0, 0, 0 };
		unsigned int k;
		TEST_ASSERT_STATUS(qaws_brep_compute_moments(&m[0], copy, region[2]));
		TEST_ASSERT_STATUS(qaws_brep_compute_moments(&m[1], copy, region[3]));
		TEST_ASSERT_STATUS(qaws_brep_compute_moments(&m[2], copy, QAWS_BREP_INVALID_ID));
		TEST_ASSERT(qaws_brep_compute_moments(&m[2], copy, region[1]) == QAWS_STATUS_OUT_OF_RANGE, "the outside has none");
		TEST_ASSERT_STATUS(qaws_brep_compute_moments(&m[2], copy, QAWS_BREP_INVALID_ID));
		for (k = 0; k < 3; k++)
		{
			double const x[2] = { (double)(&m[0].centroid.x)[k], (double)(&m[1].centroid.x)[k] };
			apart += (x[0] - x[1]) * (x[0] - x[1]);
			TEST_ASSERT(fabs((double)(&m[2].centroid.x)[k] - 0.5 * (x[0] + x[1])) < 1e-5, "the middle of both");
			for (i = 0; i < 3; i++)
				sum[i] += (double)m[i].second[k];
			TEST_ASSERT(fabs((double)m[0].second[k] - 1.0 / 12) < 1e-5 && fabs((double)m[0].second[3 + k]) < 1e-5, "a cube's spread");
		}
		TEST_ASSERT(fabs((double)m[0].volume - 1) < 1e-5 && fabs(apart - 1) < 1e-5 && fabs(sum[0] - 0.25) < 1e-5 && fabs(sum[2] - 2 * 0.25 - 2 * 0.25) < 1e-5, "both cubes together");
	}
	/* the uses in another order */
	TEST_ASSERT_STATUS(qaws_brep_get_edge_uses(uses, &n, copy, 4, wall_edge));
	TEST_ASSERT_STATUS(qaws_brep_order_edge_uses(copy, wall_edge, order, 3));
	{
		qaws_brep_edge_use now[4];
		qaws_brep_get_edge_uses(now, &n, copy, 4, wall_edge);
		TEST_ASSERT(n == 3 && now[0].face == uses[2].face && now[1].face == uses[0].face && now[2].face == uses[1].face
				&& now[0].orientation == uses[2].orientation && now[0].index == uses[2].index, "the uses as ordered");
	}
	TEST_ASSERT(qaws_brep_order_edge_uses(copy, wall_edge, again, 3) == QAWS_STATUS_INVALID_ARGUMENT
			&& qaws_brep_order_edge_uses(copy, wall_edge, order, 2) == QAWS_STATUS_INVALID_ARGUMENT
			&& qaws_brep_get_edge_uses(uses, &n, copy, 2, wall_edge) == QAWS_STATUS_BUFFER_TOO_SMALL
			&& qaws_brep_get_edge_uses(uses, &n, copy, 4, 99) == QAWS_STATUS_OUT_OF_RANGE, "an order with one twice, too short, a buffer too small, no such edge");
	/* every face at a vertex once: 4 at the wall's corners, 3 elsewhere */
	for (i = 0, n = 0; i < 12; i++)
	{
		qaws_brep_face_id f[16];
		unsigned int m = 0, counted = 0;
		qaws_brep_get_vertex_faces(f, &m, copy, 16, i);
		qaws_brep_get_vertex_faces(NULL, &counted, copy, 0, i);
		n += m;
		TEST_ASSERT(m == counted, "as many counted as listed");
	}
	TEST_ASSERT(n == 11 * 4, "each face at its four vertices");
	cells_end(&c);
}

static void test_brep_void(void)
{
	/* 27 cells less the middle one: the void's faces turn their front into it */
	static brep_cells c;
	qaws_brep_region_id region[4] = { 0, 0, 0, 0 };
	qaws_scalar v = 0;
	unsigned int flags = 0;
	int i, j, k, chi = 0;
	printf("  test_brep_void...\n");
	cells_start(&c);
	qaws_brep_add_region(&region[1], c.shell, QAWS_BREP_REGION_OUTSIDE);
	qaws_brep_add_region(&region[2], c.shell, QAWS_BREP_REGION_SOLID);
	qaws_brep_add_region(&region[0], c.shell, QAWS_BREP_REGION_EMPTY);
	for (i = 1; i < 4; i++)
		for (j = 1; j < 4; j++)
			for (k = 1; k < 4; k++)
				c.cell[i][j][k] = i == 2 && j == 2 && k == 2 ? -1 : 1;
	cells_build(&c, region);
	TEST_ASSERT_STATUS(qaws_brep_validate(&flags, c.shell));
	qaws_brep_euler_characteristic(&chi, c.shell);
	TEST_ASSERT(flags == QAWS_BREP_VALID && chi == 4 && qaws_brep_get_face_count(c.shell) == 60, "two closed surfaces of 60 faces");
	qaws_brep_compute_volume(&v, c.shell);
	TEST_ASSERT(fabs((double)v - 26) < 1e-4, "the solid: 26");
	qaws_brep_compute_region_volume(&v, c.shell, region[0]);
	TEST_ASSERT(fabs((double)v - 1) < 1e-5, "the void: 1");
	TEST_ASSERT(qaws_brep_set_face_regions(c.shell, 0, 7, 0) == QAWS_STATUS_INVALID_ARGUMENT
			&& qaws_brep_set_face_regions(c.shell, 99, 0, 0) == QAWS_STATUS_OUT_OF_RANGE
			&& qaws_brep_compute_region_volume(&v, c.shell, 3) == QAWS_STATUS_OUT_OF_RANGE, "no such region, no such face");
	cells_end(&c);
}

static void test_brep_loops(void)
{
	/* a square with a square hole: two loops, the half-edges going round each */
	qaws_brep_shell* shell = NULL;
	qaws_brep_edge_id e[8], got[8], id;
	qaws_brep_face_id face = 0;
	qaws_brep_face_desc fd = { NULL, 0 };
	int const o[8] = { 1, 1, 1, 1, -1, -1, -1, -1 };
	int go[8];
	unsigned int const sizes[2] = { 4, 4 }, none[2] = { 8, 0 };
	unsigned int i, n = 0, flags = 0, steps = 0;
	qaws_brep_halfedge_id h;
	printf("  test_brep_loops...\n");
	TEST_ASSERT_STATUS(qaws_brep_create(&shell));
	for (i = 0; i < 8; i++)
	{
		qaws_vec3 p;
		qaws_scalar const s = (qaws_scalar)(i < 4 ? 2 : 1);
		qaws_brep_vertex_id v;
		p.x = i % 4 == 1 || i % 4 == 2 ? s : -s, p.y = i % 4 > 1 ? s : -s, p.z = 0;
		qaws_brep_add_vertex(&v, shell, p);
	}
	for (i = 0; i < 8; i++)
	{
		qaws_brep_edge_desc d;
		d.v_start = i, d.v_end = i % 4 == 3 ? i - 3 : i + 1, d.curve_3d = NULL;
		qaws_brep_add_edge(&e[i < 4 ? i : 11 - i], shell, &d);     /* (the hole's listed clockwise) */
	}
	TEST_ASSERT(qaws_brep_add_face_loops(&face, shell, e, o, none, 2, &fd) == QAWS_STATUS_INVALID_ARGUMENT, "a loop without edges refused");
	TEST_ASSERT_STATUS(qaws_brep_add_face_loops(&face, shell, e, o, sizes, 2, &fd));
	TEST_ASSERT(qaws_brep_get_face_loop_count(shell, face) == 2, "two loops");
	TEST_ASSERT_STATUS(qaws_brep_get_face_loop(got, go, &n, shell, 8, face, 1));
	TEST_ASSERT(n == 4 && got[0] == e[4] && got[3] == e[7] && go[0] == -1, "the hole's edges");
	TEST_ASSERT(qaws_brep_get_face_loop(got, go, &n, shell, 8, face, 2) == QAWS_STATUS_OUT_OF_RANGE
			&& qaws_brep_get_face_loop(got, go, &n, shell, 3, face, 0) == QAWS_STATUS_BUFFER_TOO_SMALL, "no third loop, a buffer too small");
	h = 2 * e[4] + 1;
	do
	{
		qaws_brep_halfedge_info info;
		qaws_brep_get_halfedge(&info, shell, h);
		TEST_ASSERT(info.edge >= 4, "round the hole only");
		h = info.next, steps++;
	} while (h != 2 * e[4] + 1 && steps < 20);
	TEST_ASSERT(steps == 4, "the hole's loop closes after four");
	TEST_ASSERT_STATUS(qaws_brep_validate(&flags, shell));
	TEST_ASSERT(flags == QAWS_BREP_NOT_CLOSED, "a sheet, its loops closed");
	qaws_brep_destroy(shell);
	/* its edges out of order: said so; a third face on an edge: refused without walls */
	TEST_ASSERT_STATUS(qaws_brep_create(&shell));
	for (i = 0; i < 4; i++)
	{
		qaws_vec3 p;
		qaws_brep_vertex_id v;
		p.x = (qaws_scalar)(i % 2), p.y = (qaws_scalar)(i / 2), p.z = 0;
		qaws_brep_add_vertex(&v, shell, p);
	}
	for (i = 0; i < 4; i++)
	{
		static unsigned int const ends[4][2] = { { 0, 1 }, { 1, 3 }, { 3, 2 }, { 2, 0 } };
		qaws_brep_edge_desc d;
		d.v_start = ends[i][0], d.v_end = ends[i][1], d.curve_3d = NULL;
		qaws_brep_add_edge(&e[i], shell, &d);
	}
	id = e[1], e[1] = e[2], e[2] = id;
	TEST_ASSERT_STATUS(qaws_brep_add_face_loops(&face, shell, e, o, sizes, 1, &fd));
	qaws_brep_validate(&flags, shell);
	TEST_ASSERT(flags == (QAWS_BREP_NOT_CLOSED | QAWS_BREP_HAS_OPEN_LOOP), "edges out of order");
	TEST_ASSERT(qaws_brep_add_face(&face, shell, e, o, 4, &fd) == QAWS_STATUS_INVALID_ARGUMENT && qaws_brep_get_face_count(shell) == 1,
		"a second face the same way refused");
	TEST_ASSERT(qaws_brep_allow_walls(shell) == QAWS_STATUS_OK && qaws_brep_add_face(&face, shell, e, o, 4, &fd) == QAWS_STATUS_OK
			&& qaws_brep_get_face_loop_count(shell, face) == 1, "taken with walls");
	qaws_brep_destroy(shell);
}

static void test_brep_names(void)
{
	static qaws_brep_entity const kind[3] = { QAWS_BREP_VERTEX, QAWS_BREP_EDGE, QAWS_BREP_FACE };
	qaws_brep_shell *s = NULL, *c = NULL;
	qaws_brep_edge_desc e;
	qaws_brep_face_desc f;
	qaws_brep_origin o, p;
	qaws_vec3 x;
	unsigned int id, k;
	uint64_t tag = 7;
	printf("  test_brep_names...\n");
	memset(&x, 0, sizeof x), memset(&e, 0, sizeof e), memset(&f, 0, sizeof f), memset(&o, 0, sizeof o);
	TEST_ASSERT_STATUS(qaws_brep_create(&s));
	TEST_ASSERT_STATUS(qaws_brep_add_vertex(&id, s, x));
	TEST_ASSERT_STATUS(qaws_brep_add_edge(&id, s, &e));
	TEST_ASSERT_STATUS(qaws_brep_add_face(&id, s, NULL, NULL, 0, &f));
	for (k = 0; k < 3; k++)
	{
		TEST_ASSERT(qaws_brep_get_tag(&tag, s, kind[k], 0) == QAWS_STATUS_OK && tag == 0, "no tag at first");
		TEST_ASSERT(qaws_brep_get_origin(&p, s, kind[k], 0) == QAWS_STATUS_OK && p.count == 0, "nor an origin");
		o.count = 1 + k % 2, o.of[0].shell = 3, o.of[0].kind = kind[k], o.of[0].id = 10 + k, o.of[1].made = 1;
		TEST_ASSERT_STATUS(qaws_brep_set_tag(s, kind[k], 0, 0xFEDCBA9876543210ull + k));
		TEST_ASSERT_STATUS(qaws_brep_set_origin(s, kind[k], 0, &o));
		TEST_ASSERT(qaws_brep_set_tag(s, kind[k], 1, 0) == QAWS_STATUS_OUT_OF_RANGE && qaws_brep_get_origin(&p, s, kind[k], 1) == QAWS_STATUS_OUT_OF_RANGE, "past the last");
	}
	TEST_ASSERT_STATUS(qaws_brep_copy(&c, s));
	qaws_brep_destroy(s);
	for (k = 0; k < 3; k++)
	{
		TEST_ASSERT(qaws_brep_get_tag(&tag, c, kind[k], 0) == QAWS_STATUS_OK && tag == 0xFEDCBA9876543210ull + k, "the copy's tag, all 64 bits");
		TEST_ASSERT(qaws_brep_get_origin(&p, c, kind[k], 0) == QAWS_STATUS_OK && p.count == 1 + k % 2 && p.of[0].shell == 3 && p.of[0].kind == kind[k]
			&& p.of[0].id == 10 + k && p.of[1].made == 1, "the copy's origin");
	}
	o.count = 3;
	TEST_ASSERT(qaws_brep_set_origin(c, QAWS_BREP_FACE, 0, &o) == QAWS_STATUS_INVALID_ARGUMENT && qaws_brep_get_tag(NULL, c, QAWS_BREP_FACE, 0) == QAWS_STATUS_INVALID_ARGUMENT
		&& qaws_brep_set_tag(NULL, QAWS_BREP_FACE, 0, 0) == QAWS_STATUS_INVALID_ARGUMENT, "refusals");
	qaws_brep_destroy(c);
}

/* a whole ball as one face: its area and what it holds, to rounding */
static void test_brep_ball(void)
{
	qaws_surface_primitive_desc d;
	qaws_surface* b = NULL;
	qaws_brep_shell* s = NULL;
	qaws_brep_face_desc f;
	unsigned int id;
	qaws_scalar a = 0, v = 0;
	printf("  test_brep_ball...\n");
	memset(&d, 0, sizeof d), memset(&f, 0, sizeof f);
	d.axis.z = 1, d.radius = 2;
	TEST_ASSERT_STATUS(qaws_surface_create_sphere(&b, &d));
	TEST_ASSERT_STATUS(qaws_brep_create(&s));
	f.surface = b;
	TEST_ASSERT_STATUS(qaws_brep_add_face(&id, s, NULL, NULL, 0, &f));
	TEST_ASSERT_STATUS(qaws_brep_compute_surface_area(&a, s));
	TEST_ASSERT_STATUS(qaws_brep_compute_volume(&v, s));
	TEST_ASSERT(fabs((double)a / (16 * 3.14159265358979323846) - 1) <= (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-10), "the area of a ball");
	TEST_ASSERT(fabs((double)v / (32 * 3.14159265358979323846 / 3) - 1) <= (QAWS_SCALAR_IS_FLOAT ? 1e-5 : 1e-10), "its volume");
	qaws_brep_destroy(s);
	qaws_surface_destroy(b);
}

int test_47_brep_main(void)
{
	g_pass = 0;
	g_fail = 0;

	printf("Test 47: B-rep shell\n");
	test_brep_box();
	test_brep_adjacency();
	test_brep_walls();
	test_brep_void();
	test_brep_loops();
	test_brep_names();
	test_brep_ball();

	printf("  Results: %d passed, %d failed\n", g_pass, g_fail);
	return g_fail;
}
