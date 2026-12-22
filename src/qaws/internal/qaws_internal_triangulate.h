#ifndef QAWS_INTERNAL_TRIANGULATE_H
#define QAWS_INTERNAL_TRIANGULATE_H

#include "../qaws_triangulate.h"

/* qaws_triangulate_region_2d with the boundary sampled by how narrow the region is: its segments halved until the vertex
   across sees each at no more than angle (radians), or they are shorter than min_length. No vertices inside unless desc
   asks for refinement. */
qaws_status qaws_internal_triangulate_sampled(qaws_mesh_2d** out_mesh, qaws_triangulate_desc const* desc, double angle, double min_length);

#endif /* QAWS_INTERNAL_TRIANGULATE_H */
