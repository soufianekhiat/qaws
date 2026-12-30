#include "qaws_platform.h"   /* (QAWS_SCALAR_IS_FLOAT: the precision this pass declares) */
#if QAWS_SCALAR_IS_FLOAT
#ifndef QAWS_SURFACE_PRIMITIVE_H_F32
#define QAWS_SURFACE_PRIMITIVE_H_F32
#define QAWS_SURFACE_PRIMITIVE_H_BODY
#endif
#else
#ifndef QAWS_SURFACE_PRIMITIVE_H_F64
#define QAWS_SURFACE_PRIMITIVE_H_F64
#define QAWS_SURFACE_PRIMITIVE_H_BODY
#endif
#endif
#ifdef QAWS_SURFACE_PRIMITIVE_H_BODY
#undef QAWS_SURFACE_PRIMITIVE_H_BODY
#define QAWS_SURFACE_PRIMITIVE_H

#include "qaws_surface_types.h"

/* Planes, cylinders, cones, spheres and tori as such: a frame, radii and ranges, every answer a closed form. With X, Y, Z
   the frame (Z = axis, Y = Z x X), e(u) = cos(u) X + sin(u) Y, O the origin and angles in radians:

     plane      S = O + u X + v Y                                          normal Z
     cylinder   S = O + radius e(u) + v Z                                  normal away from the axis
     cone       S = O + (radius + slope v) e(u) + v Z                      normal away from the axis
     sphere     S = O + radius (cos(v) e(u) + sin(v) Z)                    normal away from the centre
     torus      S = O + (radius + tube_radius cos(v)) e(u) + tube_radius sin(v) Z   normal away from the tube's centre

   The normals are defined at a sphere's poles and a cone's apex too (there by u). qaws_surface_find_closest_point and
   qaws_surface_compute_bounds are exact to rounding on them, qaws_surface_enclose takes them, and
   qaws_surface_create_offset gives back the same kind where the offset has no fold. */
typedef struct qaws_surface_primitive_desc
{
	qaws_vec3 origin;           /* a point of the plane, a point of the axis (v = 0), the centre */
	qaws_vec3 axis;             /* the plane's normal, the axis: any length but 0 */
	qaws_vec3 x_axis;           /* where u = 0 is (u's direction for a plane): its part square to the axis; 0: chosen */
	qaws_scalar radius;         /* cylinder, sphere: > 0; cone: at v = 0; torus: of the centre circle, >= 0 */
	qaws_scalar tube_radius;    /* torus: > 0 */
	qaws_scalar slope;          /* cone: the radius's change per unit along the axis (the tangent of the half angle), not 0 */
	qaws_range u_range;         /* at most a turn; 0, 0: a whole turn (a plane's has to be given) */
	qaws_range v_range;         /* sphere: within [-pi/2, pi/2], 0, 0 all of it; torus: as u; the others': given */
} qaws_surface_primitive_desc;

/* INVALID_ARGUMENT for a radius, an axis or a range out of the above, and for ranges where the distance to the axis would
   fall below 0 (a cone past its apex, a torus crossing its axis). */
qaws_status qaws_surface_create_plane(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc);
qaws_status qaws_surface_create_cylinder(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc);
qaws_status qaws_surface_create_cone(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc);
qaws_status qaws_surface_create_sphere(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc);
qaws_status qaws_surface_create_torus(qaws_surface** out_surface, qaws_surface_primitive_desc const* desc);

/* What a primitive is made of (its kind by qaws_surface_get_kind): the frame as used, axis and x_axis of length 1, the
   radii that do not apply 0, the ranges filled in. UNSUPPORTED_OPERATION for the other kinds. */
qaws_status qaws_surface_get_primitive(qaws_surface_primitive_desc* out_desc, qaws_surface const* surface);

/* A primitive as a NURBS surface: the same shape and the same parameter ranges, quadratic with pieces of at most a quarter
   turn along each angle. The parameters agree at the pieces' ends, not between them: a point (u, v) of the primitive is
   the NURBS surface's at qaws_surface_convert_primitive_parameters(.., 0), and back with from_nurbs. A plane's are the same.
   UNSUPPORTED_OPERATION for the other kinds. */
qaws_status qaws_surface_convert_primitive_to_nurbs(qaws_surface** out_surface, qaws_surface const* surface);
qaws_status qaws_surface_convert_primitive_parameters(qaws_vec2* out_uv, qaws_surface const* surface, qaws_vec2 uv, int from_nurbs);

#endif /* QAWS_SURFACE_PRIMITIVE_H */
