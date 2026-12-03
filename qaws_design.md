# qaws_design.md

# Qaws Design Document for C

## Purpose

This document describes a C-oriented design for **Qaws (قوس)**, a curve evaluation and traversal library for 2D and 3D.

The goals of this design are:

- provide a clean C API
- keep data layout explicit
- separate public API from implementation details
- support multiple curve families with a unified evaluation model
- support traversal by parameter, distance, and time
- support constant-speed and acceleration-aware motion
- remain friendly to engines, tools, and embedded integrations

This is a **design document**, not a full implementation.
The code shown here is intentionally limited to:
- C structs
- enums
- typedefs
- function stubs
- comments that describe expected behavior

---

# Design principles

## 1. C first
The API should use plain C concepts:
- `struct`
- `enum`
- `typedef`
- explicit memory ownership
- opaque handles where appropriate
- caller-provided buffers when practical

## 2. Geometry and motion are separate
A curve defines shape.
A traversal object defines how motion happens along that shape.

This separation allows the same curve to be:
- evaluated directly
- sampled uniformly
- traversed at constant speed
- traversed with acceleration profiles

## 3. One evaluation model for all curve families
All supported curves should be evaluated through the same conceptual interface.

An evaluation should be able to return:
- position
- first derivative
- second derivative
- third derivative

## 4. Piecewise support is normal
Many curve families are naturally piecewise.
The API should treat piecewise curves as first-class citizens rather than as a special case.

## 5. Public API is stable, internal storage is flexible
The public API should expose stable types and functions.
Implementation details such as caches, lookup tables, coefficient storage, and solvers should remain internal.

---

# Supported curve families

The design should support at least:

- Bézier
	- quadratic
	- cubic
	- generalized
- Hermite
	- cubic
	- generalized
- Catmull-Rom
	- cubic
- B-Spline
	- uniform cubic
	- generalized non-uniform
- NURBS
	- generalized non-uniform rational B-spline
- Trajectory
	- cubic
	- generalized

---

# File layout recommendation

A possible public header layout:

- `qaws_types.h`
- `qaws_status.h`
- `qaws_curve.h`
- `qaws_bezier.h`
- `qaws_hermite.h`
- `qaws_catmull_rom.h`
- `qaws_bspline.h`
- `qaws_nurbs.h`
- `qaws_trajectory.h`
- `qaws_eval.h`
- `qaws_sampling.h`
- `qaws_traversal.h`
- `qaws_inspect.h`

A possible internal layout:

- `qaws_internal_types.h`
- `qaws_internal_curve.h`
- `qaws_internal_basis.h`
- `qaws_internal_span.h`
- `qaws_internal_arc_length.h`
- `qaws_internal_solver.h`
- `qaws_internal_cache.h`
- `qaws_internal_validation.h`

---

# Public type system

## Scalar type

Qaws should define a scalar type in one place.

```c
typedef float qaws_scalar;
```

A future configuration option may switch this to `double`.

## Vector types

```c
typedef struct qaws_vec2
{
	qaws_scalar x;
	qaws_scalar y;
} qaws_vec2;

typedef struct qaws_vec3
{
	qaws_scalar x;
	qaws_scalar y;
	qaws_scalar z;
} qaws_vec3;
```

## Dimension enum

```c
typedef enum qaws_dimension
{
	QAWS_DIMENSION_2D = 2,
	QAWS_DIMENSION_3D = 3
} qaws_dimension;
```

## Curve kind enum

```c
typedef enum qaws_curve_kind
{
	QAWS_CURVE_KIND_INVALID = 0,
	QAWS_CURVE_KIND_BEZIER,
	QAWS_CURVE_KIND_HERMITE,
	QAWS_CURVE_KIND_CATMULL_ROM,
	QAWS_CURVE_KIND_BSPLINE,
	QAWS_CURVE_KIND_NURBS,
	QAWS_CURVE_KIND_TRAJECTORY
} qaws_curve_kind;
```

## Parameterization enum

```c
typedef enum qaws_parameterization
{
	QAWS_PARAMETERIZATION_DEFAULT = 0,
	QAWS_PARAMETERIZATION_UNIFORM,
	QAWS_PARAMETERIZATION_CHORDAL,
	QAWS_PARAMETERIZATION_CENTRIPETAL
} qaws_parameterization;
```

## Continuity enum

```c
typedef enum qaws_continuity
{
	QAWS_CONTINUITY_NONE = 0,
	QAWS_CONTINUITY_C0,
	QAWS_CONTINUITY_C1,
	QAWS_CONTINUITY_C2,
	QAWS_CONTINUITY_C3
} qaws_continuity;
```

## Traversal mode enum

```c
typedef enum qaws_traversal_mode
{
	QAWS_TRAVERSAL_MODE_PARAMETER = 0,
	QAWS_TRAVERSAL_MODE_ARC_LENGTH,
	QAWS_TRAVERSAL_MODE_TIME
} qaws_traversal_mode;
```

## Motion profile enum

```c
typedef enum qaws_motion_profile
{
	QAWS_MOTION_PROFILE_NONE = 0,
	QAWS_MOTION_PROFILE_CONSTANT_SPEED,
	QAWS_MOTION_PROFILE_CONSTANT_ACCELERATION,
	QAWS_MOTION_PROFILE_TRAPEZOIDAL_SPEED
} qaws_motion_profile;
```

## Evaluation flags enum

```c
typedef enum qaws_eval_flags
{
	QAWS_EVAL_FLAG_NONE = 0,
	QAWS_EVAL_FLAG_POSITION = 1 << 0,
	QAWS_EVAL_FLAG_D1 = 1 << 1,
	QAWS_EVAL_FLAG_D2 = 1 << 2,
	QAWS_EVAL_FLAG_D3 = 1 << 3
} qaws_eval_flags;
```

---

# Status and error model

All public functions that may fail should return a status code.

```c
typedef enum qaws_status
{
	QAWS_STATUS_OK = 0,
	QAWS_STATUS_INVALID_ARGUMENT,
	QAWS_STATUS_INVALID_DIMENSION,
	QAWS_STATUS_INVALID_DEGREE,
	QAWS_STATUS_INVALID_CONTROL_POINT_COUNT,
	QAWS_STATUS_INVALID_KNOT_COUNT,
	QAWS_STATUS_INVALID_KNOT_VECTOR,
	QAWS_STATUS_INVALID_WEIGHT_COUNT,
	QAWS_STATUS_INVALID_PARAMETER_RANGE,
	QAWS_STATUS_OUT_OF_RANGE,
	QAWS_STATUS_UNSUPPORTED_OPERATION,
	QAWS_STATUS_DEGENERATE_CURVE,
	QAWS_STATUS_NUMERICAL_FAILURE,
	QAWS_STATUS_BUFFER_TOO_SMALL,
	QAWS_STATUS_ALLOCATION_FAILURE,
	QAWS_STATUS_INTERNAL_ERROR
} qaws_status;
```

```c
char const* qaws_status_to_string(qaws_status status);
```

---

# Common public structs

## Parameter range

```c
typedef struct qaws_range
{
	qaws_scalar min_value;
	qaws_scalar max_value;
} qaws_range;
```

## Evaluation result for 2D

```c
typedef struct qaws_eval_result_2d
{
	qaws_vec2 position;
	qaws_vec2 d1;
	qaws_vec2 d2;
	qaws_vec2 d3;
	unsigned int valid_flags;
} qaws_eval_result_2d;
```

## Evaluation result for 3D

```c
typedef struct qaws_eval_result_3d
{
	qaws_vec3 position;
	qaws_vec3 d1;
	qaws_vec3 d2;
	qaws_vec3 d3;
	unsigned int valid_flags;
} qaws_eval_result_3d;
```

## Sampling request

```c
typedef struct qaws_sampling_desc
{
	qaws_traversal_mode traversal_mode;
	unsigned int sample_count;
	qaws_scalar error_tolerance;
	int use_adaptive_sampling;
} qaws_sampling_desc;
```

## Traversal description

```c
typedef struct qaws_traversal_desc
{
	qaws_traversal_mode traversal_mode;
	qaws_motion_profile motion_profile;
	qaws_scalar speed;
	qaws_scalar acceleration;
	qaws_scalar max_speed;
	qaws_scalar start_time;
	qaws_scalar end_time;
	int clamp_to_domain;
} qaws_traversal_desc;
```

---

# Opaque handles

To keep the public API stable, the top-level curve and traversal objects should be opaque.

```c
typedef struct qaws_curve qaws_curve;
typedef struct qaws_traversal qaws_traversal;
```

---

# Public curve descriptors

## Bézier descriptor

```c
typedef struct qaws_bezier_desc
{
	qaws_dimension dimension;
	unsigned int degree;
	void const* control_points;
	unsigned int control_point_count;
} qaws_bezier_desc;
```

## Hermite descriptor

```c
typedef struct qaws_hermite_desc
{
	qaws_dimension dimension;
	unsigned int degree;
	void const* points;
	void const* derivatives;
	unsigned int point_count;
	unsigned int derivative_count;
} qaws_hermite_desc;
```

## Catmull-Rom descriptor

```c
typedef struct qaws_catmull_rom_desc
{
	qaws_dimension dimension;
	void const* control_points;
	unsigned int control_point_count;
	qaws_parameterization parameterization;
	int closed;
} qaws_catmull_rom_desc;
```

## B-Spline descriptor

```c
typedef struct qaws_bspline_desc
{
	qaws_dimension dimension;
	unsigned int degree;
	void const* control_points;
	unsigned int control_point_count;
	qaws_scalar const* knots;
	unsigned int knot_count;
	int is_uniform;
	int is_closed;
} qaws_bspline_desc;
```

## NURBS descriptor

```c
typedef struct qaws_nurbs_desc
{
	qaws_dimension dimension;
	unsigned int degree;
	void const* control_points;
	unsigned int control_point_count;
	qaws_scalar const* knots;
	unsigned int knot_count;
	qaws_scalar const* weights;
	unsigned int weight_count;
	int is_closed;
} qaws_nurbs_desc;
```

## Trajectory descriptor

```c
typedef struct qaws_trajectory_desc
{
	qaws_dimension dimension;
	unsigned int degree;
	void const* key_positions;
	unsigned int key_count;
	qaws_scalar const* key_times;
	unsigned int key_time_count;
	void const* key_velocities;
	unsigned int key_velocity_count;
	void const* key_accelerations;
	unsigned int key_acceleration_count;
	int closed;
} qaws_trajectory_desc;
```

---

# Curve creation API

```c
qaws_status qaws_curve_create_bezier(
	qaws_bezier_desc const* desc,
	qaws_curve** out_curve);

qaws_status qaws_curve_create_hermite(
	qaws_hermite_desc const* desc,
	qaws_curve** out_curve);

qaws_status qaws_curve_create_catmull_rom(
	qaws_catmull_rom_desc const* desc,
	qaws_curve** out_curve);

qaws_status qaws_curve_create_bspline(
	qaws_bspline_desc const* desc,
	qaws_curve** out_curve);

qaws_status qaws_curve_create_nurbs(
	qaws_nurbs_desc const* desc,
	qaws_curve** out_curve);

qaws_status qaws_curve_create_trajectory(
	qaws_trajectory_desc const* desc,
	qaws_curve** out_curve);

void qaws_curve_destroy(qaws_curve* curve);
```

Expected behavior:
- validate descriptor contents
- allocate and initialize an internal curve object
- normalize internal storage as needed
- precompute immutable metadata if useful

---

# Generic curve inspection API

```c
qaws_curve_kind qaws_curve_get_kind(qaws_curve const* curve);
qaws_dimension qaws_curve_get_dimension(qaws_curve const* curve);
unsigned int qaws_curve_get_degree(qaws_curve const* curve);
unsigned int qaws_curve_get_span_count(qaws_curve const* curve);
qaws_range qaws_curve_get_parameter_range(qaws_curve const* curve);
int qaws_curve_is_closed(qaws_curve const* curve);
int qaws_curve_is_periodic(qaws_curve const* curve);
int qaws_curve_is_rational(qaws_curve const* curve);
qaws_continuity qaws_curve_get_continuity(qaws_curve const* curve);
```

---

# Generic evaluation API

## Evaluate whole curve by parameter

```c
qaws_status qaws_curve_evaluate_2d(
	qaws_curve const* curve,
	qaws_scalar parameter,
	unsigned int eval_flags,
	qaws_eval_result_2d* out_result);

qaws_status qaws_curve_evaluate_3d(
	qaws_curve const* curve,
	qaws_scalar parameter,
	unsigned int eval_flags,
	qaws_eval_result_3d* out_result);
```

## Evaluate by span and local parameter

```c
qaws_status qaws_curve_evaluate_span_2d(
	qaws_curve const* curve,
	unsigned int span_index,
	qaws_scalar local_parameter,
	unsigned int eval_flags,
	qaws_eval_result_2d* out_result);

qaws_status qaws_curve_evaluate_span_3d(
	qaws_curve const* curve,
	unsigned int span_index,
	qaws_scalar local_parameter,
	unsigned int eval_flags,
	qaws_eval_result_3d* out_result);
```

---

# Analysis helper API

## Arc length

```c
qaws_status qaws_curve_compute_arc_length(
	qaws_curve const* curve,
	qaws_scalar parameter_min,
	qaws_scalar parameter_max,
	qaws_scalar* out_length);
```

## Bounds

```c
qaws_status qaws_curve_compute_bounds_2d(
	qaws_curve const* curve,
	qaws_vec2* out_min,
	qaws_vec2* out_max);

qaws_status qaws_curve_compute_bounds_3d(
	qaws_curve const* curve,
	qaws_vec3* out_min,
	qaws_vec3* out_max);
```

## Closest point

```c
qaws_status qaws_curve_find_closest_parameter_2d(
	qaws_curve const* curve,
	qaws_vec2 point,
	qaws_scalar* out_parameter);

qaws_status qaws_curve_find_closest_parameter_3d(
	qaws_curve const* curve,
	qaws_vec3 point,
	qaws_scalar* out_parameter);
```

## Continuity at span boundary

```c
qaws_status qaws_curve_get_span_continuity(
	qaws_curve const* curve,
	unsigned int boundary_index,
	qaws_continuity* out_continuity);
```

---

# Sampling API

## Sample count query

```c
qaws_status qaws_curve_get_sample_count(
	qaws_curve const* curve,
	qaws_sampling_desc const* desc,
	unsigned int* out_sample_count);
```

## Sample into caller-owned buffer

```c
qaws_status qaws_curve_sample_2d(
	qaws_curve const* curve,
	qaws_sampling_desc const* desc,
	qaws_vec2* out_positions,
	unsigned int position_capacity,
	unsigned int* out_position_count);

qaws_status qaws_curve_sample_3d(
	qaws_curve const* curve,
	qaws_sampling_desc const* desc,
	qaws_vec3* out_positions,
	unsigned int position_capacity,
	unsigned int* out_position_count);
```

## Sample with derivatives

```c
qaws_status qaws_curve_sample_eval_2d(
	qaws_curve const* curve,
	qaws_sampling_desc const* desc,
	qaws_eval_result_2d* out_samples,
	unsigned int sample_capacity,
	unsigned int* out_sample_count);

qaws_status qaws_curve_sample_eval_3d(
	qaws_curve const* curve,
	qaws_sampling_desc const* desc,
	qaws_eval_result_3d* out_samples,
	unsigned int sample_capacity,
	unsigned int* out_sample_count);
```

---

# Traversal API

## Create traversal object

```c
qaws_status qaws_traversal_create(
	qaws_curve const* curve,
	qaws_traversal_desc const* desc,
	qaws_traversal** out_traversal);

void qaws_traversal_destroy(qaws_traversal* traversal);
```

## Evaluate traversal by input value

```c
qaws_status qaws_traversal_evaluate_2d(
	qaws_traversal const* traversal,
	qaws_scalar input_value,
	unsigned int eval_flags,
	qaws_eval_result_2d* out_result);

qaws_status qaws_traversal_evaluate_3d(
	qaws_traversal const* traversal,
	qaws_scalar input_value,
	unsigned int eval_flags,
	qaws_eval_result_3d* out_result);
```

## Traversal mapping queries

```c
qaws_status qaws_traversal_map_time_to_parameter(
	qaws_traversal const* traversal,
	qaws_scalar time_value,
	qaws_scalar* out_parameter);

qaws_status qaws_traversal_map_distance_to_parameter(
	qaws_traversal const* traversal,
	qaws_scalar distance_value,
	qaws_scalar* out_parameter);

qaws_status qaws_traversal_map_parameter_to_distance(
	qaws_traversal const* traversal,
	qaws_scalar parameter,
	qaws_scalar* out_distance);
```

---

# Optional family-specific inspection API

```c
qaws_status qaws_bezier_get_control_points(
	qaws_curve const* curve,
	void* out_control_points,
	unsigned int point_capacity,
	unsigned int* out_point_count);

qaws_status qaws_bspline_get_knots(
	qaws_curve const* curve,
	qaws_scalar* out_knots,
	unsigned int knot_capacity,
	unsigned int* out_knot_count);

qaws_status qaws_nurbs_get_weights(
	qaws_curve const* curve,
	qaws_scalar* out_weights,
	unsigned int weight_capacity,
	unsigned int* out_weight_count);
```

These functions should fail with `QAWS_STATUS_UNSUPPORTED_OPERATION` if used on the wrong curve type.

---

# Ownership and lifetime rules

## Curves
- created by `qaws_curve_create_*`
- destroyed by `qaws_curve_destroy`
- after creation, input descriptor memory may be released by the caller unless explicitly documented otherwise

## Traversals
- created by `qaws_traversal_create`
- destroyed by `qaws_traversal_destroy`

Recommended policy:
- traversal does not own the source curve
- caller must keep the curve alive as long as traversal exists

---

# Internal design guidance

The following parts should stay internal.

## Internal curve base object

An internal-only example shape:

```c
struct qaws_curve
{
	qaws_curve_kind kind;
	qaws_dimension dimension;
	unsigned int degree;
	unsigned int span_count;
	qaws_range parameter_range;
	void* impl;
};
```

This exact layout should remain private.

## Internal dispatch
The implementation will likely use family-specific evaluators:
- Bézier evaluator
- Hermite evaluator
- Catmull-Rom evaluator
- B-Spline evaluator
- NURBS evaluator
- Trajectory evaluator

## Internal reparameterization
Constant-speed traversal requires internal support for:
- arc-length integration
- inverse lookup
- refinement
- table caching

## Internal solvers
Operations like:
- closest point
- inverse distance mapping
- parameter inversion
- root solving for extrema

should use internal solver utilities, not public solver APIs.

---

# Behavior notes by curve family

## Bézier
Public behavior should emphasize:
- direct control-point definition
- degree-based construction
- easy single-span evaluation
- generalized degree support

## Hermite
Public behavior should emphasize:
- endpoint and derivative constraints
- interpolation-oriented workflows
- cubic and generalized variants

## Catmull-Rom
Public behavior should emphasize:
- interpolation of provided points
- selectable parameterization
- centripetal as the recommended default

## B-Spline
Public behavior should emphasize:
- arbitrary degree
- local control
- non-uniform knot support
- piecewise span-aware behavior

## NURBS
Public behavior should emphasize:
- weighted control points
- rational evaluation
- CAD-friendly representation

## Trajectory
Public behavior should emphasize:
- time-based keying
- optional velocity and acceleration constraints
- close relationship with traversal and motion systems

---

# Minimal v1 surface

A minimal first version of Qaws in C should include:

- scalar and vector types
- status enum
- opaque `qaws_curve`
- opaque `qaws_traversal`
- descriptors for all required curve families
- curve creation and destruction
- generic inspection
- generic evaluation
- arc length query
- sampling
- traversal creation and evaluation
- time/distance/parameter mapping

---

# Summary

The C design for Qaws should present:

- a small, stable public type system
- opaque top-level objects
- explicit descriptor-based construction
- uniform evaluation functions
- a distinct traversal layer
- caller-friendly sampling and inspection
- strong separation between public API and internal numerical machinery

The resulting user mental model should be:

**Define a curve, inspect it, evaluate it, sample it, or traverse it.**
