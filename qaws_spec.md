# Qaws Specification

## Overview

**Qaws (قوس)** is a unified curve system for 2D and 3D.
It lets users define curves, evaluate them consistently, inspect their shape, sample them, and move along them with parameter-based, constant-speed, or acceleration-based traversal.

The main design principle is:

**Qaws is a curve-evaluation library first, and a motion/traversal library second.**

This keeps simple curve evaluation easy, while still supporting constant-speed and acceleration-aware traversal.

---

# Architecture

Qaws should have three layers:

1. **Core**  
	Stable concepts and data model shared by everything.

2. **Internal**  
	Implementation details, numerical methods, caches, basis conversion, solvers, and specialized evaluators.

3. **Public API**  
	The user-facing surface for creating curves, evaluating them, sampling them, and traversing them.

---

# 1. Core

The **Core** is the semantic foundation of Qaws.
It should be small, stable, and curve-family-agnostic.

## 1.1 Scalar and dimension model
Qaws should support:
- 2D curves
- 3D curves
- a configurable scalar type

This gives one consistent model for all supported families.

## 1.2 Parameter model
Every curve in Qaws should have:
- a parameter domain
- local span domains for piecewise curves
- optional time-domain interpretation for trajectories

This is important because Qaws must separate:
- **curve parameter**
- **distance along curve**
- **time along motion**

These are related, but they are not the same thing.

## 1.3 Curve categories
The Core should define the main conceptual categories:
- polynomial curves
- interpolating curves
- spline curves
- rational spline curves
- trajectory curves
- piecewise curves

This gives the whole library a consistent internal language.

## 1.4 Evaluation model
Every curve family should map to one shared evaluation concept.

An evaluation should be able to describe:
- position
- first derivative
- second derivative
- third derivative
- optional derived geometric information

This unified model is the heart of Qaws.

It means Bézier, Hermite, Catmull–Rom, B-Spline, NURBS, and Trajectory curves all feel the same from the outside.

## 1.5 Continuity model
The Core should describe continuity in a standard way:
- positional continuity
- tangent continuity
- curvature continuity
- piecewise continuity at joints

This matters for both modeling and motion.

## 1.6 Traversal model
Traversal should be a Core concept, but not mixed into geometry.

The Core should define abstract traversal styles such as:
- raw parameter traversal
- arc-length traversal
- constant-speed traversal
- acceleration-driven traversal

This allows the same curve to be used for:
- geometry processing
- animation
- simulation
- camera paths
- robotics-like path following

## 1.7 Sampling model
The Core should define sampling policies:
- uniform in parameter
- uniform in arc length
- adaptive by curvature
- adaptive by error tolerance

## 1.8 Validation model
The Core should define common validity concepts:
- invalid degree
- invalid knot vector
- invalid control-point count
- invalid weights
- degenerate spans
- non-invertible traversal mapping where relevant

This gives Qaws a consistent error story.

---

# 2. Internal

The **Internal** layer is where Qaws becomes robust, fast, and configurable.
Users should benefit from it, but not depend on it directly.

## 2.1 Basis evaluators
Each family should have its own specialized evaluator backend.

Examples:
- Bézier evaluator
- Hermite evaluator
- Catmull–Rom evaluator
- B-Spline evaluator
- NURBS evaluator
- Trajectory evaluator

They all feed the same Core evaluation model.

The user should not need to care how each one works internally.

## 2.2 Span management
Piecewise curves need strong internal span handling.

This should include:
- finding the active span
- converting global parameter to local parameter
- handling boundaries robustly
- closed and periodic wraparound

This is especially important for B-Splines, NURBS, Catmull–Rom chains, and multi-segment trajectories.

## 2.3 Knot and parameterization engine
Qaws should internally manage:
- uniform knot structures
- non-uniform knot structures
- rational weighting support
- Catmull–Rom parameterization strategies
- trajectory key-time spacing

This is one of the major reasons to keep Internal separate from Public API.

## 2.4 Reparameterization engine
This is critical for the constant-speed goal.

The Internal layer should own:
- arc-length estimation
- distance-to-parameter lookup
- parameter-to-distance lookup
- numerical inversion
- table-based acceleration
- refinement strategies

This engine should be reusable across all curve families.

## 2.5 Motion profile engine
Constant speed and constant acceleration should be implemented here.

Internally, Qaws should support:
- constant-speed profiles
- constant-acceleration profiles
- accelerate-cruise-decelerate profiles
- optional future jerk-limited profiles

This layer should sit above geometric evaluation and below the Public traversal API.

## 2.6 Polynomial and rational math utilities
Internal math infrastructure should include:
- polynomial evaluation helpers
- derivative generation
- basis conversion
- rational derivative handling
- stable normalization and tolerance handling

This is where research-inspired evaluation and root-solving work belongs.

## 2.7 Numerical solvers
Qaws should have a small, robust internal solver toolbox for operations such as:
- inverse arc-length mapping
- closest-point projection
- extrema queries
- event solving
- monotonic interval refinement

This is essential for making advanced features reliable.

## 2.8 Caches and precomputation
For performance, Internal should support optional caches such as:
- precomputed span coefficients
- derivative coefficients
- arc-length lookup tables
- adaptive sampling caches
- span lookup acceleration structures

These should be transparent to the public user.

## 2.9 Validation and diagnostics
Internal should contain:
- sanity checks
- debug diagnostics
- invariant checking
- numeric fallback paths
- precision warnings when useful

This helps make Qaws trustworthy without cluttering the Public API.

---

# 3. Public API

The **Public API** is what users of Qaws actually touch.
It should be simple, consistent, and discoverable.

The design principle should be:

**Simple things are obvious. Advanced things are possible.**

## 3.1 Public API shape
The user-facing surface should be organized around a few clear modules:
- curve types
- evaluation
- traversal
- sampling
- inspection
- optional conversion/build utilities

That is enough for most workflows.

## 3.2 Public curve families
Qaws should publicly expose these curve families as first-class types:

### Bézier
- Quadratic Bézier
- Cubic Bézier
- Generalized Bézier

### Hermite
- Cubic Hermite
- Generalized Hermite

### Catmull–Rom
- Cubic Catmull–Rom
- parameterization choice exposed publicly
- centripetal should be the recommended default

### B-Spline
- Uniform Cubic B-Spline
- Generalized Non-Uniform B-Spline

### NURBS
- Generalized Non-Uniform Rational B-Spline

### Trajectory
- Cubic Trajectory
- Generalized Trajectory

These should all behave similarly from the evaluation side.

## 3.3 Public construction model
Users should be able to create curves from:
- control points
- control points plus tangents
- control points plus knot vectors
- control points plus weights
- key positions plus time or motion constraints

Construction should be declarative and explicit.

The public model should clearly show what defines each curve:
- Bézier: control points
- Hermite: endpoints and derivatives
- Catmull–Rom: interpolation points and parameterization
- B-Spline: degree, control points, knot vector
- NURBS: degree, control points, knot vector, weights
- Trajectory: keys, timing, optional derivative constraints

## 3.4 Public evaluation API
This should be the most important part of Qaws.

Users should be able to ask for:
- position at parameter
- position plus derivatives
- evaluation on a specific span
- evaluation on a whole piecewise curve
- evaluation using native parameter
- evaluation using distance or time through traversal wrappers

This should feel uniform across all families.

## 3.5 Public traversal API
This should be the second major feature group.

Users should be able to traverse a curve by:
- parameter
- arc length
- time

And choose a motion style such as:
- raw parameter progression
- constant speed
- constant acceleration
- accelerate then decelerate

This should not require changing the curve itself.

The user should think:
- "this is my shape"
- "this is how I want to move along it"

That separation is extremely important.

## 3.6 Public sampling API
Users should be able to sample curves using simple policies:
- sample by count in parameter space
- sample by count in arc length
- sample adaptively for approximation
- sample for motion playback

Sampling should work on every family with the same overall shape.

## 3.7 Public inspection API
Users should be able to inspect:
- degree
- dimension
- parameter range
- span count
- continuity
- open / closed / periodic state
- total arc length
- knot vector presence
- rational / non-rational state

This makes Qaws useful not only for evaluation, but also for tools and editors.

## 3.8 Public analysis helpers
Qaws should also expose common derived queries:
- tangent
- curvature
- torsion in 3D
- speed
- acceleration along traversal
- bounds / approximate bounds
- closest point
- nearest parameter estimate

These are natural extensions of evaluation.

## 3.9 Public error model
The public error model should be predictable.

Failures should clearly communicate issues such as:
- invalid curve definition
- unsupported operation for a curve type
- invalid traversal request
- failed inversion due to degeneracy
- out-of-range parameter use when clamping is disabled

The user should never have to guess whether the geometry is bad or the traversal request is bad.

---

# Recommended public feel of Qaws

Qaws should feel like this in practice.

## A. Geometry-first usage
A user creates a curve and evaluates it directly.

This is the default, simplest workflow.

## B. Motion-on-top usage
A user takes an existing curve and wraps it in a traversal profile:
- constant speed
- constant acceleration
- timed trajectory

This is the second workflow.

## C. Tooling and inspection usage
A user asks:
- what kind of curve is this?
- how many spans does it have?
- what is its length?
- sample it for drawing
- inspect its continuity

This is the third workflow.

Those three workflows should cover almost everything.

---

# What should stay out of the Public API

To keep Qaws clean, the following should stay internal:
- solver details
- root-finding variants
- basis conversion machinery
- polynomial backend choices
- lookup-table implementation details
- cache invalidation mechanics
- tolerance heuristics
- fallback strategies

Users should see capabilities, not machinery.

---

# Recommended mental model for Qaws

You can describe Qaws to users like this:

**Qaws defines curves once, then evaluates and traverses them many ways.**

That is the right level of abstraction.

---

# Final recommended structure

## Core
The mathematical and semantic foundation:
- dimension and scalar model
- parameter and span model
- evaluation model
- continuity model
- traversal model
- sampling model
- validation model

## Internal
The engine room:
- family-specific evaluators
- span lookup
- knot and parameterization logic
- reparameterization
- motion profiles
- polynomial/rational math
- numerical solvers
- caches
- diagnostics

## Public API
The user-facing library surface:
- curve families
- construction
- evaluation
- traversal
- sampling
- inspection
- analysis helpers
- clear error behavior
