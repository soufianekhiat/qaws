# Release Readiness

Gap analysis for public release of Qaws v1.0.

---

## Critical

| Gap | Status | Why |
|---|---|---|
| CI/CD pipeline | **done** | GitHub Actions: Linux + macOS + Windows, f32/f64 matrix (6 jobs). Badges in README |
| CHANGELOG.md | **done** | v1.0.0 release notes with all features documented |
| Clean working tree | pending | Untracked files in root (`todo.md`, `missing.md`, `future.md`, `qaws_design.md`, `qaws_spec.md`, `test_out.txt`) — commit as internal docs, move to `docs/internal/`, or gitignore |

---

## High

| Gap | Status | Why |
|---|---|---|
| Binary serialization | not implemented | No way to persist/load curves across sessions |
| JSON export/import | not implemented | Human-readable interchange — needed for tooling and debugging |
| Version bump | **done** | CMakeLists.txt bumped to `1.0.0` |
| CONTRIBUTING.md | **done** | Created with build instructions, code style, test guide, PR guidelines |
| API docs for undocumented headers | **done** | All 13 headers now have standalone doc pages in `docs/api/` |

---

## Medium

| Gap | Status | Why |
|---|---|---|
| Benchmark suite | not implemented | Performance claims without numbers. Users want to compare |
| Fuzzing harness | not implemented | Curve creation takes untrusted input (control points, knots) — fuzzing catches edge cases |
| `.clang-format` | missing | Contributors need formatting consistency |
| Monolithic test file | **done** | Split into 31 files (`00_status.c` .. `30_obj_surfaces.c`) + `test_common.h` |
| HLSL/GLSL/Halide CI | not tested | Shader/Halide code written but never compiled in automation |

---

## Low (post-1.0)

| Gap | Status | Why |
|---|---|---|
| C++ wrapper header | not implemented | Convenience for C++ consumers |
| Python bindings | not implemented | Research/visualization audience |
| WebAssembly build | not implemented | Browser-based tools |
| Doxygen / auto-generated API ref | not implemented | Current markdown docs are sufficient for launch |

---

## What's already solid

- **13 curve families + 5 surface types** — all implemented, all tested
- **138 tests, 1,189 assertions** — zero TODOs/FIXMEs in source
- **4 backends** at 22/22 core function parity (C, HLSL, GLSL, Halide)
- **CMake install rules**, pkg-config, CMake config export
- **MIT license** present
- **Zero external dependencies** — C11 standard library only
- **Custom allocator** support, **SIMD batch eval**, **stack-allocated inline curves**
- **Comprehensive docs** for core APIs (overview, curve families, evaluation, sampling, traversal, inspection, backends, surfaces, building, error handling, feature matrix)
- **Multi-backend examples** (7 shader/Halide examples)
- **Operations**: split, join, offset, reverse, degree elevation/reduction, arc-length reparameterization
- **Conversions**: Hermite→Bezier, Catmull-Rom→Bezier, Bezier→B-Spline, B-Spline→NURBS
- **Import/export**: SVG path, polyline, B-spline fitting
