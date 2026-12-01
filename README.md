# Splines

A header-only C++20 library for spline approximation, interpolation, Bézier
curves, numerical integration, and polynomial root finding.

The library is organized around segment-wise polynomial curves and provides
natural cubic splines, least-squares regression splines with cross-validated
segment selection, and 2D cubic Bézier polylines. It has no compiled component:
consume it by adding `include/` to your include path or by linking the provided
CMake interface library target.

## Features

- Natural cubic spline interpolation
- Least-squares regression splines with configurable degree, continuity,
  periodicity, and segment count
- Cross-validated selection of the number of spline segments
- Evaluation, derivatives, definite integrals, arc length, real roots, and
  monotonicity tests for piecewise polynomial curves
- 2D cubic Bézier polylines and parametric Bézier curves, including smoothing,
  subdivision, control point manipulation, closest-point projection, and
  polyline conversion
- Polynomial root finding using a companion matrix and shifted QR iteration,
  plus closed-form linear/quadratic/cubic roots
- Householder QR factorization and constrained least-squares solvers
- Adaptive Simpson, Boole, and Gauss–Legendre quadrature
- Optional interactive GUI based on Dear ImGui for editing Bézier
  polylines and exploring `CrossValidatedFit`

## CMake options

| Option        | Default | Description                                              |
| ------------- | ------- | -------------------------------------------------------- |
| `ENABLE_ASAN` | `ON`    | Build with AddressSanitizer                              |
| `BUILD_GUI`   | `OFF`   | Build the interactive Bézier / CrossValidatedFit GUI     |

## Using the library

The project defines the header-only interface target `Splines` with the alias
`Splines::Splines`:

```cmake
add_subdirectory(path/to/splines)

target_link_libraries(my_target PRIVATE Splines::Splines)
```

Alternatively, add `splines/include` to your include path directly.

## Usage examples

### Natural cubic spline interpolation

```cpp
#include "NaturalSpline.h"

#include <cstdio>

int main()
{
    double x[] = { 0., 1., 2., 3., 4. };
    double y[] = { -10., 5., 3., -1., 5. };

    auto spline = NaturalSpline<double>::Interpolate(x, y, 5, 3);
    if (!spline)
        return 1;

    double value = spline(1.5);        // evaluate at x = 1.5
    double slope = spline(1.5, 1);     // first derivative at x = 1.5
    double area = spline.Integrate(0., 4.);
    double length = spline.Length(0., 4., 1e-8);

    auto derivative = spline.Diff(1);  // spline representing s'(x)

    std::printf("%g %g %g %g %g\n",
                value, slope, area, length, derivative(1.5));
}
```

### Regression splines and cross-validation

```cpp
#include "NaturalSpline.h"

// Fixed number of segments, C1 continuity, cubic segments.
auto fit = NaturalSpline<double>::Fit(
  x, y, n, segment_starts, num_segments, /*C=*/1, /*D=*/3, /*periodic=*/false);

// Let cross-validation choose the number of segments (up to 20).
auto auto_fit = NaturalSpline<double>::CrossValidatedFit(
  x, y, n, /*C=*/1, /*D=*/3, /*periodic=*/false, /*Smax=*/20);
```

### Real roots and monotonicity

```cpp
#include "NaturalSpline.h"

double zeros[3];
int count = spline.RealRoots(/*segment=*/0, zeros);

bool monotonic = spline.IsMonotonic();
bool monotonic_on_interval = spline.IsMonotonic(-1., 2.);
```

### Bézier polylines and curves

```cpp
#include "BezierCurve.h"
#include "BezierPolyLine.h"

BezierPolyLine<double> poly;
poly.Append({ 0., 0. }, false);
poly.Append({ 4., 3. }, false);
poly.Append({ 8., 0. }, false);
poly.MakeNodeSmooth(1);

BezierCurve<double> curve(poly);

auto point = curve.Eval(0.5);                    // std::array<double, 2>
double t = curve.ProjectOn({ 5., 1. });          // closest point parameter
auto closest = curve.Eval(t);

// Convert any Curve<T> (for example the NaturalSpline<double> from above)
// into Bézier form.
BezierPolyLine<double> bezier_poly(spline);
BezierCurve<double> bezier_curve(bezier_poly);
```

The parameter domain of a `BezierCurve` is
`[GetMinParam(), GetMaxParam()]`; for a polyline it is `[0, numSegments]`.

### Numerical integration

```cpp
#include "Integration.h"

auto [value, error, evaluations] =
  Integrate<double>([](double x) { return x * x; }, 0., 1., 1e-10);
```

## Header overview

| Header                    | Contents                                                        |
| ------------------------- | --------------------------------------------------------------- |
| `Vector.h`                | Fixed-size vectors and matrices                                 |
| `Lerp.h`                  | Linear sequence / interpolation iteration                       |
| `LinearMap.h`             | Affine mapping between intervals                                |
| `LinearPartition.h`       | Partition of an index range into intervals                      |
| `Integration.h`           | Adaptive Simpson, Boole, and Gauss–Legendre quadrature          |
| `Curve.h`                 | Piecewise polynomial curve base class                           |
| `NaturalSpline.h`         | Natural cubic interpolation and regression splines              |
| `ParametricCurve.h`       | Multi-dimensional parametric curve and closest-point projection |
| `BezierPolyLine.h`        | 2D cubic Bézier polyline model and editing operations           |
| `BezierCurve.h`           | Parametric Bézier curve wrapper                                 |
| `Polynomials.h`           | Linear/quadratic/cubic roots, companion matrix, shifted QR      |
| `QR.h`                    | Householder QR, matrix reconstruction, least-squares helpers    |
| `LeastSquares.h`          | Constrained least-squares solver                                |
| `ConstraintSet.h`         | Linear inequality constraints                                  |
| `FixedPoint.h`            | `Q<I,F>` fixed-point arithmetic                                 |

`Polynomials.h` and `QR.h` are part of the `Splines` interface target.

## License

This project is licensed under the Mozilla Public License 2.0. See
[`LICENSE`](LICENSE) for the full text.
