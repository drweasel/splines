#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <memory>
#include <tuple>

#include "Integration.h"
#include "NaturalSpline.h"

using Catch::Approx;

namespace
{

constexpr double pi = 3.14159265358979323846;

double
groundTruth(double x)
{
    return std::cos(2. * x + 0.3) + std::sin(x - 0.2);
}

// Deterministic, smooth pseudo-noise (avoids platform-dependent <random>
// distributions in the test data).
double
pseudoNoise(double x)
{
    return 0.05 * std::sin(17. * x) + 0.02 * std::cos(31. * x);
}

} // namespace

TEST_CASE("NaturalSpline.Interpolate reproduces its samples", "[spline]")
{
    constexpr int N = 20;
    double x[N];
    double y[N];

    for (int k = 0; k < N; ++k)
    {
        x[k] = 2. * pi * double(k) / double(N - 1);
        y[k] = groundTruth(x[k]);
    }

    auto spline = NaturalSpline< double >::Interpolate(x, y, N, 3);
    REQUIRE(bool(spline));
    REQUIRE(spline.GetNumSegments() == N - 1);

    for (int k = 0; k < N; ++k)
        CHECK(spline(x[k]) == Approx(y[k]).margin(1e-9));

    // A natural cubic spline is C0, C1 and C2 continuous.
    for (unsigned int s = 1; s < spline.GetNumSegments(); ++s)
    {
        CHECK(spline.IsContinuous(s, 0, 1e-8));
        CHECK(spline.IsContinuous(s, 1, 1e-8));
        CHECK(spline.IsContinuous(s, 2, 1e-8));
    }
}

TEST_CASE("NaturalSpline.Interpolate clamps the polynomial degree", "[spline]")
{
    SECTION("two samples produce a linear spline")
    {
        double x[] = { 0., 2. };
        double y[] = { 1., 5. };

        auto spline = NaturalSpline< double >::Interpolate(x, y, 2, 3);
        REQUIRE(bool(spline));
        REQUIRE(spline.GetNumSegments() == 1);
        CHECK(spline.GetDegree(0) == 1);

        CHECK(spline(0.) == Approx(1.).margin(1e-12));
        CHECK(spline(1.) == Approx(3.).margin(1e-12));
        CHECK(spline(2.) == Approx(5.).margin(1e-12));
    }

    SECTION("three samples produce a quadratic spline")
    {
        double x[] = { 0., 1., 2. };
        double y[] = { 0., 1., 4. };

        auto spline = NaturalSpline< double >::Interpolate(x, y, 3, 3);
        REQUIRE(bool(spline));
        REQUIRE(spline.GetNumSegments() == 2);
        CHECK(spline.GetDegree(0) == 2);

        for (int k = 0; k < 3; ++k)
            CHECK(spline(x[k]) == Approx(y[k]).margin(1e-12));
    }
}

TEST_CASE("NaturalSpline differentiates and integrates exactly", "[spline]")
{
    // y(x) = x is reproduced exactly by a linear spline.
    double x[] = { 0., 1., 2., 3. };
    double y[] = { 0., 1., 2., 3. };

    auto spline = NaturalSpline< double >::Interpolate(x, y, 4, 1);
    REQUIRE(bool(spline));
    REQUIRE(spline.GetNumSegments() == 3);

    auto derivative = spline.Diff(1);
    for (double t : Lerp< double >(0., 3., 13))
    {
        CHECK(derivative(t) == Approx(1.).margin(1e-12));
        CHECK(spline(t, 1) == Approx(1.).margin(1e-12));
    }

    // integral of x over [0, 3] is 4.5
    CHECK(spline.Integrate(0., 3.) == Approx(4.5).margin(1e-12));

    // length of the line y = x over [0, 3] is 3*sqrt(2)
    CHECK(
      spline.Length(0., 3., 1e-10) == Approx(3. * std::sqrt(2.)).epsilon(1e-9));

    // the analytic and numerical integrals agree
    auto [integral, error, evaluations] =
      Integrate< double >([&](double t) { return spline(t); }, 0., 3., 1e-10);
    CHECK(integral == Approx(spline.Integrate(0., 3.)).margin(1e-8));
    CHECK(error >= 0.);
    CHECK(evaluations > 0);
}

TEST_CASE("NaturalSpline.CrossValidatedFit is deterministic", "[spline][fit]")
{
    constexpr int N = 100;
    double x[N];
    double y[N];

    for (int k = 0; k < N; ++k)
    {
        x[k] = 2. * pi * double(k) / double(N - 1);
        y[k] = groundTruth(x[k]) + pseudoNoise(x[k]);
    }

    auto spline =
      NaturalSpline< double >::CrossValidatedFit(x, y, N, 1, 3, false, 20);

    REQUIRE(bool(spline));
    CHECK(spline.GetNumSegments() >= 1);
    CHECK(spline.GetNumSegments() <= 20);

    // C0 and C1 continuity for the requested continuity level.
    for (unsigned int s = 1; s < spline.GetNumSegments(); ++s)
    {
        CHECK(spline.IsContinuous(s, 0, 1e-6));
        CHECK(spline.IsContinuous(s, 1, 1e-6));
    }

    double mse = 0.;
    int count = 0;
    for (double t : Lerp< double >(x[0], x[N - 1], 200))
    {
        double e = spline(t) - groundTruth(t);
        mse += e * e;
        ++count;
    }
    mse /= double(count);

    CAPTURE(mse);
    CHECK(mse < 0.01);
}

// vim: fenc=utf-8 et:
