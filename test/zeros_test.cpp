#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <memory>

#include "Curve.h"
#include "NaturalSpline.h"

using Catch::Approx;

TEST_CASE(
  "Curve.RealRoots finds roots for each segment degree",
  "[curve][roots]")
{
    const double X[2] = { 0., 1. };
    double zeros[3] = {};

    SECTION("linear")
    {
        const double C[1][4] = { { -1., 2., 0., 0. } }; // 2t - 1
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.GetDegree(0) == 1);
        REQUIRE(curve.RealRoots(0, zeros) == 1);
        CHECK(zeros[0] == Approx(0.5).margin(1e-12));
    }

    SECTION("quadratic")
    {
        const double C[1][4] = { { -0.25, 0., 1., 0. } }; // t^2 - 0.25
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.GetDegree(0) == 2);
        REQUIRE(curve.RealRoots(0, zeros) == 1);
        CHECK(zeros[0] == Approx(0.5).margin(1e-12));
    }

    SECTION("cubic with three real roots")
    {
        // (t - 0.25)(t - 0.5)(t - 0.75)
        const double C[1][4] = { { -0.09375, 0.6875, -1.5, 1. } };
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.GetDegree(0) == 3);
        REQUIRE(curve.RealRoots(0, zeros) == 3);
        std::sort(zeros, zeros + 3);
        CHECK(zeros[0] == Approx(0.25).margin(1e-10));
        CHECK(zeros[1] == Approx(0.50).margin(1e-10));
        CHECK(zeros[2] == Approx(0.75).margin(1e-10));
    }

    SECTION("cubic with one real root")
    {
        // t^3 + t = t (t^2 + 1)
        const double C[1][4] = { { 0., 1., 0., 1. } };
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.GetDegree(0) == 3);
        REQUIRE(curve.RealRoots(0, zeros) == 1);
        CHECK(zeros[0] == Approx(0.).margin(1e-12));
    }
}

TEST_CASE(
  "Curve.RealRoots treats the segment interval as half-open",
  "[curve][roots]")
{
    const double X[2] = { 0., 1. };
    double zeros[3] = {};

    SECTION("root at the lower bound is included")
    {
        const double C[1][4] = { { 0., 1., 0., 0. } }; // t
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.RealRoots(0, zeros) == 1);
        CHECK(zeros[0] == Approx(0.).margin(1e-12));
    }

    SECTION("root at an interior upper bound is excluded")
    {
        const double X2[3] = { 0., 1., 2. };
        const double C[2][4] = { { -1., 1., 0., 0. },
                                 { -1., 1., 0., 0. } }; // t - 1
        const Curve< double > curve(2, X2, C);

        CHECK(curve.RealRoots(0, zeros) == 0);
    }

    SECTION("the last segment includes its upper bound")
    {
        const double C[1][4] = { { -1., 1., 0., 0. } }; // t - 1
        const Curve< double > curve(1, X, C);

        REQUIRE(curve.RealRoots(0, zeros) == 1);
        CHECK(zeros[0] == Approx(1.).margin(1e-12));
    }

    SECTION("root below the segment is excluded")
    {
        const double C[1][4] = { { 1., 1., 0., 0. } }; // t + 1
        const Curve< double > curve(1, X, C);

        CHECK(curve.RealRoots(0, zeros) == 0);
    }

    SECTION("zero polynomial has no roots")
    {
        const double C[1][4] = { { 0., 0., 0., 0. } };
        const Curve< double > curve(1, X, C);

        CHECK(curve.GetDegree(0) == 0);
        CHECK(curve.RealRoots(0, zeros) == 0);
    }
}

TEST_CASE(
  "Curve.RealRoots offsets roots by the segment abscissa",
  "[curve][roots]")
{
    const double X[3] = { 0., 1., 2. };
    const double C[2][4] = { { -0.5, 1., 0., 0. }, { -0.5, 1., 0., 0. } };
    const Curve< double > curve(2, X, C);

    double zeros[3] = {};

    REQUIRE(curve.RealRoots(0, zeros) == 1);
    CHECK(zeros[0] == Approx(0.5).margin(1e-12));

    REQUIRE(curve.RealRoots(1, zeros) == 1);
    CHECK(zeros[0] == Approx(1.5).margin(1e-12));
}

TEST_CASE(
  "NaturalSpline detects monotonicity and segment roots",
  "[spline][roots]")
{
    auto x = std::make_unique< double[] >(10);
    auto y = std::make_unique< double[] >(10);

    int i = 0;
    for (double xi : Lerp< double >(-5., +5., 10))
        x[i++] = xi;

    y[0] = 0.0;
    y[1] = 1.0;
    y[2] = 1.5;
    y[3] = -2.0;
    y[4] = 0.5;
    y[5] = -1.0;
    y[6] = 1.;
    y[7] = 0.5;
    y[8] = 0.1;
    y[9] = 0.0;

    auto spline = NaturalSpline< double >::Interpolate(x.get(), y.get(), 10, 3);
    auto Dspline = spline.Diff(1);

    REQUIRE(bool(spline));

    CHECK_FALSE(spline.IsMonotonic());
    CHECK(spline.IsMonotonic(-5, -3.15));
    CHECK(spline.IsMonotonic(-3.1, -1.65));
    CHECK_FALSE(spline.IsMonotonic(-5, -1.65));
    CHECK(spline.IsMonotonic(-1.55, -0.5));
    CHECK_FALSE(spline.IsMonotonic(-1.55, 0.5));

    const int segment[] = { 1, 3, 4, 5, 6 };
    const double expected[] = {
        -3.12389, -1.64096, -0.468429, 0.57857, 1.94933
    };
    const int no_root_segment[] = { 0, 2, 7, 8 };

    for (int k = 0; k < 5; ++k)
    {
        double zeros[3] = {};
        REQUIRE(Dspline.RealRoots(segment[k], zeros) == 1);
        CHECK(zeros[0] == Approx(expected[k]).margin(1e-4));
        CHECK(std::abs(Dspline(zeros[0])) < 1e-8);
    }

    for (int k = 0; k < 4; ++k)
    {
        double zeros[3] = {};
        CHECK(Dspline.RealRoots(no_root_segment[k], zeros) == 0);
    }
}

// vim: fenc=utf-8 et:
