#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <vector>

#include "Integration.h"
#include "Lerp.h"
#include "LinearMap.h"
#include "LinearPartition.h"
#include "Vector.h"

using Catch::Approx;

namespace
{
constexpr double pi = 3.14159265358979323846;
}

TEST_CASE("Lerp generates inclusive linear sequences", "[util][lerp]")
{
    std::vector< double > values;
    for (double x : Lerp< double >(0., 10., 5))
        values.push_back(x);

    REQUIRE(values.size() == 5);
    for (std::size_t k = 0; k < values.size(); ++k)
        CHECK(values[k] == Approx(2.5 * double(k)));

    // fewer than two points are clamped to two
    std::vector< double > clamped;
    for (double x : Lerp< double >(1., 3., 0))
        clamped.push_back(x);
    REQUIRE(clamped.size() == 2);
    CHECK(clamped[0] == Approx(1.));
    CHECK(clamped[1] == Approx(3.));

    auto rendered = Lerp< double >(0., 1., 3).Render();
    REQUIRE(rendered);
    CHECK(rendered[0] == Approx(0.));
    CHECK(rendered[1] == Approx(0.5));
    CHECK(rendered[2] == Approx(1.));
}

TEST_CASE("LinearMap maps and inverts intervals", "[util][linearmap]")
{
    LinearMap< double > map(0., 10., -1., 1.);

    CHECK(map(0.) == Approx(-1.));
    CHECK(map(5.) == Approx(0.).margin(1e-12));
    CHECK(map(10.) == Approx(1.));

    LinearMap< double > inverse = ~map;
    CHECK(inverse(-1.) == Approx(0.).margin(1e-12));
    CHECK(inverse(0.) == Approx(5.));
    CHECK(inverse(1.) == Approx(10.));
    CHECK(inverse(map(3.)) == Approx(3.));

    LinearMap< double > scale(2., 3.);
    CHECK(scale(4.) == Approx(11.));
    CHECK(scale.scale(4.) == Approx(8.));
}

TEST_CASE("LinearPartition covers the requested range", "[util][partition]")
{
    constexpr int N = 10;
    constexpr std::size_t k = 3;

    std::vector< LinearPartition::Interval > intervals;
    for (auto interval : LinearPartition(N, k))
        intervals.push_back(interval);

    REQUIRE(intervals.size() == k);
    CHECK(intervals.front().low == 0);
    CHECK(intervals.back().high == N - 1);

    std::size_t covered = 0;
    for (std::size_t i = 0; i < intervals.size(); ++i)
    {
        if (i > 0)
            CHECK(intervals[i].low == intervals[i - 1].high + 1);
        CHECK(
          intervals[i].size() ==
          std::size_t(intervals[i].high - intervals[i].low + 1));
        covered += intervals[i].size();
    }
    CHECK(covered == N);

    // explicit lower/upper bounds
    std::vector< LinearPartition::Interval > bounded;
    for (auto interval : LinearPartition(5, 14, 2))
        bounded.push_back(interval);

    REQUIRE(bounded.size() == 2);
    CHECK(bounded.front().low == 5);
    CHECK(bounded.back().high == 14);
    CHECK(bounded[0].size() + bounded[1].size() == 10);
}

TEST_CASE("Vector arithmetic", "[util][vector]")
{
    Vector< double, 2 > a(1., 2.);
    Vector< double, 2 > b(3., 4.);

    CHECK(a + b == Vector< double, 2 >(4., 6.));
    CHECK(b - a == Vector< double, 2 >(2., 2.));
    CHECK(-a == Vector< double, 2 >(-1., -2.));
    CHECK(a * 2. == Vector< double, 2 >(2., 4.));
    CHECK(a / 2. == Vector< double, 2 >(0.5, 1.));

    CHECK(a * b == Approx(11.));
    CHECK(a.Cross(b) == Approx(-2.));
    CHECK(a.Norm2() == Approx(5.));
    CHECK(a.Norm() == Approx(std::sqrt(5.)));
    CHECK(a.Dist(b) == Approx(std::sqrt(8.)));
    CHECK(a.Normalize().Norm() == Approx(1.));
    CHECK(a.Sum() == Approx(3.));

    Vector< double, 3 > c(1., 2., 3.);
    Vector< double, 3 > d(4., 5., 6.);
    CHECK(c.Cross(d) == Vector< double, 3 >(-3., 6., -3.));
}

TEST_CASE("Integration matches analytic values", "[util][integration]")
{
    SECTION("polynomial")
    {
        auto [value, error, evaluations] =
          Integrate< double >([](double x) { return x * x; }, 0., 1., 1e-12);

        CHECK(value == Approx(1. / 3.).margin(1e-9));
        CHECK(error >= 0.);
        CHECK(evaluations > 0);
    }

    SECTION("all quadrature methods")
    {
        const QuadratureMethod methods[] = {
            QuadratureMethod::AdaptiveSimpson,
            QuadratureMethod::AdaptiveBoole,
            QuadratureMethod::AdaptiveGaussLegendre
        };

        for (QuadratureMethod method : methods)
        {
            auto [value, error, evaluations] = Integrate< double >(
              [](double x) { return std::sin(x); }, 0., pi, 1e-10, method);

            CAPTURE(int(method));
            CHECK(value == Approx(2.).margin(1e-7));
            CHECK(error >= 0.);
            CHECK(evaluations > 0);
        }
    }
}

// vim: fenc=utf-8 et:
