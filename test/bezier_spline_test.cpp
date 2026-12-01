#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <array>
#include <cmath>
#include <vector>

#include "BezierCurve.h"
#include "NaturalSpline.h"

using Catch::Approx;

namespace
{

BezierPolyLine< double >
makePolyLine()
{
    BezierPolyLine< double > bpoly;
    bpoly.Append({ 0., 0. }, false);
    bpoly.Append({ 4., 0. }, false);
    bpoly.MakeSegmentSmooth(0);
    return bpoly;
}

} // namespace

TEST_CASE("bezier_spline.BezierSpline", "[bezier]")
{
    BezierPolyLine< float > p;

    p.Append({ 0, 0 }, false);
    p.Append({ 200, 50 }, false);
    p.Insert(1, { 150, 100 }, false);
    p.Insert(1, { 100, 60 }, false);
    p.Insert(1, { 50, 100 }, false);

    REQUIRE(p.GetNumNodes() == 5);
    REQUIRE(p.GetNumSegments() == 4);

    for (std::size_t k = 0; k + 1 < p.GetNumNodes(); ++k)
        p.MakeNodeSmooth(k);

    for (std::size_t k = 1; k + 1 < p.GetNumNodes(); ++k)
        CHECK(p.IsSmoothNode(k));

    BezierCurve< float > S(p);
    REQUIRE(S.GetNumSegments() == 4);
    CHECK(S.GetMinParam() == Approx(0.0f));
    CHECK(S.GetMaxParam() == Approx(4.0f));

    auto first = S.Eval(S.GetMinParam());
    auto last = S.Eval(S.GetMaxParam());
    CHECK(first[0] == Approx(p.Get(0)[0]));
    CHECK(first[1] == Approx(p.Get(0)[1]));
    CHECK(last[0] == Approx(p.Get(p.GetNumNodes() - 1)[0]));
    CHECK(last[1] == Approx(p.Get(p.GetNumNodes() - 1)[1]));

    float t = S.ProjectOn(std::array< float, 2 >{ { 100.0f, 40.0f } });
    CHECK(t >= S.GetMinParam());
    CHECK(t <= S.GetMaxParam());
    auto projected = S.Eval(t);
    CHECK(std::isfinite(projected[0]));
    CHECK(std::isfinite(projected[1]));
}

TEST_CASE("bezier_spline.Copy", "[bezier]")
{
    BezierPolyLine< double > bpoly = makePolyLine();
    BezierCurve< double > original(bpoly);

    REQUIRE(original.GetNumSegments() > 0);

    BezierCurve< double > copy(original);
    BezierCurve< double > assigned;
    assigned = original;

    for (double t :
         Lerp< double >(original.GetMinParam(), original.GetMaxParam(), 9))
    {
        auto expected = original.Eval(t);
        auto copied = copy.Eval(t);
        auto assigned_value = assigned.Eval(t);

        CHECK(copied[0] == Approx(expected[0]));
        CHECK(copied[1] == Approx(expected[1]));
        CHECK(assigned_value[0] == Approx(expected[0]));
        CHECK(assigned_value[1] == Approx(expected[1]));
    }
}

TEST_CASE("bezier_spline_test.Conversion", "[bezier]")
{
    double X[] = { 0, 1, 2, 3, 4 };
    double Y[] = { -10, 5, 3, -1, 5 };
    auto spline = NaturalSpline< double >::Interpolate(X, Y, 5, 3);

    BezierPolyLine< double > bpoly(spline);
    BezierCurve< double > bcurve(bpoly);

    REQUIRE(bcurve.GetNumSegments() == 4);
    CHECK(bcurve.GetMinParam() == Approx(0.));
    CHECK(bcurve.GetMaxParam() == Approx(4.));

    for (double t : Lerp< double >(0., 4., 41))
    {
        auto p = bcurve.Eval(t);
        CHECK(p[0] == Approx(t).margin(1e-9));
        CHECK(p[1] == Approx(spline.Eval(t)).margin(1e-9));
    }
}

TEST_CASE("bezier_spline_test.Conversion2", "[bezier]")
{
    double X[] = { -10, 5, 13, 47, 50 };
    double Y[] = { -10, -50, 13, -60, 0 };
    auto spline = NaturalSpline< double >::Interpolate(X, Y, 5, 3);

    BezierPolyLine< double > bpoly(spline);
    BezierCurve< double > bezier(bpoly);

    REQUIRE(bezier.GetNumSegments() == 4);

    auto first = bezier.Eval(bezier.GetMinParam());
    auto last = bezier.Eval(bezier.GetMaxParam());
    CHECK(first[0] == Approx(X[0]).margin(1e-9));
    CHECK(first[1] == Approx(Y[0]).margin(1e-9));
    CHECK(last[0] == Approx(X[4]).margin(1e-9));
    CHECK(last[1] == Approx(Y[4]).margin(1e-9));

    for (double t :
         Lerp< double >(bezier.GetMinParam(), bezier.GetMaxParam(), 41))
    {
        auto p = bezier.Eval(t);
        CHECK(p[1] == Approx(spline.Eval(p[0])).margin(1e-8));
    }
}

TEST_CASE("bezier_spline_test.Subdivision", "[bezier]")
{
    double X[] = { 0, 1, 2, 3, 4 };
    double Y[] = { -10, 5, 3, -1, 5 };
    auto spline = NaturalSpline< double >::Interpolate(X, Y, 5, 3);

    BezierPolyLine< double > bpoly(spline);
    BezierCurve< double > bcurve(bpoly);

    REQUIRE(bpoly.GetNumNodes() == 5);

    CHECK_FALSE(bpoly.Subdivide(0, 0.0));
    CHECK_FALSE(bpoly.Subdivide(0, 1.0));
    CHECK_FALSE(bpoly.Subdivide(99, 0.5));

    REQUIRE(bpoly.Subdivide(0, 0.7));
    CHECK(bpoly.GetNumNodes() == 6);

    BezierCurve< double > subdivided(bpoly);
    REQUIRE(subdivided.GetNumSegments() == 5);

    for (double t :
         Lerp< double >(bcurve.GetMinParam(), bcurve.GetMaxParam(), 21))
    {
        auto p = bcurve.Eval(t);
        double t_proj = subdivided.ProjectOn(p);
        auto q = subdivided.Eval(t_proj);
        CHECK(std::hypot(q[0] - p[0], q[1] - p[1]) < 1e-6);
    }
}

TEST_CASE("bezier_spline_test.MoveSegment", "[bezier]")
{
    BezierPolyLine< double > bpoly;

    bpoly.Append({ 85, 241 }, false);
    bpoly.Append({ 210, 160 }, false);
    bpoly.MoveRightCtrlTo(0, { 20, 155 });
    bpoly.MoveLeftCtrlTo(1, { 193, 85 });

    bpoly.MoveSegmentTo(0.8, { 150, 120 });

    BezierCurve< double > bcurve(bpoly);
    auto v = bcurve.Eval(0.8);

    CHECK(v[0] == Approx(150.).margin(1e-9));
    CHECK(v[1] == Approx(120.).margin(1e-9));
}

TEST_CASE("bezier_spline_test.Render", "[bezier]")
{
    double X[] = { 0, 1, 2, 3, 4 };
    double Y[] = { -10, 5, 3, -1, 5 };
    auto spline = NaturalSpline< double >::Interpolate(X, Y, 5, 3);

    BezierPolyLine< double > bpoly(spline);
    std::vector< Vector< double, 2 > > path = bpoly.ToPath(0.01);

    REQUIRE(path.size() >= 2);
    CHECK(path.front() == bpoly.Get(0));
    CHECK(path.back() == bpoly.Get(bpoly.GetNumSegments()));

    for (const auto& point : path)
    {
        CHECK(std::isfinite(point[0]));
        CHECK(std::isfinite(point[1]));
    }
}

// vim: fenc=utf-8 et:
