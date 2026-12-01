#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <cmath>
#include <complex>

#include "Polynomials.h"
#include "QR.h"

namespace
{

using C = std::complex< double >;

bool
hasValue(const C* values, int n, const C& expected, double tolerance)
{
    for (int k = 0; k < n; ++k)
        if (std::abs(values[k] - expected) <= tolerance)
            return true;
    return false;
}

} // namespace

TEST_CASE("HessenbergEig finds known eigenvalues", "[polynomials][eigen]")
{
    // Row-major upper Hessenberg test matrix.
    C H[] = { 1, 9, 3, 6, 5, 7, 2,  2, 5, 3, 0, 4, 3,
              1, 2, 0, 0, 8, 7, -7, 0, 0, 0, 9, 2 };
    C W[5];

    REQUIRE(HessenbergEig< double >(H, 5, W));

    const C expected[] = { { 13.18185698, 0. },
                           { 3.29192474, 8.26937434 },
                           { 3.29192474, -8.26937434 },
                           { -6.18904782, 0. },
                           { 1.42334137, 0. } };

    for (const C& eigenvalue : expected)
    {
        CAPTURE(eigenvalue.real(), eigenvalue.imag());
        CHECK(hasValue(W, 5, eigenvalue, 1e-6));
    }
}

TEST_CASE("HessenbergEig handles 1x1 and 2x2 matrices", "[polynomials][eigen]")
{
    SECTION("1x1")
    {
        C H[] = { C(2., 0.) };
        C W[1];

        REQUIRE(HessenbergEig< double >(H, 1, W));
        CHECK(W[0] == C(2., 0.));
    }

    SECTION("2x2 with complex conjugate eigenvalues")
    {
        C H[] = { C(1., 0.), C(-1., 0.), C(1., 0.), C(1., 0.) };
        C W[2];

        REQUIRE(HessenbergEig< double >(H, 2, W));
        CHECK(hasValue(W, 2, C(1., 1.), 1e-12));
        CHECK(hasValue(W, 2, C(1., -1.), 1e-12));
    }
}

TEST_CASE("PolynomialRoots recovers known roots", "[polynomials][roots]")
{
    // Ascending coefficients of 99x^7 + 3.5x^6 + 2x^5 + x^4 + 3x^3
    // + 42x^2 + 8x + 5.
    double a[] = { 5, 8, 42, 3, 1, 2, 3.5, 99 };
    constexpr int N = (int)(sizeof(a) / sizeof(a[0]));
    C w[N - 1];
    double work[(N - 1) * (N - 1)] = {};

    REQUIRE(PolynomialRoots(a, N, w, work));

    const C expected[] = {
        { 0.72511201, 0.50100956 },   { 0.72511201, -0.50100956 },
        { -0.82720932, 0. },          { -0.23605597, 0.76637725 },
        { -0.23605597, -0.76637725 }, { -0.09312814, 0.33697588 },
        { -0.09312814, -0.33697588 }
    };

    for (const C& root : expected)
    {
        CAPTURE(root.real(), root.imag());
        CHECK(hasValue(w, N - 1, root, 1e-6));
    }

    for (int k = 0; k < N - 1; ++k)
    {
        C x = w[k], X(1., 0.), y(0., 0.);
        for (int j = 0; j < N; ++j)
        {
            y += a[j] * X;
            X *= x;
        }
        CAPTURE(k, std::abs(y));
        CHECK(std::abs(y) < 1e-6);
    }
}

TEST_CASE("PolynomialRoots handles small degrees", "[polynomials][roots]")
{
    SECTION("linear")
    {
        double a[] = { -1., 1. };
        C w[1];
        double work[1] = {};

        REQUIRE(PolynomialRoots(a, 2, w, work));
        CHECK(std::abs(w[0] - C(1., 0.)) < 1e-12);
    }

    SECTION("quadratic with two real roots")
    {
        double a[] = { -1., 0., 1. }; // x^2 - 1
        C w[2];
        double work[4] = {};

        REQUIRE(PolynomialRoots(a, 3, w, work));
        CHECK(hasValue(w, 2, C(1., 0.), 1e-12));
        CHECK(hasValue(w, 2, C(-1., 0.), 1e-12));
    }

    SECTION("quadratic with a repeated root")
    {
        double a[] = { 1., -2., 1. }; // (x - 1)^2
        C w[2];
        double work[4] = {};

        REQUIRE(PolynomialRoots(a, 3, w, work));
        CHECK(hasValue(w, 2, C(1., 0.), 1e-8));
        for (int k = 0; k < 2; ++k)
            CHECK(std::abs(w[k] - C(1., 0.)) < 1e-8);
    }

    SECTION("quadratic with complex roots")
    {
        double a[] = { 1., 0., 1. }; // x^2 + 1
        C w[2];
        double work[4] = {};

        REQUIRE(PolynomialRoots(a, 3, w, work));
        CHECK(hasValue(w, 2, C(0., 1.), 1e-12));
        CHECK(hasValue(w, 2, C(0., -1.), 1e-12));
    }
}

// vim: fenc=utf-8 et:
