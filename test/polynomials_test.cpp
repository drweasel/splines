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

TEST_CASE("sroot is defined and accurate for every input", "[polynomials][sroot]")
{
    static_assert(sroot< 3 >(8.) == 2.);
    static_assert(sroot< 2 >(0.) == 0.);
    static_assert(sroot< 1 >(-5.) == -5.);

    CHECK(sroot< 3 >(0.) == 0.);
    CHECK(std::signbit(sroot< 3 >(-0.)));
    CHECK(sroot< 3 >(-27.) == -3.);
    CHECK(std::isnan(sroot< 2 >(-4.)));
    CHECK(std::isnan(sroot< 3 >(std::nan(""))));
    CHECK(std::isinf(sroot< 3 >(HUGE_VAL)));
    CHECK(sroot< 3 >(-HUGE_VAL) == -HUGE_VAL);

    // extreme magnitudes used to hang (a^3 overflowed) or return 0 (underflow)
    for (double a :
         { 3., 1e-300, 1e-200, 5e-324, 1e200, 1e300, 1.7e308, 0.1, 12345.678 })
    {
        CAPTURE(a);
        CHECK(std::abs(sroot< 3 >(a) - std::cbrt(a)) <=
              4e-16 * std::cbrt(a));
        CHECK(std::abs(sroot< 2 >(a) - std::sqrt(a)) <=
              4e-16 * std::sqrt(a));
        // pow(a, .2) is no reference: .2 is not 1/5. Check r^5 = a instead,
        // in long double: within 5 ulp of r, i.e. 5 * 5 * 2^-53 relative
        const long double r = sroot< 5 >(a), r5 = r * r * r * r * r;
        CHECK(std::abs(r5 - a) <= 25 * 1.12e-16L * a);
    }
    CHECK(std::abs(sroot< 3 >(10.f) - std::cbrt(10.f)) <= 2e-7f * std::cbrt(10.f));

    const C z = sroot< 3 >(C(-8., 0.)); // a real input keeps the real root
    CHECK(z == C(-2., 0.));
    const C w = sroot< 3 >(C(0., 8.));
    CHECK(std::abs(w * w * w - C(0., 8.)) <= 1e-14);
}

namespace
{

/** the roots of s (x - r1)(x - r2)(x - r3) */
void
checkCubic(double s, C r1, C r2, C r3, double tol)
{
    const C co[4] = { s, -s * (r1 + r2 + r3), s * (r1 * r2 + r1 * r3 + r2 * r3),
                      -s * r1 * r2 * r3 };
    C w[3];
    CAPTURE(s, r1.real(), r1.imag(), r2.real(), r2.imag(), r3.real(), r3.imag());
    REQUIRE(CubicRoots(co, w));
    CAPTURE(w[0].real(), w[0].imag(), w[1].real(), w[1].imag(), w[2].real(),
            w[2].imag());
    for (const C& r : { r1, r2, r3 })
        CHECK(hasValue(w, 3, r, tol * std::max(1., std::abs(r))));
}

} // namespace

TEST_CASE("CubicRoots recovers known roots", "[polynomials][roots]")
{
    SECTION("three distinct real roots, either sign of the leading coefficient")
    {
        for (double s : { 1., -1., 2.5, -3e-3, 1e6 })
        {
            checkCubic(s, 1., 2., 4., 1e-12);
            checkCubic(s, -7., 0.5, 3., 1e-12);
            checkCubic(s, 1000., 1001., 1003., 1e-9);
        }
    }

    SECTION("one real root and a complex conjugate pair")
    {
        for (double s : { 1., -1., 4. })
        {
            checkCubic(s, 2., C(1., 3.), C(1., -3.), 1e-12);
            checkCubic(s, -0.5, C(-2., 0.1), C(-2., -0.1), 1e-10);
        }
    }

    SECTION("repeated roots (the triple root used to hang)")
    {
        for (double s : { 1., -1., -2., 7. })
        {
            checkCubic(s, 1., 1., 1., 1e-12);
            checkCubic(s, -1., -1., -1., 1e-12);
            checkCubic(s, 0.25, 0.25, 0.25, 1e-12);
            checkCubic(s, 1., 1., 3., 1e-7); // a double root: sqrt(eps) accuracy
            checkCubic(s, -2., 5., 5., 1e-7);
        }
    }

    SECTION("a zero constant term, and small roots")
    {
        checkCubic(1., 0., 2., -3., 1e-12);
        checkCubic(-1., 0., 0., 2., 1e-12);
        checkCubic(1., 1e-6, 2e-6, 4e-6, 1e-9); // all coefficients below 1e-11
    }

    SECTION("random real roots")
    {
        unsigned int state = 12345u;
        auto rnd = [&state] {
            state = state * 1664525u + 1013904223u;
            return double(state >> 8) / double(1u << 24) * 20. - 10.;
        };
        for (int i = 0; i < 2000; ++i)
        {
            const double s = rnd();
            if (std::abs(s) < 1e-3)
                continue;
            double r[3] = { rnd(), rnd(), rnd() };
            std::sort(r, r + 3);
            if (r[1] - r[0] < 1e-2 || r[2] - r[1] < 1e-2)
                continue; // near-double roots are ill-conditioned
            checkCubic(s, r[0], r[1], r[2], 1e-9);
        }
    }
}

TEST_CASE("QuadraticRoots recovers known roots", "[polynomials][roots]")
{
    auto check = [](double a, C r1, C r2, double tol) {
        const C co[3] = { a, -a * (r1 + r2), a * r1 * r2 };
        C w[2];
        CAPTURE(a, r1.real(), r1.imag(), r2.real(), r2.imag());
        REQUIRE(QuadraticRoots(co, w));
        CHECK(hasValue(w, 2, r1, tol * std::max(1e-300, std::abs(r1))));
        CHECK(hasValue(w, 2, r2, tol * std::max(1e-300, std::abs(r2))));
    };
    for (double a : { 1., -1., 3e-4 })
    {
        check(a, 1., 2., 1e-14);
        check(a, -1e8, 1e-8, 1e-14); // no cancellation in the small root
        check(a, 1e8, -1e-8, 1e-14);
        check(a, C(1., 2.), C(1., -2.), 1e-14);
        check(a, 0., 5., 1e-14);
        check(a, 0., 0., 1e-14);
        check(a, 1e-9, 1e-9, 1e-6); // tiny roots, not snapped to 0
    }
}
