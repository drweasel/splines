#pragma once

/* This file is part of the Spline Approximation Library.
 *
 * Copyright (C) 2018 Michael Weitzel <mich@elweitzel.de>
 *
 * This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at <http://mozilla.org/MPL/2.0/>.
 */
#include "QR.h"
#include <algorithm>
#include <complex>
#include <concepts>
#include <limits>

constexpr long double
operator""_pi_l(const long double m)
{
    return m *
           3.141'592'653'589'793'238'462'643'383'279'502'884'197'169'399'375'1l;
}

constexpr double
operator""_pi(const long double m)
{
    return static_cast< double >(
      m * 3.141'592'653'589'793'238'462'643'383'279'502'884'197'169'399'375'1l);
}

/**
 * constexpr Halley iteration for approximating the function a^(1/order)
 * up to machine precision.
 *
 * Defined for every input: 0 and +-inf map to themselves, NaN to NaN, and a
 * negative a gives the real (negative) root for odd orders and NaN for even
 * ones. The argument is scaled by powers of two into [1, 2^order) first, so
 * a^order can neither overflow nor underflow inside the iteration, and the
 * iteration count is bounded.
 */
template< unsigned int order, typename T >
  requires std::floating_point< T >
constexpr T
sroot(const T a)
{
    static_assert(order >= 1, "sroot<0> is undefined");
    if constexpr (order == 1)
        return a;
    else
    {
        if (a != a || a == T(0) || a == std::numeric_limits< T >::infinity())
            return a; // NaN, +-0 and +inf
        if (a < T(0))
        {
            if constexpr (order % 2 == 1)
                return -sroot< order >(-a);
            else
                return std::numeric_limits< T >::quiet_NaN();
        }

        // a = y * scale^order, y in [1, 2^order), with scale a power of two:
        // coarse steps of 2^s, then single steps, all exact in binary
        constexpr int s_coarse = std::max(
          1, std::numeric_limits< T >::max_exponent / int(2 * order));
        T b_coarse(1), b_coarse_k(1), two_k(1);
        for (int l = 0; l < s_coarse; ++l)
            b_coarse *= T(2);
        for (unsigned int l = 0; l < order; ++l)
        {
            b_coarse_k *= b_coarse;
            two_k *= T(2);
        }
        T y = a, scale(1);
        while (y >= b_coarse_k)
        {
            y /= b_coarse_k;
            scale *= b_coarse;
        }
        while (y < T(1))
        {
            y *= b_coarse_k;
            scale /= b_coarse;
        }
        while (y >= two_k)
        {
            y /= two_k;
            scale *= T(2);
        }

        // Halley for f(x) = x^k - y, root in [1, 2): converges cubically from
        // the linear guess; the cap only guards a last-bit 2-cycle
        T xj = T(1) + (y - T(1)) / (two_k - T(1));
        for (int j = 0; j < 32; ++j)
        {
            T xj_k = xj;
            for (unsigned int l = 0; l < order - 1; ++l)
                xj_k *= xj;
            const T xj_n = xj * (T(order - 1) * xj_k + T(order + 1) * y) /
                           (T(order + 1) * xj_k + T(order - 1) * y);
            if (xj_n == xj)
                break;
            xj = xj_n;
        }
        return scale * xj;
    }
}

/**
 * a^(1/order) for a complex a: for a real a (imaginary part 0) the real root
 * as above where one exists (a >= 0, or an odd order), else the principal root
 */
template< unsigned int order, typename T >
std::complex< T >
sroot(const std::complex< T >& a)
{
    if (a.imag() == T(0) && (a.real() >= T(0) || order % 2 == 1))
        return { sroot< order >(a.real()), T(0) };
    return std::polar(sroot< order >(std::abs(a)), std::arg(a) / T(order));
}

/** a.x+b */
inline bool
LinearRoots(
  std::complex< double > const coeff[2],
  std::complex< double > roots[1])
{
    const auto eps = 10. * macheps< double >();
    const auto& a = coeff[0];
    const auto& b = coeff[1];

    if (std::abs(a) < eps)
        return false;
    roots[0] = -b / a;
    return true;
}

/**
 * a.x*x + b*x + c
 *
 * The numerically stable form: xt = -(b + sign(b) sqrt(b^2-4ac)) / 2 has no
 * cancellation, the roots are xt/a and c/xt. With complex coefficients the
 * sign is chosen so that b and the root of the discriminant point the same way.
 */
inline bool
QuadraticRoots(
  std::complex< double > const coeff[3], // 3
  std::complex< double > roots[2] // 2
)
{
    const auto eps = 10. * macheps< double >();
    std::complex< double > a(coeff[0]), b(coeff[1]), c(coeff[2]);

    if (std::abs(a) < eps)
        return false;

    std::complex< double > D = std::sqrt(b * b - 4. * a * c);
    if ((std::conj(b) * D).real() < 0.)
        D = -D;

    const std::complex< double > xt = -.5 * (b + D);
    if (xt == 0.) // b == 0 and c == 0: a double root at 0
    {
        roots[0] = roots[1] = 0.;
        return true;
    }
    roots[0] = xt / a;
    roots[1] = c / xt;
    return true;
}

/**
 * a.x^3 + b.x^2 + c.x + d, by Nickalls's method (R. W. D. Nickalls, A New
 * Approach to solving the cubic: Cardan's solution revealed, The Mathematical
 * Gazette 77(480), 354-359, 1993). The coefficients are taken as real: the
 * imaginary parts are ignored.
 *
 * With xN = -b/(3a), yN = f(xN), delta^2 = (b^2 - 3ac)/(9a^2), h = 2a.delta^3,
 * the sign of yN^2 - h^2 tells one real root, three distinct ones or a
 * repeated one; the test is relative to yN^2 + h^2, so it does not depend on
 * the scale of the coefficients.
 */
inline bool
CubicRoots(
  std::complex< double > const coeff[4], // 4
  std::complex< double > roots[3])
{
    constexpr auto TWOTHIRDS_PI = static_cast< double >(2._pi_l / 3.);
    const double a = coeff[0].real(), b = coeff[1].real();
    const double c = coeff[2].real(), d = coeff[3].real();

    if (std::abs(a) < macheps< double >())
        return false;

    if (d == 0.)
    {
        roots[0] = 0;
        return QuadraticRoots(coeff, &(roots[1]));
    }

    const double xN = -b / (3. * a);
    const double yN = d + xN * (c + xN * (b + a * xN));
    const double two_a = 2. * a;
    const double delta_sq = (b * b - 3. * a * c) / (9. * a * a);
    const double h_sq = two_a * two_a * delta_sq * delta_sq * delta_sq;
    const double dis = yN * yN - h_sq;
    const double tol = 64. * macheps< double >() * (yN * yN + std::abs(h_sq));

    if (dis > tol)
    {
        // one real root, two complex conjugate ones
        const double dis_sqrt = std::sqrt(dis);
        const double p = sroot< 3 >((-yN + dis_sqrt) / two_a);
        const double q = sroot< 3 >((-yN - dis_sqrt) / two_a);
        const std::complex< double > w = std::polar(1., TWOTHIRDS_PI);

        roots[0] = xN + p + q;
        roots[1] = xN + p * w + q * std::conj(w);
        roots[2] = std::conj(roots[1]);
    }
    else if (dis < -tol)
    {
        // three distinct real roots; here delta_sq > 0. h carries the sign
        // of a (the root of h_sq does not), the argument of acos is clamped
        // against round-off
        const double delta = std::sqrt(delta_sq);
        const double h = two_a * delta * delta * delta;
        const double theta = std::acos(std::clamp(-yN / h, -1., 1.)) / 3.;
        const double two_d = 2. * delta;

        roots[0] = xN + two_d * std::cos(theta);
        roots[1] = xN + two_d * std::cos(TWOTHIRDS_PI - theta);
        roots[2] = xN + two_d * std::cos(TWOTHIRDS_PI + theta);
    }
    else
    {
        // a double root xN + delta and a single one xN - 2 delta, or a
        // triple root xN (delta = 0)
        const double delta = sroot< 3 >(yN / two_a);

        roots[0] = xN + delta;
        roots[1] = roots[0];
        roots[2] = xN - 2. * delta;
    }

    return true;
}

#if 0
function  [x] = cubic (a,b,c,d)
 
% [x] = cubic (a,b,c,d)
%
%   Gives the roots of the cubic equation
%         ax^3 + bx^2 + cx + d = 0    (a <> 0 !!)
%   by Nickalls's method: R. W. D. Nickalls, ``A New Approach to
%   solving the cubic: Cardan's solution revealed,''
%   The Mathematical Gazette, 77(480)354-359, 1993.
%   dicknickalls@compuserve.com
 
%  Herman Bruyninckx 10 DEC 1996, 19 MAY 1999
%  Herman.Bruyninckx@mech.kuleuven.ac.be 
%  Dept. Mechanical Eng., Div. PMA, Katholieke Universiteit Leuven, Belgium
%  <http://www.mech.kuleuven.ac.be/~bruyninc>
%
%  Modified by Andrew Stein (University of Michigan) to 
%  handle vectors of coefficients
%
% THIS SOFTWARE COMES WITHOUT GUARANTEE.
 
sa = size(a); sb = size(b); sc = size(c); sd = size(d);
if any ( sa~=sb | sb~=sc | sc~=sd | sd~=sa)
    error('all vectors must be of equal size')
end
if all(sa~=1)
    error('function only accepts vectors')
end
if any(abs(a)<eps) 
  error('Coefficient of highest power must not be zero!\n'); 
end;
 
x = NaN * ones(length(a),3);
 
xN = -b/3./a;
yN = d + xN .* (c + xN .* (b + a.*xN));
 
two_a    = 2*a;
delta_sq = (b.*b-3.*a.*c)./(9*a.*a);
h_sq     = two_a .* two_a .* delta_sq.^3;
dis      = yN.*yN - h_sq;
pow      = 1/3;
 
ii = find(dis>=eps);
  % one real root:
  dis_sqrt = sqrt(dis(ii));
  r_p  = yN(ii) - dis_sqrt;
  r_q  = yN(ii) + dis_sqrt;
  p    = -sign(r_p) .* ( sign(r_p).*r_p./two_a(ii) ).^pow;
  q    = -sign(r_q) .* ( sign(r_q).*r_q./two_a(ii) ).^pow;
  x(ii,1) = xN(ii) + p + q;
  x(ii,2) = xN(ii) + p .* exp(2*pi*i/3) + q * exp(-2*pi*i/3);
  x(ii,3) = conj(x(ii,2));
ii = find(dis < -eps);
  % three distinct real roots:
  theta = acos(-yN(ii)./sqrt(h_sq(ii)))/3;
  delta = sqrt(delta_sq(ii));
  two_d = 2*delta;
  twop3 = 2*pi/3;
  x(ii,1) = xN(ii) + two_d.*cos(theta);
  x(ii,2) = xN(ii) + two_d.*cos(twop3-theta);
  x(ii,3) = xN(ii) + two_d.*cos(twop3+theta);
ii = find(dis<eps & dis >= -eps);
  % three real roots (two or three equal):
  delta = (yN(ii)./two_a(ii)).^pow;
  x(ii,1) = xN(ii) + delta; 
  x(ii,2) = xN(ii) + delta; 
  x(ii,3) = xN(ii) - 2*delta;
 
endfunction
#endif

/**
 * Shifted QR algorithm.
 * Computes all (complex) eigenvalues of an upper Hessenberg matrix H.
 *
 * @param	H	[in] upper n x n Hessenberg matrix
 * @param	n	[in] dimension
 * @param	W	[out] computed eigenvalues
 */
template< typename T >
bool
HessenbergEig(std::complex< T >* H, int n, std::complex< T >* W)
{
    if (n <= 0)
        return false;

    std::complex< T >* work = new std::complex< T >[n * (n + 2)];
    T* beta = new T[n];
    std::complex< T >* vf = new std::complex< T >[n];
    std::complex< T >* Q = new std::complex< T >[n * n];
    std::complex< T >* R = new std::complex< T >[n * n];
    std::complex< T >* A = new std::complex< T >[n * n];

    // Shifted QR iteration with deflation (complex Schur form).
    int hi = n - 1;
    int iter = 0;
    const int max_iter = 100 * n;
    while (hi > 0 && iter < max_iter)
    {
        const T d = std::abs(H[hi * n + (hi - 1)]);
        const T scale =
          std::abs(H[(hi - 1) * n + (hi - 1)]) + std::abs(H[hi * n + hi]);
        if (d == T(0) || d <= T(64) * macheps< T >() * scale)
        {
            H[hi * n + (hi - 1)] = T(0);
            --hi;
            continue;
        }

        // Wilkinson-style shift: eigenvalue of the trailing 2x2 block
        // closest to the bottom-right diagonal entry.
        const std::complex< T > a = H[(hi - 1) * n + (hi - 1)];
        const std::complex< T > b = H[(hi - 1) * n + hi];
        const std::complex< T > c = H[hi * n + (hi - 1)];
        const std::complex< T > dd = H[hi * n + hi];
        const std::complex< T > tr = a + dd;
        const std::complex< T > det = a * dd - b * c;
        const std::complex< T > disc = std::sqrt(tr * tr - T(4) * det);
        std::complex< T > mu = T(0.5) * (tr + disc);
        const std::complex< T > mu2 = T(0.5) * (tr - disc);
        if (std::abs(mu - dd) > std::abs(mu2 - dd))
            mu = mu2;

        // QR step on the active leading (hi+1) x (hi+1) block:
        // (H - mu I) = Q R,  H = R Q + mu I.
        const int m = hi + 1;
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
                A[i * m + j] = H[i * n + j];
        for (int i = 0; i < m; ++i)
            A[i * m + i] -= mu;
        QR(A, beta, vf, m, m, work);
        QfromQR(A, beta, vf, Q, m, m);
        RfromQR(A, R, m, m);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
            {
                std::complex< T > h_ij(0);
                for (int k = 0; k < m; ++k)
                    h_ij += R[i * m + k] * Q[k * m + j];
                H[i * n + j] = h_ij;
            }
        for (int i = 0; i < m; ++i)
            H[i * n + i] += mu;
        ++iter;
    }
    for (int k = 0; k < n; ++k)
        W[k] = H[k * n + k];

    delete[] work;
    delete[] beta;
    delete[] vf;
    delete[] Q;
    delete[] R;
    delete[] A;
    return true;
}

/**
 * Determines all N-1 complex roots of a polynomial of degree N:
 *   p(x) = a(0).x^0 + a(1).x^1 + ... + a(N-1).x^(N-1) + a(N).x^N
 *
 * The algortihm computes the eigenvalues of the (N-1)x(N-1)
 * Companion-Matrix C, an upper Hessenberg matrix:
 *
 *     | 0 0 ... 0   -a(0)/a(N) |
 *     | 1 0 ... 0   -a(1)/a(N) |
 * C = | 0 1 ... 0   -a(2)/a(N) |
 *     | ... ... ...     ...    |
 *     | 0 0 ... 1 -a(N-1)/a(N) |
 *
 * @param	p	[in] N coefficients of the polynomial
 * @param	N	[in] number of polynomial coefficients (degree +1)
 * @param	W	[out] N-1 complex roots
 * @param	work	room for (N-1)*(N-1) temporary values
 * @return	true, on success
 */
template< typename T >
bool
PolynomialRoots(const T* p, int N, std::complex< T >* W, T* work)
{
    std::complex< T >* C = new std::complex< T >[(N - 1) * (N - 1)];
    for (int k = 0, M = (N - 1) * (N - 1); k < M; ++k)
        C[k] = T(0);
    N--;
    // Companion-Matrix:
    for (int i = 1; i < N; ++i)
        C[i * N + (i - 1)] = T(1);
    for (int i = 0; i < N; ++i)
        C[i * N + (N - 1)] = -p[i] / p[N];

    // Balance the Companion-Matrix:
    // https://metacpan.org/source/JGAMBLE/Math-Polynomial-Solve-2.85/lib/Math/Polynomial/Solve.pm

    bool result = HessenbergEig(C, N, W);
    delete[] C;
    return result;
}

// vim: fenc=utf-8 et:
