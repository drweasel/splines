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
#include <complex>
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
 * up to machine precision
 */
template< unsigned int order, typename T >
constexpr T
sroot(const T a)
{
    T xj = a;
    for (auto j = 0;; ++j)
    {
        (void)j;

        // general Halley step for f(x) = x^k-a =(!) 0 => x = a^(1/k)
        T xj_k = xj;
        for (unsigned int l = 0; l < order - 1; ++l)
            xj_k *= xj;

        T xj_n = T(order) * a * xj / (xj_k + T(order - 1) * a);
        if (xj_n == xj)
            return xj_n;
        xj = xj_n;
    }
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

/** a.x*x + b*x + c */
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

    if (std::abs(c) < eps)
    {
        roots[0] = 0.;
        roots[1] = -b / a;
        return true;
    }

    std::complex< double > D = std::sqrt(b * b - 4. * a * c);
    if (b.real() < eps)
        D = -D;

    std::complex< double > xt = -.5 * (b + D);
    roots[0] = xt / a;
    roots[1] = c / xt;
    return true;
}

inline bool
CubicRoots(
  std::complex< double > const coeff[4], // 4
  std::complex< double > roots[3])
{
    constexpr auto eps = 10. * macheps< double >();
    constexpr auto TWOTHIRDS_PI = static_cast< double >(2._pi_l / 3.);
    std::complex< double > a(coeff[0]), b(coeff[1]);
    std::complex< double > c(coeff[2]), d(coeff[3]);
    std::complex< double > j(0., 1.);

    if (std::abs(a) < macheps< double >())
        return false;

    if (std::abs(d) < eps)
    {
        roots[0] = 0;
        return QuadraticRoots(coeff, &(roots[1]));
    }

    std::complex< double > xN(-b / (3. * a));
    std::complex< double > yN(d + xN * (c + xN * (b + a * xN)));

    std::complex< double > two_a(2. * a);
    std::complex< double > delta_sq((b * b - 3. * a * c) / (9. * a * a));
    std::complex< double > h_sq(two_a * two_a * delta_sq * delta_sq * delta_sq);
    std::complex< double > dis = yN * yN - h_sq;

    if (dis.real() >= eps)
    {
        // eine reelle Wurzel, zwei complexe Wurzeln
        std::complex< double > dis_sqrt(std::sqrt(dis));
        std::complex< double > r_p(yN - dis_sqrt);
        std::complex< double > r_q(yN + dis_sqrt);
        std::complex< double > p(sroot< 3 >(std::abs(r_p) / two_a));
        std::complex< double > q(sroot< 3 >(std::abs(r_q) / two_a));

        if (r_p.real() > 0)
            p = -p;
        if (r_q.real() > 0)
            q = -q;

        roots[0] = xN + p + q;
        roots[1] =
          xN + p * std::exp(TWOTHIRDS_PI * j) + q * std::exp(-TWOTHIRDS_PI * j);
        roots[2] = std::conj(roots[1]);
    }
    else if (dis.real() < -eps)
    {
        // drei reelle Wurzeln
        std::complex< double > theta =
          std::acos((-yN / std::sqrt(h_sq)).real()) / 3.;
        std::complex< double > delta = std::sqrt(delta_sq);
        std::complex< double > two_d = 2. * delta;

        roots[0] = xN + two_d * std::cos(theta);
        roots[1] = xN + two_d * std::cos(TWOTHIRDS_PI - theta);
        roots[2] = xN + two_d * std::cos(TWOTHIRDS_PI + theta);
    }
    else // abs(dis) <= epsilon (==0)
    {
        // drei reelle Wurzeln (2 oder drei gleiche)
        std::complex< double > delta = sroot< 3 >(yN / two_a);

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
