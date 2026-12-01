#include <cmath>
#include "PolyRoots.h"

/*
 * Falls SPEED_UP_4 definiert wird, ergibt sich ein nennenswerter Speed-Up in
 * der Berechnung bei Grad 4 (und ein minimaler Nachteil bei Grad 3).
 */
#define SPEED_UP_4

#define EPSILON 2.2204e-016 // float: (1.1921e-07f)
#define TWOTHIRDS_PI ((2. * M_PI) / 3.)
#define CBRT(a) std::pow(a, 1. / 3.)

#ifndef M_PI
#    define M_PI 3.14159265358979323846
#endif

bool
Roots2(
  std::complex< double > const coeff[3], // 3
  std::complex< double > roots[2] // 2
)
{
    std::complex< double > a(coeff[0]), b(coeff[1]), c(coeff[2]);

    if (std::abs(a) < EPSILON)
        return false;

    if (std::abs(c) < EPSILON)
    {
        roots[0] = 0.;
        roots[1] = -b / a;
        return true;
    }

    std::complex< double > D = std::sqrt(b * b - 4. * a * c);
    if (b.real() < EPSILON)
        D = -D;

    std::complex< double > xt = -.5 * (b + D);
    roots[0] = xt / a;
    roots[1] = c / xt;
    return true;
}

bool
Roots3(
  std::complex< double > const coeff[4], // 4
  std::complex< double > roots[3], // 3
  bool only_one)
{
    std::complex< double > a(coeff[0]), b(coeff[1]);
    std::complex< double > c(coeff[2]), d(coeff[3]);
    std::complex< double > j(0., 1.);

    if (std::abs(a) < EPSILON)
        return false;

    if (std::abs(d) < EPSILON)
    {
        roots[0] = 0;
#ifdef SPEED_UP_4
        if (!only_one)
#endif
            Roots2(coeff, &(roots[1]));
        return true;
    }

    std::complex< double > xN(-b / (3. * a));
    std::complex< double > yN(d + xN * (c + xN * (b + a * xN)));

    std::complex< double > two_a(2. * a);
    std::complex< double > delta_sq((b * b - 3. * a * c) / (9. * a * a));
    std::complex< double > h_sq(two_a * two_a * delta_sq * delta_sq * delta_sq);
    std::complex< double > dis = yN * yN - h_sq;

    if (dis.real() >= EPSILON)
    {
        // eine reelle Wurzel, zwei complexe Wurzeln
        std::complex< double > dis_sqrt(std::sqrt(dis));
        std::complex< double > r_p(yN - dis_sqrt);
        std::complex< double > r_q(yN + dis_sqrt);
        std::complex< double > p(CBRT(std::abs(r_p) / two_a));
        std::complex< double > q(CBRT(std::abs(r_q) / two_a));

        if (r_p.real() > 0)
            p = -p;
        if (r_q.real() > 0)
            q = -q;

        roots[0] = xN + p + q;
#ifdef SPEED_UP_4
        if (!only_one)
#endif
        {
            roots[1] = xN + p * std::exp(TWOTHIRDS_PI * j) +
                       q * std::exp(-TWOTHIRDS_PI * j);
            roots[2] = std::conj(roots[1]);
        }
    }
    else if (dis.real() < -EPSILON)
    {
        // drei reelle Wurzeln
        std::complex< double > theta =
          std::acos((-yN / std::sqrt(h_sq)).real()) / 3.;
        std::complex< double > delta = std::sqrt(delta_sq);
        std::complex< double > two_d = 2. * delta;

        roots[0] = xN + two_d * std::cos(theta);
#ifdef SPEED_UP_4
        if (!only_one)
#endif
        {
            roots[1] = xN + two_d * std::cos(TWOTHIRDS_PI - theta);
            roots[2] = xN + two_d * std::cos(TWOTHIRDS_PI + theta);
        }
    }
    else // abs(dis) <= epsilon (==0)
    {
        // drei reelle Wurzeln (2 oder drei gleiche)
        std::complex< double > delta = CBRT(yN / two_a);

        roots[0] = xN + delta;
#ifdef SPEED_UP_4
        if (!only_one)
#endif
        {
            roots[1] = roots[0];
            roots[2] = xN - 2. * delta;
        }
    }

    return true;
}

bool
Roots4(
  std::complex< double > const coeff[5], // 5
  std::complex< double > roots[4] // 4
)
{
    std::complex< double > a(coeff[0]), b(coeff[1]);
    std::complex< double > c(coeff[2]), d(coeff[3]);
    std::complex< double > e(coeff[4]);

    if (std::abs(a.real()) < EPSILON)
        return false;

    if (std::abs(e.real()) < EPSILON)
    {
        roots[0] = 0.;
        Roots3(coeff, &(roots[1]));
        return true;
    }

    //
    // First step:  Divide by the leading coefficient.
    //
    b /= a;
    c /= a;
    d /= a;
    e /= a;

    //
    // Second step: simplify the equation to the
    // "resolvant cubic"  y**4 + fy**2 + gy + h.
    //
    // (This is done by setting x = y - b/4).
    //
    std::complex< double > b4(b / 4.);
    std::complex< double > f(c - 6. * b4 * b4);
    std::complex< double > g(d + 2. * b4 * (-c + 4. * b4 * b4));
    std::complex< double > h(e + b4 * (-d + b4 * (c - 3. * b4 * b4)));

    if (std::abs(h) < EPSILON)
    {
        //
        // Special case: h == 0.  We have a cubic times y
        //
        std::complex< double > c3[4] = { 1., 0., f, g };
        roots[0] = 0.;
        Roots3(c3, &(roots[1]));
    }
    else if (std::abs(g) < EPSILON)
    {
        //
        // Another special case: g == 0.  We have a quadratic
        // with y-squared.
        //
        std::complex< double > c2[3] = { 1., f, h };
        std::complex< double > r2[2];
        Roots2(c2, r2);

        std::complex< double > p(std::sqrt(r2[0]));
        std::complex< double > q(std::sqrt(r2[1]));
        roots[0] = p;
        roots[1] = -p;
        roots[2] = q;
        roots[3] = -q;
    }
    else
    {
        //
        // Special cases don't apply, so continue on with Ferrari's
        // method.  This involves setting up the resolvant cubic
        // as the product of two quadratics.
        //
        // After setting up conditions that guarantee that the
        // coefficients come out right (including the zero value
        // for the third-power term), we wind up with a 6th
        // degree polynomial with, fortunately, only even-powered
        // terms.  In other words, a cubic with z = y**2.
        //
        // Take a root of that equation, and get the
        // quadratics from it.
        //
        std::complex< double > c3[4] = { 1., 2. * f, f * f - 4. * h, -g * g };
        std::complex< double > r3[3];
        Roots3(c3, r3);
        std::complex< double > z(r3[0]);
        std::complex< double > alpha(std::sqrt(z));
        std::complex< double > rho(g / alpha);
        std::complex< double > beta((f + z - rho) / 2.);
        std::complex< double > gamma((f + z + rho) / 2.);

        std::complex< double > c2[3] = { 1., alpha, beta };
        Roots2(c2, roots);
        c2[1] = -alpha;
        c2[2] = gamma;
        Roots2(c2, &(roots[2]));
    }

    roots[0] -= b4;
    roots[1] -= b4;
    roots[2] -= b4;
    roots[3] -= b4;
    return true;
}

// vim: fenc=utf-8 et:
